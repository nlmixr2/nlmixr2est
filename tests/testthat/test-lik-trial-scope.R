## A trial evaluation (an optimizer candidate or a step-halving trial) whose
## solves fail must not loosen the ODE tolerances for the rest of the fit (#1940).

nmTest({
  npMod <- function() {
    ini({
      tka <- log(1.5)
      tv <- log(32)
      tke <- log(0.08)
      eta.ka ~ 0.3
      eta.v ~ 0.1
      eta.ke ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      v <- exp(tv + eta.v)
      ke <- exp(tke + eta.ke)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - ke * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  test_that("trial-scoped likInner0 retries leave the tolerances as they were", {
    ui <- rxode2::assertRxUi(npMod)
    dat <- nlmixr2data::theo_sd
    N <- length(unique(dat$ID))
    # a step budget too small for any subject, so every solve fails and retries
    pts <- rbind(c(0, 0, 0), c(8, 0, 6))

    .psiAfter <- function(cores) {
      ctl <- npagControl(
        rxControl = rxode2::rxControl(maxsteps = 40L, cores = cores)
      )
      .npInnerSetup(ui, dat, matrix(0, N, 3L), ctl)
      on.exit(.npInnerFree())
      n0 <- .odeSwapInfo()$likTrialRelaxN
      base <- npBuildPsiTrial_(pts, cores, FALSE)
      n1 <- .odeSwapInfo()$likTrialRelaxN
      trial <- npBuildPsiTrial_(pts, cores, TRUE)
      trial$trialRelaxN <- .odeSwapInfo()$likTrialRelaxN - n1
      base$trialRelaxN <- n1 - n0
      list(base = base, trial = trial)
    }

    for (cores in c(1L, 2L)) {
      r <- .psiAfter(cores)
      # outside the scope the failed solves leave every subject loosened
      expect_true(all(r$base$tolFactor > 1))
      expect_equal(r$base$trialRelaxN, 0)
      # inside it the same retries ran, from the loosened factors, and each
      # subject's factor was put back as it was, also on OpenMP workers
      expect_gt(r$trial$trialRelaxN, 0)
      expect_equal(r$trial$tolFactor, r$base$tolFactor)
      expect_equal(c(r$trial$atol, r$trial$rtol), c(r$trial$atol0, r$trial$rtol0))
    }
  })

  test_that("a rejected npRegressNewton step-halving trial leaves the tolerances as they were", {
    ui <- rxode2::assertRxUi(npMod)
    dat <- nlmixr2data::theo_sd
    N <- length(unique(dat$ID))
    pts <- rbind(c(0, 0, 0), c(8, 0, 6))
    w <- c(0.5, 0.5)
    for (cores in c(1L, 2L)) {
      ctl <- npagControl(
        rxControl = rxode2::rxControl(maxsteps = 40L, cores = cores)
      )
      .npInnerSetup(ui, dat, matrix(0, N, 3L), ctl)
      # a trial with tke moved by 3, whose solves fail and retry
      s0 <- .odeSwapInfo()$likTrialScopeN
      n0 <- .odeSwapInfo()$likTrialRelaxN
      r <- npRegressTrial_(pts, w, 2L, 3, 1, cores)
      .npInnerFree()
      expect_equal(.odeSwapInfo()$likTrialScopeN - s0, 1)
      expect_gt(.odeSwapInfo()$likTrialRelaxN - n0, 0)
      expect_equal(r$rel, 3 / abs(log(0.08)), tolerance = 1e-4)
      expect_equal(r$tolFactor, r$tolFactor0)
      expect_equal(c(r$atol, r$rtol), c(r$atol0, r$rtol0))
    }
  })
})
