## A trial evaluation (an optimizer candidate or a step-halving trial) whose
## solves fail must not loosen the ODE tolerances for the rest of the fit (#1940).

nmTest({
  test_that("trial-scoped likInner0 retries leave the tolerances as they were", {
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
    ui <- rxode2::assertRxUi(npMod)
    dat <- nlmixr2data::theo_sd
    N <- length(unique(dat$ID))
    # a step budget too small for any subject, so every solve fails and retries
    pts <- rbind(c(0, 0, 0), c(8, 0, 6))

    .psiAfter <- function(trial, cores = 1L) {
      ctl <- npagControl(
        rxControl = rxode2::rxControl(maxsteps = 40L, cores = cores)
      )
      .npInnerSetup(ui, dat, matrix(0, N, 3L), ctl)
      on.exit(.npInnerFree())
      n0 <- .odeSwapInfo()$likTrialRelaxN
      r <- npBuildPsiTrial_(pts, cores, trial)
      r$trialRelaxN <- .odeSwapInfo()$likTrialRelaxN - n0
      r
    }

    base <- .psiAfter(FALSE)
    # outside the scope the failed solves leave every subject loosened
    expect_true(all(base$tolFactor > 1))
    expect_equal(base$trialRelaxN, 0)

    # inside it the same retries ran, and the tolerances were put back, also
    # when the subjects are solved on OpenMP workers
    for (cores in c(1L, 2L)) {
      trial <- .psiAfter(TRUE, cores)
      expect_gt(trial$trialRelaxN, 0)
      expect_equal(trial$tolFactor, rep(1, N))
      expect_equal(c(trial$atol, trial$rtol), c(trial$atol0, trial$rtol0))
    }
  })
})
