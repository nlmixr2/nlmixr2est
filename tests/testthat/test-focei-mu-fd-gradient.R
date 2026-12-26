nmTest({
  # The finite-difference outer gradient of the mu-referenced families holds the regressed thetas b; it must
  # carry b's score through the M-step like the analytic one (#2265)
  .muFdModel <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wt.cl <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + wt.cl * log(WT / 70) + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .muFdFit <- function(fast, cycles = 200L, model = .muFdModel, est = "mfoce") {
    .res <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .res$f0 <- fn(par)
      .res$g <- gr(par)
      # the second gradient takes the forward/central branch, not the first one's step search
      .res$g2 <- gr(par)
      # the profile's legs leave the point (b, etas) as they found it
      .res$f1 <- fn(par)
      list(x = par, convergence = 0L, message = "probe")
    }
    .res$fit <- suppressMessages(suppressWarnings(nlmixr2(
      model,
      nlmixr2data::theo_sd,
      est,
      foceiControl(
        fast = fast,
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        muModelTol = 1e-8,
        muModelMaxCycles = cycles,
        outerOpt = .hook,
        outerOptFallback = "none"
      )
    )))
    .res
  }

  test_that("a declined analytic profile's finite-difference gradient is profiled too (#2265)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    on.exit(Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"), add = TRUE)
    for (.est in c("mfoce", "mfocei", "ifocei")) {
      .analytic <- .muFdFit(TRUE, est = .est)
      expect_gt(.analytic$fit$env$nMuProfileOn, 0L)
      expect_equal(.analytic$fit$env$nFDGradFast, 0L)
      # a failed augmented solve declines the profile, so the gradient is finite-differenced
      Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "2")
      .fd <- .muFdFit(TRUE, est = .est)
      Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
      expect_gt(.fd$fit$env$nFDGradFast, 0L)
      expect_gt(.fd$fit$env$nMuProfileFd, 0L)
      expect_equal(.fd$fit$env$nMuProfileFdOff, 0L)
      expect_equal(.fd$f1, .fd$f0, tolerance = 1e-6, label = .est)
      expect_length(.fd$g, 5L)
      # the finite-difference gradient holding b (f_p) is ~2% off the analytic dF/dp for mfoce
      expect_lt(max(abs(.fd$g - .analytic$g) / pmax(abs(.analytic$g), 1)), 7.5e-3, label = .est)
      expect_lt(max(abs(.fd$g2 - .analytic$g) / pmax(abs(.analytic$g), 1)), 7.5e-3, label = .est)
    }
  })

  test_that("fast = FALSE: the finite-difference gradient is profiled", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fd <- .muFdFit(FALSE)
    expect_gt(.fd$fit$env$nMuProfileFd, 0L)
    expect_equal(.fd$fit$env$nMuProfileFdOff, 0L)
    expect_length(.fd$g, 5L)
  })

  test_that("a prior on a regressed theta leaves the finite-difference gradient unprofiled (#2265)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(exists("lotriPriorDists", envir = asNamespace("lotri"), inherits = FALSE))
    # the M-step then solves the prior's fixed point, not sum x w eta-hat = 0
    .prior <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wt.cl <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
        prior(tcl) ~ dnorm(1, 0.5)
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + wt.cl * log(WT / 70) + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .fd <- .muFdFit(FALSE, model = .prior)
    expect_equal(.fd$fit$env$nMuProfileFd, 0L)
    expect_gt(.fd$fit$env$nMuProfileFdOff, 0L)
  })

  test_that("a single M-step cycle leaves the finite-difference gradient unprofiled (#2265)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fd <- .muFdFit(FALSE, cycles = 1L)
    expect_equal(.fd$fit$env$nMuProfileFd, 0L)
  })
})
