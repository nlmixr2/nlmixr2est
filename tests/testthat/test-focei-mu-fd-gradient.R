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
  .muFdFit <- function(fast, cycles = 200L) {
    .res <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .res$g <- gr(par)
      list(x = par, convergence = 0L, message = "probe")
    }
    .res$fit <- suppressMessages(suppressWarnings(nlmixr2(
      .muFdModel,
      nlmixr2data::theo_sd,
      "mfoce",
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
    .analytic <- .muFdFit(TRUE)
    expect_gt(.analytic$fit$env$nMuProfileOn, 0L)
    expect_equal(.analytic$fit$env$nFDGradFast, 0L)
    # a failed augmented solve declines the profile, so the gradient is finite-differenced
    on.exit(Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"), add = TRUE)
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "2")
    .fd <- .muFdFit(TRUE)
    Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
    expect_gt(.fd$fit$env$nFDGradFast, 0L)
    expect_gt(.fd$fit$env$nMuProfileFd, 0L)
    expect_equal(.fd$fit$env$nMuProfileFdOff, 0L)
    expect_length(.fd$g, 5L)
    # the finite-difference gradient holding b (f_p) is ~2% off the analytic dF/dp here
    expect_lt(max(abs(.fd$g - .analytic$g) / pmax(abs(.analytic$g), 1)), 7.5e-3)
  })

  test_that("fast = FALSE: the finite-difference gradient is profiled", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fd <- .muFdFit(FALSE)
    expect_gt(.fd$fit$env$nMuProfileFd, 0L)
    expect_equal(.fd$fit$env$nMuProfileFdOff, 0L)
    expect_length(.fd$g, 5L)
  })

  test_that("a single M-step cycle leaves the finite-difference gradient unprofiled (#2265)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fd <- .muFdFit(FALSE, cycles = 1L)
    expect_equal(.fd$fit$env$nMuProfileFd, 0L)
  })
})
