nmTest({
  # An adjointGrad nlminb fit keeps the forward record of each subject's last inner solve and the gradient's solve at the
  # same (theta, eta, tolerance factor) replays it instead of solving forward again: same fit, fewer solves.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if(!isTRUE(nlmixr2est:::.rxode2Optional()[["adjKeepCtl"]]), "this rxode2 has no kept forward record")
  }
  .mod <- function() {
    function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
  }
  .fit <- function(keep, step = 1e-3) {
    withr::local_options(list(nlmixr2est.adjKeepLast = keep, nlmixr2est.adjKeepStep = step))
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    suppressMessages(suppressWarnings(nlmixr2(
      .mod(),
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        adjointGrad = TRUE,
        outerOpt = "nlminb",
        maxOuterIterations = 12L,
        sigdig = 6,
        rxControl = rxode2::rxControl()
      )
    )))
  }
  test_that("the gradient replays the last inner solve: the same fit", {
    .skipAdj()
    .on <- .fit(TRUE)
    .off <- .fit(FALSE)
    expect_gt(unlist(.on$env$nAdjSeeded)[1], 0)
    .k <- unlist(.on$env$nAdjKeep) # (solves kept, gradient solves that tried a replay, subjects replayed, bytes kept per subject)
    expect_gt(.k[3], 0)
    expect_equal(.k[2], .k[3])
    expect_equal(unlist(.off$env$nAdjKeep)[3], 0)
    expect_identical(.on$objf, .off$objf)
    expect_identical(.on$theta, .off$theta)
  })
  test_that("every solve kept (no move limit) is the same fit", {
    .skipAdj()
    .on <- .fit(TRUE, Inf)
    .off <- .fit(FALSE)
    expect_gt(unlist(.on$env$nAdjKeep)[3], 0)
    expect_identical(.on$objf, .off$objf)
  })
})
