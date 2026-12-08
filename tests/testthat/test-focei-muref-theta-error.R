# A mu-referenced theta that ALSO enters the residual variance directly
# (sdr <- add.sd + 0.3*exp(tcl), cl <- exp(tcl + eta.cl)): reusing its eta's sensitivity
# direction alone drops the explicit dR/dtheta part, which a residual slot adds back.  The
# analytic outer gradient (fast = TRUE) must agree with a central difference of the objective.
nmTest({
  test_that("mu-ref theta also in the residual model: shared theta, eta still counted once", {
    .ui <- rxode2::rxode2(function() {
      ini({
        tcl <- 1.0
        add.sd <- 0.4
        b <- 0.1
        eta.cl ~ 0.07
      })
      model({
        cl <- exp(tcl + eta.cl + b * WT)
        sdr <- add.sd + 0.3 * exp(tcl)
        cp <- 100 / cl
        cp ~ add(sdr)
      })
    })
    expect_true("tcl" %in% .foceiSharedThetas(.ui))
    # the covariate coefficient may still scale eta.cl's direction
    expect_identical(.foceiEtaOccurrence(.ui)[["eta.cl"]], 1L)
  })

  test_that("fast gradient: mu-ref theta also in the residual model matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- function() {
      ini({ tka <- 0.45; tcl <- 1.0; tv <- 3.45; add.sd <- 0.4; prop.sd <- 0.1
        eta.ka ~ 0.6; eta.cl ~ 0.07; eta.v ~ 0.02 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        sdr <- add.sd + 0.3 * exp(tcl)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(sdr) + prop(prop.sd) })
    }
    .d <- nlmixr2data::theo_sd
    .rc <- rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    .ctl <- function(est) {
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        sigdig = 6,
        maxOuterIterations = 0L,
        rxControl = .rc,
        foceEbeTol = 1e-11,
        maxInnerIterations = 500L,
        interaction = est == "focei",
        foce = "nonmem",
        fast = TRUE
      )
    }
    .fit <- function(ui, est) {
      suppressWarnings(suppressMessages(nlmixr2(ui, .d, est, .ctl(est))))
    }
    # the theta keeps its eta's direction; its explicit variance term is a residual slot
    .dir <- .foceiOuterDirs(rxode2::rxode2(.m), "focei")
    expect_equal(.dir$rOnly, "tcl")
    expect_false("THETA_2_" %in% .dir$dirs)
    for (.est in c("focei", "foce")) {
      .f <- .fit(rxode2::rxode2(.m), .est)
      .g <- .foceiGradDirect(.f)[["tcl"]]
      .h <- 1e-3
      .ofv <- function(x) .fit(rxode2::ini(.f$finalUi, tcl = x), .est)$objf
      .fd <- (.ofv(1.0 + .h) - .ofv(1.0 - .h)) / (2 * .h)
      expect_equal(.g, .fd, tolerance = 1e-3, info = .est)
    }
  })
})
