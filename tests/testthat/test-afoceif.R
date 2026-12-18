nmTest({
  test_that("est = 'afoceif' is focei with adjointGrad = TRUE", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    expect_true("afoceif" %in% nlmixr2AllEst())
    # a built control, a list and no control all end with the flag on
    for (.c in list(NULL, list(print = 0L), foceiControl(print = 0L))) {
      .ctl <- getValidNlmixrCtl(structure(list(.c), class = c("afoceif", "getValidNlmixrControl")))
      expect_true(.ctl$adjointGrad)
      expect_identical(.ctl$etaPolish, "none")
      expect_true(.ctl$fast)
    }
    # a built control with an explicit outerOpt records only what was asked for, and deparses
    .ctl <- getValidNlmixrCtl(structure(
      list(foceiControl(print = 0L, outerOpt = "nlminb")),
      class = c("afoceif", "getValidNlmixrControl")
    ))
    expect_identical(.ctl$adjointPassed, list(outerOpt = "nlminb"))
    expect_true(inherits(eval(rxode2::rxUiDeparse(.ctl, "ctl")[[3]]), "foceiControl"))
    .one <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .fit <- function(est, ctl) {
      suppressMessages(suppressWarnings(nlmixr2(.one, .d, est, ctl)))
    }
    .ref <- .fit("focei", foceiControl(print = 0L, covMethod = "", adjointGrad = TRUE))
    .a <- .fit("afoceif", foceiControl(print = 0L, covMethod = ""))
    .b <- .fit("afoceif", list(print = 0L, covMethod = ""))
    expect_equal(.a$objf, .ref$objf, tolerance = 1e-8)
    expect_equal(.b$objf, .ref$objf, tolerance = 1e-8)
    expect_equal(.a$env$est, "focei")
    expect_true(.a$control$adjointGrad)
    # the adjoint route ran, not a decline to the forward gradient
    expect_gt(.ref$env$nAdjSeeded, 0L)
    expect_gt(.a$env$nAdjSeeded, 0L)
    expect_gt(.b$env$nAdjSeeded, 0L)
  })
})
