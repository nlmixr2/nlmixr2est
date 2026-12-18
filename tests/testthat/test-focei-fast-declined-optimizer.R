nmTest({
  test_that("outer optimizers come from the registry with their gradient flag", {
    .n <- .foceiOuterOptNames()
    expect_true(all(c("bobyqa", "nlminb", "lbfgsb3c", "L-BFGS-B", "trust", "newuoa") %in% .n))
    expect_false(.foceiOuterOptGet("bobyqa")$gradient)
    expect_true(.foceiOuterOptGet("lbfgsb3c")$gradient)
    expect_equal(.foceiOuterOptGet("lbfgsb3c")$cpp, 1L)
    expect_true(.foceiOuterOptGet("L-BFGS-B")$gradient)
    expect_true(.foceiOuterOptGet("trust")$gradient)
    expect_error(foceiOuterOptRegister("bobyqa", function(...) NULL, gradient = FALSE), "built-in")
    expect_error(foceiControl(outerOpt = "notAnOptimizer"), "one of")

    ctl <- foceiControl(outerOpt = "lbfgsb3c", fast = TRUE)
    expect_equal(ctl$outerOpt, 1L)
    expect_true(ctl$outerOptGradient)
    expect_equal(ctl$outerOptFallback, "bobyqa")
    # an unregistered function is used as given: neither watched nor downgraded
    expect_true(is.na(foceiControl(outerOpt = function(...) NULL, fast = TRUE)$outerOptGradient))
    expect_error(foceiControl(outerOptFallback = "trust"), "derivative-free")
    expect_error(foceiControl(outerOptFallback = "notAnOptimizer"), "registered")
    # newuoa ignores the bounds the fit was set up for
    expect_error(foceiControl(outerOptFallback = "newuoa"), "bounded")
    expect_true(.foUnbounded(foceiControl(outerOpt = "newuoa")))
    expect_error(foceiControl(outerOptFallback = ""))
    # the documented default vector still picks bobyqa
    expect_equal(do.call(foceiControl, list(outerOpt = eval(formals(foceiControl)$outerOpt)))$outerOptTxt, "bobyqa")
    expect_false(.foUnbounded(foceiControl(outerOpt = "bobyqa")))
    for (.r in c("none", "custom", "stats::optimize")) {
      expect_error(foceiOuterOptRegister(.r, function(...) NULL, gradient = FALSE), "reserved")
    }
    # a control saved before the flag existed takes it from the registry
    ctl <- foceiControl(outerOpt = "trust", fast = TRUE)
    ctl$outerOptGradient <- NULL
    expect_true(do.call(foceiControl, ctl)$outerOptGradient)
    ctl <- foceiControl(outerOpt = "lbfgsb3c")
    expect_equal(do.call(foceiControl, ctl)$outerOpt, 1L)
  })

  test_that("a registered optimizer is used by name and keeps its flag", {
    .old <- .foceiOuterOptEnv$opt
    on.exit(.foceiOuterOptEnv$opt <- .old, add = TRUE)
    .foceiOuterOptEnv$opt <- list2env(as.list(.old), parent = emptyenv())
    .df <- function(par, fn, gr, lower, upper, control, ...) {
      .r <- stats::nlminb(par, fn, lower = lower, upper = upper)
      list(x = .r$par, convergence = .r$convergence, message = .r$message)
    }
    foceiOuterOptRegister("testNlminbFd", .df, gradient = FALSE)
    foceiOuterOptRegister("testNm", .df, gradient = FALSE, bounded = FALSE)
    ctlNm <- foceiControl(outerOpt = "testNm")
    expect_true(.foUnbounded(ctlNm))
    expect_error(foceiControl(outerOptFallback = "testNm"), "bounded")
    # the control keeps the flag even once the name is registered differently
    foceiOuterOptRegister("testNm", .df, gradient = FALSE)
    expect_true(.foUnbounded(do.call(foceiControl, ctlNm)))
    ctl <- foceiControl(outerOpt = "testNlminbFd")
    expect_identical(ctl$outerOptFun, .df)
    expect_equal(ctl$outerOptTxt, "testNlminbFd")
    expect_false(ctl$outerOptGradient)
    # derivative-free: the analytic gradient would be unused
    expect_warning(ctl <- foceiControl(outerOpt = "testNlminbFd", fast = TRUE), "derivative-free")
    expect_false(ctl$fast)
    # ... and may serve as the fallback
    expect_equal(foceiControl(outerOptFallback = "testNlminbFd")$outerOptFallback, "testNlminbFd")
    # a built control round-trips its optimizer
    ctl2 <- do.call(foceiControl, foceiControl(outerOpt = "testNlminbFd"))
    expect_identical(ctl2$outerOptFun, .df)
    expect_false(ctl2$outerOptGradient)
  })

  test_that("a declined first gradient switches a gradient-based optimizer to the fallback", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # a step floor this high clamps every finite-difference step search, so with a
    # failed subject injected the analytic gradient declines from the first evaluation
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "2")
    on.exit(Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"), add = TRUE)
    one.cmt <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          sigdig = 3,
          maxOuterIterations = 2L,
          shi21hMin = 1.9,
          shi21hMax = 2.0,
          ...
        )
      )
    }
    .switched <- function(fit) {
      expect_equal(fit$env$outerOptFallbackUsed, "bobyqa")
      # the control is left as given; the fit says what ran.  The injected failure is at
      # every theta, so the first refusal is finite-differenced once (it may belong to the
      # start values) and the second one switches.
      expect_false(identical(fit$control$outerOptTxt, "bobyqa"))
      expect_match(fit$env$extra, "outer: bobyqa after ")
      expect_true(is.finite(fit$objf))
    }
    # the default (trust, run from R) and the C++ L-BFGS-B / lbfgsb3c
    expect_message(.switched(.fit()), "derivative-free outer optimizer \\(bobyqa\\)")
    .switched(suppressMessages(.fit(outerOpt = "L-BFGS-B")))
    skip_if_not_installed("lbfgsb3c")
    .switched(suppressMessages(.fit(outerOpt = "lbfgsb3c")))
    # "none" keeps the optimizer
    fit <- suppressMessages(suppressWarnings(.fit(outerOpt = "lbfgsb3c", outerOptFallback = "none")))
    expect_null(fit$env$outerOptFallbackUsed)
    expect_equal(fit$control$outerOptTxt, "lbfgsb3c")
    expect_true(is.finite(fit$objf))
    # a full fallback fit ends where fast = FALSE (bobyqa) does
    fF <- suppressMessages(suppressWarnings(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, covMethod = "", calcTables = FALSE, sigdig = 3)
    )))
    fT <- suppressMessages(suppressWarnings(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        sigdig = 3,
        shi21hMin = 1.9,
        shi21hMax = 2.0
      )
    )))
    expect_equal(fT$env$outerOptFallbackUsed, "bobyqa")
    expect_equal(fT$objf, fF$objf, tolerance = 1e-3)
    expect_equal(.foceiCalcGrad(), 0L)
    # the fitted control still round-trips
    expect_silent(do.call(foceiControl, fT$control))
  })

  test_that("a start value that fails a subject's solve does not switch the optimizer", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # At tw = -0.03 the heaviest subject has 1 + tw * (WT - 50) < 0, so its prediction is
    # NaN at the start values and the objective replaces it by the penalty constant.  The
    # analytic gradient drops that subject (#1847): the gradient is not refused, the fit
    # stays on the gradient-based optimizer and one step later the model is fine.  A
    # refusal that belongs to the start values alone (AGQ, full conditional determinant)
    # is tested in the next test.
    mod <- function() {
      ini({
        tcl <- 1; tv <- 3.45; tka <- 0.45; tw <- -0.03; add.sd <- 0.7
        eta.cl ~ 0.3; eta.v ~ 0.1; eta.ka ~ 0.6
      })
      model({
        cl <- exp(tcl + eta.cl) * sqrt(1 + tw * (WT - 50))
        v <- exp(tv + eta.v); ka <- exp(tka + eta.ka)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, covMethod = "", calcTables = FALSE, fast = TRUE, sigdig = 3)
    )))
    expect_null(fit$env$outerOptFallbackUsed)
    expect_equal(fit$control$outerOptTxt, "trust")
    expect_gt(as.integer(fit$env$nAnalyticGradDirect), 0L)
    # the penalized subject's gradient is dropped analytically (#1847): no finite difference
    expect_gte(as.integer(fit$env$nPenalSubjGrad), 1L)
    expect_equal(as.integer(fit$env$nFDGradFast), 0L)
    # the optimum of the same model started at tw = 0 (115.9945)
    expect_lt(fit$objf, 116.0)
  })

  test_that("a first gradient refused only at the start values does not switch the optimizer", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # The penalized subject (tw = -0.03 makes the heaviest subject NaN at the start values)
    # is skipped by the gradient.  AGQ (nAGQ > 1) and the full conditional determinant
    # cannot skip a subject, so there the first gradient is refused (sites 11 and 27 of
    # gradPooledCore) -- a refusal tied to the start values, which declineIsTransient lets
    # through: that gradient is finite-differenced once and the fit stays on its optimizer.
    mod <- function() {
      ini({
        tcl <- 1; tv <- 3.45; tka <- 0.45; tw <- -0.03; add.sd <- 0.7
        eta.cl ~ 0.3; eta.v ~ 0.1; eta.ka ~ 0.6
      })
      model({
        cl <- exp(tcl + eta.cl) * sqrt(1 + tw * (WT - 50))
        v <- exp(tv + eta.v); ka <- exp(tka + eta.ka)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, covMethod = "", calcTables = FALSE, fast = TRUE, sigdig = 3, ...)
      )))
    }
    # each route with its default outer optimizer
    .routes <- list(
      list(ctl = list(detHessian = "conditional"), opt = "trust"),
      list(ctl = list(nAGQ = 3L), opt = "nlminb")
    )
    for (.r in .routes) {
      fit <- do.call(.fit, .r$ctl)
      expect_null(fit$env$outerOptFallbackUsed)
      expect_equal(fit$control$outerOptTxt, .r$opt)
      expect_gte(as.integer(fit$env$nFDGradFast), 1L)
      expect_gt(as.integer(fit$env$nAnalyticGradDirect), 0L)
      # the first analytic gradient is past the start values, so the refused one was at them
      expect_gt(abs(fit$env$.gradDirectFirstTheta[4] + 0.03), 1e-6)
      expect_true(is.finite(fit$objf))
    }
  })

  test_that("an analytic first gradient keeps the optimizer", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    one.cmt <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, covMethod = "", calcTables = FALSE, fast = TRUE, sigdig = 3, maxOuterIterations = 2L)
    )))
    expect_gt(as.integer(fit$env$nAnalyticGradDirect), 0L)
    expect_null(fit$env$outerOptFallbackUsed)
  })
})
