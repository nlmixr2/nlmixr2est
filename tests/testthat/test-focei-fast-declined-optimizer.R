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
      # the fit reports the optimizer that ran, and no finite-difference gradient
      expect_equal(fit$control$outerOptTxt, "bobyqa")
      expect_false(any(grepl("declined", fit$runInfo)))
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
