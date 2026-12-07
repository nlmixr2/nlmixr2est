# A fit's setup starts the model compiles in the background with
# options(rxode2.compile.async = TRUE) (rxode2's `.rxCompileAsyncBegin()`); the fit is the
# same as with the option off, and the scope is closed afterwards.
nmTest({
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(async) {
    .op <- options(rxode2.compile.async = async, rxode2.compile.jobs = 2L)
    on.exit(options(.op), add = TRUE)
    .ctl <- foceiControl(print = 0L, covMethod = "", maxOuterIterations = 3L, calcTables = FALSE)
    suppressWarnings(suppressMessages(nlmixr2(.mod, nlmixr2data::theo_sd, "focei", .ctl)))
  }

  test_that("the background-compile scope is closed after a fit and a nested begin is a no-op", {
    skip_if_not(is.function(get0(".rxCompileAsyncBegin", envir = asNamespace("rxode2"), inherits = FALSE)))
    .op <- options(rxode2.compile.async = TRUE)
    on.exit(options(.op))
    on.exit(.foceiCompileAsyncEnd(), add = TRUE)
    expect_true(.foceiCompileAsyncBegin())
    .t <- nlmixr2global$compileAsync
    expect_true(is.environment(.t))
    expect_false(.foceiCompileAsyncBegin())
    expect_identical(nlmixr2global$compileAsync, .t)
    .foceiCompileAsyncEnd()
    expect_null(nlmixr2global$compileAsync)
    .foceiCompileAsyncEnd()
    expect_null(nlmixr2global$compileAsync)
  })

  test_that("a fit with background compiles equals the fit without", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(is.function(get0(".rxCompileAsyncBegin", envir = asNamespace("rxode2"), inherits = FALSE)))
    .f0 <- .fit(FALSE)
    .f1 <- .fit(TRUE)
    expect_null(nlmixr2global$compileAsync)
    expect_identical(.f1$objf, .f0$objf)
    expect_identical(.f1$theta, .f0$theta)
  })

  test_that("the add-err-scale check reads the parsed simulation model", {
    .ui <- rxode2::rxode2(.mod)
    .mv <- .addErrScaleSimMv(.ui)
    expect_identical(.mv$params, rxode2::rxModelVars(.ui$simulationModel)$params)
    expect_identical(.mv$state, rxode2::rxModelVars(.ui$simulationModel)$state)
  })
})
