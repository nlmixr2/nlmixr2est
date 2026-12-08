# A fit's setup starts the model compiles in the background (rxode2's
# `.rxCompileAsyncBegin()`; on by default, options(rxode2.compile.async = FALSE) turns it off);
# the fit is the same as with the option off, and the scope is closed afterwards.
# Not wrapped in nmTest(): it runs in a plain test run, only the fits skip on CRAN.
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

test_that("by default the scope opens with the fit's compile cores", {
  .begin <- get0(".rxCompileAsyncBegin", envir = asNamespace("rxode2"), inherits = FALSE)
  # rxode2 with background compiles on by default (nlmixr2/rxode2#2089)
  skip_if_not(is.function(.begin) && "cores" %in% names(formals(.begin)))
  .op <- options(rxode2.compile.async = NULL, rxode2.compile.jobs = NULL)
  on.exit(options(.op))
  on.exit(.foceiCompileAsyncEnd(), add = TRUE)
  .env <- get(".rxCompileAsyncEnv", envir = asNamespace("rxode2"))
  expect_true(.foceiCompileAsyncBegin(1L))
  expect_true(isTRUE(nlmixr2global$compileAsync$open))
  expect_identical(.env$cores[length(.env$cores)], 1L)
  .foceiCompileAsyncEnd()
  expect_null(nlmixr2global$compileAsync)
})

test_that("a fit with background compiles equals the fit without", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  skip_if_not(is.function(get0(".rxCompileAsyncBegin", envir = asNamespace("rxode2"), inherits = FALSE)))
  # the background fit first, so its models are not already compiled
  .f1 <- .fit(TRUE)
  .f0 <- .fit(FALSE)
  .f2 <- .fit(NULL) # the default
  expect_null(nlmixr2global$compileAsync)
  expect_identical(.f1$objf, .f0$objf)
  expect_identical(.f1$theta, .f0$theta)
  expect_identical(.f2$objf, .f0$objf)
  expect_identical(.f2$theta, .f0$theta)
})

test_that("the add-err-scale check reads the parsed simulation model", {
  .ui <- rxode2::rxode2(.mod)
  .mv <- .addErrScaleSimMv(.ui)
  expect_identical(.mv$params, rxode2::rxModelVars(.ui$simulationModel)$params)
  expect_identical(.mv$state, rxode2::rxModelVars(.ui$simulationModel)$state)
})
