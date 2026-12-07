test_that("compile-async helpers are no-ops without rxode2 support", {
  local_mocked_bindings(.nlmixr2estCompileAsyncFun = function(name) NULL)
  expect_null(.nlmixr2estCompileAsyncBegin())
  expect_null(.nlmixr2estCompileAsyncEnd(NULL))
  expect_identical(.nlmixr2estWithCompileAsync(1 + 1), 2)
  expect_identical(.nlmixr2estCompileAsyncJoin("x"), "x")
})

test_that("the fit's cores reach rxode2's scope, or are dropped for an older rxode2", {
  .got <- "unset"
  local_mocked_bindings(.nlmixr2estCompileAsyncFun = function(name) {
    function(cores = NULL) {
      .got <<- cores
      "tok"
    }
  })
  expect_identical(.nlmixr2estCompileAsyncBegin(2L), "tok")
  expect_identical(.got, 2L)
  local_mocked_bindings(.nlmixr2estCompileAsyncFun = function(name) function() "old")
  expect_identical(.nlmixr2estCompileAsyncBegin(2L), "old")
})

test_that("the compile cores come from rxControl(compileCores=), else cores", {
  .ui <- function(rxc) {
    .u <- new.env(parent = emptyenv())
    .u$control <- list(rxControl = rxc)
    .u
  }
  local_mocked_bindings(
    rxGetControl = function(ui, arg, default) ui$control[[arg]],
    .package = "rxode2"
  )
  expect_identical(.nlmixr2estCompileCores(.ui(list(cores = 4L, compileCores = 1L))), 1L)
  expect_identical(.nlmixr2estCompileCores(.ui(list(cores = 4L))), 4L)
  expect_identical(.nlmixr2estCompileCores(.ui(NULL)), 0L)
})

test_that("an error inside the scope still closes it", {
  .ended <- 0L
  local_mocked_bindings(
    .nlmixr2estCompileAsyncBegin = function(cores = NULL) "tok",
    .nlmixr2estCompileAsyncEnd = function(tok) {
      .ended <<- .ended + 1L
      stop("build failed too")
    }
  )
  expect_error(.nlmixr2estWithCompileAsync(stop("setup failed")), "setup failed")
  expect_identical(.ended, 1L)
  expect_error(.nlmixr2estWithCompileAsync(1), "build failed too")
  expect_identical(.ended, 2L)
})

nmTest({
  .hasAsync <- function() !is.null(.nlmixr2estCompileAsyncFun(".rxCompileAsyncBegin"))
  # a state name no cache holds yet, so each fit below really compiles (a numeric
  # nonce would be simplified away)
  .nonce <- function() sprintf("%.0f%04d", as.numeric(Sys.time()) * 1000, sample.int(9999L, 1L))
  .mod <- function(n) {
    eval(str2lang(sprintf(
      "function() {
        ini({
          tka <- 0.45; tcl <- 1; tv <- 3.45
          eta.ka ~ 0.6; eta.cl ~ 0.3
          add.sd <- 0.7
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          d/dt(depot%s) <- -ka * depot%s
          d/dt(center) <- ka * depot%s - cl / v * center
          cp <- center / v
          cp ~ add(add.sd)
        })
      }",
      n,
      n,
      n
    )))
  }
  .ctl <- function(...) {
    foceiControl(maxOuterIterations = 0L, maxInnerIterations = 0L, covMethod = "", print = 0, ...)
  }

  test_that("a fit compiles its models in the background and matches a synchronous fit", {
    skip_if_not(.hasAsync(), "rxode2 without background compiles")
    .pend <- function() get(".rxCompileAsyncEnv", asNamespace("rxode2"))$pend
    .open <- logical(0)
    .nPend <- integer(0)
    .end <- .nlmixr2estCompileAsyncEnd
    local_mocked_bindings(.nlmixr2estCompileAsyncEnd = function(tok) {
      .open <<- c(.open, isTRUE(tok$open))
      .nPend <<- c(.nPend, length(.pend()))
      .end(tok)
    })
    .async <- withr::with_options(
      list(rxode2.compile.async = TRUE, rxode2.compile.jobs = 2L),
      suppressMessages(nlmixr2(.mod(.nonce()), nlmixr2data::theo_sd, "focei", .ctl()))
    )
    expect_true(any(.open))
    # builds were still running in the background when the scope closed
    expect_gt(max(.nPend), 0L)
    expect_length(.pend(), 0L)
    .open <- logical(0)
    .nPend <- integer(0)
    .sync <- withr::with_options(
      list(rxode2.compile.async = FALSE),
      suppressMessages(nlmixr2(.mod(.nonce()), nlmixr2data::theo_sd, "focei", .ctl()))
    )
    expect_false(any(.open))
    expect_identical(max(.nPend), 0L)
    expect_equal(.async$objf, .sync$objf, tolerance = 1e-8)
    expect_equal(.async$eta, .sync$eta, tolerance = 1e-8)
  })

  test_that("a failed background build errors as a synchronous one does", {
    skip_if_not(.hasAsync(), "rxode2 without background compiles")
    .fit <- function(async) {
      withr::with_options(
        list(rxode2.compile.async = async, rxode2.compile.jobs = 2L, rxode2.compile.O = "zz"),
        tryCatch(
          suppressMessages(nlmixr2(.mod(.nonce()), nlmixr2data::theo_sd, "focei", .ctl())),
          error = function(e) conditionMessage(e)
        )
      )
    }
    .sync <- .fit(FALSE)
    .async <- .fit(TRUE)
    expect_match(.sync, "error building model")
    expect_identical(.async, .sync)
    expect_length(get(".rxCompileAsyncEnv", asNamespace("rxode2"))$pend, 0L)
  })

  test_that("a failed background build of the augmented model takes its fallback", {
    skip_if_not(.hasAsync(), "rxode2 without background compiles")
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mod(.nonce())))
    rxode2::rxAssignControlValue(.ui, "fast", TRUE)
    withr::with_options(
      list(rxode2.compile.async = TRUE, rxode2.compile.jobs = 2L, rxode2.compile.O = "zz"),
      {
        .tok <- .nlmixr2estCompileAsyncBegin()
        expect_true(isTRUE(.tok$open))
        .outer <- suppressMessages(.ui$foceiOuter)
        expect_no_error(.nlmixr2estCompileAsyncEnd(.tok))
      }
    )
    expect_null(.outer)
  })
})
