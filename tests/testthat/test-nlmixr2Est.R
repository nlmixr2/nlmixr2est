# The post-fit covariance hooks of nlmixr2Est0() (R/nlmixr2Est.R).

nmTest({
  .oneCmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1.0
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }

  .fitDeferred <- function(covMethod) {
    suppressMessages(nlmixr2(
      .oneCmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = foceiControl(print = 0, covMethod = covMethod, calcTables = FALSE)
    ))
  }

  test_that("a deferred sa/imp covariance that cannot be computed is reported in $runInfo", {
    local_mocked_bindings(.covRecompute = function(fit, method, control = NULL) NULL)
    # the post-fit hook's warning is kept with the run's other warnings
    expect_no_warning(.fit <- .fitDeferred("imp"))
    expect_identical(tail(.fit$runInfo, 1L), "\"imp\" could not be computed; none installed")
    expect_null(.fit$cov)
    expect_null(.fit$env$covOptions$imp)
  })

  test_that("a deferred sa/imp covariance that fell back to another one says so in $runInfo", {
    local_mocked_bindings(.covRecompute = function(fit, method, control = NULL) {
      .n <- c("tka", "tcl", "tv", "add.sd")
      list(cov = matrix(diag(0.01, 4), 4, 4, dimnames = list(.n, .n)), covMethod = "linFim")
    })
    expect_no_warning(.fit <- .fitDeferred("sa"))
    expect_identical(tail(.fit$runInfo, 1L), "\"linFim\" installed instead of the requested \"sa\"")
    expect_identical(.fit$covMethod, "linFim")
    expect_equal(unname(sqrt(diag(.fit$cov))), rep(0.1, 4))
    # the options are those of the covariance requested, not the one installed
    expect_null(.fit$env$covOptions$sa)
  })
})

nmTest({
  .oneCmtRetry <- function() {
    ini({
      tka <- 0.45
      tcl <- 1.0
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }

  .retryAfterError <- function(msg) {
    # the mock lives in a child of the namespace so S3 dispatch still finds the methods
    .st <- new.env(parent = asNamespace("nlmixr2est"))
    .st$calls <- 0L
    .st$seen <- NULL
    # still an S3 generic (it calls UseMethod) so the methods are found by name
    .mock <- function(env, ...) {
      calls <<- calls + 1L
      if (calls == 1L) {
        # a failed attempt leaves the fit environment damaged
        rm(list = "ui", envir = env)
        stop(msg, call. = FALSE)
      }
      seen <<- ls(envir = env, all.names = TRUE)
      UseMethod("nlmixr2Est")
    }
    .st$msg <- msg
    environment(.mock) <- .st
    local_mocked_bindings(nlmixr2Est = .mock)
    .fit <- suppressMessages(nlmixr2(
      .oneCmtRetry,
      nlmixr2data::theo_sd,
      est = "focei",
      control = foceiControl(print = 0, covMethod = "", calcTables = FALSE)
    ))
    list(fit = .fit, calls = .st$calls, seen = .st$seen)
  }

  test_that("a retry after a cache reset restores the saved fit environment", {
    .r <- .retryAfterError("function 'x' not provided by package 'rxode2'")
    expect_gte(.r$calls, 2L)
    expect_true("ui" %in% .r$seen)
    expect_false(any(c("reset", "cacheReset", "unload") %in% .r$seen))
    expect_s3_class(.r$fit, "nlmixr2FitCore")
  })

  test_that("a retry after the DLL limit restores the saved fit environment", {
    .r <- .retryAfterError("maximal number of DLLs reached")
    expect_gte(.r$calls, 2L)
    expect_true("ui" %in% .r$seen)
    expect_false(any(c("reset", "cacheReset", "unload") %in% .r$seen))
    expect_s3_class(.r$fit, "nlmixr2FitCore")
  })
})
