nmTest({
  # adjointGrad = TRUE whose gradient setup gives nothing (an error while it is built, or no adjoint layout) says why,
  # once; the fit itself is not changed by the message.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
  }
  .ode <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function() {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        .ode,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = TRUE,
          maxOuterIterations = 1L,
          rxControl = rxode2::rxControl(atol = 1e-8, rtol = 1e-8)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }

  test_that("adjointGrad: a gradient setup that fails with an error says so", {
    .skipDisc()
    testthat::local_mocked_bindings(
      .foceiGradPooledSetupBuild = function(ui, e, onError) {
        onError("boom")
        NULL
      }
    )
    .r <- .fit()
    expect_true(any(grepl(
      "adjointGrad: the gradient setup failed \\(boom\\); the gradient runs without the adjoint \\(finite differences\\)",
      .r$msg
    )))
    # said once, not at every gradient call
    expect_equal(sum(grepl("the gradient setup failed", .r$msg)), 1L)
  })

  test_that("adjointGrad: a setup that loses the adjoint layout runs again as adjointGrad = FALSE", {
    .skipDisc()
    .real <- .foceiAdjointSetup
    # only the gradient setup's call (it passes the ui) loses the layout; the model build keeps it
    testthat::local_mocked_bindings(
      .foceiAdjointSetup = function(am, ui = NULL, ...) if (is.null(ui)) .real(am, ...) else NULL
    )
    .r <- .fit()
    expect_true(any(grepl(
      "adjointGrad: the adjoint gradient was refused \\(its layout did not load\\), the fit starts again",
      .r$msg
    )))
    # the forward analytic gradient of the plain fit, not finite differences on the adjoint's model
    expect_gt(.r$fit$env$nAnalyticGradDirect, 0L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("adjointGrad: a layout the engine cannot take runs again as adjointGrad = FALSE", {
    .skipDisc()
    .real <- .foceiAdjointSetup
    testthat::local_mocked_bindings(
      .foceiAdjointSetup = function(am, ui = NULL, ...) {
        .s <- .real(am, ui, ...)
        if (!is.null(ui)) {
          .s$adjJacRow <- integer(0)
        }
        .s
      }
    )
    .r <- .fit()
    expect_true(any(grepl(
      "adjointGrad: the adjoint gradient was refused \\(its layout did not load\\), the fit starts again",
      .r$msg
    )))
    expect_gt(.r$fit$env$nAnalyticGradDirect, 0L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("adjointGrad: a setup without the adjoint layout says so", {
    .skipDisc()
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.ode))
    rxode2::rxAssignControlValue(.ui, "adjointGrad", TRUE)
    .foceiAdjointWhy$noted <- NULL
    expect_message(
      .foceiAdjointSetupNote(.ui, list(cols = 1L)),
      "adjointGrad: the adjoint companion did not build; the gradient runs without the adjoint"
    )
    .foceiAdjointWhy$noted <- NULL
  })

  test_that("adjointGrad: the note is silent for a fit without the flag and for a complete setup", {
    .skipDisc()
    .ui <- rxode2::rxode2(.ode)
    expect_silent(.foceiAdjointSetupNote(.ui, list(adjType = 1L)))
    expect_silent(.foceiAdjointSetupNote(.ui, NULL, "x"))
  })
})
