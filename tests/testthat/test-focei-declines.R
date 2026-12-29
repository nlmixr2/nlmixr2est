# A requested speed route that declines says so once and keeps the reason in fit$env$declines;
# a model that does not decline gives no message and no entry.

nmTest({
  .decModels <- function() {
    lin <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }
    ode <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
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
    list(lin = lin, ode = ode, data = nlmixr2data::theo_sd)
  }
  # the fit and every message it gave
  .decFit <- function(model, data, ..., maxOuterIterations = 0L) {
    .msg <- character(0)
    .fit <- withCallingHandlers(
      suppressWarnings(nlmixr(
        model,
        data,
        "focei",
        foceiControl(print = 0, maxOuterIterations = maxOuterIterations, ...)
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .fit, msg = .msg, declines = .fit$env$declines)
  }
  .count <- function(x, pat) sum(grepl(pat, x))

  test_that("adjointGrad on a linCmt() model: one message, the reason in declines", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    .r <- .decFit(.m$lin, .m$data, adjointGrad = TRUE, covMethod = "")
    if (get0("nAdjSeeded", envir = .r$fit$env, ifnotfound = 0L) > 0L) {
      # an rxode2 and rxode2lincmt with the costate sweep serve the model
      expect_identical(.count(.r$msg, "adjointGrad"), 0L)
      expect_null(.r$declines$adjointGrad)
    } else {
      expect_identical(.count(.r$msg, "adjointGrad: a linCmt\\(\\) model is not covered"), 1L)
      expect_match(.r$declines$adjointGrad, "linCmt")
    }
    .n <- .decFit(.m$lin, .m$data, covMethod = "")
    expect_length(.n$declines, 0L)
    expect_identical(.count(.n$msg, "adjointGrad"), 0L)
  })

  test_that("adjointGrad on an ODE model the adjoint serves: no message, no entry", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    .o <- .decFit(.m$ode, .m$data, adjointGrad = TRUE, maxOuterIterations = 2L, covMethod = "")
    expect_identical(.count(.o$msg, "adjointGrad"), 0L)
    expect_null(.o$declines$adjointGrad)
    expect_true(get0("nAdjSeeded", envir = .o$fit$env, ifnotfound = 0L) > 0L)
  })

  test_that("etaPolish that never ran: one message, the reason in declines; a served polish has none", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    .r <- .decFit(
      .m$ode,
      .m$data,
      fast = TRUE,
      interaction = FALSE,
      foce = "foce+",
      etaPolish = "newton",
      maxOuterIterations = 2L,
      covMethod = ""
    )
    expect_identical(.count(.r$msg, "etaPolish: "), 1L)
    expect_match(.r$declines$etaPolish, "FOCE+")
    .n <- .decFit(
      .m$ode,
      .m$data,
      fast = TRUE,
      interaction = FALSE,
      foce = "foce+",
      etaPolish = "none",
      maxOuterIterations = 2L,
      covMethod = ""
    )
    expect_identical(.count(.n$msg, "etaPolish"), 0L)
    expect_null(.n$declines$etaPolish)
    .o <- .decFit(.m$ode, .m$data, fast = TRUE, etaPolish = "newton", maxOuterIterations = 2L, covMethod = "")
    expect_identical(.count(.o$msg, "etaPolish"), 0L)
    expect_null(.o$declines$etaPolish)
  })

  test_that("covGrad on a fit the exact gradient does not cover: one message, the reason in declines", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    # covMethod = "analytic" is its own covariance
    .r <- .decFit(.m$ode, .m$data, fast = TRUE, covMethod = "analytic")
    expect_identical(.count(.r$msg, "covGrad: not used"), 1L)
    expect_match(.r$declines$covGrad, "analytic")
    # a fit that is served: no message, no entry
    .o <- .decFit(.m$ode, .m$data, fast = TRUE)
    expect_true(isTRUE(.o$fit$env$covRGrad))
    expect_identical(.count(.o$msg, "covGrad"), 0L)
    expect_null(.o$declines$covGrad)
    # fast = FALSE never asked for it
    expect_null(.decFit(.m$lin, .m$data)$declines$covGrad)
  })

  test_that("the outer Hessian sweep on a linCmt() model: one message each for the optimizer and the covariance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    withr::local_options(nlmixr2est.outerHessianSweep = TRUE)
    skip_if_not(.foceiHessianSweep()) # needs an rxode2 with the sweep
    # with rxode2lincmt's third order the model has its own exact Hessian and the sweep is not missed
    .own <- .foceiLinCmtThirdOk()
    .r <- .decFit(.m$lin, .m$data, fast = TRUE, outerOpt = "trust")
    expect_identical(.count(.r$msg, "outer Hessian sweep:"), if (.own) 0L else 1L)
    expect_identical(.count(.r$msg, "covariance R from the sweep: not used"), if (.own) 0L else 1L)
    if (.own) {
      expect_null(.r$declines$outerHessianSweep)
    } else {
      expect_match(.r$declines$outerHessianSweep, "linCmt")
      expect_false(is.null(.r$declines$covSweep))
    }
    .o <- .decFit(.m$ode, .m$data, fast = TRUE, outerOpt = "trust")
    expect_identical(.count(.o$msg, "sweep"), 0L)
    expect_null(.o$declines$outerHessianSweep)
    expect_null(.o$declines$covSweep)
    # a second fit takes its models from the cache and still gives the reason
    .r2 <- .decFit(.m$lin, .m$data, fast = TRUE, outerOpt = "trust")
    expect_identical(.count(.r2$msg, "outer Hessian sweep:"), if (.own) 0L else 1L)
    expect_identical(.r2$declines$outerHessianSweep, .r$declines$outerHessianSweep)
  })

  test_that("sensPrune on a linCmt() model: said when asked for, recorded when it followed fast", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    .r <- .decFit(.m$lin, .m$data, fast = TRUE, sensPrune = TRUE, covMethod = "")
    expect_identical(.count(.r$msg, "sensPrune: a linCmt\\(\\) model is not covered"), 1L)
    expect_match(.r$declines$sensPrune, "linCmt")
    .d <- .decFit(.m$lin, .m$data, fast = TRUE, covMethod = "")
    expect_identical(.count(.d$msg, "sensPrune"), 0L)
    expect_match(.d$declines$sensPrune, "linCmt")
    .o <- .decFit(.m$ode, .m$data, fast = TRUE, sensPrune = TRUE, covMethod = "")
    expect_identical(.count(.o$msg, "sensPrune"), 0L)
    expect_null(.o$declines$sensPrune)
  })

  test_that("covMethod = \"analytic\" on a linCmt() model: the reason is in declines", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .decModels()
    .r <- .decFit(.m$lin, .m$data, covMethod = "analytic")
    expect_identical(
      .count(.r$msg, "covType=\"analytic\": a linCmt\\(\\) model is out of analytic-covariance scope"),
      1L
    )
    expect_match(.r$declines$covMethod, "linCmt")
    .o <- .decFit(.m$ode, .m$data, covMethod = "analytic")
    expect_identical(.count(.o$msg, "covType=\"analytic\""), 0L)
    expect_null(.o$declines$covMethod)
  })
  test_that("a restart without adjointGrad keeps its reason and does not repeat the others", {
    .m <- .decModels()
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.m$ode))
    rxode2::rxAssignControlValue(.ui, "declines", list())
    .say <- function(route, why) {
      .msg <- character(0)
      withCallingHandlers(
        .foceiDecline(.ui, route, why),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      .msg
    }
    expect_length(.say("adjointGrad", "the adjoint model did not build"), 1L)
    expect_length(.say("sensPrune", "a linCmt() model"), 1L)
    .foceiDeclinesReset(.ui, restart = TRUE)
    .d <- rxode2::rxGetControl(.ui, "declines", list())
    expect_identical(names(.d), "adjointGrad")
    # the same reason again is recorded but not said; a new one is said
    expect_length(.say("sensPrune", "a linCmt() model"), 0L)
    expect_identical(rxode2::rxGetControl(.ui, "declines", list())$sensPrune, "a linCmt() model")
    expect_length(.say("covGrad", "not analytic"), 1L)
    # a new fit starts with none
    .foceiDeclinesReset(.ui)
    expect_length(rxode2::rxGetControl(.ui, "declines", list()), 0L)
    expect_length(.say("sensPrune", "a linCmt() model"), 1L)
  })
})
