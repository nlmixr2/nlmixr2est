nmTest({
  # theo_sd with a two-component mix() on cl; `...` are extra ini() lines as text
  .mixTheo <- function(p1, ...) {
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tcl2 <- 1.3
        p1 <- c(0, 0.8, 1)
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.mod)
    for (.line in c(paste("p1 <-", deparse(p1)), ...)) {
      .ui <- suppressMessages(do.call(rxode2::ini, list(.ui, str2lang(.line))))
    }
    .ui
  }

  test_that("the bounds of a mixture proportion are on the probability", {
    skip_on_cran()
    mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tcl2 <- 1.3
        p1 <- c(0, 0.8, 1)
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(
      nlmixr2(mod, nlmixr2data::theo_sd, "focei", foceiControl(print = 0L))
    ))
    # applied to mlogit(p1), c(0, 1) held p1 inside [0.5, expit(1) = 0.731]
    expect_gt(fit$theta[["p1"]], 0.74)
    expect_false(grepl("Boundary", fit$covMethod))

    # saem rewrote a bounded p1 to a transform that mix() refused
    saem <- suppressMessages(suppressWarnings(
      nlmixr2(mod, nlmixr2data::theo_sd, "saem", saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = ""))
    ))
    expect_s3_class(saem, "nlmixr2FitCore")
  })

  test_that(".foceiMixBounds() moves the bounds to the estimation scale", {
    ui <- list(mixProbs = "p1")
    b <- .foceiMixBounds(ui, c("tka", "p1"), c(-Inf, 0.2), c(Inf, 0.6))
    expect_equal(b$lower, c(-Inf, stats::qlogis(0.2)))
    expect_equal(b$upper, c(Inf, stats::qlogis(0.6)))
    expect_equal(.foceiMixBounds(ui, "p1", 0, 1), list(lower = -Inf, upper = Inf))
    # bounds the method does not apply do not reach the estimation either
    expect_equal(.foceiMixBounds(ui, "p1", 0.2, 0.6, unused = TRUE), list(lower = -Inf, upper = Inf))
    ui <- list(mixProbs = c("p1", "p2"))
    expect_silent(b <- .foceiMixBounds(ui, c("p1", "p2"), c(0.1, 0), c(1, 1)))
    expect_equal(b, list(lower = c(-Inf, -Inf), upper = c(Inf, Inf)))
  })
  test_that("bounds of a mixture proportion that are not used warn and are dropped", {
    skip_on_cran()
    mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tcl2 <- 1.3
        p1 <- c(0.495, 0.5, 0.505)
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    ctl <- list(
      saem = saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = ""),
      imp = impControl(print = 0L, nIter = 3, covMethod = "")
    )
    for (est in names(ctl)) {
      w <- testthat::capture_warnings(
        fit <- suppressMessages(nlmixr2(mod, nlmixr2data::theo_sd, est, ctl[[est]]))
      )
      expect_true(any(grepl("bounds on mixture proportions", c(w, fit$runInfo))), info = est)
      p1 <- fit$theta[["p1"]]
      # the case under test: the estimate ends outside the bounds
      expect_true(p1 < 0.495 || p1 > 0.505, info = est)
      row <- fit$ui$iniDf[which(fit$ui$iniDf$name == "p1"), ]
      expect_equal(c(row$lower, row$upper), c(0, 1), info = est)
      # a bound that was never applied is not one the estimate ended at
      expect_false(any(grepl("estimate at its bound", c(w, fit$runInfo))), info = est)
      # the fit can be evaluated again
      expect_error(suppressMessages(suppressWarnings(setOfv(fit, "focei"))), NA)
    }
  })

  test_that("an applied mixture bound the estimate sits on stays on the fit", {
    skip_on_cran()
    .ctl <- foceiControl(print = 0L, covMethod = "", literalFix = FALSE)
    .fit <- function(model) suppressMessages(suppressWarnings(nlmixr2(model, nlmixr2data::theo_sd, "focei", .ctl)))
    .f <- .fit(.mixTheo(c(0, 0.3, 0.5), "tcl <- fix(1)", "tcl2 <- fix(1.3)"))
    for (.n in 1:2) {
      # the optimizer's margin keeps the estimate just inside the bound
      expect_equal(.f$theta[["p1"]], 0.5, tolerance = 1e-5)
      expect_lte(.f$theta[["p1"]], 0.5)
      .row <- .f$ui$iniDf[which(.f$ui$iniDf$name == "p1"), ]
      expect_equal(c(.row$lower, .row$upper), c(0, 0.5))
      expect_true(any(grepl("estimate at its bound", .f$runInfo)))
      .f <- .fit(.f)
    }
  })

  test_that("unused mixture bounds stay dropped when the model has a fixed parameter", {
    skip_on_cran()
    .model <- .mixTheo(c(0.495, 0.5, 0.505), "tka <- fix(0.45)")
    .fit <- suppressMessages(suppressWarnings(
      nlmixr2(.model, nlmixr2data::theo_sd, "imp", impControl(print = 0L, nIter = 3, covMethod = ""))
    ))
    expect_gt(abs(.fit$theta[["p1"]] - 0.5), 0.005)
    .row <- .fit$ui$iniDf[which(.fit$ui$iniDf$name == "p1"), ]
    expect_equal(c(.row$lower, .row$upper), c(0, 1))
  })

  test_that("unused mixture bounds stay dropped when the model has a zero omega", {
    skip_on_cran()
    .model <- .mixTheo(c(0.495, 0.5, 0.505), "eta.ka ~ 0")
    .fit <- suppressMessages(suppressWarnings(
      nlmixr2(.model, nlmixr2data::theo_sd, "imp", impControl(print = 0L, nIter = 3, covMethod = ""))
    ))
    expect_gt(abs(.fit$theta[["p1"]] - 0.5), 0.005)
    .row <- .fit$ui$iniDf[which(.fit$ui$iniDf$name == "p1"), ]
    expect_equal(c(.row$lower, .row$upper), c(0, 1))
  })

  test_that("an unbounded outer optimizer warns and drops the mixture bounds it ends outside", {
    skip_on_cran()
    .ctl <- foceiControl(print = 0L, covMethod = "", outerOpt = "newuoa", maxOuterIterations = 60L)
    .w <- testthat::capture_warnings(
      .fit <- suppressMessages(nlmixr2(.mixTheo(c(0.495, 0.5, 0.505)), nlmixr2data::theo_sd, "focei", .ctl))
    )
    .w <- c(.w, .fit$runInfo)
    expect_true(any(grepl("not applied with this method", .w)))
    expect_gt(abs(.fit$theta[["p1"]] - 0.5), 0.005)
    .row <- .fit$ui$iniDf[which(.fit$ui$iniDf$name == "p1"), ]
    expect_equal(c(.row$lower, .row$upper), c(0, 1))
    expect_false(any(grepl("estimate at its bound", .w)))
  })

  test_that("mixture bounds warn by the optimizer, and not for an evaluation", {
    .ui <- .mixTheo(c(0.2, 0.5, 0.6))
    .warn <- function(est, control) {
      testthat::capture_warnings(.preProcessBoundedTransform(.ui, est, NULL, control))
    }
    expect_length(.warn("focei", foceiControl()), 0L)
    for (.bt in c(TRUE, FALSE)) {
      .ctl <- foceiControl(outerOpt = "newuoa", boundedTransform = .bt)
      expect_match(.warn("focei", .ctl), "not applied with this method")
      expect_true(.mixBoundsUnused("p1", "focei", .ctl))
    }
    expect_false(.mixBoundsUnused("p1", "focei", foceiControl()))
    expect_false(.mixBoundsUnused("p1", NULL, NULL))
    expect_length(.warn("focei", foceiControl(outerOpt = "newuoa", maxOuterIterations = 0L)), 0L)
    expect_match(.warn("imp", impControl()), "not applied with this method")
    expect_length(.warn("imp", impControl(nIter = 0L)), 0L)
    expect_length(.warn("its", itsControl(maxIter = 0L)), 0L)
    # npag estimates whatever maxOuterIterations is
    expect_match(.warn("npag", list(maxOuterIterations = 0L)), "not applied with this method")
    # the estimation bounds follow the optimizer
    for (.opt in c("nlminb", "newuoa")) {
      .ui2 <- rxode2::rxUiDecompress(.mixTheo(c(0.2, 0.5, 0.6)))
      assign("control", foceiControl(outerOpt = .opt), envir = .ui2)
      .env <- new.env(parent = emptyenv())
      .env$etaNames <- c("eta.ka", "eta.cl", "eta.v")
      .foceiOptEnvSetupBounds(.ui2, .env)
      .w <- which(.ui2$iniDf$name == "p1")
      .p <- if (.opt == "newuoa") c(0, 1) else c(0.2, 0.6)
      expect_equal(c(.env$lower[.w], .env$upper[.w]), stats::qlogis(.p), info = .opt)
    }
    # one free parameter is estimated by the bounded stats::optimize
    .ui <- do.call(
      .mixTheo,
      list(
        c(0.2, 0.5, 0.6),
        "tka <- fix(0.45)",
        "tcl <- fix(1)",
        "tcl2 <- fix(1.3)",
        "tv <- fix(3.45)",
        "add.sd <- fix(0.7)",
        "eta.ka ~ fix(0.6)",
        "eta.cl ~ fix(0.3)",
        "eta.v ~ fix(0.1)"
      )
    )
    expect_length(.warn("focei", foceiControl(outerOpt = "newuoa")), 0L)
    expect_match(.warn("imp", impControl()), "not applied with this method")
  })

  test_that("vae shows the range of a probability for bounds it ends outside", {
    skip_on_cran()
    for (.p1 in list(c(0.1, 0.15, 0.2), c(0.495, 0.5, 0.505))) {
      .fit <- suppressMessages(suppressWarnings(
        nlmixr2(.mixTheo(.p1), nlmixr2data::theo_sd, "vae", vaeControl(print = 0L, covMethod = ""))
      ))
      expect_true(.fit$theta[["p1"]] < .p1[1] || .fit$theta[["p1"]] > .p1[3])
      .row <- .fit$ui$iniDf[which(.fit$ui$iniDf$name == "p1"), ]
      expect_equal(c(.row$lower, .row$upper), c(0, 1))
    }
  })

  test_that("bounds with more than two mixture components warn once, where something is estimated", {
    .three <- function() {
      ini({
        tcl <- 1
        tcl2 <- 1.3
        tcl3 <- 1.6
        p1 <- c(0.1, 0.3, 0.6)
        p2 <- 0.3
        add.sd <- 0.7
        eta.cl ~ 0.3
      })
      model({
        cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl), p2, exp(tcl3 + eta.cl))
        d / dt(center) <- -cl * center
        center ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.three)
    .warn <- function(ui, est, control = list()) {
      testthat::capture_warnings(.preProcessBoundedTransform(ui, est, NULL, control))
    }
    for (.est in c("focei", "imp", "saem")) {
      .w <- .warn(.ui, .est)
      expect_length(.w, 1L)
      expect_lt(nchar(.w), 75)
    }
    expect_length(.warn(.ui, "posthoc"), 0L)
    expect_length(.warn(.ui, "focei", list(maxOuterIterations = 0L)), 0L)
    expect_length(.warn(suppressMessages(rxode2::ini(.ui, p1 <- fix)), "focei"), 0L)
  })
})
