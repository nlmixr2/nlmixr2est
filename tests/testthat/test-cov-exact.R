test_that("a default fast = FALSE FOCEi fit takes its covariance from the exact route (covExact)", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  rx <- rxode2::rxControl(cores = 1L)
  .fit <- function(...) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, rxControl = rx, ...)
    )))
  }
  fe <- .fit()
  expect_true(isTRUE(fe$env$covRGrad))
  expect_null(fe$env$covExactNote)
  # the fit's own stencil was left out (the exact route replaced it)
  expect_true(isTRUE(fe$env$covExactDeferred))
  expect_match(fe$covMethod, "^r,s")
  expect_true(all(is.finite(sqrt(diag(fe$cov)))))
  # the fit names the route that served, not the step it left out
  # (without the sweep engine no route name is recorded)
  if (.foceiSweepOn()) {
    expect_identical(fe$env$covRSource, if (isTRUE(fe$env$covRSweep)) "sweep" else "gradient")
  }
  # the covariance step's matrices reach the fit, as with an in-fit step
  expect_true(is.matrix(fe$env$S0) && is.matrix(fe$env$R.0) && isTRUE(fe$env$S.pd))
  # the old behaviour: covExact = FALSE keeps the stencil
  ff <- .fit(covExact = FALSE)
  expect_false(isTRUE(ff$env$covRGrad))
  # same estimates; the two covariances agree to the stencil's error (omega entries about 1-5 %)
  expect_equal(fe$objf, ff$objf)
  expect_equal(fe$theta, ff$theta)
  expect_equal(fe$omega, ff$omega)
  .se <- function(f) sqrt(diag(f$cov))
  expect_equal(unname(.se(fe)), unname(.se(ff)), tolerance = 0.06)
  # covFull = FALSE has no exact route: the stencil stays, and one message says so
  expect_message(
    f3 <- nlmixr2(one.cmt, nlmixr2data::theo_sd, "focei", foceiControl(print = 0L, rxControl = rx, covFull = FALSE)),
    "covExact"
  )
  expect_false(isTRUE(f3$env$covRGrad))
  expect_match(f3$env$covExactNote, "covFull")
})

test_that("covExact: Laplace says it keeps the stencil, and a declined exact route falls back to it", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  rx <- rxode2::rxControl(cores = 1L)
  expect_message(
    fl <- suppressWarnings(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(print = 0L, rxControl = rx)
    )),
    "covExact: using the finite-difference covariance, Laplace"
  )
  expect_false(isTRUE(fl$env$covRGrad))
  expect_true(is.matrix(fl$cov))
  expect_false(isTRUE(fl$env$covExactDeferred))
  # a decline of the exact recompute: the stencil is computed afterwards, with the reason said once
  .orig <- nlmixr2est:::.foceiRecomputeCov
  testthat::local_mocked_bindings(
    .foceiRecomputeCov = function(fit, baseEst, control) {
      if (isTRUE(control$fast)) list(error = "mock decline") else .orig(fit, baseEst, control)
    },
    .package = "nlmixr2est"
  )
  expect_message(
    fd <- suppressWarnings(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, rxControl = rx)
    )),
    "mock decline"
  )
  expect_false(isTRUE(fd$env$covRGrad))
  expect_true(is.matrix(fd$cov) && all(is.finite(fd$cov)))
  expect_match(fd$env$covExactNote, "mock decline")
})

test_that("an exact-only covariance step ends when no exact route serves, and the option is reset after an error", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  ctl <- foceiControl(print = 0L, covExact = FALSE, rxControl = rxode2::rxControl(cores = 1L))
  # a stencil fit has no gradient model: asked for the exact routes only, its covariance step stops
  withr::with_options(list(nlmixr2est.covExactOnly = TRUE), {
    fe <- suppressWarnings(suppressMessages(nlmixr2(one.cmt, nlmixr2data::theo_sd, "focei", ctl)))
  })
  expect_null(fe$cov)
  expect_match(fe$env$covExactWhy, "does not cover")
  # an error in the exact recompute: the option is reset, one message, then the stencil
  .orig <- nlmixr2est:::.foceiRecomputeCov
  testthat::local_mocked_bindings(
    .foceiRecomputeCov = function(fit, baseEst, control) {
      if (isTRUE(control$fast)) stop("mock error") else .orig(fit, baseEst, control)
    },
    .package = "nlmixr2est"
  )
  .msg <- testthat::capture_messages(
    fd <- suppressWarnings(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L))
    ))
  )
  expect_identical(sum(grepl("covExact: using the finite-difference", .msg)), 1L)
  expect_match(fd$env$covExactNote, "mock error")
  expect_true(is.matrix(fd$cov) && all(is.finite(fd$cov)))
  expect_null(getOption("nlmixr2est.covExactOnly"))
})

test_that("covExact: the standard errors of an estimated dosing lag match an independent reference", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  lag.cmt <- function() {
    ini({
      ltlag <- -0.14
      lka <- 0.29
      lcl <- -2.02
      lv <- 2.08
      prop.err <- 0.076
      add.err <- 0.76
      eta.tlag ~ 0.3
      eta.ka ~ 0.6
      eta.cl ~ 0.075
      eta.v ~ 0.02
    })
    model({
      tlag <- exp(ltlag + eta.tlag)
      ka <- exp(lka + eta.ka)
      cl <- exp(lcl + eta.cl)
      v <- exp(lv + eta.v)
      d / dt(gut) <- -ka * gut
      d / dt(central) <- ka * gut - (cl / v) * central
      lag(gut) <- tlag
      cp <- central / v
      cp ~ prop(prop.err) + add(add.err)
    })
  }
  d <- nlmixr2data::warfarin
  d <- d[d$dvid == "cp", ]
  d <- d[d$id %in% unique(d$id)[1:16], ]
  # evaluated at fixed parameters, so the reference does not depend on where an optimizer stops
  f <- suppressWarnings(suppressMessages(nlmixr2(
    lag.cmt,
    d,
    "focei",
    foceiControl(print = 0L, maxOuterIterations = 0L, rxControl = rxode2::rxControl(cores = 1L))
  )))
  expect_true(isTRUE(f$env$covRGrad))
  # Reference: the FOCEi objective in plain R from the closed-form one-compartment solution with a lag, every eta
  # mode converged to round-off, and Richardson differences of that objective alone (relative steps 0.01 and 0.005).
  # No observation time is crossed by a subject's lag within the steps.  The stencil of covExact = FALSE gives 0.092
  # for ltlag here: its etas stop at the inner optimizer's tolerance, and that error is divided by a small step squared.
  .rs <- c(
    0.2010743,
    0.3245756,
    0.086686,
    0.06347064,
    0.04459612,
    0.691036,
    0.1964821,
    0.3420252,
    0.02314637,
    0.006188325
  )
  .r <- c(
    0.2438392,
    0.3183235,
    0.07237856,
    0.04536102,
    0.02388292,
    0.2443862,
    0.1977103,
    0.4040784,
    0.02065258,
    0.005221826
  )
  expect_match(f$covMethod, "^r,s")
  # entry by entry: a mean relative difference would hide an error in one small omega entry
  expect_lt(max(abs(unname(sqrt(diag(f$cov))) / .rs - 1)), 1e-3)
  expect_lt(max(abs(unname(sqrt(diag(f$env$covR))) / .r - 1)), 1e-3)
})

test_that("covExact: a theta at its bound gives no covariance, as covExact = FALSE does", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .bounded <- list(
    tcl = suppressMessages(one.cmt |> ini(tcl = c(-Inf, 0.5, 0.6))),
    add.sd = suppressMessages(one.cmt |> ini(add.sd = c(2, 2.5, 10)))
  )
  for (.par in names(.bounded)) {
    for (.exact in c(TRUE, FALSE)) {
      .info <- paste(.par, "covExact =", .exact)
      f <- suppressWarnings(suppressMessages(nlmixr2(
        .bounded[[.par]],
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, covExact = .exact, rxControl = rxode2::rxControl(cores = 1L))
      )))
      expect_null(f$cov, info = .info)
      expect_identical(
        trimws(f$covMethod),
        paste0("Boundary issue; Get SEs with `getVarCov()`: \"", .par, "\""),
        info = .info
      )
      expect_true(paste0("\"", .par, "\" near boundary; covariance not calculated") %in% f$runInfo, info = .info)
      expect_false(isTRUE(f$env$covRGrad), info = .info)
    }
  }
})

test_that("covExact: held etas (maxInnerIterations = 0) keep the covariance conditional on them", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(.exact) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        print = 0L,
        maxOuterIterations = 0L,
        maxInnerIterations = 0L,
        etaMat = matrix(0, 12, 3),
        covMethod = "r",
        covExact = .exact,
        rxControl = rxode2::rxControl(cores = 1L)
      )
    )))
  }
  fe <- .fit(TRUE)
  ff <- .fit(FALSE)
  expect_false(isTRUE(fe$env$covRGrad))
  expect_equal(fe$cov, ff$cov)
  expect_identical(fe$covMethod, ff$covMethod)
})

test_that("an explicit analytic covariance is not replaced by the default sweep", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  skip_if_not(.foceiSweepEngine(), "rxode2 without the sweep engine")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  f <- suppressWarnings(suppressMessages(nlmixr2(
    one.cmt,
    nlmixr2data::theo_sd,
    "focei",
    foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L), fast = TRUE, covMethod = "analytic")
  )))
  expect_false(isTRUE(f$env$covRSweep))
  expect_match(f$covMethod, "analytic")
})

test_that("setCov() on an exact covariance takes the exact route again", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(cov) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L), covMethod = cov)
    )))
  }
  f <- .fit("r")
  d <- .fit("r,s")
  suppressMessages(setCov(f, "r,s (full)"))
  expect_equal(sqrt(diag(f$cov)), sqrt(diag(d$cov)), tolerance = 1e-6)
})

test_that("setCov() on an AGQ or Laplace exact-default fit takes that fit's covariance route", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .rx <- rxode2::rxControl(cores = 1L)
  for (.est in c("agq", "laplace")) {
    .ctl <- if (.est == "agq") agqControl else laplaceControl
    .fit <- function(cov) {
      suppressWarnings(suppressMessages(nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        .est,
        .ctl(print = 0L, rxControl = .rx, covMethod = cov)
      )))
    }
    f <- .fit("r")
    d <- .fit("r,s")
    suppressMessages(setCov(f, "r,s (full)"))
    # a Laplace fit keeps the stencil, whose refit at the estimates agrees to a few percent with the in-fit step
    expect_equal(sqrt(diag(f$cov)), sqrt(diag(d$cov)), tolerance = if (.est == "agq") 1e-6 else 0.05, info = .est)
  }
  # the exact recompute of an AGQ fit gets the fit's own settings
  .f <- suppressWarnings(suppressMessages(nlmixr2(
    one.cmt,
    nlmixr2data::theo_sd,
    "agq",
    agqControl(print = 0L, nAGQ = 3, rxControl = .rx)
  )))
  .seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(.foceiExactCovRecompute = function(fit, est, control) {
    .seen$control <- control
    NULL
  })
  suppressMessages(.setCovExact(.f, .f$env, "r,s (full)", "r,s"))
  expect_equal(.seen$control$nAGQ, 3)
  expect_identical(.seen$control$rxControl$cores, 1L)
})

test_that("covExact: the Laplace decline names no route that this build does not have", {
  expect_identical(
    .foceiExactCovControlSkip("laplace", laplaceControl()),
    "Laplace has no exact route in this build"
  )
})

test_that("a direct nlmixr2Est() call keeps its in-fit covariance step", {
  .ctl <- foceiControl()
  expect_identical(.foceiExactCovDefer(.ctl, "foceiControl"), .ctl)
})

test_that("covExact: the recompute finds a locally defined back-transform and keeps the table", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  t100 <- function(x) 100 * x
  one.cmt <- function() {
    ini({
      tka <- 0.45
      backTransform("t100")
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(.exact) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, covExact = .exact, rxControl = rxode2::rxControl(cores = 1L))
    )))
  }
  fe <- .fit(TRUE)
  ff <- .fit(FALSE)
  expect_true(isTRUE(fe$env$covRGrad))
  expect_equal(unname(fe$parFixedDf["tka", "Back-transformed"]), 100 * unname(fe$parFixedDf["tka", "Estimate"]))
  # the two parameter tables differ only by their standard errors (about 1 %)
  expect_identical(dimnames(fe$parFixedDf), dimnames(ff$parFixedDf))
  expect_equal(fe$parFixedDf$Estimate, ff$parFixedDf$Estimate)
  expect_equal(fe$parFixedDf[["Back-transformed"]], ff$parFixedDf[["Back-transformed"]])
  expect_equal(fe$parFixedDf$SE, ff$parFixedDf$SE, tolerance = 0.06)
  # the covariance step runs after the fit; its time is still the covariance time
  expect_gt(fe$time$covariance, 0.05)
  # and its line obeys suppressMessages() (printed with cat() it did not)
  .out <- utils::capture.output(.fit(TRUE))
  expect_false(any(grepl("calculating covariance matrix", .out, fixed = TRUE)))
})

test_that("covExact: a full covariance that is dropped says so, as covExact = FALSE does", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.05
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  d <- nlmixr2data::theo_sd
  d <- d[d$ID <= 7, ]
  .fit <- function(.exact) {
    f <- suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      d,
      "focei",
      foceiControl(print = 0L, maxOuterIterations = 0L, covExact = .exact, rxControl = rxode2::rxControl(cores = 1L))
    )))
    list(f = f, w = grep("(full)", f$runInfo, fixed = TRUE, value = TRUE))
  }
  fe <- .fit(TRUE)
  ff <- .fit(FALSE)
  expect_true(isTRUE(fe$f$env$covRGrad))
  expect_identical(nrow(fe$f$cov), nrow(ff$f$cov))
  expect_length(ff$w, 1L)
  expect_identical(fe$w, ff$w)
})

test_that("covExact: a theta that ends at exactly 0 gets its covariance at 0", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      bwt <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + bwt * (WT - 70) / 70)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  # an outer "optimizer" that puts bwt (the 4th) on exactly 0: with multiplicative scaling 0 stays 0
  .opt <- function(par, fn, gr, lower, upper, control, ...) {
    x <- par
    x[4L] <- 0
    fn(x)
    list(x = x, convergence = 0, message = "set")
  }
  f <- suppressWarnings(suppressMessages(nlmixr2(
    one.cmt,
    nlmixr2data::theo_sd,
    "focei",
    foceiControl(
      print = 0L,
      outerOpt = .opt,
      scaleType = "mult",
      rxControl = rxode2::rxControl(cores = 1L)
    )
  )))
  expect_identical(unname(f$theta["bwt"]), 0)
  expect_true(isTRUE(f$env$covRGrad))
  # the table comes from the recompute: at 0.001 before, the point its covariance was computed at
  expect_identical(unname(f$parFixedDf["bwt", "Estimate"]), 0)
})

test_that("covExact: FOCE is served; other families and covGrad = FALSE say why not", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(.exact) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "foce",
      foceControl(print = 0L, covExact = .exact, rxControl = rxode2::rxControl(cores = 1L))
    )))
  }
  fe <- .fit(TRUE)
  ff <- .fit(FALSE)
  expect_true(isTRUE(fe$env$covRGrad))
  expect_equal(fe$theta, ff$theta)
  expect_equal(sqrt(diag(fe$cov)), sqrt(diag(ff$cov)), tolerance = 0.06)
  expect_match(.foceiExactCovControlSkip("focep", foceiControl()), "no exact route")
  expect_match(.foceiExactCovControlSkip("focei", foceiControl(covGrad = FALSE)), "covGrad = FALSE")
  expect_null(.foceiExactCovControlSkip("focei", foceiControl()))
})

test_that("covExact: an unused exact recompute gives its own reason", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .orig <- nlmixr2est:::.foceiRecomputeCov
  testthat::local_mocked_bindings(
    .foceiRecomputeCov = function(fit, baseEst, control) {
      if (isTRUE(control$fast)) {
        list(what = "r,s", covTried = data.frame(method = "r,s", outcome = "R is not positive definite"))
      } else {
        .orig(fit, baseEst, control)
      }
    },
    .package = "nlmixr2est"
  )
  f <- suppressWarnings(suppressMessages(nlmixr2(
    one.cmt,
    nlmixr2data::theo_sd,
    "focei",
    foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L))
  )))
  expect_identical(f$env$covExactNote, "R is not positive definite")
  expect_true("exact route: R is not positive definite" %in% f$env$covTried$outcome)
})

test_that("covExact: a fast = FALSE AGQ fit takes its covariance from the exact route", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(...) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L), ...)
    )))
  }
  fe <- .fit()
  expect_true(isTRUE(fe$env$covRGrad))
  expect_null(fe$env$covExactNote)
  ff <- .fit(covExact = FALSE)
  expect_false(isTRUE(ff$env$covRGrad))
  expect_equal(fe$objf, ff$objf)
  expect_equal(unname(sqrt(diag(fe$cov))), unname(sqrt(diag(ff$cov))), tolerance = 0.06)
})

test_that("covExact: an agqCenter = \"start\" grid keeps the in-fit covariance step", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(.exact) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(print = 0L, agqCenter = "start", covExact = .exact, rxControl = rxode2::rxControl(cores = 1L))
    )))
  }
  fe <- .fit(TRUE)
  ff <- .fit(FALSE)
  # the grid is where the fit's first evaluation put it: only the fit's own step has it
  expect_false(isTRUE(fe$env$covExactDeferred))
  expect_match(fe$env$covExactNote, "agqCenter")
  expect_equal(fe$objf, ff$objf)
  expect_equal(fe$cov, ff$cov)
})

# a default fit against the same fit with covExact = FALSE (the stencil in the fit, as on main)
.covExactPair <- function(model, data, est = "focei", ...) {
  .one <- function(.exact) {
    .ctl <- if (identical(est, "focei")) foceiControl else mfoceiControl
    suppressWarnings(suppressMessages(nlmixr2(
      model,
      data,
      est,
      .ctl(print = 0L, covExact = .exact, rxControl = rxode2::rxControl(cores = 1L), ...)
    )))
  }
  list(fe = .one(TRUE), ff = .one(FALSE))
}

.covExactOne <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    d / dt(depot) <- -ka * depot
    d / dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    cp ~ add(add.sd)
  })
}

test_that("covExact: an invWishart() prior and fo = TRUE keep the fit's own covariance step", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .prior <- suppressMessages(.covExactOne |> ini(prior(eta.cl) ~ invWishart(4)))
  .p <- .covExactPair(.prior, nlmixr2data::theo_sd)
  # a later run takes the invWishart() scale from the estimates (om.eta.cl SE 0.086, not 0.050)
  expect_false(isTRUE(.p$fe$env$covExactDeferred))
  expect_match(.p$fe$env$covExactNote, "prior")
  expect_equal(.p$fe$cov, .p$ff$cov)
  .f <- .covExactPair(.covExactOne, nlmixr2data::theo_sd, fo = TRUE)
  expect_match(.f$fe$env$covExactNote, "fo = TRUE")
  expect_identical(.f$fe$covMethod, .f$ff$covMethod)
  expect_equal(.f$fe$cov, .f$ff$cov)
})

test_that("covExact: mfocei takes the exact route", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .m <- .covExactPair(.covExactOne, nlmixr2data::theo_sd, est = "mfocei")
  expect_true(isTRUE(.m$fe$env$covRGrad))
  expect_equal(sqrt(diag(.m$fe$cov)), sqrt(diag(.m$ff$cov)), tolerance = 0.06)
})

test_that("covExact: censored data agree with covExact = FALSE", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .d <- nlmixr2data::theo_sd
  .d$CENS <- as.integer(.d$EVID == 0 & .d$DV < 2)
  .d$DV[.d$CENS == 1L] <- 2
  .p <- .covExactPair(.covExactOne, .d)
  expect_true(isTRUE(.p$fe$env$covRGrad))
  expect_equal(.p$fe$objf, .p$ff$objf)
  expect_equal(sqrt(diag(.p$fe$cov)), sqrt(diag(.p$ff$cov)), tolerance = 0.06)
})

test_that("covExact: inter-occasion variability agrees with covExact = FALSE on the thetas", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .iov <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      iov.cl ~ 0.1 | occ
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + iov.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .d <- nlmixr2data::theo_md
  .d$occ <- 1L + as.integer(.d$TIME >= 100)
  .p <- .covExactPair(.iov, .d)
  .th <- c("tka", "tcl", "tv")
  expect_equal(.p$fe$objf, .p$ff$objf)
  expect_equal(sqrt(diag(.p$fe$cov))[.th], sqrt(diag(.p$ff$cov))[.th], tolerance = 0.1)
})

test_that("covExact: a mixture agrees with covExact = FALSE", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .mix <- function() {
    ini({
      tka <- 0.45
      tcl <- 0.7
      tcl2 <- 1.3
      tv <- 3.45
      p1 <- 0.5
      eta.ka ~ 0.6
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .p <- .covExactPair(.mix, nlmixr2data::theo_sd)
  expect_equal(.p$fe$objf, .p$ff$objf)
  expect_identical(dimnames(.p$fe$cov), dimnames(.p$ff$cov))
  # the stencil is computed again after the fit: its own noise is about 15 %
  expect_equal(sqrt(diag(.p$fe$cov))[["tka"]], sqrt(diag(.p$ff$cov))[["tka"]], tolerance = 0.2)
})

test_that("covExact: an agqCenter = \"start\" grid keeps the in-fit covariance step under est = \"focei\"", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .p <- .covExactPair(.covExactOne, nlmixr2data::theo_sd, nAGQ = 3, agqCenter = "start")
  expect_false(isTRUE(.p$fe$env$covExactDeferred))
  expect_match(.p$fe$env$covExactNote, "agqCenter")
  expect_equal(.p$fe$cov, .p$ff$cov)
})

# linear random-intercept data, two records per subject
.covExactRi <- function(dv) {
  data.frame(ID = rep(seq_along(dv), each = 2), TIME = rep(1:2, length(dv)), DV = rep(dv, each = 2))
}
.covExactRiFit <- function(model, data, ...) {
  suppressWarnings(suppressMessages(nlmixr2(
    model,
    data,
    "focei",
    foceiControl(maxOuterIterations = 0L, covMethod = "r", print = 0L, ...)
  )))
}

test_that("covExact: a one-node grid that does not follow the modes keeps the fit's own step", {
  skip_on_cran()
  .m <- function() {
    ini({
      a <- 10
      eta.a ~ 1
      add.sd <- fix(1)
    })
    model({
      cp <- a + eta.a
      cp ~ add(add.sd)
    })
  }
  .d <- .covExactRi(c(8.5, 8.5, 11.5, 11.5))
  for (.cen in c("start", "prior")) {
    for (.fast in c(FALSE, TRUE)) {
      .f <- suppressWarnings(suppressMessages(nlmixr2(
        .m,
        .d,
        "agq",
        agqControl(nAGQ = 1, agqCenter = .cen, maxOuterIterations = 0L, covMethod = "r", print = 0L, fast = .fast)
      )))
      expect_false(isTRUE(.f$env$covRGrad))
      # the grid is frozen: 8 records of unit variance are all that inform `a`
      expect_equal(sqrt(diag(.f$cov))[["a"]], sqrt(1 / 8), tolerance = 1e-3)
    }
    expect_true(is.finite(.f$objf))
  }
  expect_match(.foceiExactCovControlSkip("agq", agqControl(nAGQ = 1, agqCenter = "prior")), "agqCenter")
})

test_that("covExact: the curvature of a prior is added exactly, however narrow it is", {
  skip_on_cran()
  .m <- function() {
    ini({
      a <- 100
      prior(a) ~ dcauchy(100, 0.01)
      eta.a ~ 1
      add.sd <- fix(1)
    })
    model({
      cp <- a + eta.a
      cp ~ add(add.sd)
    })
  }
  .d <- .covExactRi(c(98.5, 101.5))
  for (.fast in c(FALSE, TRUE)) {
    .f <- .covExactRiFit(.m, .d, fast = .fast)
    expect_true(isTRUE(.f$env$covRGrad))
    # data 2 / 1.5 (two subjects, variance 1 + 1 / 2), prior 2 / 0.01^2
    expect_equal(sqrt(diag(.f$cov))[["a"]], 1 / sqrt(2 / 1.5 + 2e4), tolerance = 1e-6)
    expect_equal(sqrt(diag(.f$cov))[["om.eta.a"]], 1 / sqrt(8 / 9), tolerance = 1e-4)
  }
})

test_that("covExact: the prior curvature matches the second derivative of each family's log density", {
  skip_on_cran()
  .mk <- function(prior) {
    eval(parse(
      text = sprintf(
        "function() {
         ini({
           a <- 0.5
           %s
           eta.a ~ 1
           add.sd <- fix(1)
         })
         model({
           cp <- a + eta.a
           cp ~ add(add.sd)
         })
       }",
        prior
      )
    ))
  }
  .d <- .covExactRi(0.5 + c(-1.5, 1.5, -0.5, 0.5))
  .info <- function(prior) solve(.covExactRiFit(.mk(prior), .d, fast = TRUE)$cov)
  .none <- .info("")
  for (.p in c(
    "lognormal(0, 1)",
    "gamma(3, 2)",
    "inv_gamma(3, 2)",
    "weibull(3, 1)",
    "frechet(2, 1)",
    "beta(3, 2)",
    "student_t(3, 0.3, 0.2)",
    "logistic(0.2, 0.3)",
    "gumbel(0.2, 0.3)",
    "exp_mod_normal(0, 0.3, 2)",
    "skew_normal(0, 0.3, 3)",
    "von_mises(0, 2)"
  )) {
    .f <- .covExactRiFit(.mk(paste0("prior(a) ~ ", .p)), .d, fast = TRUE)
    expect_true(isTRUE(.f$env$covRGrad))
    .u <- rxode2::assertRxUi(.mk(paste0("prior(a) ~ ", .p)))
    .g <- function(a) {
      rxode2::rxPriorLogDensity(.u, c(a = a, add.sd = 1), matrix(1, dimnames = list("eta.a", "eta.a")))$gradTheta[[1]]
    }
    .h <- 1e-5
    .d2 <- (8 * (.g(0.5 + .h) - .g(0.5 - .h)) - (.g(0.5 + 2 * .h) - .g(0.5 - 2 * .h))) / (12 * .h)
    expect_equal(solve(.f$cov)[1, 1] - .none[1, 1], -.d2, tolerance = 1e-5, info = .p)
  }
})

test_that("covExact: a singular full R says that the omega standard errors are missing", {
  skip_on_cran()
  .m <- function() {
    ini({
      a <- 10
      eta.slope ~ 1
      add.sd <- fix(1)
    })
    model({
      cp <- a + eta.slope * t
      cp ~ add(add.sd)
    })
  }
  # every record at time 0: the data hold nothing about the slope variance
  .d <- data.frame(ID = 1:4, TIME = 0, DV = c(8, 12, 9, 11))
  .w <- character(0)
  .f <- withCallingHandlers(
    suppressMessages(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(maxOuterIterations = 0L, covMethod = "r", print = 0L)
    )),
    warning = function(w) {
      .w <<- c(.w, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("no omega SEs", c(.w, .f$runInfo))))
  expect_identical(rownames(.f$cov), "a")
  expect_equal(sqrt(diag(.f$cov))[["a"]], 0.5, tolerance = 1e-4)
})

test_that("covExact: a deferred fit keeps the sweep's decline and the recompute's warnings", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  skip_if_not(.foceiSweepEngine())
  withr::local_options(list(nlmixr2est.outerHessianSweep = TRUE))
  .m <- character(0)
  .f <- withCallingHandlers(
    suppressWarnings(nlmixr2(
      .covExactOne,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, covMethod = "r", rxControl = rxode2::rxControl(method = "rk4"))
    )),
    message = function(m) {
      .m <<- c(.m, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(isTRUE(.f$env$covExactDeferred))
  expect_true(is.character(.f$env$declines$covSweep))
  expect_true(any(grepl("covariance R from the sweep: not used", .m)))
  # the C++ step's reliability warnings of the nested fit reach the caller
  local_mocked_bindings(nlmixr2 = function(...) {
    list(
      cov = diag(1),
      covMethod = "r",
      env = new.env(),
      runInfo = c("covariance step: atol/rtol increased for some difficult ODE solves", "unrelated")
    )
  })
  .r <- .foceiRecomputeCov(.f, "focei", foceiControl(covMethod = "r"))
  expect_identical(.r$covWarn, "covariance step: atol/rtol increased for some difficult ODE solves")
})

test_that("setCov() takes the exact route on a fit made without a covariance", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(...) {
    suppressWarnings(suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L), ...)
    )))
  }
  d <- .fit()
  full <- d$cov
  suppressMessages(setCov(d, "r,s"))
  theta <- d$cov
  for (f in list(.fit(covMethod = ""), .fit(covFull = FALSE))) {
    suppressWarnings(suppressMessages(setCov(f, "r,s (full)")))
    expect_equal(f$cov, full, tolerance = 1e-6)
    expect_true(isTRUE(f$env$covRGrad))
  }
  f <- .fit(covMethod = "")
  suppressWarnings(suppressMessages(setCov(f, "r,s")))
  expect_equal(f$cov, theta, tolerance = 1e-6)
  expect_true(isTRUE(f$env$covRGrad))
  # covRGrad / covRSource follow the installed covariance
  .source <- f$env$covRSource
  suppressWarnings(suppressMessages(setCov(f, "r (full)", control = rsControl(gillKcov = 11L))))
  expect_false(isTRUE(f$env$covRGrad))
  expect_false(identical(f$env$covRSource, "gradient"))
  suppressWarnings(suppressMessages(setCov(f, "r,s")))
  expect_true(isTRUE(f$env$covRGrad))
  expect_identical(f$env$covRSource, .source)
  # a copy cached with other options is not installed in place of the exact one
  suppressWarnings(suppressMessages(setCov(f, "r,s", control = rsControl(gillKcov = 11L))))
  expect_false(isTRUE(f$env$covRGrad))
  .stencil <- f$cov
  suppressWarnings(suppressMessages(setCov(f, "r,s (full)")))
  expect_equal(f$covList[["r,s"]], .stencil)
  suppressWarnings(suppressMessages(setCov(f, "r,s")))
  expect_true(isTRUE(f$env$covRGrad))
  expect_equal(f$cov, theta, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(f$cov, .stencil, tolerance = 1e-6)))
})

test_that("setCov() gives the warnings of its exact recompute", {
  .cov <- matrix(1, 1, 1, dimnames = list("tka", "tka"))
  local_mocked_bindings(
    .foceiExactCovSkip = function(...) NULL,
    .foceiExactCovRecompute = function(...) {
      list(
        cov = .cov,
        covMethod = "r (full)",
        what = "r",
        covWarn = c("gradient problems with covariance", "\"r\" not usable (a reason)"),
        extras = list(covRGrad = TRUE)
      )
    }
  )
  .env <- new.env(parent = emptyenv())
  .env$est <- "focei"
  .env$foceiControl <- foceiControl()
  .w <- .covSite(".setCovExact", capture_warnings(.r <- .setCovExact(NULL, .env, "r (full)", "r")))
  # (not the theta-only stage's rejection: the full covariance is the one asked for)
  expect_identical(.w, "gradient problems with covariance")
  expect_identical(.r$cov, .cov)
})

test_that("the data facts find a steady-state infusion at least as long as its interval", {
  .d <- function(...) {
    .foceiSsOverlapInfusion(.foceiEventFrame(data.frame(ID = 1, TIME = 0, EVID = 1, DV = NA, ...)))
  }
  expect_true(.d(AMT = 100, RATE = 5, II = 12, SS = 1))
  expect_true(.d(AMT = 100, DUR = 20, II = 12, SS = 1))
  expect_true(.d(AMT = 100, RATE = -2, II = 12, SS = 1))
  expect_false(.d(AMT = 100, RATE = 50, II = 12, SS = 1))
  expect_false(.d(AMT = 100, RATE = 5, II = 12, SS = 0))
  expect_false(.d(AMT = 100, II = 12, SS = 1))
  expect_false(.d(AMT = 0, RATE = 5, II = 0, SS = 1))
})

test_that("linCmt() with an overlapping steady-state infusion is exact only where rxode2lincmt is", {
  skip_on_cran()
  one.cmt <- function() {
    ini({
      tcl <- 1.1
      tv <- 3.4
      eta.cl ~ 0.09
      eta.v ~ 0.05
      prop.sd <- 0.15
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ prop(prop.sd)
    })
  }
  set.seed(1)
  d <- do.call(
    rbind,
    lapply(1:10, function(i) {
      t <- c(1, 4, 8, 11)
      cl <- exp(1.1 + rnorm(1, 0, 0.3))
      cp <- 100 / 20 / cl * (1 + rnorm(4, 0, 0.15)) * c(0.9, 1, 1.1, 1)
      data.frame(
        ID = i,
        TIME = c(0, t),
        EVID = c(1, 0, 0, 0, 0),
        AMT = c(100, 0, 0, 0, 0),
        RATE = c(5, 0, 0, 0, 0),
        II = c(12, 0, 0, 0, 0),
        SS = c(1, 0, 0, 0, 0),
        DV = c(0, cp)
      )
    })
  )
  has <- exists(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE)
  for (fast in c(FALSE, TRUE)) {
    said <- character()
    f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        one.cmt,
        d,
        "focei",
        foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L), maxOuterIterations = 0L, fast = fast)
      )),
      message = function(m) {
        said <<- c(said, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_identical(isTRUE(f$env$covRGrad), has)
    expect_identical(any(grepl("rxode2lincmt#58", said)), !has)
  }
})

test_that("linCmt() after a reset is exact only where rxode2lincmt is", {
  skip_on_cran()
  one.cmt <- function() {
    ini({
      tcl <- 1
      tv <- 3.4
      eta.cl ~ 0.1
      eta.v ~ 0.05
      prop.sd <- 0.15
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ prop(prop.sd)
    })
  }
  ode <- function() {
    ini({
      tcl <- 1
      tv <- 3.4
      eta.cl ~ 0.1
      eta.v ~ 0.05
      prop.sd <- 0.15
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(central) <- -cl / v * central
      cp <- central / v
      cp ~ prop(prop.sd)
    })
  }
  d <- do.call(
    rbind,
    lapply(1:12, function(i) {
      .k <- exp(1 + 0.3 * sin(i)) / exp(3.4 + 0.2 * cos(2 * i))
      .cp <- 100 / exp(3.4 + 0.2 * cos(2 * i)) * exp(-.k * c(1, 4, 8, 1, 4, 8))
      data.frame(
        ID = i,
        TIME = c(0, 1, 4, 8, 12, 13, 16, 20),
        EVID = c(1, 0, 0, 0, 4, 0, 0, 0),
        AMT = c(100, 0, 0, 0, 100, 0, 0, 0),
        CMT = 1,
        DV = c(0, .cp[1:3], 0, .cp[4:6]) * (1 + 0.15 * sin(7 * i + 1:8))
      )
    })
  )
  .fit <- function(model) {
    suppressWarnings(suppressMessages(nlmixr2(
      model,
      d,
      "focei",
      foceiControl(
        print = 0L,
        rxControl = rxode2::rxControl(cores = 1L, atol = 1e-10, rtol = 1e-10),
        maxOuterIterations = 0L
      )
    )))
  }
  f <- .fit(one.cmt)
  has <- exists(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE)
  expect_identical(isTRUE(f$env$covRGrad), has)
  if (!has) {
    expect_match(f$env$covExactNote, "a reset", fixed = TRUE)
  }
  # the ODE model's exact standard errors (the stencil is within 2 %)
  o <- .fit(ode)
  expect_true(isTRUE(o$env$covRGrad))
  expect_equal(sqrt(diag(f$cov)), sqrt(diag(o$cov)), tolerance = if (has) 1e-3 else 0.03)
})
