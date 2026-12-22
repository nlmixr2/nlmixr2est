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
  expect_identical(fe$env$covRSource, if (isTRUE(fe$env$covRSweep)) "sweep" else "gradient")
  # the old behaviour: covExact = FALSE keeps the stencil
  ff <- .fit(covExact = FALSE)
  expect_false(isTRUE(ff$env$covRGrad))
  # same estimates; the two covariances agree to the stencil's error (omega entries about 1-5 %)
  expect_equal(fe$objf, ff$objf)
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
