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

test_that("a model whose exact routes decline at run time ends the exact recompute at once and keeps the stencil (dosing lag)", {
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  lagMod <- function() {
    ini({
      ltlag <- log(0.2)
      lka <- log(1.15)
      lcl <- log(0.135)
      lv <- log(8)
      prop.err <- 0.15
      add.err <- 0.6
      eta.tlag ~ 0.5
      eta.ka ~ 0.5
      eta.cl ~ 0.1
      eta.v ~ 0.1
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
  d <- d[d$id %in% unique(d$id)[1:12], ]
  fe <- suppressWarnings(suppressMessages(nlmixr2(
    lagMod,
    d,
    "focei",
    foceiControl(print = 0L, rxControl = rxode2::rxControl(cores = 1L))
  )))
  expect_false(isTRUE(fe$env$covRGrad))
  expect_true(is.character(fe$env$covExactNote))
  expect_match(fe$covMethod, "full")
  expect_true(all(is.finite(sqrt(diag(fe$cov)))))
  # the exact-only option does not leak out of the recompute
  expect_null(getOption("nlmixr2est.covExactOnly"))
})
