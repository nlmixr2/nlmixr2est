nmTest({
  # The Laplace sweep Hessian of logitNorm() / probitNorm() endpoints whose predictions are close to a bound (#2337).
  # The generated models need the transform's third and fourth derivatives: an rxode2 without rxTBSd3() takes them as
  # forward differences with a fixed step (about 6e-6), an error that grows as 1 / distance.
  # Reference: helper-laplace-sweep-probe.R; every test asserts that the sweep ran.
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .exact <- grepl("rxTBSd3", rxode2::rxFromSE("Derivative(rxTBSd2(a, b, c, d, f), a)"), fixed = TRUE)
  skip_if_not(.exact, "rxode2 has no exact third derivative of the transform")
  skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))

  # predictions on (0, 1), of the order of `dist` from the bound at `side`
  .m <- function(err, side, dist) {
    f <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.5
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- .pred
        .err
      })
    }
    .pred <- if (side == "low") bquote(.(dist) * center / v / 5) else bquote(1 - .(dist) * center / v / 5)
    body(f) <- eval(substitute(substitute(b, list(.pred = .pred, .err = err)), list(b = body(f))))
    f
  }
  # theo_sd on the same scale; `cens` censors (M3) the observations nearest to the bound
  .d <- function(side, dist, cens = FALSE) {
    d <- nlmixr2data::theo_sd
    d <- d[d$EVID != 0 | (d$TIME > 0 & d$DV > 0), ]
    .obs <- d$EVID == 0
    .y <- d$DV
    if (cens) {
      .low <- .obs & .y < 2.5
      .y[.low] <- 2.5
      d$CENS <- ifelse(.low, if (side == "low") 1L else -1L, 0L)
    }
    .y <- dist * .y / 5
    d$DV <- ifelse(.obs, if (side == "low") .y else 1 - .y, 0)
    d
  }
  .ok <- function(r, tol) {
    expect_true(is.matrix(r$h) && all(is.finite(r$h)))
    expect_gte(r$n, 1L)
    expect_lt(.lapSweepRel(r$h, r$fd), tol)
  }

  test_that("Laplace sweep Hessian: logitNorm() predictions 1e-4 and 1e-5 from a bound", {
    .err <- quote(cp ~ logitNorm(add.sd, 0, 1))
    .lo <- .lapSweepProbe(.m(.err, "low", 1e-4), .d("low", 1e-4))
    .ok(.lo, 1e-6)
    .hi <- .lapSweepProbe(.m(.err, "high", 1e-5), .d("high", 1e-5))
    .ok(.hi, 1e-6)
    # logit(p) is log(p) next to the bound: moving closer only shifts prediction and data together
    expect_equal(.hi$h, .lo$h, tolerance = 1e-3)
  })

  test_that("Laplace sweep Hessian: probitNorm() predictions 1e-5 from a bound", {
    .err <- quote(cp ~ probitNorm(add.sd, 0, 1))
    .ok(.lapSweepProbe(.m(.err, "low", 1e-5), .d("low", 1e-5)), 1e-6)
  })

  test_that("Laplace sweep Hessian: the exact gradient near a bound is the objective's", {
    .err <- quote(cp ~ logitNorm(add.sd, 0, 1))
    .ok(.lapSweepProbe(.m(.err, "low", 1e-5), .d("low", 1e-5), ref = "objective"), 1e-4)
  })

  test_that("Laplace sweep Hessian: censored logitNorm() rows 1e-4 from a bound", {
    .err <- quote(cp ~ logitNorm(add.sd, 0, 1))
    # (a censored reference gradient is noisy below a step of 3e-3)
    .ok(.lapSweepProbe(.m(.err, "low", 1e-4), .d("low", 1e-4, cens = TRUE), step = 3e-3), 1e-4)
  })
})
