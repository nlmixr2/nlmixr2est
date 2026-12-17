nmTest({
  # The inner search stops on the Newton decrement, not on a small step (#2110).  An inner search stopped short of the
  # mode (here: two n1qn1 iterations from a far start) gives an objective that depends on where it started; the
  # decrement search finishes it, so the objective at fixed estimates matches the fully converged one.
  test_that("an unfinished inner search is finished on its Newton decrement", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .w <- nlmixr2data::warfarin
    .w <- .w[.w$dvid == "cp", ]
    .d <- data.frame(ID = .w$id, TIME = .w$time, AMT = .w$amt, DV = .w$dv, EVID = .w$evid)
    .mod <- function() {
      ini({
        tka <- -0.465; tcl <- -2.374; tv <- 1.996; tq <- -2.5175; tvp <- 3.373
        eta.cl ~ 0.38; eta.v ~ 0.023
        add.sd <- 0.7; prop.sd <- 0.043
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); q <- exp(tq); vp <- exp(tvp)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .em <- matrix(c(-0.8, 0.25), length(unique(.d$ID)), 2, byrow = TRUE)
    .run <- function(est, ...) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        est,
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          ...
        )
      )))
      list(objf = .f$objf, n = .f$env$nEtaDecrement, eta = as.matrix(.f$eta[, -1]))
    }
    for (.est in c("focei", "foce")) {
      .ref <- .run(.est)
      .on <- .run(.est, maxInnerIterations = 2L, etaMat = .em, innerOpt = "n1qn1")
      .off <- .run(.est, maxInnerIterations = 2L, etaMat = .em, innerOpt = "n1qn1", etaDecrementTol = Inf)
      expect_gt(.on$n[["moved"]], 0L)
      expect_identical(.off$n[["moved"]], 0L)
      # 16 (focei) and 25 (foce) units apart without the rule
      expect_gt(abs(.off$objf - .ref$objf), 1)
      expect_lt(abs(.on$objf - .ref$objf), 0.005)
      # the modes themselves, not only the objective
      expect_lt(max(abs(.on$eta - .ref$eta)), 1e-3)
      expect_gt(max(abs(.off$eta - .ref$eta)), 0.1)
    }
    # foce+ takes the truncated score's root as its mode: no search
    expect_identical(
      .run("foce", foce = "foce+", maxInnerIterations = 2L, etaMat = .em, innerOpt = "n1qn1")$n[["moved"]],
      0L
    )
  })

  test_that("an unfinished Laplace inner search is finished on its Newton decrement", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .w <- nlmixr2data::warfarin
    .w <- .w[.w$dvid == "cp", ]
    .d <- data.frame(ID = .w$id, TIME = .w$time, AMT = .w$amt, DV = .w$dv, EVID = .w$evid)
    .mod <- function() {
      ini({
        tka <- -0.465; tcl <- -2.374; tv <- 1.996; tq <- -2.5175; tvp <- 3.373
        eta.cl ~ 0.38; eta.v ~ 0.023
        lsd <- log(0.7)
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); q <- exp(tq); vp <- exp(tvp)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        ll(err) ~ -0.5 * log(2 * pi) - lsd - 0.5 * ((DV - cp) / exp(lsd))^2
      })
    }
    .em <- matrix(c(-0.8, 0.25), length(unique(.d$ID)), 2, byrow = TRUE)
    .run <- function(...) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          ...
        )
      )))
      list(objf = .f$objf, n = .f$env$nEtaDecrement, eta = as.matrix(.f$eta[, -1]))
    }
    .ref <- .run()
    .on <- .run(maxInnerIterations = 2L, etaMat = .em)
    .off <- .run(maxInnerIterations = 2L, etaMat = .em, etaDecrementTol = Inf)
    expect_gt(.on$n[["moved"]], 0L)
    # 38 units apart without the rule
    expect_gt(abs(.off$objf - .ref$objf), 1)
    expect_lt(abs(.on$objf - .ref$objf), 0.005)
    expect_identical(.off$n[["moved"]], 0L)
    expect_lt(max(abs(.on$eta - .ref$eta)), 1e-3)
    expect_gt(max(abs(.off$eta - .ref$eta)), 0.1)
  })

  test_that("etaDecrementTol is a control option", {
    expect_equal(foceiControl()$etaDecrementTol, 1e-6)
    expect_equal(foceiControl(sigdig = 5)$etaDecrementTol, 1e-10)
    expect_equal(foceiControl(etaDecrementTol = Inf)$etaDecrementTol, Inf)
    expect_error(foceiControl(etaDecrementTol = -1))
  })
})
