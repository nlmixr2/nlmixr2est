nmTest({
  # options(nlmixr2est.laplaceAdjointH = TRUE): the Laplace objective's inner Hessian H_i at the mode from ONE forward
  # solve of the first-order inner system z = (x, dx/deta) and ONE backward sweep of rxode2's seeded engine with a
  # single seed set (1 on the log-density) and the pair quadratures, in place of the second-order inner model
  # (fast = TRUE) or the finite-difference Hessian (the default).  The reference is the independent exact route:
  # the second-order inner model (`fast = TRUE`, option off).
  .skipH <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .gaussMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.2
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .poisMod <- function() {
    ini({
      tka <- 0.3
      tcl <- 1.2
      tv <- 3
      tb <- 0.2
      eta.cl ~ 0.2
      eta.b ~ 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      lam <- exp(tb + eta.b) * (1 + cp)
      y ~ dpois(lam)
    })
  }
  .poisData <- function() {
    set.seed(1)
    .n <- 8L
    .t <- c(0.5, 1, 2, 4, 8, 12, 24)
    .d <- rbind(
      data.frame(ID = seq_len(.n), TIME = 0, DV = 0, AMT = 320, EVID = 1L, CMT = 1L),
      data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), DV = 0, AMT = 0, EVID = 0L, CMT = 2L)
    )
    .d$DV[.d$EVID == 0L] <- rpois(sum(.d$EVID == 0L), 2)
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d[.d$ID %in% 1:6, ]
  }
  .ctl <- function(..., iter = 0L) {
    laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = iter,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10),
      ...
    )
  }
  # one EBE-only fit (the objective at the starting values); the option is set for the call only
  .fit <- function(mod, dat, on, ...) {
    .o <- options(nlmixr2est.laplaceAdjointH = if (on) TRUE else NULL)
    on.exit(options(.o))
    suppressMessages(suppressWarnings(nlmixr2(mod, dat, "laplace", .ctl(...))))
  }
  # H_i of every subject agrees with the exact second-order model's, and the sweep (not the earlier routes) made it
  .expectSweep <- function(mod, dat, tolObj = 1e-5, tolH = 1e-4, ...) {
    .ex <- .fit(mod, dat, FALSE, fast = TRUE, ...)
    .sw <- .fit(mod, dat, TRUE, ...)
    expect_equal(.ex$env$nLapObjH, 0L)
    expect_gt(.sw$env$nLapObjH, 0L)
    expect_equal(.sw$env$nLapObjHFallback, 0L)
    expect_gt(.sw$env$nLapObjHSweeps, 0L)
    expect_equal(.sw$objf, .ex$objf, tolerance = tolObj)
    for (.i in seq_along(.ex$env$phiH)) {
      expect_equal(unname(.sw$env$phiH[[.i]]), unname(.ex$env$phiH[[.i]]), tolerance = tolH)
    }
    # and the sweep is closer to the exact Hessian than the default finite difference is
    .fd <- .fit(mod, dat, FALSE, ...)
    expect_lt(abs(.sw$objf - .ex$objf), abs(.fd$objf - .ex$objf))
    invisible(.sw)
  }

  test_that("the objective's inner Hessian from one sweep is the exact one (Gaussian endpoint, q = 3)", {
    .skipH()
    .expectSweep(.gaussMod, .theo())
  })

  test_that("the objective's inner Hessian from one sweep is the exact one (count endpoint, q = 2)", {
    .skipH()
    .expectSweep(.poisMod, .poisData())
  })

  test_that("a fit with the option off never takes the sweep and is not changed by it", {
    .skipH()
    .a <- .fit(.gaussMod, .theo(), FALSE)
    .b <- .fit(.gaussMod, .theo(), FALSE)
    expect_equal(.a$env$nLapObjH, 0L)
    expect_equal(.a$env$nLapObjHSweeps, 0L)
    expect_identical(.a$objf, .b$objf)
  })

  test_that("the sweep serves every evaluation of a fit, warm starts included, and finds the same optimum", {
    .skipH()
    .off <- .fit(.gaussMod, .theo(), FALSE, iter = 40L)
    .on <- .fit(.gaussMod, .theo(), TRUE, iter = 40L)
    expect_gt(.on$env$nLapObjHSweeps, 2L)
    expect_equal(.on$env$nLapObjH, .on$env$nLapObjHSweeps * length(unique(.theo()$ID)))
    expect_gt(.on$env$nLapObjHSeed, 0L)
    expect_equal(.on$objf, .off$objf, tolerance = 1e-3)
  })

  test_that("an adjoint-gradient fit reads the sweep's Hessians from the store (none recomputed) and keeps its optimum", {
    .skipH()
    .ref <- .fit(.gaussMod, .theo(), FALSE, fast = TRUE, adjointGrad = TRUE, iter = 30L)
    .on <- .fit(.gaussMod, .theo(), TRUE, fast = TRUE, adjointGrad = TRUE, iter = 30L)
    expect_gt(.on$env$nAdjSeeded, 0L)
    expect_gt(.on$env$nLapObjH, 0L)
    expect_equal(.on$env$nLapHRecalc, 0L)
    expect_equal(.on$objf, .ref$objf, tolerance = 1e-5)
  })

  test_that("a solver the engine cannot reverse keeps the objective's own Hessian, said once", {
    .skipH()
    .o <- options(nlmixr2est.laplaceAdjointH = TRUE)
    on.exit(options(.o))
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.gaussMod, .theo(), "laplace", laplaceControl(
        print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(method = "lsoda", atol = 1e-8, rtol = 1e-8)
      ))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(.f$env$nLapObjH, 0L)
    expect_true(any(grepl("laplaceAdjointH", .msg, fixed = TRUE)))
  })
})
