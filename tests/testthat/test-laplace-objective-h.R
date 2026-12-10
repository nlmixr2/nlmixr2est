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

  test_that("one objective evaluation costs one second-order solve and few inner solves per subject", {
    .skipH()
    # solves of n objectives, each after a gradient and a small step in theta, as an optimizer takes them
    .solves <- function(n) {
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        for (i in seq_len(n)) {
          .p <- par * (1 + 0.002 * i)
          fn(.p)
          gr(.p)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      .fit(.gaussMod, .theo(), FALSE, fast = TRUE, adjointGrad = TRUE, iter = 9L,
           outerOpt = .hook)$env$nInnerSolves
    }
    .d <- (.solves(5L) - .solves(1L)) / (4 * length(unique(.theo()$ID)))
    expect_equal(.d[["hess2"]], 1)
    expect_lte(.d[["inner"]], 4)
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
      suppressWarnings(nlmixr2(
        .gaussMod,
        .theo(),
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          rxControl = rxode2::rxControl(method = "lsoda", atol = 1e-8, rtol = 1e-8)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(.f$env$nLapObjH, 0L)
    expect_true(any(grepl("laplaceAdjointH", .msg, fixed = TRUE)))
  })

  # an eta in a bioavailability, lag, rate or duration: the engine forms the pair rows of these doses, so the sweep
  # serves them; the reference is again the second-order inner model (`fast = TRUE`) at tight tolerances
  .doseMod <- function(mods, extra = "", ini = "", etas = "", cmt = "depot") {
    .src <- c(
      "ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.2; eta.v ~ 0.1; add.sd <- 0.7",
      paste0(ini, etas, "})"),
      "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      mods,
      "d/dt(depot) <- -ka * depot",
      "d/dt(center) <- ka * depot - cl / v * center",
      "cp <- center / v",
      "cp ~ add(add.sd)",
      paste0(extra, "})")
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  .doseData <- function(rate = 0, ss = FALSE, n = 6L) {
    set.seed(11)
    # (observation times away from where a modeled lag, duration or rate moves a record past them: a smooth objective)
    .t <- if (ss) c(1, 2, 4, 8, 11) else c(0.3, 0.7, 1.2, 3.6, 12, 16, 24)
    .d <- do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        .mu <- 3 * (exp(-0.1 * .t) - exp(-1 * .t)) * exp(rnorm(1, 0, 0.2))
        rbind(
          data.frame(
            ID = i,
            TIME = 0,
            EVID = 1L,
            AMT = 100,
            RATE = rate,
            II = if (ss) 12 else 0,
            SS = as.integer(ss),
            CMT = "depot",
            DV = NA_real_
          ),
          data.frame(
            ID = i,
            TIME = .t,
            EVID = 0L,
            AMT = 0,
            RATE = 0,
            II = 0,
            SS = 0L,
            CMT = "cp",
            DV = pmax(.mu + rnorm(length(.t), 0, 0.3), 0.05)
          )
        )
      })
    )
    if (!ss) {
      .d$II <- .d$SS <- NULL
    }
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .doseCases <- function() {
    list(
      f = list(
        .doseMod("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", ini = "tf <- 0.4;", etas = "eta.f ~ 0.05"),
        .doseData()
      ),
      alag = list(
        .doseMod("alag(depot) <- exp(tlag + eta.lag)", ini = "tlag <- -2.5;", etas = "eta.lag ~ 0.05"),
        .doseData()
      ),
      rate = list(
        .doseMod("rate(depot) <- exp(trate + eta.r)", ini = "trate <- 2.66;", etas = "eta.r ~ 0.05"),
        .doseData(-1)
      ),
      dur = list(
        .doseMod("dur(depot) <- exp(tdur + eta.d)", ini = "tdur <- 0.79;", etas = "eta.d ~ 0.05"),
        .doseData(-2)
      ),
      ssF = list(
        .doseMod("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", ini = "tf <- 0.4;", etas = "eta.f ~ 0.05"),
        .doseData(ss = TRUE)
      )
    )
  }
  # H_i of every subject against the second-order model (tight), objective on against off (default tolerance),
  # the counters, and the same result on 1 and 4 threads
  .expectDoseCase <- function(mod, dat, tolH = 1e-6) {
    .tight <- function(on, ...) {
      .o <- options(nlmixr2est.laplaceAdjointH = if (on) TRUE else NULL)
      on.exit(options(.o))
      suppressMessages(suppressWarnings(nlmixr2(
        mod,
        dat,
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          sigdig = 8,
          ...,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
        )
      )))
    }
    .ex <- .tight(FALSE, fast = TRUE)
    .sw <- .tight(TRUE)
    expect_equal(.ex$env$nLapObjH, 0L)
    expect_gt(.sw$env$nLapObjH, 0L)
    expect_gt(.sw$env$nLapObjHSweeps, 0L)
    expect_equal(.sw$env$nLapObjHFallback, 0L)
    for (.i in seq_along(.ex$env$phiH)) {
      expect_lt(max(abs(.sw$env$phiH[[.i]] - .ex$env$phiH[[.i]])) / max(abs(.ex$env$phiH[[.i]])), tolH)
    }
    # default tolerance, option on against off
    .dflt <- function(on) {
      .o <- options(nlmixr2est.laplaceAdjointH = if (on) TRUE else NULL)
      on.exit(options(.o))
      suppressMessages(suppressWarnings(nlmixr2(
        mod,
        dat,
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          fast = TRUE
        )
      )))
    }
    .on <- .dflt(TRUE)
    .off <- .dflt(FALSE)
    expect_gt(.on$env$nLapObjH, 0L)
    expect_equal(.on$env$nLapObjHFallback, 0L)
    expect_lt(abs(.on$objf - .off$objf) / abs(.off$objf), 1e-5)
    # 1 and 4 threads
    .o <- options(nlmixr2est.laplaceAdjointH = TRUE)
    on.exit(options(.o))
    .t4 <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      dat,
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        sigdig = 8,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = 4L)
      )
    )))
    expect_gt(.t4$env$nLapObjH, 0L)
    expect_identical(.t4$objf, .sw$objf)
    expect_identical(.t4$env$phiH, .sw$env$phiH)
    invisible(.sw)
  }

  test_that("an eta in a bioavailability, lag, rate or duration, and in a steady-state bolus bioavailability, is served by the sweep", {
    .skipH()
    for (.c in .doseCases()) {
      .expectDoseCase(.c[[1]], .c[[2]])
    }
  })

  test_that("an eta in a bioavailability with two endpoints is served by the sweep", {
    .skipH()
    .m <- .doseMod(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f)))",
      extra = "e <- exp(te) * (1 - 0.5 * cp / (1 + cp)); e ~ add(add.e) | pd; ",
      ini = "tf <- 0.4; te <- 1; add.e <- 0.3;",
      etas = "eta.f ~ 0.05"
    )
    .d <- .doseData()
    .e <- .d[.d$EVID == 0, ]
    .e$CMT <- "pd"
    set.seed(2)
    .e$DV <- pmax(2.7 - 0.5 * .e$DV + rnorm(nrow(.e), 0, 0.3), 0.05)
    .d <- rbind(.d, .e)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .expectDoseCase(.m, .d)
  })

  test_that("an eta in a dosing modifier with steady-state infusions or multiply records keeps the objective's own Hessian, by name", {
    .skipH()
    .m <- .doseMod("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", ini = "tf <- 0.4;", etas = "eta.f ~ 0.05")
    .d <- .doseData(30, ss = TRUE)
    .o <- options(nlmixr2est.laplaceAdjointH = TRUE)
    on.exit(options(.o))
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.m, .d, "laplace", .ctl())),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(.f$env$nLapObjH, 0L)
    expect_true(any(grepl(
      "laplaceAdjointH: an eta in a bioavailability, lag, rate or duration is not covered",
      .msg,
      fixed = TRUE
    )))
  })
})
