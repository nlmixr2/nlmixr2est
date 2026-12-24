# Phase 3b.5/3b.6: the linCmt() sensitivity carry through real fits --
# steady-state rows, data-aware fallbacks (evid=2, linear interpolation), the runtime
# constant-theta fast path, CWRES inheritance and fast=TRUE.  The reference
# comparison and the config sweep are in test-focei-lincmt-carry-fit.R;
# shared fixtures in helper-lincmt-carry.R.
#
# Slow batch (real FOCEi fits) -- see .slowBatches in tests/testthat.R.
# Everything here needs an rxode2 with the carry sentinels and skips
# cleanly on a released rxode2 without them.

.carryInnerTxt <- function(fit) {
  paste(rxode2::rxNorm(fit$env$innerModel), collapse = "\n")
}

test_that("steady-state rows keep the carry: ODE objective, gradient of the objective", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  mod <- function(lin) {
    fun <- eval(parse(
      text = paste(
        "function() {",
        "  ini({ tcl <- -1; tv <- 1.5; wcl <- 0.75; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.3 })",
        "  model({",
        "    cl <- exp(tcl + eta.cl + wcl * log(wt / 70))",
        "    v <- exp(tv + eta.v)",
        if (lin) "    cp <- linCmt()" else "    d/dt(central) <- -cl / v * central\n    cp <- central / v",
        "    cp ~ add(add.sd)",
        "  })",
        "}",
        sep = "\n"
      )
    ))
    rxode2::rxode2(fun)
  }
  tobs <- c(0.5, 2, 4.3, 8, 11.5, 15, 24)
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      data.frame(
        id = i,
        time = c(0, tobs),
        evid = c(1, 0 * tobs),
        amt = c(100, 0 * tobs),
        ii = c(12, 0 * tobs),
        ss = c(1, 0 * tobs),
        dv = c(0, 20 * exp(-0.08 * tobs) * (1 + 0.05 * i)),
        wt = 60 + 6 * i + c(0, tobs)
      )
    })
  )
  # the same records with the classic event id instead of the ss column
  cls <- d[, setdiff(names(d), "ss")]
  cls$evid[cls$evid == 1] <- 110
  tight <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-12)
  fit <- function(m, data, theta = NULL) {
    if (!is.null(theta)) {
      m <- rxode2::ini(m, tcl = theta[1], tv = theta[2], wcl = theta[3])
    }
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      m,
      data,
      est = "focei",
      control = nlmixr2est::foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        outerOpt = "nlminb",
        sigdig = 8,
        maxOuterIterations = 0L,
        maxInnerIterations = 500L,
        rxControl = tight
      )
    )))
  }
  p0 <- c(-1, 1.5, 0.75)
  lin <- mod(TRUE)
  ode <- mod(FALSE)
  for (data in list(d, cls)) {
    f <- fit(lin, data)
    if (!.rxFoceiLinCmtCarrySsPartCapable()) {
      # an rxode2lincmt without which1 = -15
      expect_identical(f$foceiControl$linCmtSensCarry, "none")
      next
    }
    expect_identical(f$foceiControl$linCmtSensCarry, "auto")
    expect_equal(f$objective, fit(ode, data)$objective, tolerance = 1e-6)
    g <- .foceiGradDirect(f)
    if (.rxFoceiLinCmtCarrySsCapable()) {
      fd <- vapply(
        1:3,
        function(j) {
          h <- replace(numeric(3), j, 1e-4)
          (fit(lin, data, p0 + h)$objective - fit(lin, data, p0 - h)$objective) / 2e-4
        },
        numeric(1)
      )
      expect_equal(unname(g[1:3]), fd, tolerance = 1e-3)
    } else {
      expect_false(is.numeric(g) && all(is.finite(g[1:3])))
    }
  }
})

test_that("a steady state after other records, weight on CL and V: ODE objective and gradient", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not(.rxFoceiLinCmtCarrySsPartCapable())
  mod <- function(lin) {
    eval(parse(
      text = paste(
        "function() {",
        "  ini({ tcl <- -0.1; tv <- 2.3; wcl <- 0.75; wv <- 0.9; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.7 })",
        "  model({",
        "    cl <- exp(tcl + eta.cl + wcl * log(wt / 70))",
        "    v <- exp(tv + eta.v + wv * log(wt / 70))",
        "    q <- 1.1; v2 <- 6",
        if (lin) {
          "    cp <- linCmt()"
        } else {
          paste(
            "    d/dt(central) <- -(cl + q) / v * central + q / v2 * p1",
            "    d/dt(p1) <- q / v * central - q / v2 * p1",
            "    cp <- central / v",
            sep = "\n"
          )
        },
        "    cp ~ add(add.sd)",
        "  })",
        "}",
        sep = "\n"
      )
    ))
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  for (ss in 1:2) {
    d <- do.call(
      rbind,
      lapply(1:4, function(i) {
        x <- data.frame(
          id = i,
          time = c(0, 4, tobs),
          evid = c(1, 1, 0 * tobs),
          amt = c(60, 100, 0 * tobs),
          ii = c(0, 12, 0 * tobs),
          ss = c(0, ss, 0 * tobs),
          dv = c(0, 0, 8 * exp(-0.08 * tobs) * (1 + 0.05 * i))
        )
        x$wt <- (60 + 6 * i) * (1 + 0.012 * x$time)
        x[order(x$time), ]
      })
    )
    fit <- function(lin) {
      suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
        mod(lin),
        d,
        est = "focei",
        control = nlmixr2est::foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          outerOpt = "nlminb",
          sigdig = 8,
          maxOuterIterations = 0L,
          maxInnerIterations = 500L,
          rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-12)
        )
      )))
    }
    f <- fit(TRUE)
    if (!.rxFoceiLinCmtCarrySsServed(d)) {
      # an rxode2 that clears the calculated variables at a steady-state dose
      expect_identical(f$foceiControl$linCmtSensCarry, "none")
      next
    }
    o <- fit(FALSE)
    expect_equal(f$objective, o$objective, tolerance = 1e-7)
    expect_equal(.foceiGradDirect(f), .foceiGradDirect(o), tolerance = 1e-6)
  }
})

test_that("a steady state as the first record, weight changing at the next: ODE objective", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  mod <- function(lin) {
    eval(parse(
      text = paste(
        "function() {",
        "  ini({ tcl <- -0.1; tv <- 2.3; wcl <- 0.75; wv <- 0.9; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.7 })",
        "  model({",
        "    cl <- exp(tcl + eta.cl + wcl * log(wt / 70))",
        "    v <- exp(tv + eta.v + wv * log(wt / 70))",
        if (lin) "    cp <- linCmt()" else "    d/dt(central) <- -cl / v * central\n    cp <- central / v",
        "    cp ~ add(add.sd)",
        "  })",
        "}",
        sep = "\n"
      )
    ))
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  # weight up after the dose record, and one that is back at the last records:
  # under midpoint the intervals around the later steady state have one mean
  dat <- function(second) {
    do.call(
      rbind,
      lapply(1:4, function(i) {
        x <- data.frame(
          id = i,
          time = c(0, tobs),
          evid = c(1, 0 * tobs),
          amt = c(100, 0 * tobs),
          ii = c(12, 0 * tobs),
          ss = c(1, 0 * tobs),
          dv = c(0, 12 * exp(-0.09 * tobs) * (1 + 0.05 * i))
        )
        x$wt <- (60 + 3 * i) * ifelse(x$time > 0, 1.25, 1)
        if (second) {
          x$wt <- 60 + 3 * i
          y <- x[1, ]
          y$time <- 4
          y$wt <- 1.5 * y$wt
          x <- rbind(x, y)
        }
        x[order(x$time), ]
      })
    )
  }
  fit <- function(lin, d, interp) {
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      mod(lin),
      d,
      est = "focei",
      control = nlmixr2est::foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        outerOpt = "nlminb",
        sigdig = 8,
        maxOuterIterations = 0L,
        maxInnerIterations = 500L,
        rxControl = rxode2::rxControl(
          atol = 1e-12,
          rtol = 1e-12,
          ssAtol = 1e-12,
          ssRtol = 1e-12,
          covsInterpolation = interp
        )
      )
    )))
  }
  for (second in c(FALSE, TRUE)) {
    d <- dat(second)
    for (interp in c("locf", "nocb", "midpoint")) {
      f <- fit(TRUE, d, interp)
      if (!.rxFoceiLinCmtCarrySsPartCapable()) {
        expect_identical(f$foceiControl$linCmtSensCarry, "none")
        expect_true(any(grepl("objective is approximate", unlist(f$runInfo), fixed = TRUE)))
        # its etas are differenced: the ODE model's objective all the same
        expect_equal(f$objective, fit(FALSE, d, interp)$objective, tolerance = 1e-5, label = paste(interp, second))
        next
      }
      expect_equal(f$objective, fit(FALSE, d, interp)$objective, tolerance = 1e-7, label = paste(interp, second))
    }
    expect_error(fit(TRUE, d, "linear"), "linear")
  }
})

test_that("alag() with a covariate that changes at a later dose: objective and etas of the ODE model", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable() && .rxFoceiLinCmtCarryJumpCapable())
  # rxode2 changes the covariates at the dose's own time, in a hidden record
  # (EVID 8) ahead of the lagged dose, which every record walk has to evaluate
  mod <- function(lin) {
    eval(parse(
      text = paste(
        "function() {",
        "  ini({ tcl <- -0.1; tv <- 2.3; tlag <- -0.7; eta.cl ~ 0.1; eta.lag ~ 0.08; add.sd <- 0.7 })",
        "  model({",
        "    ka <- 1.3",
        "    cl <- exp(tcl + eta.cl + 0.75 * log(wt / 70))",
        "    v <- exp(tv)",
        if (lin) {
          "    cp <- linCmt(ka, cl, v)"
        } else {
          "    d/dt(depot) <- -ka * depot\n    d/dt(central) <- ka * depot - cl / v * central\n    cp <- central / v"
        },
        "    alag(depot) <- exp(tlag + eta.lag)",
        "    cp ~ add(add.sd)",
        "  })",
        "}",
        sep = "\n"
      )
    ))
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  dat <- function(ss, every, classic) {
    do.call(
      rbind,
      lapply(1:4, function(i) {
        x <- data.frame(
          id = i,
          time = c(0, 4, tobs),
          evid = c(1, 1, 0 * tobs),
          amt = c(60, 100, 0 * tobs),
          ii = c(0, if (ss) 12 else 0, 0 * tobs),
          ss = c(0, ss, 0 * tobs),
          dv = c(0, 0, 8 * exp(-0.09 * tobs) * (1 + 0.05 * i))
        )
        x$wt <- (60 + 3 * i) * if (every) 1 + 0.02 * x$time else ifelse(x$time >= 4, 1.4, 1)
        if (classic) {
          x$evid <- ifelse(x$evid == 0, 0, ifelse(x$ss == 2, 120, 101))
          x$ss <- NULL
        }
        x[order(x$time), ]
      })
    )
  }
  fit <- function(lin, d, interp) {
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      mod(lin),
      d,
      est = "focei",
      control = nlmixr2est::foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        sigdig = 8,
        maxOuterIterations = 0L,
        maxInnerIterations = 500L,
        rxControl = rxode2::rxControl(
          atol = 1e-12,
          rtol = 1e-12,
          ssAtol = 1e-12,
          ssRtol = 1e-12,
          covsInterpolation = interp
        )
      )
    )))
  }
  cases <- list(
    list(0, FALSE, FALSE, "locf"),
    list(0, TRUE, FALSE, "locf"),
    list(0, FALSE, FALSE, "midpoint"),
    list(2, FALSE, FALSE, "locf"),
    list(2, TRUE, TRUE, "locf")
  )
  for (case in cases) {
    d <- dat(case[[1]], case[[2]], case[[3]])
    f <- fit(TRUE, d, case[[4]])
    o <- fit(FALSE, d, case[[4]])
    lab <- paste(unlist(case), collapse = " ")
    expect_equal(f$objective, o$objective, tolerance = 1e-7, label = lab)
    expect_equal(f$eta$eta.lag, o$eta$eta.lag, tolerance = 1e-4, label = lab)
    expect_false(any(grepl("approximate", unlist(f$runInfo), fixed = TRUE)))
  }
})

test_that("the steady-state read is only in the model of data with a steady state", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not(.rxFoceiLinCmtCarrySsPartCapable() && .rxFoceiLinCmtIntervalCovs())
  d <- .carryFitDat(2L)
  d$dv <- ifelse(d$evid == 0, 3, 0)
  s <- d
  s$ii <- ifelse(s$evid == 1, 12, 0)
  s$ss <- as.integer(s$evid == 1)
  ctl <- .carryFitCtl("auto")
  ctl$rxControl$covsInterpolation <- 1L
  txt <- function(data) {
    .carryInnerTxt(suppressWarnings(suppressMessages(
      nlmixr2est::nlmixr2(.carryModCov, data, est = "focei", control = ctl)
    )))
  }
  none <- txt(d)
  expect_true(grepl("rx_lcCarryAdv_", none, fixed = TRUE))
  expect_false(grepl(",-15,", none, fixed = TRUE))
  expect_true(grepl(",-15,", txt(s), fixed = TRUE))
})

test_that("evid=2 rows fall back to the standard gradient with a runInfo note", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  d <- data.frame(
    id = 1,
    time = c(0, 3, 5, 7, 15, 24, 30),
    amt = c(100, 0, 0, 100, 0, 100, 0),
    evid = c(1, 0, 2, 1, 0, 1, 0),
    cmt = 1
  )
  d$wt <- ifelse(d$time < 20, 70, 85)
  d$dv <- c(0, 3.2, 0, 0, 2.5, 0, 2.2)
  fit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = .carryFitCtl("auto"))
  ))
  expect_identical(fit$foceiControl$linCmtSensCarry, "none")
  expect_true(any(grepl("carry gradient off", unlist(fit$runInfo))))
  expect_false(grepl("rx_lcCarry", .carryInnerTxt(fit)))
  # without the carry the etas are differenced: the ODE model's objective
  ode <- suppressMessages(rxode2::linToOde(rxode2::assertRxUi(.carryModCov)))
  ofit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(ode, d, est = "focei", control = .carryFitCtl("auto"))
  ))
  expect_equal(fit$objective, ofit$objective, tolerance = 1e-4)
})

test_that("linear covariate interpolation on a varying eligible covariate is an error", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  d <- .carryFitDat(2L)
  d$dv <- ifelse(d$evid == 0, 3, 0)
  ctlLin <- nlmixr2est::foceiControl(
    print = 0,
    maxOuterIterations = 0L,
    covMethod = "",
    calcTables = FALSE,
    rxControl = rxode2::rxControl(covsInterpolation = "linear")
  )
  expect_error(
    suppressWarnings(suppressMessages(
      nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = ctlLin)
    )),
    "linear"
  )
  # a covariate that is constant within every subject is fine under linear
  dc <- d
  dc$wt <- 70
  fit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryModCov, dc, est = "focei", control = ctlLin)
  ))
  expect_true(inherits(fit, "nlmixr2FitCore"))
  expect_false(grepl("rx_lcCarry", .carryInnerTxt(fit)))
})

test_that("runtime constant-theta fast path engages per subject and is equivalent", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not(exists("linCmtCarryFastStats", envir = asNamespace("rxode2"), inherits = FALSE))
  .stats <- function(reset = FALSE) utils::getFromNamespace("linCmtCarryFastStats", "rxode2")(reset)
  .setFast <- function(x) utils::getFromNamespace("linCmtCarrySetFast", "rxode2")(x)
  on.exit(.setFast(TRUE), add = TRUE)
  u <- rxode2::.copyUi(suppressMessages(.carryUiCov()))
  assign("control", .carryFitCtl("auto"), envir = u)
  s <- suppressMessages(u$foceiEnv)
  expect_true(grepl("rx_lcCarryAdv_", s$..inner))
  m <- suppressWarnings(rxode2::rxode2(s$..inner))
  pars <- c(
    `THETA[1]` = log(2),
    `THETA[2]` = log(20),
    `THETA[3]` = 0.5,
    `ETA[1]` = 0.3
  )
  evConst <- .carryEv()
  evConst$wt <- 70
  evVary <- .carryEv()
  evVary$wt <- ifelse(evVary$time < 20, 70, 85)
  .sens <- "rx__sens_rx_pred__BY_ETA_1___"
  runOne <- function(ev, fastOn) {
    .setFast(fastOn)
    invisible(.stats(TRUE))
    r <- rxode2::rxSolve(m, params = pars, events = ev, returnType = "data.frame")
    list(r = r, s = .stats(FALSE))
  }
  # constant-covariate subject: every advance skips; results identical to slow
  kOn <- runOne(evConst, TRUE)
  kOff <- runOne(evConst, FALSE)
  expect_gt(kOn$s[["advCalls"]], 0)
  expect_equal(kOn$s[["advFast"]], kOn$s[["advCalls"]])
  expect_equal(kOff$s[["advFast"]], 0)
  expect_equal(kOn$r[[.sens]], kOff$r[[.sens]], tolerance = 1e-12)
  # varying subject: constant prefix skips, then permanently slow
  vOn <- runOne(evVary, TRUE)
  vOff <- runOne(evVary, FALSE)
  expect_gt(vOn$s[["advFast"]], 0)
  expect_lt(vOn$s[["advFast"]], vOn$s[["advCalls"]])
  expect_equal(vOn$r[[.sens]], vOff$r[[.sens]], tolerance = 1e-12)
})

test_that("CWRES consumes the carried gradient through the shared inner env", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  d <- .carryFitDat(3L)
  obs <- d$evid == 0
  d$dv <- 0
  d$dv[obs] <- 2 + 0.1 * seq_len(sum(obs))
  # calcTables on (default) so CWRES is computed through the shared inner env
  fitOne <- function(carry) {
    ctl <- nlmixr2est::foceiControl(
      print = 0,
      maxOuterIterations = 0L,
      covMethod = "",
      sigdig = 8,
      etaNudge = 0,
      etaNudge2 = 0,
      rxControl = rxode2::rxControl(covsInterpolation = "nocb"),
      linCmtSensCarry = carry
    )
    suppressWarnings(suppressMessages(
      nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = ctl)
    ))
  }
  fC <- fitOne("auto")
  fN <- fitOne("none")
  # mechanism observable: CWRES reuses the fit's own inner env (R/resid.R
  # .foceiEnv attr), and only the carry fit's inner model is carry-substituted
  expect_true(grepl("rx_lcCarryAdv_", .carryInnerTxt(fC)))
  expect_false(grepl("rx_lcCarryAdv_", .carryInnerTxt(fN)))
  expect_true(all(is.finite(fC$CWRES)))
  # the eta gradient feeds CWRES's linearization; the carried (correct) and
  # naive (conflated) gradients must produce different CWRES on varying-wt data
  expect_gt(max(abs(fC$CWRES - fN$CWRES)), 1e-4)
})

test_that("a carry-eligible fit survives foceiControl(fast=TRUE)", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  d <- .carryFitDat(2L)
  d$dv <- ifelse(d$evid == 0, 3, 0)
  ctl <- nlmixr2est::foceiControl(
    print = 0,
    maxOuterIterations = 2L,
    covMethod = "",
    calcTables = FALSE,
    fast = TRUE,
    rxControl = rxode2::rxControl(covsInterpolation = "nocb")
  )
  fit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = ctl)
  ))
  expect_true(inherits(fit, "nlmixr2FitCore"))
  expect_true(is.finite(fit$objf))
  expect_true(grepl("rx_lcCarry", .carryInnerTxt(fit)))
})

test_that("classic steady-state records without a depot, weight changing: the fit runs as the ODE model", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  mod <- function(lin) {
    eval(parse(
      text = paste(
        "function() {",
        "  ini({ tcl <- -0.1; tv <- 2.3; wcl <- 0.75; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.7 })",
        "  model({",
        "    cl <- exp(tcl + eta.cl + wcl * log(wt / 70))",
        "    v <- exp(tv + eta.v)",
        "    q <- 1.1",
        "    v2 <- 6",
        if (lin) {
          "    cp <- linCmt()"
        } else {
          paste(
            "    d/dt(central) <- -(cl + q) / v * central + q / v2 * p1",
            "    d/dt(p1) <- q / v * central - q / v2 * p1",
            "    cp <- central / v",
            sep = "\n"
          )
        },
        "    cp ~ add(add.sd)",
        "  })",
        "}",
        sep = "\n"
      )
    ))
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  d <- do.call(
    rbind,
    lapply(1:3, function(i) {
      x <- data.frame(
        id = i,
        time = c(0, 4, tobs),
        evid = c(101, 110, 0 * tobs),
        amt = c(60, 100, 0 * tobs),
        ii = c(0, 12, 0 * tobs),
        dv = c(0, 0, 8 * exp(-0.08 * tobs) * (1 + 0.05 * i))
      )
      x$wt <- (60 + 5 * i) * (1 + 0.012 * x$time)
      x[order(x$time, -x$evid), ]
    })
  )
  fit <- function(lin, data) {
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      mod(lin),
      data,
      est = "focei",
      control = nlmixr2est::foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-12, maxSS = 5000L)
      )
    )))
  }
  # 110: ss = 1; 111: ss = 3
  for (evid in c(110, 111)) {
    d$evid[d$time == 4 & d$evid != 0] <- evid
    f <- fit(TRUE, d)
    o <- fit(FALSE, d)
    if (.rxFoceiLinCmtCarrySsPartCapable()) {
      expect_equal(f$objective, o$objective, tolerance = 1e-6, info = evid)
      expect_equal(as.matrix(f$eta[, -1]), as.matrix(o$eta[, -1]), tolerance = 1e-4, info = evid)
    } else {
      # the carry is off and the etas are differenced: not a stop, and the ODE model's objective
      expect_equal(f$objective, o$objective, tolerance = 1e-5, info = evid)
    }
  }
})

test_that("a linCmt() model without etas fits with an ss = 2 dose", {
  skip_on_cran()
  mod <- function() {
    ini({
      tcl <- 0.1
      tv <- 2.3
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  tobs <- c(1, 4, 8, 13, 15, 19, 26)
  d <- data.frame(
    id = 1,
    time = c(0, 12, tobs),
    evid = c(1, 1, 0 * tobs),
    amt = c(100, 100, 0 * tobs),
    ii = c(0, 12, 0 * tobs),
    ss = c(0, 2, 0 * tobs),
    dv = c(0, 0, 9 * exp(-0.07 * (tobs %% 12)))
  )
  ode <- suppressMessages(rxode2::linToOde(rxode2::assertRxUi(mod)))
  for (est in c("nlminb", "focei")) {
    obj <- vapply(
      list(mod, ode),
      function(m) suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(m, d, est, list(print = 0L))))$objf,
      numeric(1)
    )
    expect_equal(obj[1], obj[2], tolerance = 1e-4, info = est)
  }
})

test_that("laplace with an iterated steady state and a changing weight: the ODE model's objective", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # an rxode2lincmt without which1 = -15 has no steady-state carry
  skip_if_not(.rxFoceiLinCmtCarrySsPartCapable())
  mod <- function(lin) {
    eval(parse(
      text = paste(
        "function() {",
        "  ini({ tcl <- log(4); tv <- log(20); eta.cl ~ 0.09; eta.v ~ 0.04; add.sd <- 0.3 })",
        "  model({",
        "    cl <- exp(tcl + eta.cl) * (wt / 70)^0.75",
        "    v <- exp(tv + eta.v) * (wt / 70)",
        if (lin) "    cp <- linCmt()" else "    d/dt(central) <- -cl / v * central\n    cp <- central / v",
        "    cp ~ add(add.sd)",
        "  })",
        "}",
        sep = "\n"
      )
    ))
  }
  # half life 3.5 h against ii = 24: rxode2 converges by iteration, the carry's second order reads NA
  tobs <- c(24.5, 26, 30, 36, 47)
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      x <- data.frame(
        id = i,
        time = c(0, 2, 24, tobs),
        evid = c(1, 0, 1, 0 * tobs),
        amt = c(100, 0, 100, 0 * tobs),
        ii = c(24, 0, 24, 0 * tobs),
        ss = c(1, 0, 1, 0 * tobs),
        dv = c(0, 3 + 0.1 * i, 0, c(4.6, 3.4, 1.5, 0.45, 0.05) * (1 + 0.1 * i))
      )
      x$wt <- 55 + 3 * i + x$time / 6
      x
    })
  )
  fit <- lapply(c(TRUE, FALSE), function(lin) {
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      mod(lin),
      d,
      "laplace",
      nlmixr2est::laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, fast = TRUE, maxOuterIterations = 0L)
    )))
  })
  expect_equal(fit[[1]]$objf, fit[[2]]$objf, tolerance = 1e-4)
  # the exact Hessian was asked for and could not be used: the fit stayed fast and says so
  expect_true(fit[[1]]$foceiControl$fast)
  expect_match(paste(fit[[1]]$runInfo, collapse = "\n"), "exact eta Hessian not finite for 4 subjects")
})

test_that("with the carry, a Hessian that is not finite for another reason is not replaced", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # (eta.x^2 + 1e-320)^0.75: a finite gradient, and a second derivative that overflows at eta.x = 0
  mod <- function() {
    ini({
      tcl <- log(4)
      tv <- log(20)
      eta.cl ~ 0.09
      eta.x ~ 0.04
      add.sd <- 0.3
    })
    model({
      cl <- exp(tcl + eta.cl) * (wt / 70)^0.75
      v <- exp(tv) * (wt / 70)
      cp <- linCmt()
      cp2 <- cp + (eta.x^2 + 1e-320)^0.75
      cp2 ~ add(add.sd)
    })
  }
  tobs <- c(1, 3, 6, 12, 20)
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      x <- data.frame(
        id = i,
        time = c(0, tobs),
        evid = c(1, 0 * tobs),
        amt = c(100, 0 * tobs),
        dv = c(0, c(4.2, 3, 1.8, 0.7, 0.2) * (1 + 0.1 * i))
      )
      x$wt <- 55 + 3 * i + x$time / 6
      x
    })
  )
  w <- character(0)
  f <- try(
    withCallingHandlers(
      suppressMessages(nlmixr2est::nlmixr2(
        mod,
        d,
        "laplace",
        # the inner problem stays at eta = 0
        nlmixr2est::laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          maxOuterIterations = 0L,
          maxInnerIterations = 0L,
          rxControl = rxode2::rxControl(safeZero = FALSE, safePow = FALSE)
        )
      )),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      }
    ),
    silent = TRUE
  )
  if (!inherits(f, "try-error")) {
    w <- c(w, unlist(f$runInfo))
  }
  expect_false(any(grepl("exact eta Hessian not finite", w)))
})

# Does the installed rxode2 have nlmixr2/rxode2#2923's repair?  Without it the solve below (a linCmt() model
# solved beside one with carry states, at a steady state) crashes R, so it is asked in a child process.
.rxPeerSsRepaired <- function() {
  !inherits(
    try(
      callr::r(function() {
        base <- "rx__PTR__, t, 1, 1, 0, %d, %d, 1, 1, 10, 0.5, 0, 0, 0, 0"
        full <- rxode2::rxode2(paste0(
          "cp=linCmtB(", sprintf(base, -1L, -1L), ")\n",
          "r0=linCmtB(", sprintf(base, -6L, 0L), ")"
        ))
        peer <- rxode2::rxode2(paste0("cp=linCmtB(", sprintf(base, -1L, -1L), ")"))
        d <- data.frame(
          id = 1,
          time = c(0, 12, 20),
          evid = c(1, 1, 0),
          amt = c(100, 100, 0),
          ii = c(0, 12, 0),
          ss = c(0, 1, 0),
          cmt = 1
        )
        rxode2::rxSolve(full, d)
        mv <- rxode2::rxModelVars(peer)
        .Call("_rxode2_rxPeerSolveTest", mv, length(mv$state), PACKAGE = "rxode2")
        TRUE
      }),
      silent = TRUE
    ),
    "try-error"
  )
}

test_that("nlm and nlminb with linCmt(), a covariate and a steady-state dose", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # R crashed in the prediction solve without nlmixr2/rxode2#2923
  skip_if_not_installed("callr")
  skip_if_not(.rxPeerSsRepaired())
  mod <- function() {
    ini({
      tcl <- 0.1
      tv <- 2.3
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^0.75
      v <- exp(tv) * (wt / 70)^0.9
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  tobs <- c(1, 4, 8, 13, 15, 19, 26)
  d <- data.frame(
    id = 1,
    time = c(0, 12, tobs),
    evid = c(1, 1, 0 * tobs),
    amt = c(100, 100, 0 * tobs),
    ii = c(0, 12, 0 * tobs),
    ss = c(0, 1, 0 * tobs),
    dv = c(0, 0, 9 * exp(-0.07 * (tobs %% 12)))
  )
  d$wt <- 60 * (1 + 0.02 * d$time)
  d <- d[order(d$time), ]
  ode <- suppressMessages(rxode2::linToOde(rxode2::assertRxUi(mod)))
  for (est in c("nlm", "nlminb")) {
    obj <- vapply(
      list(mod, ode),
      function(m) suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(m, d, est, list(print = 0L))))$objf,
      numeric(1)
    )
    expect_equal(obj[1], obj[2], tolerance = 1e-4, info = est)
  }
})

test_that("the steady-state probes leave the random number streams where they were", {
  skip_on_cran()
  old <- as.list(.carryIntervalEnv)
  on.exit(list2env(old, envir = .carryIntervalEnv), add = TRUE)
  probes <- function() {
    rm(list = ls(.carryIntervalEnv), envir = .carryIntervalEnv)
    .rxFoceiLinCmtSsLag()
    .rxFoceiLinCmtIntervalCovs()
  }
  # R's stream, with the normal draw that Box-Muller keeps for its next call
  draw <- function(probe) {
    rxode2::rxWithSeed(12, rxseed = -1, normal.kind = "Box-Muller", {
      stats::rnorm(1)
      if (probe) {
        probes()
      }
      c(rxode2::rxGetSeed(), stats::rnorm(1), stats::runif(1))
    })
  }
  expect_identical(draw(TRUE), draw(FALSE))
  # rxode2's stream, also a seed that does not fit a signed integer
  for (seed in c(12, 3e9)) {
    rxode2::rxWithSeed(12, rxseed = seed, {
      before <- list(rxode2::rxGetSeed(), .Random.seed)
      probes()
      expect_identical(list(rxode2::rxGetSeed(), .Random.seed), before, info = format(seed))
    })
  }
})
