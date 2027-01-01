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
    rxode2::rxode2(.carrySsMod(
      lin,
      "tcl <- -1; tv <- 1.5; wcl <- 0.75; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.3",
      "cl <- exp(tcl + eta.cl + wcl * log(wt / 70)); v <- exp(tv + eta.v)"
    ))
  }
  tobs <- c(0.5, 2, 4.3, 8, 11.5, 15, 24)
  dat <- function(classic) {
    .carrySsDat(
      4,
      data.frame(time = 0, amt = 100, ii = 12, ss = 1),
      tobs,
      function(i) 20 * exp(-0.08 * tobs) * (1 + 0.05 * i),
      function(i, time) 60 + 6 * i + time,
      classic
    )
  }
  fit <- function(m, data, theta = NULL) {
    if (!is.null(theta)) {
      m <- rxode2::ini(m, tcl = theta[1], tv = theta[2], wcl = theta[3])
    }
    .carrySsFit(m, data, fast = TRUE, outerOpt = "nlminb", sigdig = 8, maxInnerIterations = 500L)
  }
  p0 <- c(-1, 1.5, 0.75)
  lin <- mod(TRUE)
  ode <- mod(FALSE)
  # the ss column, and the same records with the classic event id
  for (data in list(dat(FALSE), dat(TRUE))) {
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
    .carrySsMod(
      lin,
      "tcl <- -0.1; tv <- 2.3; wcl <- 0.75; wv <- 0.9; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.7",
      "cl <- exp(tcl + eta.cl + wcl * log(wt / 70)); v <- exp(tv + eta.v + wv * log(wt / 70)); q <- 1.1; v2 <- 6",
      "2"
    )
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  for (ss in 1:2) {
    d <- .carrySsDat(
      4,
      data.frame(time = c(0, 4), amt = c(60, 100), ii = c(0, 12), ss = c(0, ss)),
      tobs,
      function(i) 8 * exp(-0.08 * tobs) * (1 + 0.05 * i),
      function(i, time) (60 + 6 * i) * (1 + 0.012 * time)
    )
    fit <- function(lin) {
      .carrySsFit(mod(lin), d, fast = TRUE, outerOpt = "nlminb", sigdig = 8, maxInnerIterations = 500L)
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
    .carrySsMod(
      lin,
      "tcl <- -0.1; tv <- 2.3; wcl <- 0.75; wv <- 0.9; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.7",
      "cl <- exp(tcl + eta.cl + wcl * log(wt / 70)); v <- exp(tv + eta.v + wv * log(wt / 70))"
    )
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  # weight up after the dose record, and one that is back at the last records:
  # under midpoint the intervals around the later steady state have one mean
  dat <- function(second) {
    .carrySsDat(
      4,
      data.frame(time = c(0, if (second) 4), amt = 100, ii = 12, ss = 1),
      tobs,
      function(i) 12 * exp(-0.09 * tobs) * (1 + 0.05 * i),
      function(i, time) (60 + 3 * i) * if (second) ifelse(time == 4, 1.5, 1) else ifelse(time > 0, 1.25, 1)
    )
  }
  fit <- function(lin, d, interp) {
    .carrySsFit(
      mod(lin),
      d,
      fast = TRUE,
      outerOpt = "nlminb",
      sigdig = 8,
      maxInnerIterations = 500L,
      rx = list(covsInterpolation = interp)
    )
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
    .carrySsMod(
      lin,
      "tcl <- -0.1; tv <- 2.3; tlag <- -0.7; eta.cl ~ 0.1; eta.lag ~ 0.08; add.sd <- 0.7",
      "ka <- 1.3; cl <- exp(tcl + eta.cl + 0.75 * log(wt / 70)); v <- exp(tv)",
      "depot",
      "alag(depot) <- exp(tlag + eta.lag)"
    )
  }
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  dat <- function(ss, every, classic) {
    .carrySsDat(
      4,
      data.frame(time = c(0, 4), amt = c(60, 100), ii = c(0, if (ss) 12 else 0), ss = c(0, ss)),
      tobs,
      function(i) 8 * exp(-0.09 * tobs) * (1 + 0.05 * i),
      function(i, time) (60 + 3 * i) * if (every) 1 + 0.02 * time else ifelse(time >= 4, 1.4, 1),
      classic
    )
  }
  fit <- function(lin, d, interp) {
    .carrySsFit(mod(lin), d, sigdig = 8, maxInnerIterations = 500L, rx = list(covsInterpolation = interp))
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
    # a steady state with an estimated alag() never reaches the carry: such data is solved as ODEs
    if (case[[1]] == 2) {
      expect_true(any(grepl("linCmt() solved as ODEs", unlist(f$runInfo), fixed = TRUE)), label = lab)
      expect_false(grepl("rx_lcCarry", .carryInnerTxt(f)), label = lab)
    }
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

test_that("evid=2 rows are solved as ODEs with a runInfo note", {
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
  expect_true(any(grepl("linCmt() solved as ODEs", unlist(fit$runInfo), fixed = TRUE)))
  expect_false(grepl("rx_lcCarry", .carryInnerTxt(fit)))
  # without the carry the etas are differenced: the ODE model's objective
  ode <- suppressMessages(rxode2::linToOde(rxode2::assertRxUi(.carryModCov)))
  ofit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(ode, d, est = "focei", control = .carryFitCtl("auto"))
  ))
  expect_equal(fit$objective, ofit$objective, tolerance = 1e-4)
  # a refit with the fit's own control takes the same route (the differenced etas of a refit, where the carry is
  # off for the data, are tested below)
  refit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = fit$foceiControl)
  ))
  expect_true(any(grepl("linCmt() solved as ODEs", unlist(refit$runInfo), fixed = TRUE)))
  expect_equal(refit$objective, fit$objective, tolerance = 1e-7)
  # and with data the carry can follow, the carry is back
  d0 <- d[d$evid != 2, ]
  refit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryModCov, d0, est = "focei", control = fit$foceiControl)
  ))
  expect_identical(refit$foceiControl$linCmtSensCarry, "auto")
  expect_null(refit$foceiControl$foceiLinCmtFdEta)
  # the hooks that choose between linCmt() and ODEs read the call's own value
  expect_identical(do.call(nlmixr2est::foceiControl, unclass(fit$foceiControl))$linCmtSensCarry, "auto")
})

test_that("evid=2 rows with a constant covariate: the analytic eta sensitivity is exact and stays", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  d <- .carryFitDat(3L)
  d$wt <- 60 + 5 * d$id
  d$dv <- ifelse(d$evid == 0, 3 * exp(-0.02 * d$time), 0)
  e <- d[d$time < 20 & d$evid == 0, ]
  e$time <- e$time + 0.7
  e$evid <- 2
  d <- rbind(d, e)
  d <- d[order(d$id, d$time), ]
  fit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = .carryFitCtl("auto"))
  ))
  expect_length(fit$foceiControl$foceiLinCmtFdEta, 0)
  # the conditional inner Hessian stops when an eta is differenced
  ctl <- nlmixr2est::foceiControl(
    print = 0,
    maxOuterIterations = 0L,
    covMethod = "",
    calcTables = FALSE,
    fast = TRUE,
    detHessian = "conditional"
  )
  fit <- suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(.carryModCov, d, est = "focei", control = ctl)))
  expect_true(is.finite(fit$objective))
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
  tobs <- c(1, 3, 5, 7.3, 9, 13, 16, 24)
  d <- .carrySsDat(
    3,
    data.frame(time = c(0, 4), amt = c(60, 100), ii = c(0, 12), ss = c(0, 1)),
    tobs,
    function(i) 8 * exp(-0.08 * tobs) * (1 + 0.05 * i),
    function(i, time) (60 + 5 * i) * (1 + 0.012 * time),
    classic = TRUE
  )
  fit <- function(lin, data) {
    mod <- .carrySsMod(
      lin,
      "tcl <- -0.1; tv <- 2.3; wcl <- 0.75; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.7",
      "cl <- exp(tcl + eta.cl + wcl * log(wt / 70)); v <- exp(tv + eta.v); q <- 1.1; v2 <- 6",
      "2"
    )
    .carrySsFit(mod, data, rx = list(maxSS = 5000L))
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
  mod <- .carryNoEtaMod(wt = FALSE)
  d <- .carryNoEtaDat(2)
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
  # half life 3.5 h against ii = 24: rxode2 converges by iteration, the carry's second order reads NA
  d <- .carrySsDat(
    4,
    data.frame(time = c(0, 24), amt = 100, ii = 24, ss = 1),
    c(2, 24.5, 26, 30, 36, 47),
    function(i) c(3 + 0.1 * i, c(4.6, 3.4, 1.5, 0.45, 0.05) * (1 + 0.1 * i)),
    function(i, time) 55 + 3 * i + time / 6
  )
  fit <- lapply(c(TRUE, FALSE), function(lin) {
    mod <- .carrySsMod(
      lin,
      "tcl <- log(4); tv <- log(20); eta.cl ~ 0.09; eta.v ~ 0.04; add.sd <- 0.3",
      "cl <- exp(tcl + eta.cl) * (wt / 70)^0.75; v <- exp(tv + eta.v) * (wt / 70)"
    )
    ctl <- nlmixr2est::laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      maxOuterIterations = 0L
    )
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(mod, d, "laplace", ctl)))
  })
  expect_equal(fit[[1]]$objf, fit[[2]]$objf, tolerance = 1e-4)
  # the exact Hessian was asked for and could not be used: the fit stayed fast and says so,
  # unless rxode2lincmt has the second order there (nlmixr2/rxode2lincmt#107)
  expect_true(fit[[1]]$foceiControl$fast)
  .note <- grep("exact eta Hessian not finite", unlist(fit[[1]]$runInfo), value = TRUE, fixed = TRUE)
  expect_true(length(.note) == 0L || any(grepl("for 4 subjects", .note, fixed = TRUE)))
})

test_that("with the carry, a Hessian that is not finite for another reason is not replaced", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # (eta.x^2 + tiny)^0.75, tiny = 1e-320: a finite gradient, and a second derivative that overflows at eta.x = 0
  model <- function(tiny) {
    eval(parse(
      text = c(
        "function() {",
        "ini({ tcl <- log(4); tv <- log(20); eta.cl ~ 0.09; eta.x ~ 0.04; add.sd <- 0.3 })",
        "model({",
        "cl <- exp(tcl + eta.cl) * (wt / 70)^0.75",
        "v <- exp(tv) * (wt / 70)",
        "cp <- linCmt()",
        paste0("cp2 <- cp + (eta.x^2 + ", tiny, ")^0.75"),
        "cp2 ~ add(add.sd)",
        "})",
        "}"
      )
    ))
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
  fitMod <- function(m) {
    withCallingHandlers(
      suppressMessages(nlmixr2est::nlmixr2(
        m,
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
    )
  }
  # without the overflow the same model fits, so what stops the fit below is that second derivative
  ok <- fitMod(model("1"))
  expect_true(is.finite(ok$objf))
  expect_true(grepl("rx_lcCarry", .carryInnerTxt(ok)))
  expect_error(fitMod(model("1e-320")), "likelihood failed for every subject")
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
  mod <- .carryNoEtaMod()
  d <- .carryNoEtaDat(1)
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

test_that("a carry switched off for the data is off with differenced etas in a refit and in setCov()", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # as with an rxode2lincmt that cannot follow the steady state
  testthat::local_mocked_bindings(.rxFoceiLinCmtCarrySsServed = function(data) FALSE, .package = "nlmixr2est")
  tobs <- c(0.5, 2, 4.3, 8, 11.5, 15, 24)
  d <- .carrySsDat(
    6,
    data.frame(time = 0, amt = 100, ii = 12, ss = 1),
    tobs,
    function(i) 20 * exp(-0.08 * tobs) * (1 + 0.08 * (i - 3)),
    function(i, time) 60 + 6 * i + 3 * time
  )
  mod <- function(lin) {
    rxode2::rxode2(.carrySsMod(
      lin,
      "tcl <- -1; tv <- 1.5; wcl <- 0.75; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.3",
      "cl <- exp(tcl + eta.cl + wcl * log(wt / 70)); v <- exp(tv + eta.v)"
    ))
  }
  fit <- function(m) .carrySsFit(m, d, sigdig = 8, maxInnerIterations = 500L)
  f <- fit(mod(TRUE))
  o <- fit(mod(FALSE))
  expect_identical(f$foceiControl$linCmtSensCarry, "none")
  expect_true(all(nchar(grep("steady-state", f$runInfo, value = TRUE)) < 75L))
  r <- suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(f, d, "focei", control = f$foceiControl)))
  expect_identical(r$foceiControl$foceiLinCmtFdEta, f$foceiControl$foceiLinCmtFdEta)
  expect_equal(r$objective, f$objective, tolerance = 1e-6)
  suppressWarnings(suppressMessages({
    nlmixr2est::setCov(f, "r,s")
    nlmixr2est::setCov(o, "r,s")
  }))
  expect_equal(f$parFixedDf$SE[1:3], o$parFixedDf$SE[1:3], tolerance = 0.05)
})

test_that("a linCmt() probe restores the seed 2^31", {
  old <- rxode2::rxGetSeed()
  on.exit(rxode2::rxSetSeed(
    if (is.na(old)) {
      2^31
    } else if (old == -1L) {
      -1
    } else {
      old %% 2^32
    }
  ))
  rxode2::rxSetSeed(2^31)
  expect_true(.rxFoceiLinCmtProbe(function() TRUE))
  expect_identical(rxode2::rxGetSeed(), NA_integer_)
})

test_that("evid=2 rows and constant covariates keep the model's own eta derivatives", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      data.frame(
        id = i,
        time = 0:3,
        evid = c(1, 0, 2, 0),
        amt = c(100, 0, 0, 0),
        dv = c(0, 4.3, 0, 3.6) * (1 + 0.07 * i),
        wt = 70
      )
    })
  )
  ode <- suppressMessages(rxode2::linToOde(rxode2::assertRxUi(.carryModCov)))
  # flaplace reads the eta Hessian from the sensitivities: differenced etas stopped it
  obj <- vapply(
    list(.carryModCov, ode),
    function(m) {
      control <- nlmixr2est::laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
      suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(m, d, "flaplace", control)))$objf
    },
    numeric(1)
  )
  expect_equal(obj[1], obj[2], tolerance = 1e-5)
})

test_that("steady-state data needs no rxode2 function beyond the supported ones", {
  skip_on_cran()
  # an rxode2 without its internal .rxEventsHaveSs()
  testthat::local_mocked_bindings(
    .rxEventsHaveSs = function(events) stop("could not find function"),
    .package = "rxode2"
  )
  d <- .carryNoEtaDat(1)
  expect_true(.rxFoceiLinCmtHasSs(d))
  d$ss <- NULL
  expect_false(.rxFoceiLinCmtHasSs(d))
  d$evid[1] <- 110
  expect_true(.rxFoceiLinCmtHasSs(d))
  fit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.carryNoEtaMod(), .carryNoEtaDat(1), "nlminb", list(print = 0L))
  ))
  expect_true(is.finite(fit$objf))
})

test_that("nlm family: no carry states with an rxode2 that crashes on them at a steady state", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # what an rxode2 without nlmixr2/rxode2#2923 answers
  testthat::local_mocked_bindings(.rxFoceiLinCmtSsLag = function() FALSE)
  for (constant in c(TRUE, FALSE)) {
    d <- .carryNoEtaDat(1)
    if (constant) {
      d$wt <- 70
    }
    fit <- function(m) {
      control <- list(print = 0L, solveType = "grad", covMethod = "")
      suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(m, d, "nlminb", control)))
    }
    f <- fit(.carryNoEtaMod())
    ui <- rxode2::.copyUi(rxode2::assertRxUi(.carryNoEtaMod()))
    assign("control", nlmixr2est::nlmControl(print = 0L, solveType = "grad"), envir = ui)
    .nlmFamilyLinCmtSs(ui, d)
    expect_false(grepl("rx_lcCarry", suppressMessages(ui$nlmEnv)$..nlmS))
    ode <- suppressMessages(rxode2::linToOde(rxode2::assertRxUi(.carryNoEtaMod())))
    expect_equal(f$objf, fit(ode)$objf, tolerance = 1e-4, label = paste("constant weight", constant))
  }
})

test_that("the steady-state probes keep the stream at the seed 2^32 - 1", {
  skip_on_cran()
  on.exit(rxode2::rxSetSeed(-1))
  m <- suppressMessages(rxode2::rxode2("e <- rxnorm()\ny <- e"))
  draw <- function() rxode2::rxSolve(m, rxode2::et(0:2), returnType = "data.frame")$y
  for (seed in c(2^31, 2^32 - 2, 2^32 - 1)) {
    rxode2::rxSetSeed(seed)
    want <- c(draw(), draw())
    rxode2::rxSetSeed(seed)
    .rxFoceiLinCmtProbe(.rxFoceiLinCmtSsLagProbe)
    expect_equal(c(draw(), draw()), want, label = format(seed, scientific = FALSE))
  }
})

test_that("alag() at an ss = 2 record, weight changing: the carried eta derivatives", {
  skip_on_cran()
  # (a fit solves such data as ODEs where it can, so the inner model is checked by itself, and the lag's
  # carry is the one of an rxode2lincmt without the dose sensitivities by direction)
  skip_if_not(.rxFoceiLinCmtCarryCapable() && .rxFoceiLinCmtCarryJumpCapable())
  skip_if_not(.rxFoceiLinCmtCarrySsPartCapable() && .rxFoceiLinCmtIntervalCovs() && .rxFoceiLinCmtSsLag())
  testthat::local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() FALSE)
  ev <- data.frame(
    id = 1,
    time = c(0, 4, 5, 7, 9, 13, 16, 24),
    amt = c(60, 100, 0, 0, 0, 0, 0, 0),
    evid = c(1, 1, 0, 0, 0, 0, 0, 0),
    ii = c(0, 12, 0, 0, 0, 0, 0, 0),
    ss = c(0, 2, 0, 0, 0, 0, 0, 0),
    cmt = 1,
    wt = c(70, 98, 98, 98, 98, 98, 98, 98)
  )
  r <- .carryJumpFd(.carryModJump, .carryJumpPars, ev, interp = "locf")
  expect_true(grepl("rx_lcCarryDel_", r$txt, fixed = TRUE))
  expect_lt(max(r$err), 1e-4)
})
