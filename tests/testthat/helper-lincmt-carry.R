# Shared fixtures for the linCmt() sensitivity-carry tests
# (test-focei-lincmt-carry-*.R): the canonical covariate models, a control
# setter, and the non-uniform event tables.

# rxode2 carry column counts (rxode2 5.1.8 has 8), for
# local_mocked_bindings(.rxFoceiLinCmtCarryMaxPairs = .carryCap8)
.carryCap8 <- function() 8L
.carryCap32 <- function() 32L
# an rxode2 whose rxode2lincmt has no .linCmtCarryMaxPairs(), and one with
# no carry columns, for the probe's fallback
.carryCapError <- function() stop("'.linCmtCarryMaxPairs' is not an exported object from 'namespace:rxode2lincmt'")
.carryCap0 <- function() 0L

# The model functions are rxode2 ini()/model() DSL blocks, which lintr's
# object_usage cannot follow (every assignment looks unused, every covariate
# undefined).
# nolint start: object_usage_linter.
.carryModCov <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    eta.cl ~ 0.1
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.carryModTwoPair <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    eta.cl ~ 0.1
    eta.v ~ 0.1
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
    v <- exp(tv) * (wt / 70) * exp(eta.v)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.carryModNoCov <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    eta.cl ~ 0.1
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl) * exp(eta.cl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

# Jump channels: eta.cl on a covariate-driven slot, eta.f on a bioavailability
# whose dlnF depends on wt (logit-additive), eta.lag on a modeled lag over a
# time-varying kernel
.carryModJump <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    tka <- log(1.2)
    tf <- -0.5
    tlag <- log(0.5)
    eta.cl ~ 0.1
    eta.f ~ 0.1
    eta.lag ~ 0.1
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
    v <- exp(tv)
    ka <- exp(tka)
    f(depot) <- expit(tf + eta.f + (wt - 70) / 70)
    alag(depot) <- exp(tlag + eta.lag)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.carryModProp <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    eta.cl ~ 0.1
    prop.sd <- 0.1
  })
  model({
    cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ prop(prop.sd)
  })
}

# nolint end
# (the ll() endpoint fixtures live in helper-lincmt-carry-ll.R)

# d(cl)/d(eta) = cl * log(wt / 70): the multCov shape
.carryCovExpMod <- function() {
  ini({
    tcl <- log(0.1)
    tv <- log(2)
    eta.cl ~ 0.1
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl) * (wt / 70)^(0.75 + eta.cl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.carryUiCov <- function() nlmixr2est::nlmixr2(.carryModCov)
.carryUiTwoPair <- function() nlmixr2est::nlmixr2(.carryModTwoPair)
.carryUiNoCov <- function() nlmixr2est::nlmixr2(.carryModNoCov)
.carryUiJump <- function() suppressMessages(nlmixr2est::nlmixr2(.carryModJump))

.carrySetControl <- function(ui, value) {
  .ui <- rxode2::.copyUi(ui)
  .ctl <- nlmixr2est::foceiControl()
  .ctl$linCmtSensCarry <- value
  assign("control", .ctl, envir = .ui)
  .ui
}

# Non-uniform dose/observation spacing with a within-subject wt change
# (uniform spacing has hidden real pairing bugs in this effort before).
.carryEv <- function() {
  .ev <- data.frame(
    id = 1,
    time = c(0, 3, 7, 15, 24, 30, 41, 50),
    amt = c(100, 0, 100, 0, 100, 0, 100, 0),
    evid = c(1, 0, 1, 0, 1, 0, 1, 0),
    cmt = 1
  )
  .ev$wt <- ifelse(.ev$time < 20, 70, ifelse(.ev$time < 40, 85, 100))
  .ev
}

# Multi-subject version: per-subject time offsets and wt trajectories
.carryFitDat <- function(nid = 6L) {
  do.call(
    rbind,
    lapply(seq_len(nid), function(i) {
      tim <- c(0, 3, 7, 15, 24, 30, 41, 50) + (i - 1) * 0.5
      d <- data.frame(
        id = i,
        time = tim,
        amt = c(100, 0, 100, 0, 100, 0, 100, 0),
        evid = c(1, 0, 1, 0, 1, 0, 1, 0),
        cmt = 1
      )
      w0 <- 60 + 5 * i
      d$wt <- ifelse(d$time < 20, w0, ifelse(d$time < 40, w0 + 15, w0 + 30))
      d
    })
  )
}

.carryFitCtl <- function(carry, maxOut = 0L) {
  nlmixr2est::foceiControl(
    print = 0,
    maxOuterIterations = maxOut,
    covMethod = "",
    calcTables = FALSE,
    sigdig = 8,
    etaNudge = 0,
    etaNudge2 = 0,
    rxControl = rxode2::rxControl(covsInterpolation = "nocb"),
    linCmtSensCarry = carry
  )
}

# Jump-channel fixtures shared by test-focei-lincmt-carry-jump.R and
# test-focei-lincmt-carry-trans.R
.carryJumpPars <- c(
  `THETA[1]` = log(2),
  `THETA[2]` = log(20),
  `THETA[3]` = log(1.2),
  `THETA[4]` = -0.5,
  `THETA[5]` = log(0.5),
  `THETA[6]` = 0.5,
  `ETA[1]` = 0.3,
  `ETA[2]` = -0.2,
  `ETA[3]` = 0.1
)

# max relative error of every eta's substituted gradient vs central FD; the
# inner model is built for the interpolation it is solved with, since the
# carry reads each covariate over the interval that interpolation gives
.carryJumpFd <- function(mod, pars, ev, carry = "auto", interp = "nocb") {
  ui <- suppressMessages(nlmixr2est::nlmixr2(mod))
  u <- rxode2::.copyUi(ui)
  .ctl <- nlmixr2est::foceiControl(
    linCmtSensCarry = carry,
    rxControl = rxode2::rxControl(covsInterpolation = interp)
  )
  assign("control", .ctl, envir = u)
  # the hidden copies a midpoint covariate is read through, as the fit's
  # data step adds them
  ev <- .rxFoceiLinCmtCarryAliasData(ev, .rxFoceiLinCmtCarryMidCovs(u))
  txt <- suppressMessages(u$foceiEnv)$..inner
  m <- suppressWarnings(rxode2::rxode2(txt))
  slv <- function(q) {
    rxode2::rxSolve(m, params = q, events = ev, returnType = "data.frame", covsInterpolation = interp)
  }
  r0 <- slv(pars)
  h <- 1e-5
  neta <- sum(grepl("^ETA", names(pars)))
  err <- vapply(
    seq_len(neta),
    function(k) {
      en <- paste0("ETA[", k, "]")
      a <- pars
      a[en] <- a[en] + h
      b <- pars
      b[en] <- b[en] - h
      fd <- (slv(a)$rx_pred_ - slv(b)$rx_pred_) / (2 * h)
      got <- r0[[paste0("rx__sens_rx_pred__BY_ETA_", k, "___")]]
      max(abs(got - fd) / (abs(fd) + 1e-8))
    },
    numeric(1)
  )
  list(err = err, txt = txt)
}

# .carryEv() with records that carry no wt of their own, or with wt changing
# at every record: "infusion" (2 h IV infusions, whose ends are pushed
# during the solve), "addl" (one extra dose 12 h after each), "na" (a
# missing wt) or "every"
.carryMidEv <- function(kind) {
  .ev <- .carryEv()
  if (kind == "infusion") {
    .ev$rate <- ifelse(.ev$evid == 1, .ev$amt / 2, 0)
  } else if (kind == "addl") {
    .ev$ii <- ifelse(.ev$evid == 1, 12, 0)
    .ev$addl <- ifelse(.ev$evid == 1, 1L, 0L)
  } else if (kind == "na") {
    .ev$wt[4] <- NA
  } else if (kind == "every") {
    .ev$wt <- 60 + 3 * seq_len(nrow(.ev))
  }
  .ev
}

# The interpolations under which a carried linCmt() fit equals its ODE twin:
# all of `interps` with an rxode2 that advances an interval with its own
# covariates, else nocb alone, the one an older rxode2's linCmt() and ODEs
# share.  Remove with test-dependency-workarounds.R's interval-covariate
# block.
.carryTwinInterps <- function(interps = c("locf", "midpoint", "nocb")) {
  if (.rxFoceiLinCmtIntervalCovs()) interps else intersect(interps, "nocb")
}

# The carry's reset twins need an rxode2lincmt that restarts the carried
# sensitivities at a reset (rxode2lincmt PR 4); they skip without one.  Remove
# with test-dependency-workarounds.R's rxode2lincmt reset block.
.carrySkipReset <- function() {
  if (!.carryResetRestarts()) {
    testthat::skip("the carry's restart at a reset needs an rxode2lincmt with rxode2lincmt PR 4")
  }
}

# Does the loaded rxode2lincmt restart the linCmt() carry at a reset
# (rxode2lincmt PR 4)?  Found once per session by .carryResetProbe().
.carryResetEnv <- new.env(parent = emptyenv())
.carryResetRestarts <- function() {
  if (is.null(.carryResetEnv$restarts)) {
    .carryResetEnv$restarts <- isTRUE(try(.carryResetProbe(), silent = TRUE))
  }
  .carryResetEnv$restarts
}

# A carry column that a -7 add raises by 0.5 at every record reads the same
# at the observation after an EVID 3 reset as at the observation after the
# dose only when the reset restarts the carry.  The constant-theta fast path
# is pinned on: the slow path advances the column between those rows, and
# the reset restarts its interval, so the two reads would differ anyway.
.carryResetProbe <- function() {
  .fast <- rxode2::linCmtCarrySetFast(TRUE)
  on.exit(rxode2::linCmtCarrySetFast(.fast), add = TRUE)
  .a <- "rx__PTR__, t, 1, 1, 0, %d, %d, 1, 1, 10, 0.5, 0, 0, 0, 0"
  .m <- suppressWarnings(suppressMessages(rxode2::rxode2(paste0(
    "cp=linCmtB(", sprintf(.a, -1L, -1L), ")\n",
    "ad=linCmtB(", sprintf(.a, -5L, 0L), ")\n",
    "a0=linCmtB(", sprintf(.a, -7L, 0L), ")\n",
    "r0=linCmtB(", sprintf(.a, -6L, 0L), ")"
  ))))
  .ev <- data.frame(id = 1L, time = 0:3, evid = c(1L, 0L, 3L, 0L), amt = c(100, 0, 0, 0), cmt = 1L)
  .s <- suppressWarnings(rxode2::rxSolve(.m, .ev, returnType = "data.frame"))
  isTRUE(all.equal(.s$r0[.s$time == 3], .s$r0[.s$time == 1]))
}

# linCmt() or the same model as ODEs, for the steady-state tests: the lines `par` set cl, v and, for
# `cmt` = "2" q and v2, "depot" ka; `mod` are lines after the prediction (alag(), f())
.carrySsMod <- function(lin, ini, par, cmt = "1", mod = NULL) {
  ode <- switch(
    cmt,
    "1" = "d/dt(central) <- -cl / v * central",
    "2" = "d/dt(central) <- -(cl + q) / v * central + q / v2 * p1\nd/dt(p1) <- q / v * central - q / v2 * p1",
    depot = "d/dt(depot) <- -ka * depot\nd/dt(central) <- ka * depot - cl / v * central"
  )
  pred <- if (lin) "cp <- linCmt()" else c(ode, "cp <- central / v")
  txt <- c("function() {", "ini({", ini, "})", "model({", par, pred, mod, "cp ~ add(add.sd)", "})", "}")
  eval(parse(text = txt), globalenv())
}

# `n` subjects with the dose records `dose` (time, amt, ii, ss) and observations at `tobs`; `dv(i)` and
# `wt(i, time)` give a subject's observations and weight, `classic` the event ids instead of the ss column
.carrySsDat <- function(n, dose, tobs, dv, wt, classic = FALSE) {
  one <- function(i) {
    x <- data.frame(
      id = i,
      time = c(dose$time, tobs),
      evid = rep(c(1, 0), c(nrow(dose), length(tobs))),
      amt = c(dose$amt, 0 * tobs),
      ii = c(dose$ii, 0 * tobs),
      ss = c(dose$ss, 0 * tobs),
      dv = c(0 * dose$time, dv(i))
    )
    x$wt <- wt(i, x$time)
    if (classic) {
      x$evid <- ifelse(x$evid == 0, 0, c(101, 110, 120)[x$ss + 1])
      x$ss <- NULL
    }
    x[order(x$time), ]
  }
  do.call(rbind, lapply(seq_len(n), one))
}

# A fit at the initial estimates, solved to `tol`; `rx` are more rxControl() arguments
.carrySsFit <- function(mod, data, est = "focei", ..., tol = 1e-12, rx = list()) {
  rx <- c(list(atol = tol, rtol = tol, ssAtol = tol, ssRtol = tol), rx)
  control <- list(
    print = 0L,
    covMethod = "",
    calcTables = FALSE,
    maxOuterIterations = 0L,
    ...,
    rxControl = do.call(rxode2::rxControl, rx)
  )
  control <- do.call(switch(est, focei = nlmixr2est::foceiControl, laplace = nlmixr2est::laplaceControl), control)
  suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(mod, data, est = est, control = control)))
}

# without etas: weight on cl and v or no covariate, and one subject whose second dose has `ss`
.carryNoEtaMod <- function(wt = TRUE) {
  .carrySsMod(
    TRUE,
    "tcl <- 0.1; tv <- 2.3; add.sd <- 0.5",
    if (wt) "cl <- exp(tcl) * (wt / 70)^0.75; v <- exp(tv) * (wt / 70)^0.9" else "cl <- exp(tcl); v <- exp(tv)"
  )
}
.carryNoEtaDat <- function(ss) {
  tobs <- c(1, 4, 8, 13, 15, 19, 26)
  .carrySsDat(
    1,
    data.frame(time = c(0, 12), amt = 100, ii = c(0, 12), ss = c(0, ss)),
    tobs,
    function(i) 9 * exp(-0.07 * (tobs %% 12)),
    function(i, time) 60 * (1 + 0.02 * time)
  )
}
