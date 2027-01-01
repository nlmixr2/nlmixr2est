# linCmt() sensitivity carry: event-modifier (f()/alag()) channels --
# detection, generated text and the gradient
# against finite differences on eta through a real rxSolve() of the
# generated inner model.  Fit-level validation against the ODE reference is
# in test-focei-lincmt-carry-jump-fit.R; shared fixtures in
# helper-lincmt-carry.R.  Every test needs an rxode2 with the carry sentinels
# and the jump pin (which1=-8) and skips cleanly without them.

# rxode2 emits a hidden record (evid 8) at an alag() dose's data time
.carryLagKnotRecord <- function() {
  .m <- rxode2::rxode2("alag(depot) <- 1\nd/dt(depot) <- -depot")
  .d <- data.frame(id = 1, time = 0:1, amt = c(1, 0), evid = c(1, 0), cmt = 1)
  any(rxode2::etTrans(.d, .m)$EVID == 8L)
}

.carryJumpCapable <- function() {
  .rxFoceiLinCmtCarryCapable() && .rxFoceiLinCmtCarryJumpCapable()
}

test_that("f()/alag() etas on a time-varying kernel become carry pairs", {
  skip_if_not(.carryJumpCapable())
  p <- .foceiLinCmtCarryPairs(.carryUiJump())
  if (.rxFoceiLinCmtDoseDirs()) {
    # the kernel's own dose sensitivities follow the covariate: the slot channel alone
    expect_equal(p$slot, 1L)
    expect_true(is.na(p$fD) && is.na(p$lagD))
    return(invisible())
  }
  # eta.cl: slot channel; eta.f: event-only (F depends on wt through dlnF)
  expect_equal(p$slot[1:2], c(1L, NA))
  expect_true(all(is.na(p$fD[-2])) && !is.na(p$fD[2]))
  expect_equal(p$fCmt[2], "depot")
  # eta.lag: event-only (lag on a time-varying kernel)
  expect_equal(nrow(p), 3L)
  expect_true(all(is.na(p$lagD[-3])) && !is.na(p$lagD[3]))
  expect_equal(p$lagCmt[3], "depot")
})

test_that("a multiplicative f() with a covariate is exact without the carry", {
  skip_if_not(.carryJumpCapable())
  # F = h(wt) exp(eta): every input scales with exp(eta), so pred * dlnF
  # is exact across the covariate change; no pair is made for eta.f
  mod <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tka <- log(1.2)
      tf <- -0.5
      eta.f ~ 0.1
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      ka <- exp(tka)
      f(depot) <- exp(tf + eta.f) * (wt / 70)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  p <- .foceiLinCmtCarryPairs(suppressMessages(nlmixr2est::nlmixr2(mod)))
  expect_equal(nrow(p), 0L)
  # each dose has its own f(), so only the relative derivative is right
  ev <- .carryEv()
  ev$cmt <- 1
  expect_gt(length(unique(ev$wt)), 1L)
  .p <- c(
    "THETA[1]" = log(2),
    "THETA[2]" = log(20),
    "THETA[3]" = log(1.2),
    "THETA[4]" = -0.5,
    "THETA[5]" = 0.5,
    "ETA[1]" = 0.1
  )
  expect_lt(max(.carryJumpFd(mod, .p, ev)$err), 1e-6)
})

test_that("a lag on a constant kernel keeps the #920 term (no pair)", {
  skip_if_not(.carryJumpCapable())
  mod <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tka <- log(1.2)
      tlag <- log(0.5)
      eta.lag ~ 0.1
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      ka <- exp(tka)
      alag(depot) <- exp(tlag + eta.lag)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  p <- .foceiLinCmtCarryPairs(suppressMessages(nlmixr2est::nlmixr2(mod)))
  expect_equal(nrow(p), 0L)
})

test_that("a covariate-driven alag() is rejected (bias to the status quo)", {
  skip_if_not(.carryJumpCapable())
  mod <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tka <- log(1.2)
      tlag <- log(0.5)
      eta.cl ~ 0.1
      eta.lag ~ 0.1
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
      v <- exp(tv)
      ka <- exp(tka)
      alag(depot) <- exp(tlag + eta.lag) * (wt / 70)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  p <- .foceiLinCmtCarryPairs(suppressMessages(nlmixr2est::nlmixr2(mod)))
  expect_equal(p$eta, "ETA_1_")
})

test_that("the jump block is emitted with the pin, amounts/lag trackers and indicators", {
  skip_if_not(.carryJumpCapable())
  skip_if(.rxFoceiLinCmtDoseDirs(), "the kernel's dose sensitivities replace the jump block")
  txt <- suppressMessages(.carryUiJump()$foceiEnv)$..inner
  expect_true(grepl(", -8, 0,", txt, fixed = TRUE))
  expect_true(grepl("rx_lcCarryPin_~", txt, fixed = TRUE))
  expect_true(grepl("rx_lcCarryD0_~(rx_lcCarryA0_-rx_lcCarryPA0_)", txt, fixed = TRUE))
  expect_true(grepl("rx_lcCarryUA0_~", txt, fixed = TRUE))
  expect_equal(lengths(regmatches(txt, gregexpr("rx_lcCarryAdv_~", txt))), 1L)
  expect_true(grepl("rx__sens_rx_pred__BY_ETA_2___=rx_lcCarryS1r1_/", txt))
  for (.v in c("rx_lcCarryDel_~ifelse(", "rx_lcCarryKP1_~", "rx_lcCarryUL0_~", "BY_ETA_3___=rx_lcCarryS2r1_/")) {
    expect_true(grepl(.v, txt, fixed = TRUE), label = .v)
  }
})

test_that("a model with no jump channel emits no pin or trackers", {
  skip_if_not(.carryJumpCapable())
  txt <- suppressMessages(.carryUiCov()$foceiEnv)$..inner
  expect_false(grepl("rx_lcCarryPin_", txt, fixed = TRUE))
  expect_false(grepl("rx_lcCarryA0_", txt, fixed = TRUE))
})

# exact, or NA for both etas of the dose (eta.f and eta.lag) where the kernel refuses: by direction it has no
# derivative for a dose whose landing reads other covariates than its record (a fit solves such a model as ODEs,
# .linCmtDoseDirsWhy())
.expectLagErr <- function(err, label) {
  if (.rxFoceiLinCmtDoseDirs() && all(is.na(err[2:3]))) {
    err <- err[1]
  }
  expect_false(anyNA(err), label = label)
  expect_lt(max(err), 1e-6, label = label)
}

test_that("f()+alag()+covariate gradients match FD for every eta; naive fails cl and lag", {
  skip_if_not(.carryJumpCapable())
  ev <- .carryEv()
  ev$cmt <- 1
  rC <- .carryJumpFd(.carryModJump, .carryJumpPars, ev)
  expect_lt(max(rC$err), 1e-6)
  rN <- .carryJumpFd(.carryModJump, .carryJumpPars, ev, carry = "none")
  expect_gt(rN$err[1], 1e-3)
  # the lag's own read follows the covariate; -9 did not
  if (.rxFoceiLinCmtDoseDirs()) {
    expect_lt(rN$err[3], 1e-6)
  } else {
    expect_gt(rN$err[3], 1e-3)
  }
  # locf and midpoint read each covariate over its interval, the lag's
  # kernel term included; with wt stepping at doses and between them
  evObs <- ev
  evObs$wt <- ifelse(evObs$time < 10, 70, ifelse(evObs$time < 27, 85, 100))
  for (.i in c("locf", "midpoint")) {
    rL <- .carryJumpFd(.carryModJump, .carryJumpPars, ev, interp = .i)
    .expectLagErr(rL$err, .i)
    rL <- .carryJumpFd(.carryModJump, .carryJumpPars, evObs, interp = .i)
    .expectLagErr(rL$err, paste(.i, "wt between doses"))
  }
})

test_that("a lagged dose's data time splits its intervals as rxode2 reads them", {
  skip_if_not(.carryJumpCapable())
  # rxode2 keeps a lagged dose's data time as a hidden record (#1584), so
  # the carry's intervals split there with no knot handling of its own; a
  # lag past the next record puts it before an observation
  skip_if_not(.carryLagKnotRecord())
  evObs <- .carryEv()
  evObs$cmt <- 1
  evObs$wt <- ifelse(evObs$time < 10, 70, ifelse(evObs$time < 27, 85, 100))
  for (.lag in c(0.5, 10)) {
    .p <- .carryJumpPars
    .p["THETA[5]"] <- log(.lag)
    for (.i in c("nocb", "locf", "midpoint")) {
      rL <- .carryJumpFd(.carryModJump, .p, evObs, interp = .i)
      .expectLagErr(rL$err, paste(.i, "lag", .lag))
    }
  }
})

test_that("an additive f() shape with a covariate needs the carry and matches FD", {
  skip_if_not(.carryJumpCapable())
  mod <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tka <- log(1.2)
      tf <- 0
      eta.f ~ 0.1
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      ka <- exp(tka)
      f(depot) <- expit(tf + eta.f + (wt - 70) / 70)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  ev <- .carryEv()
  ev$cmt <- 1
  pars <- c(
    `THETA[1]` = log(2),
    `THETA[2]` = log(20),
    `THETA[3]` = log(1.2),
    `THETA[4]` = 0,
    `THETA[5]` = 0.5,
    `ETA[1]` = 0.3
  )
  p <- .foceiLinCmtCarryPairs(suppressMessages(nlmixr2est::nlmixr2(mod)))
  if (.rxFoceiLinCmtDoseDirs()) {
    expect_equal(nrow(p), 0L)
  } else {
    expect_equal(nrow(p), 1L)
    expect_true(isTRUE(p$fCov))
  }
  rC <- .carryJumpFd(mod, pars, ev)
  expect_lt(max(rC$err), 1e-6)
  rN <- .carryJumpFd(mod, pars, ev, carry = "none")
  # by direction each dose has the derivative of its own record
  if (.rxFoceiLinCmtDoseDirs()) {
    expect_lt(max(rN$err), 1e-6)
  } else {
    expect_gt(max(rN$err), 1e-3)
  }
})
