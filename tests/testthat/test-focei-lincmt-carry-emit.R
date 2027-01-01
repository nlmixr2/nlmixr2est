# Phase 3b.3: codegen substitution for the linCmt() sensitivity carry --
# the generated model text.  Numeric gradient checks of that text are in
# test-focei-lincmt-carry-emit-fd.R; shared fixtures in helper-lincmt-carry.R.
#
# The substitution needs an rxode2 with the carry sentinels (linCmtB
# which1=-5/-6/-7, detected via linCmtCarryLiveTest) -- those tests skip
# cleanly on a released rxode2 without them.  The inert-hook test (a model
# with no eligible pair generates identical text with the carry enabled and
# disabled) runs everywhere.

test_that("carry-eligible model generates the substituted carry block", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  .ui <- .carryUiCov()
  .s <- .ui$foceiEnv
  .inner <- .s$..inner
  expect_true(grepl("rx_lcCarryAdv_~linCmtB(", .inner, fixed = TRUE))
  expect_true(grepl(", -5, 0,", .inner, fixed = TRUE))
  expect_true(grepl("rx_lcCarryS0r0_~linCmtB(", .inner, fixed = TRUE))
  expect_true(grepl("rx__sens_rx_pred__BY_ETA_1___=rx_lcCarryS0r0_/", .inner))
  # the naive Jg-based line for the eligible pair must be gone
  expect_false(grepl("rx__sens_rx_pred__BY_ETA_1___=rx_expr_[0-9]+\\*linCmtB", .inner))
})

test_that("two simultaneous pairs are both substituted with one advance", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  .inner <- .carryUiTwoPair()$foceiEnv$..inner
  expect_true(grepl("rx__sens_rx_pred__BY_ETA_1___=rx_lcCarry", .inner))
  expect_true(grepl("rx__sens_rx_pred__BY_ETA_2___=rx_lcCarry", .inner))
  expect_equal(lengths(regmatches(.inner, gregexpr("rx_lcCarryAdv_~", .inner))), 1L)
})

test_that("the naive build does not contain the carry block", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  .sN <- .carrySetControl(.carryUiCov(), "none")$foceiEnv
  expect_false(grepl("rx_lcCarryAdv_", .sN$..inner))
})

test_that("a model with no eligible pair generates identical text with carry on and off", {
  # runs regardless of rxode2 capability: with no eligible pair the hook
  # must be inert either way
  .tA <- .carrySetControl(.carryUiNoCov(), "auto")$foceiEnv$..inner
  .tN <- .carrySetControl(.carryUiNoCov(), "none")$foceiEnv$..inner
  expect_identical(.tA, .tN)
  expect_false(grepl("rx_lcCarry", .tA))
})

test_that("the model cache digest keys covsInterpolation (linear skips the carry)", {
  # runs regardless of rxode2 capability: a locf build must never be reused
  # for a linear fit of the same model, or vice versa
  .mk <- function(interp) {
    .ui <- rxode2::.copyUi(.carryUiCov())
    .ctl <- nlmixr2est::foceiControl(
      rxControl = rxode2::rxControl(covsInterpolation = interp)
    )
    assign("control", .ctl, envir = .ui)
    .ui
  }
  expect_false(identical(
    .mk("locf")$foceiModelDigest,
    .mk("linear")$foceiModelDigest
  ))
  expect_identical(.mk("locf")$foceiModelDigest, .mk("locf")$foceiModelDigest)
})

test_that("the model cache digest keys the carry column count", {
  # pairs past the loaded rxode2's columns are dropped by a direct build, so an
  # 8-column build must never be reused under a 32-column rxode2
  local_mocked_bindings(.rxFoceiLinCmtCarryMaxPairs = .carryCap8)
  .d8 <- .carryUiCov()$foceiModelDigest
  local_mocked_bindings(.rxFoceiLinCmtCarryMaxPairs = .carryCap32)
  .d32 <- .carryUiCov()$foceiModelDigest
  expect_false(identical(.d8, .d32))
  expect_identical(.carryUiCov()$foceiModelDigest, .d32)
})

test_that("the model cache digest keys the steady-state reads", {
  # the inner model gets the which1 = -15 line only with an rxode2lincmt that
  # has it, and the outer model depends on the direction carry
  local_mocked_bindings(.rxFoceiLinCmtCarrySsPartCapable = function() FALSE)
  .d0 <- .carryUiCov()$foceiModelDigest
  local_mocked_bindings(.rxFoceiLinCmtCarrySsPartCapable = function() TRUE)
  .d1 <- .carryUiCov()$foceiModelDigest
  expect_false(identical(.d0, .d1))
  .ui <- .carrySetControl(.carryUiCov(), "auto")
  .d2 <- .ui$foceiModelDigest
  rxode2::rxAssignControlValue(.ui, "foceiLinCmtSsNoGrad", TRUE)
  expect_false(identical(.ui$foceiModelDigest, .d2))
})

test_that("more than four carry-eligible pairs fails loudly at model build", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # five pairs and their five trackers need 10 of an 8-column rxode2's
  local_mocked_bindings(.rxFoceiLinCmtCarryMaxPairs = .carryCap8)
  five <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tq <- log(1)
      tv2 <- log(30)
      tq2 <- log(0.5)
      tv3 <- log(40)
      tka <- log(1)
      eta.cl ~ 0.1
      eta.v ~ 0.1
      eta.q ~ 0.1
      eta.v2 ~ 0.1
      eta.ka ~ 0.1
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
      v <- exp(tv) * (wt / 70) * exp(eta.v)
      q <- exp(tq) * (wt / 70)^0.75 * exp(eta.q)
      v2 <- exp(tv2) * (wt / 70) * exp(eta.v2)
      q2 <- exp(tq2)
      v3 <- exp(tv3)
      ka <- exp(tka) * (wt / 70) * exp(eta.ka)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  ui <- .carrySetControl(nlmixr2est::nlmixr2(five), "auto")
  expect_equal(nrow(.foceiLinCmtCarryPairs(ui)), 5L)
  s <- ui$foceiEtaS
  expect_error(
    .rxFoceiLinCmtCarryPairsForBuild(
      list(ui),
      s,
      paste0("ETA_", seq_len(s$..maxEta), "_")
    ),
    "need 10 carry columns (8 available)",
    fixed = TRUE
  )
  # (inside the HdEta build the error is re-raised by the progress abort as
  # "Aborted calculation", which escapes expect_error -- the direct call
  # above is what pins the message)
})

test_that("an eta that also drives a modeled alag() is carried with a lag channel", {
  skip_if_not(.rxFoceiLinCmtCarryCapable() && .rxFoceiLinCmtCarryJumpCapable())
  lagged <- function() {
    ini({
      tka <- log(1)
      tcl <- log(2)
      tv <- log(20)
      tlag <- log(0.2)
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.5
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
      v <- exp(tv) * (wt / 70) * exp(eta.v)
      alag(depot) <- exp(tlag + eta.cl)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  ui <- .carrySetControl(nlmixr2est::nlmixr2(lagged), "auto")
  h <- ui$foceiHdEta$..HdEta
  l1 <- h[grepl("BY_ETA_1___=", h, fixed = TRUE)]
  l2 <- h[grepl("BY_ETA_2___=", h, fixed = TRUE)]
  # eta.cl (ETA_1_) drives the slot AND the lag: the #920 -3 term is gone,
  # the pair carries both channels (lag tracker + pin emitted)
  expect_false(any(grepl("-3, -3", l1, fixed = TRUE)))
  if (.rxFoceiLinCmtDoseDirs()) {
    # the kernel's own dose sensitivity stands beside the slot's carry
    expect_true(any(grepl(",-16,", gsub(" ", "", l1), fixed = TRUE)))
  } else {
    expect_true(any(grepl("rx_lcCarryLg0_", l1, fixed = TRUE)))
    expect_true(any(grepl("rx_lcCarryPin_", l1, fixed = TRUE)))
  }
  expect_true(any(grepl("rx__sens_rx_pred__BY_ETA_1___=rx_lcCarryS0r1_/", l1)))
  # eta.v (ETA_2_) is carried as before
  expect_true(any(grepl("rx_lcCarry", l2)))
})

# the inner model text of the covariate carry model under `interp`
.carryInnerTxt <- function(interp) {
  .ui <- rxode2::.copyUi(.carryUiCov())
  .ctl <- nlmixr2est::foceiControl(rxControl = rxode2::rxControl(covsInterpolation = interp))
  assign("control", .ctl, envir = .ui)
  .ui$foceiEnv$..inner
}

test_that("the interval-covariate probe runs only for a covariate that needs its answer", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # (the probe compiles and solves a model)
  local_mocked_bindings(.rxFoceiLinCmtIntervalCovs = function() stop("probed"))
  expect_null(.rxFoceiLinCmtCarryCovInterval(character(0), character(0)))
  expect_null(.rxFoceiLinCmtCarryCovInterval("wt", c(wt = "nocb")))
  expect_error(.rxFoceiLinCmtCarryCovInterval("wt", c(wt = "locf")), "probed")
  .ui <- function(...) {
    .u <- rxode2::rxUiDecompress(rxode2::assertRxUi(function() {
      ini({
        tcl <- 1
        eta.cl ~ 0.1
        add.sd <- 0.5
      })
      model({
        cl <- exp(tcl + eta.cl) * wt
        v <- 10
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }))
    assign("control", foceiControl(rxControl = rxode2::rxControl(...)), envir = .u)
    .u
  }
  expect_identical(.rxFoceiLinCmtCarryMidCovs(.ui(covsInterpolation = "locf")), character(0))
  expect_error(.rxFoceiLinCmtCarryMidCovs(.ui(covsInterpolation = "midpoint")), "probed")
})

test_that("the advance reads the interval's covariates as the loaded rxode2 solves them", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # an rxode2 with interval covariates (rxode2 PR 1517) advances an interval
  # with its own covariates; an older one with the end record's under every
  # interpolation, which the carry then reads
  .own <- .rxFoceiLinCmtIntervalCovs()
  expect_identical(grepl("rx_lcCovI_wt_~rx_lcLag_wt_", .carryInnerTxt("locf"), fixed = TRUE), .own)
  expect_identical(
    grepl("rx_lcCovI_wt_~0.5*(rx_lcLag_wt_+rx_lcN_wt)", .carryInnerTxt("midpoint"), fixed = TRUE),
    .own
  )
  expect_false(grepl("rx_lcCovI", .carryInnerTxt("nocb"), fixed = TRUE))
  # a subject's first record reads its own value, not lag0()'s 0 (#1819)
  expect_identical(
    grepl("rx_lcLag_wt_~(NEWIND==1)*rx_lcCov_wt_+(NEWIND!=1)*lag0(rx_lcCov_wt_)", .carryInnerTxt("locf"), fixed = TRUE),
    .own
  )
})
