# #1903: the fast = TRUE gradient of an ll() endpoint on a time-varying linCmt() slot.  The carry
# supplies only the first and second derivatives of the concentration, so the outer model has no
# third-order block (dH/dX is differenced) and the gradient matches central differences.  The
# log-density goes through the chain rule with the concentration as one of its arguments.
# Shared fixtures in helper-lincmt-carry.R / helper-lincmt-carry-ll.R.

.carryLlGradFit <- function(mod, dv, est = "focei") {
  dat <- .carryFitDat()
  dat$dv <- 0
  dat$dv[dat$evid == 0] <- dv
  suppressMessages(suppressWarnings(nlmixr2est::nlmixr2(
    mod,
    dat,
    est,
    nlmixr2est::foceiControl(
      print = 0L,
      covMethod = "",
      fast = TRUE,
      maxOuterIterations = 0L,
      calcTables = FALSE,
      epsilon = 1e-12,
      linCmtSensCarry = "auto",
      etaNudge = 0,
      etaNudge2 = 0,
      rxControl = rxode2::rxControl(
        covsInterpolation = "nocb",
        atol = 1e-12,
        rtol = 1e-12,
        atolSens = 1e-12,
        rtolSens = 1e-12
      )
    )
  )))
}

.carryLlGradCheck <- function(f, tol) {
  th <- f$theta * 1.02
  om <- f$omega * 1.1
  g <- nlmixr2ObjGrad(f, theta = th, omega = om)
  expect_gt(attr(g, "nAnalyticGradDirect"), 0L)
  for (p in names(th)) {
    h <- 1e-3 * max(abs(th[[p]]), 1)
    tp <- th
    tm <- th
    tp[[p]] <- tp[[p]] + h
    tm[[p]] <- tm[[p]] - h
    fp <- nlmixr2ObjGrad(f, theta = tp, omega = om)$objective
    fm <- nlmixr2ObjGrad(f, theta = tm, omega = om)$objective
    fd <- (fp - fm) / (2 * h)
    expect_equal(g$gradient[[p]], fd, tolerance = tol, info = p)
  }
}

test_that("a carried ll() outer model has no third-order block", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not(.foceiLinCmtHasSecondOrder())
  ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(.carryModLlPois)))
  # the inner model's carry states, as a fit records them
  rxode2::rxAssignControlValue(ui, "foceiLinCmtCarryN", 1L)
  d <- .foceiOuterDirsLL(ui)
  am <- suppressMessages(.foceiAnalyticAugModelDirs(ui, d$dirs, third = TRUE))
  expect_true(inherits(am$augMod, "rxode2"))
  txt <- rxode2::rxNorm(am$augMod)
  expect_true(grepl("rx_lcConc_", txt, fixed = TRUE))
  expect_false(grepl("rx_f3_", txt, fixed = TRUE))
  expect_false(grepl("rx_u[0-9]+f3_", txt))
  # the chain-rule route: the concentration is an argument u, its derivatives are the carried ones
  expect_false(is.null(am$cols$lap))
  expect_length(am$cols$f2, 0L)
  expect_false(grepl("rx_f2_", txt, fixed = TRUE))
  expect_true(grepl("rx_u1f2_ETA_1__ETA_1_=rx_ecC1_1_", txt, fixed = TRUE))
})

test_that("a carried ll() fast gradient matches central differences", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not(.foceiLinCmtHasSecondOrder())
  dv <- rep(c(3, 2.5, 2, 1.5), 6) + rep(c(0.2, -0.1, 0.3, 0, -0.2, 0.1), each = 4)
  .carryLlGradCheck(.carryLlGradFit(.carryModLlNorm, dv), 1e-4)
  .carryLlGradCheck(.carryLlGradFit(.carryModLlPois, rep(c(4, 3, 2, 1), 6)), 1e-4)
})

test_that("a carried Gaussian Laplace fast gradient matches central differences", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not(.foceiLinCmtHasSecondOrder())
  dv <- rep(c(3, 2.5, 2, 1.5), 6) + rep(c(0.2, -0.1, 0.3, 0, -0.2, 0.1), each = 4)
  .carryLlGradCheck(.carryLlGradFit(.carryModCov, dv, "laplace"), 1e-4)
})
