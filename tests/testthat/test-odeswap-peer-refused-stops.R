# nlm and the SAEM phi1 pool stop when rxode2's rxPeerSolvable() refuses the
# pred model they solve, and a refused hess2 falls back to the FD phi1 Hessian
# (#1978).  No model the suite fits is refused naturally, so the refusal is
# forced for one pool slot through odeSwapPeerForceDeny_().
.peerSlotPred <- 1L
.peerSlotHess2 <- 3L

.peerDeny <- function(slot) odeSwapPeerForceDeny_(bitwShiftL(1L, slot))

.peerNlmMod <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl)
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.peerSaemMod <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    lsd <- fixed(log(0.7))
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    d / dt(depot) <- -ka * depot
    d / dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    sd <- exp(lsd)
    ll(err) ~ -lsd - 0.5 * log(2 * pi) - 0.5 * ((DV - cp) / sd)^2
  })
}

.peerSaemFit <- function() {
  suppressWarnings(suppressMessages(nlmixr2(
    .peerSaemMod,
    nlmixr2data::theo_sd,
    "saem",
    saemControl(nBurn = 5, nEm = 5, print = 0, calcTables = FALSE, seed = 42, phi1Hessian = TRUE)
  )))
}

test_that("nlm stops when its predOnly model is refused as a pool peer (#1978)", {
  skip_on_cran()
  skip_if_not(isTRUE(.rxode2Optional()[["peerSolvable"]]), "rxode2 without rxPeerSolvable()")
  .dat <- .carryFitDat()
  .dat$dv <- 1 + 0.3 * .dat$time^0.1
  .ctl <- nlmControl(print = 0, calcTables = FALSE)
  .old <- .peerDeny(.peerSlotPred)
  on.exit(odeSwapPeerForceDeny_(.old), add = TRUE)
  .refused0 <- .odeSwapInfo()$peerRefusedN
  expect_error(
    suppressWarnings(suppressMessages(nlmixr2(.peerNlmMod, .dat, est = "nlm", control = .ctl))),
    "the 'predOnly' model cannot share the solve pool",
    fixed = TRUE
  )
  expect_gt(.odeSwapInfo()$peerRefusedN, .refused0)
  # without the forced refusal the same fit runs
  odeSwapPeerForceDeny_(0L)
  .fit <- suppressWarnings(suppressMessages(nlmixr2(.peerNlmMod, .dat, est = "nlm", control = .ctl)))
  expect_true(is.finite(.fit$objf))
})

test_that("SAEM phi1 stops when its pred model is refused as a pool peer (#1978)", {
  skip_on_cran()
  skip_if_not(isTRUE(.rxode2Optional()[["peerSolvable"]]), "rxode2 without rxPeerSolvable()")
  .old <- .peerDeny(.peerSlotPred)
  on.exit(odeSwapPeerForceDeny_(.old), add = TRUE)
  .refused0 <- .odeSwapInfo()$peerRefusedN
  expect_error(.peerSaemFit(), "the 'predNoLhs' model cannot share the solve pool", fixed = TRUE)
  expect_gt(.odeSwapInfo()$peerRefusedN, .refused0)
})

test_that("SAEM phi1 falls back to the FD Hessian when hess2 is refused (#1978)", {
  skip_on_cran()
  skip_if_not(isTRUE(.rxode2Optional()[["peerSolvable"]]), "rxode2 without rxPeerSolvable()")
  .old <- .peerDeny(.peerSlotHess2)
  on.exit(odeSwapPeerForceDeny_(.old), add = TRUE)
  .refused0 <- .odeSwapInfo()$peerRefusedN
  .fit <- .peerSaemFit()
  # the hess2 peer was built and asked about, then declined rather than fatal
  expect_false(is.null(attr(.fit$saem, "saem.cfg")$opt$saemPhi1Hess2))
  expect_gt(.odeSwapInfo()$peerRefusedN, .refused0)
  expect_true(is.finite(.fit$objf))
})
