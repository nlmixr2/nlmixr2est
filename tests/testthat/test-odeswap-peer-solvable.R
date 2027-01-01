# A pool peer whose linCmt() layout differs from the solved model's is refused
# through rxode2's rxPeerSolvable() rather than solved wrong (#1936).
test_that("the solve pool refuses a peer rxPeerSolvable() refuses (#1936)", {
  skip_on_cran()
  skip_if_not(isTRUE(.rxode2Optional()[["peerSolvable"]]), "rxode2 without rxPeerSolvable()")
  on.exit(tablePoolFree_(), add = TRUE)
  .e <- rxode2::et(amt = 100, time = 0) |>
    rxode2::et(seq(0, 24, by = 4))
  .p <- c(ka = 0.5, cl = 1, v = 10, ke0 = 0.3)
  .mixed <- rxode2::rxode2({
    cp <- linCmt(ka, cl, v)
    d / dt(eff) <- ke0 * (central / v - eff)
  })
  .same <- rxode2::rxode2({
    cp <- 2 * linCmt(ka, cl, v)
    d / dt(eff) <- ke0 * (central / v - eff)
  })
  .ode <- rxode2::rxode2({
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - cl / v * central
    d / dt(eff) <- ke0 * (central / v - eff)
    cp <- central / v
  })
  rxode2::rxSolve(.mixed, .p, .e)
  .slotDeny <- function() {
    .m <- .odeSwapInfo()$models
    .m$deny[.m$name %in% "tablePred"]
  }
  .asked0 <- .odeSwapInfo()$peerAskedN
  .refused0 <- .odeSwapInfo()$peerRefusedN
  # the same linCmt() layout pools
  tablePoolDeclare_(NULL, .same)
  expect_true(tablePoolRegister_(NULL, .same)[["predOnly"]])
  expect_equal(.slotDeny(), 0L)
  expect_gt(.odeSwapInfo()$peerAskedN, .asked0)
  expect_equal(.odeSwapInfo()$peerRefusedN, .refused0)
  # a pure-ODE peer of a mixed linCmt() model is declined, not solved
  tablePoolDeclare_(NULL, .ode)
  expect_false(tablePoolRegister_(NULL, .ode)[["predOnly"]])
  expect_equal(.slotDeny(), 4L)
  expect_gt(.odeSwapInfo()$peerRefusedN, .refused0)
})

test_that("a carried linCmt() fit pools a pred peer that drops only the carry states (#1936)", {
  skip_on_cran()
  skip_if_not(isTRUE(.rxode2Optional()[["peerSolvable"]]), "rxode2 without rxPeerSolvable()")
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  .dat <- .carryFitDat()
  .dat$dv <- 1
  .asked0 <- .odeSwapInfo()$peerAskedN
  .refused0 <- .odeSwapInfo()$peerRefusedN
  .fit <- suppressWarnings(suppressMessages(
    nlmixr2(.carryModCov, .dat, est = "focei", control = .carryFitCtl("auto", 0L))
  ))
  expect_true(is.finite(.fit$objective))
  # the pred model is the carried inner model without its carry states, a peer
  # ind_solve() solves in closed form (nlmixr2/rxode2#2436)
  .m <- .odeSwapInfo()$models
  expect_lt(.m$neq[.m$name %in% "pred"], .m$neq[.m$name %in% "inner"])
  expect_gt(.odeSwapInfo()$peerAskedN, .asked0)
  expect_equal(.odeSwapInfo()$peerRefusedN, .refused0)
})
