nmTest({
  # The order-4 partials of a censored row the Laplace sweep Hessian reads (src/censTaylor.h,
  # censTaylorPartials4): orders 1-3 are the gradient's (foceiLapCensPartials), order 4 is the central
  # difference of the analytic third order (#1871).
  .o3 <- function(a) foceiLapCensPartials(a$cens, a$dv, a$lim, a$f, a$r, a$yj, a$lam, a$lo, a$hi, a$nu)
  .o4 <- function(a) foceiLapCensPartials4(a$cens, a$dv, a$lim, a$f, a$r, a$yj, a$lam, a$lo, a$hi, a$nu)
  .num4 <- function(a) {
    .d <- function(k, i) {
      e <- 1e-5 * max(1, abs(c(a$f, a$r)[k]))
      .s <- function(h) .o3(utils::modifyList(a, if (k == 1L) list(f = a$f + h) else list(r = a$r + h)))[i]
      (.s(e) - .s(-e)) / (2 * e)
    }
    # rho_ffff, rho_fffr, rho_ffrr, rho_frrr, rho_rrrr from rho_fff, rho_ffr, rho_frr, rho_rrr (out[6..9])
    c(.d(1, 6), .d(2, 6), .d(2, 7), .d(2, 8), .d(2, 9))
  }
  # yj = 10 * (distribution - 1) + transform (see test-focei-ll-cens-partials.R)
  .case <- function(yj, cens = 1, lim = -Inf, dv = 3, f = 3.5, r = 0.4, lam = 1, lo = 0, hi = 10, nu = 0) {
    list(cens = cens, dv = dv, lim = lim, f = f, r = r, yj = yj, lam = lam, lo = lo, hi = hi, nu = nu)
  }
  test_that("order-4 censored partials: orders 1-3 as the gradient's, order 4 as differences of order 3", {
    cases <- list(
      .case(162),
      .case(162, lim = 0.5),
      .case(162, cens = 0, lim = 1),
      .case(162, dv = 1, f = 4, r = 0.1),
      .case(42, nu = 5),
      .case(42, nu = 5, lim = 0.5),
      .case(42, nu = 5, cens = 0, lim = 4),
      .case(122, nu = 1, cens = -1, f = 2.5),
      .case(160, cens = -1, f = 2.5, lam = 0.5),
      .case(163, lim = 1, r = 0.2),
      .case(161, lam = 0.3, dv = -1, f = -0.5),
      .case(165, lam = 0.7),
      .case(166),
      .case(167, lam = 1.4)
    )
    for (a in cases) {
      .info <- paste0("yj=", a$yj, " cens=", a$cens, " lim=", a$lim)
      .x <- .o4(a)
      expect_true(all(is.finite(.x)), info = .info)
      expect_equal(.x[1:9], .o3(a), tolerance = 1e-12, info = .info)
      expect_equal(.x[10:14], .num4(a), tolerance = 1e-6, info = .info)
    }
  })
  test_that("order-4 censored partials of a Yeo-Johnson prediction at 0 are the right-hand ones (#2336)", {
    cases <- list(
      .case(161, lam = 0.3, dv = -1, f = 0),
      .case(161, lam = 1.6, cens = -1, dv = 1, f = 0),
      .case(161, lam = 0, dv = -1, lim = -1.5, f = 0),
      .case(161, lam = 2, cens = 0, dv = -1, lim = -1.5, f = 0),
      .case(41, lam = 0.3, dv = -1, f = 0, nu = 5)
    )
    for (a in cases) {
      .info <- paste0("yj=", a$yj, " lam=", a$lam, " cens=", a$cens, " lim=", a$lim)
      .at <- function(f) .o4(utils::modifyList(a, list(f = f)))
      .x <- .at(0)
      expect_equal(.x, .at(1e-9), tolerance = 1e-6, info = .info)
      # from the left only rho_fff, rho_ffff and rho_fffr differ: the transform's third derivative jumps by
      # 2 (lam - 1) and its fourth by 6 (lam - 1)^2
      .l1 <- a$lam - 1
      .jump <- numeric(14)
      .jump[6] <- 2 * .l1 * .x[1]
      .jump[10] <- 8 * .l1 * (.x[3] - .l1 * .x[1]) + 6 * .l1^2 * .x[1]
      .jump[11] <- 2 * .l1 * .x[4]
      expect_true(all(abs(.jump[c(6, 10, 11)]) > 0.1), info = .info)
      expect_equal(.at(-1e-9), .x + .jump, tolerance = 1e-6, info = .info)
      # each side's fourth order is the derivative of its own third order
      for (f in c(-1e-3, 1e-3)) {
        .s <- utils::modifyList(a, list(f = f))
        expect_equal(.o4(.s)[10:14], .num4(.s), tolerance = 1e-6, info = paste(.info, "f =", f))
      }
    }
    # Yeo-Johnson after logit / probit: its 0 is the middle of the interval
    for (yj in c(165, 167)) {
      .mid <- .o4(.case(yj, lam = 0.3, f = 5))
      expect_equal(.mid, .o4(.case(yj, lam = 0.3, f = 5 + 1e-9)), tolerance = 1e-6, info = paste("yj =", yj))
      expect_gt(max(abs(.mid - .o4(.case(yj, lam = 0.3, f = 5 - 1e-9)))), 0.01)
    }
  })
  test_that("order-4 censored partials far in a normal tail: the Mills ratio series, continuous where it starts", {
    # z = (dv - f) / sqrt(r) = -128: the fourth derivative of -log Phi is -6/x^4 + 120/x^6 - 2100/x^8 (x = -z),
    # times 1/r^2
    .a <- .o4(.case(160, dv = 1, f = 2, r = 2^-14))
    expect_equal(.a[10], (-6 / 128^4 + 120 / 128^6 - 2100 / 128^8) * 2^28, tolerance = 1e-8)
    expect_true(all(is.finite(.a)))
    # M3 and M4 (both bounds in the tail) 40 standard deviations below the prediction
    for (a in list(.case(162, dv = -40, f = 0, r = 1), .case(162, dv = -40, lim = -45, f = 0, r = 1))) {
      expect_equal(.o4(a)[10:14], .num4(a), tolerance = 1e-6, info = paste0("lim=", a$lim))
    }
    # a z whose square overflows: the objective's finite_log_prob clamps the row flat
    expect_equal(.o4(.case(162, dv = -1e160, f = 0, r = 1)), rep(0, 14))
    # (the series takes over from the phi/Phi recurrence at z = -7, where the recurrence's fourth order is good to
    # about 1e-4)
    .lo <- .o4(.case(162, dv = -7 - 1e-9, f = 0, r = 1))
    .hi <- .o4(.case(162, dv = -7 + 1e-9, f = 0, r = 1))
    expect_equal(.lo[1:5], .hi[1:5], tolerance = 1e-8)
    expect_equal(.lo, .hi, tolerance = 1e-3)
  })
  test_that("order-4 censored partials: an M4 interval in the upper tail", {
    # an M4 interval in the upper tail (z = 9 and 7) is reflected into the lower one: the first partials against the
    # interval's upper-tail probabilities (the cdfs themselves are within 1e-11 of 1)
    skip_if_not_installed("numDeriv")
    .rhoUp <- function(x) {
      s <- sqrt(x[2])
      z1 <- (9 - x[1]) / s
      z2 <- (7 - x[1]) / s
      -(log(pnorm(z2, lower.tail = FALSE) - pnorm(z1, lower.tail = FALSE)) - pnorm(-z2, log.p = TRUE))
    }
    expect_equal(.o4(.case(162, dv = 9, lim = 7, f = 0, r = 1))[1:2], numDeriv::grad(.rhoUp, c(0, 1)), tolerance = 1e-3)
  })
  test_that("order-4 censored partials: a row with no censored form gives NA", {
    expect_true(all(is.na(.o4(.case(12)))))
    expect_true(all(is.na(.o4(.case(162, cens = 0)))))
  })
})
