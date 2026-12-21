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
      expect_equal(.x[1:9], .o3(a), tolerance = 1e-12, info = .info)
      expect_equal(.x[10:14], .num4(a), tolerance = 1e-6, info = .info)
    }
  })
  test_that("order-4 censored partials: a row with no censored form gives NA", {
    expect_true(all(is.na(.o4(.case(12)))))
    expect_true(all(is.na(.o4(.case(162, cens = 0)))))
  })
})
