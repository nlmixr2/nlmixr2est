nmTest({
  # The order-3 partials of a censored row (src/censTaylor.h) against numeric derivatives of the
  # censored log-density likInner0 scores: doCensNormal1/doCensT1 on the transformed scale (#1911).
  .tr <- function(x, lam, yj, lo, hi) .Call(`_nlmixr2est_powerD`, x, lam, as.integer(yj), lo, hi)
  .rho <- function(cens, dv, lim, f, r, yj, lam, lo, hi, nu) {
    fT <- .tr(f, lam, yj, lo, hi)
    dvT <- .tr(dv, lam, yj, lo, hi)
    limT <- if (is.finite(lim)) .tr(lim, lam, yj, lo, hi) else lim
    sd <- sqrt(r)
    lc <- function(z) if (nu > 0) pt(z, nu, log.p = TRUE) else pnorm(z, log.p = TRUE)
    ld <- function(z) if (nu > 0) dt(z, nu, log = TRUE) else dnorm(z, log = TRUE)
    if (cens == 0) {
      s <- if (limT <= dvT) 1 else -1
      -(ld((dvT - fT) / sd) - log(sd) - lc(-s * (limT - fT) / sd))
    } else if (is.finite(limT)) {
      z1 <- cens * (dvT - fT) / sd
      z2 <- cens * (limT - fT) / sd
      # a limit on the wrong side of DV: likInner0's logspace_sub takes |cdf(z1) - cdf(z2)|,
      # finite_log_prob clamps an empty one
      -(log(max(abs(exp(lc(z1)) - exp(lc(z2))), .Machine$double.xmin)) - lc(-z2))
    } else {
      -lc(cens * (dvT - fT) / sd)
    }
  }
  .num <- function(a) {
    g <- function(x) do.call(.rho, utils::modifyList(a, list(f = x[1], r = x[2])))
    x0 <- c(a$f, a$r)
    h <- numDeriv::hessian(g, x0)
    d3 <- function(i, j, k) {
      e <- 1e-4 * max(1, abs(x0[k]))
      xp <- x0
      xm <- x0
      xp[k] <- xp[k] + e
      xm[k] <- xm[k] - e
      (numDeriv::hessian(g, xp)[i, j] - numDeriv::hessian(g, xm)[i, j]) / (2 * e)
    }
    c(numDeriv::grad(g, x0), h[1, 1], h[1, 2], h[2, 2], d3(1, 1, 1), d3(1, 1, 2), d3(1, 2, 2), d3(2, 2, 2))
  }
  .an <- function(a) foceiLapCensPartials(a$cens, a$dv, a$lim, a$f, a$r, a$yj, a$lam, a$lo, a$hi, a$nu)
  # yj = 10 * (distribution - 1) + transform: 2 untransformed, 0 Box-Cox, 1 Yeo-Johnson, 3 log,
  # 4 logit, 5 logit + Yeo-Johnson, 6 probit, 7 probit + Yeo-Johnson; 42 is t, 122 Cauchy, 16x dnorm
  .case <- function(yj, cens = 1, lim = -Inf, dv = 3, f = 3.5, r = 0.4, lam = 1, lo = 0, hi = 10, nu = 0) {
    list(cens = cens, dv = dv, lim = lim, f = f, r = r, yj = yj, lam = lam, lo = lo, hi = hi, nu = nu)
  }
  test_that("censored partials match numeric derivatives across M2/M3/M4, kernels and transforms", {
    skip_if_not_installed("numDeriv")
    cases <- list(
      .case(42, nu = 5),
      .case(42, nu = 5, lim = 0.5),
      .case(42, nu = 5, cens = 0, lim = 1),
      .case(42, nu = 5, cens = 0, lim = 4),
      .case(122, nu = 1, cens = -1, f = 2.5),
      .case(162),
      .case(162, lim = 0.5),
      .case(162, lim = 4),
      # a limit equal to DV: the difference term is clamped flat
      .case(162, lim = 3),
      .case(42, nu = 5, cens = -1, lim = 2),
      .case(162, cens = 0, lim = 1),
      .case(160, cens = -1, f = 2.5, lam = 0.5),
      .case(163, lim = 1, r = 0.2),
      # a non-positive prediction: the log is floored, so flat in f
      .case(163, f = -1),
      .case(161, lam = 0.3),
      .case(161, lam = 0.3, dv = -1, f = -0.5),
      .case(164),
      .case(165, lam = 0.7),
      .case(166),
      .case(167, lam = 1.4)
    )
    for (a in cases) {
      expect_equal(.an(a), .num(a), tolerance = 1e-5, info = paste0("yj=", a$yj, " cens=", a$cens, " lim=", a$lim))
    }
  })
  test_that("rows with no censored form, a missing df or an uncensored flag give NA", {
    expect_true(all(is.na(.an(.case(12)))))
    expect_true(all(is.na(.an(.case(42, nu = 0)))))
    expect_true(all(is.na(.an(.case(162, cens = 0)))))
    expect_true(all(is.na(.an(.case(164, f = 11)))))
  })
})
