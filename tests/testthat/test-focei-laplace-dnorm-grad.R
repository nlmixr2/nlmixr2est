nmTest({
  # est = "laplace" turns a Gaussian endpoint into dnorm.  The analytic ll() gradient gate
  # declined it (fit fell back to finite differences), and a t() endpoint is scored as its
  # closed-form log-density.  Each fit must equal the same model written as an explicit ll().
  .m <- function(err) {
    f <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        .err
      })
    }
    body(f) <- eval(substitute(substitute(b, list(.err = err)), list(b = body(f))))
    f
  }
  .fit <- function(m, est, ...) {
    ctl <- if (est == "laplace") laplaceControl else foceiControl
    suppressMessages(suppressWarnings(nlmixr2(
      m,
      nlmixr2data::theo_sd,
      est,
      ctl(print = 0L, covMethod = "", maxOuterIterations = 0L, calcTables = FALSE, ...)
    )))
  }
  .cmp <- function(mA, estA, mB) {
    fA <- .fit(mA, estA, fast = TRUE)
    fB <- .fit(mB, "focei", fast = TRUE)
    expect_equal(fA$objf, fB$objf, tolerance = 1e-6)
    th <- fB$theta * 1.02
    om <- fB$omega * 1.1
    gA <- nlmixr2ObjGrad(fA, theta = th, omega = om)
    gB <- nlmixr2ObjGrad(fB, theta = th, omega = om)
    expect_gt(attr(gA, "nAnalyticGradDirect"), 0L)
    expect_equal(gA$gradient, gB$gradient[names(gA$gradient)], tolerance = 1e-5)
  }
  test_that("est = 'laplace' add() takes the analytic route and equals the ll() model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .cmp(
      .m(quote(cp ~ add(add.sd))),
      "laplace",
      .m(quote(ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2))
    )
  })
  test_that("t() endpoint: fast objective and gradient equal the ll() model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    mT <- .m(quote(cp ~ add(add.sd) + dt(5)))
    .cmp(
      mT,
      "focei",
      .m(quote(
        ll(err) ~ lgamma(3) - lgamma(2.5) - 0.5 * log(5 * pi) - log(add.sd) - 3 * log(1 + ((DV - cp) / add.sd)^2 / 5)
      ))
    )
  })
})
