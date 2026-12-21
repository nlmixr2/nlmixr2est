# The forward analytic AGQ gradient on a grid that does not follow the EBE
# (agqCenter = "prior" / "start"), against central differences of the fit's own
# objective (#1842)

nmTest({
  .fixGridMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.ka + eta.cl ~ c(0.6, 0.05, 0.3)
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .fixGridFit <- function(..., est = "agq", ctl = agqControl) {
    .args <- utils::modifyList(
      list(
        nAGQ = 3L,
        fast = TRUE,
        sigdig = 8L,
        maxOuterIterations = 0L,
        maxInnerIterations = 500L,
        covMethod = "",
        calcTables = FALSE,
        print = 0L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
      ),
      list(...)
    )
    suppressMessages(suppressWarnings(nlmixr2(
      .fixGridMod,
      nlmixr2data::theo_sd,
      est,
      do.call(ctl, .args)
    )))
  }
  .fixGridExpectGrad <- function(f, tolerance = 1e-5) {
    .g <- nlmixr2ObjGrad(f)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0)
    expect_equal(.g$objective, f$objf, tolerance = 1e-7)
    .th <- f$theta
    .om <- f$omega
    .ofv <- function(theta = .th, omega = .om) nlmixr2ObjGrad(f, theta = theta, omega = omega)$objective
    .fdTh <- vapply(
      names(.th),
      function(nm) {
        .h <- 1e-4 * max(abs(.th[[nm]]), 1)
        .d <- .h * (names(.th) == nm)
        (.ofv(theta = .th + .d) - .ofv(theta = .th - .d)) / (2 * .h)
      },
      numeric(1)
    )
    .fdOm <- vapply(
      list(c(1, 1), c(1, 2), c(2, 2)),
      function(ij) {
        .d <- 0 * .om
        .d[ij[1], ij[2]] <- .d[ij[2], ij[1]] <- 1e-4
        (.ofv(omega = .om + .d) - .ofv(omega = .om - .d)) / 2e-4
      },
      numeric(1)
    )
    expect_equal(unname(.g$gradient), unname(c(.fdTh, .fdOm)), tolerance = tolerance)
  }

  test_that("agqCenter = 'prior': the analytic gradient matches central differences", {
    .f <- .fixGridFit(nAGQ = 5L, agqCenter = "prior")
    .fixGridExpectGrad(.f)
    # both bounds clamp some of the nodes, which keep the log|Omega| terms
    .c <- .fixGridFit(nAGQ = 5L, agqCenter = "prior", agqLow = -60, agqHi = -20)
    expect_gt(abs(.c$objf - .f$objf), 1)
    .fixGridExpectGrad(.c)
  })

  test_that("agqCenter = 'start': the analytic gradient matches central differences", {
    # outer steps move the parameters off the point the grid was placed at
    .f <- .fixGridFit(agqCenter = "start", maxOuterIterations = 4L)
    expect_gt(.f$env$nAnalyticGradDirect, 0)
    .fixGridExpectGrad(.f)
    .fixGridExpectGrad(.fixGridFit(agqCenter = "start", agqRule = "legendre", agqLow = -19))
  })

  test_that("a Stieltjes fit's gradient is taken on the grid it froze", {
    .fixGridExpectGrad(.fixGridFit(est = "stieltjes", ctl = stieltjesControl, maxOuterIterations = 3L))
  })

  test_that("one node away from the EBE keeps the finite-difference gradient", {
    for (.c in c("prior", "start")) {
      expect_null(.foceiGradDirect(.fixGridFit(nAGQ = 1L, agqCenter = .c)))
    }
  })
})
