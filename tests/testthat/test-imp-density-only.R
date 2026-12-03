# imp/impmap importance weights read only the density at each sampled eta, so
# a weight whose solve nothing else reads is solved with the pred-only model,
# without the inner model's eta sensitivities (#1704).
nmTest({
  .densityN <- function() .odeSwapInfo()$likDensityOnlyN

  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .fit <- function(combSens) {
    rxode2::rxSetSeed(42)
    suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "imp",
      impControl(
        print = 0L,
        nIter = 4L,
        isample = 50L,
        covMethod = "",
        auto = FALSE,
        sigdig = 6,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
        combSens = combSens
      )
    )))
  }

  test_that("imp weights without a harvest solve the pred-only model", {
    .n0 <- .densityN()
    .sep <- .fit(FALSE)
    # every E-step sample of every subject and iteration went density-only
    expect_gte(.densityN() - .n0, 4L * 12L * 50L)
    .n1 <- .densityN()
    .fused <- .fit(TRUE)
    # the fused build harvests from each sample's inner solve; only the
    # proposal-center evaluations skip the eta sensitivities
    expect_lt(.densityN() - .n1, 4L * 12L * 50L)
    expect_equal(as.numeric(.sep$objf), as.numeric(.fused$objf), tolerance = 1e-4)
    expect_equal(unname(fixef(.sep)), unname(fixef(.fused)), tolerance = 1e-4)
  })
})
