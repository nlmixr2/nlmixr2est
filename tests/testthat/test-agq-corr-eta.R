# ui$eta lists the covariances of a correlated omega next to the etas; the
# quadrature grid must have one dimension per eta (#1842)

.corrEtaMod <- function() {
  ini({
    tka <- log(1.5)
    tcl <- log(2.7)
    tv <- log(31.5)
    eta.ka + eta.cl ~ c(0.6, 1e-7, 0.3)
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

test_that(".uiEtaNames() leaves the omega covariances out", {
  expect_equal(.uiEtaNames(rxode2::rxode2(.corrEtaMod)), c("eta.ka", "eta.cl"))
})

nmTest({
  .corrEtaFit <- function(mod, est = "agq", ctl = agqControl, ...) {
    suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      est,
      ctl(covMethod = "", calcTables = FALSE, print = 0L, ...)
    )))
  }

  test_that("a correlated omega does not add grid dimensions to the AGQ objective", {
    .diag <- suppressMessages(rxode2::ini(.corrEtaMod, diag(eta.ka, eta.cl)))
    expect_equal(nrow(.diag$iniDf), nrow(rxode2::rxode2(.corrEtaMod)$iniDf) - 1L)
    .f <- .corrEtaFit(.corrEtaMod, nAGQ = 3L, maxOuterIterations = 0L)
    .fd <- .corrEtaFit(.diag, nAGQ = 3L, maxOuterIterations = 0L)
    expect_equal(.f$objf, .fd$objf, tolerance = 1e-4)
  })

  test_that("a correlated model's frozen grid is reused by posthoc", {
    .f <- .corrEtaFit(.corrEtaMod, "stieltjes", stieltjesControl, maxOuterIterations = 5L)
    expect_equal(.f$control$agqStartGrid$eta, c("eta.ka", "eta.cl"))
    .ph <- suppressMessages(suppressWarnings(nlmixr2(
      .f$finalUiEnv,
      nlmixr2data::theo_sd,
      "posthoc",
      control = .f$control
    )))
    expect_equal(.ph$objf, .f$objf, tolerance = 1e-6)
  })
})
