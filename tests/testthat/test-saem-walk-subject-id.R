# saem's prediction walk reads a lagged dose's time through the lag of the
# subject it walks.  With no more chain-subjects (subjects x nmc) than model
# states, the walk read the lag of a subject past the end of the solve's
# subjects, which crashed R.
.saemWalkLagModel <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    tlag <- log(0.5)
    add.sd <- 0.7
    eta.ka ~ 0.6
    eta.lag ~ 0.2
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl)
    v <- exp(tv)
    alag(depot) <- exp(tlag + eta.lag)
    d / dt(depot) <- -ka * depot
    d / dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    cp ~ add(add.sd)
  })
}

nmTest({
  test_that("saem fits a lagged-dose model with as many chain-subjects as states", {
    .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID %in% 1:2, ]
    .ctl <- saemControl(nBurn = 10, nEm = 10, nmc = 1, print = 0, seed = 1L, covMethod = "", calcTables = FALSE)
    .fit <- .nlmixr(.saemWalkLagModel, .d, est = "saem", control = .ctl)
    # a 10 + 10 iteration seeded draw on two subjects (newton nonMuThetaOpt default,
    # phi0 unsampled #2039); the tolerance allows for the platform spread of a short draw
    expect_equal(.fit$objf, 27.432023, tolerance = 1e-3)
    expect_equal(
      unname(.fit$theta),
      c(1.540445, 0.748255, 3.486245, -1.534173, 1.051774),
      tolerance = 1e-3
    )
  })
})
