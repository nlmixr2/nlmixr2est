# rxSolve() returns no id column when it solved one subject, so the augmented
# solve of the analytic covariance has to take all rows as that subject's.  The
# neighbour case is a fit where only one subject has observations.

nmTest({
  .osMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .osFit <- function(data, covMethod = "analytic") {
    suppressWarnings(suppressMessages(nlmixr2(
      .osMod,
      data,
      "focei",
      foceiControl(print = 0, calcTables = FALSE, covMethod = covMethod)
    )))
  }

  .osData <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID == 1, ]

  test_that("analytic covariance of a one-subject fit", {
    .an <- .osFit(.osData)
    expect_identical(.an$covMethod, "r (analytic)")
    expect_identical(.an$env$covTried$outcome, "used")
    # the difference route gives the same type and about the same SEs
    .r <- .osFit(.osData, "r")
    expect_identical(.r$covMethod, "r")
    expect_equal(sqrt(diag(.an$cov)), sqrt(diag(.r$cov)), tolerance = 0.05)
    # two copies of the subject have the same optimum and twice the information
    .two <- .osFit(rbind(.osData, transform(.osData, ID = 2)))
    expect_equal(sqrt(diag(.an$cov)), sqrt(2 * diag(.two$cov)), tolerance = 1e-4)
  })

  test_that("analytic covariance when one subject alone has observations", {
    .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID %in% 1:3, ]
    .an <- .osFit(.d[.d$ID == 1 | .d$EVID != 0, ])
    expect_identical(.an$covMethod, "r (analytic)")
    expect_equal(.an$cov, .osFit(.osData)$cov, tolerance = 1e-4)
  })
})
