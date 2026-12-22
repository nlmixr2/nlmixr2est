nmTest({
  # Warfarin subject 6 at these thetas has two inner modes on one flat ridge (#1811): eta.ka = -0.264 (inner
  # objective 6.625922, the lower one) and -0.372 (6.625939).  Their log det H differ by 0.86, so the objective
  # depended on which one the inner search started near.
  .dat <- nlmixr2data::warfarin
  .dat <- .dat[.dat$dvid == "cp" & .dat$id == 6, ]
  .dat <- data.frame(ID = 1, TIME = .dat$time, AMT = .dat$amt, DV = .dat$dv, EVID = .dat$evid, WT = .dat$wt)

  .mod <- function() {
    ini({
      tka <- -0.0873405540103
      tcl <- -2.2228258779096
      tv <- 1.9984283469501
      tq <- -2.8332689273511
      tvp <- 2.3045014259650
      wtcl <- 0.6317271742102
      wtv <- 0.7775300268863
      wtq <- 0.7070644734371
      wtvp <- 0.7884481397716
      add.sd <- 0.6395096675504
      prop.sd <- 0.0652522984652
      eta.ka ~ 0.6538591189173
      eta.cl ~ 0.2230045582764
      eta.v ~ 0.0475044514814
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v) * (WT / 70)^wtv
      q <- exp(tq) * (WT / 70)^wtq
      vp <- exp(tvp) * (WT / 70)^wtvp
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
      d/dt(periph) <- q / v * center - q / vp * periph
      cp <- center / v
      llsd <- sqrt(add.sd^2 + (prop.sd * cp)^2)
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }

  .eval <- function(ka) {
    .eta <- matrix(c(ka, 0.17, 0.342), 1, dimnames = list(NULL, c("eta.ka", "eta.cl", "eta.v")))
    .ctl <- laplaceControl(
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 4,
      maxOuterIterations = 0,
      maxInnerIterations = 1000,
      etaMat = .eta
    )
    suppressMessages(suppressWarnings(nlmixr2(.mod, .dat, "laplace", control = .ctl)))
  }

  test_that("the Laplace objective uses the lower of two inner modes on a flat ridge", {
    skip_on_cran()
    .low <- .eval(-0.264)
    .high <- .eval(-0.372)
    # both searches look along the flat direction; only the one started at the higher mode moves
    expect_gt(.low$env$nEtaRidge[["flat"]], 0)
    expect_equal(.low$env$nEtaRidge[["moved"]], 0)
    expect_gt(.high$env$nEtaRidge[["moved"]], 0)
    expect_equal(.high$etaObf$eta.ka, .low$etaObf$eta.ka, tolerance = 5e-3)
    expect_equal(.high$objf, .low$objf, tolerance = 0.01)
    # 2 f + log det H + log det Omega at the lower mode, from tight-tolerance solves in plain R
    expect_lt(abs(.high$objf - (14.3732 - 8 * log(2 * pi))), 0.02)
  })
})
