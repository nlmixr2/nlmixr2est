## npag/npb structural "regressor" thetas (non-mu, no eta) take Newton steps on
## the marginal likelihood from exact theta sensitivities.  A lag time is the
## hard case: its sensitivity exists only as an rxode2 event jump sensitivity.

nmTest({
  .mod <- function() {
    ini({
      tka <- 0; tcl <- log(2.7); tv <- log(30)
      tlag <- log(0.25)
      add.sd <- 0.3
      eta.cl ~ 0.1; eta.v ~ 0.1
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      lag(depot) <- exp(tlag)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .dat <- local({
    .truth <- rxode2::ini(.mod, tlag = log(0.6))
    .tt <- c(0.15, 0.4, 0.7, 1, 1.5, 2, 3, 5, 8, 12, 24)
    .ev <- rxode2::et(amt = 320) |> rxode2::et(.tt) |> rxode2::et(id = 1:20)
    .sim <- as.data.frame(rxode2::rxSolve(.truth, .ev, seed = 11))
    .dose <- data.frame(id = 1:20, time = 0, amt = 320, evid = 1, dv = NA, cmt = "depot")
    .obs <- data.frame(id = .sim$id, time = .sim$time, amt = NA, evid = 0, dv = .sim$sim, cmt = "center")
    .d <- rbind(.dose, .obs)
    .d[order(.d$id, .d$time, -.d$evid), ]
  })

  test_that("npag moves a lag-time regressor with Newton steps", {
    .ctl <- function(opt) {
      npagControl(points = 128L, cycles = 20L, seed = 1L, calcTables = FALSE, nonMuThetaOpt = opt)
    }
    fN <- nlmixr2(.mod, .dat, est = "npag", control = .ctl("newton"))
    expect_gt(npRegressNewtonN_(), 0L)
    expect_equal(fN$control$nonMuThetaOpt, "newton")
    expect_lt(abs(fN$theta[["tlag"]] - log(0.6)), 0.1)
    fB <- nlmixr2(.mod, .dat, est = "npag", control = .ctl("bobyqa"))
    expect_equal(npRegressNewtonN_(), 0L)
    expect_lt(abs(fN$theta[["tlag"]] - fB$theta[["tlag"]]), 0.05)
  })

  test_that("npb moves a lag-time regressor with Newton steps", {
    f <- nlmixr2(
      .mod,
      .dat,
      est = "npb",
      control = npbControl(points = 20L, burnin = 60L, nsamp = 40L, seed = 1L, calcTables = FALSE)
    )
    expect_gt(npRegressNewtonN_(), 0L)
    expect_lt(abs(f$theta[["tlag"]] - log(0.6)), 0.1)
  })

  test_that("npag takes Newton steps on mix() component thetas", {
    # the proportion keeps its EM update; the component clearances are regressors
    .mixMod <- function() {
      ini({ tka <- log(1.5); tv <- log(32); tcl1 <- log(2); tcl2 <- log(0.5)
        eta.v ~ 0.1; p1 <- 0.5; add.sd <- 0.7 })
      model({ ka <- exp(tka); v <- exp(tv + eta.v)
        cl <- mix(exp(tcl1), p1, exp(tcl2)); ke <- cl / v
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - ke * center
        cp <- center / v; cp ~ add(add.sd) })
    }
    .ctl <- function(opt) {
      npagControl(points = 32L, cycles = 5L, seed = 1L, gammaOptimize = FALSE, calcTables = FALSE, nonMuThetaOpt = opt)
    }
    fN <- nlmixr2(.mixMod, nlmixr2data::theo_sd, est = "npag", control = .ctl("newton"))
    expect_gt(npRegressNewtonN_(), 0L)
    expect_false(isTRUE(all.equal(fN$theta[["tcl1"]], log(2))))
    fB <- nlmixr2(.mixMod, nlmixr2data::theo_sd, est = "npag", control = .ctl("bobyqa"))
    expect_true(is.finite(fN$objf))
    expect_lt(fN$objf, fB$objf + 10)
  })

  test_that("npagControl/npbControl validate nonMuThetaOpt", {
    expect_equal(npagControl()$nonMuThetaOpt, "newton")
    expect_equal(npbControl(nonMuThetaOpt = "bobyqa")$nonMuThetaOpt, "bobyqa")
    expect_error(npagControl(nonMuThetaOpt = "nelderMead"))
  })
})
