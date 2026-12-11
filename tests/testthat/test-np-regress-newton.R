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
      npagControl(points = 32L, cycles = 10L, seed = 1L, gammaOptimize = FALSE, calcTables = FALSE, nonMuThetaOpt = opt)
    }
    fN <- nlmixr2(.mixMod, nlmixr2data::theo_sd, est = "npag", control = .ctl("newton"))
    expect_gt(npRegressNewtonN_(), 0L)
    expect_false(isTRUE(all.equal(fN$theta[["tcl1"]], log(2))))
    fB <- nlmixr2(.mixMod, nlmixr2data::theo_sd, est = "npag", control = .ctl("bobyqa"))
    expect_true(is.finite(fN$objf))
    expect_lt(fN$objf, fB$objf)
    fNb <- nlmixr2(
      .mixMod,
      nlmixr2data::theo_sd,
      est = "npb",
      control = npbControl(points = 10L, burnin = 20L, nsamp = 10L, seed = 1L, calcTables = FALSE)
    )
    expect_gt(npRegressNewtonN_(), 0L)
    expect_true(is.finite(fNb$objf))
  })

  test_that("npag residOptimize='final' moves the lag regressor with Newton steps", {
    fN <- nlmixr2(
      .mod,
      .dat,
      est = "npag",
      control = npagControl(points = 128L, cycles = 20L, seed = 1L, calcTables = FALSE, residOptimize = "final")
    )
    expect_gt(npRegressNewtonN_(), 0L)
    expect_lt(abs(fN$theta[["tlag"]] - log(0.6)), 0.1)
  })

  test_that("the npag/npb theta score matches central differences", {
    ui <- rxode2::assertRxUi(.mod)
    ctl <- emviControl(rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10))
    N <- length(unique(.dat$id))
    .adviInnerSetup(ui, .dat, matrix(0, N, 2L), ctl)
    on.exit(.adviInnerFree(), add = TRUE)
    support <- as.matrix(expand.grid(c(-0.3, 0, 0.3), c(-0.2, 0.2)))
    w <- rep(1 / nrow(support), nrow(support))
    th <- ui$iniDf[!is.na(ui$iniDf$ntheta), ]
    th <- setNames(th$est[order(th$ntheta)], th$name[order(th$ntheta)])
    idx <- as.integer(.impmapEstTheta(ui)$all - 1L)
    val <- th[idx + 1L]
    a <- npThetaSensScore_(support, w, idx, val, 1L)
    expect_equal(a$idx, idx)
    h <- 1e-5
    for (p in seq_along(idx)) {
      vp <- val
      vm <- val
      vp[p] <- vp[p] + h
      vm[p] <- vm[p] - h
      fd <- (npThetaSensScore_(support, w, idx, vp, 1L)$ll -
        npThetaSensScore_(support, w, idx, vm, 1L)$ll) /
        (2 * h)
      expect_equal(a$g[p], fd, tolerance = 1e-3, label = names(val)[p])
    }
    expect_gt(abs(a$g[match("tlag", names(val))]), 1)
  })

  test_that("a subject without density keeps the other subjects' responsibilities", {
    lp <- array(log(c(0.2, 0.5, 0.1, 0.4, 0.3, 0.6)), c(3L, 2L, 1L))
    lp[2, , 1] <- -Inf
    r <- npPosteriorFromLp_(lp, c(0.5, 0.5), 1)
    expect_equal(r$ll, -Inf)
    expect_equal(rowSums(r$resp[,, 1]), c(1, 0, 1))
    expect_equal(r$resp[3, , 1], c(0.1, 0.6) / 0.7)
  })

  test_that("npag steps a mu-referenced covariate coefficient with Newton", {
    .covMod <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(32); wtcl <- 0.01
        eta.cl ~ 0.1; eta.v ~ 0.1; add.sd <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + wtcl * WT + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd)
      })
    }
    ui <- rxode2::assertRxUi(.covMod)
    expect_true(all(.npRegressTheta(ui) %in% .impmapEstTheta(ui)$all))
    f <- nlmixr2(
      .covMod,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(
        points = 32L,
        cycles = 3L,
        seed = 1L,
        calcTables = FALSE,
        rxControl = rxode2::rxControl(cores = 1L)
      )
    )
    expect_true(isTRUE(f$control$npRegressNewton))
    expect_gt(npRegressNewtonN_(), 0L)
    expect_false(isTRUE(all.equal(f$theta[["wtcl"]], 0.01)))
    # the post-fit imp covariance reads theta columns that line up
    expect_equal(f$covMethod, "imp")
    # the score columns line up with the thetas, so threads do not matter
    f2 <- nlmixr2(
      .covMod,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(
        points = 32L,
        cycles = 3L,
        seed = 1L,
        calcTables = FALSE,
        rxControl = rxode2::rxControl(cores = 2L)
      )
    )
    expect_identical(f2$objf, f$objf)
  })

  test_that("npagControl/npbControl validate nonMuThetaOpt", {
    expect_equal(npagControl()$nonMuThetaOpt, "newton")
    expect_equal(npbControl(nonMuThetaOpt = "bobyqa")$nonMuThetaOpt, "bobyqa")
    expect_error(npagControl(nonMuThetaOpt = "nelderMead"))
  })
})
