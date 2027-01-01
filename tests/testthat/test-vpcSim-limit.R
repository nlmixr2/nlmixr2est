# vpcSim() (and so npde) respects the LIMIT of censored data (#2613)
nmTest({
  # simulate, then censor below `lloq`; `limit` is the M4 bound (NA for M3)
  .censData <- function(mod, lloq, limit = NA_real_) {
    .d <- do.call(
      rbind,
      lapply(1:12, function(i) {
        data.frame(ID = i, TIME = c(0, 1, 4, 8, 12, 24), EVID = c(1, 0, 0, 0, 0, 0), AMT = c(100, 0, 0, 0, 0, 0))
      })
    )
    .s <- rxode2::rxSolve(mod, .d, returnType = "data.frame", seed = 42)
    .d$DV <- NA_real_
    .d$DV[.d$EVID == 0] <- .s$sim
    .d$CENS <- as.integer(.d$EVID == 0 & .d$DV < lloq)
    .d$DV[.d$CENS == 1] <- lloq
    .d$LIMIT <- ifelse(.d$CENS == 1, limit, NA_real_)
    .d
  }
  .posthoc <- function(mod, data, ...) {
    suppressWarnings(suppressMessages(nlmixr2(mod, data, "posthoc", ...)))
  }
  .add <- function() {
    ini({
      tcl <- log(4)
      tv <- log(30)
      eta.cl ~ 0.09
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      cp <- central / v
      cp ~ add(add.sd)
    })
  }

  test_that("M4 simulations stay above LIMIT and are truncated normal", {
    .fit <- .posthoc(.add, .censData(.add, 0.5, 0))
    .sim <- vpcSim(.fit, n = 200, pred = TRUE)
    expect_true(all(.sim$sim > 0))
    # the prediction has no residual error, so it is not truncated
    .t <- .sim$time
    expect_equal(.sim$pred, 100 / 30 * exp(-4 / 30 * .t), tolerance = 1e-4)
    .p0 <- pnorm(0, .sim$ipred, 0.5)
    .u <- (pnorm(.sim$sim, .sim$ipred, 0.5) - .p0) / (1 - .p0)
    expect_gt(suppressWarnings(stats::ks.test(.u, "punif")$p.value), 0.01)
  })

  test_that("M3 simulations are unchanged", {
    .d <- .censData(.add, 0.5)
    .fit <- .posthoc(.add, .d)
    expect_null(.vpcSimBounds(.fit$dataSav, .fit$ui$predDf))
    expect_lt(min(vpcSim(.fit, n = 50)$sim), 0)
    # one censored row without a LIMIT: the endpoint is not bounded
    .d$LIMIT[which(.d$CENS == 1)[-1]] <- 0
    .fit <- .posthoc(.add, .d)
    expect_null(.vpcSimBounds(.fit$dataSav, .fit$ui$predDf))
  })

  test_that("npde of M4 data respects LIMIT", {
    .fit <- .posthoc(
      .add,
      .censData(.add, 0.5, 0),
      table = tableControl(npde = TRUE, censMethod = "truncated-normal", nsim = 300)
    )
    expect_true(all(is.finite(.fit$NPDE)))
    expect_true(all(.fit$DV > 0))
  })

  test_that("right-censored and transformed residuals are truncated", {
    .d <- .censData(.add, 0.5, 0)
    .hi <- .d$EVID == 0 & .d$DV > 3
    .d$CENS[.hi] <- -1L
    .d$DV[.hi] <- 3
    .d$LIMIT[.hi] <- 6
    .sim <- vpcSim(.posthoc(.add, .d), n = 100)$sim
    expect_true(all(.sim > 0 & .sim < 6))

    .bc <- .add |> model(cp ~ add(add.sd) + yeoJohnson(lam)) |> ini(lam = 0.5)
    .sim <- vpcSim(.posthoc(.bc, .censData(.add, 0.5, 0)), n = 100)$sim
    expect_true(all(is.finite(.sim) & .sim > 0))
  })

  test_that("M2 simulations stay on the observed side of LIMIT", {
    .d <- .censData(.add, 0.5)
    .m2 <- .d[.d$CENS == 0, ]
    .m2$LIMIT[.m2$EVID == 0] <- 0.5
    .fit <- .posthoc(.add, .m2)
    # warns that no observation is censored
    .sim <- suppressWarnings(vpcSim(.fit, n = 50))
    expect_true(all(.sim$sim > 0.5))
    # with M4 rows too, the lowest possible value is their LIMIT
    .m24 <- .d
    .m24$LIMIT[.d$EVID == 0] <- ifelse(.d$CENS[.d$EVID == 0] == 1, 0, 0.5)
    .fit <- .posthoc(.add, .m24)
    expect_equal(.vpcSimBounds(.fit$dataSav, .fit$ui$predDf)$lower, 0)
    # some rows are not known to be above a LIMIT
    .m2$LIMIT[.m2$ID == 1] <- NA
    .fit <- .posthoc(.add, .m2)
    expect_null(suppressWarnings(.vpcSimBounds(.fit$dataSav, .fit$ui$predDf)))
  })

  test_that("only the bounded endpoint is truncated", {
    .two <- function() {
      ini({
        tcl <- log(4)
        tv <- log(30)
        eta.cl ~ 0.09
        a.sd <- 0.5
        b.sd <- 20
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        cp <- central / v
        eff <- 10 + cp
        cp ~ add(a.sd)
        eff ~ add(b.sd)
      })
    }
    .d <- .censData(.add, 0.5, 0)
    .d$DVID <- "cp"
    .e <- .d[.d$EVID == 0, ]
    .e$DVID <- "eff"
    .e$DV <- 10
    .e$CENS <- 0L
    .e$LIMIT <- NA_real_
    .d <- rbind(.d, .e)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .sim <- vpcSim(.posthoc(.two, .d), n = 100)
    expect_true(all(.sim$sim[.sim$CMT == "cp"] > 0))
    expect_lt(min(.sim$sim[.sim$CMT == "eff"]), 0)
  })

  test_that("t residuals are truncated by the simulation model of rxode2", {
    skip_if_not(.rxHasSimBounds())
    .t <- .add |> model(cp ~ add(add.sd) + t(nu)) |> ini(nu = 5)
    .fit <- .posthoc(.t, .censData(.add, 0.5, 0))
    .sim <- vpcSim(.fit, n = 50)$sim
    expect_true(all(is.finite(.sim) & .sim > 0))
    expect_lt(min(vpcSim(.fit, n = 50, simBounds = FALSE)$sim), 0)
  })

  test_that("rxSolve() of a fit simulates inside the bounds", {
    skip_if_not(.rxHasSimBounds())
    .fit <- .posthoc(.add, .censData(.add, 0.5, 0))
    .sim <- function(...) suppressMessages(rxode2::rxSolve(.fit, nStud = 50, seed = 1, returnType = "data.frame", ...))
    expect_true(all(.sim()$sim > 0))
    expect_lt(min(.sim(simBounds = FALSE)$sim), 0)
  })

  test_that("the bounds are added to every form of params", {
    skip_if_not(.rxHasSimBounds())
    .fit <- .posthoc(.add, .censData(.add, 0.5, 0))
    .b <- function(params) .vpcSimBoundParams(params, .fit$ui, .fit$origData)
    .v <- .b(c(a = 1))
    .bnd <- .v[setdiff(names(.v), "a")]
    expect_gt(length(.bnd), 0)
    .m <- .b(cbind(a = 1:2, b = 3:4))
    expect_equal(dim(.m), c(2L, 2L + length(.bnd)))
    expect_equal(.m[2, ], c(a = 2, b = 4, .bnd))
    expect_equal(.b(data.frame(a = 1:2, b = 3:4)), as.data.frame(.m))
    # a bound that is there is kept
    .m[, names(.bnd)] <- -1
    expect_equal(.b(.m), .m)
  })

  test_that("an rxode2 without rxSimBounds() still has the bounds", {
    .fit <- .posthoc(.add, .censData(.add, 0.5, 0))
    .old <- with_mocked_bindings(vpcSim(.fit, n = 50), .rxHasSimBounds = function() FALSE)
    expect_true(all(.old$sim > 0))
  })
})
