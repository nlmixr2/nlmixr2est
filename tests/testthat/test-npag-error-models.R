## est="npag" error-structure support.  The residual enters likInner0 as
## f + sqrt(r)*eps with eps ~ N(0,1), so any transformably-linear structure
## carried in r (proportional, combined) flows through the conditional
## likelihood; transform-both-sides links (lnorm/boxCox/yeoJohnson) transform the
## DV and add the per-observation Jacobian so lambda-type parameters are
## estimable.  Real fits -> weekly slow batch.

nmTest({
  test_that("est='npag' fits proportional error and certifies optimality (gamma)", {
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); prop.sd<-0.1
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~prop(prop.sd) })
    }
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 500L, cycles = 30L, gammaOptimize = TRUE, muExpand = FALSE)
    )
    expect_s3_class(f, "nlmixr2FitData")
    ## with the gamma-consistent certificate the NPML is reached (D(F) ~ 0)
    expect_true(is.finite(f$env$npagDF) && abs(f$env$npagDF) < 1e-2)
  })

  test_that("est='npag' estimates the residual: gamma is folded into add.sd", {
    ## start add.sd deliberately too large; with gamma optimization the fitted
    ## assay-error multiplier is folded back into add.sd, so the REPORTED add.sd
    ## recovers the true residual magnitude (near the FOCEI estimate ~0.78)
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-2.0
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~add(add.sd) })
    }
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 500L, cycles = 40L, gammaOptimize = TRUE, muExpand = FALSE)
    )
    expect_s3_class(f, "nlmixr2FitData")
    ## recovered residual is far from the (wrong) ini 2.0 and near the truth
    expect_true(f$parFixedDf["add.sd", "Estimate"] < 1.2)
    expect_equal(unname(f$parFixedDf["add.sd", "Estimate"]), 0.78, tolerance = 0.15)
  })

  test_that("est='npag' with residOptimize='none' holds the residual at ini", {
    ## residOptimize='none' (and no gamma warm-start) holds residual params fixed
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-2.0
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~add(add.sd) })
    }
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(
        points = 300L,
        cycles = 10L,
        gammaOptimize = FALSE,
        residOptimize = "none",
        muExpand = FALSE
      )
    )
    expect_equal(unname(f$parFixedDf["add.sd", "Estimate"]), 2.0, tolerance = 1e-8)
  })

  test_that("est='npag' fits combined additive+proportional error", {
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-0.3; prop.sd<-0.1
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~add(add.sd)+prop(prop.sd) })
    }
    .scope0 <- .odeSwapInfo()$likTrialScopeN
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 300L, cycles = 12L, gammaOptimize = FALSE, muExpand = FALSE)
    )
    expect_s3_class(f, "nlmixr2FitData")
    expect_true(is.finite(as.numeric(f$objf)))
    # the residual candidates are trial evaluations (#1940)
    expect_gt(.odeSwapInfo()$likTrialScopeN, .scope0)
  })

  test_that("est='npag' estimates the boxCox transform lambda", {
    ## gamma cannot represent a transform shape parameter, so npag optimizes lambda
    ## directly.  Start lambda deliberately high (1.5); it should move well away
    ## toward the data-supported value (FOCEI ~ 0.44 on theo).
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-0.7; lambda<-1.5
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~add(add.sd)+boxCox(lambda) })
    }
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 400L, cycles = 40L, gammaOptimize = TRUE, muExpand = FALSE)
    )
    expect_true(f$parFixedDf["lambda", "Estimate"] < 0.9) # moved far from ini 1.5
    expect_equal(unname(f$parFixedDf["lambda", "Estimate"]), 0.44, tolerance = 0.2)
  })

  test_that("est='npag' estimates the AR(1) correlation", {
    ## theo has essentially no residual autocorrelation; started at 0.7 the AR
    ## coordinate search should drive ar1.cor back toward 0.
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-0.7; ar1.cor<-0.7
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~add(add.sd)+ar(ar1.cor) })
    }
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 400L, cycles = 40L, gammaOptimize = TRUE, muExpand = FALSE)
    )
    expect_true(f$parFixedDf["ar1.cor", "Estimate"] < 0.2) # moved from ini 0.7 -> ~0
  })

  test_that("est='npag' fits a boxCox transform-both-sides model (Jacobian)", {
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-0.7; lambda<-0.5
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~add(add.sd)+boxCox(lambda) })
    }
    f <- nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 300L, cycles = 12L, gammaOptimize = FALSE, muExpand = FALSE)
    )
    expect_s3_class(f, "nlmixr2FitData")
    expect_true(is.finite(as.numeric(f$objf)))
  })

  test_that("est='npag' fits a lognormal residual and certifies optimality", {
    ## drop the t=0 observations: the structural prediction is 0 there, and the
    ## lnorm (log) link is undefined at 0 -- see the clear-error test below
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-0.5
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~lnorm(add.sd) })
    }
    f <- nlmixr2(
      .m,
      .d,
      est = "npag",
      control = npagControl(points = 300L, cycles = 15L, gammaOptimize = FALSE, muExpand = FALSE)
    )
    expect_s3_class(f, "nlmixr2FitData")
    expect_true(is.finite(f$env$npagDF) && abs(f$env$npagDF) < 5e-2)
  })

  test_that("est='npag' notes a transform that sees a zero prediction in runInfo", {
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08); add.sd<-0.5
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v; cp~lnorm(add.sd) })
    }
    ## theo_sd keeps the t=0 observation where cp is structurally 0 -> lnorm(0).
    ## rxode2 floors the log-transform prediction at _eps rather than returning a
    ## non-finite density, so the fit degrades gracefully instead of erroring; npag
    ## records the non-positive-prediction note in $runInfo (not a live warning).
    f <- suppressWarnings(nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      est = "npag",
      control = npagControl(points = 100L, cycles = 3L, gammaOptimize = FALSE, muExpand = FALSE)
    ))
    expect_s3_class(f, "nlmixr2FitData")
    expect_true(any(grepl("<=0 prediction|0-prediction obs", f$runInfo)))
  })

  test_that("est='npag' buckets the residual moment per endpoint", {
    ## nlmixr2/nlmixr2est#856 turned "this observation matches no endpoint" into a
    ## -1 drop instead of a silent endpoint-0 filing; this pins that a real
    ## multi-endpoint model still maps every observation to its own endpoint.  eff
    ## is cp scaled by 0.1 with the DV scaled to match, so the two additive SDs
    ## come out in the same 10:1 ratio, and nothing is reported as unmatched.
    ##
    ## The per-observation endpoint map behind the per-endpoint moments is built
    ## after the first solve, in the inner model's compartment basis (issue 1118):
    ## built at control-parsing time it came back empty with no warning, and numbered
    ## in the ui's basis it matched nothing, so the moment warm start never ran and
    ## the residual search started each cycle from wherever the last one ended --
    ## 2.6% off the ratio in the final cycle.  Warm-started at the two moments the
    ## search stays within its stopping radius (rhoend 1e-4) of the exact ratio.
    .d <- nlmixr2data::theo_sd
    .obs <- .d[.d$EVID == 0, ]
    .obs$CMT <- "cp"
    .obs2 <- .obs
    .obs2$CMT <- "eff"
    .obs2$DV <- 1 + 0.1 * .obs2$DV
    .dose <- .d[.d$EVID != 0, ]
    .dose$CMT <- "depot"
    .d <- rbind(.dose, .obs, .obs2)
    .d <- .d[order(.d$ID, .d$TIME), ]
    .m <- function() {
      ini({ tka<-log(1.5); tv<-log(31.5); tke<-log(0.08)
        add.sd<-2.0; eff.sd<-1.0
        eta.ka~0.3; eta.ke~0.1 })
      model({ ka<-exp(tka+eta.ka); v<-exp(tv); ke<-exp(tke+eta.ke)
        d/dt(depot)<- -ka*depot; d/dt(center)<-ka*depot-ke*center
        cp<-center/v
        eff <- 1 + 0.1*cp
        cp~add(add.sd)
        eff~add(eff.sd) })
    }
    f <- nlmixr2(
      .m,
      .d,
      est = "npag",
      control = npagControl(points = 300L, cycles = 15L, gammaOptimize = TRUE, muExpand = FALSE)
    )
    expect_s3_class(f, "nlmixr2FitData")
    .add <- unname(f$parFixedDf["add.sd", "Estimate"])
    .eff <- unname(f$parFixedDf["eff.sd", "Estimate"])
    expect_equal(.eff, 0.1 * .add, tolerance = 1e-3)
    ## every observation matched an endpoint, so nothing was dropped
    expect_false(any(grepl("match no endpoint", f$runInfo)))
  })
})
