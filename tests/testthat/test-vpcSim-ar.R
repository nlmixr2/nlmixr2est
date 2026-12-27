# vpcSim() and augPred() of models with an ar() residual error (#2615)
nmTest({
  .ar <- function() {
    ini({
      tcl <- log(4)
      tv <- log(30)
      eta.cl ~ 0.01
      add.sd <- 0.5
      rho <- c(0, 0.9, 1)
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      cp <- central / v
      cp ~ add(add.sd) + ar(rho)
    })
  }
  # a dose before, between and at the time of observations
  .arData <- function(n = 40) {
    .d <- do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        data.frame(
          ID = i,
          TIME = c(0, 1, 2, 3, 3.5, 4, 5, 5),
          EVID = c(1, 0, 0, 0, 1, 0, 1, 0),
          AMT = c(300, 0, 0, 0, 100, 0, 100, 0)
        )
      })
    )
    .d$DV <- ifelse(.d$EVID == 0, 8, NA_real_)
    .d
  }
  .posthoc <- function(mod, data, ...) {
    suppressWarnings(suppressMessages(nlmixr2(mod, data, "posthoc", ...)))
  }
  # rxode2 without the fix of nlmixr2/rxode2#3087
  .oldRxode2 <- function() {
    !("rx__isObs__" %in% all.names(rxode2::getBaseSimModel(rxode2::rxode2(.ar))))
  }

  test_that("ar() simulation models are refused when doses advance the residual", {
    .old <- quote(rx.arRes.cp <- rx.arPhi.cp * lag0(rx.arRes.cp, 1) + rxerr.cp)
    expect_error(.simModelAssertAr(.old), "newer 'rxode2'")
    .new <- quote({
      rx.arNew.cp <- rx.arPhi.cp * lag0(rx.arRes.cp, 1) + rxerr.cp
      rx.arRes.cp <- rx.arRes.cp + rx__isObs__ * (rx.arNew.cp - rx.arRes.cp)
    })
    expect_no_error(.simModelAssertAr(.new))
    expect_no_error(.simModelAssertAr(quote(sim <- rx_pred_ + rxerr.cp)))
  })

  test_that("vpcSim() is refused when doses advance the residual", {
    skip_if_not(.oldRxode2(), "rxode2 with nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData(3))
    expect_error(vpcSim(.fit, n = 2), "newer 'rxode2'")
  })

  test_that("augPred() works with an ar() residual error", {
    .fit <- .posthoc(.ar, .arData(3))
    .ap <- augPred(.fit)
    .ap <- .ap[.ap$time > 0 & .ap$time <= 3, ]
    .cl <- exp(log(4) + .fit$eta$eta.cl)
    # the predictions have no residual
    .ind <- .ap[.ap$ind == "Individual", ]
    expect_gt(nrow(.ind), 9)
    expect_equal(.ind$values, 10 * exp(-.cl[as.integer(as.character(.ind$id))] / 30 * .ind$time), tolerance = 1e-4)
    .pop <- .ap[.ap$ind == "Population", ]
    expect_gt(nrow(.pop), 9)
    expect_equal(.pop$values, 10 * exp(-4 / 30 * .pop$time), tolerance = 1e-4)
  })

  test_that("vpcSim() keeps the ar() standard deviation and correlation", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData())
    .sim <- vpcSim(.fit, n = 200, pred = TRUE)
    # the state of the residual is not an output
    expect_false(any(grepl("^rx[._]", names(.sim))))
    expect_length(.sim$pred, 40 * 5 * 200)
    .pred <- matrix(.sim$pred, ncol = 5, byrow = TRUE)
    expect_equal(.pred[, 1:3], outer(rep(10, nrow(.pred)), exp(-4 / 30 * 1:3)), tolerance = 1e-4)
    .t <- c(1, 2, 3, 4, 5)
    .w <- matrix(.sim$sim - .sim$ipred, ncol = length(.t), byrow = TRUE)
    expect_equal(apply(.w, 2, sd), rep(0.5, length(.t)), tolerance = 0.04)
    expect_equal(cor(.w), 0.9^abs(outer(.t, .t, "-")), tolerance = 0.03)
  })

  # censored at 7.5 with the M4 bound 7; small later doses keep it in reach
  .arCens <- function(n) {
    .d <- .arData(n)
    .d$AMT[.d$AMT == 100] <- 10
    .d$CENS <- as.integer(.d$EVID == 0 & .d$TIME == 3)
    .d$DV[.d$CENS == 1] <- 7.5
    .d$LIMIT <- ifelse(.d$CENS == 1, 7, NA_real_)
    .d
  }

  test_that("the ar() residual is truncated at LIMIT given the previous one", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .sim <- vpcSim(.posthoc(.ar, .arCens(40)), n = 100)
    expect_gt(min(.sim$sim), 7)
    # each draw is uniform on its conditional truncated normal distribution
    .e <- matrix(.sim$sim - .sim$ipred, ncol = 5, byrow = TRUE)
    .ip <- matrix(.sim$ipred, ncol = 5, byrow = TRUE)
    for (i in 1:5) {
      .m <- if (i == 1) 0 else 0.9 * .e[, i - 1]
      .s <- if (i == 1) 0.5 else 0.5 * sqrt(1 - 0.9^2)
      .p0 <- pnorm(7 - .ip[, i], .m, .s)
      if (i > 1) {
        expect_gt(mean(.p0), 0.01)
      }
      .u <- (pnorm(.e[, i], .m, .s) - .p0) / (1 - .p0)
      expect_gt(suppressWarnings(stats::ks.test(.u, "punif")$p.value), 0.001)
    }
  })

  test_that("a transformed ar() endpoint is truncated and the other one is not", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .two <- .ar |>
      rxode2::model({
        eff <- 10 + cp
        eff ~ add(b.sd)
      }, append = TRUE) |>
      rxode2::model(cp ~ add(add.sd) + ar(rho) + yeoJohnson(lam)) |>
      rxode2::ini(lam = 0.5, b.sd = 20)
    .d <- .arCens(10)
    .d$DVID <- "cp"
    .e <- .d[.d$EVID == 0, ]
    .e$DVID <- "eff"
    .e$DV <- 10
    .e$CENS <- 0L
    .e$LIMIT <- NA_real_
    .d <- rbind(.d, .e)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .sim <- vpcSim(.posthoc(.two, .d), n = 100)
    expect_false(anyNA(.sim$sim))
    expect_gte(min(.sim$sim[.sim$CMT == "cp"]), 7 - 1e-6)
    expect_lt(min(.sim$sim[.sim$CMT == "eff"]), 0)
  })

  test_that("npde works with an ar() residual error", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData(6), table = tableControl(npde = TRUE, nsim = 100))
    expect_length(.fit$NPDE, 6 * 5)
    expect_true(all(is.finite(.fit$NPDE)))
  })
})
