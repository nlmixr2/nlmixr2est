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
    expect_no_error(.simModelAssertAr(quote({
      rx.arNew.cp <- rx.arPhi.cp * lag0(rx.arRes.cp, 1) + rxerr.cp
      rx.arRes.cp <- rx.arRes.cp + rx__isObs__ * (rx.arNew.cp - rx.arRes.cp)
    })))
    expect_no_error(.simModelAssertAr(quote(sim <- rx_pred_ + rxerr.cp)))
  })

  test_that("vpcSim() is refused when doses advance the residual", {
    skip_if_not(.oldRxode2(), "rxode2 with nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData(3))
    expect_error(vpcSim(.fit, n = 2), "newer 'rxode2'")
  })

  test_that("augPred() works with an ar() residual error", {
    .ap <- augPred(.posthoc(.ar, .arData(3)))
    expect_true(all(c("Individual", "Population") %in% levels(.ap$ind)))
    expect_false(anyNA(.ap$values))
  })

  test_that("vpcSim() keeps the ar() standard deviation and correlation", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData())
    .sim <- vpcSim(.fit, n = 200, pred = TRUE)
    # the state of the residual is not an output
    expect_false(any(grepl("^rx[._]", names(.sim))))
    expect_length(.sim$pred, 40 * 5 * 200)
    expect_false(anyNA(.sim$pred))
    .t <- c(1, 2, 3, 4, 5)
    .w <- matrix(.sim$sim - .sim$ipred, ncol = length(.t), byrow = TRUE)
    expect_equal(apply(.w, 2, sd), rep(0.5, length(.t)), tolerance = 0.04)
    expect_equal(cor(.w), 0.9^abs(outer(.t, .t, "-")), tolerance = 0.03)
  })

  test_that("npde works with an ar() residual error", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData(6), table = tableControl(npde = TRUE, nsim = 100))
    expect_length(.fit$NPDE, 6 * 5)
    expect_true(all(is.finite(.fit$NPDE)))
  })
})
