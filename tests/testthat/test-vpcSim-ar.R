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
    !("rx__isObs__" %in% .simModelUnboundedNames(rxode2::getBaseSimModel(rxode2::rxode2(.ar))))
  }

  test_that("ar() simulation models are refused when doses advance the residual", {
    .old <- quote(rx.arRes.cp <- rx.arPhi.cp * lag0(rx.arRes.cp, 1) + rxerr.cp)
    expect_error(.simModelAssertAr(.old), "newer 'rxode2'")
    expect_no_error(.simModelAssertAr(quote({
      rx.arNew.cp <- rx.arPhi.cp * lag0(rx.arRes.cp, 1) + rxerr.cp
      rx.arRes.cp <- rx.arRes.cp + rx__isObs__ * (rx.arNew.cp - rx.arRes.cp)
    })))
    expect_no_error(.simModelAssertAr(quote(sim <- rx_pred_ + rxerr.cp)))
    # the bounded simulation of rxode2 does not show that it is fixed
    expect_error(
      .simModelAssertAr(bquote({
        .(.old)
        if (rxControl(simBounds) && present(rx.simLower.cp)) {
          rx.arRes.cp <- rxTnormAr(rx_pred_, 1, ifelse(rx__isObs__, rx.simLower.cp, NA), NA, rx.arPhi.cp)
        }
      })),
      "newer 'rxode2'"
    )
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

  # Each draw is uniform on its conditional truncated normal distribution: given
  # the previous residual, or with a joint draw given both neighbors
  .expectTruncated <- function(sim, trans = identity, joint = FALSE) {
    expect_true(all(is.finite(sim$sim)))
    expect_gt(min(sim$sim), 7 - 1e-6)
    .ip <- matrix(trans(sim$ipred), ncol = 5, byrow = TRUE)
    .e <- matrix(trans(sim$sim), ncol = 5, byrow = TRUE) - .ip
    .sd <- if (identical(trans, identity)) 0.5 else 0.05
    .beyond <- numeric(5)
    for (i in 1:5) {
      .nb <- intersect(if (joint) c(i - 1, i + 1) else i - 1, 1:5)
      # AR(1) with correlation 0.9 between neighbors
      .m <- switch(length(.nb) + 1, 0, 0.9 * .e[, .nb], 0.9 / (1 + 0.9^2) * rowSums(.e[, .nb, drop = FALSE]))
      .s <- .sd * switch(length(.nb) + 1, 1, sqrt(1 - 0.9^2), sqrt((1 - 0.9^2) / (1 + 0.9^2)))
      .p0 <- pnorm(trans(7) - .ip[, i], .m, .s)
      .beyond[i] <- mean(.p0)
      # where nearly all is beyond the bound this loses its precision
      .w <- .p0 < 1 - 1e-8
      .u <- (pnorm(.e[, i], .m, .s) - .p0)[.w] / (1 - .p0[.w])
      expect_gt(suppressWarnings(stats::ks.test(.u, "punif")$p.value), 0.001)
    }
    # the bound matters; given both neighbors not at every record
    expect_gt(if (joint) max(.beyond) else min(.beyond[-1]), 0.01)
  }

  # by the simulation of rxode2 when it has the bounds, and by the truncation
  # for an rxode2 without them
  .bothTruncated <- function(fit, n, trans = identity, cmt = NULL, ...) {
    .cur <- function(sim) if (is.null(cmt)) sim else sim[sim$CMT == cmt, ]
    .args <- list(...)
    if (.rxHasSimBounds()) {
      .sim <- vpcSim(fit, n = n, ...)
      .expectTruncated(.cur(.sim), trans, joint = TRUE)
      .args$simBounds <- FALSE
    }
    .old <- with_mocked_bindings(do.call(vpcSim, c(list(fit, n = n), .args)), .rxHasSimBounds = function() FALSE)
    .expectTruncated(.cur(.old), trans)
    invisible(.old)
  }

  test_that("the ar() residual is truncated at LIMIT given the previous one", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .bothTruncated(.posthoc(.ar, .arCens(40)), n = 100)
  })

  test_that("a prediction of 0 at the dose does not spoil a log-normal ar() residual", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    # an oral dose, so that the concentration is 0 at the dose
    .oral <- function() {
      ini({
        tcl <- log(4)
        tv <- log(30)
        eta.cl ~ 0.01
        add.sd <- 0.05
        rho <- c(0, 0.9, 1)
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -5 * depot
        d/dt(central) <- 5 * depot - cl / v * central
        cp <- central / v
        cp ~ lnorm(add.sd) + ar(rho)
      })
    }
    # log(0) is -Inf without safeLog
    .bothTruncated(.posthoc(.oral, .arCens(40)), n = 100, trans = log, safeLog = FALSE)
  })

  test_that("with two endpoints only the ar() one with a LIMIT is truncated", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .two <- .ar |>
      rxode2::model(cp ~ lnorm(add.sd) + ar(rho)) |>
      rxode2::model(
        {
          eff <- 10 + cp
          eff ~ add(b.sd)
        },
        append = TRUE
      ) |>
      rxode2::ini(add.sd = 0.05, b.sd = 20)
    .d <- .arCens(20)
    .d$DVID <- "cp"
    .e <- .d[.d$EVID == 0, ]
    .e$DVID <- "eff"
    .e$DV <- 10
    .e$CENS <- 0L
    .e$LIMIT <- NA_real_
    .d <- rbind(.d, .e)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .sim <- .bothTruncated(.posthoc(.two, .d), n = 50, trans = log, cmt = "cp")
    expect_lt(min(.sim$sim[.sim$CMT == "eff"]), 0)
  })

  test_that("npde works with an ar() residual error", {
    skip_if(.oldRxode2(), "rxode2 without nlmixr2/rxode2#3087")
    .fit <- .posthoc(.ar, .arData(6), table = tableControl(npde = TRUE, nsim = 100))
    expect_length(.fit$NPDE, 6 * 5)
    expect_true(all(is.finite(.fit$NPDE)))
  })
})
