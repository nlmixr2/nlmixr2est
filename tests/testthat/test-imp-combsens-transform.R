# imp/impmap with a transformed endpoint: the separate theta-sensitivity model
# (combSens = FALSE) must reach the fused build's estimates and objective (#1714).
nmTest({
  .d <- nlmixr2data::theo_sd
  # a lognormal prediction is -Inf where the model predicts 0 (before the dose)
  .dPos <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]

  .fitBoth <- function(mod, data, est = "imp") {
    .ctl <- function(combSens) {
      .args <- list(
        print = 0L,
        nIter = 4L,
        isample = 50L,
        covMethod = "",
        auto = FALSE,
        sigdig = 6,
        calcTables = FALSE,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
        combSens = combSens
      )
      do.call(if (est == "imp") impControl else impmapControl, .args)
    }
    lapply(c(fused = TRUE, separate = FALSE), function(cs) {
      rxode2::rxSetSeed(42)
      suppressWarnings(suppressMessages(nlmixr2(mod, data, est, .ctl(cs))))
    })
  }

  .expectSame <- function(fits) {
    .sep <- fits$separate
    .fused <- fits$fused
    # the separate run really used the separate theta-sensitivity model
    .models <- .sep$env$odeSwapInfo$models$name
    expect_true("thetaSens" %in% .models)
    expect_false("thetaSens" %in% .fused$env$odeSwapInfo$models$name)
    expect_false(isTRUE(.sep$control$combSens))
    expect_true(isTRUE(.fused$control$combSens))
    expect_true(is.finite(as.numeric(.sep$objf)))
    expect_true(all(is.finite(fixef(.sep))))
    expect_equal(as.numeric(.sep$objf), as.numeric(.fused$objf), tolerance = 1e-6)
    expect_equal(fixef(.sep), fixef(.fused), tolerance = 1e-6)
  }

  test_that("lnorm(): combSens = FALSE matches the fused build", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3
        lnorm.sd <- 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ lnorm(lnorm.sd)
      })
    }
    .fits <- .fitBoth(.mod, .dPos, "imp")
    .expectSame(.fits)
    # the non-mu thetas moved, so the comparison is not of two unmoved fits
    expect_gt(abs(fixef(.fits$separate)[["lnorm.sd"]] - 0.3), 1e-3)
    .expectSame(.fitBoth(.mod, .dPos, "impmap"))
  })

  test_that("lnorm() with an untransformed second endpoint: combSens = FALSE matches", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; te0 <- 1
        eta.ka ~ 0.6; eta.cl ~ 0.3
        lnorm.sd <- 0.3; eff.sd <- 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        eff <- te0 + 0.2 * cp
        cp ~ lnorm(lnorm.sd)
        eff ~ add(eff.sd)
      })
    }
    .dose <- .dPos[.dPos$EVID != 0, ]
    .dose$DVID <- 1L
    .cp <- .dPos[.dPos$EVID == 0, ]
    .cp$DVID <- 1L
    .eff <- .cp
    .eff$DVID <- 2L
    .eff$DV <- 1 + 0.2 * .cp$DV + 0.3 * sin(seq_len(nrow(.cp)))
    .dd <- rbind(.dose, .cp, .eff)
    .dd <- .dd[order(.dd$ID, .dd$TIME, -.dd$EVID), ]
    .expectSame(.fitBoth(.mod, .dd, "imp"))
  })

  test_that("estimated boxCox() lambda: combSens = FALSE matches the fused build", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7
        lambda <- c(-2, 0.8, 2)
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + boxCox(lambda)
      })
    }
    .fits <- .fitBoth(.mod, .d, "imp")
    .expectSame(.fits)
    expect_gt(abs(fixef(.fits$separate)[["lambda"]] - 0.8), 1e-3)
  })
})
