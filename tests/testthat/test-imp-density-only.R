# imp/impmap importance weights read only the density at each sampled eta, so
# they are solved without the inner model's eta sensitivities (#1704): with the
# pred-only model when nothing else reads the solve, and with the separate
# theta-sensitivity model when the M-step harvests its columns.
nmTest({
  .densityN <- function() .odeSwapInfo()$likDensityOnlyN
  .harvestN <- function() .odeSwapInfo()$impThetaSensHarvestN

  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .fit <- function(combSens) {
    rxode2::rxSetSeed(42)
    suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "imp",
      impControl(
        print = 0L,
        nIter = 4L,
        isample = 50L,
        covMethod = "",
        auto = FALSE,
        sigdig = 6,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
        combSens = combSens
      )
    )))
  }

  test_that("imp weights skip the eta sensitivities and still harvest", {
    .n0 <- .densityN()
    .h0 <- .harvestN()
    .sep <- .fit(FALSE)
    # every E-step sample of every subject and iteration went density-only,
    # and the M-step read its theta columns from those same solves
    expect_gte(.densityN() - .n0, 4L * 12L * 50L)
    expect_gte(.harvestN() - .h0, 4L * 12L * 50L)
    .n1 <- .densityN()
    .fused <- .fit(TRUE)
    # the fused build harvests from each sample's inner solve; only the
    # proposal-center evaluations skip the eta sensitivities
    expect_gt(.densityN() - .n1, 0)
    expect_lt(.densityN() - .n1, 4L * 12L * 50L)
    expect_equal(as.numeric(.sep$objf), as.numeric(.fused$objf), tolerance = 1e-4)
    expect_equal(unname(fixef(.sep)), unname(fixef(.fused)), tolerance = 1e-4)
  })

  test_that("sir=TRUE weights every sample with the pred-only model", {
    .n0 <- .densityN()
    rxode2::rxSetSeed(42)
    .f <- suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "impmap",
      impmapControl(
        print = 0L,
        nIter = 3L,
        isample = 50L,
        sir = TRUE,
        sirSample = 25L,
        covMethod = "",
        auto = FALSE,
        combSens = TRUE
      )
    )))
    expect_true(is.finite(as.numeric(.f$objf)))
    expect_gte(.densityN() - .n0, 3L * 12L * 50L)
  })

  test_that("linCmt() weights keep the inner model (shared linCmt solver state)", {
    .lin <- function() {
      ini({
        tka <- 0.45; tcl <- 1; cl.wt <- 0.75; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + cl.wt * log(WT / 70) + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .n0 <- .densityN()
    rxode2::rxSetSeed(42)
    # the pred model carries fewer linCmt() states than the inner model, so
    # its solve was refused and the covariance step aborted the fit.
    # combSens = TRUE: with FALSE the weights come from the theta-sens model
    .f <- suppressWarnings(suppressMessages(nlmixr2(
      .lin,
      nlmixr2data::theo_sd,
      "impmap",
      impmapControl(print = 0L, nIter = 3L, isample = 50L, auto = FALSE, combSens = TRUE)
    )))
    expect_true(is.finite(as.numeric(.f$objf)))
    expect_true(all(is.finite(diag(.f$cov))))
    expect_equal(.densityN(), .n0)
  })

  test_that("two endpoints weight from the theta-sensitivity model as fused", {
    .mod2 <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; te0 <- 1
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7; eff.sd <- 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        eff <- te0 + 0.2 * cp
        cp ~ add(add.sd)
        eff ~ add(eff.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .dose <- .d[.d$EVID != 0, ]
    .dose$DVID <- 1L
    .cp <- .d[.d$EVID == 0, ]
    .cp$DVID <- 1L
    .eff <- .cp
    .eff$DVID <- 2L
    .eff$DV <- 1 + 0.2 * .cp$DV + 0.3 * sin(seq_len(nrow(.cp)))
    .dd <- rbind(.dose, .cp, .eff)
    .dd <- .dd[order(.dd$ID, .dd$TIME, -.dd$EVID), ]
    .fit2 <- function(combSens) {
      rxode2::rxSetSeed(42)
      suppressWarnings(suppressMessages(nlmixr2(
        .mod2,
        .dd,
        "imp",
        impControl(
          print = 0L,
          nIter = 4L,
          isample = 50L,
          covMethod = "",
          auto = FALSE,
          sigdig = 6,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
          combSens = combSens
        )
      )))
    }
    .n0 <- .densityN()
    .sep <- .fit2(FALSE)
    expect_gte(.densityN() - .n0, 4L * 12L * 50L)
    .fused <- .fit2(TRUE)
    expect_equal(as.numeric(.sep$objf), as.numeric(.fused$objf), tolerance = 1e-6)
    expect_equal(unname(fixef(.sep)), unname(fixef(.fused)), tolerance = 1e-6)
  })
})
