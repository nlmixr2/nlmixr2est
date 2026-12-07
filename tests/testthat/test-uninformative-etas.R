nmTest({
  test_that("uninformative etas", {
    data <- data.frame(
      ID = c(
        11,
        11,
        11,
        11,
        11,
        11,
        11,
        12,
        12,
        12,
        12,
        12,
        12,
        12,
        13,
        13,
        13,
        13,
        13,
        13,
        13,
        13,
        21,
        21,
        21,
        21,
        21,
        21,
        21,
        22,
        22,
        22,
        22,
        22,
        22,
        22,
        23,
        23,
        23,
        23,
        23,
        23,
        23
      ),
      TIME = c(
        0,
        0.05,
        0.25,
        0.5,
        1,
        3,
        5,
        0,
        0.05,
        0.25,
        0.5,
        1,
        3,
        5,
        0,
        0.05,
        0.25,
        0.5,
        1,
        3,
        5,
        8,
        0,
        0.25,
        0.5,
        1,
        3,
        5,
        8,
        0,
        0.25,
        0.5,
        1,
        3,
        5,
        8,
        0,
        0.25,
        0.5,
        1,
        3,
        5,
        8
      ),
      DV = c(
        NA,
        2017.85,
        1323.74,
        792.5,
        822.72,
        36.27,
        3.33,
        NA,
        1702,
        1290.75,
        1095.95,
        907.6,
        125.44,
        14.44,
        NA,
        1933.04,
        1242.43,
        661.22,
        193.52,
        1.75,
        NA,
        NA,
        NA,
        706.58,
        1063.14,
        2257.62,
        941.33,
        629.69,
        100,
        NA,
        1462.95,
        2217.76,
        2739.5,
        705.3,
        108.47,
        8.75,
        NA,
        211.66,
        467.23,
        174.24,
        153.6,
        27.07,
        2.81
      ),
      AMT = c(
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        5,
        0,
        0,
        0,
        0,
        0,
        0,
        5,
        0,
        0,
        0,
        0,
        0,
        0,
        5,
        0,
        0,
        0,
        0,
        0,
        0
      ),
      EVID = c(
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0
      ),
      CMT = c(
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        1,
        2,
        2,
        2,
        2,
        2,
        2,
        1,
        2,
        2,
        2,
        2,
        2,
        2,
        1,
        2,
        2,
        2,
        2,
        2,
        2
      ),
      DOSE = c(
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5,
        5
      ),
      ROUTE = c(
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        2
      )
    )

    # First fit with if statement to indicate diff IV/PO
    modA <- function() {
      ini({
        tka <- 0.45   # Log Ka
        tcl <- -7     # Log Cl
        tv  <- -8     # Log V
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl/v * center
        cp <- center/v
        cp ~ prop(prop.sd)
      })
    }

    f <- .nlmixr(modA, data, "saem", control = saemControl(print = 0))

    expect_true(all(f$etaObf$eta.ka[1:3] == 0))

    f2 <- .nlmixr(modA, data, "saem", control = saemControl(handleUninformativeEtas = FALSE, print = 0))

    expect_false(all(f2$etaObf$eta.ka[1:3] == 0))

    # First fit with if statement to indicate diff IV/PO
    modB <- function() {
      ini({
        tka <- 0.45   # Log Ka
        tcl <- -7     # Log Cl
        tv  <- -8     # Log V
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.7
      })
      model({ # non mu referenced non-informative eta
        ka <- tka * exp(eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl/v * center
        cp <- center/v
        cp ~ prop(prop.sd)
      })
    }

    f <- .nlmixr(modB, data, "saem", control = saemControl(print = 0))

    expect_true(all(f$etaObf$eta.ka[1:3] == 0))

    f2 <- .nlmixr(modB, data, "saem", control = saemControl(handleUninformativeEtas = FALSE, print = 0))

    expect_false(all(f2$etaObf$eta.ka[1:3] == 0))
  })
})

nmTest({
  test_that("an eta is not called uninformative when the predictions underflow", {
    ## Call the informativeness test with the environment .uninformativeEtas() builds for it:
    ## one subject, one eta, three rows (eta-, eta+, eta0).  The statistic is
    ## |pred(+) - pred(0)| + |pred(-) - pred(0)|; informative when it exceeds tol.
    .ue <- function(val, tol = 1e-7) {
      .env <- new.env(parent = emptyenv())
      .env$nid <- 1L
      .env$neta <- 1L
      .env$simId <- 1:3
      .env$id <- rep(1L, 3)
      .env$w <- rep(1L, 3)
      .env$pm <- c(-1L, 1L, 0L)
      .env$val <- val
      .env$tol <- tol
      .Call("_nlmixr2est_uninformativeEta", .env)[1, 1]
    }

    ## real predictions, perturbing the eta does nothing -- still uninformative
    expect_equal(.ue(c(10, 10, 10)), 0L)

    ## real predictions that move with the eta -- informative
    expect_equal(.ue(c(12, 8, 9)), 1L)

    ## a linear eta effect has no second difference but is informative (#1756)
    expect_equal(.ue(c(9, 11, 10)), 1L)
    ## so is one that moves only one arm
    expect_equal(.ue(c(10, 11, 10)), 1L)

    ## opposite effects on two observations do not cancel: 10 + eta and 10 - eta
    .env <- new.env(parent = emptyenv())
    .env$nid <- 1L
    .env$neta <- 1L
    .env$simId <- rep(1:3, each = 2L)
    .env$id <- rep(1L, 6L)
    .env$w <- rep(1L, 6L)
    .env$pm <- rep(c(-1L, 0L, 1L), each = 2L)
    .env$obs <- rep(1:2, 3L)
    .env$val <- c(9, 11, 10, 10, 11, 9)
    .env$tol <- 1e-7
    expect_equal(.Call("_nlmixr2est_uninformativeEta", .env)[1, 1], 1L)

    ## poor initial estimates can underflow every prediction; the statistic then vanishes for a
    ## reason that has nothing to do with the eta, so it must not be frozen
    expect_equal(.ue(c(4e-11, 4e-11, 2e-11)), 1L)

    ## a solve that failed or overflowed is not evidence the eta is uninformative either,
    ## whether it failed on every perturbation arm or on only one of them
    expect_equal(.ue(c(NaN, NaN, NaN)), 1L)
    expect_equal(.ue(c(NA_real_, NA_real_, NA_real_)), 1L)
    expect_equal(.ue(c(Inf, Inf, Inf)), 1L)
    expect_equal(.ue(c(10, 10, NaN)), 1L)
    expect_equal(.ue(c(NaN, 10, 10)), 1L)
    expect_equal(.ue(c(10, NA_real_, 10)), 1L)
    expect_equal(.ue(c(10, 10, Inf)), 1L)
  })
})

nmTest({
  test_that("the informativeness verdict does not depend on the observation count", {
    ## Same as above, but with `n` observations per subject, laid out the way
    ## .uninformativeEtasExpand() does: all eta- rows, then all eta0, then all eta+.
    .ueN <- function(predPm, pred0, n, tol = 1e-7) {
      .env <- new.env(parent = emptyenv())
      .env$nid <- 1L
      .env$neta <- 1L
      .env$simId <- seq_len(3L * n)
      .env$id <- rep(1L, 3L * n)
      .env$w <- rep(1L, 3L * n)
      .env$pm <- rep(c(-1L, 0L, 1L), each = n)
      .env$val <- rep(c(predPm, pred0, predPm), each = n)
      .env$tol <- tol
      .Call("_nlmixr2est_uninformativeEta", .env)[1, 1]
    }

    ## The predictions underflow, so the eta must stay free no matter how richly the
    ## subject was sampled.  An accumulated (rather than largest) prediction crosses
    ## `tol` on sample count alone and freezes it again from about n = 834.
    for (.n in c(1L, 10L, 833L, 1000L, 5000L)) {
      expect_equal(.ueN(4e-11, 4e-11, .n), 1L)
    }

    ## real predictions the eta does not move -- uninformative at every n
    for (.n in c(1L, 10L, 1000L)) {
      expect_equal(.ueN(10, 10, .n), 0L)
    }

    ## real predictions the eta does move -- informative at every n
    for (.n in c(1L, 10L, 1000L)) {
      expect_equal(.ueN(10, 9, .n), 1L)
    }
  })
})

nmTest({
  test_that("a linear eta on a dose-free model is informative (#1756)", {
    .lin <- function() {
      ini({
        tv <- 1
        eta.v ~ 0.3
        add.sd <- 0.5
      })
      model({
        v <- tv + eta.v
        v ~ add(add.sd)
      })
    }
    .d <- rxode2::rxWithSeed(1756L, {
      .eta <- stats::rnorm(60L, 0, sqrt(0.3))
      data.frame(
        ID = rep(1:60, each = 4L),
        TIME = rep(1:4, 60L),
        DV = 1 + rep(.eta, each = 4L) + stats::rnorm(240L, 0, 0.5)
      )
    })
    for (.rev in c(FALSE, TRUE)) {
      .fit <- .nlmixr(.lin, .d, "saem", control = saemControl(print = 0, revisitUninformativeEtas = .rev))
      expect_gt(.fit$omega["eta.v", "eta.v"], 0.15)
      expect_false(all(.fit$etaObf$eta.v == 0))
    }
  })
})
