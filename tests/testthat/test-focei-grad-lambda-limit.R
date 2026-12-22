# fast = TRUE with an estimated boxCox lambda and M2/M4 (finite LIMIT) data: the
# transformed LIMIT moves with lambda by d tbs(LIMIT) / d lambda, not as far as the
# transformed DV does (#2043).
nmTest({
  .lamLimitData <- function(type) {
    d <- nlmixr2data::theo_sd
    d$CENS <- 0
    d$LIMIT <- NA_real_
    obs <- d$EVID == 0
    if (type == "M2") {
      d$LIMIT[obs] <- 0.5
    } else {
      blq <- obs & d$DV < 3 & d$TIME > 0
      d$CENS[blq] <- 1
      d$DV[blq] <- 3
      d$LIMIT[blq] <- 2
    }
    d
  }
  .lamLimitAdd <- function() {
    ini({
      tka <- 0.15; tcl <- 1.25; tv <- 3.15
      eta.ka ~ 0.5; eta.cl ~ 0.25; eta.v ~ 0.1
      add.sd <- 0.75; lambda <- c(-1, 0.7, 2)
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + boxCox(lambda)
    })
  }
  .lamLimitProp <- function() {
    ini({
      tka <- 0.15; tcl <- 1.25; tv <- 3.15
      eta.ka ~ 0.5; eta.cl ~ 0.25; eta.v ~ 0.1
      add.sd <- 0.5; prop.sd <- 0.1; lambda <- c(-1, 0.7, 2)
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)
    })
  }
  .lamLimitCtl <- function(fast, ..., covMethod = "") {
    foceiControl(
      print = 0L,
      covMethod = covMethod,
      fast = fast,
      sigdig = 4,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      ...
    )
  }
  # analytic gradient (and its evaluation count) against a cached central difference
  .lamLimitChk <- function(mk, type, est, key, ...) {
    d <- .lamLimitData(type)
    ph <- suppressMessages(suppressWarnings(nlmixr2(mk, d, est, .lamLimitCtl(TRUE, ...))))
    r <- .foceiObjGradRefit(ph, .uiPinTheta(ph$ui, ph))
    expect_gt(r$nAnalyticGradDirect, 0L)
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- suppressMessages(do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm))))
      suppressMessages(suppressWarnings(nlmixr2(ui2, d, est, .lamLimitCtl(FALSE, ...))))$objf
    }
    h <- 1e-4
    fd <- .gradRef(paste0("lambda-limit-", key), function() {
      vapply(
        names(base),
        function(nm) {
          (ofvAt(nm, base[[nm]] + h) - ofvAt(nm, base[[nm]] - h)) / (2 * h)
        },
        numeric(1)
      )
    })
    expect_equal(unname(r$gradient[names(base)]), unname(fd), tolerance = 1e-3, info = key)
  }

  test_that("estimated lambda with M2/M4 LIMIT rows: FOCEI and FOCE gradients", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .lamLimitChk(.lamLimitAdd, "M2", "focei", "focei-m2")
    .lamLimitChk(.lamLimitAdd, "M4", "focei", "focei-m4")
    .lamLimitChk(.lamLimitProp, "M2", "foce", "foce-m2")
    .lamLimitChk(.lamLimitProp, "M4", "foce", "foce-plus-m4", foce = "foce+")
  })

  test_that("estimated lambda with LIMIT rows: the covariance is not analytic", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    expect_message(
      ph <- suppressWarnings(nlmixr2(
        .lamLimitAdd,
        .lamLimitData("M2"),
        "focei",
        .lamLimitCtl(TRUE, covMethod = "analytic")
      )),
      "estimated lambda with LIMIT",
      fixed = TRUE
    )
    expect_false(grepl("analytic", ph$covMethod, fixed = TRUE))
    expect_message(
      expect_null(suppressWarnings(.foceiCovAnalyticCalc(ph))),
      "estimated lambda with LIMIT",
      fixed = TRUE
    )
  })

  test_that("estimated lambda with LIMIT rows: AGQ keeps the finite-difference gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    ph <- suppressMessages(suppressWarnings(
      nlmixr2(.lamLimitAdd, .lamLimitData("M2"), "focei", .lamLimitCtl(TRUE, nAGQ = 2))
    ))
    r <- .foceiObjGradRefit(ph, .uiPinTheta(ph$ui, ph))
    expect_null(r$gradient)
    expect_identical(r$nAnalyticGradDirect, 0L)
  })
})
