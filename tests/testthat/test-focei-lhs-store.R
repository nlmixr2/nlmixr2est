# FOCEi reads each record's lhs row from rxode2's store of the solve (rxLhsStoreSet(),
# slot 147) instead of running calc_lhs a second time; the reference objectives were
# computed without the store
nmTest({
  .lhsStoreFocei <- function(model, data, fast, outer = 0, ...) {
    foceiLhsStoreN_(TRUE)
    .ctl <- foceiControl(
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      fast = fast,
      maxOuterIterations = outer,
      maxInnerIterations = 100,
      etaPolish = "none",
      ...
    )
    .f <- suppressMessages(suppressWarnings(nlmixr2(model, data, "focei", .ctl)))
    list(n = foceiLhsStoreN_(TRUE), objf = .f$objective)
  }

  .lhsStoreLinCmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ prop(prop.sd)
    })
  }

  .lhsStoreOde <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }

  # alag() of the lagged dose leaves its own rx_yj_ and rx_lambda_ in the individual
  .lhsStoreLagTwo <- function() {
    ini({
      tka <- 0
      tcl <- log(0.1)
      tv <- log(10)
      eta.ka ~ 1
      eta.cl ~ 2
      a1 <- 1
      a2 <- 10
      talag <- c(0, 0.5)
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(gut) <- -ka * gut
      d / dt(center) <- ka * gut - cl / v * center
      alag(gut) <- talag
      cp <- center / v
      eff <- 100 - cp
      cp ~ add(a1)
      eff ~ add(a2) | pca
    })
  }

  # solver rounding alone moves these ODE objectives by up to 1e-6 (relative) between machines
  .lhsStoreOdeTol <- 1e-5
  # at the default tolerances one subject's search may end 2e-3 from its mode
  .lhsStoreRx <- rxode2::rxControl(atol = 1e-11, rtol = 1e-11)

  # n: subject solves that read the stored rows
  .lhsStoreCheck <- function(model, fast, objf, ...) {
    .r <- .lhsStoreFocei(model, nlmixr2data::theo_sd, fast, ...)
    skip_if(.r$n < 0, "rxode2 without the lhs store rows FOCEi needs")
    expect_gt(.r$n, 0)
    expect_equal(.r$objf, objf, tolerance = 1e-7)
  }

  test_that("linCmt() FOCEi reads the stored lhs rows", {
    skip_on_cran()
    .lhsStoreCheck(.lhsStoreLinCmt, FALSE, 199.6219265201)
    .lhsStoreCheck(.lhsStoreLinCmt, TRUE, 199.6204285061)
  })

  test_that("ODE FOCEi reads the stored lhs rows", {
    skip_on_cran()
    .lhsStoreCheck(.lhsStoreOde, FALSE, 199.6219265131, rxControl = .lhsStoreRx)
    # the fast fit solves the inner model on a re-based CMT table: no rows are read
    .r <- .lhsStoreFocei(.lhsStoreOde, nlmixr2data::theo_sd, TRUE, rxControl = .lhsStoreRx)
    expect_lte(.r$n, 0)
    expect_equal(.r$objf, 199.6204285047, tolerance = 1e-7)
  })

  test_that("a lagged dose with two endpoints gives the objective computed without the store", {
    skip_on_cran()
    .r <- .lhsStoreFocei(.lhsStoreLagTwo, nlmixr2data::warfarin, FALSE)
    skip_if(.r$n < 0, "rxode2 without the lhs store rows FOCEi needs")
    expect_gt(.r$n, 0)
    expect_equal(.r$objf, 11265.03653794, tolerance = 1e-7)
  })

  # the walk reads one transformation from the individual: endpoints that differ in it need calc_lhs
  test_that("endpoints with different transformations are not read from the store", {
    skip_on_cran()
    .two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        a <- 0.3
        b <- 0.2
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        eff <- 1 + cp
        cp ~ add(a)
        eff ~ lnorm(b) | eff
      })
    }
    .d <- nlmixr2data::theo_sd
    .eff <- .d$EVID == 0 & seq_len(nrow(.d)) %% 2 == 0
    .d$DVID <- ifelse(.eff, "eff", "cp")
    .d$DV <- .d$DV + .eff
    .r <- .lhsStoreFocei(.two, .d, FALSE, rxControl = .lhsStoreRx)
    expect_lte(.r$n, 0)
    expect_equal(.r$objf, 358.1088247935, tolerance = .lhsStoreOdeTol)
  })

  # lambda changes from record to record with a time-varying covariate: the walk needs each
  # record's own value, which the solve left only for the last record
  test_that("a covariate-dependent lambda is read per record, not from the last one", {
    skip_on_cran()
    .tv <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        lam <- 0.2 + 0.5 * TV
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd) + boxCox(lam)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$TV <- .d$TIME / 24
    .r <- .lhsStoreFocei(.tv, .d, FALSE)
    expect_lte(.r$n, 0) # -1: rxode2 without the rows
    expect_equal(.r$objf, 4.1721083331, tolerance = .lhsStoreOdeTol)
    # the same model with a constant lambda reads the rows
    .cst <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        lam <- 0.2
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd) + boxCox(lam)
      })
    }
    .con <- .lhsStoreFocei(.cst, .d, FALSE)
    skip_if(.con$n < 0, "rxode2 without the lhs store rows FOCEi needs")
    expect_gt(.con$n, 0)
    expect_equal(.con$objf, 29.9286934528, tolerance = .lhsStoreOdeTol)
  })

  test_that("every outer evaluation reads the stored rows", {
    skip_on_cran()
    .one <- .lhsStoreFocei(.lhsStoreLinCmt, nlmixr2data::theo_sd, FALSE)
    skip_if(.one$n < 0, "rxode2 without the lhs store rows FOCEi needs")
    .more <- .lhsStoreFocei(.lhsStoreLinCmt, nlmixr2data::theo_sd, FALSE, outer = 2)
    expect_gt(.more$n, 2 * .one$n)
  })

  # an eta without sensitivities is differenced on the pred model, whose solves store
  # their own rows between the inner solve and the walk
  test_that("finite-difference eta legs leave the walk to calc_lhs", {
    skip_on_cran()
    .lag <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -1.5
        eta.cl ~ 0.3
        eta.lag ~ 0.1
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        alag(depot) <- exp(tlag + eta.lag)
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .r <- .lhsStoreFocei(.lag, nlmixr2data::theo_sd, FALSE, eventSens = "fd")
    expect_lte(.r$n, 0)
  })

  # The stored row is what calc_lhs saw during the solve: with podo() that is the rate of
  # an infusion, and after a reset tad() is NA.  The walk, like rxSolve()'s output, reads
  # the amount and the time since the dose, so such a model must not read the store.
  .lhsStoreDoseHist <- function(expr) {
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.1
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(center) <- -cl / v * center
        cp <- center / v + HIST
        cp ~ prop(prop.sd)
      })
    }
    body(.m) <- do.call(substitute, list(body(.m), list(HIST = expr)))
    .m
  }

  .lhsStoreRecords <- function(dose) {
    .obs <- data.frame(TIME = c(1, 3, 6, 9, 13, 15, 20), AMT = 0, RATE = 0, EVID = 0, DV = c(8, 6, 4, 3, 1, 1, 1))
    do.call(
      rbind,
      lapply(1:3, function(.id) {
        .d <- rbind(dose, .obs)
        .d$ID <- .id
        .d$DV <- .d$DV * (1 + .id / 10)
        .d[order(.d$TIME), ]
      })
    )
  }

  test_that("podo() of an infusion is not read from the store", {
    skip_on_cran()
    .d <- .lhsStoreRecords(data.frame(TIME = 0, AMT = 320, RATE = 160, EVID = 1, DV = 0))
    .r <- .lhsStoreFocei(.lhsStoreDoseHist(quote(0.001 * podo())), .d, FALSE)
    # the same model with the amount written in
    .ref <- .lhsStoreFocei(.lhsStoreDoseHist(0.32), .d, FALSE)
    expect_lte(.r$n, 0)
    expect_equal(.r$objf, .ref$objf, tolerance = 1e-7)
  })

  test_that("tad() after a reset is not read from the store", {
    skip_on_cran()
    .d <- .lhsStoreRecords(data.frame(TIME = c(0, 12), AMT = c(320, 0), RATE = 0, EVID = c(1, 3), DV = 0))
    .d$TD <- .d$TIME
    .r <- .lhsStoreFocei(.lhsStoreDoseHist(quote(0.1 * tad())), .d, FALSE)
    # no reset in the dose history the walk replays: tad() is the time since the dose
    .ref <- .lhsStoreFocei(.lhsStoreDoseHist(quote(0.1 * TD)), .d, FALSE)
    expect_lte(.r$n, 0)
    expect_equal(.r$objf, .ref$objf, tolerance = 1e-7)
  })
})
