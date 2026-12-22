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

  # n: subject solves that read the stored rows
  .lhsStoreCheck <- function(model, fast, objf) {
    .r <- .lhsStoreFocei(model, nlmixr2data::theo_sd, fast)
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
    .lhsStoreCheck(.lhsStoreOde, FALSE, 199.6218687218)
    # the fast fit solves the inner model on a re-based CMT table: no rows are read
    expect_equal(.lhsStoreFocei(.lhsStoreOde, nlmixr2data::theo_sd, TRUE)$objf, 199.6204222184, tolerance = 1e-7)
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
    .d <- nlmixr2data::theo_sd
    .d$TV <- .d$TIME / 24
    .r <- .lhsStoreFocei(.tv, .d, FALSE)
    expect_lte(.r$n, 0) # -1: rxode2 without the rows
    expect_equal(.r$objf, 4.1721083331, tolerance = 1e-7)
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
    expect_equal(.con$objf, 29.9286934528, tolerance = 1e-7)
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
})
