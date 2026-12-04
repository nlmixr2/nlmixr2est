# A declined adjointGrad = TRUE fit is the adjointGrad = FALSE fit, and the shapes the route
# must not fit silently (multi-endpoint models, missing DV) give the forward answer (#1496).
# Needs an rxode2 with the continuous adjoint and its first-order companions.

nmTest({
  skip_if_not(.foceiAdjointRxOk() && .foceiLeanRxOk(), "this rxode2 has no first-order adjoint route")
  skip_if_not_installed("nlmixr2data")
  dop <- rxode2::rxControl(method = "dop853")
  tight <- rxode2::rxControl(method = "dop853", atol = 1e-10, rtol = 1e-10)
  nSeeded <- function(f) {
    n <- f$env$nAdjSeeded
    if (is.null(n)) 0L else n
  }
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
  ctl <- function(maxOuterIterations = 0L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      sigdig = 8L,
      maxOuterIterations = maxOuterIterations,
      maxInnerIterations = 300L,
      calcTables = FALSE,
      ...
    )
  }
  fit1 <- function(m, d, ...) {
    .withMsgs(suppressWarnings(nlmixr2(m, d, "focei", ctl(...))))
  }
  # a fit that declines is the adjointGrad = FALSE one: objective path, control and messages
  sameAsFalse <- function(m, d, why, fastUser = NULL, ...) {
    ra <- fit1(m, d, adjointGrad = TRUE, rxControl = dop, maxOuterIterations = 3L, ...)
    rf <- if (is.null(fastUser)) {
      fit1(m, d, rxControl = dop, maxOuterIterations = 3L, ...)
    } else {
      fit1(m, d, rxControl = dop, maxOuterIterations = 3L, ...)
    }
    expect_length(.note(ra), 1L)
    expect_match(.note(ra), why, fixed = TRUE)
    expect_match(.note(ra), "using the adjointGrad = FALSE gradient on 'dop853'", fixed = TRUE)
    expect_length(.note(rf), 0L)
    expect_equal(nSeeded(ra$f), 0)
    expect_identical(ra$f$objf, rf$f$objf)
    expect_identical(ra$f$parHistData, rf$f$parHistData)
    expect_identical(ra$f$control$fast, rf$f$control$fast)
    expect_identical(ra$f$control$outerOptTxt, rf$f$control$outerOptTxt)
    expect_identical(ra$f$control$rel.tol, rf$f$control$rel.tol)
    invisible(ra)
  }
  d <- nlmixr2data::theo_sd
  mf <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- 0
      wtcl <- 0.5
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.f ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      f(depot) <- exp(tf + eta.f)
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  # a modeled lag and bioavailability: thetas the adjoint would sweep through the dosing modifiers
  mlag <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tlag <- 0.3
      tf <- 0
      wtcl <- 0.5
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v)
      fb <- tf
      d / dt(depot) <- -ka * depot
      alag(depot) <- tlag
      f(depot) <- fb
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  test_that("adjointGrad = TRUE keeps an explicit fast = FALSE and remembers a defaulted fast", {
    .a <- foceiControl(adjointGrad = TRUE)
    expect_true(.a$fast)
    expect_true(.a$adjointFastForced)
    .b <- foceiControl(adjointGrad = TRUE, fast = FALSE)
    expect_false(.b$fast)
    expect_false(.b$adjointFastForced)
    expect_false(foceiControl(adjointGrad = TRUE, fast = TRUE)$adjointFastForced)
    # a rebuilt control keeps it
    expect_true(do.call(foceiControl, unclass(.a))$adjointFastForced)
    expect_false(foceiControl()$adjointFastForced)
  })

  test_that("an explicit fast = FALSE declines the route once and is the adjointGrad = FALSE fit", {
    skip_on_cran()
    ra <- fit1(.adjModTh, d, adjointGrad = TRUE, fast = FALSE, rxControl = dop, maxOuterIterations = 3L)
    rf <- fit1(.adjModTh, d, rxControl = dop, maxOuterIterations = 3L)
    expect_length(.note(ra), 1L)
    expect_match(.note(ra), "needs fast = TRUE", fixed = TRUE)
    expect_false(ra$f$control$fast)
    expect_equal(nSeeded(ra$f), 0)
    expect_identical(ra$f$objf, rf$f$objf)
    expect_identical(ra$f$parHistData, rf$f$parHistData)
  })

  test_that("a model the adjoint declines at build time is the adjointGrad = FALSE fit, fast defaulted or given", {
    skip_on_cran()
    # an eta in a dosing modifier (found building the model)
    # (declined only where rxode2's continuous adjoint does not cover events / ss)
    .cov <- .foceiAdjointCovers()
    if (!"events" %in% .cov) {
      sameAsFalse(mf, d, "an eta in a dosing modifier")
      sameAsFalse(mf, d, "an eta in a dosing modifier", fastUser = TRUE, fast = TRUE)
    }
    # a dosing modifier reading a structural theta, directly or through a defined variable
    sameAsFalse(mlag, d, "a dosing modifier (F, lag, rate or duration) reading a structural theta")
    # steady-state doses (found from the data, before anything is built)
    dss <- d
    dss$SS <- ifelse(dss$EVID == 101 | (dss$EVID == 1 & dss$TIME == 0), 1L, 0L)
    dss$II <- ifelse(dss$SS == 1, 24, 0)
    if (!"ss" %in% .cov) {
      sameAsFalse(.adjModTh, dss, "steady-state doses")
    }
    # EVID = 2 records
    d2 <- d
    ex <- d2[d2$EVID == 0 & d2$TIME > 2 & d2$TIME < 5, ]
    ex$EVID <- 2L
    ex$DV <- NA_real_
    ex$TIME <- ex$TIME + 0.01
    d2 <- rbind(d2, ex)
    d2 <- d2[order(d2$ID, d2$TIME), ]
    sameAsFalse(.adjModTh, d2, "missing-DV or MDV = 1 records")
    # MDV = 1 observation rows
    d3 <- d
    d3$MDV <- as.integer(d3$EVID != 0)
    d3$MDV[d3$EVID == 0 & d3$TIME > 2 & d3$TIME < 5] <- 1L
    sameAsFalse(.adjModTh, d3, "missing-DV or MDV = 1 records")
  })

  test_that("the order-2 route declines the same shapes whatever rxode2 covers, as the adjointGrad = FALSE fit", {
    skip_on_cran()
    # an eta in a dosing modifier (found building the model)
    # (rxode2's events / ss capability is never taken: order 2 has forward second-order states)
    sameAsFalse(mf, d, "an eta in a dosing modifier", adjointOrder = 2L)
    # a dosing modifier reading a structural theta, directly or through a defined variable
    sameAsFalse(mlag, d, "a dosing modifier (F, lag, rate or duration) reading a structural theta", adjointOrder = 2L)
    # steady-state doses (found from the data, before anything is built)
    dss <- d
    dss$SS <- ifelse(dss$EVID == 101 | (dss$EVID == 1 & dss$TIME == 0), 1L, 0L)
    dss$II <- ifelse(dss$SS == 1, 24, 0)
    sameAsFalse(.adjModTh, dss, "steady-state doses", adjointOrder = 2L)
    # EVID = 2 records
    d2 <- d
    ex <- d2[d2$EVID == 0 & d2$TIME > 2 & d2$TIME < 5, ]
    ex$EVID <- 2L
    ex$DV <- NA_real_
    ex$TIME <- ex$TIME + 0.01
    d2 <- rbind(d2, ex)
    d2 <- d2[order(d2$ID, d2$TIME), ]
    sameAsFalse(.adjModTh, d2, "missing-DV or MDV = 1 records", adjointOrder = 2L)
    # MDV = 1 observation rows
    d3 <- d
    d3$MDV <- as.integer(d3$EVID != 0)
    d3$MDV[d3$EVID == 0 & d3$TIME > 2 & d3$TIME < 5] <- 1L
    sameAsFalse(.adjModTh, d3, "missing-DV or MDV = 1 records", adjointOrder = 2L)
  })

  test_that("a declined fit says why for AGQ before it says fast", {
    skip_on_cran()
    r <- .withMsgs(suppressWarnings(nlmixr2(
      .adjModTh,
      d,
      "agq",
      agqControl(print = 0L, covMethod = "", maxOuterIterations = 0L, adjointGrad = TRUE, nAGQ = 3L, rxControl = dop)
    )))
    expect_length(.note(r), 1L)
    expect_match(.note(r), "AGQ or Laplace", fixed = TRUE)
  })

  test_that("a multi-endpoint model fits as the forward fit: objective and etas, not all zero", {
    skip_on_cran()
    dd <- do.call(
      rbind,
      lapply(split(d, d$ID), function(x) {
        o <- x[x$EVID == 0, ]
        o$DVID <- "cp"
        o2 <- o
        o2$DVID <- "pd"
        o2$DV <- 2 + 5 * o$DV / (1 + o$DV) + 0.1 * sin(o$TIME)
        x$DVID <- "cp"
        rbind(x[x$EVID != 0, ], o, o2)
      })
    )
    dd <- dd[order(dd$ID, dd$TIME), ]
    dd$DVID <- factor(dd$DVID, levels = c("cp", "pd"))
    m2 <- function() {
      ini({
        tcl <- 1
        tv <- 3.4
        tka <- 0.5
        eta.cl ~ 0.1
        eta.ka ~ 0.2
        add.sd <- 0.7
        add.pd <- 0.5
      })
      model({
        cl <- exp(tcl + eta.cl)
        ka <- exp(tka + eta.ka)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        eff <- 2 + 5 * cp / (1 + cp)
        cp ~ add(add.sd) | cp
        eff ~ add(add.pd) | pd
      })
    }
    fa <- fit1(m2, dd, adjointGrad = TRUE, rxControl = tight)$f
    ff <- fit1(m2, dd, fast = TRUE, rxControl = tight)$f
    expect_gt(nSeeded(fa), 0)
    expect_false(all(as.matrix(fa$eta[, -1]) == 0))
    expect_equal(fa$objf, ff$objf, tolerance = 1e-8)
    expect_equal(as.matrix(fa$eta[, -1]), as.matrix(ff$eta[, -1]), tolerance = 1e-6)
    ga <- .foceiGradDirect(fa)
    gf <- .foceiGradDirect(ff)
    expect_lt(rel(ga[names(gf)], gf), 1e-6)
    # FOCE declines the adjoint (one message) and is the pooled forward fit: also several endpoints
    foce <- function(...) {
      suppressWarnings(nlmixr2(
        m2,
        dd,
        "foce",
        foceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, rxControl = tight, ...)
      ))
    }
    expect_equal(foce(adjointGrad = TRUE)$objf, foce(fast = TRUE)$objf, tolerance = 1e-8)
    expect_equal(foce(fast = TRUE)$objf, foce()$objf, tolerance = 1e-6)
  })

  test_that("a missing DV (an EVID 0 row with DV = NA) declines once: rxode2 refuses those subjects, the fit is the adjointGrad = FALSE one", {
    skip_on_cran()
    iv <- d
    iv$EVID[iv$EVID == 101] <- 1L
    iv$CMT <- "center"
    ivm <- function() {
      ini({
        tcl <- 2.7
        tv <- 30
        eta.cl ~ 0.08
        eta.v ~ 0.05
        add.sd <- 0.7
      })
      model({
        cl <- tcl * exp(eta.cl)
        v <- tv * exp(eta.v)
        d / dt(center) <- -cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    na <- iv
    na$DV[na$EVID == 0 & na$TIME == 7.03] <- NA
    sameAsFalse(ivm, na, "missing-DV or MDV = 1 records")
  })

  test_that("rxode2 refusing every subject at run time reruns the fit as adjointGrad = FALSE, once, naming the site", {
    skip_on_cran()
    # a model event time (mtime()) is refused by the engine for every subject
    mt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wtcl <- 0.5
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
        v <- exp(tv + eta.v)
        mtime(tchg) <- 100
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    ra <- fit1(mt, d, adjointGrad = TRUE, rxControl = dop, maxOuterIterations = 3L)
    rf <- fit1(mt, d, rxControl = dop, maxOuterIterations = 3L)
    expect_length(.note(ra), 1L)
    expect_match(.note(ra), "rxode2 declined every subject at run time (site #33)", fixed = TRUE)
    expect_equal(nSeeded(ra$f), 0)
    expect_identical(ra$f$objf, rf$f$objf)
    expect_identical(ra$f$parHistData, rf$f$parHistData)
    expect_false(ra$f$control$adjointGrad)
    expect_false(ra$f$control$fast)
  })
})
