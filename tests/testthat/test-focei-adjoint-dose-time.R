nmTest({
  # adjointGrad = TRUE with a bioavailability of bolus doses reading time or a time-varying covariate: the adjoint
  # serves it and its gradient is the forward one (#1829).
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(!is.null(.nmRxFun(".rxAdjointDoseTangents")), "this rxode2 does not jump the tangents at a dose")
  }
  .mk <- function(dose) {
    eval(parse(
      text = paste0(
        "function() {\nini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; ",
        "add.sd <- 0.7; prop.sd <- 0.1; tf <- 0.4; eta.f ~ 0.05 })\n",
        "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); fe <- exp(tf + eta.f)\n",
        dose,
        "\nd/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v\n",
        "cp ~ add(add.sd) + prop(prop.sd) })\n}"
      )
    ))
  }
  # theophylline with a second dose at 12 h; `rate` sets the dose records' RATE
  .theo <- function(rate = NULL, addl = FALSE, ss = FALSE) {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    if (addl || ss) {
      .d$II <- ifelse(.d$EVID == 1, if (ss) 24 else 12, 0)
      .d[[if (ss) "SS" else "ADDL"]] <- as.integer(.d$EVID == 1)
    } else {
      .dd <- .d[.d$EVID == 1, ]
      .dd$TIME <- 12
      .d <- rbind(.d, .dd)
      .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    }
    # a covariate that changes with time
    .d$WTV <- .d$WT * (1 + 0.01 * .d$TIME)
    if (!is.null(rate)) {
      .d$RATE <- ifelse(.d$EVID == 1, rate, 0)
    }
    .d
  }
  .ctl <- function(adj) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = "none",
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
    )
  }
  .fit <- function(mod, dat, adj) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  # the adjoint serves the fit and its gradient is the forward one
  .same <- function(mod, dat) {
    .f0 <- .fit(mod, dat, FALSE)$fit
    .f1 <- .fit(mod, dat, TRUE)$fit
    expect_gt(.f1$env$nAdjSeeded, 0L)
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.f1)
    expect_false(is.null(.g1))
    expect_lt(max(abs(.g1 - .g0) / pmax(1, abs(.g0))), 1e-7)
    invisible(list(f0 = .f0, g0 = .g0, g1 = .g1))
  }

  test_that("a bioavailability of bolus doses reading time takes the adjoint route", {
    .skipDisc()
    .same(.mk("f(depot) <- exp(tf) * (1 + 0.02 * t)"), .theo())
    .same(.mk("f(depot) <- fe * (1 + 0.02 * t)"), .theo())
    .same(.mk("f(depot) <- fe * (1 + 0.02 * t)"), .theo(addl = TRUE))
    skip_if_not(
      .foceiAdjointDoseCaps()[["etaDoseSs"]],
      "this rxode2 does not serve an eta in f() of a steady-state bolus"
    )
    .same(.mk("f(depot) <- fe * (1 + 0.02 * t)"), .theo(ss = TRUE))
  })

  test_that("a bioavailability of bolus doses reading a time-varying covariate takes the adjoint route", {
    .skipDisc()
    .same(.mk("f(depot) <- exp(tf) * (WTV / 70)^0.2"), .theo())
    .same(.mk("f(depot) <- fe * (WTV / 70)^0.2"), .theo())
  })
})
