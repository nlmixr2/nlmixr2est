nmTest({
  # adjointGrad = TRUE with an eta in f() and a CONSTANT lag or duration: the tangent copy of the dose must land
  # with that lag and run over that window (#1829); rxode2 writes them only for a symbolic modifier.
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
  .theo <- function(rate = NULL) {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .dd <- .d[.d$EVID == 1, ]
    .dd$TIME <- 12
    .d <- rbind(.d, .dd)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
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

  test_that("an eta in f() with a constant lag: the adjoint gradient is the forward one and the central difference", {
    .skipDisc()
    .r <- .same(.mk("f(depot) <- fe; alag(depot) <- 0.5"), .theo())
    # the forward gradient is the reference: check it, so the comparison above is to the right answer
    .h <- 1e-4
    .th <- .r$f0$theta
    .obj <- function(.v) {
      suppressMessages(suppressWarnings(nlmixr2ObjGrad(.r$f0, theta = c(tf = .v))$objective))
    }
    .cd <- (.obj(.th[["tf"]] + .h) - .obj(.th[["tf"]] - .h)) / (2 * .h)
    expect_equal(.r$g1[["tf"]], .cd, tolerance = 1e-5)
    # a lag read through a variable is the same constant
    .same(.mk("lg <- 0.5; f(depot) <- fe; alag(depot) <- lg"), .theo())
  })

  test_that("an eta in f() of a modeled-duration infusion with a constant duration or lag", {
    .skipDisc()
    skip_if_not(
      .foceiAdjointDoseCaps()[["etaFRateDur"]],
      "this rxode2 does not serve an eta in f() of such an infusion"
    )
    .same(.mk("f(depot) <- fe; dur(depot) <- 2"), .theo(-2))
    .same(.mk("f(depot) <- fe; dur(depot) <- 2; alag(depot) <- 0.5"), .theo(-2))
    .same(.mk("f(depot) <- fe; dur(depot) <- exp(tka); alag(depot) <- 0.5"), .theo(-2))
  })

  test_that("an eta in f() of a fixed-rate infusion with a constant lag is declined and named", {
    # the dosed copies of the tangent states, which an rxode2 with `tanJump` needs for steady state only
    withr::local_options(nlmixr2est.adjointDoseCaps = c(tanJump = FALSE))
    .skipDisc()
    skip_if_not(.foceiAdjointDoseCaps()[["etaFixedRateF"]], "this rxode2 declines it before the lag is read")
    .r <- .fit(.mk("f(depot) <- fe; alag(depot) <- 0.5"), .theo(150), TRUE)
    expect_true(any(grepl(
      "an eta in the bioavailability of a lagged infusion without a modeled duration is not covered",
      .r$msg,
      fixed = TRUE
    )))
    expect_false(isTRUE(.r$fit$control$adjointGrad))
  })
})
