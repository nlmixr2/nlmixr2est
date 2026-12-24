nmTest({
  .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID <= 3, ]

  .mk <- function(dose, eta = TRUE) {
    .txt <- paste0(
      "function() {\n ini({\n tka <- 0.45; tcl <- 1; tv <- 3.45\n",
      if (eta) " eta.cl ~ 0.3; eta.v ~ 0.1\n",
      " sd1 <- 0.7\n })\n model({\n ka <- exp(tka)\n cl <- exp(tcl",
      if (eta) " + eta.cl",
      ")\n v <- exp(tv",
      if (eta) " + eta.v",
      ")\n d/dt(depot) <- -ka * depot\n",
      " d/dt(center) <- ka * depot - cl / v * center\n ",
      dose,
      "\n cp <- center / v\n cp ~ add(sd1)\n })\n}"
    )
    eval(parse(text = .txt))
  }

  # the model solved by rxode2 at the fit's estimates
  .ref <- function(model, fit) {
    .p <- data.frame(id = unique(.d$ID))
    for (.n in names(fit$theta)) {
      .p[[.n]] <- fit$theta[[.n]]
    }
    if (!is.null(fit$eta$eta.cl)) {
      .p$eta.cl <- fit$eta$eta.cl
      .p$eta.v <- fit$eta$eta.v
    }
    .s <- rxode2::rxSolve(
      rxode2::rxode2(model)$simulationModel,
      .p[, -1, drop = FALSE],
      .d,
      returnType = "data.frame",
      addDosing = FALSE,
      omega = NULL,
      sigma = NULL,
      atol = 1e-10,
      rtol = 1e-10
    )
    .s$cp[.s$time %in% .d$TIME[.d$EVID == 0]]
  }

  .fit <- function(model, est, control) {
    suppressWarnings(suppressMessages(nlmixr2(model, .d, est, control)))
  }

  .ctl <- function(...) {
    foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L, etaPolish = "none", ...)
  }

  .check <- function(dose, est = "focei", control = .ctl(), eta = TRUE) {
    .m <- .mk(dose, eta)
    .f <- .fit(.m, est, control)
    expect_equal(sum(.f$IPRED), sum(.ref(.m, .f)), tolerance = 1e-5)
    invisible(.f)
  }

  .resolves <- !is.null(nlmixr2est:::.nmRxFun(".rxPushedDoseResolve"))

  test_that("without an rxode2 that solves again after pushed doses the fit is refused", {
    skip_if(.resolves)
    .m <- .mk("if (t > 5 & t < 8) bolus(20, depot)")
    expect_error(.fit(.m, "focei", .ctl()), "rxPushedDoseResolve")
    expect_error(.fit(.m, "saem", saemControl(print = 0L, nBurn = 5, nEm = 5)), "rxPushedDoseResolve")
    expect_error(
      .fit(.mk("if (t > 5 & t < 8) bolus(20, depot)", FALSE), "nlm", nlmControl(print = 0L)),
      "rxPushedDoseResolve"
    )
  })

  test_that("a fit gives the doses the model itself gives", {
    skip_if_not(.resolves)
    .l <- "if (t > 5 & t < 8) bolus(20, depot)"
    .f <- .check(.l)
    expect_false(isTRUE(all.equal(.f$objective, .fit(.mk(""), "focei", .ctl())$objective, tolerance = 1e-3)))
    .check("if (t > 5 & t < 8) evid_(t, 1, 20, 1)")
    .check("if (t > 5 & t < 6) reset()")
    .check("a2 <- 20\n if (t > 5 & center > 20) bolus(a2, depot)")
    .check(.l, "nlm", nlmControl(print = 0L, covMethod = ""), eta = FALSE)
    .check(.l, "saem", saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = ""))
  })

  test_that("a dose whose amount or time depends on a parameter is differenced", {
    skip_if_not(.resolves)
    for (.l in c(
      "if (t > 5 & t < 8) bolus(v / 2, depot)",
      "if (t > 5 & t < 8) bolus(center / 4, depot)",
      "if (t > 5 & t < 8) evid_(t + v / 40, 1, 20, 1)",
      "alag(depot) <- exp(eta.v - 1)\n if (t > 5 & t < 8) bolus(20, depot)"
    )) {
      .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mk(.l)))
      .m <- suppressMessages(.ui$foceiModel)
      expect_equal(.m$eventEta[2], 1L)
      .check(.l)
      # repeated evaluations of one subject, the fast route included
      .check(.l, control = .ctl(fast = TRUE))
    }
  })
})
