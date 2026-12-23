# The inner Hessian of a default Laplace fit of a linCmt() model from rxode2lincmt's costate sweep, with and without
# estimated f(), alag(), rate() and dur(): against the same model written as ODEs, whose second-order model is exact.
nmTest({
  .sweepOk <- function() isTRUE(.foceiLinCmtAdjOk()) && isTRUE(unname(.rxode2Optional()["linCmtAdjSetThread"]))

  # one compartment (oral: with a depot), etas on cl and v and on each dose parameter
  .model <- function(lin, oral, dose, eta = TRUE) {
    .th <- c(alag = -0.9, f = -0.35, rate = 3.7, dur = 0.5)[dose]
    .c <- if (oral) "depot" else "central"
    .ini <- c(
      "tcl <- 0",
      "tv <- 2.3",
      if (oral) "tka <- 0.2",
      "add.sd <- 0.1",
      "prop.sd <- 0.1",
      "eta.cl ~ 0.09",
      "eta.v ~ 0.09",
      sprintf("t%s <- %s", dose, .th),
      if (eta) sprintf("eta.%s ~ 0.04", dose)
    )
    .mod <- c(
      "cl <- exp(tcl + eta.cl)",
      "v <- exp(tv + eta.v)",
      if (oral) "ka <- exp(tka)",
      if (lin) {
        "cp <- linCmt()"
      } else {
        c(
          if (oral) "d/dt(depot) <- -ka * depot",
          paste0("d/dt(central) <- ", if (oral) "ka * depot" else "0", " - cl / v * central"),
          "cp <- central / v"
        )
      },
      sprintf("%s(%s) <- exp(t%s%s)", dose, .c, dose, if (eta) paste0(" + eta.", dose) else ""),
      "cp ~ add(add.sd) + prop(prop.sd)"
    )
    eval(str2lang(paste(c("function() {\nini({", .ini, "})\nmodel({", .mod, "})\n}"), collapse = "\n")))
  }
  # data of the ODE model with etas and an error that are fixed numbers; no observation next to a start or a stop of a
  # dose, where the likelihood has a kink in alag(), rate() and dur()
  .data <- function(oral, dose = character(0), rate = 0) {
    .c <- if (oral) "depot" else "central"
    .obs <- c(0.15, 1.1, 4.6, 6, 8, 12, 13.6, 17, 19, 24)
    .d <- do.call(
      rbind,
      lapply(1:5, function(i) {
        .d <- rbind(
          data.frame(ID = i, TIME = c(0, 12.5), DV = NA, AMT = c(100, 80), RATE = rate, EVID = 1, CMT = .c),
          data.frame(ID = i, TIME = .obs, DV = 0, AMT = 0, RATE = 0, EVID = 0, CMT = "central")
        )
        .d[order(.d$TIME, -.d$EVID), ]
      })
    )
    .p <- data.frame(id = 1:5, cl = exp(0.3 * sin(1:5)), v = 10 * exp(0.3 * cos(1:5)), ka = 1.2)
    .p$x <- exp(0.15 * sin(3 * 1:5))
    .th <- c(alag = 0.4, f = 0.7, rate = 40, dur = 1.6)[dose]
    .m <- rxode2::rxode2(paste(
      c(
        if (oral) "d/dt(depot) = -ka * depot",
        paste0("d/dt(central) = ", if (oral) "ka * depot" else "0", " - cl / v * central"),
        "cp = central / v",
        sprintf("%s(%s) = %s * x", dose, .c, .th)
      ),
      collapse = "\n"
    ))
    .s <- rxode2::rxSolve(.m, .p, .d, addDosing = FALSE, returnType = "data.frame")
    .d$DV[.d$EVID == 0] <- .s$cp * (1 + 0.1 * sin(7 * seq_along(.s$cp))) + 0.02
    .d
  }
  .fit <- function(model, data, cores = 1L, ...) {
    suppressMessages(nlmixr2(
      model,
      data,
      "laplace",
      laplaceControl(
        print = 0L,
        maxOuterIterations = 0L,
        covMethod = "",
        calcTables = FALSE,
        epsilon = 1e-8,
        rxControl = rxode2::rxControl(rtol = 1e-11, atol = 1e-11, cores = cores),
        ...
      )
    ))
  }

  test_that("linCmt() with estimated dose parameters has the inner Hessian of the ODE model", {
    skip_on_cran()
    skip_if_not(.sweepOk() && .rxFoceiLinCmtDoseLanes(), "rxode2 or rxode2lincmt without the sweep of one solve")
    .case <- list(
      list(TRUE, character(0), 0),
      list(TRUE, "alag", 0),
      list(TRUE, "f", 0),
      list(FALSE, "f", 30),
      list(FALSE, "rate", -1),
      list(FALSE, "dur", -2),
      list(FALSE, c("dur", "alag"), -2)
    )
    for (.x in .case) {
      .d <- .data(.x[[1]], .x[[2]], .x[[3]])
      .lab <- paste(c(if (.x[[1]]) "oral" else "iv", .x[[2]]), collapse = " ")
      expect_warning(.a <- .fit(.model(TRUE, .x[[1]], .x[[2]]), .d), NA)
      .b <- .fit(.model(FALSE, .x[[1]], .x[[2]]), .d)
      # every subject from the sweep, none from differences
      expect_gte(.a$env$nEtaHessLinCmt, 5L)
      expect_equal(.a$objDf$OBJF, .b$objDf$OBJF, tolerance = 1e-7, label = .lab)
      expect_equal(.a$env$phiH, .b$env$phiH, tolerance = 1e-5, label = .lab)
    }
  })

  test_that("a dose parameter without an eta, `fast = TRUE` and threads", {
    skip_on_cran()
    skip_if_not(.sweepOk() && .rxFoceiLinCmtDoseLanes(), "rxode2 or rxode2lincmt without the sweep of one solve")
    .d <- .data(TRUE, "alag")
    .a <- .fit(.model(TRUE, TRUE, "alag", eta = FALSE), .d)
    expect_equal(.a$objDf$OBJF, .fit(.model(FALSE, TRUE, "alag", eta = FALSE), .d)$objDf$OBJF, tolerance = 1e-7)
    .d <- .data(FALSE, "dur", -2)
    .m <- .model(TRUE, FALSE, "dur")
    .a <- .fit(.m, .d)
    expect_identical(.fit(.m, .d, cores = 2L)$objDf$OBJF, .a$objDf$OBJF)
    # (the analytic gradient has no dur(), so `fast` is turned off and the fit is the default one)
    expect_identical(.fit(.m, .d, fast = TRUE)$objDf$OBJF, .a$objDf$OBJF)
  })

  test_that("what the sweep does not serve keeps the finite difference and says so", {
    skip_on_cran()
    skip_if_not(.sweepOk(), "rxode2 or rxode2lincmt without the sweep of one solve")
    .ui <- function(...) rxode2::rxUiDecompress(rxode2::rxode2(.model(...)))
    .d <- .data(FALSE, "dur", -2)
    expect_null(.foceiLinCmtInnerHessWhy(.ui(TRUE, FALSE, "dur"), .d))
    .d$SS <- ifelse(.d$EVID == 1 & .d$TIME == 0, 1, 0)
    .d$II <- 12 * .d$SS
    expect_match(.foceiLinCmtInnerHessWhy(.ui(TRUE, FALSE, "dur"), .d), "steady-state doses")
    expect_match(.foceiLinCmtInnerHessWhy(.ui(FALSE, FALSE, "dur"), .d), "linCmt()", fixed = TRUE)
  })
})
