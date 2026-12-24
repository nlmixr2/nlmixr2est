nmTest({
  # etas on f(), alag(), rate() and dur() of a linCmt() compartment: EBEs and objective of the same model as ODEs
  .doseModel <- function(lin, par) {
    .def <- c(
      f = "f(central) <- exp(-0.3 + eta.f)",
      lag = "alag(central) <- exp(-0.7 + eta.lag)",
      rate = "rate(central) <- exp(3.7 + eta.rate)",
      dur = "dur(central) <- exp(0.6 + eta.dur)"
    )[par]
    eval(str2lang(paste0(
      "function() {\n ini({\n  tcl <- -1\n  tv <- 1\n  eta.cl ~ 0.09\n",
      paste0("  eta.", par, " ~ 0.05\n", collapse = ""),
      "  add.sd <- 0.5\n })\n model({\n  cl <- exp(tcl + eta.cl)\n  v <- exp(tv)\n",
      paste0("  ", .def, "\n", collapse = ""),
      if (lin) "  cp <- linCmt()\n" else "  d/dt(central) <- -cl / v * central\n  cp <- central / v\n",
      "  cp ~ add(add.sd)\n })\n}"
    )))
  }
  # simulated from the ODE model with fixed individual effects; no observation is at the end of an infusion, where the
  # derivative in f() has a kink
  .doseData <- function(par, rate, ss) {
    .t <- c(0.4, 1.3, 1.9, 3, 4.6, 6.3, 7.9, 10)
    # an ss = 2 dose is added to what an ordinary dose left
    .dose <- if (ss == 2) {
      data.frame(TIME = c(0, 2), AMT = c(50, 100), RATE = rate, II = c(0, 6), SS = c(0, 2))
    } else {
      data.frame(TIME = 0, AMT = 100, RATE = rate, II = 6 * ss, SS = ss)
    }
    .m <- .doseModel(FALSE, par)
    .d <- do.call(
      rbind,
      lapply(1:4, function(i) {
        .di <- rbind(
          data.frame(ID = i, .dose, EVID = 1, DV = NA),
          data.frame(ID = i, TIME = .t, AMT = 0, RATE = 0, II = 0, SS = 0, EVID = 0, DV = 0)
        )
        .di$CMT <- "central"
        .di <- .di[order(.di$TIME), ]
        .eta <- stats::setNames(
          c(0.3, -0.2, 0.15, -0.25)[(i + seq_len(length(par) + 1L)) %% 4 + 1],
          paste0("eta.", c("cl", par))
        )
        .p <- c(tcl = -1, tv = 1, .eta)
        .s <- rxode2::rxSolve(
          rxode2::rxode2(.m)$simulationModel,
          c(.p, add.sd = 0, rxerr.cp = 0),
          .di,
          returnType = "data.frame",
          addDosing = FALSE,
          cores = 1L
        )
        .di$DV[.di$EVID == 0] <- .s$cp + 0.3 * sin(3 * i + .t)
        .di
      })
    )
    .d
  }
  .doseFit <- function(lin, par, data) {
    .nlmixr(
      .doseModel(lin, par),
      data,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        epsilon = 1e-10,
        rxControl = rxControl(cores = 1L, atol = 1e-10, rtol = 1e-10, ssAtol = 1e-10, ssRtol = 1e-10, maxSS = 20000L)
      )
    )
  }

  test_that("an eta on any dose parameter of linCmt() gives the EBEs and objective of the ODE model", {
    skip_if_not(.rxFoceiLinCmtDoseLanes())
    .cases <- list(
      "rate()" = list("rate", -1, 0),
      "dur() and alag()" = list(c("dur", "lag"), -2, 0),
      "f() of an infusion by rate" = list("f", 35, 0),
      "steady state, rate()" = list("rate", -1, 1),
      "steady state, alag() of an infusion" = list("lag", 35, 1),
      "steady state, f() of an infusion by rate" = list("f", 35, 1),
      "ss = 2, f() of a bolus" = list("f", 0, 2),
      "ss = 2, f() of an infusion by rate" = list("f", 35, 2)
    )
    for (.n in names(.cases)) {
      .c <- .cases[[.n]]
      .d <- .doseData(.c[[1]], .c[[2]], .c[[3]])
      .l <- .doseFit(TRUE, .c[[1]], .d)
      .o <- .doseFit(FALSE, .c[[1]], .d)
      expect_equal(.l$objf, .o$objf, tolerance = 1e-6, label = .n)
      expect_false(any(grepl("event sensitivities not loaded", .l$runInfo, fixed = TRUE)), label = .n)
      expect_lt(max(abs(as.matrix(.l$eta[, -1]) - as.matrix(.o$eta[, -1]))), 1e-5, label = .n)
      expect_gt(max(abs(.o$eta[[paste0("eta.", .c[[1]][1])]])), 0.01, label = .n)
    }
  })
})
