# An estimated rate(), dur(), f() or alag() of a linCmt() compartment: where linCmt() has no sensitivity for the
# doses in the data, the model is solved as ODEs and the fit equals that of the same model written as ODEs
nmTest({
  .dose <- c(
    rate = "rate(central) <- exp(tp + eta.p)",
    dur = "dur(central) <- exp(tp + eta.p)",
    f = "f(central) <- exp(tp + eta.p)",
    alag = "alag(central) <- exp(tp + eta.p)"
  )
  .tp <- c(rate = 2.7, dur = 0.8, f = -0.3, alag = -0.6)
  .mod <- function(lin, par, cov = FALSE, eta = TRUE, cl = FALSE) {
    .txt <- paste0(
      "function() {\n ini({ tcl <- -0.5; tv <- 1.4; tp <- ",
      .tp[[par]],
      "; eta.cl ~ 0.06; eta.p ~ 0.09; add.sd <- 0.4 })\n model({ cl <- exp(tcl + eta.cl",
      if (cov) " + 0.75 * log(WT / 70)",
      "); v <- exp(tv)\n ",
      .dose[[par]],
      "\n ",
      if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
      "\n cp ~ add(add.sd) })\n}"
    )
    if (!eta) {
      # cl: keep the eta of the clearance
      .n <- if (cl) "eta\\.p" else "eta\\.(cl|p)"
      .txt <- gsub(paste0(" \\+ ", .n), "", gsub(paste0(.n, " ~ [0-9.]+;"), "", .txt))
    }
    eval(parse(text = .txt))
  }
  # observations of the model itself, with fixed etas
  .data <- function(par, rate, ss, cov = FALSE) {
    .n <- 6L
    .tm <- c(0.4, 1.1, 2.3, 4.4, 6.6, 9.4)
    .d <- do.call(
      rbind,
      lapply(seq_len(.n), function(i) {
        .r <- data.frame(ID = i, TIME = c(0, .tm), AMT = 0, RATE = 0, II = 0, SS = 0, EVID = 0, CMT = 1)
        .r[1, c("AMT", "RATE", "II", "SS", "EVID")] <- c(60, rate, 12 * ss, ss, 1)
        .r$WT <- 50 + 6 * i + if (cov) 2 * .r$TIME else 0
        .r
      })
    )
    .par <- data.frame(
      id = seq_len(.n),
      tcl = -0.5,
      tv = 1.4,
      tp = .tp[[par]] + 0.1,
      eta.cl = c(-0.2, 0.1, 0.25, -0.1, 0, 0.15),
      eta.p = c(0.3, -0.25, 0.1, -0.1, 0.2, -0.3)
    )
    .s <- rxode2::rxSolve(
      suppressMessages(rxode2::rxode2(.mod(FALSE, par, cov)))$simulationModel,
      cbind(.par, add.sd = 0, rxerr.cp = 0),
      .d,
      returnType = "data.frame",
      addDosing = FALSE
    )
    .d$DV <- NA_real_
    .d$DV[.d$EVID == 0] <- .s$cp + rep(c(0.3, -0.2, 0.1, -0.3, 0.2, -0.1), .n)
    .d
  }
  .fit <- function(mod, data, est = "focei", ...) {
    .ctl <- switch(
      est,
      nlm = nlmControl,
      bfgs = optimControl,
      saem = function(...) saemControl(nBurn = 30L, nEm = 20L, ...),
      impmap = function(...) impmapControl(nIter = 10L, ...),
      foceiControl
    )
    .w <- character(0)
    .f <- withCallingHandlers(
      suppressMessages(nlmixr2(
        mod,
        data,
        est,
        .ctl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, ssAtol = 1e-10, ssRtol = 1e-10),
          ...
        )
      )),
      warning = function(w) {
        .w <<- c(.w, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(
      fit = .f,
      asOde = any(grepl("solved as ODEs: no exact linCmt() sensitivity", c(.w, unlist(.f$runInfo)), fixed = TRUE))
    )
  }

  .cases <- data.frame(
    par = c("rate", "rate", "dur", "dur", "f", "f", "alag"),
    rate = c(-1, -1, -2, -2, 20, 20, 20),
    ss = c(0, 1, 0, 1, 0, 1, 1)
  )
  for (.i in seq_len(nrow(.cases))) {
    .c <- .cases[.i, ]
    test_that(paste0("the fit equals the ODE model's: ", .c$par, "(), ss = ", .c$ss), {
      .d <- .data(.c$par, .c$rate, .c$ss)
      .l <- .fit(.mod(TRUE, .c$par), .d, maxOuterIterations = 0L)
      .o <- .fit(.mod(FALSE, .c$par), .d, maxOuterIterations = 0L)
      expect_true(.l$asOde)
      expect_gt(sd(.o$fit$eta$eta.p), 0.05)
      expect_equal(.l$fit$eta$eta.p, .o$fit$eta$eta.p, tolerance = 1e-3)
      expect_equal(.l$fit$objf, .o$fit$objf, tolerance = 1e-5)
    })
  }

  test_that("a time-varying covariate with a steady-state dose: SS column and classic event ids", {
    .same <- function(par, data) {
      .objf <- function(lin) .fit(.mod(lin, par, TRUE), data, maxOuterIterations = 0L)$fit$objf
      expect_equal(.objf(TRUE), .objf(FALSE), tolerance = 1e-5)
    }
    for (.p in c("f", "alag")) {
      .d <- .data(.p, 0, 1, cov = TRUE)
      .same(.p, .d)
      .d$EVID[.d$EVID == 1] <- 110
      .same(.p, .d[, !(names(.d) %in% c("SS", "RATE", "CMT"))])
    }
  })

  test_that("doses with an exact linCmt() sensitivity keep linCmt()", {
    for (.p in c("f", "alag")) {
      .d <- .data(.p, 0, as.numeric(.p == "alag"))
      .l <- .fit(.mod(TRUE, .p), .d, maxOuterIterations = 0L)
      expect_false(.l$asOde)
      expect_equal(.l$fit$objf, .fit(.mod(FALSE, .p), .d, maxOuterIterations = 0L)$fit$objf, tolerance = 1e-5)
    }
    # a theta alone: the outer gradient is differenced with fast = FALSE
    .d <- .data("rate", -1, 0)
    .l <- .fit(.mod(TRUE, "rate", eta = FALSE, cl = TRUE), .d)
    expect_false(.l$asOde)
    expect_equal(.l$fit$objf, .fit(.mod(FALSE, "rate", eta = FALSE, cl = TRUE), .d)$fit$objf, tolerance = 1e-3)
  })

  test_that("a lag that changes between bolus doses equals the ODE model", {
    .d <- .data("alag", 0, 0)
    .d <- rbind(.d, transform(.d[.d$EVID == 1, ], TIME = 5))
    .d <- .d[order(.d$ID, .d$TIME), ]
    .d$WT <- ifelse(.d$TIME < 5, 60, 110)
    .lag <- function(lin) {
      .m <- deparse(.mod(lin, "alag"))
      eval(parse(text = gsub("exp(tp + eta.p)", "exp(tp + eta.p) * (WT / 70)", .m, fixed = TRUE)))
    }
    .l <- .fit(.lag(TRUE), .d, maxOuterIterations = 0L)
    expect_true(.l$asOde)
    expect_equal(.l$fit$objf, .fit(.lag(FALSE), .d, maxOuterIterations = 0L)$fit$objf, tolerance = 1e-5)
  })

  test_that("an eta with a fixed variance on rate() equals the ODE model", {
    .d <- .data("rate", -1, 0)
    .fixed <- function(lin) {
      .m <- deparse(.mod(lin, "rate"))
      .m <- gsub("eta.p ~ 0.09", "eta.p ~ fix(0.09)", .m, fixed = TRUE)
      eval(parse(text = gsub("tp <- 2.7", "tp <- fix(2.7)", .m, fixed = TRUE)))
    }
    .l <- .fit(.fixed(TRUE), .d, maxOuterIterations = 0L)
    .o <- .fit(.fixed(FALSE), .d, maxOuterIterations = 0L)
    expect_true(.l$asOde)
    expect_gt(sd(.l$fit$eta$eta.p), 0.05)
    expect_equal(.l$fit$objf, .o$fit$objf, tolerance = 1e-5)
  })

  # a theta without an eta in a lag: its value never left the start
  for (.est in c("saem", "impmap", "nlm", "bfgs")) {
    test_that(paste0("a lag without an eta moves as in the ODE model: ", .est), {
      .pop <- .est %in% c("nlm", "bfgs")
      .d <- .data("alag", 0, 0)
      .l <- .fit(.mod(TRUE, "alag", eta = FALSE, cl = !.pop), .d, .est)
      .o <- .fit(.mod(FALSE, "alag", eta = FALSE, cl = !.pop), .d, .est)
      expect_true(.l$asOde)
      expect_gt(abs(.l$fit$theta[["tp"]] + 0.6), 0.001)
      expect_equal(.l$fit$theta, .o$fit$theta, tolerance = 1e-3)
    })
  }
})

test_that("the dosing modifiers that need the ODEs are read from the model and the data", {
  .ui <- function(...) {
    .m <- c(...)
    suppressMessages(rxode2::rxode2(eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.5; tp <- 0.1; eta.p ~ 0.1; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl); v <- 4; x <- tp + eta.p; y <- exp(x)\n ",
        paste(.m, collapse = "\n "),
        "\n cp <- linCmt(cl, v); cp ~ add(add.sd) })\n}"
      )
    ))))
  }
  .bol <- data.frame(id = 1, time = c(0, 1), amt = c(1, 0), evid = c(1, 0), wt = 70)
  .why <- function(model, est = "focei", data = .bol, ...) names(.linCmtDoseNoSens(.ui(model), est, data, list(...)))
  .f <- "f(central) <- y"
  .lag <- "alag(central) <- y"
  expect_equal(.why(c("rate(central) <- y", "f(central) <- 0.8")), "rate")
  expect_null(.why("z <- y"))
  expect_null(.why("rate(central) <- 3"))
  # kinds of records
  .classic <- function(evid) {
    .bol$evid[1] <- evid
    .bol
  }
  for (.d in list(.bol, .classic(101))) {
    expect_null(.why(.f, data = .d))
    expect_null(.why(.lag, data = .d))
  }
  for (.d in list(transform(.bol, ss = c(1, 0)), .classic(110))) {
    expect_equal(.why(.f, data = .d), "f")
    expect_null(.why(.lag, data = .d))
  }
  .inf <- transform(.bol, rate = c(2, 0))
  expect_equal(.why(.f, data = .inf), "f")
  expect_null(.why(.lag, data = .inf))
  .other <- c(
    list(transform(.inf, ss = c(1, 0)), transform(.bol, ss = c(2, 0)), NULL),
    lapply(3:7, .classic),
    lapply(c(10110, 120, 140, 40101, 50101), .classic)
  )
  for (.d in .other) {
    expect_equal(.why(.f, data = .d), "f")
    expect_equal(.why(.lag, data = .d), "lag")
  }
  # what changes between doses
  expect_equal(.why("alag(central) <- y * (time > 3)"), "lag")
  expect_equal(.why("alag(central) <- y * tad()"), "lag")
  expect_equal(.why("alag(central) <- y * wt", data = transform(.bol, wt = c(60, 70))), "lag")
  expect_null(.why("alag(central) <- y * wt"))
  # parameters a method has a sensitivity to
  .theta <- "alag(central) <- exp(tp)"
  expect_equal(.why(.theta, "saem"), "lag")
  expect_null(.why(.theta, "saem", nonMuThetaOpt = "nelderMead"))
  expect_equal(.why(.theta, "impmap"), "lag")
  expect_null(.why("rate(central) <- exp(tp)", "focei"))
  expect_equal(.why("rate(central) <- exp(tp)", "focei", fast = TRUE), "rate")
  expect_equal(.why(.f, fast = TRUE), "f")
  expect_null(.why(.lag, fast = TRUE))
  expect_equal(.why(.lag, "laplace", fast = TRUE), "lag")
  expect_null(.why(.lag, "laplace"))
  for (.e in c("nlm", "nlminb", "bfgs", "cg", "lbfgsb", "nls", "trust")) {
    expect_equal(.why(.theta, .e), "lag")
  }
  for (.e in c("bobyqa", "neldermead", "optim")) {
    expect_null(.why(.theta, .e))
  }
  expect_equal(.why(.theta, "optim", method = "BFGS"), "lag")
  expect_null(.why(.theta, "nlm", solveType = 1L))
})
