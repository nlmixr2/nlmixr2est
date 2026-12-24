# Where the installed second-order linCmt() reads cannot follow a fit's records, the fit keeps the finite-difference
# inner Hessian (R/foceiLinCmtReads.R).  Each case against the same model as ODEs.

nmTest({
  .ode <- function() {
    ini({
      tcl <- log(3)
      tv <- log(25)
      add.sd <- 0.3
      eta.cl ~ 0.1
      eta.v ~ 0.08
    })
    model({
      cl <- exp(tcl + eta.cl) * (WT / 70)^0.75
      v <- exp(tv + eta.v)
      d/dt(central) <- -cl / v * central
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .lin <- function() {
    ini({
      tcl <- log(3)
      tv <- log(25)
      add.sd <- 0.3
      eta.cl ~ 0.1
      eta.v ~ 0.08
    })
    model({
      cl <- exp(tcl + eta.cl) * (WT / 70)^0.75
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .data <- function(rate = 0, vary = FALSE, reset = FALSE) {
    do.call(
      rbind,
      lapply(1:4, function(i) {
        .dose <- data.frame(ID = i, TIME = c(0, 12, 24), AMT = 100, RATE = rate, EVID = 1L, CMT = 1L)
        if (reset) {
          .dose$EVID[3] <- 4L
        }
        .obs <- data.frame(
          ID = i,
          TIME = c(0.5, 2, 4, 8, 11, 13, 16, 23, 25, 28, 36),
          AMT = 0,
          RATE = 0,
          EVID = 0L,
          CMT = 1L
        )
        .d <- rbind(.dose, .obs)
        .d <- .d[order(.d$TIME, .d$EVID == 0L), ]
        .d$WT <- 50 + 5 * i + if (vary) .d$TIME / 4 else 0
        .d$DV <- round(3 * exp(-0.08 * (.d$TIME %% 12)) * (1 + 0.1 * sin(i + .d$TIME)), 3)
        .d
      })
    )
  }
  .fit <- function(model, data, fast) {
    .nlmixr(
      model,
      data,
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        sigdig = 8,
        fast = fast,
        rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11)
      )
    )
  }
  .expectOde <- function(data, model = .lin, ode = .ode, ok = NULL, fd = !isTRUE(ok)) {
    for (.fast in c(FALSE, TRUE)) {
      .l <- .fit(model, data, .fast)
      expect_equal(.l$objf, .fit(ode, data, .fast)$objf, tolerance = 1e-6)
      expect_equal(.l$env$nInnerSolves[["hessFd"]] > 0, fd)
      expect_equal(!is.null(.l$env$declines$innerHessian), fd)
    }
  }

  test_that("an infusion with a covariate that changes within a subject", {
    .expectOde(.data(rate = 25, vary = TRUE), ok = .foceiLinCmtInfusionCarryOk())
  })

  test_that("a reset record", {
    .expectOde(.data(reset = TRUE), ok = .foceiLinCmtEventsOk())
  })

  test_that("packages that do not serve a case: finite differences, with the reason", {
    local_mocked_bindings(.foceiLinCmtEventsOk = function() FALSE, .foceiLinCmtInfusionCarryOk = function() FALSE)
    for (.d in list(.data(reset = TRUE), .data(rate = 25, vary = TRUE))) {
      .l <- .fit(.lin, .d, FALSE)
      expect_true(.l$env$nInnerSolves[["hessFd"]] > 0)
      expect_equal(.l$env$nInnerSolves[["hess2"]], 0)
      expect_match(.l$env$declines$innerHessian, "they need nlmixr2/rxode2")
    }
    # neither an infusion alone nor a changing covariate alone asks for the repair
    for (.d in list(.data(rate = 25), .data(vary = TRUE))) {
      expect_null(.fit(.lin, .d, FALSE)$env$declines$innerHessian)
    }
  })

  test_that("a case that is not served runs without the analytic gradient", {
    local_mocked_bindings(.foceiLinCmtEventsOk = function() FALSE)
    .l <- .fit(.lin, .data(reset = TRUE), TRUE)
    expect_false(isTRUE(.l$control$fast))
    expect_equal(.l$objf, .fit(.ode, .data(reset = TRUE), FALSE)$objf, tolerance = 1e-6)
  })

  # a second-order solve that fails at one eta only: the second derivative of this zero is NaN at 0, where the
  # inner search starts
  test_that("an exact Hessian that failed is tried again at the mode", {
    rxode2::rxFun("atZero", "x", "double atZero(double x) { return 0.0; }")
    rxode2::rxFun("atZeroD", "x", "double atZeroD(double x) { return 0.0; }")
    rxode2::rxFun("atZeroDD", "x", "double atZeroDD(double x) { return x == 0.0 ? 0.0 / 0.0 : 0.0; }")
    suppressWarnings(rxode2::rxD("atZero", list(function(x) paste0("atZeroD(", x, ")"))))
    suppressWarnings(rxode2::rxD("atZeroD", list(function(x) paste0("atZeroDD(", x, ")"))))
    on.exit(
      for (.f in c("atZero", "atZeroD", "atZeroDD")) {
        rxode2::rxRmFun(.f)
      }
    )
    .pois <- function(extra) {
      .f <- function() {
        ini({
          tcl <- log(3)
          tv <- log(25)
          eta.cl ~ 0.1
          eta.v ~ 0.08
        })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          cp <- linCmt()
          lam <- cp + 0
          y ~ dpois(lam)
        })
      }
      body(.f)[[3]][[2]][[5]][[3]] <- extra
      .f
    }
    .d <- .data()
    .d$DV <- round(.d$DV)
    .fail <- .fit(.pois(quote(cp + atZero(eta.cl))), .d, FALSE)
    .ref <- .fit(.pois(quote(cp + 0)), .d, FALSE)
    expect_equal(.fail$objf, .ref$objf, tolerance = 1e-9)
    expect_true(.fail$env$nInnerSolves[["hessFd"]] > 0)
    expect_true(.fail$env$nInnerSolves[["hess2"]] >= .ref$env$nInnerSolves[["hess2"]])
  })

  test_that("a lag time that depends on an eta", {
    .withLag <- function(f) {
      rxode2::model(rxode2::rxode2(f), alag(central) <- exp(-3 + eta.v), append = TRUE)
    }
    .l <- .fit(.withLag(.lin), .data(), FALSE)
    expect_match(.l$env$declines$innerHessian, "lag time")
    expect_equal(.l$objf, .fit(.withLag(.ode), .data(), FALSE)$objf, tolerance = 1e-5)
  })

  test_that("classic EVIDs: which are infusions", {
    .d <- data.frame(ID = 1, TIME = 0:1, EVID = c(101, 0), AMT = c(1, 0))
    # bolus, replace and multiply
    for (.e in c(101, 40101, 50101)) {
      .d$EVID[1] <- .e
      expect_false(.foceiLinCmtHasInfusion(.d))
    }
    # rate, duration, modeled rate and a steady-state constant infusion
    for (.e in c(10101, 20101, 90101, 140)) {
      .d$EVID[1] <- .e
      expect_true(.foceiLinCmtHasInfusion(.d))
    }
  })

  test_that("classic EVIDs: replace, multiply and compartment-off records are events", {
    .d <- data.frame(ID = 1, TIME = 0:1, EVID = c(101, 0), AMT = c(1, 0))
    expect_false(.foceiLinCmtHasEvents(.d))
    for (.e in c(40101, 50101, 130, 230)) {
      .d$EVID[1] <- .e
      expect_true(.foceiLinCmtHasEvents(.d))
    }
  })

  test_that("a negative CMT turns a compartment off and counts as an event record", {
    .d <- .data()
    expect_false(.foceiLinCmtHasEvents(.d))
    .d$CMT[2] <- -1L
    expect_true(.foceiLinCmtHasEvents(.d))
    .d$CMT <- ifelse(.d$CMT < 0, "-central", "central")
    expect_true(.foceiLinCmtHasEvents(.d))
  })

  # an EVID of Inf is read as no infusion, not as NA
  test_that("an EVID that is not finite is no classic record in any check", {
    .d <- .data()
    .d$EVID[2] <- Inf
    expect_false(.foceiLinCmtHasInfusion(.d))
    expect_false(.foceiLinCmtHasEvents(.d))
    expect_identical(
      .foceiClassicEvid(c(Inf, NA, 130, 1)),
      list(cls = c(FALSE, FALSE, TRUE, FALSE), kind = c(0, 0, 0, 0), flag = c(0, 0, 30, 0))
    )
  })

  test_that("a depot turned off by a negative CMT", {
    .oral <- function(lines) {
      eval(parse(
        text = paste0(
          "function() {ini({tcl <- log(3); tv <- log(25); add.sd <- 0.3; eta.cl ~ 0.1; eta.v ~ 0.08});",
          "model({ka <- 0.8; cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v);",
          lines,
          "; cp ~ add(add.sd)})}"
        )
      ))
    }
    .d <- do.call(
      rbind,
      lapply(split(.data(), ~ID), function(.s) {
        .s$CMT <- ifelse(.s$EVID == 0L, 2L, 1L)
        .off <- .s[1L, ]
        .off$TIME <- 13
        .off$AMT <- 0
        .off$EVID <- 2L
        .off$CMT <- -1L
        .s <- rbind(.s, .off)
        .s[order(.s$TIME, .s$EVID == 0L), ]
      })
    )
    .lin <- .oral("cp <- linCmt()")
    .ode <- .oral("d/dt(depot) <- -ka * depot; d/dt(central) <- ka * depot - cl / v * central; cp <- central / v")
    # some rxode2 versions cannot turn a linCmt() compartment off at all
    skip_if(
      inherits(try(.fit(.lin, .d, FALSE), silent = TRUE), "try-error"),
      "this rxode2 cannot turn off a linCmt() compartment"
    )
    .expectOde(.d, .lin, .ode, ok = .foceiLinCmtEventsOk())
  })

  test_that("data that cannot be read count as holding events and infusions", {
    expect_true(.foceiLinCmtHasEvents(NULL))
    expect_true(.foceiLinCmtHasInfusion(NULL))
  })

  test_that("a conditional Hessian that the user asks for stops where the packages do not serve the case", {
    local_mocked_bindings(.foceiLinCmtEventsOk = function() FALSE)
    .d <- .data(reset = TRUE)
    expect_error(
      .nlmixr(.lin, .d, "flaplace", laplaceControl(print = 0L, covMethod = "", calcTables = FALSE)),
      "conditional Hessian cannot be used"
    )
    for (.h in list(list(innerHessian = "conditional"), list(detHessian = "conditional"))) {
      .ctl <- do.call(laplaceControl, c(list(fast = TRUE, print = 0L, covMethod = "", calcTables = FALSE), .h))
      expect_error(.nlmixr(.lin, .d, "laplace", .ctl), "conditional Hessian cannot be used")
    }
  })

  test_that("which lag times an eta enters", {
    .m <- function(line) {
      .f <- eval(parse(
        text = paste0(
          "function() {ini({tka <- 0; eta.a ~ 0.1; add.sd <- 0.1});model({",
          line,
          ";cp <- 1;cp ~ add(add.sd)})}"
        )
      ))
      list(iniDf = data.frame(name = "eta.a", neta1 = 1), lstExpr = as.list(body(.f)[[3]][[2]])[-1])
    }
    expect_true(.foceiLinCmtEtaLag(.m("l <- exp(eta.a); alag(depot) <- l")))
    expect_true(.foceiLinCmtEtaLag(.m("if (eta.a > 0) {alag(depot) <- 1}")))
    expect_false(.foceiLinCmtEtaLag(.m("l <- exp(tka); alag(depot) <- l; f(depot) <- exp(eta.a)")))
  })
})
