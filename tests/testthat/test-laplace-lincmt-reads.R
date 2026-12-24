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

  test_that("a lag time that depends on an eta", {
    .withLag <- function(f) {
      rxode2::model(rxode2::rxode2(f), alag(central) <- exp(-3 + eta.v), append = TRUE)
    }
    .l <- .fit(.withLag(.lin), .data(), FALSE)
    expect_match(.l$env$declines$innerHessian, "lag time")
    expect_equal(.l$objf, .fit(.withLag(.ode), .data(), FALSE)$objf, tolerance = 1e-5)
  })

  test_that("a classic bolus EVID is no infusion", {
    .d <- data.frame(ID = 1, TIME = 0:1, EVID = c(101, 0), AMT = c(1, 0))
    expect_false(.foceiLinCmtHasInfusion(.d))
    .d$EVID[1] <- 10101
    expect_true(.foceiLinCmtHasInfusion(.d))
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
