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

  .resolves <- !is.null(.nmRxFun(".rxPushedDoseResolve")) && !is.null(.nmRxFun(".rxModelDoseLines"))

  test_that("without an rxode2 that gives and forgets the model's doses the fit is refused", {
    skip_if(.resolves)
    .m <- .mk("if (t > 5 & t < 8) bolus(20, depot)")
    expect_error(.fit(.m, "focei", .ctl()), "it is missing '.rx")
    expect_error(.fit(.m, "saem", saemControl(print = 0L, nBurn = 5, nEm = 5)), "it is missing '.rx")
    expect_error(
      .fit(.mk("if (t > 5 & t < 8) bolus(20, depot)", FALSE), "nlm", nlmControl(print = 0L)),
      "it is missing '.rx"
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

  test_that("a fit refuses the records a model adds that are no dose", {
    skip_if_not(.resolves)
    .saem <- saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = "")
    for (.l in c(
      "if (t > 5 & t < 8) obs(t + 0.5)",
      "if (t > 5 & t < 8) evid_(t + 0.5, 0, 0, 1)",
      "if (t > 5 & t < 8) evid_(t + 0.5, 2, 0, 1)",
      "ev <- 0\n if (t > 5 & t < 8) evid_(t + 0.5, ev, 0, 1)"
    )) {
      expect_error(.fit(.mk(.l), "focei", .ctl()), "records the model adds")
      expect_error(.fit(.mk(.l), "saem", .saem), "records the model adds")
      expect_error(.fit(.mk(.l, FALSE), "nlm", nlmControl(print = 0L)), "records the model adds")
      # the output pass does not go through nlmixr2()
      expect_error(
        suppressWarnings(suppressMessages(
          nlmixr2CreateOutputFromUi(.mk(.l), .d, control = .ctl(), table = tableControl())
        )),
        "records the model adds"
      )
    }
  })

  test_that("outer steps agree with the same parameter-dependent doses written into the data", {
    skip_if_not(.resolves)
    # one unit dose into depot2, of bioavailability v / 2, at every record in the window
    .x <- .d[.d$TIME > 5 & .d$TIME < 8 & .d$EVID == 0, ]
    .x$EVID <- 1
    .x$AMT <- 1
    .x$CMT <- "depot2"
    .x$DV <- 0
    .d2 <- .d
    .d2$CMT <- ifelse(.d2$EVID == 101, "depot", "center")
    .d2 <- rbind(.d2, .x)
    .d2 <- .d2[order(.d2$ID, .d2$TIME, -.d2$EVID), ]
    .two <- function(eta) {
      .txt <- paste(deparse(.mk("f(depot2) <- v / 2", eta)), collapse = "\n")
      .txt <- sub(
        "d/dt(center) <- ka * depot",
        "d/dt(depot2) <- -ka * depot2\n d/dt(center) <- ka * depot + ka * depot2",
        .txt,
        fixed = TRUE
      )
      eval(parse(text = .txt))
    }
    .l <- "if (t > 5 & t < 8) bolus(v / 2, depot)"
    for (.fast in c(FALSE, TRUE)) {
      .c <- foceiControl(print = 0L, covMethod = "", fast = .fast)
      .a <- .fit(.mk(.l), "focei", .c)
      .b <- suppressWarnings(suppressMessages(nlmixr2(.two(TRUE), .d2, "focei", .c)))
      expect_equal(.a$objective, .b$objective, tolerance = 1e-3)
      expect_equal(.a$theta, .b$theta, tolerance = 1e-2)
    }
    .c <- nlmControl(print = 0L, covMethod = "")
    .a <- .fit(.mk(.l, FALSE), "nlm", .c)
    .b <- suppressWarnings(suppressMessages(nlmixr2(.two(FALSE), .d2, "nlm", .c)))
    expect_equal(.a$objective, .b$objective, tolerance = 1e-3)
    expect_equal(.a$theta, .b$theta, tolerance = 1e-2)
  })

  test_that("replace() and multiply() take a compartment name", {
    skip_if_not(.resolves)
    for (.l in c("if (t > 5 & t < 6) replace(30, center)", "if (t > 5 & t < 6) multiply(0.5, center)")) {
      .check(.l)
    }
  })

  test_that("laplace fast = TRUE does not use a second-order model without the dose's derivative", {
    skip_if_not(.resolves)
    # (evid_() in a window the pushed record does not reach: a chain of pushes changes their number with eta)
    for (.l in c("if (t > 5 & t < 8) bolus(v / 2, depot)", "if (t > 5 & t < 5.5) evid_(t + v / 40, 1, 20, 1)")) {
      .ctlL <- function(fast) {
        laplaceControl(print = 0L, covMethod = "", maxOuterIterations = 0L, etaPolish = "none", fast = fast)
      }
      .a <- .check(.l, "laplace", .ctlL(TRUE))
      .b <- .check(.l, "laplace", .ctlL(FALSE))
      expect_equal(.a$objective, .b$objective, tolerance = 1e-6)
    }
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mk("if (t > 5 & t < 8) bolus(v / 2, depot)")))
    .m <- suppressMessages(.ui$foceiModel)
    expect_match(.m$fdWhy, "own doses")
    expect_null(.m$innerHess2)
  })

  test_that("a dose lagged by an eta just past a record has finite differences to solve", {
    skip_if_not(.resolves)
    # the difference solves of the etas push the dose at t = 7.03 and lag it past there
    .f <- .fit(.mk("alag(depot) <- exp(eta.v - 1)\n if (t > 5 & t < 8) bolus(20, depot)"), "focei", .ctl())
    expect_false(any(grepl("neither side", .f$runInfo)))
  })

  test_that("the dose records of a fit are those of the data and those the model gives", {
    skip_if_not(.resolves)
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mk(
      "if (t > 5 & t < 8) replace(0, center)\n if (t > 9 & t < 10) infuse(20, 5, depot)"
    )))
    .r <- .foceiDoseData(.ui, .d)
    .add <- .r[-seq_len(nrow(.d)), ]
    expect_equal(.add$EVID, c(5, 1))
    expect_equal(as.integer(.add$CMT), c(2L, 1L))
    expect_equal(.add$RATE, c(0, 5))
    expect_false(.foceiSensPruneData(.r))
    expect_equal(.linCmtDoseKinds(.r), c("bolus", "other", "inf"))
    # nothing is added for a model without dosing calls
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mk("")))
    expect_identical(.foceiDoseData(.ui, .d), .d)
  })

  test_that("the rules for linCmt() read the doses the model gives as those of the data", {
    skip_if_not(.resolves)
    .lin <- function(dose) {
      .txt <- paste0(
        "function() {\n ini({\n tka <- 0.45; tcl <- 1; tv <- 3.45\n eta.cl ~ 0.3\n sd1 <- 0.7\n })\n",
        " model({\n ka <- exp(tka)\n cl <- exp(tcl + eta.cl) * WT / 70\n v <- exp(tv)\n ",
        dose,
        "\n cp <- linCmt()\n cp ~ add(sd1)\n })\n}"
      )
      rxode2::rxUiDecompress(rxode2::rxode2(eval(parse(text = .txt))))
    }
    .x <- .d
    .x$WT <- .x$WT + 5 * (.x$TIME > 3)
    .why <- function(dose, data) .linCmtDoseNoSens(.lin(dose), "focei", data)
    expect_null(.why("", .x))
    # the eta carry does not follow a multiplied amount
    .y <- .x[.x$TIME > 5 & .x$TIME < 8, ]
    .y$EVID <- 6
    .y$AMT <- 0.5
    .y$CMT <- 2
    .x$CMT <- 1
    .want <- .why("", rbind(.x, .y))
    expect_named(.want, "'eta.cl'")
    expect_equal(.why("if (t > 5 & t < 8) multiply(0.5, central)", .x), .want)
  })

  test_that("lag() on the right hand side is no lag modifier", {
    skip_if_not(.resolves)
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mk("w0 <- lag(WT)\n if (t > 5 & t < 8) bolus(20, depot)")))
    expect_false(.modelDoseDependence(.ui)$modified)
  })

  test_that("saem tables give a dose that reads a mu-referenced parameter its subject's value", {
    skip_if_not(.resolves)
    .check(
      "a2 <- 5 * cl\n if (t > 5 & t < 8) bolus(a2, depot)",
      "saem",
      saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = "")
    )
  })

  test_that("saem keeps an eta when a dose of the model reads its theta without it", {
    skip_if_not(.resolves)
    .m <- .mk("if (t > 5 & t < 8) bolus(20 * exp(tcl - 1), depot)")
    # an older rxode2 leaves the pair mu-referenced, and the dose then gets the subject's value
    skip_if_not("eta.cl" %in% .m()$nonMuEtas)
    .f <- .fit(.m, "saem", saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = "", calcTables = TRUE))
    expect_equal(sum(.f$IPRED), sum(.ref(.m, .f)), tolerance = 1e-5)
  })

  test_that("impmap moves a theta without an eta when a dose of the model depends on a parameter", {
    skip_if_not(.resolves)
    .f <- .fit(
      .mk("if (t > 5 & t < 8) bolus(5 * cl, depot)"),
      "impmap",
      impmapControl(print = 0L, nIter = 3L, covMethod = "")
    )
    expect_gt(abs(.f$theta[["tka"]] - 0.45), 1e-3)
    expect_gt(abs(.f$theta[["sd1"]] - 0.7), 1e-3)
  })

  test_that("impmap differences the dose's theta with a second endpoint", {
    skip_if_not(.resolves)
    # the sensitivity model's read pass and the differences run in two models' CMT numbers
    .m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tdose <- 0.1
        eta.ka ~ 0.2; eta.cl ~ 0.2; eta.v ~ 0.1
        sd1 <- 0.7; sd2 <- 1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        if (t > 5 & t < 8) bolus(100 * tdose, depot)
        cp <- center / v
        eff <- 2 * center / v + 1
        cp ~ add(sd1)
        eff ~ add(sd2)
      })
    }
    .x <- .d
    .x$CMT <- ifelse(.x$EVID == 0, "cp", "depot")
    .obs <- .x[.x$EVID == 0, ]
    .obs$DV <- 2 * .obs$DV + 1
    .obs$CMT <- "eff"
    .x <- rbind(.x, .obs)
    .x <- .x[order(.x$ID, .x$TIME, -.x$EVID), ]
    .f <- suppressWarnings(suppressMessages(
      nlmixr2(.m, .x, "impmap", impmapControl(print = 0L, nIter = 3L, covMethod = ""))
    ))
    expect_gt(abs(.f$theta[["tdose"]] - 0.1), 1e-3)
  })

  test_that("a compartment the model turns off keeps its sign next to named compartments", {
    skip_if_not(.resolves)
    .x <- .d
    .x$CMT <- ifelse(.x$EVID == 0, "center", "depot")
    .ui <- rxode2::rxode2(.mk("if (t > 5 & t < 6) evid_(t, 1, 0, -2)"))
    expect_equal(tail(.foceiDoseData(.ui, .x)$CMT, 1), "-center")
  })

  test_that("a rate() that reads a state gives the fast = FALSE objective with fast = TRUE", {
    .x <- .d
    # (classic EVIDs ignore RATE) and a second infusion, given while center holds drug
    .x$EVID <- ifelse(.x$EVID != 0, 1, 0)
    .y <- .x[.x$EVID == 1, ]
    .y$TIME <- 6.5
    .x <- rbind(.x, .y)
    .x <- .x[order(.x$ID, .x$TIME, -.x$EVID), ]
    .x$RATE <- ifelse(.x$EVID != 0, -1, 0)
    .m <- .mk("rate(depot) <- 100 * (1 + 0.004 * center)")
    # the infusion is one: the rate that reads a state is not the constant one
    expect_false(isTRUE(all.equal(
      suppressWarnings(suppressMessages(nlmixr2(.m, .x, "focei", .ctl())))$objective,
      suppressWarnings(suppressMessages(nlmixr2(.mk("rate(depot) <- 100"), .x, "focei", .ctl())))$objective,
      tolerance = 1e-6
    )))
    .run <- function(est, control) {
      suppressWarnings(suppressMessages(nlmixr2(.m, .x, est, control)))$objective
    }
    expect_equal(.run("focei", .ctl(fast = TRUE)), .run("focei", .ctl()), tolerance = 1e-6)
    .ctlL <- function(fast) {
      laplaceControl(print = 0L, covMethod = "", maxOuterIterations = 0L, etaPolish = "none", fast = fast)
    }
    expect_equal(.run("laplace", .ctlL(TRUE)), .run("laplace", .ctlL(FALSE)), tolerance = 1e-6)
  })

  test_that("the model's own doses keep the endpoints right when CMT is not the first covariate", {
    skip_if_not(.resolves)
    .m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; twt <- 0.1
        eta.ka ~ 0.2; eta.cl ~ 0.2; eta.v ~ 0.1
        sd1 <- 0.7; sd2 <- 1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl) * (WT / 70)^twt
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        if (t > 5 & t < 8) bolus(20, depot)
        cp <- center / v
        eff <- 2 * center / v + 1
        cp ~ add(sd1)
        eff ~ add(sd2)
      })
    }
    .two <- function(x) {
      x$CMT <- ifelse(x$EVID == 0, "cp", "depot")
      .obs <- x[x$EVID == 0, ]
      .obs$DV <- 2 * .obs$DV + 1
      .obs$CMT <- "eff"
      x <- rbind(x, .obs)
      x <- x[order(x$ID, x$TIME, x$EVID == 0), ]
      # WT after CMT
      x[, c(setdiff(names(x), "WT"), "WT")]
    }
    .fit2 <- function(model, data) {
      suppressWarnings(suppressMessages(
        nlmixr2(model, data, "impmap", impmapControl(print = 0L, nIter = 3L, covMethod = ""))
      ))
    }
    if (is.null(.nmRxFun(".rxCmtByDataRow"))) {
      expect_error(.fit2(.m, .two(.d)), "rxCmtByDataRow")
      skip("the installed rxode2 cannot keep the endpoints right after a pushed dose")
    }
    # the same doses in the data, just after the observation that gives them
    .x <- .d[.d$TIME > 5 & .d$TIME < 8 & .d$EVID == 0, ]
    .x$TIME <- .x$TIME + 1e-7
    .x$EVID <- 1
    .x$AMT <- 20
    .x$DV <- 0
    # (no dosing call is left for the fit to run)
    .txt <- sub("bolus(20, depot)", "zz <- 0", paste(deparse(.m), collapse = "\n"), fixed = TRUE)
    expect_false(grepl("bolus", .txt))
    .b <- eval(parse(text = .txt))
    .data <- .two(rbind(.d, .x))
    expect_equal(.fit2(.m, .two(.d))$objective, .fit2(.b, .data)$objective, tolerance = 1e-6)
  })

  test_that("the likelihood API refuses the records a model adds that are no dose", {
    skip_if_not(.resolves)
    .m <- .mk("if (t > 5 & t < 5.2) evid_(t + 0.5, 0, 0, 1)")
    expect_error(suppressMessages(foceiLikLoad(.m, .d[.d$ID == 1, ])), "records the model adds")
  })

  test_that("a dose of the model is split by the model's splitBolus()", {
    skip_if_not(.resolves)
    .l <- "splitBolus(depot, depot, center)\n if (t > 0.9 & t < 1.2) bolus(20, depot)"
    .check(.l)
    .check(.l, "nlm", nlmControl(print = 0L, covMethod = ""), eta = FALSE)
    # (the tables of a saem fit are solved by another model than the fit)
    .f <- .check(.l, "saem", saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = ""))
    expect_equal(as.data.frame(.f)$IPRED, .ref(.mk(.l), .f), tolerance = 1e-5)
  })

  test_that("a state given as the amount of the model's dose is differenced", {
    skip_if_not(.resolves)
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mk("if (t > 0.9 & t < 1.2) bolus(depot, depot)")))
    expect_true(.modelDoseDependence(.ui)$depends)
    expect_equal(suppressMessages(.ui$foceiModel)$eventEta[2], 1L)
    .check("if (t > 0.9 & t < 1.2) bolus(center, center)")
  })

  test_that("adjointGrad gives the forward gradient for an eta in f() next to an infusion of the model", {
    skip_if_not(.resolves)
    skip_on_cran()
    .m <- function() {
      ini({ tcl <- -2.3; eta.f ~ 0.1; sd1 <- 0.7 })
      model({
        f(center) <- exp(eta.f)
        d/dt(center) <- -exp(tcl) * center
        if (t > 0.9 & t < 1.2) infuseDur(20, 2, center)
        cp <- center / 30
        cp ~ add(sd1)
      })
    }
    .obs <- .d[.d$EVID == 0, ]
    .grad <- function(adjointGrad) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .m,
        .obs,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adjointGrad,
          etaPolish = "none",
          outerOpt = "nlminb",
          maxOuterIterations = 0L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
      list(g = .foceiGradDirect(.f), n = .f$env$nAdjSeeded)
    }
    .a <- .grad(TRUE)
    expect_equal(.a$g, .grad(FALSE)$g, tolerance = 1e-5)
    # (served by the adjoint where the event jumps move the tangent states)
    if (.foceiAdjointRxOk() && .foceiAdjointTanJump()) {
      expect_gt(.a$n, 0L)
    }
  })

  test_that("impmap with combSens moves the thetas when the dose reads a mu-referenced parameter", {
    skip_if_not(.resolves)
    .f <- .fit(
      .mk("if (t > 5 & t < 8) bolus(5 * cl, depot)"),
      "impmap",
      impmapControl(print = 0L, nIter = 3L, covMethod = "", combSens = TRUE)
    )
    expect_gt(abs(.f$theta[["tka"]] - 0.45), 1e-3)
    expect_gt(abs(.f$theta[["sd1"]] - 0.7), 1e-3)
  })

  test_that("saem says why it cannot give a dose that reads a random effect", {
    skip_if_not(.resolves)
    .saem <- saemControl(print = 0L, nBurn = 5, nEm = 5, covMethod = "")
    .m <- .mk("if (t > 5 & t < 8) bolus(20 * exp(eta.v), depot)")
    # an rxode2 that leaves such a pair out of the mu-referencing serves the fit
    skip_if("eta.v" %in% .m()$nonMuEtas)
    expect_error(.fit(.m, "saem", .saem), "reads the random effect 'eta.v'")
  })

  test_that("impmap differences a residual-error theta that a dose of the model reads", {
    skip_if_not(.resolves)
    .ui <- function(dose) {
      .u <- rxode2::rxUiDecompress(rxode2::rxode2(.mk(dose)))
      rxode2::rxAssignControlValue(.u, "est", "impmap")
      .u
    }
    .sd1 <- 3L # 0-based: tka, tcl, tv, sd1
    expect_true(.sd1 %in% .impmapFdTheta(.ui("if (t > 5 & t < 8) bolus(10 * sd1, depot)")))
    expect_false(.sd1 %in% .impmapFdTheta(.ui("if (t > 5 & t < 8) bolus(10 * cl, depot)")))
  })

  test_that("a covariate named like a linCmt() compartment is no state", {
    .m <- function(cov) {
      eval(parse(
        text = paste0(
          "function() {\n ini({\n tk <- -1; eta.k ~ 0.1; sd1 <- 1\n })\n model({\n k <- exp(tk + eta.k)\n",
          " rate(a) <- 20 * ",
          cov,
          "\n d/dt(a) <- -k * a\n cp <- a\n cp ~ add(sd1)\n })\n}"
        )
      ))
    }
    .window <- function(m) .modelDoseStateWindow(rxode2::rxUiDecompress(rxode2::rxode2(m)))
    expect_false(.window(.m("central")))
    expect_true(.window(.m("a")))
    .lin <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; sd1 <- 1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        rate(depot) <- 10 + central
        cp <- linCmt()
        cp ~ add(sd1)
      })
    }
    expect_true(.window(.lin))
    # mv0$state has no peripheral compartment
    .per <- function() {
      ini({
        tcl <- 0; sd1 <- 1
      })
      model({
        cl <- exp(tcl)
        v <- 10
        q <- 2
        v2 <- 20
        rate(central) <- 10 + peripheral1
        cp <- linCmt()
        cp ~ add(sd1)
      })
    }
    expect_true(.window(.per))
  })

  test_that("npag's residual step gives each mixture component its own dose of the model", {
    skip_if_not(.resolves)
    .n <- 6L
    .x <- data.frame(
      ID = rep(seq_len(.n), each = 5),
      TIME = rep(0:4, .n),
      EVID = rep(c(1, 0, 0, 0, 0), .n),
      AMT = rep(c(10, 0, 0, 0, 0), .n),
      CMT = 1
    )
    .x$DV <- c(NA, 0.4, 3, 2.8, 2.5)[.x$TIME + 1] + 0.06 * (.x$ID - 3.5)
    .f <- function(last) {
      .m <- eval(parse(
        text = paste0(
          "function() {\n ini({\n tk <- 0; eta.k ~ 0.1; d1 <- fix(20); d2 <- fix(40); p1 <- fix(0.5); sd1 <- 1\n })\n",
          " model({\n k <- exp(tk + eta.k)\n am <- mix(d1, p1, d2)\n d/dt(a) <- -k * a\n",
          " if (t > 0.9 & t < 1.1) bolus(am, a)\n cp <- a / 10 + ",
          last,
          " / 10\n cp ~ add(sd1)\n })\n}"
        )
      ))
      suppressWarnings(suppressMessages(
        nlmixr2(.m, .x, "npag", npagControl(print = 0L, points = 32L, cycles = 20L))
      ))
    }
    .dose <- .f("dose()")
    # the same amounts without dose(): 10 of the data, then the component's own
    .same <- .f("((t < 1.5) * 10 + (t > 1.5) * am)")
    expect_equal(.dose$objective, .same$objective, tolerance = 1e-6)
    expect_equal(.dose$theta[["sd1"]], .same$theta[["sd1"]], tolerance = 1e-5)
  })

  test_that("npb's residual step reads each mixture component's own solve", {
    skip_if_not(.resolves)
    .n <- 12L
    .x <- data.frame(
      ID = rep(seq_len(.n), each = 6),
      TIME = rep(c(0, 1, 1.0001, 2, 3, 4), .n),
      EVID = rep(c(1, 0, 1, 0, 0, 0), .n),
      AMT = rep(c(10, 0, 1, 0, 0, 0), .n),
      CMT = 1,
      SECOND = rep(c(0, 0, 1, 1, 1, 1), .n)
    )
    .x$DV <- rep(c(NA, 0.4, NA, 3, 2.8, 2.5), .n) + 0.6 * (.x$ID - 6.5) / 11
    .f <- function(dose) {
      .m <- eval(parse(
        text = paste0(
          "function() {\n ini({\n tk <- 0; eta.k ~ 0.1; d1 <- fix(20); d2 <- fix(40); p1 <- fix(0.5); sd1 <- 1\n })\n",
          " model({\n k <- exp(tk + eta.k)\n am <- mix(d1, p1, d2)\n d/dt(a) <- -k * a\n",
          " f(a) <- (1 - SECOND) + SECOND * am\n",
          dose,
          "\n cp <- a / 10\n cp ~ add(sd1)\n })\n}"
        )
      ))
      suppressWarnings(suppressMessages(nlmixr2(.m, .x, "npb", npbControl(print = 0L, burnin = 100L, nsamp = 50L))))
    }
    .frozen <- .f("")
    # 1.00 when it read the other component's solve
    expect_lt(.frozen$theta[["sd1"]], 0.6)
    # a dose of the model, too small to matter, keeps the residual step from reusing solves
    .own <- .f(" if (t > 3.9) bolus(1e-12, a)")
    expect_equal(.frozen$objective, .own$objective, tolerance = 1e-4)
    expect_equal(.frozen$theta[["sd1"]], .own$theta[["sd1"]], tolerance = 1e-4)
  })

  test_that("a residual-error theta that moves the predictions is estimated as focei does", {
    skip_if_not(.resolves)
    .n <- 8L
    .x <- expand.grid(TIME = c(0, 1, 2, 3, 4, 6), ID = seq_len(.n))
    .x$EVID <- .x$AMT <- 0
    .x$CMT <- 1
    # a fixed scatter of about 0.5
    .x$DV <- (.x$TIME >= 2) * 10 * exp(-0.37 * (.x$TIME - 1.6)) + 0.6 * sin(7 * seq_len(nrow(.x)))
    .f <- function(line, est, control) {
      .m <- eval(parse(
        text = paste0(
          "function() {\n ini({\n tk <- -1; eta.k ~ 0.1; sd1 <- 1\n })\n model({\n k <- exp(tk + eta.k)\n",
          " d/dt(a) <- -k * a\n ",
          line,
          "\n cp <- a\n cp ~ add(sd1)\n })\n}"
        )
      ))
      suppressWarnings(suppressMessages(nlmixr2(.m, .x, est, control)))$theta[["sd1"]]
    }
    .np <- npagControl(print = 0L, points = 64L, cycles = 40L)
    .doses <- c(
      "if (t > 0.9 & t < 1.1) bolus(10 * sd1, a)",
      "alag(a) <- sd1\n if (t > 0.9 & t < 1.1) bolus(10, a)",
      "f(a) <- sd1\n if (t > 0.9 & t < 1.1) bolus(10, a)"
    )
    for (.l in .doses) {
      .focei <- .f(.l, "focei", foceiControl(print = 0L, covMethod = ""))
      expect_equal(.f(.l, "npag", .np), .focei, tolerance = 0.15)
      expect_equal(.f(.l, "impmap", impmapControl(print = 0L, nIter = 60L, covMethod = "")), .focei, tolerance = 0.05)
    }
  })

  test_that("residual-error thetas that move the predictions are told from the others", {
    .m <- function(line, err) {
      rxode2::rxode2(eval(parse(text = paste0(
        "function() {\n ini({\n tk <- -1; eta.k ~ 0.1; sd1 <- 1; sd2 <- 0.2\n })\n model({\n k <- exp(tk + eta.k)\n",
        " d/dt(a) <- -k * a\n cp <- a\n ", line, "\n ", err, "\n })\n}"
      ))))
    }
    .err <- "cp ~ add(sd1) + prop(sd2)"
    expect_equal(.residThetaInModel(.m("", .err)), integer(0))
    expect_equal(.residThetaInModel(.m("alag(a) <- sd1", .err)), 2L)
    expect_equal(.impmapFdTheta(.m("alag(a) <- sd1", .err)), 1L)
    expect_null(.impmapFdTheta(.m("", .err)))
  })

  test_that("npag keeps an SD that moves the predictions away from 0", {
    .x <- expand.grid(TIME = c(0, 1, 2, 3, 4, 6), ID = 1:6)
    .x$EVID <- as.integer(.x$TIME == 0)
    .x$AMT <- 10 * .x$EVID
    .x$CMT <- ifelse(.x$EVID == 1, "a", "cp")
    .x$DV <- ifelse(.x$EVID == 1, NA, 10 * exp(-0.37 * .x$TIME) + 0.3 * sin(7 * seq_len(nrow(.x))))
    .f <- function(x, start, eff) {
      .m <- eval(parse(
        text = paste0(
          "function() {\n ini({\n tk <- -1; eta.k ~ 0.1; sd1 <- ",
          start,
          if (eff) "; sd2 <- 5",
          "\n })\n model({\n",
          " k <- exp(tk + eta.k)\n d/dt(a) <- -k * a\n cp <- a + 10 * sd1\n cp ~ add(sd1)\n",
          if (eff) " eff <- 2 * a\n eff ~ add(sd2)\n",
          " })\n}"
        )
      ))
      suppressWarnings(suppressMessages(
        nlmixr2(.m, x, "npag", npagControl(print = 0L, points = 32L, cycles = 20L))
      ))$theta[["sd1"]]
    }
    # the one-parameter search, then bobyqa
    expect_gt(.f(.x, 1, FALSE), 0.01)
    .y <- .x[.x$EVID == 0, ]
    .y$CMT <- "eff"
    .y$DV <- 2 * .y$DV + 5 * sin(3 * seq_len(nrow(.y)))
    .y <- rbind(.x, .y)
    .y <- .y[order(.y$ID, .y$TIME, -.y$EVID), ]
    expect_gt(.f(.y, 0.3, TRUE), 0.01)
  })

  test_that("foceiLikLoad(combSens = TRUE) wires the separate model when columns are differenced", {
    .x <- data.frame(ID = 1, TIME = 0:3, EVID = c(1, 0, 0, 0), AMT = c(10, 0, 0, 0), CMT = 1, DV = c(NA, 8, 5, 4))
    .m <- function(line) {
      eval(parse(
        text = paste0(
          "function() {\n ini({\n tk <- -1; eta.k ~ 0.1; sd1 <- 1\n })\n model({\n k <- exp(tk + eta.k)\n",
          " d/dt(a) <- -k * a\n cp <- ",
          line,
          "\n cp ~ add(sd1)\n })\n}"
        )
      ))
    }
    .h <- suppressMessages(foceiLikLoad(.m("a + sd1"), .x, combSens = TRUE))
    expect_true(.h$thetaSens)
    expect_false(.h$combSens)
    # d/d(sd1) at eta = 0 against differences of the likelihood itself
    .eta <- matrix(0, 1, 1)
    .got <- foceiLikCondThetaGrad_(.eta, 1L)$dTheta
    .at <- function(s) {
      .f <- 10 * exp(-exp(-1) * 1:3) + s
      sum(stats::dnorm(c(8, 5, 4), .f, s, log = TRUE))
    }
    expect_equal(.got[1, ncol(.got)], (.at(1 + 1e-5) - .at(1 - 1e-5)) / 2e-5, tolerance = 1e-3)
    foceiLikUnload()
    .h <- suppressMessages(foceiLikLoad(.m("a"), .x, combSens = TRUE))
    expect_true(.h$thetaSens)
    expect_true(.h$combSens)
    foceiLikUnload()
  })
})
