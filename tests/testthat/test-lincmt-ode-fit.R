nmTest({
  # Issue #286: estimation of a combined linCmt()/ODE model.  Before the
  # linCmt()->ODE translation the FOCEi dose landed in an eta-sensitivity
  # compartment, every prediction came back 0 and the objective function was
  # meaningless (~385000 instead of ~-337 at the true values).
  .lin <- function() {
    ini({
      tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5)
      tke0 <- log(0.5); temax <- log(3)
      eta.ka ~ 0.2; eta.cl ~ 0.1
      pk.prop <- 0.1; pd.sd <- 0.3
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      ke0 <- exp(tke0); emax <- exp(temax)
      C2 <- linCmt()
      d/dt(ce) <- ke0 * (C2 - ce)
      eff <- emax * ce
      C2 ~ prop(pk.prop)
      eff ~ add(pd.sd)
    })
  }
  # the same model with the linear part written out; this one always worked
  .ode <- function() {
    ini({
      tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5)
      tke0 <- log(0.5); temax <- log(3)
      eta.ka ~ 0.2; eta.cl ~ 0.1
      pk.prop <- 0.1; pd.sd <- 0.3
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      ke0 <- exp(tke0); emax <- exp(temax)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - (cl / v) * central
      C2 <- central / v
      d/dt(ce) <- ke0 * (C2 - ce)
      eff <- emax * ce
      C2 ~ prop(pk.prop)
      eff ~ add(pd.sd)
    })
  }

  .simData <- function(nid = 8) {
    .sim <- rxode2::rxode2({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      ke0 <- exp(tke0); emax <- exp(temax)
      C2 <- linCmt()
      d/dt(ce) <- ke0 * (C2 - ce)
      eff <- emax * ce
    })
    .th <- c(tka = log(1.57), tcl = log(2.72), tv = log(31.5), tke0 = log(0.5), temax = log(3))
    .ev <- rxode2::et(amt = 320, cmt = "depot")
    .ev <- rxode2::et(.ev, seq(0.5, 24, by = 2))
    .ev <- rxode2::et(.ev, id = seq_len(nid))
    .s <- rxode2::rxSolve(
      .sim,
      .th,
      .ev,
      omega = lotri::lotri(eta.ka ~ 0.2, eta.cl ~ 0.1),
      addDosing = FALSE,
      returnType = "data.frame"
    )
    .obs <- rbind(
      data.frame(id = .s$id, time = .s$time, dv = .s$C2 * (1 + 0.1 * stats::rnorm(nrow(.s))), cmt = "C2"),
      data.frame(id = .s$id, time = .s$time, dv = .s$eff + 0.3 * stats::rnorm(nrow(.s)), cmt = "eff")
    )
    .obs$amt <- NA_real_
    .obs$evid <- 0
    .d <- rbind(data.frame(id = seq_len(nid), time = 0, dv = NA_real_, cmt = "depot", amt = 320, evid = 1), .obs)
    .d[order(.d$id, .d$time, -.d$evid), ]
  }

  test_that("a fit of a combined linCmt()/ODE model records the ODE translation in $runInfo", {
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData(nid = 4)
    })
    .ctl <- foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", calcTables = FALSE)
    .fLin <- suppressWarnings(nlmixr2(.lin(), .d, est = "focei", control = .ctl))
    expect_true(any(grepl("analytic 'linCmt()'", .fLin$runInfo, fixed = TRUE)))
    # the equivalent all-ODE model has nothing to say about linCmt()
    .fOde <- suppressWarnings(nlmixr2(.ode(), .d, est = "focei", control = .ctl))
    expect_false(any(grepl("linCmt", .fOde$runInfo, fixed = TRUE)))
  })

  test_that("focei estimates a combined linCmt()/ODE model like the all-ODE model", {
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData()
    })
    .ctl <- foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", calcTables = FALSE)
    .fLin <- suppressWarnings(nlmixr2(.lin(), .d, est = "focei", control = .ctl))
    .fOde <- suppressWarnings(nlmixr2(.ode(), .d, est = "focei", control = .ctl))
    # the two encodings are the same statistical model, so the objective
    # function at the same (initial) values must agree
    expect_equal(.fLin$objDf$OBJF, .fOde$objDf$OBJF, tolerance = 1e-4)
  })

  # population-only versions for the nlm family (it has no etas); nlm adds a
  # theta-sensitivity state per theta, which shifted the linCmt() compartments
  # the same way the FOCEi eta-sensitivity states did
  .linPop <- function() {
    ini({
      tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5)
      tke0 <- log(0.5); temax <- log(3)
      pk.prop <- 0.1; pd.sd <- 0.3
    })
    model({
      ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)
      ke0 <- exp(tke0); emax <- exp(temax)
      C2 <- linCmt()
      d/dt(ce) <- ke0 * (C2 - ce)
      eff <- emax * ce
      C2 ~ prop(pk.prop)
      eff ~ add(pd.sd)
    })
  }
  .odePop <- function() {
    ini({
      tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5)
      tke0 <- log(0.5); temax <- log(3)
      pk.prop <- 0.1; pd.sd <- 0.3
    })
    model({
      ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)
      ke0 <- exp(tke0); emax <- exp(temax)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - (cl / v) * central
      C2 <- central / v
      d/dt(ce) <- ke0 * (C2 - ce)
      eff <- emax * ce
      C2 ~ prop(pk.prop)
      eff ~ add(pd.sd)
    })
  }

  test_that("nlm estimates a combined linCmt()/ODE model like the all-ODE model", {
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData()
    })
    # solveType="fun" uses no analytic derivatives and so never had the
    # compartment shift; "grad"/"hessian" add theta-sensitivity states and did
    for (.st in c("fun", "grad", "hessian")) {
      # stepmax keeps the one iteration finite: with the default, solveType "fun"
      # and "grad" step to a point where every ODE solve fails, which the fit
      # now refuses (it used to report a meaningless objective there)
      .ctl <- nlmControl(print = 0, iterlim = 1, calcTables = FALSE, solveType = .st, stepmax = 1)
      .fLin <- suppressWarnings(nlmixr2(.linPop(), .d, est = "nlm", control = .ctl))
      .fOde <- suppressWarnings(nlmixr2(.odePop(), .d, est = "nlm", control = .ctl))
      expect_equal(.fLin$objDf$OBJF, .fOde$objDf$OBJF, tolerance = 1e-4, info = paste0("solveType=", .st))
    }
  })

  test_that("trust estimates a combined linCmt()/ODE model like the all-ODE model (#996)", {
    # est="trust" was missing from .linCmtOdeEstFamily (R/preProcessLinCmtOde.R)
    # when it was added -- the linCmt()->ODE translation this test's own
    # .linPop/.odePop pair exists to guard never ran for it, so the extra
    # theta-sensitivity states shifted linCmt()'s compartments the same way
    # the FOCEi eta-sensitivity states did before #286 was fixed: 5 of the
    # model's 7 population thetas had an exactly-zero starting gradient.
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData()
    })
    .ctl <- trustControl(print = 0, iterlim = 1, calcTables = FALSE)
    .fLin <- suppressWarnings(nlmixr2(.linPop(), .d, est = "trust", control = .ctl))
    .fOde <- suppressWarnings(nlmixr2(.odePop(), .d, est = "trust", control = .ctl))
    expect_equal(.fLin$objDf$OBJF, .fOde$objDf$OBJF, tolerance = 1e-4)
    expect_true(any(grepl("analytic 'linCmt()'", .fLin$runInfo, fixed = TRUE)))
  })

  test_that("the FD fallback and the table/pred models agree with the all-ODE model", {
    # The linCmt() compartments sit at a different number in the sensitivity
    # inner model than in the prediction models, which share one event table.
    # The translation removes the linCmt() block, so every model in the family
    # (inner, predNoLhs/FD fallback, predOnly/tables) uses one numbering.
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData()
    })
    # fallbackFD=TRUE routes a failed inner solve through the prediction model
    for (.fb in c(FALSE, TRUE)) {
      .ctl <- foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", calcTables = FALSE, fallbackFD = .fb)
      .fLin <- suppressWarnings(nlmixr2(.lin(), .d, est = "focei", control = .ctl))
      .fOde <- suppressWarnings(nlmixr2(.ode(), .d, est = "focei", control = .ctl))
      expect_equal(.fLin$objDf$OBJF, .fOde$objDf$OBJF, tolerance = 1e-4, info = paste0("fallbackFD=", .fb))
    }
    # the prediction/table models are solved with the same event table
    .ctl <- foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
    .fLin <- suppressWarnings(nlmixr2(.lin(), .d, est = "focei", control = .ctl))
    .fOde <- suppressWarnings(nlmixr2(.ode(), .d, est = "focei", control = .ctl))
    for (.col in c("IPRED", "PRED", "IRES", "CWRES")) {
      expect_equal(.fLin[[.col]], .fOde[[.col]], tolerance = 1e-4, info = .col)
    }
  })

  test_that("focei and saem agree on a combined linCmt()/ODE model", {
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData(nid = 12)
    })
    .fLin <- suppressWarnings(nlmixr2(.lin(), .d, est = "focei", control = foceiControl(print = 0)))
    .fSaem <- suppressWarnings(nlmixr2(
      .lin(),
      .d,
      est = "saem",
      control = saemControl(print = 0, nBurn = 50, nEm = 100)
    ))
    # saem never had the compartment-numbering problem, so it is the reference
    expect_equal(unname(.fLin$parFixedDf$Estimate), unname(.fSaem$parFixedDf$Estimate), tolerance = 0.15)
    # and the dose actually reaches the system now (predictions are not all 0)
    expect_gt(mean(abs(.fLin$IPRED)), 1)
  })
  test_that("saem fits a 2-compartment linCmt() model with an ODE like the all-ODE model", {
    # ui$mv0 lists no peripheral compartment, so the endpoint compartments
    # (predDf$cmt, dvid()) collided with peripheral1 and the data translation
    # failed with "undefined compartment"
    .lin2 <- function() {
      ini({
        tka <- log(1); tcl <- log(3); tv <- log(20); tq <- log(2); tvp <- log(30)
        tkout <- log(0.2)
        eta.cl ~ 0.1; eta.v ~ 0.1
        prop.sd <- 0.1; add.sd <- 0.1
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        q <- exp(tq); vp <- exp(tvp); kout <- exp(tkout)
        cp <- linCmt()
        d/dt(R) <- kout * 10 * (1 - cp / (1 + cp)) - kout * R
        R(0) <- 10
        cp ~ prop(prop.sd)
        Reff <- R
        Reff ~ add(add.sd)
      })
    }
    .ode2 <- function() {
      ini({
        tka <- log(1); tcl <- log(3); tv <- log(20); tq <- log(2); tvp <- log(30)
        tkout <- log(0.2)
        eta.cl ~ 0.1; eta.v ~ 0.1
        prop.sd <- 0.1; add.sd <- 0.1
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        q <- exp(tq); vp <- exp(tvp); kout <- exp(tkout)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central - q / v * central + q / vp * periph
        d/dt(periph) <- q / v * central - q / vp * periph
        cp <- central / v
        d/dt(R) <- kout * 10 * (1 - cp / (1 + cp)) - kout * R
        R(0) <- 10
        cp ~ prop(prop.sd)
        Reff <- R
        Reff ~ add(add.sd)
      })
    }
    .uiLin <- rxode2::rxode2(.lin2)
    # the endpoint compartments follow every linCmt() compartment (R, depot, central, peripheral1)
    skip_if_not(identical(.uiLin$predDf$cmt, c(5L, 6L)), "needs nlmixr2/rxode2#2555")
    expect_true(.foceiDataUsesMvL(.uiLin))
    .tm <- c(0.5, 1, 2, 4, 8, 12, 24, 36)
    .d <- rxode2::rxWithSeed(7, {
      .ev <- rxode2::et(amt = 100, cmt = "depot")
      .ev <- rxode2::et(.ev, .tm)
      .ev <- rxode2::et(.ev, id = 1:10)
      .s <- rxode2::rxSolve(
        rxode2::rxode2("
          d/dt(depot) <- -ka * depot
          d/dt(central) <- ka * depot - cl / v * central - q / v * central + q / vp * periph
          d/dt(periph) <- q / v * central - q / vp * periph
          cp <- central / v
          d/dt(R) <- kout * 10 * (1 - cp / (1 + cp)) - kout * R
          R(0) <- 10
        "),
        c(ka = 1, cl = 3, v = 20, q = 2, vp = 30, kout = 0.2),
        .ev,
        addDosing = FALSE,
        returnType = "data.frame"
      )
      .o <- rbind(
        data.frame(id = .s$id, time = .s$time, dv = .s$cp * (1 + 0.1 * rxode2::rxnorm(n = nrow(.s))), cmt = "cp"),
        data.frame(id = .s$id, time = .s$time, dv = .s$R + 0.1 * rxode2::rxnorm(n = nrow(.s)), cmt = "Reff")
      )
      .o$amt <- NA_real_
      .o$evid <- 0
      .x <- rbind(data.frame(id = 1:10, time = 0, dv = NA_real_, cmt = "depot", amt = 100, evid = 1), .o)
      .x[order(.x$id, .x$time, -.x$evid), ]
    })
    .ctl <- saemControl(print = 0, nBurn = 40, nEm = 40, seed = 1, nonMuThetaOpt = "nelderMead", calcTables = FALSE)
    .fLin <- suppressWarnings(nlmixr2(.lin2, .d, est = "saem", control = .ctl))
    .fOde <- suppressWarnings(nlmixr2(.ode2, .d, est = "saem", control = .ctl))
    # cp and Reff observations land on the endpoints after peripheral1; the dose on depot
    .ds <- .fLin$dataSav
    expect_equal(sort(unique(.ds$CMT[.ds$EVID == 0])), c(5, 6))
    expect_equal(unique(.ds$CMT[.ds$EVID != 0]), 2)
    # per parameter: a vector tolerance would hide one parameter off by ~1
    expect_lt(max(abs(.fLin$parFixedDf$Estimate - .fOde$parFixedDf$Estimate)), 0.1)
  })
  test_that("saem fits a linCmt() model whose endpoint is itself an ODE state like the all-ODE model", {
    # the translated data number an observation on the state R as 1, but rxode2
    # reads a numeric CMT of a model with linCmt() in NONMEM order (1 = depot),
    # so the second event translation refused the data
    .mk <- function(lin) {
      .body <- if (lin) {
        "cp <- linCmt()"
      } else {
        "d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central - q / v * central + q / vp * periph
        d/dt(periph) <- q / v * central - q / vp * periph
        cp <- central / v"
      }
      eval(parse(
        text = paste0(
          "function() {
        ini({
          tka <- log(1); tcl <- log(3); tv <- log(20); tq <- log(2); tvp <- log(30)
          tkout <- log(0.2)
          eta.cl ~ 0.1; eta.v ~ 0.1
          prop.sd <- 0.1; add.sd <- 0.1
        })
        model({
          ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
          q <- exp(tq); vp <- exp(tvp); kout <- exp(tkout)
          ",
          .body,
          "
          d/dt(R) <- kout * 10 * (1 - cp / (1 + cp)) - kout * R
          R(0) <- 10
          cp ~ prop(prop.sd)
          R ~ add(add.sd)
        })
      }"
        )
      ))
    }
    skip_if_not(
      identical(rxode2::rxode2(.mk(TRUE))$predDf$cmt, c(5L, 1L)),
      "needs nlmixr2/rxode2#2555"
    )
    .tm <- c(0.5, 1, 2, 4, 8, 12, 24, 36)
    .d <- rxode2::rxWithSeed(7, {
      .ev <- rxode2::et(amt = 100, cmt = "depot")
      .ev <- rxode2::et(.ev, .tm)
      .ev <- rxode2::et(.ev, id = 1:10)
      .s <- rxode2::rxSolve(
        rxode2::rxode2("
          d/dt(depot) <- -ka * depot
          d/dt(central) <- ka * depot - cl / v * central - q / v * central + q / vp * periph
          d/dt(periph) <- q / v * central - q / vp * periph
          cp <- central / v
          d/dt(R) <- kout * 10 * (1 - cp / (1 + cp)) - kout * R
          R(0) <- 10
        "),
        c(ka = 1, cl = 3, v = 20, q = 2, vp = 30, kout = 0.2),
        .ev,
        addDosing = FALSE,
        returnType = "data.frame"
      )
      .o <- rbind(
        data.frame(id = .s$id, time = .s$time, dv = .s$cp * (1 + 0.1 * rxode2::rxnorm(n = nrow(.s))), cmt = "cp"),
        data.frame(id = .s$id, time = .s$time, dv = .s$R + 0.1 * rxode2::rxnorm(n = nrow(.s)), cmt = "R")
      )
      .o$amt <- NA_real_
      .o$evid <- 0
      .x <- rbind(data.frame(id = 1:10, time = 0, dv = NA_real_, cmt = "depot", amt = 100, evid = 1), .o)
      .x[order(.x$id, .x$time, -.x$evid), ]
    })
    .ctl <- saemControl(print = 0, nBurn = 40, nEm = 40, seed = 1, nonMuThetaOpt = "nelderMead", calcTables = FALSE)
    .fLin <- suppressWarnings(nlmixr2(.mk(TRUE), .d, est = "saem", control = .ctl))
    .fOde <- suppressWarnings(nlmixr2(.mk(FALSE), .d, est = "saem", control = .ctl))
    # R observations stay on the state R (1), cp lands after peripheral1; the dose on depot
    .ds <- .fLin$dataSav
    expect_equal(sort(unique(.ds$CMT[.ds$EVID == 0])), c(1, 5))
    expect_equal(unique(.ds$CMT[.ds$EVID != 0]), 2)
    expect_lt(max(abs(.fLin$parFixedDf$Estimate - .fOde$parFixedDf$Estimate)), 0.1)
  })
  test_that("a pure 2-compartment linCmt() model with two endpoints matches the all-ODE model", {
    # without ODEs rxode2 numbers the endpoints after depot/central, so the data
    # must not be translated against ui$mvL, which also lists peripheral1
    .mk <- function(lin) {
      .body <- if (lin) {
        "cp <- linCmt()"
      } else {
        "d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central - q / v * central + q / vp * periph
        d/dt(periph) <- q / v * central - q / vp * periph
        cp <- central / v"
      }
      eval(parse(
        text = paste0(
          "function() {
        ini({
          tka <- log(1); tcl <- log(3); tv <- log(20); tq <- log(2); tvp <- log(30)
          eta.cl ~ 0.1; eta.v ~ 0.1
          prop.sd <- 0.1; add.sd <- 0.1
        })
        model({
          ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
          q <- exp(tq); vp <- exp(tvp)
          ",
          .body,
          "
          cp ~ prop(prop.sd)
          e2 <- 2 * cp
          e2 ~ add(add.sd)
        })
      }"
        )
      ))
    }
    expect_false(.foceiDataUsesMvL(rxode2::rxode2(.mk(TRUE))))
    .ev <- rxode2::et(amt = 100, cmt = "depot")
    .ev <- rxode2::et(.ev, c(0.5, 1, 2, 4, 8, 12, 24, 36))
    .ev <- rxode2::et(.ev, id = 1:10)
    .s <- rxode2::rxSolve(
      rxode2::rxode2("
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central - q / v * central + q / vp * periph
        d/dt(periph) <- q / v * central - q / vp * periph
        cp <- central / v
      "),
      c(ka = 1, cl = 3, v = 20, q = 2, vp = 30),
      .ev,
      addDosing = FALSE,
      returnType = "data.frame"
    )
    .d <- rxode2::rxWithSeed(7, {
      .o <- rbind(
        data.frame(id = .s$id, time = .s$time, dv = .s$cp * (1 + 0.1 * rxode2::rxnorm(n = nrow(.s))), cmt = "cp"),
        data.frame(id = .s$id, time = .s$time, dv = 2 * .s$cp + 0.1 * rxode2::rxnorm(n = nrow(.s)), cmt = "e2")
      )
      .o$amt <- NA_real_
      .o$evid <- 0
      .x <- rbind(data.frame(id = 1:10, time = 0, dv = NA_real_, cmt = "depot", amt = 100, evid = 1), .o)
      .x[order(.x$id, .x$time, -.x$evid), ]
    })
    .ctl <- foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
    .fLin <- suppressWarnings(nlmixr2(.mk(TRUE), .d, est = "focei", control = .ctl))
    .fOde <- suppressWarnings(nlmixr2(.mk(FALSE), .d, est = "focei", control = .ctl))
    expect_equal(.fLin$objf, .fOde$objf, tolerance = 1e-4)
    expect_equal(.fLin$IPRED, .fOde$IPRED, tolerance = 1e-4)
    .fS <- suppressWarnings(nlmixr2(
      .mk(TRUE),
      .d,
      est = "saem",
      control = saemControl(print = 0, nBurn = 5, nEm = 5, seed = 1, covMethod = "")
    ))
    expect_true(is.finite(.fS$objf))
  })
  test_that("the data follow rxode2's endpoint numbering for a linCmt() model with a tte() endpoint", {
    # the tte() hazard is a state but no d/dt(): whether the endpoints follow
    # peripheral1 is read from predDf$cmt (nlmixr2/rxode2#2555 moves them there)
    .f <- function() {
      ini({
        tka <- log(1); tcl <- log(3); tv <- log(20); tq <- log(2); tvp <- log(30); tlam <- log(0.01)
        eta.cl ~ 0.1
        add.sd <- 0.1
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv); q <- exp(tq); vp <- exp(tvp)
        cp <- linCmt()
        haz <- exp(tlam) * (1 + cp)
        cp ~ add(add.sd)
        ev ~ tte(haz)
      })
    }
    .ui <- rxode2::rxode2(.f)
    # states: rx_tteH_ev, depot, central (+ peripheral1 in mvL)
    expect_true(.ui$predDf$cmt[1] %in% c(4L, 5L))
    expect_identical(.foceiDataUsesMvL(.ui), .ui$predDf$cmt[1] == 5L)
  })
  test_that("saem takes a numeric dose cmt of a combined linCmt()/ODE model as it takes the name", {
    # numbers follow rxode2: the linCmt() depot and central first, then the
    # model's own states, so depot = 1, central = 2, ce = 3
    withr::with_seed(42, {
      rxode2::rxSetSeed(42)
      .d <- .simData(nid = 8)
    })
    .d <- .d[.d$cmt != "C2", ]
    .dn <- .d
    .dn$cmt <- c(depot = 1, eff = 3)[.d$cmt]
    expect_false(anyNA(.dn$cmt))
    .one <- function() {
      ini({
        tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5); tke0 <- log(0.5); temax <- log(3)
        eta.ka ~ 0.2; eta.cl ~ 0.1
        pd.sd <- 0.3
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        ke0 <- exp(tke0); emax <- exp(temax)
        C2 <- linCmt()
        d/dt(ce) <- ke0 * (C2 - ce)
        eff <- emax * ce
        eff ~ add(pd.sd)
      })
    }
    for (.opt in c("newton", "nelderMead")) {
      .ctl <- saemControl(print = 0, nBurn = 30, nEm = 50, nonMuThetaOpt = .opt, calcTables = FALSE)
      .fChr <- suppressWarnings(nlmixr2(.one(), .d, est = "saem", control = .ctl))
      .fNum <- suppressWarnings(nlmixr2(.one(), .dn, est = "saem", control = .ctl))
      expect_equal(unname(.fNum$parFixedDf$Estimate), unname(.fChr$parFixedDf$Estimate), tolerance = 1e-6)
    }
  })
})
