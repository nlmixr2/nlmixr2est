nmTest({
  # adjointGrad = TRUE with an eta in a modeled bioavailability or lag: the tangent states of the eta
  # sensitivities get the dose jump (rxode2::.rxAdjointDoseTangents()), so the gradient is served by the
  # adjoint and equals the forward analytic gradient.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(!is.null(.nmRxFun(".rxAdjointDoseTangents")), "this rxode2 does not jump the tangents at a dose")
  }
  .pk <- function(dose, ini, eta = "eta.cl ~ 0.1; eta.v ~ 0.08") {
    .src <- c(
      sprintf("ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; %s; %s; add.sd <- 0.2; prop.sd <- 0.1 })", ini, eta),
      "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      sprintf("  %s", dose),
      "  d/dt(depot) <- -ka * depot",
      "  d/dt(center) <- ka * depot - cl / v * center",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  .sim <- function(mod, dcmt = "depot", n = 8L, dose = NULL, tobs = c(0.25, 0.5, 1, 2, 4, 8, 12, 24)) {
    set.seed(5)
    .ev <- if (is.null(dose)) rxode2::et(amt = 100, cmt = dcmt) else dose
    .ev <- rxode2::et(.ev, tobs, cmt = "center")
    .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
      mod,
      .ev,
      nSub = n,
      returnType = "data.frame"
    ))))
    .idc <- if ("sim.id" %in% names(.s)) "sim.id" else "id"
    .d <- do.call(
      rbind,
      lapply(seq_len(n), function(.i) {
        .si <- .s[.s[[.idc]] == .i, , drop = FALSE]
        .e <- as.data.frame(.ev)
        .e <- .e[.e$evid != 0, , drop = FALSE]
        .r <- data.frame(ID = .i, TIME = .e$time, EVID = 1L, AMT = .e$amt, CMT = dcmt, DV = NA_real_)
        if ("rate" %in% names(.e)) {
          .r$RATE <- .e$rate
        }
        if ("dur" %in% names(.e)) {
          .r$DUR <- .e$dur
        }
        .o <- data.frame(
          ID = .i,
          TIME = .si$time,
          EVID = 0L,
          AMT = 0,
          CMT = "center",
          DV = pmax(.si$cp + stats::rnorm(nrow(.si), 0, 0.2), 1e-3)
        )
        if ("RATE" %in% names(.r)) {
          .o$RATE <- 0
        }
        if ("DUR" %in% names(.r)) {
          .o$DUR <- 0
        }
        rbind(.r, .o)
      })
    )
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .ctl <- function(adj, it = 0L, sigdig = 8) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = sigdig,
      maxOuterIterations = it,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
    )
  }
  .fit <- function(mod, dat, adj, ...) suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, ...))))
  .check <- function(mod, dat, etaTol = 1e-6) {
    .f0 <- .fit(mod, dat, FALSE)
    .f1 <- .fit(mod, dat, TRUE)
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.f1)
    expect_false(is.null(.g1))
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-7)
    expect_equal(as.matrix(.f1$etaMat), as.matrix(.f0$etaMat), tolerance = etaTol, ignore_attr = TRUE)
    .f1
  }

  test_that("an eta in the bioavailability, the lag and both is served by the adjoint", {
    .skipDisc()
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1")
    .mL <- .pk("alag(depot) <- exp(tlag + eta.lag)", "tlag <- -1", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.lag ~ 0.1")
    .mB <- .pk(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f))); alag(depot) <- exp(tlag + eta.lag)",
      "tf <- 0.4; tlag <- -1",
      "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1; eta.lag ~ 0.1"
    )
    .check(.mF, .sim(.mF))
    .check(.mL, .sim(.mL))
    .check(.mB, .sim(.mB))
  })

  test_that("a lag eta when the model text shares a factor that holds the dosed state", {
    .skipDisc()
    # an eta in ka: ka * depot is read by both states and their sensitivities, so the shared writer names it
    .mA <- function() {
      ini({
        tka <- 0.3; tcl <- -1; tv <- 1.5; tlag <- -1; add.sd <- 0.2; prop.sd <- 0.1
        eta.ka ~ 0.2; eta.cl ~ 0.1; eta.v ~ 0.08; eta.lag ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        alag(depot) <- exp(tlag + eta.lag)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .check(.mA, .sim(.mA))
    # one compartment: cl / v * center is in the state's and in its sensitivities' right-hand sides
    .mI <- function() {
      ini({ tcl <- -1; tv <- 1.5; tlag <- -1; eta.cl ~ 0.1; eta.v ~ 0.08; eta.lag ~ 0.1; add.sd <- 0.2; prop.sd <- 0.1 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        alag(center) <- exp(tlag + eta.lag)
        d/dt(center) <- -cl / v * center
        cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .check(.mI, .sim(.mI, dcmt = "center"), etaTol = 1e-4) # (one subject's modes agree to 1e-5)
    # bioavailability, and a modeled rate and duration of an infusion (their jumps differentiate the same lines)
    .shared <- function(dose, ini, eta) {
      .src <- c(
        sprintf("ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; %s; add.sd <- 0.2; prop.sd <- 0.1", ini),
        sprintf("  eta.ka ~ 0.2; eta.cl ~ 0.1; eta.v ~ 0.08; %s })", eta),
        "model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
        sprintf("  %s", dose),
        "  d/dt(depot) <- -ka * depot",
        "  d/dt(center) <- ka * depot - cl / v * center",
        "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
      )
      eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
    }
    .mF <- .shared("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", "eta.f ~ 0.1")
    .check(.mF, .sim(.mF))
    .mR <- .shared("rate(center) <- exp(tr + eta.r)", "tr <- 3.5", "eta.r ~ 0.1")
    .check(.mR, .sim(.mR, dcmt = "center", dose = rxode2::et(amt = 100, cmt = "center", rate = -1)))
    .mD <- .shared("dur(center) <- exp(td + eta.d)", "td <- 1", "eta.d ~ 0.1")
    .check(.mD, .sim(.mD, dcmt = "center", dose = rxode2::et(amt = 100, cmt = "center", rate = -2)))
  })

  test_that("a repeated bolus and an infusion of a data duration", {
    .skipDisc()
    .mB <- .pk(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f))); alag(depot) <- exp(tlag + eta.lag)",
      "tf <- 0.4; tlag <- -1",
      "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1; eta.lag ~ 0.1"
    )
    .check(
      .mB,
      .sim(
        .mB,
        dose = rxode2::et(amt = 100, cmt = "depot", ii = 8, addl = 2),
        tobs = c(0.25, 1, 2, 4, 8, 9, 12, 16, 20, 30)
      )
    )
    .mI <- function() {
      ini({ tcl <- -1; tv <- 1.5; tf <- -0.2; eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1; add.sd <- 0.2; prop.sd <- 0.1 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(center) <- -cl / v * center
        f(center) <- exp(tf + eta.f)
        cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .d <- .sim(.mI, dcmt = "center", dose = rxode2::et(amt = 100, cmt = "center", dur = 2))
    .check(.mI, .d)
  })

  test_that("a fit with an eta in the bioavailability and lag converges the same way", {
    .skipDisc()
    .mB <- .pk(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f))); alag(depot) <- exp(tlag + eta.lag)",
      "tf <- 0.4; tlag <- -1",
      "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1; eta.lag ~ 0.1"
    )
    .d <- .sim(.mB, n = 10L)
    .f0 <- .fit(.mB, .d, FALSE, it = 100L, sigdig = 3)
    .f1 <- .fit(.mB, .d, TRUE, it = 100L, sigdig = 3)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 5e-3)
  })

  test_that("steady state, a rate infusion and a mixed record set with such an eta are declined and named", {
    .skipDisc()
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1")
    .d <- .sim(.mF)
    .d$SS <- 0L
    .d$II <- 0
    .d$RATE <- ifelse(.d$EVID == 1L, 50, 0) # (a steady-state infusion stays declined whatever the engine reports)
    .d$SS[.d$EVID == 1L] <- 1L
    .d$II[.d$EVID == 1L] <- 24
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.mF, .d, "focei", .ctl(TRUE))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(
      sum(grepl("adjointGrad: a steady-state dose with an eta in a bioavailability or lag is not covered", .msg)),
      1L
    )
    expect_equal(.f$env$nAdjSeeded, 0L)
  })

  # a bolus into depot at 0 and an infusion (rate `rate`) into center at 12; the residual draws are threefry's
  .simMixed <- function(mod, rate = 50, ss = 0L, n = 8L, dur = 0) {
    .ev <- data.frame(
      TIME = c(0, 12),
      EVID = 1L,
      AMT = 100,
      CMT = c("depot", "center"),
      RATE = c(0, rate),
      DUR = c(0, dur),
      SS = ss,
      II = if (ss) 24 else 0
    )
    .obs <- data.frame(
      TIME = c(0.5, 1, 2, 4, 8, 13, 14, 16, 20, 30),
      EVID = 0L,
      AMT = 0,
      CMT = "center",
      RATE = 0,
      DUR = 0
    )
    .obs$SS <- 0L
    .obs$II <- 0
    .d <- do.call(rbind, lapply(seq_len(n), function(.i) cbind(ID = .i, rbind(.ev, .obs), DV = NA_real_)))
    .cp <- rxode2::rxWithSeed(5, {
      .s <- suppressWarnings(suppressMessages(rxode2::rxSolve(mod, .d, returnType = "data.frame", addDosing = FALSE)))
      .s$cp + rxode2::rxnorm(0, 0.2, nrow(.s))
    })
    .d$DV[.d$EVID == 0L] <- pmax(.cp, 1e-3)
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }

  # the adjoint gradient in `th` against Richardson differences of the re-converged objective
  .checkFd <- function(mod, dat, th, ...) {
    .f <- .check(mod, dat, ...)
    .t0 <- .f$theta
    .cd <- function(hs) {
      .hh <- hs * max(abs(.t0[[th]]), 1)
      .up <- .dn <- .t0[th]
      .up[] <- .t0[[th]] + .hh
      .dn[] <- .t0[[th]] - .hh
      (nlmixr2ObjGrad(.f, theta = .up)$objective - nlmixr2ObjGrad(.f, theta = .dn)$objective) / (2 * .hh)
    }
    .g <- .foceiGradDirect(.f)[[th]]
    expect_lt(abs((4 * .cd(5e-4) - .cd(1e-3)) / 3 - .g) / abs(.g), 1e-5)
  }

  test_that("bolus and infusion records into different compartments: the eta's compartment decides", {
    .skipDisc()
    skip_if_not(.foceiAdjointDoseCaps()[["etaRateDur"]], "this rxode2 does not report the capability")
    .e3 <- function(e) paste0("eta.cl ~ 0.1; eta.v ~ 0.08; ", e, " ~ 0.1")
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", .e3("eta.f"))
    .mL <- .pk("alag(depot) <- exp(tlag + eta.lag)", "tlag <- -1", .e3("eta.lag"))
    .mR <- .pk("rate(center) <- exp(trate + eta.r)", "trate <- 3", .e3("eta.r"))
    .mC <- .pk("f(center) <- exp(tf + eta.f)", "tf <- -0.2", .e3("eta.f"))
    .checkFd(.mF, .simMixed(.mF), "tf")
    .checkFd(.mL, .simMixed(.mL), "tlag")
    .checkFd(.mR, .simMixed(.mR, rate = -1), "trate")
    if (.foceiAdjointDoseCaps()[["etaFixedRateF"]]) {
      .checkFd(.mC, .simMixed(.mC), "tf")
    }
    .checkFd(.mC, .simMixed(.mC, rate = 0, dur = 2), "tf")
    # an eta in f() of the bolus compartment next to a modeled-rate infusion into the other
    .mFr <- .pk(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f))); rate(center) <- exp(trate)",
      "tf <- 0.4; trate <- 3",
      .e3("eta.f")
    )
    .checkFd(.mFr, .simMixed(.mFr, rate = -1), "tf")
    .checkFd(.mF, .simMixed(.mF, rate = 0, dur = 2), "tf")
    .checkFd(.mL, .simMixed(.mL, rate = 0, dur = 2), "tlag")
    # an eta in f() or alag() of depot next to a modeled-rate or modeled-duration infusion into center
    .mFd <- .pk(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f))); dur(center) <- exp(tdur)",
      "tf <- 0.4; tdur <- 0.5",
      .e3("eta.f")
    )
    .checkFd(.mFd, .simMixed(.mFd, rate = -2), "tf")
    .mLr <- .pk(
      "alag(depot) <- exp(tlag + eta.lag); rate(center) <- exp(trate)",
      "tlag <- -1; trate <- 3",
      .e3("eta.lag")
    )
    .checkFd(.mLr, .simMixed(.mLr, rate = -1), "tlag")
    .mLd <- .pk(
      "alag(depot) <- exp(tlag + eta.lag); dur(center) <- exp(tdur)",
      "tlag <- -1; tdur <- 0.5",
      .e3("eta.lag")
    )
    .checkFd(.mLd, .simMixed(.mLd, rate = -2), "tlag")
    if (.foceiAdjointDoseCaps()[["etaFRateDur"]]) {
      .mCr <- .pk("f(center) <- exp(tf + eta.f); rate(center) <- exp(trate)", "tf <- -0.2; trate <- 3", .e3("eta.f"))
      .checkFd(.mCr, .simMixed(.mCr, rate = -1), "tf")
    }
    # the same dose kinds in swapped compartments (a bolus into center, the infusion into depot): its own expansion,
    # not the cached one of the data above
    .dS <- .simMixed(.mF)
    .dS$CMT[.dS$EVID == 1L] <- ifelse(.dS$CMT[.dS$EVID == 1L] == "depot", "center", "depot")
    # (an infusion into depot: the inner modes agree to where the inner optimizer stops, 2e-6, as with a tight epsilon)
    .checkFd(.mF, .dS, "tf", etaTol = 1e-5)
    # classic EVIDs: the compartment from their digits (depot 1, center 2), the 2 h infusion as start and stop records
    .dc <- .simMixed(.mF)
    .st <- .dc[.dc$EVID == 1L & .dc$CMT == "center", ]
    .st$EVID <- 10201L
    .st$AMT <- 50
    .sp <- .st
    .sp$TIME <- .sp$TIME + 2
    .sp$AMT <- -50
    .dc$EVID[.dc$EVID == 1L & .dc$CMT == "depot"] <- 101L
    .dc <- rbind(.dc[!(.dc$EVID == 1L & .dc$CMT == "center"), ], .st, .sp)
    .dc <- .dc[order(.dc$ID, .dc$TIME, -.dc$EVID), setdiff(names(.dc), c("CMT", "RATE", "DUR", "SS", "II"))]
    .checkFd(.mF, .dc, "tf")
    .mD <- .pk("dur(center) <- exp(tdur + eta.d)", "tdur <- 0.5", .e3("eta.d"))
    .checkFd(.mD, .simMixed(.mD, rate = -2), "tdur")
    if (all(.foceiAdjointDoseCaps()[c("etaLagInf", "etaLagInfRetrans")])) {
      .mLc <- .pk("alag(center) <- exp(tlag + eta.lag)", "tlag <- -1", .e3("eta.lag"))
      .checkFd(.mLc, .simMixed(.mLc), "tlag")
    }
    # numeric compartments of a model whose states are numbered center first
    .mN <- function() {
      ini({
        tka <- 0.3
        tcl <- -1
        tv <- 1.5
        tf <- 0.4
        eta.cl ~ 0.1
        eta.v ~ 0.08
        eta.f ~ 0.1
        add.sd <- 0.2
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(depot) <- -ka * depot
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .dN <- .simMixed(.mN)
    .dN$CMT <- ifelse(.dN$CMT == "depot", 2L, 1L)
    .checkFd(.mN, .dN, "tf")
    .declined <- function(dat, why) {
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(.mF, dat, "focei", .ctl(TRUE))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(sum(grepl(why, .msg, fixed = TRUE)), 1L, info = why)
      expect_equal(.f$env$nAdjSeeded, 0L, info = why)
    }
    .both <- "both bolus and infusion records into a compartment with an eta in its bioavailability or lag"
    # with steady state the other compartment's infusion counts
    .declined(.simMixed(.mF, ss = 1L), "a steady-state dose with an eta in a bioavailability or lag is not covered")
    # an infusion into the eta's own compartment next to its bolus
    .d <- .simMixed(.mF)
    .d$CMT[.d$EVID == 1L & .d$TIME == 12] <- "depot"
    .declined(.d, .both)
    # an eta in rate() of a compartment the data gives a fixed rate: rate() is inert there
    .fx <- "an eta in a modeled rate or duration with a fixed rate or duration in the data is not covered"
    .declinedR <- function(dat, mod = .mR, why = .fx) {
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(TRUE))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(sum(grepl(why, .msg, fixed = TRUE)), 1L)
      expect_equal(.f$env$nAdjSeeded, 0L)
    }
    .d <- .simMixed(.mR)
    .declinedR(.d)
    .declinedR(.d[!(.d$EVID == 1L & .d$CMT == "depot"), ])
    .declinedR(.simMixed(.mD), .mD)
    # a fixed-rate infusion into depot next to the modeled rate into center is served; the same kinds swapped (the
    # fixed rate into center) are declined, not served from the first data's cached expansion
    .mR2 <- .pk(
      "rate(depot) <- exp(trd); rate(center) <- exp(trate + eta.r)",
      "trd <- 3.5; trate <- 3",
      .e3("eta.r")
    )
    .dA <- .simMixed(.mR2, rate = -1)
    .dA$RATE[.dA$EVID == 1L & .dA$TIME == 0] <- 50
    .checkFd(.mR2, .dA, "trate")
    .dB <- .dA
    .dB$CMT[.dB$EVID == 1L] <- ifelse(.dB$CMT[.dB$EVID == 1L] == "depot", "center", "depot")
    .declinedR(.dB, .mR2)
    # an eta in rate() of a compartment that gets only boluses: rate() is inert and rxode2 adds no jump, served
    .dB <- .simMixed(.mR, rate = 0)
    .dB$CMT[.dB$EVID == 1L] <- "center"
    .check(.mR, .dB)
    # an eta in rate() of a compartment whose doses use the modeled duration
    .mDR <- .pk("rate(center) <- exp(trate + eta.r); dur(center) <- exp(tdur)", "trate <- 3; tdur <- 0.5", .e3("eta.r"))
    .declinedR(
      .simMixed(.mDR, rate = -2),
      .mDR,
      "an eta in rate() with modeled-duration doses, or in dur() with modeled-rate doses, is not covered"
    )
    # an eta in dur() of a compartment whose doses use the modeled rate
    .mRD <- .pk("rate(center) <- exp(trate); dur(center) <- exp(tdur + eta.d)", "trate <- 3; tdur <- 0.5", .e3("eta.d"))
    .declinedR(
      .simMixed(.mRD, rate = -1),
      .mRD,
      "an eta in rate() with modeled-duration doses, or in dur() with modeled-rate doses, is not covered"
    )
    # a dose without a compartment counts for every compartment
    .d <- .simMixed(.mF)
    .d$CMT[.d$EVID == 1L & .d$TIME == 12] <- NA
    .declined(.d, .both)
  })

  test_that("a steady-state bolus with an eta in the bioavailability is covered with rxode2's etaDoseSs, declined and named without", {
    .skipDisc()
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1")
    .d <- .sim(.mF)
    .d$SS <- ifelse(.d$EVID == 1L, 1L, 0L)
    .d$II <- ifelse(.d$EVID == 1L, 24, 0)
    if (.foceiAdjointDoseCaps()[["etaDoseSs"]]) {
      .check(.mF, .d)
    } else {
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(.mF, .d, "focei", .ctl(TRUE))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(sum(grepl("a steady-state dose with an eta in a bioavailability or lag is not covered", .msg)), 1L)
      expect_equal(.f$env$nAdjSeeded, 0L)
    }
  })
})
