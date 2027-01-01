nmTest({
  # adjointGrad = TRUE with an eta in f() or alag() of an infusion, behind the capability names rxode2's
  # .rxAdjointDoseFixes() reports (etaFixedRateF, etaFRateDur, etaLagInf).  Each served case: the adjoint gradient equals
  # the forward analytic one (solver 1e-10, sigdig 12) with the adjoint model the pool and as a peer of the exact-Hessian
  # pool (innerHessian = "conditional"), 1 and 4 threads identical, and the forward gradient equals Richardson differences
  # of the re-converged objective.  An eta in the lag of an infusion and an eta in f() next to another in the rate or duration are served
  # whichever model sizes the pool.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(!is.null(.nmRxFun(".rxAdjointDoseTangents")), "this rxode2 does not jump the tangents at a dose")
    .h <- system.file("include", "rxode2ptr.h", package = "rxode2")
    skip_if_not(
      nzchar(.h) && any(grepl("ind_solve_peer", readLines(.h, warn = FALSE), fixed = TRUE)),
      "this rxode2 has no peer solve (ind_solve_peer)"
    )
  }
  .mod <- function(dose, th, eta) {
    .v <- c(tcl = -1, tv = 1.5, th)
    .src <- c(
      sprintf(
        "ini({ %s })",
        paste(c(sprintf("%s <- %.15g", names(.v), .v), eta, "add.sd <- 0.2", "prop.sd <- 0.1"), collapse = "; ")
      ),
      "model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      sprintf("  %s", dose),
      "  d/dt(center) <- -cl / v * center",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  # (seed 5 puts the converged stop of one subject's modeled-rate infusion exactly at the observation time 2: the objective has a
  # kink there, the adjoint and forward gradients take one side of it and Richardson differences straddle it, 1.4 % .. 9 % off; the
  # modeled rate or duration cases of a steady-state infusion use seed 1)
  .sim <- function(mod, ev, n = 8L, tobs = c(0.25, 0.5, 1, 2, 4, 8, 11, 13, 20, 26, 30), seed = 5L) {
    set.seed(seed)
    .ev2 <- rxode2::et(ev, tobs, cmt = "center")
    .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
      mod,
      .ev2,
      nSub = n,
      returnType = "data.frame"
    ))))
    .idc <- if ("sim.id" %in% names(.s)) "sim.id" else "id"
    .e <- as.data.frame(ev)
    .e <- .e[.e$evid != 0, , drop = FALSE]
    .d <- do.call(
      rbind,
      lapply(seq_len(n), function(.i) {
        .si <- .s[.s[[.idc]] == .i, , drop = FALSE]
        .r <- data.frame(ID = .i, TIME = .e$time, EVID = 1L, AMT = .e$amt, CMT = "center", DV = NA_real_)
        for (.n in c("rate", "dur", "ii", "ss", "addl")) {
          if (.n %in% names(.e)) .r[[toupper(.n)]] <- .e[[.n]]
        }
        .o <- data.frame(
          ID = .i,
          TIME = .si$time,
          EVID = 0L,
          AMT = 0,
          CMT = "center",
          DV = pmax(.si$cp + stats::rnorm(nrow(.si), 0, 0.2), 1e-3)
        )
        for (.n in setdiff(names(.r), names(.o))) {
          .o[[.n]] <- 0
        }
        rbind(.r[, names(.o)], .o)
      })
    )
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .fit <- function(mod, dat, adj, hess = "focei", cores = 1L) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        mod,
        dat,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adj,
          innerHessian = hess,
          outerOpt = "nlminb",
          sigdig = 12,
          maxOuterIterations = 0L,
          maxInnerIterations = 500L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = cores)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(f = .f, msg = .msg)
  }
  # Richardson differences of the re-converged objective in one theta
  .richardson <- function(fit, th) {
    .t0 <- fit$theta
    .cd <- function(hs) {
      .hh <- hs * max(abs(.t0[[th]]), 1)
      .up <- .dn <- .t0[th]
      .up[] <- .t0[[th]] + .hh
      .dn[] <- .t0[[th]] - .hh
      (nlmixr2ObjGrad(fit, theta = .up)$objective - nlmixr2ObjGrad(fit, theta = .dn)$objective) / (2 * .hh)
    }
    (4 * .cd(5e-4) - .cd(1e-3)) / 3
  }
  .e0 <- "eta.cl ~ 0.1; eta.v ~ 0.08"
  .ev <- function(...) rxode2::et(amt = 100, cmt = "center", ...)
  # mayRestart: a subject whose modeled infusion is as long as the interval (or longer) at its mode is refused by rxode2
  # (no term for the overlapping infusions); the fit then starts again on the forward gradient, never on a finite
  # difference of that subject
  .served <- function(mod, dat, hess, rich = NULL, mayRestart = FALSE) {
    .f0 <- .fit(mod, dat, FALSE, hess)$f
    .r1 <- .fit(mod, dat, TRUE, hess)
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.r1$f)
    if (mayRestart && isTRUE(.r1$f$env$nAdjSeeded == 0)) {
      expect_equal(sum(grepl("adjointGrad: rxode2 declined", .r1$msg, fixed = TRUE)), 1L)
    } else {
      expect_gt(.r1$f$env$nAdjSeeded, 0L)
    }
    expect_false(any(grepl("not covered", .r1$msg)))
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    if (!is.null(rich)) {
      expect_lt(abs(.richardson(.f0, rich) - .g0[[rich]]) / abs(.g0[[rich]]), 1e-6)
    }
    expect_identical(.foceiGradDirect(.fit(mod, dat, TRUE, hess, 4L)$f), .g1)
    invisible(.r1)
  }
  .declined <- function(mod, dat, why, hess = "focei") {
    .r <- .fit(mod, dat, TRUE, hess)
    expect_equal(sum(grepl(paste0("adjointGrad: ", why), .r$msg, fixed = TRUE)), 1L, info = why)
    expect_equal(.r$f$env$nAdjSeeded, 0L, info = why)
  }
  # an eta in a modeled rate or duration with steady-state doses: served only with all of these (SS = 2 also with the last)
  .ssRateDurCaps <- function(ss2 = FALSE) {
    all(.foceiAdjointDoseCaps()[c("etaRateDurSs", "ssInfusionThreads", if (ss2) "etaRateDurSs2")])
  }
  .ssDecline <- "an eta in a modeled rate or duration with steady-state doses is not covered"
  .cases <- function() {
    .eF <- paste0(.e0, "; eta.f ~ 0.1")
    list(
      fixF = list(.mod("f(center) <- exp(tf + eta.f)", c(tf = -0.2), .eF), .ev(rate = 40), "tf", "etaFixedRateF"),
      fixDurF = list(.mod("f(center) <- exp(tf + eta.f)", c(tf = -0.2), .eF), .ev(dur = 2), "tf", NULL),
      mRateF = list(
        .mod("f(center) <- exp(tf + eta.f); rate(center) <- exp(trate)", c(tf = -0.2, trate = log(40)), .eF),
        .ev(rate = -1),
        "tf",
        "etaFRateDur"
      ),
      mDurF = list(
        .mod("f(center) <- exp(tf + eta.f); dur(center) <- exp(tdur)", c(tf = -0.2, tdur = -2), .eF),
        .ev(rate = -2),
        "tf",
        "etaFRateDur"
      )
    )
  }

  test_that("an eta in f() of a fixed-rate, fixed-duration, modeled-rate and modeled-duration infusion, the adjoint model the pool", {
    .skipDisc()
    for (.c in .cases()) {
      if (!is.null(.c[[4]])) {
        skip_if_not(.foceiAdjointDoseCaps()[[.c[[4]]]], "this rxode2 does not report the capability")
      }
      .served(.c[[1]], .sim(.c[[1]], .c[[2]]), "focei", .c[[3]])
    }
  })

  test_that("the same, the adjoint model a peer of the exact-Hessian pool", {
    .skipDisc()
    for (.c in .cases()) {
      if (!is.null(.c[[4]])) {
        skip_if_not(.foceiAdjointDoseCaps()[[.c[[4]]]], "this rxode2 does not report the capability")
      }
      .served(.c[[1]], .sim(.c[[1]], .c[[2]]), "conditional", .c[[3]])
    }
  })

  test_that("an eta in f() and another in the rate or duration of an infusion, the adjoint model the pool and a peer", {
    .skipDisc()
    skip_if_not(.foceiAdjointDoseCaps()[["etaFRateDur"]], "this rxode2 does not report the capability")
    skip_if_not(.foceiAdjointDoseCaps()[["etaFRateDurTied"]], "this rxode2 does not report the capability")
    .mS <- .mod(
      "f(center) <- exp(tf + eta.f); rate(center) <- exp(trate + eta.r)",
      c(tf = -0.2, trate = log(40)),
      paste0(.e0, "; eta.f ~ 0.1; eta.r ~ 0.1")
    )
    .d <- .sim(.mS, .ev(rate = -1))
    .served(.mS, .d, "focei", "tf")
    .served(.mS, .d, "conditional", "tf")
  })

  test_that("an eta in the lag of a fixed infusion, the adjoint model the pool and a peer", {
    .skipDisc()
    skip_if_not(.foceiAdjointDoseCaps()[["etaLagInf"]], "this rxode2 does not report the capability")
    skip_if_not(.foceiAdjointDoseCaps()[["etaLagInfRetrans"]], "this rxode2 does not report the capability")
    .mL <- .mod("alag(center) <- exp(tlag + eta.lag)", c(tlag = -1), paste0(.e0, "; eta.lag ~ 0.1"))
    for (.e in list(.ev(dur = 2), .ev(rate = 40, ii = 8, addl = 1))) {
      .d <- .sim(.mL, .e)
      .served(.mL, .d, "conditional", "tlag")
      .served(.mL, .d, "focei", "tlag")
    }
  })

  test_that("a lag with an eta and a modeled rate, and a steady-state infusion with an eta in f(), stay declined and named", {
    .skipDisc()
    .mL <- .mod(
      "alag(center) <- exp(tlag + eta.lag); rate(center) <- exp(trate)",
      c(tlag = -1, trate = log(40)),
      paste0(.e0, "; eta.lag ~ 0.1")
    )
    .declined(.mL, .sim(.mL, .ev(rate = -1)), "a lag with a modeled rate or duration of an infusion is not covered")
    .mF <- .mod("f(center) <- exp(tf + eta.f)", c(tf = -0.2), paste0(.e0, "; eta.f ~ 0.1"))
    .declined(
      .mF,
      .sim(.mF, .ev(rate = 40, ii = 12, ss = 1)),
      "a steady-state dose with an eta in a bioavailability or lag is not covered"
    )
  })

  test_that("an eta in a modeled rate() or dur() of a steady-state infusion: served, 1 and 4 threads identical", {
    .skipDisc()
    .mR <- .mod("rate(center) <- exp(trate + eta.r)", c(trate = log(40)), paste0(.e0, "; eta.r ~ 0.1"))
    if (!.ssRateDurCaps()) {
      .declined(.mR, .sim(.mR, .ev(rate = -1, ii = 12, ss = 1), seed = 1L), .ssDecline)
      return()
    }
    .mD <- .mod("dur(center) <- exp(tdur + eta.d)", c(tdur = -2), paste0(.e0, "; eta.d ~ 0.1"))
    # (Richardson differences in tcl for the duration: its own gradient, 1e-2, is below their noise)
    for (.h in c("focei", "conditional")) {
      .served(.mR, .sim(.mR, .ev(rate = -1, ii = 12, ss = 1), seed = 1L), .h, "trate")
      .served(.mD, .sim(.mD, .ev(rate = -2, ii = 12, ss = 1), seed = 1L), .h, "tcl")
    }
    .served(.mR, .sim(.mR, .ev(rate = -1, ii = 12, ss = 1, addl = 2), seed = 1L), "focei", "trate")
    # the forward gradient alone is the same on 1 and 4 threads
    .d <- .sim(.mR, .ev(rate = -1, ii = 12, ss = 1), seed = 1L)
    expect_identical(
      .foceiGradDirect(.fit(.mR, .d, FALSE, "focei", 4L)$f),
      .foceiGradDirect(.fit(.mR, .d, FALSE, "focei", 1L)$f)
    )
  })

  # SS = 2 superposes the steady-state regimen on the state the earlier doses left, so a record of its own needs an earlier dose
  # (alone it equals SS = 1).  The observation times keep every infusion stop (about 1 to 2 h after a dose) away from them: a stop
  # exactly at an observation is a kink of the objective that Richardson differences straddle.
  test_that("an eta in the modeled rate or duration of an SS = 2 infusion, and SS = 1 with SS = 2 in one data set: served", {
    .skipDisc()
    .mR <- .mod("rate(center) <- exp(trate + eta.r)", c(trate = log(40)), paste0(.e0, "; eta.r ~ 0.1"))
    if (!.ssRateDurCaps(TRUE)) {
      .declined(
        .mR,
        .sim(
          .mR,
          rxode2::et(amt = 60, cmt = "center", rate = -1) |>
            rxode2::et(amt = 100, time = 6, cmt = "center", rate = -1, ii = 12, ss = 2),
          tobs = c(1, 3, 7, 10, 14, 24),
          seed = 1L
        ),
        .ssDecline
      )
      return()
    }
    .mD <- .mod("dur(center) <- exp(tdur + eta.d)", c(tdur = 0.2), paste0(.e0, "; eta.d ~ 0.1"))
    .t2 <- c(1, 3, 6.4, 7, 8, 10, 14, 17, 19, 24, 30, 40)
    .tw <- c(0.5, 2, 5, 11, 20, 30, 37, 38.5, 41, 45, 52, 60)
    # the modeled duration is about 0.7 to 2 h over the subjects: no observation that long after a dose
    .t2d <- c(0.4, 3, 6.4, 9, 10, 14, 17, 19, 24, 30, 40)
    .twd <- c(0.4, 3, 5, 11, 20, 30, 36.4, 39, 41, 45, 52, 60)
    .ev2 <- function(r, ...) {
      rxode2::et(amt = 60, cmt = "center", rate = r) |>
        rxode2::et(amt = 100, time = 6, cmt = "center", rate = r, ii = 12, ...)
    }
    .evw <- function(r) {
      rxode2::et(amt = 100, cmt = "center", rate = r, ii = 12, ss = 1) |>
        rxode2::et(amt = 100, time = 36, cmt = "center", rate = r, ii = 12, ss = 2)
    }
    for (.h in c("focei", "conditional")) {
      .served(.mR, .sim(.mR, .ev2(-1, ss = 2), tobs = .t2, seed = 1L), .h, "trate")
      # ("conditional": the inner mode of subject 2 has a duration of 45 h, longer than ii)
      .served(.mD, .sim(.mD, .ev2(-2, ss = 2), tobs = .t2d, seed = 1L), .h, "tcl", mayRestart = .h == "conditional")
    }
    .served(.mR, .sim(.mR, .ev2(-1, ss = 2, addl = 2), tobs = .t2, seed = 1L), "focei", "trate")
    .served(.mR, .sim(.mR, .evw(-1), tobs = .tw, seed = 1L), "focei", "trate")
    .served(.mR, .sim(.mR, .evw(-1), tobs = .tw, seed = 1L), "conditional", "trate")
    .served(.mD, .sim(.mD, .evw(-2), tobs = .twd, seed = 1L), "focei", "tcl")
  })

  test_that("an older rxode2 (no capability) declines each of these cases, from the dose lines and the data", {
    .k <- function(dose, d, ss = FALSE, hess = "focei") {
      .foceiAdjointDoseKind(list(dose = d, ss = ss, anySs = ss, hess = hess), dose)
    }
    .none <- function() {
      c(
        etaDoseSs = FALSE,
        etaLagInf = FALSE,
        etaFixedRateF = FALSE,
        etaFRateDur = FALSE,
        etaRateDurSs = FALSE,
        etaRateDurSs2 = FALSE,
        ssInfusionThreads = FALSE,
        etaLagInfRetrans = FALSE,
        etaFRateDurTied = FALSE
      )
    }
    .all <- function() {
      c(
        etaDoseSs = TRUE,
        etaLagInf = TRUE,
        etaFixedRateF = TRUE,
        etaFRateDur = TRUE,
        etaRateDurSs = TRUE,
        etaRateDurSs2 = TRUE,
        ssInfusionThreads = TRUE,
        etaLagInfRetrans = TRUE,
        etaFRateDurTied = TRUE
      )
    }
    .fix <- list(bolus = FALSE, infDur = FALSE, infRate = TRUE, infFixed = TRUE, infModel = FALSE)
    .mod1 <- list(bolus = FALSE, infDur = FALSE, infRate = TRUE, infFixed = FALSE, infModel = TRUE)
    .dur <- list(bolus = FALSE, infDur = TRUE, infRate = FALSE, infFixed = FALSE, infModel = FALSE)
    .fF <- "f(center) <- exp(tf + ETA[3])"
    .lg <- "alag(center) <- exp(tl + ETA[3])"
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = .none)
    expect_match(.k(.fF, .fix), "fixed-rate infusion is not covered")
    expect_match(
      .k(c(.fF, "rate(center) <- exp(a)"), .mod1),
      "modeled-rate or modeled-duration infusion is not covered"
    )
    expect_match(.k(.lg, .dur), "lag of an infusion is not covered")
    expect_identical(.k(.fF, .dur), "infusion")
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = .all)
    expect_identical(.k(.fF, .fix), "infusion")
    expect_identical(.k(c(.fF, "rate(center) <- exp(a)"), .mod1), "infusion")
    expect_identical(.k(.lg, .dur), "infusion")
    expect_identical(.k(c(.fF, "rate(center) <- exp(a + ETA[4])"), .mod1), "infusion")
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = function() {
      .a <- .all()
      .a[c("etaLagInfRetrans", "etaFRateDurTied")] <- FALSE
      .a
    })
    expect_match(.k(.lg, .dur), "lag of an infusion is not covered")
    expect_match(.k(c(.fF, "rate(center) <- exp(a + ETA[4])"), .mod1), "bioavailability and another")
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = .all)
    expect_match(.k(.fF, .fix, ss = TRUE), "steady-state dose with an eta")
    expect_identical(.k("rate(center) <- exp(a + ETA[3])", .mod1, ss = TRUE), "infusion")
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = .none)
    expect_match(
      .k("rate(center) <- exp(a + ETA[3])", .mod1, ss = TRUE),
      "modeled rate or duration with steady-state doses is not covered"
    )
    # without ssInfusionThreads the steady-state solve of such a model depends on the thread count: declined whatever else is reported
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = function() {
      .a <- .all()
      .a[["ssInfusionThreads"]] <- FALSE
      .a
    })
    expect_match(
      .k("rate(center) <- exp(a + ETA[3])", .mod1, ss = TRUE),
      "modeled rate or duration with steady-state doses is not covered"
    )
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = .all)
    .kk <- function(...) {
      .foceiAdjointDoseKind(
        list(dose = .mod1, ss = TRUE, anySs = TRUE, hess = "focei", ...),
        "rate(center) <- exp(a + ETA[3])"
      )
    }
    expect_identical(.kk(anySs2 = TRUE), "infusion")
    # SS = 2 doses need etaRateDurSs2 as well
    testthat::local_mocked_bindings(.foceiAdjointDoseCaps = function() {
      .a <- .all()
      .a[["etaRateDurSs2"]] <- FALSE
      .a
    })
    expect_identical(.kk(), "infusion")
    expect_match(.kk(anySs2 = TRUE), "modeled rate or duration with steady-state doses is not covered")
    expect_match(.k(.fF, modifyList(.fix, list(bolus = TRUE))), "both bolus and infusion")
    # rate() / dur() with an eta is inert for a fixed-rate or data-duration infusion
    .why <- "modeled rate or duration with a fixed rate or duration in the data"
    expect_match(.k("rate(center) <- exp(a + ETA[3])", .fix), .why)
    expect_match(.k("dur(center) <- exp(a + ETA[3])", .dur), .why)
    expect_match(.k("rate(center) <- exp(a + ETA[3])", .dur), .why)
    expect_match(.k("dur(center) <- exp(a + ETA[3])", .fix), .why)
    expect_match(.k(c(.fF, "rate(center) <- exp(a + ETA[4])"), .fix), .why)
    expect_identical(.k("rate(center) <- exp(a + ETA[3])", .mod1), "infusion")
  })

  test_that("an explicit nlmixr2est.adjointDoseCaps value overrides what rxode2 reports", {
    testthat::local_mocked_bindings(.nmRxFun = function(name) {
      if (name == ".rxAdjointDoseFixes") function() c(ss2 = TRUE, lagSs = TRUE) else NULL
    })
    expect_true(.foceiAdjointDoseCaps()[["ss2"]])
    withr::local_options(nlmixr2est.adjointDoseCaps = c(ss2 = FALSE, lagAddl = TRUE))
    .c <- .foceiAdjointDoseCaps()
    expect_false(.c[["ss2"]])
    expect_true(.c[["lagSs"]])
    expect_true(.c[["lagAddl"]])
  })

  test_that("an rxode2 without .rxAdjointSeeded() reads no pair events instead of erroring", {
    testthat::local_mocked_bindings(.nmRxFun = function(name) NULL)
    expect_false(.foceiHessianSweepEvents())
    .f <- .foceiHessianSweepFacts(NULL, data.frame(ID = 1, TIME = 0:1, EVID = c(101, 0), DV = c(NA, 1), AMT = c(1, 0)))
    expect_false(.f$evPairs)
  })

  # the records as the solve sees them
  .tr <- function(d) {
    .m <- function() {
      ini({
        tk <- 0.1
        add.sd <- 0.2
      })
      model({
        k <- exp(tk)
        d / dt(depot) <- -k * depot
        d / dt(center) <- k * depot - k * center
        center ~ add(add.sd)
      })
    }
    .foceiAdjointRecords(rxode2::rxode2(.m), d)
  }

  test_that("classic EVID infusions are read as infusions, not boluses", {
    .k <- function(evid, amt = 10) {
      .r <- .foceiAdjointDoseKinds(data.frame(
        ID = 1,
        TIME = c(0, 1),
        EVID = c(evid, 0),
        AMT = c(amt, 0),
        DV = c(NA, 1)
      ))
      .r[c("bolus", "infDur", "infRate", "infFixed", "infModel")]
    }
    expect_identical(
      .k(101),
      list(bolus = TRUE, infDur = FALSE, infRate = FALSE, infFixed = FALSE, infModel = FALSE)
    )
    expect_identical(
      .k(10101),
      list(bolus = FALSE, infDur = FALSE, infRate = TRUE, infFixed = TRUE, infModel = FALSE)
    )
    expect_identical(
      .k(20101),
      list(bolus = FALSE, infDur = TRUE, infRate = FALSE, infFixed = FALSE, infModel = FALSE)
    )
    for (.e in c(60101, 70101, 80101, 90101)) {
      expect_identical(
        .k(.e),
        list(bolus = FALSE, infDur = FALSE, infRate = TRUE, infFixed = FALSE, infModel = TRUE),
        info = .e
      )
    }
    expect_true(.k(10140)$infFixed)
    expect_true(.k(40101)$bolus)
    # a modeled rate (9 / 7) and a modeled duration (8 / 6), also from RATE = -1 / -2
    .km <- function(evid, rate = 0, translate = FALSE) {
      .d <- data.frame(ID = 1, TIME = c(0, 1), EVID = c(evid, 0), AMT = c(10, 0), RATE = c(rate, 0), DV = c(NA, 1))
      .r <- .foceiAdjointDoseKinds(if (translate) .tr(.d) else .d)
      c(rate = .r$infModelRate, dur = .r$infModelDur)
    }
    expect_identical(.km(90101), c(rate = TRUE, dur = FALSE))
    expect_identical(.km(70101), c(rate = TRUE, dur = FALSE))
    expect_identical(.km(80101), c(rate = FALSE, dur = TRUE))
    expect_identical(.km(60101), c(rate = FALSE, dur = TRUE))
    expect_identical(.km(1, -1, translate = TRUE), c(rate = TRUE, dur = FALSE))
    expect_identical(.km(1, -2, translate = TRUE), c(rate = FALSE, dur = TRUE))
    # a steady-state constant infusion (AMT = 0, a rate, SS = 1) is a fixed-rate infusion
    .ci <- .foceiAdjointDoseKinds(.tr(
      data.frame(ID = 1, TIME = c(0, 1), EVID = c(1, 0), AMT = 0, RATE = c(5, 0), SS = c(1, 0), II = 0, DV = c(NA, 1))
    ))
    expect_true(.ci$infFixed)
    expect_false(.ci$bolus)
  })

  test_that("the dose kinds are read over the compartment of the eta, the whole data's with steady state", {
    .st <- c("depot", "center")
    .d <- data.frame(
      ID = 1,
      TIME = c(0, 12, 13),
      EVID = c(1, 1, 0),
      AMT = c(100, 100, 0),
      CMT = c("depot", "center", "center"),
      RATE = c(0, 50, 0),
      DV = c(NA, NA, 1)
    )
    .by <- .foceiAdjointDoseKindsByCmt(.tr(.d), .st)
    expect_true(.by$depot$bolus)
    expect_false(.by$depot$infRate)
    expect_true(.by$center$infFixed)
    expect_false(.by$center$bolus)
    # compartment numbers are the model's states, in order
    .dn <- .d
    .dn$CMT <- c(1, 2, 2)
    expect_identical(.foceiAdjointDoseKindsByCmt(.tr(.dn), .st), .by)
    # a factor compartment is read by its labels; a classic EVID by its compartment digits
    .df <- .d
    .df$CMT <- factor(.df$CMT, levels = c("center", "depot"))
    expect_identical(.foceiAdjointDoseKindsByCmt(.tr(.df), .st), .by)
    .dc <- .d
    .dc$EVID <- c(101, 10201, 0)
    .dc$CMT <- NULL
    .dc$RATE <- NULL
    expect_identical(.foceiAdjointDoseKindsByCmt(.tr(.dc), .st)[c("depot", "center")], .by[c("depot", "center")])
    .facts <- function(d, ss = FALSE) {
      list(
        dose = .foceiAdjointDoseKinds(.tr(d)),
        doseCmt = .foceiAdjointDoseKindsByCmt(.tr(d), .st),
        states = .st,
        ss = ss,
        anySs = ss
      )
    }
    .fD <- "f(depot) <- 1 / (1 + exp(-(tf + ETA[3])))"
    expect_identical(.foceiAdjointDoseKind(.facts(.d), .fD), "bolus")
    .dm <- .d
    .dm$RATE[2] <- -1
    expect_identical(.foceiAdjointDoseKind(.facts(.dm), "rate(center) <- exp(a + ETA[3])"), "infusion")
    # a dose with no compartment is the solve's default one (the first state)
    .du <- .dm
    .du$CMT[1] <- NA
    expect_identical(.foceiAdjointDoseKind(.facts(.du), "rate(center) <- exp(a + ETA[3])"), "infusion")
    # an infusion into the compartment of the eta next to a bolus there: declined
    .db <- rbind(.d, transform(.d[2, ], CMT = "depot"))
    expect_match(.foceiAdjointDoseKind(.facts(.db), .fD), "both bolus and infusion")
    # steady state anywhere: the whole data's kinds
    expect_match(.foceiAdjointDoseKind(.facts(.d, ss = TRUE), .fD), "steady-state dose with an eta")
    # rate() / dur() is inert for a record that uses the other modeled one
    .mis <- "an eta in rate() with modeled-duration doses, or in dur() with modeled-rate doses"
    expect_match(.foceiAdjointDoseKind(.facts(.dm), "dur(center) <- exp(a + ETA[3])"), .mis, fixed = TRUE)
    .dd <- .dm
    .dd$RATE[2] <- -2
    expect_match(.foceiAdjointDoseKind(.facts(.dd), "rate(center) <- exp(a + ETA[3])"), .mis, fixed = TRUE)
    expect_identical(.foceiAdjointDoseKind(.facts(.dd), "dur(center) <- exp(a + ETA[3])"), "infusion")
    # classic EVIDs into center (compartment 2): a fixed rate, a modeled duration
    .dcl <- function(evid) {
      data.frame(ID = 1, TIME = c(0, 12, 13), EVID = c(101, evid, 0), AMT = c(100, 50, 0), DV = c(NA, NA, 1))
    }
    expect_match(
      .foceiAdjointDoseKind(.facts(.dcl(10201)), "rate(center) <- exp(a + ETA[3])"),
      "with a fixed rate or duration in the data"
    )
    expect_match(.foceiAdjointDoseKind(.facts(.dcl(80201)), "rate(center) <- exp(a + ETA[3])"), .mis, fixed = TRUE)
    expect_identical(.foceiAdjointDoseKind(.facts(.dcl(90201)), "rate(center) <- exp(a + ETA[3])"), "infusion")
    # whether rate() is inert is read over the eta's compartment with steady state too: a fixed rate elsewhere
    .dx <- rbind(.dm, transform(.d[2, ], CMT = "depot", TIME = 20))
    .why <- "with a fixed rate or duration in the data"
    expect_false(grepl(.why, .foceiAdjointDoseKind(.facts(.dx, ss = TRUE), "rate(center) <- exp(a + ETA[3])")))
  })

  test_that("the dose kinds follow a compartment column named YTYPE, STATE or VAR", {
    .m <- rxode2::rxode2(function() {
      ini({
        tcl <- 1
        tf <- -0.3
        eta.f ~ 0.05
        add.sd <- 0.7
      })
      model({
        d/dt(depot) <- -depot
        d/dt(central) <- depot - exp(tcl) / 30 * central
        f(central) <- exp(tf + eta.f)
        cp <- central / 30
        cp ~ add(add.sd)
      })
    })
    .d <- data.frame(ID = 1, TIME = 0:3, EVID = c(1, 0, 0, 0), AMT = c(100, 0, 0, 0), RATE = c(50, 0, 0, 0), DV = 1)
    for (.n in c("CMT", "YTYPE", "STATE", "VAR")) {
      .d2 <- .d
      .d2[[.n]] <- 2
      .f <- .foceiAdjointFacts(.m, .d2)
      expect_true(.f$doseCmt$central$infFixed, info = .n)
      expect_false(isTRUE(.f$doseCmt$depot$infFixed), info = .n)
      # a compartment turned off
      .d2$EVID[3] <- 2
      .d2[[.n]][3] <- -1
      expect_true(.foceiAdjointFacts(.m, .d2)$evBad, info = .n)
    }
  })
})
