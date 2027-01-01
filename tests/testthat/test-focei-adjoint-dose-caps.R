nmTest({
  # adjointGrad = TRUE with an eta in f() or alag() of an infusion.  Each served case: the adjoint gradient equals
  # the forward analytic one (solver 1e-10, sigdig 12) with the adjoint model the pool and as a peer of the exact-Hessian
  # pool (innerHessian = "conditional"), 1 and 4 threads identical, and the forward gradient equals Richardson differences
  # of the re-converged objective.  An eta in the lag of an infusion and an eta in f() next to another in the rate or duration are served
  # whichever model sizes the pool.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(.foceiAdjointTanJump(), "this rxode2 does not jump the adjoint's tangent states")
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
  # mayRestart: rxode2 may refuse a subject whose modeled infusion is as long as the interval (or longer) at its mode (no
  # term for the overlapping infusions); that subject then takes a finite difference, or, with many of them, the fit
  # starts again on the forward gradient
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
  .cases <- function() {
    .eF <- paste0(.e0, "; eta.f ~ 0.1")
    list(
      fixF = list(.mod("f(center) <- exp(tf + eta.f)", c(tf = -0.2), .eF), .ev(rate = 40), "tf"),
      fixDurF = list(.mod("f(center) <- exp(tf + eta.f)", c(tf = -0.2), .eF), .ev(dur = 2), "tf"),
      mRateF = list(
        .mod("f(center) <- exp(tf + eta.f); rate(center) <- exp(trate)", c(tf = -0.2, trate = log(40)), .eF),
        .ev(rate = -1),
        "tf"
      ),
      mDurF = list(
        .mod("f(center) <- exp(tf + eta.f); dur(center) <- exp(tdur)", c(tf = -0.2, tdur = -2), .eF),
        .ev(rate = -2),
        "tf"
      )
    )
  }

  test_that("an eta in f() of a fixed-rate, fixed-duration, modeled-rate and modeled-duration infusion, the adjoint model the pool", {
    .skipDisc()
    for (.c in .cases()) {
      .served(.c[[1]], .sim(.c[[1]], .c[[2]]), "focei", .c[[3]])
    }
  })

  test_that("the same, the adjoint model a peer of the exact-Hessian pool", {
    .skipDisc()
    for (.c in .cases()) {
      .served(.c[[1]], .sim(.c[[1]], .c[[2]]), "conditional", .c[[3]])
    }
  })

  test_that("an eta in f() and another in the rate or duration of an infusion, the adjoint model the pool and a peer", {
    .skipDisc()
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
    .mL <- .mod("alag(center) <- exp(tlag + eta.lag)", c(tlag = -1), paste0(.e0, "; eta.lag ~ 0.1"))
    for (.e in list(.ev(dur = 2), .ev(rate = 40, ii = 8, addl = 1))) {
      .d <- .sim(.mL, .e)
      .served(.mL, .d, "conditional", "tlag")
      .served(.mL, .d, "focei", "tlag")
    }
  })

  test_that("a steady-state infusion with an eta in f()", {
    .skipDisc()
    .mF <- .mod("f(center) <- exp(tf + eta.f)", c(tf = -0.2), paste0(.e0, "; eta.f ~ 0.1"))
    .served(.mF, .sim(.mF, .ev(rate = 40, ii = 12, ss = 1)), "focei", "tf")
  })

  test_that("an eta in a modeled rate() or dur() of a steady-state infusion: served, 1 and 4 threads identical", {
    .skipDisc()
    .mR <- .mod("rate(center) <- exp(trate + eta.r)", c(trate = log(40)), paste0(.e0, "; eta.r ~ 0.1"))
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

  test_that("an older rxode2 declines an eta in a dosing modifier, and its other dosing cases, by name", {
    .why <- function(dose, jump = FALSE, ...) {
      .foceiAdjointTable$text$dose(list(dose = dose, facts = list(jump = jump, ...)))
    }
    for (.d in c("f(center)=exp(THETA_3_+ETA_3_)", "alag(center)=ETA_1_", "rate(center)=exp(ETA_3_)")) {
      expect_match(.why(.d), "needs an rxode2 whose event jumps move the tangent states", fixed = TRUE)
      expect_null(.why(.d, TRUE))
    }
    expect_null(.why("dur(center)=THETA_3_", anySs = FALSE))
    expect_match(.why("f(center)=THETA_3_*WT", tv = "WT"), "reading time or a time-varying covariate", fixed = TRUE)
    expect_null(.why("f(center)=THETA_3_*WT"))
    # with the jump rule too: a rate or duration that moves with the clock or a covariate
    for (.d in c(
      "dur(center)=1+THETA_3_*t",
      "rate(center)=THETA_3_*WT",
      "rate(center)=THETA_3_*dosenum()",
      "dur(center)=dose0()"
    )) {
      expect_match(.why(.d, TRUE, tv = "WT"), "modeled rate or duration reading time", fixed = TRUE)
    }
    expect_null(.why("alag(center)=THETA_3_*tlast0", TRUE))
    expect_match(.foceiAdjointTable$control$events(list(facts = list(evBad = TRUE))), "replace, multiply", fixed = TRUE)
    testthat::local_mocked_bindings(.nmRxFun = function(name) function() c(ss2 = TRUE))
    expect_false(.foceiAdjointTanJump())
    expect_match(.why("dur(center)=THETA_3_", anySs = TRUE), "with steady-state doses is not covered", fixed = TRUE)
    expect_identical(.foceiAdjointEngine("liblsoda"), "liblsodaadj")
    expect_true(is.na(.foceiAdjointEngine("dop853")))
  })

  test_that("an rxode2 without .rxAdjointSeeded() reads no pair events instead of erroring", {
    testthat::local_mocked_bindings(.nmRxFun = function(name) NULL)
    expect_false(.foceiHessianSweepEvents())
    .f <- .foceiHessianSweepFacts(NULL, data.frame(ID = 1, TIME = 0:1, EVID = c(101, 0), DV = c(NA, 1), AMT = c(1, 0)))
    expect_false(.f$evPairs)
  })
})
