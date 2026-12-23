nmTest({
  # foceiControl(adjointGrad = TRUE) on the one-step solvers: the solver the user chose (rxControl(method =)) is the one
  # rxode2's discrete adjoint runs forward and backward (dop853 -> dop853s, ros4 -> ros4s, radauiia5 -> radauiia5s, liblsoda ->
  # liblsodaadj); the gradient equals the forward analytic gradient of the same method, a method without an engine says so.
  .skipM <- function(method = "dop853") {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if(is.na(.foceiAdjointEngine(method)), paste0("this rxode2 has no adjoint engine for ", method))
  }
  .adjMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .d <- nlmixr2data::theo_sd
  .ctl <- function(adj, method, iter = 0L, cores = 1L, tol = 1e-10) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = method, atol = tol, rtol = tol, cores = cores)
    )
  }
  .fit <- function(adj, method, ..., mod = .adjMod, dat = .d) {
    suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, method, ...))))
  }

  test_that("the engine of a solver comes from one table", {
    skip_on_cran()
    expect_equal(
      .foceiAdjointEngines,
      c(liblsoda = "liblsodaadj", dop853 = "dop853s", ros4 = "ros4s", radauiia5 = "radauiia5s")
    )
    expect_true(is.na(.foceiAdjointEngine("lsoda")))
    expect_true(is.na(.foceiAdjointEngine("dop853s")))
    expect_true(is.na(.foceiAdjointEngine("no-such-solver")))
  })

  test_that("the adjoint gradient is the forward gradient of the same solver, on every covered solver", {
    for (.m in c("dop853", "ros4", "radauiia5")) {
      .skipM(.m)
      .g0 <- .foceiGradDirect(.fit(FALSE, .m, tol = if (.m == "radauiia5") 1e-8 else 1e-10))
      .f1 <- .fit(TRUE, .m, tol = if (.m == "radauiia5") 1e-8 else 1e-10)
      expect_gt(.f1$env$nAdjSeeded, 0L)
      expect_equal(.foceiGradDirect(.f1), .g0, tolerance = 1e-6)
    }
  })

  test_that("the one-step solvers' gradient is the same on 1 and 4 threads", {
    for (.m in c("dop853", "ros4")) {
      .skipM(.m)
      expect_identical(
        .foceiGradDirect(.fit(TRUE, .m, cores = 1L)),
        .foceiGradDirect(.fit(TRUE, .m, cores = 4L))
      )
    }
  })

  test_that("a dop853 fit with the adjoint gradient reaches the optimum of the forward-gradient fit", {
    .skipM("dop853")
    .f1 <- .fit(TRUE, "dop853", iter = 200L)
    .f0 <- .fit(FALSE, "dop853", iter = 200L)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-5)
    expect_equal(.f1$theta, .f0$theta, tolerance = 1e-3)
  })

  test_that("a modeled lag reaches a one-step solver's gradient; a lag with steady-state doses is declined at set-up", {
    for (.m in c("dop853", "ros4")) {
      .skipM(.m)
      .lag <- function() {
        ini({
          tka <- log(1.5)
          tcl <- log(2.7)
          tv <- log(31.5)
          tlag <- log(0.3)
          eta.cl ~ 0.3
          eta.v ~ 0.1
          add.sd <- 0.7
        })
        model({
          ka <- exp(tka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          alag(depot) <- exp(tlag)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
      .dl <- .d
      .dl$EVID[.dl$EVID == 101] <- 1L
      .f1 <- .fit(TRUE, .m, mod = .lag, dat = .dl, tol = 1e-9)
      expect_gt(.f1$env$nAdjSeeded, 0L)
      expect_equal(
        .foceiGradDirect(.f1),
        .foceiGradDirect(.fit(FALSE, .m, mod = .lag, dat = .dl, tol = 1e-9)),
        tolerance = 1e-6
      )
      .dss <- .dl
      .dss$SS <- ifelse(.dss$EVID != 0, 1L, 0L)
      .dss$II <- ifelse(.dss$EVID != 0, 24, 0)
      .msg <- character(0)
      .f2 <- withCallingHandlers(
        suppressWarnings(nlmixr2(.lag, .dss, "focei", .ctl(TRUE, .m))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(sum(grepl("adjointGrad: a lag with steady-state doses is not covered", .msg)), 1L)
      expect_equal(.f2$env$nAdjSeeded, 0L)
    }
  })

  # an eta in alag() or f() of an infusion (a fixed duration or rate, a modeled rate or duration): the tangent copies of the
  # moving infusion window run on every one-step engine (the Radau reversal needs the rxode2 that reports tangentCopiesRadau)
  .infMod <- function(dose, th, eta, nl = FALSE) {
    .v <- c(tcl = -1, tv = 1.5, th)
    .src <- c(
      sprintf(
        "ini({ %s })",
        paste(c(sprintf("%s <- %.15g", names(.v), .v), eta, "add.sd <- 0.2", "prop.sd <- 0.1"), collapse = "; ")
      ),
      "model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      sprintf("  %s", dose),
      if (nl) "  d/dt(center) <- -cl / v * center / (1 + center / 50)" else "  d/dt(center) <- -cl / v * center",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  .infData <- function(mod, ev, n = 6L, tobs = c(0.25, 0.5, 1, 2, 4, 8, 11, 13, 20, 26)) {
    set.seed(5)
    .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
      mod,
      rxode2::et(ev, tobs, cmt = "center"),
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
        for (.n in c("rate", "dur", "ii", "addl")) {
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
  .infFit <- function(mod, dat, adj, method, hess, cores = 1L, tol = 1e-10) {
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
          rxControl = rxode2::rxControl(method = method, atol = tol, rtol = tol, cores = cores)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(f = .f, msg = .msg)
  }
  .infCases <- function() {
    .e0 <- "eta.cl ~ 0.1; eta.v ~ 0.08"
    .ev <- function(...) rxode2::et(amt = 100, cmt = "center", ...)
    .eF <- paste0(.e0, "; eta.f ~ 0.1")
    .eL <- paste0(.e0, "; eta.lag ~ 0.1")
    .lag <- "alag(center) <- exp(tlag + eta.lag)"
    list(
      lagDur = list(.lag, c(tlag = -1), .eL, .ev(dur = 2), "an eta in the lag of an infusion is not covered"),
      lagRateAddl = list(
        .lag,
        c(tlag = -1),
        .eL,
        .ev(rate = 40, ii = 8, addl = 1),
        "an eta in the lag of an infusion is not covered"
      ),
      fixF = list(
        "f(center) <- exp(tf + eta.f)",
        c(tf = -0.2),
        .eF,
        .ev(rate = 40),
        "an eta in the bioavailability of a fixed-rate infusion is not covered"
      ),
      mRateF = list(
        "f(center) <- exp(tf + eta.f); rate(center) <- exp(trate)",
        c(tf = -0.2, trate = log(40)),
        .eF,
        .ev(rate = -1),
        "an eta in the bioavailability of a modeled-rate or modeled-duration infusion is not covered"
      ),
      mDurF = list(
        "f(center) <- exp(tf + eta.f); dur(center) <- exp(tdur)",
        c(tf = -0.2, tdur = -2),
        .eF,
        .ev(rate = -2),
        "an eta in the bioavailability of a modeled-rate or modeled-duration infusion is not covered"
      ),
      rateFR = list(
        "f(center) <- exp(tf + eta.f); rate(center) <- exp(trate + eta.r)",
        c(tf = -0.2, trate = log(40)),
        paste0(.eF, "; eta.r ~ 0.1"),
        .ev(rate = -1, ii = 10, addl = 1),
        "an eta in the bioavailability and another in the rate or duration of an infusion is not covered"
      )
    )
  }
  test_that("an eta in the lag or f() of an infusion: the one-step adjoint gradient is the forward gradient, 1 and 4 threads identical", {
    for (.m in c("dop853", "ros4", "radauiia5")) {
      .skipM(.m)
      skip_if_not(
        .foceiAdjointDoseCaps(.foceiAdjointEngine(.m))[["etaLagInf"]],
        "this rxode2 does not report the capability"
      )
      .tol <- if (.m == "radauiia5") 1e-8 else 1e-10
      for (.nm in c(FALSE, TRUE)) {
        for (.c in .infCases()) {
          .mod <- .infMod(.c[[1]], .c[[2]], .c[[3]], nl = .nm)
          .dat <- .infData(.mod, .c[[4]])
          for (.h in c("focei", "conditional")) {
            .info <- paste(.m, if (.nm) "nonlinear" else "linear", .h, .c[[1]])
            .a <- .infFit(.mod, .dat, TRUE, .m, .h, tol = .tol)
            .f <- .infFit(.mod, .dat, FALSE, .m, .h, tol = .tol)
            expect_gt(.a$f$env$nAdjSeeded, 0L, label = .info)
            expect_false(any(grepl("not covered", .a$msg)), info = .info)
            .g0 <- .foceiGradDirect(.f$f)
            .g1 <- .foceiGradDirect(.a$f)
            expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-6, label = .info)
            if (.h == "focei" && !.nm) {
              expect_identical(
                .foceiGradDirect(.infFit(.mod, .dat, TRUE, .m, .h, cores = 4L, tol = .tol)$f),
                .g1,
                info = .info
              )
            }
          }
        }
      }
    }
  })

  test_that("an rxode2 without the Radau jump reversal declines an eta in the lag or f() of an infusion on radauiia5 only", {
    skip_on_cran()
    testthat::local_mocked_bindings(
      .nmRxFun = function(name) {
        if (identical(name, ".rxAdjointDoseFixes")) {
          function() {
            c(
              etaLagInf = TRUE,
              etaFixedRateF = TRUE,
              etaFRateDur = TRUE,
              etaLagInfRetrans = TRUE,
              etaFRateDurTied = TRUE
            )
          }
        } else {
          NULL
        }
      }
    )
    .k <- c("etaLagInf", "etaFixedRateF", "etaFRateDur")
    expect_false(any(.foceiAdjointDoseCaps("radauiia5s")[.k]))
    expect_true(all(.foceiAdjointDoseCaps("dop853s")[.k]))
    expect_true(all(.foceiAdjointDoseCaps("ros4s")[.k]))
    testthat::local_mocked_bindings(
      .nmRxFun = function(name) {
        if (identical(name, ".rxAdjointDoseFixes")) {
          function() c(etaLagInf = TRUE, etaFixedRateF = TRUE, etaFRateDur = TRUE, tangentCopiesRadau = TRUE)
        } else {
          NULL
        }
      }
    )
    expect_true(all(.foceiAdjointDoseCaps("radauiia5s")[.k]))
  })

  test_that("a steady-state infusion with a modeled duration reaches the Rosenbrock solver's gradient", {
    .skipM("ros4")
    skip_if_not(
      isTRUE(.nmRxFun(".rxAdjointDoseFixes")()[["rateDurSsStiff"]]),
      "this rxode2 does not reverse a modeled rate or duration with steady state on ros4s"
    )
    .dur <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        tdur <- log(2)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        dur(depot) <- exp(tdur)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .dss <- .d
    .dss$EVID[.dss$EVID == 101] <- 1L
    .dss$SS <- ifelse(.dss$EVID != 0, 1L, 0L)
    .dss$II <- ifelse(.dss$EVID != 0, 24, 0)
    .dss$RATE <- ifelse(.dss$EVID != 0, -2, 0)
    .f1 <- .fit(TRUE, "ros4", mod = .dur, dat = .dss, tol = 1e-9)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(
      .foceiGradDirect(.f1),
      .foceiGradDirect(.fit(FALSE, "ros4", mod = .dur, dat = .dss, tol = 1e-9)),
      tolerance = 1e-6
    )
  })

  test_that("the step control the one-step engines need is switched on for the fit and restored", {
    .skipM("dop853")
    .ctl0 <- .nmRxFun(".rxOneStepCtl")
    .before <- .ctl0()
    withr::defer(.ctl0(.before))
    for (.on in c(0L, 1L)) {
      .ctl0(.on)
      .f <- .fit(TRUE, "dop853")
      expect_identical(.ctl0(), .on)
    }
  })

  test_that("a solver without an engine is declined by name, once, before anything is built", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    for (.m in c("lsoda", "rk4")) {
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(.adjMod, .d, "focei", .ctl(TRUE, .m))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(
        sum(grepl(
          paste0("adjointGrad: the '", .m, "' solver is not covered \\(liblsoda, dop853, ros4, radauiia5 only\\)"),
          .msg
        )),
        1L
      )
      expect_equal(.f$env$nAdjSeeded, 0L)
    }
  })
})
