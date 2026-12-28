nmTest({
  # the one-sweep Hessian across event records (nlmixr2/rxode2#2180): records without a jump, replace / multiply,
  # steady-state doses.  Each against main's Hessian (finite-differenced third-order sensitivities) on the same data.
  one <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wcl <- 0.3
      add.sd <- 0.7
      prop.sd <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  hess <- function(
    opt,
    data,
    tol = 1e-11,
    mod = one,
    meth = "focei",
    ctl = foceiControl,
    solver = "liblsoda",
    cores = 1L,
    ...
  ) {
    .h <- NULL
    # the plan of each fit: the sweep serves the Hessian when it was asked for and gives no reason
    .plan <- list()
    .origPlan <- .foceiHessianSweepPlan
    testthat::local_mocked_bindings(.foceiHessianSweepPlan = function(...) {
      .p <- .origPlan(...)
      .plan[[length(.plan) + 1L]] <<- .p
      .p
    })
    .err <- NA_character_
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.h)) {
        fn(par)
        gr(par)
        # (an engine refusal stops the probe's own call; a fit falls back to main's Hessian after it)
        .h <<- tryCatch(control$hessian(par), error = function(e) {
          .err <<- conditionMessage(e)
          NULL
        })
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .msg <- character(0)
    withr::with_options(opt, {
      withCallingHandlers(
        suppressWarnings(nlmixr2(
          mod,
          data,
          meth,
          ctl(
            print = 0L,
            ...,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(
              method = solver,
              cores = cores,
              atol = tol,
              rtol = tol,
              atolSens = tol,
              rtolSens = tol,
              ssAtol = tol,
              ssRtol = tol,
              ssAtolSens = tol,
              ssRtolSens = tol,
              maxSS = 100000L
            )
          )
        )),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    list(
      h = .h,
      refused = any(grepl("outer Hessian sweep:", .msg, fixed = TRUE)),
      msg = .msg,
      ran = any(vapply(.plan, function(.p) isTRUE(.p$ask) && is.null(.p$why), logical(1))),
      err = .err
    )
  }
  .both <- function(data, tol = 1e-11, mod = one, ...) {
    .s <- hess(list(nlmixr2est.outerHessianSweep = TRUE), data, tol, mod, ...)
    .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), data, tol, mod, ...)
    expect_false(.s$refused)
    expect_true(is.matrix(.s$h) && all(is.finite(.s$h)))
    expect_equal(dim(.s$h), dim(.m$h))
    max(abs(.s$h - .m$h)) / max(abs(.m$h))
  }
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  .rec <- function(d, time, evid, amt, cmt) {
    .r <- d[d$EVID == 0, ]
    .r <- .r[!duplicated(.r$ID), ]
    .r$TIME <- time
    .r$EVID <- evid
    .r$AMT <- amt
    .r$CMT <- cmt
    .r$DV <- NA
    .d <- rbind(d, .r)
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .skip <- function() {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    skip_if_not(.foceiHessianSweepEvents())
  }

  test_that("EVID 2, missing-DV and MDV = 1 records: the sweep Hessian equals main's", {
    .skip()
    .d <- .rec(.theo(), 3.3, 2, 0, 2)
    .d$MDV <- as.integer(.d$EVID != 0)
    .o <- which(.d$EVID == 0)
    .d$MDV[.o[c(4, 17, 40)]] <- 1L
    .d$DV[.o[c(6, 23)]] <- NA
    expect_lt(.both(.d), 1e-7)
  })

  test_that("replace and multiply records: the sweep Hessian equals main's", {
    .skip()
    .d <- .rec(.rec(.theo(), 5.5, 6, 0.7, 2), 9.5, 5, 40, 1)
    expect_lt(.both(.d), 1e-7)
  })

  test_that("steady-state doses (bolus, infusion): the sweep Hessian equals main's", {
    .skip()
    .d <- .theo()
    .d$SS <- as.integer(.d$EVID == 1)
    .d$II <- ifelse(.d$EVID == 1, 24, 0)
    expect_lt(.both(.d), 1e-7)
    expect_lt(.both(.d, solver = "dop853"), 1e-7)
    expect_lt(.both(.d, solver = "dop853+ros4"), 1e-7)
    # an infusion into the central compartment at steady state, after a first oral dose
    .d2 <- .theo()
    .d2$SS <- 0L
    .d2$II <- 0
    .d2$RATE <- 0
    .r <- .d2[.d2$EVID == 1, ]
    .r$TIME <- 6
    .r$CMT <- 2
    .r$RATE <- .r$AMT / 3
    .r$SS <- 1L
    .r$II <- 12
    .d2 <- rbind(.d2, .r)
    .d2 <- .d2[order(.d2$ID, .d2$TIME, -.d2$EVID), ]
    expect_lt(.both(.d2), 1e-7)
    # ss = 2: a second regimen added on the first dose's remains
    .r <- .d[.d$EVID == 1, ]
    .r$TIME <- 7
    .r$SS <- 2L
    .r$II <- 12
    .d4 <- .theo()
    .d4$SS <- 0L
    .d4$II <- 0
    .d4 <- rbind(.d4, .r)
    .d4 <- .d4[order(.d4$ID, .d4$TIME, -.d4$EVID), ]
    expect_lt(.both(.d4), 1e-7)
    # two steady-state times in one subject (the bolus at 0 and again at 9, another interval)
    .r <- .d[.d$EVID == 1, ]
    .r$TIME <- 9
    .r$II <- 12
    .d3 <- rbind(.d, .r)
    .d3 <- .d3[order(.d3$ID, .d3$TIME, -.d3$EVID), ]
    expect_lt(.both(.d3), 1e-7)
  })

  test_that("dosing modifiers that read an eta (bioavailability, lag time, modeled duration): the sweep Hessian equals main's", {
    .skip()
    # one model with the three; its doses as boluses (lag, bioavailability) and as modeled-duration infusions
    oneM <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wcl <- 0.3
        tlag <- -1.5
        tdur <- -0.5
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.d ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- exp(0.2 * eta.cl)
        alag(depot) <- exp(tlag + eta.d)
        dur(depot) <- exp(tdur + 0.5 * eta.d)
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .d <- .theo()
    expect_lt(.both(.d, mod = oneM), 1e-7)
    expect_lt(.both(.d, mod = oneM, solver = "dop853"), 1e-7)
    .d$RATE <- ifelse(.d$EVID == 1, -2, 0)
    expect_lt(.both(.d, mod = oneM), 1e-7)
    # the data facts that decide it
    expect_identical(
      .foceiHessianSweepFacts(NULL, .d)[c("anySs", "anyInf", "anyMult")],
      list(anySs = FALSE, anyInf = TRUE, anyMult = FALSE)
    )
    expect_identical(
      .foceiHessianSweepFacts(NULL, .rec(.theo(), 5, 6, 0.5, 2))[c("anySs", "anyInf", "anyMult")],
      list(anySs = FALSE, anyInf = FALSE, anyMult = TRUE)
    )
  })

  test_that("a modeled lag time, and a bioavailability on an infusion: the sweep serves them and equals main's", {
    .skip()
    # the engine fix (rxode2#2685) reports itself as sweepLagPairs
    .fx <- .nmRxFun(".rxAdjointDoseFixes")
    skip_if_not(!is.null(.fx) && isTRUE(unname(.fx()["sweepLagPairs"])), "this rxode2 lacks rxode2#2685")
    # a modeled lag time on a bolus and on an infusion, a bioavailability that reads an eta on an infusion:
    # these were refused (engine status -4) and fell back to finite differences
    mk <- function(lines) {
      .src <- c(
        "function() {",
        paste0(
          "ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; prop.sd <- 0.1",
          if (any(grepl("tlag", lines))) "; tlag <- -1.5",
          if (any(grepl("tf", lines))) "; tf <- 0.4"
        ),
        "  eta.ka ~ 0.6; eta.cl ~ 0.3; eta.l ~ 0.1 })",
        "model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)",
        paste0("  ", lines),
        "  d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center",
        "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })",
        "}"
      )
      eval(parse(text = paste(.src, collapse = "\n")))
    }
    .lag <- mk("alag(depot) <- exp(tlag + eta.l)")
    .fi <- mk("f(depot) <- 1 / (1 + exp(-(tf + eta.l)))")
    .both2 <- mk(c("alag(depot) <- exp(tlag + eta.l)", "f(depot) <- 1 / (1 + exp(-(tf + 0.5 * eta.l)))"))
    .d <- .theo()
    expect_lt(.both(.d, mod = .lag), 1e-6)
    .di <- .d
    .di$RATE <- ifelse(.di$EVID == 1, 160, 0)
    expect_lt(.both(.di, mod = .lag), 1e-6)
    expect_lt(.both(.di, mod = .fi), 1e-6)
    expect_lt(.both(.di, mod = .both2), 1e-6)
  })

  test_that("a bioavailability that reads an eta on a steady-state bolus: the sweep serves it and equals main's", {
    .skip()
    # the engine fix (rxode2#2882) reports itself as sweepSsPruned
    .fx <- .nmRxFun(".rxAdjointDoseFixes")
    skip_if_not(!is.null(.fx) && isTRUE(unname(.fx()["sweepSsPruned"])), "this rxode2 lacks rxode2#2882")
    # second-order steady-state rows for a dose modifier that reads a direction (rxode2: the zero-dynamics tangents
    # of the pruned grid stay out of the period's (I - M)^-1); this was refused (engine status -4)
    .src <- c(
      "function() {",
      "ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0.4; add.sd <- 0.7; prop.sd <- 0.1",
      "  eta.ka ~ 0.6; eta.cl ~ 0.3; eta.l ~ 0.1 })",
      "model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)",
      "  f(depot) <- 1 / (1 + exp(-(tf + eta.l)))",
      "  d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })",
      "}"
    )
    .fi <- eval(parse(text = paste(.src, collapse = "\n")))
    .d <- .theo()
    .d$SS <- as.integer(.d$EVID == 1)
    .d$II <- ifelse(.d$EVID == 1, 24, 0)
    .r <- .both(.d, mod = .fi)
    expect_gt(.r, 0) # not main's arithmetic: the sweep served it
    expect_lt(.r, 1e-7)
  })

  test_that("FOCE and AGQ on steady-state data equal main's; a modeled lag time, rate, duration or bioavailability (with infusions) under AGQ equals main's too", {
    .skip()
    .d <- .theo()
    .d$SS <- as.integer(.d$EVID == 1)
    .d$II <- ifelse(.d$EVID == 1, 24, 0)
    expect_lt(.both(.d, meth = "foce", ctl = foceControl), 1e-7)
    expect_lt(.both(.d, meth = "agq", ctl = agqControl, nAGQ = 3L), 1e-7)
    # a modeled lag time or duration under AGQ, and a modeled bioavailability with infusions under AGQ (the event
    # times move with the eta at the quadrature nodes): the node sweeps carry the companion's dose-modifier terms
    oneM <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wcl <- 0.3
        tlag <- -1.5
        tdur <- -0.5
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.d ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- exp(0.2 * eta.cl)
        alag(depot) <- exp(tlag + eta.d)
        dur(depot) <- exp(tdur + 0.5 * eta.d)
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .t <- .theo()
    .t$RATE <- ifelse(.t$EVID == 1, -2, 0)
    expect_lt(.both(.t, mod = oneM, meth = "agq", ctl = agqControl, nAGQ = 3L), 1e-10)
    expect_lt(.both(.t, mod = oneM, meth = "agq", ctl = agqControl, nAGQ = 2L), 1e-10)
    # the same model with bolus doses: a lag time and a bioavailability that read an eta
    expect_lt(.both(.theo(), mod = oneM, meth = "agq", ctl = agqControl, nAGQ = 3L), 1e-10)
    # a modeled rate (RATE = -1) under AGQ (#1834)
    oneR <- oneM |> model(rate(depot) <- exp(tdur + 0.5 * eta.d)) |> model(-dur(depot))
    .t1 <- .theo()
    .t1$RATE <- ifelse(.t1$EVID == 1, -1, 0)
    expect_lt(.both(.t1, mod = oneR, meth = "agq", ctl = agqControl, nAGQ = 3L), 1e-10)
    expect_lt(.both(.t1, mod = oneR, meth = "agq", ctl = agqControl, nAGQ = 2L), 1e-10)
    # FOCE has no such limit (main's Hessian is matched)
    expect_lt(.both(.t, mod = oneM, meth = "foce", ctl = foceControl), 1e-7)
    # a modeled bioavailability with infusion doses under AGQ
    oneF <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wcl <- 0.3
        tf <- 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.f ~ 0.05
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(center) <- exp(tf * eta.cl + eta.f)
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .i <- .theo()
    .i$RATE <- 0
    .r <- .i[.i$EVID == 1, ]
    .r$TIME <- 6.1
    .r$CMT <- 2
    .r$RATE <- .r$AMT / 3
    .i <- rbind(.i, .r)
    .i <- .i[order(.i$ID, .i$TIME, -.i$EVID), ]
    expect_lt(.both(.i, mod = oneF, meth = "agq", ctl = agqControl, nAGQ = 3L), 1e-10)
    expect_lt(.both(.i, mod = oneF, meth = "agq", ctl = agqControl, nAGQ = 2L), 1e-10)
  })

  test_that("AGQ with a single eta: the sweep Hessian equals main's, also with a modeled lag time", {
    .skip()
    oneEta <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -1.5
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        alag(depot) <- exp(tlag + 0.3 * eta.cl)
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    expect_lt(.both(.theo(), mod = oneEta, meth = "agq", ctl = agqControl, nAGQ = 2L), 1e-9)
    expect_lt(.both(.theo(), mod = one, meth = "agq", ctl = agqControl, nAGQ = 3L), 1e-9)
  })

  .evOff <- function() {
    skip_if_not(.foceiHessianSweepOffEvents())
  }
  # the sweep Hessian against main's, and main's against Richardson differences of the exact gradient
  .offOn <- function() .rec(.rec(.theo(), 1.5, 2, 0, -1), 4.5, 2, 0, 1)
  .transitMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tmtt <- 0.2
      add.sd <- 0.7
      prop.sd <- 0.1
      eta.ka ~ 0.3
      eta.cl ~ 0.3
      eta.mtt ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      mtt <- exp(tmtt + eta.mtt)
      d/dt(depot) <- transit(3, mtt, 0.8) - ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .evid7 <- function() {
    .d <- .theo()
    .d$EVID[.d$EVID == 1] <- 7L
    .rec(.d, 6.5, 7, 60, 1)
  }
  .served <- function(data, mod, meth, ctl) {
    .s <- hess(list(nlmixr2est.outerHessianSweep = TRUE), data, 1e-10, mod, meth, ctl)
    .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), data, 1e-10, mod, meth, ctl)
    expect_false(.s$refused)
    expect_true(.s$ran)
    expect_false(.m$ran)
    expect_true(is.matrix(.s$h) && all(is.finite(.s$h)))
    expect_equal(dim(.s$h), dim(.m$h))
    expect_lt(max(abs(.s$h - .m$h)) / max(abs(.m$h)), 1e-8)
    .s
  }

  test_that("a compartment switched off and on again: the sweep Hessian equals main's (FOCEI, FOCE)", {
    .skip()
    .evOff()
    .served(.offOn(), one, "focei", foceiControl)
    .served(.offOn(), one, "foce", foceControl)
  })

  test_that("transit() with two EVID 7 doses: the sweep Hessian equals main's (FOCEI, FOCE)", {
    .skip()
    .evOff()
    .served(.evid7(), .transitMod, "focei", foceiControl)
    .served(.evid7(), .transitMod, "foce", foceControl)
  })

  test_that("compartment-off and EVID 7 records: one and four threads give the same sweep Hessian", {
    .skip()
    .evOff()
    for (.c in list(list(.offOn(), one), list(.evid7(), .transitMod))) {
      .h1 <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .c[[1]], 1e-10, .c[[2]], cores = 1L)
      .h4 <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .c[[1]], 1e-10, .c[[2]], cores = 4L)
      expect_true(.h1$ran && .h4$ran)
      # (an engine error leaves NULL in both)
      expect_identical(c(.h1$err, .h4$err), c(NA_character_, NA_character_))
      expect_true(is.matrix(.h1$h) && all(is.finite(.h1$h)))
      expect_identical(.h1$h, .h4$h)
    }
  })

  test_that("a rxode2 that does not form the off / EVID 7 rows keeps main's Hessian with the message", {
    .skip()
    for (.c in list(list(.offOn(), one), list(.evid7(), .transitMod))) {
      .s <- hess(
        list(nlmixr2est.outerHessianSweep = TRUE, nlmixr2est.hessianSweepOffEvents = FALSE),
        .c[[1]],
        1e-10,
        .c[[2]]
      )
      expect_true(.s$refused)
      expect_false(.s$ran)
      expect_true(any(grepl("compartment-off or EVID = 7 records are not covered", .s$msg, fixed = TRUE)))
    }
  })

  test_that("off / EVID 7 records with a lag time that reads an eta or an estimated parameter keep main's Hessian, named", {
    .skip()
    .evOff()
    .lag <- function(expr) {
      eval(parse(
        text = sprintf(
          "function() {
          ini({
            tka <- 0.45
            tcl <- 1
            tv <- 3.45
            tlag <- -1.5
            add.sd <- 0.7
            prop.sd <- 0.1
            eta.ka ~ 0.6
            eta.cl ~ 0.3
          })
          model({
            ka <- exp(tka + eta.ka)
            cl <- exp(tcl + eta.cl)
            v <- exp(tv)
            d/dt(depot) <- -ka * depot
            d/dt(center) <- ka * depot - cl / v * center
            alag(depot) <- %s
            cp <- center / v
            cp ~ add(add.sd) + prop(prop.sd)
          })
        }",
          expr
        )
      ))
    }
    # a lag that reads an eta (through an intermediate variable): declined, with its name
    .s <- hess(
      list(nlmixr2est.outerHessianSweep = TRUE),
      .offOn(),
      1e-10,
      .lag("exp(tlag + 0.3 * eta.cl)")
    )
    expect_true(.s$refused)
    expect_false(.s$ran)
    expect_true(any(grepl("with a lag time that reads an eta or an estimated parameter", .s$msg, fixed = TRUE)))
    # the same model on data without such records is served
    .t <- hess(
      list(nlmixr2est.outerHessianSweep = TRUE),
      .theo(),
      1e-10,
      .lag("exp(tlag + 0.3 * eta.cl)")
    )
    expect_false(.t$refused)
    expect_true(.t$ran)
  })

  test_that("the lag-time check reads through assignments and ignores a covariate lag", {
    mk <- function(lagLine) {
      rxode2::rxode2(eval(parse(text = sprintf(
        "function() {
          ini({
            tcl <- 1
            tlg <- -1
            add.sd <- 0.7
            eta.cl ~ 0.3
          })
          model({
            cl <- exp(tcl + eta.cl)
            %s
            d/dt(depot) <- -cl * depot
            cp <- depot * exp(tlg)
            cp ~ add(add.sd)
          })
        }",
        lagLine
      ))))
    }
    expect_true(.foceiHessianSweepLagReadsDir(mk("alag(depot) <- exp(tlg)")))
    expect_true(.foceiHessianSweepLagReadsDir(mk("lag(depot) <- cl * 0.1")))
    expect_false(.foceiHessianSweepLagReadsDir(mk("alag(depot) <- 0.5 * WT")))
  })

  test_that("the multiplied compartments decide whether the sweep reverses a multiply record", {
    .rev <- c(
      "d/dt(depot)=-exp(ETA_1_+THETA_1_)*depot",
      "f(depot)=exp(0.2*ETA_2_)",
      "alag(center)=exp(THETA_5_)",
      "dur(center)=exp(ETA_1_)"
    )
    .dirs <- c("ETA_1_", "ETA_2_", "THETA_2_")
    expect_true(.foceiHessianSweepMultOk(.rev, .dirs, "center"))
    # a bioavailability that reads a direction is served when rxode2 says so (nlmixr2/rxode2#2681)
    .fdep <- .foceiHessianSweepMultFdep()
    expect_equal(.foceiHessianSweepMultOk(.rev, .dirs, "depot"), .fdep)
    expect_equal(.foceiHessianSweepMultOk(.rev, .dirs, "center,depot"), .fdep)
    expect_false(.foceiHessianSweepMultOk(.rev, .dirs, NA_character_))
    # a lag time that reads a direction (THETA_5_ is one here)
    expect_false(.foceiHessianSweepMultOk(.rev, c(.dirs, "THETA_5_"), "center"))
    .lag <- c(.rev, "alag(depot)=exp(ETA_1_)")
    expect_false(.foceiHessianSweepMultOk(.lag, .dirs, "depot"))
    expect_true(.foceiHessianSweepMultOk(.lag, .dirs, "center"))
    .u <- rxode2::rxode2(one)
    expect_equal(.foceiMultCmt(.u, c(2, 1, 2)), "center,depot")
    expect_equal(.foceiMultCmt(.u, c("center", " center")), "center")
    expect_true(is.na(.foceiMultCmt(.u, 3)))
    expect_true(is.na(.foceiMultCmt(.u, NULL)))
  })
  test_that("a multiply record on a compartment whose lag reads no eta: the sweep Hessian equals main's, also when its F reads one", {
    .skip()
    oneF <- function(dose = quote(f(depot) <- exp(0.2 * eta.cl))) {
      .f <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          add.sd <- 0.7
          eta.ka ~ 0.6
          eta.cl ~ 0.3
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          DOSE
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
      body(.f) <- do.call(substitute, list(body(.f), list(DOSE = dose)))
      .f
    }
    .refused <- function(mod, cmt) {
      .s <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .rec(.theo(), 5.3, 6, 0.7, cmt), 1e-11, mod)
      .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), .rec(.theo(), 5.3, 6, 0.7, cmt), 1e-11, mod)
      # refused when the model is built, so the fit keeps main's Hessian (the engine is never asked)
      expect_true(.s$refused)
      expect_true(is.na(.s$err))
      expect_equal(.s$h, .m$h, tolerance = 1e-10)
    }
    # F reads an eta on the depot, the multiply hits the central compartment
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 2), mod = oneF()), 1e-7)
    # the depot's lag time reads an eta: a multiply on the central compartment is reversed, on the depot it is not
    .lag <- oneF(quote(alag(depot) <- exp(0.1 * eta.cl)))
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 2), mod = .lag), 1e-7)
    .refused(.lag, 1)
    .th <- oneF(quote(f(depot) <- exp(0.1 * tv)))
    if (!.foceiHessianSweepMultFdep()) {
      # without nlmixr2/rxode2#2681 a multiply on a compartment whose F reads a direction keeps main's Hessian
      .refused(oneF(), 1)
      .refused(.th, 1)
    }
    skip_if_not(.foceiHessianSweepMultFdep(), "this rxode2 lacks rxode2#2681")
    # the multiply hits the depot: its factor reads the eta (the costate of the depot gains the tangents' jump)
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 1), mod = oneF()), 1e-7)
    # a second multiply at an early time, when the depot is large
    expect_lt(.both(.rec(.rec(.theo(), 5.3, 6, 0.7, 1), 0.5, 6, 0.8, 1), mod = oneF()), 1e-7)
    # F reads two etas
    twoF <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- exp(0.2 * eta.cl + 0.3 * eta.ka)
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 1), mod = twoF), 1e-7)
    # the depot's F reads a theta only
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 1), mod = .th), 1e-7)
  })
  test_that("records the sweep does not cover keep main's Hessian with the message", {
    .skip()
    # ss = 2 is a fact of its own: not with a dosing modifier that reads a direction
    .d <- .theo()
    .d$SS <- ifelse(.d$EVID == 1, 2L, 0L)
    .d$II <- ifelse(.d$EVID == 1, 24, 0)
    .f <- .foceiHessianSweepFacts(NULL, .d)
    expect_false(.f$ss)
    expect_true(.f$anySs2)
    .d <- .theo()
    .d$SS <- as.integer(.d$EVID == 1)
    .d$II <- ifelse(.d$EVID == 1, 24, 0)
    expect_false(.foceiHessianSweepFacts(NULL, .d)$ss)
    # compartment off
    .d$CMT[3] <- -2
    expect_true(.foceiHessianSweepFacts(NULL, .d)$evBad)
    # (the sweep serves these records where rxode2 forms their rows, but for a lag time that reads an eta or an
    # estimated parameter: the facts keep them apart)
    expect_true(.foceiHessianSweepFacts(NULL, .d)$evOff)
    expect_false(.foceiHessianSweepFacts(NULL, .theo())$evOff)
    expect_false(.foceiHessianSweepFacts(NULL, .rec(.theo(), 5, 6, 0.5, 2))$evBad)
  })

  test_that("a reset that may cut a modeled infusion: the sweep is not used and the Hessian is main's", {
    .skip()
    .rateM <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tr <- 4.6
        add.sd <- 0.7
        eta.cl ~ 0.2
        eta.r ~ 0.03
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        rate(center) <- exp(tr + eta.r)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- .theo()
    .d$AMT[.d$EVID == 1] <- 320
    .d$CMT <- 2
    .d$RATE <- ifelse(.d$EVID == 1, -1, 0)
    # the infusion lasts about 3.2 h: a reset with a bolus at 1.05 h cuts it
    .r <- .rec(.d, 1.05, 4, 300, 2)
    .r$RATE[.r$TIME == 1.05] <- 0
    .s <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .r, mod = .rateM)
    .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), .r, mod = .rateM)
    expect_true(.s$refused)
    expect_equal(.s$h, .m$h)
  })

  test_that("data facts: a reset after the start of a modeled infusion of the same subject", {
    .after <- function(d) .foceiHessianSweepFacts(NULL, d)$resetModInf
    .d <- .theo()
    .d$RATE <- ifelse(.d$EVID == 1, -1, 0)
    expect_false(.after(.d))
    expect_true(.after(.rec(.d, 1.05, 4, 300, 2)))
    expect_true(.after(.rec(.d, 30, 3, 0, 2)))
    # at the start itself (an EVID = 4 first dose) nothing runs yet
    .d4 <- .d
    .d4$EVID[.d4$EVID == 1] <- 4
    expect_false(.after(.d4))
    # a modeled duration, and the classic EVID of a modeled rate
    .d2 <- .d
    .d2$RATE <- ifelse(.d2$EVID == 1, -2, 0)
    expect_true(.after(.rec(.d2, 1.05, 3, 0, 2)))
    .dc <- .theo()
    .dc$EVID[.dc$EVID == 1] <- 90101
    expect_true(.after(.rec(.dc, 1.05, 3, 0, 2)))
    # a fixed rate ends at a time the data give
    .d3 <- .d
    .d3$RATE <- ifelse(.d3$EVID == 1, 100, 0)
    expect_false(.after(.rec(.d3, 1.05, 4, 300, 2)))
    # the reset of one subject cuts nothing of another
    .o <- .rec(.d, 1.05, 3, 0, 2)
    .o$RATE[.o$ID == 1] <- 0
    expect_false(.after(.o[.o$ID == 1 | .o$EVID != 3, ]))
  })

  test_that("adjointGrad with a custom optimizer: an eta in f() of a modeled-rate infusion has the Hessian", {
    .skip()
    .fM <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- -0.2
        tr <- 4.6
        add.sd <- 0.7
        eta.cl ~ 0.2
        eta.f ~ 0.08
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        f(center) <- exp(tf + eta.f)
        rate(center) <- exp(tr)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- .theo()
    .d$AMT[.d$EVID == 1] <- 320
    .d$CMT <- 2
    .d$RATE <- ifelse(.d$EVID == 1, -1, 0)
    .on <- list(nlmixr2est.outerHessianSweep = TRUE)
    .a <- hess(.on, .d, mod = .fM, adjointGrad = TRUE, etaPolish = "none")
    # the backward sweep of an rxode2 that reads the tangent states' dose records as events refuses the subject
    skip_if(isTRUE(grepl("refused subject", .a$err)), "needs the rxode2 repair of the tangent states' dose records")
    .f <- hess(.on, .d, mod = .fM, adjointGrad = FALSE, etaPolish = "none")
    expect_true(is.matrix(.a$h) && all(is.finite(.a$h)))
    expect_equal(.a$h, .f$h, tolerance = 1e-6)
  })
})
