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
  hess <- function(opt, data, tol = 1e-11, mod = one, meth = "focei", ctl = foceiControl, solver = "liblsoda", ...) {
    .h <- NULL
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
    .say <- grep("outer Hessian sweep:", .msg, fixed = TRUE, value = TRUE)
    list(h = .h, refused = length(.say) > 0L, why = paste(.say, collapse = "\n"), err = .err)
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

  test_that("steady-state infusions whose bioavailability or duration reads an eta: the sweep Hessian equals main's", {
    .skip()
    skip_if_not(.foceiHessianSweepJump())
    ssM <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- -0.2
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.f ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- exp(tf + eta.f)
        dur(depot) <- exp(0.3 + 0.5 * eta.f)
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .d <- .theo()
    .d <- .d[.d$ID %in% 1:4, ]
    .dose <- .d$EVID == 1
    .d$II <- ifelse(.dose, 12, 0)
    for (.ss in 1:2) {
      .d$SS <- ifelse(.dose, .ss, 0)
      # a fixed rate (the infusion's stop moves in every period), a modeled duration
      .d$RATE <- ifelse(.dose, 100, 0)
      expect_lt(.both(.d, mod = ssM), 1e-7)
      .d$RATE <- ifelse(.dose, -2, 0)
      expect_lt(.both(.d, mod = ssM), 1e-7)
    }
    # a lag time that reads an eta: the start moves too
    lagM <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -0.5
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.f ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- exp(0.4 * eta.f)
        alag(depot) <- exp(tlag + 0.5 * eta.f)
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .d$SS <- as.integer(.dose)
    .d$RATE <- ifelse(.dose, 100, 0)
    expect_lt(.both(.d, mod = lagM), 1e-7)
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

  test_that("the multiplied compartments decide whether the sweep reverses a multiply record", {
    .rev <- c(
      "d/dt(depot)=-exp(ETA_1_+THETA_1_)*depot",
      "f(depot)=exp(0.2*ETA_2_)",
      "alag(center)=exp(THETA_5_)",
      "dur(center)=exp(ETA_1_)"
    )
    .dirs <- c("ETA_1_", "ETA_2_", "THETA_2_")
    expect_true(.foceiHessianSweepMultOk(.rev, .dirs, "center"))
    expect_false(.foceiHessianSweepMultOk(.rev, .dirs, "depot"))
    expect_false(.foceiHessianSweepMultOk(.rev, .dirs, "center,depot"))
    expect_false(.foceiHessianSweepMultOk(.rev, .dirs, NA_character_))
    # a lag time that reads a direction (THETA_5_ is one here)
    expect_false(.foceiHessianSweepMultOk(.rev, c(.dirs, "THETA_5_"), "center"))
    .u <- rxode2::rxode2(one)
    expect_equal(.foceiMultCmt(.u, c(2, 1, 2)), "center,depot")
    expect_equal(.foceiMultCmt(.u, c("center", " center")), "center")
    expect_true(is.na(.foceiMultCmt(.u, 3)))
    expect_true(is.na(.foceiMultCmt(.u, NULL)))
  })
  test_that("a multiply record on a compartment whose F and lag read no direction: the sweep Hessian equals main's", {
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
      # an rxode2 that forms the rows (sweepJumpRule) serves them
      if (.foceiHessianSweepJump()) {
        return(expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, cmt), mod = mod), 1e-7))
      }
      .s <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .rec(.theo(), 5.3, 6, 0.7, cmt), 1e-11, mod)
      .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), .rec(.theo(), 5.3, 6, 0.7, cmt), 1e-11, mod)
      # refused when the model is built, so the fit keeps main's Hessian (the engine is never asked)
      expect_true(.s$refused)
      expect_true(is.na(.s$err))
      expect_equal(.s$h, .m$h, tolerance = 1e-10)
    }
    # F reads an eta on the depot, the multiply hits the central compartment
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 2), mod = oneF()), 1e-7)
    # the multiply hits the depot, whose F reads the eta
    .refused(oneF(), 1)
    # the depot's lag time reads an eta: a multiply on the central compartment is reversed, on the depot it is not
    .lag <- oneF(quote(alag(depot) <- exp(0.1 * eta.cl)))
    expect_lt(.both(.rec(.theo(), 5.3, 6, 0.7, 2), mod = .lag), 1e-7)
    .refused(.lag, 1)
    # F reads a theta only
    .refused(oneF(quote(f(depot) <- exp(0.1 * tv))), 1)
  })
  test_that("with rxode2's jump rule the sweep Hessian serves every dosing record and modifier", {
    .skip()
    skip_if_not(.foceiHessianSweepJump())
    lagF <- function(f = quote(f(depot) <- exp(0.2 * eta.cl)), ka = quote(ka)) {
      .f <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          # (the lag stays before the first observation: a constant infusion jumps where its lagged record lands)
          tlag <- -3
          add.sd <- 0.7
          eta.ka ~ 0.6
          eta.cl ~ 0.3
          eta.d ~ 0.1
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          d/dt(depot) <- -KA * depot
          d/dt(center) <- KA * depot - cl / v * center
          DOSE
          alag(depot) <- exp(tlag + eta.d)
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
      body(.f) <- do.call(substitute, list(body(.f), list(DOSE = f, KA = ka)))
      .f
    }
    .d <- .theo()
    .d <- .d[.d$ID %in% 1:4, ]
    .dose <- .d$EVID == 1
    # ss = 2 into a lagged compartment; a constant infusion at steady state
    .s <- .d
    .s$SS <- ifelse(.dose, 2, 0)
    .s$II <- ifelse(.dose, 24, 0)
    expect_lt(.both(.s, mod = lagF()), 1e-6)
    .s$SS <- as.integer(.dose)
    .s$II <- 0
    .s$RATE <- ifelse(.dose, 20, 0)
    .s$AMT <- 0
    expect_lt(.both(.s, mod = lagF()), 1e-6)
    # multiply and compartment-off records on a compartment whose f() and lag read an eta
    expect_lt(.both(.rec(.d, 5.3, 6, 0.7, 1), mod = lagF()), 1e-6)
    expect_lt(.both(.rec(.d, 8.2, 2, 0, -1), mod = lagF()), 1e-6)
    # a dosing modifier that reads the time
    expect_lt(.both(.d, mod = lagF(quote(f(depot) <- exp(0.2 * eta.cl) * (1 + 0.01 * t)))), 1e-6)
    # ... or the dose history (a second dose, so that tad() is not zero); equations that read the time
    .two <- .rec(.d, 8.2, 1, 150, 1)
    expect_lt(.both(.two, mod = lagF(quote(f(depot) <- exp(0.2 * eta.cl) * (1 + 0.01 * tad())))), 1e-6)
    expect_lt(.both(.two, mod = lagF(quote(f(depot) <- exp(0.2 * eta.cl) * (1 + 0.01 * tlast())))), 1e-6)
    expect_lt(.both(.d, mod = lagF(ka = quote((ka * (1 + 0.2 * cos(t / 4)))))), 1e-6)
    # additional doses and a replace record on the compartment whose f() and lag read an eta
    .addl <- .d
    .addl$II <- ifelse(.dose, 6, 0)
    .addl$ADDL <- ifelse(.dose, 2, 0)
    expect_lt(.both(.rec(.addl, 8.2, 5, 60, 1), mod = lagF()), 1e-6)
    # a fixed switch in time and a fixed mtime() are only stops
    expect_lt(.both(.d, mod = lagF(ka = quote(ka * ifelse(t < 5, 1, 2)))), 1e-6)
    .fix <- lagF(
      ka = quote(ka * ifelse(t < ts5, 1, 2)),
      f = quote({
      mtime(ts5) <- 5
      f(depot) <- exp(0.2 * eta.cl)
    })
    )
    expect_lt(.both(.d, mod = .fix), 1e-6)
    # ... also one at a covariate, constant or varying within a subject
    .d$SW <- ifelse(.d$TIME < 6, 4, 7)
    expect_lt(.both(.d, mod = lagF(ka = quote(ka * ifelse(t < SW, 1, 2)))), 1e-6)
    .d$SW <- 5
    expect_lt(.both(.d, mod = lagF(ka = quote(ka * ifelse(t < SW, 1, 2)))), 1e-6)
  })

  test_that("a switch that moves with a parameter, and time in an equation with nonmem = TRUE, keep main's Hessian", {
    .skip()
    skip_if_not(.foceiHessianSweepJump())
    .why <- function(mod, reason, data = .theo(), ...) {
      .h <- hess(list(nlmixr2est.outerHessianSweep = TRUE), data, mod = mod, ...)
      .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), data, mod = mod, ...)
      expect_match(.h$why, reason, fixed = TRUE)
      expect_true(is.matrix(.h$h) && all(is.finite(.h$h)))
      expect_equal(.h$h, .m$h, tolerance = 1e-8)
    }
    .sw <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tsw <- 1.6
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.sw ~ 0.02
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        km <- ifelse(t < exp(tsw + eta.sw), 1, 2)
        d/dt(depot) <- -ka * km * depot
        d/dt(center) <- ka * km * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .mv <- "switch moving with a parameter"
    .why(.sw, .mv)
    .why(
      .sw |> model(km <- ifelse(t < mtime_sw, 1, 2)) |> model(mtime(mtime_sw) <- exp(tsw + eta.sw), append = NA),
      .mv
    )
    .time <- function() {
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
        k <- exp(tcl + eta.cl - tv) * (1 + 0.05 * time)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - k * center
        cp <- center / exp(tv)
        cp ~ add(add.sd)
      })
    }
    .nm <- function(...) foceiControl(...)
    .why(.time, "read the time with nonmem = TRUE", ctl = function(..., rxControl) {
      rxControl$nonmem <- TRUE
      .nm(..., rxControl = rxControl)
    })
  })

  test_that("an equation that reads the time since a dose: main's Hessian when the lag moves, else the sweep's", {
    .skip()
    skip_if_not(.foceiHessianSweepJump())
    .tad <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -1
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.d ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        k <- exp(tcl + eta.cl - tv) * (1 + 0.05 * HIST)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - k * center
        DOSE
        cp <- center / exp(tv)
        cp ~ add(add.sd)
      })
    }
    .mod <- function(hist, dose) {
      .f <- .tad
      body(.f) <- do.call(substitute, list(body(.f), list(HIST = hist, DOSE = dose)))
      .f
    }
    .d <- .theo()
    .d <- .rec(.d[.d$ID %in% 1:4, ], 8.2, 1, 150, 1)
    .lag <- quote(alag(depot) <- exp(tlag + eta.d))
    .main <- function(mod, reason) {
      .s <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .d, mod = mod)
      .m <- hess(list(nlmixr2est.outerHessianSweep = FALSE), .d, mod = mod)
      expect_match(.s$why, reason, fixed = TRUE)
      expect_true(is.matrix(.s$h) && all(is.finite(.s$h)))
      expect_equal(.s$h, .m$h, tolerance = 1e-8)
    }
    for (.h in list(quote(tad0()), quote(tlast0(depot)))) {
      .main(.mod(.h, .lag), "time since a dose whose lag time moves")
      expect_lt(.both(.d, mod = .mod(.h, quote(f(depot) <- exp(tlag + eta.d)))), 1e-6)
    }
    # the dose history in a modifier: a lag, and tlast0() in f() under a moving lag
    .main(
      .mod(0, quote(alag(depot) <- exp(tlag + eta.d) * (1 + 0.02 * tad0()))),
      "an alag(), rate() or dur() that reads the time since a dose"
    )
    .f <- quote({
      alag(depot) <- exp(tlag + eta.d)
      f(depot) <- 1 + 0.05 * tlast0()
    })
    .main(.mod(0, .f), "an f() that reads tlast0() or tfirst0()")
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
    expect_false(.foceiHessianSweepFacts(NULL, .rec(.theo(), 5, 6, 0.5, 2))$evBad)
  })
})
