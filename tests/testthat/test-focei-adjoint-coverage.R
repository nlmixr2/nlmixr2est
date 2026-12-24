nmTest({
  # adjointGrad = TRUE: modeled dosing (F, lag, rate, duration), an eta in an initial condition, several
  # endpoints (with a record covariate) and FOCE "foce+" are served by the adjoint, each gradient equal to the
  # forward analytic gradient; an eta in a bioavailability or lag is in test-focei-adjoint-dose-eta.R.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .pk <- function(extra, ...) {
    .src <- c(
      "ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.2; prop.sd <- 0.1; ...ini... })",
      "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      "  d/dt(depot) <- -ka * depot",
      "  d/dt(center) <- ka * depot - cl / v * center",
      "  ...mod...",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
    )
    .a <- list(...)
    .src <- gsub("...ini...", if (is.null(.a$ini)) "" else .a$ini, .src, fixed = TRUE)
    .src <- gsub("...mod...", extra, .src, fixed = TRUE)
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  .sim <- function(mod, obs = list(list(var = "cp", sd = 0.2, cmt = "center")), dcmt = "depot", n = 6L) {
    set.seed(3)
    .ev <- rxode2::et(amt = 100, cmt = dcmt)
    .ev <- rxode2::et(.ev, c(0.5, 1, 2, 4, 8, 12, 24), cmt = obs[[1]]$cmt)
    .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
      mod,
      .ev,
      nSub = n,
      returnType = "data.frame"
    ))))
    .idc <- if ("sim.id" %in% names(.s)) "sim.id" else "id"
    .rows <- list()
    for (.i in seq_len(n)) {
      .si <- .s[.s[[.idc]] == .i, , drop = FALSE]
      .rows[[length(.rows) + 1L]] <- data.frame(ID = .i, TIME = 0, EVID = 1L, AMT = 100, CMT = dcmt, DV = NA_real_)
      for (.o in obs) {
        .y <- .si[[.o$var]]
        .rows[[length(.rows) + 1L]] <- data.frame(
          ID = .i,
          TIME = .si$time,
          EVID = 0L,
          AMT = 0,
          CMT = .o$cmt,
          DV = pmax(.y + stats::rnorm(length(.y), 0, .o$sd), 1e-3)
        )
      }
    }
    .d <- do.call(rbind, .rows)
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .ctl <- function(adj, interaction = TRUE) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      # (the same eta polish in both fits: the flag defaults it to "none", and a polished eta-hat is another point)
      etaPolish = "none",
      interaction = interaction,
      foce = if (interaction) "nonmem" else "foce+",
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
    )
  }
  .fit <- function(mod, dat, ...) suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(...))))
  .check <- function(mod, dat, interaction = TRUE) {
    .f0 <- .fit(mod, dat, FALSE, interaction)
    .f1 <- .fit(mod, dat, TRUE, interaction)
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.f1)
    expect_false(is.null(.g1))
    # the adjoint served the fit: no silent fallback
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-7)
  }

  test_that("a modeled bioavailability, lag and duration are covered, FOCEI and FOCE", {
    .skipDisc()
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-tf))", ini = "tf <- 0.4")
    .mL <- .pk("alag(depot) <- exp(tlag)", ini = "tlag <- -1")
    .dF <- .sim(.mF)
    .check(.mF, .dF)
    .check(.mF, .dF, FALSE)
    .check(.mL, .sim(.mL))
  })

  test_that("an eta in a duration is covered", {
    .skipDisc()
    .mR <- function() {
      ini({ tcl <- -1; tv <- 1.5; tdur <- -0.5; eta.cl ~ 0.1; eta.v ~ 0.08; eta.d ~ 0.05; add.sd <- 0.2; prop.sd <- 0.1 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(center) <- -cl / v * center
        dur(center) <- exp(tdur + eta.d)
        cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .check(.mR, .sim(.mR, dcmt = "center"))
  })

  test_that("a fixed mtime() is read as its value in the expanded text, chained ones too (#1877)", {
    expect_identical(
      .foceiAdjointMtimeInline(
        "d/dt(x)=-k*(1+(t>t2))*x\nd/dt(y)=-(t>t1)*y+t1.b",
        c("mtime(t1)~3", "mtime(t2)~t1+tsw")
      ),
      "d/dt(x)=-k*(1+(t>((3)+tsw)))*x\nd/dt(y)=-(t>(3))*y+t1.b"
    )
  })

  test_that("a fixed mtime(), from a constant or a covariate, is covered (#1877)", {
    .skipDisc()
    .mt <- function(tsw) {
      .f <- function() {
        ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.2; prop.sd <- 0.1 })
        model({
          ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
          mtime(t1) <- TSW
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl * (1 + (t > t1)) / v * center
          cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
        })
      }
      body(.f) <- do.call(substitute, list(body(.f), list(TSW = tsw)))
      .f
    }
    .m <- .mt(3)
    .d <- .sim(.m)
    .check(.m, .d)
    .check(.m, .d, FALSE)
    # a subject covariate: the switch time differs between subjects
    .mc <- .mt(quote(tsw))
    .d$tsw <- 2 + 0.5 * .d$ID
    .check(.mc, .d)
  })

  test_that("without rxode2's dose tangents an eta in a bioavailability is declined and named, as before", {
    # the dosed copies of the tangent states, which an rxode2 with `tanJump` needs for steady state only
    withr::local_options(nlmixr2est.adjointDoseCaps = c(tanJump = FALSE))
    .skipDisc()
    # (an rxode2 that has .rxAdjointDoseTangents() is made to look like one that has not)
    .nmRxFunOrig <- .nmRxFun
    testthat::local_mocked_bindings(
      .nmRxFun = function(name) if (identical(name, ".rxAdjointDoseTangents")) NULL else .nmRxFunOrig(name)
    )
    .mFe <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", ini = "tf <- 0.4; eta.f ~ 0.1")
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.mFe, .sim(.mFe), "focei", .ctl(TRUE))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(
      sum(grepl(
        "adjointGrad: an eta in a bioavailability or lag is not covered; fitting as with adjointGrad = FALSE",
        .msg
      )),
      1L
    )
    expect_equal(.f$env$nAdjSeeded, 0L)
  })

  # What the engine's pair rows get wrong is declined at set-up, from the model's dose lines and the data (each against the
  # forward analytic gradient and finite differences in the review): SS = 2, a lag with steady-state or ADDL doses, a modeled
  # rate or duration with steady-state doses, an eta in a modeled rate or duration of an infusion.  The rest is right.
  .doseCols <- function(d, ...) {
    .a <- list(...)
    for (.n in names(.a)) {
      d[[.n]] <- ifelse(d$EVID == 1L, .a[[.n]], 0)
    }
    d
  }
  # declined and named while the installed rxode2 lacks the fix of that case (`.foceiAdjointDoseCaps()`), served by the adjoint
  # with the forward gradient's value once it has it
  .declined <- function(mod, dat, why, cap) {
    if (all(.foceiAdjointDoseCaps()[cap])) {
      return(.check(mod, dat))
    }
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(TRUE))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(
      sum(grepl(paste0("adjointGrad: ", why, "; fitting as with adjointGrad = FALSE"), .msg, fixed = TRUE)),
      1L,
      info = why
    )
    expect_equal(.f$env$nAdjSeeded, 0L, info = why)
  }

  test_that("steady state (SS = 1), alone and with a modeled bioavailability or ADDL, is covered", {
    .skipDisc()
    .m <- .pk("")
    .d <- .sim(.m)
    .check(.m, .doseCols(.d, SS = 1L, II = 24))
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-tf))", ini = "tf <- 0.4")
    .check(.mF, .doseCols(.sim(.mF), SS = 1L, II = 24))
    .check(.m, .doseCols(.d, ADDL = 2L, II = 12))
    .check(.m, .doseCols(.d, SS = 1L, II = 24, ADDL = 2L))
    # a lag time with a dosing interval but no steady state or additional dose, and a rate infusion at steady state
    .mL <- .pk("alag(depot) <- exp(tlag)", ini = "tlag <- -1")
    .check(.mL, .doseCols(.sim(.mL), II = 12))
    .check(.m, .doseCols(.d, RATE = 50, SS = 1L, II = 24))
  })

  test_that("SS = 2, a lag with steady-state or ADDL doses, a modeled rate or duration with steady state are declined", {
    .skipDisc()
    .m <- .pk("")
    .declined(.m, .doseCols(.sim(.m), SS = 2L, II = 24), "steady-state doses with SS = 2 are not covered", "ss2")
    .mL <- .pk("alag(depot) <- exp(tlag)", ini = "tlag <- -1")
    .dL <- .sim(.mL)
    .declined(.mL, .doseCols(.dL, SS = 1L, II = 24), "a lag with steady-state doses is not covered", "lagSs")
    .declined(.mL, .doseCols(.dL, ADDL = 2L, II = 12), "a lag with additional doses (ADDL) is not covered", "lagAddl")
    .mR <- .pk("rate(depot) <- exp(trate)", ini = "trate <- log(80)")
    .declined(
      .mR,
      .doseCols(.sim(.mR), RATE = -1, SS = 1L, II = 24),
      "a modeled rate or duration with steady-state doses is not covered",
      "rateDurSs"
    )
    .mD <- .pk("dur(depot) <- exp(tdur)", ini = "tdur <- log(1.3)")
    .declined(
      .mD,
      .doseCols(.sim(.mD), RATE = -2, SS = 1L, II = 24),
      "a modeled rate or duration with steady-state doses is not covered",
      "rateDurSs"
    )
  })

  test_that("a modeled rate or duration of an infusion is covered without an eta, declined with one", {
    .skipDisc()
    .mR <- .pk("rate(depot) <- exp(trate)", ini = "trate <- log(80)")
    .check(.mR, .doseCols(.sim(.mR), RATE = -1))
    .mD <- .pk("dur(depot) <- exp(tdur)", ini = "tdur <- log(1.3)")
    .check(.mD, .doseCols(.sim(.mD), RATE = -2))
    .mRe <- .pk("rate(depot) <- exp(trate + eta.r)", ini = "trate <- log(80); eta.r ~ 0.05")
    .declined(
      .mRe,
      .doseCols(.sim(.mRe), RATE = -1),
      "an eta in a dosing modifier needs an rxode2 whose event jumps move the tangent states",
      "tanJump"
    )
    # with steady-state doses an eta in a rate or duration is served when rxode2 reports tanJumpSs, or (dosed copies)
    # ssInfusionThreads and etaRateDurSs (and etaRateDurSs2 for SS = 2 doses), else declined
    .declined(
      .mRe,
      .doseCols(.sim(.mRe), RATE = -1, SS = 1L, II = 24),
      "an eta in a modeled rate or duration with steady-state doses is not covered",
      if (.foceiAdjointDoseCaps()[["tanJumpSs"]]) "tanJumpSs" else c("etaRateDurSs", "ssInfusionThreads")
    )
    .declined(
      .mRe,
      .doseCols(.sim(.mRe), RATE = -1, SS = 2L, II = 24),
      "an eta in a modeled rate or duration with steady-state doses is not covered",
      if (.foceiAdjointDoseCaps()[["tanJumpSs"]]) {
        "tanJumpSs"
      } else {
        c("etaRateDurSs", "etaRateDurSs2", "ssInfusionThreads")
      }
    )
    .mDe <- .pk("dur(depot) <- exp(tdur + eta.d)", ini = "tdur <- log(1.3); eta.d ~ 0.05")
    .declined(
      .mDe,
      .doseCols(.sim(.mDe), RATE = -2),
      "an eta in a dosing modifier needs an rxode2 whose event jumps move the tangent states",
      "tanJump"
    )
  })

  test_that("an eta in an initial condition and several endpoints are covered", {
    .skipDisc()
    .mI <- function() {
      ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; tkin <- 0.5; tkout <- -0.5; tic <- 2; tr <- 1
        eta.cl ~ 0.1; eta.r ~ 0.1; add.sd <- 0.2; add.e <- 0.3 })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv); kin <- exp(tkin); kout <- exp(tkout); ic <- exp(tic)
        cc <- center / v
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(resp) <- kin * (1 - cc / (ic + cc)) - kout * resp
        resp(0) <- exp(tr + eta.r)
        cp <- cc; cp ~ add(add.sd) | cpc
        e <- resp; e ~ add(add.e) | resp
      })
    }
    .d <- .sim(.mI, list(list(var = "cp", sd = 0.2, cmt = "cpc"), list(var = "e", sd = 0.3, cmt = "resp")))
    .check(.mI, .d)
    .check(.mI, .d, FALSE)
  })
  test_that("two endpoints and a record covariate: the adjoint gradient equals the forward one", {
    .skipDisc()
    # the companion's output rows read the observation's record: its endpoint (CMT) and its covariate value
    .two <- function() {
      ini({
        tka <- 0.3
        tcl <- -1
        tv <- 1.5
        tkin <- 0.5
        tkout <- -0.5
        tic <- 2
        tr <- 1
        tw <- 0.3
        eta.cl ~ 0.1
        eta.r ~ 0.1
        add.sd <- 0.2
        prop.sd <- 0.1
        add.e <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        kin <- exp(tkin)
        kout <- exp(tkout)
        ic <- exp(tic)
        cc <- center / v
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(resp) <- kin * (1 - cc / (ic + cc)) - kout * resp
        resp(0) <- exp(tr + eta.r)
        cp <- cc * exp(tw * WTT)
        cp ~ add(add.sd) + prop(prop.sd) | cpc
        e <- resp
        e ~ add(add.e) | resp
      })
    }
    set.seed(5)
    .sm <- rxode2::rxode2("d/dt(depot) = -ka*depot; d/dt(center) = ka*depot - cl/v*center; cc = center/v; d/dt(resp) = kin*(1 - cc/(ic + cc)) - kout*resp; resp(0) = r0")
    .tt <- c(0.5, 1, 2, 4, 8, 12, 24)
    .dat <- do.call(
      rbind,
      lapply(1:6, function(i) {
        .p <- c(
          ka = exp(0.3),
          cl = exp(-1 + rnorm(1, 0, 0.3)),
          v = exp(1.5),
          kin = exp(0.5),
          kout = exp(-0.5),
          ic = exp(2),
          r0 = exp(1 + rnorm(1, 0, 0.3))
        )
        .s <- as.data.frame(rxode2::rxSolve(.sm, .p, rxode2::et(amt = 100, cmt = "depot") |> rxode2::et(.tt)))
        .w <- round(runif(15, -1, 1), 2)
        rbind(
          data.frame(ID = i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_, WTT = .w[1]),
          data.frame(
            ID = i,
            TIME = .tt,
            EVID = 0L,
            AMT = 0,
            CMT = "cpc",
            DV = pmax(.s$cc * exp(0.3 * .w[2:8]) * (1 + rnorm(7, 0, 0.1)) + rnorm(7, 0, 0.2), 1e-3),
            WTT = .w[2:8]
          ),
          data.frame(
            ID = i,
            TIME = .tt,
            EVID = 0L,
            AMT = 0,
            CMT = "resp",
            DV = pmax(.s$resp + rnorm(7, 0, 0.3), 1e-3),
            WTT = .w[9:15]
          )
        )
      })
    )
    .dat <- .dat[order(.dat$ID, .dat$TIME, -.dat$EVID), ]
    .check(.two, .dat)
  })

  test_that("the adjoint model carries no derivative table among its lhs", {
    .skipDisc()
    .m <- .pk("f(depot) <- 1 / (1 + exp(-tf))", ini = "tf <- 0.4")
    .f <- .fit(.m, .sim(.m), TRUE)
    .am <- rxUiGet.foceiOuter(list(.f$ui))
    .mv <- rxode2::rxModelVars(.am$augMod)
    # the engine forms covers and explicit terms from the output seeds: no covector or Jacobian lhs
    expect_length(grep("^rx_cv[yp]_", .mv$lhs), 0L)
    # (rx__adjTan__ = 0 is rxode2's mark of a model with tangent states, not a table)
    expect_lte(length(grep("^rx__adj(?!Tan(Plain)?__$)", .mv$lhs, perl = TRUE)), 1L)
    expect_length(.mv$state, 2L * (2L + 1L))
    expect_lt(length(.mv$lhs), 25L)
  })
  test_that("steady-state doses and a mu-referenced theta in the residual error are covered", {
    .skipDisc()
    skip_if_not_installed("nlmixr2data")
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1.0
        tv <- 3.45
        add.sd <- 0.4
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.07
        eta.v ~ 0.02
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        sdr <- add.sd + 0.3 * exp(tcl)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(sdr) + prop(prop.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .check(.m, .d)
    .ss <- .d
    .ss$SS <- as.integer(.ss$AMT > 0)
    .ss$II <- 24 * .ss$SS
    .check(.m, .ss)
  })

  test_that("FOCE \"nonmem\" with a variance that does not read f: the R channel of a swept theta is kept", {
    .skipDisc()
    .m <- function() {
      ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; tsd <- -1.5; eta.cl ~ 0.1; eta.v ~ 0.08 })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); sd <- exp(tsd)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(sd)
      })
    }
    .c <- function(adj) {
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        etaPolish = "none",
        interaction = FALSE,
        foce = "nonmem",
        outerOpt = "nlminb",
        sigdig = 8,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
      )
    }
    .d <- .sim(.m)
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(.m, .d, "focei", .c(FALSE))))
    .f1 <- suppressMessages(suppressWarnings(nlmixr2(.m, .d, "focei", .c(TRUE))))
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.f1)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    expect_gt(abs(.g1[["tsd"]]), 1)
  })

  test_that("replace and multiply records keep the forward gradient", {
    # the dosed copies of the tangent states, which an rxode2 with `tanJump` needs for steady state only
    withr::local_options(nlmixr2est.adjointDoseCaps = c(tanJump = FALSE))
    .skipDisc()
    .m <- .pk("")
    .d <- .sim(.m)
    for (.ev in c(5L, 6L)) {
      .dd <- rbind(
        .d,
        data.frame(ID = unique(.d$ID), TIME = 3, EVID = .ev, AMT = if (.ev == 5L) 20 else 0.5, CMT = "center", DV = NA)
      )
      .dd <- .dd[order(.dd$ID, .dd$TIME, -.dd$EVID), ]
      .f <- .fit(.m, .dd, TRUE)
      expect_equal(.f$env$nAdjSeeded, 0L, info = .ev)
    }
  })

  test_that("several endpoints with an eta in a bioavailability keep the forward gradient", {
    # the dosed copies of the tangent states, which an rxode2 with `tanJump` needs for steady state only
    withr::local_options(nlmixr2est.adjointDoseCaps = c(tanJump = FALSE))
    .skipDisc()
    .m <- function() {
      ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; tf <- 0.4; te <- 1
        eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1; add.sd <- 0.2; e.sd <- 0.3 })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; eff <- te * cp / (1 + cp)
        cp ~ add(add.sd) | cpc
        eff ~ add(e.sd) | effc
      })
    }
    .d <- .sim(.m, list(list(var = "cp", sd = 0.2, cmt = "cpc"), list(var = "eff", sd = 0.3, cmt = "effc")))
    .f0 <- .fit(.m, .d, FALSE)
    .f1 <- .fit(.m, .d, TRUE)
    expect_equal(.f1$env$nAdjSeeded, 0L)
    expect_equal(.foceiGradDirect(.f1), .foceiGradDirect(.f0), tolerance = 1e-10)
  })

  test_that("data without an EVID column: the infusions are read from AMT and MDV", {
    .skipDisc()
    .m <- function() {
      ini({ tcl <- -1; tv <- 1.5; tf <- 0.2; eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1; add.sd <- 0.2; prop.sd <- 0.1 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        f(center) <- exp(tf + eta.f)
        d/dt(center) <- -cl / v * center
        cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .d <- .sim(.m, dcmt = "center")
    .d$RATE <- ifelse(.d$EVID == 1L, 50, 0)
    .noEvid <- .d
    .noEvid$MDV <- ifelse(.noEvid$EVID == 1L, 1L, 0L)
    .noEvid$EVID <- NULL
    .g0 <- .foceiGradDirect(.fit(.m, .noEvid, FALSE))
    .g1 <- .foceiGradDirect(.fit(.m, .noEvid, TRUE))
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
  })
})
