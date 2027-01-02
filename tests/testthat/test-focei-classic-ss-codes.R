nmTest({
  # classic EVIDs write SS = 3 with the flags 11, 12 and 13 (rxode2's getWh() reads them as 10, 9 and 40): every
  # gate that decides on steady state from a classic EVID has to treat them as the SS = 1 codes
  test_that("classic SS = 3 flags are read as their SS = 1 forms", {
    expect_equal(
      .foceiClassicEvid(c(109, 110, 140, 111, 112, 113, 10111, 101, 119, 120, NA))$flag,
      c(9, 10, 40, 10, 9, 40, 10, 1, 19, 20, 0)
    )
  })

  test_that("dose records are read as rxode2 reads them", {
    .read <- function(...) .rxFoceiCarryPlainEvid(data.frame(ID = 1, TIME = 0:1, AMT = c(5, 0), DV = 1, ...))
    # a compartment above 99, and a constant infusion with SS = 3
    expect_equal(.read(EVID = c(100501, 0))$CMT, c(105, 1))
    .d <- .read(EVID = c(113, 0))
    expect_equal(.d$KIND[1], "infFixed")
    expect_equal(.d$SS[1], 3)
    # RATE beside a classic id is not read; an MDV = 1 record without a dose is EVID 2
    expect_equal(.read(EVID = c(101, 0), RATE = c(20, 0))$KIND[1], "bolus")
    expect_equal(.read(MDV = c(1, 1))$EVID, c(1, 2))
  })

  test_that("the data facts of the gates are the same for SS = 1 and SS = 3 records", {
    .dat <- function(evid, rate = 0, ss = 0, amt = 100) {
      data.frame(
        ID = 1,
        TIME = c(0, 1),
        EVID = c(evid, 0),
        AMT = c(amt, 0),
        II = c(12, 0),
        SS = c(ss, 0),
        RATE = c(rate, 0),
        CMT = 1,
        DV = c(NA, 1)
      )
    }
    .facts <- function(data) {
      .f <- .foceiHessianSweepFacts(NULL, data)
      .f[c("ss", "anySs", "anySs2", "anyInf")]
    }
    # bolus, lagged bolus, periodic infusion, lagged periodic infusion, constant infusion
    for (.p in list(c(110, 111), c(109, 112), c(10110, 10111), c(10109, 10112), c(10140, 10113), c(140, 113))) {
      expect_equal(.facts(.dat(.p[2])), .facts(.dat(.p[1])), info = paste(.p, collapse = "/"))
      expect_true(.facts(.dat(.p[2]))$anySs)
      expect_equal(.foceiAdjointDoseKinds(.dat(.p[2])), .foceiAdjointDoseKinds(.dat(.p[1])))
    }
    # a constant infusion written with the SS column has AMT = 0
    expect_equal(
      .foceiAdjointDoseKinds(.dat(1, rate = 5, ss = 3, amt = 0)),
      .foceiAdjointDoseKinds(.dat(1, rate = 5, ss = 1, amt = 0))
    )
  })

  test_that("a lagged steady-state dose is the same to the sweep with an SS column and as classic records", {
    .ui <- rxode2::rxode2(function() {
      ini({
        tka <- 0.3
        add.sd <- 0.5
      })
      model({
        ka <- exp(tka)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - 0.1 * center
        alag(depot) <- 0.5
        cp <- center
        cp ~ add(add.sd)
      })
    })
    .lagged <- function(ss = 1, cmt = "depot", amt = 100, rate = 0, ui = .ui) {
      .d <- data.frame(
        ID = 1,
        TIME = c(0, 1),
        EVID = c(1, 0),
        AMT = c(amt, 0),
        RATE = c(rate, 0),
        II = c(12, 0),
        SS = c(ss, 0),
        CMT = cmt,
        DV = c(NA, 1)
      )
      .foceiLaggedSsDose(.foceiEventFrame(.d), ui)
    }
    for (.ss in 1:3) {
      expect_true(.lagged(.ss))
      expect_true(.lagged(.ss, cmt = 1))
      expect_true(.lagged(.ss, rate = 25))
    }
    # not lagged: no steady state, another compartment, a constant infusion (the lag does not move it)
    expect_false(.lagged(0))
    expect_false(.lagged(cmt = "center"))
    expect_false(.lagged(cmt = 2))
    expect_false(.lagged(amt = 0, rate = 5))
    # without a model only the classic records say it
    expect_false(.lagged(ui = NULL))
    for (.evid in c(109, 119, 112, 10109, 10112)) {
      expect_true(.foceiLaggedSsDose(data.frame(EVID = .evid, AMT = 100), NULL), info = .evid)
    }
    expect_false(.foceiLaggedSsDose(data.frame(EVID = c(101, 110, 111, 10140), AMT = 100), NULL))
    expect_false(.foceiLaggedSsDose(data.frame(EVID = c(101, 10140), AMT = 100), .ui))
    # rxode2 applies the model's alag() to a record without the lag flag too: the EVID names the compartment
    for (.evid in c(110, 111, 120, 10110)) {
      expect_true(.foceiLaggedSsDose(data.frame(EVID = .evid, AMT = 100, CMT = 2), .ui), info = .evid)
      expect_false(.foceiLaggedSsDose(data.frame(EVID = .evid + 100, AMT = 100), .ui), info = .evid)
    }
  })

  test_that("a steady-state dose that splitBolus() moves into a lagged compartment is lagged", {
    .ui <- rxode2::rxode2(function() {
      ini({
        tka <- 0.3
        add.sd <- 0.5
      })
      model({
        ka <- exp(tka)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - 0.1 * center
        splitBolus(depot, center)
        alag(center) <- 0.5
        cp <- center
        cp ~ add(add.sd)
      })
    })
    .d <- data.frame(
      ID = 1,
      TIME = c(0, 1),
      EVID = c(1, 0),
      AMT = c(100, 0),
      II = c(12, 0),
      SS = c(1, 0),
      CMT = 1,
      DV = c(NA, 1)
    )
    expect_true(.foceiLaggedSsDose(.foceiEventFrame(.d), .ui))
    .d$CMT <- "center"
    expect_true(.foceiLaggedSsDose(.foceiEventFrame(.d), .ui))
  })

  test_that("the sweep facts decline a lagged steady-state dose unless rxode2 reports its pair rows fixed", {
    skip_if_not(.foceiHessianSweepEvents(), "this rxode2 has no pair rows across event records")
    .d <- data.frame(ID = 1, TIME = c(0, 1), EVID = c(109, 0), AMT = c(100, 0), II = c(12, 0), CMT = 1, DV = c(NA, 1))
    .ss <- function(cap) {
      withr::with_options(
        list(nlmixr2est.adjointDoseCaps = c(sweepLagSs = cap)),
        .foceiHessianSweepFacts(NULL, .d)$ss
      )
    }
    expect_true(.ss(FALSE))
    expect_false(.ss(TRUE))
  })

  test_that("adjointGrad declines an eta in f() or alag() of a classic SS = 3 infusion", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    .mod <- function(dose, eta, lag = TRUE) {
      .src <- c(
        sprintf(
          "ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; %seta.cl ~ 0.1; %s; add.sd <- 0.5 })",
          if (lag) "tlag <- -0.7; " else "",
          eta
        ),
        "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)",
        sprintf("  %s", dose),
        "  d/dt(depot) <- -ka * depot",
        "  d/dt(center) <- ka * depot - cl / v * center",
        "  cp <- center / v; cp ~ add(add.sd) })"
      )
      eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
    }
    .t <- c(0.5, 2, 4.3, 8, 11.5, 15)
    .subjects <- function(dose) {
      do.call(
        rbind,
        lapply(1:4, function(.i) {
          rbind(
            cbind(ID = .i, dose),
            data.frame(
              ID = .i,
              TIME = .t,
              EVID = 0,
              AMT = 0,
              II = 0,
              CMT = 2,
              DV = c(1.5, 2.4, 3, 1.8, 1.1, 0.7) * (1 + 0.1 * .i)
            )
          )
        })
      )
    }
    # an SS = 3 infusion of 100 at rate 25 every 12 into depot, as rxode2 translates it, with and without a lag
    .infusion <- function(model, evid) {
      .ev <- rxode2::etTrans(
        data.frame(
          id = 1,
          time = c(0, 1),
          evid = c(1, 0),
          amt = c(100, 0),
          rate = c(25, 0),
          ii = c(12, 0),
          ss = c(3, 0),
          cmt = "depot"
        ),
        model,
        addCmt = TRUE
      )
      .ev <- as.data.frame(.ev)
      .ev <- .ev[.ev$EVID != 0, ]
      expect_true(evid %in% .ev$EVID)
      .subjects(data.frame(
        TIME = .ev$TIME,
        EVID = .ev$EVID,
        AMT = ifelse(is.na(.ev$AMT), 0, .ev$AMT),
        II = .ev$II,
        CMT = 1,
        DV = NA
      ))
    }
    .lagged <- .infusion(
      rxode2::rxode2({
        d / dt(depot) <- -depot
        d / dt(center) <- depot - 0.1 * center
        alag(depot) <- 0.5
      }),
      10112
    )
    .unlagged <- .infusion(
      rxode2::rxode2({
        d / dt(depot) <- -depot
        d / dt(center) <- depot - 0.1 * center
      }),
      10111
    )
    .ctl <- function(adj) {
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        outerOpt = "nlminb",
        sigdig = 8,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-12)
      )
    }
    .fit <- function(mod, dat, adj) suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj))))
    # the reason is the steady-state one, not a later one of a lag or an infusion
    .declines <- function(mod, dat) {
      .f0 <- .fit(mod, dat, FALSE)
      .f1 <- .fit(mod, dat, TRUE)
      expect_equal(as.integer(.f1$env$nAdjSeeded), 0L)
      expect_match(
        paste(unlist(.f1$env$declines$adjointGrad), collapse = " "),
        "a steady-state dose with an eta in a bioavailability or lag",
        fixed = TRUE
      )
      expect_equal(.foceiGradDirect(.f1), .foceiGradDirect(.f0), tolerance = 1e-7)
    }
    .declines(.mod("alag(depot) <- exp(tlag + eta.d)", "eta.d ~ 0.03"), .lagged)
    .declines(.mod("f(depot) <- exp(eta.d); alag(depot) <- exp(tlag)", "eta.d ~ 0.05"), .lagged)
    .declines(.mod("f(depot) <- exp(eta.d)", "eta.d ~ 0.05", lag = FALSE), .unlagged)
    # a constant infusion at a modeled rate
    .constant <- .subjects(data.frame(TIME = 0, EVID = 90113, AMT = 0, II = 0, CMT = 1, DV = NA))
    .declines(.mod("rate(depot) <- 8; f(depot) <- exp(eta.d)", "eta.d ~ 0.05", lag = FALSE), .constant)
  })

  # RATE = -1 with AMT = 0 and SS = 1 or 3: a steady-state constant infusion at the model's rate()
  test_that("a modeled-rate steady-state constant infusion is a dose of a modeled rate", {
    .dat <- function(evid, rate, ss, amt = 0) {
      data.frame(ID = 1, TIME = c(0, 1), EVID = c(evid, 0), AMT = c(amt, 0), RATE = c(rate, 0), SS = c(ss, 0), CMT = 1)
    }
    .kinds <- list(
      bolus = FALSE,
      infDur = FALSE,
      infRate = TRUE,
      infFixed = FALSE,
      infModel = TRUE,
      infModelRate = TRUE,
      infModelDur = FALSE
    )
    # an SS column, with AMT = 0 or NA
    for (.ss in c(1, 3)) {
      for (.amt in c(0, NA)) {
        expect_equal(.foceiAdjointDoseKinds(.dat(1, -1, .ss, .amt)), .kinds, info = paste(.ss, .amt))
      }
    }
    # classic EVIDs, which have no RATE
    for (.evid in c(90140, 90113)) {
      for (.amt in c(0, NA)) {
        .d <- .dat(.evid, 0, 0, .amt)
        .d$RATE <- NULL
        .d$SS <- NULL
        expect_equal(.foceiAdjointDoseKinds(.d), .kinds, info = paste(.evid, .amt))
      }
    }
  })
})
