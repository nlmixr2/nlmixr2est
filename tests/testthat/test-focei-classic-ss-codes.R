nmTest({
  # classic EVIDs write SS = 3 with the flags 11, 12 and 13 (rxode2's getWh() reads them as 10, 9 and 40): every
  # gate that decides on steady state from a classic EVID has to treat them as the SS = 1 codes
  test_that("classic SS = 3 flags are read as their SS = 1 forms", {
    expect_equal(
      .foceiClassicDoseFlag(c(109, 110, 140, 111, 112, 113, 10111, 101, 119, 120, NA)),
      c(9, 10, 40, 10, 9, 40, 10, 1, 19, 20, NA)
    )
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
    for (.p in list(c(110, 111), c(109, 112), c(10110, 10111), c(10109, 10112), c(10140, 10113))) {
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
    .mod <- function(dose, eta) {
      .src <- c(
        sprintf("ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; tlag <- -0.7; eta.cl ~ 0.1; %s; add.sd <- 0.5 })", eta),
        "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)",
        sprintf("  %s", dose),
        "  d/dt(depot) <- -ka * depot",
        "  d/dt(center) <- ka * depot - cl / v * center",
        "  cp <- center / v; cp ~ add(add.sd) })"
      )
      eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
    }
    # an SS = 3 infusion of 100 at rate 25 every 12 into the lagged depot, as rxode2 translates it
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
      rxode2::rxode2({
        d / dt(depot) <- -depot
        d / dt(center) <- depot - 0.1 * center
        alag(depot) <- 0.5
      }),
      addCmt = TRUE
    )
    .ev <- as.data.frame(.ev)
    .ev <- .ev[.ev$EVID != 0, ]
    expect_true(10112 %in% .ev$EVID)
    .t <- c(0.5, 2, 4.3, 8, 11.5, 15)
    .dat <- do.call(
      rbind,
      lapply(1:4, function(.i) {
        rbind(
          data.frame(
            ID = .i,
            TIME = .ev$TIME,
            EVID = .ev$EVID,
            AMT = ifelse(is.na(.ev$AMT), 0, .ev$AMT),
            II = .ev$II,
            CMT = 1,
            DV = NA
          ),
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
    .fit <- function(mod, adj) suppressMessages(suppressWarnings(nlmixr2(mod, .dat, "focei", .ctl(adj))))
    for (.m in list(
      .mod("alag(depot) <- exp(tlag + eta.d)", "eta.d ~ 0.03"),
      .mod("f(depot) <- exp(eta.d); alag(depot) <- exp(tlag)", "eta.d ~ 0.05")
    )) {
      .f0 <- .fit(.m, FALSE)
      .f1 <- .fit(.m, TRUE)
      expect_equal(as.integer(.f1$env$nAdjSeeded), 0L)
      expect_equal(.foceiGradDirect(.f1), .foceiGradDirect(.f0), tolerance = 1e-7)
    }
  })
})
