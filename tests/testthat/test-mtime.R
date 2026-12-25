nmTest({
  # mtime() in a model used to break every fit: etTrans() materializes the
  # modeled times as EVID 10-99 records (TIME=0, AMT=NA) and $dataSav kept them,
  # so the estimation solves saw them as input doses with a missing amt (rxode2
  # now accepts them).  On top of that rxode2::rxS() drops the mtime()
  # assignment, so the generated models lost the modeled times and left the
  # mtime variable undefined (#919).
  # The fits that exercise the other estimation routines live in
  # test-mtime-fit.R (a weekly batch).
  .mkMtime <- function(useMtime, mtName = "t5") {
    .bdy <- c(
      "ka <- exp(tka + eta.ka)",
      "cl <- exp(tcl)",
      "v <- exp(tv)",
      if (useMtime) paste0("mtime(", mtName, ") <- 5"),
      if (useMtime) {
        paste0("kmult <- ifelse(t < ", mtName, ", 1.0, 2.0)")
      } else {
        "kmult <- ifelse(t < 5, 1.0, 2.0)"
      },
      "d/dt(depot) <- -ka * depot",
      "d/dt(center) <- ka * depot - kmult * cl / v * center",
      "cp <- center / v",
      "cp ~ add(add.sd)"
    )
    eval(parse(
      text = paste0(
        "function() {\n ini({tka <- 0.45; tcl <- -3.2; tv <- -1; eta.ka ~ 0.1; add.sd <- 0.7})\n",
        " model({\n",
        paste(.bdy, collapse = "\n"),
        "\n })\n}"
      )
    ))
  }

  .theo <- nlmixr2data::theo_sd

  test_that(".rxMtimeRhs() pulls the mtime declarations out of model text", {
    expect_equal(.rxMtimeRhs("d/dt(depot)=-ka*depot;\n"), character(0))
    expect_equal(.rxMtimeRhs("mtime(t5)=5;\nd/dt(depot)=-ka*depot;\n"), c(t5 = "5"))
    expect_equal(.rxMtimeRhs("mtime(t5)~5;\nmtime(tx)=2*THETA[1];\n"), c(t5 = "5", tx = "2*THETA[1]"))
  })

  test_that(".addMtimeLines() splices after the leading declarations", {
    .s <- new.env(parent = emptyenv())
    .s$..mtime <- "mtime(t5)~5"
    expect_equal(
      .addMtimeLines("param(a)\ncmt(x)\nd/dt(x)=-a*x\ncmt(cp)", .s),
      "param(a)\ncmt(x)\nmtime(t5)~5\nd/dt(x)=-a*x\ncmt(cp)"
    )
    # no leading declaration at all
    expect_equal(.addMtimeLines("d/dt(x)=-a*x", .s), "mtime(t5)~5\nd/dt(x)=-a*x")
    # nothing to add
    .s$..mtime <- character(0)
    expect_equal(.addMtimeLines("d/dt(x)=-a*x", .s), "d/dt(x)=-a*x")
  })

  test_that(".rxMtimeToAssign() loads the declaration as a suppressed assignment", {
    # no mtime: the text is handed to rxS() untouched
    expect_equal(.rxMtimeToAssign("d/dt(depot)=-ka*depot;\n"), "d/dt(depot)=-ka*depot;\n")
    expect_equal(.rxMtimeToAssign("mtime(t5)=5;\nd/dt(x)=-a*x;"), "t5~5;\nd/dt(x)=-a*x;")
    # every declaration form, and `~` so no generated model gains an output column
    expect_equal(.rxMtimeToAssign("mtime(t5)~5;\nmtime(tx)=2*THETA[1];"), "t5~5;\ntx~2*THETA[1];")
  })

  test_that("a comparison with an expression of a moving mtime() is a switch of its own", {
    # `t < tsw5 + 1` is not refused: the sensitivity load writes it as a
    # comparison with rx_tsw_1_, declared mtime() in the generated models
    skip_if_not(.rxSLoadsMtime() && .rxSHasTimeSwitch())
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- -3.2
        tv <- -1
        tsw <- 1.386
        eta.sw ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        mtime(tsw5) <- exp(tsw + eta.sw)
        kmult <- ifelse(t < tsw5 + 1, 1.0, 2.0)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - kmult * cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxUiDecompress(.mod())
    .s <- .ui$loadPruneSens
    .mt <- get("rx__d_dt_center__", .s)
    expect_match(paste(.mt), "rxLt\\((t|rx_time_pk), rx_tsw_1_\\)")
    expect_equal(paste(symengine::D(.mt, symengine::S("ETA_1_"))), "0")
    expect_match(.mtimeLinesStr(.s), "mtime(rx_tsw_1_)~1+exp(", fixed = TRUE)
    expect_equal(rxode2::rxModelVars(.ui$focei$inner)$nMtime, 2L)
    # without sensitivities (saem) the comparison is kept as written
    expect_equal(rxode2::rxModelVars(.ui$saemModel)$nMtime, 1L)
  })

  test_that("a switch at a modeled time that moves with a parameter is an event", {
    # `t < tsw5` with mtime(tsw5) <- exp(tsw + eta.sw) switches at the modeled
    # time.  The comparison keeps the mtime() variable (no smoothed derivative of
    # the step); rxode2's event sensitivities add the exact jump of the
    # sensitivities at the moving time.
    skip_if_not(.rxSLoadsMtime() && .rxSHasTimeSwitch())
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- -3.2
        tv <- -1
        tsw <- 1.386
        eta.sw ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        mtime(tsw5) <- exp(tsw + eta.sw)
        kmult <- ifelse(t < tsw5, 1.0, 2.0)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - kmult * cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .s <- rxode2::rxUiDecompress(.mod())$loadPruneSens
    .mt <- get("rx__d_dt_center__", .s)
    # a PK-type statement reads rx_time_pk with rxS(pkTime = TRUE) (#1167)
    expect_match(paste(.mt), "rxLt\\((t|rx_time_pk), tsw5\\)")
    expect_equal(paste(symengine::D(.mt, symengine::S("ETA_1_"))), "0")
    expect_match(.mtimeLinesStr(.s), "mtime(tsw5)~exp(", fixed = TRUE)
  })

  test_that("a switch at a moving time written without mtime() is an event too", {
    # `t < exp(tsw + eta.sw)` is loaded as a comparison with an internal
    # variable that the sensitivity models declare mtime(), so it gets the
    # same exact jump as the mtime() spelling
    skip_if_not(.rxSHasTimeSwitch())
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- -3.2
        tv <- -1
        tsw <- 1.386
        eta.sw ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        kmult <- ifelse(t < exp(tsw + eta.sw), 1.0, 2.0)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - kmult * cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxUiDecompress(.mod())
    .s <- .ui$loadPruneSens
    .mt <- get("rx__d_dt_center__", .s)
    expect_match(paste(.mt), "rxLt\\((t|rx_time_pk), rx_tsw_1_\\)")
    expect_equal(paste(symengine::D(.mt, symengine::S("ETA_1_"))), "0")
    expect_match(.mtimeLinesStr(.s), "mtime(rx_tsw_1_)~exp(", fixed = TRUE)
    # focei's models come from its sensitivity load
    expect_equal(rxode2::rxModelVars(.ui$focei$inner)$nMtime, 1L)
    expect_equal(rxode2::rxModelVars(.ui$focei$predOnly)$nMtime, 1L)
    # saem has no sensitivities and keeps the comparison as written
    expect_equal(rxode2::rxModelVars(.ui$saemModel)$nMtime, 0L)
  })

  test_that("a switch at a moving time with no exact jump warns and keeps the smoothed step", {
    skip_if_not(.rxSHasTimeSwitch())
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- -3.2
        tv <- -1
        tsw <- 1.386
        eta.sw ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        kmult <- ifelse(t - exp(tsw + eta.sw) < 0, 1.0, 2.0)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - kmult * cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    expect_warning(
      .s <- rxode2::rxUiDecompress(.mod())$loadPruneSens,
      "'t - exp(tsw + eta.sw) < 0'; its sensitivity uses the smoothed step and is approximate",
      fixed = TRUE
    )
    expect_length(.s$..tswOrd, 0L)
  })

  test_that(".rxMtimeDeps() walks back through the preceding assignments", {
    .lines <- c("a=1;", "b=a+2;", "mtime(tx)=b;", "c=3;")
    .lhs <- .rxLineLhs(.lines)
    expect_equal(.lhs, c("a", "b", NA, "c"))
    # tx depends on b, and b on a -- but not on c, which comes after it
    expect_setequal(.rxMtimeDeps(.lines, .lhs, 3L, "b"), c("a", "b"))
    # a name with no preceding assignment is a leaf (a parameter or covariate)
    expect_setequal(.rxMtimeDeps(.lines, .lhs, 3L, "WT/10"), "WT")
  })

  test_that("an mtime() variable with a dot in its name is loaded (#1189)", {
    # symengine::S() parses its argument, and a dotted name is a parse error;
    # nonmem2rx emits mtime(rx.mtime.1.) for every MTIME(1)
    .s <- new.env()
    .s$THETA_1_ <- symengine::Symbol("THETA_1_")
    .rxMtimeAssign("mtime(rx.mtime.1.)=exp(THETA[1]);\nmtime(mt.2)=rx.mtime.1.+1;\n", .s)
    expect_equal(.s$..mtime, c("mtime(rx.mtime.1.)~exp(THETA[1])", "mtime(mt.2)~1+rx.mtime.1."))

    .ui <- rxode2::rxUiDecompress(.mkMtime(TRUE, "rx.mtime.1.")())
    expect_equal(rxode2::rxModelVars(.ui$focei$inner)$nMtime, 1L)
    expect_equal(rxode2::rxModelVars(.ui$saemModel)$nMtime, 1L)
    expect_equal(rxode2::rxModelVars(.ui$nlmRxModel$predOnly)$nMtime, 1L)
    .ui2 <- rxode2::rxUiDecompress(.mkMtime(TRUE, "rx.mtime.1.")())
    expect_equal(rxode2::rxModelVars(.ui2$nlmeRxModel)$nMtime, 1L)
  })

  test_that("$dataSav with its mtime (EVID 10-99) records translates again", {
    .ui <- rxode2::rxode2(.mkMtime(TRUE))
    .et <- as.data.frame(rxode2::etTrans(
      .theo,
      .ui,
      addCmt = TRUE,
      dropUnits = TRUE,
      allTimeVar = TRUE,
      keepDosingOnly = FALSE
    ))
    expect_true(any(.et$EVID >= 10 & .et$EVID <= 99))

    .env <- new.env(parent = emptyenv())
    .env$table <- tableControl()
    .foceiPreProcessData(.theo, .env, .ui, rxode2::rxControl())
    expect_equal(sum(.env$dataSav$EVID == 0), sum(.theo$EVID == 0))
    # every solve translates it again, which has to give the same records
    .mt <- function(d) sum(d$EVID >= 10 & d$EVID <= 99)
    expect_equal(.mt(.env$dataSav), .mt(.et))
    .again <- as.data.frame(rxode2::etTrans(
      .env$dataSav,
      .ui,
      addCmt = TRUE,
      dropUnits = TRUE,
      allTimeVar = TRUE,
      keepDosingOnly = FALSE
    ))
    expect_equal(.again[, c("TIME", "EVID", "AMT")], .et[, c("TIME", "EVID", "AMT")])
  })

  test_that("every generated model keeps the mtime() declaration", {
    .ui <- rxode2::rxUiDecompress(.mkMtime(TRUE)())
    .f <- .ui$focei
    for (.m in c("inner", "predOnly", "predNoLhs")) {
      expect_equal(rxode2::rxModelVars(.f[[.m]])$nMtime, 1L, info = paste0("focei ", .m, " keeps mtime()"))
    }
    expect_equal(rxode2::rxModelVars(.ui$saemModel)$nMtime, 1L)
    expect_equal(rxode2::rxModelVars(.ui$saemModelPred$predOnly)$nMtime, 1L)
    expect_equal(rxode2::rxModelVars(.ui$nlmRxModel$predOnly)$nMtime, 1L)
    # it is emitted suppressed, so it adds no output column that would shift
    # the positional lhs layout inner.cpp reads
    expect_false("t5" %in% rxode2::rxModelVars(.f$inner)$lhs)
    # nlme off a FRESH ui: building the focei bundle caches focei's own predDf
    # on the ui, which the nlme builder does not accept
    .ui2 <- rxode2::rxUiDecompress(.mkMtime(TRUE)())
    expect_equal(rxode2::rxModelVars(.ui2$nlmeRxModel)$nMtime, 1L)
  })

  test_that("focei fits a model with mtime() and matches an independent solve", {
    .ctl <- foceiControl(
      print = 0,
      maxOuterIterations = 0,
      maxInnerIterations = 0,
      covMethod = "",
      calcTables = TRUE,
      sigdig = 8,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
    )
    .fit <- nlmixr2(.mkMtime(TRUE), .theo, est = "focei", control = .ctl)
    expect_true(inherits(.fit, "nlmixr2FitData"))
    # the mtime records are model output, not data: no extra DV=NA rows
    .df <- as.data.frame(.fit)
    expect_equal(nrow(.df), sum(.theo$EVID == 0))
    expect_false(anyNA(.df$DV))
    # the declaration is emitted suppressed, so the mtime variable is not an
    # output of the solve and does not reach the table either
    expect_false("t5" %in% names(.df))

    # PRED at eta=0 must reproduce an independent rxode2 solve.  The reference is
    # plain rxode2 model text writing the same switch with a literal 5 instead of
    # the mtime variable, so it needs none of the machinery under test, emits no
    # mtime records, and goes nowhere near the UI/estimation pipeline.
    .mod <- rxode2::rxode2("
      ka=exp(tka);cl=exp(tcl);v=exp(tv);
      kmult=ifelse(t<5,1,2);
      d/dt(depot)=-ka*depot;
      d/dt(center)=ka*depot-kmult*cl/v*center;
      cp=center/v;")
    .s <- suppressWarnings(
      rxode2::rxSolve(
        .mod,
        c(tka = 0.45, tcl = -3.2, tv = -1),
        .theo,
        atol = 1e-10,
        rtol = 1e-10,
        returnType = "data.frame"
      )
    )
    expect_equal(nrow(.s), nrow(.df))
    expect_equal(.df$PRED, .s$cp, tolerance = 1e-5)
  })
})
