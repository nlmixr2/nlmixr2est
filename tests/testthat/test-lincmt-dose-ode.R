# An estimated rate(), dur(), f() or alag() of a linCmt() compartment, for the methods and doses linCmt() fitted
# wrongly: the fit equals that of the same model written as ODEs
nmTest({
  .dose <- c(
    rate = "rate(central) <- exp(tp + eta.p)",
    dur = "dur(central) <- exp(tp + eta.p)",
    f = "f(central) <- exp(tp + eta.p)",
    alag = "alag(central) <- exp(tp + eta.p)"
  )
  .tp <- c(rate = 2.7, dur = 0.8, f = -0.3, alag = -0.6)
  .mod <- function(lin, par, cov = FALSE, eta = TRUE, cl = FALSE) {
    .txt <- paste0(
      "function() {\n ini({ tcl <- -0.5; tv <- 1.4; tp <- ",
      .tp[[par]],
      "; eta.cl ~ 0.06; eta.p ~ 0.09; add.sd <- 0.4 })\n model({ cl <- exp(tcl + eta.cl",
      if (cov) " + 0.75 * log(WT / 70)",
      "); v <- exp(tv)\n ",
      .dose[[par]],
      "\n ",
      if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
      "\n cp ~ add(add.sd) })\n}"
    )
    if (!eta) {
      # cl: keep the eta of the clearance
      .n <- if (cl) "eta\\.p" else "eta\\.(cl|p)"
      .txt <- gsub(paste0(" \\+ ", .n), "", gsub(paste0(.n, " ~ [0-9.]+;"), "", .txt))
    }
    eval(parse(text = .txt))
  }
  # observations of the model itself, with fixed etas
  .data <- function(par, rate, ss, cov = FALSE) {
    .n <- 6L
    .tm <- c(0.4, 1.1, 2.3, 4.4, 6.6, 9.4)
    .d <- do.call(
      rbind,
      lapply(seq_len(.n), function(i) {
        .r <- data.frame(ID = i, TIME = c(0, .tm), AMT = 0, RATE = 0, II = 0, SS = 0, EVID = 0, CMT = 1)
        .r[1, c("AMT", "RATE", "II", "SS", "EVID")] <- c(60, rate, 12 * ss, ss, 1)
        .r$WT <- 50 + 6 * i + if (cov) 2 * .r$TIME else 0
        .r
      })
    )
    .par <- data.frame(
      id = seq_len(.n),
      tcl = -0.5,
      tv = 1.4,
      tp = .tp[[par]] + 0.1,
      eta.cl = c(-0.2, 0.1, 0.25, -0.1, 0, 0.15),
      eta.p = c(0.3, -0.25, 0.1, -0.1, 0.2, -0.3)
    )
    .s <- rxode2::rxSolve(
      suppressMessages(rxode2::rxode2(.mod(FALSE, par, cov)))$simulationModel,
      cbind(.par, add.sd = 0, rxerr.cp = 0),
      .d,
      returnType = "data.frame",
      addDosing = FALSE
    )
    .d$DV <- NA_real_
    .d$DV[.d$EVID == 0] <- .s$cp + rep(c(0.3, -0.2, 0.1, -0.3, 0.2, -0.1), .n)
    .d
  }
  .fit <- function(mod, data, est = "focei", calcTables = FALSE, ...) {
    .ctl <- switch(
      est,
      nlm = nlmControl,
      bfgs = optimControl,
      saem = function(...) saemControl(nBurn = 30L, nEm = 20L, ...),
      impmap = function(...) impmapControl(nIter = 10L, ...),
      its = function(...) itsControl(nIter = 10L, ...),
      emvi = emviControl,
      fbvi = fbviControl,
      foceiControl
    )
    .w <- character(0)
    .f <- withCallingHandlers(
      suppressMessages(nlmixr2(
        mod,
        data,
        est,
        .ctl(
          print = 0L,
          covMethod = "",
          calcTables = calcTables,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, ssAtol = 1e-10, ssRtol = 1e-10),
          ...
        )
      )),
      warning = function(w) {
        .w <<- c(.w, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(
      fit = .f,
      warn = c(.w, unlist(.f$runInfo)),
      asOde = any(grepl("solved as ODEs: no exact linCmt() sensitivity", c(.w, unlist(.f$runInfo)), fixed = TRUE))
    )
  }

  # the reason of the ODE form left, by the installed rxode2lincmt
  .dirs <- .rxFoceiLinCmtDoseDirs()
  .cases <- data.frame(
    par = c("rate", "rate", "dur", "dur", "f", "f", "alag"),
    rate = c(-1, -1, -2, -2, 20, 20, 20),
    ss = c(0, 1, 0, 1, 0, 1, 1)
  )
  for (.i in seq_len(nrow(.cases))) {
    .c <- .cases[.i, ]
    test_that(paste0("the fit equals the ODE model's: ", .c$par, "(), ss = ", .c$ss), {
      .d <- .data(.c$par, .c$rate, .c$ss)
      .l <- .fit(.mod(TRUE, .c$par), .d, maxOuterIterations = 0L)
      .o <- .fit(.mod(FALSE, .c$par), .d, maxOuterIterations = 0L)
      expect_equal(.l$asOde, !.dirs)
      expect_gt(sd(.o$fit$eta$eta.p), 0.05)
      expect_equal(.l$fit$eta$eta.p, .o$fit$eta$eta.p, tolerance = 1e-3)
      expect_equal(.l$fit$objf, .o$fit$objf, tolerance = 1e-5)
    })
  }

  test_that("a time-varying covariate with a steady-state dose: SS column and classic event ids", {
    .same <- function(par, data) {
      .objf <- function(lin) .fit(.mod(lin, par, TRUE), data, maxOuterIterations = 0L)$fit$objf
      expect_equal(.objf(TRUE), .objf(FALSE), tolerance = 1e-5)
    }
    for (.p in c("f", "alag")) {
      .d <- .data(.p, 0, 1, cov = TRUE)
      .same(.p, .d)
      .d$EVID[.d$EVID == 1] <- 110
      .same(.p, .d[, !(names(.d) %in% c("SS", "RATE", "CMT"))])
    }
  })

  test_that("a lag that changes between bolus doses equals the ODE model", {
    .d <- .data("alag", 0, 0)
    .d <- rbind(.d, transform(.d[.d$EVID == 1, ], TIME = 5))
    .d <- .d[order(.d$ID, .d$TIME), ]
    .d$WT <- ifelse(.d$TIME < 5, 60, 110)
    .lag <- function(lin) {
      .m <- deparse(.mod(lin, "alag"))
      eval(parse(text = gsub("exp(tp + eta.p)", "exp(tp + eta.p) * (WT / 70)", .m, fixed = TRUE)))
    }
    .l <- .fit(.lag(TRUE), .d, maxOuterIterations = 0L)
    expect_true(.l$asOde)
    expect_equal(.l$fit$objf, .fit(.lag(FALSE), .d, maxOuterIterations = 0L)$fit$objf, tolerance = 1e-5)
  })

  test_that("an eta with a fixed variance on rate() equals the ODE model", {
    .d <- .data("rate", -1, 0)
    .fixed <- function(lin) {
      .m <- deparse(.mod(lin, "rate"))
      .m <- gsub("eta.p ~ 0.09", "eta.p ~ fix(0.09)", .m, fixed = TRUE)
      eval(parse(text = gsub("tp <- 2.7", "tp <- fix(2.7)", .m, fixed = TRUE)))
    }
    .l <- .fit(.fixed(TRUE), .d, maxOuterIterations = 0L)
    .o <- .fit(.fixed(FALSE), .d, maxOuterIterations = 0L)
    expect_equal(.l$asOde, !.dirs)
    expect_gt(sd(.l$fit$eta$eta.p), 0.05)
    expect_equal(.l$fit$objf, .o$fit$objf, tolerance = 1e-5)
  })

  # a theta without an eta in a dose: its value never left the start
  for (.est in c("impmap", "its", "emvi", "fbvi", "nlm", "bfgs")) {
    test_that(paste0("a lag without an eta moves as in the ODE model: ", .est), {
      .pop <- .est %in% c("nlm", "bfgs")
      .d <- .data("alag", 0, 0)
      .l <- .fit(.mod(TRUE, "alag", eta = FALSE, cl = !.pop), .d, .est)
      .o <- .fit(.mod(FALSE, "alag", eta = FALSE, cl = !.pop), .d, .est)
      # an rxode2 with rxS(linCmtLag=) gives this lag a derivative, and linCmt() is kept
      expect_equal(.l$asOde, !.foceiLinCmtHasLagChain())
      expect_gt(abs(.l$fit$theta[["tp"]] + 0.6), 0.001)
      expect_equal(.l$fit$theta, .o$fit$theta, tolerance = 1e-3)
    })
  }

  for (.p in names(.tp)) {
    test_that(paste0("saem moves a theta that enters only ", .p, "(), and keeps linCmt()"), {
      .d <- .data(.p, c(rate = -1, dur = -2, f = 0, alag = 0)[[.p]], 0)
      .l <- .fit(.mod(TRUE, .p, eta = FALSE, cl = TRUE), .d, "saem")
      .o <- .fit(.mod(FALSE, .p, eta = FALSE, cl = TRUE), .d, "saem")
      expect_false(.l$asOde)
      expect_true(any(grepl("numerical \\(newton\\).*tp", .l$fit$runInfo)))
      expect_equal(rxode2::.rxLinNcmt(.l$fit$ui)[["numLin"]] > 0, TRUE)
      expect_gt(abs(.l$fit$theta[["tp"]] - .tp[[.p]]), 0.001)
      expect_equal(.l$fit$theta, .o$fit$theta, tolerance = 0.02)
    })
  }

  test_that("the CWRES of a saem fit with an eta on rate() equal the ODE model's", {
    .d <- .data("rate", -1, 0)
    .l <- suppressMessages(addCwres(.fit(.mod(TRUE, "rate"), .d, "saem", calcTables = TRUE)$fit))
    # the ODE model at the same estimates and etas
    .o <- suppressMessages(rxode2::rxode2(.mod(FALSE, "rate")))
    .h <- 1e-4
    .p <- cbind(as.data.frame(as.list(.l$theta)), id = seq_len(6L), .l$eta[, -1], rxerr.cp = 0)
    .cp <- function(cl = 0, p = 0) {
      .q <- .p
      .q$eta.cl <- .q$eta.cl + cl
      .q$eta.p <- .q$eta.p + p
      rxode2::rxSolve(
        .o$simulationModel,
        .q,
        .d,
        returnType = "data.frame",
        addDosing = FALSE,
        atol = 1e-10,
        rtol = 1e-10
      )$cp
    }
    .e <- .l$eta[rep(seq_len(6L), each = 6L), ]
    .cpred <- .cp() -
      (.cp(cl = .h) - .cp(cl = -.h)) / (2 * .h) * .e$eta.cl -
      (.cp(p = .h) - .cp(p = -.h)) / (2 * .h) * .e$eta.p
    expect_equal(.l$CPRED, .cpred, tolerance = 1e-3)
  })

  # an oral model with a lag, doses into both compartments
  .oral <- function(lin) {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- 0.5; tv <- 2; tka <- 0; tp <- -1; eta.cl ~ 0.06; eta.p ~ 0.09; add.sd <- 0.3 })\n",
        " model({ cl <- exp(tcl + eta.cl + 0.75 * log(WT / 70)); v <- exp(tv); ka <- exp(tka)\n",
        " alag(depot) <- exp(tp + eta.p)\n",
        if (lin) {
          " cp <- linCmt(cl, v, ka)"
        } else {
          " d/dt(depot) <- -ka * depot\n d/dt(central) <- ka * depot - cl / v * central\n cp <- central / v"
        },
        "\n cp ~ add(add.sd) })\n}"
      )
    ))
  }
  .tm <- c(0.7, 1.9, 4.3, 7.7, 12.9, 14.6, 19.7)
  .oralData <- do.call(
    rbind,
    lapply(1:4, function(i) {
      .r <- data.frame(ID = i, TIME = c(0, 11.8, .tm), AMT = c(100, 80, 0 * .tm), EVID = c(101, 201, 0 * .tm))
      .r$DV <- ifelse(.r$EVID == 0, 5 + i + sin(.r$TIME), NA)
      .r$WT <- 60 + 3 * i + 2 * .r$TIME
      .r[order(.r$TIME), ]
    })
  )

  test_that("doses into both compartments with a time-varying covariate, by classic event ids", {
    .d <- .oralData
    .l <- .fit(.oral(TRUE), .d, maxOuterIterations = 0L)
    expect_true(.l$asOde)
    expect_equal(.l$fit$objf, .fit(.oral(FALSE), .d, maxOuterIterations = 0L)$fit$objf, tolerance = 1e-5)
  })

  test_that("fast = TRUE with doses into both compartments equals the ODE model", {
    .d <- transform(.oralData, WT = 60 + 3 * ID)
    .l <- .fit(.oral(TRUE), .d, fast = TRUE)
    # by the installed packages: linCmt() with its analytic gradient, or the ODE form
    expect_equal(.l$fit$objf, .fit(.oral(FALSE), .d, fast = TRUE)$fit$objf, tolerance = 1e-4)
    # all doses into the compartment with the lag: the older linCmt() terms are right
    .d <- .d[.d$EVID != 201, ]
    if (!.dirs) {
      expect_false(.fit(.oral(TRUE), .d, fast = TRUE, maxOuterIterations = 0L)$asOde)
    }
  })

  test_that("missing EVID on the observations is read as 0", {
    .d <- .oralData[.oralData$EVID != 201, ]
    .na <- transform(.d, EVID = ifelse(EVID == 0, NA, EVID))
    .f <- function(data) .fit(.oral(TRUE), data, maxOuterIterations = 0L)$fit$objf
    expect_equal(.f(.na), .f(.d), tolerance = 1e-8)
  })

  test_that("a bare linCmt() endpoint next to another one, and one endpoint by its number", {
    local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() FALSE)
    .m <- function(ends, pd = "; pd.sd <- 0.4") {
      eval(parse(
        text = paste0(
          "function() {\n ini({ tcl <- 0.5; tv <- 2; tq <- 0.3; tv2 <- 2.2; tka <- 0; tp <- 3.5; eta.cl ~ 0.06\n",
          " eta.p ~ 0.09; add.sd <- 0.3",
          pd,
          " })\n model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n",
          " q <- exp(tq); v2 <- exp(tv2); ka <- exp(tka); rate(depot) <- exp(tp + eta.p)\n ",
          ends,
          " })\n}"
        )
      ))
    }
    .tm <- c(1, 3, 6, 10)
    .d <- do.call(
      rbind,
      lapply(1:4, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, AMT = 100, RATE = -1, EVID = 1, CMT = "depot", DV = NA),
          data.frame(ID = i, TIME = .tm, AMT = 0, RATE = 0, EVID = 0, CMT = "rxLinCmt", DV = 4 + sin(i + .tm)),
          data.frame(ID = i, TIME = .tm, AMT = 0, RATE = 0, EVID = 0, CMT = "eff", DV = 9 + sin(i + .tm))
        )
      })
    )
    .d <- .d[order(.d$ID, .d$TIME), ]
    .two <- .fit(.m("linCmt() ~ add(add.sd)\n eff <- 5 + central / v\n eff ~ add(pd.sd)"), .d, maxOuterIterations = 0L)
    expect_true(.two$asOde)
    expect_gt(sd(.two$fit$eta$eta.p), 0)
    # the number of the only endpoint does not matter
    .d <- .d[.d$CMT != "eff", ]
    .one <- .m("cp <- linCmt()\n cp ~ add(add.sd)", "")
    .d$CMT <- ifelse(.d$EVID == 1, 1, 3)
    .l <- .fit(.one, .d, maxOuterIterations = 0L)
    expect_true(.l$asOde)
    expect_gt(sd(.l$fit$eta$eta.p), 0)
    .d2 <- transform(.d, CMT = ifelse(EVID == 1, 1, 2))
    expect_equal(.l$fit$objf, .fit(.one, .d2, maxOuterIterations = 0L)$fit$objf, tolerance = 1e-6)
  })

  test_that("steady state with an estimated lag and f(), and other classic ids, equal the ODE model", {
    .m <- function(lin) {
      eval(parse(
        text = sub(" alag(depot)", " f(depot) <- exp(eta.cl)\n alag(depot)", deparse(.oral(lin)), fixed = TRUE)
      ))
    }
    .id <- function(evid, ii) {
      .d <- transform(.oralData[.oralData$EVID != 201, ], WT = 70, II = 0)
      .first <- which(.d$TIME == 0)
      .new <- .d[rep(.first, each = length(evid)), ]
      .new$EVID <- evid
      .new$II <- ii
      .new$AMT[.new$EVID == 130] <- 0
      .new$TIME[.new$EVID == 130] <- 16
      .d <- rbind(.new, .d[-.first, ])
      .d[order(.d$ID, .d$TIME), ]
    }
    for (.d in list(.id(c(109, 101), c(12, 0)), .id(111, 12), .id(c(101, 130), 0))) {
      .l <- .fit(.m(TRUE), .d, maxOuterIterations = 0L)
      expect_equal(.l$asOde, !.dirs || !(109 %in% .d$EVID))
      expect_equal(.l$fit$objf, .fit(.m(FALSE), .d, maxOuterIterations = 0L)$fit$objf, tolerance = 1e-5)
    }
  })

  test_that("a fit solved as ODEs reads the user's own compartment numbers", {
    local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() FALSE)
    .m <- function() {
      ini({
        tcl <- 0.5
        tv <- 2
        tq <- 0.3
        tv2 <- 2.2
        tka <- 0
        e0 <- 5
        tp <- 3.5
        eta.cl ~ 0.06
        eta.p ~ 0.09
        add.sd <- 0.3
        pd.sd <- 0.4
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        q <- exp(tq)
        v2 <- exp(tv2)
        ka <- exp(tka)
        rate(depot) <- exp(tp + eta.p)
        cp <- linCmt()
        eff <- e0 + cp
        cp ~ add(add.sd)
        eff ~ add(pd.sd)
      })
    }
    .tm <- c(1, 3, 6, 10)
    .d <- do.call(
      rbind,
      lapply(1:4, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, AMT = 100, RATE = -1, EVID = 1, CMT = 1, DV = NA),
          data.frame(ID = i, TIME = .tm, AMT = 0, RATE = 0, EVID = 0, CMT = 3, DV = 4 + sin(i + .tm)),
          data.frame(ID = i, TIME = .tm, AMT = 0, RATE = 0, EVID = 0, CMT = 4, DV = 9 + sin(i + .tm))
        )
      })
    )
    .d <- .d[order(.d$ID, .d$TIME, .d$CMT), ]
    .check <- function(fit) {
      .p <- as.data.frame(predict(fit, .d))
      .y <- .p$pred
      .n <- .d$CMT[.d$EVID == 0]
      expect_equal(.y[.n == 4], .y[.n == 3] + fit$theta[["e0"]], tolerance = 1e-5)
      .s <- as.data.frame(rxode2::rxSolve(fit, .d, nStud = 1))
      expect_equal(nrow(.s), nrow(.p))
      .a <- as.data.frame(suppressWarnings(augPred(fit)))
      expect_setequal(as.character(.a$Endpoint), c("cp", "eff"))
    }
    # numbers: the translation would change them
    .l <- .fit(.m, .d, calcTables = TRUE, maxOuterIterations = 0L)
    expect_false(.l$asOde)
    expect_true(any(grepl("name the compartments", .l$warn, fixed = TRUE)))
    .check(.l$fit)
    # names: solved as ODEs
    .d$cond <- c("depot", "", "cp", "eff")[.d$CMT]
    .n <- .d
    .n$CMT <- .n$cond
    .n$cond <- NULL
    .l <- .fit(.m, .n, calcTables = TRUE, maxOuterIterations = 0L)
    expect_true(.l$asOde)
    expect_setequal(as.character(as.data.frame(suppressWarnings(augPred(.l$fit)))$Endpoint), c("cp", "eff"))
    .p <- as.data.frame(predict(.l$fit, .n))$pred
    .k <- .n$CMT[.n$EVID == 0]
    # new data by the user's own numbers, also of the second endpoint alone
    expect_equal(as.data.frame(predict(.l$fit, .d[, names(.n)]))$pred, .p, tolerance = 1e-8)
    .second <- .d$CMT == 4 | .d$EVID == 1
    expect_equal(as.data.frame(predict(.l$fit, .d[.second, names(.n)]))$pred, .p[.k == "eff"], tolerance = 1e-8)
    expect_error(suppressMessages(nlmixr2(.l$fit$ui, .d[, names(.n)], "focei")), "name the compartments")
    expect_equal(.p[.k == "eff"], .p[.k == "cp"] + .l$fit$theta[["e0"]], tolerance = 1e-5)
  })
})

test_that("every estimation method has a verdict for a dosing parameter of linCmt()", {
  local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() FALSE)
  .ui <- suppressMessages(rxode2::rxode2(function() {
    ini({
      tcl <- 0.5
      tv <- 2
      tka <- 0
      tlag <- -1
      trate <- 3
      eta.cl ~ 0.1
      eta.rate ~ 0.1
      add.sd <- 0.3
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      ka <- exp(tka)
      alag(depot) <- exp(tlag)
      rate(depot) <- exp(trate + eta.rate)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }))
  .d <- data.frame(id = 1, time = 0:1, amt = c(1, 0), rate = c(-1, 0), evid = c(1, 0), cmt = c(1, 2))
  .verdict <- function(est) {
    if (!(est %in% .linCmtOdeEstFamily)) {
      return("none")
    }
    paste(sort(names(.linCmtDoseNoSens(.ui, est, .d, list()))), collapse = " ")
  }
  .all <- sub(
    "nlmixr2Est.",
    "",
    ls(asNamespace("nlmixr2est"), pattern = "^nlmixr2Est[.]", all.names = TRUE),
    fixed = TRUE
  )
  .base <- c("focei", "foce", "focep", "laplace", "agq")
  .fast <- c("foceif", "focef", "focepf", "flaplace", "fagq", "agqf")
  .want <- c(
    # an eta: no sensitivity to rate()
    stats::setNames(
      rep("rate", 38L),
      c(
        c(.base, paste0("m", .base), paste0("i", .base)),
        c(.fast, paste0("m", .fast), paste0("i", .fast)),
        c("afoceif", "fo", "foi", "posthoc", "vae")
      )
    ),
    stieltjes = "rate",
    # and a theta without an eta: the lag as well
    stats::setNames(rep("lag rate", 8L), c("impmap", "imp", "its", "qrpem", "emvi", "fbvi", "npag", "npb")),
    stats::setNames(rep("lag rate", 4L), c("mnpag", "inpag", "mnpb", "inpb")),
    stats::setNames(
      rep("lag rate", 9L),
      c("nlm", "nlminb", "n1qn1", "lbfgsb3c", "nls", "trust", "bfgs", "cg", "lbfgsb")
    ),
    # no derivative used
    stats::setNames(rep("", 7L), c("bobyqa", "newuoa", "uobyqa", "optim", "neldermead", "sann", "brent")),
    # saem: in its Newton model; nlme: not covered; the others do not estimate
    stats::setNames(
      rep("none", 9L),
      c("saem", "nlme", "default", "output", "rxSolve", "simulate", "simulation", "predict", "ipred")
    )
  )
  # a new method needs a verdict here
  expect_length(setdiff(.all, names(.want)), 0L)
  for (.e in intersect(names(.want), .all)) {
    expect_equal(.verdict(.e), .want[[.e]], info = .e)
  }
})

test_that("event data are read with missing and text event ids", {
  .d <- data.frame(ID = 1, TIME = 0:2, AMT = c(1, NA, NA), EVID = c(1, NA, NA), CMT = 1)
  expect_equal(.linCmtDoseKinds(.d), "bolus")
  expect_equal(nrow(.rxFoceiCarryDoseRows(.d)), 1L)
  .d$EVID <- c("1", "0", "2")
  expect_equal(.linCmtDoseKinds(.d), c("bolus", "evid2"))
  expect_equal(nrow(.rxFoceiCarryDoseRows(.d)), 1L)
  .d$EVID <- c(10201, 0, 0)
  expect_equal(.rxFoceiCarryDoseRows(.d)$CMT, 2)
  expect_equal(.linCmtDoseKinds(.d), "inf")
  expect_null(.rxFoceiCarryDoseRows(.d[-1, ]))
  # every classic code of rxode2 (EVID0_*), and an unknown one
  .kind <- function(evid) {
    .d$EVID[1] <- evid
    .linCmtDoseKinds(.d)
  }
  expect_equal(vapply(c(101, 109, 110), .kind, ""), c("bolus", "ss", "ss"))
  for (.e in c(102, 108, 111:113, 119, 120, 130, 140, 150, 160, 177, 10109, 10110, 40101, 50101, 3:7)) {
    expect_equal(.kind(.e), "other", info = .e)
  }
  .d$EVID <- c(209, 201, 0)
  expect_equal(.rxFoceiCarryDoseRows(.d)$CMT, c(2, 2))
})

test_that("the dosing parameters that need the ODEs are read from the model and the data", {
  local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() FALSE)
  .ui <- function(...) {
    .m <- c(...)
    suppressMessages(rxode2::rxode2(eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.5; tp <- 0.1; eta.p ~ 0.1; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl); v <- 4; x <- tp + eta.p; y <- exp(x)\n ",
        paste(.m, collapse = "\n "),
        "\n cp <- linCmt(cl, v); cp ~ add(add.sd) })\n}"
      )
    ))))
  }
  .bol <- data.frame(id = 1, time = c(0, 1), amt = c(1, 0), evid = c(1, 0), wt = 70)
  .why <- function(model, est = "focei", data = .bol, ...) names(.linCmtDoseNoSens(.ui(model), est, data, list(...)))
  .f <- "f(central) <- y"
  .lag <- "alag(central) <- y"
  .classic <- function(evid) {
    .bol$evid[1] <- evid
    .bol
  }
  expect_equal(.why(c("rate(central) <- y", "f(central) <- 0.8")), "rate")
  .inf <- transform(.bol, rate = c(2, 0))
  expect_equal(.why(.f, data = .inf), "f")
  expect_equal(.why(.f, data = .classic(10101)), "f")
  expect_equal(.why(.f, data = .classic(110)), "f")
  .other <- c(
    list(transform(.inf, ss = c(1, 0)), transform(.bol, ss = c(2, 0))),
    lapply(c(3:6, 10110, 120, 140, 40101, 50101), .classic)
  )
  for (.d in .other) {
    expect_equal(.why(.f, data = .d), "f")
    expect_equal(.why(.lag, data = .d), "lag")
  }
  # models linCmt() fits right keep it
  for (.d in list(.bol, .classic(101), .bol[, -4], .classic(2))) {
    expect_null(.why(.f, data = .d))
    expect_null(.why(.lag, data = .d))
  }
  expect_null(.why(.lag, data = .inf))
  expect_null(.why("rate(central) <- exp(tp)"))
  for (.e in c("saem", "nlme")) {
    expect_null(.why("rate(central) <- y", .e))
  }
  expect_equal(.why("alag(central) <- exp(tp)", "npag"), "lag")
  expect_null(.why("alag(central) <- exp(tp)", "npag", nonMuThetaOpt = "bobyqa"))
  expect_null(.why("alag(central) <- exp(tp)", "vae"))
  expect_null(.why("alag(central) <- exp(tp)", "bobyqa"))
  expect_null(.why("alag(central) <- exp(tp)", "optim"))
  expect_equal(.why("alag(central) <- exp(tp)", "optim", method = "BFGS"), if (!.foceiLinCmtHasLagChain()) "lag")
})

test_that("every linCmt() translation to ODEs notes the user's compartment numbers", {
  .ui <- suppressMessages(rxode2::rxode2(function() {
    ini({
      tcl <- 0.5
      tv <- 2
      tq <- 0.3
      tv2 <- 2.2
      eta.cl ~ 0.1
      add.sd <- 0.3
      pd.sd <- 0.4
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      q <- exp(tq)
      v2 <- exp(tv2)
      cp <- linCmt()
      eff <- 5 + cp
      cp ~ add(add.sd)
      eff ~ add(pd.sd)
    })
  }))
  # .linCmtAsOde() is also the route of the carry cap (.uiApplyOdeLinCmtCarryCap())
  .r <- .linCmtAsOde(.ui, data.frame(cmt = c(1, 2, 3)))
  # central, endpoints 2 and 3; the ODE form has peripheral1 as 2
  expect_equal(.r$data$cmt, c(1, 3, 4))
  expect_equal(.r$ui$meta$linCmtCmt, c("central", "(endpoint 1)", "(endpoint 2)"))
  # new data by the user's numbers are renumbered, the fit's own data are not a second time
  expect_equal(.linCmtOdeUserCmt(.r$ui, "rxSolve", data.frame(cmt = c(1, 2, 3)))$data$cmt, c(1, 3, 4))
  expect_null(.linCmtOdeUserCmt(.r$ui, "rxSolve", .r$data))
  expect_null(.linCmtOdeUserCmt(.r$ui, "focei", .r$data))
})

test_that("a kernel with every dose derivative keeps linCmt(), except for the rows it has none for", {
  local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() TRUE)
  .ui <- function(par, cov = "") {
    suppressMessages(rxode2::rxode2(eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.5; tp <- 0.1; eta.cl ~ 0.1; eta.p ~ 0.1; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl + eta.cl", if (cov == "cl") " + 0.75 * log(WT / 70)", "); v <- 4\n ",
        par, "(central) <- exp(tp + eta.p", if (cov == "p") " + 0.2 * log(WT / 70)", ")\n",
        " cp <- linCmt(cl, v); cp ~ add(add.sd) })\n}"
      )
    ))))
  }
  .d <- function(rate = 0, ss = 0, evid = 1, wt = c(70, 70, 70)) {
    data.frame(
      id = 1,
      time = c(0, 1, 2),
      amt = c(1, 0, 0),
      rate = c(rate, 0, 0),
      ii = c(12 * (ss > 0), 0, 0),
      ss = c(ss, 0, 0),
      evid = c(evid, 0, 0),
      cmt = 1,
      WT = wt
    )
  }
  .ode <- function(ui, data, est = "focei") length(.linCmtDoseNoSens(ui, est, data)) > 0L
  .tv <- c(70, 75, 80)
  .rate <- c(f = 2, alag = 2, rate = -1, dur = -2)
  for (.p in names(.rate)) {
    .u <- .ui(.p)
    expect_false(.ode(.u, .d(.rate[[.p]])), info = .p)
    expect_false(.ode(.u, .d(.rate[[.p]], 1)), info = .p)
    expect_false(.ode(.u, .d(.rate[[.p]], 2)), info = .p)
    expect_false(.ode(.u, .d(.rate[[.p]], evid = 4)), info = .p)
    # a compartment turned off
    expect_true(.ode(.u, transform(.d(.rate[[.p]]), evid = c(1, 2, 0), cmt = c(1, -1, 1))), info = .p)
    # a covariate that nothing of the linCmt() call reads does not matter; one of the clearance only f() of a bolus
    # can take
    expect_false(.ode(.u, .d(.rate[[.p]], wt = .tv)), info = .p)
    expect_true(.ode(.ui(.p, "cl"), .d(.rate[[.p]], wt = .tv)), info = .p)
    expect_false(.ode(.ui(.p, "cl"), .d(.rate[[.p]])), info = .p)
    expect_true(.ode(.ui(.p, "p"), .d(.rate[[.p]], wt = .tv)), info = .p)
  }
  # beside a log-density: infusions at steady state with a lag or ss = 2
  for (.p in names(.rate)) {
    .u <- .ui(.p)
    expect_false(.ode(.u, .d(.rate[[.p]]), "laplace"), info = .p)
    expect_equal(.ode(.u, .d(.rate[[.p]], 1), "laplace"), .p == "alag", info = .p)
    expect_true(.ode(.u, .d(.rate[[.p]], 2), "laplace"), info = .p)
  }
  expect_false(.ode(.ui("f", "p"), .d(wt = .tv)))
  expect_false(.ode(.ui("f", "cl"), .d(wt = .tv)))
  expect_true(.ode(.ui("f", "cl"), .d(ss = 1, wt = .tv)))
  for (.p in c("f", "alag")) {
    expect_false(.ode(.ui(.p), .d(ss = 1)))
    expect_false(.ode(.ui(.p), .d(ss = 2)))
  }
})

test_that("a reset, replace or multiply record beside an estimated f() or rate() equals the ODE model", {
  skip_on_cran()
  .fit <- function(lin, par, evid) {
    .m <- eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.1; tv <- 2.3; tp <- ",
        c(f = -0.2, rate = 3.2)[[par]],
        "; eta.cl ~ 0.1; eta.p ~ 0.08; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n ",
        par,
        "(central) <- exp(tp + eta.p)\n ",
        if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
        "\n cp ~ add(add.sd) })\n}"
      )
    ))
    .tm <- c(0.83, 2.17, 5.31, 7.37, 13.13, 16.4)
    .d <- do.call(
      rbind,
      lapply(1:3, function(i) {
        .r <- data.frame(ID = i, TIME = c(0, 10.2, .tm), EVID = c(1, evid, 0 * .tm), CMT = 1, RATE = 0, DV = NA)
        .r$AMT <- c(100, c(0, 80, 30, 0.5)[evid - 2], 0 * .tm)
        if (par == "rate") {
          .r$RATE[.r$EVID %in% c(1, 4)] <- -1
        }
        .o <- .r$EVID == 0
        .r$DV[.o] <- 7 * exp(-0.06 * .tm) + 0.4 * sin(i + .tm)
        .r[order(.r$TIME), ]
      })
    )
    suppressMessages(suppressWarnings(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
      )
    )))
  }
  for (.p in c("f", "rate")) {
    for (.e in 3:6) {
      .l <- .fit(TRUE, .p, .e)
      expect_equal(.l$objf, .fit(FALSE, .p, .e)$objf, tolerance = 1e-5, info = paste(.p, .e))
      expect_equal(rxode2::.rxLinNcmt(.l$ui)[["numLin"]] > 0, .rxFoceiLinCmtDoseDirs(), info = paste(.p, .e))
    }
  }
})

# two doses; DN, the number of the dose, is dosenum() as a covariate
.lcVaryData <- function(ss = 0, wt = FALSE) {
  .tm <- c(0.83, 2.17, 5.31, 7.37, 13.13, 16.4)
  .d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      .r <- data.frame(ID = i, TIME = c(0, 12, .tm), EVID = c(1, 1, 0 * .tm), AMT = c(100, 80, 0 * .tm), CMT = 1)
      .r$SS <- c(ss, 0, 0 * .tm)
      .r$II <- 12 * .r$SS
      .r$DV <- c(NA, NA, 7 * exp(-0.06 * .tm) + 0.4 * sin(i + .tm))
      .r <- .r[order(.r$TIME), ]
      .r$DN <- cumsum(.r$EVID)
      .r$WT <- (50 + 8 * i) * if (wt) 1 + 0.02 * .r$TIME else 1
      .r
    })
  )
  .d
}
.lcVaryModel <- function(
  cl,
  v = "exp(tv + eta.v)",
  dose = "",
  lin = TRUE,
  ode = "d/dt(central) <- -cl / v * central"
) {
  eval(parse(
    text = paste0(
      "function() {\n ini({ tcl <- -0.1; tv <- 2.3; tp <- 0.1; eta.cl ~ 0.1; eta.v ~ 0.05; add.sd <- 0.4 })\n",
      " model({ x <- 1 + 0 * tp\n cl <- ",
      cl,
      "; v <- ",
      v,
      "\n ",
      dose,
      "\n ",
      if (lin) "cp <- linCmt()" else paste0(ode, "\n cp <- central / v"),
      "\n cp ~ add(add.sd) })\n}"
    )
  ))
}
.lcVaryFit <- function(model, data, est = "focei", ...) {
  .ctl <- if (est == "foceif") {
    foceiControl
  } else if (est == "laplace") {
    laplaceControl
  } else {
    foceiControl
  }
  suppressMessages(suppressWarnings(nlmixr2(
    model,
    data,
    est,
    .ctl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      epsilon = 1e-9,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
      ...
    )
  )))
}

test_that("a linCmt() parameter an eta moves differently from record to record equals the ODE model", {
  skip_on_cran()
  .d <- .lcVaryData()
  .tv <- .lcVaryData(wt = TRUE)
  .num <- "exp(tcl + eta.cl) * (1 + 0.3 * (dosenum() > 1))"
  .case <- list(
    # a function of the dose history, alone and beside a covariate the carry follows
    list(.num, "exp(tv + eta.v)", .d, FALSE),
    list(sub("eta.cl", "eta.cl + 0.75 * log(WT / 70)", .num, fixed = TRUE), "exp(tv + eta.v)", .tv, FALSE),
    # the one name that rxode2 reads without parentheses too
    list("exp(tcl + eta.cl) * (1 + 0.03 * tlast)", "exp(tv + eta.v)", .d, FALSE),
    # one eta in two parameters that change with a covariate: no carry pair
    list(
      "exp(tcl + 0.75 * log(WT / 70)) * exp(eta.cl)",
      "exp(tv + eta.v + 0.3 * log(WT / 70)) * exp(eta.cl)",
      .tv,
      FALSE
    ),
    # the parameter changes, its derivative does not: linCmt() is right
    list("exp(tcl) * (1 + 0.3 * (dosenum() > 1)) + 0.3 * eta.cl", "exp(tv + eta.v)", .d, TRUE)
  )
  for (.x in .case) {
    .m <- .lcVaryModel(.x[[1]], .x[[2]])
    for (.est in c("focei", "laplace")) {
      .l <- .lcVaryFit(.m, .x[[3]], .est)
      .o <- .lcVaryFit(
        .lcVaryModel(gsub("dosenum()", "DN", .x[[1]], fixed = TRUE), .x[[2]], lin = FALSE),
        .x[[3]],
        .est
      )
      expect_equal(.l$objf, .o$objf, tolerance = 1e-5, info = paste(.x[[1]], .est))
      expect_equal(rxode2::.rxLinNcmt(.l$ui)[["numLin"]] > 0, .x[[4]], info = paste(.x[[1]], .est))
    }
  }
  # a method that moves the thetas by their sensitivities, without an eta
  .ui <- function(cl) {
    suppressMessages(rxode2::rxode2(eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.1; tv <- 2.3; add.sd <- 0.4 })\n model({ cl <- ", cl,
        "; v <- exp(tv)\n cp <- linCmt(cl, v); cp ~ add(add.sd) })\n}"
      )
    ))))
  }
  expect_named(.linCmtDoseNoSens(.ui("exp(tcl) * (1 + 0.3 * (dosenum() > 1))"), "nlm", .d), "'tcl'")
  expect_null(.linCmtDoseNoSens(.ui("exp(tcl) * (1 + 0.3 * (DN > 1))"), "nlm", .d))
  expect_null(.linCmtDoseNoSens(.ui("exp(tcl) * (1 + 0.3 * (dosenum() > 1))"), "bobyqa", .d))
})

test_that("an eta in a changing linCmt() parameter and in a dose parameter equals the ODE model", {
  skip_on_cran()
  .cl <- "exp(tcl + eta.cl + 0.75 * log(WT / 70))"
  .f <- "f(central) <- exp(-0.3 + eta.cl)"
  .fw <- "f(central) <- expit(0.3 + eta.cl + 0.02 * (WT - 70))"
  .ka <- "exp(tv + eta.v); ka <- 0.9"
  .oral <- "d/dt(depot) <- -ka * depot\n d/dt(central) <- ka * depot - cl / v * central"
  .two <- "f(depot) <- exp(-0.3 + eta.cl)\n f(central) <- exp(-0.1 + eta.v)"
  .rec <- function(evid = 1, rate = 0, amt = 80, cmt = c("central", "central")) {
    .d <- .lcVaryData(wt = TRUE)
    .d$CMT <- "central"
    .d$RATE <- 0
    .d$RATE[.d$EVID == 1] <- rate
    .d$CMT[.d$TIME == 0] <- cmt[1]
    .w <- .d$TIME == 12
    .d$CMT[.w] <- cmt[2]
    .d$EVID[.w] <- evid
    .d$AMT[.w] <- amt
    if (evid != 1) {
      .d$RATE[.w] <- 0
    }
    .d
  }
  .same <- function(name, dose, d, v = "exp(tv + eta.v)", ode = "d/dt(central) <- -cl / v * central", cl = .cl) {
    .l <- .lcVaryFit(.lcVaryModel(cl, v, dose), d)
    .o <- .lcVaryFit(.lcVaryModel(cl, v, dose, FALSE, ode), d)
    expect_equal(.l$objf, .o$objf, tolerance = 1e-6, info = name)
    expect_equal(as.matrix(.l$eta[, -1]), as.matrix(.o$eta[, -1]), tolerance = 1e-4, info = name)
    expect_gt(max(abs(.o$eta$eta.cl)), 0.01, label = name)
  }
  .same("f(), bolus", .f, .rec())
  .same("f(), infusion by rate", .f, .rec(rate = 35))
  .same("f() with an eta of its own, infusion by rate", "f(central) <- exp(-0.3 + eta.v)", .rec(rate = 35), "exp(tv)")
  .same("f(), multiply", .f, .rec(6, amt = 1.7))
  .same("f(), replace", .f, .rec(5))
  .same("f(), EVID 2", .f, .rec(2, amt = 0))
  .same("f() of a covariate, multiply", .fw, .rec(6, amt = 1.7))
  .same("f() on two compartments", .two, .rec(cmt = c("depot", "central")), .ka, .oral)
  .same("f() on two compartments, doses into one", .two, .rec(cmt = c("depot", "depot")), .ka, .oral)
  .same("an initial amount", "central(0) <- exp(3 + eta.cl)", .rec())
  # the carry alone beside a replaced and a multiplied amount
  .same("no dose parameter, replace", "", .rec(5))
  .same("no dose parameter, multiply", "", .rec(6, amt = 1.7))
  .same("a modeled rate without an eta", "rate(central) <- 5", .rec(rate = -1))
})

test_that("an eta with a fixed variance in a dose parameter keeps the analytic gradient of `fast = TRUE`", {
  .ui <- suppressMessages(rxode2::rxode2(.lcVaryModel("exp(tcl + eta.cl)", "exp(tv)", "rate(central) <- exp(3.4 + eta.v)")))
  .ui <- suppressMessages(rxode2::ini(.ui, eta.v = fix(0.05)))
  .d <- .lcVaryData()
  .d$RATE <- -.d$EVID
  .why <- .linCmtDoseNoSens(.ui, "foceif", .d, list(fast = TRUE))
  if (.rxFoceiLinCmtDoseDirs() && is.null(.foceiLinCmtTapeWhy(.ui, list(fast = TRUE)))) {
    # (the tape of the solve has the derivative: the model stays linCmt())
    expect_null(.why)
  } else {
    expect_named(.why, "rate")
  }
})

test_that("the Newton step of saem follows a linCmt() parameter that changes within a subject", {
  skip_on_cran()
  .m <- function(lin) {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tka <- 0; tcl <- -0.1; tv <- 2.3; eta.ka ~ 0.1; add.sd <- 0.4 })\n",
        " model({ ka <- exp(tka + eta.ka); cl <- exp(tcl) * (WT / 70)^0.75; v <- exp(tv)\n ",
        if (lin) {
          "cp <- linCmt()"
        } else {
          "d/dt(depot) <- -ka * depot\n d/dt(central) <- ka * depot - cl / v * central\n cp <- central / v"
        },
        "\n cp ~ add(add.sd) })\n}"
      )
    ))
  }
  .fit <- function(lin, data) {
    suppressMessages(suppressWarnings(nlmixr2(
      .m(lin),
      data,
      "saem",
      saemControl(print = 0L, seed = 99, nBurn = 30L, nEm = 20L, calcTables = FALSE, covMethod = "")
    )))$theta
  }
  .d <- .lcVaryData(wt = TRUE)
  expect_equal(.fit(TRUE, .d), .fit(FALSE, .d), tolerance = 1e-4)
})

test_that("a theta without an eta on a linCmt() parameter that changes with a covariate", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  .tv <- .lcVaryData(wt = TRUE)
  .const <- .lcVaryData()
  .mod <- function(cl, err = "add(add.sd)", v = "exp(tv)", eta = FALSE) {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.1; tb <- 0.6; tv <- 2.3; add.sd <- 0.4",
        if (eta) "; eta.v ~ 0.05",
        " })\n model({ x <- 0 * tb\n cl <- ",
        cl,
        "; v <- ",
        v,
        "\n cp <- linCmt(cl, v); cp ~ ",
        err,
        " })\n}"
      )
    ))
  }
  .ui <- function(...) suppressMessages(rxode2::rxode2(.mod(...)))
  .why <- function(ui, est, data = .tv) names(.linCmtDoseNoSens(ui, est, data))
  # one separable theta: the nlm family carries it, with a proportional error too
  for (.err in c("add(add.sd)", "prop(add.sd)")) {
    expect_null(.why(.ui("exp(tcl) * WT / 70", .err), "nlm"), info = .err)
  }
  # an exponent, a sum and two thetas in one parameter have no carry
  .pow <- "exp(tcl) * (WT / 70)^tb"
  for (.cl in c(.pow, "exp(tcl) * (1 + tb * WT / 70)", "exp(tcl + tb) * WT / 70")) {
    expect_equal(.why(.ui(.cl), "nlm"), "'tcl'", info = .cl)
    expect_null(.why(.ui(.cl), "nlm", .const), info = .cl)
    expect_null(.why(.ui(.cl), "bobyqa"), info = .cl)
  }
  expect_equal(.why(.ui("exp(tcl) * WT / 70", "add(add.sd) + ar(0.3)"), "nlm"), "'tcl'")
  # neither has a prediction that reads a lagged variable
  .lag <- suppressMessages(rxode2::rxode2(eval(parse(
    text = sub(
      "cp <- linCmt(cl, v)",
      "c0 <- linCmt(cl, v); cp <- c0 + 0.2 * lag0(c0, 1)",
      deparse1(.mod("exp(tcl) * WT / 70"), collapse = "\n"),
      fixed = TRUE
    )
  ))))
  expect_equal(.why(.lag, "nlm"), "'tcl'")
  # the theta-sensitivity model of the other methods carries none
  .eta <- .ui(.pow, v = "exp(tv + eta.v)", eta = TRUE)
  for (.est in c("impmap", "emvi")) {
    expect_equal(.why(.eta, .est), "'tcl'", info = .est)
    expect_null(.why(.eta, .est, .const), info = .est)
  }
  # and the fit equals the ODE model's
  .fit <- function(m) {
    suppressMessages(suppressWarnings(nlmixr2(
      m,
      .tv,
      "nlm",
      nlmControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
      )
    )))
  }
  .l <- .fit(.mod(.pow))
  .o <- .fit(rxode2::linToOde(.ui(.pow)))
  expect_equal(rxode2::.rxLinNcmt(.l$ui)[["numLin"]], 0)
  expect_equal(.l$objf, .o$objf, tolerance = 1e-6)
})

test_that("a prediction that lags the concentration of a changing linCmt() equals the ODE model", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  .mod <- function(lin) {
    eval(parse(
      text = sub(
        "cp ~ add",
        "y <- cp + 0.2 * lag0(cp, 1)\n y ~ add",
        deparse1(.lcVaryModel("exp(tcl + eta.cl) * WT / 70", lin = lin), collapse = "\n"),
        fixed = TRUE
      )
    ))
  }
  .d <- .lcVaryData(wt = TRUE)
  .l <- .lcVaryFit(.mod(TRUE), .d)
  .o <- .lcVaryFit(.mod(FALSE), .d)
  expect_equal(rxode2::.rxLinNcmt(.l$ui)[["numLin"]], 0)
  expect_equal(.l$objf, .o$objf, tolerance = 1e-5)
  # a covariate that is constant keeps linCmt()
  expect_null(.linCmtDoseNoSens(suppressMessages(rxode2::rxode2(.mod(TRUE))), "focei", .lcVaryData()))
})

test_that("time and dose-history functions in a dose parameter or beside one need the ODEs", {
  .d <- .lcVaryData()
  .ui <- function(cl, dose) suppressMessages(rxode2::rxode2(.lcVaryModel(cl, "exp(tv)", dose)))
  .why <- function(...) names(.linCmtDoseNoSens(.ui(...), "focei", .d))
  # asked before the mock: it reads .dirs when called, so it says TRUE in the second round on any kernel
  .has <- .rxFoceiLinCmtDoseDirs()
  for (.dirs in c(FALSE, TRUE)) {
    if (.dirs && !.has) {
      next
    }
    local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() .dirs)
    for (.fn in c("t", "tad()", "tlast()", "dosenum()", "podo()")) {
      expect_equal(
        .why("exp(tcl + eta.cl)", paste0("alag(central) <- 0.1 * exp(eta.v) + 0.001 * ", .fn)),
        "lag",
        info = .fn
      )
    }
    # the older kernels have one derivative for all doses of an f() too
    expect_equal(.why("exp(tcl + eta.cl)", "f(central) <- exp(eta.v) + 0.1 * dosenum()"), if (!.dirs) "f")
    # a changing parameter that no eta moves: a lag is read at the wrong value, f() is not
    expect_equal(
      .why("exp(tcl) * (1 + 0.1 * dosenum()) + 0.3 * eta.cl", "alag(central) <- 0.1 * exp(eta.v)"),
      if (.dirs) "lag"
    )
  }
})

test_that("`fast = TRUE` has one verdict for every method name and for a dose parameter without an eta", {
  skip_on_cran()
  .d <- .lcVaryData(ss = 1)
  .m <- .lcVaryModel("exp(tcl + eta.cl)", dose = "f(central) <- exp(tp)")
  .ui <- suppressMessages(rxode2::rxode2(.m))
  skip_if_not(.rxFoceiLinCmtDoseDirs(), "rxode2 / rxode2lincmt without the dose derivatives by direction")
  for (.est in c("focei", "foceif", "mfoceif", "ifoceif")) {
    for (.fast in c(TRUE, FALSE)) {
      expect_null(.linCmtDoseNoSens(.ui, .est, .d, list(fast = .fast)), info = .est)
    }
  }
  # the analytic gradient is there, not turned off
  expect_true(isTRUE(.lcVaryFit(.m, .d, "foceif")$control$fast))
})

test_that("more etas in a dose parameter than the kernel has directions", {
  skip_if_not(.rxFoceiLinCmtDoseDirs(), "rxode2 / rxode2lincmt without the dose derivatives by direction")
  .ui <- function(n) {
    .e <- paste0("e", seq_len(n))
    suppressMessages(suppressWarnings(rxode2::rxode2(eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.1; tv <- 2.3; ", paste0(.e, " ~ 0.02", collapse = "; "), "; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl); v <- exp(tv)\n f(central) <- exp(",
        paste(.e, collapse = " + "),
        ") + 0.05 * dosenum()\n",
        " cp <- linCmt(cl, v); cp ~ add(add.sd) })\n}"
      )
    )))))
  }
  .d <- .lcVaryData()
  expect_null(.linCmtDoseNoSens(.ui(16), "focei", .d))
  expect_named(.linCmtDoseNoSens(.ui(17), "focei", .d), "f")
})

test_that("one list says which names change within a subject", {
  for (.e in expression(t, tad(), dosenum() > 1, tlast(depot), podo0(), rx_time_pk, WT * 2, first(AGE))) {
    expect_true(.foceiVaries(.e, "WT"), info = deparse(.e))
  }
  for (.e in expression(WT, exp(THETA[1] + ETA[1]), tad * 2, dose + first)) {
    expect_false(.foceiVaries(.e), info = deparse(.e))
  }
  # a note of an earlier fit does not outlive its data
  .ui <- rxode2::rxUiDecompress(suppressMessages(rxode2::rxode2(.lcVaryModel("exp(tcl + eta.cl) * WT / 70"))))
  .const <- function(data) {
    .foceiNoteConstCovs(.ui, data)
    rxode2::rxGetControl(.ui, "foceiConstCovs", NULL)
  }
  .d <- .lcVaryData()
  expect_equal(.const(.d), "WT")
  expect_length(.const(.d[, names(.d) != "WT"]), 0L)
  expect_equal(.const(.d), "WT")
  expect_length(.const(NULL), 0L)
})

# a lagged dose whose row reads another CMT (two endpoints), and lagged doses that a reset or a steady-state dose
# cancels before they arrive
.lcLagFit <- function(lin, two, data, est, lag = "exp(tp + eta.p)") {
  .m <- eval(parse(
    text = paste0(
      "function() {\n ini({ tcl <- -0.1; tv <- 2.3; tp <- 0.4; eta.cl ~ 0.1; eta.p ~ 0.1; add.sd <- 0.4",
      if (two) "; tk <- 0.5; eff.sd <- 0.6",
      " })\n model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n alag(central) <- ",
      lag,
      "\n ",
      if (lin) "cp <- linCmt(cl, v)" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
      if (two) "\n eff <- exp(tk) * cp\n eff ~ add(eff.sd)",
      "\n cp ~ add(add.sd) })\n}"
    )
  ))
  suppressMessages(suppressWarnings(nlmixr2(
    .m,
    data,
    est,
    (if (est == "foce") foceControl else foceiControl)(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, ssAtol = 1e-10, ssRtol = 1e-10)
    )
  )))
}

# observations of the ODE model itself at fixed etas; a reset or a steady-state dose cancels the dose at `second`
.lcLagData <- function(second, evid = 1, amt = 100, two = FALSE) {
  # away from the arrivals (about 1.5 after each dose): an IV bolus makes the prediction jump there
  .tm <- c(0.5, 3.13, 4.61, 6.2, 7.9, 9.9, 16, 17.3, 18.7)
  .d <- do.call(
    rbind,
    lapply(1:3, function(i) {
      .r <- data.frame(
        ID = i,
        TIME = c(0, second, if (evid != 1) 10, .tm + i / 100),
        EVID = c(1, 1, if (evid != 1) evid, 0 * .tm),
        AMT = c(100, 100, if (evid != 1) amt, 0 * .tm),
        SS = 0,
        II = 0,
        CMT = "central"
      )
      if (two) {
        .r$CMT[.r$EVID == 0] <- rep_len(c("cp", "eff", "cp"), length(.tm))
      }
      .r[order(.r$TIME), ]
    })
  )
  .lcLagDv(.d, two)
}

.lcLagDv <- function(d, two) {
  .err <- c("cp ~ add(add.sd)", if (two) "eff ~ add(eff.sd)")
  .m <- eval(parse(
    text = paste0(
      "function() {\n ini({ tcl <- -0.1; tv <- 2.3; tp <- 0.4; eta.cl ~ 0.1; eta.p ~ 0.1; add.sd <- 0.4",
      if (two) "; tk <- 0.5; eff.sd <- 0.6",
      " })\n model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n alag(central) <- exp(tp + eta.p)\n ",
      "d/dt(central) <- -cl / v * central\n cp <- central / v\n ",
      if (two) "eff <- exp(tk) * cp\n ",
      paste(.err, collapse = "\n "),
      " })\n}"
    )
  ))
  .sim <- suppressMessages(rxode2::rxode2(.m))$simulationModel
  d$DV <- NA_real_
  for (.i in unique(d$ID)) {
    .w <- which(d$ID == .i)
    .o <- .w[d$EVID[.w] == 0]
    .par <- c(
      tcl = -0.1,
      tv = 2.3,
      tp = 0.4,
      eta.cl = c(-0.2, 0.1, 0.25)[.i],
      eta.p = c(0.2, -0.25, 0.1)[.i],
      add.sd = 0,
      rxerr.cp = 0,
      if (two) c(tk = 0.5, eff.sd = 0, rxerr.eff = 0)
    )
    .s <- rxode2::rxSolve(.sim, .par, d[.w, names(d) != "DV"], returnType = "data.frame", addDosing = FALSE)
    d$DV[.o] <- .s$sim + rep_len(c(0.3, -0.2, 0.1, -0.3, 0.2), length(.o))
  }
  d
}

test_that("an estimated alag() of linCmt() with two endpoints equals the ODE model", {
  skip_on_cran()
  .d <- .lcLagData(12, two = TRUE)
  for (.e in c("focei", "foce")) {
    .l <- .lcLagFit(TRUE, TRUE, .d, .e)
    .o <- .lcLagFit(FALSE, TRUE, .d, .e)
    expect_equal(.l$eta, .o$eta, tolerance = 1e-4, info = .e)
    expect_equal(.l$objf, .o$objf, tolerance = 1e-5, info = .e)
  }
})

test_that("a lagged linCmt() dose that a reset or steady-state dose cancels equals the ODE model", {
  skip_on_cran()
  # (not laplace: an IV bolus makes the prediction jump at its arrival, which linCmt()'s finite-difference inner
  # Hessian can straddle)
  # the dose at 9.5 (8.5) arrives after the record at 10 (9.5), for a lag of exp(0.4) = 1.5
  .ss <- .lcLagData(8.5)
  .ss <- do.call(
    rbind,
    lapply(split(.ss, .ss$ID), function(.s) {
      .r <- .s[1, ]
      .r[, c("TIME", "AMT", "SS", "II")] <- list(9.5, 80, 1, 12)
      .s <- rbind(.s, .r)
      .s[order(.s$TIME), ]
    })
  )
  .ss <- .lcLagDv(.ss[, names(.ss) != "DV"], FALSE)
  .cases <- list(reset = .lcLagData(9.5, evid = 3, amt = 0), resetDose = .lcLagData(9.5, evid = 4, amt = 80), ss = .ss)
  for (.n in names(.cases)) {
    for (.e in c("focei", "foce")) {
      .l <- .lcLagFit(TRUE, FALSE, .cases[[.n]], .e)
      .o <- .lcLagFit(FALSE, FALSE, .cases[[.n]], .e)
      expect_equal(.l$eta, .o$eta, tolerance = 1e-4, info = paste(.n, .e))
      expect_equal(.l$objf, .o$objf, tolerance = 1e-5, info = paste(.n, .e))
    }
  }
})

test_that("a linCmt() alag() that reads CMT is solved as ODEs", {
  skip_on_cran()
  # the rule of the derivatives by direction, reached with any installed kernel
  local_mocked_bindings(.rxFoceiLinCmtDoseDirs = function() TRUE)
  .d <- .lcLagData(12)
  for (.e in c("focei", "foce")) {
    .l <- .lcLagFit(TRUE, FALSE, .d, .e, lag = "exp(tp + eta.p + 0.01 * CMT)")
    .o <- .lcLagFit(FALSE, FALSE, .d, .e, lag = "exp(tp + eta.p + 0.01 * CMT)")
    expect_true(any(grepl("solved as ODEs: .*it reads CMT", .l$runInfo)), info = .e)
    expect_equal(.l$eta, .o$eta, tolerance = 1e-4, info = .e)
    expect_equal(.l$objf, .o$objf, tolerance = 1e-5, info = .e)
  }
})
