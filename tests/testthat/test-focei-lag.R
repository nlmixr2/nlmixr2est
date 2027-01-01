# Sensitivities through lag()/diff() of a calculated variable (#1176)
nmTest({
  .lagMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      c0 <- central / v
      cp <- 0.5 * c0 + 0.5 * lag(c0)
      cp ~ add(add.sd)
    })
  }

  # eta also enters directly, a lagged variable of a lagged variable,
  # lag(v, 1), and a residual variance that moves with the lags
  .lagMod2 <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      c0 <- central / v
      c1 <- c0 * exp(eta.v)
      cp <- 0.3 * c0 + 0.4 * lag(c0, 1) + 0.3 * lag(c1)
      cp ~ prop(prop.sd)
    })
  }

  # a lagged variable inside an ODE, and diff()
  .lagMod3 <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tke <- -1
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      ke <- exp(tke)
      c0 <- central / v
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      d/dt(eff) <- ke * (c0 - eff)
      cp <- eff + 0.5 * diff(c0)
      cp ~ add(add.sd)
    })
  }

  # an ODE using a lagged variable defined through another one
  .lagMod4 <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      c0 <- central / v
      c1 <- c0 * exp(eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      d/dt(eff) <- c1 - eff
      cp <- eff + lag(c0) + lag(c1)
      cp ~ add(add.sd)
    })
  }

  .lagDat <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID == 1, ]

  # max |analytic - central difference| of rx__sens_<v>_BY_<par>___ per
  # parameter, from a solve of the model text `txt`; `skipFirst` drops the
  # first record (where diff() is NA)
  .lagFd <- function(
    mod,
    txt,
    par,
    idx,
    at = 0.2,
    dat = .lagDat,
    method = "liblsoda",
    skipFirst = FALSE,
    vars = c("rx_pred_", "rx_r_")
  ) {
    .ui <- rxode2::rxode2(mod)
    .m <- rxode2::rxode2(txt)
    .th <- .ui$iniDf$est[!is.na(.ui$iniDf$ntheta)]
    .neta <- max(.ui$iniDf$neta1, na.rm = TRUE)
    .p <- c(
      setNames(.th, paste0("THETA[", seq_along(.th), "]")),
      setNames(rep(at, .neta), paste0("ETA[", seq_len(.neta), "]"))
    )
    .sol <- function(p) {
      as.data.frame(rxode2::rxSolve(.m, p, dat, atol = 1e-12, rtol = 1e-12, addDosing = FALSE, method = method))
    }
    .s0 <- .sol(.p)
    .h <- 1e-5
    .ret <- NULL
    for (k in idx) {
      .nm <- paste0(par, "[", k, "]")
      .pp <- .p
      .pp[.nm] <- .p[.nm] + .h
      .pm <- .p
      .pm[.nm] <- .p[.nm] - .h
      .sp <- .sol(.pp)
      .sm <- .sol(.pm)
      for (v in vars) {
        .fd <- (.sp[[v]] - .sm[[v]]) / (2 * .h)
        .an <- .s0[[paste0("rx__sens_", v, "_BY_", par, "_", k, "___")]]
        stopifnot(!is.null(.an))
        if (skipFirst) {
          .fd <- .fd[-1L]
          .an <- .an[-1L]
        }
        .ret <- rbind(.ret, data.frame(k = k, v = v, err = max(abs(.fd - .an)), fd = max(abs(.fd))))
      }
    }
    .ret
  }

  # the inner model's rx_pred_ against rxSolve() of the original model
  .lagSimCheck <- function(ui, s, at = 0.2) {
    .th <- ui$iniDf[!is.na(ui$iniDf$ntheta), ]
    .eta <- ui$iniDf$name[!is.na(ui$iniDf$neta1) & ui$iniDf$neta1 == ui$iniDf$neta2]
    .inner <- rxode2::rxSolve(
      rxode2::rxode2(s$..inner),
      c(
        setNames(.th$est, paste0("THETA[", seq_along(.th$est), "]")),
        setNames(rep(at, length(.eta)), paste0("ETA[", seq_along(.eta), "]"))
      ),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    .orig <- rxode2::rxSolve(
      ui$simulationModel,
      c(setNames(.th$est, .th$name), setNames(rep(at, length(.eta)), .eta)),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    expect_equal(.inner$rx_pred_, .orig$cp, tolerance = 1e-8)
  }

  test_that("only lag() of a calculated variable needs the chain", {
    expect_true(.foceiUsesLagVar(rxode2::rxode2(.lagMod)))
    expect_true(.foceiUsesLagVar(rxode2::rxode2(.lagMod3)))
    .modWt <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl) * lag(WT) / 70
        v <- exp(tv)
        lag(central) <- 0.1
        d/dt(central) <- -cl / v * central
        cp <- central / v
        cp ~ add(add.sd)
      })
    }
    expect_false(.foceiUsesLagVar(rxode2::rxode2(.modWt)))
  })

  test_that("inner eta sensitivities chain through lag()", {
    for (.mod in list(.lagMod, .lagMod2, .lagMod3, .lagMod4)) {
      .s <- rxode2::rxode2(.mod)$foceiEnv
      expect_true(length(.s$..lagSens) > 0L)
      .fd <- .lagFd(.mod, .s$..inner, "ETA", seq_len(.s$..maxEta))
      expect_true(all(.fd$fd[.fd$v == "rx_pred_"] > 0.1))
      expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    }
  })

  test_that("an ODE can use a lagged variable defined by if/else", {
    .ui <- rxode2::rxode2(.lagMod3)
    .ifOde <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        ke <- exp(tke)
        if (WT > 70) {
          c0 <- central / v
        } else {
          c0 <- 2 * central / v
        }
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        d/dt(eff) <- ke * (c0 - eff)
        cp <- eff + lag(c0)
        cp ~ add(add.sd)
      })
    }
    .s <- rxode2::rxode2(.ifOde)$foceiEnv
    .fd <- .lagFd(.ifOde, .s$..inner, "ETA", seq_len(.s$..maxEta))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  # lag(v) inside an ODE holds the previous record's v (#2309); liblsoda's
  # solve of such a model is not smooth in the parameters, so check by dop853
  .odeLagFd <- function(mod, dat = .lagDat) {
    .s <- rxode2::rxode2(mod)$foceiEnv
    expect_true(isTRUE(.s$..lagOde))
    .fd <- .lagFd(mod, .s$..inner, "ETA", seq_len(.s$..maxEta), dat = dat, method = "dop853")
    expect_true(all(.fd$fd[.fd$v == "rx_pred_"] > 0.1))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  }

  test_that("an ODE can read lag() of a variable", {
    .ui <- rxode2::rxode2(.lagMod3)
    # two subjects: lag() restarts at the next subject's first record
    .two <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID %in% 1:2, ]
    .odeLagFd(rxode2::model(.ui, d/dt(eff) <- ke * (lag(c0) - eff)), .two)
    .odeLagFd(rxode2::model(.ui, d/dt(eff) <- ke * (c0 + diff(c0) - eff)))
    # the variable itself in the same ODE, and lag0()
    .odeLagFd(rxode2::model(.ui, d/dt(eff) <- ke * (lag(c0) + c0 * lag0(c0) - eff)))
    # rxode2 defines only the previous record of a calculated variable
    expect_error(
      rxode2::rxode2(rxode2::model(.ui, d/dt(eff) <- ke * (lag(c0, 2) - eff)))$foceiEnv,
      "only lag\\(v\\)"
    )
    expect_error(
      rxode2::rxode2(rxode2::model(.ui, d/dt(eff) <- ke * (lead(c0) - eff)))$foceiEnv,
      "only lag\\(v\\)"
    )
    expect_false(.foceiLagOdeUi(.ui))
    expect_true(isTRUE(rxode2::rxode2(rxode2::model(.ui, d/dt(eff) <- ke * (lag(c0, 1) - eff)))$foceiEnv$..lagOde))
    expect_true(isTRUE(rxode2::rxode2(rxode2::model(.ui, d/dt(eff) <- ke * (diff(c0, 1) - eff)))$foceiEnv$..lagOde))
    # through a variable defined by a history call, itself lagged
    .viaMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ke <- exp(tke)
        c0 <- central / v
        c1 <- 0.5 * lag0(c0) + c0
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        d/dt(eff) <- ke * (c1 - eff)
        cp <- eff + lag(c1)
        cp ~ add(add.sd)
      })
    }
    .odeLagFd(.viaMod)
    expect_true(.foceiLagOdeUi(rxode2::rxode2(.viaMod)))
    # a history call in an if/else condition taints what the branches assign
    .ifMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ke <- exp(tke)
        c0 <- central / v
        if (lag0(c0) > 5) {
          ke2 <- ke
        } else {
          ke2 <- 2 * ke
        }
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        d/dt(eff) <- ke2 * (c0 - eff)
        cp <- eff + lag(c0)
        cp ~ add(add.sd)
      })
    }
    expect_true(.foceiLagOdeUi(rxode2::rxode2(.ifMod)))
    .odeLagFd(.ifMod)
    # lag() only in the ODE, with a modeled initial condition
    .odeOnly <- rxode2::model(.ui, d/dt(eff) <- ke * (lag(c0) - eff))
    .odeOnly <- rxode2::model(.odeOnly, cp <- eff)
    .odeLagFd(.odeOnly)
    .odeLagFd(rxode2::model(.odeOnly, eff(0) <- exp(eta.v), append = c0))
    # impmap's theta sensitivities, and the combined eta+theta inner model (#958)
    .mod <- rxode2::model(.ui, d/dt(eff) <- ke * (lag(c0) - eff))
    .ts <- rxode2::rxode2(.mod)$impmapThetaSens
    .fd <- .lagFd(.mod, .ts$thetaSens, "THETA", .ts$thetaSensIdx, method = "dop853")
    expect_true(any(.fd$fd[.fd$v == "rx_pred_"] > 0.1))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    .u <- rxode2::rxUiDecompress(rxode2::rxode2(.mod))
    assign("control", impmapControl(combSens = TRUE), envir = .u)
    .s <- .u$foceiEnv
    expect_true(length(.s$..combThetaIdx) > 0L)
    .fd <- .lagFd(.mod, .s$..inner, "THETA", .s$..combThetaIdx, method = "dop853")
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("a lagged variable read before it is reassigned keeps its sensitivity", {
    .reMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        y <- 2 * c0
        c0 <- c0 * exp(eta.cl)
        cp <- y + lag(c0)
        cp ~ add(add.sd)
      })
    }
    .s <- rxode2::rxode2(.reMod)$foceiEnv
    # rxode2 builds before rxode2#1435 read the final c0 in y
    skip_if_not(grepl("rx_lagv1_c0=c0", .s$..inner, fixed = TRUE))
    .fd <- .lagFd(.reMod, .s$..inner, "ETA", seq_len(.s$..maxEta))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("a lagged variable reassigned through its own diff() is defined (#2284)", {
    .diffMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v * exp(eta.cl)
        c0 <- c0 + diff0(c0)
        cp <- c0 + lag0(c0)
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.diffMod)
    .s <- .ui$foceiEnv
    # rxode2 builds before rxode2#1435 have no diff() snapshot
    skip_if_not(any(grepl("^rx_diff0v1_c0=", .s$..lhs)))
    .lagSimCheck(.ui, .s)
    expect_true(grepl("rx_diff0v1_c0=diff0(c0)", .s$..inner, fixed = TRUE))
    expect_true(any(grepl("^rx_lsens_[0-9]+_ETA_1_=diff0\\(rx_lsens_", strsplit(.s$..inner, "\n")[[1]])))
    .fd <- .lagFd(.diffMod, .s$..inner, "ETA", seq_len(.s$..maxEta))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    expect_true(all(.fd$fd[.fd$v == "rx_pred_"] > 0))
    # so does the optimized inner model a fit compiles
    .opt <- suppressMessages(rxode2::rxOptExpr(.s$..inner, "inner"))
    .fd <- .lagFd(.diffMod, .opt, "ETA", seq_len(.s$..maxEta))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    # the pred/table model defines the snapshot before rx_pred_ reads it
    .pred <- strsplit(.s$..pred, "\n")[[1]]
    expect_lt(grep("^rx_diff0v1_c0=", .pred), grep("^rx_pred_=", .pred))
    # so do the nlm-family models
    .nlm <- strsplit(suppressMessages(rxode2::rxNorm(.ui$nlmRxModel$predOnly)), "\n")[[1]]
    expect_lt(grep("^rx_diff0v1_c0=diff0\\(c0\\)", .nlm), grep("^rx_pred_=", .nlm))
  })

  test_that("a diff() snapshot read before the reassignment carries its sensitivity (#2284)", {
    .diff0Mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        y <- 2 * diff0(c0)
        c0 <- c0 * exp(eta.cl)
        cp <- y + lag0(c0)
        cp ~ add(add.sd)
      })
    }
    for (.fn in c("diff0", "diff")) {
      .diffMod <- rxode2::rxode2(.diff0Mod)
      if (.fn == "diff") {
        .diffMod <- rxode2::model(.diffMod, y <- 2 * diff(c0))
      }
      .ui <- rxode2::rxode2(.diffMod)
      .s <- .ui$foceiEnv
      skip_if_not(any(grepl(paste0("^rx_", .fn, "v1_c0="), .s$..lhs)))
      expect_true(any(grepl(
        paste0("^rx_lsens_[0-9]+_ETA_1_=", .fn, "\\(rx_lsens_"),
        strsplit(.s$..inner, "\n")[[1]]
      )))
      # diff() is NA on the first record
      .fd <- .lagFd(.diffMod, .s$..inner, "ETA", seq_len(.s$..maxEta), skipFirst = .fn == "diff")
      expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
      expect_true(all(.fd$fd[.fd$v == "rx_pred_"] > 0))
      .lagSimCheck(.ui, .s)
    }
  })

  test_that("an nlm ODE reading a diff() snapshot follows the original model (#2284)", {
    .diffMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        ke <- exp(tke)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        d/dt(eff) <- ke * (diff0(c0) - eff)
        c0 <- c0 * 2
        cp <- eff + lag0(c0)
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.diffMod)
    .pred <- .ui$nlmRxModel$predOnly
    .txt <- strsplit(suppressMessages(rxode2::rxNorm(.pred)), "\n")[[1]]
    skip_if_not(any(grepl("^rx_diff0v1_c0=", .txt)))
    expect_lt(grep("^rx_diff0v1_c0=", .txt), grep("^d/dt\\(eff\\)=", .txt))
    .th <- .ui$iniDf
    .nlm <- rxode2::rxSolve(
      .pred,
      setNames(.th$est, paste0("THETA[", seq_along(.th$est), "]")),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    .orig <- rxode2::rxSolve(
      .ui$simulationModel,
      setNames(.th$est, .th$name),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    # a history call inside an ODE depends on the solver's path, so only roughly;
    # eff alone is the ODE that reads the snapshot
    expect_equal(.nlm$rx_pred_f_, .orig$cp, tolerance = 0.01)
    .eff <- .orig$cp - c(0, 2 * .orig$central[-nrow(.orig)] / exp(3.45))
    expect_equal(.nlm$rx_pred_f_ - (.orig$cp - .eff), .eff, tolerance = 0.01)
    expect_gt(max(abs(.eff)), 0.1)
    # the nls/nlm gradient and pred-only models
    .n <- 0L
    for (.e in list(suppressMessages(.ui$nlsEnv), suppressMessages(.ui$nlmEnv))) {
      for (.m in list(.e$..pred.nolhs, .e$..nlsS, .e$..nlmS)) {
        if (is.null(.m)) {
          next
        }
        .txt <- strsplit(.m, "\n")[[1]]
        expect_lt(grep("^rx_diff0v1_c0=", .txt), grep("^d/dt\\(eff\\)=", .txt))
        .n <- .n + 1L
      }
    }
    expect_equal(.n, 4L)
  })

  test_that("an nlm ODE reading a variable reassigned through its own diff() follows the original model (#2284)", {
    .diffMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        ke <- exp(tke)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        c0 <- c0 + diff0(c0)
        d/dt(eff) <- ke * (c0 - eff)
        cp <- eff
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.diffMod)
    .pred <- .ui$nlmRxModel$predOnly
    skip_if_not(grepl("rx_diff0v1_c0", suppressMessages(rxode2::rxNorm(.pred)), fixed = TRUE))
    .th <- .ui$iniDf
    .nlm <- rxode2::rxSolve(
      .pred,
      setNames(.th$est, paste0("THETA[", seq_along(.th$est), "]")),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    .orig <- rxode2::rxSolve(
      .ui$simulationModel,
      setNames(.th$est, .th$name),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    expect_gt(max(abs(.orig$cp)), 0.1)
    # a history call inside an ODE depends on the solver's path, so only roughly
    expect_equal(.nlm$rx_pred_f_, .orig$cp, tolerance = 0.01)
  })

  test_that("focei and laplace fit a lagged variable reassigned through its own diff0() (#2284)", {
    skip_on_cran()
    .diffMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        c0 <- c0 + 0.5 * diff0(c0)
        cp <- c0 + 0.5 * lag0(c0)
        cp ~ add(add.sd)
      })
    }
    skip_if_not(any(grepl("^rx_diff0v1_c0=", rxode2::rxode2(.diffMod)$foceiEnv$..lhs)))
    for (.est in c("focei", "laplace")) {
      .ctl <- if (.est == "focei") foceiControl(print = 0) else laplaceControl(print = 0)
      .fit <- nlmixr2(.diffMod, nlmixr2data::theo_sd, est = .est, control = .ctl)
      expect_true(is.finite(.fit$objf))
      # the fit's own predictions are those of the original model at its estimates
      .ui <- rxode2::rxode2(.diffMod)
      .p <- c(.fit$theta, eta.cl = .fit$eta$eta.cl[1])
      .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID == 1, ]
      .orig <- rxode2::rxSolve(.ui$simulationModel, .p[c(names(.fit$theta), "eta.cl")], .d, addDosing = FALSE)
      expect_equal(.fit$IPRED[.fit$ID == 1], .orig$cp, tolerance = 1e-4)
    }
  })

  test_that("an ODE reading a variable reassigned through its own diff() is fit by FOCEi (#2284, #2309)", {
    .diffMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        ke <- exp(tke)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        c0 <- c0 + diff0(c0)
        d/dt(eff) <- ke * (c0 - eff)
        cp <- eff + lag0(c0)
        cp ~ add(add.sd)
      })
    }
    # FOCEi now differentiates an ODE reading a lag()ged calculated variable (#2309)
    .odeLagFd(.diffMod)
    # and one reading the diff() snapshot before the reassignment
    .snapMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        ke <- exp(tke)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        d/dt(eff) <- ke * (diff0(c0) - eff)
        c0 <- c0 * 2
        cp <- eff + lag0(c0)
        cp ~ add(add.sd)
      })
    }
    .odeLagFd(.snapMod)
  })

  test_that("the saem tte() model defines a diff() snapshot before the ODE reading it (#2284)", {
    skip_if_not(.nlmixr2estRxode2HasTte(), "rxode2 without tte() endpoints")
    .tteMod <- function() {
      ini({
        tlh <- -2
        tke <- -1
        eta.h ~ 0.1
      })
      model({
        ke <- exp(tke)
        c0 <- exp(tlh + eta.h)
        d/dt(eff) <- ke * (diff0(c0) - eff)
        c0 <- c0 * 2
        haz <- c0 + eff
        ev ~ tte(haz)
      })
    }
    .ui <- rxode2::rxode2(.tteMod)
    skip_if_not(any(grepl("^rx_diff0v1_c0=", rxode2::rxS("c0=eff+t\nd/dt(eff)=diff0(c0)\nc0=2*c0\ncp=lag0(c0)")$..lhs)))
    # the fit's model and its table model
    for (.m in list(.ui$saemModel, .ui$saemModelPred$predOnly)) {
      .txt <- strsplit(suppressMessages(rxode2::rxNorm(.m)), "\n")[[1]]
      expect_lt(grep("^rx_diff0v1_c0=", .txt), grep("^d/dt\\(eff\\)=", .txt))
      # rx_diff0v1_c0 is defined, not a parameter
      expect_false("rx_diff0v1_c0" %in% rxode2::rxModelVars(.m)$params)
    }
    # the table model's ODE follows the original model
    .d <- data.frame(id = 1, time = c(0, 1, 2, 4, 8), evid = 0, DV = 0)
    .tab <- rxode2::rxSolve(
      .ui$saemModelPred$predOnly,
      c("THETA[1]" = -2, "THETA[2]" = -1, "ETA[1]" = 0.1),
      .d,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    .orig <- rxode2::rxSolve(
      .ui$simulationModel,
      c(tlh = -2, tke = -1, eta.h = 0.1),
      .d,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    expect_gt(max(abs(.orig$eff)), 0.1)
    expect_equal(.tab$eff, .orig$eff, tolerance = 1e-8)
    # and so does the fit's model
    .fitM <- rxode2::rxSolve(
      .ui$saemModel,
      c(tlh = -2 + 0.1, tke = -1),
      .d,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    expect_equal(.fitM$eff, .orig$eff, tolerance = 1e-8)
    expect_equal(.tab$haz, .orig$haz, tolerance = 1e-8)
  })

  test_that("a lagged variable reassigned through its own diff() builds a solvable model (#2284)", {
    .on <- c(1, 1, 0, 0, 0, 1)
    .d <- data.frame(id = 1, time = 1:6, evid = 0, DV = 1, ON = .on)
    for (.fn in c("diff", "diff0")) {
      .diffMod <- eval(str2lang(sprintf(
        "function() {
          ini({
            tl <- 0.5
            eta.l ~ 0.2
          })
          model({
            mu <- exp(tl + eta.l) * ON
            v <- log(mu + 1)
            v <- v + %s(v)
            ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
          })
        }",
        .fn
      )))
      .ui <- rxode2::.copyUi(rxode2::rxode2(.diffMod))
      assign("control", laplaceControl(fast = TRUE), envir = .ui)
      .s <- rxUiGet.foceEnv(list(.ui))
      skip_if_not(any(grepl(paste0("^rx_", .fn, "v1_v="), .s$..lhs)))
      expect_true(grepl(paste0("rx_", .fn, "v1_v=", .fn, "(v)"), .s$..inner, fixed = TRUE))
      .sol <- as.data.frame(rxode2::rxSolve(
        rxode2::rxode2(.s$..inner),
        .d,
        params = c("THETA[1]" = 0.5, "ETA[1]" = 0.2)
      ))
      if (.fn == "diff") {
        # diff() is NA on the first record, and v carries it forward
        expect_true(all(is.na(.sol$v)))
        next
      }
      # v_i = 2 v1_i - v_(i-1), v_0 = 0
      .v1 <- log1p(exp(0.7) * .on)
      .v <- Reduce(function(prev, x) 2 * x - prev, .v1, accumulate = TRUE, 0)[-1]
      expect_equal(.sol$v, .v, tolerance = 1e-10)
      expect_equal(.sol$rx_pred_, c(0, .v[-6]) - 0.5 * .on, tolerance = 1e-10)
      .fd <- .lagFd(.diffMod, .s$..inner, "ETA", 1L, dat = .d, vars = "rx_pred_")
      expect_true(.fd$fd > 0.1)
      expect_true(.fd$err < 1e-6 * max(1, .fd$fd))
    }
  })

  test_that("an ODE between two assignments of a lagged variable reads the snapshot", {
    # rxode2 builds before rxode2#1445 bind the final c0 in the ODE
    skip_if_not(grepl(
      "rx_lagv1_c0",
      rxode2::rxS("c0=central/10\nd/dt(central)=-c0\nc0=3*c0\ncp=lag(c0)")$..ddt,
      fixed = TRUE
    ))
    .odeMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tke <- -1
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ke <- exp(tke)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        d/dt(eff) <- ke * (c0 - eff)
        c0 <- c0 * exp(eta.cl)
        cp <- eff + lag(c0)
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.odeMod)
    .s <- .ui$foceiEnv
    .fd <- .lagFd(.odeMod, .s$..inner, "ETA", seq_len(.s$..maxEta))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    # the inner model predicts what rxSolve() gives for the original model
    .th <- .ui$iniDf[!is.na(.ui$iniDf$ntheta), ]
    .inner <- rxode2::rxSolve(
      rxode2::rxode2(.s$..inner),
      c(setNames(.th$est, paste0("THETA[", seq_along(.th$est), "]")), "ETA[1]" = 0.2, "ETA[2]" = 0.2),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    .orig <- rxode2::rxSolve(
      .ui$simulationModel,
      c(setNames(.th$est, .th$name), eta.cl = 0.2, eta.v = 0.2),
      .lagDat,
      atol = 1e-12,
      rtol = 1e-12,
      addDosing = FALSE
    )
    expect_equal(.inner$rx_pred_, .orig$cp, tolerance = 1e-8)
  })

  test_that("the linCmt() sensitivity carry keeps the lag() terms", {
    .carryMod <- function() {
      ini({
        tka <- 0.45
        tcl <- log(2)
        tv <- log(20)
        eta.cl ~ 0.1
        add.sd <- 0.5
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl) * (wt / 70)^0.75 * exp(eta.cl)
        v <- exp(tv)
        c0 <- exp(eta.cl) * wt
        cp <- linCmt() + 0.01 * lag(c0)
        cp ~ add(add.sd)
      })
    }
    .s <- rxode2::rxode2(.carryMod)$foceiEnv
    expect_false(is.null(.s$..linCmtCarryPairs))
    # a time-varying covariate on a linCmt() parameter
    .dat <- within(.lagDat, wt <- WT * (1 + 0.02 * TIME))
    .fd <- .lagFd(.carryMod, .s$..inner, "ETA", 1L, dat = .dat)
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    # a residual variance reaching the eta through the lagged variable too
    .propMod <- rxode2::model(rxode2::rxode2(.carryMod), cp ~ prop(add.sd * c0))
    .s <- rxode2::rxode2(.propMod)$foceiEnv
    expect_false(is.null(.s$..linCmtCarryPairs))
    .fd <- .lagFd(.propMod, .s$..inner, "ETA", 1L, dat = .dat)
    expect_true(.fd$fd[.fd$v == "rx_r_"] > 1e-3)
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("the prediction can be a lag() alone", {
    .lagOnly <- rxode2::rxode2(.lagMod)
    .lagOnly <- rxode2::model(.lagOnly, cp <- lag(c0))
    .s <- rxode2::rxode2(.lagOnly)$foceiEnv
    .fd <- .lagFd(.lagOnly, .s$..inner, "ETA", 1L)
    expect_true(.fd$fd[.fd$v == "rx_pred_"] > 0.1)
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("the AR(1) correction chains through lag()", {
    .arMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
        ar1.cor <- 0.5
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        cp <- 0.5 * c0 + 0.5 * lag(c0)
        cp ~ add(add.sd) + ar(ar1.cor)
      })
    }
    # the norm form rxUiGet.focei() builds
    nlmixr2global$rxArNorm <- TRUE
    on.exit(nlmixr2global$rxArNorm <- FALSE)
    .s <- rxode2::rxode2(.arMod)$foceiEnv
    nlmixr2global$rxArNorm <- FALSE
    expect_true(length(.s$..arEtaSens) > 0L)
    # the AR(1) correction reads rx_time_pk, defined in the model prologue (#1167)
    .fd <- .lagFd(.arMod, .addMtimeLines(.s$..inner, .s), "ETA", 1L)
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("impmap theta sensitivities chain through lag()", {
    .ts <- rxode2::rxode2(.lagMod2)$impmapThetaSens
    .fd <- .lagFd(.lagMod2, .ts$thetaSens, "THETA", .ts$thetaSensIdx)
    expect_true(any(.fd$fd[.fd$v == "rx_pred_"] > 0.1))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
    # the combined eta+theta inner model (#958)
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.lagMod2))
    assign("control", impmapControl(combSens = TRUE), envir = .ui)
    .s <- .ui$foceiEnv
    expect_true(length(.s$..combThetaIdx) > 0L)
    .fd <- .lagFd(.lagMod2, .s$..inner, "THETA", .s$..combThetaIdx)
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("impmap combined theta sensitivities chain through a diff() snapshot (#2284)", {
    .diffMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        y <- 2 * diff0(c0)
        c0 <- c0 * exp(tv)
        cp <- y + lag0(c0)
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.diffMod))
    assign("control", impmapControl(combSens = TRUE), envir = .ui)
    .s <- .ui$foceiEnv
    skip_if_not(any(grepl("^rx_diff0v1_c0=", .s$..lhs)))
    expect_true(length(.s$..combThetaIdx) > 0L)
    .fd <- .lagFd(.diffMod, .s$..inner, "THETA", .s$..combThetaIdx, vars = "rx_pred_")
    expect_true(any(.fd$fd > 0.1))
    expect_true(all(.fd$err < 1e-6 * pmax(1, .fd$fd)))
  })

  test_that("focei fits a model whose eta reaches the prediction only through lag()", {
    .fit <- nlmixr2(.lagMod, nlmixr2data::theo_sd, est = "focei", control = foceiControl(print = 0))
    expect_true(is.finite(.fit$objf))
    expect_true(sd(.fit$eta$eta.cl) > 0.01)
    expect_false(any(grepl("inexact under lsoda", .fit$runInfo)))
    expect_message(
      .fast <- nlmixr2(.lagMod, nlmixr2data::theo_sd, est = "focei", control = foceiControl(print = 0, fast = TRUE)),
      "lag\\(\\) of a calculated variable"
    )
    expect_equal(.fast$objf, .fit$objf, tolerance = 1e-6)
    # no 2nd-order sensitivities through a lagged variable
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.lagMod))
    assign("control", list(innerHessian = "conditional"), envir = .ui)
    expect_error(.ui$foceiEnv, "lag\\(\\) of a variable")
    expect_message(
      nlmixr2(.lagMod, nlmixr2data::theo_sd, est = "focei", control = foceiControl(print = 0, covMethod = "analytic")),
      "lag\\(\\) of a calculated variable"
    )
  })

  test_that("focei fits a model whose ODE reads lag() of a variable", {
    .mod <- rxode2::model(rxode2::rxode2(.lagMod3), d/dt(eff) <- ke * (lag(c0) - eff))
    .fit <- nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "focei",
      control = foceiControl(print = 0, maxOuterIterations = 3, rxControl = rxode2::rxControl(method = "dop853"))
    )
    expect_true(is.finite(.fit$objf))
    expect_true(sd(.fit$eta$eta.cl) > 0.01)
    expect_false(any(grepl("inexact under lsoda", .fit$runInfo)))
    .lap <- nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "laplace",
      control = laplaceControl(print = 0, maxOuterIterations = 0, rxControl = rxode2::rxControl(method = "dop853"))
    )
    expect_true(is.finite(.lap$objf))
    # liblsoda's solve of it is not exact (rxode2#2792)
    .fit <- nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "focei",
      control = foceiControl(print = 0, maxOuterIterations = 0)
    )
    expect_true(any(grepl("inexact under lsoda", .fit$runInfo)))
  })

  test_that("rxode2's rx_lagv snapshot lines are taken with the lagged definitions", {
    .lhs <- c(
      "c0=central/v",
      "rx_lagv1_c0=c0",
      "c0=2*rx_lagv1_c0",
      "cp=eff+lag(c0)",
      "rx_lagv1_cp=cp",
      "c00=1",
      "rx_lagvx_c0=1",
      "rx_diffv1_c0=diff(c0)",
      "rx_diff0v2_c0=diff0(c0)",
      "rx_diffv1_cp=diff(cp)"
    )
    expect_identical(
      .foceiIsLagDef(.lhs, "c0"),
      c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE)
    )
    .s <- new.env()
    .s$..laggedVars <- c("c0", "rx_ar1")
    .s$..lhs <- c(.lhs, "rx_ar1=1", "rx_lagv1_rx_ar1=rx_ar1")
    expect_identical(.foceiLagDefs(.s), .lhs[c(1:3, 8:9)])
  })

  test_that("a lagged variable with a reserved name is chained like any other", {
    # a hand-made environment: rxode2 does not yet keep the definition of a lagged `E`
    .d <- function(v) {
      s <- new.env()
      s$..laggedVars <- v
      s$..lhs <- paste0(v, "=ETA_1_*2")
      s$rx_pred_ <- .foceiSEparse(paste0("lag0(", .foceiSEname(v), ")"))
      .l <- .foceiLagSens(s, character(0), "ETA_1_")
      .l$txt(.l$dfe(s$rx_pred_, "ETA_1_"), "ETA_1_")
    }
    for (.v in c("aa", "E", "I", "e")) {
      expect_identical(.d(.v), "lag0(rx_lsens_1_ETA_1_)")
    }
  })

  test_that("a lagged variable called tad or podo is the model's variable", {
    .mod <- function(nm) {
      eval(str2lang(sprintf(
        "function() {
          ini({
            a <- 0.5
            sd <- fix(1)
            eta ~ 0.5
          })
          model({
            d/dt(cen) <- 0
            cen(0) <- 1
            x <- 1 + eta + a
            %1$s <- lag0(x)
            u <- %1$s + cen
            cp <- lag0(%1$s) + lag0(u)
            cp ~ add(sd)
          })
        }",
        nm
      )))
    }
    .d <- data.frame(
      ID = rep(1:4, each = 4),
      TIME = rep(0:3, 4),
      DV = c(0, 2, 7, 6, 0, 1, 4, 5, 0, 3, 9, 8, 0, 2, 5, 5)
    )
    .fit <- function(nm) {
      suppressWarnings(suppressMessages(nlmixr2(
        .mod(nm),
        .d,
        "focei",
        foceiControl(print = 0, calcTables = FALSE, maxOuterIterations = 0, covMethod = "r", fast = TRUE)
      )))
    }
    .ref <- .fit("v")
    for (.nm in c("tad", "podo")) {
      .f <- .fit(.nm)
      expect_equal(.f$objf, .ref$objf, tolerance = 1e-8)
      expect_equal(.f$eta$eta, .ref$eta$eta, tolerance = 1e-6)
      expect_equal(.f$cov, .ref$cov, tolerance = 1e-5)
    }
  })
})
