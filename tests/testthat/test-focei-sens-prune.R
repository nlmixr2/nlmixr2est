# Structurally zero sensitivity states left out of the inner/outer models
# (foceiControl(dropZeroSens=)): one decision per fit, same zero set inside and outside.
nmTest({
  hasPrune <- "prune" %in% names(formals(rxode2::.rxSens))
  modW <- function() {
    ini({
      tka <- 0.4
      tcl <- -2.0
      tv <- 2.0
      tq <- -1.5
      tvp <- 2.5
      eta.ka ~ 0.3
      eta.cl ~ 0.1
      eta.v ~ 0.05
      add.sd <- 0.3
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      q <- exp(tq)
      vp <- exp(tvp)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
      d / dt(periph) <- q / v * center - q / vp * periph
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  modT <- function() {
    ini({
      tmtt <- 0.5
      tcl <- -2
      tv <- 2
      tke0 <- -1
      eta.mtt ~ 0.05
      eta.cl ~ 0.05
      eta.v ~ 0.05
      eta.ke0 ~ 0.05
      add.sd <- 0.1
    })
    model({
      ktr <- 4 / exp(tmtt + eta.mtt)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      ke0 <- exp(tke0 + eta.ke0)
      d / dt(depot) <- -ktr * depot
      d / dt(t1) <- ktr * depot - ktr * t1
      d / dt(t2) <- ktr * t1 - ktr * t2
      d / dt(t3) <- ktr * t2 - ktr * t3
      d / dt(center) <- ktr * t3 - cl / v * center
      d / dt(ce) <- ke0 * (center / v - ce)
      ce ~ add(add.sd)
    })
  }
  # theo_sd, ka without an eta: the depot's eta.cl/eta.v sensitivities are zero
  modTh <- function() {
    ini({
      tka <- 0.3
      tcl <- 1.1
      tv <- 3.3
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.8
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  uiCtl <- function(m, ...) {
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(m))
    assign("control", foceiControl(...), envir = ui)
    ui
  }
  innerZero <- function(ui) suppressMessages(rxUiGet.foceiEtaS(list(ui)))$..sensZero

  test_that("sensPrune is a deprecated alias of dropZeroSens", {
    .foceiSensPruneNote$done <- NULL
    expect_message(.c <- foceiControl(sensPrune = FALSE), "deprecated")
    expect_false(.c$dropZeroSens)
    expect_null(.c$sensPrune)
    # one message per session
    expect_no_message(.c <- foceiControl(sensPrune = TRUE))
    expect_true(.c$dropZeroSens)
    expect_no_message(.c <- foceiControl(sensPrune = FALSE, dropZeroSens = FALSE))
    expect_false(.c$dropZeroSens)
    expect_error(
      suppressMessages(foceiControl(sensPrune = TRUE, dropZeroSens = FALSE)),
      "disagree"
    )
    expect_error(suppressMessages(foceiControl(sensPrune = NA)))
    withr::with_options(list(nlmixr2est.dropZeroSens = NULL, nlmixr2est.sensPrune = FALSE), {
      expect_false(foceiControl()$dropZeroSens)
    })
  })

  test_that("the flag defaults to TRUE and off leaves every build unpruned", {
    withr::with_options(list(nlmixr2est.dropZeroSens = NULL, nlmixr2est.sensPrune = NULL), {
      expect_true(foceiControl()$dropZeroSens)
      expect_true(foceiControl(fast = TRUE)$dropZeroSens)
      # a defaulted flag stays on for rebuilt controls and the derivative-free downgrade
      expect_true(.foceiFastCtl(list(foceiControl(print = 0L)), foceiControl)$dropZeroSens)
      expect_true(suppressWarnings(foceiControl(fast = TRUE, outerOpt = "bobyqa"))$dropZeroSens)
      expect_true(.foceiDowngradeFast(foceiControl(fast = TRUE))$dropZeroSens)
    })
    expect_false(foceiControl(fast = TRUE, dropZeroSens = FALSE)$dropZeroSens)
    expect_error(foceiControl(dropZeroSens = NA))
    expect_false(.foceiFastCtl(list(foceiControl(dropZeroSens = FALSE)), foceiControl)$dropZeroSens)
    expect_true(.foceiDowngradeFast(foceiControl(fast = TRUE, dropZeroSens = TRUE))$dropZeroSens)
    ui <- uiCtl(modW, dropZeroSens = FALSE)
    expect_false(.foceiSensPrune(ui))
    a <- suppressMessages(rxUiGet.foceiEtaS(list(ui)))
    expect_null(a$..sensZero)
    expect_false(isTRUE(a$..nmSensPrune))
  })

  test_that("the model cache key depends on the flag", {
    skip_if_not(hasPrune)
    d0 <- rxUiGet.foceiModelDigest(list(uiCtl(modW, dropZeroSens = FALSE)))
    d1 <- rxUiGet.foceiModelDigest(list(uiCtl(modW, dropZeroSens = TRUE)))
    expect_false(identical(d0, d1))
  })

  test_that("pruned sets: 2-cmt oral 2, transit with ce observed 13 of 24", {
    skip_if_not(hasPrune)
    z <- innerZero(uiCtl(modW, dropZeroSens = TRUE))
    expect_setequal(z, c("rx__sens_depot_BY_ETA_2___", "rx__sens_depot_BY_ETA_3___"))
    z <- innerZero(uiCtl(modT, dropZeroSens = TRUE))
    expect_length(z, 13L)
    expect_true(all(grepl("_BY_ETA_[0-9]+___$", z)))
    expect_false(any(grepl("^rx__sens_ce_", z)))
  })

  test_that("the pruned inner and outer models carry the kept sensitivities only", {
    skip_if_not(hasPrune)
    skip_on_cran()
    sensSt <- function(m) grep("^rx__sens_", rxode2::rxModelVars(m)$state, value = TRUE)
    m <- suppressMessages(uiCtl(modW, dropZeroSens = TRUE, fast = TRUE)$foceiModel)
    st <- sensSt(m$inner)
    expect_false(any(c("rx__sens_depot_BY_ETA_2___", "rx__sens_depot_BY_ETA_3___") %in% st))
    expect_length(
      sensSt(suppressMessages(uiCtl(modW, dropZeroSens = FALSE, fast = TRUE)$foceiModel)$inner),
      length(st) + 2L
    )
    # no sensitivity name may reach a model as a free parameter
    for (.m in list(m$inner, m$innerHess2, m$outer)) {
      if (inherits(.m, "rxode2")) expect_false(any(grepl("rx__sens_", rxode2::rxModelVars(.m)$params)))
    }
  })

  test_that("excluded model types stay unpruned", {
    skip_if_not(hasPrune)
    gate <- function(m) {
      ui <- uiCtl(m, dropZeroSens = TRUE)
      list(flag = .foceiSensPrune(ui), zero = innerZero(ui))
    }
    lin <- function() {
      ini({
        tka <- 0.3
        tcl <- 1.1
        tv <- 3.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }
    mexp <- function() {
      ini({
        tka <- 0.3
        tcl <- 1.1
        tv <- 3.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        matExp()
        k_depot_central <- exp(tka)
        k_central_output <- exp(tcl + eta.cl) / exp(tv + eta.v)
        cp <- central / exp(tv + eta.v)
        cp ~ add(add.sd)
      })
    }
    lagv <- function() {
      ini({
        tka <- 0.3
        tcl <- 1.1
        tv <- 3.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cpl <- lag(cp)
        cp ~ add(add.sd)
      })
    }
    for (m in list(lin, mexp, lagv)) {
      g <- suppressMessages(gate(m))
      expect_false(g$flag)
      expect_length(g$zero, 0L)
    }
  })

  test_that("no raw rxode2::.rxSens() call outside .nmRxSens()", {
    ns <- asNamespace("nlmixr2est")
    calls <- function(e) {
      if (!is.call(e)) {
        return(character(0))
      }
      h <- if (is.call(e[[1]])) deparse(e[[1]]) else as.character(e[[1]])[1]
      c(h, unlist(lapply(as.list(e)[-1], calls)))
    }
    raw <- Filter(
      function(n) {
        f <- get(n, envir = ns)
        is.function(f) && n != ".nmRxSens" && any(calls(body(f)) %in% c(".rxSens", "rxode2::.rxSens"))
      },
      ls(ns, all.names = TRUE)
    )
    expect_identical(raw, character(0))
  })

  test_that("data with replace/multiply events or a compartment turned off stays unpruned", {
    d <- data.frame(ID = 1L, TIME = c(0, 1, 2), EVID = c(1L, 0L, 0L), CMT = 1L, DV = c(0, 1, 1), AMT = c(10, 0, 0))
    expect_true(.foceiSensPruneData(d))
    expect_false(.foceiSensPruneData(transform(d, EVID = c(5L, 0L, 0L))))
    expect_false(.foceiSensPruneData(transform(d, EVID = c(6L, 0L, 0L))))
    expect_false(.foceiSensPruneData(transform(d, CMT = c(-1L, 1L, 1L))))
    expect_false(.foceiSensPruneData(transform(d, EVID = c(40101L, 0L, 0L))))
    expect_false(.foceiSensPruneData(transform(d, EVID = c(101L + 29L, 0L, 0L))))
  })

  ctl <- function(prune, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      sigdig = 4,
      dropZeroSens = prune,
      calcTables = FALSE,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
      ...
    )
  }
  fitPair <- function(m, d, ...) {
    lapply(c(pruned = TRUE, full = FALSE), function(p) {
      suppressMessages(suppressWarnings(nlmixr2(m, d, "focei", ctl(p, ...))))
    })
  }
  # theo_sd with the central amount replaced then multiplied (d56) and the depot turned off
  # at 0.75 h (dOff: absorption stops; its sensitivities reset)
  evDat <- function() {
    th <- nlmixr2data::theo_sd
    dose <- th[th$EVID != 0, ]
    ev <- function(t, amt, evid, cmt) transform(dose, TIME = t, AMT = amt, EVID = evid, CMT = cmt, DV = 0)
    srt <- function(d) d[order(d$ID, d$TIME, -d$EVID), ]
    list(
      d56 = srt(rbind(th, ev(6, 1, 5L, 2L), ev(9, 0.5, 6L, 2L))),
      dOff = srt(rbind(th, ev(0.75, 0, 2L, -1L)))
    )
  }

  test_that("pruned and unpruned fits agree: objective, gradient and fit", {
    skip_if_not(hasPrune)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    r <- fitPair(modTh, d, fast = TRUE, maxOuterIterations = 0L)
    expect_equal(r$pruned$objf, r$full$objf, tolerance = 1e-6)
    th <- r$full$theta * 1.02
    om <- r$full$omega * 1.1
    gp <- nlmixr2ObjGrad(r$pruned, theta = th, omega = om)
    gf <- nlmixr2ObjGrad(r$full, theta = th, omega = om)
    expect_equal(gp$gradient, gf$gradient, tolerance = 1e-6)
    r <- fitPair(modTh, d, fast = TRUE)
    expect_lt(abs(r$pruned$objf - r$full$objf), 1e-4)
    expect_equal(fixef(r$pruned), fixef(r$full), tolerance = 1e-4)
  })

  test_that("the pruned minimal-grid gradient (a gradient-only optimizer) matches the unpruned full grid", {
    skip_if_not(hasPrune)
    skip_if_no_sens_subset()
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    mn <- fitPair(modTh, d, fast = TRUE, outerOpt = "lbfgsb3c", maxOuterIterations = 0L)
    fl <- fitPair(modTh, d, fast = TRUE, outerOpt = "trust", maxOuterIterations = 0L)
    th <- fl$full$theta * 1.02
    om <- fl$full$omega * 1.1
    gf <- nlmixr2ObjGrad(fl$full, theta = th, omega = om)
    for (f in list(mn$pruned, mn$full, fl$pruned)) {
      expect_equal(nlmixr2ObjGrad(f, theta = th, omega = om)$gradient, gf$gradient, tolerance = 1e-6)
    }
  })

  test_that("replace/multiply events and a compartment turned off fit the same pruned or not", {
    skip_if_not(hasPrune)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    for (d in evDat()) {
      r <- fitPair(modTh, d, fast = TRUE, maxOuterIterations = 0L)
      expect_equal(r$pruned$objf, r$full$objf, tolerance = 1e-8)
    }
  })

  test_that("a model whose sensitivities all prune away keeps the analytic gradient", {
    skip_if_not(hasPrune)
    skip_on_cran()
    # the ODE reads no parameter, so its only sensitivity state is structurally zero
    modC <- function() {
      ini({
        tv <- 2.3
        eta.v ~ 0.1
        add.sd <- 0.1
      })
      model({
        v <- exp(tv + eta.v)
        d / dt(x) <- -0.5 * x
        cp <- x / v
        cp ~ add(add.sd)
      })
    }
    tt <- c(0.5, 1, 2, 4, 6)
    off <- c(-0.3, -0.1, 0, 0.15, 0.3, -0.2)
    d <- do.call(
      rbind,
      lapply(seq_along(off), function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, EVID = 1, AMT = 100, DV = NA),
          data.frame(
            ID = i,
            TIME = tt,
            EVID = 0,
            AMT = 0,
            DV = round(100 * exp(-0.5 * tt) / exp(2 + off[i]) * (1 + 0.02 * cos(i * tt)), 4)
          )
        )
      })
    )
    expect_equal(innerZero(uiCtl(modC, dropZeroSens = TRUE)), "rx__sens_x_BY_ETA_1___")
    ctl <- function(...) {
      foceiControl(print = 0L, sigdig = 7, maxOuterIterations = 0L, covMethod = "", ...)
    }
    f <- suppressMessages(nlmixr2(modC, d, "focei", ctl(fast = TRUE, dropZeroSens = TRUE)))
    expect_true(f$env$nAnalyticGradDirect > 0)
    g <- .foceiGradDirect(f)
    base <- fixef(f)
    ofvAt <- function(nm, val) {
      ui <- do.call(rxode2::ini, c(list(f$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(ui, d, "focei", ctl())))$objf
    }
    fd <- vapply(
      names(base),
      function(nm) {
        h <- 1e-3 * max(abs(base[[nm]]), 1)
        (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h)
      },
      numeric(1)
    )
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.01)
  })

  test_that("Laplace: the pruned third-order outer model carries fewer states and the gradient is unchanged", {
    skip_if_not(hasPrune)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    r <- lapply(c(pruned = TRUE, full = FALSE), function(p) {
      suppressMessages(suppressWarnings(nlmixr2(
        modTh,
        d,
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          sigdig = 4,
          fast = TRUE,
          dropZeroSens = p,
          calcTables = FALSE,
          maxOuterIterations = 0L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
        )
      )))
    })
    ns <- vapply(
      r,
      function(f) length(grep("^rx__sens_", rxode2::rxModelVars(f$env$foceiModel$outer)$state)),
      1L
    )
    expect_lt(ns[["pruned"]], ns[["full"]])
    th <- r$full$theta * 1.05
    om <- r$full$omega * 1.2
    gp <- nlmixr2ObjGrad(r$pruned, theta = th, omega = om)
    gf <- nlmixr2ObjGrad(r$full, theta = th, omega = om)
    expect_equal(gp$objective, gf$objective, tolerance = 1e-8)
    expect_lt(max(abs(gp$gradient - gf$gradient)) / max(abs(gf$gradient)), 1e-8)
  })

  # steady-state, reset, infusion-rate, parameter-dependent initial condition and covariate-only cases
  modIc <- function() {
    ini({
      tka <- 0.3
      tcl <- 1.1
      tv <- 3.3
      tic <- 3
      eta.cl ~ 0.3
      eta.ic ~ 0.1
      add.sd <- 0.8
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      center(0) <- tic * exp(eta.ic)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  modCov <- function() {
    ini({
      tka <- 0.3
      bka <- 0.2
      tcl <- 1.1
      tv <- 3.3
      bv <- 0.5
      eta.cl ~ 0.3
      eta.bv ~ 0.05
      add.sd <- 0.8
    })
    model({
      lw <- log(WT / 70)
      ka <- exp(tka + bka * lw)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + (bv + eta.bv) * lw)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  doseDat <- function(doses) {
    th <- nlmixr2data::theo_sd
    th <- th[th$ID %in% 1:4, ]
    obs <- th[th$EVID == 0, ]
    obs$RATE <- obs$SS <- obs$II <- 0
    for (n in c("RATE", "SS", "II")) {
      if (is.null(doses[[n]])) doses[[n]] <- 0
    }
    wt <- unique(th[, c("ID", "WT")])
    d <- merge(do.call(rbind, lapply(wt$ID, function(i) cbind(ID = i, doses, DV = 0))), wt, by = "ID")
    d <- rbind(d[, names(obs)], obs[, names(obs)])
    d[order(d$ID, d$TIME, -(d$EVID != 0)), ]
  }
  test_that("steady state, reset, rate, initial-condition and covariate cases agree pruned or not", {
    skip_if_not(hasPrune)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    df <- function(...) data.frame(...)
    cases <- list(
      ssBolus = list(modTh, df(TIME = c(0, 12), AMT = 160, EVID = 1, CMT = 1, SS = c(1, 0), II = c(12, 0))),
      ssInf = list(modTh, df(TIME = c(0, 12), AMT = 160, EVID = 1, CMT = 1, RATE = 80, SS = c(1, 0), II = c(12, 0))),
      ssInfCentral = list(modTh, df(TIME = 0, AMT = 160, EVID = 1, CMT = 2, RATE = 80, SS = 1, II = 12)),
      reset = list(
        modTh,
        df(TIME = c(0, 5, 10, 12), AMT = c(300, 100, 0, 200), EVID = c(1, 1, 3, 1), CMT = c(1, 2, 1, 1))
      ),
      rate = list(modTh, df(TIME = c(0, 12), AMT = c(160, 100), EVID = 1, CMT = c(2, 1), RATE = c(40, 50))),
      icCenter = list(modIc, df(TIME = c(0, 10), AMT = c(300, 200), EVID = c(1, 4), CMT = 1)),
      covOnly = list(modCov, df(TIME = c(0, 8, 14), AMT = c(200, 100, 100), EVID = 1, CMT = c(1, 1, 2)))
    )
    for (nm in names(cases)) {
      d <- doseDat(cases[[nm]][[2]])
      for (est in c("focei", "foce")) {
        r <- lapply(c(pruned = TRUE, full = FALSE), function(p) {
          suppressMessages(suppressWarnings(nlmixr2(
            cases[[nm]][[1]],
            d,
            est,
            ctl(p, fast = TRUE, maxOuterIterations = 0L)
          )))
        })
        ns <- vapply(r, function(f) length(grep("^rx__sens_", rxode2::rxModelVars(f$env$foceiModel$inner)$state)), 1L)
        expect_lt(ns[["pruned"]], ns[["full"]])
        th <- r$full$theta * 1.05
        om <- r$full$omega * 1.2
        for (pt in list(list(NULL, NULL), list(th, om))) {
          gp <- nlmixr2ObjGrad(r$pruned, theta = pt[[1]], omega = pt[[2]])
          gf <- nlmixr2ObjGrad(r$full, theta = pt[[1]], omega = pt[[2]])
          info <- paste(nm, est)
          expect_equal(gp$objective, gf$objective, tolerance = 1e-8, info = info)
          expect_lt(max(abs(gp$gradient - gf$gradient)) / max(abs(gf$gradient)), 1e-8, label = info)
        }
      }
    }
  })

  test_that("the likelihood routes (.foceiInnerEnv) keep the full grid for replace records", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(hasPrune)
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$CMT <- ifelse(.d$EVID == 0, 2, 1)
    .r <- .d[!duplicated(.d$ID), ]
    .r$TIME <- 3
    .r$EVID <- 5
    .r$CMT <- 2
    .r$AMT <- 50
    .r$DV <- 0
    .rep <- rbind(.d, .r)
    .rep <- .rep[order(.rep$ID, .rep$TIME, .rep$EVID == 0), ]
    .nState <- function(data) {
      .ui <- rxode2::rxUiDecompress(nlmixr2(.m))
      .env <- .foceiInnerEnv(.ui, data, .foceiLikControl("focei", rxode2::rxControl()), "focei")
      length(rxode2::rxModelVars(.env$model$inner)$state)
    }
    # pruned: the two states and their sensitivities without the depot's to eta.cl and eta.v
    expect_equal(.nState(.d), 6L)
    expect_equal(.nState(.rep), 8L)
  })
})

nmTest({
  test_that("control conversions keep dropZeroSensDefault", {
    .asked <- function(ctl) ctl$dropZeroSensDefault
    expect_false(.asked(.foceiFamilyControlAs(laplaceControl(dropZeroSens = TRUE), "foceiControl")))
    expect_true(.asked(.foceiFamilyControlAs(laplaceControl(), "foceiControl")))
    expect_false(.asked(.stieltjesControlAs(foceiControl(dropZeroSens = TRUE), stieltjesControl)))
    expect_true(.asked(.stieltjesControlAs(foceiControl(), stieltjesControl)))
    expect_true(.asked(getValidNlmixrCtl.its(list(foceiControl()))))
    expect_false(.asked(getValidNlmixrCtl.its(list(foceiControl(dropZeroSens = TRUE)))))
  })

  test_that("npag reads the compartments of the model the data are fit with", {
    skip_on_cran()
    m <- function() {
      ini({
        tka <- 0.3
        tcl <- 0.5
        tv <- 3
        eta.ka ~ 0.1
        eta.cl ~ 0.1
        a1 <- 0.3
        a2 <- 3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp2 <- 10 * center / v + 5
        cp ~ add(a1)
        cp2 ~ add(a2)
      })
    }
    tm <- c(0.5, 1, 2, 4, 8, 12, 24)
    d <- do.call(
      rbind,
      lapply(1:6, function(i) {
        ka <- exp(0.3 + 0.3 * sin(5 * i))
        ke <- exp(0.5 + 0.3 * cos(3 * i) - 3)
        cp <- 100 / exp(3) * ka / (ka - ke) * (exp(-ke * tm) - exp(-ka * tm))
        rbind(
          data.frame(ID = i, TIME = 0, DV = NA, AMT = 100, EVID = 1, CMT = "depot"),
          data.frame(ID = i, TIME = tm, DV = cp + 0.1 * sin(7 * tm), AMT = 0, EVID = 0, CMT = "cp"),
          data.frame(ID = i, TIME = tm, DV = 10 * cp + 5 + cos(7 * tm), AMT = 0, EVID = 0, CMT = "cp2"),
          data.frame(ID = i, TIME = 30, DV = NA, AMT = 1, EVID = 5, CMT = "depot")
        )
      })
    )
    w <- character(0)
    fit <- withCallingHandlers(
      suppressMessages(nlmixr2(m, d, "npag", npagControl(print = 0, cycles = 2, calcTables = FALSE))),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      }
    )
    expect_false(any(grepl("endpoint", c(w, fit$runInfo))))
  })
})
