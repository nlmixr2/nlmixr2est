# Structurally zero sensitivity states left out of the inner/outer models
# (foceiControl(sensPrune=)): one decision per fit, same zero set inside and outside.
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

  test_that("the flag defaults to TRUE and off leaves every build unpruned", {
    withr::with_options(list(nlmixr2est.sensPrune = NULL), expect_true(foceiControl()$sensPrune))
    expect_error(foceiControl(sensPrune = NA))
    ui <- uiCtl(modW, sensPrune = FALSE)
    expect_false(.foceiSensPrune(ui))
    a <- suppressMessages(rxUiGet.foceiEtaS(list(ui)))
    expect_null(a$..sensZero)
    expect_false(isTRUE(a$..nmSensPrune))
  })

  test_that("the model cache key depends on the flag", {
    skip_if_not(hasPrune)
    d0 <- rxUiGet.foceiModelDigest(list(uiCtl(modW, sensPrune = FALSE)))
    d1 <- rxUiGet.foceiModelDigest(list(uiCtl(modW, sensPrune = TRUE)))
    expect_false(identical(d0, d1))
  })

  test_that("pruned sets: 2-cmt oral 2, transit with ce observed 13 of 24", {
    skip_if_not(hasPrune)
    z <- innerZero(uiCtl(modW, sensPrune = TRUE))
    expect_setequal(z, c("rx__sens_depot_BY_ETA_2___", "rx__sens_depot_BY_ETA_3___"))
    z <- innerZero(uiCtl(modT, sensPrune = TRUE))
    expect_length(z, 13L)
    expect_true(all(grepl("_BY_ETA_[0-9]+___$", z)))
    expect_false(any(grepl("^rx__sens_ce_", z)))
  })

  test_that("the pruned inner and outer models carry the kept sensitivities only", {
    skip_if_not(hasPrune)
    skip_on_cran()
    sensSt <- function(m) grep("^rx__sens_", rxode2::rxModelVars(m)$state, value = TRUE)
    m <- suppressMessages(uiCtl(modW, sensPrune = TRUE, fast = TRUE)$foceiModel)
    st <- sensSt(m$inner)
    expect_false(any(c("rx__sens_depot_BY_ETA_2___", "rx__sens_depot_BY_ETA_3___") %in% st))
    expect_length(
      sensSt(suppressMessages(uiCtl(modW, sensPrune = FALSE, fast = TRUE)$foceiModel)$inner),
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
      ui <- uiCtl(m, sensPrune = TRUE)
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
      sensPrune = prune,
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
    expect_equal(innerZero(uiCtl(modC, sensPrune = TRUE)), "rx__sens_x_BY_ETA_1___")
    ctl <- function(...) {
      foceiControl(print = 0L, sigdig = 7, maxOuterIterations = 0L, covMethod = "", ...)
    }
    f <- suppressMessages(nlmixr2(modC, d, "focei", ctl(fast = TRUE, sensPrune = TRUE)))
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
})
