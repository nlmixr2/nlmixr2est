nmTest({
  # An ll() row that hits rxode2's protected arithmetic (log(0), x/0) has a constant value, so its
  # eta score, Hessian and gradient terms are zero (#2228).
  test_that(".foceiLlFlatLines() tests the parameter operands per endpoint, and every direction", {
    .l <- .foceiLlFlatLines(
      symengine::S("rxEq(CMT, 3)*log(THETA_1_*center) + rxEq(CMT, 4)*(DV - b)/ETA_1_ + log(WT) + DV/pi"),
      "rx_pred_",
      c("ETA_1_", "THETA_1_"),
      "center",
      function(st, d) symengine::S(paste0("rx__sens_", st, "_BY_", d, "__"))
    )
    expect_length(.l, 3L)
    .t <- strsplit(sub("^rx_llhit_~", "", .l[1]), "+", fixed = TRUE)[[1]]
    expect_setequal(.t, c("(CMT==3)*(center*THETA[1]<=0)", "(CMT==4)*(ETA[1]==0)"))
    expect_match(.l[2], "^rx_llflat_ETA_1__=\\(rx_llhit_>0\\)")
    expect_match(.l[2], "rx__sens_center_BY_ETA_1__", fixed = TRUE)
    expect_match(.l[3], "^rx_llflat_THETA_1__=")
    # a symbolic exponent only counts when it is negative
    expect_match(
      .foceiLlFlatLines(symengine::S("THETA_1_^ETA_1_"), "rx_pred_", "ETA_1_", character(0), function(...) 0)[1],
      "(THETA[1]==0)*(ETA[1]<0)",
      fixed = TRUE
    )
    expect_identical(
      .foceiLlFlatLines(
        symengine::S("-0.5*(DV - THETA_1_)^2 + log(WT)"),
        "rx_pred_",
        "ETA_1_",
        character(0),
        function(...) 0
      ),
      character(0)
    )
  })

  test_that("a Gaussian prediction gets no guards: only a log-density does", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        lcp <- log(center / v)
        lcp ~ add(add.sd) + dnorm()
      })
    }
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod))
    .lhs <- function(llik) {
      .am <- .foceiAnalyticAugModelDirs(.ui, c("ETA_1_", "THETA_1_"), llik = llik)
      skip_if(is.null(.am))
      rxode2::rxModelVars(.am$augMod)$lhs
    }
    # the covariance build's rx_predf_ is the prediction log(center / v)
    expect_false(any(grepl("^rx_llflat_", .lhs(FALSE))))
    # the ll() route's rx_predf_ is the dnorm() log-density
    expect_true(all(c("rx_llflat_ETA_1__", "rx_llflat_THETA_1__") %in% .lhs(TRUE)))
  })

  .llProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      llsd <- prop.sd * cp
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }

  .ctl <- function() {
    laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      etaPolish = "none",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    )
  }

  # fit, with the output columns of every model it compiles (the bundle cache dropped so all are built)
  .capFit <- function(model, dat) {
    .ui <- rxode2::.copyUi(rxode2::rxode2(model))
    assign("control", .ctl(), envir = .ui)
    unlink(.ui$foceiModelCache)
    .lhs <- list()
    .orig <- .nlmixr2estRxode2
    local_mocked_bindings(.nlmixr2estRxode2 = function(model, ...) {
      .m <- .orig(model, ...)
      .lhs[[length(.lhs) + 1L]] <<- rxode2::rxModelVars(.m)$lhs
      .m
    })
    list(fit = suppressMessages(suppressWarnings(nlmixr2(model, dat, "laplace", .ctl()))), lhs = .lhs)
  }

  # the roles (inner, 2nd-order, outer) of the captured models that carry every one of `cols`
  .guarded <- function(lhs, cols) {
    .role <- vapply(
      lhs,
      function(.l) {
        if ("rx__d2pred_1_1__" %in% .l) {
          "hess2"
        } else if ("rx_predf_" %in% .l) {
          "outer"
        } else if ("rx_pred_" %in% .l) {
          "inner"
        } else {
          "other"
        }
      },
      character(1)
    )
    sort(unique(.role[vapply(lhs, function(.l) all(cols %in% .l), logical(1))]))
  }

  test_that("an ll() row at a zero prediction is a constant of the Laplace objective", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .z <- .d$EVID == 0 & .d$TIME == 0
    .d$DV[.z] <- 0 # observations right after the dose: the prediction and the ll() sd are 0
    .d2 <- .d[!.z, ]
    .fit <- function(dat) suppressMessages(suppressWarnings(nlmixr2(.llProp, dat, "laplace", .ctl())))
    .f <- .fit(.d)
    .f2 <- .fit(.d2)
    .th <- .f2$theta * 1.02
    .om <- .f2$omega * 1.1
    .g <- nlmixr2ObjGrad(.f, theta = .th, omega = .om)
    .g2 <- nlmixr2ObjGrad(.f2, theta = .th, omega = .om)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    # the gradient is the one without those rows, which differ from the objective by a constant
    expect_equal(.g$gradient, .g2$gradient, tolerance = 1e-6)
    .g1 <- nlmixr2ObjGrad(.f, theta = .th * 1.01, omega = .om)
    .g21 <- nlmixr2ObjGrad(.f2, theta = .th * 1.01, omega = .om)
    expect_equal(.g1$objective - .g21$objective, .g$objective - .g2$objective, tolerance = 1e-6)
    # and the central difference of the objective itself
    .fd <- vapply(
      seq_along(.th),
      function(.i) {
        .h <- 1e-3 * max(abs(.th[.i]), 0.1)
        .tp <- .tm <- .th
        .tp[.i] <- .tp[.i] + .h
        .tm[.i] <- .tm[.i] - .h
        (nlmixr2ObjGrad(.f, theta = .tp, omega = .om)$objective -
          nlmixr2ObjGrad(.f, theta = .tm, omega = .om)$objective) /
          (2 * .h)
      },
      numeric(1)
    )
    expect_equal(unname(.g$gradient[names(.th)]), .fd, tolerance = 1e-3)
  })

  # The value of a row that hits the protection can still move: here the hazard is 0 once the exposure is
  # off, so DV * log(haz) takes log(0), but the cumulative hazard keeps moving.  Its derivatives stay.
  .tte <- function() {
    ini({
      tlh <- -1
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- 1.5
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      haz <- exp(tlh) * cp * ON
      d / dt(cumhaz) <- haz
      ll(err) ~ DV * log(haz) - cumhaz
    })
  }

  test_that("a protected row whose value still moves keeps its derivatives (time-to-event, exposure off)", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .d$ON <- as.integer(.d$TIME < 6)
    .o <- .d$EVID == 0
    .d$DV[.o] <- 0
    .d$DV[.o & .d$TIME > 0.5 & .d$TIME < 4 & .d$ID %% 2 == 0] <- 1
    .c <- .capFit(.tte, .d)
    .f <- .c$fit
    # the guards are there (inner, 2nd-order and outer models), and stay off the rows that move
    expect_equal(.guarded(.c$lhs, c("rx_llflat_ETA_1__", "rx_llflat_ETA_2__")), c("hess2", "inner", "outer"))
    expect_equal(.guarded(.c$lhs, "rx_llflat_THETA_1__"), "outer")
    .th <- .f$theta * 1.02
    .om <- .f$omega * 1.1
    .g <- nlmixr2ObjGrad(.f, theta = .th, omega = .om)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    .fd <- vapply(
      seq_along(.th),
      function(.i) {
        .h <- 1e-3 * max(abs(.th[.i]), 0.1)
        .tp <- .tm <- .th
        .tp[.i] <- .tp[.i] + .h
        .tm[.i] <- .tm[.i] - .h
        (nlmixr2ObjGrad(.f, theta = .tp, omega = .om)$objective -
          nlmixr2ObjGrad(.f, theta = .tm, omega = .om)$objective) /
          (2 * .h)
      },
      numeric(1)
    )
    expect_equal(unname(.g$gradient[names(.th)]), .fd, tolerance = 1e-3)
  })

  # Every term frozen, and the generated eta score is spurious: lam = exp(tl + eta.l) * ON is 0 once the
  # exposure is off, so DV * log(lam) takes log(0), while symengine's d/d eta.l of it is DV.  The inner
  # mode, its Hessian and the gradient are those without the rows.
  .pois <- function() {
    ini({
      tl <- 0.5
      eta.l ~ 0.2
    })
    model({
      lam <- exp(tl + eta.l) * ON
      ll(err) ~ DV * log(lam) - lam - lgamma(DV + 1)
    })
  }

  test_that("an ll() row frozen along an eta has no eta score or Hessian (Poisson, exposure off)", {
    skip_on_cran()
    .n <- 20L
    .t <- 1:8
    .d <- data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), EVID = 0L)
    .d$ON <- as.integer(.d$TIME <= 4)
    .d$DV <- rxode2::rxWithSeed(7, rxode2::rxpois(2, n = nrow(.d)))
    .d$DV[.d$ON == 0] <- 1
    .d2 <- .d[.d$ON == 1, ]
    .fit <- function(dat) suppressMessages(suppressWarnings(nlmixr2(.pois, dat, "laplace", .ctl())))
    .f <- .fit(.d)
    .f2 <- .fit(.d2)
    .th <- .f2$theta * 1.02
    .om <- .f2$omega * 1.1
    .g <- nlmixr2ObjGrad(.f, theta = .th, omega = .om)
    .g2 <- nlmixr2ObjGrad(.f2, theta = .th, omega = .om)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    expect_equal(.g$gradient, .g2$gradient, tolerance = 1e-6)
    expect_equal(.f$eta$eta.l, .f2$eta$eta.l, tolerance = 1e-6)
  })

  # The same with a spurious curvature: d/d eta.l of DV * log((1 + exp(tl + eta.l)) * ON) is
  # DV * e / (1 + e) once symengine cancels ON, so the 2nd- and 3rd-order guards are needed as well.
  .poisCurv <- function() {
    ini({
      tl <- 0.5
      eta.l ~ 0.2
    })
    model({
      l <- tl + eta.l
      lam <- (1 + exp(l)) * ON
      ll(err) ~ DV * log(lam) - lam - lgamma(DV + 1)
    })
  }

  test_that("an ll() row frozen along an eta has no eta curvature either", {
    skip_on_cran()
    .n <- 20L
    .t <- 1:8
    .d <- data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), EVID = 0L)
    .d$ON <- as.integer(.d$TIME <= 4)
    .d$DV <- rxode2::rxWithSeed(11, rxode2::rxpois(3, n = nrow(.d)))
    .d$DV[.d$ON == 0] <- 2
    .d2 <- .d[.d$ON == 1, ]
    .c <- .capFit(.poisCurv, .d)
    expect_equal(.guarded(.c$lhs, "rx_llflat_ETA_1__"), c("hess2", "inner", "outer"))
    .f2 <- suppressMessages(suppressWarnings(nlmixr2(.poisCurv, .d2, "laplace", .ctl())))
    .th <- .f2$theta * 1.02
    .om <- .f2$omega * 1.1
    .g <- nlmixr2ObjGrad(.c$fit, theta = .th, omega = .om)
    .g2 <- nlmixr2ObjGrad(.f2, theta = .th, omega = .om)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    expect_equal(.g$gradient, .g2$gradient, tolerance = 1e-6)
    expect_equal(.c$fit$eta$eta.l, .f2$eta$eta.l, tolerance = 1e-6)
  })

  # A lag()ged value or a tte() endpoint (#2256): the probe steps a lagged value along its eta
  # sensitivity.  The analytic outer gradient declines these models, so the guard keeps the inner mode
  # and the objective those without the frozen rows.
  .countData <- function(n, seed) {
    .t <- 1:8
    .d <- data.frame(ID = rep(seq_len(n), each = length(.t)), TIME = rep(.t, n), EVID = 0L)
    .d$ON <- as.integer(.d$TIME <= 4)
    .d$DV <- rxode2::rxWithSeed(seed, rxode2::rxpois(2, n = nrow(.d)))
    .d$DV[.d$ON == 0] <- 1
    .d
  }
  # the objective at tl, without and with the frozen rows
  .objPair <- function(model, d, d2, tl) {
    .o <- function(dat) {
      suppressMessages(suppressWarnings(nlmixr2(rxode2::ini(model, tl = tl), dat, "laplace", .ctl())))$objective
    }
    .o(d) - .o(d2)
  }

  # DV * log(mu) is frozen once the exposure is off, while symengine's d/d eta.l of it is DV; the
  # lagged term is off there too
  .poisLag <- function() {
    ini({
      tl <- 0.5
      eta.l ~ 0.2
    })
    model({
      mu <- exp(tl + eta.l) * ON
      lam <- mu
      ll(err) ~ DV * log(mu) - mu - lgamma(DV + 1) - 0.1 * ON * lag0(lam, 1)
    })
  }

  test_that("an ll() row frozen along an eta is a constant beside a lag()ged value", {
    skip_on_cran()
    .d <- .countData(20L, 7)
    .d2 <- .d[.d$ON == 1, ]
    .c <- .capFit(.poisLag, .d)
    expect_equal(.guarded(.c$lhs, "rx_llflat_ETA_1__"), "inner")
    .f2 <- suppressMessages(suppressWarnings(nlmixr2(.poisLag, .d2, "laplace", .ctl())))
    expect_equal(.c$fit$eta$eta.l, .f2$eta$eta.l, tolerance = 1e-6)
    expect_equal(.objPair(.poisLag, .d, .d2, 0.4), .objPair(.poisLag, .d, .d2, 0.6), tolerance = 1e-6)
  })

  # the inner model's guard of eta.l on rows switched on, on, off, off, off, on
  .lagFlags <- function(model, params = c("THETA[1]" = 0.5, "ETA[1]" = 0.1)) {
    .ui <- rxode2::.copyUi(rxode2::rxode2(model))
    assign("control", laplaceControl(fast = TRUE), envir = .ui)
    .s <- suppressMessages(rxUiGet.foceEnv(list(.ui)))
    .d <- data.frame(id = 1, time = 1:6, evid = 0, DV = 1, ON = c(1, 1, 0, 0, 0, 1))
    rxode2::rxSolve(
      rxode2::rxode2(.s$..inner),
      .d,
      params = params,
      returnType = "data.frame"
    )$rx_llflat_ETA_1__
  }

  test_that("a protected row whose lag()ged value still moves keeps its derivatives", {
    skip_on_cran()
    # the lagged term is not switched off: on the first row off it still reads the last exposure
    .m <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        lam <- mu
        ll(err) ~ DV * log(mu) - mu - lgamma(DV + 1) - 0.1 * lag0(lam, 1)
      })
    }
    expect_equal(.lagFlags(.m), c(0, 0, 0, 1, 1, 0))
  })

  test_that("a lag()ged value frozen by the protection in its own definition does not step", {
    skip_on_cran()
    # v is log(0) once the exposure is off, but its generated eta sensitivity is 1
    .m <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.m), c(0, 0, 0, 1, 1, 1))
  })

  test_that("a protected value read through diff0() or another lag()ged variable is guarded", {
    skip_on_cran()
    # diff0(v) still moves on the first row off (through the last exposure), then is frozen
    .d0 <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        ll(err) ~ DV * diff0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.d0), c(0, 0, 0, 1, 1, 0))
    # b reads a and its history; the log-density reads b's history, frozen from the 2nd row off
    .ab <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        a <- log(mu)
        b <- lag0(a, 1) + a
        ll(err) ~ DV * lag0(b, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.ab), c(0, 0, 0, 0, 1, 1))
  })

  test_that("a lag()ged variable that reads its own history gets guards that compile", {
    skip_on_cran()
    # a running sum dividing by a theta: its hit reads only the history of its own hit
    .m <- function() {
      ini({
        tl <- 0.5
        cl <- 1
        eta.l ~ 0.2
      })
      model({
        cumx <- lag0(cumx, 1) + ON / (cl * exp(eta.l))
        mu <- exp(tl + 0.1 * cumx) * ON
        ll(err) ~ DV * log(mu) - mu - lgamma(DV + 1)
      })
    }
    expect_equal(
      suppressWarnings(.lagFlags(.m, c("THETA[1]" = 0.5, "THETA[2]" = 1, "ETA[1]" = 0.1))),
      c(0, 0, 1, 1, 1, 0)
    )
  })

  test_that("a protected lag()ged variable defined twice is guarded per definition (#2277)", {
    skip_on_cran()
    # rxode2 chains the definitions through a snapshot; v is log(0) + 1 once the exposure is off
    .re <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        v <- v + 1
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.re), c(0, 0, 0, 1, 1, 1))
    # the middle definition reads a snapshot: its own sensitivity and value, not v's last
    .re3 <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        v <- v + 1
        v <- v * 2
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.re3), c(0, 0, 0, 1, 1, 1))
    .innerLines <- function(model) {
      .ui <- rxode2::.copyUi(rxode2::rxode2(model))
      assign("control", laplaceControl(fast = TRUE), envir = .ui)
      strsplit(suppressMessages(rxUiGet.foceEnv(list(.ui)))$..inner, "\n")[[1]]
    }
    .step <- grep("^rx_llstepv_1_ETA_1__=", .innerLines(.re3), value = TRUE)
    expect_length(.step, 3L)
    expect_equal(grepl("rx_lsens_1_ETA_1_", .step, fixed = TRUE), c(FALSE, FALSE, TRUE))
    # each branch of an if/else is a definition
    .ie <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        if (ON == 1) {
          v <- log(mu)
        } else {
          v <- 2 * log(mu)
        }
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.ie), c(0, 0, 0, 1, 1, 1))
    # a later definition that moves again: v steps by its own sensitivity once the exposure is back
    .mv <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        v <- v + 0.1 * eta.l
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.mv), c(0, 0, 0, 0, 0, 0))
    # v reads w through its snapshot, so it steps by w's first definition, not its last
    .vw <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        w <- log(mu)
        v <- w + 1
        w <- 2 * w
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.vw), c(0, 0, 0, 1, 1, 1))
    # a later definition reading the variable's own history: its hit reads only that history
    .vh <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        v <- v + 0.5 * lag0(v, 1)
        ll(err) ~ DV * lag0(v, 1) - 0.5 * ON
      })
    }
    expect_equal(.lagFlags(.vh), c(0, 0, 0, 0, 0, 0))
    .hit <- grep("^rx_llhitv_1_=", .innerLines(.vh), value = TRUE)
    expect_length(.hit, 2L)
    expect_false(grepl("(?<![(_A-Za-z0-9])rx_llhitv_1_(?![A-Za-z0-9_])", sub("^[^=]*=", "", .hit[2]), perl = TRUE))
  })

  test_that("an ll() row reading a reassigned protected lag()ged value is a constant (#2277)", {
    skip_on_cran()
    # lag0(v) is log(0) + 1 from the 2nd row off, while its generated eta sensitivity is 1
    .m <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        mu <- exp(tl + eta.l) * ON
        v <- log(mu)
        v <- v + 1
        ll(err) ~ DV * log(mu) - mu - lgamma(DV + 1) + 0.1 * DV * lag0(v, 1)
      })
    }
    .d <- .countData(20L, 7)
    .d2 <- .d[.d$TIME <= 5, ]
    .c <- .capFit(.m, .d)
    expect_equal(.guarded(.c$lhs, "rx_llflat_ETA_1__"), "inner")
    .f2 <- suppressMessages(suppressWarnings(nlmixr2(.m, .d2, "laplace", .ctl())))
    expect_equal(.c$fit$eta$eta.l, .f2$eta$eta.l, tolerance = 1e-6)
    expect_equal(.objPair(.m, .d, .d2, 0.4), .objPair(.m, .d, .d2, 0.6), tolerance = 1e-6)
  })

  test_that("a protected lag()ged definition reading its own variable gives no guards", {
    .lag <- list(
      vars = "v",
      nHist = 0L,
      hist = function(e) e,
      txt = function(e, p) rxode2::rxFromSE(e),
      defVar = c(1L, 1L),
      rhs = list(symengine::S("log(ETA_1_)"), symengine::S("v + 1")),
      histVar = integer(0)
    )
    .p <- symengine::S("DV * log(v)")
    .sens <- function(...) 0
    expect_identical(.foceiLlFlatLines(.p, "rx_pred_", "ETA_1_", character(0), .sens, lag = .lag), character(0))
    .lag$defVar <- 1L
    .lag$rhs <- .lag$rhs[1]
    expect_match(.foceiLlFlatLines(.p, "rx_pred_", "ETA_1_", character(0), .sens, lag = .lag)[1], "^rx_llhitv_1_=")
  })

  # the same count rows beside a tte() endpoint sharing the eta
  .poisTte <- function() {
    ini({
      tl <- 0.5
      th <- -1.5
      eta.l ~ 0.2
    })
    model({
      lam <- exp(tl + eta.l) * ON
      haz <- exp(th + eta.l)
      ll(cnt) ~ DV * log(lam) - lam - lgamma(DV + 1)
      ev ~ tte(haz)
    })
  }

  test_that("an ll() row frozen along an eta is a constant beside a tte() endpoint", {
    skip_on_cran()
    skip_if_not(.nlmixr2estRxode2HasTte(), "rxode2 without tte() endpoints")
    .n <- 30L
    .c <- .countData(.n, 7)
    .c$EVID <- NULL
    .c$DVID <- 1L
    .e <- do.call(
      rbind,
      lapply(seq_len(.n), function(.i) {
        .te <- rxode2::rxWithSeed(100 + .i, rxode2::rxexp(0.2, n = 1))
        data.frame(ID = .i, TIME = c(0, min(.te, 8)), DVID = 2L, ON = 1L, DV = c(0, as.numeric(.te < 8)))
      })
    )
    .d <- rbind(.c[, names(.e)], .e)
    .d <- .d[order(.d$ID, .d$TIME, .d$DVID), ]
    .d2 <- .d[!(.d$DVID == 1L & .d$ON == 0L), ]
    .cf <- .capFit(.poisTte, .d)
    expect_equal(.guarded(.cf$lhs, "rx_llflat_ETA_1__"), "inner")
    .f2 <- suppressMessages(suppressWarnings(nlmixr2(.poisTte, .d2, "laplace", .ctl())))
    expect_equal(.cf$fit$eta$eta.l, .f2$eta$eta.l, tolerance = 1e-6)
    expect_equal(.objPair(.poisTte, .d, .d2, 0.4), .objPair(.poisTte, .d, .d2, 0.6), tolerance = 1e-6)
  })
})
