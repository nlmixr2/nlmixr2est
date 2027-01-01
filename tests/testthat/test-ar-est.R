nmTest({
  test_that("ar(1) autocorrelated residual estimation recovers cor (saem + focei)", {
    skip_on_cran()

    # simulate AR(1) residual data (continuous-time, phi = cor^dt) at cor = 0.7
    .m <- function() {
      ini({
        tka <- log(1.2)
        tcl <- log(0.2)
        tv <- log(5)
        eta.cl ~ 0.09
        add.sd <- 0.4
        ar1.cor <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor)
      })
    }
    .ev <- rxode2::et(rxode2::et(amt = 100), seq(0.5, 24, by = 1))
    .sim <- rxode2::rxWithSeed(2026, rxode2::rxSolve(.m, .ev, nSub = 40, returnType = "data.frame", addDosing = TRUE))
    .idc <- if ("sim.id" %in% names(.sim)) "sim.id" else "id"
    .dat <- data.frame(
      ID = .sim[[.idc]],
      TIME = .sim$time,
      EVID = ifelse(is.na(.sim$evid), 0, .sim$evid),
      AMT = ifelse(is.na(.sim$amt), 0, .sim$amt),
      DV = ifelse(is.na(.sim$evid) | .sim$evid == 0, .sim$sim, NA)
    )
    .dat$EVID[.dat$AMT > 0] <- 1

    # fit with cor started well away from the truth (0.3) to exercise recovery
    .mF <- function() {
      ini({
        tka <- log(1)
        tcl <- log(0.3)
        tv <- log(7)
        eta.cl ~ 0.1
        add.sd <- 0.6
        ar1.cor <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor)
      })
    }

    # SAEM: whitened-conditional E-step/M-step (grid-search cor update)
    .fs <- .nlmixr(.mF, .dat, est = "saem", control = saemControl(nBurn = 150, nEm = 150, print = 0, seed = 42))
    .corS <- unname(.fs$parFixedDf["ar1.cor", "Estimate"])
    .sdS <- unname(.fs$parFixedDf["add.sd", "Estimate"])
    expect_equal(.corS, 0.7, tolerance = 0.12)
    expect_equal(.sdS, 0.4, tolerance = 0.12)

    # FOCEI: norm-form (mean/variance) whitened residual -> exact eta-Hessian
    .ff <- .nlmixr(.mF, .dat, est = "focei", control = foceiControl(print = 0))
    .corF <- unname(.ff$parFixedDf["ar1.cor", "Estimate"])
    .sdF <- unname(.ff$parFixedDf["add.sd", "Estimate"])
    # The bands hold with or without a bobyqa stationarity restart (#1196, driven by
    # test-focei-bobyqa-stationary-1196.R).  rxode2#1937 changed the seeded draws, so
    # the objective target follows the data actually simulated; cor/sd hold on both.
    .objfTarget <- if (sum(.dat$DV, na.rm = TRUE) > 12340) -1222.1 else -1266.6
    expect_equal(.ff$objf, .objfTarget, tolerance = 5e-4)
    expect_equal(.corF, 0.69, tolerance = 0.03)
    expect_equal(.sdF, 0.4, tolerance = 0.05)
  })

  test_that("saem mix() counts each ar() row once, not once per component (#2340)", {
    skip_on_cran()

    .sim <- function() {
      ini({
        tka <- log(1.2)
        tcl <- log(0.2)
        tv <- log(5)
        eta.cl ~ 0.04
        add.sd <- 0.4
        ar1.cor <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor)
      })
    }
    .ev <- rxode2::et(rxode2::et(amt = 100), seq(0.5, 24, by = 1))
    # two clearance subpopulations of 30 subjects
    .group <- function(cl, seed, id0) {
      .s <- rxode2::rxWithSeed(
        seed,
        rxode2::rxSolve(.sim, .ev, params = c(tcl = log(cl)), nSub = 30, returnType = "data.frame", addDosing = TRUE)
      )
      .id <- .s[[if ("sim.id" %in% names(.s)) "sim.id" else "id"]]
      .d <- data.frame(
        ID = .id + id0,
        TIME = .s$time,
        EVID = ifelse(is.na(.s$evid), 0, .s$evid),
        AMT = ifelse(is.na(.s$amt), 0, .s$amt),
        DV = ifelse(is.na(.s$evid) | .s$evid == 0, .s$sim, NA)
      )
      .d$EVID[.d$AMT > 0] <- 1
      .d
    }
    # separated groups give 0/1 responsibilities, overlapping ones fractional
    .sep <- rbind(.group(0.2, 2026, 0), .group(1, 2027, 30))
    .ovl <- rbind(.group(0.2, 2026, 0), .group(0.3, 2027, 30))

    .mF <- function() {
      ini({
        tka <- log(1)
        tcl1 <- log(0.25)
        tcl2 <- log(0.8)
        tv <- log(6)
        p1 <- 0.5
        eta.cl1 ~ 0.1
        eta.cl2 ~ 0.1
        add.sd <- 0.6
        ar1.cor <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl1), p1, exp(tcl2 + eta.cl2))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor)
      })
    }

    .mO <- .mF |> rxode2::ini(tcl1 = log(0.18), tcl2 = log(0.33))

    for (.a in list(
      list(.mF, .sep, "regress", "parallel"),
      list(.mF, .sep, "annealed", "msaem"),
      list(.mO, .ovl, "regularized", "parallel")
    )) {
      .f <- .nlmixr(
        .a[[1]],
        .a[[2]],
        est = "saem",
        control = saemControl(
          nBurn = 150,
          nEm = 150,
          print = 0,
          seed = 42,
          covMethod = "",
          mixProbMethod = .a[[3]],
          mixSampleMethod = .a[[4]]
        )
      )
      .cor <- .f$parFixedDf["ar1.cor", "Estimate"]
      # counting every component's rows gave about 0.45 and add.sd 0.31
      expect_gt(.cor, 0.58)
      expect_lt(.cor, 0.75)
      expect_gt(.f$parFixedDf["add.sd", "Estimate"], 0.35)
      expect_lt(.f$parFixedDf["add.sd", "Estimate"], 0.45)
    }
  })

  test_that("ar() combines with the log-likelihood residuals (+dnorm/+dt/+dcauchy) under focei", {
    skip_on_cran()

    # smaller/sparser data -- these paths just need to build and run (they
    # degenerate to the explicit log-likelihood inner model, not the norm form)
    .m <- function() {
      ini({
        tka <- log(1.2); tcl <- log(0.2); tv <- log(5)
        eta.cl ~ 0.09; add.sd <- 0.4; ar1.cor <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor)
      })
    }
    .ev <- rxode2::et(rxode2::et(amt = 100), seq(0.5, 24, by = 1))
    .sim <- rxode2::rxWithSeed(2026, rxode2::rxSolve(.m, .ev, nSub = 40, returnType = "data.frame", addDosing = TRUE))
    .idc <- if ("sim.id" %in% names(.sim)) "sim.id" else "id"
    .dat <- data.frame(
      ID = .sim[[.idc]],
      TIME = .sim$time,
      EVID = ifelse(is.na(.sim$evid), 0, .sim$evid),
      AMT = ifelse(is.na(.sim$amt), 0, .sim$amt),
      DV = ifelse(is.na(.sim$evid) | .sim$evid == 0, .sim$sim, NA)
    )
    .dat$EVID[.dat$AMT > 0] <- 1

    # +dnorm(): normal via the log-likelihood path -- must match the norm form
    .mN <- function() {
      ini({
        tka <- log(1); tcl <- log(0.3); tv <- log(7)
        eta.cl ~ 0.1; add.sd <- 0.6; ar1.cor <- 0.3
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor) + dnorm()
      })
    }
    .fN <- .nlmixr(.mN, .dat, est = "focei", control = foceiControl(print = 0))
    expect_equal(unname(.fN$parFixedDf["ar1.cor", "Estimate"]), 0.7, tolerance = 0.15)
    expect_true(is.finite(.fN$objf))

    # +dt(df) and +dcauchy(): just need to build and run (finite objf, cor
    # estimated off the boundary) -- a few outer iterations is enough
    .mT <- function() {
      ini({
        tka <- log(1); tcl <- log(0.3); tv <- log(7)
        eta.cl ~ 0.1; add.sd <- 0.6; ar1.cor <- 0.3; tdf <- fix(5)
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor) + dt(tdf)
      })
    }
    .fT <- .nlmixr(.mT, .dat, est = "focei", control = foceiControl(print = 0, maxOuterIterations = 10L))
    expect_true(is.finite(.fT$objf))
    expect_lt(unname(.fT$parFixedDf["ar1.cor", "Estimate"]), 0.95)

    .mC <- function() {
      ini({
        tka <- log(1); tcl <- log(0.3); tv <- log(7)
        eta.cl ~ 0.1; add.sd <- 0.6; ar1.cor <- 0.3
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(ar1.cor) + dcauchy()
      })
    }
    .fC <- .nlmixr(.mC, .dat, est = "focei", control = foceiControl(print = 0, maxOuterIterations = 10L))
    expect_true(is.finite(.fC$objf))
    expect_lt(unname(.fC$parFixedDf["ar1.cor", "Estimate"]), 0.95)
  })
})

nmTest({
  test_that("ar(): the eta gradient after a dose record is that of the previous observation", {
    skip_on_cran()
    .m <- function() {
      ini({
        tcl <- log(1); tv <- log(10); eta.cl ~ 0.1; add.sd <- 0.5; rho <- 0.9
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        cp <- central / v
        cp ~ add(add.sd) + ar(rho)
      })
    }
    # a dose and an evid = 2 record between observations
    .d <- data.frame(
      id = 1,
      time = c(0, 1, 4, 12, 13, 14, 16),
      evid = c(1, 0, 0, 1, 0, 2, 0),
      amt = c(100, 0, 0, 100, 0, 0, 0),
      dv = c(0, 9.6, 6.1, 0, 12.2, 0, 8.3)
    )
    .ui <- rxode2::rxode2(.m)
    .inner <- suppressMessages(.ui$foceiModel)$inner
    .solve <- function(eta) {
      rxode2::rxSolve(
        .inner,
        c("THETA[1]" = log(1), "THETA[2]" = log(10), "THETA[3]" = 0.5, "THETA[4]" = 0.9, "ETA[1]" = eta),
        .d,
        returnType = "data.frame",
        addDosing = TRUE,
        atol = 1e-12,
        rtol = 1e-12
      )
    }
    .h <- 1e-4
    .s <- .solve(0)
    .o <- .s$evid == 0
    expect_equal(
      .s$rx__sens_rx_pred__BY_ETA_1___[.o],
      ((.solve(.h)$rx_pred_ - .solve(-.h)$rx_pred_) / (2 * .h))[.o],
      tolerance = 1e-6
    )
  })
})

.arTwoModel <- function(cpErr = "cp ~ add(add.sd) + ar(rho)", effErr = "eff ~ add(eff.sd) + ar(rho2)") {
  eval(parse(
    text = paste0(
      "function() {\n ini({ tcl <- 0; tv <- log(10); eta.cl ~ 0.1; add.sd <- 0.5; rho <- 0.8\n",
      " eff.sd <- 0.7; rho2 <- 0.3 })\n model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n",
      " d/dt(central) <- -cl / v * central\n cp <- central / v\n eff <- 2 * cp\n ",
      cpErr,
      "\n ",
      effErr,
      "\n })\n}"
    )
  ))
}

# two doses, an evid = 2 record and the other endpoint between the observations of an endpoint
.arTwoData <- function() {
  .tm <- c(1, 2, 3.5, 5, 8, 12)
  do.call(
    rbind,
    lapply(1:3, function(i) {
      .d <- rbind(
        data.frame(ID = i, TIME = c(0, 4.2), EVID = 1, AMT = 100, CMT = "central", DV = NA),
        data.frame(ID = i, TIME = 6.3, EVID = 2, AMT = 0, CMT = "central", DV = NA),
        data.frame(ID = i, TIME = .tm + i / 100, EVID = 0, AMT = 0, CMT = "cp", DV = 9 + 1.2 * sin(i + .tm)),
        data.frame(ID = i, TIME = .tm + 0.5, EVID = 0, AMT = 0, CMT = "eff", DV = 18 + 1.1 * cos(i + .tm))
      )
      .d[order(.d$TIME), ]
    })
  )
}

# the AR(1) log-likelihood of one subject written out per endpoint
.arTwoLlik <- function(d, lcl, v, sd, rho) {
  .cp <- vapply(
    d$TIME,
    function(t) {
      .td <- d$TIME[d$EVID == 1 & d$TIME < t]
      sum(100 / v * exp(-exp(lcl) / v * (t - .td)))
    },
    0
  )
  sum(vapply(
    1:2,
    function(e) {
      .w <- which(d$EVID == 0 & d$CMT == c("cp", "eff")[e])
      .r <- d$DV[.w] - e * .cp[.w]
      .phi <- c(0, rho[e]^diff(d$TIME[.w]))
      sum(dnorm(.r, .phi * c(0, head(.r, -1)), sd[e] * sqrt(1 - .phi^2), log = TRUE))
    },
    0
  ))
}

nmTest({
  test_that("ar() with two endpoints: agq and nlm give the likelihood written out", {
    skip_on_cran()
    skip_if_not(.nlmixr2estRxode2HasArEndpoints())
    .d <- .arTwoData()
    .marg <- sum(vapply(
      split(.d, .d$ID),
      function(s) {
        .g <- function(e) .arTwoLlik(s, e, 10, c(0.5, 0.7), c(0.8, 0.3)) + dnorm(e, 0, sqrt(0.1), log = TRUE)
        .o <- optimize(.g, c(-3, 3), maximum = TRUE, tol = 1e-10)
        .int <- integrate(
          function(x) vapply(x, function(e) exp(.g(e) - .o$objective), 0),
          .o$maximum - 2,
          .o$maximum + 2,
          rel.tol = 1e-12
        )
        .o$objective + log(.int$value)
      },
      0
    ))
    .rx <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
    .f <- .nlmixr(
      .arTwoModel(),
      .d,
      "agq",
      agqControl(print = 0L, covMethod = "", maxOuterIterations = 0L, nAGQ = 9, rxControl = .rx, calcTables = FALSE)
    )
    expect_equal(as.numeric(logLik(.f)), .marg, tolerance = 1e-6)
    .g <- rxode2::model(rxode2::rxode2(.arTwoModel()), cl <- exp(tcl))
    .f <- .nlmixr(.g, .d, "nlm", nlmControl(print = 0L, covMethod = "", calcTables = FALSE, rxControl = .rx))
    .p <- .f$theta
    .hand <- sum(vapply(
      split(.d, .d$ID),
      .arTwoLlik,
      0,
      lcl = .p[["tcl"]],
      v = exp(.p[["tv"]]),
      sd = .p[c("add.sd", "eff.sd")],
      rho = .p[c("rho", "rho2")]
    ))
    expect_equal(as.numeric(logLik(.f)), .hand, tolerance = 1e-6)
  })

  test_that("ar() with two or transformed endpoints: the eta gradient equals differences", {
    skip_on_cran()
    skip_if_not(.nlmixr2estRxode2HasArEndpoints())
    .d <- .arTwoData()
    .d <- .d[.d$ID == 1, ]
    for (.m in list(.arTwoModel(), .arTwoModel("cp ~ lnorm(add.sd) + ar(rho)", "eff ~ lnorm(eff.sd) + ar(rho2)"))) {
      .inner <- suppressMessages(rxode2::rxode2(.m)$foceiModel)$inner
      .solve <- function(eta) {
        rxode2::rxSolve(
          .inner,
          c(
            "THETA[1]" = 0,
            "THETA[2]" = log(10),
            "THETA[3]" = 0.5,
            "THETA[4]" = 0.8,
            "THETA[5]" = 0.7,
            "THETA[6]" = 0.3,
            "ETA[1]" = eta
          ),
          .d,
          returnType = "data.frame",
          addDosing = TRUE,
          atol = 1e-12,
          rtol = 1e-12
        )
      }
      .s <- .solve(0)
      .o <- .s$evid == 0
      expect_equal(
        .s$rx__sens_rx_pred__BY_ETA_1___[.o],
        ((.solve(1e-4)$rx_pred_ - .solve(-1e-4)$rx_pred_) / 2e-4)[.o],
        tolerance = 1e-6
      )
    }
  })
})

# one ar() endpoint, as linCmt() or as ODEs; WT changes at the second dose
.arOneModel <- function(err, lin, cl = "exp(tcl + eta.cl)") {
  eval(parse(
    text = paste0(
      "function() {\n ini({ tcl <- 0; tv <- log(10); eta.cl ~ 0.1; eta.f ~ 0.1; add.sd <- 0.5; rho <- 0.8 })\n",
      " model({ cl <- ",
      cl,
      "; v <- exp(tv)\n f(central) <- exp(eta.f)\n ",
      if (lin) "cp <- linCmt()" else "d/dt(central) <- -cl / v * central\n cp <- central / v",
      "\n cp ~ ",
      err,
      " + ar(rho) })\n}"
    )
  ))
}
.arOneData <- function() {
  .tm <- c(1, 2, 3.5, 5, 8, 12)
  .d <- do.call(
    rbind,
    lapply(1:3, function(i) {
      .y <- 10 * (exp(-0.1 * .tm) + (.tm > 4.2) * exp(-0.1 * (.tm - 4.2))) * exp(0.3 * sin(i + .tm))
      .r <- data.frame(
        ID = i,
        TIME = c(0, 4.2, .tm),
        EVID = c(1, 1, 0 * .tm),
        AMT = c(100, 100, 0 * .tm),
        DV = c(NA, NA, .y)
      )
      .r[order(.r$TIME), ]
    })
  )
  .d$CMT <- "central"
  .d$WT <- ifelse(.d$TIME < 4, 60, 95)
  .d
}
.arOneFit <- function(model, est) {
  .ctl <- if (est == "laplace") laplaceControl else foceiControl
  .nlmixr(
    model,
    .arOneData(),
    est,
    .ctl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      epsilon = 1e-10,
      rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11, cores = 1L)
    )
  )
}

nmTest({
  test_that("laplace with a transformed ar() endpoint ends at the mode of the likelihood written out", {
    skip_on_cran()
    .f <- .arOneFit(.arOneModel("lnorm(add.sd)", FALSE), "laplace")
    .mode <- vapply(
      split(.arOneData(), .arOneData()$ID),
      function(d) {
        .o <- d$EVID == 0
        .t <- d$TIME[.o]
        .phi <- c(0, 0.8^diff(.t))
        .ll <- function(e) {
          .k <- exp(e[1]) / 10
          .cp <- 10 * exp(e[2]) * (exp(-.k * .t) + (.t > 4.2) * exp(-.k * (.t - 4.2)))
          .r <- log(d$DV[.o]) - log(.cp)
          sum(dnorm(.r, .phi * c(0, head(.r, -1)), 0.5 * sqrt(1 - .phi^2), log = TRUE)) - sum(e^2) / 0.2
        }
        optim(c(0, 0), .ll, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14))$par
      },
      numeric(2)
    )
    expect_equal(unname(t(as.matrix(.f$eta[, -1]))), unname(.mode), tolerance = 1e-4)
  })

  test_that("ar() on a linCmt() prediction with etas on f() and a changing parameter equals the ODE model", {
    skip_on_cran()
    .tv <- "exp(tcl + eta.cl + 0.75 * log(WT / 70))"
    for (.x in list(
      c("lnorm(add.sd)", "exp(tcl + eta.cl)"),
      c("add(add.sd) + boxCox(0.5)", "exp(tcl + eta.cl)"),
      c("add(add.sd)", .tv)
    )) {
      for (.est in c("focei", "laplace")) {
        .l <- .arOneFit(.arOneModel(.x[1], TRUE, .x[2]), .est)
        .o <- .arOneFit(.arOneModel(.x[1], FALSE, .x[2]), .est)
        expect_equal(.l$objf, .o$objf, tolerance = 1e-6, info = paste(.x[1], .est))
        expect_equal(as.matrix(.l$eta[, -1]), as.matrix(.o$eta[, -1]), tolerance = 1e-4, info = paste(.x[1], .est))
      }
    }
  })
})
