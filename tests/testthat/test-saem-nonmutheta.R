test_that("saemControl(nonMuTheta='regress') recovers no-eta thetas and engages the mechanism", {
  skip_on_cran()

  # 1-cmt oral with a non-mu structural theta (v carries a Hill-like power with
  # no eta -> SAEM phi0 fixed effect).  tka, tv, pow all have no random effect.
  .mod <- function() {
    ini({
      tka <- log(1.2)
      tcl <- log(0.25)
      tv  <- log(5)
      pow <- 0.75
      eta.cl ~ 0.09
      prop.sd <- 0.15
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv) * (1 + pow)
      d/dt(depot)   <- -ka * depot
      d/dt(central) <-  ka * depot - cl / v * central
      cp <- central / v
      cp ~ prop(prop.sd)
    })
  }

  # simulate from truth
  .truth <- c(tka = log(1.2), tcl = log(0.25), tv = log(5), pow = 0.75)
  .times <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 24)
  .nsub <- 40
  rxode2::rxSetSeed(1042)
  .testSeed(1042)
  .et <- rxode2::et(amt = 100, time = 0, cmt = "depot")
  .et <- rxode2::et(.et, .times)
  .et <- rxode2::et(.et, id = seq_len(.nsub))
  .s <- as.data.frame(rxode2::rxSolve(.mod, .et, addDosing = FALSE))
  .obs <- data.frame(ID = .s$id, TIME = .s$time, DV = .s$sim, AMT = 0, EVID = 0)
  .dose <- data.frame(ID = seq_len(.nsub), TIME = 0, DV = NA_real_, AMT = 100, EVID = 1)
  .dat <- rbind(.dose, .obs)
  .dat <- .dat[order(.dat$ID, .dat$TIME, -.dat$EVID), ]

  .ctl <- function(mode) {
    saemControl(nBurn = 200, nEm = 150, print = 0, calcTables = FALSE, nonMuTheta = mode)
  }
  .fitEta <- suppressWarnings(nlmixr2(.mod, .dat, est = "saem", control = .ctl("eta")))
  .fitReg <- suppressWarnings(nlmixr2(.mod, .dat, est = "saem", control = .ctl("regress")))

  .eEta <- fixef(.fitEta)
  .eReg <- fixef(.fitReg)

  # both converge to finite estimates
  expect_true(all(is.finite(.eReg)))
  expect_true(all(is.finite(.eEta)))

  # mechanism engaged, not a silent fallback: the regress path must produce a
  # different objective than the classic phi0 path.
  expect_true(abs(as.numeric(.fitReg$objf) - as.numeric(.fitEta$objf)) > 1e-3)

  # the no-eta thetas are recovered well under regress (the target of the option)
  expect_lt(abs(.eReg[["tka"]] - .truth[["tka"]]), 0.15)
  # v = exp(tv) * (1 + pow) identifies only tv + log(1 + pow), not each alone
  .logV <- function(e) e[["tv"]] + log(1 + e[["pow"]])
  expect_lt(abs(.logV(.eReg) - .logV(.truth)), 0.10)

  # and regress recovers the absorption theta at least as well as the phi0 path
  expect_lte(abs(.eReg[["tka"]] - .truth[["tka"]]), abs(.eEta[["tka"]] - .truth[["tka"]]) + 0.05)
})

test_that("the non-mu theta refinement back-solve is per phi0 column (no singular solve)", {
  skip_on_cran()

  # Two thetas with no eta (tka, tv) make nphi0 = 2.  With no phi0 covariate
  # every column of COV0 is the same intercept column, so a back-solve against
  # all of COV0 at once is exactly rank deficient and armadillo printed
  # "solve(): system is singular" on every iteration from niter_phi0 on.
  .mod <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv  <- log(31.5)
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv)
      d/dt(depot)  <- -ka * depot
      d/dt(center) <-  ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  # niter_phi0 is half of nBurn+nEm, so this runs 10 refined iterations.
  .msg <- capture.output(
    .fit <- suppressWarnings(
      nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        est = "saem",
        control = saemControl(nBurn = 10, nEm = 10, print = 0, calcTables = FALSE, covMethod = "")
      )
    ),
    type = "message"
  )

  expect_false(any(grepl("singular", .msg, fixed = TRUE)))
  expect_true(all(is.finite(fixef(.fit))))
})

test_that("the multivariate nonMuThetaOpt= optimizers refine the non-mu thetas", {
  skip_on_cran()

  .mod <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv  <- log(31.5)
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv)
      d/dt(depot)  <- -ka * depot
      d/dt(center) <-  ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .ctl <- function(...) {
    saemControl(nBurn = 100, nEm = 100, print = 0, calcTables = FALSE, covMethod = "", seed = 1042, ...)
  }
  .fitNm <- suppressWarnings(nlmixr2(
    .mod,
    nlmixr2data::theo_sd,
    est = "saem",
    control = .ctl(nonMuThetaOpt = "nelderMead")
  ))
  .fitNu <- suppressWarnings(nlmixr2(
    .mod,
    nlmixr2data::theo_sd,
    est = "saem",
    control = .ctl(nonMuThetaOpt = "newuoa")
  ))
  .fitOpt <- suppressWarnings(nlmixr2(
    .mod,
    nlmixr2data::theo_sd,
    est = "saem",
    control = .ctl(nonMuThetaOpt = "optimize")
  ))
  .fitEta <- suppressWarnings(nlmixr2(.mod, nlmixr2data::theo_sd, est = "saem", control = .ctl(nonMuTheta = "eta")))

  for (.f in list(.fitNm, .fitNu)) {
    expect_true(all(is.finite(fixef(.f))))
    # each is a different optimizer, so it must not reproduce the unrefined phi0
    # path bit-for-bit -- that would mean the refinement never ran
    expect_false(isTRUE(all.equal(fixef(.f), fixef(.fitEta), tolerance = 1e-8)))
    # but it refines to the same place as the coordinate-descent default
    expect_equal(fixef(.f)[["tka"]], fixef(.fitOpt)[["tka"]], tolerance = 0.1)
    expect_equal(fixef(.f)[["tv"]], fixef(.fitOpt)[["tv"]], tolerance = 0.1)
  }
  # nelder-mead and newuoa are distinct optimizers under the same budget
  expect_false(isTRUE(all.equal(fixef(.fitNm), fixef(.fitNu), tolerance = 1e-8)))
})

test_that("saemControl() defaults the non-mu theta regression to newton", {
  .c <- saemControl()
  expect_identical(.c$nonMuThetaOpt, "newton")
  expect_identical(.c$nonMuThetaMaxEval, 20L)
  expect_equal(.c$nonMuThetaTol, 1e-4)
  expect_identical(.c$nonMuThetaStart, "all")
  expect_identical(saemControl(nonMuThetaStart = "half")$nonMuThetaStart, "half")
  expect_error(saemControl(nonMuThetaStart = "em"))
  .e <- rxode2::rxUiDeparse(saemControl(nonMuThetaStart = "half"), "ctl")
  expect_identical(eval(.e[[3]])$nonMuThetaStart, "half")
})

test_that("nelder-mead's absolute tolerance is absolute where the relative one is not", {
  # the objective sits at 1000, so a relative 1e-3 accepts a simplex spread near 1
  .rel <- saemNelderTest(1e-3, FALSE)
  .abs <- saemNelderTest(1e-3, TRUE)
  expect_gt(.rel[["f"]] - 1000, 0.1)
  expect_lt(.abs[["f"]] - 1000, 1e-2)
  expect_gt(.rel[["f"]] - 1000, .abs[["f"]] - 1000)
  expect_gt(.abs[["nfcall"]], .rel[["nfcall"]])
})

test_that("nonMuThetaStart: 'all' refines phi0 from the first iteration, 'half' only from niter/2", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  .tka <- function(start) {
    .f <- suppressWarnings(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(
        nBurn = 20,
        nEm = 20,
        print = 0,
        calcTables = FALSE,
        covMethod = "",
        seed = 1042,
        nonMuThetaStart = start
      )
    ))
    .f$parHistData$tka
  }
  .all <- .tka("all")
  .half <- .tka("half")
  # both start from the same stochastic burn-in draws; only "all" regresses in the
  # first half, so the trajectories part from the first iteration
  expect_false(isTRUE(all.equal(.all[1:5], .half[1:5])))
  expect_length(.all, 40L)
})

test_that("saemControl() accepts nonMuThetaOpt='newton'", {
  expect_identical(saemControl(nonMuThetaOpt = "newton")$nonMuThetaOpt, "newton")
  expect_error(saemControl(nonMuThetaOpt = "newtonRaphson"))
})

test_that("the newton saem model outputs exact d(rx_pred_)/d(phi0) for ODE and linCmt()", {
  skip_on_cran()
  .lin <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  .ode <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .ev <- rxode2::et(amt = 320)
  .ev <- rxode2::et(.ev, c(0.5, 1, 2, 4, 8, 12, 24))
  .p <- c(tka = 0.45, tcl = 1, tv = 3.45)
  for (.m in list(.lin, .ode)) {
    .ui <- rxode2::rxode2(.m)
    .txt <- suppressMessages(.saemModelText(list(.ui), sensPars = c("tka", "tv")))
    expect_true(grepl("rx_dpred_1_", .txt, fixed = TRUE))
    expect_true(grepl("rx_dpred_2_", .txt, fixed = TRUE))
    .mod <- suppressMessages(rxode2::rxode2(.txt))
    expect_identical(rxode2::rxParam(.mod)[1:3], c("tka", "tcl", "tv"))
    .s <- rxode2::rxSolve(.mod, .p, .ev, rtol = 1e-12, atol = 1e-12)
    for (.k in 1:2) {
      .nm <- c("tka", "tv")[.k]
      .h <- 1e-5
      .pu <- .p
      .pu[.nm] <- .pu[.nm] + .h
      .pd <- .p
      .pd[.nm] <- .pd[.nm] - .h
      .up <- rxode2::rxSolve(.mod, .pu, .ev, rtol = 1e-12, atol = 1e-12)$rx_pred_
      .dn <- rxode2::rxSolve(.mod, .pd, .ev, rtol = 1e-12, atol = 1e-12)$rx_pred_
      .fd <- (.up - .dn) / (2 * .h)
      expect_equal(.s[[paste0("rx_dpred_", .k, "_")]], .fd, tolerance = 1e-5)
    }
  }
})

test_that("nonMuThetaOpt='newton' refines the non-mu thetas like nelder-mead", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv <- log(31.5)
      eta.cl ~ 0.3
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  .fit <- function(opt) {
    nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(
        nBurn = 100,
        nEm = 100,
        print = 0,
        calcTables = FALSE,
        covMethod = "",
        seed = 1042,
        nonMuThetaOpt = opt
      )
    )
  }
  .fitNm <- suppressWarnings(.fit("nelderMead"))
  .n0 <- saemPhi0NewtonN_()
  .fitNt <- suppressWarnings(.fit("newton"))
  .n <- saemPhi0NewtonN_() - .n0
  # the newton step ran (and was accepted) on most of the 200 iterations
  expect_gt(.n[["step"]], 100)
  expect_true(any(grepl("numerical (newton): tka, tv", .fitNt$runInfo, fixed = TRUE)))
  expect_true(all(is.finite(fixef(.fitNt))))
  expect_false(isTRUE(all.equal(fixef(.fitNt), fixef(.fitNm), tolerance = 1e-8)))
  expect_equal(fixef(.fitNt)[["tka"]], fixef(.fitNm)[["tka"]], tolerance = 0.05)
  expect_equal(fixef(.fitNt)[["tv"]], fixef(.fitNm)[["tv"]], tolerance = 0.05)
})

test_that("nonMuThetaOpt='newton' uses the fallback refinement when the fit has no exact step", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  # the pooled general-likelihood phi1 step gives the likelihood theta a
  # temporary eta, so there is no phi0 to differentiate
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd) + dnorm()
    })
  }
  .fit <- function(opt) {
    nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(
        nBurn = 20,
        nEm = 20,
        print = 0,
        calcTables = FALSE,
        covMethod = "",
        seed = 1042,
        nonMuThetaOpt = opt
      )
    )
  }
  .fitNm <- suppressWarnings(.fit("nelderMead"))
  .fitNt <- suppressWarnings(.fit("newton"))
  expect_false(any(grepl("(newton)", .fitNt$runInfo, fixed = TRUE)))
  expect_equal(fixef(.fitNt), fixef(.fitNm))
})

# Arm the score check, run a short newton fit, return list(fit, grad, fd)
.newtonScoreCheck <- function(mod, data, nBurn = 2, ...) {
  saemPhi0NewtonCheck_(TRUE)
  on.exit(saemPhi0NewtonCheck_(FALSE))
  .fit <- suppressWarnings(nlmixr2(
    mod,
    data,
    est = "saem",
    control = saemControl(
      nBurn = nBurn,
      nEm = 2,
      print = 0,
      calcTables = FALSE,
      covMethod = "",
      seed = 1042,
      nonMuThetaOpt = "newton",
      rxControl = rxode2::rxControl(rtol = 1e-10, atol = 1e-10),
      ...
    )
  ))
  c(list(fit = .fit), saemPhi0NewtonCheck_(FALSE))
}

test_that("the newton score of dose-event thetas (alag, F) matches finite differences", {
  skip_on_cran()
  # these sensitivities come from rxode2's event jumps, installed for the fit
  .mod <- function() {
    ini({
      tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5); tlag <- log(0.2); tf <- 0
      eta.cl ~ 0.3
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      alag(depot) <- exp(tlag)
      f(depot) <- exp(tf)
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  .r <- .newtonScoreCheck(.mod, nlmixr2data::theo_sd)
  expect_true(any(grepl("numerical (newton): tka, tv, tlag, tf", .r$fit$runInfo, fixed = TRUE)))
  expect_length(.r$grad, 4L)
  expect_true(all(abs(.r$grad) > 1))
  expect_equal(.r$grad, .r$fd, tolerance = 1e-2)
})

test_that("the newton score of a multi-endpoint lnorm model matches finite differences", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- log(1); tcl <- log(0.13); tv <- log(8); te0 <- log(100); tec50 <- log(1.5)
      eta.cl ~ 0.1; eta.v ~ 0.1; eta.e0 ~ 0.05
      lsd <- 0.2; pca.sd <- 3
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      e0 <- exp(te0 + eta.e0); ec50 <- exp(tec50)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      pca <- e0 * (1 - cp / (ec50 + cp))
      cp ~ lnorm(lsd)
      pca ~ add(pca.sd)
    })
  }
  .w <- nlmixr2data::warfarin
  .w <- .w[.w$id %in% unique(.w$id)[1:12], ]
  .r <- .newtonScoreCheck(.mod, .w)
  expect_true(any(grepl("numerical (newton): tka, tec50", .r$fit$runInfo, fixed = TRUE)))
  expect_length(.r$grad, 2L)
  expect_equal(.r$grad, .r$fd, tolerance = 1e-3)
})

test_that("the newton step keeps a matExp() model on the matrix exponential", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      matExp()
      k_depot_central <- exp(tka)
      k_central_output <- exp(tcl + eta.cl) / exp(tv)
      cp <- central / exp(tv)
      cp ~ add(add.sd)
    })
  }
  .txt <- suppressMessages(.saemModelText(list(rxode2::rxode2(.mod)), sensPars = c("tka", "tv")))
  expect_true(grepl("matExp()", .txt, fixed = TRUE))
  expect_false(grepl("d/dt(", .txt, fixed = TRUE))
  .rx <- suppressMessages(rxode2::rxode2(.txt))
  expect_identical(rxode2::rxParam(.rx), c("tka", "tcl", "tv"))
  .ui <- rxode2::rxode2(.mod)
  .base <- suppressMessages(rxode2::rxode2(.saemModelText(list(.ui))))
  .st <- rxode2::rxModelVars(.base)$state
  # sensitivity states may precede the observation-only cp/output states, never a dosable one
  expect_true(.saemNewtonStatesMatch(.ui, .st, rxode2::rxModelVars(.rx)$state))
  expect_false(.saemNewtonStatesMatch(.ui, .st, rev(rxode2::rxModelVars(.rx)$state)))
  .ev <- rxode2::et(amt = 320, cmt = "depot")
  .ev <- rxode2::et(.ev, c(0.5, 1, 2, 4, 8, 12, 24))
  .p0 <- c(tka = 0.45, tcl = 1, tv = 3.45)
  .s <- rxode2::rxSolve(.rx, .p0, .ev, method = "indLin")
  expect_equal(.s$rx_pred_, rxode2::rxSolve(.base, .p0, .ev, method = "indLin")$rx_pred_, tolerance = 1e-8)
  for (.k in 1:2) {
    .nm <- c("tka", "tv")[.k]
    .pu <- .p0
    .pd <- .p0
    .pu[.nm] <- .pu[.nm] + 1e-5
    .pd[.nm] <- .pd[.nm] - 1e-5
    .fd <- (rxode2::rxSolve(.rx, .pu, .ev, method = "indLin")$rx_pred_ -
      rxode2::rxSolve(.rx, .pd, .ev, method = "indLin")$rx_pred_) /
      2e-5
    expect_equal(.s[[paste0("rx_dpred_", .k, "_")]], .fd, tolerance = 1e-6)
  }
  .r <- .newtonScoreCheck(.mod, nlmixr2data::theo_sd)
  expect_true(any(grepl("numerical (newton): tka, tv", .r$fit$runInfo, fixed = TRUE)))
  expect_equal(.r$grad, .r$fd, tolerance = 1e-4)
})

.matExpMtimeMod <- function(swTime) {
  .f <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45; tsw <- log(4)
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      matExp()
      mtime(t1) <- SWTIME
      k_depot_central <- exp(tka)
      k_central_output <- exp(tcl + eta.cl) / exp(tv)
      cp <- central / exp(tv)
      if (t >= t1) cp <- exp(tsw - 2) * central / exp(tv)
      cp ~ add(add.sd)
    })
  }
  body(.f) <- do.call(substitute, list(body(.f), list(SWTIME = swTime)))
  .f
}

test_that("the newton step of a matExp() model with mtime() matches finite differences", {
  skip_on_cran()
  # rxSensMatExp() copies mtime() into the matExp() block; a second
  # declaration made the newton model fail to load
  .r <- .newtonScoreCheck(.matExpMtimeMod(4), nlmixr2data::theo_sd)
  expect_true(any(grepl("numerical (newton): tka, tv, tsw", .r$fit$runInfo, fixed = TRUE)))
  expect_length(.r$grad, 3L)
  expect_equal(.r$grad, .r$fd, tolerance = 1e-3)
})

test_that("a matExp() mtime() moving with a newton theta falls back to nelder-mead", {
  skip_on_cran()
  # rxode2 has no moving-mtime() event sensitivity for matExp(); the fit must
  # fall back instead of erroring
  .fit <- suppressWarnings(nlmixr2(
    .matExpMtimeMod(quote(exp(tsw))),
    nlmixr2data::theo_sd,
    est = "saem",
    control = saemControl(nBurn = 2, nEm = 2, print = 0, calcTables = FALSE, covMethod = "", seed = 1042)
  ))
  expect_true(any(grepl("numerical (nelderMead): tka, tv, tsw", .fit$runInfo, fixed = TRUE)))
})

test_that("the newton score of a matExp() Michaelis-Menten model matches finite differences", {
  skip_on_cran()
  # an indLin() forcing term flattens to d/dt(), so its sensitivities are ODEs
  .mod <- function() {
    ini({
      tka <- 0.45; tvmax <- log(60); tkm <- log(40); tv <- 3.45
      eta.v ~ 0.09
      add.sd <- 0.7
    })
    model({
      matExp()
      k_depot_central <- exp(tka)
      indLin(central) <- -exp(tvmax) * central / (exp(tkm) + central)
      cp <- central / exp(tv + eta.v)
      cp ~ add(add.sd)
    })
  }
  .r <- .newtonScoreCheck(.mod, nlmixr2data::theo_sd)
  expect_true(any(grepl("numerical (newton): tka, tvmax, tkm", .r$fit$runInfo, fixed = TRUE)))
  expect_equal(.r$grad, .r$fd, tolerance = 1e-3)
})

# theo_sd censored below 2 (M3), optionally with a LIMIT of 0 (M4)
.newtonCensData <- function(limit = FALSE) {
  .d <- nlmixr2data::theo_sd
  .obs <- .d$EVID == 0
  .d$CENS <- 0
  .d$CENS[.obs & .d$DV < 2] <- 1
  .d$DV[.d$CENS == 1] <- 2
  if (limit) {
    .d$LIMIT <- ifelse(.d$CENS == 1, 0, NA_real_)
  }
  .d
}

.newtonCensMod <- function(err, extraIni = "") {
  eval(parse(
    text = sprintf(
      "function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; %s
        eta.cl ~ 0.3 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        cp <- linCmt(); %s })
    }",
      extraIni,
      err
    )
  ))
}

test_that("the newton score of a censored general likelihood matches finite differences", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  for (.lim in c(FALSE, TRUE)) {
    .r <- .newtonScoreCheck(.newtonCensMod("cp ~ add(add.sd) + dnorm()"), .newtonCensData(.lim))
    .info <- paste("LIMIT:", .lim)
    expect_true(any(grepl("numerical (newton): tka, tv", .r$fit$runInfo, fixed = TRUE)), info = .info)
    expect_length(.r$grad, 2L)
    expect_equal(.r$grad, .r$fd, tolerance = 1e-4, info = .info)
  }
  .r <- .newtonScoreCheck(.newtonCensMod("cp ~ add(add.sd) + dt(nu)", "nu <- fix(5)"), .newtonCensData())
  expect_true(any(grepl("numerical (newton): tka, tv", .r$fit$runInfo, fixed = TRUE)))
  expect_equal(.r$grad, .r$fd, tolerance = 1e-4)
  # an estimated nu is updated stochastically, so tka and tv keep an exact step
  .r <- .newtonScoreCheck(.newtonCensMod("cp ~ add(add.sd) + dt(nu)", "nu <- 5"), .newtonCensData())
  expect_true(any(grepl("numerical (newton): tka, tv", .r$fit$runInfo, fixed = TRUE)))
  expect_equal(.r$grad, .r$fd, tolerance = 1e-4)
})

test_that("the newton score of a censored normal endpoint matches finite differences (#2385)", {
  skip_on_cran()
  for (.lim in c(FALSE, TRUE)) {
    for (.err in c("cp ~ add(add.sd)", "cp ~ prop(add.sd)", "cp ~ lnorm(add.sd)")) {
      .r <- .newtonScoreCheck(.newtonCensMod(.err), .newtonCensData(.lim))
      .info <- paste(.err, "LIMIT:", .lim)
      expect_true(any(grepl("numerical (newton): tka, tv", .r$fit$runInfo, fixed = TRUE)), info = .info)
      expect_length(.r$grad, 2L)
      expect_equal(.r$grad, .r$fd, tolerance = 1e-4, info = .info)
    }
  }
})

test_that("the newton score of M2 rows matches finite differences (#2406)", {
  skip_on_cran()
  .theo <- nlmixr2data::theo_sd
  .obs <- .theo$EVID == 0
  .m2 <- function(keep, limit) {
    .d <- .theo[!.obs | keep(.theo$DV), ]
    .d$CENS <- 0
    .d$LIMIT <- ifelse(.d$EVID == 0, limit, NA_real_)
    .d
  }
  .low <- .m2(function(dv) dv > 2, 2)
  .up <- .m2(function(dv) dv > 0 & dv < 8, 8)
  # a limit on the transform's bound does not truncate
  .bound <- .m2(function(dv) dv > 0 & .theo$TIME > 0, 0)
  .cases <- list(
    list("cp ~ add(add.sd)", .low),
    list("cp ~ prop(add.sd)", .low),
    list("cp ~ lnorm(add.sd)", .low),
    list("cp ~ add(add.sd)", .up),
    list("cp ~ logitNorm(add.sd, 0, 100)", .bound)
  )
  for (.c in .cases) {
    .info <- paste(.c[[1]], "LIMIT:", max(.c[[2]]$LIMIT, na.rm = TRUE))
    # the limit counts from the end of the burn-in: no burn-in, no wait
    .r <- .newtonScoreCheck(.newtonCensMod(.c[[1]]), .c[[2]], nBurn = 0)
    expect_length(.r$grad, 2L)
    expect_true(all(.r$grad != 0), info = .info)
    expect_equal(.r$grad, .r$fd, tolerance = 1e-4, info = .info)
  }
  # the limit changes the score, so the check above saw it
  .d <- .low
  .d$LIMIT <- NULL
  .r <- .newtonScoreCheck(.newtonCensMod("cp ~ add(add.sd)"), .low, nBurn = 0)
  .r0 <- .newtonScoreCheck(.newtonCensMod("cp ~ add(add.sd)"), .d, nBurn = 0)
  expect_gt(max(abs(.r$grad - .r0$grad)), 0.01)
})

test_that("the newton score follows the endpoint's own residual SD (#2406)", {
  skip_on_cran()
  for (.err in c(
    "cp ~ add(add.sd) + prop(b)",
    "cp ~ add(add.sd) + prop(b) + combined1()",
    "cp ~ add(add.sd) + pow(b, pw)",
    "cp ~ add(add.sd) + propF(b, cp) + boxCox(lam)",
    "cp ~ add(add.sd) + propT(b) + boxCox(lam)"
  )) {
    .ini <- "b <- 0.2;"
    if (grepl("pw", .err)) {
      .ini <- "b <- 0.2; pw <- 0.7;"
    } else if (grepl("lam", .err)) {
      .ini <- "b <- 0.2; lam <- fix(0.5);"
    }
    .r <- .newtonScoreCheck(.newtonCensMod(.err, .ini), nlmixr2data::theo_sd)
    expect_true(any(grepl("numerical (newton): tka, tv", .r$fit$runInfo, fixed = TRUE)), info = .err)
    expect_length(.r$grad, 2L)
    expect_equal(.r$grad, .r$fd, tolerance = 1e-4, info = .err)
  }
})

test_that("saem scores censored rows when it refines thetas without an eta (#2385)", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(3)
      tv <- log(24)
      eta.cl ~ 0.1
      add.sd <- 0.3
    })
    model({
      ka <- exp(tka)
      k <- exp(tcl + eta.cl - tv)
      cp <- 100 * ka / (exp(tv) * (ka - k)) * (exp(-k * t) - exp(-ka * t))
      cp ~ add(add.sd)
    })
  }
  .d <- rxode2::rxWithSeed(42, {
    .tt <- c(0.5, 1, 4, 12, 24)
    .k <- rep(3 * exp(rxode2::rxnorm(0, 0.2, 40)) / 24, each = 5)
    data.frame(
      ID = rep(1:40, each = 5),
      TIME = .tt,
      AMT = 0,
      EVID = 0,
      DV = 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * .tt) - exp(-1.5 * .tt)) + rxode2::rxnorm(0, 0.3, 200)
    )
  })
  .d$CENS <- as.integer(.d$DV < 1.5)
  .d$DV <- pmax(.d$DV, 1.5)
  .saem <- suppressMessages(suppressWarnings(nlmixr2(
    .mod,
    .d,
    "saem",
    saemControl(print = 0, seed = 1, calcTables = FALSE, covMethod = "")
  )))
  # the exact marginal optimum (quadrature); with the censored rows read as
  # observations tka and tcl ended 0.27 and 0.2 away
  .exact <- c(tka = 0.438, tcl = 1.061, tv = 3.180)
  expect_lt(max(abs(fixef(.saem)[names(.exact)] - .exact)), 0.08)
})

test_that("the censored newton model declines a phi0 that moves the t() degrees of freedom", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  # dCensT1() has no nu derivative, so there is no exact score
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.newtonCensMod("cp ~ add(add.sd) + dt(nu)", "nu <- 5")))
  assign(".saemCensOut", 1L, envir = .ui)
  .txt <- function(p) suppressMessages(.saemModelText(list(.ui), sensPars = p))
  expect_null(.txt(c("tka", "tv", "nu")))
  .t <- .txt(c("tka", "tv"))
  expect_true(grepl("rx_dcmu_2_=", .t, fixed = TRUE))
  expect_true(grepl("rx_dcsd_2_=0", .t, fixed = TRUE))
})

# two-component clearance mixture scored by a t() general likelihood
.newtonMixMod <- function() {
  ini({
    tka <- log(1.57); tcl1 <- log(2); tcl2 <- log(4); tv <- log(31.5)
    p1 <- 0.5
    eta.cl ~ 0.1
    add.sd <- 0.7
    nu <- fix(5)
  })
  model({
    ka <- exp(tka)
    cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd) + dt(nu)
  })
}

test_that("the newton score of a general-likelihood mixture matches finite differences", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  # fixed membership ("regress") and responsibility-weighted soft EM; theo_sd
  # leaves a component empty, so "regress" falls back to soft EM here
  # MSAEM keeps its trajectory in phiM rather than the per-component chains
  for (.m in c("regress", "regularized", "msaem")) {
    .ctl <- if (.m == "msaem") list(mixSampleMethod = .m) else list(mixProbMethod = .m)
    .r <- do.call(.newtonScoreCheck, c(list(.newtonMixMod, nlmixr2data::theo_sd), .ctl))
    expect_true(any(grepl("numerical (newton): tka", .r$fit$runInfo, fixed = TRUE)), info = .m)
    expect_equal(.r$grad, .r$fd, tolerance = 1e-4, info = .m)
  }
})

test_that("a normal-model mixture keeps its stochastic non-mu theta update", {
  skip_on_cran()
  .mod <- .newtonMixMod |> model(cp ~ add(add.sd))
  .f <- suppressWarnings(nlmixr2(
    .mod,
    nlmixr2data::theo_sd,
    est = "saem",
    control = saemControl(nBurn = 2, nEm = 2, print = 0, calcTables = FALSE, covMethod = "", seed = 1042)
  ))
  expect_true(any(grepl("stochastic: tka, tv", .f$runInfo, fixed = TRUE)))
})

test_that("nonMuThetaOpt='newton' is skipped when there is no non-mu theta to step", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- fix(3.45)
      eta.ka ~ 0.3; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- function(...) {
    suppressWarnings(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(
        nBurn = 5,
        nEm = 5,
        print = 0,
        calcTables = FALSE,
        covMethod = "",
        seed = 1042,
        nonMuThetaOpt = "newton",
        ...
      )
    ))
  }
  expect_false(any(grepl("(newton)", .fit()$runInfo, fixed = TRUE)))
  .mod2 <- .mod |> ini(tv = unfix(3.45))
  .fitEta <- suppressWarnings(nlmixr2(
    .mod2,
    nlmixr2data::theo_sd,
    est = "saem",
    control = saemControl(
      nBurn = 5,
      nEm = 5,
      print = 0,
      calcTables = FALSE,
      covMethod = "",
      seed = 1042,
      nonMuThetaOpt = "newton",
      nonMuTheta = "eta"
    )
  ))
  expect_false(any(grepl("(newton)", .fitEta$runInfo, fixed = TRUE)))
})

test_that("the nelder-mead non-mu theta budget is per free non-mu theta", {
  skip_on_cran()
  expect_error(saemControl(nonMuThetaMaxEval = 0))
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  suppressWarnings(nlmixr2(
    .mod,
    nlmixr2data::theo_sd,
    est = "saem",
    control = saemControl(
      nBurn = 3,
      nEm = 3,
      print = 0,
      calcTables = FALSE,
      covMethod = "",
      seed = 1042,
      nonMuThetaOpt = "nelderMead",
      nonMuThetaMaxEval = 7L
    )
  ))
  .b <- saemPhi0RefBudget_()
  expect_identical(.b[["max"]], 14)
  expect_lte(.b[["n"]], 14)
})

test_that("newuoa gets at least 20 evaluations per free non-mu theta", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  suppressWarnings(nlmixr2(
    .mod,
    nlmixr2data::theo_sd,
    est = "saem",
    control = saemControl(
      nBurn = 3,
      nEm = 3,
      print = 0,
      calcTables = FALSE,
      covMethod = "",
      seed = 1042,
      nonMuThetaOpt = "newuoa",
      nonMuThetaMaxEval = 7L
    )
  ))
  expect_identical(saemPhi0RefBudget_()[["max"]], 40)
})

test_that("a covariate on a theta without an eta stays in the model under nonMuTheta='regress'", {
  # refinePhi0Lik gives every subject one value per phi0 column, so a
  # covariate absorbed into that column's design is back-solved to 0.
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      v.wt <- 0.5
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + v.wt * LWT)
      linCmt() ~ add(add.sd)
    })
  }
  .cov <- function(control) {
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod))
    assign("control", control, envir = .ui)
    .ui$saemMuRefCovariateDataFrame
  }
  expect_equal(nrow(.cov(saemControl(nonMuTheta = "regress"))), 0L)
  expect_equal(.cov(saemControl(nonMuTheta = "eta"))$covariateParameter, "v.wt")
  # nlme reads the same table and has no phi0 refinement
  expect_equal(.cov(nlmeControl())$covariateParameter, "v.wt")
})

test_that("nonMuTheta='regress' estimates a covariate on a theta without an eta", {
  skip_on_cran()
  # v.wt on tv (no eta) and the same model with the covariate term on its own
  # line must be one and the same fit, with v.wt estimated rather than held
  # at 0 by the refinement's one-value-per-column phi0.
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      v.wt <- 0.5
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + v.wt * LWT)
      linCmt() ~ add(add.sd)
    })
  }
  .split <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      v.wt <- 0.5
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      vcov <- v.wt * LWT
      v <- exp(tv + vcov)
      linCmt() ~ add(add.sd)
    })
  }
  .dat <- nlmixr2data::theo_sd
  .dat$LWT <- log(.dat$WT / 70)
  .fit <- suppressWarnings(nlmixr2(
    .mod,
    .dat,
    est = "saem",
    control = saemControl(nBurn = 20, nEm = 20, print = 0, seed = 1042)
  ))
  .ref <- suppressWarnings(nlmixr2(
    .split,
    .dat,
    est = "saem",
    control = saemControl(nBurn = 20, nEm = 20, print = 0, calcTables = FALSE, covMethod = "", seed = 1042)
  ))
  expect_gt(abs(fixef(.fit)[["v.wt"]]), 1e-3)
  expect_equal(fixef(.fit), fixef(.ref))
  # the covariance step and the tables see v.wt as a phi0 of its own
  expect_true(is.finite(.fit$parFixedDf["v.wt", "SE"]))
  expect_true(all(is.finite(.fit$IPRED)))
})

test_that("a non-mu covariate effect in f(depot) converges near the truth (#1229, #1688)", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .d$COV <- .d$ID %% 2
  .obs <- .d$EVID == 0 & .d$COV == 1
  .d$DV[.obs] <- .d$DV[.obs] * 1.5
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45; e_cov_f <- 0.1
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      f(depot) <- exp(e_cov_f * COV)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .f <- suppressWarnings(nlmixr2(
    .mod,
    .d,
    est = "saem",
    control = saemControl(print = 0, calcTables = FALSE, covMethod = "", seed = 99)
  ))
  # truth log(1.5), FOCEi 0.406; seeds give 0.34-0.39 where nonMuThetaStart =
  # "half" ends near 0.03 (0.025 at the burn-in's iteration 150)
  expect_gt(fixef(.f)[["e_cov_f"]], 0.3)
  expect_gt(.f$parHistData$e_cov_f[150], 0.1)
})
