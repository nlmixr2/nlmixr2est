nmTest({
  # The exact outer Hessian of the full Laplacian objective from one seeded sweep of the contracted model
  # (options(nlmixr2est.outerHessianSweep = TRUE) on an ll() / est = "laplace" fit).  Reference: Richardson central
  # differences of the fit's exact gradient with the modes re-converged at every point (independent of the sweep).
  # Every test asserts that the sweep ran (fit$env$nLapInfoSweep) and fails when the route is disabled: without it
  # control$hessian() refuses an ll() fit.
  .lapSweepProbe <- function(
    mod,
    dat,
    opt = list(nlmixr2est.outerHessianSweep = TRUE),
    adj = FALSE,
    tol = 1e-10,
    step = 1e-3,
    ref = "gradient",
    ctl = list(),
    contrib = NULL
  ) {
    .st <- new.env()
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.st$h)) {
        .st$f <- fn(par)
        .st$h <- tryCatch(control$hessian(par), error = function(e) conditionMessage(e))
        .n <- length(par)
        if (ref == "objective") {
          # Richardson second differences of the objective (modes re-converged)
          .h2 <- function(.h0) {
            .hh <- .h0 * pmax(1, abs(par))
            .m <- matrix(0, .n, .n)
            for (.i in seq_len(.n)) {
              for (.j in .i:.n) {
                .ei <- .ej <- numeric(.n)
                .ei[.i] <- .hh[.i]
                .ej[.j] <- .hh[.j]
                .m[.i, .j] <- .m[.j, .i] <- if (.i == .j) {
                  (fn(par + .ei) - 2 * .st$f + fn(par - .ei)) / .hh[.i]^2
                } else {
                  (fn(par + .ei + .ej) - fn(par + .ei - .ej) - fn(par - .ei + .ej) + fn(par - .ei - .ej)) /
                    (4 * .hh[.i] * .hh[.j])
                }
              }
            }
            .m
          }
          .st$fd <- (4 * .h2(1e-2) - .h2(2e-2)) / 3
        } else if (ref == "gradient") {
          .g <- function(p) {
            fn(p)
            as.numeric(gr(p))
          }
          .j1 <- .j2 <- matrix(0, .n, .n)
          for (.k in seq_len(.n)) {
            .h <- step * max(1, abs(par[.k]))
            .e <- numeric(.n)
            .e[.k] <- 1
            .j1[, .k] <- (.g(par + .h * .e) - .g(par - .h * .e)) / (2 * .h)
            .j2[, .k] <- (.g(par + .h / 2 * .e) - .g(par - .h / 2 * .e)) / .h
          }
          .j <- (4 * .j2 - .j1) / 3
          .st$fd <- (.j + t(.j)) / 2
        }
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .msg <- character(0)
    if (!is.null(contrib)) {
      # a registered likelihood contributor that adds `contrib` to every subject's log-likelihood
      .Call("_nlmixr2est_registerTestContrib", PACKAGE = "nlmixr2est")
      on.exit(.Call("_nlmixr2est_removeTestContrib", PACKAGE = "nlmixr2est"), add = TRUE)
      .Call("_nlmixr2est_setTestContribAddLLf", contrib, PACKAGE = "nlmixr2est")
    }
    .args <- utils::modifyList(
      list(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        sigdig = 10,
        fast = TRUE,
        adjointGrad = adj,
        etaPolish = if (adj) "none" else "newton",
        maxInnerIterations = 1000L,
        outerOpt = .probe,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = tol, rtol = tol, atolSens = tol, rtolSens = tol)
      ),
      ctl[setdiff(names(ctl), "rxControl")]
    )
    # (whole: modifyList() would merge the two solver controls)
    if (!is.null(ctl$rxControl)) {
      .args$rxControl <- ctl$rxControl
    }
    .fit <- withr::with_options(opt, {
      withCallingHandlers(
        suppressWarnings(nlmixr2(
          mod,
          dat,
          "laplace",
          do.call(laplaceControl, .args)
        )),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    list(
      h = .st$h,
      fd = .st$fd,
      f = .st$f,
      n = .fit$env$nLapInfoSweep,
      pen = .fit$env$nLapInfoPenal,
      msg = .msg,
      why = .fit$env$declines$outerHessianSweep
    )
  }
  .skip <- function() {
    skip_if_not(withr::with_options(
      list(nlmixr2est.outerHessianSweep = TRUE),
      .foceiHessianSweep() && .foceiLapSweepOk()
    ))
  }
  .gaussOne <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .twoEndpoints <- function() {
    ini({
      tka <- 0.5
      tcl <- -2
      tv <- 2
      emax <- 2
      ec50 <- 1
      add.pk <- 1
      add.pd <- 3
      eta.ka ~ 0.1
      eta.cl ~ 0.1
      eta.v ~ 0.05
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      pca <- emax * cp / (ec50 + cp)
      ll(cp) ~ -0.5 * log(2 * pi) - log(add.pk) - 0.5 * ((DV - cp) / add.pk)^2
      ll(pca) ~ -0.5 * log(2 * pi) - log(add.pd) - 0.5 * ((DV - pca) / add.pd)^2
    })
  }
  .rel <- function(x, ref) max(abs(x - ref)) / max(abs(ref))

  test_that("Laplace sweep Hessian: additive error, mu-referenced, eta-less and residual thetas, omegas", {
    .skip()
    .on <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd)
    expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
    expect_gte(.on$n, 1L)
    # (the difference is the finite-difference reference's own error: its asymmetry is of the same size)
    expect_lt(.rel(.on$h, .on$fd), 1e-5)
    expect_equal(.on$h, t(.on$h), tolerance = 1e-12)
    # the gradient route does not matter: the adjoint gradient's fit gives the same matrix
    .adj <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd, adj = TRUE)
    expect_gte(.adj$n, 1L)
    expect_lt(.rel(.adj$h, .on$h), 1e-7)
    # without the option an ll() fit has no analytic outer Hessian (today's behaviour)
    .off <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd, opt = list(nlmixr2est.outerHessianSweep = FALSE))
    expect_true(is.character(.off$h))
    expect_null(.off$n)
  })

  test_that("Laplace sweep Hessian: every error-controlled solver is served as liblsoda is, a fixed-step solver is named", {
    .skip()
    .on <- function(...) {
      .lapSweepProbe(
        .gaussOne,
        nlmixr2data::theo_sd,
        ref = "none",
        ctl = list(
          rxControl = rxode2::rxControl(..., atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
        )
      )
    }
    .ref <- .on(method = "liblsoda")
    for (.m in c("dop853", "ros4", "lsoda", "dop853+ros4")) {
      .r <- .on(method = .m)
      expect_null(.r$why, info = .m)
      expect_gte(.r$n, 1L)
      expect_lt(.rel(.r$h, .ref$h), 1e-7)
    }
    # hmin is an initial step of dop54, a floor of liblsoda
    expect_lt(.rel(.on(method = "dop54", hmin = 0.05)$h, .ref$h), 1e-7)
    .rk <- .on(method = "rk4")
    expect_match(.rk$why, "'rk4' solver is not covered", fixed = TRUE)
    expect_true(is.character(.rk$h))
  })

  test_that("Laplace sweep Hessian: its solve is the FOCEI sweep's and sigma, whose tangents it does not carry", {
    .skip()
    .setup <- .foceiHessianSweepSetup
    .hs <- .fst <- NULL
    .keep <- TRUE
    local_mocked_bindings(
      .foceiHessianSweepSetup = function(am) {
        .hs <<- .setup(am)
        .fst <<- rxode2::rxModelVars(am$augMod)$state
        .hs[c(names(.hs) != "hsBlk" | .keep)]
      }
    )
    .on <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd, ref = "none")
    expect_gte(.on$n, 1L)
    # directions: two etas, tka and the residual sd (no state has a tangent along that).  One block of the base states
    # per direction and sigma's, and only the model states (the first two) have copies
    .blk <- matrix(.hs$hsBlk, ncol = .hs$hsNz, byrow = TRUE)
    expect_equal(nrow(.blk), 5L)
    expect_true(all(.blk[5, 1:2] > 0L) && all(.blk[, -(1:2)] == -1L))
    expect_equal(.hs$hsCon, c(2L, 2L))
    # sigma is a state without tangents: its rate is the weighted sum of the second-order states' rates
    expect_equal(sum(startsWith(.fst, "rx_sg_")), 2L)
    expect_false(any(grepl("^rx__sens_rx_sg_", .fst)))
    # a set-up without the blocks is refused, never answered with a wrong matrix
    .keep <- FALSE
    .off <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd, ref = "none")
    expect_true(is.character(.off$h))
  })

  test_that("Laplace sweep Hessian: an estimated f(), rate() or dur() on a bolus is served exactly, with steady-state doses too", {
    .skip()
    mk <- function(dose, ini) {
      eval(parse(
        text = sprintf(
          "function() {
            ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; %s eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
            model({
              ka <- exp(tka)
              cl <- exp(tcl + eta.cl)
              v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot
              %s
              d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v
              cp ~ add(add.sd)
            })
          }",
          ini,
          dose
        )
      ))
    }
    .dat <- function(rate) {
      .d <- nlmixr2data::theo_sd
      if (!is.na(rate)) {
        .d$RATE <- ifelse(.d$EVID > 0, rate, 0)
      }
      .d
    }
    # (the Hessian solves the contracted model whose states carry the dose-modifier tangents; the tf / tr / tl row is a dose-jump term, never a zero row)
    for (.c in list(
      list("f(depot) <- 1 / (1 + exp(-tf))", "tf <- 0.5;", NA_real_, 4L, TRUE),
      list("rate(depot) <- exp(tr)", "tr <- 3;", -1, 4L, FALSE),
      list("dur(depot) <- exp(tl)", "tl <- -1;", -2, 4L, FALSE)
    )) {
      .r <- .lapSweepProbe(mk(.c[[1]], .c[[2]]), .dat(.c[[3]]), adj = TRUE)
      expect_gte(.r$n, 1L)
      expect_true(is.matrix(.r$h))
      expect_lt(.rel(.r$h, .r$fd), 1e-4)
      # f: the dose row is the largest of its kind (theo_sd, 2 etas: 44.3 of a matrix maximum of 717, row error 5e-6
      # relative to FD).  rate / dur: theo_sd's dose records (EVID 101) leave rate() and dur() inert, the objective is
      # the plain model's (227.207) and the row is exactly 0 against an FD row of 2.6e-8 (its noise): the sweep must
      # agree with FD there (row error below 1e-6 of the matrix maximum), not be large
      if (.c[[5]]) {
        expect_gt(max(abs(.r$h[.c[[4]], ])), 1)
      } else {
        expect_lt(max(abs(.r$h[.c[[4]], ] - .r$fd[.c[[4]], ])), 1e-6 * max(abs(.r$h)))
      }
    }
    # an ACTIVE modeled rate (RATE = -1) / duration (RATE = -2) on a theta: the stop time of the infusion moves with
    # the theta, so the sweep needs the theta-direction tangents of every state it reads (not only the eta ones);
    # the Hessian is served (never status -4) and its dose row agrees with finite differences of the gradient
    for (.c in list(
      list("rate(depot) <- exp(tr)", "tr <- 3;", -1),
      list("dur(depot) <- exp(tl)", "tl <- -1;", -2)
    )) {
      .d <- .dat(.c[[3]])
      .d$EVID[.d$EVID > 0] <- 1L
      .d <- .d[.d$ID %in% 1:2, ]
      # tol 1e-12, step 8e-3: the reference is a finite difference whose noise grows as 1 / step (rate(), relative to the
      # sweep matrix, which is the same at every step: 5e-8 at 8e-3, up to 3.6e-6 at 5e-4; truncation shows from 3e-2)
      .r <- .lapSweepProbe(mk(.c[[1]], .c[[2]]), .d, adj = TRUE, tol = 1e-12, step = 8e-3)
      expect_true(is.matrix(.r$h), info = .c[[1]])
      expect_gte(.r$n, 1L)
      expect_lt(.rel(.r$h, .r$fd), 1e-6)
      expect_gt(max(abs(.r$h[4L, ])), 1)
    }
    # a modifier that also reads a covariate which varies within the subject: the adjoint gradient declines it, and the
    # forward gradient has no kernel for an estimated dose modifier, so there is no matrix (never a wrong one)
    .d <- nlmixr2data::theo_md
    .d <- .d[.d$ID %in% 1:4, ]
    .d$WT <- .d$WT * (1 + 0.004 * .d$TIME)
    .r <- .lapSweepProbe(mk("f(depot) <- exp(tf) * WT / 70", "tf <- -0.2;"), .d, adj = TRUE, ref = "none")
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    # steady-state infusions of a modeled duration, and an estimated f() on a steady-state bolus
    .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID %in% 1:2, ]
    .ss <- transform(.d, EVID = ifelse(EVID > 0, 1L, 0L), SS = ifelse(EVID > 0, 1L, 0L), II = ifelse(EVID > 0, 24, 0))
    .r <- .lapSweepProbe(
      mk("dur(depot) <- exp(tl)", "tl <- -1;"),
      transform(.ss, RATE = ifelse(EVID > 0, -2, 0)),
      adj = TRUE
    )
    expect_gte(.r$n, 1L)
    expect_lt(.rel(.r$h, .r$fd), 1e-5)
    expect_gt(max(abs(.r$h[4L, ])), 1)
    .r <- .lapSweepProbe(mk("f(depot) <- exp(tf)", "tf <- 0.1;"), .ss, adj = TRUE)
    expect_gte(.r$n, 1L)
    expect_lt(.rel(.r$h, .r$fd), 1e-5)
    expect_gt(max(abs(.r$h[4L, ])), 1)
    # a theta in f() / dur() without adjointGrad: the forward gradient's model does not build, and the sweep says so
    for (.c in list(list("f(depot) <- exp(tf)", NA_real_), list("dur(depot) <- exp(tf)", -2))) {
      .r <- .lapSweepProbe(mk(.c[[1]], "tf <- 0.1;"), .dat(.c[[2]]), ref = "none")
      expect_match(.r$why, "analytic outer gradient's model did not build: .*alag/F/rate/dur", info = .c[[1]])
      expect_true(any(grepl("outer Hessian sweep: the analytic outer gradient", .r$msg)), info = .c[[1]])
    }
    # an estimated lambda or t degrees of freedom: the fit keeps no analytic kernel, and says why
    for (.err in list(c("lam <- 0.4;", "add(add.sd) + boxCox(lam)"), c("nu <- 6;", "add(add.sd) + t(nu)"))) {
      .m <- eval(parse(
        text = sprintf(
          "function() {
          ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7; %s })
          model({
            cl <- exp(tcl + eta.cl)
            v <- exp(tv + eta.v)
            d/dt(depot) <- -1.5 * depot
            d/dt(center) <- 1.5 * depot - cl / v * center
            cp <- center / v
            cp ~ %s
          })
        }",
          .err[1L],
          .err[2L]
        )
      ))
      .r <- .lapSweepProbe(.m, nlmixr2data::theo_sd, ref = "none")
      expect_match(.r$why, "estimated boxCox/yeoJohnson lambda or t degrees of freedom", info = .err[2L])
      expect_true(any(grepl("outer Hessian sweep: an estimated", .r$msg)), info = .err[2L])
    }
  })

  test_that("Laplace sweep Hessian: every dosing record, with etas and a theta in f(), alag(), rate() and dur()", {
    .skip()
    mk <- function(dose) {
      eval(parse(
        text = sprintf(
          "function() {
            ini({ tka <- 0.4; tvm <- 1.8; tv <- 3.4; tm <- -0.2; eka ~ 0.2; ev ~ 0.1; em ~ 0.05; add.sd <- 0.4 })
            model({
              ka <- exp(tka + eka)
              v <- exp(tv + ev)
              md <- exp(tm + em - 0.3 * ev)
              d/dt(depot) <- -ka * depot
              %s
              d/dt(cent) <- ka * depot - exp(tvm) * cent / v / (3.3 + cent / v)
              cp <- cent / v
              cp ~ add(add.sd)
            })
          }",
          dose
        )
      ))
    }
    # one kind of record per subject
    .rec <- function(...) {
      .x <- data.frame(..., stringsAsFactors = FALSE)
      for (.n in setdiff(c("RATE", "II", "SS"), names(.x))) {
        .x[[.n]] <- 0
      }
      .x[c("TIME", "EVID", "AMT", "RATE", "II", "SS", "CMT")]
    }
    .data <- function(recs) {
      .d <- do.call(
        rbind,
        lapply(seq_along(recs), function(.i) {
          .o <- .rec(TIME = c(0.7, 1.6, 3.1, 7.1, 11.3, 15.2, 23.4), EVID = 0, AMT = 0, CMT = "cent")
          .x <- cbind(ID = .i, rbind(recs[[.i]], .o))
          .x[order(.x$TIME, -.x$EVID), ]
        })
      )
      .d$DV <- ifelse(.d$EVID == 0, 1.5 + sin(1.7 * seq_len(nrow(.d))), 0)
      .d
    }
    # (the reference's own error: with an eta in a modifier the forward gradient differences the inner Hessian)
    .chk <- function(dose, recs, lim = 1e-5) {
      .r <- .lapSweepProbe(mk(dose), .data(recs))
      expect_true(is.matrix(.r$h), info = paste(dose, .r$why, .r$h))
      expect_gte(.r$n, 1L)
      expect_lt(.rel(.r$h, .r$fd), lim)
      # (tm, which only the modifiers read)
      expect_gt(max(abs(.r$h[4L, ])), 1)
    }
    .c <- "cent"
    .chk(
      "f(cent) <- md; alag(cent) <- 0.4 * md",
      list(
        .rec(TIME = c(0, 5.5), EVID = 1, AMT = c(100, 60), CMT = .c),
        .rec(TIME = c(0, 9), EVID = 1, AMT = c(100, 60), RATE = c(25, 30), CMT = .c),
        .rec(TIME = c(0, 6), EVID = c(1, 6), AMT = c(100, 0.5), CMT = c("depot", .c)),
        .rec(TIME = c(0, 6), EVID = c(1, 5), AMT = c(100, 40), CMT = c("depot", .c)),
        .rec(
          TIME = c(0, 1.2, 5.3, 7.4),
          EVID = c(1, 1, 2, 1),
          AMT = c(60, 100, 0, 50),
          CMT = c("depot", .c, "-cent", .c)
        )
      )
    )
    .chk(
      "f(cent) <- md; alag(cent) <- 0.4 * md",
      list(
        .rec(TIME = c(0, 9), EVID = 1, AMT = 60, II = c(12, 0), SS = c(1, 0), CMT = .c),
        .rec(TIME = c(0, 5.5), EVID = 1, AMT = 60, II = c(0, 12), SS = c(0, 2), CMT = .c),
        .rec(TIME = 0, EVID = 1, AMT = 60, RATE = 24, II = 12, SS = 1, CMT = .c)
      )
    )
    .chk(
      "rate(cent) <- 20 * md",
      list(
        .rec(TIME = c(0, 9), EVID = 1, AMT = c(100, 60), RATE = -1, CMT = .c),
        .rec(TIME = 0, EVID = 1, AMT = 60, RATE = -1, II = 12, SS = 1, CMT = .c)
      )
    )
    .chk(
      "f(cent) <- md; dur(cent) <- 3 * md",
      list(
        .rec(TIME = c(0, 9), EVID = 1, AMT = c(100, 60), RATE = -2, CMT = .c),
        .rec(TIME = 0, EVID = 1, AMT = 60, RATE = -2, II = 12, SS = 1, CMT = .c)
      )
    )
  })

  test_that("Laplace sweep Hessian: saturable elimination, count endpoint, a later bolus and an infusion", {
    .skip()
    one <- function() {
      ini({
        tka <- fix(0.45)
        tvm <- 1.6
        tkm <- fix(1.2)
        tv <- 3.45
        tb <- 0.3
        eta.vm ~ 0.2
        eta.b ~ 0.1
      })
      model({
        ka <- exp(tka)
        vm <- exp(tvm + eta.vm)
        km <- exp(tkm)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - vm * (center / v) / (km + center / v)
        cp <- center / v
        lam <- exp(tb + eta.b) * (0.5 + cp)
        ll(err) ~ DV * log(lam) - lam - lgamma(DV + 1)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .d$RATE <- 0
    .d <- do.call(
      rbind,
      lapply(split(.d, .d$ID), function(.s) {
        .a <- .s[.s$EVID != 0, ][1, ]
        .b <- .a
        .b$TIME <- 5
        .b$AMT <- .a$AMT / 2
        .c <- .a
        .c$TIME <- 9
        .c$CMT <- 2
        .c$RATE <- .a$AMT / 4
        .c$AMT <- .a$AMT / 2
        rbind(.s, .b, .c)
      })
    )
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    set.seed(5)
    .o <- .d$EVID == 0
    .d$DV[.o] <- rpois(sum(.o), 0.5 + .d$DV[.o])
    # (the objective is strongly curved at the start values: a smaller difference step)
    .on <- .lapSweepProbe(one, .d, step = 1e-4)
    expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
    expect_gte(.on$n, 1L)
    expect_lt(.rel(.on$h, .on$fd), 1e-4)
  })

  test_that("Laplace sweep Hessian: steady-state doses; the objective does not change with the sweep model", {
    .skip()
    .d <- nlmixr2data::theo_sd
    .d$EVID <- ifelse(.d$EVID != 0, 1L, 0L)
    .d$SS <- ifelse(.d$EVID != 0, 1L, 0L)
    .d$II <- ifelse(.d$EVID != 0, 24, 0)
    # the sweep model is one more model of the fit: with steady-state doses the inner solves ran under its
    # event-sensitivity shape when it was the last model loaded (a heap corruption, or another objective)
    .on <- .lapSweepProbe(.gaussOne, .d)
    .off <- .lapSweepProbe(.gaussOne, .d, opt = list(nlmixr2est.outerHessianSweep = FALSE), ref = "none")
    expect_equal(.on$f, .off$f, tolerance = 1e-10)
    expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
    expect_gte(.on$n, 1L)
    expect_lt(.rel(.on$h, .on$fd), 1e-6)
  })

  test_that("Laplace sweep Hessian: no second-order state at all, and curvature from the initial value alone", {
    .skip()
    # every second-order state is structurally zero and pruned
    one <- function() {
      ini({
        th <- 0.5
        add.sd <- 1
        eta ~ 0.1
      })
      model({
        d/dt(x) <- th + eta - 0.1 * x
        x ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d <- .d[.d$ID %in% 1:4, ]
    .d$AMT <- .d$AMT / 100
    .d$CMT <- 1
    for (.p in c(TRUE, FALSE)) {
      .on <- .lapSweepProbe(one, .d, ctl = list(sensPrune = .p))
      expect_gte(.on$n, 1L)
      expect_lt(.rel(.on$h, .on$fd), 1e-7)
    }
    # linear equations: all second derivatives are those of x(0)
    two <- function() {
      ini({
        th <- log(2)
        eta ~ 0.2
      })
      model({
        x(0) <- exp(th) + eta^4 + 0.1 * eta + eta^2
        d/dt(x) <- -x
        ll(err) ~ -DV * x
      })
    }
    .d <- expand.grid(TIME = c(0, 1), ID = 1:3)
    .d$EVID <- 0
    .d$AMT <- 0
    .d$DV <- 1
    .on <- .lapSweepProbe(two, .d)
    expect_gte(.on$n, 1L)
    expect_lt(.rel(.on$h, .on$fd), 1e-7)
  })

  test_that("Laplace sweep Hessian: a subject the objective penalizes has no part in the matrix", {
    .skip()
    # non-zero observations at a zero prediction (time 0) under a proportional error: the objective replaces the
    # subject by a constant, so the matrix is the second derivative of the objective without it
    one <- function() {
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
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .on <- .lapSweepProbe(one, nlmixr2data::theo_sd, ref = "objective")
    expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
    expect_gte(.on$n, 1L)
    expect_lt(.rel(.on$h, .on$fd), 1e-5)
  })

  test_that("Laplace sweep Hessian: penalized subjects of a poorly started two-endpoint model are named, the matrix is the rest's", {
    .skip()
    # at these start values the inner Hessian of subject 1 is not positive definite (the saturating effect is far from
    # its data): the objective takes the constant penalty for it, and the matrix is the second derivative of the
    # objective, so it is the matrix of the other subject alone.  The fit says so.  (The forward analytic gradient adds
    # the penalized subject's terms, which is why a difference of that gradient is no reference for this case.)
    .w <- nlmixr2data::warfarin
    .two <- .lapSweepProbe(.twoEndpoints, .w[.w$id %in% c(1, 4), ])
    .rest <- .lapSweepProbe(.twoEndpoints, .w[.w$id == 4, ])
    expect_gte(.two$n, 1L)
    # (main's inner search now repairs this subject's Hessian instead of failing: no subject is penalized at these
    # start values any more, and the penalized case is tested above with a zero prediction)
    skip_if(is.null(.two$pen), "the start values no longer produce a penalized subject")
    expect_identical(.two$pen, 1L)
    expect_true(any(grepl("penalizes 1 of 2 subjects", .two$msg)))
    # one constant: -2 * (-badSolveObjfAdj)
    expect_equal(.two$f - .rest$f, 200, tolerance = 1e-8)
    expect_null(.rest$pen)
    expect_true(is.matrix(.two$h) && all(is.finite(.two$h)))
    expect_lt(.rel(.two$h, .rest$fd), 1e-5)
    expect_lt(.rel(.two$h, .rest$h), 1e-10)
  })

  test_that("Laplace sweep Hessian: the same poorly started two-endpoint model with the adjoint gradient is served", {
    .skip()
    # with the sweep model in the solve pool the endpoint rows of the data must reach every model in its own numbering
    # (the sweep model counts two extra base states): otherwise the inner and second-order models of a two-endpoint
    # fit see no observation, the modes stay at zero and the sweep finds the objective's inner Hessian different
    .d <- nlmixr2data::warfarin
    .d <- .d[.d$id %in% c(1, 4), ]
    .fwd <- .lapSweepProbe(.twoEndpoints, .d)
    .adj <- .lapSweepProbe(.twoEndpoints, .d, adj = TRUE)
    expect_gte(.adj$n, 1L)
    expect_false(any(grepl("differs from the objective", .adj$msg)))
    # the same subject is penalized at every point of the adjoint gradient's differences, so they are the matrix's reference
    expect_identical(.adj$pen, .fwd$pen)
    expect_true(is.matrix(.adj$h) && all(is.finite(.adj$h)))
    expect_lt(.rel(.adj$h, .adj$fd), 1e-5)
    expect_lt(.rel(.adj$h, .fwd$h), 1e-4)
  })

  test_that("Laplace sweep Hessian: censored observations of a Gaussian endpoint (M3 and M4)", {
    .skip()
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$CENS <- as.integer(.d$EVID == 0 & .d$DV < 1.5)
    .d$DV[.d$CENS == 1L] <- 1.5
    # (M4 for the subjects with an even number, M3 for the others)
    .d$LIMIT <- ifelse(.d$CENS == 1L & as.integer(.d$ID) %% 2L == 0L, 0, NA_real_)
    # the censored density's second derivatives in (f, r) are part of the matrix; the reference is the adjoint
    # gradient (a censored ll() fit has its analytic kernel only with it), whose differences are good to 1e-6
    .on <- .lapSweepProbe(one, .d, adj = TRUE)
    expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
    expect_gte(.on$n, 1L)
    expect_lt(.rel(.on$h, .on$fd), 2e-5)
    # without the adjoint gradient the censored ll() fit has its forward analytic kernel: the sweep serves it too
    .off <- .lapSweepProbe(one, .d, ref = "none")
    expect_gte(.off$n, 1L)
    expect_true(is.matrix(.off$h) && all(is.finite(.off$h)))
    expect_lt(.rel(.off$h, .on$fd), 2e-5)
  })

  test_that("Laplace sweep Hessian: fixed etas (maxInnerIterations = 0) are declined, not answered with the profiled curvature", {
    .skip()
    # the sweep differentiates through the mode, which a fit that does not search for it does not have
    .r <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd, ref = "none", ctl = list(maxInnerIterations = 0L))
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    expect_match(.r$h, "fixed etas")
  })

  test_that("Laplace sweep Hessian: a likelihood contributor that moves the objective declines the matrix", {
    .skip()
    .r <- .lapSweepProbe(.gaussOne, nlmixr2data::theo_sd, ref = "none", contrib = 0.5)
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    expect_match(.r$h, "likelihood contributor")
  })

  test_that("Laplace sweep Hessian: an mtime() that moves with a parameter declines at set-up and says so", {
    .skip()
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tmt <- 0
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        mtime(t1) <- exp(tmt) + 1
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .r <- .lapSweepProbe(one, nlmixr2data::theo_sd, adj = TRUE, ref = "none")
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    expect_true(any(grepl("outer Hessian sweep: an mtime\\(\\) or time switch moving with a parameter", .r$msg)))
  })

  test_that("Laplace sweep Hessian: a fixed mtime() variable in the prediction", {
    .skip()
    one <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        mtime(t1) <- 5.5
        d/dt(depot) <- -1.5 * depot
        d/dt(center) <- 1.5 * depot - cl / v * center
        cp <- ifelse(t < t1, 1, 1.5) * center / v
        cp ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .on <- .lapSweepProbe(one, .d[.d$ID %in% 1:4, ], adj = TRUE)
    expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
    expect_gte(.on$n, 1L)
    expect_lt(.rel(.on$h, .on$fd), 1e-5)
  })

  test_that("Laplace sweep Hessian: a model it does not cover declines at set-up and says so", {
    .skip()
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- -2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        f(depot) <- exp(tf) + 0.001 * center
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # the second fit reads its models from the cache and says the reason as well
    for (.i in 1:2) {
      .r <- .lapSweepProbe(one, nlmixr2data::theo_sd, ref = "none")
      expect_true(is.character(.r$h))
      expect_null(.r$n)
      expect_identical(sum(grepl("outer Hessian sweep: .*; keeping", .r$msg)), 1L)
      expect_match(.r$why, "a dosing modifier that reads a state")
    }
  })

  # a lag time with an eta; `ode` and `pred` multiply the rate of elimination and the prediction
  .lagModel <- function(ode = "1", pred = "1", dose = "alag(depot) <- exp(tlag + eta.lag)") {
    eval(str2lang(sprintf(
      "function() {
        ini({
          tcl <- 1
          tv <- 3.45
          tlag <- -1
          twt <- 0.3
          eta.cl ~ 0.3
          eta.v ~ 0.1
          eta.lag ~ 0.05
          add.sd <- 0.7
        })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          cwt <- exp(twt * (WT - 70) / 70)
          %s
          d/dt(depot) <- -1.5 * depot
          d/dt(center) <- 1.5 * depot - cl / v * %s * center
          cp <- center / v * %s
          cp ~ add(add.sd)
        })
      }",
      dose,
      ode,
      pred
    )))
  }

  test_that("Laplace sweep Hessian: a lag time declines beside tad() in the prediction or a covariate in an equation", {
    .skip()
    .d <- nlmixr2data::theo_sd
    .d <- .d[.d$ID %in% 1:4, ]
    # (the matrix was wrong by 1e-3)
    .r <- .lapSweepProbe(.lagModel(pred = "cwt * (1 + 0.05 * tad0(depot))"), .d, ref = "none")
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    expect_match(.r$why, "a prediction that reads the time since a dose whose lag time moves")
    # (rxode2 wrote past its dLagJac buffer)
    .r <- .lapSweepProbe(.lagModel(ode = "cwt"), .d, ref = "none")
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    expect_match(.r$why, "an equation that reads a covariate beside a lag time")
    # (a fixed lag time as well)
    .fix <- .lagModel(ode = "cwt", dose = "alag(depot) <- 0.5; f(depot) <- exp(tlag + eta.lag)")
    .r <- .lapSweepProbe(.fix, .d, adj = TRUE, ref = "none")
    expect_true(is.character(.r$h))
    expect_null(.r$n)
    expect_match(.r$why, "an equation that reads a covariate beside a lag time")
  })

  test_that("Laplace sweep Hessian: a covariate in the prediction beside a moving lag time is served", {
    .skip()
    .d <- nlmixr2data::theo_sd
    .d <- .d[.d$ID %in% 1:4 & (.d$EVID != 0 | .d$TIME > 1.5), ]
    .r <- .lapSweepProbe(.lagModel(pred = "cwt"), .d)
    expect_true(is.matrix(.r$h) && all(is.finite(.r$h)))
    expect_gte(.r$n, 1L)
    expect_lt(.rel(.r$h, .r$fd), 1e-5)
  })

  test_that("Laplace sweep plan: a flag as dirLL (#2207's serves check) reads #2201's decline table", {
    .skip()
    ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.gaussOne))
    rxode2::rxAssignControlValue(ui, "fast", TRUE)
    # the lambda check reads dir$lamNames: with the flag passed on it stopped the fit ("$ operator is invalid")
    testthat::local_mocked_bindings(
      .foceiHessianSweepOpt = function(...) TRUE,
      .foceiOuterWantsHessian = function(...) TRUE,
      .package = "nlmixr2est"
    )
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      expect_identical(
        .foceiHessianSweepPlan(ui, "focei", TRUE),
        .foceiHessianSweepPlan(ui, "focei", .foceiOuterDirsLL(ui))
      )
    })
  })
})
