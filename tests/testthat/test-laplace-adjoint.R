nmTest({
  # foceiControl(adjointGrad = TRUE) on an exact-Laplace fit (est = "laplace", an ll() endpoint): the gradient of
  # the Laplace objective from rxode2's discrete adjoint.  The log-density is the model output; the adjoint model
  # is the FOCEI one plus one contracted second-order state per state (x, dx/deta, sigma = sum W d2x/deta2, the
  # weights W from the inner Hessian the objective evaluation computed); one solve and one backward sweep give
  # the log-determinant derivative and the gradient of the structural parameters that have no random effect.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }

  .gaussMod <- function() {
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
  # a count endpoint written as an explicit log-density; ts has no random effect
  .poisMod <- function() {
    ini({
      tka <- 0.3
      tcl <- 1.2
      tv <- 3
      tb <- 0.2
      ts <- 0.3
      eta.cl ~ 0.2
      eta.b ~ 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      lam <- exp(tb + eta.b - ts * cp)
      ll(err) ~ DV * log(lam) - lam - lgamma(DV + 1)
    })
  }
  .poisData <- function() {
    .n <- 8L
    .t <- c(0.5, 1, 2, 4, 8, 12, 24)
    .d <- rbind(
      data.frame(ID = rep(seq_len(.n), each = 1L), TIME = 0, DV = 0, AMT = 320, EVID = 1L, CMT = 1L),
      data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), DV = 0, AMT = 0, EVID = 0L, CMT = 2L)
    )
    .d$DV[.d$EVID == 0L] <- rxode2::rxWithSeed(1, rxode2::rxpois(2, n = sum(.d$EVID == 0L)))
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .ctl <- function(adj, iter = 0L, cores = 1L, ...) {
    laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = "none",
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores),
      ...
    )
  }
  .fit <- function(mod, dat, adj, ...) suppressMessages(suppressWarnings(nlmixr2(mod, dat, "laplace", .ctl(adj, ...))))
  # the messages of a fit
  .fitMsg <- function(mod, dat, ctl) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "laplace", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  .grads <- function(mod, dat, ...) {
    .f0 <- .fit(mod, dat, FALSE, ...)
    .f1 <- .fit(mod, dat, TRUE, ...)
    .th <- .f0$theta * 1.02
    .om <- .f0$omega * 1.1
    list(
      fwd = nlmixr2ObjGrad(.f0, theta = .th, omega = .om),
      adj = nlmixr2ObjGrad(.f1, theta = .th, omega = .om),
      f1 = .f1
    )
  }
  # the adjoint route served the one gradient and the forward analytic route the other (neither fell back), and
  # they agree
  .expectAdjIsFwd <- function(g, tolerance = 1e-6) {
    expect_gt(attr(g$adj, "nAdjSeeded"), 0L)
    expect_equal(attr(g$fwd, "nAdjSeeded"), 0L)
    expect_gt(attr(g$fwd, "nAnalyticGradDirect"), 0L)
    expect_true(all(is.finite(g$adj$gradient)))
    expect_equal(g$adj$gradient, g$fwd$gradient[names(g$adj$gradient)], tolerance = tolerance)
    expect_equal(g$adj$objective, g$fwd$objective, tolerance = 1e-6)
  }

  test_that("the Laplace adjoint gradient is the forward Laplace gradient (Gaussian endpoint)", {
    .skipAdj()
    .g <- .grads(.gaussMod, nlmixr2data::theo_sd)
    .expectAdjIsFwd(.g)
  })

  # nonlinear elimination and a prediction reading two states, both with tangents: the W-contraction's state-Hessian
  # (Q) terms, off-diagonal included
  test_that("the Laplace adjoint gradient is the forward one with nonlinear elimination and a two-state prediction", {
    .skipAdj()
    .mmMod <- function() {
      ini({
        tka <- 0.45
        tvm <- 2.3
        tkm <- 1.5
        tv <- 3.45
        eta.ka ~ 0.2
        eta.vm ~ 0.2
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        vm <- exp(tvm + eta.vm)
        km <- exp(tkm)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - vm * center / (km * v + center)
        cp <- center / (v + 0.05 * depot)
        cp ~ add(add.sd)
      })
    }
    .th <- nlmixr2data::theo_sd
    .th <- .th[.th$ID <= 6, ]
    .g <- .grads(.mmMod, .th)
    .expectAdjIsFwd(.g)
  })

  # rxode2's sensitivity fingerprint (rx__sensEvFp__) belongs to the first-order layout: the augmented model must not
  # carry it, or rxode2 refuses the adjoint states and the fit silently falls back to the forward route
  test_that("the Laplace adjoint model is served (nAdjSeeded > 0), not refused by the sensitivity fingerprint", {
    .skipAdj()
    .th <- nlmixr2data::theo_sd
    .th <- .th[.th$ID <= 4, ]
    .g <- .grads(.gaussMod, .th)
    .expectAdjIsFwd(.g)
    .m <- .fitMsg(.gaussMod, .th, .ctl(TRUE, iter = 1L))
    expect_gt(.m$fit$env$nAdjSeeded, 0L)
    expect_false(any(grepl("other .*d/dt|pruned sensitivities", .m$msg)))
  })

  # a covariate coefficient on a mu-referenced parameter (its entry is the covariate times the eta's score) and one
  # structural parameter without a random effect (a swept quadrature)
  test_that("the Laplace adjoint gradient is the forward Laplace gradient (covariate coefficient)", {
    .skipAdj()
    .covMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wtcl <- 0.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .g <- .grads(.covMod, nlmixr2data::theo_sd)
    .expectAdjIsFwd(.g)
    expect_gt(abs(.g$adj$gradient[["wtcl"]]), 1e-3)
  })

  # a t endpoint: the closed-form density reads `pi`; the inner model and the second-order inner model are of one
  # family in an adjoint fit (the objective used to change with the flag: 181.77 -> -419.97)
  test_that("the Laplace adjoint gradient is the forward Laplace gradient (t endpoint), same objective", {
    .skipAdj()
    .tMod <- function() {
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
        cp ~ add(add.sd) + dt(5)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .g <- .grads(.tMod, .d)
    .expectAdjIsFwd(.g)
    expect_equal(.g$f1$objf, .fit(.tMod, .d, FALSE)$objf, tolerance = 1e-8)
  })

  # a t endpoint: the closed-form density reads `pi`; the inner model and the second-order inner model are of one
  # family in an adjoint fit (the objective used to change with the flag: 181.77 -> -419.97)
  test_that("the Laplace adjoint gradient is the forward Laplace gradient (t endpoint), same objective", {
    .skipAdj()
    .tMod <- function() {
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
        cp ~ add(add.sd) + dt(5)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .g <- .grads(.tMod, .d)
    .expectAdjIsFwd(.g)
    expect_equal(.g$f1$objf, .fit(.tMod, .d, FALSE)$objf, tolerance = 1e-8)
  })

  test_that("the Laplace adjoint gradient is the forward Laplace gradient (ll() count endpoint)", {
    .skipAdj()
    .g <- .grads(.poisMod, .poisData())
    .expectAdjIsFwd(.g)
  })

  test_that("the adjoint model carries one contracted second-order state per state", {
    .skipAdj()
    .f <- .fit(.gaussMod, nlmixr2data::theo_sd, TRUE, iter = 1L)
    expect_gt(.f$env$nAdjSeeded, 0L)
    .s <- .f$env$.foceiGradPooledSetup
    # 2 states, 2 etas, structurally zero sensitivities pruned: x (2), dx/deta (center, 2 etas: 2), sigma (2) = 6 and the
    # outputs L, a_1, a_2, kappa
    expect_equal(.s$adjNbase, 6L)
    expect_equal(.s$adjNout, 4L)
    # the weights W_kl (k <= l), the model's last parameters
    expect_identical(.foceiLapWNames(2L), c("rx_lw_1_1_", "rx_lw_1_2_", "rx_lw_2_2_"))
  })

  test_that("the gradient reads the objective's inner Hessian; without one it computes it first, counted", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .f1 <- .fit(.gaussMod, .d, TRUE, iter = 5L)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(as.integer(.f1$env$nLapHRecalc), 0L)
    # the test hook: never the stored Hessian
    Sys.setenv(NLMIXR2EST_LAP_H_RECALC = "1")
    on.exit(Sys.unsetenv("NLMIXR2EST_LAP_H_RECALC"), add = TRUE)
    .f2 <- .fit(.gaussMod, .d, TRUE, iter = 5L)
    expect_gt(.f2$env$nLapHRecalc, 0L)
    expect_equal(.f2$objf, .f1$objf, tolerance = 1e-8)
    expect_equal(.f2$theta, .f1$theta, tolerance = 1e-8)
  })

  test_that("two endpoints (Gaussian and count) and a covariate coefficient", {
    .skipAdj()
    .two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wtcl <- 0.1
        tb <- 1.5
        ts <- 0.1
        eta.cl ~ 0.3
        eta.v ~ 0.1
        eta.b ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wtcl * log(wt / 70))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        lam <- exp(tb + eta.b - ts * cp)
        cp ~ add(add.sd)
        cnt ~ dpois(lam) | cnt
      })
    }
    .d <- nlmixr2data::theo_sd
    names(.d) <- tolower(names(.d))
    .d$cmt <- NULL
    .d$dvid <- "cp"
    .o <- .d[.d$evid == 0 & .d$time > 0, ]
    .o$dvid <- "cnt"
    .o$dv <- stats::qpois(rxode2::rxWithSeed(3, rxode2::rxunif(n = nrow(.o))), exp(1.5 - 0.1 * .o$dv))
    .d <- rbind(.d, .o)
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    .g <- .grads(.two, .d)
    .expectAdjIsFwd(.g)
    # the same endpoints chosen by the CMT column (cp: 3, cnt: 4, after the two compartments)
    .d$cmt <- ifelse(.d$evid != 0, 1L, ifelse(.d$dvid == "cnt", 4L, 3L))
    .d$dvid <- NULL
    .gc <- .grads(.two, .d)
    .expectAdjIsFwd(.gc)
    expect_equal(.gc$adj$gradient, .g$adj$gradient, tolerance = 1e-8)
  })

  test_that("a lag time without a random effect is covered", {
    .skipAdj()
    .lagMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .g <- .grads(.lagMod, nlmixr2data::theo_sd)
    .expectAdjIsFwd(.g)
  })

  # Censored observations of a Gaussian endpoint (M3: CENS = 1, DV = the limit): the censored normal density of
  # (f, r) is seeded with its partials up to the third order.  The objective of such a fit takes a finite-difference
  # inner Hessian with the flag on and off (same objective); without the flag there is no analytic gradient, so the
  # reference is a finite difference of the objective
  # the fit's own gradient at the start against a Richardson difference of its objective, the route ran, and the
  # objective with the flag off
  .censFdCheck <- function(mod, dat, tolerance = 1e-5) {
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$f <- fn(par)
      .st$g <- as.numeric(gr(par))
      .st$fd <- vapply(
        seq_along(par),
        function(.i) {
          .D <- vapply(
            c(2e-3, 1e-3),
            function(.h) {
              .e <- numeric(length(par))
              .e[.i] <- .h * max(abs(par[.i]), 0.1)
              (fn(par + .e) - fn(par - .e)) / (2 * .e[.i])
            },
            numeric(1)
          )
          (4 * .D[2] - .D[1]) / 3
        },
        numeric(1)
      )
      list(x = par, convergence = 0L, message = "probe")
    }
    # (one outer iteration: with none the optimizer is not called; innerOpt = "trust": the forward fit differences its
    # inner Hessian, and the step it picks turns n1qn1's 3e-9 stopping distance from the mode into 3e-6 of the objective)
    .r <- .fitMsg(mod, dat, .ctl(TRUE, iter = 1L, outerOpt = .hook, innerOpt = "trust"))
    expect_length(grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE), 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_true(length(.st$g) > 0L && all(is.finite(.st$g)))
    expect_equal(.st$g, .st$fd, tolerance = tolerance)
    expect_equal(.st$f, .fit(mod, dat, FALSE, innerOpt = "trust")$objf, tolerance = 1e-6)
  }
  # theophylline with the observations below 1.5 censored (M3: CENS = 1, DV = the limit)
  .censData <- function(limit = NULL) {
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .lo <- .d$EVID == 0 & .d$DV < 1.5
    .d$CENS <- 0L
    .d$CENS[.lo] <- 1L
    .d$DV[.lo] <- 1.5
    if (!is.null(limit)) {
      .d$LIMIT <- NA_real_
      .d$LIMIT[.lo] <- limit
    }
    .d
  }
  .errMod <- function(err, par = "") {
    .src <- c(
      sprintf("ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 %s })", par),
      "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      "  d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v",
      sprintf("  cp ~ %s })", err)
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }

  # Censored observations of a Gaussian endpoint: the censored normal density of (f, r) is seeded with its partials
  # up to the third order.  The objective of such a fit takes a finite-difference inner Hessian with the flag on and
  # off (same objective); without the flag there is no analytic gradient, so the reference is a finite difference of
  # the objective
  test_that("censored observations of a Gaussian endpoint: same objective, gradient equal to finite differences", {
    .skipAdj()
    .censFdCheck(.gaussMod, .censData())
  })

  # a transformed endpoint: the censored density of the transformed prediction, DV and LIMIT (#1875)
  test_that("censored observations of a transformed endpoint (M3, M4): gradient equal to finite differences", {
    .skipAdj()
    .censFdCheck(.errMod("lnorm(add.sd)"), .censData())
    .censFdCheck(.errMod("add(add.sd) + boxCox(lam)", "; lam <- fix(0.5)"), .censData(limit = 0.01))
  })

  # a t or cauchy endpoint with a constant nu: the censored t density (doCensT1) to the third order (#1875).  The
  # objective's inner Hessian of such data is a finite difference whose error, for heavy tails, moves its slope by
  # about 1e-4 (central against forward differences), hence the reference's tolerance
  test_that("censored observations of a t or cauchy endpoint (M2, M3, M4): gradient equal to finite differences", {
    .skipAdj()
    .tol <- 1e-3
    .tMod <- .errMod("add(add.sd) + dt(nu)", "; nu <- fix(5)")
    .censFdCheck(.tMod, .censData(), tolerance = .tol)
    .censFdCheck(.errMod("add(add.sd) + dcauchy()"), .censData(), tolerance = .tol)
    .censFdCheck(.errMod("lnorm(add.sd) + dt(nu)", "; nu <- fix(5)"), .censData(limit = 0.01), tolerance = .tol)
    # M2: the observations above 1.5, LIMIT = 1.5
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & (.d$TIME == 0 | .d$DV < 1.5)), ]
    .d$LIMIT <- ifelse(.d$EVID == 0, 1.5, NA_real_)
    .censFdCheck(.tMod, .d, tolerance = .tol)
  })

  # two endpoints: the transform and nu switch with the row's endpoint; upper (CENS = -1) and lower limits
  test_that("censored rows of a t endpoint next to a count endpoint (CENS = 1 and -1): gradient equal to finite differences", {
    .skipAdj()
    .two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tb <- 1.5
        ts <- 0.1
        eta.cl ~ 0.3
        eta.v ~ 0.1
        eta.b ~ 0.1
        add.sd <- 0.7
        nu <- fix(5)
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        lam <- exp(tb + eta.b - ts * cp)
        cp ~ add(add.sd) + dt(nu)
        cnt ~ dpois(lam) | cnt
      })
    }
    .d <- nlmixr2data::theo_sd
    names(.d) <- tolower(names(.d))
    .d <- .d[!(.d$evid == 0 & .d$time == 0), ]
    .d$cmt <- NULL
    .d$dvid <- "cp"
    .d$cens <- 0L
    .lo <- .d$evid == 0 & .d$dv < 1.5
    .hi <- .d$evid == 0 & .d$dv > 9
    .d$cens[.lo] <- 1L
    .d$dv[.lo] <- 1.5
    .d$cens[.hi] <- -1L
    .d$dv[.hi] <- 9
    .o <- .d[.d$evid == 0, ]
    .o$dvid <- "cnt"
    .o$cens <- 0L
    .o$dv <- qpois(0.3 + 0.04 * ((seq_len(nrow(.o)) * 7) %% 10), exp(1.5 - 0.1 * .o$dv))
    .d <- rbind(.d, .o)
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    .censFdCheck(.two, .d, tolerance = 1e-3)
  })

  test_that("censored observations of a t endpoint with an estimated nu keep the forward gradient, said once", {
    .skipAdj()
    .r <- .fitMsg(.errMod("add(add.sd) + dt(nu)", "; nu <- 5"), .censData(), .ctl(TRUE))
    expect_length(grep("estimated nu are not covered", .r$msg, value = TRUE, fixed = TRUE), 1L)
  })

  # censored rows of an ll() endpoint are scored by its own density, as the objective scores them
  test_that("censored rows of an ll() endpoint keep their density: gradient equal to finite differences", {
    .skipAdj()
    .d <- .poisData()
    .d$CENS <- 0L
    .d$CENS[.d$EVID == 0 & .d$DV == 0] <- 1L
    .censFdCheck(.poisMod, .d)
  })

  # Steady-state doses: the second-order states start each subject at the steady state the dose implies, which
  # reads the etas.  SS = 2 is an SS = 2 dose added on top of an SS = 1 one.
  .ivMod <- function() {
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
      d/dt(center) <- -cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .ssData <- function(infusion, ss2) {
    .d <- nlmixr2data::theo_sd
    .o <- .d[.d$EVID == 0 & .d$TIME > 0, c("ID", "TIME", "DV")]
    .a <- .d$AMT[.d$EVID != 0]
    .ds <- data.frame(ID = unique(.o$ID), TIME = 0, DV = 0, AMT = .a, EVID = 1L, CMT = 1L, SS = 1L, II = 24)
    if (ss2) {
      .ds <- rbind(.ds, transform(.ds, TIME = 6, AMT = AMT / 2, SS = 2L))
    }
    .ds$RATE <- if (infusion) .ds$AMT / 2 else 0
    .o <- data.frame(.o, AMT = 0, EVID = 0L, CMT = if (infusion) 1L else 2L, SS = 0L, II = 0, RATE = 0)
    .r <- rbind(.ds, .o)
    .r[order(.r$ID, .r$TIME, -.r$EVID), ]
  }
  # the objective and gradient the outer optimizer is handed at the start, and the Richardson extrapolation of
  # central differences of the objective there
  .probe <- function(mod, dat, adj, cores = 1L) {
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$f <- fn(par)
      .st$g <- as.numeric(gr(par))
      .st$fd <- vapply(
        seq_along(par),
        function(.i) {
          .D <- vapply(
            c(2e-3, 1e-3),
            function(.h) {
              .e <- numeric(length(par))
              .e[.i] <- .h * max(abs(par[.i]), 0.1)
              (fn(par + .e) - fn(par - .e)) / (2 * .e[.i])
            },
            numeric(1)
          )
          (4 * .D[2] - .D[1]) / 3
        },
        numeric(1)
      )
      list(x = par, convergence = 0L, message = "probe")
    }
    # the optimizer runs only with at least one outer iteration
    .r <- .fitMsg(mod, dat, .ctl(adj, iter = 1L, cores = cores, outerOpt = .hook))
    expect_gt(length(.st$g), 0L)
    expect_length(.st$fd, length(.st$g))
    expect_true(is.finite(.st$f))
    expect_true(all(is.finite(c(.st$g, .st$fd))))
    c(.r, list(f = .st$f, g = .st$g, fd = .st$fd))
  }
  .expectSs <- function(mod, dat, ss2) {
    .p1 <- .probe(mod, dat, TRUE)
    .p0 <- .probe(mod, dat, FALSE)
    .m <- grep("adjointGrad:", .p1$msg, value = TRUE, fixed = TRUE)
    .why <- if (!.foceiHessianSweepEvents()) {
      "steady-state doses are not covered"
    } else if (ss2 && !.foceiAdjointDoseCaps()[["ss2"]]) {
      "steady-state doses with SS = 2 are not covered"
    }
    if (!is.null(.why)) {
      # an rxode2 whose sweep is wrong here: the route declines
      expect_length(.m, 1L)
      expect_match(.m, .why, fixed = TRUE)
      expect_equal(as.integer(.p1$fit$env$nAdjSeeded), 0L)
      return(invisible(.p1))
    }
    expect_length(.m, 0L)
    expect_gt(.p1$fit$env$nAdjSeeded, 0L)
    expect_equal(as.integer(.p1$fit$env$nAdjCheck[["failed"]]), 0L)
    # every subject took the adjoint, none its per-subject finite difference
    expect_equal(as.integer(.p1$fit$env$nOuterFdInd), 0L)
    expect_equal(as.integer(.p0$fit$env$nAdjSeeded), 0L)
    expect_gt(.p0$fit$env$nAnalyticGradDirect, 0L)
    expect_equal(.p1$g, .p0$g, tolerance = 1e-6)
    expect_equal(.p1$g, .p1$fd, tolerance = 1e-4)
    expect_equal(.p1$f, .p0$f, tolerance = 1e-8)
    invisible(.p1)
  }

  test_that("steady-state bolus doses (SS = 1): the adjoint gradient is the forward one and finite differences", {
    .skipAdj()
    .expectSs(.gaussMod, .ssData(FALSE, FALSE), FALSE)
  })

  test_that("steady-state bolus doses (SS = 2): the adjoint gradient is the forward one and finite differences", {
    .skipAdj()
    .expectSs(.gaussMod, .ssData(FALSE, TRUE), TRUE)
  })

  test_that("steady-state infusions (SS = 1): the adjoint gradient is the forward one and finite differences", {
    .skipAdj()
    .expectSs(.ivMod, .ssData(TRUE, FALSE), FALSE)
  })

  test_that("steady-state infusions (SS = 2): the adjoint gradient is the forward one, also on four threads", {
    .skipAdj()
    .d <- .ssData(TRUE, TRUE)
    .p1 <- .expectSs(.ivMod, .d, TRUE)
    if (as.integer(.p1$fit$env$nAdjSeeded) > 0L) {
      .p4 <- .probe(.ivMod, .d, TRUE, cores = 4L)
      expect_gt(.p4$fit$env$nAdjSeeded, 0L)
      expect_equal(.p4$g, .p1$g, tolerance = 1e-10)
    }
  })

  test_that("a fit that does not set the option keeps the forward route", {
    .skipAdj()
    .f <- .fit(.gaussMod, nlmixr2data::theo_sd, FALSE)
    expect_equal(as.integer(.f$env$nAdjSeeded), 0L)
    expect_gt(.f$env$nAnalyticGradDirect, 0L)
  })

  test_that("the whole fit gives the forward fit's objective, one and four threads alike", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .f0 <- .fit(.gaussMod, .d, FALSE, iter = 100L)
    .f1 <- .fit(.gaussMod, .d, TRUE, iter = 100L)
    .f4 <- .fit(.gaussMod, .d, TRUE, iter = 100L, cores = 4L)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-3)
    expect_identical(.f4$objf, .f1$objf)
    expect_identical(.f4$theta, .f1$theta)
  })

  test_that("what the route does not cover keeps the forward gradient and says why once", {
    .skipAdj()
    .lag <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag + eta.cl)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .r <- .fitMsg(.lag, nlmixr2data::theo_sd, .ctl(TRUE))
    .m <- grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE)
    expect_length(.m, 1L)
    expect_match(.m, "an eta in a bioavailability, lag, rate or duration is not covered", fixed = TRUE)
    expect_match(.m, "fitting as with adjointGrad = FALSE", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
    # adaptive quadrature
    .r <- .fitMsg(.gaussMod, nlmixr2data::theo_sd, .ctl(TRUE, nAGQ = 3L))
    .m <- grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE)
    expect_length(.m, 1L)
    expect_match(.m, "AGQ", fixed = TRUE)
    # another solver
    .r <- .fitMsg(
      .gaussMod,
      nlmixr2data::theo_sd,
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        adjointGrad = TRUE,
        rxControl = rxode2::rxControl(method = "lsoda")
      )
    )
    .m <- grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE)
    expect_length(.m, 1L)
    expect_match(.m, "the 'lsoda' solver is not covered", fixed = TRUE)
  })

  # An observation at a zero prediction under a proportional error (a pre-dose sample): the objective scores it
  # with rxode2's protected arithmetic, a value that does not move with the parameters, so it is a constant of
  # the objective and the gradient is the gradient without it.  Written as a Gaussian error and as ll().
  .prop <- function() {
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
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      llsd <- prop.sd * cp
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }
  test_that("an observation at a zero prediction under a proportional sd is a constant of the objective", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .d$DV[.d$EVID == 0 & .d$TIME == 0] <- 0 # observations at time 0, after the dose: the prediction is 0
    .d2 <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .r <- .fitMsg(.prop, .d, .ctl(TRUE))
    expect_length(grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE), 0L)
    .f2 <- .fit(.prop, .d2, TRUE)
    .th <- .f2$theta * 1.02
    .om <- .f2$omega * 1.1
    .g <- nlmixr2ObjGrad(.r$fit, theta = .th, omega = .om)
    .g2 <- nlmixr2ObjGrad(.f2, theta = .th, omega = .om)
    expect_gt(attr(.g, "nAdjSeeded"), 0L)
    expect_equal(.g$gradient, .g2$gradient, tolerance = 1e-6)
    # and without those rows the adjoint gradient is the forward one
    .gf <- nlmixr2ObjGrad(.fit(.prop, .d2, FALSE), theta = .th, omega = .om)
    .expectAdjIsFwd(list(adj = .g2, fwd = .gf))
  })

  # theo_sd as shipped has NON-zero observations at time 0 (three subjects).  Their density is not finite there, the
  # objective gives such a subject the constant penalty -badSolveObjfAdj, and the gradient of a constant is zero:
  # the adjoint gradient is the finite difference of the objective (the forward analytic gradient adds those
  # subjects' terms and is off)
  test_that("a subject the objective penalizes (non-zero observation at a zero prediction) has a zero gradient", {
    .skipAdj()
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$g <- as.numeric(gr(par))
      .st$fd <- vapply(
        seq_along(par),
        function(.i) {
          .D <- vapply(
            c(2e-3, 1e-3),
            function(.h) {
              .e <- numeric(length(par))
              .e[.i] <- .h * max(abs(par[.i]), 0.1)
              (fn(par + .e) - fn(par - .e)) / (2 * .e[.i])
            },
            numeric(1)
          )
          (4 * .D[2] - .D[1]) / 3
        },
        numeric(1)
      )
      list(x = par, convergence = 0L, message = "probe")
    }
    .r <- .fitMsg(.prop, nlmixr2data::theo_sd, .ctl(TRUE, outerOpt = .hook))
    expect_length(grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE), 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_equal(.st$g, .st$fd, tolerance = 1e-3)
  })

  # Written as ll(), the generated second derivative of the density leaves a protected 0 / 0 in the objective's own
  # inner Hessian (1 / prop.sd^2 at that observation): the objective as computed is not the density's, and the
  # route says so (the check involves no magnitude)
  test_that("the same observation under an ll()-written proportional sd is declined, one message", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .d$DV[.d$EVID == 0 & .d$TIME == 0] <- 0
    .r <- .fitMsg(.llProp, .d, .ctl(TRUE))
    .m <- grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE)
    expect_length(.m, 1L)
    expect_match(.m, "zero prediction", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
    .d2 <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .g <- .grads(.llProp, .d2)
    .expectAdjIsFwd(.g)
  })

  test_that("a subject the engine refuses takes its finite difference; the reversal check and its ladder run", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .f <- .fit(.gaussMod, .d, TRUE)
    .th <- .f$theta * 1.02
    .om <- .f$omega * 1.1
    .g0 <- nlmixr2ObjGrad(.f, theta = .th, omega = .om)
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "0")
    .g1 <- tryCatch(nlmixr2ObjGrad(.f, theta = .th, omega = .om), finally = Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"))
    expect_gt(attr(.g0, "nAdjSeeded"), 0L)
    expect_gt(attr(.g1, "nAdjSeeded"), 0L)
    expect_equal(.g1$gradient, .g0$gradient, tolerance = 1e-3)
    expect_false(identical(.g1$gradient, .g0$gradient))
    # a subject that fails the check once is solved again at a tighter tolerance
    Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = "0:1")
    .f2 <- tryCatch(.fit(.gaussMod, .d, TRUE, iter = 2L), finally = Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE"))
    expect_gt(.f2$env$nAdjSeeded, 0L)
    expect_gt(.f2$env$nAdjCheck[["retight"]], 0L)
    expect_equal(as.integer(.f2$env$nAdjCheck[["failed"]]), 0L)
  })

  test_that("the decline table names its reasons", {
    .x <- list(facts = list(evBad = FALSE, ss = TRUE, cens = FALSE), dir = list(lamNames = character(0)))
    expect_match(.foceiLapAdjTable$control$steady(.x), "steady-state", fixed = TRUE)
    .x$facts$ss <- FALSE
    .x$facts$anySs2 <- TRUE
    if (.foceiAdjointDoseCaps()[["ss2"]]) {
      # an rxode2 that reports the SS = 2 fix serves it
      expect_null(.foceiLapAdjTable$control$ss2(.x))
    } else {
      expect_match(.foceiLapAdjTable$control$ss2(.x), "SS = 2", fixed = TRUE)
    }
    .x$facts$anySs2 <- FALSE
    .x$facts$cens <- TRUE
    .ini <- data.frame(name = c("add.sd", "nu"), err = c("add", "t"), fix = c(FALSE, FALSE))
    .x$ui <- list(predDfFocei = data.frame(distribution = "t", transform = "untransformed"), iniDf = .ini)
    expect_match(.foceiLapAdjTable$control$censoring(.x), "estimated nu", fixed = TRUE)
    .x$ui$iniDf$fix[2] <- TRUE
    expect_null(.foceiLapAdjTable$control$censoring(.x))
    .x$ui <- list(predDfFocei = data.frame(distribution = "dnorm", transform = "untransformed"))
    expect_null(.foceiLapAdjTable$control$censoring(.x))
    .x$ui <- list(predDfFocei = data.frame(distribution = c("dnorm", "pois"), transform = c("lnorm", "untransformed")))
    expect_null(.foceiLapAdjTable$control$censoring(.x))
    .x$facts$evBad <- TRUE
    expect_match(.foceiLapAdjTable$control$events(.x), "replace, multiply", fixed = TRUE)
    # the weights are the exact inner Hessian's: a conditional log-determinant keeps the forward gradient
    .x$ui <- new.env()
    expect_null(.foceiLapAdjTable$control$det(.x))
    .x$ui$control <- list(detHessian = "conditional")
    expect_match(.foceiLapAdjTable$control$det(.x), "detHessian", fixed = TRUE)
    expect_match(
      .foceiLapAdjDeclines(
        "text",
        list(lines = character(0), dose = "alag(depot)=exp(THETA_4_+ETA_1_)", pastLines = character(0))
      ),
      "lag",
      fixed = TRUE
    )
    expect_match(
      .foceiLapAdjDeclines("text", list(lines = character(0), dose = character(0), pastLines = "x")),
      "delay()",
      fixed = TRUE
    )
  })

  # rxode2's reversal check, per subject (the FOCEI route's mechanism, test-focei-adjoint-check.R): a subject that needs it is
  # verified or solved again at a tighter tolerance; the Laplace route has no per-subject finite difference, so only a subject
  # that still fails after the ladder makes the fit start again on the forward gradient.
  .skipChk <- function() {
    .skipAdj()
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
  }
  .setForce <- function(x) {
    if (is.null(x)) Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE") else Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = x)
  }
  .chkMsg <- function(r) r$msg[grepl("reversal check ran on", r$msg)]
  .again <- function(r) any(grepl("the fit starts again", r$msg))

  test_that("subjects forced to need the check or to fail it are re-solved tighter: the Laplace gradient is the forward one", {
    .skipChk()
    on.exit(.setForce(NULL), add = TRUE)
    .cases <- list(
      list(mod = .poisMod, dat = .poisData()),
      list(mod = .gaussMod, dat = nlmixr2data::theo_sd)
    )
    for (.c in .cases) {
      .f0 <- .fit(.c$mod, .c$dat, FALSE)
      .th <- .f0$theta * 1.02
      .om <- .f0$omega * 1.1
      .gf <- nlmixr2ObjGrad(.f0, theta = .th, omega = .om)
      # id 1 fails its first attempt, id 3 its first two, id 4 needs the check and is verified at once
      .setForce("1:1,3:2,4:0")
      .f1 <- .fit(.c$mod, .c$dat, TRUE)
      .ga <- nlmixr2ObjGrad(.f1, theta = .th, omega = .om)
      .setForce(NULL)
      expect_gt(attr(.ga, "nAnalyticGradDirect"), 0L)
      expect_equal(.ga$gradient, .gf$gradient[names(.ga$gradient)], tolerance = 1e-6)
      expect_equal(.ga$objective, .gf$objective, tolerance = 1e-6)
    }
  })

  test_that("the fit with forced check subjects reaches the forward optimum, the counts are reported once, no restart", {
    .skipChk()
    on.exit(.setForce(NULL), add = TRUE)
    .d <- nlmixr2data::theo_sd
    .f0 <- .fit(.gaussMod, .d, FALSE, iter = 100L)
    .setForce("1:1,3:2,4:0")
    .r <- .fitMsg(.gaussMod, .d, .ctl(TRUE, iter = 100L))
    .setForce(NULL)
    .n <- .r$fit$env$nAdjCheck
    expect_gt(.n[["need"]], 0L)
    expect_gt(.n[["retight"]], 0L)
    expect_equal(.n[["failed"]], 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_false(.again(.r))
    expect_equal(length(.chkMsg(.r)), 1L)
    expect_equal(.r$fit$objf, .f0$objf, tolerance = 1e-3)
  })

  test_that("a subject that never verifies takes its finite difference, as on the FOCEI route: no restart", {
    .skipChk()
    on.exit(.setForce(NULL), add = TRUE)
    .d <- nlmixr2data::theo_sd
    .setForce("3:99")
    .err <- utils::capture.output(.r <- .fitMsg(.gaussMod, .d, .ctl(TRUE, iter = 100L)), type = "message")
    .setForce(NULL)
    expect_false(any(grepl("Error in", .err, fixed = TRUE)))
    expect_equal(sum(grepl("the fit starts again", .r$msg)), 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_gt(.r$fit$env$nOuterFdInd, 0L)
    expect_gt(.r$fit$env$nAdjCheck[["failed"]], 0L)
    .f0 <- .fit(.gaussMod, .d, FALSE, iter = 100L)
    expect_equal(.r$fit$objf, .f0$objf, tolerance = 1e-3)
  })

  test_that("a stiff effect compartment (rate 2000, two doses) is checked per subject: no restart, same threads, same result", {
    .skipChk()
    .stiff <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ke0 <- 2000
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(ce) <- ke0 * (center / v - ce)
        ce ~ add(add.sd)
      })
    }
    .ts <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12.5, 14, 16, 20, 24)
    # (the even subjects are at rest until their first dose at 0.2: these need the check, however liblsoda restarts at a dose)
    .d <- do.call(
      rbind,
      lapply(seq_len(8L), function(i) {
        rbind(
          data.frame(
            ID = i,
            TIME = (if (i %% 2 == 0) 0.2 else 0) + c(0, 12),
            AMT = 320 * (1 + 0.02 * i),
            EVID = 1L,
            CMT = "depot",
            DV = 0
          ),
          data.frame(ID = i, TIME = .ts, AMT = 0, EVID = 0L, CMT = "depot", DV = 4 * exp(-0.1 * .ts) * (1 + 0.05 * i))
        )
      })
    )
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .ct <- function(adj, cores) {
      .c <- .ctl(adj, iter = 3L, cores = cores)
      .c$rxControl <- rxode2::rxControl(method = "liblsoda", atol = 1e-5, rtol = 1e-5, cores = cores)
      .c
    }
    .r1 <- .fitMsg(.stiff, .d, .ct(TRUE, 1L))
    .r4 <- .fitMsg(.stiff, .d, .ct(TRUE, 4L))
    .n <- .r1$fit$env$nAdjCheck
    expect_gt(.n[["need"]], 0L)
    expect_equal(.n[["failed"]], 0L)
    expect_equal(.n[["verified"]] + .n[["retight"]], .n[["need"]])
    expect_false(.again(.r1))
    expect_gt(.r1$fit$env$nAdjSeeded, 0L)
    expect_equal(length(.chkMsg(.r1)), 1L)
    expect_identical(.r4$fit$objf, .r1$fit$objf)
    expect_identical(.r4$fit$theta, .r1$fit$theta)
  })

  test_that("a subject refused in the solve (the failure hook) takes its finite difference: no restart", {
    .skipChk()
    on.exit(Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"), add = TRUE)
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "2")
    .r <- .fitMsg(.gaussMod, nlmixr2data::theo_sd, .ctl(TRUE, iter = 3L))
    Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
    expect_equal(sum(grepl("the fit starts again", .r$msg)), 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_gt(.r$fit$env$nOuterFdInd, 0L)
  })

  test_that("adjointGrad = TRUE never changes the objective: every error distribution, FOCEI and Laplace", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .mk <- function(err, par = "add.sd <- 0.7") {
      .src <- c(
        sprintf("ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; %s })", par),
        "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
        "  d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v",
        sprintf("  %s })", err)
      )
      eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
    }
    .cases <- list(
      add = .mk("cp ~ add(add.sd)"),
      prop = .mk("cp ~ prop(add.sd)"),
      lnorm = .mk("cp ~ lnorm(add.sd)"),
      t = .mk("cp ~ add(add.sd) + dt(5)"),
      cauchy = .mk("cp ~ add(add.sd) + dcauchy()")
    )
    for (.n in names(.cases)) {
      for (.est in c("focei", "laplace")) {
        .c <- function(adj) {
          .a <- list(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8,
            maxOuterIterations = 0L,
            fast = TRUE,
            adjointGrad = adj,
            etaPolish = "none",
            rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L, atol = 1e-10, rtol = 1e-10)
          )
          do.call(if (.est == "laplace") laplaceControl else foceiControl, .a)
        }
        .f0 <- suppressMessages(suppressWarnings(try(nlmixr2(.cases[[.n]], .d, .est, .c(FALSE)), silent = TRUE)))
        if (inherits(.f0, "try-error")) {
          next
        }
        .f1 <- suppressMessages(suppressWarnings(nlmixr2(.cases[[.n]], .d, .est, .c(TRUE))))
        expect_equal(.f1$objf, .f0$objf, tolerance = 1e-6, info = paste(.n, .est))
      }
    }
    # the count endpoints (ll())
    .dp <- .poisData()
    for (.est in c("focei", "laplace")) {
      .c <- function(adj) {
        .a <- list(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          sigdig = 8,
          maxOuterIterations = 0L,
          fast = TRUE,
          adjointGrad = adj,
          etaPolish = "none",
          rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L, atol = 1e-10, rtol = 1e-10)
        )
        do.call(if (.est == "laplace") laplaceControl else foceiControl, .a)
      }
      .f0 <- suppressMessages(suppressWarnings(try(nlmixr2(.poisMod, .dp, .est, .c(FALSE)), silent = TRUE)))
      if (inherits(.f0, "try-error")) {
        next
      }
      .f1 <- suppressMessages(suppressWarnings(nlmixr2(.poisMod, .dp, .est, .c(TRUE))))
      expect_equal(.f1$objf, .f0$objf, tolerance = 1e-6, info = paste("pois", .est))
    }
  })

  test_that("a covariate coefficient and a time-varying record covariate: the adjoint gradient is the forward one, the route ran", {
    .skipAdj()
    .cov <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wcl <- 0.3
        wv <- 0.1
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
        v <- exp(tv + eta.v + wv * log(WT / 70))
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .g <- .grads(.cov, nlmixr2data::theo_sd)
    expect_gt(.g$f1$env$nAdjSeeded, 0L)
    expect_true(all(c("wcl", "wv") %in% names(.g$adj$gradient)))
    expect_equal(.g$adj$gradient, .g$fwd$gradient[names(.g$adj$gradient)], tolerance = 1e-6)
    # the covariate coefficients' entries are not zero (a dropped covariate scale would zero or mis-scale them)
    expect_true(all(abs(.g$adj$gradient[c("wcl", "wv")]) > 1e-8))
  })

  # an ll() endpoint with a protected term that no random effect enters (DV * log(DV) at DV = 0): the observation
  # is not a constant of the objective, its theta derivative (here of tb) is
  .llPartMod <- function() {
    ini({
      tcl <- 0.5
      tb <- 1
      eta.cl ~ 0.3
    })
    model({
      cl <- exp(tcl + eta.cl)
      d/dt(center) <- -cl * center
      x <- center
      ll(err) ~ -0.5 * (DV - tb - x)^2 + DV * log(DV)
    })
  }
  .llPartData <- function(ids = 4L, dv = 0) {
    do.call(
      rbind,
      lapply(seq_len(ids), function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, DV = dv, AMT = 0, EVID = 0L, CMT = 1L),
          data.frame(ID = i, TIME = 1, DV = 0, AMT = 10, EVID = 1L, CMT = 1L),
          data.frame(ID = i, TIME = c(2, 3, 5), DV = c(5, 3, 1) + i * 0.1, AMT = 0, EVID = 0L, CMT = 1L)
        )
      })
    )
  }

  test_that("an observation whose protected term has no eta derivative keeps its theta derivatives (ll())", {
    .skipAdj()
    .g <- .grads(.llPartMod, .llPartData())
    .expectAdjIsFwd(.g)
    expect_true(abs(.g$adj$gradient[["tb"]]) > 1e-3)
  })

  # only the VALUE of L is non-finite without the protections (log(0) = -Inf; DV * log(DV) = NaN), the eta and
  # theta derivatives stay finite: not a constant of the objective, the adjoint gradient is the forward one
  test_that("an observation whose log-density alone is non-finite without protection is seeded (ll())", {
    .skipAdj()
    .mod <- function() {
      ini({
        tcl <- 0.5
        tb <- 1
        eta.cl ~ 0.3
      })
      model({
        cl <- exp(tcl + eta.cl)
        d/dt(center) <- -cl * center
        x <- center
        ll(err) ~ -0.5 * (DV - tb - x)^2 + log(DV)
      })
    }
    .g <- .grads(.mod, .llPartData())
    .expectAdjIsFwd(.g)
    expect_true(abs(.g$adj$gradient[["tb"]]) > 1e-3)
  })

  test_that("two subjects beyond the log-density limit decline together on two threads (the refusal flag)", {
    .skipAdj()
    .d <- .llPartData(2L, dv = 2e5)
    .r <- .fitMsg(.llPartMod, .d, .ctl(TRUE, cores = 2L))
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
    expect_length(grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE), 1L)
  })
})
