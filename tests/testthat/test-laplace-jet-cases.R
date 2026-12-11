nmTest({
  # The Laplace adjoint gradient with its Jacobian companion on jets (.foceiLapJetComp()) against the compiled
  # companion (options(nlmixr2est.laplaceJet = FALSE)), at solver tolerance 1e-10: one case per construct the jets
  # have to carry.  Both routes must run (no subject refused or sent to the finite difference).
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .mod <- function(
    err = "cp ~ add(add.sd)",
    extra = "",
    sd = "add.sd <- 0.7",
    cl = "exp(tcl + eta.cl)",
    ic = "",
    ka = "exp(tka)",
    ode = "",
    cp = "center / v"
  ) {
    eval(parse(
      text = sprintf(
        "function() {
           ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; %s eta.cl ~ 0.3; eta.v ~ 0.1; %s })
           model({ ka <- %s; cl <- %s; v <- exp(tv + eta.v)
             d/dt(depot) <- -ka * depot%s; d/dt(center) <- ka * depot - cl / v * center
             %s
             cp <- %s; %s })
         }",
        extra,
        sd,
        ka,
        cl,
        ode,
        ic,
        cp,
        err
      )
    ))
  }
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  # one fit per route; the gradient at a point away from the estimates, the messages of the jet fit
  .both <- function(mod, dat, cores = 1L) {
    .one <- function(on) {
      withr::local_options(list(nlmixr2est.laplaceJet = on))
      .acc <- new.env()
      .acc$msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(
          mod,
          dat,
          "laplace",
          laplaceControl(
            print = 0L,
            covMethod = "",
            calcTables = FALSE,
            fast = TRUE,
            adjointGrad = TRUE,
            etaPolish = "none",
            sigdig = 8,
            maxOuterIterations = 0L,
            maxInnerIterations = 300L,
            rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores)
          )
        )),
        message = function(m) {
          .acc$msg <- c(.acc$msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      .g <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
      list(g = .g, s = .f$env$.foceiGradPooledSetup, msg = .acc$msg)
    }
    list(jet = .one(TRUE), compiled = .one(FALSE))
  }
  .expectSame <- function(r, tolerance = 1e-9) {
    expect_false(is.null(r$jet$s$adjJet))
    expect_null(r$compiled$s$adjJet)
    expect_gt(attr(r$jet$g, "nAdjSeeded"), 0L)
    expect_length(grep("adjointGrad:", r$jet$msg, fixed = TRUE, value = TRUE), 0L)
    expect_equal(r$jet$g$objective, r$compiled$g$objective, tolerance = 1e-9)
    .a <- r$jet$g$gradient
    .b <- r$compiled$g$gradient
    expect_lt(max(abs(.a - .b)) / max(abs(.b)), tolerance)
  }

  test_that("censored observations (M3, M4) and a limit (M2): the jets give the compiled gradient", {
    .skipAdj()
    .d <- .theo()
    .lo <- .d$EVID == 0 & .d$DV < 1.5
    .d$CENS <- 0L
    .d$CENS[.lo] <- 1L
    .d$DV[.lo] <- 1.5
    .expectSame(.both(.mod(), .d))
    .d$LIMIT <- 0
    .expectSame(.both(.mod(), .d))
    .d2 <- .theo()
    .d2$LIMIT <- ifelse(.d2$EVID == 0, 0.5, NA_real_)
    .expectSame(.both(.mod(), .d2))
  })

  test_that("a sweep without weights (the inner Hessian recomputed) keeps the jet route", {
    .skipAdj()
    withr::local_envvar(NLMIXR2EST_LAP_H_RECALC = "1")
    .d <- .theo()
    .d$CENS <- 0L
    .d$CENS[.d$EVID == 0 & .d$DV < 1.5] <- 1L
    .d$DV[.d$CENS == 1L] <- 1.5
    .expectSame(.both(.mod(), .d))
  })

  test_that("a covariate that changes within a subject, a steady-state bolus and infusion, a modeled duration", {
    .skipAdj()
    .d <- .theo()
    .d$TV <- .d$WT * (1 + 0.03 * .d$TIME)
    # a covariate that moves between the solver's steps: the two routes differ by solver noise (1.0e-7 at 1e-10, 9e-10
    # at 1e-12; each is as far from its own 1e-13 solution as from the other), so the limit is 5 x the measured value
    .expectSame(.both(.mod(extra = "wcl <- 0.5;", cl = "exp(tcl + eta.cl + wcl * log(TV / 70))"), .d), 5e-7)
    .s <- .theo()
    .s$SS <- 0L
    .s$II <- 0
    .s$SS[.s$EVID == 1] <- 1L
    .s$II[.s$EVID == 1] <- 24
    .expectSame(.both(.mod(), .s))
    .s$RATE <- 0
    .s$RATE[.s$EVID == 1] <- 160
    .expectSame(.both(.mod(), .s))
  })

  test_that("a t (fixed df) and a Cauchy endpoint, an initial value with an eta", {
    .skipAdj()
    .d <- .theo()
    # the routes end their inner optimisation at slightly different modes: at 1e-10 each is within 1.5e-8 (t) and 5e-9
    # (initial value) of the gradient at 1e-13, where the routes still differ by up to 4e-9 (limit 5 x measured)
    .expectSame(.both(.mod(err = "cp ~ add(add.sd) + dt(5)"), .d), 8e-8)
    .expectSame(.both(.mod(err = "cp ~ add(add.sd) + dcauchy()"), .d))
    .ic <- .mod(extra = "tc0 <- -1; eta.c0 ~ 0.1;", ic = "center(0) <- exp(tc0 + eta.c0)")
    .expectSame(.both(.ic, .d), 2e-8)
  })

  test_that("four threads give the one-thread gradient, jets and compiled alike", {
    .skipAdj()
    .a <- .both(.mod(), .theo(), cores = 1L)
    .b <- .both(.mod(), .theo(), cores = 4L)
    # the two routes differ by 1.1e-9 here at 1e-10, 1e-12 and 1e-13 alike, and by the same with one thread: a floor
    # of the inner optimiser's roundoff, not a route error (limit 5 x measured)
    .expectSame(.b, 5e-9)
    expect_equal(.b$jet$g$gradient, .a$jet$g$gradient, tolerance = 1e-9)
  })

  test_that("two fits in a row with different models, an interrupted fit, and a fit after it: each gradient is its own", {
    .skipAdj()
    .a <- .both(.mod(), .theo())
    .p <- .both(.mod(err = "cp ~ add(add.sd) + prop(prop.sd)", sd = "add.sd <- 0.7; prop.sd <- 0.1"), .theo())
    .expectSame(.p)
    # the first fit's gradient again, after the second fit loaded its own list
    withr::local_options(list(nlmixr2est.laplaceJet = TRUE))
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .mod(),
      .theo(),
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        etaPolish = "none",
        sigdig = 8,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
      )
    )))
    .g1 <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
    .bad <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      gr(par)
      stop("interrupted")
    }
    expect_error(
      suppressMessages(suppressWarnings(nlmixr2(
        .mod(err = "cp ~ add(add.sd) + prop(prop.sd)", sd = "add.sd <- 0.7; prop.sd <- 0.1"),
        .theo(),
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          sigdig = 8,
          maxOuterIterations = 5L,
          outerOpt = .bad,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
        )
      ))),
      "interrupted"
    )
    .g2 <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
    expect_equal(.g2$gradient, .g1$gradient, tolerance = 1e-12)
    expect_equal(.g1$gradient, .a$compiled$g$gradient, tolerance = 1e-8)
  })
  # the one-sweep outer Hessian (control$hessian() of an outerOpt that calls it at the start point): jets against the
  # compiled companion, the same fn() calls on both routes
  .hess <- function(mod, dat, nocb = FALSE, tol = 1e-10) {
    .one <- function(on) {
      withr::local_options(list(nlmixr2est.laplaceJet = on, nlmixr2est.outerHessianSweep = TRUE))
      .st <- new.env()
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        fn(par)
        .st$h <- tryCatch(control$hessian(par), error = function(e) conditionMessage(e))
        list(x = par, par = par, convergence = 0L, message = "", objective = 0)
      }
      .rx <- list(method = "liblsoda", atol = tol, rtol = tol, atolSens = tol, rtolSens = tol)
      if (nocb) {
        .rx$covsInterpolation <- "nocb"
      }
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        mod,
        dat,
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          sigdig = 10,
          maxInnerIterations = 300L,
          outerOpt = .probe,
          rxControl = do.call(rxode2::rxControl, .rx)
        )
      )))
      list(h = .st$h, s = .f$env$.foceiGradPooledSetup)
    }
    list(jet = .one(TRUE), compiled = .one(FALSE))
  }
  # the outer Hessian at solver tolerance 1e-10 carries solver noise, as the gradient of a moving covariate: the jet
  # and compiled Hessians differ by 1e-8 to 3e-8 there (4e-10 to 1.5e-9 at 1e-12), and each is as far from its own
  # 1e-13 solution as from the other; the limits of the cases below are 5 x the measured differences
  .expectSameH <- function(r, tolerance = 1e-9) {
    expect_true(is.matrix(r$jet$h) && is.matrix(r$compiled$h))
    expect_false(is.null(r$jet$s$hsJet))
    expect_null(r$compiled$s$hsJet)
    expect_lt(max(abs(r$jet$h - r$compiled$h)) / max(abs(r$compiled$h)), tolerance)
  }
  .sink <- function() {
    # four etas; add.sd read by an ODE (it keeps its states); an initial value with a theta; a theta read only by cp
    .mod(
      extra = "wcl <- 0.5; tc0 <- -1; tb <- 0.2; eta.ka ~ 0.2; eta.b ~ 0.1;",
      ka = "exp(tka + eta.ka)",
      cl = "exp(tcl + eta.cl + wcl * log(TV / 70))",
      ode = " * (1 + 0.01 * add.sd)",
      ic = "center(0) <- exp(tc0)",
      cp = "center / v * exp(tb + eta.b)"
    )
  }

  test_that("outer Hessian on jets: four etas, odd thetas, covariate (locf, nocb), ss = 2", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .d <- .theo()
    .d$TV <- .d$WT * (1 + 0.03 * .d$TIME)
    # at 1e-12: the routes differ by 6e-10 there, by up to 2e-7 (solver noise of one route) at 1e-10
    .expectSameH(.hess(.sink(), .d, tol = 1e-12), 3e-9)
    # next observation carried backward
    .expectSameH(.hess(.sink(), .d, nocb = TRUE), 1e-7)
    # a bolus into a state that was dosed before (ss = 2)
    .s <- .d
    .s$SS <- 0L
    .s$II <- 0
    .o <- .s[.s$EVID == 1, ]
    .o$TIME <- 6
    .o$SS <- 2L
    .o$II <- 24
    .s$SS[.s$EVID == 1] <- 1L
    .s$II[.s$EVID == 1] <- 12
    .s <- rbind(.s, .o)
    .expectSameH(.hess(.sink(), .s[order(.s$ID, .s$TIME, -.s$EVID), ]), 6e-8)
  })

  test_that("outer Hessian on jets: one eta, censoring, a t error", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .m1 <- eval(parse(
      text = "function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; add.sd <- 0.7 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }"
    ))
    .expectSameH(.hess(.m1, .theo()))
    .c <- .theo()
    .c$CENS <- 0L
    .c$CENS[.c$EVID == 0 & .c$DV < 1.5] <- 1L
    .c$DV[.c$CENS == 1L] <- 1.5
    .expectSameH(.hess(.mod(), .c))
    .expectSameH(.hess(.mod(err = "cp ~ add(add.sd) + dt(5)"), .theo()))
  })

  test_that("outer Hessian on jets: a Bernoulli and a negative binomial ll()", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .ll <- function(par, ll) {
      eval(parse(
        text = sprintf(
          "function() {
        ini({ tka <- 0.3; tcl <- 1.2; tv <- 3; tb <- -0.5; ts <- 0.3; %s eta.cl ~ 0.2; eta.b ~ 0.3 })
        model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
          d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v; %s })
      }",
          par,
          ll
        )
      ))
    }
    .d <- .theo()
    .d$DV <- ifelse(.d$EVID == 0, as.numeric(.d$DV > 5), 0)
    .b <- .ll("", "p <- 1 / (1 + exp(-(tb + eta.b + ts * cp))); ll(err) ~ DV * log(p) + (1 - DV) * log(1 - p)")
    .expectSameH(.hess(.b, .d))
    .d$DV <- ifelse(.d$EVID == 0, round(.theo()$DV), 0)
    .n <- .ll(
      "tr <- 0.5;",
      paste(
        "r <- exp(tr); mu <- exp(tb + eta.b + ts * cp)",
        "ll(err) ~ lgamma(DV + r) - lgamma(r) - lgamma(DV + 1) + r * log(r / (r + mu)) + DV * log(mu / (r + mu))",
        sep = "; "
      )
    )
    # (the compiled companion's trigamma terms are good to about 1e-6 only: the jets are the exact ones)
    .expectSameH(.hess(.n, .d), tolerance = 1e-4)
  })

  test_that("outer Hessian: a compartment switched off (EVID = 2) is declined on both routes, with a reason", {
    .skipAdj()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .d <- .theo()
    .o <- .d[.d$EVID == 0 & .d$TIME > 5 & .d$TIME < 6.5, ]
    .o$EVID <- 2L
    .o$CMT <- -1L
    .o$DV <- NA_real_
    .o$TIME <- .o$TIME + 0.01
    .d <- rbind(.d, .o)
    .r <- .hess(.mod(), .d[order(.d$ID, .d$TIME), ])
    expect_true(is.character(.r$jet$h))
    expect_true(is.character(.r$compiled$h))
  })
})
