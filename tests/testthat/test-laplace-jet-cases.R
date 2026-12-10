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
  .mod <- function(err = "cp ~ add(add.sd)", extra = "", sd = "add.sd <- 0.7", cl = "exp(tcl + eta.cl)", ic = "") {
    eval(parse(
      text = sprintf(
        "function() {
           ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; %s eta.cl ~ 0.3; eta.v ~ 0.1; %s })
           model({ ka <- exp(tka); cl <- %s; v <- exp(tv + eta.v)
             d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
             %s
             cp <- center / v; %s })
         }",
        extra,
        sd,
        cl,
        ic,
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
      .msg <- character(0)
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
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      .g <- nlmixr2ObjGrad(.f, theta = .f$theta * 1.02, omega = .f$omega * 1.1)
      list(g = .g, s = .f$env$.foceiGradPooledSetup, msg = .msg)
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
    .expectSame(.both(.mod(extra = "wcl <- 0.5;", cl = "exp(tcl + eta.cl + wcl * log(TV / 70))"), .d))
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
    .expectSame(.both(.mod(err = "cp ~ add(add.sd) + dt(5)"), .d))
    .expectSame(.both(.mod(err = "cp ~ add(add.sd) + dcauchy()"), .d))
    .ic <- .mod(extra = "tc0 <- -1; eta.c0 ~ 0.1;", ic = "center(0) <- exp(tc0 + eta.c0)")
    .expectSame(.both(.ic, .d))
  })

  test_that("four threads give the one-thread gradient, jets and compiled alike", {
    .skipAdj()
    .a <- .both(.mod(), .theo(), cores = 1L)
    .b <- .both(.mod(), .theo(), cores = 4L)
    .expectSame(.b)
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
})
