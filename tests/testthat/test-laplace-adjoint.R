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
    set.seed(1)
    .n <- 8L
    .t <- c(0.5, 1, 2, 4, 8, 12, 24)
    .d <- rbind(
      data.frame(ID = rep(seq_len(.n), each = 1L), TIME = 0, DV = 0, AMT = 320, EVID = 1L, CMT = 1L),
      data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), DV = 0, AMT = 0, EVID = 0L, CMT = 2L)
    )
    .d$DV[.d$EVID == 0L] <- rpois(sum(.d$EVID == 0L), 2)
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
    # 2 states, 2 etas: x, dx/deta, sigma = 2 * (2 + 2) base states (the full second-order block has 14) and the
    # outputs L, a_1, a_2, kappa
    expect_equal(.s$adjNbase, 8L)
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
    set.seed(3)
    .o$dv <- rpois(nrow(.o), exp(1.5 - 0.1 * .o$dv))
    .d <- rbind(.d, .o)
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    .g <- .grads(.two, .d)
    .expectAdjIsFwd(.g)
    # the same endpoints chosen by the CMT column (cp: 2, cnt: 3)
    .d$cmt <- ifelse(.d$evid != 0, 1L, ifelse(.d$dvid == "cnt", 3L, 2L))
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
    expect_match(.m, "using the forward analytic gradient", fixed = TRUE)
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
    expect_match(.foceiLapAdjTable$control$ss2(.x), "SS = 2", fixed = TRUE)
    .x$facts$anySs2 <- FALSE
    .x$facts$cens <- TRUE
    expect_match(.foceiLapAdjTable$control$censoring(.x), "censored", fixed = TRUE)
    .x$facts$evBad <- TRUE
    expect_match(.foceiLapAdjTable$control$events(.x), "replace, multiply", fixed = TRUE)
    expect_match(
      .foceiLapAdjDeclines("text", list(lines = character(0), dose = "alag(depot)=exp(THETA_4_+ETA_1_)", pastLines = character(0))),
      "lag",
      fixed = TRUE
    )
    expect_match(
      .foceiLapAdjDeclines("text", list(lines = character(0), dose = character(0), pastLines = "x")),
      "delay()",
      fixed = TRUE
    )
  })
})
