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

  test_that("the Laplace adjoint gradient is the forward Laplace gradient (Gaussian endpoint)", {
    .skipAdj()
    .g <- .grads(.gaussMod, nlmixr2data::theo_sd)
    expect_gt(attr(.g$adj, "nAnalyticGradDirect"), 0L)
    expect_equal(.g$adj$gradient, .g$fwd$gradient[names(.g$adj$gradient)], tolerance = 1e-6)
    expect_equal(.g$adj$objective, .g$fwd$objective, tolerance = 1e-6)
  })

  test_that("the Laplace adjoint gradient is the forward Laplace gradient (ll() count endpoint)", {
    .skipAdj()
    .g <- .grads(.poisMod, .poisData())
    expect_gt(attr(.g$adj, "nAnalyticGradDirect"), 0L)
    expect_equal(.g$adj$gradient, .g$fwd$gradient[names(.g$adj$gradient)], tolerance = 1e-6)
  })

  test_that("the adjoint model carries one contracted second-order state per state", {
    .skipAdj()
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    .f <- .fit(.gaussMod, nlmixr2data::theo_sd, TRUE)
    .key <- grep("^lap\\|", ls(.foceiAnalyticAugCache, all.names = TRUE), value = TRUE)
    expect_length(.key, 1L)
    .mv <- rxode2::rxModelVars(get(.key, envir = .foceiAnalyticAugCache)$augMod)
    # 2 states, 2 etas: x, dx/deta, sigma = 2 * (2 + 2) states (the full second-order block has 14)
    expect_length(.mv$state, 8L)
    expect_equal(sum(grepl("^rx_sg_", .mv$state)), 2L)
    # the weights are the model's last parameters
    expect_identical(utils::tail(.mv$params, 3L), .foceiLapWNames(2L))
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

  test_that("two endpoints and a covariate coefficient", {
    .skipAdj()
    .two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wtcl <- 0.1
        tb <- 0.5
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        add2.sd <- 0.5
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
        v <- exp(tv + eta.v)
        b <- exp(tb)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ag <- depot * b / 10
        cp ~ add(add.sd)
        ag ~ add(add2.sd) | agt
      })
    }
    .d <- nlmixr2data::theo_sd
    names(.d) <- tolower(names(.d))
    .d$dvid <- "cp"
    .o <- .d[.d$evid == 0 & .d$time > 0, ]
    .o$dvid <- "agt"
    set.seed(2)
    .o$dv <- 5 + rnorm(nrow(.o))
    .d <- rbind(.d, .o)
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    .g <- .grads(.two, .d)
    expect_gt(attr(.g$adj, "nAnalyticGradDirect"), 0L)
    expect_equal(.g$adj$gradient, .g$fwd$gradient[names(.g$adj$gradient)], tolerance = 1e-6)
  })

  test_that("a lag time without a random effect and censored observations are covered", {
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
    expect_gt(attr(.g$adj, "nAnalyticGradDirect"), 0L)
    expect_gt(.g$f1$env$nAdjSeeded + attr(.g$adj, "nAnalyticGradDirect"), 0L)
    expect_equal(.g$adj$gradient, .g$fwd$gradient[names(.g$adj$gradient)], tolerance = 1e-6)
    # M3 censoring: the forward ll() gradient does not cover it (finite differences): looser
    .d <- nlmixr2data::theo_sd
    .lo <- .d$EVID == 0 & .d$DV < 1.5
    .d$CENS <- 0L
    .d$CENS[.lo] <- 1L
    .d$DV[.lo] <- 1.5
    .r <- .fitMsg(.gaussMod, .d, .ctl(TRUE))
    expect_length(grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE), 0L)
    .f0 <- .fit(.gaussMod, .d, FALSE)
    .th <- .f0$theta * 1.02
    .om <- .f0$omega * 1.1
    .ga <- nlmixr2ObjGrad(.r$fit, theta = .th, omega = .om)
    .gf <- nlmixr2ObjGrad(.f0, theta = .th, omega = .om)
    expect_gt(attr(.ga, "nAnalyticGradDirect"), 0L)
    expect_equal(.ga$objective, .gf$objective, tolerance = 1e-6)
    expect_equal(.ga$gradient, .gf$gradient[names(.ga$gradient)], tolerance = 1e-3)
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
  for (.nm in c("Gaussian", "ll()")) {
    test_that(paste0("an observation at a zero prediction under a proportional sd is a constant (", .nm, ")"), {
      .skipAdj()
      .mod <- if (.nm == "Gaussian") .prop else .llProp
      .d <- nlmixr2data::theo_sd
      .d$DV[.d$EVID == 0 & .d$TIME == 0] <- 0 # observations at time 0, after the dose: the prediction is 0
      .d2 <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
      .r <- .fitMsg(.mod, .d, .ctl(TRUE))
      expect_length(grep("adjointGrad:", .r$msg, value = TRUE, fixed = TRUE), 0L)
      .f2 <- .fit(.mod, .d2, TRUE)
      .th <- .f2$theta * 1.02
      .om <- .f2$omega * 1.1
      .g <- nlmixr2ObjGrad(.r$fit, theta = .th, omega = .om)
      .g2 <- nlmixr2ObjGrad(.f2, theta = .th, omega = .om)
      expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
      expect_equal(.g$gradient, .g2$gradient, tolerance = 1e-6)
      # and without those rows the adjoint gradient is the forward one
      .gf <- nlmixr2ObjGrad(.fit(.mod, .d2, FALSE), theta = .th, omega = .om)
      expect_equal(.g2$gradient, .gf$gradient[names(.g2$gradient)], tolerance = 1e-6)
    })
  }

  test_that("a subject the engine refuses takes its finite difference; the reversal check and its ladder run", {
    .skipAdj()
    .d <- nlmixr2data::theo_sd
    .f <- .fit(.gaussMod, .d, TRUE)
    .th <- .f$theta * 1.02
    .om <- .f$omega * 1.1
    .g0 <- nlmixr2ObjGrad(.f, theta = .th, omega = .om)
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "0")
    .g1 <- tryCatch(nlmixr2ObjGrad(.f, theta = .th, omega = .om), finally = Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"))
    expect_gt(attr(.g1, "nAnalyticGradDirect"), 0L)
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
    .x <- list(facts = list(evBad = FALSE, ss = FALSE, cens = TRUE), dir = list(lamNames = character(0)))
    .x$ui <- list(predDfFocei = data.frame(distribution = "t", transform = "untransformed"))
    expect_match(.foceiLapAdjTable$control$censoring(.x), "censored", fixed = TRUE)
    .x$ui <- list(predDfFocei = data.frame(distribution = "dnorm", transform = "untransformed"))
    expect_null(.foceiLapAdjTable$control$censoring(.x))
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
