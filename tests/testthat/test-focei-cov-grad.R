# foceiControl(covGrad): the covariance of an analytic-gradient (fast = TRUE)
# fit.  S from the exact per-subject scores, R from central differences of the
# exact gradient.  It follows fast (TRUE for fast = TRUE); an explicit TRUE or
# FALSE is kept; covGrad = FALSE is the stencil.

nmTest({
  .covGradModels <- function() {
    theo <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    warf <- function() {
      ini({
        lka <- log(1); lcl <- log(0.1); lv <- log(8)
        eta.ka ~ 0.4; eta.cl ~ 0.2; eta.v ~ 0.1
        prop.err <- 0.1
      })
      model({
        ka <- exp(lka + eta.ka); cl <- exp(lcl + eta.cl); v <- exp(lv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.err)
      })
    }
    list(
      theo = list(model = theo, data = nlmixr2data::theo_sd),
      warf = list(model = warf, data = nlmixr2data::warfarin[nlmixr2data::warfarin$dvid == "cp", ])
    )
  }
  .covGradFit <- function(m, ...) {
    suppressWarnings(nlmixr(m$model, m$data, "focei", foceiControl(print = 0, ...)))
  }

  test_that("covGrad control: follows fast, explicit kept, validated, in the covariance store key", {
    expect_false(foceiControl()$covGrad)
    expect_true(foceiControl(fast = TRUE)$covGrad)
    expect_false(foceiControl(fast = TRUE, covGrad = FALSE)$covGrad)
    expect_true(foceiControl(covGrad = TRUE)$covGrad)
    expect_false(foceiControl(fast = FALSE, covGrad = FALSE)$covGrad)
    expect_error(foceiControl(covGrad = NA))
    expect_error(foceiControl(covGrad = "yes"))
    expect_true("covGrad" %in% utils::getFromNamespace(".covStoreKeyFields", "nlmixr2est"))
  })

  test_that("a defaulted covGrad follows fast through a rebuilt control and a downgrade", {
    .f <- foceiControl(fast = TRUE)
    expect_true(isTRUE(.f$covGradDefault))
    # a rebuilt control keeps it
    expect_true(do.call(foceiControl, unclass(.f))$covGrad)
    # the *f methods re-default a control built with fast = FALSE
    expect_true(.foceiFastCtl(list(foceiControl()), foceiControl)$covGrad)
    expect_false(.foceiFastCtl(list(foceiControl(covGrad = FALSE)), foceiControl)$covGrad)
    # fast dropped for the model (mixture, linCmt(), ...): the default goes with it, silently
    expect_false(.foceiDowngradeFast(.f)$covGrad)
    expect_true(.foceiDowngradeFast(foceiControl(fast = TRUE, covGrad = TRUE))$covGrad)
    # a derivative-free outer optimizer reverts to fast = FALSE
    expect_false(suppressWarnings(foceiControl(fast = TRUE, outerOpt = "bobyqa"))$covGrad)
    # a defaulted covGrad is not printed by the deparse; an explicit one is
    expect_equal(rxode2::rxUiDeparse(.f, "ctl"), quote(ctl <- foceiControl(fast = TRUE)))
    expect_equal(
      rxode2::rxUiDeparse(foceiControl(fast = TRUE, covGrad = FALSE), "ctl"),
      quote(ctl <- foceiControl(covGrad = FALSE, fast = TRUE))
    )
    # an explicit covGrad at the default value is kept too
    expect_equal(
      rxode2::rxUiDeparse(foceiControl(covGrad = FALSE), "ctl"),
      quote(ctl <- foceiControl(covGrad = FALSE))
    )
    .t <- suppressWarnings(foceiControl(fast = TRUE, covGrad = TRUE, outerOpt = "bobyqa"))
    expect_true(.t$covGrad)
    expect_false(.t$covGradDefault)
  })

  test_that("a converted control keeps whether covGrad was defaulted", {
    # defaulted under fast = TRUE: still follows fast after the conversion
    .a <- .foceiFamilyControlAs(foceControl(fast = TRUE), "foceiControl")
    expect_true(.a$covGrad)
    expect_true(.a$covGradDefault)
    expect_false(.foceiDowngradeFast(.a)$covGrad)
    # explicit FALSE: kept, and not re-defaulted by an *f method
    .b <- .foceiFamilyControlAs(foceControl(covGrad = FALSE), "foceiControl")
    expect_false(.b$covGradDefault)
    expect_false(.foceiFastCtl(list(.b), foceiControl)$covGrad)
    .s <- .stieltjesControlAs(foceiControl(fast = TRUE), "stieltjesControl")
    expect_true(.s$covGradDefault)
    .i <- getValidNlmixrControl(foceiControl(fast = TRUE), "its")
    expect_true(isTRUE(.i$covGradDefault))
  })

  test_that("covGrad = TRUE on fast fits agrees with the finite-difference covariance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .ms <- .covGradModels()
    for (.n in names(.ms)) {
      # the stencil is the noisy side: it needs tight covariance solves to come within
      # 2% (theo's small eta.v variance is 37% off without them)
      .tol <- list(covSolveTol = 1e-12, covInnerTol = 1e-12)
      .off <- do.call(.covGradFit, c(list(.ms[[.n]], fast = TRUE, covGrad = FALSE), .tol))
      .on <- do.call(.covGradFit, c(list(.ms[[.n]], fast = TRUE), .tol))
      expect_false(isTRUE(.off$env$covRGrad), info = .n)
      expect_true(isTRUE(.on$env$covRGrad), info = .n)
      expect_equal(.on$objf, .off$objf, tolerance = 1e-8, info = .n)
      expect_equal(.on$covMethod, .off$covMethod, info = .n)
      expect_identical(dimnames(.on$cov), dimnames(.off$cov), info = .n)
      # the exact-gradient SEs against the objective's finite-difference stencil (the
      # stencil's own error is about 1%; the exact route moves less with the tolerance)
      expect_equal(sqrt(diag(.on$cov)), sqrt(diag(.off$cov)), tolerance = 2e-2, info = .n)
      # the sandwich and the full R and S, each against the stencil's
      expect_equal(.on$env$.fdFullS, .off$env$.fdFullS, tolerance = 5e-2, info = .n)
      expect_equal(.on$env$.fdFullR, .off$env$.fdFullR, tolerance = 5e-2, info = .n)
    }
  })

  test_that("covGrad R from predicted modes agrees with the analytic covariance (FOCEI, FOCE)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    for (.int in c(TRUE, FALSE)) {
      # default tolerances: the gradients run at the covariance step's tolerance
      .g <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covMethod = "r", interaction = .int)
      .a <- .covGradFit(.m, fast = TRUE, covMethod = "analytic", interaction = .int)
      expect_true(isTRUE(.g$env$covRGrad), info = .int)
      expect_identical(.g$env$covRGradModes, "predicted", info = .int)
      expect_equal(sqrt(diag(.g$cov)), sqrt(diag(.a$cov)), tolerance = 2e-3, info = .int)
    }
  })

  test_that("covGrad: the covariance store records that the exact gradient gave R", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    .on <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covMethod = "r")
    .off <- .covGradFit(.m, fast = TRUE, covGrad = FALSE, covMethod = "r")
    .full <- function(fit) fit$env$covStore[[1]]$full
    expect_true(isTRUE(.on$env$covRGrad))
    expect_true(isTRUE(.full(.on)$grad))
    expect_identical(.full(.on)$gradModes, "predicted")
    expect_false(isTRUE(.full(.off)$grad))
  })

  test_that("covGrad: the default serves fast = TRUE; FALSE is the stencil; fast = FALSE is unchanged", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    .def <- .covGradFit(.m, fast = TRUE)
    .tru <- .covGradFit(.m, fast = TRUE, covGrad = TRUE)
    .fls <- .covGradFit(.m, fast = TRUE, covGrad = FALSE)
    expect_true(isTRUE(.def$env$covRGrad))
    expect_false(isTRUE(.fls$env$covRGrad))
    expect_identical(.def$cov, .tru$cov)
    expect_identical(.def$objf, .fls$objf)
    # fast = FALSE: the default is FALSE and says nothing
    expect_no_message(.a <- .covGradFit(.m, fast = FALSE), message = "covGrad")
    .b <- .covGradFit(.m, fast = FALSE, covGrad = FALSE)
    expect_identical(.a$cov, .b$cov)
    expect_identical(.a$covMethod, .b$covMethod)
    expect_identical(.a$objf, .b$objf)
    # an explicit TRUE without the analytic gradient: one message, then the usual covariance
    expect_message(.on <- .covGradFit(.m, fast = FALSE, covGrad = TRUE), "covGrad: not used")
    expect_false(isTRUE(.on$env$covRGrad))
    expect_identical(.on$cov, .a$cov)
    expect_identical(.on$covMethod, .a$covMethod)
  })

  test_that("covGrad: the fits it does not cover fall back to the stencil, say so once", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    # covFull = FALSE: the theta-only stage is not covered
    expect_no_message(.th <- .covGradFit(.m, fast = TRUE, covFull = FALSE), message = "covGrad")
    expect_false(isTRUE(.th$env$covRGrad))
    expect_message(.th2 <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covFull = FALSE), "needs the full covariance")
    expect_identical(.th2$cov, .th$cov)
    # covMethod = "analytic" is its own covariance, not the finite-difference one
    expect_message(
      .an <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covMethod = "analytic"),
      "has its own covariance"
    )
    expect_false(isTRUE(.an$env$covRGrad))
    # a single subject is served too, and agrees with the stencil
    .d1 <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID == 1, ]
    .one <- list(model = .m$model, data = .d1)
    expect_no_message(.s0 <- .covGradFit(.one, fast = TRUE), message = "covGrad")
    .s1 <- .covGradFit(.one, fast = TRUE, covGrad = FALSE)
    expect_true(isTRUE(.s0$env$covRGrad))
    expect_false(isTRUE(.s1$env$covRGrad))
    expect_equal(sqrt(diag(.s0$cov)), sqrt(diag(.s1$cov)), tolerance = 2e-2)
  })

  test_that("covGrad: held ETAs decline; a covariance refit re-optimizes them and keeps it", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    .on <- .covGradFit(.m, fast = TRUE)
    expect_true(isTRUE(.on$env$covRGrad))
    # maxInnerIterations = 0 holds the ETAs: a conditional covariance, the stencil
    .held <- .covGradFit(.m, fast = TRUE, maxInnerIterations = 0L, etaMat = .fitEtaMat(.on))
    expect_false(isTRUE(.held$env$covRGrad))
    # a refit's legs get covMaxInnerIterations, so the exact gradient still serves
    .re <- .setCovRefit(.on)
    expect_true(isTRUE(.re$env$covRGrad))
    # the record of the modes goes with a stored R too
    expect_identical(.re$env$covRGradModes, "predicted")
  })

  test_that("covGrad: a prior and a penalty fall back to the stencil", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(
      exists("rxPriorBuildSpec", envir = asNamespace("rxode2"), inherits = FALSE),
      "rxode2 without the shared prior kernel (nlmixr2/rxode2#1270)"
    )
    .pri <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7
        prior(tcl) ~ dnorm(1, 0.05)
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .p <- list(model = .pri, data = nlmixr2data::theo_sd)
    .p0 <- .covGradFit(.p, fast = TRUE)
    .p1 <- .covGradFit(.p, fast = TRUE, covGrad = FALSE)
    expect_false(isTRUE(.p0$env$covRGrad))
    expect_identical(.p0$cov, .p1$cov)
    .m <- .covGradModels()$theo
    .ridge <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tcl", par = 50))
    .fitPen <- function(...) {
      suppressWarnings(nlmixr2(
        .m$model,
        .m$data,
        "focei",
        foceiControl(print = 0L, fast = TRUE, maxOuterIterations = 0L, ...),
        table = tableControl(cwres = FALSE, npde = FALSE),
        likPenalty = .ridge
      ))
    }
    .q1 <- .fitPen(covGrad = FALSE)
    expect_message(.q0 <- .fitPen(), "covGrad: not used")
    expect_message(.q2 <- .fitPen(covGrad = TRUE), "covGrad: not used")
    expect_false(isTRUE(.q0$env$covRGrad))
    expect_false(isTRUE(.q2$env$covRGrad))
    expect_equal(.q0$cov, .q1$cov, tolerance = 1e-12)
  })

  test_that("covGrad: the exact Laplace and AGQ (predicted modes) agree with the stencil", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    .tol <- list(covSolveTol = 1e-12, covInnerTol = 1e-12)
    .fit <- function(est, ctl, ...) {
      suppressWarnings(nlmixr(.m$model, .m$data, est, do.call(ctl, c(list(print = 0, fast = TRUE), .tol, list(...)))))
    }
    .cases <- list(
      laplace = list(est = "laplace", ctl = laplaceControl),
      agq = list(est = "agq", ctl = agqControl, nAGQ = 3L)
    )
    for (.n in names(.cases)) {
      .c <- .cases[[.n]]
      .extra <- .c[setdiff(names(.c), c("est", "ctl"))]
      .off <- do.call(.fit, c(list(.c$est, .c$ctl, covGrad = FALSE), .extra))
      .on <- do.call(.fit, c(list(.c$est, .c$ctl), .extra))
      expect_false(isTRUE(.off$env$covRGrad), info = .n)
      expect_true(isTRUE(.on$env$covRGrad), info = .n)
      expect_identical(.on$env$covRGradModes, "predicted", info = .n)
      expect_equal(.on$objf, .off$objf, tolerance = 1e-8, info = .n)
      # the same tolerances as the FOCEI comparison above: the stencil is the noisy side
      expect_equal(sqrt(diag(.on$cov)), sqrt(diag(.off$cov)), tolerance = 2e-2, info = .n)
      expect_equal(.on$env$.fdFullS, .off$env$.fdFullS, tolerance = 5e-2, info = .n)
      expect_equal(.on$env$.fdFullR, .off$env$.fdFullR, tolerance = 5e-2, info = .n)
    }
  })

  # a covariance step at a fit's estimates and modes
  .covGradAt <- function(f0, data, est, ctl, ...) {
    .ctl <- do.call(
      ctl,
      list(
        print = 0,
        fast = TRUE,
        maxOuterIterations = 0L,
        etaMat = .fitEtaMat(f0),
        calcTables = FALSE,
        ...
      )
    )
    suppressWarnings(nlmixr(f0$finalUi, data, est, .ctl))
  }

  test_that("covGrad R from predicted modes agrees with the analytic covariance (AGQ)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    .f0 <- suppressWarnings(nlmixr(
      .m$model,
      .m$data,
      "agq",
      agqControl(print = 0, fast = TRUE, nAGQ = 3L, covMethod = "", calcTables = FALSE)
    ))
    .a <- .covGradAt(.f0, .m$data, "agq", agqControl, nAGQ = 3L, covMethod = "analytic")
    expect_match(.a$covMethod, "^analytic")
    # default tolerances, on both ODE solvers
    for (.s in c("liblsoda", "dop853")) {
      .g <- .covGradAt(
        .f0,
        .m$data,
        "agq",
        agqControl,
        nAGQ = 3L,
        covMethod = "r",
        rxControl = rxode2::rxControl(method = .s)
      )
      expect_identical(.g$env$covRGradModes, "predicted", info = .s)
      expect_equal(sqrt(diag(.g$cov)), sqrt(diag(.a$cov)), tolerance = 1e-5, info = .s)
    }
  })

  test_that("covGrad R from predicted modes: an ll() fit moves neither with the solver nor its tolerance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # covMethod = "analytic" does not cover ll(): the reference is the same R from tight dop853 solves,
    # and the stencil
    .mod <- function() {
      ini({
        tka <- 0.46; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.4; eta.cl ~ 0.07; eta.v ~ 0.02
        add.sd <- 0.7
        nu <- fix(6)
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dt(nu)
      })
    }
    .d <- nlmixr2data::theo_sd
    .f0 <- suppressWarnings(nlmixr(
      .mod,
      .d,
      "laplace",
      laplaceControl(print = 0, fast = TRUE, covMethod = "", calcTables = FALSE)
    ))
    .g <- .covGradAt(.f0, .d, "laplace", laplaceControl, covMethod = "r")
    .t <- .covGradAt(
      .f0,
      .d,
      "laplace",
      laplaceControl,
      covMethod = "r",
      rxControl = rxode2::rxControl(method = "dop853", atol = 1e-11, rtol = 1e-11),
      covSolveTol = 1e-12
    )
    .s <- .covGradAt(
      .f0,
      .d,
      "laplace",
      laplaceControl,
      covMethod = "r",
      covGrad = FALSE,
      covSolveTol = 1e-12,
      covInnerTol = 1e-12
    )
    expect_identical(.g$env$covRGradModes, "predicted")
    expect_identical(.t$env$covRGradModes, "predicted")
    expect_equal(sqrt(diag(.g$cov)), sqrt(diag(.t$cov)), tolerance = 1e-5)
    expect_equal(sqrt(diag(.g$cov)), sqrt(diag(.s$cov)), tolerance = 1e-2)
  })

  test_that("covGrad: the Laplace adjoint gradient is read at the predicted modes", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    .m <- .covGradModels()$theo
    .f0 <- suppressWarnings(nlmixr(
      .m$model,
      .m$data,
      "laplace",
      laplaceControl(print = 0, fast = TRUE, covMethod = "", calcTables = FALSE)
    ))
    .f <- .covGradAt(.f0, .m$data, "laplace", laplaceControl, covMethod = "r")
    .a <- .covGradAt(.f0, .m$data, "laplace", laplaceControl, covMethod = "r", adjointGrad = TRUE)
    expect_identical(.a$env$covRGradModes, "predicted")
    # the adjoint served: two gradients per parameter and the one at the estimate
    expect_gte(as.integer(.a$env$nAdjSeeded), 2L * nrow(.a$cov) + 1L)
    expect_identical(as.integer(.f$env$nAdjSeeded), 0L)
    expect_equal(sqrt(diag(.a$cov)), sqrt(diag(.f$cov)), tolerance = 1e-4)
  })

  test_that("covGrad: an external likelihood contribution declines it, with a message", {
    skip_on_cran()
    # the exact gradient cannot carry a contributor's own theta dependence (as the analytic
    # outer gradient declines it, #1051): the covariance is the stencil's
    .old <- rxode2::getRxThreads()
    on.exit(rxode2::setRxThreads(.old), add = TRUE)
    rxode2::setRxThreads(1L) # the test contributor uses global accumulators
    on.exit(.Call("_nlmixr2est_removeTestContrib", PACKAGE = "nlmixr2est"), add = TRUE)
    .d <- data.frame(
      ID = rep(1:6, each = 3),
      TIME = rep(c(0.5, 1, 2), 6),
      DV = c(1.4, 1.5, 1.3, 1.7, 1.2, 1.6, 1.1, 1.9, 1.5, 1.3, 1.6, 1.4, 1.8, 1.2, 1.5, 1.0, 1.7, 1.4),
      EVID = 0L
    )
    .mod <- function() {
      ini({
        level <- 0.3
        etaLevel ~ 0.1
        error <- fix(0.2)
      })
      model({
        prediction <- exp(level + etaLevel)
        prediction ~ prop(error)
      })
    }
    .run <- function(cc, ...) {
      .Call("_nlmixr2est_registerTestContrib", PACKAGE = "nlmixr2est")
      on.exit(.Call("_nlmixr2est_removeTestContrib", PACKAGE = "nlmixr2est"), add = TRUE)
      .Call("_nlmixr2est_setTestContribAddLLf", cc, PACKAGE = "nlmixr2est")
      .ctl <- foceiControl(print = 0L, fast = TRUE, calcTables = FALSE, ...)
      suppressWarnings(nlmixr(.mod, .d, est = "focei", control = .ctl))
    }
    # an observer only (c = 0) changes nothing: the exact gradient serves
    expect_true(isTRUE(.run(0, covGrad = TRUE)$env$covRGrad))
    # a contribution that moves the objective: declined, with the message when asked for
    expect_message(.f <- .run(-0.5, covGrad = TRUE), "covGrad: not used")
    expect_false(isTRUE(.f$env$covRGrad))
    expect_message(.f0 <- .run(-0.5), "covGrad: not used")
    expect_false(isTRUE(.f0$env$covRGrad))
  })
})
