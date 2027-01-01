# Thetas that the data cannot tell apart get no covariance (#2663, #2664)
nmTest({
  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- 0.1
      eta.ka ~ 0.09
      eta.cl ~ 0.09
      eta.v ~ 0.09
      eta.f ~ 0.09
      prop.sd <- 0.15
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      fdepot <- exp(tf + eta.f)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      f(depot) <- fdepot
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  # a correlation that shares a theta
  .ar <- function() {
    ini({
      tka <- 0.45
      tcl <- 0.5
      tv <- 3.45
      eta.cl ~ 0.1
      add.sd <- 0.7
      tcor <- 0.5
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl) * exp(tcor)
      v <- exp(tv)
      corv <- expit(tcor)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + ar(corv)
    })
  }
  # thetas that multiply
  .mult <- function() {
    ini({
      tka <- 0.45
      tcl <- c(0, 2.7)
      tv <- c(0, 31.5)
      tf <- c(0, 1.1)
      eta.ka ~ 0.09
      eta.cl ~ 0.09
      eta.v ~ 0.09
      prop.sd <- 0.15
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- tcl * exp(eta.cl)
      v <- tv * exp(eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      f(depot) <- tf
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  .data <- function(model, ...) {
    d <- rxode2::et(amt = 100, ii = 24, addl = 1, ...)
    d <- rxode2::et(d, c(0.5, 1, 2, 4, 6, 8, 12, 24, 36, 48))
    d <- as.data.frame(rxode2::et(d, id = 1:12))
    d$DV <- NA_real_
    s <- rxode2::rxWithSeed(7, rxode2::rxSolve(model, d, addDosing = FALSE, returnType = "data.frame"))
    d$DV[d$evid %in% 0] <- s$sim
    d
  }
  .fit <- function(model, data, est = "focei", control = NULL, ..., penalty = NULL) {
    if (is.null(control)) {
      .ctl <- switch(
        est,
        foce = foceControl,
        mfocei = mfoceiControl,
        laplace = laplaceControl,
        agq = agqControl,
        foceiControl
      )
      control <- .ctl(print = 0L, calcTables = FALSE, ...)
    }
    suppressWarnings(suppressMessages(
      if (is.null(penalty)) {
        nlmixr2(model, data, est, control)
      } else {
        nlmixr2(model, data, est, control, likPenalty = penalty)
      }
    ))
  }
  .said <- "no covariance: tcl, tf, tv collinear"
  .expectNone <- function(f, info = NULL) {
    expect_null(f$cov, info = info)
    expect_true(.said %in% f$runInfo, info = info)
  }
  # the model reads as if the thetas scaled together, the objective says they do not
  .expectKept <- function(f) {
    .ini <- f$ui$iniDf
    .vars <- .ini$ntheta[!is.na(.ini$ntheta) & !.ini$fix]
    expect_gt(length(.scaleUnidentified(f$ui, getData(f), .vars)), 0)
    expect_null(f$env$covUnidentified)
    expect_true(is.matrix(f$cov))
  }

  test_that("thetas that only scale together get no standard errors", {
    d <- .data(.m)
    for (on in c(FALSE, TRUE)) {
      .expectNone(.covSite(".foceiCovUnidentifiedWarn", .fit(.m, d, sensScale = on)), on)
    }
    for (est in c("foce", "laplace", "agq")) {
      .expectNone(.fit(.m, d, est = est), est)
    }
    .expectNone(.fit(.mult, .data(.mult)), "multiply")
    .expectNone(.fit(.m, d, est = "mfocei"), "mfocei")
    .expectNone(.fit(.m, .data(.m, dur = 2)), "duration")
  })

  test_that("the verdict is local to the fit", {
    d <- .data(.m)
    f <- .fit(.m, d)
    .expectNone(f)
    expect_false(exists(".covScaleFind", envir = f$env))
    # the control of the fit still asks for a covariance
    f2 <- .fit(suppressMessages(rxode2::ini(.m, tf <- fix(0.1))), d, control = f$control)
    expect_true(is.matrix(f2$cov))
    # a parameter that the covariance holds is as good as a fixed one
    f3 <- .fit(.m, d, covMethod = "r", covFull = FALSE, skipCov = c(FALSE, FALSE, FALSE, TRUE, FALSE))
    expect_true(is.matrix(f3$cov))
  })

  test_that("a prior or a penalty on one of them keeps the covariance", {
    d <- .data(.m)
    .expectKept(.fit(suppressMessages(rxode2::ini(.m, prior(tv) ~ dnorm(3.45, 0.5))), d))
    .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tf", par = 50, inObjf = TRUE))
    .expectKept(.fit(.m, d, penalty = .pen))
  })

  test_that("a model that only looks as if it scaled keeps its covariance", {
    d <- nlmixr2data::theo_sd
    .lag <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        # (read without c0 itself, whose definition would show that v is a scale)
        cp <- lag(c0)
        cp ~ add(add.sd)
      })
    }
    .matExp <- function() {
      ini({
        tka <- 0.45
        tcl <- 1.0
        tv <- 3.45
        eta.ka ~ 0.09
        add.sd <- 0.7
      })
      model({
        matExp()
        k_depot_central <- exp(tka + eta.ka)
        k_central_output <- exp(tcl) / exp(tv)
        cp <- central / exp(tv)
        cp ~ add(add.sd)
      })
    }
    # evid = 6 multiplies the amount by f * amt
    .iv <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tf <- 0.1
        eta.cl ~ 0.09
        eta.v ~ 0.09
        prop.sd <- 0.15
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(center) <- -cl / v * center
        f(center) <- exp(tf)
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .d6 <- rxode2::et(amt = 100)
    .d6 <- rxode2::et(.d6, amt = 2, evid = 6, time = 24)
    .d6 <- as.data.frame(rxode2::et(rxode2::et(.d6, c(0.5, 1, 2, 4, 8, 12, 24, 36, 48)), id = 1:12))
    .d6$DV <- NA_real_
    .d6$DV[.d6$evid == 0] <-
      rxode2::rxWithSeed(7, rxode2::rxSolve(.iv, .d6, addDosing = FALSE, returnType = "data.frame"))$sim
    .expectKept(.fit(.lag, d))
    .expectKept(.fit(.matExp, d))
    .expectKept(.fit(.iv, .d6))
  })

  test_that("an ar() correlation that shares a theta identifies it", {
    .expectKept(.fit(.ar, nlmixr2data::theo_sd))
  })

  # everything a fit reports that the test evaluations could move
  .left <- function(f) {
    list(f$cov, f$covMethod, f$objf, f$theta, f$env$nInnerSolves, f$env$nConditionalInnerHessian, f$runInfo)
  }
  .without <- function(expr) {
    testthat::local_mocked_bindings(.scaleUnidentified = function(ui, data, vars) list(), .package = "nlmixr2est")
    expr
  }

  test_that("the test evaluations leave no trace", {
    .s <- function() {
      .fit(
        .ar,
        nlmixr2data::theo_sd,
        covMethod = "s",
        covFull = FALSE,
        gillKcov = 0,
        covDerivMethod = "forward",
        maxInnerIterations = 3
      )
    }
    expect_identical(.left(.s()), .without(.left(.s())))
  })

  test_that("the warnings of a fit do not count the test evaluations", {
    # one subject's Hessian is indefinite 10% away from the estimates, not at them
    .cauchy <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        e.cl ~ 0.1
        e.v ~ 0.1
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + e.cl)
        v <- exp(tv + e.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dcauchy()
      })
    }
    f <- .fit(.cauchy, nlmixr2data::theo_sd, est = "laplace", maxOuterIterations = 0L, covMethod = "r")
    expect_true(is.matrix(f$cov))
    expect_false(any(grepl("individual Hessian at solution", f$runInfo)))
  })

  test_that("a test evaluation that fails says nothing, an interrupt stays one", {
    # 10% along the direction the solution ends before the last observation
    .blow <- function() {
      ini({
        tf <- 0.0953
        tv <- 0.0953
        add.sd <- 0.1
      })
      model({
        v <- exp(tv)
        d/dt(center) <- center^2 / v
        f(center) <- exp(tf)
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    d <- rxode2::et(rxode2::et(amt = 1), amt = 1, evid = 6, time = 0.1)
    d <- as.data.frame(rxode2::et(rxode2::et(d, c(0.3, 0.6, 0.88)), id = 1:6))
    d$DV <- NA_real_
    d$DV[d$evid == 0] <- rep(c(1.4, 2.5, 20), 6) + rep(c(-0.1, 0, 0.1), each = 6)
    .b <- function() .fit(.blow, d, maxOuterIterations = 0, covMethod = "r")
    expect_identical(.left(.b()), .without(.left(.b())))
    testthat::local_mocked_bindings(.scaleUnidentified = function(ui, data, vars) NULL, .package = "nlmixr2est")
    .got <- tryCatch(.fit(.m, .data(.m)), interrupt = function(e) "interrupt")
    expect_identical(.got, "interrupt")
  })

  test_that("a probe that moves no theta is no evidence", {
    .zero <- function() {
      ini({
        xa <- 0
        xb <- 0
        add.sd <- 0.7
        eta.v ~ 0.1
        prior(xa) ~ dnorm(0, 0.1)
        prior(xb) ~ dnorm(0, 0.1)
      })
      model({
        v <- 30 * exp(eta.v)
        d/dt(center) <- -0.1 * center
        cp <- center / v + xa * xb
        cp ~ add(add.sd)
      })
    }
    .expectKept(.fit(.zero, nlmixr2data::theo_sd, est = "foce", maxOuterIterations = 0, covMethod = "r"))
  })

  test_that("a prior on a shared theta leaves the other two unidentified", {
    .three <- function() {
      ini({
        ta <- -1
        tb <- -1
        tc <- -0.5
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
        prior(tc) ~ dnorm(-0.5, 0.5)
      })
      model({
        ke <- exp(ta + eta.cl) * exp(tb) * exp(tc)
        d/dt(center) <- -ke * center
        cp <- center / exp(tv)
        cp ~ add(add.sd)
      })
    }
    f <- .fit(.three, nlmixr2data::theo_sd, maxOuterIterations = 0, covMethod = "r")
    expect_null(f$cov)
    expect_identical(f$env$covUnidentified, c("ta", "tb"))
  })

  test_that("a theta that moves nothing is held out of the covariance", {
    .flat <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tmt <- log(2.5)
        tu <- 0.5
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + tu * FLAG)
        v <- exp(tv)
        mtime(t1) <- exp(tmt)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    d <- nlmixr2data::theo_sd
    d$FLAG <- 0
    .fixed <- suppressMessages(rxode2::ini(rxode2::rxode2(.flat), tmt <- fix(log(2.5)), tu <- fix(0.5)))
    for (.m in c("r", "analytic")) {
      f <- .covSite(".foceiCovFlatWarn", .fit(.flat, d, maxOuterIterations = 0, covMethod = .m))
      g <- .fit(.fixed, d, maxOuterIterations = 0, covMethod = .m)
      expect_true("no standard error: tmt, tu do not change the objective" %in% f$runInfo)
      expect_equal(unname(f$parFixedDf$SE), unname(g$parFixedDf$SE), tolerance = 1e-6)
      expect_equal(f$cov, g$cov, tolerance = 1e-6)
      expect_true(all(is.na(f$parFixedDf[c("tmt", "tu"), "SE"])))
    }
    # a mu-referenced fit takes its covariance from a second fit, and says so too
    f <- .fit(.flat, d, est = "mfocei", maxOuterIterations = 0, covMethod = "r")
    expect_true("no standard error: tmt, tu do not change the objective" %in% f$runInfo)
    expect_true(all(is.na(f$parFixedDf[c("tmt", "tu"), "SE"])))
    # thetas that start at 0 and do act keep their standard errors
    d$FLAG <- as.numeric(d$ID <= 2)
    .acts <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tu <- 0
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + tu * FLAG)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    f <- .fit(.acts, d, maxOuterIterations = 0, covMethod = "r")
    expect_false(anyNA(f$parFixedDf$SE))
    expect_null(f$env$.covFlat)
  })

  test_that("an effect in large units is not one that moves nothing", {
    # a step of 0.1 changes the objective by 5e-5, the standard error is 20
    .units <- function() {
      ini({
        tbase <- 1250
        teff <- 0
        add.sd <- 100
      })
      model({
        y <- tbase + teff * TRT
        y ~ add(add.sd)
      })
    }
    d <- data.frame(ID = rep(1:20, each = 5), TIME = rep(1:5, 20))
    d$TRT <- as.numeric(d$ID > 10)
    .e <- sin(seq_len(100) * 1.7)
    .e <- .e - ave(.e, d$TRT)
    d$DV <- 1250 + 100 * .e / sqrt(mean(.e^2))
    f <- .fit(.units, d, maxOuterIterations = 0, covMethod = "r")
    expect_null(f$env$.covFlat)
    expect_equal(unname(sqrt(diag(f$cov))[c("tbase", "teff")]), c(100 / sqrt(50), 20), tolerance = 0.01)
  })

  test_that("a switch far from the estimate does not count, and only thetas that act together are kept", {
    .far <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tsw <- 100
        xa <- 0
        xb <- 0
        xc <- 0
        add.sd <- 0.7
        eta.v ~ 0.1
      })
      model({
        k <- exp(tcl - tv) * (1 + (TIME > tsw))
        v <- exp(tv + eta.v)
        d/dt(center) <- -k * center
        cp <- center / v + xa * (xb - xc)
        cp ~ add(add.sd)
      })
    }
    f <- .fit(.far, nlmixr2data::theo_sd, est = "foce", maxOuterIterations = 0, covMethod = "r")
    expect_identical(as.character(f$env$.covFlat), "tsw")
  })

  test_that("a test evaluation that fails does not loosen the next ones", {
    # a large step of km makes the metabolite, which nothing reads, grow without limit
    .met <- function() {
      ini({
        km <- 0.2
        tcl <- 1
        tv <- 3.45
        tmt <- log(2.5)
        add.sd <- 0.7
        eta.v ~ 0.1
      })
      model({
        v <- exp(tv + eta.v)
        mtime(t1) <- exp(tmt)
        d/dt(center) <- -exp(tcl) / v * center
        d/dt(met) <- exp(tcl) / v * center - km * met
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    f <- .fit(.met, nlmixr2data::theo_sd, maxOuterIterations = 0, covMethod = "r")
    expect_identical(as.character(f$env$.covFlat), c("km", "tmt"))
    expect_true(is.matrix(f$cov))
  })

  test_that("a flat theta beside a scale relation: no covariance", {
    .m <- function() {
      ini({
        ta <- -1
        tb <- -1
        tu <- 0.5
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ke <- exp(ta + eta.cl + 0 * tu) * exp(tb)
        d/dt(center) <- -ke * center
        cp <- center / exp(tv)
        cp ~ add(add.sd)
      })
    }
    f <- .fit(.m, nlmixr2data::theo_sd, maxOuterIterations = 0, covMethod = "r")
    expect_null(f$cov)
    expect_identical(f$env$covUnidentified, c("ta", "tb"))
  })
})
