nmTest({
  # fast = FALSE: an ll() endpoint's inner Hessian comes from the second-order model, not from differences of
  # the inner gradient.  fit$env$nInnerSolves counts the solves of each ("hess2", "hessFd").
  .ctl <- function(...) {
    laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, ...)
  }
  .tight <- function(..., sigdig = 8) {
    .ctl(sigdig = sigdig, rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11), ...)
  }
  .expectHess2 <- function(fit) {
    expect_gt(fit$env$nInnerSolves[["hess2"]], 0L)
    expect_equal(fit$env$nInnerSolves[["hessFd"]], 0L)
  }
  .expectFd <- function(fit) {
    expect_equal(fit$env$nInnerSolves[["hess2"]], 0L)
    expect_gt(fit$env$nInnerSolves[["hessFd"]], 0L)
  }
  # Poisson counts, log rate linear in two etas: the mode and the Hessian are known in closed form
  .linMod <- function() {
    ini({
      t1 <- 0.4
      t2 <- 0.15
      eta1 ~ 0.3
      eta2 ~ 0.02
    })
    model({
      lam <- exp(t1 + eta1 + (t2 + eta2) * TIME)
      y ~ dpois(lam)
    })
  }
  .linData <- function() {
    rxode2::rxWithSeed(3, {
      do.call(
        rbind,
        lapply(1:8, function(i) {
          .lam <- exp(0.4 + rxode2::rxnorm(0, 0.5, n = 1) + (0.15 + rxode2::rxnorm(0, 0.14, n = 1)) * 1:6)
          data.frame(ID = i, TIME = 1:6, DV = vapply(.lam, function(l) rxode2::rxpois(l, n = 1), numeric(1)))
        })
      )
    })
  }
  # the Laplace objective of one subject, by Newton's method in R: -2 log of the marginal likelihood without the
  # log(2 * pi) of each observation, as the fit reports it
  .linRef <- function(d, lambda = 0) {
    .x <- cbind(1, d$TIME)
    .om <- c(0.3, 0.02)
    .pr <- 1 / .om + lambda # a penalty 0.5 * lambda * sum(eta^2) adds to the prior's precision
    .e <- c(0, 0)
    for (.i in 1:50) {
      .lam <- exp(drop(.x %*% (c(0.4, 0.15) + .e)))
      .h <- crossprod(.x, .lam * .x) + diag(.pr)
      .e <- .e + drop(solve(.h, crossprod(.x, d$DV - .lam) - .e * .pr))
    }
    .lam <- exp(drop(.x %*% (c(0.4, 0.15) + .e)))
    .h <- crossprod(.x, .lam * .x) + diag(.pr)
    -2 *
      sum(stats::dpois(d$DV, .lam, log = TRUE)) +
      sum(.e^2 * .pr) +
      sum(log(.om)) +
      as.numeric(determinant(.h)$modulus) -
      nrow(d) * log(2 * pi)
  }
  # one compartment, a count endpoint, etas on the clearance and the rate
  .odeMod <- function() {
    ini({
      tka <- 0.3
      tcl <- 1.2
      tv <- 3
      tb <- 0.2
      eta.cl ~ 0.2
      eta.b ~ 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      lam <- exp(tb + eta.b) * (1 + center / v)
      y ~ dpois(lam)
    })
  }
  .odeData <- function() {
    .t <- c(0.5, 1, 2, 4, 8, 12, 24)
    .d <- rbind(
      data.frame(ID = 1:6, TIME = 0, DV = 0, AMT = 320, EVID = 1L, CMT = 1L),
      data.frame(ID = rep(1:6, each = 7), TIME = rep(.t, 6), DV = 0, AMT = 0, EVID = 0L, CMT = 2L)
    )
    .d$DV[.d$EVID == 0L] <- rxode2::rxWithSeed(1, rxode2::rxpois(8, n = 42))
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }

  test_that("a count endpoint: the objective equals the closed-form Laplace value per subject", {
    skip_on_cran()
    .d <- .linData()
    .fit <- .nlmixr(.linMod, .d, "laplace", .ctl(sigdig = 8))
    .expectHess2(.fit)
    .ref <- vapply(split(.d, .d$ID), .linRef, numeric(1))
    expect_equal(.fit$etaObf$OBJI, unname(.ref), tolerance = 1e-8)
    # what the user asked for is what the fit reports
    expect_null(.fit$control$llHess2)
    expect_null(.fit$env$declines$innerHessian)
  })

  test_that("a count endpoint of an ODE model: the objective of fast = TRUE, for laplace and focei", {
    skip_on_cran()
    .d <- .odeData()
    .ref <- .nlmixr(.odeMod, .d, "laplace", .tight(fast = TRUE))
    .fit <- .nlmixr(.odeMod, .d, "laplace", .tight())
    .expectHess2(.fit)
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-8)
    .fit2 <- .nlmixr(
      .odeMod,
      .d,
      "focei",
      foceiControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
    )
    .expectHess2(.fit2)
    expect_equal(.fit2$objf, .ref$objf, tolerance = 1e-5)
  })

  test_that("a penalty on the etas is part of the exact inner Hessian", {
    skip_on_cran()
    .d <- .linData()
    .pen <- list(nlmixr2LikPenaltySpec("etaL2", par = c(5, 0), inObjf = TRUE))
    .ref <- sum(vapply(split(.d, .d$ID), .linRef, numeric(1), lambda = 5))
    # (fast = TRUE took this Hessian without the penalty)
    for (.fast in c(FALSE, TRUE)) {
      .fit <- .nlmixr(.linMod, .d, "laplace", .ctl(sigdig = 8, fast = .fast), likPenalty = .pen)
      .expectHess2(.fit)
      expect_equal(.fit$objf, .ref, tolerance = 1e-7)
    }
  })

  test_that("what the second-order model cannot serve keeps the finite difference, and says so", {
    skip_on_cran()
    .d <- .odeData()
    expect_message(
      .fit <- nlmixr2(
        .odeMod,
        .d,
        "agq",
        agqControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, nAGQ = 3)
      ),
      "inner Hessian by finite differences (nAGQ > 1)",
      fixed = TRUE
    )
    .expectFd(.fit)
    expect_equal(.fit$env$declines$innerHessian, "nAGQ > 1")
    .mod <- function() {
      ini({
        llam <- log(0.1)
        eta.lam ~ 0.3
      })
      model({
        haz <- exp(llam + eta.lam)
        ev ~ tte(haz)
      })
    }
    .d <- data.frame(id = rep(1:6, each = 3), time = rep(c(0, 4, 9), 6), dv = c(0, 1, 0, 0, 1, 1))
    expect_message(
      .fit <- nlmixr2(.mod, .d, "laplace", .ctl()),
      "inner Hessian by finite differences (a tte() endpoint)",
      fixed = TRUE
    )
    .expectFd(.fit)
  })

  test_that("options of the finite-difference inner Hessian keep that route", {
    skip_on_cran()
    .d <- .linData()
    for (.args in list(
      list(hessianMethod = "bfgs", innerOpt = "trust"),
      list(hessEtaStepMin = 0.5),
      list(optimHessType = "forward")
    )) {
      .fit <- .nlmixr(.linMod, .d, "laplace", do.call(.ctl, .args))
      .expectFd(.fit)
      expect_match(.fit$env$declines$innerHessian, paste(names(.args)[1], "was set"), fixed = TRUE)
    }
  })

  .expMod <- function(line) {
    .f <- function() {
      ini({
        tl <- -9.2
        eta.l ~ 0.3
      })
      model({
        lam <- exp(tl + eta.l)
      })
    }
    body(.f)[[3]][[2]][[3]] <- line
    .f
  }
  .expData <- function() {
    data.frame(
      ID = rep(1:6, each = 5),
      TIME = rep(1:5, 6),
      DV = rxode2::rxWithSeed(1, rxode2::rxexp(1e-4, n = 30))
    )
  }

  # rxode2 knows the second derivatives of the llik*() functions
  .hasLlik2 <- function() {
    .z <- "Derivative(llikExpDrate(x, r), r)"
    !grepl("llik", rxode2::rxFromSE(.z))
  }

  test_that("a hand-written llik*() at a small rate has the objective of the built-in endpoint", {
    .ll <- .expMod(quote(ll(ev) ~ llikExp(DV, lam)))
    .d <- .nlmixr(.expMod(quote(ev ~ dexp(lam))), .expData(), "laplace", .tight())
    .fit <- .nlmixr(.ll, .expData(), "laplace", .tight())
    if (!.hasLlik2()) {
      # with an rxode2 that writes them as a difference with a fixed step: no exact Hessian, no silent error (2.1 here)
      .expectFd(.fit)
      expect_match(.fit$env$declines$innerHessian, "no second derivatives")
      expect_equal(.fit$objf, .d$objf, tolerance = 1e-5)
      skip("rxode2 without second derivatives of llik*()")
    }
    .expectHess2(.fit)
    expect_equal(.fit$objf, .d$objf, tolerance = 1e-8)
    .fit <- .nlmixr(.ll, .expData(), "laplace", .tight(fast = TRUE))
    .expectHess2(.fit)
    expect_equal(.fit$objf, .d$objf, tolerance = 1e-8)
  })

  test_that("the size of a hand-written negative binomial has the analytic outer gradient", {
    skip_on_cran()
    .z <- "Derivative(llikNbinomMu(x, s, m), s, s, s)"
    skip_if(
      inherits(try(rxode2::rxFromSE("tetragamma(x)"), silent = TRUE), "try-error") ||
        !grepl("tetragamma", rxode2::rxFromSE(.z)),
      "rxode2 without the size derivatives of llikNbinomMu()"
    )
    .mu <- function() {
      ini({
        ts <- 0.7
        tm <- 1.4
        es ~ 0.5
        em ~ 0.2
      })
      model({
        sz <- exp(ts + es)
        mu <- exp(tm + em)
        ll(ev) ~ llikNbinomMu(DV, sz, mu)
      })
    }
    .prob <- function() {
      ini({
        ts <- 0.7
        tm <- -0.7
        es ~ 0.5
        em ~ 0.2
      })
      model({
        sz <- exp(ts + es)
        p <- expit(tm + em)
        ll(ev) ~ llikNbinom(DV, sz, p)
      })
    }
    .d <- rxode2::rxWithSeed(2, {
      .es <- stats::rnorm(8, 0, 0.7)
      .em <- stats::rnorm(8, 0, 0.4)
      data.frame(
        ID = rep(1:8, each = 8),
        TIME = rep(1:8, 8),
        DV = as.vector(vapply(
          1:8,
          function(i) as.double(stats::rnbinom(8, size = 2 * exp(.es[i]), mu = 4 * exp(.em[i]))),
          numeric(8)
        ))
      )
    })
    for (.m in list(.mu, .prob)) {
      .fit <- .nlmixr(.m, .d, "laplace", .tight(fast = TRUE))
      .g <- nlmixr2ObjGrad(.fit)$gradient # stops when the analytic gradient declines
      for (.n in c("ts", "tm")) {
        .o <- function(k) {
          .th <- .fit$ui$theta[.n] + k * 1e-3
          nlmixr2ObjGrad(.fit, theta = .th)$objective
        }
        expect_equal(.g[[.n]], (8 * (.o(1) - .o(-1)) - (.o(2) - .o(-2))) / 0.012, tolerance = 1e-6)
      }
    }
  })

  test_that("a second derivative rxode2 does not know keeps the finite differences and says so", {
    # gammapDera() has no registered derivative in its first argument; gammap() is d(first) = gammapDera()
    .f <- .expMod(quote(ll(ev) ~ llikExp(DV, lam * (1 + gammap(1 + lam, 0.5)))))
    .fit <- .nlmixr(.f, .expData(), "laplace", .tight(fast = FALSE))
    .expectFd(.fit)
    expect_match(.fit$env$declines$innerHessian, "no second derivatives")
  })

  test_that("a second derivative rxode2 does not know in a differential equation declines too", {
    .f <- function() {
      ini({
        tk <- -1
        eta.k ~ 0.2
      })
      model({
        k <- exp(tk + eta.k)
        A(0) <- 5
        d / dt(A) <- -k * (1 + gammap(1 + k, 0.5)) * A
        y ~ dpois(A)
      })
    }
    .d <- .linData()
    for (.fast in c(FALSE, TRUE)) {
      .fit <- .nlmixr(.f, .d, "laplace", .ctl(fast = .fast))
      .expectFd(.fit)
      expect_match(.fit$env$declines$innerHessian, "no second derivatives")
    }
  })

  # x / (1e-5 + x) as a C function: its first derivative is registered, its second is not
  .withSat <- function(code) {
    rxode2::rxFun("satHess2", "x", "double satHess2(double x) { return x/(1e-5+x); }")
    rxode2::rxFun("satHess2D", "x", "double satHess2D(double x) { return 1e-5/((1e-5+x)*(1e-5+x)); }")
    suppressWarnings(rxode2::rxD("satHess2", list(function(x) paste0("satHess2D(", x, ")"))))
    on.exit({
      rxode2::rxRmFun("satHess2")
      rxode2::rxRmFun("satHess2D")
    })
    force(code)
  }
  .satMod <- function(lines, end) {
    .f <- function() {
      ini({
        tk <- -11.5
        e ~ 0.5
      })
      model({
        a <- exp(tk + e)
        d / dt(A) <- -0.3 * A
      })
    }
    body(.f)[[3]][[2]] <- as.call(c(as.list(body(.f)[[3]][[2]]), lines, end))
    .f
  }
  .satData <- function(rate = 0) {
    .one <- data.frame(
      TIME = c(0, 1, 2, 4, 8),
      DV = c(NA, 9, 7, 3, 1),
      AMT = c(10, 0, 0, 0, 0),
      EVID = c(1, 0, 0, 0, 0)
    )
    .one$RATE <- c(rate, 0, 0, 0, 0)
    do.call(rbind, lapply(1:4, function(i) cbind(ID = i, .one)))
  }

  test_that("a second derivative rxode2 does not know in a dosing modifier declines", {
    skip_on_cran()
    # the built-in endpoint: a hand-written llikPois() has exact second derivatives only with nlmixr2/rxode2#2931
    .end <- list(quote(lam <- A + 0.1), quote(y ~ dpois(lam)))
    .cases <- list(
      list(quote(f(A) <- 2 * satHess2(a)), 0),
      list(quote(alag(A) <- satHess2(a)), 0),
      list(quote(rate(A) <- 5 * satHess2(a)), -1),
      list(quote(dur(A) <- 3 * satHess2(a)), -2)
    )
    .withSat({
      for (.c in .cases) {
        # the same model with the function written out has every derivative
        .out <- eval(substitute(substitute(e, list(satHess2 = quote(satOut))), list(e = .c[[1]])))
        .out <- str2lang(gsub("satOut(a)", "(a / (1e-5 + a))", deparse1(.out), fixed = TRUE))
        .fit <- .nlmixr(.satMod(.c[[1]], .end), .satData(.c[[2]]), "laplace", .tight())
        .ref <- .nlmixr(.satMod(.out, .end), .satData(.c[[2]]), "laplace", .tight())
        .info <- deparse1(.c[[1]])
        .expectFd(.fit)
        .expectHess2(.ref)
        expect_match(.fit$env$declines$innerHessian, "no second derivatives", info = .info)
        expect_null(.ref$env$declines$innerHessian, info = .info)
        expect_equal(.fit$objf, .ref$objf, tolerance = 1e-5, info = .info)
      }
    })
  })

  test_that("the default Laplace route of a Gaussian endpoint declines too", {
    skip_on_cran()
    .mod <- function(line) {
      .f <- function() {
        ini({
          tk <- -11.5
          s <- 1
          e ~ 0.5
        })
        model({
          a <- exp(tk + e)
          k <- 0.3
          d / dt(A) <- -k * A
          cp <- A
          cp ~ add(s)
        })
      }
      .m <- as.list(body(.f)[[3]][[2]])
      body(.f)[[3]][[2]] <- as.call(append(.m, line, after = 3L))
      .f
    }
    .cases <- list(
      list(quote(f(A) <- 2 * satHess2(a)), quote(f(A) <- 2 * a / (1e-5 + a))),
      list(
        list(quote(mtime(mt) <- 1.3 + 3 * satHess2(a)), quote(if (t >= mt) k <- 0.6)),
        list(quote(mtime(mt) <- 1.3 + 3 * a / (1e-5 + a)), quote(if (t >= mt) k <- 0.6))
      )
    )
    .withSat({
      for (.c in .cases) {
        .fit <- .nlmixr(.mod(.c[[1]]), .satData(), "laplace", .tight())
        .ref <- .nlmixr(.mod(.c[[2]]), .satData(), "laplace", .tight())
        expect_match(.fit$env$declines$innerHessian, "no second derivatives")
        expect_null(.ref$env$declines$innerHessian)
        # the fixed step gave 13.4136 for 13.4556 in the first case, 11.3268 for 11.1882 in the second
        expect_equal(.fit$objf, .ref$objf, tolerance = 1e-5)
      }
    })
  })

  test_that("a second fit from the cached models says again why it has no exact Hessian", {
    skip_on_cran()
    .f <- .expMod(quote(ll(ev) ~ llikExp(DV, lam * (1 + gammap(1 + lam, 0.5)))))
    for (.i in 1:2) {
      expect_message(
        .fit <- suppressWarnings(nlmixr2(.f, .expData(), "laplace", .tight())),
        "inner Hessian by finite differences (no second derivatives",
        fixed = TRUE
      )
      expect_match(.fit$env$declines$innerHessian, "no second derivatives")
    }
  })

  test_that("the fixed-step difference is found whatever the number options are", {
    for (.o in list(list(), list(OutDec = ","), list(scipen = 100), list(digits = 3))) {
      withr::with_options(.o, {
        expect_true(.foceiHasFixedStep(c("a=1", "b=(f(x+6.05545445239334e-06)-f(x))/6.05545445239334e-06")))
        # as rxFromSE() writes it under scipen
        expect_true(.foceiHasFixedStep("b=(f(x+0.00000605545445239334)-f(x))/0.00000605545445239334"))
        expect_false(.foceiHasFixedStep("b=6.1e-06*x"))
      })
    }
  })
})
