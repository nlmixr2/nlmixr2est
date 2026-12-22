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
    for (.args in list(list(hessianMethod = "bfgs", innerOpt = "trust"), list(hessEtaStepMin = 0.5))) {
      .fit <- .nlmixr(.linMod, .d, "laplace", do.call(.ctl, .args))
      .expectFd(.fit)
      expect_match(.fit$env$declines$innerHessian, paste(names(.args)[1], "was set"), fixed = TRUE)
    }
  })
})
