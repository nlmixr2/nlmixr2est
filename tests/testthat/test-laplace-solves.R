nmTest({
  # Poisson counts, one eta per subject
  .poisData <- function(n) {
    rxode2::rxWithSeed(7, {
      do.call(
        rbind,
        lapply(seq_len(n), function(i) {
          .lam <- exp(0.5 + 0.1 * (1:6) + rxode2::rxnorm(0, 0.5, n = 1))
          data.frame(ID = i, TIME = 1:6, DV = vapply(.lam, function(l) rxode2::rxpois(l, n = 1), numeric(1)))
        })
      )
    })
  }

  # -2 log-likelihood by Laplace of exp(t1 + t2 * t3 * TIME + eta1), each mode solved exactly; p = (t1, t2, t3, var(eta1))
  .poisLaplace <- function(d, p) {
    sum(vapply(
      split(d, d$ID),
      function(s) {
        .b <- p[1] + p[2] * p[3] * s$TIME
        .e <- 0
        for (i in 1:50) {
          .l <- exp(.b + .e)
          .e <- .e + (sum(s$DV - .l) - .e / p[4]) / (sum(.l) + 1 / p[4])
        }
        .l <- exp(.b + .e)
        -2 * sum(stats::dpois(s$DV, .l, log = TRUE)) + .e^2 / p[4] + log(p[4]) + log(sum(.l) + 1 / p[4])
      },
      numeric(1)
    ))
  }

  test_that("a Laplace fit solves no eta = 0 model and seeds the inner optimizer once per subject", {
    skip_on_cran()
    .n <- 20L
    .d <- .poisData(.n)
    .mod <- function() {
      ini({
        t1 <- 0.3
        t2 <- 0.05
        eta1 ~ 0.3
      })
      model({
        lam <- exp(t1 + t2 * TIME + eta1)
        y ~ dpois(lam)
      })
    }
    .fit <- .nlmixr(
      .mod,
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 5L)
    )
    .s <- .fit$env$nInnerSolves
    expect_true(!is.null(.s))
    # a fit takes dozens of evaluations: before, each cost one eta = 0 solve and one seed solve per subject
    expect_lte(.s[["eta0"]], .n)
    # a kept Hessian seeds only a derivative leg or a repeated evaluation (same theta), not a line search's move
    expect_lte(.s[["seed"]], 6L * .n)
    expect_gt(.s[["inner"]], .n)
  })

  test_that("the covariance step seeds its legs from the base Hessian: no fresh seed Hessian, one Hessian per evaluation", {
    skip_on_cran()
    .n <- 20L
    .d <- .poisData(.n)
    .mod <- function() {
      ini({
        t1 <- 0.3
        t2 <- 0.05
        eta1 ~ 0.3
      })
      model({
        lam <- exp(t1 + t2 * TIME + eta1)
        y ~ dpois(lam)
      })
    }
    .fit <- .nlmixr(
      .mod,
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "r", calcTables = FALSE, maxOuterIterations = 0L)
    )
    .s <- .fit$env$nInnerSolves
    # before: every leg of the covariance step computed its own seed Hessian (a start solve and a
    # finite-difference Hessian, 2 solves per eta), about 1000 start solves for these 20 subjects
    # a kept Hessian seeds only a derivative leg or a repeated evaluation (same theta), not a line search's move
    expect_lte(.s[["seed"]], 6L * .n)
    # a central difference of the eta gradient costs 2 solves per eta (here 1 eta): the number of Hessians
    # is the evaluations of the covariance step (about 42 per subject), not twice that (about 76 before)
    .nHess <- .s[["hessFd"]] / 2
    expect_lte(.nHess, 50L * .n)
  })

  test_that("the covariance step's R keeps a non-identifiable direction singular at the default tolerance", {
    skip_on_cran()
    .n <- 20L
    .d <- .poisData(.n)
    # t2 and t3 only enter as their product: the full R (thetas, then the eta variance) is singular along (0, t2, -t3, 0) at the optimum
    .mod <- function() {
      ini({
        t1 <- 0.5
        t2 <- 0.1
        t3 <- 1
        eta1 ~ 0.25
      })
      model({
        lam <- exp(t1 + t2 * t3 * TIME + eta1)
        y ~ dpois(lam)
      })
    }
    .opt <- .nlmixr(.mod, .d, "laplace", laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, sigdig = 7))
    .th <- .opt$theta
    .base <- rxode2::ini(.mod, t1 = .th[["t1"]], t2 = .th[["t2"]], t3 = .th[["t3"]], eta1 ~ .opt$omega[1, 1])
    .fit <- .nlmixr(
      .base,
      .d,
      "laplace",
      # steps 10 times smaller than the Gill default: there the mixed stencil's O(h^2)
      # truncation along this direction is about 2e-4, as large as an unpolished leg error
      laplaceControl(
        print = 0L,
        covMethod = "r",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        sigdig = 3,
        gillRtol = 1.5e-10
      )
    )
    .R <- .fit$env$.fdFullR
    .v <- c(0, .th[["t2"]], -.th[["t3"]], 0)
    .v <- .v / sqrt(sum(.v^2))
    # what the stencil itself leaves along .v (its O(h^2) truncation), from Laplace objectives at exact modes
    .p <- c(.th[["t1"]], .th[["t2"]], .th[["t3"]], .opt$omega[1, 1])
    .h <- .fit$env$.fdFullH
    .f <- function(d2, d3) .poisLaplace(.d, .p + c(0, d2 * .h[2], d3 * .h[3], 0))
    .d2 <- function(i) (.f(i == 2, i == 3) - 2 * .f(0, 0) + .f(-(i == 2), -(i == 3))) / .h[i]^2
    .mix <- (.f(1, 1) - .f(1, -1) - .f(-1, 1) + .f(-1, -1)) / (4 * .h[2] * .h[3])
    .trunc <- drop(crossprod(.v[2:3], matrix(c(.d2(2), .mix, .mix, .d2(3)), 2) / 2) %*% .v[2:3])
    # a derivative leg whose inner mode keeps an error of its own moves this by about 7e-5
    # (an eigenvalue of R of about 1000 at the other end); the polished legs by less than 1e-6
    expect_lt(abs(drop(crossprod(.v, .R %*% .v)) - .trunc), 1e-5)
  })

  # two etas, one compartment with an ODE, additive + proportional error
  .pkData <- function() {
    .t <- c(0.5, 1, 2, 4, 8, 12)
    rxode2::rxWithSeed(11, {
      do.call(
        rbind,
        lapply(1:8, function(i) {
          .f <- 10 * exp(rxode2::rxnorm(0, 0.3, n = 1)) * exp(-0.2 * exp(rxode2::rxnorm(0, 0.3, n = 1)) * .t)
          .dv <- .f * (1 + 0.1 * rxode2::rxnorm(n = 6)) + 0.1 * rxode2::rxnorm(n = 6)
          rbind(
            data.frame(ID = i, TIME = 0, DV = NA, AMT = 100, EVID = 1),
            data.frame(ID = i, TIME = .t, DV = .dv, AMT = 0, EVID = 0)
          )
        })
      )
    })
  }
  .pkMod <- function() {
    ini({
      tv <- log(10)
      tk <- log(0.2)
      eta.v ~ 0.1
      eta.k ~ 0.1
      add.sd <- 0.2
      prop.sd <- 0.15
    })
    model({
      v <- exp(tv + eta.v)
      k <- exp(tk + eta.k)
      d / dt(center) <- -k * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }

  test_that("Gaussian endpoints: one second-order solve per Hessian, the same objective as + dnorm()", {
    skip_on_cran()
    .d <- .pkData()
    .ctl <- laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, sigdig = 7)
    .dnorm <- rxode2::model(.pkMod, cp ~ add(add.sd) + prop(prop.sd) + dnorm())
    .fit <- .nlmixr(.pkMod, .d, "laplace", .ctl)
    .ref <- .nlmixr(.dnorm, .d, "laplace", .ctl)
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
    expect_equal(.fit$eta, .ref$eta, tolerance = 1e-4)
    expect_equal(.fit$env$ofvType, "laplace")
    expect_gt(.fit$env$nInnerSolves[["hess2"]], 0L)
    expect_equal(.fit$env$nInnerSolves[["hessFd"]], 0L)
    expect_gt(.ref$env$nInnerSolves[["hessFd"]], 0L)
    # what the user asked for is what the fit reports
    expect_identical(.fit$laplaceControl$detHessian, "focei")
  })

  test_that("an all-fixed default Laplace fit keeps the interaction its conditional Hessian needs", {
    skip_on_cran()
    .d <- .pkData()
    .ctl <- laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, sigdig = 7)
    .fixed <- rxode2::ini(
      .pkMod,
      tv = fix(log(10)),
      tk = fix(log(0.2)),
      add.sd = fix(0.2),
      prop.sd = fix(0.15),
      eta.v ~ fix(0.1),
      eta.k ~ fix(0.1)
    )
    .fixedDnorm <- rxode2::model(.fixed, cp ~ add(add.sd) + prop(prop.sd) + dnorm())
    .fit <- suppressWarnings(.nlmixr(.fixed, .d, "laplace", .ctl))
    .ref <- suppressWarnings(.nlmixr(.fixedDnorm, .d, "laplace", .ctl))
    expect_gt(.fit$env$nInnerSolves[["hess2"]], 0L)
    expect_equal(.fit$eta, .ref$eta, tolerance = 1e-4)
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  })

  test_that("a proportional endpoint takes the second-order route when no prediction is zero, the same objective", {
    skip_on_cran()
    .mod <- rxode2::model(.pkMod, cp ~ prop(prop.sd))
    .d <- .pkData()
    .ctl <- laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, sigdig = 7)
    .fit <- .nlmixr(.mod, .d, "laplace", .ctl)
    .ref <- .nlmixr(rxode2::model(.mod, cp ~ prop(prop.sd) + dnorm()), .d, "laplace", .ctl)
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
    expect_gt(.fit$env$nInnerSolves[["hess2"]], 0L)
    expect_equal(.fit$env$nInnerSolves[["hessFd"]], 0L)
    expect_gt(.ref$env$nInnerSolves[["hessFd"]], 0L)
  })

  test_that("a proportional endpoint with zero predictions: finite-difference Hessian there, the same objective", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- log(1)
        tcl <- log(0.2)
        tv <- log(10)
        eta.ka ~ 0.1
        eta.cl ~ 0.1
        prop.sd <- 0.15
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .d <- .pkData()
    .d$AMT[.d$EVID == 1] <- 100
    # a non-zero observation at time 0 (prediction 0, variance 0) for half the subjects
    .d <- rbind(.d, data.frame(ID = 1:4, TIME = 0, DV = 0.3, AMT = 0, EVID = 0))
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .ctl <- laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, sigdig = 7)
    .fit <- .nlmixr(.mod, .d, "laplace", .ctl)
    .ref <- .nlmixr(rxode2::model(.mod, cp ~ prop(prop.sd) + dnorm()), .d, "laplace", .ctl)
    # the exact partials need a positive variance (conditionalInnerPartials, inner.cpp); a
    # zero-variance subject falls back to finite differences, the others keep the second order
    expect_gt(.fit$env$nInnerSolves[["hess2"]], 0L)
    expect_gt(.fit$env$nInnerSolves[["hessFd"]], 0L)
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  })

  test_that("propZero = 'legacy' keeps FOCEi's rule at a zero prediction (#2589)", {
    skip_on_cran()
    # a non-zero observation before the dose (prediction 0, variance 0) for half the subjects
    .d <- .pkData()
    .d$TIME <- .d$TIME + 1
    .d <- rbind(.d, data.frame(ID = 1:4, TIME = 0, DV = 0.3, AMT = 0, EVID = 0))
    .d <- .d[order(.d$ID, .d$TIME), ]
    .fit <- function(mod, est = "laplace", ctlFun = laplaceControl, ...) {
      .nlmixr(mod, .d, est, ctlFun(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, ...))
    }
    .prop <- rxode2::model(.pkMod, cp ~ prop(prop.sd))
    .pow <- rxode2::ini(rxode2::model(.pkMod, cp ~ pow(prop.sd, pw)), pw = 0.8)
    for (.mod in list(.prop, .pow)) {
      .legacy <- .fit(.mod, propZero = "legacy")
      expect_equal(.legacy$objf, .fit(.mod)$objf, tolerance = 1e-8)
      expect_gt(.legacy$env$nInnerSolves[["hess2"]], 0L)
    }
    # ilaplace always takes the log-density form: the guard must be in its model text
    .legacy <- .fit(.prop, "ilaplace", ilaplaceControl, propZero = "legacy")
    expect_equal(.legacy$env$nInnerSolves[["hess2"]], 0L)
    expect_equal(.legacy$objf, .fit(.prop, "ilaplace", ilaplaceControl)$objf, tolerance = 1e-8)
    expect_lt(.legacy$objf, 1e6)
  })

  test_that("a power endpoint takes the second-order route, the same objective", {
    skip_on_cran()
    .mod <- rxode2::ini(rxode2::model(.pkMod, cp ~ pow(prop.sd, pw)), pw = 0.8)
    .d <- .pkData()
    .ctl <- laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, sigdig = 7)
    .fit <- .nlmixr(.mod, .d, "laplace", .ctl)
    .ref <- .nlmixr(rxode2::model(.mod, cp ~ pow(prop.sd, pw) + dnorm()), .d, "laplace", .ctl)
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
    expect_gt(.fit$env$nInnerSolves[["hess2"]], 0L)
    expect_equal(.fit$env$nInnerSolves[["hessFd"]], 0L)
  })
})
