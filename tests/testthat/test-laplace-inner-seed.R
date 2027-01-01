nmTest({
  # an oral and an IV dose, the IV one with a lag: the lagged dose reaches the observation at t = 1 at eta.lag = 0.8
  .mod <- function() {
    ini({
      tcl <- 0.5
      tv <- 2
      tka <- 0
      tlag <- -0.8
      add.sd <- 0.2
      eta.cl ~ 0.1
      eta.v ~ 0.1
      eta.lag ~ 0.05
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      ka <- exp(tka)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      alag(central) <- exp(tlag + eta.lag)
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .eta <- rbind(
    c(-0.24, -0.17, 0.03),
    c(0, -0.16, 0.12),
    c(0.15, -0.67, 0.02),
    c(-0.09, -0.62, -0.26),
    c(0.13, -0.39, -0.29)
  )
  .obs <- c(1, 1.6, 2, 4, 7, 9, 10, 12.5, 15, 20)

  .cp <- function(eta) {
    # closed form: 100 IV at 0, 100 oral at 8 (`iv` first) with the lag on the IV dose
    .k <- exp(0.5 + eta[1] - 2 - eta[2])
    .v <- exp(2 + eta[2])
    .t1 <- .obs - exp(-0.8 + eta[3])
    .t2 <- pmax(.obs - 8, 0)
    100 / .v * (ifelse(.t1 > 0, exp(-.k * .t1), 0) + (exp(-.k * .t2) - exp(-.t2)) / (1 - .k))
  }

  .dat <- do.call(
    rbind,
    lapply(seq_len(nrow(.eta)), function(i) {
      .o <- data.frame(ID = i, TIME = .obs, AMT = 0, EVID = 0, CMT = "central")
      .o$DV <- .cp(.eta[i, ]) + 0.2 * c(1, -1, 0.5, -0.5, 1, -1, 0.5, 1, -1, 0.5)
      .d <- data.frame(ID = i, TIME = c(0, 8), AMT = 100, EVID = 1, CMT = c("central", "depot"), DV = NA)
      .r <- rbind(.d, .o)
      .r[order(.r$TIME, -.r$EVID), ]
    })
  )

  # a setting of the differences keeps the finite-difference eta Hessian where the exact one is the default
  .fdSteps <- eval(formals(foceiControl)$shi21maxInner) + 1L
  .fit <- function(..., mod = .mod, covMethod = "") {
    suppressMessages(suppressWarnings(nlmixr2(
      mod,
      .dat,
      "laplace",
      laplaceControl(
        print = 0L,
        maxOuterIterations = 0L,
        covMethod = covMethod,
        calcTables = FALSE,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L),
        ...
      )
    )))
  }

  # -log density of a subject's data and etas, up to a constant
  .nll <- function(i, eta) {
    .dv <- .dat$DV[.dat$ID == i & .dat$EVID == 0]
    sum((.dv - .cp(eta))^2) / (2 * 0.2^2) + sum(eta^2 / c(0.1, 0.1, 0.05)) / 2
  }

  .expectModes <- function(fit) {
    .e <- as.matrix(as.data.frame(fit$eta)[, c("eta.cl", "eta.v", "eta.lag")])
    for (i in seq_len(nrow(.eta))) {
      # the mode from the etas that made the data, without nlmixr2est
      .o <- stats::optim(.eta[i, ], function(p) .nll(i, p), method = "BFGS", control = list(reltol = 1e-14))
      expect_equal(.nll(i, .e[i, ]), .o$value, tolerance = 1e-5)
      expect_equal(unname(.e[i, ]), .o$par, tolerance = 1e-3)
    }
  }

  test_that("the n1qn1 search ends at the mode when the exact eta Hessian at its start is indefinite", {
    .f <- .fit(fast = TRUE, innerOpt = "n1qn1")
    .expectModes(.f)
    expect_equal(.f$objective, .fit(fast = FALSE)$objective, tolerance = 1e-4)
    expect_equal(.f$objective, .fit(fast = TRUE, innerOpt = "trust")$objective, tolerance = 1e-4)
  })

  test_that("the n1qn1 search ends at the mode from an indefinite finite-difference eta Hessian", {
    .modLl <- suppressMessages(rxode2::model(rxode2::rxode2(.mod), cp ~ add(add.sd) + dnorm()))
    .f <- .fit(mod = .modLl, fast = FALSE, innerOpt = "n1qn1", shi21maxInner = .fdSteps)
    expect_gt(.f$env$nInnerSolves[["hessFd"]], 0)
    .expectModes(.f)
  })

  test_that("a repaired Hessian is not kept as the seed of the covariance step's searches", {
    # an earlier lag at the start: one inner iteration leaves subjects 1 and 2 where the Hessian is indefinite
    .fit1 <- function(covMethod = "") {
      .fit(
        mod = suppressMessages(rxode2::ini(rxode2::rxode2(.mod), tlag = -1.6)),
        fast = FALSE,
        innerOpt = "n1qn1",
        maxInnerIterations = 1L,
        covMethod = covMethod,
        shi21maxInner = .fdSteps
      )
    }
    # without nlmixr2est: the smallest eigenvalue of subject 1's Hessian where its search ended
    .e <- unlist(as.data.frame(.fit1()$eta)[1, c("eta.cl", "eta.v", "eta.lag")])
    .h <- stats::optimHess(
      .e,
      function(p) {
        # .cp() has tlag = -0.8, and the prior stays on the eta of the model with tlag = -1.6
        .q <- p - c(0, 0, 0.8)
        .nll(1, .q) + sum((p^2 - .q^2) / c(0.1, 0.1, 0.05)) / 2
      },
      control = list(ndeps = rep(1e-5, 3))
    )
    expect_lt(min(eigen(.h, symmetric = TRUE, only.values = TRUE)$values), 0)
    # each leg computes a fresh seed for such a subject; from the kept Hessian there are only the first ones
    expect_gt(.fit1("r")$env$nInnerSolves[["seed"]], 50L)
  })
})
