test_that("newtonBoxStep() finds the maximum of a quadratic inside a box", {
  # the best of every choice of free / lower / upper, among the feasible ones
  .brute <- function(H, g, lo, hi) {
    .n <- length(g)
    .best <- -Inf
    .s <- NULL
    for (.k in seq_len(3^.n)) {
      .at <- ((.k - 1) %/% 3^(seq_len(.n) - 1)) %% 3
      .x <- ifelse(.at == 1, lo, ifelse(.at == 2, hi, 0))
      .f <- which(.at == 0)
      if (length(.f) > 0L) {
        .x[.f] <- solve(H[.f, .f, drop = FALSE], (g - H %*% .x)[.f])
      }
      if (any(!is.finite(.x)) || any(.x < lo - 1e-10 | .x > hi + 1e-10)) {
        next
      }
      .v <- sum(g * .x) - 0.5 * sum(.x * (H %*% .x))
      if (.v > .best) {
        .best <- .v
        .s <- .x
      }
    }
    .s
  }
  .draws <- rxode2::rxWithSeed(1, rxseed = 1, {
    lapply(1:200, function(i) {
      list(a = rxode2::rxnorm(n = 16), g = rxode2::rxnorm(n = 4), w = rxode2::rxunif(n = 8))
    })
  })
  .nBound <- 0L
  for (.d in .draws) {
    .a <- matrix(.d$a, 4)
    .h <- crossprod(.a) + diag(0.1, 4)
    .g <- 3 * .d$g
    .lo <- -.d$w[1:4]
    .hi <- .d$w[5:8]
    .lo[1] <- -Inf
    .hi[2] <- Inf
    .hi[3] <- 0 # starts at its bound
    .s <- drop(newtonBoxStepTest(.h, .g, .lo, .hi))
    expect_true(all(.s >= .lo & .s <= .hi))
    expect_equal(.s, .brute(.h, .g, .lo, .hi), tolerance = 1e-7)
    .nBound <- .nBound + any(.s == .lo | .s == .hi)
  }
  expect_gt(.nBound, 50L)

  # no bound in reach: the Newton step itself
  .h <- matrix(c(2, 0.5, 0.5, 1), 2)
  expect_equal(drop(newtonBoxStepTest(.h, c(1, 2), rep(-Inf, 2), rep(Inf, 2))), solve(.h, c(1, 2)))
  expect_length(newtonBoxStepTest(matrix(0, 2, 2), c(1, 2), rep(-1, 2), rep(1, 2)), 0L)
  expect_error(newtonBoxStepTest(diag(2), c(1, 1), c(-1, -1), numeric(0)), "matching dimensions")
})

nmTest({
  .est <- c("imp", "impmap", "qrpem", "its")
  .ctl <- list(imp = impControl, impmap = impmapControl, qrpem = qrpemControl, its = itsControl)
  .fit <- function(model, est, control = .ctl[[est]](print = 0L, covMethod = "", calcTables = FALSE)) {
    suppressMessages(suppressWarnings(nlmixr2(model, nlmixr2data::theo_sd, est, control)))
  }
  .expectAtBound <- function(fit, theta, bound, info) {
    .ini <- fit$ui$iniDf[!is.na(fit$ui$iniDf$ntheta), ]
    expect_true(all(.ini$est >= .ini$lower & .ini$est <= .ini$upper), info = info)
    expect_equal(fit$theta[[theta]], bound, tolerance = 1e-5, info = info)
    expect_true(any(fit$runInfo == paste0("estimate at its bound: \"", theta, "\"")), info = info)
  }
  .one <- function() {
    ini({
      tka <- 0.4
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }

  test_that("the imp family keeps thetas inside their ini() bounds (#2715)", {
    skip_on_cran()
    .ui <- rxode2::rxode2(.one)
    .tv <- suppressMessages(rxode2::ini(.ui, tv <- c(3.3, 3.4, 3.43)))
    .tcl <- suppressMessages(rxode2::ini(.ui, tcl <- c(-1, 0.9, 0.95)))
    .sd <- suppressMessages(rxode2::ini(.ui, add.sd <- c(0, 0.5, 0.6)))
    for (.e in .est) {
      .expectAtBound(.fit(.tv, .e), "tv", 3.43, paste(.e, "tv"))
      .expectAtBound(.fit(.tcl, .e), "tcl", 0.95, paste(.e, "tcl"))
      .expectAtBound(.fit(.sd, .e), "add.sd", 0.6, paste(.e, "add.sd"))
    }
  })

  test_that("the other thetas are at their constrained estimates, and the fit can be refitted (#2715)", {
    skip_on_cran()
    .tv <- suppressMessages(rxode2::ini(rxode2::rxode2(.one), tv <- c(3.3, 3.4, 3.43)))
    .foc <- .fit(.tv, "focei", foceiControl(print = 0L, covMethod = "", calcTables = FALSE))
    .f <- .fit(.tv, "imp")
    expect_equal(.f$objf, .foc$objf, tolerance = 1e-3)
    expect_equal(.f$theta[["tka"]], .foc$theta[["tka"]], tolerance = 0.02)
    .f2 <- .fit(.f, "focei", foceiControl(print = 0L, covMethod = "", calcTables = FALSE))
    expect_equal(.f2$objf, .foc$objf, tolerance = 1e-3)
  })

  test_that("a mu intercept at its bound moves the one its eta is correlated with (#2715)", {
    skip_on_cran()
    .blk <- function() {
      ini({
        tka <- 0.4
        tcl <- c(-1, 0.5, 0.6)
        tv <- 3.45
        eta.cl + eta.v ~ c(0.1, 0.05, 0.05)
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .f <- .fit(.blk, "impmap")
    .expectAtBound(.f, "tcl", 0.6, "impmap")
    # the score of tv vanishes: Omega^-1 times the mean eta, not the mean of eta.v
    .m <- colMeans(.f$env$impCondMean)
    .oi <- solve(.f$omega)
    expect_gt(abs(.m[[1]]), 0.1)
    expect_lt(abs(sum(.oi[2, ] * .m)) / sqrt(.oi[2, 2]), 0.05)
  })

  test_that("a bound that only the joint maximum of the mu intercepts reaches is kept (#2715)", {
    skip_on_cran()
    skip_if_not(
      exists("rxPriorBuildSpec", envir = asNamespace("rxode2"), inherits = FALSE),
      "rxode2 without the shared prior kernel (nlmixr2/rxode2#1270)"
    )
    # the prior holds tv away from the mean of its etas, which moves the best tcl:
    # the mean of eta.cl alone leaves tcl near 1.12
    .pri <- function() {
      ini({
        tka <- 0.4
        tcl <- c(0.95, 1, 3)
        tv <- 3.45
        prior(tv) ~ dnorm(3.2, 0.02)
        eta.cl + eta.v ~ fix(0.1, 0.06, 0.08)
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .expectAtBound(.fit(.pri, "impmap"), "tcl", 0.95, "impmap")
  })

  test_that("a prior that is not log-concave still moves a mu intercept to the right bound (#2715)", {
    skip_on_cran()
    skip_if_not(
      exists("rxPriorBuildSpec", envir = asNamespace("rxode2"), inherits = FALSE),
      "rxode2 without the shared prior kernel (nlmixr2/rxode2#1270)"
    )
    # between the bounds the prior's tail curves up more than the data curve down
    .cau <- function() {
      ini({
        tka <- 0.4
        tcl <- c(0.92, 0.935, 0.95)
        tv <- 3.45
        prior(tcl) ~ dcauchy(0.9, 0.02)
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .expectAtBound(.fit(.cau, "impmap"), "tcl", 0.92, "impmap")
  })
})
