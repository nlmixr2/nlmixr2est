# options(nlmixr2est.outerHessianSweep = TRUE): the covariance's R from the one-sweep exact Hessian
# (one forward-minimal solve and one backward sweep at the final estimates), S from the exact scores.
nmTest({
  .covSweepModel <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  # at the default tolerance the noise of the solves moves R by up to 3e-5, and by a different amount on each machine
  .tight <- rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
  .covSweepFit <- function(sweep, ...) {
    withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
      suppressWarnings(nlmixr(
        .covSweepModel,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0, fast = TRUE, outerOpt = "trust", ...)
      ))
    })
  }
  # the sweep route's R at the estimates of an existing fit (no outer iterations)
  .covSweepAt <- function(fit, fun = nlmixr, ctl = foceiControl, method = "focei", ...) {
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      suppressWarnings(fun(
        fit$finalUi,
        nlmixr2data::theo_sd,
        method,
        ctl(print = 0, fast = TRUE, outerOpt = "trust", maxOuterIterations = 0L, covMethod = "r,s", ...)
      ))
    })
  }
  # R of the two routes at ONE point: the theta block and the omega block (eta rows) separately.
  # Two separate fits stop about 7e-5 (relative) apart in theta, and R moves about 5x faster than theta,
  # so fits compared against each other differ by 2e-5 to 3e-4. At one point the routes agree to
  # about 5e-8 and covGrad's differencing error is at most about 1e-7.
  .expectSameR <- function(sw, gr, tol = 1e-6, info = NULL) {
    .R <- sw$env$.fdFullR
    .Rg <- gr$env$.fdFullR
    expect_identical(dimnames(.R), dimnames(.Rg), info = info)
    .om <- grepl("^om\\.", rownames(.Rg))
    .sc <- max(abs(.Rg))
    expect_true(any(.om) && any(!.om), info = info)
    expect_lt(max(abs(.R - .Rg)) / .sc, tol, label = info)
    if (any(.om) && any(!.om)) {
      expect_lt(max(abs((.R - .Rg)[!.om, !.om])) / .sc, tol, label = paste(info, "theta block"))
      expect_lt(max(abs((.R - .Rg)[.om, .om])) / .sc, tol, label = paste(info, "omega block"))
    }
  }
  .covSweepOk <- function() {
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep())
  }

  test_that("the sweep's R is the exact-gradient R, and the label says which route gave it", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    .sw <- .covSweepFit(TRUE, covMethod = "r,s", rxControl = .tight)
    .gr <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = TRUE, rxControl = .tight)
    expect_true(isTRUE(.sw$env$covRSweep))
    expect_identical(.sw$env$covRSource, "sweep")
    expect_identical(.gr$env$covRSource, NULL)
    # the two fits stop at different estimates: evaluate the sweep at the covGrad fit's estimates
    .sw <- .covSweepAt(.gr, rxControl = .tight)
    expect_true(isTRUE(.sw$env$covRSweep))
    .expectSameR(.sw, .gr)
    expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.gr$cov)), tolerance = 1e-4)
  })

  test_that("the covariance step serves a theta-dependent mu-reference scale from the sweep (#2263)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    # sd <- add.sd * exp(eta.sd): the extended mu-referenced scale 1/add.sd moves with add.sd
    .scaledSd <- function() {
      ini({
        tka <- log(1.5)
        tcl <- 2.7
        tv <- log(31.5)
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        eta.sd ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- tcl * exp(eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        sd <- add.sd * exp(eta.sd)
        cp ~ add(sd)
      })
    }
    .tight <- rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    .fit <- function(sweep, ...) {
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        suppressWarnings(nlmixr(
          .scaledSd,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(print = 0, fast = TRUE, outerOpt = "trust", covMethod = "r,s", rxControl = .tight, ...)
        ))
      })
    }
    .sw <- .fit(TRUE)
    .gr <- .fit(FALSE, covGrad = TRUE)
    # the sweep served R (a decline would fall back to the finite-difference route)
    expect_true(isTRUE(.sw$env$covRSweep))
    expect_identical(.sw$env$covRSource, "sweep")
    .R <- .sw$env$.fdFullR
    .Rg <- .gr$env$.fdFullR
    expect_identical(dimnames(.R), dimnames(.Rg))
    expect_lt(max(abs(.R - .Rg)) / max(abs(.Rg)), 1e-3)
    expect_identical(.gr$env$covRSource, NULL)
    # per-parameter, so a wrong scaled-theta SE is not averaged away
    .se <- sqrt(diag(.sw$cov))
    .seG <- sqrt(diag(.gr$cov))
    expect_identical(names(.se), names(.seG))
    expect_lt(max(abs(.se / .seG - 1)), 5e-3)
  })

  test_that("the sweep covariance does not depend on the number of threads", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    .a <- .covSweepFit(TRUE, covMethod = "r,s", rxControl = rxode2::rxControl(cores = 1L))
    .b <- .covSweepFit(TRUE, covMethod = "r,s", rxControl = rxode2::rxControl(cores = 2L))
    expect_equal(.a$env$.fdFullR, .b$env$.fdFullR, tolerance = 1e-10)
  })

  test_that("option off leaves the covariance as it was", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .a <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = TRUE)
    .b <- withr::with_options(list(nlmixr2est.outerHessianSweep = NULL), {
      suppressWarnings(nlmixr(
        .covSweepModel,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0, fast = TRUE, outerOpt = "trust", covMethod = "r,s", covGrad = TRUE)
      ))
    })
    expect_identical(.a$cov, .b$cov)
    expect_false(isTRUE(.a$env$covRSweep))
  })

  test_that("FOCE (both variants) takes R from the same sweep as its trust Hessian", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    for (.foce in c("nonmem", "foce+")) {
      .sw <- .covSweepFit(TRUE, covMethod = "r,s", interaction = FALSE, foce = .foce, rxControl = .tight)
      .gr <- .covSweepFit(
        FALSE,
        covMethod = "r,s",
        covGrad = TRUE,
        interaction = FALSE,
        foce = .foce,
        rxControl = .tight
      )
      expect_true(isTRUE(.sw$env$covRSweep), info = .foce)
      expect_identical(.sw$env$covRSource, "sweep", info = .foce)
      .sw <- .covSweepAt(.gr, interaction = FALSE, foce = .foce, rxControl = .tight)
      expect_true(isTRUE(.sw$env$covRSweep), info = .foce)
      .expectSameR(.sw, .gr, info = .foce)
      expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.gr$cov)), tolerance = 1e-4, info = .foce)
    }
  })

  test_that("a fit the sweep does not cover keeps its covariance and says so once", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    # a fixed-step solver's objective is not the ODE solution to a tolerance
    expect_message(
      .f <- .covSweepFit(
        TRUE,
        covMethod = "r,s",
        rxControl = rxode2::rxControl(method = "rk4", hmin = 0.1)
      ),
      "covariance R from the sweep: not used"
    )
    expect_false(isTRUE(.f$env$covRSweep))
    expect_true(all(is.finite(.f$cov)))
  })

  test_that("a dop853 fit takes R from the sweep", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    .ctl <- rxode2::rxControl(method = "dop853", atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    .gr <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = TRUE, rxControl = .ctl)
    .sw <- .covSweepAt(.gr, rxControl = .ctl)
    expect_true(isTRUE(.sw$env$covRSweep))
    .expectSameR(.sw, .gr, tol = 1e-5)
    expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.gr$cov)), tolerance = 1e-3)
  })

  test_that("covMethod = 'analytic' with the sweep takes R from the sweep", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    .sw <- .covSweepFit(TRUE, covMethod = "analytic")
    .an <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = TRUE)
    expect_true(isTRUE(.sw$env$covRSweep))
    # the same exact R (the r,s sandwich shape is installed): the standard errors agree
    expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.an$cov)), tolerance = 1e-3)
  })

  test_that("AGQ takes R from the same sweep as its trust Hessian", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    .agq <- function(sweep, ...) {
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        suppressWarnings(nlmixr2(
          .covSweepModel,
          nlmixr2data::theo_sd,
          "agq",
          agqControl(
            print = 0,
            fast = TRUE,
            nAGQ = 2L,
            outerOpt = "trust",
            covMethod = "r,s",
            rxControl = .tight,
            ...
          )
        ))
      })
    }
    .sw <- .agq(TRUE)
    .gr <- .agq(FALSE, covGrad = TRUE)
    expect_true(isTRUE(.sw$env$covRSweep))
    expect_identical(.sw$env$covRSource, "sweep")
    # at one point; covGrad re-converges the modes at its differencing step 1e-3, which costs about 2e-6 here
    .sw <- .covSweepAt(.gr, nlmixr2, agqControl, "agq", nAGQ = 2L, rxControl = .tight)
    expect_true(isTRUE(.sw$env$covRSweep))
    .expectSameR(.sw, .gr, tol = 1e-5)
    expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.gr$cov)), tolerance = 1e-3)
  })

  test_that("AGQ with an agqLow clamp takes R from the sweep too", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    # from the free grid's estimates: a clamp active at the start drives add.sd to its boundary
    .free <- suppressMessages(suppressWarnings(nlmixr2(
      .covSweepModel,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(print = 0, fast = TRUE, nAGQ = 2L, outerOpt = "trust", covMethod = "")
    )))
    .agq <- function(sweep, ...) {
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        suppressWarnings(nlmixr2(
          .free$finalUi,
          nlmixr2data::theo_sd,
          "agq",
          agqControl(
            print = 0,
            fast = TRUE,
            nAGQ = 2L,
            outerOpt = "trust",
            covMethod = "r,s",
            agqLow = -9,
            rxControl = .tight,
            ...
          )
        ))
      })
    }
    .gr <- .agq(FALSE, covGrad = TRUE)
    # at one point: the clamp makes the objective jump, and two fits can stop in different optima
    .sw <- .covSweepAt(.gr, nlmixr2, agqControl, "agq", nAGQ = 2L, agqLow = -9, rxControl = .tight)
    # the clamp is active at the estimates
    expect_gt(abs(.sw$objf - .free$objf), 1)
    expect_true(isTRUE(.sw$env$covRSweep))
    expect_identical(.sw$env$covRSource, "sweep")
    # at one point: under the clamp the two fits stop at different optima
    .sw <- .covSweepAt(.gr, nlmixr2, agqControl, "agq", nAGQ = 2L, agqLow = -9)
    expect_true(isTRUE(.sw$env$covRSweep))
    expect_lt(max(abs(.sw$env$.fdFullR - .gr$env$.fdFullR)) / max(abs(.gr$env$.fdFullR)), 1e-4)
    expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.gr$cov)), tolerance = 1e-3)
  })
})
