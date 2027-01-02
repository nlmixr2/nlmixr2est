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
    # the same optimum: the forward exact Hessian ends where the sweep does (BFGS stops about 3e-5 away, which moves R)
    .gr <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = TRUE, rxControl = .tight, outerTrustHessian = "analytic")
    expect_true(isTRUE(.sw$env$covRSweep))
    expect_identical(.sw$env$covRSource, "sweep")
    expect_identical(.gr$env$covRSource, NULL)
    # the two fits stop at different estimates: evaluate the sweep at the covGrad fit's estimates
    .sw <- .covSweepAt(.gr, rxControl = .tight)
    expect_true(isTRUE(.sw$env$covRSweep))
    .expectSameR(.sw, .gr)
    expect_equal(sqrt(diag(.sw$cov)), sqrt(diag(.gr$cov)), tolerance = 1e-4)
  })

  test_that("the sweep covariance does not depend on the number of threads", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    .a <- .covSweepFit(TRUE, covMethod = "r,s", rxControl = rxode2::rxControl(cores = 1L))
    .b <- .covSweepFit(TRUE, covMethod = "r,s", rxControl = rxode2::rxControl(cores = 2L))
    expect_equal(.a$env$.fdFullR, .b$env$.fdFullR, tolerance = 1e-10)
  })

  test_that("option off takes no R from the sweep", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .a <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = TRUE)
    # an independent baseline: the finite-difference stencil on the objective
    .b <- .covSweepFit(FALSE, covMethod = "r,s", covGrad = FALSE)
    expect_false(isTRUE(.a$env$covRSweep))
    expect_false(isTRUE(.b$env$covRSweep))
    expect_true(isTRUE(.a$env$covRGrad))
    expect_false(isTRUE(.b$env$covRGrad))
    expect_equal(sqrt(diag(.a$cov)), sqrt(diag(.b$cov)), tolerance = 0.05)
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
        outerTrustHessian = "analytic",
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
    .gr <- .agq(FALSE, covGrad = TRUE, outerTrustHessian = "analytic")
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

  test_that("the covariance store keeps the default sweep and a requested one apart, with the source", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    withr::local_options(nlmixr2est.outerHessianSweep = NULL)
    .fit <- suppressWarnings(nlmixr(
      .covSweepModel,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0, fast = TRUE, covGrad = FALSE, covMethod = "r")
    ))
    expect_false(isTRUE(.fit$env$covRSweep))
    withr::local_options(nlmixr2est.outerHessianSweep = TRUE)
    .ref <- suppressWarnings(suppressMessages(.setCovRefit(.fit, covMethod = "r,s")))
    expect_true(isTRUE(.ref$env$covRSweep))
  })

  test_that("no covariance source is named when no R was computed", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    withr::local_options(nlmixr2est.outerHessianSweep = NULL)
    .fit <- suppressWarnings(nlmixr(
      .covSweepModel,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0, fast = TRUE, covMethod = "", maxOuterIterations = 0L)
    ))
    expect_null(.fit$env$covRSource)
    expect_null(.fit$env$declines$covSweep)
  })

  test_that("the message replacing covMethod = \"analytic\" names the estimator installed", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.covSweepOk())
    expect_message(
      suppressWarnings(.covSweepFit(TRUE, covMethod = "analytic", covFallback = list(analytic = "r"))),
      "exact sweep Hessian instead (\"r\" shape)",
      fixed = TRUE
    )
  })

  test_that("a covariate multiplier is kept where its eta's first derivatives vanish", {
    skip_on_cran()
    skip_if_not(.covSweepOk())
    # v = 1 at eta.v = 0 for the subjects with WT = 2: df/deta.v = 0 there, the second derivative is not
    set.seed(3)
    .wt <- c(1, 2, 3, 2, 1, 2)
    .d <- do.call(
      rbind,
      lapply(1:6, function(i) {
        .t <- c(0.5, 1, 2, 4)
        .e <- if (.wt[i] == 2) c(-0.3, -0.1, -0.2, -0.15) else rnorm(4, 0, 0.3)
        data.frame(ID = i, TIME = .t, WT = .wt[i], DV = 5 * exp(-0.1 * .t) + (exp(-1 + 0.5 * .wt[i]) - 1)^2 + .e)
      })
    )
    .m <- function() {
      ini({
        tv <- -1
        b <- 0.5
        A <- 5
        add.sd <- 0.5
        eta.a ~ 0.2
        eta.v ~ 0.1
      })
      model({
        v <- exp(tv + b * WT + eta.v)
        center(0) <- A + eta.a
        d / dt(center) <- -0.1 * center
        cp <- center + (v - 1)^2
        cp ~ add(add.sd)
      })
    }
    .se <- function(sweep) {
      withr::local_options(nlmixr2est.outerHessianSweep = sweep)
      .f <- suppressWarnings(suppressMessages(nlmixr(
        .m,
        .d,
        "focei",
        foceiControl(print = 0, fast = TRUE, covMethod = "r", maxOuterIterations = 0L, sigdig = 6)
      )))
      expect_identical(isTRUE(.f$env$covRSweep), sweep)
      sqrt(diag(.f$cov))
    }
    expect_equal(.se(TRUE), .se(FALSE), tolerance = 1e-3)
  })
})
