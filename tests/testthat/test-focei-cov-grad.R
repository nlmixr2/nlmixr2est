# foceiControl(covGrad = TRUE): opt-in covariance of an analytic-gradient
# (fast = TRUE) fit.  S from the exact per-subject scores, R from central
# differences of the exact gradient.  Off (the default) leaves every covariance
# as it was.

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

  test_that("covGrad control: default FALSE, validated, in the covariance store key", {
    expect_false(foceiControl()$covGrad)
    expect_false(foceiControl(fast = TRUE)$covGrad)
    expect_true(foceiControl(covGrad = TRUE)$covGrad)
    expect_error(foceiControl(covGrad = NA))
    expect_error(foceiControl(covGrad = "yes"))
    expect_true("covGrad" %in% utils::getFromNamespace(".covStoreKeyFields", "nlmixr2est"))
  })

  test_that("covGrad = TRUE on fast fits agrees with the finite-difference covariance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .ms <- .covGradModels()
    for (.n in names(.ms)) {
      # the stencil is the noisy side: it needs tight covariance solves to come within
      # 2% (theo's small eta.v variance is 37% off without them)
      .tol <- list(covSolveTol = 1e-12, covInnerTol = 1e-12)
      .off <- do.call(.covGradFit, c(list(.ms[[.n]], fast = TRUE), .tol))
      .on <- do.call(.covGradFit, c(list(.ms[[.n]], fast = TRUE, covGrad = TRUE), .tol))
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
      expect_equal(sqrt(diag(.g$cov)), sqrt(diag(.a$cov)), tolerance = 2e-3, info = .int)
    }
  })

  test_that("covGrad: the covariance store records that the exact gradient gave R", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    .on <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covMethod = "r")
    .off <- .covGradFit(.m, fast = TRUE, covMethod = "r")
    .full <- function(fit) fit$env$covStore[[1]]$full
    expect_true(isTRUE(.on$env$covRGrad))
    expect_true(isTRUE(.full(.on)$grad))
    expect_false(isTRUE(.full(.off)$grad))
  })

  test_that("covGrad off leaves the covariance unchanged; fast = FALSE says so", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- .covGradModels()$theo
    for (.fast in c(TRUE, FALSE)) {
      .a <- .covGradFit(.m, fast = .fast)
      .b <- .covGradFit(.m, fast = .fast, covGrad = FALSE)
      expect_identical(.a$cov, .b$cov)
      expect_identical(.a$covMethod, .b$covMethod)
      expect_identical(.a$objf, .b$objf)
    }
    # fast = FALSE has no analytic gradient: one message, then the usual covariance
    .off <- .covGradFit(.m, fast = FALSE)
    expect_message(.on <- .covGradFit(.m, fast = FALSE, covGrad = TRUE), "covGrad: not used")
    expect_false(isTRUE(.on$env$covRGrad))
    expect_identical(.on$cov, .off$cov)
    expect_identical(.on$covMethod, .off$covMethod)
    # fast = TRUE with covFull = FALSE: the theta-only stage is not covered either
    expect_message(.th <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covFull = FALSE), "covGrad: not used")
    expect_false(isTRUE(.th$env$covRGrad))
    # covMethod = "analytic" is its own covariance, not the finite-difference one
    expect_message(
      .an <- .covGradFit(.m, fast = TRUE, covGrad = TRUE, covMethod = "analytic"),
      "has its own covariance"
    )
    expect_false(isTRUE(.an$env$covRGrad))
  })
})
