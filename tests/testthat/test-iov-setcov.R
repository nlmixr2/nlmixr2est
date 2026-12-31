# getVarCov(force = TRUE) and the finite-difference setCov() methods refit
# without nlmixr2()'s hooks, so an IOV model reached the refit unexpanded and it
# stopped with "can only have random effects on ID" (#2676).
nmTest({
  .iovCovData <- function() {
    .d <- nlmixr2data::theo_md
    .d$occ <- 1L + (.d$TIME >= 144)
    .d
  }

  .iovCovFit <- function(mod, est = "focei", control = foceiControl(print = 0L, covMethod = "r", calcTables = FALSE)) {
    suppressMessages(suppressWarnings(nlmixr2(mod, .iovCovData(), est, control)))
  }

  .iovCovTheta <- c("tka", "tcl", "tv", "add.sd")

  test_that("getVarCov(force = TRUE) recomputes an IOV fit's covariance (#2676)", {
    skip_on_cran()
    .fit <- .iovCovFit(.iovFitMuMod)
    .cov <- .fit$cov
    .pf <- .fit$parFixedDf
    .ini <- .fit$ui$iniDf
    .state <- as.list(.uiIovEnv, all.names = TRUE)

    # the matrix of the refit, not the stored one
    .fit$env$cov <- .cov * 4
    .new <- suppressMessages(suppressWarnings(getVarCov(.fit, force = TRUE, covMethod = "r")))
    expect_equal(dimnames(.new), dimnames(.cov))
    expect_equal(.new, .cov, tolerance = 0.02)
    expect_identical(.fit$cov, .new)

    # the fit keeps its own model and table rows
    expect_equal(.fit$ui$iniDf, .ini)
    expect_equal(dimnames(.fit$parFixedDf), dimnames(.pf))
    expect_equal(.fit$parFixedDf[["Back-transformed"]], .pf[["Back-transformed"]])
    expect_equal(.fit$parFixedDf[.iovCovTheta, "SE"], unname(sqrt(diag(.new))[.iovCovTheta]))
    expect_false(any(grepl("^rx[.]", rownames(.fit$parFixed))))

    # the refit's IOV rewrite does not leak into the next fit
    .now <- as.list(.uiIovEnv, all.names = TRUE)
    expect_setequal(names(.now), names(.state))
    expect_identical(.now$iovVars, .state$iovVars)
    expect_identical(.now$iovDrop, .state$iovDrop)
  })

  test_that("setCov() installs a finite-difference covariance on an IOV fit (#2676)", {
    skip_on_cran()
    .fit <- .iovCovFit(.iovFitMuMod)
    .ref <- .iovCovFit(
      .iovFitMuMod,
      control = foceiControl(print = 0L, covMethod = "s", calcTables = FALSE)
    )
    suppressMessages(suppressWarnings(setCov(.fit, "s")))
    expect_equal(.fit$covMethod, .ref$covMethod)
    expect_equal(.fit$cov, .ref$cov, tolerance = 0.02)
    expect_equal(.fit$parFixedDf$SE, .ref$parFixedDf$SE, tolerance = 0.02)
  })

  test_that("getVarCov(force = TRUE) handles a correlated occasion block (#2676)", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.3
        iov.cl + iov.v ~ c(0.1, 0.01, 0.1) | occ
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + iov.cl)
        v <- exp(tv + iov.v)
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- .iovCovFit(.mod)
    .cov <- .fit$cov
    .r <- suppressMessages(suppressWarnings(.setCovRefit(.fit, covMethod = "r")))
    expect_equal(.r$cov, .cov, tolerance = 0.02)
  })

  test_that("getVarCov(force = TRUE) works on a saem fit with IOV (#2676)", {
    skip_on_cran()
    for (.m in c("theta", "twoLevel", "collapsed")) {
      .fit <- .iovCovFit(
        .iovFitMuMod,
        "saem",
        saemControl(print = 0L, nBurn = 30L, nEm = 30L, seed = 42L, iovMethod = .m, calcTables = FALSE)
      )
      .rows <- rownames(.fit$parFixedDf)
      # the recompute of the same model through nlmixr2(), at the same point
      .ctl <- .fit$foceiControl
      .ctl$covMethod <- foceiControl(covMethod = "r")$covMethod
      .ref <- .foceiRecomputeCov(.fit, "focei", .ctl)
      .r <- suppressMessages(suppressWarnings(.setCovRefit(.fit, covMethod = "r")))
      expect_equal(
        .r$cov[.iovCovTheta, .iovCovTheta],
        .ref$cov[.iovCovTheta, .iovCovTheta],
        tolerance = 0.02,
        info = .m
      )
      .new <- suppressMessages(suppressWarnings(getVarCov(.fit, force = TRUE, covMethod = "r")))
      expect_true(all(.iovCovTheta %in% rownames(.new)), info = .m)
      expect_true(all(.rows %in% rownames(.fit$parFixedDf)), info = .m)
      expect_false(any(grepl("^rx[.]", rownames(.fit$parFixedDf))), info = .m)
    }
  })
})
