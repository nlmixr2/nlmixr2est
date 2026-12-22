nmTest({
  test_that("the non-centered mu step runs and can be switched off", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- function(on, phase = "all") {
      suppressMessages(suppressWarnings(nlmixr2(
        one.cmt,
        theo_sd,
        "saem",
        saemControl(
          nBurn = 20,
          nEm = 20,
          seed = 7,
          print = 0,
          muNonCentered = on,
          omegaNonCentered = on,
          nonCenteredPhase = phase,
          covMethod = "",
          calcTables = FALSE
        )
      )))
    }
    f1 <- .fit(TRUE)
    f0 <- .fit(FALSE)
    expect_gt(f1$saem$muNonCenteredN, 0)
    expect_equal(f0$saem$muNonCenteredN, 0)
    expect_gt(f1$saem$omegaNonCenteredN, 0)
    # burn-in only: the steps stop when the gain drops below 1
    fb <- .fit(TRUE, "burnin")
    expect_lte(fb$saem$muNonCenteredN, 20)
    expect_gt(fb$saem$muNonCenteredN, 0)
    # the step changes the trajectory, not the model: both fits stay finite
    expect_true(all(is.finite(fixef(f1))))
    expect_true(all(is.finite(fixef(f0))))
  })

  test_that("the non-centered steps recover from a poor starting omega (#1792)", {
    skip_on_cran()
    .fit <- function(poor, on) {
      .mod <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          eta.ka ~ 0.6
          eta.cl ~ 0.3
          eta.v ~ 0.1
          add.sd <- 0.7
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          linCmt() ~ add(add.sd)
        })
      }
      .ui <- rxode2::rxode2(.mod)
      if (poor) {
        .ui <- suppressMessages(rxode2::ini(.ui, eta.ka ~ 0.001, eta.cl ~ 0.001, eta.v ~ 0.001))
      }
      suppressMessages(suppressWarnings(nlmixr2(
        .ui,
        theo_sd,
        "saem",
        saemControl(
          nBurn = 30,
          nEm = 100,
          seed = 99,
          print = 0,
          muNonCentered = on,
          omegaNonCentered = on,
          covMethod = "",
          calcTables = FALSE
        )
      )))
    }
    # last iteration with a variance more than 15% from its final value
    .settled <- function(fit) {
      .h <- as.matrix(as.data.frame(fit$parHist)[c("V(eta.ka)", "V(eta.cl)", "V(eta.v)")])
      .off <- abs(sweep(.h, 2, .h[nrow(.h), ], "/") - 1) > 0.15
      max(0, which(rowSums(.off) > 0))
    }
    good <- .fit(FALSE, FALSE)
    on <- .fit(TRUE, TRUE)
    off <- .fit(TRUE, FALSE)
    expect_gt(on$saem$omegaNonCenteredN, 0)
    expect_equal(diag(on$omega), diag(good$omega), tolerance = 0.15)
    expect_lt(.settled(on), 0.75 * .settled(off))
  })

  test_that("IOV and mixture fits run unchanged and note the steps are off (#1792)", {
    skip_on_cran()
    iov <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        iov.cl ~ 0.1 | occ
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + iov.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    mixMod <- function() {
      ini({
        tka <- 0.45
        tcl1 <- 0.7
        tcl2 <- 1.3
        tv <- 3.45
        p1 <- 0.5
        eta.ka ~ 0.6
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(mix(tcl1, p1, tcl2) + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .check <- function(mod, data, why, iovMethod = "twoLevel") {
      .fit <- function(on) {
        suppressMessages(suppressWarnings(nlmixr2(
          mod,
          data,
          "saem",
          saemControl(
            nBurn = 5,
            nEm = 5,
            seed = 7,
            print = 0,
            muNonCentered = on,
            omegaNonCentered = on,
            iovMethod = iovMethod,
            covMethod = "",
            calcTables = FALSE
          )
        )))
      }
      f1 <- .fit(TRUE)
      f0 <- .fit(FALSE)
      .note <- paste("muNonCentered/omegaNonCentered not used with", why)
      expect_true(.note %in% f1$runInfo)
      expect_false(.note %in% f0$runInfo)
      expect_equal(f1$saem$muNonCenteredN, 0)
      expect_equal(f1$saem$omegaNonCenteredN, 0)
      expect_equal(f1$theta, f0$theta)
      expect_equal(f1$omega, f0$omega)
      expect_true(f1$control$omegaNonCentered)
    }
    d <- theo_md
    d$occ <- ifelse(d$TIME < 144, 1, 2)
    for (m in c("twoLevel", "collapsed", "theta")) {
      .check(iov, d, "IOV", m)
    }
    # neither shape has pooled occasion columns
    d$occ <- 1
    .check(iov, d, "IOV")
    d$occ <- ifelse(d$TIME < 144, 1, 2)
    iov2 <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.f ~ 0.05
        iov.cl ~ 0.1 | occ
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + iov.cl) * exp(eta.f)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .check(iov2, d, "IOV", "collapsed")
    .check(mixMod, theo_sd, "mix()")
  })

  test_that("the non-centered gate names only the steps asked for", {
    .cfg <- list(muNonCentered = 0L, omegaNonCentered = 1L, omegaPool = c(0L, 1L, 1L), nMix = 1L)
    expect_warning(.new <- .saemNonCenteredGate(.cfg), "^omegaNonCentered not used with IOV$")
    expect_equal(.new$omegaNonCentered, 0L)
    .cfg$omegaPool <- c(0L, 0L, 0L)
    expect_no_warning(expect_identical(.saemNonCenteredGate(.cfg), .cfg))
    expect_warning(.new <- .saemNonCenteredGate(.cfg, TRUE), "not used with IOV$")
    expect_equal(.new$omegaNonCentered, 0L)
    .cfg$omegaPool <- integer(0)
    expect_no_warning(expect_identical(.saemNonCenteredGate(.cfg), .cfg))
    .cfg$omegaNonCentered <- 0L
    .cfg$nMix <- 2L
    expect_no_warning(expect_identical(.saemNonCenteredGate(.cfg), .cfg))
  })

  test_that("the non-centered controls validate and are off by default", {
    expect_false(saemControl()$muNonCentered)
    expect_false(saemControl()$omegaNonCentered)
    expect_equal(saemControl()$nonCenteredPhase, "all")
    expect_equal(saemControl(nonCenteredPhase = "burnin")$nonCenteredPhase, "burnin")
    expect_error(saemControl(nonCenteredPhase = "sometimes"))
    expect_error(saemControl(muNonCentered = NA))
  })
})
