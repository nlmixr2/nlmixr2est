nmTest({
  .msaemSharedEtaMod <- function() {
    ini({
      tka <- log(1.5)
      tcl1 <- log(2)
      tcl2 <- log(4)
      tv <- log(24)
      p1 <- 0.5
      eta.cl ~ 0.1
      eta.v ~ 0.01
      add.sd <- fix(0.1)
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .msaemSharedEtaData <- function(cl1, cl2) {
    rxode2::rxWithSeed(42, {
      .n <- 40
      .cl <- ifelse(rxode2::rxbinom(1, 0.5, n = .n) == 1, cl1, cl2) * exp(rxode2::rxnorm(0, 0.2, .n))
      .t <- c(0.5, 1, 2, 4, 8, 12, 24)
      .ret <- do.call(
        rbind,
        lapply(seq_len(.n), function(i) {
          .k <- .cl[i] / 24
          .cp <- 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * .t) - exp(-1.5 * .t)) + rxode2::rxnorm(0, 0.1, length(.t))
          data.frame(
            ID = i,
            TIME = c(0, .t),
            AMT = c(100, rep(0, 7)),
            EVID = c(1, rep(0, 7)),
            DV = c(0, .cp),
            CMT = c(1, rep(2, 7))
          )
        })
      )
      attr(.ret, "cl") <- .cl
      .ret
    })
  }

  test_that("msaem keeps shared-eta mixture components apart (#1977)", {
    skip_on_cran()
    .d <- .msaemSharedEtaData(1.2, 6.0)
    .cl <- attr(.d, "cl")
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .msaemSharedEtaMod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 99,
        calcTables = FALSE,
        covMethod = "fim",
        mixSampleMethod = "msaem"
      )
    )))
    # the shared-eta thetas are recentered, not sampled
    expect_equal(sort(.fit$env$saem$mixOwnPhi), c(1L, 2L))
    # the eta's information, close to the parallel sampler's (0.057, 0.049)
    expect_equal(unname(.fit$parFixedDf[c("tcl1", "tcl2"), "SE"]), c(0.057, 0.049), tolerance = 0.2)
    .tcl <- sort(unname(.fit$theta[c("tcl1", "tcl2")]))
    expect_equal(.tcl, log(c(1.2, 6)), tolerance = 0.1)
    .pure <- tapply(.cl > 3, .fit$mixNum$mixnum, function(x) length(unique(x)) == 1L)
    expect_length(.pure, 2L)
    expect_true(all(.pure))
    # the component thetas are the component means of the shared eta
    .m <- tapply(.fit$ranef$eta.cl, .fit$mixNum$mixnum, mean)
    expect_true(all(abs(.m) < 0.05))
  })

  test_that("msaem shared-eta thetas stay bounded on overlapping components (#1977)", {
    skip_on_cran()
    # under the fixed (regress) assignment a subject's eta can serve the other
    # component; recentering on the assignment drove tcl2 to ~40
    .d <- .msaemSharedEtaData(2.0, 3.0)
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .msaemSharedEtaMod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 1,
        calcTables = FALSE,
        covMethod = "",
        mixSampleMethod = "msaem"
      )
    )))
    .tcl <- sort(unname(.fit$theta[c("tcl1", "tcl2")]))
    expect_equal(.tcl, log(c(2, 3)), tolerance = 0.3)
  })
})
