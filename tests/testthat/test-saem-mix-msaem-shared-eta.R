nmTest({
  test_that("msaem keeps shared-eta mixture components apart (#1977)", {
    skip_on_cran()
    rxode2::rxWithSeed(42, {
      .n <- 40
      .cl <- ifelse(rxode2::rxbinom(1, 0.5, n = .n) == 1, 1.2, 6.0) * exp(rxode2::rxnorm(0, 0.2, .n))
      .t <- c(0.5, 1, 2, 4, 8, 12, 24)
      .d <- do.call(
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
    })
    .mod <- function() {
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
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 99,
        calcTables = FALSE,
        covMethod = "",
        mixSampleMethod = "msaem"
      )
    )))
    # the shared-eta thetas are recentered, not sampled
    expect_equal(sort(.fit$env$saem$mixOwnPhi), c(1L, 2L))
    .tcl <- sort(unname(.fit$theta[c("tcl1", "tcl2")]))
    expect_equal(.tcl, log(c(1.2, 6)), tolerance = 0.1)
    .pure <- tapply(.cl > 3, .fit$mixNum$mixnum, function(x) length(unique(x)) == 1L)
    expect_length(.pure, 2L)
    expect_true(all(.pure))
    # the component thetas are the component means of the shared eta
    .m <- tapply(.fit$ranef$eta.cl, .fit$mixNum$mixnum, mean)
    expect_true(all(abs(.m) < 0.05))
  })
})
