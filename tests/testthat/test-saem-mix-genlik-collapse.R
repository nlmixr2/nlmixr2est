nmTest({
  test_that("a general-likelihood saem mixture keeps its shared-eta components apart (#1925)", {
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
        cp ~ add(add.sd) + dnorm()
      })
    }
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      .d,
      "saem",
      control = saemControl(print = 0, seed = 99, calcTables = FALSE, covMethod = "linFim")
    )))
    # the components may swap labels
    .tcl <- sort(unname(.fit$theta[c("tcl1", "tcl2")]))
    expect_equal(.tcl, log(c(1.2, 6)), tolerance = 0.1)
    # every subject is classified into its own population
    .pure <- tapply(.cl > 3, .fit$mixNum$mixnum, function(x) length(unique(x)) == 1L)
    expect_length(.pure, 2L)
    expect_true(all(.pure))
    # the component thetas are the component means of the shared eta: what the
    # recentering keeps them at, unless the likelihood phi0 step moves them
    .m <- tapply(.fit$ranef$eta.cl, .fit$mixNum$mixnum, mean)
    expect_true(all(abs(.m) < 0.05))
    # the linearized FIM solves each subject under its own component
    .se <- .fit$parFixedDf[c("tcl1", "tcl2"), "SE"]
    expect_true(all(is.finite(.se) & .se > 0.01 & .se < 0.2))
  })
})

test_that(".saemDopredOpt() assigns mixture components before mixIcov exists", {
  .env <- new.env()
  .env$saem <- list(mixWeights = rbind(c(0.9, 0.1), c(0.2, 0.8), c(0.4, 0.6)))
  .cfg <- list(opt = list(a = 1), N = 3L)
  expect_equal(.saemDopredOpt(.cfg, .env)$mixest, c(1L, 2L, 2L))
  .env$mixIcov <- data.frame(ID = 1:3, mixest = c(2L, 2L, 1L))
  expect_equal(.saemDopredOpt(.cfg, .env)$mixest, c(2L, 2L, 1L))
  expect_null(.saemDopredOpt(.cfg, NULL)$mixest)
  .env2 <- new.env()
  .env2$saem <- list(mixWeights = matrix(1, 3, 1))
  expect_null(.saemDopredOpt(.cfg, .env2)$mixest)
})
