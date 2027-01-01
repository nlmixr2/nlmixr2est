nmTest({
  # lag0(kw) of the calculated kw <- wt / 70 equals the data column `lw`; the
  # dose rows and the EVID 2 rows have a weight of their own
  .lagCalcData <- function(evid2 = FALSE) {
    .t <- c(0.5, 1.5, 3.2, 5.1, 7.4, 10.2, 12.3, 14.5, 17.3, 21.2)
    .d <- do.call(
      rbind,
      lapply(1:12, function(i) {
        .x <- data.frame(id = i, time = c(0, 12, .t), evid = c(1L, 1L, 0L * .t), amt = c(80, 80, 0 * .t))
        if (evid2) {
          .x <- rbind(.x, data.frame(id = i, time = c(4, 13), evid = 2L, amt = 0))
        }
        .x <- .x[order(.x$time, -.x$evid), ]
        .w <- 60 + (i %% 7) * 4
        .x$wt <- ifelse(.x$evid == 0, .w * (1 + 0.3 * sin(.x$time + i)), 2.5 * .w)
        .x$lw <- c(0, head(.x$wt, -1)) / 70
        .cl <- exp(0.2 + 0.3 * sin(5 * i))
        .c <- 80 / exp(1.9) * (exp(-.cl / exp(1.9) * .x$time) + (.x$time > 12) * exp(-.cl / exp(1.9) * (.x$time - 12)))
        .x$dv <- ifelse(.x$evid == 0, .c * (1 + 0.3 * .x$lw) + 0.3 * sin(7 * .x$time * i), 0)
        .x
      })
    )
    .d$cmt <- 1
    .d
  }

  .lagCalcModel <- function(term, err = "cp ~ add(add.sd)", ini = "add.sd <- 0.5") {
    eval(str2lang(sprintf(
      "function() {
        ini({ tcl <- 0; tv <- 2.1; eta.cl ~ 0.1; %s })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          kw <- wt / 70
          d/dt(central) <- -cl / v * central
          cp <- central / v * (1 + 0.3 * %s)
          %s
        })
      }",
      ini,
      term,
      err
    )))
  }

  .lagCalcFit <- function(model, data, est = "saem", ...) {
    .ctl <- switch(
      est,
      # a lag() model has no exact Newton step; the column model takes its optimizer
      saem = saemControl(print = 0, nBurn = 30, nEm = 30, seed = 42, covMethod = "", nonMuThetaOpt = "nelderMead", ...),
      focei = foceiControl(print = 0, covMethod = ""),
      nlme = nlmeControl(verbose = FALSE, returnObject = TRUE)
    )
    suppressMessages(suppressWarnings(nlmixr2(model, data, est, control = .ctl)))
  }

  # the same random draws, so the two fits agree and not only their limits
  .expectSameFit <- function(lag, col, tolerance = 1e-5) {
    expect_equal(lag$theta, col$theta, tolerance = tolerance)
    expect_equal(lag$omega, col$omega, tolerance = tolerance)
    expect_equal(lag$objf, col$objf, tolerance = tolerance)
    # observations only: rxSolve()'s own EVID 2 output row lags to itself
    .w <- !is.na(col$DV)
    expect_equal(lag$IPRED[.w], col$IPRED[.w], tolerance = tolerance)
  }

  .expectLagIsColumn <- function(data, ..., est = "saem", tolerance = 1e-5) {
    .lag <- .lagCalcFit(.lagCalcModel("lag0(kw)", ...), data, est)
    .col <- .lagCalcFit(.lagCalcModel("lw", ...), data, est)
    .expectSameFit(.lag, .col, tolerance)
    .lag
  }

  test_that("saem predicts with rx_pred_, not with the lag()ged calculated variable", {
    skip_on_cran()
    .d <- .lagCalcData()
    .f <- .expectLagIsColumn(.d)
    .ref <- .lagCalcFit(.lagCalcModel("lw"), .d, "focei")
    expect_equal(.f$theta[c("tcl", "tv")], .ref$theta[c("tcl", "tv")], tolerance = 0.05)
  })

  test_that("saem: lag() of a calculated variable reads EVID 2 records too", {
    skip_on_cran()
    .expectLagIsColumn(.lagCalcData(evid2 = TRUE))
  })

  test_that("saem: general likelihoods and censoring with a lag()ged calculated variable", {
    skip_on_cran()
    .d <- .lagCalcData()
    .expectLagIsColumn(.d, "ll(e) ~ -log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2")
    .d$cens <- as.integer(.d$evid == 0 & .d$dv < 2)
    .d$dv[.d$cens == 1] <- 2
    .expectLagIsColumn(.d)
    .expectLagIsColumn(.d, "cp ~ add(add.sd) + dnorm()")
  })

  test_that("saem: two endpoints with a lag()ged calculated variable", {
    skip_on_cran()
    .d <- .lagCalcData()
    .d$cmt <- ifelse(.d$evid == 1, "central", "cp")
    .d2 <- .d[.d$evid == 0, ]
    .d2$cmt <- "ef"
    .d2$dv <- 2 * .d2$dv + 0.2 * cos(9 * .d2$time * .d2$id)
    .d <- rbind(.d, .d2)
    .d <- .d[order(.d$id, .d$time, -.d$evid, .d$cmt), ]
    .d$lw <- ave(.d$wt / 70, .d$id, FUN = function(x) c(0, head(x, -1)))
    .expectLagIsColumn(.d, "ef <- 2 * cp\ncp ~ add(add.sd)\nef ~ add(b.sd)", "add.sd <- 0.5; b.sd <- 0.5")
  })

  test_that("saem mix() with a lag()ged calculated variable", {
    skip_on_cran()
    .mix <- function(term) {
      eval(str2lang(sprintf(
        "function() {
          ini({ tcl1 <- -0.2; tcl2 <- 0.5; p1 <- 0.5; tv <- 2.1; eta.cl ~ 0.1; add.sd <- 0.5 })
          model({
            cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
            v <- exp(tv)
            kw <- wt / 70
            d/dt(central) <- -cl / v * central
            cp <- central / v * (1 + 0.3 * %s)
            cp ~ add(add.sd)
          })
        }",
        term
      )))
    }
    .d <- .lagCalcData()
    .expectSameFit(.lagCalcFit(.mix("lag0(kw)"), .d), .lagCalcFit(.mix("lw"), .d))
  })

  test_that("saem: a lag()ged calculated variable gives the same fit with 1 and 2 threads", {
    skip_on_cran()
    .d <- .lagCalcData()
    .m <- .lagCalcModel("lag0(kw)")
    .f1 <- .lagCalcFit(.m, .d, rxControl = rxode2::rxControl(cores = 1L))
    .f2 <- .lagCalcFit(.m, .d, rxControl = rxode2::rxControl(cores = 2L))
    expect_equal(.f1$theta, .f2$theta, tolerance = 1e-8)
    expect_equal(.f1$objf, .f2$objf, tolerance = 1e-8)
  })

  test_that("saem dnorm(): lag() of a calculated variable reads the dose records", {
    skip_on_cran()
    # no covariate, so the fit solves FOCEi's prediction model; the second dose
    # steps `c0` at its own record, which the next observation's lag0() reads
    .m <- function() {
      ini({
        tcl <- 0
        tv <- 2.1
        eta.cl ~ 0.1
        add.sd <- 0.5
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        c0 <- central / v
        cp <- c0 + 0.5 * lag0(c0)
        cp ~ add(add.sd) + dnorm()
      })
    }
    .d <- .lagCalcData()
    .s <- rxode2::rxSolve(
      rxode2::rxode2(
        "cl <- exp(tcl)\nd/dt(central) <- -cl / 6.7 * central\nc0 <- central / 6.7\ncp <- c0 + 0.5 * lag0(c0)"
      ),
      data.frame(id = 1:12, tcl = 0.2 + 0.3 * sin(5 * (1:12))),
      .d[, c("id", "time", "evid", "amt", "cmt")],
      returnType = "data.frame",
      addDosing = FALSE
    )
    .w <- .d$evid == 0
    .d$dv[.w] <- .s$cp + 0.2 * sin(7 * .d$time[.w] * .d$id[.w])
    .f <- .lagCalcFit(.m, .d)
    .ref <- .lagCalcFit(.m, .d, "focei")
    expect_equal(.f$theta[["tv"]], .ref$theta[["tv"]], tolerance = 0.01)
    expect_equal(.f$theta[["add.sd"]], .ref$theta[["add.sd"]], tolerance = 0.05)
  })

  test_that("saem: a dose record has its own time when alag() reads the dose history", {
    skip_on_cran()
    .sim <- rxode2::rxode2({
      alag(central) <- 1 + dosenum()
      d/dt(central) <- -0.1 * central
      stamp <- time
      cp <- central / 10 + th * lag0(stamp)
    })
    .ev <- as.data.frame(rxode2::et(rxode2::et(amt = 80, cmt = "central"), 3))
    .d <- do.call(
      rbind,
      lapply(1:24, function(i) {
        .p <- rxode2::rxSolve(.sim, c(th = 2 + 0.2 * sin(5 * i)), .ev, returnType = "data.frame")
        data.frame(
          ID = i,
          TIME = c(0, 3),
          AMT = c(80, 0),
          EVID = c(1, 0),
          CMT = "central",
          DV = c(NA, .p$cp[.p$time == 3] + 0.05 * sin(7 * i))
        )
      })
    )
    .m <- function() {
      ini({
        th0 <- 1
        eta.th ~ 0.04
        add.sd <- 0.1
      })
      model({
        th <- th0 + eta.th
        alag(central) <- 1 + dosenum()
        d/dt(central) <- -0.1 * central
        stamp <- time
        cp <- central / 10 + th * lag0(stamp)
        cp ~ add(add.sd)
      })
    }
    .f <- suppressWarnings(suppressMessages(
      nlmixr2(.m, .d, "saem", saemControl(print = 0L, nBurn = 100, nEm = 100, seed = 42))
    ))
    expect_equal(.f$theta[["th0"]], 2, tolerance = 0.05)
  })

  test_that("saem: a dose record after a reset has its own time when alag() reads time", {
    skip_on_cran()
    .sim <- rxode2::rxode2({
      alag(central) <- 0.5 + 0.2 * time
      d/dt(central) <- -0.1 * central
      stamp <- time
      cp <- central / 10 + th * lag0(stamp) / 5
    })
    .ev <- data.frame(
      time = c(0, 3, 5, 0, 4, 6),
      amt = c(80, 0, 0, 80, 0, 0),
      evid = c(1, 0, 0, 4, 0, 0),
      cmt = "central"
    )
    .w <- .ev$evid == 0
    .d <- do.call(
      rbind,
      lapply(1:24, function(i) {
        .p <- rxode2::rxSolve(.sim, c(th = 2 + 0.2 * sin(5 * i)), .ev, returnType = "data.frame")
        .x <- cbind(id = i, .ev, dv = NA_real_)
        .x$dv[.w] <- .p$cp + 0.05 * sin(7 * i * 1:4)
        .x
      })
    )
    .m <- function() {
      ini({
        th0 <- 1
        eta.th ~ 0.04
        add.sd <- 0.1
      })
      model({
        th <- th0 + eta.th
        alag(central) <- 0.5 + 0.2 * time
        d/dt(central) <- -0.1 * central
        stamp <- time
        cp <- central / 10 + th * lag0(stamp) / 5
        cp ~ add(add.sd)
      })
    }
    .f <- suppressWarnings(suppressMessages(
      nlmixr2(.m, .d, "saem", saemControl(print = 0L, nBurn = 100, nEm = 100, seed = 42, covMethod = ""))
    ))
    expect_equal(.f$theta[["th0"]], 2, tolerance = 0.02)
    expect_equal(.f$theta[["add.sd"]], 0.036, tolerance = 0.1)
  })

  test_that("nlme defines a lag()ged calculated variable", {
    skip_on_cran()
    .expectLagIsColumn(.lagCalcData(), est = "nlme", tolerance = 1e-3)
  })
})
