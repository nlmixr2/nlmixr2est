nmTest({
  # an alag() that reads a state: fast = FALSE differences the etas, which needs an rxode2 that sorts a subject's
  # records again after a lag moved them (.rxSortsAfterNaAlag); without it the fit keeps the jump sensitivities and
  # warns.  fast = TRUE takes the exact sensitivities of such an alag() from an rxode2 that has them.
  .sortsAgain <- function() exists(".rxSortsAfterNaAlag", envir = asNamespace("rxode2"), inherits = FALSE)
  .tm <- c(0.6, 1.3, 2.4, 4.3, 6.1, 7.9, 9.2, 10.7, 12.4, 15.1)
  .mod <- function() {
    ini({
      tka <- 0.05
      tcl <- 1.65
      tv <- 3.65
      tlag <- -0.65
      eta.cl ~ 0.04
      eta.lag ~ 0.09
      add.sd <- 0.17
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      lg <- exp(tlag + eta.lag)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      alag(depot) <- lg + 0.02 * central
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .data <- function() {
    sim <- rxode2::rxode2("ka<-exp(0.05); cl<-exp(1.65+ecl); v<-exp(3.65); lg<-exp(-0.65+elag)
      d/dt(depot) <- -ka*depot; d/dt(central) <- ka*depot - cl/v*central
      alag(depot) <- lg + 0.02*central; cp <- central/v")
    dat <- do.call(
      rbind,
      lapply(1:3, function(i) {
        ev <- rxode2::et(amt = 100, ii = 8, addl = 1, cmt = "depot") |> rxode2::et(.tm)
        s <- rxode2::rxSolve(sim, c(ecl = 0.2 * (i - 2), elag = 0.3 * (2 - i)), ev, returnType = "data.frame")
        dv <- s$cp + 0.1 * cos(seq_along(s$cp))
        rbind(
          data.frame(ID = i, TIME = c(0, 8), DV = NA, AMT = 100, EVID = 1, CMT = 1),
          data.frame(ID = i, TIME = s$time, DV = dv, AMT = 0, EVID = 0, CMT = 2)
        )
      })
    )
    list(sim = sim, dat = dat[order(dat$ID, dat$TIME), ])
  }
  .fit <- function(dat, ...) {
    suppressMessages(nlmixr2est::nlmixr2(
      .mod,
      dat,
      "focei",
      nlmixr2est::foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11),
        ...
      )
    ))
  }

  test_that("focei with an alag() that reads a state matches the subject's own optimum, with and without fast", {
    skip_if_not(.sortsAgain())
    d <- .data()
    dat <- d$dat
    ref <- t(sapply(1:3, function(i) {
      o1 <- dat[dat$ID == i & dat$EVID == 0, ]
      ev <- rxode2::et(amt = 100, ii = 8, addl = 1, cmt = "depot") |> rxode2::et(o1$TIME)
      obj <- function(e) {
        s <- rxode2::rxSolve(
          d$sim,
          c(ecl = e[[1]], elag = e[[2]]),
          ev,
          atol = 1e-11,
          rtol = 1e-11,
          returnType = "data.frame"
        )
        sum((o1$DV - s$cp)^2) / 0.17^2 + e[[1]]^2 / 0.04 + e[[2]]^2 / 0.09
      }
      o <- stats::optim(c(0, 0), obj, control = list(reltol = 1e-14, maxit = 2000))
      stats::optim(o$par, obj, control = list(reltol = 1e-14, maxit = 2000))$par
    }))
    # the objectives are compared to 1e-8: the default inner search stops about 1.5e-5 short of the mode (2e-7 here)
    f0 <- .fit(dat, fast = FALSE, sigdig = 10)
    expect_equal(unname(as.matrix(f0$eta[, -1])), unname(ref), tolerance = 1e-2)
    expect_equal(.fit(dat, fast = TRUE, sigdig = 10)$objective, f0$objective, tolerance = 1e-8)
    expect_equal(.fit(dat, fast = TRUE, adjointGrad = TRUE, sigdig = 10)$objective, f0$objective, tolerance = 1e-8)
    # the conditional Hessians need analytic eta sensitivities, which such a model has only with such an rxode2
    expect_equal(
      .fit(dat, fast = TRUE, innerHessian = "conditional", innerOpt = "trust")$objective,
      f0$objective,
      tolerance = 1e-5
    )
  })

  test_that("without such an rxode2 an alag() that reads a state warns and leaves its etas at 0", {
    skip_if(.sortsAgain())
    d <- .data()
    w <- character(0)
    f <- withCallingHandlers(.fit(d$dat), warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
    .said <- c(w, f$runInfo)
    expect_true(any(grepl("derivative of an alag() that reads a state is not available", .said, fixed = TRUE)))
    expect_false(any(grepl("event sensitivities not loaded", .said, fixed = TRUE)))
    expect_equal(f$eta$eta.lag, rep(0, 3))
    expect_s3_class(.fit(d$dat, fast = TRUE, innerHessian = "conditional", innerOpt = "trust"), "nlmixr2FitCore")
  })
})
