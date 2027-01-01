nmTest({
  # A finite difference step on an eta of alag() can move a dose past an
  # observation, which sorts the subject's records again.  The states of the
  # solve at the eta itself have to be read in their own order afterwards.

  .mod <- function() {
    ini({
      tlag <- -0.7
      eta.lag ~ 0.09
      add.sd <- 0.2
    })
    model({
      lg <- exp(tlag + eta.lag)
      d/dt(depot) <- -depot
      d/dt(central) <- depot - 5 / 40 * central
      alag(depot) <- lg
      # the depot amount makes the records on both sides of a dose differ
      cp <- central / 40 + depot / 100
      cp ~ add(add.sd)
    })
  }

  .eta <- 0.1
  .lag <- exp(-0.7 + .eta)

  test_that("observations keep their own prediction when an eta step moves a dose past them", {
    skip_on_cran()
    skip_if_not(exists(".rxSortsAfterNaAlag", envir = asNamespace("rxode2"), inherits = FALSE))
    .sim <- rxode2::rxode2("d/dt(depot) <- -depot; d/dt(central) <- depot - 5/40*central
      alag(depot) <- lg; cp <- central/40 + depot/100")
    # one observation around the lagged dose (.lag = 0.549), for a small (NULL:
    # the default) and a large (0.3) step of the central difference
    .cases <- list(
      list(tm = .lag - 1e-4, h = NULL),
      list(tm = .lag - 1e-3, h = NULL),
      list(tm = 0.45, h = 0.3),
      list(tm = 0.5, h = 0.3),
      list(tm = 0.6, h = 0.3),
      list(tm = 0.7, h = 0.3)
    )
    for (.case in .cases) {
      .tm <- c(.case$tm, 1.5, 4, 8)
      .ev <- rxode2::et(rxode2::et(amt = 100, cmt = "depot"), .tm)
      .f <- function(e) {
        rxode2::rxSolve(.sim, c(lg = exp(-0.7 + e)), .ev, atol = 1e-12, rtol = 1e-12, returnType = "data.frame")$cp
      }
      .dv <- .f(0) + c(0.5, 0.1, -0.1, 0.05)
      .dat <- data.frame(
        ID = 1,
        TIME = c(0, .tm),
        DV = c(NA, .dv),
        AMT = c(100, 0, 0, 0, 0),
        EVID = c(1, 0, 0, 0, 0),
        CMT = c(1, 2, 2, 2, 2)
      )
      # the FOCEi objective of the subject at .eta from rxSolve() alone, with
      # the derivative the fit takes
      .h <- if (is.null(.case$h)) 1e-6 else .case$h
      .J <- (.f(.eta + .h) - .f(.eta - .h)) / (2 * .h)
      .ref <- sum((.dv - .f(.eta))^2) /
        0.04 +
        4 * log(0.04) +
        .eta^2 / 0.09 +
        log(0.09) +
        log(sum(.J^2) / 0.04 + 1 / 0.09)
      .rx <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
      .ctl <- list(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        maxOuterIterations = 0L,
        maxInnerIterations = 0L,
        etaMat = matrix(.eta, 1, 1),
        eventSens = "fd"
      )
      if (!is.null(.case$h)) {
        # without a search the step is (3 * atolSens)^(1/3)
        .ctl$shi21maxFD <- 0L
        .rx <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = .case$h^3 / 3)
      }
      .fit <- .nlmixr(.mod, .dat, "focei", do.call(foceiControl, c(.ctl, list(rxControl = .rx))))
      expect_equal(.fit$objective, .ref, tolerance = 1e-5, info = paste(.case$tm, .h))
    }
  })

  test_that("a fit with eventSens='fd' does not depend on the thread count", {
    skip_on_cran()
    .dat <- do.call(
      rbind,
      lapply(1:8, function(i) {
        data.frame(
          ID = i,
          TIME = c(0, 0.5, 0.56, 1.5, 4, 8),
          DV = c(NA, 0.3, 0.6, 1.6, 1.2, 0.8) * (1 + i / 50),
          AMT = c(100, 0, 0, 0, 0, 0),
          EVID = c(1, 0, 0, 0, 0, 0),
          CMT = c(1, 2, 2, 2, 2, 2)
        )
      })
    )
    .fit <- lapply(c(1L, 4L), function(cores) {
      .nlmixr(
        .mod,
        .dat,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          maxOuterIterations = 0L,
          eventSens = "fd",
          rxControl = rxode2::rxControl(cores = cores)
        )
      )
    })
    expect_equal(.fit[[1]]$objective, .fit[[2]]$objective)
    expect_equal(.fit[[1]]$eta, .fit[[2]]$eta)
  })
})
