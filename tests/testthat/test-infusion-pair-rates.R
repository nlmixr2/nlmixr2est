nmTest({
  # $dataSav is translated again for every solve; overlapping infusions of one
  # rate must keep their own stops
  .obs <- c(1, 2.4, 3, 4, 5.5, 6.5, 8, 11, 14, 20)
  .dat <- function(...) {
    .d <- rbind(
      ...,
      data.frame(TIME = .obs, AMT = 0, RATE = 0, II = 0, SS = 0, EVID = 0)
    )
    .d <- .d[order(.d$TIME, -.d$EVID), ]
    .d <- do.call(rbind, lapply(1:3, function(i) cbind(ID = i, .d)))
    .d$DV <- ifelse(.d$EVID == 0, 1 + .d$ID / 10 + .d$TIME / 50, NA)
    .d
  }
  .inf <- function(time, amt, ii = 0, ss = 0) {
    data.frame(TIME = time, AMT = amt, RATE = 10, II = ii, SS = ss, EVID = 1)
  }
  # the second infusion ends before the first
  .nested <- .dat(.inf(0, 100), .inf(2, 30))
  .nestedSs <- .dat(.inf(0, 100, ii = 24, ss = 1), .inf(2, 30))

  .ode <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tf <- log(0.5)
      eta.cl ~ 0.1
      add.sd <- 0.3
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      f(central) <- exp(tf)
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .lin <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tf <- log(0.5)
      eta.cl ~ 0.1
      add.sd <- 0.3
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      cp <- linCmt()
      f(central) <- exp(tf)
      cp ~ add(add.sd)
    })
  }
  .lag <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      eta.cl ~ 0.1
      add.sd <- 0.3
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      alag(central) <- 0.5
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .pop <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      tf <- log(0.5)
      add.sd <- 0.3
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      f(central) <- exp(tf)
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .sim <- rxode2::rxode2({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    f(central) <- exp(tf)
    alag(central) <- lagt
    cp <- central / v
  })
  # does rxode2 keep the pairs when translated data is translated again?
  .keepsPairs <- function() {
    .et <- suppressWarnings(rxode2::etTrans(.nested, .sim, addCmt = TRUE, dropUnits = TRUE, allTimeVar = TRUE))
    .p <- c(tcl = log(2), tv = log(20), tf = log(0.5), eta.cl = 0, lagt = 0)
    .cp <- function(x) {
      suppressWarnings(rxode2::rxSolve(.sim, .p, x, returnType = "data.frame"))$cp
    }
    isTRUE(all.equal(.cp(as.data.frame(.et)), .cp(.nested), tolerance = 1e-5))
  }

  # PRED and IPRED against rxSolve() of the original data
  .check <- function(mod, dat, est, control, lagt = 0) {
    skip_if_not(.keepsPairs(), "rxode2 pairs re-translated overlapping infusions first-in-first-out")
    .f <- suppressMessages(suppressWarnings(nlmixr2(mod, dat, est, control = control)))
    .p <- data.frame(id = 1:3, as.list(.f$theta), eta.cl = 0, lagt = lagt)
    if (is.null(.p$tf)) {
      .p$tf <- 0
    }
    .cp <- function() {
      suppressWarnings(rxode2::rxSolve(.sim, .p, dat, returnType = "data.frame"))$cp
    }
    .d <- as.data.frame(.f)
    if (is.null(.f$eta)) {
      # a population fit has only IPRED
      expect_equal(.d$IPRED, .cp(), tolerance = 1e-4)
    } else {
      expect_equal(.d$PRED, .cp(), tolerance = 1e-4)
      .p$eta.cl <- .f$eta$eta.cl
      expect_equal(.d$IPRED, .cp(), tolerance = 1e-4)
    }
  }
  .focei <- foceiControl(maxOuterIterations = 0, print = 0, covMethod = "")

  test_that("focei: overlapping infusions of one rate keep their own stops", {
    .check(.ode, .nested, "focei", .focei)
    .check(.lin, .nested, "focei", .focei)
  })

  test_that("focei: a lagged steady-state infusion overlapped at its rate", {
    .check(.lag, .nestedSs, "focei", .focei, lagt = 0.5)
  })

  test_that("laplace, posthoc and imp", {
    .check(.ode, .nested, "laplace", laplaceControl(maxOuterIterations = 0, print = 0, covMethod = ""))
    .check(.ode, .nested, "posthoc", posthocControl(print = 0))
    .check(.ode, .nested, "imp", impControl(nIter = 1, print = 0, covMethod = ""))
  })

  test_that("saem", {
    .check(.ode, .nested, "saem", saemControl(nBurn = 3, nEm = 3, print = 0))
  })

  test_that("nlm", {
    .check(.pop, .nested, "nlm", nlmControl(iterlim = 1, print = 0, covMethod = ""))
  })

  # steady-state doses that repeat (addl), each longer than its interval
  .ssAddl <- .dat(.inf(0, 200, ii = 12, ss = 1))
  .ssAddl$ADDL <- ifelse(.ssAddl$EVID == 1, 2, 0)

  test_that("lagged steady-state doses whose addl repeats stay at steady state", {
    skip_if_not(.keepsPairs(), "rxode2 pairs re-translated overlapping infusions first-in-first-out")
    .ctl <- foceiControl(
      maxOuterIterations = 0,
      print = 0,
      covMethod = "",
      rxControl = rxode2::rxControl(addlDropSs = FALSE)
    )
    .f <- suppressMessages(suppressWarnings(nlmixr2(.lag, .ssAddl, "focei", control = .ctl)))
    .p <- data.frame(id = 1:3, as.list(.f$theta), tf = 0, eta.cl = 0, lagt = 0.5)
    .s <- suppressWarnings(rxode2::rxSolve(.sim, .p, .ssAddl, returnType = "data.frame", addlDropSs = FALSE))
    expect_equal(as.data.frame(.f)$PRED, .s$cp, tolerance = 1e-4)
  })
})
