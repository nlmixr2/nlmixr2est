nmTest({
  # $dataSav is translated again for every solve; overlapping infusions of one
  # rate must keep their own stops (rxode2's "rxInfPair")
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
  # PRED and IPRED against rxSolve() of the original data
  .check <- function(mod, dat, est, control, lagt = 0) {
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

  # translated as .foceiPreProcessData() does; $AMT holds the new rates
  .prep <- function(dat, mod, ...) {
    dat$nlmixrRowNums <- seq_len(nrow(dat))
    .et <- suppressWarnings(rxode2::etTrans(
      dat,
      mod,
      addCmt = TRUE,
      dropUnits = TRUE,
      allTimeVar = TRUE,
      keep = "nlmixrRowNums",
      ...
    ))
    .row <- attr(class(.et), ".rxode2.lst")$keepL[[1]]$nlmixrRowNums
    .d <- as.data.frame(.et)
    .d$AMT <- .infPairRates(.et, .row)
    list(et = .et, d = .d)
  }

  test_that("only the rates of recorded pairs change, and only in the last bits", {
    .amt <- function(dat, mod) {
      .r <- .prep(dat, mod)
      list(old = .r$et$AMT, new = .r$d$AMT)
    }
    .a <- .amt(.nested, .sim)
    expect_equal(.a$new, .a$old, tolerance = 1e-12)
    .r <- .a$new[which(abs(.a$new) > 0)]
    # every start has exactly one stop of its rate
    expect_equal(sort(.r[.r > 0]), sort(-.r[.r < 0]), tolerance = 0)
    expect_equal(length(unique(abs(.r))), 2L)
    # infusions that do not overlap are left alone
    .a <- .amt(.dat(.inf(0, 30), .inf(12, 30)), .sim)
    expect_identical(.a$new, .a$old)
  })

  # steady-state doses that repeat (addl), each longer than its interval
  .ssAddl <- .dat(.inf(0, 200, ii = 12, ss = 1))
  .ssAddl$ADDL <- ifelse(.ssAddl$EVID == 1, 2, 0)
  # splitInfusion(): a lagged copy in each of two compartments
  .splitSim <- rxode2::rxode2({
    splitInfusion(central, central, c2)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    d/dt(c2) <- -0.2 * c2
    alag(central) <- 0.5
    alag(c2) <- 0.5
    cp <- (central + c2) / v
  })

  # the data prepared for a fit, solved as a fit solves it, against the original
  .checkData <- function(sim, dat, addlDropSs = TRUE) {
    .r <- .prep(dat, sim, addlDropSs = addlDropSs)
    .et <- .r$et
    .d <- .r$d
    expect_false(is.null(attr(.et, "rxInfPair")))
    expect_false(identical(.d$AMT, .et$AMT))
    # every record before a lagged steady-state start has the rate of a start
    .lead <- which(.d$EVID > 100 & .d$EVID %% 100 %in% c(8, 9, 12, 19))
    .key <- function(i) paste(.d$ID, .d$TIME, .d$EVID %/% 100, match(abs(.d$AMT), unique(abs(.d$AMT))))[i]
    expect_true(length(.lead) > 0L)
    expect_true(all(.key(.lead) %in% .key(which(.d$EVID %% 100 == 1 & .d$AMT > 0))))
    .p <- c(tcl = log(2), tv = log(20), tf = 0, eta.cl = 0, lagt = 0.5)
    .cp <- function(x) {
      suppressWarnings(rxode2::rxSolve(sim, .p, x, returnType = "data.frame", addlDropSs = addlDropSs))$cp
    }
    expect_equal(.cp(.d), .cp(dat), tolerance = 1e-5)
  }

  test_that("lagged steady-state doses whose addl repeats stay at steady state", {
    .checkData(.sim, .ssAddl, addlDropSs = FALSE)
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

  # rxode2 5.1.8 cannot solve these copies again once translated
  .skipSplit <- function() {
    skip_if_not(utils::packageVersion("rxode2") > "5.1.8")
  }

  test_that("splitInfusion() copies of a lagged steady-state dose", {
    .skipSplit()
    .checkData(.splitSim, .nestedSs)
    .checkData(.splitSim, .ssAddl)
  })

  # each row's rate kept apart by hand: rxSolve() then cannot mix up the stops
  .apart <- function(dat, sim, p, ...) {
    .solve <- function(x) {
      suppressWarnings(rxode2::rxSolve(sim, p, x, returnType = "data.frame", ...))$cp
    }
    .r <- .prep(dat, sim, ...)
    expect_false(is.null(attr(.r$et, "rxInfPair")))
    .e <- 1 + (seq_len(nrow(dat)) - 1) * 1e-7
    dat$AMT <- dat$AMT * .e
    dat$RATE <- dat$RATE * .e
    expect_equal(.solve(.r$d), .solve(dat), tolerance = 1e-5)
  }

  test_that("a plain infusion at the time and rate of a lagged steady-state one", {
    .p <- c(tcl = log(2), tv = log(20), tf = 0, eta.cl = 0, lagt = 0.5)
    .ss <- .inf(3, 60, ii = 12, ss = 1)
    .apart(.dat(.ss, .inf(3, 30)), .sim, .p)
    .apart(.dat(.inf(3, 30), .ss), .sim, .p)
    # at the time of a repeat that stays at steady state
    .d <- rbind(.ssAddl, transform(.ssAddl[.ssAddl$EVID == 1, ], TIME = 12, AMT = 30, II = 0, SS = 0, ADDL = 0))
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .apart(.d, .sim, .p, addlDropSs = FALSE)
    # in both compartments of a split
    .skipSplit()
    .apart(.dat(.ss, .inf(3, 30), .inf(4, 10)), .splitSim, .p[c("tcl", "tv", "eta.cl")])
  })

  test_that("each addl repeat's lead records go with the repeat's own start", {
    .p <- c(tcl = log(2), tv = log(20), tf = 0, eta.cl = 0, lagt = 0.5)
    # repeats that keep their covariates carry the row number of their dose
    .apart(.ssAddl, .sim, .p, addlDropSs = FALSE, addlKeepsCov = TRUE)
    # two series of one rate and interval
    .d <- .dat(.inf(0, 60, ii = 12, ss = 1), .inf(0, 30, ii = 12))
    .d$ADDL <- ifelse(.d$EVID == 1, 2, 0)
    .apart(.d, .sim, .p, addlDropSs = FALSE, addlKeepsCov = TRUE)
    # rxode2 5.1.8 has no link from a repeat to its dose
    skip_if_not(utils::packageVersion("rxode2") > "5.1.8")
    .apart(.d, .sim, .p, addlDropSs = FALSE)
  })

  test_that("copies of one steady-state dose keep a common rate", {
    # c2 has a recorded pair and central has none; rxode2 keeps the lagged copy
    # in c2 through the reset of the one in central by their equal rate
    .copySim <- rxode2::rxode2({
      splitInfusion(central, central, c2)
      d/dt(central) <- -0.1 * central
      d/dt(c2) <- -0.2 * c2
      alag(central) <- 0.5
      alag(c2) <- 1
      cp <- central + 3 * c2
    })
    .d <- .dat(.inf(0, 60), .inf(1, 20), .inf(8, 60, ii = 12, ss = 1))
    .d$CMT <- ifelse(.d$EVID == 1 & .d$SS == 0, "c2", "central")
    .r <- .prep(.d, .copySim, ssAtDoseTime = FALSE)
    .w <- .r$d$TIME == 8 & .r$d$EVID > 100 & .r$d$ID == 1
    expect_equal(sum(.w), 2L)
    expect_length(unique(.r$d$AMT[.w]), 1L)
    expect_false(identical(.r$d$AMT, .r$et$AMT))
    .apart(.d, .copySim, NULL, ssAtDoseTime = FALSE)
  })

  test_that("steady-state doses given together in two compartments share a rate", {
    .twoSim <- rxode2::rxode2({
      d/dt(central) <- -0.1 * central
      d/dt(c2) <- -0.2 * c2
      alag(central) <- 0.5
      alag(c2) <- 1
      cp <- central + 3 * c2
    })
    .cp <- function(x) {
      suppressWarnings(rxode2::rxSolve(.twoSim, x, returnType = "data.frame", ssAtDoseTime = FALSE))$cp
    }
    .same <- function(d, cmt) {
      d$CMT <- "central"
      d$CMT[d$EVID == 1] <- cmt
      .r <- .prep(d, .twoSim, ssAtDoseTime = FALSE)
      expect_false(is.null(attr(.r$et, "rxInfPair")))
      expect_equal(.cp(.r$d), .cp(d), tolerance = 1e-5)
    }
    # equal rate and interval, different durations
    .d <- .dat(.inf(0, 60), .inf(1, 20), .inf(8, 60, ii = 12, ss = 1), .inf(8, 30, ii = 12, ss = 1))
    .same(.d, c("c2", "c2", "central", "c2"))
    # one given by its duration
    .d$DUR <- 0
    .w <- .d$EVID == 1 & .d$AMT == 30
    .d$DUR[.w] <- 3
    .d$RATE[.w] <- 0
    .same(.d, c("c2", "c2", "central", "c2"))
    # two in one of the compartments
    .d <- .dat(.inf(8, 30, ii = 12, ss = 1), .inf(8, 60, ii = 12, ss = 1), .inf(8, 60, ii = 12, ss = 1))
    .same(.d, c("central", "central", "c2"))
  })

  test_that("the rates add up to exactly 0 after the last stop", {
    .d <- .nested
    .d$RATE <- .d$RATE / 3
    .r <- .prep(.d, .sim)
    .et <- .r$et
    .amt <- .r$d$AMT
    for (.i in 1:3) {
      expect_identical(Reduce(`+`, .amt[.et$ID == .i & .et$EVID > 100], 0), 0)
    }
    # numbered within the subject: the same rates for each
    expect_identical(.amt[.et$ID == 1], .amt[.et$ID == 3])
  })

  # relative to the peak, data prepared for a fit against the original
  .err <- function(dat, tf, lagt = 0) {
    .r <- .prep(dat, .sim)
    .et <- .r$et
    .d <- .r$d
    # rates that differ stay different, and hardly change
    .r <- which(.d$EVID > 100)
    .pair <- unique(data.frame(old = abs(.et$AMT[.r]), new = abs(.d$AMT[.r]), id = .d$ID[.r]))
    expect_false(anyDuplicated(.pair[, c("new", "id")]) > 0)
    expect_equal(.d$AMT, .et$AMT, tolerance = 1e-11)
    .p <- c(tcl = log(2), tv = log(20), tf = tf, eta.cl = 0, lagt = lagt)
    .s <- lapply(list(.d, dat), function(x) {
      suppressWarnings(rxode2::rxSolve(.sim, .p, x, returnType = "data.frame"))$cp
    })
    max(abs(.s[[1]] - .s[[2]])) / max(abs(.s[[2]]))
  }

  test_that("rates that differ only in the last bits stay different", {
    .d <- .dat(.inf(0, 60), .inf(1, 15), .inf(1, 15))
    .d$RATE[.d$EVID == 1] <- rep(c(3, 0.3 / 0.1, 0.3 / 0.1), 3)
    expect_false(3 == 0.3 / 0.1)
    expect_lt(.err(.d, log(0.5)), 1e-5)
    # around a power of 2, one rate without a recorded pair
    .b <- c(4 - 2^-51, 4, 4 + 2^-50)
    .d <- .dat(.inf(0, 60), .inf(1, 15), .inf(1, 40), .inf(2, 9))
    .d$RATE[.d$EVID == 1] <- rep(.b[c(1, 1, 2, 3)], 3)
    expect_lt(.err(.d, log(0.5)), 1e-5)
  })

  test_that("random regimens with RATE = AMT / DUR", {
    withr::with_seed(2482, {
      for (.i in 1:25) {
        .n <- sample(3:6, 1)
        .dur <- sample(c(0.1, 0.3, 0.7, 1.1, 2.3, 6), .n, replace = TRUE)
        .k <- sample(c(3, 7, 10), .n, replace = TRUE, prob = c(3, 1, 1))
        .d <- do.call(.dat, lapply(seq_len(.n), function(i) .inf(sample(0:4, 1) / 2, .k[i] * .dur[i])))
        .w <- which(.d$EVID == 1)
        # the duration, from the amount and one of the three rates, with its round-off
        .d$RATE[.w] <- .d$AMT[.w] / (.d$AMT[.w] / sample(c(3, 7, 10), length(.w), replace = TRUE))
        expect_lt(.err(.d, log(0.5), lagt = sample(c(0, 0.5), 1)), 1e-5)
      }
    })
  })
})
