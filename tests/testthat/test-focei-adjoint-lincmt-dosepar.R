# adjointGrad = TRUE on linCmt() models with an estimated f(), alag(), rate() or dur(): no decline, and the forward
# gradient of the same model written as ODEs.  Both gradients are taken at the ODE model's etas (no inner iterations): the
# inner problem of a linCmt() model has no sensitivity to rate() and dur() yet, so its own etas would differ.  A fit is
# therefore solved as ODEs or declined; the tests of the sweep itself switch both off (.dpSweepOnly()).
.dpSweepOnly <- function(env = parent.frame()) {
  local_mocked_bindings(
    .foceiLinCmtInnerDoses = function() TRUE,
    .linCmtDoseNoSens = function(...) NULL,
    .env = env
  )
}

# the model f with one more line before cp
.dpLine <- function(f, line) {
  .t <- sub("cp <- ", paste0(line, "\ncp <- "), paste(deparse(body(f)), collapse = "\n"), fixed = TRUE)
  eval(str2lang(paste0("function() ", .t)))
}

# doses: list(time, amount, compartment, rate)
.dpData <- function(oral, doses, n = 2L) {
  set.seed(7)
  .obs <- c(0.5, 1, 2, 4, 6, 9, 12, 18, 24)
  do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      .dv <- 100 / exp(3.45) * exp(-0.1 * .obs) * exp(rnorm(length(.obs), 0, 0.3)) + 0.2
      .o <- data.frame(ID = i, TIME = .obs, EVID = 0, AMT = 0, CMT = 1 + oral, RATE = 0, DV = .dv)
      .d <- do.call(
        rbind,
        lapply(doses, function(.x) {
          data.frame(ID = i, TIME = .x[1], EVID = 1, AMT = .x[2], CMT = .x[3], RATE = .x[4], DV = NA)
        })
      )
      .z <- rbind(.d, .o)
      .z[order(.z$TIME), ]
    })
  )
}

.dpCases <- function(oral) {
  .ce <- 1 + oral
  .r <- list(
    f = list(c(f = "central"), list(c(0, 100, .ce, 0), c(7, 60, .ce, 0))),
    alag = list(c(alag = "central"), list(c(0, 100, .ce, 0), c(7, 60, .ce, 0))),
    rate = list(c(rate = "central"), list(c(0, 100, .ce, -1), c(7, 60, .ce, -1))),
    dur = list(c(dur = "central"), list(c(0, 100, .ce, -2), c(7, 60, .ce, -2))),
    fRate = list(c(f = "central"), list(c(0, 100, .ce, 40), c(5, 60, .ce, 10))),
    # equal rates, the second infusion ends first: each stop belongs to its own start
    fInside = list(c(f = "central"), list(c(0, 100, .ce, 10), c(2.2, 30, .ce, 10))),
    rateAll = list(c(f = "central", alag = "central", rate = "central"), list(c(0, 100, .ce, -1), c(3, 60, .ce, -1))),
    durAll = list(c(f = "central", alag = "central", dur = "central"), list(c(0, 100, .ce, -2), c(1, 60, .ce, -2)))
  )
  if (oral) {
    .r$depot <- list(c(f = "depot", alag = "depot"), list(c(0, 100, 1, 0), c(7, 60, 1, 0)))
    .r$both <- list(
      c(f = "depot", alag = "depot", dur = "central"),
      list(c(0, 100, 1, 0), c(0, 50, 2, -2), c(7, 60, 1, 0))
    )
  }
  .r
}

test_that("adjointGrad serves an estimated f(), alag(), rate() and dur() of linCmt() models", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .dpSweepOnly()
  for (.s in list(c(1, 0, 2), c(1, 1, 1), c(2, 0, 1), c(2, 1, 2), c(3, 0, 2), c(3, 1, 1))) {
    .cs <- .dpCases(.s[2])
    for (.n in names(.cs)) {
      .l <- paste(.n, "ncmt", .s[1], "oral", .s[2])
      .d <- .dpData(.s[2], .cs[[.n]][[2]])
      .o <- .dpModel(.s[1], .s[2], .cs[[.n]][[1]], ode = TRUE)
      .eta <- .lcAdjFit(.o, .d, FALSE)$eta
      .f <- .lcAdjFit(.o, .d, FALSE, .s[3], .eta)
      .a <- .lcAdjFit(.dpModel(.s[1], .s[2], .cs[[.n]][[1]]), .d, TRUE, .s[3], .eta)
      expect_false(.a$declined, label = .l)
      expect_gt(.a$n, 0L, label = .l)
      expect_lt(.lcAdjRel(.a, .f), 1e-8, label = .l)
    }
  }
})

test_that("FOCE with a variance that depends on f: the eta = 0 solve carries the dose parameters too", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .dpSweepOnly()
  skip_if_not(.foceiAdjointRxOk(), "rxode2 without the discrete adjoint")
  .cs <- .dpCases(1L)
  # a subject that FOCE's Newton step gives up on is differenced on every route (also for the ODE model), so it is no
  # reference: the last two need the combined error, and rateAll the first subject only
  .prop <- "prop(add.sd)"
  .comb <- "add(add.sd) + prop(prop.sd)"
  .err <- c(f = .prop, alag = .prop, rate = .prop, dur = .prop, rateAll = .comb, durAll = .comb)
  for (.n in names(.err)) {
    .d <- .dpData(1L, .cs[[.n]][[2]], n = if (.n == "rateAll") 1L else 2L)
    .o <- .dpModel(1L, 1L, .cs[[.n]][[1]], ode = TRUE, err = .err[[.n]])
    .eta <- .lcAdjFit(.o, .d, FALSE, est = "foce")$eta
    .f <- .lcAdjFit(.o, .d, FALSE, eta = .eta, est = "foce")
    .a <- .lcAdjFit(.dpModel(1L, 1L, .cs[[.n]][[1]], err = .err[[.n]]), .d, TRUE, eta = .eta, est = "foce")
    expect_equal(.f$newton, 0, label = .n)
    expect_false(.a$declined, label = .n)
    expect_gt(.a$n, 0L, label = .n)
    expect_lt(.lcAdjRel(.a, .f), 1e-8, label = .n)
  }
})

test_that("a replace or multiply record takes f() as the solve applies it, fixed or estimated", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .dpSweepOnly()
  # no f(central), a fixed one, one that changes with time (both held by the solve's amounts), an estimated one
  .half <- "f(central) <- 0.5"
  .move <- "f(central) <- 0.5 + 0.02 * t"
  for (.s in list(c(1, 0, 1), c(2, 1, 2), c(3, 0, 1))) {
    .ce <- 1 + .s[2]
    for (.f in c("none", .half, .move, "est")) {
      .par <- if (.f == "est") c(f = "central") else character(0)
      .m <- lapply(c(FALSE, TRUE), function(ode) {
        .x <- .dpModel(.s[1], .s[2], .par, ode = ode)
        if (.f %in% c("none", "est")) .x else .dpLine(.x, .f)
      })
      # 5: replace, 6: multiply; the last one is tied with a dose, and an observation at its time follows it
      for (.e in list(c(5, 30), c(6, 0.4), c(6, 0.4, 60))) {
        .d <- .dpData(.s[2], list(c(0, 100, 1, 0)))
        .ev <- data.frame(ID = 1:2, TIME = 6, EVID = .e[1], AMT = .e[2], CMT = .ce, RATE = 0, DV = NA)
        if (length(.e) == 3L) {
          .ev <- rbind(.ev, transform(.ev, EVID = 1, AMT = .e[3]))
        }
        .d <- rbind(.ev, .d)
        .d <- .d[order(.d$ID, .d$TIME), ]
        .l <- paste(.f, "evid", paste(.e, collapse = " "), "ncmt", .s[1], "oral", .s[2])
        .eta <- .lcAdjFit(.m[[2]], .d, FALSE)$eta
        .o <- .lcAdjFit(.m[[2]], .d, FALSE, .s[3], .eta)
        .a <- tryCatch(.lcAdjFit(.m[[1]], .d, TRUE, .s[3], .eta), error = conditionMessage)
        # the inner problem reads NA for an estimated f() after such a record until it has the dose sensitivities: the
        # fit then fails on the forward gradient too, whatever the sweep does
        if (.f == "est" && is.character(.a)) {
          expect_identical(
            tryCatch(.lcAdjFit(.m[[1]], .d, FALSE, .s[3], .eta), error = conditionMessage),
            .a,
            label = .l
          )
          next
        }
        expect_false(is.character(.a), label = .l)
        expect_false(.a$declined, label = .l)
        expect_gt(.a$n, 0L, label = .l)
        expect_lt(.lcAdjRel(.a, .o), 1e-8, label = .l)
      }
    }
  }
})

test_that("an eta the inner problem has no linCmt() sensitivity to declines the sweep with a message", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .dpSweepOnly()
  local_mocked_bindings(.foceiLinCmtInnerDoses = function() FALSE)
  .why <- function(pars, doses) {
    .ui <- rxode2::rxode2(.dpModel(1L, 0L, pars))
    .foceiLinCmtInnerDoseWhy(.ui, .foceiAdjointFacts(.ui, .dpData(0L, doses)))
  }
  .bolus <- list(c(0, 100, 1, 0))
  .rate <- list(c(0, 100, 1, 40))
  expect_match(.why(c(rate = "central"), list(c(0, 100, 1, -1))), "rate(central)", fixed = TRUE)
  expect_match(.why(c(dur = "central"), list(c(0, 100, 1, -2))), "dur(central)", fixed = TRUE)
  expect_match(.why(c(f = "central"), .rate), "f(central)", fixed = TRUE)
  expect_null(.why(c(f = "central"), .bolus))
  expect_null(.why(c(alag = "central"), .rate))
  expect_null(.why(c(rate = "central"), .bolus))
  .a <- .lcAdjFit(.dpModel(1L, 0L, c(rate = "central")), .dpData(0L, list(c(0, 100, 1, -1))), TRUE)
  expect_true(.a$declined)
})

test_that("a fixed f() that reads the dose history is taken as the solve applied it to a multiply record", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  # an observation at the time of the record, and a dose after it, which moves the history on
  .d <- .dpData(1L, list(c(0, 100, 1, 0), c(12, 60, 2, 0)))
  .d <- rbind(data.frame(ID = 1:2, TIME = 6, EVID = 6, AMT = 0.4, CMT = 2, RATE = 0, DV = NA), .d)
  .d <- .d[order(.d$ID, .d$TIME), ]
  for (.f in c("1 / (1 + 0.3 * dosenum())", "0.5 + 0.1 * podo0(central) / 100", "0.5 + 0.01 * tad()")) {
    .m <- lapply(c(FALSE, TRUE), function(ode) {
      .dpLine(.dpModel(1L, 1L, character(0), ode = ode), paste("f(central) <-", .f))
    })
    .eta <- .lcAdjFit(.m[[2]], .d, FALSE)$eta
    .o <- .lcAdjFit(.m[[2]], .d, FALSE, eta = .eta)
    .a <- .lcAdjFit(.m[[1]], .d, TRUE, eta = .eta)
    expect_gt(.a$n, 0L, label = .f)
    expect_lt(.lcAdjRel(.a, .o), 1e-8, label = .f)
  }
})

test_that("steady-state doses beside alag() and estimated dose parameters are served, also with FOCE", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .dpSweepOnly()
  # one steady-state dose of each kind: bolus (f(), a fixed alag()), modeled rate and modeled duration
  .cases <- list(
    f = list(c(f = "central"), 0, "f(central) <- 0.5"),
    estF = list(c(f = "central"), 0, NULL),
    alag = list(character(0), 0, "alag(central) <- 0.5"),
    estAlag = list(c(alag = "central"), 0, NULL),
    rate = list(c(rate = "central"), -1, NULL),
    dur = list(c(dur = "central"), -2, NULL)
  )
  for (.n in names(.cases)) {
    .x <- .cases[[.n]]
    .d <- .dpData(0L, list(c(0, 100, 1, .x[[2]])))
    .d$SS <- as.integer(.d$EVID == 1)
    .d$II <- 12 * .d$SS
    .m <- lapply(c(FALSE, TRUE), function(ode) {
      .y <- .dpModel(1L, 0L, if (.n %in% c("f", "alag")) character(0) else .x[[1]], ode = ode)
      if (is.null(.x[[3]])) .y else .dpLine(.y, .x[[3]])
    })
    for (.est in c("focei", "foce")) {
      .l <- paste(.n, .est)
      .eta <- .lcAdjFit(.m[[2]], .d, FALSE, est = .est)$eta
      .o <- .lcAdjFit(.m[[2]], .d, FALSE, eta = .eta, est = .est)
      .a <- .lcAdjFit(.m[[1]], .d, TRUE, eta = .eta, est = .est)
      expect_false(.a$declined, label = .l)
      expect_gt(.a$n, 0L, label = .l)
      expect_lt(.lcAdjRel(.a, .o), 1e-7, label = .l)
    }
  }
})

# The symbolic second-order expansion reads 0 for a parameter that moves a dose, so these keep differences
test_that("the Laplace objective of a linCmt() model with a lag is the ODE model's, also with fast = TRUE", {
  skip_on_cran()
  skip_if_not_installed("rxode2lincmt")
  .d <- .dpData(1L, list(c(0, 100, 1, 0)))
  .obj <- function(ode, fast) {
    .m <- .dpLine(.dpModel(1L, 1L, c(alag = "depot"), ode = ode), "f(depot) <- 1")
    .nlmixr(
      .m,
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, fast = fast, maxOuterIterations = 0L)
    )$objective
  }
  .o <- .obj(TRUE, FALSE)
  for (.fast in c(FALSE, TRUE)) {
    expect_equal(.obj(FALSE, .fast), .o, tolerance = 1e-3, label = paste("fast", .fast))
  }
})

test_that("a fixed f() with a bolus at the time of a steady-state dose", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .m <- lapply(c(FALSE, TRUE), function(ode) {
    .dpLine(.dpModel(1L, 0L, character(0), ode = ode), "f(central) <- 0.5")
  })
  # an observation at the time of both, and 80 beside the steady-state dose of 100
  .d <- .dpData(0L, list(c(0, 100, 1, 0), c(12, 100, 1, 0), c(12, 80, 1, 0)))
  for (.ss in 1:2) {
    .d$SS <- ifelse(.d$TIME == 12 & .d$AMT == 100, .ss, 0)
    .d$II <- ifelse(.d$SS > 0, 12, 0)
    .eta <- .lcAdjFit(.m[[2]], .d, FALSE)$eta
    .o <- .lcAdjFit(.m[[2]], .d, FALSE, eta = .eta)
    .a <- .lcAdjFit(.m[[1]], .d, TRUE, eta = .eta)
    expect_gt(.a$n, 0L, label = paste("ss", .ss))
    expect_lt(.lcAdjRel(.a, .o), 1e-8, label = paste("ss", .ss))
  }
})

test_that("a dose parameter that reads a linCmt() amount declines, one that names a compartment does not", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .why <- function(line) {
    attr(.foceiLinCmtAdjOk(rxode2::rxode2(.dpLine(.dpModel(1L, 1L, character(0)), line))), "reason")
  }
  expect_match(.why("f(depot) <- 0.5 + 0.005 * central"), "f(depot) reads a linCmt() amount", fixed = TRUE)
  expect_match(.why("alag(depot) <- 0.5 + 0.005 * central"), "alag(depot) reads a linCmt() amount", fixed = TRUE)
  # through a variable that also moves with an eta
  expect_match(.why("c0 <- central / v\nf(depot) <- 0.5 + 0.1 * c0"), "f(depot) reads a linCmt() amount", fixed = TRUE)
  expect_null(.why("f(central) <- 0.5 + 0.1 * podo0(central) / 100"))
  expect_null(.why("f(depot) <- 0.5"))
  .a <- .lcAdjFit(
    .dpLine(.dpModel(1L, 1L, character(0)), "f(depot) <- 0.5 + 0.005 * central"),
    .dpData(1L, list(c(0, 100, 1, 0), c(5, 80, 1, 0))),
    TRUE
  )
  expect_true(.a$declined)
})

test_that("a replace or multiply record that a reset cancels leaves the gradient alone", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .m <- lapply(c(FALSE, TRUE), function(ode) {
    .dpLine(.dpModel(1L, 1L, character(0), ode = ode), "alag(central) <- 2")
  })
  # the record at 5 would arrive at 7; the reset at 6 cancels it (resetCancelsPending = TRUE, the default)
  .d <- .dpData(1L, list(c(0, 100, 1, 0), c(6, 100, 1, 0)))
  .d$EVID[.d$TIME == 6 & .d$EVID == 1] <- 4
  for (.r in list(c(5, 30), c(6, 0.4))) {
    .x <- rbind(data.frame(ID = 1:2, TIME = 5, EVID = .r[1], AMT = .r[2], CMT = 2, RATE = 0, DV = NA), .d)
    .x <- .x[order(.x$ID, .x$TIME), ]
    .eta <- .lcAdjFit(.m[[2]], .x, FALSE)$eta
    .o <- .lcAdjFit(.m[[2]], .x, FALSE, eta = .eta)
    .a <- .lcAdjFit(.m[[1]], .x, TRUE, eta = .eta)
    expect_gt(.a$n, 0L, label = paste("evid", .r[1]))
    expect_lt(.lcAdjRel(.a, .o), 1e-8, label = paste("evid", .r[1]))
  }
})

# every subject's doses classic EVID 111: SS = 3 (a bolus into central, on top of the state)
.dpSs3 <- function(d, id = unique(d$ID), ii = 12) {
  .w <- d$EVID == 1 & d$ID %in% id
  d$II <- ifelse(.w, ii, 0)
  d$EVID[.w] <- 111
  d
}

test_that("the kind of a dose is read from the translated records: DUR = -1 / -2, split doses, classic SS = 3", {
  skip_on_cran()
  local_mocked_bindings(.foceiLinCmtInnerDoses = function() FALSE)
  .why <- function(f, d) {
    .ui <- rxode2::rxode2(f)
    .foceiLinCmtInnerDoseWhy(.ui, .foceiAdjointFacts(.ui, d))
  }
  .d <- .dpData(0L, list(c(0, 100, 1, 0)))
  .d$DUR <- ifelse(.d$EVID == 1, -1, 0)
  expect_match(.why(.dpModel(1L, 0L, c(rate = "central")), .d), "rate(central)", fixed = TRUE)
  .d$DUR <- ifelse(.d$EVID == 1, -2, 0)
  expect_match(.why(.dpModel(1L, 0L, c(dur = "central")), .d), "dur(central)", fixed = TRUE)
  # a bolus into the depot that the model splits into a modeled infusion of central (rxode2 takes the directive in
  # an ODE model only)
  .split <- .dpLine(.dpModel(1L, 1L, c(dur = "central"), ode = TRUE), "splitBolusInfusion(depot, depot, central)")
  .k <- .foceiAdjointFacts(rxode2::rxode2(.split), .dpData(1L, list(c(0, 100, 1, 0))))$doseCmt
  expect_true(.k$central$infModelDur)
  expect_true(.k$depot$bolus)
})

test_that("a kernel that does not apply f() to a multiply record is named by what it lacks", {
  skip_on_cran()
  skip_if_not_installed("rxode2lincmt")
  skip_if_not(
    exists(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE),
    "rxode2lincmt without .linCmtCapabilities()"
  )
  withr::local_options(nlmixr2est.lincmtEntries = NULL)
  testthat::local_mocked_bindings(
    .linCmtCapabilities = function() c("etaOrder1", "sameTimeObs", "adjSteadyState", "adjEvents"),
    .package = "rxode2lincmt"
  )
  .ok <- .foceiLinCmtEntriesOk()
  expect_false(isTRUE(.ok))
  expect_match(attr(.ok, "reason"), "adjApplied", fixed = TRUE)
})

test_that("a subject FOCE's solves refuse counts as refused, not only as one its Newton step skipped", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  skip_if_not(.foceiAdjointRxOk(), "rxode2 without the discrete adjoint")
  # the sweep refuses, at run time, an iterated steady state (dose <= 0) that stopped before it was one
  .dpSweepOnly()
  .d <- .dpSs3(.dpData(0L, list(c(0, -100, 1, 0))), id = 1L)
  # a clearance so small that 1000 cycles do not reach the steady state
  .m <- .dpModel(1L, 0L, c(f = "central"), err = "add(add.sd) + prop(prop.sd)")
  .m <- eval(str2lang(paste0(
    "function() ",
    sub("exp(tcl + eta.cl)", "exp(tcl + eta.cl - 9)", paste(deparse(body(.m)), collapse = "\n"), fixed = TRUE)
  )))
  .a <- .lcAdjFit(.m, .d, TRUE, est = "foce")
  expect_true(.a$declined)
  expect_equal(.a$n, 0L)
})

test_that("a setup whose linCmt() slots do not fit is refused when it is loaded", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  skip_if_not(.foceiAdjointRxOk(), "rxode2 without the discrete adjoint")
  .st <- NULL
  .orig <- .foceiGradPooledSetup
  local_mocked_bindings(.foceiGradPooledSetup = function(...) {
    .r <- .orig(...)
    if (!is.null(.r$cols$lc)) {
      .st <<- .r
    }
    .r
  })
  .lcAdjFit(.dpModel(1L, 0L, character(0)), .dpData(0L, list(c(0, 100, 1, 0))), TRUE)
  expect_true(foceiGradPooledSetupLoad_(.st))
  .bad <- list(
    used0 = function(l) replace(l, "used", list(replace(l$used, 1L, 0L))),
    usedBig = function(l) replace(l, "used", list(replace(l$used, 1L, 99L))),
    usedTwice = function(l) replace(l, "used", list(rep(2L, length(l$used)))),
    d = function(l) replace(l, "d", list(l$d[-1L])),
    at = function(l) replace(l, "at", list(replace(l$at, 2L, 99L))),
    r = function(l) replace(l, "r", list(l$r[-1L])),
    lane = function(l) replace(l, "nLane", list(0L)),
    slot = function(l) replace(l, "slot", list(l$slot[-1L])),
    nDir = function(l) replace(l, "nDir", list(l$nDir + 1L)),
    ncmt = function(l) replace(l, "ncmt", list(7L))
  )
  for (.n in names(.bad)) {
    .s <- .st
    .s$cols$lc <- .bad[[.n]](.s$cols$lc)
    expect_false(foceiGradPooledSetupLoad_(.s), label = .n)
  }
})

# No derivative exists there: every route returns the one-sided one of rxode2's record order (nlmixr2/rxode2#2928)
test_that("an observation exactly at an estimated lagged bolus takes the side the ODE adjoint takes", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  skip_if_not(.foceiAdjointRxOk(), "rxode2 without the discrete adjoint")
  # alag = exp(0 + eta.lag) = 1 at eta = 0, the time of the second observation
  .model <- function(ode, err) {
    .f <- .dpModel(1L, 0L, c(alag = "central"), ode = ode, err = err)
    .t <- paste(deparse(body(.f)), collapse = "\n")
    eval(str2lang(paste0("function() ", sub("talagcentral <- -0.9", "talagcentral <- 0", .t, fixed = TRUE))))
  }
  .d <- .dpData(0L, list(c(0, 100, 1, 0)))
  .eta <- matrix(0, 2, 3)
  for (.est in c("focei", "foce")) {
    for (.err in c("add(add.sd)", "prop(add.sd)")) {
      .f <- .lcAdjFit(.model(TRUE, .err), .d, FALSE, eta = .eta, est = .est)
      .o <- .lcAdjFit(.model(TRUE, .err), .d, TRUE, eta = .eta, est = .est)
      .a <- .lcAdjFit(.model(FALSE, .err), .d, TRUE, eta = .eta, est = .est)
      .l <- paste(.est, .err)
      expect_gt(.a$n, 0L, label = .l)
      expect_lt(.lcAdjRel(.a, .o), 1e-8, label = .l)
      expect_lt(.lcAdjRel(.a, .f), 1e-8, label = .l)
    }
  }
})
