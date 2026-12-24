# adjointGrad = TRUE on linCmt() models with an estimated f(), alag(), rate() or dur(): no decline, and the forward
# gradient of the same model written as ODEs.  Both gradients are taken at the ODE model's etas (no inner iterations): the
# inner problem of a linCmt() model has no sensitivity to rate() and dur() yet, so its own etas would differ.  A fit is
# declined for that reason (last test); the tests of the sweep itself lift the decline.
.dpModel <- function(ncmt, oral, pars, ode = FALSE, err = "add(add.sd)") {
  .val <- c(f = -0.3, alag = -0.9, rate = 3, dur = 0.6)
  .ini <- c("tcl <- 1", "tv <- 3.45", "eta.cl ~ 0.09", "eta.v ~ 0.05", "add.sd <- 0.7")
  if (grepl("prop.sd", err, fixed = TRUE)) {
    .ini <- c(.ini, "prop.sd <- 0.2")
  }
  .mod <- c("cl <- exp(tcl + eta.cl)", "v <- exp(tv + eta.v)")
  .par <- c(if (oral) c(ka = 0.1), if (ncmt >= 2) c(q = 0.5, vp = 3.9), if (ncmt >= 3) c(q2 = 0.1, vp2 = 3.2))
  for (.n in names(.par)) {
    .ini <- c(.ini, paste0("t", .n, " <- ", .par[[.n]]), paste0("eta.", .n, " ~ 0.05"))
    .mod <- c(.mod, paste0(.n, " <- exp(t", .n, " + eta.", .n, ")"))
  }
  .dose <- character(0)
  for (.i in seq_along(pars)) {
    .n <- paste0(names(pars)[.i], pars[[.i]])
    .ini <- c(.ini, paste0("t", .n, " <- ", .val[[names(pars)[.i]]]), paste0("eta.", .n, " ~ 0.05"))
    .dose <- c(.dose, paste0(names(pars)[.i], "(", pars[[.i]], ") <- exp(t", .n, " + eta.", .n, ")"))
  }
  .cp <- if (ode) {
    c(
      if (oral) "d/dt(depot) <- -ka * depot",
      paste0(
        "d/dt(central) <- ",
        if (oral) "ka * depot",
        " - cl / v * central",
        if (ncmt >= 2) " - q / v * central + q / vp * peripheral1",
        if (ncmt >= 3) " - q2 / v * central + q2 / vp2 * peripheral2"
      ),
      if (ncmt >= 2) "d/dt(peripheral1) <- q / v * central - q / vp * peripheral1",
      if (ncmt >= 3) "d/dt(peripheral2) <- q2 / v * central - q2 / vp2 * peripheral2",
      .dose,
      "cp <- central / v"
    )
  } else {
    c(.dose, "cp <- linCmt()")
  }
  eval(str2lang(paste0(
    "function() {\n ini({\n",
    paste(.ini, collapse = "\n"),
    "\n })\n model({\n",
    paste(c(.mod, .cp, paste("cp ~", err)), collapse = "\n"),
    "\n })\n }"
  )))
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

.dpGrad <- function(f, dat, adj, cores = 1L, eta = NULL, est = "focei") {
  .g <- NULL
  .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    fn(par)
    .g <<- gr(par)
    list(x = par, convergence = 0L, message = "hook")
  }
  .msg <- character(0)
  .fit <- withCallingHandlers(
    suppressWarnings(nlmixr2(
      f,
      dat,
      est,
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        etaMat = eta,
        maxInnerIterations = if (is.null(eta)) 1000L else 0L,
        resetEtaP = if (is.null(eta)) 0.15 else 0,
        etaPolish = "none",
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = cores),
        outerOpt = .hook,
        sigdig = 8
      )
    )),
    message = function(c) {
      .msg <<- c(.msg, conditionMessage(c))
      invokeRestart("muffleMessage")
    }
  )
  list(
    g = .g,
    eta = as.matrix(.fit$eta[, -1]),
    n = .fit$env$nAdjSeeded,
    newton = .fit$env$nNewtonFail[["maxit"]],
    declined = any(grepl("declin|does not apply|not covered|fitting as with adjointGrad", .msg))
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
  local_mocked_bindings(.foceiLinCmtInnerDoses = function() TRUE)
  for (.s in list(c(1, 0, 2), c(1, 1, 1), c(2, 0, 1), c(2, 1, 2), c(3, 0, 2), c(3, 1, 1))) {
    .cs <- .dpCases(.s[2])
    for (.n in names(.cs)) {
      .l <- paste(.n, "ncmt", .s[1], "oral", .s[2])
      .d <- .dpData(.s[2], .cs[[.n]][[2]])
      .o <- .dpModel(.s[1], .s[2], .cs[[.n]][[1]], ode = TRUE)
      .eta <- .dpGrad(.o, .d, FALSE)$eta
      .f <- .dpGrad(.o, .d, FALSE, .s[3], .eta)
      .a <- .dpGrad(.dpModel(.s[1], .s[2], .cs[[.n]][[1]]), .d, TRUE, .s[3], .eta)
      expect_false(.a$declined, label = .l)
      expect_gt(.a$n, 0L, label = .l)
      expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8, label = .l)
    }
  }
})

test_that("FOCE with a variance that depends on f: the eta = 0 solve carries the dose parameters too", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  local_mocked_bindings(.foceiLinCmtInnerDoses = function() TRUE)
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
    .eta <- .dpGrad(.o, .d, FALSE, est = "foce")$eta
    .f <- .dpGrad(.o, .d, FALSE, eta = .eta, est = "foce")
    .a <- .dpGrad(.dpModel(1L, 1L, .cs[[.n]][[1]], err = .err[[.n]]), .d, TRUE, eta = .eta, est = "foce")
    expect_equal(.f$newton, 0, label = .n)
    expect_false(.a$declined, label = .n)
    expect_gt(.a$n, 0L, label = .n)
    expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8, label = .n)
  }
})

test_that("a replace or multiply record takes f() as the solve applies it, fixed or estimated", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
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
        .eta <- .dpGrad(.m[[2]], .d, FALSE)$eta
        .o <- .dpGrad(.m[[2]], .d, FALSE, .s[3], .eta)
        .a <- tryCatch(.dpGrad(.m[[1]], .d, TRUE, .s[3], .eta), error = conditionMessage)
        # an rxode2lincmt without "doseSens" reads NA for the inner problem's f() after such a record: the fit then
        # fails on the forward gradient too, whatever the sweep does.  With "doseSens" it must fit.
        if (.f == "est" && is.character(.a) && !"doseSens" %in% rxode2lincmt::.linCmtCapabilities()) {
          expect_identical(tryCatch(.dpGrad(.m[[1]], .d, FALSE, .s[3], .eta), error = conditionMessage), .a, label = .l)
          next
        }
        expect_false(is.character(.a), label = .l)
        expect_false(.a$declined, label = .l)
        expect_gt(.a$n, 0L, label = .l)
        expect_lt(max(abs(.a$g - .o$g) / (abs(.o$g) + 1)), 1e-8, label = .l)
      }
    }
  }
})

test_that("an eta the inner problem has no linCmt() sensitivity to declines the sweep with a message", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  # as with an rxode2lincmt without the sensitivities to every dose parameter
  # (a fit of such a model would be solved as ODEs: that rule is off here)
  local_mocked_bindings(.foceiLinCmtInnerDoses = function() FALSE, .linCmtDoseNoSens = function(...) NULL)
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
  .a <- .dpGrad(.dpModel(1L, 0L, c(rate = "central")), .dpData(0L, list(c(0, 100, 1, -1))), TRUE)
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
    .eta <- .dpGrad(.m[[2]], .d, FALSE)$eta
    .o <- .dpGrad(.m[[2]], .d, FALSE, eta = .eta)
    .a <- .dpGrad(.m[[1]], .d, TRUE, eta = .eta)
    expect_gt(.a$n, 0L, label = .f)
    expect_lt(max(abs(.a$g - .o$g) / (abs(.o$g) + 1)), 1e-8, label = .f)
  }
})

test_that("steady-state doses with a lag decline with a message, also with FOCE", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .d <- .dpData(1L, list(c(0, 100, 1, 0)))
  .d$SS <- as.integer(.d$EVID == 1)
  .d$II <- 12 * .d$SS
  .m <- .dpModel(1L, 1L, character(0))
  .lag <- .dpLine(.m, "alag(depot) <- 0.5")
  for (.est in c("focei", "foce")) {
    expect_true(.dpGrad(.lag, .d, TRUE, est = .est)$declined, label = .est)
    expect_gt(.dpGrad(.m, .d, TRUE, est = .est)$n, 0L, label = .est)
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
    .eta <- .dpGrad(.m[[2]], .d, FALSE)$eta
    .o <- .dpGrad(.m[[2]], .d, FALSE, eta = .eta)
    .a <- .dpGrad(.m[[1]], .d, TRUE, eta = .eta)
    expect_gt(.a$n, 0L, label = paste("ss", .ss))
    expect_lt(max(abs(.a$g - .o$g) / (abs(.o$g) + 1)), 1e-8, label = paste("ss", .ss))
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
  .a <- .dpGrad(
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
    .eta <- .dpGrad(.m[[2]], .x, FALSE)$eta
    .o <- .dpGrad(.m[[2]], .x, FALSE, eta = .eta)
    .a <- .dpGrad(.m[[1]], .x, TRUE, eta = .eta)
    expect_gt(.a$n, 0L, label = paste("evid", .r[1]))
    expect_lt(max(abs(.a$g - .o$g) / (abs(.o$g) + 1)), 1e-8, label = paste("evid", .r[1]))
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
  .ui <- rxode2::rxode2(.dpModel(1L, 0L, c(f = "central")))
  .facts <- .foceiAdjointFacts(.ui, .dpSs3(.dpData(0L, list(c(0, 100, 1, 0)))))
  expect_true(.facts$anySs)
  expect_match(.foceiLinCmtSsDoseWhy(.ui, .facts), "steady-state doses", fixed = TRUE)
})

test_that("a kernel that does not apply f() to a multiply record is named by what it lacks", {
  skip_on_cran()
  skip_if_not_installed("rxode2lincmt")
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
  # the sweep refuses a steady-state dose next to an estimated f() at run time: the early decline is lifted
  local_mocked_bindings(
    .foceiLinCmtInnerDoses = function() TRUE,
    .foceiLinCmtSsDoseWhy = function(ui, facts) NULL,
    .linCmtDoseNoSens = function(...) NULL
  )
  .d <- .dpSs3(.dpData(0L, list(c(0, 100, 1, 0))), id = 1L)
  for (.err in c("prop(add.sd)", "add(add.sd)")) {
    .a <- .dpGrad(.dpModel(1L, 0L, c(f = "central"), err = .err), .d, TRUE, est = "foce")
    expect_true(.a$declined, label = .err)
    expect_equal(.a$n, 0L, label = .err)
  }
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
  .dpGrad(.dpModel(1L, 0L, character(0)), .dpData(0L, list(c(0, 100, 1, 0))), TRUE)
  expect_true(foceiGradPooledSetupLoad_(.st))
  .bad <- list(
    used0 = function(l) replace(l, "used", list(replace(l$used, 1L, 0L))),
    usedBig = function(l) replace(l, "used", list(replace(l$used, 1L, 99L))),
    usedTwice = function(l) replace(l, "used", list(rep(2L, length(l$used)))),
    d = function(l) replace(l, "d", list(l$d[-1L])),
    d2 = function(l) replace(l, "d2", list(l$d2[-1L])),
    slot = function(l) replace(l, "slot", list(l$slot[-1L])),
    nEta = function(l) replace(l, "nEta", list(l$nEta + 1L)),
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
      .f <- .dpGrad(.model(TRUE, .err), .d, FALSE, eta = .eta, est = .est)
      .o <- .dpGrad(.model(TRUE, .err), .d, TRUE, eta = .eta, est = .est)
      .a <- .dpGrad(.model(FALSE, .err), .d, TRUE, eta = .eta, est = .est)
      .l <- paste(.est, .err)
      expect_gt(.a$n, 0L, label = .l)
      expect_lt(max(abs(.a$g - .o$g) / (abs(.o$g) + 1)), 1e-8, label = .l)
      expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8, label = .l)
    }
  }
})
