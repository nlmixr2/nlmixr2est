# Seeded discrete-adjoint FOCEI outer gradient, order-2 route (foceiControl(adjointGrad = TRUE,
# adjointOrder = 2L), #1496): the non-mu structural thetas (an eta-free tka and a power
# covariate wtcl written in non-mu form) are differentiated by one reverse sweep of rxode2's
# dop853s solve.  Needs an rxode2 with the seeded adjoint.

nmTest({
  skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no seeded discrete adjoint")
  mod <- .adjModTh
  ctlF <- function(sigdig = 4, ...) {
    foceiControl(print = 0L, covMethod = "", sigdig = sigdig, maxOuterIterations = 0L, maxInnerIterations = 300L, ...)
  }
  dop <- rxode2::rxControl(method = "dop853")
  # tight solves: the adjoint is exact for the computed objective, so the checks below see
  # the tolerance of the solve and of the inner EBE search only
  tight <- rxode2::rxControl(method = "dop853", atol = 1e-12, rtol = 1e-12)
  fit1 <- function(m, d, ..., est = "focei") {
    ctl <- if (est == "foce") {
      foceControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L, ...)
    } else {
      ctlF(...)
    }
    .withMsgs(suppressWarnings(nlmixr2(m, d, est, ctl)))
  }
  # the adjoint fit and its forward analytic gradient, one solver, at the initial estimates
  # (a ui modified with ini() moves the point)
  gradPair <- function(m, d, rc = tight, ctl = ctlF) {
    pa <- suppressMessages(suppressWarnings(nlmixr2(m, d, "focei",
      ctl(adjointGrad = TRUE, adjointOrder = 2L, rxControl = rc))))
    pf <- suppressMessages(suppressWarnings(nlmixr2(m, d, "focei", ctl(fast = TRUE, rxControl = rc))))
    list(fit = pa, ga = .foceiGradDirect(pa), gf = .foceiGradDirect(pf))
  }
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  nSeeded <- function(f) {
    n <- f$env$nAdjSeeded
    if (is.null(n)) 0L else n
  }
  warfD <- function() {
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp", c("id", "time", "amt", "dv", "evid", "wt")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT")
    d
  }
  modWarf <- function() {
    ini({ tka <- 0.4; tcl <- -2.0; tv <- 2.0; wtcl <- 0.75; wtv <- 1
      eta.ka ~ 0.3; eta.cl ~ 0.1; eta.v ~ 0.05; add.sd <- 0.3; prop.sd <- 0.1 })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v) * (WT / 70)^wtv
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd) })
  }

  test_that("the order-2 route runs: one seeded sweep per gradient, the gradient is the forward one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    r <- gradPair(mod, nlmixr2data::theo_sd)
    expect_gt(r$fit$env$nAdjSeeded, 0)
    expect_gt(r$fit$env$nAnalyticGradDirect, 0)
    expect_identical(r$fit$env$nOuterFdInd, 0L)
    expect_false(is.null(r$ga))
    nm <- names(r$gf)
    expect_equal(names(r$ga), nm)
    expect_lt(rel(r$ga[nm], r$gf[nm]), 1e-6)
  })

  test_that("the adjoint gradient equals central differences of the objective at several points", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    pts <- list(numeric(0), c(tka = 0.1, tcl = 0.9), c(tka = 0.6, tv = 3.1, wtcl = 0.2), c(tcl = 1.3, tv = 3.6, add.sd = 1.1))
    for (p in pts) {
      m <- if (length(p)) do.call(rxode2::ini, c(list(rxode2::rxode2(mod)), as.list(p))) else mod
      ctl <- function(...) ctlF(..., sigdig = 8L)
      r <- gradPair(m, d, ctl = ctl)
      nm <- names(r$gf)
      expect_lt(rel(r$ga[nm], r$gf[nm]), 1e-6, label = paste(names(p), collapse = ","))
      nf <- intersect(nm, names(fixef(r$fit)))   # (the omega gradient has no fixed-effect FD)
      fdv <- .ofvFd(r$fit, d, "focei", ctl(rxControl = tight, fast = TRUE), nf, richardson = TRUE)
      expect_lt(rel(unname(r$ga[nf]), unname(fdv)), 1e-5, label = paste(names(p), collapse = ","))
    }
  })

  test_that("warfarin (2 etas more, prop error): the adjoint gradient equals the forward one and FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- warfD()
    for (p in list(numeric(0), c(tka = 0.2, tcl = -1.8, wtcl = 0.5, wtv = 0.9))) {
      m <- if (length(p)) do.call(rxode2::ini, c(list(rxode2::rxode2(modWarf)), as.list(p))) else modWarf
      ctl <- function(...) ctlF(..., sigdig = 8L)
      r <- gradPair(m, d, ctl = ctl)
      expect_gt(r$fit$env$nAdjSeeded, 0)
      nm <- names(r$gf)
      expect_lt(rel(r$ga[nm], r$gf[nm]), 1e-6)
      nf <- intersect(nm, names(fixef(r$fit)))
      fdv <- .ofvFd(r$fit, d, "focei", ctl(rxControl = tight, fast = TRUE), nf, richardson = TRUE)
      expect_lt(rel(unname(r$ga[nf]), unname(fdv)), 1e-5)
    }
  })

  test_that("a fit matches the forward fit's objective and estimates", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    ctl <- function(...) foceiControl(print = 0L, covMethod = "", sigdig = 4, maxInnerIterations = 300L,
      outerOpt = "nlminb", rxControl = dop, ...)
    fa <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctl(adjointGrad = TRUE, adjointOrder = 2L))))
    ff <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctl(fast = TRUE))))
    expect_gt(fa$env$nAdjSeeded, 0)
    expect_equal(fa$objf, ff$objf, tolerance = 1e-5)
    expect_equal(fixef(fa), fixef(ff), tolerance = 1e-3)
    # the fit solved with the reversible method, and reports the user's
    expect_identical(unname(fa$control$rxControl$method), unname(dop$method))
    expect_null(fa$control$adjBaseMethod)
  })

  test_that("1 and 4 threads give the identical gradient, and the identical fit when no eta is reset", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    one <- function(cores, iter, ...) {
      suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxInnerIterations = 300L, outerOpt = "nlminb",
          maxOuterIterations = iter, adjointGrad = TRUE, adjointOrder = 2L,
          rxControl = rxode2::rxControl(method = "dop853", cores = cores), ...))))
    }
    # the gradient at the initial estimates
    g1 <- one(1L, 0L)
    g4 <- one(4L, 0L)
    expect_identical(g1$objf, g4$objf)
    expect_gt(length(.foceiGradDirect(g1)), 0L)
    expect_identical(.foceiGradDirect(g1), .foceiGradDirect(g4))
    # a fit.  The inner search's reset of an eta that starts out of bound reads running
    # statistics of the etas, which its serial path updates subject by subject and its
    # parallel path after the region: with resetEtaP > 0 a reset can then differ between 1 and
    # more threads (here by 5e-8 in the objective); resetEtaP = 0 turns it off
    f1 <- one(1L, 6L, resetEtaP = 0)
    f4 <- one(4L, 6L, resetEtaP = 0)
    expect_gt(f4$env$nAdjSeeded, 0)
    expect_identical(f1$objf, f4$objf)
    expect_identical(f1$parHistData, f4$parHistData)
    expect_identical(fixef(f1), fixef(f4))
  })

  test_that("the solve method: liblsoda and lsoda run on dop853s (said once), an explicit method on its s variant", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    for (meth in c("liblsoda", "lsoda")) {
      r <- fit1(mod, d, adjointGrad = TRUE, adjointOrder = 2L, rxControl = rxode2::rxControl(method = meth))
      expect_length(.note(r), 1L)
      expect_match(.note(r), sprintf("'%s' runs the adjoint fit on 'dop853s'", meth), fixed = TRUE)
      expect_gt(r$f$env$nAdjSeeded, 0)
      expect_identical(unname(r$f$control$rxControl$method), unname(rxode2::rxControl(method = meth)$method))
    }
    for (meth in c("dop853", "dop853s", "rk4", "dop5")) {
      r <- fit1(mod, d, adjointGrad = TRUE, adjointOrder = 2L, rxControl = rxode2::rxControl(method = meth))
      expect_length(.note(r), 0L)
      expect_gt(r$f$env$nAdjSeeded, 0)
    }
    # a method with no reversible variant declines, with its name
    r <- fit1(mod, d, adjointGrad = TRUE, adjointOrder = 2L, rxControl = rxode2::rxControl(method = "cvode"))
    expect_length(.note(r), 1L)
    expect_match(.note(r), "method 'cvode' has no seeded discrete adjoint", fixed = TRUE)
    expect_equal(nSeeded(r$f), 0)
  })

  test_that("shapes the order-2 route does not cover decline once and keep the forward gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    same <- function(m, d2, why, est = "focei", ...) {
      ra <- fit1(m, d2, adjointGrad = TRUE, adjointOrder = 2L, fast = TRUE, rxControl = dop, est = est, ...)
      rf <- fit1(m, d2, fast = TRUE, rxControl = dop, est = est, ...)
      expect_length(.note(ra), 1L)
      expect_match(.note(ra), why, fixed = TRUE)
      expect_match(.note(ra), "keeping the gradient adjointGrad = FALSE takes, on 'dop853'", fixed = TRUE)
      expect_length(.note(rf), 0L)
      expect_equal(nSeeded(ra$f), 0)
      expect_identical(ra$f$objf, rf$f$objf)
    }
    # the first-order route (the default adjointOrder) is not in this build
    r1 <- fit1(mod, d, adjointGrad = TRUE, fast = TRUE, rxControl = dop)
    expect_length(.note(r1), 1L)
    expect_match(.note(r1), "no first-order adjoint route", fixed = TRUE)
    expect_identical(r1$f$objf, fit1(mod, d, fast = TRUE, rxControl = dop)$f$objf)
    # FOCE
    same(mod, d, "does not cover FOCE", est = "foce")
    # an eta in a dosing modifier (the eta tangents jump at the dose)
    mf <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0; wtcl <- 0.5; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.f ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot; f(depot) <- exp(tf + eta.f)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }
    same(mf, d, "an eta in a dosing modifier")
  })

  test_that("adjointGrad is off when the build or the data decline it, with the reason", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    ra <- function(m, d2) fit1(m, d2, adjointGrad = TRUE, adjointOrder = 2L, rxControl = dop)
    # steady-state doses
    dss <- d
    dss$SS <- ifelse(dss$EVID == 101 | (dss$EVID == 1 & dss$TIME == 0), 1L, 0L)
    dss$II <- ifelse(dss$SS == 1, 24, 0)
    r <- ra(mod, dss)
    expect_length(.note(r), 1L)
    expect_match(.note(r), "steady-state doses", fixed = TRUE)
    expect_equal(nSeeded(r$f), 0)
    # replace records
    # replace records, read from the data (the fits above: evData)
    f <- .foceiAdjointFacts(rxode2::rxode2(mod), data.frame(ID = 1, TIME = 0:2, EVID = c(5, 0, 0), AMT = 1, DV = 0))
    expect_true(f$evBad)
    expect_false(.foceiAdjointFacts(rxode2::rxode2(mod), d)$evBad)
    # a delay() model, and a linCmt() model
    ml <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; eta.cl ~ 0.3 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        cp <- linCmt(); cp ~ add(add.sd) })
    }
    r <- fit1(ml, d, adjointGrad = TRUE, adjointOrder = 2L, rxControl = dop)
    expect_equal(nSeeded(r$f), 0)
  })

  # 3-compartment theo model with no dosing modifier; replace / multiply / compartment-off
  # records into the central compartment
  mod3 <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; wtcl <- 0.3; tq <- 0.2
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      add.sd <- 0.7 })
    model({ ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v)
      q <- exp(tq)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center - q * center + q * periph
      d/dt(periph) <- q * center - q * periph
      cp <- center / v
      cp ~ add(add.sd) })
  }
  evData <- function(case) {
    d <- nlmixr2data::theo_sd
    d$EVID[d$EVID != 0] <- 1L
    x <- d[d$EVID != 0, ]
    x$TIME <- 5
    if (case == "replace") { x$EVID <- 5L; x$AMT <- 40; x$CMT <- 2 }
    if (case == "multiply") { x$EVID <- 6L; x$AMT <- 0.5; x$CMT <- 2 }
    if (case == "off") {
      x$EVID <- 2L; x$AMT <- 0; x$CMT <- -2
      y <- d[d$EVID != 0, ]
      y$TIME <- 6; y$CMT <- 2; y$AMT <- 100
      x <- rbind(x, y)
    }
    d <- rbind(d, x)
    d[order(d$ID, d$TIME, -d$EVID), ]
  }

  test_that("replace, multiply and compartment-off data decline with one message and take the forward gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    for (case in c("replace", "multiply", "off")) {
      d <- evData(case)
      ra <- fit1(mod3, d, adjointGrad = TRUE, adjointOrder = 2L, rxControl = tight)
      ga <- .foceiGradDirect(ra$f)
      rf <- fit1(mod3, d, fast = TRUE, rxControl = tight)
      gf <- .foceiGradDirect(rf$f)
      n <- grep("adjointGrad:", ra$msg, fixed = TRUE, value = TRUE)
      expect_length(n, 1L)
      expect_match(n, "replace, multiply, transit or compartment-off records", fixed = TRUE)
      expect_equal(nSeeded(ra$f), 0)
      expect_identical(ga, gf)
    }
  })

  test_that("a gradient setup that is not adjoint restores the user's method and optimizer", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    rc <- rxode2::rxControl(method = "liblsoda")
    ff <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctlF(fast = TRUE, rxControl = rc))))
    testthat::local_mocked_bindings(.foceiGradPooledSetup = function(...) NULL)
    rec <- new.env()
    trace(".foceiAdjointUnswitch", exit = bquote(assign("seen", list(m = env$control$rxControl$method,
      opt = env$control$outerOptTxt, base = env$control$adjBaseMethod), envir = .(rec))),
      where = asNamespace("nlmixr2est"), print = FALSE)
    on.exit(untrace(".foceiAdjointUnswitch", where = asNamespace("nlmixr2est")), add = TRUE)
    fa <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei",
      ctlF(adjointGrad = TRUE, adjointOrder = 2L, rxControl = rc))))
    seen <- rec$seen
    expect_equal(unname(seen$m), 2L)
    expect_null(seen$base)
    expect_equal(seen$opt, "trust")
    # the forward fit on liblsoda itself
    expect_identical(fa$objf, ff$objf)
  })

  test_that("adjoint bookkeeping: colliding tangent names decline; the method switch keeps the bundle's digest", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # rx_as_a_ETA_1_ETA_2_ is both (a_ETA_1, ETA_2_) and (a, ETA_1_, ETA_2_)
    r <- .foceiAdjointBody("d/dt(a) = -a\nd/dt(a_ETA_1) = a", c("a", "a_ETA_1"),
      c("ETA_1_", "ETA_2_"), "THETA_1_", character(0), character(0))
    expect_true(is.character(r))
    expect_match(r, "_ETA_<n>", fixed = TRUE)
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(mod))
    rxode2::rxSetControl(ui, unclass(foceiControl(print = 0L, adjointGrad = TRUE, adjointOrder = 2L)))
    d1 <- rxUiGet.foceiModelDigest(list(ui))
    rc <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
    rxode2::rxAssignControlValue(ui, "adjBaseMethod", rc$method)
    rc$method <- as.integer(rxode2::odeMethodToInt("dop853s"))
    rxode2::rxAssignControlValue(ui, "rxControl", rc)
    expect_identical(rxUiGet.foceiModelDigest(list(ui)), d1)
    # the digest sees the route asked for
    rxode2::rxAssignControlValue(ui, "adjointOrder", 1L)
    expect_false(identical(rxUiGet.foceiModelDigest(list(ui)), d1))
    # a build error (a failed compile) is not remembered as a decline
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(mod))
    rxode2::rxSetControl(ui, unclass(foceiControl(print = 0L, adjointGrad = TRUE, adjointOrder = 2L,
      rxControl = rxode2::rxControl(method = "dop853s"))))
    o1 <- with_mocked_bindings(rxUiGet.foceiOuter(list(ui)),
      .foceiAdjointBody = function(...) stop("transient build failure"))
    expect_null(o1$adj)
    o2 <- rxUiGet.foceiOuter(list(ui))
    expect_false(is.null(o2$adj))
  })
})
