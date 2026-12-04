# Second-order FOCEI adjoint route (foceiControl(adjointGrad = TRUE, adjointOrder = 2L); opt-in, #1496):
# the second-order eta sensitivities are integrated forward with the states and one seeded
# continuous backward sweep over (x, S_eta) gives the gradient of the structural thetas without a
# direction.  Its gradient is the forward (order-2 forward sensitivities) one and the
# finite-difference one; the first-order route stays the default.
nmTest({
  skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no continuous adjoint")
  mod <- .adjModTh
  tight <- function(method) rxode2::rxControl(method = method, atol = 1e-10, rtol = 1e-10)
  ctlF <- function(sigdig = 8L, maxOuterIterations = 0L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      sigdig = sigdig,
      maxOuterIterations = maxOuterIterations,
      maxInnerIterations = 300L,
      ...
    )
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
  # a fast absorption (ka ~ 150 / h against cl / v ~ 0.1 / h): stiff for the explicit methods, LSODA's BDF
  modStiff <- function() {
    ini({ tka <- 5; tcl <- 1.1; tv <- 3.3; wtcl <- 0.5
      eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.8 })
    model({ ka <- exp(tka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) })
  }
  at <- function(m, p) if (length(p)) do.call(rxode2::ini, c(list(rxode2::rxode2(m)), as.list(p))) else m
  # the gradient at the initial estimates of the second-order route and the forward analytic gradient
  gradPair <- function(m, d, method, ...) {
    fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(m, d, "focei", ctlF(rxControl = tight(method), ...))))
    }
    fl <- fit(adjointGrad = TRUE, adjointOrder = 2L, ...)
    ff <- fit(fast = TRUE, ...)
    list(fit = fl, nl = nSeeded(fl), gl = .foceiGradDirect(fl), gf = .foceiGradDirect(ff))
  }
  checkFd <- function(r, d, method, tol) {
    nf <- intersect(names(r$gf), names(fixef(r$fit)))
    fdv <- .ofvFd(r$fit, d, "focei", ctlF(rxControl = tight(method), fast = TRUE), nf, richardson = TRUE)
    expect_lt(rel(unname(r$gl[nf]), unname(fdv)), tol)
  }

  test_that("the second-order route is opt-in: the default order is 1 and takes the first-order route", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    expect_identical(foceiControl(adjointGrad = TRUE)$adjointOrder, 1L)
    f1 <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      "focei",
      ctlF(adjointGrad = TRUE, rxControl = tight("dop853"))
    )))
    expect_false(isTRUE(f1$env$.foceiGradPooledSetup$adjLean == FALSE))
    f2 <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      "focei",
      ctlF(adjointGrad = TRUE, adjointOrder = 2L, rxControl = tight("dop853"))
    )))
    expect_gt(nSeeded(f2), 0)
    expect_false(isTRUE(f2$env$.foceiGradPooledSetup$adjLean))
  })

  for (method in c("dop853", "liblsoda")) {
    test_that(paste("theophylline,", method, ": the second-order gradient is the forward and the FD one"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      d <- nlmixr2data::theo_sd
      for (p in list(NULL, c(tka = 0.1, tcl = 0.9), c(tka = 0.6, tv = 3.1, wtcl = 0.2))) {
        r <- gradPair(at(mod, p), d, method)
        expect_gt(r$nl, 0)
        expect_equal(names(r$gl), names(r$gf))
        expect_lt(rel(r$gl[names(r$gf)], r$gf), 1e-5, label = paste(method, paste(names(p), collapse = ",")))
        expect_identical(r$fit$env$nOuterFdInd, 0L)
        if (!length(p)) checkFd(r, d, method, 1e-4)
      }
    })

    test_that(
      paste(
        "warfarin (prop error, covariate coefficients),",
        method,
        ": the second-order gradient is the forward and the FD one"
      ),
      {
        skip_on_cran()
        skip_if_not_installed("nlmixr2data")
        d <- warfD()
        for (p in list(NULL, c(tka = 0.2, tcl = -1.8, wtcl = 0.5, wtv = 0.9))) {
          r <- gradPair(at(modWarf, p), d, method)
          expect_gt(r$nl, 0)
          expect_lt(rel(r$gl[names(r$gf)], r$gf), 1e-5)
          if (!length(p)) checkFd(r, d, method, 1e-4)
        }
      }
    )
  }

  test_that("a stiff model on liblsoda: the second-order gradient is the forward one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    r <- gradPair(modStiff, nlmixr2data::theo_sd, "liblsoda")
    expect_gt(r$nl, 0)
    expect_lt(rel(r$gl[names(r$gf)], r$gf), 1e-4)
  })

  test_that("a second-order fit matches the forward fit's objective and estimates; the user's method comes back", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    for (method in c("dop853", "liblsoda")) {
      ctl <- function(...) {
        foceiControl(
          print = 0L,
          covMethod = "",
          sigdig = 4,
          maxInnerIterations = 300L,
          outerOpt = "nlminb",
          rxControl = rxode2::rxControl(method = method),
          ...
        )
      }
      fa <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctl(adjointGrad = TRUE, adjointOrder = 2L))))
      ff <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctl(fast = TRUE))))
      expect_gt(nSeeded(fa), 0)
      expect_equal(fa$objf, ff$objf, tolerance = 1e-4, info = method)
      expect_equal(fixef(fa), fixef(ff), tolerance = 1e-2, info = method)
      expect_identical(unname(fa$control$rxControl$method), unname(rxode2::rxControl(method = method)$method))
    }
  })

  test_that("1 and 4 threads give the identical gradient and the identical fit", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if(rxode2::getRxThreads() < 4L && parallel::detectCores() < 4L, "needs 4 threads")
    d <- nlmixr2data::theo_sd
    for (method in c("dop853", "liblsoda")) {
      one <- function(cores, iter, m = mod, dd = d) {
        suppressMessages(suppressWarnings(nlmixr2(
          m,
          dd,
          "focei",
          foceiControl(
            print = 0L,
            covMethod = "",
            sigdig = 4,
            maxInnerIterations = 300L,
            outerOpt = "nlminb",
            maxOuterIterations = iter,
            adjointGrad = TRUE,
            adjointOrder = 2L,
            rxControl = rxode2::rxControl(method = method, cores = cores)
          )
        )))
      }
      g1 <- one(1L, 0L)
      g4 <- one(4L, 0L)
      expect_gt(nSeeded(g1), 0)
      expect_identical(g1$objf, g4$objf)
      expect_identical(.foceiGradDirect(g1), .foceiGradDirect(g4))
      f1 <- one(1L, 6L)
      f4 <- one(4L, 6L)
      expect_identical(f1$objf, f4$objf)
      expect_identical(f1$parHistData, f4$parHistData)
      w1 <- one(1L, 0L, modWarf, warfD())
      w4 <- one(4L, 0L, modWarf, warfD())
      expect_identical(.foceiGradDirect(w1), .foceiGradDirect(w4))
    }
  })

  test_that("shapes the second-order route does not cover decline once and keep the forward gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    dop <- rxode2::rxControl(method = "dop853")
    fit1 <- function(est, m, ...) {
      ctl <- if (est == "foce") foceControl else foceiControl
      .withMsgs(suppressWarnings(nlmixr2(
        m,
        d,
        est,
        ctl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 2L, rxControl = dop, ...)
      )))
    }
    note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    # FOCE: first-order route only
    ra <- fit1("foce", mod, adjointGrad = TRUE, adjointOrder = 2L)
    expect_length(note(ra), 1L)
    expect_match(note(ra), "FOCE with adjointOrder = 2L", fixed = TRUE)
    expect_equal(nSeeded(ra$f), 0)
    # an eta in a dosing modifier
    mf <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0; wtcl <- 0.5; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.f ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot; f(depot) <- exp(tf + eta.f)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }
    # (a declined fit is the adjointGrad = FALSE fit; the first-order route's rxode2 events / ss
    # capability does not lift these for order 2: its second-order states are forward states)
    rb <- fit1("focei", mf, adjointGrad = TRUE, adjointOrder = 2L)
    expect_length(note(rb), 1L)
    expect_match(note(rb), "an eta in a dosing modifier", fixed = TRUE)
    expect_equal(nSeeded(rb$f), 0)
    rf <- fit1("focei", mf)
    expect_identical(rb$f$objf, rf$f$objf)
    # a replace record with a modeled F theta (rxode2's forward dF/dp ignores it)
    m5 <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0.9; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot; f(depot) <- tf
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }
    d5 <- d[d$EVID != 0 & d$TIME == 0, ]
    d5$EVID <- 5L
    d5$AMT <- 50
    d5$TIME <- 6.123
    d5 <- rbind(d, d5)
    d5 <- d5[order(d5$ID, d5$TIME), ]
    r5 <- .withMsgs(suppressWarnings(nlmixr2(
      m5,
      d5,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxOuterIterations = 2L,
        rxControl = dop,
        adjointGrad = TRUE,
        adjointOrder = 2L
      )
    )))
    expect_length(note(r5), 1L)
    expect_equal(nSeeded(r5$f), 0)
    # steady-state doses (rxode2's forward second-order states abort under ss)
    dss <- d
    dss$SS <- ifelse(dss$EVID == 101 | (dss$EVID == 1 & dss$TIME == 0), 1L, 0L)
    dss$II <- ifelse(dss$SS == 1, 24, 0)
    rs <- .withMsgs(suppressWarnings(nlmixr2(
      mod,
      dss,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxOuterIterations = 2L,
        rxControl = dop,
        adjointGrad = TRUE,
        adjointOrder = 2L
      )
    )))
    expect_length(note(rs), 1L)
    expect_match(note(rs), "steady-state doses", fixed = TRUE)
    expect_equal(nSeeded(rs$f), 0)
  })
})
