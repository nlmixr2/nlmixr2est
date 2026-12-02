# First-order (lean) FOCEI adjoint route (foceiControl(adjointGrad = TRUE), adjointOrder = 1L,
# the default; #1496): only the first-order eta sensitivities are integrated, every structural
# theta that is not mu-referenced is swept, and the second-order terms come from backward pair
# quadratures of one forward solve (rxode2's VJP companion, K-set passes, hoisted kernels).
# Needs an rxode2 with the continuous adjoint and its first-order companions.

nmTest({
  skip_if_not(.foceiAdjointRxOk() && .foceiLeanRxOk(), "this rxode2 has no first-order adjoint route")
  mod <- .adjModTh
  dop <- rxode2::rxControl(method = "dop853")
  # tight solves: the continuous adjoint is the gradient of the true objective to the solve's
  # tolerance, so the checks below see that tolerance and the inner EBE search only
  tight <- rxode2::rxControl(method = "dop853", atol = 1e-10, rtol = 1e-10)
  ctlF <- function(sigdig = 4, maxOuterIterations = 0L, ...) {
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
  # a 3-compartment model with q = 4..8 etas, covariate coefficients on cl and v
  data3 <- function() {
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp", ]
    d$SEXM <- as.numeric(d$sex == "male")
    d <- d[, c("id", "time", "amt", "dv", "evid", "wt", "age", "SEXM")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT", "AGE", "SEXM")
    d
  }
  mod3 <- function(q) {
    et <- c("cl", "v", "ka", "q", "vp", "wtcl", "agev", "sexcl")[seq_len(q)]
    etaIni <- paste0("eta.", et, " ~ 0.", c(1, 5, 3, 1, 1, 2, 1, 1)[seq_len(q)], collapse = "; ")
    e <- function(n) if (n %in% et) paste0(" + eta.", n) else ""
    txt <- sprintf(
      "function() {
      ini({ tka <- 0.4; tcl <- -2; tv <- 2; tq <- -1.5; tvp <- 2.5; wtcl <- 0.75; wtv <- 1
        agecl <- -0.05; agev <- 0.05; sexcl <- 0.1
        %s
        add.sd <- 0.3; prop.sd <- 0.1 })
      model({
        ka <- exp(tka%s)
        cl <- exp(tcl%s + (wtcl%s) * log(WT / 70) + agecl * (AGE - 40) / 10 + (sexcl%s) * SEXM)
        v <- exp(tv%s + wtv * log(WT / 70) + (agev%s) * (AGE - 40) / 10)
        q <- exp(tq%s); vp <- exp(tvp%s)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }",
      etaIni,
      e("ka"),
      e("cl"),
      e("wtcl"),
      e("sexcl"),
      e("v"),
      e("agev"),
      e("q"),
      e("vp")
    )
    eval(parse(text = txt))
  }
  at <- function(m, p) if (length(p)) do.call(rxode2::ini, c(list(rxode2::rxode2(m)), as.list(p))) else m
  # the gradient at the initial estimates of the first-order route (the default) and the
  # forward analytic gradient, one solver
  gradPair <- function(m, d, rc = tight, ctl = ctlF, ...) {
    fit <- function(...) suppressMessages(suppressWarnings(nlmixr2(m, d, "focei", ctl(rxControl = rc, ...))))
    fl <- fit(adjointGrad = TRUE, ...)
    ff <- fit(fast = TRUE)
    list(fit = fl, nl = nSeeded(fl), gl = .foceiGradDirect(fl), gf = .foceiGradDirect(ff))
  }
  checkPair <- function(r, tolF = 1e-6, label = NULL) {
    nm <- names(r$gf)
    expect_gt(r$nl, 0)
    expect_equal(names(r$gl), nm)
    expect_lt(rel(r$gl[nm], r$gf[nm]), tolF, label = paste("first-order vs forward", label))
  }

  test_that("the first-order route is the default: its gradient is the forward one and the finite-difference one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    pts <- list(NULL, c(tka = 0.1, tcl = 0.9), c(tka = 0.6, tv = 3.1, wtcl = 0.2), c(tcl = 1.3, tv = 3.6, add.sd = 1.1))
    for (p in pts) {
      ctl <- function(...) ctlF(..., sigdig = 8L)
      r <- gradPair(at(mod, p), d, ctl = ctl)
      checkPair(r, label = paste(names(p), collapse = ","))
      expect_identical(r$fit$env$nOuterFdInd, 0L)
      nm <- names(r$gf)
      nf <- intersect(nm, names(fixef(r$fit))) # (the omega gradient has no fixed-effect FD)
      fdv <- .ofvFd(r$fit, d, "focei", ctl(rxControl = tight, fast = TRUE), nf, richardson = TRUE)
      expect_lt(rel(unname(r$gl[nf]), unname(fdv)), 1e-5, label = paste(names(p), collapse = ","))
    }
  })

  test_that("warfarin (prop error, covariate coefficients): the first-order gradient is the forward and the FD one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- warfD()
    for (p in list(NULL, c(tka = 0.2, tcl = -1.8, wtcl = 0.5, wtv = 0.9))) {
      ctl <- function(...) ctlF(..., sigdig = 8L)
      r <- gradPair(at(modWarf, p), d, ctl = ctl)
      checkPair(r)
      nf <- intersect(names(r$gf), names(fixef(r$fit)))
      fdv <- .ofvFd(r$fit, d, "focei", ctl(rxControl = tight, fast = TRUE), nf, richardson = TRUE)
      expect_lt(rel(unname(r$gl[nf]), unname(fdv)), 1e-5)
    }
  })

  test_that("a 3-compartment model with q = 4, 5 and 6 etas: the first-order gradient is the forward one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- data3()
    for (q in 4:6) {
      for (p in list(NULL, c(tka = 0.3, tcl = -1.9, wtcl = 0.6))) {
        ctl <- function(...) ctlF(..., sigdig = 8L)
        r <- gradPair(at(mod3(q), p), d, ctl = ctl)
        # (the forward gradient's own inner search differs from the reversible solver's at 1e-9)
        checkPair(r, tolF = 1e-7, label = paste("q =", q))
        if (q == 4L && !length(p)) {
          nf <- intersect(names(r$gf), names(fixef(r$fit)))
          fdv <- .ofvFd(r$fit, d, "focei", ctl(rxControl = tight, fast = TRUE), nf, richardson = TRUE)
          expect_lt(rel(unname(r$gl[nf]), unname(fdv)), 1e-5)
        }
      }
    }
  })

  test_that("sensPrune = TRUE leaves the structurally zero eta tangents out of the route: same gradient, identical across threads", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not("prune" %in% names(formals(rxode2::.rxSens)), "this rxode2 has no sensitivity pruning")
    d <- data3()
    for (p in list(NULL, c(tka = 0.3, tcl = -1.9, wtcl = 0.6))) {
      r0 <- gradPair(at(mod3(5), p), d, ctl = function(...) ctlF(..., sigdig = 8L, sensPrune = FALSE))
      r1 <- gradPair(at(mod3(5), p), d, ctl = function(...) ctlF(..., sigdig = 8L, sensPrune = TRUE))
      expect_lt(rel(r1$gl, r0$gl), 1e-7)
      expect_lt(rel(r1$gl[names(r1$gf)], r1$gf), 1e-7)
      expect_gt(r1$nl, 0)
    }
    g <- function(cores) {
      suppressMessages(suppressWarnings(nlmixr2(
        mod3(5),
        d,
        "focei",
        ctlF(
          sigdig = 4,
          sensPrune = TRUE,
          adjointGrad = TRUE,
          outerOpt = "nlminb",
          rxControl = rxode2::rxControl(method = "dop853", cores = cores)
        )
      )))
    }
    skip_if(parallel::detectCores() < 4L, "needs 4 threads")
    expect_identical(.foceiGradDirect(g(1L)), .foceiGradDirect(g(4L)))
  })

  test_that("the route's pieces: VJP companion, hoisted kernels, pair setup, per-eta covariate coefficients swept", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the fit's environment is slimmed after the fit: read the route's pieces when its setup is done
    rec <- new.env()
    trace(
      ".foceiAdjointUnswitch",
      exit = bquote(assign(
        "seen",
        list(
          adj = env$model$outerMeta$adj,
          out = env$model$outer,
          gp = env$.foceiGradPooledSetup,
          k = env$.foceiAdjKernels
        ),
        envir = .(rec)
      )),
      where = asNamespace("nlmixr2est"),
      print = FALSE
    )
    on.exit(untrace(".foceiAdjointUnswitch", where = asNamespace("nlmixr2est")), add = TRUE)
    f <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      "focei",
      ctlF(adjointGrad = TRUE, rxControl = dop)
    )))
    adj <- rec$seen$adj
    # the model has first-order eta sensitivities only; the thetas that are not mu-referenced
    # (tka, wtcl) and the etas are the sweep's quadrature parameters
    expect_setequal(adj$adjTheta, c("THETA_1_", "THETA_4_"))
    expect_length(adj$outPar, length(adj$adjTheta) + 2L)
    expect_false(any(grepl("rx__sens_.*_BY_.*_BY_", rxode2::rxModelVars(rec$seen$out)$state)))
    gp <- rec$seen$gp
    expect_gt(gp$adjVjpN, 0L)
    expect_identical(gp$adjNp, length(adj$outPar))
    # the plain (hoisted) kernels the sweeps read; the output kernel's layout is the companion's
    k <- rec$seen$k
    if (!is.null(k)) {
      expect_true(all(c("lean", "pairX", "out") %in% names(k)))
      n <- as.integer(gp$adjVjpN)
      if (is.null(k$out$map)) {
        expect_identical(as.integer(k$out$n), n)
      } else {
        expect_length(k$out$map, as.integer(k$out$n))
        expect_true(all(k$out$map >= 0L & k$out$map < n))
        expect_lt(as.integer(k$out$n), n)
      }
    }
  })

  test_that("a first-order fit matches the forward fit's objective and estimates; the user's method comes back", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    ctl <- function(...) {
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxInnerIterations = 300L,
        outerOpt = "nlminb",
        rxControl = dop,
        ...
      )
    }
    fa <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctl(adjointGrad = TRUE))))
    ff <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "focei", ctl(fast = TRUE))))
    expect_gt(fa$env$nAdjSeeded, 0)
    expect_equal(fa$objf, ff$objf, tolerance = 1e-5)
    expect_equal(fixef(fa), fixef(ff), tolerance = 1e-3)
    expect_identical(unname(fa$control$rxControl$method), unname(dop$method))
  })

  test_that("1 and 4 threads give the identical gradient, and the identical fit when no eta is reset", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if(rxode2::getRxThreads() < 4L && parallel::detectCores() < 4L, "needs 4 threads")
    d <- nlmixr2data::theo_sd
    one <- function(cores, iter, m = mod, dd = d, ...) {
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
          rxControl = rxode2::rxControl(method = "dop853", cores = cores),
          ...
        )
      )))
    }
    g1 <- one(1L, 0L)
    g4 <- one(4L, 0L)
    expect_identical(g1$objf, g4$objf)
    expect_gt(length(.foceiGradDirect(g1)), 0L)
    expect_identical(.foceiGradDirect(g1), .foceiGradDirect(g4))
    # a fit, at the default resetEtaP: the inner's eta statistics are formed after each subject
    # loop in id order (innerOptEtaStats), so a reset does not depend on the thread count
    f1 <- one(1L, 6L)
    f4 <- one(4L, 6L)
    expect_gt(f4$env$nAdjSeeded, 0)
    expect_identical(f1$objf, f4$objf)
    expect_identical(f1$parHistData, f4$parHistData)
    expect_identical(fixef(f1), fixef(f4))
    # a model with more etas and covariate coefficients
    w1 <- one(1L, 0L, mod3(5), data3())
    w4 <- one(4L, 0L, mod3(5), data3())
    expect_identical(.foceiGradDirect(w1), .foceiGradDirect(w4))
    expect_identical(w1$objf, w4$objf)
  })

  test_that("shapes the first-order route does not cover decline once and keep the forward gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # an rxode2 whose continuous adjoint covers events and steady state takes these (test-focei-adjoint-events.R)
    testthat::local_mocked_bindings(.foceiAdjointCovers = function() character(0), .package = "nlmixr2est")
    d <- nlmixr2data::theo_sd
    fit1 <- function(m, d2, ...) {
      .withMsgs(suppressWarnings(nlmixr2(m, d2, "focei", ctlF(maxOuterIterations = 2L, ...))))
    }
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    same <- function(m, d2, why) {
      ra <- fit1(m, d2, adjointGrad = TRUE, rxControl = dop)
      # the fit a declined request is: adjointGrad = FALSE (the defaults, fast included)
      rf <- fit1(m, d2, rxControl = dop)
      expect_length(.note(ra), 1L)
      expect_match(.note(ra), why, fixed = TRUE)
      expect_match(.note(ra), "using the adjointGrad = FALSE gradient on 'dop853'", fixed = TRUE)
      expect_length(.note(rf), 0L)
      expect_equal(nSeeded(ra$f), 0)
      expect_identical(ra$f$objf, rf$f$objf)
      expect_identical(ra$f$parHistData, rf$f$parHistData)
    }
    mf <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- 0; wtcl <- 0.5; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.f ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot; f(depot) <- exp(tf + eta.f)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }
    # (what rxode2's continuous adjoint covers is not declined; the covered cases are in test-focei-adjoint-events.R)
    .cov <- .foceiAdjointCovers()
    if (!"events" %in% .cov) {
      same(mf, d, "an eta in a dosing modifier")
    }
    # an eta in an initial condition (dx0/deta has no pair term yet)
    mi <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; wtcl <- 0.5; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.c0 ~ 0.01 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        center(0) <- 0.1 * exp(eta.c0)
        cp <- center / v; cp ~ add(add.sd) })
    }
    if (!"events" %in% .cov) {
      same(mi, d, "an eta in an initial condition")
    }
    # steady-state doses
    dss <- d
    dss$SS <- ifelse(dss$EVID == 101 | (dss$EVID == 1 & dss$TIME == 0), 1L, 0L)
    dss$II <- ifelse(dss$SS == 1, 24, 0)
    if (!"ss" %in% .cov) same(mod, dss, "steady-state doses")
  })
})
