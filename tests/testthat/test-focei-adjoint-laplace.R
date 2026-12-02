# First-order exact-Laplace route (ll() endpoints, #1496; est = "laplace" with Gaussian endpoints
# takes it once their ll() outer model is in the tree, nlmixr2/nlmixr2est#1594): the outer model
# carries sigma = sum W_kl S_kl (W = H^-1 per subject) next to (x, S_eta); the inner Hessian
# comes from the same model by Lemma A (one x-only backward pass seeded 1 on ll), and the outer
# gradient from two reverse passes.  Needs an rxode2 with the continuous adjoint and its
# first-order companions.

nmTest({
  skip_if_not(.foceiAdjointRxOk() && .foceiLeanRxOk(), "this rxode2 has no first-order adjoint route")
  tight <- function(m) rxode2::rxControl(method = m, atol = 1e-10, rtol = 1e-10)
  ctlF <- function(rc, est = "focei", sigdig = 8L, maxOuterIterations = 0L, ...) {
    f <- if (identical(est, "laplace")) laplaceControl else foceiControl
    f(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      sigdig = sigdig,
      maxOuterIterations = maxOuterIterations,
      maxInnerIterations = 300L,
      rxControl = rc,
      ...
    )
  }
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  nSeeded <- function(f) {
    n <- f$env$nAdjSeeded
    if (is.null(n)) 0L else n
  }
  modTheoL <- function() {
    ini({ tka <- 0.3; tcl <- 1.1; tv <- 3.3; wtcl <- 0.5; eta.cl ~ 0.3; eta.v ~ 0.1; lsd <- log(0.8) })
    model({ ka <- exp(tka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - lsd - 0.5 * ((DV - cp) / exp(lsd))^2 })
  }
  modWarfL <- function() {
    ini({ tka <- 0.4; tcl <- -2.0; tv <- 2.0; wtcl <- 0.75; wtv <- 1
      eta.ka ~ 0.3; eta.cl ~ 0.1; eta.v ~ 0.05; lsd <- log(0.4) })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v) * (WT / 70)^wtv
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - lsd - 0.5 * ((DV - cp) / exp(lsd))^2 })
  }
  warfD <- function(n = 10L) {
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp" & d$id %in% sort(unique(d$id))[seq_len(n)], c("id", "time", "amt", "dv", "evid", "wt")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT")
    d
  }
  at <- function(m, p) if (length(p)) do.call(rxode2::ini, c(list(rxode2::rxode2(m)), as.list(p))) else m
  gradPair <- function(m, d, rc, est = "focei", ...) {
    fit <- function(...) suppressMessages(suppressWarnings(nlmixr2(m, d, est, ctlF(rc, est, ...))))
    fa <- fit(adjointGrad = TRUE, ...)
    ff <- fit(fast = TRUE, ...)
    list(fit = fa, fwd = ff, nl = nSeeded(fa), ga = .foceiGradDirect(fa), gf = .foceiGradDirect(ff))
  }
  logRel <- function(label, e) message(sprintf("  laplace adjoint %s: relative error %.2e", label, e))

  test_that("ll() gradient equals the forward gradient and Richardson differences (theo, both solvers)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    for (m in c("dop853", "liblsoda")) {
      for (p in list(NULL, c(tka = 0.1, tcl = 0.9))) {
        r <- gradPair(at(modTheoL, p), d, tight(m))
        expect_gt(r$nl, 0)
        nm <- names(r$gf)
        expect_equal(names(r$ga), nm)
        e <- rel(r$ga[nm], r$gf[nm])
        logRel(paste("theo ll()", m, paste(names(p), collapse = ",")), e)
        expect_lt(e, 1e-5) # the forward ll() gradient differences dH itself
        nf <- intersect(nm, names(fixef(r$fit)))
        fdv <- .ofvFd(r$fit, d, "focei", ctlF(tight("dop853"), fast = TRUE), nf, richardson = TRUE)
        e2 <- rel(unname(r$ga[nf]), unname(fdv))
        logRel(paste("theo ll()", m, "vs FD"), e2)
        expect_lt(e2, 1e-5)
      }
    }
  })

  test_that("ll() gradient on warfarin (three etas, covariate coefficients) equals the FD one", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- warfD()
    for (m in c("dop853", "liblsoda")) {
      r <- gradPair(modWarfL, d, tight(m))
      expect_gt(r$nl, 0)
      nm <- names(r$gf)
      e <- rel(r$ga[nm], r$gf[nm])
      logRel(paste("warfarin ll()", m), e)
      expect_lt(e, 1e-4)
      nf <- intersect(nm, names(fixef(r$fit)))
      fdv <- .ofvFd(r$fit, d, "focei", ctlF(tight("dop853"), fast = TRUE), nf, richardson = TRUE)
      e2 <- rel(unname(r$ga[nf]), unname(fdv))
      logRel(paste("warfarin ll()", m, "vs FD"), e2)
      expect_lt(e2, 1e-4)
    }
  })

  test_that("the Lemma A inner Hessian gives the forward objective (eta != 0, the mode)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    for (m in c("dop853", "liblsoda")) {
      r <- gradPair(modTheoL, d, tight(m))
      # log|H| at the mode enters the objective: exact H at eta != 0 is what makes them equal
      e <- abs(r$fit$objf - r$fwd$objf) / abs(r$fwd$objf)
      logRel(paste("theo ll() objective", m), e)
      expect_lt(e, 1e-7)
    }
  })

  test_that("an ll() fit matches the forward fit's objective at its estimates and runs the adjoint", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    rc <- rxode2::rxControl(method = "dop853")
    fa <- suppressMessages(suppressWarnings(nlmixr2(
      modTheoL,
      d,
      "focei",
      ctlF(rc, sigdig = 4L, maxOuterIterations = 500L, adjointGrad = TRUE)
    )))
    ff <- suppressMessages(suppressWarnings(nlmixr2(
      modTheoL,
      d,
      "focei",
      ctlF(rc, sigdig = 4L, maxOuterIterations = 500L, fast = TRUE)
    )))
    expect_gt(nSeeded(fa), 0)
    expect_equal(fa$objf, ff$objf, tolerance = 1e-4)
    f0 <- suppressMessages(suppressWarnings(nlmixr2(ff$finalUi, d, "focei", ctlF(rc, adjointGrad = TRUE))))
    f1 <- suppressMessages(suppressWarnings(nlmixr2(ff$finalUi, d, "focei", ctlF(rc, fast = TRUE))))
    expect_equal(f0$objf, f1$objf, tolerance = 1e-7)
  })

  test_that("1 and 4 threads give the identical ll() gradient and objective", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if(rxode2::getRxThreads() < 4L && parallel::detectCores() < 4L, "needs 4 threads")
    one <- function(cores, m, d, iter = 0L) {
      suppressMessages(suppressWarnings(nlmixr2(
        m,
        d,
        "focei",
        ctlF(
          rxode2::rxControl(method = "dop853", cores = cores),
          sigdig = 4L,
          maxOuterIterations = iter,
          adjointGrad = TRUE
        )
      )))
    }
    for (case in list(list(m = modTheoL, d = nlmixr2data::theo_sd), list(m = modWarfL, d = warfD()))) {
      g1 <- one(1L, case$m, case$d)
      g4 <- one(4L, case$m, case$d)
      expect_gt(nSeeded(g4), 0)
      expect_identical(g1$objf, g4$objf)
      expect_gt(length(.foceiGradDirect(g1)), 0L)
      expect_identical(.foceiGradDirect(g1), .foceiGradDirect(g4))
    }
  })

  test_that("shapes the Laplace route does not cover (AGQ with an ll() endpoint) decline once", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    r1 <- .withMsgs(suppressWarnings(nlmixr2(
      modTheoL,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(
        nAGQ = 3,
        print = 0L,
        covMethod = "",
        maxOuterIterations = 2L,
        rxControl = rxode2::rxControl(method = "dop853"),
        adjointGrad = TRUE
      )
    )))
    expect_length(.note(r1), 1L)
    expect_match(.note(r1), "AGQ with an ll() endpoint", fixed = TRUE)
    expect_equal(nSeeded(r1$f), 0)
  })

  test_that("steady-state doses decline the Laplace route once and the fit equals adjointGrad = FALSE", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    d$SS <- ifelse(d$EVID == 101 | (d$EVID == 1 & d$TIME == 0), 1L, 0L)
    d$II <- ifelse(d$SS == 1, 24, 0)
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    go <- function(ad) {
      .withMsgs(suppressWarnings(nlmixr2(
        modTheoL,
        d,
        "focei",
        ctlF(rxode2::rxControl(method = "dop853"), maxOuterIterations = 2L, adjointGrad = ad)
      )))
    }
    r1 <- go(TRUE)
    expect_length(.note(r1), 1L)
    expect_match(.note(r1), "steady-state doses", fixed = TRUE)
    expect_equal(nSeeded(r1$f), 0)
    expect_identical(r1$f$objf, go(FALSE)$f$objf)
  })

  test_that("a Laplace adjoint fit has tables with the table pool on and off", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    old <- options(nlmixr2.tablePool = TRUE)
    on.exit(options(old), add = TRUE)
    for (pool in c(TRUE, FALSE)) {
      options(nlmixr2.tablePool = pool)
      f <- suppressMessages(suppressWarnings(nlmixr2(
        modTheoL,
        d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "r",
          calcTables = TRUE,
          maxOuterIterations = 2L,
          rxControl = rxode2::rxControl(method = "dop853"),
          adjointGrad = TRUE
        )
      )))
      expect_gt(nSeeded(f), 0)
      expect_true(all(c("IPRED", "PRED") %in% names(f)), info = paste("tablePool", pool))
    }
  })
})
