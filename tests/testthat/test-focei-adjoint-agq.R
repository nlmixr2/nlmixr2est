# First-order AGQ route (agqControl(adjointGrad = TRUE), #1496): the quadrature nodes solve the
# lean model itself, each node sweeps its (f, R) seeds back x-only, and the eta-hat sweeps
# (nu_c pairs, sweeps A and B) carry the node weight matrix W_agq.  Needs an rxode2 with the
# continuous adjoint and its first-order companions.

nmTest({
  skip_if_not(.foceiAdjointRxOk() && .foceiLeanRxOk(), "this rxode2 has no first-order adjoint route")
  mod <- .adjModTh
  tight <- function(m) rxode2::rxControl(method = m, atol = 1e-10, rtol = 1e-10)
  ctlA <- function(rc, sigdig = 8L, maxOuterIterations = 0L, ...) {
    agqControl(
      nAGQ = 3,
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
  warfD <- function(n = 10L) {
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp" & d$id %in% sort(unique(d$id))[seq_len(n)], c("id", "time", "amt", "dv", "evid", "wt")]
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
  at <- function(m, p) if (length(p)) do.call(rxode2::ini, c(list(rxode2::rxode2(m)), as.list(p))) else m
  # the first-order AGQ gradient and the forward-sensitivity one, one solver, one point
  gradPair <- function(m, d, rc, ...) {
    fit <- function(...) suppressMessages(suppressWarnings(nlmixr2(m, d, "agq", ctlA(rc, ...))))
    fa <- fit(adjointGrad = TRUE, ...)
    ff <- fit(fast = TRUE, ...)
    list(fit = fa, nl = nSeeded(fa), ga = .foceiGradDirect(fa), gf = .foceiGradDirect(ff))
  }
  logRel <- function(label, e) message(sprintf("  agq adjoint %s: relative error %.2e", label, e))

  test_that("AGQ gradient equals the forward-sensitivity gradient (theo, dop853 and liblsoda)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    for (m in c("dop853", "liblsoda")) {
      for (p in list(NULL, c(tka = 0.1, tcl = 0.9), c(tka = 0.6, tv = 3.1, wtcl = 0.2))) {
        r <- gradPair(at(mod, p), d, tight(m))
        expect_gt(r$nl, 0)
        nm <- names(r$gf)
        expect_equal(names(r$ga), nm)
        e <- rel(r$ga[nm], r$gf[nm])
        logRel(paste("theo", m, paste(names(p), collapse = ",")), e)
        expect_lt(e, if (m == "dop853") 1e-8 else 1e-7)
        expect_identical(r$fit$env$nOuterFdInd, 0L)
      }
    }
  })

  test_that("AGQ gradient equals the forward one on warfarin (three etas, covariate coefficients)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- warfD()
    for (m in c("dop853", "liblsoda")) {
      r <- gradPair(modWarf, d, tight(m))
      expect_gt(r$nl, 0)
      nm <- names(r$gf)
      e <- rel(r$ga[nm], r$gf[nm])
      logRel(paste("warfarin", m), e)
      expect_lt(e, 1e-6)
    }
  })

  test_that("AGQ gradient equals Richardson differences of the objective", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    for (case in list(
      list(m = mod, d = nlmixr2data::theo_sd, tol = 1e-5, lab = "theo"),
      list(m = modWarf, d = warfD(), tol = 1e-4, lab = "warfarin")
    )) {
      for (m in c("dop853", "liblsoda")) {
        r <- gradPair(case$m, case$d, tight(m))
        nf <- intersect(names(r$gf), names(fixef(r$fit)))
        fdv <- .ofvFd(r$fit, case$d, "agq", ctlA(tight("dop853"), fast = TRUE), nf, richardson = TRUE)
        e <- rel(unname(r$ga[nf]), unname(fdv))
        logRel(paste(case$lab, m, "vs FD"), e)
        expect_lt(e, case$tol)
      }
    }
  })

  test_that("an AGQ fit matches the forward fit's objective at the same point and its estimates", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    rc <- rxode2::rxControl(method = "dop853")
    fa <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      d,
      "agq",
      ctlA(rc, sigdig = 4L, maxOuterIterations = 500L, adjointGrad = TRUE)
    )))
    ff <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      d,
      "agq",
      ctlA(rc, sigdig = 4L, maxOuterIterations = 500L, fast = TRUE)
    )))
    expect_gt(nSeeded(fa), 0)
    expect_equal(fa$objf, ff$objf, tolerance = 1e-5)
    expect_equal(fixef(fa), fixef(ff), tolerance = 1e-3)
    expect_identical(unname(fa$control$rxControl$method), unname(rc$method))
    # the objective at the forward fit's estimates, by either route
    f0 <- suppressMessages(suppressWarnings(nlmixr2(ff$finalUi, d, "agq", ctlA(rc, adjointGrad = TRUE))))
    f1 <- suppressMessages(suppressWarnings(nlmixr2(ff$finalUi, d, "agq", ctlA(rc, fast = TRUE))))
    expect_equal(f0$objf, f1$objf, tolerance = 1e-9)
  })

  test_that("1 and 4 threads give the identical AGQ gradient and objective", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if(rxode2::getRxThreads() < 4L && parallel::detectCores() < 4L, "needs 4 threads")
    one <- function(cores, m, d, iter = 0L) {
      suppressMessages(suppressWarnings(nlmixr2(
        m,
        d,
        "agq",
        ctlA(
          rxode2::rxControl(method = "dop853", cores = cores),
          sigdig = 4L,
          maxOuterIterations = iter,
          adjointGrad = TRUE
        )
      )))
    }
    for (case in list(list(m = mod, d = nlmixr2data::theo_sd), list(m = modWarf, d = warfD()))) {
      g1 <- one(1L, case$m, case$d)
      g4 <- one(4L, case$m, case$d)
      expect_gt(nSeeded(g4), 0)
      expect_identical(g1$objf, g4$objf)
      expect_gt(length(.foceiGradDirect(g1)), 0L)
      expect_identical(.foceiGradDirect(g1), .foceiGradDirect(g4))
    }
  })

  test_that("shapes the AGQ route does not cover (the Laplace, nAGQ = 1) decline once", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    rc <- rxode2::rxControl(method = "dop853")
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    r1 <- .withMsgs(suppressWarnings(nlmixr2(
      mod,
      d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "", maxOuterIterations = 2L, rxControl = rc, adjointGrad = TRUE)
    )))
    expect_length(.note(r1), 1L)
    expect_match(.note(r1), "using the adjointGrad = FALSE gradient on 'dop853'", fixed = TRUE)
    expect_equal(nSeeded(r1$f), 0)
  })

  test_that("AGQ with a transformed DV (lnorm) declines once at build and equals adjointGrad = FALSE", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    d <- d[d$EVID != 0 | d$DV > 0, ]
    modLn <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; lnorm.sd <- 0.5 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ lnorm(lnorm.sd) })
    }
    .note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    go <- function(ad) {
      .withMsgs(suppressWarnings(nlmixr2(
        modLn,
        d,
        "agq",
        agqControl(
          nAGQ = 3,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 3L,
          rxControl = rxode2::rxControl(method = "dop853"),
          adjointGrad = ad
        )
      )))
    }
    r1 <- go(TRUE)
    r0 <- go(FALSE)
    expect_length(.note(r1), 1L)
    expect_match(.note(r1), "transformed DV", fixed = TRUE)
    expect_equal(nSeeded(r1$f), 0)
    expect_identical(r1$f$objf, r0$f$objf)
  })
})
