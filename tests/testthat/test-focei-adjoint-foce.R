# First-order (lean) FOCE on the continuous adjoint (foceiControl(adjointGrad = TRUE, interaction =
# FALSE); #1496): the frozen-variance mode's exact Hf from nu_c pair terms, the eta-hat three-pass
# sweep and, under "nonmem", the population-prediction x-adjoint at eta = 0; no interaction terms.

# one subject: neta etas, two non-mu directions, one sigma, two omega parameters
.foceLeanBlock <- function(neta, fp, nobs = 8L) {
  nd <- neta + 2L
  A <- array(rnorm(nobs * nd * nd, sd = 0.3), c(nobs, nd, nd))
  for (o in seq_len(nobs)) {
    A[o, , ] <- (A[o, , ] + t(A[o, , ])) / 2
  }
  f <- exp(rnorm(nobs))
  R0 <- 0.1 + 0.05 * f^2
  aR <- matrix(rnorm(nobs * nd, sd = 0.1), nobs, nd)
  dOi <- array(0, c(neta, neta, 2L))
  for (k in 1:2) {
    m <- matrix(rnorm(neta * neta), neta)
    dOi[,, k] <- m + t(m)
  }
  list(
    neta = neta,
    nth = neta + 2L,
    nsg = 1L,
    nom = 2L,
    fp = as.integer(fp),
    censOpt = 0L,
    a = matrix(rnorm(nobs * nd), nobs, nd),
    aRe = if (fp) aR else matrix(0, nobs, nd),
    aRc = aR,
    R0sig = matrix(abs(rnorm(nobs)), nobs, 1L),
    A = A,
    dOi = dOi,
    cens = integer(nobs),
    lim = rep(-Inf, nobs),
    dirTh = c(seq_len(neta), neta + 1:2),
    sigCol = 1L,
    f = f,
    y = f + rnorm(nobs) * sqrt(R0),
    R0 = R0,
    eta = rnorm(neta, sd = 0.2),
    tr28 = rnorm(2L),
    Oi = solve(diag(0.1, neta) + 0.02)
  )
}
.foceLeanCensor <- function(b) {
  b$cens[c(2, 5)] <- 1L
  b$y[c(2, 5)] <- b$f[c(2, 5)] + 0.3
  b$cens[4] <- -1L
  b$y[4] <- b$f[4] - 0.2
  b
}
.foceLeanRun <- function(b) .Call(`_nlmixr2est_foceLeanTest_`, b, PACKAGE = "nlmixr2est")

test_that("the lean FOCE kernel and seeds reproduce the FOCE kernel (#1496)", {
  set.seed(1500)
  for (fp in c(TRUE, FALSE)) {
    for (neta in 1:3) {
      for (cens in c(FALSE, TRUE)) {
        b <- .foceLeanBlock(neta, fp)
        if (cens) {
          b <- .foceLeanCensor(b)
        }
        for (censOpt in if (cens) 0:1 else 0L) {
          b$censOpt <- censOpt
          r <- .foceLeanRun(b)
          expect_true(all(is.finite(r$lean)))
          expect_equal(r$lean, r$old, tolerance = 1e-10)
          # etaP of the closed-form rows (mu-referenced thetas, sigma, omega)
          k <- c(seq_len(neta), b$nth + seq_len(b$nsg + b$nom))
          expect_equal(r$etaPlean[, k], r$etaPold[, k], tolerance = 1e-10)
        }
      }
    }
  }
})

nmTest({
  skip_if_not(.foceiAdjointRxOk() && .foceiLeanRxOk(), "this rxode2 has no first-order adjoint route")
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  rc <- function(method) rxode2::rxControl(method = method, atol = 1e-10, rtol = 1e-10)
  mk <- function(err) {
    sd <- c(if (grepl("add", err)) "add.sd <- 0.8", if (grepl("prop", err)) "prop.sd <- 0.1")
    eval(parse(
      text = sprintf(
        "function() {
      ini({ tka <- 0.3; tcl <- 1.1; tv <- 3.3; wtcl <- 0.5
        eta.cl ~ 0.3; eta.v ~ 0.1
        %s })
      model({ ka <- exp(tka)
        cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ %s })
    }",
        paste(sd, collapse = "; "),
        err
      )
    ))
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
  warfD <- function() {
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp", c("id", "time", "amt", "dv", "evid", "wt")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT")
    d
  }
  ctl <- function(foce, rx, maxInnerIterations = 500L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 6,
      maxOuterIterations = 0L,
      rxControl = rx,
      foceEbeTol = 1e-11,
      interaction = FALSE,
      foce = foce,
      maxInnerIterations = maxInnerIterations,
      ...
    )
  }
  # the adjoint gradient at the initial estimates, the forward analytic one, and FD of the objective
  gradPair <- function(m, d, foce, rx, fd = FALSE, inner = 500L) {
    pa <- suppressWarnings(suppressMessages(nlmixr2(
      m,
      d,
      "foce",
      ctl(foce, rx, adjointGrad = TRUE, maxInnerIterations = inner)
    )))
    pf <- suppressWarnings(suppressMessages(nlmixr2(
      m,
      d,
      "foce",
      ctl(foce, rx, fast = TRUE, maxInnerIterations = inner)
    )))
    ga <- .foceiGradDirect(pa)
    gf <- .foceiGradDirect(pf)
    expect_false(is.null(ga))
    expect_gt(pa$env$nAdjSeeded, 0)
    expect_equal(sum(pa$env$nGradDecline), 0)
    expect_equal(pa$env$nNewtonIter, pf$env$nNewtonIter)
    r <- list(rel = rel(ga[names(gf)], gf), ga = ga, gf = gf)
    if (fd) {
      nf <- intersect(names(gf), names(fixef(pa)))
      fdv <- .ofvFd(pa, d, "foce", ctl(foce, rx, fast = TRUE, maxInnerIterations = inner), nf, richardson = TRUE)
      r$fd <- rel(unname(ga[nf]), unname(fdv))
    }
    r
  }

  test_that("lean FOCE gradient on theo: forward gradient to 1e-8 and Richardson FD to 5e-5, dop853 and liblsoda", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    for (meth in c("dop853", "liblsoda")) {
      for (cs in list(
        c("add(add.sd)", "nonmem"),
        c("prop(prop.sd)", "nonmem"),
        c("prop(prop.sd)", "foce+"),
        c("add(add.sd) + prop(prop.sd)", "nonmem")
      )) {
        r <- gradPair(mk(cs[1]), d, cs[2], rc(meth), fd = TRUE)
        expect_lt(r$rel, 1e-8, label = paste(meth, cs[1], cs[2], "vs forward"))
        expect_lt(r$fd, 5e-5, label = paste(meth, cs[1], cs[2], "vs FD"))
      }
    }
  })

  test_that("lean FOCE gradient with an inner stopped early (the mode Newton iterates), nonmem and foce+", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    for (cs in list(c("nonmem", 2L), c("foce+", 1L))) {
      r <- gradPair(
        mk("add(add.sd) + prop(prop.sd)"),
        nlmixr2data::theo_sd,
        cs[1],
        rc("dop853"),
        inner = as.integer(cs[2])
      )
      expect_lt(r$rel, 1e-8)
    }
  })

  test_that("lean FOCE gradient with M3-censored observations", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    d$CENS <- 0L
    i <- which(d$EVID == 0 & d$DV < 2)
    d$CENS[i] <- 1L
    d$DV[i] <- 2
    r <- gradPair(mk("add(add.sd) + prop(prop.sd)"), d, "foce+", rc("dop853"), inner = 1L)
    expect_lt(r$rel, 1e-8)
  })

  test_that("lean FOCE gradient on warfarin (covariate coefficients): forward and FD, dop853 and liblsoda", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    for (meth in c("dop853", "liblsoda")) {
      r <- gradPair(modWarf, warfD(), "nonmem", rc(meth), fd = TRUE)
      expect_lt(r$rel, 1e-7, label = paste(meth, "vs forward"))
      # (the FD of the frozen-variance objective is noisier on warfarin: 2e-4 measured, same for both
      # solvers while the adjoint equals the forward gradient to 1e-7)
      expect_lt(r$fd, 1e-3, label = paste(meth, "vs FD"))
    }
  })

  test_that("a lean FOCE fit matches the forward fit; the user's method comes back", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    dop <- rxode2::rxControl(method = "dop853")
    f <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        mk("add(add.sd)"),
        d,
        "foce",
        foceiControl(
          print = 0L,
          covMethod = "",
          sigdig = 4,
          maxInnerIterations = 300L,
          interaction = FALSE,
          outerOpt = "nlminb",
          rxControl = dop,
          ...
        )
      )))
    }
    fa <- f(adjointGrad = TRUE)
    ff <- f(fast = TRUE)
    expect_gt(fa$env$nAdjSeeded, 0)
    expect_equal(fa$objf, ff$objf, tolerance = 1e-5)
    expect_equal(fixef(fa), fixef(ff), tolerance = 1e-3)
    expect_identical(unname(fa$control$rxControl$method), unname(dop$method))
  })

  test_that("1 and 4 threads give the identical lean FOCE gradient and fit", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if(rxode2::getRxThreads() < 4L && parallel::detectCores() < 4L, "needs 4 threads")
    one <- function(cores, foce, iter = 0L) {
      suppressMessages(suppressWarnings(nlmixr2(
        modWarf,
        warfD(),
        "foce",
        foceiControl(
          print = 0L,
          covMethod = "",
          sigdig = 4,
          maxInnerIterations = 300L,
          outerOpt = "nlminb",
          maxOuterIterations = iter,
          adjointGrad = TRUE,
          interaction = FALSE,
          foce = foce,
          rxControl = rxode2::rxControl(method = "dop853", cores = cores)
        )
      )))
    }
    for (foce in c("nonmem", "foce+")) {
      g1 <- one(1L, foce)
      g4 <- one(4L, foce)
      expect_gt(g4$env$nAdjSeeded, 0)
      expect_identical(g1$objf, g4$objf)
      expect_identical(.foceiGradDirect(g1), .foceiGradDirect(g4))
    }
    expect_identical(one(1L, "nonmem", 5L)$objf, one(4L, "nonmem", 5L)$objf)
  })
})
