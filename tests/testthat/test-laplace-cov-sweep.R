nmTest({
  # options(nlmixr2est.outerHessianSweep = TRUE) on an ll() / est = "laplace" fit: the covariance step takes R from the
  # one sweep and S from the exact per-subject scores of the same call, so it runs no finite-difference objective
  # evaluation (fit$env$covEvals counts them per stage).  Reference for the thetas' block: Richardson central
  # differences of the exact gradient for R, per-subject Richardson central differences of the objective for S
  # (each subject fitted alone, its modes re-converged at every point), solves at 1e-10.
  .lapCovModel <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.3
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .lapCovTight <- rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
  .lapCovFit <- function(dat, cm = "r,s", adj = FALSE, rx = .lapCovTight) {
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      suppressMessages(suppressWarnings(nlmixr2(
        .lapCovModel,
        dat,
        "laplace",
        laplaceControl(print = 0L, fast = TRUE, outerOpt = "trust", covMethod = cm, adjointGrad = adj, rxControl = rx)
      )))
    })
  }
  # the objective (and, for R, its exact gradient) at points around the thetas, by a probe in place of the outer optimizer
  .lapCovProbe <- function(fit, dat, pts, wantGrad, adj) {
    .out <- list()
    .pr <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .out$par0 <<- par
      .out$f <<- lapply(pts(par), function(p) {
        .f <- fn(p)
        list(f = .f, g = if (wantGrad) as.numeric(gr(p)) else NULL)
      })
      list(x = par, convergence = 0L, message = "probe")
    }
    .cc <- laplaceControl(
      print = 0L,
      calcTables = FALSE,
      covMethod = "",
      sigdig = 10,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = if (adj) "none" else "newton",
      maxInnerIterations = 1000L,
      outerOpt = .pr,
      rxControl = .lapCovTight,
      scaleType = "norm",
      normType = "constant"
    )
    suppressMessages(suppressWarnings(nlmixr2(fit$finalUi, dat, "laplace", .cc)))
    .out
  }
  .lapCovRef <- function(fit, dat, adj = FALSE) {
    .th <- fit$theta[names(fit$theta) %in% rownames(fit$env$.fdFullR)]
    .nth <- length(.th)
    .h <- function(p) 1e-2 * pmax(1, abs(p))
    .pts <- function(par) {
      .hh <- .h(par)
      .l <- list()
      for (.k in seq_len(.nth)) {
        .e <- numeric(length(par))
        .e[.k] <- 1
        .l <- c(.l, list(par + .hh[.k] * .e, par - .hh[.k] * .e, par + .hh[.k] / 2 * .e, par - .hh[.k] / 2 * .e))
      }
      .l
    }
    .rich <- function(r, get, hk, i) {
      .d1 <- (get(r$f[[i + 1]]) - get(r$f[[i + 2]])) / (2 * hk)
      .d2 <- (get(r$f[[i + 3]]) - get(r$f[[i + 4]])) / hk
      (4 * .d2 - .d1) / 3
    }
    # R: differences of the exact gradient over the whole data
    .r <- .lapCovProbe(fit, dat, .pts, TRUE, adj)
    .H <- matrix(0, .nth, .nth)
    for (.k in seq_len(.nth)) {
      .H[, .k] <- .rich(.r, function(x) x$g[seq_len(.nth)], .h(.r$par0)[.k], 4 * (.k - 1))
    }
    .R <- 0.25 * (.H + t(.H))
    # S: differences of each subject's own objective
    .S <- matrix(0, .nth, .nth)
    for (.id in unique(dat$ID)) {
      .ri <- .lapCovProbe(fit, dat[dat$ID == .id, ], .pts, FALSE, adj)
      .g <- vapply(seq_len(.nth), function(.k) .rich(.ri, function(x) x$f, .h(.ri$par0)[.k], 4 * (.k - 1)), numeric(1))
      .S <- .S + 0.25 * tcrossprod(.g)
    }
    dimnames(.R) <- dimnames(.S) <- list(names(.th), names(.th))
    list(R = .R, S = .S, cov = solve(.R) %*% .S %*% solve(.R))
  }
  .lapCovOk <- function() withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep())
  .lapCovNoFd <- function(fit) {
    .ev <- fit$env$covEvals
    expect_identical(unname(.ev[c("gill", "r", "s", "fullGill", "fullS")]), rep(0L, 5))
    expect_lte(.ev[["fullR"]], 1L)
    expect_true(isTRUE(fit$env$covRSweep))
  }

  test_that("Laplace covariance step: R and S from the sweep, no finite-difference evaluation, the reference's matrix", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.lapCovOk())
    .d <- nlmixr2data::theo_sd
    .fit <- .lapCovFit(.d)
    .lapCovNoFd(.fit)
    .ref <- .lapCovRef(.fit, .d)
    .nm <- rownames(.ref$R)
    expect_lt(max(abs(.fit$env$.fdFullR[.nm, .nm] - .ref$R)) / max(abs(.ref$R)), 1e-5)
    expect_lt(max(abs(.fit$env$.fdFullS[.nm, .nm] - .ref$S)) / max(abs(.ref$S)), 1e-5)
    # the thetas' "r,s", "r" and "s" covariances
    .se <- function(m) sqrt(diag(m))
    expect_true(all(c("r", "s", "r,s") %in% names(.fit$covList)))
    expect_equal(.se(.fit$covList[["r,s"]]), .se(.ref$cov), tolerance = 1e-5)
    expect_equal(.se(.fit$covList[["r"]]), .se(solve(.ref$R)), tolerance = 1e-5)
    expect_equal(.se(.fit$covList[["s"]]), .se(solve(.ref$S)), tolerance = 1e-5)
    # each method asked for alone is no finite-difference step either
    for (.m in c("r", "s")) {
      .one <- .lapCovFit(.d, cm = .m)
      .lapCovNoFd(.one)
    }
  })

  test_that("Laplace covariance step: the sweep matrix does not depend on the number of threads", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.lapCovOk())
    .d <- nlmixr2data::theo_sd
    .a <- .lapCovFit(.d, rx = rxode2::rxControl(cores = 1L))
    .b <- .lapCovFit(.d, rx = rxode2::rxControl(cores = 4L))
    .lapCovNoFd(.a)
    .lapCovNoFd(.b)
    expect_equal(.a$env$.fdFullR, .b$env$.fdFullR, tolerance = 1e-10)
    expect_equal(.a$env$.fdFullS, .b$env$.fdFullS, tolerance = 1e-10)
    expect_equal(.a$cov, .b$cov, tolerance = 1e-10)
  })

  test_that("Laplace covariance step: without the option the finite-difference step runs", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d <- .d[.d$ID %in% unique(.d$ID)[1:6], ]
    .off <- withr::with_options(list(nlmixr2est.outerHessianSweep = NULL), {
      suppressMessages(suppressWarnings(nlmixr2(
        .lapCovModel,
        .d,
        "laplace",
        laplaceControl(print = 0L, fast = TRUE, covMethod = "r,s")
      )))
    })
    expect_gt(sum(.off$env$covEvals[c("gill", "r", "s", "fullGill", "fullR")]), 0L)
    expect_false(isTRUE(.off$env$covRSweep))
  })
})
