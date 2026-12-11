nmTest({
  # shi21Hessian() (src/shi21.cpp) builds a Hessian by finite differences of a
  # gradient.  Two callers share it: nlmCalcHessian() (the nlm and nlminb
  # Hessians, est="trust") and calcEtaHessian() (the FOCEi inner Hessian of a
  # non-normal endpoint).

  # The nlm problem for .mod, set up the way a fit sets it up; the scaled
  # starting point is returned and the problem is freed when `f` returns.
  .withNlmProblem <- function(mod, data, control, f) {
    .ui <- rxode2::rxode2(mod)
    .ret <- new.env(parent = emptyenv())
    .foceiPreProcessData(data, .ret, .ui, control$rxControl)
    .p <- setNames(.ui$nlmParIni, .ui$nlmParName)
    on.exit(.nlmFreeEnv())
    .env <- .nlmSetupEnv(.p, .ui, .ret$dataSav, .ui$nlmSensModel, control)
    f(.env$par.ini + 0)
  }

  test_that("a Hessian column with both legs non-finite is NA and leaves theta where it was", {
    skip_on_cran()
    # exp() overflows to Inf once |E0 - 0.5| > 1.31e-3, so the gradient in E0
    # is infinite on both sides of E0 = 0.5 at any step bigger than that.
    .mod <- function() {
      ini({
        E0 <- 0.5
        Em <- 0.5
        E50 <- 2
      })
      model({
        v <- E0 + Em * time / (E50 + time)
        ll(bin) ~ DV * v - log(1 + exp(v)) - exp(1e9 * ((E0 - 0.5)^2 - 1e-6))
      })
    }
    .d <- data.frame(ID = 1L, TIME = seq(0.1, 10, length.out = 60), AMT = 0, EVID = 0L)
    .d$DV <- as.integer(seq_len(nrow(.d)) %% 3 == 0)
    # shi21maxHess = 1: the first call's one-iteration step search finds no
    # finite E0 leg and keeps its starting step (2.6e-2 on the scaled theta),
    # so the second call differences E0 at that step, outside the window.
    .ctl <- nlmControl(print = 0L, solveType = "hessian", optimHessType = "central", shi21maxHess = 1L)
    .withNlmProblem(.mod, .d, .ctl, function(x) {
      .nlmixrNlmFunC(x)
      # The objective with solveType = "hessian" works on R's own vector, which
      # for nlm and nlminb is the optimizer's iterate: the Hessian has to leave
      # it exactly as it was.
      x0 <- x + 0
      r <- .nlmixrNlmFunC(x)
      expect_identical(x, x0)
      .h <- attr(r, "hessian")
      # E0's column has no usable difference, so it is NA, and the symmetrized
      # matrix carries that into E0's row; the others are differences
      # (is.na(): the symmetrizing sum can carry NA or NaN)
      expect_identical(is.na(unname(.h[1, ])), rep(TRUE, 3))
      expect_identical(is.na(unname(.h[, 1])), rep(TRUE, 3))
      expect_true(all(is.finite(.h[-1, -1])))
      expect_true(all(.h[-1, -1] != 0))
    })
  })

  test_that("a cached step that does not move x gives an NA column, not 0", {
    .gr <- function(x) x
    for (.central in c(FALSE, TRUE)) {
      # one iteration ends on a step too small to move 1e15; the second call
      # reuses it
      .r1 <- shi21HessianWrap(.gr, 1e15, 1e15, .central, 0, 1L)
      expect_true(is.na(.r1$H[1, 1]), info = .central)
      expect_true(.r1$hh > 0 && 1e15 + .r1$hh == 1e15, info = .central)
      .r2 <- shi21HessianWrap(.gr, 1e15, 1e15, .central, .r1$hh, 1L)
      expect_true(is.na(.r2$H[1, 1]), info = .central)
      # the same cached step at x = 1 moves it, so the slope is the difference
      expect_equal(shi21HessianWrap(.gr, 1, 1, .central, .r1$hh, 1L)$H[1, 1], 1, info = .central)
    }
    expect_error(shi21HessianWrap(.gr, c(1, 2), c(1, 2), TRUE, 0, 1L), "same length")
  })

  test_that("the Hessian matches the gradient's Jacobian, searched and cached", {
    skip_on_cran()
    # Cubic in a and quadratic otherwise: the gradient is quadratic, so a
    # central difference of it is exact at any step, while a forward one is off
    # in the (a, a) cell by an amount set by a's step.
    .mod <- function() {
      ini({
        a <- 0.3
        b <- -0.2
        c <- 0.7
      })
      model({
        v <- a + b * time
        ll(bin) ~ DV * v + 0.5 * a^3 - 2 * (a - 0.5)^2 - a * b - 3 * (b + 1)^2 + b * c + 0.25 * a * c - 0.5 * c^2
      })
    }
    .d <- data.frame(ID = 1L, TIME = seq(0.1, 10, length.out = 20), AMT = 0, EVID = 0L)
    .d$DV <- as.integer(seq_len(nrow(.d)) %% 2 == 0)
    .acc <- new.env(parent = emptyenv())
    .acc$hess <- list()
    for (.type in c("central", "forward")) {
      .ctl <- nlmControl(print = 0L, solveType = "hessian", optimHessType = .type)
      .withNlmProblem(.mod, .d, .ctl, function(x) {
        .gr <- function(p) optimFunC(p, TRUE)
        .h <- 1e-3
        .acc$oracle <- vapply(
          seq_along(x),
          function(k) {
            .e <- replace(numeric(length(x)), k, .h)
            (.gr(x + .e) - .gr(x - .e)) / (2 * .h)
          },
          numeric(length(x))
        )
        # first call searches the steps, second reuses them
        .acc$hess[[.type]] <- lapply(1:2, function(.i) attr(.nlmixrNlmFunC(x + 0), "hessian"))
      })
    }
    # cross terms are nonzero, so a swapped column or row would show
    .oracle <- .acc$oracle
    expect_true(all(.oracle[upper.tri(.oracle)] != 0))
    for (.i in 1:2) {
      expect_equal(.acc$hess$central[[.i]], .oracle, tolerance = 1e-6, info = .i)
    }
    # forward differs from the oracle in exactly the (a, a) cell
    .off <- abs(.acc$hess$forward[[1]] - .oracle) > 1e-6 * abs(.oracle)
    expect_equal(sum(.off), 1L)
    expect_true(.off[1, 1])
    # the step cached for the second call is the one the search settled on
    expect_equal(.acc$hess$forward[[2]], .acc$hess$forward[[1]], tolerance = 1e-10)
  })

  test_that("a gradient component the column does not touch leaves its step alone (#1188)", {
    skip_on_cran()
    # g_c depends on a only through a tiny cubic term, so its third difference
    # along a is far below the noise bound (r << 1) but not zero: the legacy
    # ratio let it pin the search ratio near 0 and cap a's step at hMax.  The
    # term has to be there: without it that difference is one ulp of roundoff
    # on one platform and exactly 0 on another, and a zero is left out of the
    # legacy mean, so the old rule is only wrong where the roundoff is not 0.
    .mod <- function() {
      ini({
        a <- 0.3
        b <- -0.2
        c <- 0.7
      })
      model({
        v <- a + b * time
        ll(bin) ~ DV * v - log(1 + exp(v)) - exp(4 * a) - 0.1 * exp(0.5 * b) - 0.5 * c^2 + 0.01 * c^4 + 1e-7 * c * a^3
      })
    }
    .d <- data.frame(ID = 1L, TIME = seq(0.1, 10, length.out = 20), AMT = 0, EVID = 0L)
    .d$DV <- as.integer(seq_len(nrow(.d)) %% 2 == 0)
    .ctl <- nlmControl(print = 0L, solveType = "hessian", optimHessType = "central")
    .old <- .shi21RatioCensor()
    on.exit(.shi21RatioCensor(.old))
    # .nlmSetupEnv() reads the option
    .err <- vapply(
      c("legacy", "detected"),
      function(.type) {
        withr::local_options(list(nlmixr2est.shi21RatioCensor = .type))
        .withNlmProblem(.mod, .d, .ctl, function(x) {
          .gr <- function(p) optimFunC(p + 0, TRUE)
          .oracle <- numDeriv::jacobian(.gr, x + 0)
          .oracle <- (.oracle + t(.oracle)) / 2
          .h <- attr(.nlmixrNlmFunC(x + 0), "hessian")
          # cross terms can be exactly 0, so scale by the diagonal
          max(abs(.h - .oracle) / sqrt(abs(outer(diag(.oracle), diag(.oracle)))))
        })
      },
      numeric(1)
    )
    expect_gt(.err[["legacy"]], 1)
    expect_lt(.err[["detected"]], 1e-3)

    # a fit reads the option: nlminb on the legacy Hessian stops well short
    .fit <- function(type) {
      withr::with_options(list(nlmixr2est.shi21RatioCensor = type), {
        suppressMessages(nlmixr2(.mod, .d, est = "nlminb", control = nlminbControl(print = 0L)))$objf
      })
    }
    .ofv <- vapply(c("legacy", "detected"), .fit, numeric(1))
    expect_gt(.ofv[["legacy"]] - .ofv[["detected"]], 1)
  })

  test_that("a non-normal-endpoint FOCEi fit reports llikObs at its final ETAs", {
    skip_on_cran()
    # A dnorm() endpoint sets needOptimHess: the inner Hessian is a finite
    # difference of the eta gradient, and every leg re-solves the subject,
    # rewriting its per-observation log-likelihoods.  The fit still has to
    # report them at its ETAs, not at the last leg.
    .one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- log(2.7)
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd) + dnorm()
      })
    }
    .check <- function(control) {
      .fit <- suppressMessages(suppressWarnings(
        nlmixr2(.one.cmt, nlmixr2data::theo_sd, "focei", control = control)
      ))
      .ll <- .fit$llikObs
      .ll <- .ll[!is.na(.ll)] # dose records
      # the table's IPRED is solved at the fit's ETAs
      expect_equal(
        .ll,
        dnorm(.fit$DV, .fit$IPRED, .fit$theta[["add.sd"]], log = TRUE),
        tolerance = 1e-10
      )
    }
    # central and forward differences (the final objective re-searches the
    # steps), and the trust inner optimizer
    .check(foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L))
    .check(foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L, optimHessCovType = "forward"))
    .check(foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L, innerOpt = "trust", hessianMethod = "fd"))
  })
})
