nmTest({
  # The mu-referenced families profile the regressed thetas out of the outer problem (#2177)
  .muHessModel <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wt.cl <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + wt.cl * log(WT / 70) + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .muHessFit <- function(model, est, ...) {
    suppressMessages(suppressWarnings(nlmixr2(
      model,
      nlmixr2data::theo_sd,
      est,
      foceiControl(
        fast = TRUE,
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        muModelTol = 1e-8,
        muModelMaxCycles = 200L,
        ...
      )
    )))
  }

  test_that("the mu-profiled outer Hessian is the Jacobian of the outer gradient through the M-step", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .err <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .h <- control$hessian(par)
      .n <- length(par)
      .f <- matrix(0, .n, .n)
      for (.i in seq_len(.n)) {
        .s <- 1e-4 * max(abs(par[.i]), 1)
        .p1 <- .p2 <- par
        .p1[.i] <- .p1[.i] + .s
        .p2[.i] <- .p2[.i] - .s
        # the objective first: it runs the regression M-step the gradient is read at
        fn(.p1)
        .g1 <- gr(.p1)
        fn(.p2)
        .g2 <- gr(.p2)
        .f[, .i] <- (.g1 - .g2) / (2 * .s)
      }
      .err$rel <- max(abs(.h - (.f + t(.f)) / 2)) / max(abs(.h))
      .err$n <- .n
      list(x = par, convergence = 0L, message = "probe")
    }
    # without the (d2b/dp2)' g_b term (#2265) mfoce is ~2% off here, mfocei and ifocei ~1.4e-3
    for (.est in c("mfoce", "mfocei", "ifocei")) {
      .start <- .muHessFit(.muHessModel, .est, outerOpt = "nlminb")$finalUi
      .err$rel <- NULL
      .fit <- .muHessFit(.start, .est, outerOpt = .hook)
      expect_gt(.fit$env$nMuProfileHess2, 0L, label = .est)
      expect_equal(.fit$env$nMuProfileHess2Off, 0L, label = .est)
      # tka, tcl, tv and wt.cl are regressed; the outer problem keeps 2 residual + 3 omega parameters
      expect_equal(.err$n, 5L, label = .est)
      expect_lt(.err$rel, if (.est == "mfoce") 3e-3 else 8e-4, label = .est)
    }
    # a user-fixed covariate coefficient (kept in the model: literalFix = FALSE) is held out of the regression,
    # so it adds no fixed-point condition
    .fixed <- .muHessModel |> ini(wt.cl = fix(0.1))
    .start <- .muHessFit(.fixed, "mfocei", outerOpt = "nlminb", literalFix = FALSE)$finalUi
    .err$rel <- NULL
    .muHessFit(.start, "mfocei", outerOpt = .hook, literalFix = FALSE)
    expect_equal(.err$n, 5L)
    expect_lt(.err$rel, 5e-3)
    # a mu theta the regression pins at its bound is held too
    .clamped <- .muHessModel |> ini(tv = c(0, 3.3, 3.3))
    .err$rel <- NULL
    .muHessFit(.clamped, "mfocei", outerOpt = .hook)
    expect_equal(.err$n, 5L)
    expect_lt(.err$rel, 5e-3)
  })

  test_that("the mu-profiled outer gradient is the gradient of the objective (#2251)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .res <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .res$g <- gr(par)
      .res$f <- vapply(
        seq_along(par),
        function(.i) {
          .s <- 1e-4 * max(abs(par[.i]), 1)
          .p1 <- .p2 <- par
          .p1[.i] <- .p1[.i] + .s
          .p2[.i] <- .p2[.i] - .s
          (fn(.p1) - fn(.p2)) / (2 * .s)
        },
        numeric(1)
      )
      list(x = par, convergence = 0L, message = "probe")
    }
    # each component; without the mu thetas' score carried through the M-step, mfoce is ~3% off here
    # (not irls: its weights are n1qn1's per-eta scales, which follow the inner search's start, so its
    # objective moves ~0.3% with the warm start and does not difference this closely)
    for (.est in c("mfoce", "mfocei")) {
      .res$g <- NULL
      .fit <- .muHessFit(.muHessModel, .est, outerOpt = .hook)
      expect_gt(.fit$env$nAnalyticGradDirect, 0L)
      # the hook's gradient too: a declined profile falls back to finite differences
      expect_equal(.fit$env$nFDGradFast, 0L)
      expect_equal(.fit$env$nMuProfileOff, 0L)
      expect_gt(.fit$env$nMuProfileOn, 0L)
      expect_length(.res$g, 5L)
      expect_lt(max(abs(.res$g - .res$f) / pmax(abs(.res$f), 1)), 5e-3, label = .est)
    }
    # ll(): the general-likelihood kernel forms the eta sensitivities the profile needs
    .llModel <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wt.cl <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + wt.cl * log(WT / 70) + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ll(err) ~ -log(add.sd) - 0.5 * log(2 * pi) - 0.5 * ((DV - cp) / add.sd)^2
      })
    }
    .res$g <- NULL
    .fit <- .muHessFit(.llModel, "mfocei", outerOpt = .hook)
    expect_gt(.fit$env$nAnalyticGradDirect, 0L)
    # the hook's gradient too: a declined profile falls back to finite differences
    expect_equal(.fit$env$nFDGradFast, 0L)
    expect_equal(.fit$env$nMuProfileOff, 0L)
    expect_gt(.fit$env$nMuProfileOn, 0L)
    expect_length(.res$g, 4L)
    expect_lt(max(abs(.res$g - .res$f) / pmax(abs(.res$f), 1)), 5e-3)
  })

  test_that("mfoce: trust and nlminb reach the same objective (#2251)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .nlminb <- .muHessFit(.muHessModel, "mfoce", outerOpt = "nlminb")
    .trust <- .muHessFit(.muHessModel, "mfoce", outerOpt = "trust", outerTrustHessian = "hybrid")
    for (.f in list(.nlminb, .trust)) {
      expect_gt(.f$env$nAnalyticGradDirect, 0L)
      expect_equal(.f$env$nFDGradFast, 0L)
      expect_equal(.f$env$nMuProfileOff, 0L)
      expect_gt(.f$env$nMuProfileOn, 0L)
    }
    expect_lt(abs(.trust$objf - .nlminb$objf), 2e-3)
  })

  test_that("an M-step stopped by its cycle cap leaves the gradient unprofiled (#2251)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # one cycle: the objective is f(p, b) at the b carried over, and f_p is its slope
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .muHessModel,
      nlmixr2data::theo_sd,
      "mfoce",
      foceiControl(
        fast = TRUE,
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        outerOpt = "nlminb",
        muModelMaxCycles = 1L
      )
    )))
    expect_gt(.fit$env$nAnalyticGradDirect, 0L)
    expect_gt(.fit$env$nMuProfileOff, 0L)
    expect_equal(.fit$env$nMuProfileOn, 0L)
  })

  test_that("trust reads the mu-profiled analytic Hessian and reaches the nlminb objective", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .nlminb <- .muHessFit(.muHessModel, "mfocei", outerOpt = "nlminb")
    .trust <- .muHessFit(.muHessModel, "mfocei", outerOpt = "trust", outerTrustHessian = "analytic")
    expect_gt(.trust$env$optReturn$hessianEvaluations, 0L)
    expect_false(.trust$env$optReturn$hessianFallback)
    expect_lt(.trust$objf, .nlminb$objf + 1e-3)
  })
})
