# A fit with fast = TRUE registers the gradient's augmented model for the pooled
# solve.  The covariance builds its own model, whose columns are elsewhere: solved
# as the registered one, the residual variance was read from another column.

nmTest({
  .caMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.cl ~ 0.1
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .caAddProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.5
      prop.sd <- 0.1
      eta.cl ~ 0.1
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }

  test_that("the analytic covariance of a fast = TRUE fit is that of fast = FALSE", {
    for (.mod in list(.caMod, .caAddProp)) {
      .fit <- function(fast, covMethod) {
        suppressWarnings(suppressMessages(nlmixr2(
          .mod,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(print = 0, calcTables = FALSE, covMethod = covMethod, fast = fast)
        )))
      }
      .fast <- .fit(TRUE, "analytic")
      expect_identical(.fast$covMethod, "analytic (full)")
      .slow <- .fit(FALSE, "analytic")
      expect_equal(sqrt(diag(.fast$cov)), sqrt(diag(.slow$cov)), tolerance = 0.02)
      .r <- .fit(TRUE, "r")
      .th <- rownames(.r$cov)
      expect_equal(sqrt(diag(.fast$cov))[.th], sqrt(diag(.r$cov)), tolerance = 0.05)
    }
  })

  # the per-subject augmented solve is a solve of the fit: d/dt(cen) <- b * X gives cen(1) = 2b with linear
  # covariates and b with LOCF, so R[b,b] is 9 or 2.25
  test_that("the analytic covariance solves with the fit's solve settings", {
    .m <- function() {
      ini({
        a <- 5
        b <- 1
        eta.a ~ 3.5
        add.sd <- fix(1)
      })
      model({
        d/dt(cen) <- b * X
        cp <- a + eta.a + cen
        cp ~ add(add.sd)
      })
    }
    .d <- data.frame(
      ID = rep(1:4, each = 2),
      TIME = c(0, 1),
      EVID = 0,
      AMT = 0,
      X = c(1, 3),
      DV = c(3, 5, 3, 5, 7, 9, 7, 9)
    )
    .fit <- function(covMethod, interp, fast) {
      suppressWarnings(suppressMessages(nlmixr2(
        .m,
        .d,
        "focei",
        foceiControl(
          print = 0,
          calcTables = FALSE,
          maxOuterIterations = 0,
          covMethod = covMethod,
          fast = fast,
          rxControl = rxode2::rxControl(covsInterpolation = interp)
        )
      )))
    }
    for (.interp in c("linear", "locf", "nocb")) {
      for (.fast in c(TRUE, FALSE)) {
        .an <- .fit("analytic", .interp, .fast)
        expect_match(.an$covMethod, "analytic")
        expect_equal(sqrt(diag(.an$cov)), sqrt(diag(.fit("r", .interp, .fast)$cov)), tolerance = 1e-3)
        # and after the fit
        .set <- .fit("", .interp, .fast)
        suppressMessages(setCov(.set, "analytic"))
        expect_equal(diag(.set$cov), diag(.an$cov)[rownames(.set$cov)], tolerance = 1e-6)
      }
    }
  })

  test_that(".foceiAnalyticSolveArgs() passes the fit's settings, under the augmented solve's own", {
    .rx <- rxode2::rxControl(
      method = "lsoda",
      maxsteps = 1234L,
      addlKeepsCov = TRUE,
      covsInterpolation = "linear",
      atol = 1e-3
    )
    .args <- .foceiAnalyticSolveArgs(list(rxControl = .rx, cores = 1L), 1e-10, list(method = "dop853"))
    for (.n in c("maxsteps", "addlKeepsCov", "covsInterpolation", "naInterpolation", "ssAtol", "safeZero")) {
      expect_identical(.args[[.n]], .rx[[.n]])
    }
    expect_identical(.args$method, "dop853")
    expect_identical(.args$atol, 1e-10)
    expect_identical(.args$cores, 1L)
    expect_false(anyDuplicated(names(.args)) > 0L)
    # an integrator, rows or a simulation of the fit's own are not the augmented solve's
    .rx <- rxode2::rxControl(method = "indLin", from = 0, to = 24, keep = "WT", atolSens = 1e-3)
    .args <- .foceiAnalyticSolveArgs(list(rxControl = .rx), 1e-10)
    expect_length(intersect(names(.args), unlist(.foceiAnalyticSolveOwn)), 0L)
    expect_true(all(unlist(.foceiAnalyticSolveOwn) %in% names(.rx)))
    # the fit expands the steady-state tolerances to its inner model's states
    .rx <- rxode2::rxControlUpdateSens(rxode2::rxControl(ssAtol = 1e-8, ssAtolSens = 1e-6), 2L, 4L)
    expect_identical(.foceiAnalyticSolveArgs(list(rxControl = .rx), 1e-10)$ssAtol, 1e-8)
  })

  # the fit of a model with a fix()ed parameter has no control on its model
  test_that("setCov() reads the settings of a fit whose model no longer carries them", {
    .mod <- suppressMessages(rxode2::ini(rxode2::rxode2(.caAddProp), prop.sd <- fix(0.1)))
    .fit <- function(...) {
      suppressWarnings(suppressMessages(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0, calcTables = FALSE, ...)
      )))
    }
    .in <- .fit(covMethod = "analytic", addProp = "combined1")
    expect_match(.in$covMethod, "analytic")
    .after <- .fit(covMethod = "", addProp = "combined1")
    suppressMessages(setCov(.after, "analytic"))
    expect_equal(sqrt(diag(.after$cov)), sqrt(diag(.in$cov))[rownames(.after$cov)], tolerance = 1e-5)
    .cond <- .fit(covMethod = "", fast = TRUE, detHessian = "conditional")
    expect_error(suppressMessages(setCov(.cond, "analytic")), "detHessian='conditional'", fixed = TRUE)
  })
})
