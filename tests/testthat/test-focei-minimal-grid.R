# The fast FOCEI/FOCE gradient integrates only the second-order sensitivity rows it reads
# (eta x direction): the augmented model is smaller and its shared columns are unchanged.
nmTest({
  .mgModel <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wtcl <- 0.5
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  # modeled dose parameters with an eta: bioavailability + lag on the depot
  .mgDosed <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- 0.5
      tlag <- -1
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.f ~ 0.1
      eta.lag ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
      alag(depot) <- exp(tlag + eta.lag)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  # a modeled infusion duration with an eta (the data give rate = -2)
  .mgDur <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tdur <- 0.7
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.dur ~ 0.1
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(center) <- -cl / v * center
      dur(center) <- exp(tdur + eta.dur)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .mgBuild <- function(.m, minimal, sym = TRUE) {
    .ui <- suppressWarnings(nlmixr2(.m))
    suppressMessages(suppressWarnings(
      .foceiAnalyticAugModelDirs(.ui, .foceiOuterDirs(.ui)$dirs, minimal = minimal, sym = sym)
    ))
  }
  .mgCols <- function(.am, .ev = rxode2::et(amt = 320, cmt = "depot")) {
    .p <- rxode2::rxModelVars(.am$augMod)$params
    .v <- setNames(rep(0.3, length(.p)), .p)
    .v[grepl("^THETA_", .p)] <- 0.4
    .v[.p == "WT"] <- 70
    .ev <- .ev |> rxode2::et(c(0.5, 1, 2, 4, 8, 12))
    as.data.frame(rxode2::rxSolve(.am$augMod, .v, .ev, atol = 1e-12, rtol = 1e-12, returnType = "data.frame"))
  }
  # the minimal and full grids give the same shared columns
  .mgSame <- function(.m, .ev) {
    # against the full ordered grid: a dosed model's symmetric full grid can be as small as the minimal one
    .full <- .mgBuild(.m, FALSE, sym = FALSE)
    .min <- .mgBuild(.m, TRUE)
    expect_lt(length(rxode2::rxState(.min$augMod)), length(rxode2::rxState(.full$augMod)))
    .a <- .mgCols(.full, .ev)
    .b <- .mgCols(.min, .ev)
    .sh <- intersect(grep("^rx_(f|rvar)[12]_", names(.b), value = TRUE), names(.a))
    expect_gt(length(.sh), 0L)
    for (.c in .sh) {
      expect_equal(.b[[.c]], .a[[.c]], tolerance = 1e-7, label = .c)
    }
  }

  test_that("minimal second-order layout integrates fewer states and keeps the shared columns", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    .full <- .mgBuild(.mgModel, FALSE)
    .min <- .mgBuild(.mgModel, TRUE)
    .n <- length(rxode2::rxState(.full$augMod))
    .nm <- length(rxode2::rxState(.min$augMod))
    # 2 base states, d model directions of which e = 2 are etas
    .d <- length(.foceiOuterDirs(nlmixr2(.mgModel))$dirs)
    expect_equal(.n, 2L * (1L + .d + .d * (.d + 1L) / 2L)) # each unordered pair once
    expect_equal(.nm, 2L * (1L + .d + 3L + (.d - 2L) * 2L))
    .a <- .mgCols(.full)
    .b <- .mgCols(.min)
    .sh <- intersect(grep("^rx_(f|rvar)[12]_", names(.b), value = TRUE), names(.a))
    expect_gt(length(.sh), 0L)
    for (.c in .sh) {
      expect_equal(.b[[.c]], .a[[.c]], tolerance = 1e-7, label = .c)
    }
    # the theta-theta pair columns are no longer built
    expect_true(any(!(names(.a) %in% names(.b))))
  })

  test_that("a model with modeled f() and alag() with etas uses the minimal grid", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    skip_if_not(.foceiSymDoseOk(), "rxode2 without symmetric dose sensitivities")
    .mgSame(.mgDosed, rxode2::et(amt = 320, cmt = "depot"))
  })

  test_that("a model with a modeled dur() with an eta uses the minimal grid", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    skip_if_not(.foceiSymDoseOk(), "rxode2 without symmetric dose sensitivities")
    .mgSame(.mgDur, rxode2::et(amt = 320, rate = -2, cmt = "center"))
  })

  test_that("a dosed model keeps the full grid when rxode2 refuses the layout", {
    skip_if_not_installed("symengine")
    testthat::local_mocked_bindings(.foceiSymGuardOk = function(model) FALSE)
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    withr::defer(rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache))
    expect_equal(
      length(rxode2::rxState(.mgBuild(.mgDosed, TRUE)$augMod)),
      length(rxode2::rxState(.mgBuild(.mgDosed, FALSE)$augMod))
    )
  })

  test_that("a dosed model keeps the full grid with an rxode2 that lacks the layout table", {
    skip_if_not_installed("symengine")
    testthat::local_mocked_bindings(.foceiSymDoseOk = function() FALSE)
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    withr::defer(rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache))
    expect_equal(
      length(rxode2::rxState(.mgBuild(.mgDur, TRUE)$augMod)),
      length(rxode2::rxState(.mgBuild(.mgDur, FALSE)$augMod))
    )
  })

  # the non-conditional AGQ kernel (foceiGradSubjectAgqFR_) reads the same eta x direction rows
  .mgOuter <- function(.m, nAGQ, outerOpt = "lbfgsb3c", outerTrustHessian = "auto") {
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.m))
    # unpruned, like .mgBuild(): the state counts compare grids, not pruning
    .ctl <- agqControl(
      fast = TRUE,
      nAGQ = nAGQ,
      outerOpt = outerOpt,
      outerTrustHessian = outerTrustHessian,
      dropZeroSens = FALSE
    )
    assign("control", .ctl, envir = .ui)
    suppressMessages(suppressWarnings(rxUiGet.foceiOuter(list(.ui))))
  }

  test_that("AGQ (nAGQ > 1) uses the same minimal second-order grid as nAGQ = 1", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    skip_on_cran()
    .a3 <- .mgOuter(.mgModel, 3L)
    expect_false(is.null(.a3))
    .n <- length(rxode2::rxState(.a3$augMod))
    expect_equal(.n, length(rxode2::rxState(.mgOuter(.mgModel, 1L)$augMod)))
    expect_lt(.n, length(rxode2::rxState(.mgBuild(.mgModel, FALSE)$augMod)))
  })

  test_that("AGQ with the analytic outer Hessian (outerOpt = \"trust\") keeps the full second-order grid", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    skip_on_cran()
    expect_gt(
      length(rxode2::rxState(.mgOuter(.mgModel, 3L, "trust", "analytic")$augMod)),
      length(rxode2::rxState(.mgOuter(.mgModel, 3L)$augMod))
    )
  })

  test_that("AGQ with a modeled dose parameter uses the minimal second-order grid", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    skip_if_not(.foceiSymDoseOk(), "rxode2 without symmetric dose sensitivities")
    skip_on_cran()
    expect_equal(
      length(rxode2::rxState(.mgOuter(.mgDosed, 3L)$augMod)),
      length(rxode2::rxState(.mgBuild(.mgDosed, TRUE)$augMod))
    )
  })

  test_that("a model with an mtime() jump gives the same gradient columns on the minimal grid", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    # nlmixr2est#1802: the symmetric layout is wrong for an mtime() in the covariance; the eta x direction
    # rows of the minimal grid are not (checked on this model against the full grid)
    .mgMtime <- function() {
      ini({
        tmt <- 0.5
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
        mtime(t1) <- exp(tmt + eta.ka)
        cle <- cl
        if (t >= t1) cle <- 2 * cl
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cle / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # the gradient reads only the minimal grid's columns: they must equal the full grid's
    .a <- .mgCols(.mgBuild(.mgMtime, FALSE))
    .b <- .mgCols(.mgBuild(.mgMtime, TRUE))
    .sh <- intersect(grep("^rx_(f|rvar)[12]_", names(.b), value = TRUE), names(.a))
    expect_gt(length(.sh), 0L)
    for (.c in .sh) {
      expect_equal(.b[[.c]], .a[[.c]], tolerance = 1e-7, label = .c)
    }
  })

  test_that("the analytic outer Hessian keeps the full grid, gradient-only optimizers the minimal one", {
    skip_if_not_installed("symengine")
    skip_if_no_sens_subset()
    .n <- function(.ctl) {
      .ui <- nlmixr2(.mgModel)
      .ui <- rxode2::rxUiDecompress(.ui)
      assign("control", .ctl, envir = .ui)
      length(rxode2::rxState(suppressMessages(suppressWarnings(rxUiGet.foceiOuter(list(.ui))))$augMod))
    }
    .full <- length(rxode2::rxState(.mgBuild(.mgModel, FALSE)$augMod))
    .min <- length(rxode2::rxState(.mgBuild(.mgModel, TRUE)$augMod))
    expect_equal(
      .n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "trust", outerTrustHessian = "analytic")),
      .full
    )
    # trust's "auto" curvature is the BFGS update: no theta-theta rows; the hybrid reseeds from them
    expect_equal(.n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "trust")), .min)
    expect_equal(
      .n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "trust", outerTrustHessian = "hybrid")),
      .full
    )
    expect_equal(
      .n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "nlminb", outerTrustHessian = "analytic")),
      .full
    )
    # nlminb's "auto" curvature is its BFGS approximation, "fd" differences the gradient
    expect_equal(.n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "nlminb")), .min)
    expect_equal(
      .n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "trust", outerTrustHessian = "fd")),
      .min
    )
    # a custom optimizer is handed control$hessian whatever outerTrustHessian says
    .custom <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      list(x = par, convergence = 0L, message = "custom")
    }
    expect_equal(
      .n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = .custom, outerTrustHessian = "bfgs")),
      .full
    )
    expect_equal(
      .n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "trust", outerTrustHessian = "bfgs")),
      .min
    )
    expect_equal(.n(foceiControl(fast = TRUE, dropZeroSens = FALSE, outerOpt = "lbfgsb3c")), .min)
  })

  test_that("only the optimizers that read the analytic outer Hessian ask for it", {
    .w <- function(.ctl) {
      .ui <- rxode2::rxUiDecompress(nlmixr2(.mgModel))
      assign("control", .ctl, envir = .ui)
      .foceiOuterWantsHessian(.ui)
    }
    .custom <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      list(x = par, convergence = 0L, message = "custom")
    }
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "trust")))
    expect_true(.w(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "hybrid")))
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "nlminb", outerTrustHessian = "hybrid")))
    withr::with_options(
      list(nlmixr2est.outerHessianSweep = TRUE),
      expect_true(.w(foceiControl(fast = TRUE, outerOpt = "trust")))
    )
    expect_true(.w(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "analytic")))
    expect_true(.w(foceiControl(fast = TRUE, outerOpt = "nlminb", outerTrustHessian = "analytic")))
    expect_true(.w(foceiControl(fast = TRUE, outerOpt = .custom, outerTrustHessian = "bfgs")))
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "nlminb")))
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "nlminb", outerTrustHessian = "fd")))
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "fd")))
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "bfgs")))
    expect_false(.w(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c")))
    expect_false(.w(foceiControl(fast = FALSE, outerOpt = "trust")))
  })

  test_that("a Hessian fit and a gradient-only fit do not share a cached model", {
    skip_if_not_installed("symengine")
    .dg <- function(.ctl) {
      .ui <- nlmixr2(.mgModel)
      .ui <- rxode2::rxUiDecompress(.ui)
      assign("control", .ctl, envir = .ui)
      rxUiGet.foceiModelDigest(list(.ui))
    }
    .trust <- .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "analytic"))
    expect_false(identical(.trust, .dg(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c"))))
    expect_false(identical(.trust, .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "bfgs"))))
    expect_identical(.trust, .dg(foceiControl(fast = TRUE, outerOpt = "nlminb", outerTrustHessian = "analytic")))
    expect_identical(
      .dg(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c")),
      .dg(foceiControl(fast = TRUE, outerOpt = "nlminb"))
    )
    expect_identical(
      .dg(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c")),
      .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "bfgs"))
    )
    expect_identical(.trust, .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "hybrid")))
    expect_identical(
      .dg(foceiControl(fast = TRUE, outerOpt = "trust")),
      .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "bfgs"))
    )
  })

  test_that("the analytic outer Hessian agrees with finite differences of the analytic gradient, also after a gradient-only fit of the model", {
    skip_if_not_installed("symengine")
    skip_if_not_installed("nlmixr2data")
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.3
        tcl <- 1.1
        tv <- 3.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(fast = TRUE, print = 0L, calcTables = FALSE, covMethod = "", ...)
      )))
    }
    .err <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .h <- control$hessian(par)
      .n <- length(par)
      .f <- matrix(0, .n, .n)
      for (.i in seq_len(.n)) {
        .s <- 1e-4 * max(abs(par[.i]), 1)
        .p1 <- .p2 <- par
        .p1[.i] <- .p1[.i] + .s
        .p2[.i] <- .p2[.i] - .s
        .f[, .i] <- (gr(.p1) - gr(.p2)) / (2 * .s)
      }
      .err$rel <- max(abs(.h - (.f + t(.f)) / 2)) / max(abs(.h))
      list(x = par, convergence = 0L, message = "probe")
    }
    # the gradient-only fit builds (and may cache) the minimal-grid model first
    .fit(outerOpt = "lbfgsb3c")
    .fit(outerOpt = .hook)
    # the minimal grid left the theta-theta rows unintegrated and this at 7.5 %
    expect_lt(.err$rel, 2e-3)
  })

  test_that("a Hessian fit and a gradient-only fit do not share a cached model", {
    skip_if_not_installed("symengine")
    .dg <- function(.ctl) {
      .ui <- nlmixr2(.mgModel)
      .ui <- rxode2::rxUiDecompress(.ui)
      assign("control", .ctl, envir = .ui)
      rxUiGet.foceiModelDigest(list(.ui))
    }
    # "auto" is BFGS unless nlmixr2est.outerHessianSweep is on, so the analytic Hessian is named here
    .trust <- .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "analytic"))
    .bfgs <- .dg(foceiControl(fast = TRUE, outerOpt = "trust", outerTrustHessian = "bfgs"))
    expect_false(identical(.trust, .dg(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c"))))
    expect_false(identical(.trust, .bfgs))
    expect_identical(.trust, .dg(foceiControl(fast = TRUE, outerOpt = "nlminb", outerTrustHessian = "analytic")))
    expect_identical(.dg(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c")), .bfgs)
  })

  test_that("the analytic outer Hessian agrees with finite differences of the analytic gradient, also after a gradient-only fit of the model", {
    skip_if_not_installed("symengine")
    skip_if_not_installed("nlmixr2data")
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.3
        tcl <- 1.1
        tv <- 3.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      .ctl <- foceiControl(fast = TRUE, print = 0L, calcTables = FALSE, covMethod = "", ...)
      suppressMessages(suppressWarnings(nlmixr2(.mod, nlmixr2data::theo_sd, "focei", .ctl)))
    }
    .err <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .h <- control$hessian(par)
      .n <- length(par)
      .f <- matrix(0, .n, .n)
      for (.i in seq_len(.n)) {
        .s <- 1e-4 * max(abs(par[.i]), 1)
        .p1 <- .p2 <- par
        .p1[.i] <- .p1[.i] + .s
        .p2[.i] <- .p2[.i] - .s
        .f[, .i] <- (gr(.p1) - gr(.p2)) / (2 * .s)
      }
      .err$rel <- max(abs(.h - (.f + t(.f)) / 2)) / max(abs(.h))
      list(x = par, convergence = 0L, message = "probe")
    }
    # the gradient-only fit builds (and may cache) the minimal-grid model first
    .fit(outerOpt = "lbfgsb3c")
    .fit(outerOpt = .hook)
    # the minimal grid left the theta-theta rows unintegrated and this at 7.5 %
    expect_lt(.err$rel, 2e-3)
  })
})
