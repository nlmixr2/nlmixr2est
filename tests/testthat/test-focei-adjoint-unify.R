nmTest({
  # An adjointGrad FOCE/FOCEi fit compiles ONE model for the inner solves and the gradient's recorded solve: the
  # adjoint model carries the inner model's outputs as aliases.  The fit equals the fit with two models.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .mod <- function() {
    function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
  }
  .dll <- function(m) as.character(rxode2::rxModelVars(m)$trans[["lib.name"]])
  .fit <- function(unify, interaction = TRUE, ...) {
    withr::local_options(list(nlmixr2est.adjointUnifyInner = unify))
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    suppressMessages(suppressWarnings(nlmixr2(
      .mod(),
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        adjointGrad = TRUE,
        interaction = interaction,
        maxOuterIterations = 12L,
        sigdig = 6,
        ...
      )
    )))
  }
  for (.int in c(TRUE, FALSE)) {
    test_that(paste0("one compiled model serves the inner solves and the adjoint gradient (interaction ", .int, ")"), {
      .skipAdj()
      .on <- .fit(TRUE, .int)
      .off <- .fit(FALSE, .int)
      .mOn <- .on$env$foceiModel
      .mOff <- .off$env$foceiModel
      expect_identical(.dll(.mOn$inner), .dll(.mOn$outer))
      expect_false(identical(.dll(.mOff$inner), .dll(.mOff$outer)))
      .nDll <- function(m) {
        length(unique(vapply(Filter(function(x) inherits(x, "rxode2"), m), .dll, "")))
      }
      expect_equal(.nDll(.mOn), .nDll(.mOff) - 1L)
      expect_gt(unlist(.on$env$nAdjSeeded)[1], 0)
      expect_gt(unlist(.off$env$nAdjSeeded)[1], 0)
      # the same objective, iterates and gradients (the two routes solve the same system)
      expect_equal(.on$objf, .off$objf, tolerance = 1e-8)
      .a <- as.matrix(.on$env$parHistData[, vapply(.on$env$parHistData, is.numeric, NA)])
      .b <- as.matrix(.off$env$parHistData[, vapply(.off$env$parHistData, is.numeric, NA)])
      expect_equal(dim(.a), dim(.b))
      expect_equal(unname(.a), unname(.b), tolerance = 1e-6)
    })
  }
  test_that("a conditional inner Hessian reads the second-order model's own layout (objective as with two models)", {
    .skipAdj()
    # (the unified model once gave an objective of 1869 against 52.57: the conditional partials read the wrong columns)
    .on <- .fit(TRUE, TRUE, innerHessian = "conditional")
    .off <- .fit(FALSE, TRUE, innerHessian = "conditional")
    expect_identical(.dll(.on$env$foceiModel$inner), .dll(.on$env$foceiModel$outer))
    expect_equal(.on$objf, .off$objf, tolerance = 1e-10)
    expect_equal(unname(.on$theta), unname(.off$theta), tolerance = 1e-6)
  })
  test_that("an eta in a dosing modifier gives no missing-sensitivity warning with the one model", {
    .skipAdj()
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- -2
        eta.cl ~ 0.3
        eta.lag ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag + eta.lag)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .w <- character(0)
    .f <- withCallingHandlers(
      suppressMessages(nlmixr2(
        .m,
        .d,
        "focei",
        foceiControl(print = 0L, covMethod = "", calcTables = FALSE, adjointGrad = TRUE, maxOuterIterations = 1L)
      )),
      warning = function(w) {
        .w <<- c(.w, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_identical(.dll(.f$env$foceiModel$inner), .dll(.f$env$foceiModel$outer))
    expect_false(any(grepl("event sensitivities not loaded", c(.w, unlist(.f$env$runInfo)))))
  })
  test_that("an interrupted build does not leave its inner model to the next one", {
    .skipAdj()
    .m <- function() {
      ini({
        tkint <- 0.45
        eta.kint ~ 0.2
        add.sd <- 0.7
      })
      model({
        kint <- exp(tkint + eta.kint)
        d/dt(central) <- -kint * central
        cp <- central
        cp ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    testthat::local_mocked_bindings(rxUiGet.foceiOuter = function(x, ...) rlang::interrupt())
    .hit <- tryCatch(
      {
        suppressMessages(suppressWarnings(nlmixr2(.m, .d, "focei", foceiControl(print = 0L, adjointGrad = TRUE))))
        FALSE
      },
      interrupt = function(e) TRUE
    )
    expect_true(.hit)
    expect_null(nlmixr2global$foceiUnifyInner)
  })
  test_that("the unified model serves the inner solves only with the inner outputs in one run, in order", {
    .inner <- rxode2::rxModelVars("param(a);rx_pred_=a;rx_r_=a")
    expect_true(.foceiUnifyLhsOk("param(a);rx_predf_=a;rx_pred_=a;rx_r_=a", .inner))
    expect_false(.foceiUnifyLhsOk("param(a);rx_r_=a;rx_pred_=a", .inner))
    expect_false(.foceiUnifyLhsOk("param(a);rx_pred_=a;rx_predf_=a;rx_r_=a", .inner))
    expect_false(.foceiUnifyLhsOk("param(a);rx_pred_=a", .inner))
  })
  test_that("a model with more outputs than the adjoint model's aliases keeps two models", {
    .skipAdj()
    # (a censored endpoint's inner model has outputs the adjoint model does not carry)
    .inner <- rxode2::rxModelVars("rx_pred_=1;rx_pred_f_=1;rx_r_=1")
    expect_null(.foceiUnifyAliases(.inner, "param(a);rx_predf_=1;rx_rvarf_=1", character(0)))
  })
})
