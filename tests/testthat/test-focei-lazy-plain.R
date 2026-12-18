# A fit of a dnorm / t / cauchy endpoint solves the closed-form set: the plain models are built on request.
nmTest({
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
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
  # an additive Gaussian Laplace fit with fast = FALSE takes the second-order route (.laplaceGaussInScope()), which solves
  # the plain models; a proportional error leaves that scope, so it solves the closed-form log-density set
  .modProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }
  .nDll <- function(.l) {
    length(unique(unlist(lapply(.l, function(.m) if (inherits(.m, "rxode2")) rxode2::rxDll(.m)))))
  }
  .lapFit <- function(fast) {
    suppressMessages(nlmixr2(
      if (fast) .mod else .modProp,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(fast = fast, maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE)
    ))
  }
  for (.fast in c(TRUE, FALSE)) {
    test_that(paste0("the plain inner models of a Laplace fit are built on request (fast = ", .fast, ")"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .fit <- .lapFit(.fast)
      .m <- .fit$foceiModel
      .raw <- unclass(.m)
      # built with the bundle: the closed-form set the fit solves
      expect_s3_class(.raw$innerLlik, "rxode2")
      expect_s3_class(.raw$predNoLhsLlik, "rxode2")
      expect_s3_class(.raw$predNoLhs, "rxode2")
      if (.fast) {
        expect_s3_class(.raw$innerHess2, "rxode2")
        expect_s3_class(.raw$outer, "rxode2")
      }
      # not built: the plain set the tables read
      for (.n in c("inner", "predOnly", "innerOeta")) {
        expect_null(.raw[[.n]])
      }
      .n0 <- .nDll(.raw)
      # a table or a fallback builds what it needs, once
      .i <- .m$inner
      expect_s3_class(.i, "rxode2")
      expect_identical(rxode2::rxState(.i), rxode2::rxState(.raw$innerLlik))
      expect_identical(rxode2::rxDll(.m$inner), rxode2::rxDll(.i))
      expect_s3_class(.m$predOnly, "rxode2")
      expect_gt(.nDll(c(.raw, list(.i, .m$predOnly))), .n0)
    })
  }
  test_that("a FOCEI fit keeps its plain inner model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE)
    ))
    .raw <- unclass(.fit$foceiModel)
    expect_s3_class(.raw$inner, "rxode2")
    expect_s3_class(.raw$predOnly, "rxode2")
  })
  test_that("the tables of a Laplace fit are the same with the plain models built on request", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(maxOuterIterations = 0L, print = 0L, covMethod = "")
    ))
    expect_true(all(c("IPRED", "PRED") %in% names(.fit)))
    expect_true(all(is.finite(.fit$IPRED)))
  })
  test_that("the plain inner models of an adjoint Laplace fit are built on request, with the second-order ones", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(adjointGrad = TRUE, maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE)
    ))
    .m <- .fit$foceiModel
    .raw <- unclass(.m)
    # built with the bundle: the closed-form set the fit solves
    expect_s3_class(.raw$innerLlik, "rxode2")
    expect_s3_class(.raw$predNoLhsLlik, "rxode2")
    expect_s3_class(.raw$innerHess2Llik, "rxode2")
    expect_s3_class(.raw$outer, "rxode2")
    # the fit solves the closed-form second-order model in the plain slot
    expect_identical(rxode2::rxDll(.raw$innerHess2), rxode2::rxDll(.raw$innerHess2Llik))
    # not built: the plain set
    for (.n in c("inner", "predOnly", "innerOeta")) {
      expect_null(.raw[[.n]])
    }
    .n0 <- .nDll(.raw)
    expect_lte(.n0, 5L)
    # a table or a fallback builds what it needs, once
    .i <- .m$inner
    expect_s3_class(.i, "rxode2")
    expect_identical(rxode2::rxState(.i), rxode2::rxState(.raw$innerLlik))
    expect_identical(rxode2::rxDll(.m$inner), rxode2::rxDll(.i))
    expect_s3_class(.m$predOnly, "rxode2")
    expect_gt(.nDll(c(.raw, list(.i, .m$predOnly))), .n0)
  })
})
