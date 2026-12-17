# The closed-form log-density (Llik) models that no fit solves are built on first request, not with the bundle.
nmTest({
  test_that("predOnlyLlik / innerHess2Llik / outerLlik are built on request, the others with the bundle", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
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
    .fit <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(fast = TRUE, maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE)
    ))
    .m <- .fit$foceiModel
    .raw <- unclass(.m)
    # built with the bundle
    expect_s3_class(.raw$innerLlik, "rxode2")
    expect_s3_class(.raw$predNoLhsLlik, "rxode2")
    expect_s3_class(.raw$innerHess2, "rxode2")
    # the plain predNoLhs slot holds the Llik compile (same states, one build)
    expect_identical(rxode2::rxDll(.raw$predNoLhs), rxode2::rxDll(.raw$predNoLhsLlik))
    # built on request
    expect_null(.raw$predOnlyLlik)
    expect_null(.raw$innerHess2Llik)
    expect_null(.raw$outerLlik)
    .h <- .m$innerHess2Llik
    expect_s3_class(.h, "rxode2")
    expect_identical(rxode2::rxState(.h), rxode2::rxState(.raw$innerHess2))
    # asking again returns the same model
    expect_identical(rxode2::rxDll(.m$innerHess2Llik), rxode2::rxDll(.h))
    .p <- .m[["predOnlyLlik"]]
    expect_s3_class(.p, "rxode2")
    expect_true("rx_pred_" %in% rxode2::rxLhs(.p))
    # the lazy build keeps only the lazy models, so no second copy of innerLlik / predNoLhsLlik
    .spec <- attr(.m, "nlmixr2estLazy", exact = TRUE)
    .held <- ls(.spec$env, all.names = TRUE)
    expect_true(all(.foceiLazyLlikNames %in% .held))
    expect_length(setdiff(.held, c(.foceiLazyLlikNames, .foceiLazyPlainNames)), 0L)
    # a cache hit re-attaches the recipe for the same builder
    .hit <- rxUiGet.foceiModel(.spec$x)
    expect_identical(attr(.hit, "nlmixr2estLazy", exact = TRUE)$kind, .spec$kind)
    expect_null(unclass(.hit)$innerHess2Llik)
    expect_s3_class(.hit$innerHess2Llik, "rxode2")
  })
})
