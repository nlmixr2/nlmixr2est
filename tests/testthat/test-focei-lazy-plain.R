# An adjointGrad fit of a dnorm endpoint solves the closed-form set alone: the plain models are built on request.
nmTest({
  test_that("the plain inner models of an adjoint Laplace fit are built on request", {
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
    .nDll <- function(.l) {
      length(unique(unlist(lapply(.l, function(.m) if (inherits(.m, "rxode2")) rxode2::rxDll(.m)))))
    }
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
