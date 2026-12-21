# cholSEOpt selects the generalized Cholesky of the inner Hessian; cholSEtol = 0.9
# makes it correct the Hessian, so the objective shows which factor was used (#1842)

nmTest({
  .cholSEMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.ka ~ 0.6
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

  test_that("cholSEOpt applies to its own fit only", {
    .objf <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .cholSEMod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(maxOuterIterations = 0L, covMethod = "", calcTables = FALSE, print = 0L, ...)
      )))$objf
    }
    .o0 <- .objf()
    .oSE <- .objf(cholSEOpt = TRUE, cholSEtol = 0.9)
    expect_gt(abs(.oSE - .o0), 1)
    # an evaluation without inner iterations uses the same factor
    expect_gt(
      abs(.objf(cholSEOpt = TRUE, cholSEtol = 0.9, maxInnerIterations = 0L) - .objf(maxInnerIterations = 0L)),
      1
    )
    expect_equal(.objf(), .o0)
    # a positive definite Hessian needs no correction at the default tolerance
    expect_equal(.objf(cholSEOpt = TRUE), .o0, tolerance = 1e-8)
  })
  test_that("a corrected Hessian declines the analytic gradient", {
    .refit <- function(est, ctl, ...) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .cholSEMod,
        nlmixr2data::theo_sd,
        est,
        ctl(fast = TRUE, maxOuterIterations = 0L, covMethod = "", calcTables = FALSE, print = 0L, ...)
      )))
      .r <- .foceiObjGradRefit(.f, .f$ui, forceFast = TRUE)
      expect_equal(.r$objective, .f$objf, tolerance = 1e-5)
      .r$nAnalyticGradDirect
    }
    for (.m in list(list("focei", foceiControl), list("foce", foceControl), list("laplace", laplaceControl))) {
      expect_gt(.refit(.m[[1]], .m[[2]], cholSEOpt = TRUE), 0)
      expect_equal(.refit(.m[[1]], .m[[2]], cholSEOpt = TRUE, cholSEtol = 0.9), 0L)
    }
  })
})
