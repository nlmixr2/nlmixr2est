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
  test_that("cholSEderiv_ is the derivative of the diagonal cholSE0 adds", {
    .chk <- function(a, tol) {
      .r <- cholSEderiv_(a, tol)
      expect_true(.r$ok)
      expect_true(any(.r$E > 0))
      .n <- nrow(a)
      .b <- outer(seq_len(.n), seq_len(.n), function(i, j) cos(i + j))
      .h <- 1e-6
      .fd <- (cholSEpd_(a + .h * .b, tol)$E - cholSEpd_(a - .h * .b, tol)$E) / (2 * .h)
      expect_equal(apply(.r$dE, 3, function(w) sum(w * .b)), as.vector(.fd), tolerance = 1e-6)
    }
    # one matrix per rule: the last block's eigenvalue spread, the largest diagonal in that block, the column
    # norm, the largest diagonal in an earlier step, and the previous step's value carried over
    .chk(matrix(c(4, 1, 1, 0.5), 2), 0.5)
    .chk(diag(c(20, 5, 5.5)) + 0.05, 0.5)
    .chk(matrix(c(1, 0.9, -0.8, 0.9, 2, 0.1, -0.8, 0.1, 3), 3), 0.5)
    .chk(diag(c(0.1, 5, 6, 20)) + 0.05, 0.5)
    .chk(diag(c(0.1, 20, 8, 14)) + 0.05, 0.5)
    .chk(matrix(2, 1, 1), 1.5)
    # ties (etas without data): equal largest diagonals, equal eigenvalues in the last block
    .chk(diag(c(5, 0.4, 1, 5)), 0.1)
    .chk(diag(c(20, 5, 5)), 0.5)
    .chk(diag(2), 1.5)
    # an off-diagonal at zero in the column norm
    .chk(matrix(c(1, 3, 0, 3, 10, 0, 0, 0, 20), 3), 0.1)
    # nothing added: no derivative to carry
    .r <- cholSEderiv_(diag(3), 1e-5)
    expect_true(.r$ok)
    expect_null(.r$dE)
    expect_false(cholSEderiv_(matrix(NA_real_, 2, 2), 0.5)$ok)
  })

  # the analytic gradient of a fit whose eta Hessians were corrected, against central differences
  .cholSEGrad <- function(est, ctl, ...) {
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .cholSEMod,
      nlmixr2data::theo_sd,
      est,
      ctl(
        fast = TRUE,
        maxOuterIterations = 0L,
        maxInnerIterations = 500L,
        covMethod = "",
        calcTables = FALSE,
        print = 0L,
        sigdig = 7,
        cholSEOpt = TRUE,
        cholSEtol = 0.9,
        ...
      )
    )))
    .g <- nlmixr2ObjGrad(.f)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0)
    expect_equal(.g$objective, .f$objf, tolerance = 1e-5)
    .h <- 2e-3
    .fd <- vapply(
      names(.g$gradient),
      function(nm) {
        .at <- function(d) {
          .th <- .f$theta
          .om <- .f$omega
          if (nm %in% names(.th)) {
            .th[[nm]] <- .th[[nm]] + d
          } else {
            .om[nm, nm] <- .om[nm, nm] + d
          }
          nlmixr2ObjGrad(.f, theta = .th, omega = .om)$objective
        }
        (.at(.h) - .at(-.h)) / (2 * .h)
      },
      numeric(1)
    )
    expect_equal(.g$gradient, .fd, tolerance = 0.01)
    .f
  }

  test_that("a corrected Hessian keeps the analytic gradient", {
    skip_on_cran()
    .cholSEGrad("focei", foceiControl)
    .cholSEGrad("foce", foceControl)
    .cholSEGrad("laplace", laplaceControl)
    .cholSEGrad("focei", foceiControl, detHessian = "conditional")
  })

  test_that("a corrected Hessian keeps the adjoint gradient", {
    skip_on_cran()
    .f <- .cholSEGrad("focei", foceiControl, adjointGrad = TRUE)
    expect_gt(.f$env$nAdjSeeded, 0)
  })
})
