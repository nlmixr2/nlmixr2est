nmTest({
  # RcppTrust::trust() catches an error raised inside its objective and returns as if its iterations had run out, so a
  # gradient that stopped (an adjoint gradient refused for every subject, say) ended the fit after one evaluation with
  # nothing said.  The error is now kept: an adjoint refusal is raised again (the fit then starts again on the forward
  # gradient, loudly), any other error is a warning that names it.
  .fn <- function(x) sum((x - c(1, -2))^2)
  .gr <- function(x) 2 * (x - c(1, -2))
  .run <- function(gr) {
    nlmixr2est:::.trustOuter(c(0, 0), .fn, gr, control = list(outerTrustHessian = "bfgs", maxOuterIterations = 100L))
  }

  test_that("the outer trust run reaches the optimum with a working gradient and says nothing", {
    skip_if_not_installed("RcppTrust")
    expect_silent(.r <- .run(.gr))
    expect_equal(as.numeric(.r$par), c(1, -2), tolerance = 1e-5)
  })

  test_that("an adjoint refusal in the gradient is raised again, not swallowed", {
    skip_if_not_installed("RcppTrust")
    .bad <- function(x) stop("adjointGrad: the adjoint gradient was refused for subject(s) no. 1, 2", call. = FALSE)
    expect_error(.run(.bad), "the adjoint gradient was refused")
    expect_true(nlmixr2est:::.foceiAdjointRefusedMsg("adjointGrad: the adjoint gradient was refused"))
    expect_false(nlmixr2est:::.foceiAdjointRefusedMsg("something else"))
  })

  test_that("any other error of the gradient is a warning that names it", {
    skip_if_not_installed("RcppTrust")
    .bad <- function(x) stop("the gradient broke", call. = FALSE)
    expect_warning(.r <- .run(.bad), "the gradient broke")
    expect_false(isTRUE(.r$converged))
    expect_identical(.r$convergence, 1L)
  })
})
