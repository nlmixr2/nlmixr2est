nmTest({
  # RcppTrust::trust() catches an error raised inside its objective and returns as if its iterations had run out, so a
  # gradient that stopped ended the fit at its current point with nothing said.  The error is now kept and raised again
  # when trust returns, as nlminb, bobyqa and lbfgsb3c do.
  .fn <- function(x) sum((x - c(1, -2))^2)
  .gr <- function(x) 2 * (x - c(1, -2))
  .run <- function(gr, fn = .fn) {
    nlmixr2est:::.trustOuter(c(0, 0), fn, gr, control = list(outerTrustHessian = "bfgs", maxOuterIterations = 100L))
  }

  test_that("the outer trust run reaches the optimum with a working gradient and says nothing", {
    skip_if_not_installed("RcppTrust")
    expect_silent(.r <- .run(.gr))
    expect_equal(as.numeric(.r$par), c(1, -2), tolerance = 1e-5)
  })

  test_that("an error of the gradient at the second call is raised, not swallowed", {
    skip_if_not_installed("RcppTrust")
    .n <- 0L
    .bad <- function(x) {
      .n <<- .n + 1L
      if (.n >= 2L) {
        stop("the gradient broke", call. = FALSE)
      }
      .gr(x)
    }
    expect_error(.run(.bad), "the gradient broke")
  })

  test_that("an error of the objective is raised, not swallowed", {
    skip_if_not_installed("RcppTrust")
    .n <- 0L
    .bad <- function(x) {
      .n <<- .n + 1L
      if (.n >= 3L) {
        stop("the objective broke", call. = FALSE)
      }
      .fn(x)
    }
    expect_error(.run(.gr, .bad), "the objective broke")
  })

  test_that("the other optimisers raise the same error", {
    skip_if_not_installed("RcppTrust")
    .bad <- function(x) stop("the objective broke", call. = FALSE)
    expect_error(nlminb(c(0, 0), .bad), "the objective broke")
  })
})
