nmTest({
  test_that("a Laplace fit solves no eta = 0 model and seeds the inner optimizer once per subject", {
    skip_on_cran()
    set.seed(7)
    .n <- 20L
    .d <- do.call(
      rbind,
      lapply(seq_len(.n), function(i) {
        data.frame(ID = i, TIME = 1:6, DV = rpois(6, exp(0.5 + 0.1 * (1:6) + rnorm(1, 0, 0.5))))
      })
    )
    .mod <- function() {
      ini({
        t1 <- 0.3
        t2 <- 0.05
        eta1 ~ 0.3
      })
      model({
        lam <- exp(t1 + t2 * TIME + eta1)
        y ~ dpois(lam)
      })
    }
    .fit <- .nlmixr(
      .mod,
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 5L)
    )
    .s <- .fit$env$nInnerSolves
    expect_true(!is.null(.s))
    # a fit takes dozens of evaluations: before, each cost one eta = 0 solve and one seed solve per subject
    expect_lte(.s[["eta0"]], .n)
    expect_lte(.s[["seed"]], 3L * .n)
    expect_gt(.s[["inner"]], .n)
  })

  test_that("the covariance step seeds its legs from the base Hessian: no fresh seed Hessian, one Hessian per evaluation", {
    skip_on_cran()
    set.seed(7)
    .n <- 20L
    .d <- do.call(
      rbind,
      lapply(seq_len(.n), function(i) {
        data.frame(ID = i, TIME = 1:6, DV = rpois(6, exp(0.5 + 0.1 * (1:6) + rnorm(1, 0, 0.5))))
      })
    )
    .mod <- function() {
      ini({
        t1 <- 0.3
        t2 <- 0.05
        eta1 ~ 0.3
      })
      model({
        lam <- exp(t1 + t2 * TIME + eta1)
        y ~ dpois(lam)
      })
    }
    .fit <- .nlmixr(
      .mod,
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "r", calcTables = FALSE, maxOuterIterations = 0L)
    )
    .s <- .fit$env$nInnerSolves
    # before: every leg of the covariance step computed its own seed Hessian (a start solve and a
    # finite-difference Hessian, 2 solves per eta), about 1000 start solves for these 20 subjects
    expect_lte(.s[["seed"]], 3L * .n)
    # a central difference of the eta gradient costs 2 solves per eta (here 1 eta): the number of Hessians
    # is the evaluations of the covariance step (about 42 per subject), not twice that (about 76 before)
    .nHess <- .s[["hessFd"]] / 2
    expect_lte(.nHess, 50L * .n)
  })

  test_that("the covariance step's R keeps a non-identifiable direction singular at the default tolerance", {
    skip_on_cran()
    set.seed(7)
    .n <- 20L
    .d <- do.call(
      rbind,
      lapply(seq_len(.n), function(i) {
        data.frame(ID = i, TIME = 1:6, DV = rpois(6, exp(0.5 + 0.1 * (1:6) + rnorm(1, 0, 0.5))))
      })
    )
    # t2 and t3 only enter as their product: the full R (thetas, then the eta variance) is singular along (0, t2, -t3, 0) at the optimum
    .mod <- function() {
      ini({
        t1 <- 0.5
        t2 <- 0.1
        t3 <- 1
        eta1 ~ 0.25
      })
      model({
        lam <- exp(t1 + t2 * t3 * TIME + eta1)
        y ~ dpois(lam)
      })
    }
    .opt <- .nlmixr(.mod, .d, "laplace", laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, sigdig = 7))
    .th <- .opt$theta
    .base <- rxode2::ini(.mod, t1 = .th[["t1"]], t2 = .th[["t2"]], t3 = .th[["t3"]], eta1 ~ .opt$omega[1, 1])
    .fit <- .nlmixr(
      .base,
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "r", calcTables = FALSE, maxOuterIterations = 0L, sigdig = 3)
    )
    .R <- .fit$env$.fdFullR
    .v <- c(0, .th[["t2"]], -.th[["t3"]], 0)
    .v <- .v / sqrt(sum(.v^2))
    # a derivative leg whose inner mode keeps an error of its own leaves a noise of about 4e-3 here
    # (an eigenvalue of R of about 2000 at the other end); the polished legs leave about 2e-5
    expect_lt(abs(drop(crossprod(.v, .R %*% .v))), 1e-4)
  })
})
