# NPDE decorrelation must whiten the simulated covariance (#1592)
nmTest({
  # within-subject correlations of 0.8-0.9
  .sd <- c(1, 1.2, 1.5)
  .S <- diag(.sd) %*% matrix(c(1, 0.85, 0.8, 0.85, 1, 0.9, 0.8, 0.9, 1), 3) %*% diag(.sd)

  .decor <- function(V, eigen = FALSE) {
    .Call(`_nlmixr2est_npdeDecorrelate`, V, eigen)
  }

  test_that("the Cholesky decorrelation matrix whitens V", {
    .r <- .decor(.S)
    expect_equal(.r$warn, 0L)
    expect_equal(t(.r$W) %*% .S %*% .r$W, diag(3), tolerance = 1e-10)
    # whitening by W' = inv(L) keeps the first residual scaled by its own SD
    expect_equal(t(.r$W)[1, ], c(1, 0, 0))
  })

  test_that("the eigen fallback is the symmetric inverse square root", {
    .r <- .decor(.S, eigen = TRUE)
    expect_equal(.r$warn, 2L)
    expect_equal(.r$W, t(.r$W), tolerance = 1e-12)
    expect_equal(.r$W %*% .S %*% .r$W, diag(3), tolerance = 1e-10)
  })

  test_that("a singular V takes the eigen fallback with a finite, floored inverse", {
    .v <- c(1, 2, 3)
    .V <- tcrossprod(.v)
    .r <- .decor(.V)
    expect_true(.r$warn %in% c(3L, 4L, 5L))
    expect_true(all(is.finite(.r$W)))
    .r <- .decor(.V, eigen = TRUE)
    expect_equal(.r$warn, 3L)
    expect_true(all(is.finite(.r$W)))
    # the direction V does have is still whitened
    .u <- .v / sqrt(sum(.v^2))
    expect_equal(drop(t(.u) %*% .r$W %*% .V %*% .r$W %*% .u), 1, tolerance = 1e-8)
  })

  test_that("NPDE values within a subject are uncorrelated for strongly correlated data", {
    skip_on_cran()
    # rxode2's per-thread engines exist once something has been solved
    invisible(rxode2::rxSolve(rxode2::rxode2("y = t"), rxode2::et(1), returnType = "data.frame"))
    set.seed(1592)
    .nid <- 600L
    .K <- 400L
    .mu <- c(1, 2, 3)
    .c <- chol(.S)
    .draw <- function(n) sweep(matrix(rnorm(n * 3), n) %*% .c, 2, .mu, "+")
    .sim <- do.call(
      rbind,
      lapply(seq_len(.K), function(k) {
        data.frame(simId = k, id = rep(seq_len(.nid), each = 3), sim = as.vector(t(.draw(.nid))))
      })
    )
    .sim$rxLambda <- 1
    .sim$rxYj <- 2
    .sim$rxLow <- 0
    .sim$rxHi <- 1
    .dv <- as.vector(t(.draw(.nid)))
    .r <- .Call(
      `_nlmixr2est_npdeCalc`,
      .sim,
      .dv,
      rep(0L, length(.dv)),
      rep(0L, length(.dv)),
      NULL,
      list(seed = 7L)
    )
    .npde <- matrix(.r[[2]]$NPDE, ncol = 3, byrow = TRUE)
    .cor <- cor(.npde)
    expect_lt(max(abs(.cor[upper.tri(.cor)])), 0.15)
    # the undecorrelated NPD keeps the correlation of the data
    .npd <- matrix(.r[[2]]$NPD, ncol = 3, byrow = TRUE)
    expect_gt(min(cor(.npd)[upper.tri(.cor)]), 0.6)
  })
})
