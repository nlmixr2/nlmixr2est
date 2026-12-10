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
})
