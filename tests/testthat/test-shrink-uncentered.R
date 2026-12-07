.shrinkUncTab <- function(etas, omega) {
  .df <- data.frame(ID = seq_len(nrow(etas)), etas)
  .pars <- .Call(`_nlmixr2est_nlmixr2Parameters`, c(tv = 1), .df)
  .om <- diag(omega, ncol(etas))
  dimnames(.om) <- list(names(etas), names(etas))
  .Call(`_nlmixr2est_calcShrinkOnly`, .om, .pars$eta.lst, nrow(etas))
}

test_that("uncentred sd shrinkage is the RMS form; centred rows unchanged", {
  .eta <- c(1.2, 0.8, 1.5, 0.9, 1.1, 1.3, 0.7, 1.0)
  .om <- 0.4
  .s <- .shrinkUncTab(data.frame(eta.cl = .eta), .om)
  expect_identical(
    row.names(.s),
    c(
      "mean",
      "var",
      "sd",
      "skewness",
      "kurtosis",
      "var shrinkage (%)",
      "sd shrinkage (%)",
      "t statistic",
      "p-value",
      "sd shrinkage (uncentered, %)"
    )
  )
  expect_equal(.s["sd shrinkage (uncentered, %)", "eta.cl"], (1 - sqrt(mean(.eta^2) / .om)) * 100)
  expect_equal(.s["var shrinkage (%)", "eta.cl"], (1 - var(.eta) / .om) * 100)
  expect_equal(.s["sd shrinkage (%)", "eta.cl"], (1 - sd(.eta) / sqrt(.om)) * 100)
  # a mean far from 0 separates the two forms
  expect_gt(abs(.s["sd shrinkage (uncentered, %)", "eta.cl"] - .s["sd shrinkage (%)", "eta.cl"]), 50)
})

test_that("centred and uncentred sd shrinkage agree for zero-mean etas", {
  .eta <- c(-0.3, 0.1, 0.25, -0.05, 0.4, -0.4, 0.2, -0.2)
  .eta <- .eta - mean(.eta)
  .s <- .shrinkUncTab(data.frame(eta.cl = .eta), 0.2)
  .n <- length(.eta)
  # zero mean: they differ only by the sqrt((n-1)/n) divisor
  expect_equal(
    1 - .s["sd shrinkage (uncentered, %)", "eta.cl"] / 100,
    (1 - .s["sd shrinkage (%)", "eta.cl"] / 100) * sqrt((.n - 1) / .n)
  )
})

test_that("a single subject still has an uncentred sd shrinkage", {
  .s <- .shrinkUncTab(data.frame(eta.cl = 0.2), 0.16)
  expect_equal(.s["sd shrinkage (uncentered, %)", "eta.cl"], 50)
})

test_that("IWRES column without residuals stays NA in the new row", {
  .s <- .shrinkUncTab(data.frame(eta.cl = c(0.1, -0.2, 0.3)), 0.1)
  expect_true(is.na(.s["sd shrinkage (uncentered, %)", "IWRES"]))
})

nmTest({
  test_that("a fit's $shrink carries the uncentred row for etas and IWRES", {
    .fit <- one.compartment.fit.focei
    .s <- .fit$shrink
    .om <- diag(.fit$omega)
    for (.e in c("eta.ka", "eta.cl", "eta.v")) {
      expect_equal(
        .s["sd shrinkage (uncentered, %)", .e],
        (1 - sqrt(mean(.fit$eta[[.e]]^2) / .om[[.e]])) * 100
      )
    }
    # IWRES: RMS over the observations against 1
    expect_equal(.s["sd shrinkage (uncentered, %)", "IWRES"], (1 - sqrt(mean(.fit$IWRES^2))) * 100)
  })

  test_that("IOV combined columns pool the occasions' mean squares", {
    for (.est in c("focei", "saem")) {
      .fit <- .iovFit(.est)
      .s <- .fit$shrink$occ
      .iov <- .fit$iov$occ
      .om <- .fit$omega$occ["iov.cl", "iov.cl"]
      expect_equal(
        .s["sd shrinkage (uncentered, %)", "iov.cl"],
        (1 - sqrt(mean(.iov$iov.cl^2) / .om)) * 100,
        tolerance = 1e-6,
        label = .est
      )
      expect_equal(
        .s["sd shrinkage (uncentered, %)", "rx.iov.cl.1"],
        (1 - sqrt(mean(.iov$iov.cl[.iov$occ == 1]^2) / .om)) * 100,
        tolerance = 1e-6,
        label = .est
      )
    }
  })
})
