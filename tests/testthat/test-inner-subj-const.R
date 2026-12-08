nmTest({
  # The values of the model lines that only read subject-level quantities are
  # computed once per subject (rxode2#1726), also by the inner problem's model
  # while the pooled solve runs another model's output pass.  A fit must not
  # depend on it, to the last digit.
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wtcl <- 0.5
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(
    subjConst,
    est = "focei",
    d = nlmixr2data::theo_sd,
    fast = FALSE
  ) {
    withr::with_options(list(rxode2.subjConst = subjConst), {
      .ui <- suppressMessages(rxode2::rxode2(.mod))
      suppressMessages(nlmixr2(
        .ui,
        d,
        est = est,
        control = list(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          maxInnerIterations = 50L,
          maxOuterIterations = 3L,
          fast = fast
        )
      ))
    })
  }
  for (.est in c("focei", "foce")) {
    test_that(paste("a", .est, "fit is the same with and without subject-level values"), {
      skip_if_not_installed("nlmixr2data")
      .on <- .fit(TRUE, .est)
      .off <- .fit(FALSE, .est)
      expect_identical(.on$objf, .off$objf)
      expect_identical(as.matrix(.on$eta), as.matrix(.off$eta))
      expect_identical(.on$theta, .off$theta)
    })
  }

  test_that("a fast = TRUE fit is the same with and without subject-level values", {
    # the augmented model is solved, so the inner model is a peer on its block
    skip_if_not_installed("nlmixr2data")
    .on <- .fit(TRUE, "focei", fast = TRUE)
    .off <- .fit(FALSE, "focei", fast = TRUE)
    expect_identical(.odeSwapInfo()$poolName, "outer")
    expect_identical(.on$objf, .off$objf)
    expect_identical(as.matrix(.on$eta), as.matrix(.off$eta))
    expect_identical(.on$theta, .off$theta)
  })

  test_that("a time-varying covariate is read at every record", {
    skip_if_not_installed("nlmixr2data")
    .d <- as.data.frame(nlmixr2data::theo_sd)
    .d$WT <- .d$WT * (1 + 0.01 * .d$TIME)
    .on <- .fit(TRUE, "focei", .d)
    .off <- .fit(FALSE, "focei", .d)
    expect_identical(.on$objf, .off$objf)
    expect_identical(as.matrix(.on$eta), as.matrix(.off$eta))
  })
})
