# The full finite-difference R keeps gill83's central step at the estimates, where the
# slope is ~0 (#1687).  It used to fall back to a step-doubling search that could settle
# on steps 100x smaller, and on a theo FOCE fit the om.eta.cl SE was 14% off "analytic".
nmTest({
  test_that("FOCE covMethod='r' uses the Gill steps and agrees with 'analytic' (#1687)", {
    skip_on_cran()
    .theoAddProp <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .theoAddProp,
      nlmixr2data::theo_sd,
      "foce",
      control = foceiControl(print = 0, covMethod = "r", fast = TRUE, calcTables = FALSE)
    )))
    expect_identical(.fit$covMethod, "r (full)")
    # the mechanism: every coordinate's step is gill83's, none the doubling fallback's
    .hGill <- .fit$env$.fdFullHGill
    expect_length(.hGill, length(.fit$env$.fdFullH))
    expect_true(all(.hGill))

    .an <- suppressMessages(suppressWarnings(nlmixr2(
      .fit,
      est = "foce",
      control = foceiControl(
        print = 0,
        covMethod = "analytic",
        fast = TRUE,
        calcTables = FALSE,
        maxOuterIterations = 0,
        etaMat = as.matrix(.fit$eta[, -1]),
        mceta = -1
      )
    )))
    expect_identical(.an$covMethod, "analytic (full)")
    .se <- sqrt(diag(.fit$cov))
    .seAn <- sqrt(diag(.an$cov))[names(.se)]
    expect_lt(max(abs(.se / .seAn - 1)), 0.05)
  })
})
