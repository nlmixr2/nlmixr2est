# At the estimates gill83 finds no step for the full finite-difference R, so each step
# comes from the fallback search.  Searching up from a tiny step, it stopped at
# |x|*1e-3 for om.eta.cl on this theo FOCE fit, where the probes' ETAs barely move,
# and the SE was 14% off "analytic"; it now searches down from |x|*1.6e-2 and stops
# where objective noise starts to dominate (#1687).
nmTest({
  test_that("FOCE covMethod='r' steps clear the noise floor and agree with 'analytic' (#1687)", {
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
      # the step search is the finite-difference stencil's: covGrad = FALSE (fast = TRUE defaults it on)
      control = foceiControl(print = 0, covMethod = "r", fast = TRUE, covGrad = FALSE, calcTables = FALSE)
    )))
    expect_identical(.fit$covMethod, "r (full)")
    # the mechanism: om.eta.cl's step is not the old |x|*1e-3 plateau
    .k <- which(rownames(.fit$env$.fdFullR) == "om.eta.cl")
    expect_gt(.fit$env$.fdFullH[.k] / abs(.fit$env$.fdFullX0[.k]), 2e-3)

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
