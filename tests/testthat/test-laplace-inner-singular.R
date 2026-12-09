nmTest({
  # flaplace/fagq use the exact inner Hessian; -2LL -> -Inf as lambda_min(-H_i) -> 0,
  # so a near-singular or indefinite -H_i must be reported (objective/estimates unchanged)
  .txt <- "function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        eta.d ~ fix(%s); add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v * (1 + 1e-6 * eta.d); cp ~ add(add.sd) })
    }"
  .mk <- function(om) {
    eval(parse(text = sprintf(.txt, om)))
  }
  .fit <- function(f) {
    .ctl <- foceiControl(print = 0, covMethod = "", maxOuterIterations = 30)
    .d <- nlmixr2data::theo_sd
    .est <- function() nlmixr2(f, .d, "flaplace", control = .ctl)
    suppressWarnings(suppressMessages(.est()))
  }
  .has <- function(f) {
    any(grepl("singular inner Hessian", f$runInfo, fixed = TRUE))
  }

  test_that("flaplace warns when an eta is not identified (near-singular inner Hessian)", {
    skip_on_cran()
    expect_true(.has(.fit(.mk("1e8"))))
  })

  test_that("flaplace stays quiet on a well-conditioned inner Hessian", {
    skip_on_cran()
    expect_false(.has(.fit(.mk("0.1"))))
  })
})
