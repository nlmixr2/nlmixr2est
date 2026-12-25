# The ll() / Laplace fast gradient of a parameter that moves an mtime() (#2290):
# rxode2 adds no moving-time jump at third order, so the analytic gradient was 0.
nmTest({
  .mkMt <- function(mtime) {
    eval(parse(
      text = paste0(
        "function() {\n",
        " ini({tka <- 0.45; tcl <- 1; tv <- 3.45; tf <- -1; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7})\n",
        " model({\n",
        "  ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)\n",
        "  mtime(t1) <- ",
        mtime,
        "\n",
        "  d/dt(depot) <- -ka * depot\n",
        "  d/dt(center) <- ka * depot - cl / v * center * (1 + 0.1 * (t >= t1))\n",
        "  cp <- center / v\n",
        "  ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2\n",
        " })\n}"
      )
    ))
  }
  .dirs <- c("ETA_1_", "ETA_2_", "THETA_1_", "THETA_4_")

  test_that("the third-order outer model declines a parameter that moves an mtime()", {
    skip_if_not_installed("symengine")
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mkMt("exp(tf)")))
    expect_equal(.foceiMtimeParams(.ui$loadPruneSens), list(eta = integer(0), theta = 4L))
    expect_null(suppressWarnings(.foceiAnalyticAugModelDirs(.ui, .dirs, third = TRUE)))
    expect_match(.foceiAnalyticWhy$detail, "mtime")
  })

  test_that("a fixed mtime() moves with no parameter", {
    skip_if_not_installed("symengine")
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mkMt("0.4 + 0 * tf")))
    expect_equal(.foceiMtimeParams(.ui$loadPruneSens), list(eta = integer(0), theta = integer(0)))
  })

  test_that("an ll() fast fit with an mtime() parameter uses finite differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID != 0] <- 1
    .fit <- suppressMessages(nlmixr2(
      .mkMt("exp(tf)"),
      .d,
      "laplace",
      laplaceControl(print = 0L, covMethod = "", calcTables = FALSE, fast = TRUE, maxOuterIterations = 0L)
    ))
    expect_true(any(grepl("analytic outer gradient declined", .fit$runInfo, fixed = TRUE)))
    expect_error(nlmixr2ObjGrad(.fit), "no analytic gradient")
  })
})
