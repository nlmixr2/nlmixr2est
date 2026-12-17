nmTest({
  test_that("saem keeps a raw ll() residual sd positive (#1812)", {
    skip_on_cran()
    skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
    skip_if_not(.rxode2HasSafeLogDomain(), "rxode2 too old for the safeLog log-domain mode")
    .m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        cp <- linCmt()
        ll(cp) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
      })
    }
    .f <- suppressWarnings(nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      "saem",
      saemControl(print = 0, covMethod = "", calcTables = FALSE, seed = 1042)
    ))
    # rxode2's default safe log paid about +36 per observation for add.sd < 0
    expect_equal(.f$control$rxControl$safeLog, 2L)
    expect_true(all(is.finite(fixef(.f))))
    expect_gt(fixef(.f)[["add.sd"]], 0)
  })
})
