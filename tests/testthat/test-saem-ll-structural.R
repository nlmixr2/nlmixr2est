nmTest({
  test_that("saem fits a raw ll() endpoint with eta-less thetas like FOCEi (#1812)", {
    skip_on_cran()
    skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
    skip_if_not(.rxode2HasSafeLogDomain(), "rxode2 too old for the safeLog log-domain mode")
    .ll <- function() {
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
    .norm <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .ref <- suppressWarnings(nlmixr2(.norm, .d, "focei", foceiControl(print = 0L, covMethod = "")))
    .f <- suppressWarnings(nlmixr2(
      .ll,
      .d,
      "saem",
      saemControl(print = 0, covMethod = "", calcTables = FALSE, seed = 1042)
    ))
    # tka and tv reach the likelihood only through linCmt(): phi0, not temporary etas
    expect_true(any(grepl("temporary eta for eta-less likelihood theta(s): add.sd", .f$runInfo, fixed = TRUE)))
    expect_true(any(grepl("numerical (bobyqa): tka, tcl, tv", .f$runInfo, fixed = TRUE)))
    # log parameters: 0.1 is 10% of ka, cl or v, and covers the spread of the seeds
    for (.n in c("tka", "tcl", "tv")) {
      expect_lt(abs(fixef(.f)[[.n]] - fixef(.ref)[[.n]]), 0.1, label = .n)
    }
    expect_equal(fixef(.f)[["add.sd"]], fixef(.ref)[["add.sd"]], tolerance = 0.1)
  })
})
