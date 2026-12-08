nmTest({
  one.cmt <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- function(...) {
    suppressWarnings(.nlmixr(one.cmt, theo_sd, est = "saem",
      control = saemControl(nmc = 1, print = 0, calcTables = FALSE, seed = 42L, ...)))
  }
  .th <- c("tka", "tcl", "tv")

  test_that("one-chain sa SEs match linFim (score averaged over the cov phase)", {
    # one iteration's chain-mean score in Louis' E[S]E[S]' cancelled the missing
    # information with one chain, so the sa SEs came out 5-12% too small here
    fS <- .fit(covMethod = "sa")
    fL <- .fit(covMethod = "linFim")
    expect_equal(fS$covMethod, "sa")
    .r <- fS$parFixedDf[.th, "SE"] / fL$parFixedDf[.th, "SE"]
    expect_true(all(.r > 0.95 & .r < 1.15))
  })
})
