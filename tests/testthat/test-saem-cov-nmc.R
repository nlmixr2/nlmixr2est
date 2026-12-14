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
    .ctl <- saemControl(nmc = 1, print = 0, calcTables = FALSE, seed = 42L, ...)
    suppressWarnings(.nlmixr(one.cmt, theo_sd, est = "saem", control = .ctl))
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

  test_that("saemControl(nmcCov=) adds chains to the sa covariance phase only", {
    f0 <- .fit(covMethod = "sa")
    f3 <- .fit(covMethod = "sa", nmcCov = 3L)
    expect_equal(f3$control$nmcCov, 3L)
    expect_equal(f3$covMethod, "sa")
    # estimation is unchanged and the fit keeps its one estimation chain
    expect_equal(f3$theta, f0$theta)
    expect_equal(f3$objf, f0$objf)
    expect_equal(dim(f3$phiM)[2], 1L)
    # the covariance phase ran on other draws
    expect_false(isTRUE(all.equal(f3$parFixedDf[.th, "SE"], f0$parFixedDf[.th, "SE"])))
    .r <- f3$parFixedDf[.th, "SE"] / f0$parFixedDf[.th, "SE"]
    expect_true(all(.r > 0.85 & .r < 1.15))
    # no more chains than nmc is the default
    f1 <- .fit(covMethod = "sa", nmcCov = 1L)
    expect_equal(f1$parFixedDf[.th, "SE"], f0$parFixedDf[.th, "SE"])
  })

  test_that("saemControl(nmcCov=) is validated and round-trips", {
    expect_error(saemControl(nmcCov = -1))
    expect_error(saemControl(nmcCov = 1.5))
    expect_equal(saemControl()$nmcCov, 0L)
    .d <- rxUiDeparse(saemControl(nmcCov = 4L), "var")
    expect_equal(eval(.d)$nmcCov, 4L)
  })
})
