.muPowMod <- function() {
  ini({
    tcl <- log(2.7)
    tv <- log(30)
    tka <- log(1.5)
    clWt <- 0.5
    eta.cl ~ 0.1
    eta.v ~ 0.1
    eta.ka ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl) * (WT / 70)^clWt
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}

.muPowData <- function() {
  nlmixr2data::theo_sd
}

test_that("mu2 hook moves a power-law covariate into exp()", {
  .d <- .muPowData()
  .mod <- rxode2::rxode2(.muPowMod)
  .r <- suppressWarnings(.uiApplyMu2hook(.mod, "saem", .d, saemControl()))
  expect_type(.r, "list")
  expect_true("clWt" %in% .r$ui$muRefCovariateDataFrame$covariateParameter)
  expect_true("nlmixrMuDerCov1" %in% names(.r$data))
  expect_equal(.r$data$nlmixrMuDerCov1, log(.d$WT / 70))
  .w <- character(0)
  withCallingHandlers(
    .uiApplyMu2hook(.mod, "saem", .d, saemControl()),
    warning = function(w) {
      .w <<- c(.w, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true("'clWt' power covariate moved into exp(), mu-referenced" %in% .w)
  # the user's line comes back
  .back <- .uiMu2Restore(rxode2::rxUiCompress(.r$ui))
  expect_identical(.back$lstExpr[[2]], .mod$lstExpr[[2]])
})

test_that("power-law rewrite is refused where it is not exact or not mu", {
  .d <- .muPowData()
  .mod <- rxode2::rxode2(.muPowMod)
  # non-mu method
  expect_null(.uiApplyMu2hook(.mod, "focei", .d, foceiControl()))
  # mu-referenced covariate expressions switched off
  expect_null(.uiApplyMuPow(.mod, .d, list(muRefCovAlg = FALSE)))
  # a non-positive base has no log
  .d0 <- .d
  .d0$WT[.d0$ID == 1] <- 0
  expect_null(.uiApplyMuPow(.mod, .d0, list(muRefCovAlg = TRUE)))
  # a fixed exponent is not estimated
  .fix <- .muPowMod |> ini(clWt = fix(0.75))
  expect_null(.uiApplyMuPow(rxode2::rxode2(.fix), .d, list(muRefCovAlg = TRUE)))
  # no eta in the exp() factor
  .noEta <- .muPowMod |> model(cl <- exp(tcl) * (WT / 70)^clWt)
  expect_null(.uiApplyMuPow(rxode2::rxode2(.noEta), .d, list(muRefCovAlg = TRUE)))
})

test_that("a power-law covariate fits mu-referenced and reports the user's model", {
  skip_on_cran()
  .d <- .muPowData()
  .fit <- suppressMessages(suppressWarnings(
    nlmixr2(.muPowMod, .d, "mfocei", mfoceiControl(print = 0, covMethod = ""))
  ))
  # the same model written mu-referenced by hand
  .muMod <- .muPowMod |> model(cl <- exp(tcl + eta.cl + clWt * log(WT / 70)))
  .ref <- suppressMessages(suppressWarnings(
    nlmixr2(.muMod, .d, "mfocei", mfoceiControl(print = 0, covMethod = ""))
  ))
  expect_identical(.fit$ui$lstExpr[[2]], rxode2::rxode2(.muPowMod)$lstExpr[[2]])
  expect_false(any(grepl("nlmixrMuDerCov", names(.fit))))
  expect_true(any(grepl("'clWt' power covariate", .fit$runInfo, fixed = TRUE)))
  expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.fit), fixef(.ref), tolerance = 1e-6)
})
