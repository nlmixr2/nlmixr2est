nmTest({
  .muDfModel <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      allo.cl <- 0.75
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl + allo.cl * logWT)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }

  .muDfData <- nlmixr2data::theo_sd
  .muDfData$logWT <- log(.muDfData$WT / 70)

  .muDfFit <- function(model, est) {
    .nlmixr(
      model,
      .muDfData,
      est,
      control = list(print = 0, maxOuterIterations = 0, covMethod = "")
    )
  }

  .expectDf <- function(fit, df) {
    .l <- logLik(fit)
    .m2ll <- -2 * as.numeric(.l)
    expect_equal(attr(.l, "df"), df)
    expect_equal(AIC(fit), .m2ll + 2 * df)
    expect_equal(BIC(fit), .m2ll + log(nobs(fit)) * df)
    expect_equal(fit$objDf$AIC, .m2ll + 2 * df)
    expect_equal(fit$objDf$BIC, .m2ll + log(nobs(fit)) * df)
  }

  test_that("the mu-referenced parameters count in logLik(), AIC and BIC (#2656)", {
    for (.est in c("focei", "mfocei", "ifocei", "mfoce", "mlaplace")) {
      .expectDf(.muDfFit(.muDfModel, .est), 7)
    }
  })

  test_that("fixed mu-referenced parameters do not count (#2656)", {
    .fix <- rxode2::ini(.muDfModel, tcl = fix(1))
    .fixCov <- rxode2::ini(.muDfModel, allo.cl = fix(0.75))
    for (.est in c("focei", "mfocei")) {
      .expectDf(.muDfFit(.fix, .est), 6)
      .expectDf(.muDfFit(.fixCov, .est), 6)
    }
  })

  test_that("the covariance step does not change the count (#2656)", {
    .fit <- .nlmixr(.muDfModel, .muDfData, "mfocei", control = list(print = 0))
    .expectDf(.fit, 7)
  })
})
