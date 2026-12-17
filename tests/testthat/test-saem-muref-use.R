test_that("saem reads nEtaOnTheta and coefFixed from the mu-reference use (#2139)", {
  .mk <- function(f) suppressMessages(rxode2::rxode2(f))

  .ui <- .mk(function() {
    ini({
      tcl <- 1
      tv <- 3
      wt <- fix(0.1)
      age <- 0.2
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 1
    })
    model({
      cl <- exp(tcl + eta.cl + wt * WT)
      v <- exp(tv + eta.v + age * AGE)
      d / dt(c) <- -cl / v * c
      c ~ add(add.sd)
    })
  })
  .use <- .saemMuRefUse(.ui)
  expect_equal(.use$pairs$nEtaOnTheta, c(1L, 1L))
  expect_equal(.use$cov$coefFixed[match(c("wt", "age"), .use$cov$covariateParameter)], c(TRUE, FALSE))
  # the fixed coefficient is filtered out of the saem covariate frame
  expect_equal(.ui$saemMuRefCovariateDataFrame$covariateParameter, "age")
  expect_equal(.saemEtaNoPhi(.ui), character(0))

  .ui <- .mk(function() {
    ini({
      tcl <- 1
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 1
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tcl + eta.v)
      d / dt(c) <- -cl / v * c
      c ~ add(add.sd)
    })
  })
  expect_equal(.saemMuRefUse(.ui)$pairs$nEtaOnTheta, c(2L, 2L))
  # the whole group of etas sharing one theta is reported
  expect_equal(.saemEtaNoPhi(.ui), c("eta.cl", "eta.v"))
})

test_that("the saem fallback matches rxode2's ui$muRefUse", {
  skip_if_not(exists("rxUiGet.muRefUse", envir = asNamespace("rxode2")))
  .ui <- suppressMessages(rxode2::rxode2(function() {
    ini({
      tcl <- 1
      tv <- 3
      wt <- fix(0.1)
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 1
    })
    model({
      cl <- exp(tcl + eta.cl + wt * WT)
      v <- exp(tcl + eta.v)
      d / dt(c) <- -cl / v * c
      c ~ add(add.sd)
    })
  }))
  .use <- .ui$muRefUse
  expect_equal(.saemMuRefUse(.ui), .use)
  expect_equal(.use$pairs$nEtaOnTheta, c(2L, 2L))
  expect_true(.use$cov$coefFixed)
})
