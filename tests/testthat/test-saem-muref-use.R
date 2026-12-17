.saemMuRefUseUi <- function(f) suppressMessages(rxode2::rxode2(f))

.saemMuRefUseCovUi <- function() {
  .saemMuRefUseUi(function() {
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
}

.saemMuRefUseSharedUi <- function() {
  .saemMuRefUseUi(function() {
    ini({
      tcl <- 1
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
  })
}

test_that("the local muRefUse columns give nEtaOnTheta and coefFixed (#2139)", {
  .use <- .saemMuRefUseLocal(.saemMuRefUseCovUi())
  expect_equal(.use$pairs$nEtaOnTheta, c(1L, 1L))
  expect_equal(.use$cov$coefFixed[match(c("wt", "age"), .use$cov$covariateParameter)], c(TRUE, FALSE))

  .use <- .saemMuRefUseLocal(.saemMuRefUseSharedUi())
  expect_equal(.use$pairs$nEtaOnTheta, c(2L, 2L))
})

test_that("saem drops fixed coefficients and reports etas sharing one theta (#2139)", {
  .ui <- .saemMuRefUseCovUi()
  expect_equal(.ui$saemMuRefCovariateDataFrame$covariateParameter, "age")
  expect_equal(.saemEtaNoPhi(.ui), character(0))
  # the whole group of etas sharing one theta is reported
  expect_equal(.saemEtaNoPhi(.saemMuRefUseSharedUi()), c("eta.cl", "eta.v"))
})

test_that(".saemEtaNoPhi reads nEtaOnTheta, not only the phi collision (#2139)", {
  .ui <- .saemMuRefUseCovUi()
  .use <- .saemMuRefUseLocal(.ui)
  .use$pairs$nEtaOnTheta <- c(2L, 2L)
  local_mocked_bindings(.saemMuRefUse = function(ui) .use)
  expect_equal(.saemEtaNoPhi(.ui), c("eta.cl", "eta.v"))
})

test_that("the fixed-coefficient filter matches muRefFinal rows by name (#2139)", {
  .ui <- .saemMuRefUseUi(function() {
    ini({
      tcl <- 1
      wt <- 0.1
      age <- fix(0.2)
      crcl <- 0.3
      eta.cl ~ 0.1
      add.sd <- 1
    })
    model({
      cl <- exp(tcl + eta.cl + wt * WT + age * AGE + crcl * CRCL)
      d / dt(c) <- -cl * c
      c ~ add(add.sd)
    })
  })
  .ui <- rxode2::rxUiDecompress(.ui)
  on.exit(.nlmixrRmMuRefTimeVarying(.ui))
  expect_equal(.ui$muRefCovariateDataFrame$covariateParameter, c("crcl", "age", "wt"))
  # CRCL time-varying: muRefFinal drops its row, shifting the fixed age row up
  .nlmixrSetMuRefTimeVarying(.ui, "CRCL")
  expect_equal(.ui$muRefFinal$covariateParameter, c("age", "wt"))
  expect_equal(.ui$saemMuRefCovariateDataFrame$covariateParameter, "wt")
})

test_that("the local muRefUse columns match rxode2's ui$muRefUse", {
  skip_if_not(exists("rxUiGet.muRefUse", envir = asNamespace("rxode2")))
  for (.ui in list(.saemMuRefUseCovUi(), .saemMuRefUseSharedUi())) {
    .use <- .ui$muRefUse
    # rxode2's frames are the ones saem reads
    expect_identical(.saemMuRefUse(.ui), .use)
    .loc <- .saemMuRefUseLocal(.ui)
    expect_equal(.loc$pairs, .use$pairs[, names(.loc$pairs), drop = FALSE])
    expect_equal(.loc$cov, .use$cov[, names(.loc$cov), drop = FALSE])
  }
})
