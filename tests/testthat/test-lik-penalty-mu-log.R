## A penalty (or ini() prior) on a theta the mu rewrite moves to the log scale
## is evaluated on the natural scale (#2004).

test_that(".likPenaltyThetaTr() maps the mu-rewrite transforms", {
  .ui <- list(
    boundedTransforms = list(
      list(internalName = "rxBoundedTr.a", type = "log", lower = -Inf, upper = Inf),
      list(internalName = "rxBoundedTr.b", type = "nlog", lower = -Inf, upper = Inf),
      list(internalName = "rxBoundedTr.c", type = "log1p", lower = -Inf, upper = Inf)
    )
  )
  .tr <- .likPenaltyThetaTr(.ui, c("rxBoundedTr.a", "d", "rxBoundedTr.b", "rxBoundedTr.c"))
  expect_identical(.tr$type, c(4L, 0L, 5L, 6L))
})

test_that("a population penalty sees log/nlog/log1p thetas back-transformed", {
  .nat <- c(20, -2, 0.5)
  .int <- c(log(20), log(2), log1p(0.5))
  .on <- .Call(
    `_nlmixr2est_likPenaltyActivate`,
    list(.nlmixr2LikPenaltyBuiltin("thetaL2")),
    list(0:2),
    list(c(1, 0)),
    list(NULL),
    NA_integer_
  )
  on.exit(.likPenaltyDeactivate(), add = TRUE)
  expect_equal(.on, 1L)
  .Call(`_nlmixr2est_likPenaltyThetaTr`, 4:6, rep(-Inf, 3), rep(Inf, 3))
  # thetaL2 with offset 0 is sum(theta^2) on the natural scale
  expect_equal(.Call(`_nlmixr2est_likPenaltyPop`, .int, NULL, 1L), sum(.nat^2))
})

.muLogPrior <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 30
    add.sd <- 0.7
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
    prior(tv) ~ dnorm(20, 0.5)
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- tv * exp(eta.v)
    linCmt() ~ add(add.sd)
  })
}

test_that("the saem mu rewrite registers a log transform the penalty map reads", {
  skip_on_cran()
  .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.muLogPrior))
  .ui$iniDf <- .ui$iniDf[is.na(.ui$iniDf$condition) | .ui$iniDf$condition != "prior", ]
  .r <- suppressMessages(suppressWarnings(
    .uiApplyMuRewrite(.ui, "saem", nlmixr2data::theo_sd, saemControl(print = 0L))
  ))
  skip_if(is.null(.r), "mu rewrite did not move tv to the log scale")
  .iniDf <- .r$ui$iniDf
  .th <- .iniDf$name[!is.na(.iniDf$ntheta)][order(.iniDf$ntheta[!is.na(.iniDf$ntheta)])]
  .tr <- .likPenaltyThetaTr(.r$ui, .th)
  expect_identical(.tr$type[.th == "rxBoundedTr.tv"], 4L)
})

test_that("a saem prior on a mu-rewritten log-scale theta matches the natural-scale fit", {
  skip_on_cran()
  skip_if(is.null(attr(nlmixr2Est.saem, "nlmixr2Priors")), "saem without ini() prior support")
  .ctl <- saemControl(print = 0L, nBurn = 100L, nEm = 100L, seed = 42L)
  .fit <- function(ctl) {
    suppressMessages(suppressWarnings(
      nlmixr2(.muLogPrior, nlmixr2data::theo_sd, est = "saem", control = ctl)
    ))
  }
  fMu <- .fit(.ctl)
  .ctlNat <- .ctl
  .ctlNat$muRefCovAlg <- FALSE
  fNat <- .fit(.ctlNat)
  # the default fit ran the rewrite; muRefCovAlg = FALSE did not
  expect_true(any(grepl("log(tv)", fMu$runInfo, fixed = TRUE)))
  expect_false(any(grepl("log(tv)", fNat$runInfo, fixed = TRUE)))
  expect_lt(abs(fixef(fMu)[["tv"]] - 20), 2)
  expect_equal(fixef(fMu)[["tv"]], fixef(fNat)[["tv"]], tolerance = 0.05)
})
