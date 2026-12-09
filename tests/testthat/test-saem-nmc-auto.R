test_that("nmc = \"auto\" drops chains only for many richly sampled subjects", {
  expect_identical(saemControl()$mcmc$nmc, "auto")
  expect_identical(saemControl(nmc = "auto")$mcmc$nmc, "auto")
  expect_identical(.saemNmc("auto", rep(20, 25)), 3L)
  expect_identical(.saemNmc("auto", rep(20, 26)), 2L)
  expect_identical(.saemNmc("auto", rep(20, 49)), 2L)
  expect_identical(.saemNmc("auto", rep(6, 50)), 1L)
  expect_identical(.saemNmc("auto", rep(20, 120)), 1L)
  expect_identical(.saemNmc("auto", rep(3, 120)), 3L)
  expect_identical(.saemNmc("auto", rep(4, 120)), 1L)
  expect_identical(.saemNmc("auto", c(rep(3, 61), rep(20, 59))), 2L)
  expect_identical(.saemNmc("auto", rep(20, 120), residMcmc = TRUE), 3L)
  expect_identical(.saemNmc("auto", rep(20, 120), mixture = TRUE), 3L)
  # rxode2::rxSparseRich()'s type, when given, decides the sampling
  expect_identical(.saemNmc("auto", rep(20, 120), sampling = "sparse"), 3L)
  expect_identical(.saemNmc("auto", rep(20, 120), sampling = "mixed"), 2L)
  expect_identical(.saemNmc("auto", rep(3, 120), sampling = "rich"), 1L)
  expect_identical(.saemNmc(4, rep(20, 120)), 4L)
  # Monolix's rule: ceiling(50 / N), whatever the sampling
  expect_identical(saemControl(nmc = "monolix")$mcmc$nmc, "monolix")
  expect_identical(.saemNmc("monolix", rep(11, 12)), 5L)
  expect_identical(.saemNmc("monolix", rep(3, 25)), 2L)
  expect_identical(.saemNmc("monolix", rep(3, 26)), 2L)
  expect_identical(.saemNmc("monolix", rep(3, 49)), 2L)
  expect_identical(.saemNmc("monolix", rep(3, 50)), 1L)
  expect_identical(.saemNmc("monolix", rep(3, 120), residMcmc = TRUE), 1L)
  .r <- do.call(saemControl, unclass(saemControl(nmc = "monolix")))
  expect_identical(.r$mcmc$nmc, "monolix")
  expect_error(saemControl(nmc = "fast"))
  expect_error(saemControl(nmc = 0))
  .r <- do.call(saemControl, unclass(saemControl(nmc = "auto")))
  expect_identical(.r$mcmc$nmc, "auto")
})

test_that("the sparsest endpoint decides the sampling", {
  skip_if_not(exists("rxSparseRich", envir = asNamespace("rxode2")))
  .m <- rxode2::rxode2({
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl / v * central
    d/dt(eff) <- kin - kout * eff
  })
  .d <- do.call(
    rbind,
    lapply(1:60, function(.i) {
      rbind(
        data.frame(ID = .i, TIME = 0, EVID = 1, AMT = 100, CMT = "depot", DV = NA),
        data.frame(ID = .i, TIME = 1:12, EVID = 0, AMT = 0, CMT = "central", DV = 1),
        data.frame(ID = .i, TIME = c(2, 8), EVID = 0, AMT = 0, CMT = "eff", DV = 1)
      )
    })
  )
  .t <- rxode2::etTrans(.d, .m)
  expect_identical(rxode2::rxSparseRich(.t)$type, "rich")
  expect_identical(.saemSampling(.t, rep(14, 60)), "sparse")
  .t <- rxode2::etTrans(.d[.d$CMT != "eff", ], .m)
  expect_identical(.saemSampling(.t, rep(12, 60)), "rich")
  # without a translated data set the observation counts decide
  expect_identical(.saemSampling(NULL, c(rep(3, 61), rep(20, 59))), "mixed")
})

.saemNmcModel <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    add.sd <- 0.7
    eta.cl ~ 0.1
    eta.v ~ 0.1
  })
  model({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}

nmTest({
  test_that("saem resolves nmc = \"auto\" from the subjects and their sampling", {
    .ctl <- saemControl(nBurn = 2, nEm = 2, print = 0, covMethod = "", calcTables = FALSE, nmc = "auto")
    .fit <- function(.ids, .nObs = 11L) {
      .d <- nlmixr2data::theo_sd
      .d <- .d[.d$EVID != 0 | stats::ave(.d$TIME, .d$ID, .d$EVID, FUN = seq_along) <= .nObs, ]
      .d <- do.call(
        rbind,
        lapply(seq_len(.ids), function(.i) {
          .s <- .d[.d$ID == (.i - 1L) %% 12L + 1L, ]
          .s$ID <- .i
          .s
        })
      )
      .nlmixr(.saemNmcModel, .d, est = "saem", control = .ctl)
    }
    .f12 <- .fit(12)
    expect_identical(.f12$saemNmc, 3L)
    expect_identical(.f12$saemControl$mcmc$nmc, "auto")
    .f60 <- .fit(60)
    expect_identical(.f60$saemNmc, 1L)
    expect_identical(.fit(60, 3L)$saemNmc, 3L)
    .ctl <- saemControl(nBurn = 2, nEm = 2, print = 0, covMethod = "", calcTables = FALSE, nmc = "monolix")
    .m12 <- .fit(12)
    expect_identical(.m12$saemNmc, 5L)
    expect_equal(dim(.m12$phiM)[1:2], c(12, 5))
    # the kept chain history is N x nmc x niter x nphi
    expect_equal(dim(.f12$phiM)[1:2], c(12, 3))
    expect_equal(dim(.f60$phiM)[1:2], c(60, 1))
  })
})
