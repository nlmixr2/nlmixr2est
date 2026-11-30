test_that("nmc = \"auto\" simulates at least 50 subjects, with 1 to 3 chains", {
  expect_identical(saemControl()$mcmc$nmc, "auto")
  expect_identical(.saemNmc("auto", 5), 3L)
  expect_identical(.saemNmc("auto", 25), 2L)
  expect_identical(.saemNmc("auto", 26), 2L)
  expect_identical(.saemNmc("auto", 49), 2L)
  expect_identical(.saemNmc("auto", 50), 1L)
  expect_identical(.saemNmc("auto", 120), 1L)
  expect_identical(.saemNmc(4, 120), 4L)
  expect_error(saemControl(nmc = "fast"))
  expect_error(saemControl(nmc = 0))
  .r <- do.call(saemControl, unclass(saemControl()))
  expect_identical(.r$mcmc$nmc, "auto")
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
  test_that("saem resolves nmc = \"auto\" from the number of subjects", {
    .ctl <- saemControl(nBurn = 2, nEm = 2, print = 0, covMethod = "", calcTables = FALSE)
    .fit <- function(.ids) {
      .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID %in% 1:12, ]
      .d <- do.call(rbind, lapply(seq_len(.ids), function(.i) {
        .s <- .d[.d$ID == (.i - 1L) %% 12L + 1L, ]
        .s$ID <- .i
        .s
      }))
      .nlmixr(.saemNmcModel, .d, est = "saem", control = .ctl)
    }
    .f12 <- .fit(12)
    expect_identical(.f12$saemNmc, 3L)
    expect_identical(.f12$saemControl$mcmc$nmc, "auto")
    .f60 <- .fit(60)
    expect_identical(.f60$saemNmc, 1L)
    # the kept chain history is N x nmc x niter x nphi
    expect_equal(dim(.f12$phiM)[1:2], c(12, 3))
    expect_equal(dim(.f60$phiM)[1:2], c(60, 1))
  })
})
