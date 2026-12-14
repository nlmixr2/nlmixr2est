test_that("saemControl(nmcEm=) is validated and stored", {
  expect_null(saemControl()$mcmc$nmcEm)
  expect_equal(saemControl(nmcEm = 1)$mcmc$nmcEm, 1L)
  # the burn-in's own count is no switch
  expect_null(saemControl(nmc = 3, nmcEm = 3)$mcmc$nmcEm)
  expect_error(saemControl(nmc = 3, nmcEm = 4), "nmcEm")
  expect_error(saemControl(nmcEm = 0), "nmcEm")
  # survives the do.call() rebuild from a plain list
  .ctl <- saemControl(nmc = 4, nmcEm = 2)
  .re <- do.call(saemControl, unclass(.ctl))
  expect_equal(.re$mcmc$nmcEm, 2L)
  expect_equal(.re$mcmc$nmc, 4)
  # a data-driven nmc is resolved at fit time, so any nmcEm is accepted here
  expect_equal(saemControl(nmc = "auto", nmcEm = 5)$mcmc$nmcEm, 5L)
  expect_equal(saemControl(nmc = "monolix", nmcEm = 2)$mcmc$nmcEm, 2L)
  expect_equal(saemControl(nmcEm = 3)$mcmc$nmcEm, 3L)
  expect_error(saemControl(nmc = "auto", nmcEm = 0), "nmcEm")
})

nmTest({
  test_that("the EM phase keeps the first nmcEm chains", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        one.cmt,
        theo_sd,
        "saem",
        saemControl(nBurn = 30, nEm = 30, seed = 7, print = 0, calcTables = FALSE, ...)
      )))
    }
    f3 <- .fit(nmc = 3)
    f1 <- .fit(nmc = 3, nmcEm = 1)
    expect_equal(dim(f3$phiM)[2], 3L)
    expect_equal(dim(f1$phiM)[2], 1L)
    expect_equal(dim(f1$phiM)[3], 60L)
    # draws keep their seeds: the burn-in, run with 3 chains in both, is identical
    expect_equal(f1$parHistData[1:30, ], f3$parHistData[1:30, ], ignore_attr = TRUE)
    expect_equal(f1$phiM[, 1, 1:30, ], f3$phiM[, 1, 1:30, ])
    # and the EM phase, with one chain, differs
    expect_false(isTRUE(all.equal(f1$phiM[, 1, 31:60, ], f3$phiM[, 1, 31:60, ])))
    expect_true(all(is.finite(f1$phiM)))
    expect_equal(fixef(f1), fixef(f3), tolerance = 0.1)
  })

  test_that("nmcEm applies to the chain count nmc = \"auto\"/\"monolix\" choose", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        one.cmt,
        theo_sd,
        "saem",
        saemControl(nBurn = 10, nEm = 10, seed = 7, print = 0, calcTables = FALSE, ...)
      )))
    }
    # 12 subjects: "auto" runs 3 chains, so nmcEm = 5 is capped at 3
    fa <- .fit(nmc = "auto", nmcEm = 5)
    expect_equal(fa$saemNmc, 3L)
    expect_equal(dim(fa$phiM)[2], 3L)
    # "monolix" runs ceiling(50 / 12) = 5 chains; the EM phase keeps 2
    fm <- .fit(nmc = "monolix", nmcEm = 2)
    expect_equal(fm$saemNmc, 5L)
    expect_equal(dim(fm$phiM)[2], 2L)
    expect_true(all(is.finite(fm$phiM)))
  })
})
