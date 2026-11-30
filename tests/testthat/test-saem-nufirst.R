test_that("saemControl() validates and round-trips nuFirst", {
  expect_equal(saemControl()$nuFirst, 20L)
  expect_equal(saemControl(nuFirst = 3)$nuFirst, 3L)
  expect_error(saemControl(nuFirst = 0))
  expect_error(saemControl(nuFirst = c(1, 2)))
  .ctl <- eval(rxUiDeparse(saemControl(nuFirst = 3L), "ctl")[[3]])
  expect_equal(.ctl$nuFirst, 3L)
})

nmTest({
  .mod <- function() {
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
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- function(...) {
    .nlmixr(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(
        nBurn = 10,
        nEm = 10,
        seed = 42,
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        ...
      )
    )
  }

  test_that("nuFirst sets the first iteration's kernel steps", {
    .f0 <- .fit()
    # the default is the historical hard-coded 20
    expect_equal(fixef(.fit(nuFirst = 20L)), fixef(.f0))
    # a different multiplier draws a different first iteration
    .f1 <- .fit(nuFirst = 1L)
    expect_false(isTRUE(all.equal(fixef(.f1), fixef(.f0))))
    # and is reproducible under the same seed
    expect_equal(fixef(.fit(nuFirst = 1L)), fixef(.f1))
  })
})
