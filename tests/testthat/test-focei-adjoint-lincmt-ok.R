test_that("the linCmt() costate sweep entry points are reported by rxode2 and the helper", {
  skip_if_not(isTRUE(unname(.rxode2Optional()["linCmtAdjSet"])), "rxode2 without the linCmt() costate driver")
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  expect_true(.foceiLinCmtAdjOk())
})

test_that("a costate sweep with another argument layout is declined with both layouts named, not read", {
  .bad <- .foceiLinCmtLayoutOk(c(2096L, 1096L))
  expect_false(isTRUE(.bad))
  expect_match(attr(.bad, "reason"), "layout 2096, this nlmixr2est needs 1096", fixed = TRUE)
  expect_true(.foceiLinCmtLayoutOk(c(1096L, 1096L)))
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  .lay <- .Call(`_nlmixr2est_lincmtLayout`, PACKAGE = "nlmixr2est")
  expect_identical(.lay[1], .lay[2])
})
