test_that("the linCmt() costate sweep entry points are reported by rxode2 and the helper", {
  skip_if_not(isTRUE(unname(.rxode2Optional()["linCmtAdjSet"])), "rxode2 without the linCmt() costate driver")
  expect_true(isTRUE(unname(.rxode2Optional()["linCmtAdjGrad"])))
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the costate entry points")
  expect_true(.foceiLinCmtAdjOk())
})
