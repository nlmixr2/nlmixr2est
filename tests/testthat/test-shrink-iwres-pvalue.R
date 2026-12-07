nmTest({
  test_that("IWRES zero-mean p-value is the two-sided t-test", {
    # one negative and one positive IWRES mean
    for (.fit in list(one.compartment.fit.focei, one.compartment.with.lag.fit.focei)) {
      .s <- .fit$shrink
      .tt <- stats::t.test(.fit$IWRES)
      expect_equal(.s["t statistic", "IWRES"], unname(.tt$statistic))
      expect_equal(.s["p-value", "IWRES"], .tt$p.value)
    }
  })
})
