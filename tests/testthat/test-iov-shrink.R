# The occasion tables of an IOV fit's $shrink are on the scale of its $iov
# etas, so the pooled column's shrinkage uses the occasion variance it divides by.

nmTest({
  test_that("IOV $shrink occasion columns match $iov and pool against omega", {
    for (.est in c("focei", "saem")) {
      .fit <- .iovFit(.est)
      .s <- .fit$shrink$occ
      .iov <- .fit$iov$occ
      .om <- .fit$omega$occ["iov.cl", "iov.cl"]
      .lev <- sort(unique(.iov$occ))
      .mean <- vapply(.lev, function(o) mean(.iov$iov.cl[.iov$occ == o]), double(1))
      .var <- vapply(.lev, function(o) var(.iov$iov.cl[.iov$occ == o]), double(1))
      .cols <- paste0("rx.iov.cl.", .lev)
      expect_equal(unlist(.s["mean", .cols]), setNames(.mean, .cols), tolerance = 1e-6, label = .est)
      expect_equal(unlist(.s["var", .cols]), setNames(.var, .cols), tolerance = 1e-6, label = .est)
      expect_equal(unlist(.s["sd", .cols]), setNames(sqrt(.var), .cols), tolerance = 1e-6, label = .est)
      expect_equal(.s["var", "iov.cl"], mean(.var), tolerance = 1e-6, label = .est)
      expect_equal(.s["var shrinkage (%)", "iov.cl"], (1 - mean(.var) / .om) * 100, tolerance = 1e-6, label = .est)
      expect_equal(
        .s["sd shrinkage (%)", "iov.cl"],
        (1 - sqrt(mean(.var) / .om)) * 100,
        tolerance = 1e-6,
        label = .est
      )
      # each occasion's own shrinkage is against the same variance
      expect_equal(
        unlist(.s["var shrinkage (%)", .cols]),
        setNames((1 - .var / .om) * 100, .cols),
        tolerance = 1e-6,
        label = .est
      )
    }
  })
})
