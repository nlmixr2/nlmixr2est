nmTest({
  # every closed form the llik builds substitute for an llik*() C call must equal it
  test_that("closed-form log-densities match rxode2ll's llik*()", {
    .cases <- list(
      llikNorm = list(x = c(-1, 0.3, 2), a = c(0, 0.5, 1), b = c(0.5, 1, 2)),
      llikT = list(x = c(-1, 0.3, 2), a = c(1, 5, 30), b = c(0, 0.5, 1), c = c(0.5, 1, 2)),
      llikCauchy = list(x = c(-1, 0.3, 2), a = c(0, 0.5, 1), b = c(0.5, 1, 2)),
      llikPois = list(x = c(0, 1, 3, 12), a = c(0.3, 2.5, 4, 9)),
      llikBinom = list(x = c(0, 3, 7, 10), a = 10, b = c(0.1, 0.4, 0.6, 0.93)),
      llikNbinom = list(x = c(0, 3, 7, 25), a = c(2, 5, 1.5, 10), b = c(0.1, 0.4, 0.6, 0.93)),
      llikNbinomMu = list(x = c(0, 3, 7, 25), a = c(2, 5, 1.5, 10), b = c(0.5, 3, 7, 20)),
      llikGeom = list(x = c(0, 1, 4, 9), a = c(0.1, 0.4, 0.6, 0.93)),
      llikBeta = list(x = c(0.05, 0.3, 0.7, 0.98), a = c(0.5, 2, 3, 7), b = c(1.5, 2, 0.8, 4)),
      llikChisq = list(x = c(0.1, 1, 4, 15), a = c(1, 2.5, 4, 9)),
      llikExp = list(x = c(0, 0.3, 2, 10), a = c(0.1, 1, 2.5, 7)),
      llikF = list(x = c(0.1, 0.8, 2, 7), a = c(1, 3, 5, 12), b = c(2, 4, 9, 30)),
      llikGamma = list(x = c(0.1, 0.8, 2, 7), a = c(0.5, 2, 3, 9), b = c(0.3, 1, 2, 4)),
      llikWeibull = list(x = c(0.1, 0.8, 2, 7), a = c(0.5, 1.5, 3, 5), b = c(0.3, 1, 2, 6))
    )
    expect_setequal(names(.foceiLlikForms), names(.cases))
    for (.n in names(.foceiLlikForms)) {
      .c <- .cases[[.n]]
      .ref <- do.call(getExportedValue("rxode2", .n), unname(.c))$fx
      expect_equal(eval(.foceiLlikForms[[.n]], c(.c, list(M_PI = pi))), .ref, tolerance = 1e-12, info = .n)
    }
  })

  test_that("a compound argument keeps its grouping in the closed form", {
    .old <- nlmixr2global$rxLlikExplicit
    nlmixr2global$rxLlikExplicit <- TRUE
    on.exit(nlmixr2global$rxLlikExplicit <- .old)
    .l <- .foceiLlikExplicit(list(quote(rx_pred_ ~ llikNorm(y, f + e, s1 * s2))))[[1]]
    # explicit parentheses: the model lines are rewritten by rxode2 from the syntax tree
    expect_identical(
      .l[[3]],
      quote(-0.5 * log(2 * pi) - log((s1 * s2)) - 0.5 * ((y - (f + e)) / (s1 * s2))^2)
    )
  })
})
