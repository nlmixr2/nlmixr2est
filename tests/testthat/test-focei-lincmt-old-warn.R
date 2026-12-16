nmTest({
  test_that("an rxode2lincmt without linCmtModelHess() warns once per session", {
    .env <- nlmixr2est:::.foceiLinCmtWarned
    .old <- .env$old
    on.exit(.env$old <- .old, add = TRUE)
    .env$old <- NULL
    testthat::local_mocked_bindings(
      .foceiLinCmtHasSecondOrder = function() FALSE,
      .package = "nlmixr2est"
    )
    expect_warning(.r <- nlmixr2est:::.foceiLinCmtWarnOldLincmt(), "linCmtModelHess")
    expect_true(.r)
    expect_warning(.r <- nlmixr2est:::.foceiLinCmtWarnOldLincmt(), NA)
    expect_false(.r)
  })

  test_that("a capable rxode2lincmt does not warn", {
    .env <- nlmixr2est:::.foceiLinCmtWarned
    .old <- .env$old
    on.exit(.env$old <- .old, add = TRUE)
    .env$old <- NULL
    testthat::local_mocked_bindings(
      .foceiLinCmtHasSecondOrder = function() TRUE,
      .package = "nlmixr2est"
    )
    expect_warning(.r <- nlmixr2est:::.foceiLinCmtWarnOldLincmt(), NA)
    expect_false(.r)
  })
})
