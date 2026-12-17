nmTest({
  .resetOldWarn <- function(env = parent.frame()) {
    .old <- .foceiLinCmtWarned$old
    withr::defer(assign("old", .old, envir = .foceiLinCmtWarned), envir = env)
    .foceiLinCmtWarned$old <- NULL
  }

  test_that("an rxode2lincmt without linCmtModelHess() warns once per session", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() FALSE,
      .foceiLinCmtHasRxBd2 = function() TRUE
    )
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(), "rxode2lincmt .* lacks linCmtModelHess")
    expect_true(.r)
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(), NA)
    expect_false(.r)
  })

  test_that("an rxode2 without .rxLinCmtBd2() names rxode2, not rxode2lincmt", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() TRUE,
      .foceiLinCmtHasRxBd2 = function() FALSE
    )
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(), "^rxode2 .* lacks [.]rxLinCmtBd2")
    expect_true(.r)
  })

  test_that("the warning fits on one runInfo line", {
    for (.hess in c(TRUE, FALSE)) {
      .resetOldWarn()
      local_mocked_bindings(
        .foceiLinCmtHasModelHess = function() .hess,
        .foceiLinCmtHasRxBd2 = function() !.hess
      )
      .w <- tryCatch(.foceiLinCmtWarnOldLincmt(), warning = function(w) conditionMessage(w))
      expect_lt(nchar(.w), 75L)
    }
  })

  test_that("a capable rxode2 / rxode2lincmt does not warn", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() TRUE,
      .foceiLinCmtHasRxBd2 = function() TRUE
    )
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(), NA)
    expect_false(.r)
  })

  test_that("a fast = TRUE linCmt() fit downgraded for an old rxode2lincmt reports why", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .resetOldWarn()
    local_mocked_bindings(.foceiLinCmtHasModelHess = function() FALSE)
    .one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- suppressWarnings(suppressMessages(
      nlmixr2(
        .one,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, covMethod = "", fast = TRUE, maxOuterIterations = 0L)
      )
    ))
    expect_false(.fit$control$fast)
    expect_true(any(grepl("lacks linCmtModelHess", .fit$runInfo)))
  })
})
