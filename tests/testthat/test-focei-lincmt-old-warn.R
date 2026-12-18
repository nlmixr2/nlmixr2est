nmTest({
  .ui <- rxode2::rxode2(function() {
    ini({
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  })

  .prodUi <- rxode2::rxode2(function() {
    ini({
      tcl <- 1
      tv <- 30
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl)
      v <- tv * 1.1
      linCmt() ~ add(add.sd)
    })
  })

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
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.ui), "rxode2lincmt .* lacks linCmtModelHess")
    expect_true(.r)
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.ui), NA)
    expect_false(.r)
  })

  test_that("an rxode2 without .rxLinCmtBd2() names rxode2, not rxode2lincmt", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() TRUE,
      .foceiLinCmtHasRxBd2 = function() FALSE
    )
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.ui), "^rxode2 .* lacks [.]rxLinCmtBd2")
    expect_true(.r)
  })

  test_that("an rxode2 that misgroups the linCmt() cross derivatives names rxode2", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() TRUE,
      .foceiLinCmtHasRxBd2 = function() TRUE,
      .foceiLinCmtSubsGroupOk = function() FALSE
    )
    # only a model with an operator-valued parameter is affected
    expect_true(.foceiLinCmtSecondOrderOk(.ui))
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.ui), NA)
    expect_false(.r)
    expect_false(.foceiLinCmtSecondOrderOk(.prodUi))
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.prodUi), "^rxode2 .* misgroups linCmt")
    expect_true(.r)
  })

  test_that("the central volume is followed to its operator", {
    expect_true(.foceiLinCmtVolumeSimple(.ui))
    expect_false(.foceiLinCmtVolumeSimple(.prodUi))
    .vol <- function(...) {
      .foceiLinCmtVolumeSimple(rxode2::rxode2(eval(str2lang(sprintf(
        "function() { ini({ tcl <- 1; tv <- 3; eta.v ~ 0.1; add.sd <- 0.7 }); model({ cl <- exp(tcl + eta.v); %s; linCmt() ~ add(add.sd) }) }",
        paste(c(...), collapse = "; ")
      )))))
    }
    expect_true(.vol("v <- exp(tv)"))
    expect_true(.vol("tvv <- exp(tv)", "v <- tvv"))
    expect_true(.vol("v <- tv^2"))
    expect_false(.vol("tvv <- tv * 2", "v <- tvv"))
    expect_false(.vol("v <- exp(tv)", "if (tcl > 0) v <- tv + 1"))
    expect_false(.vol("v <- -tv"))
    # rxToSE() turns these into products or sums
    expect_false(.vol("v <- (tv * exp(eta.v))^2"))
    expect_false(.vol("v <- log10(tv + eta.v)"))
    expect_false(.vol("v <- probitInv(tv + eta.v)"))
    expect_false(.vol("v <- expit(tv + eta.v, 1, 100)"))
    expect_true(.vol("v <- expit(tv + eta.v)"))
    # a suppressed intermediate is inlined too
    expect_false(.vol("tvv ~ tv * exp(eta.v)", "v <- tvv"))
  })

  test_that("the Subs() grouping probe runs on the installed rxode2", {
    skip_if_not(.foceiLinCmtHasSecondOrder())
    expect_false(is.na(.foceiLinCmtSubsGroupOk()))
  })

  test_that("a failed probe is not blamed on rxode2", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() TRUE,
      .foceiLinCmtHasRxBd2 = function() TRUE,
      .foceiLinCmtSubsGroupOk = function() NA
    )
    expect_false(.foceiLinCmtSecondOrderOk(.prodUi))
    expect_warning(.foceiLinCmtWarnOldLincmt(.prodUi), "probe failed")
  })

  test_that("the warning fits on one runInfo line", {
    .cases <- list(c(FALSE, TRUE, TRUE), c(TRUE, FALSE, TRUE), c(TRUE, TRUE, FALSE), c(TRUE, TRUE, NA))
    for (.c in .cases) {
      .resetOldWarn()
      local_mocked_bindings(
        .foceiLinCmtHasModelHess = function() .c[1],
        .foceiLinCmtHasRxBd2 = function() .c[2],
        .foceiLinCmtSubsGroupOk = function() .c[3]
      )
      .w <- tryCatch(.foceiLinCmtWarnOldLincmt(.prodUi), warning = function(w) conditionMessage(w))
      expect_type(.w, "character")
      expect_lt(nchar(.w), 75L)
    }
  })

  test_that("a capable rxode2 / rxode2lincmt does not warn", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() TRUE,
      .foceiLinCmtHasRxBd2 = function() TRUE,
      .foceiLinCmtSubsGroupOk = function() TRUE
    )
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.ui), NA)
    expect_false(.r)
  })

  test_that("a modeled f() loses 'fast' whatever the versions: no update warning", {
    .resetOldWarn()
    local_mocked_bindings(
      .foceiLinCmtHasModelHess = function() FALSE,
      .foceiLinCmtHasRxBd2 = function() TRUE
    )
    .f <- rxode2::rxode2(function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tf <- 0
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl)
        v <- exp(tv)
        f(central) <- exp(tf)
        linCmt() ~ add(add.sd)
      })
    })
    expect_true(.foceiLinCmtDoseModeled(.f, "f"))
    expect_warning(.r <- .foceiLinCmtWarnOldLincmt(.f), NA)
    expect_false(.r)
    # the flag stays unset, so a plain linCmt() fit still warns
    expect_warning(.foceiLinCmtWarnOldLincmt(.ui), "lacks linCmtModelHess")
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

  test_that("a fast = TRUE log-likelihood linCmt() fit downgraded for an old rxode2lincmt reports why", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .resetOldWarn()
    local_mocked_bindings(.foceiLinCmtHasModelHess = function() FALSE)
    .dn <- function() {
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
        cp <- linCmt()
        cp ~ add(add.sd) + dnorm()
      })
    }
    .fit <- suppressWarnings(suppressMessages(
      nlmixr2(
        .dn,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, covMethod = "", fast = TRUE, maxOuterIterations = 0L)
      )
    ))
    expect_false(.fit$control$fast)
    expect_true(any(grepl("lacks linCmtModelHess", .fit$runInfo)))
  })
})
