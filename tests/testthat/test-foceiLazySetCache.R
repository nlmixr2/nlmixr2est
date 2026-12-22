# The lazy log-likelihood set is kept across bundles of the same model (a refit rebuilds the ui and its
# bundle, and the set is the same), and is never served to another model.

nmTest({
  .lcUi <- function(cl = "cl <- exp(tcl + eta.cl)") {
    .txt <- sprintf(
      "function() {
        ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; add.sd <- 0.7 })
        model({
          ka <- exp(tka)
          %s
          v <- exp(tv)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd) + dnorm()
        })
      }",
      cl
    )
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(eval(parse(text = .txt))))
    assign("control", foceiControl(fast = TRUE), envir = .ui)
    list(.ui)
  }

  # the number of times the Llik set is built while `code` runs
  .lcBuilds <- function(code) {
    .n <- 0L
    .orig <- nlmixr2est:::.foceiLlikSet
    testthat::local_mocked_bindings(
      .foceiLlikSet = function(...) {
        .n <<- .n + 1L
        .orig(...)
      },
      .package = "nlmixr2est"
    )
    force(code)
    .n
  }

  .lcBundle <- function(x) {
    suppressMessages(nlmixr2est:::rxUiGet.foceiModel(x))
  }

  test_that("a second bundle of the same model reuses the lazy set, with the same models", {
    assign("llik", NULL, envir = nlmixr2est:::.foceiLazySetCache)
    .m1 <- .lcBundle(.lcUi())
    .m2 <- .lcBundle(.lcUi())
    .b1 <- .lcBuilds(.o1 <- .m1$outerLlik)
    .b2 <- .lcBuilds(.o2 <- .m2$outerLlik)
    expect_true(inherits(.o1, "rxode2"))
    expect_equal(.b1, 1L)
    expect_equal(.b2, 0L)
    expect_identical(.o1, .o2)
  })

  test_that("a changed model is not served from the cache", {
    assign("llik", NULL, envir = nlmixr2est:::.foceiLazySetCache)
    .mA <- .lcBundle(.lcUi())
    .oA <- .mA$outerLlik
    .kA <- nlmixr2est:::.foceiLazySetCache[["llik"]]$key
    .mB <- .lcBundle(.lcUi("cl <- exp(tcl + eta.cl) * 0.5"))
    .b <- .lcBuilds(.oB <- .mB$outerLlik)
    expect_equal(.b, 1L)
    expect_false(identical(.kA, nlmixr2est:::.foceiLazySetCache[["llik"]]$key))
    expect_false(identical(rxode2::rxNorm(.oA), rxode2::rxNorm(.oB)))
  })
})
