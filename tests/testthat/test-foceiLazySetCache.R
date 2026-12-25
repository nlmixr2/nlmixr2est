# The lazy sets (log-likelihood and plain) are kept across bundles of the same model (a refit rebuilds the ui and its
# bundle, and the set is the same), and are never served to another model.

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

  # the number of times the Llik (or plain) set is built while `code` runs
  .lcBuilds <- function(code, plain = FALSE) {
    .n <- 0L
    .llik <- .foceiLlikSet
    .plain <- .foceiPlainSet
    testthat::local_mocked_bindings(
      .foceiLlikSet = function(...) {
        if (!plain) {
          .n <<- .n + 1L
        }
        .llik(...)
      },
      .foceiPlainSet = function(...) {
        if (plain) {
          .n <<- .n + 1L
        }
        .plain(...)
      },
      .package = "nlmixr2est"
    )
    force(code)
    .n
  }

  .lcBundle <- function(x) {
    suppressMessages(rxUiGet.foceiModel(x))
  }

  test_that("a second bundle of the same model reuses the lazy set, with the same models", {
    assign("llik", NULL, envir = .foceiLazySetCache)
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
    assign("llik", NULL, envir = .foceiLazySetCache)
    .mA <- .lcBundle(.lcUi())
    .oA <- .mA$outerLlik
    .kA <- .foceiLazySetCache[["llik"]]$key
    .mB <- .lcBundle(.lcUi("cl <- exp(tcl + eta.cl) * 0.5"))
    .b <- .lcBuilds(.oB <- .mB$outerLlik)
    expect_equal(.b, 1L)
    expect_false(identical(.kA, .foceiLazySetCache[["llik"]]$key))
    expect_false(identical(rxode2::rxNorm(.oA), rxode2::rxNorm(.oB)))
  })

  test_that("the plain set is reused for the same model only", {
    assign("plain", NULL, envir = .foceiLazySetCache)
    .m1 <- .lcBundle(.lcUi())
    .m2 <- .lcBundle(.lcUi())
    .mB <- .lcBundle(.lcUi("cl <- exp(tcl + eta.cl) * 0.5"))
    expect_equal(.lcBuilds(.o1 <- .m1$predOnly, plain = TRUE), 1L)
    expect_equal(.lcBuilds(.o2 <- .m2$predOnly, plain = TRUE), 0L)
    expect_equal(.lcBuilds(.oB <- .mB$predOnly, plain = TRUE), 1L)
    expect_identical(.o1, .o2)
    expect_false(identical(rxode2::rxNorm(.o1), rxode2::rxNorm(.oB)))
  })

  test_that("the set of a SAEM phi1 build, which has no outer model, is not served to a FOCEi bundle", {
    assign("llik", NULL, envir = .foceiLazySetCache)
    .saem <- .lcUi()
    .ctl <- foceiControl(fast = TRUE)
    .ctl$saemPhi1Hessian <- TRUE
    assign("control", .ctl, envir = .saem[[1]])
    # as rxUiGet.saemPhi1Inner() does: `ui$focei`, then the second-order model
    .mS <- suppressMessages(rxUiGet.focei(.saem))
    expect_true(inherits(.mS$innerHess2Llik, "rxode2"))
    expect_null(.mS$outerLlik)
    .m <- .lcBundle(.lcUi())
    expect_true(inherits(.m$outerLlik, "rxode2"))
  })

  test_that("a set whose outer build failed is built again", {
    assign("llik", NULL, envir = .foceiLazySetCache)
    local({
      testthat::local_mocked_bindings(rxUiGet.foceiOuter = function(...) stop("boom"), .package = "nlmixr2est")
      .m1 <- .lcBundle(.lcUi())
      expect_null(.m1$outerLlik)
    })
    .m2 <- .lcBundle(.lcUi())
    expect_true(inherits(.m2$outerLlik, "rxode2"))
  })

  test_that("a fit given a kept set has the objective, gradient and tables of a fresh build", {
    skip_on_cran()
    # the tables ask for the plain set
    .dat <- nlmixr2data::theo_sd
    .mod <- function() {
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
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dnorm()
      })
    }
    .fit <- function(mod, data, sigdig = 4) {
      suppressMessages(suppressWarnings(nlmixr2(
        mod,
        data,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = TRUE,
          fast = TRUE,
          outerOpt = "nlminb",
          sigdig = sigdig,
          maxOuterIterations = 0L
        )
      )))
    }
    .mod2 <- suppressMessages(rxode2::ini(rxode2::rxode2(.mod), tcl = 0.8, eta.cl = 0.2))
    .dat2 <- .dat
    .dat2$DV <- .dat2$DV * 1.2
    .cases <- list(
      data = list(.mod, .dat2),
      ini = list(.mod2, .dat),
      control = list(.mod, .dat, 6)
    )
    for (.n in names(.cases)) {
      assign("plain", NULL, envir = .foceiLazySetCache)
      .fit(.mod, .dat)
      expect_false(is.null(.foceiLazySetCache[["plain"]]), info = .n)
      expect_equal(.lcBuilds(.served <- do.call(.fit, .cases[[.n]]), plain = TRUE), 0L, info = .n)
      assign("plain", NULL, envir = .foceiLazySetCache)
      expect_equal(.lcBuilds(.fresh <- do.call(.fit, .cases[[.n]]), plain = TRUE), 1L, info = .n)
      expect_true(.served$env$nAnalyticGradDirect > 0, info = .n)
      expect_equal(.served$objective, .fresh$objective, info = .n)
      expect_equal(.served$IPRED, .fresh$IPRED, info = .n)
      expect_equal(.served$PRED, .fresh$PRED, info = .n)
      expect_equal(.foceiGradDirect(.served), .foceiGradDirect(.fresh), info = .n)
    }
  })
})
