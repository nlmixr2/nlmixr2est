nmTest({
  test_that("a model kept in the session is loaded again before it is solved", {
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    fit <- function() {
      suppressMessages(suppressWarnings(nlmixr2(
        one,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(fast = TRUE, print = 0, covMethod = "", calcTables = FALSE, maxOuterIterations = 1L)
      )))
    }
    first <- fit()
    # without the stored bundle it is built again; the augmented model is then the one kept in the session, whose
    # dll the start of this estimation unloaded (R crashed here)
    unlink(list.files(rxode2::rxTempDir(), "^focei-.*[.]rds$", full.names = TRUE))
    expect_equal(fit()$objective, first$objective)
  })

  test_that("a model that cannot be loaded stops instead of being bound", {
    .m <- structure(list(), class = "rxode2")
    .n <- 0L
    testthat::local_mocked_bindings(
      rxLoad = function(obj) {
        .n <<- .n + 1L
        .n < 2L
      },
      .package = "rxode2"
    )
    expect_no_error(.nlmixr2estLoadModels(list(a = .m, b = NULL, c = "text")))
    expect_equal(.n, 1L)
    expect_error(.nlmixr2estLoadModels(list(.m)), "could not be loaded")
  })
})
