nmTest({
  # Regression tests for issue #517: the FO/FOI estimation path returned the
  # intermediate (est="none") linearization fit env with an empty control, so
  # .updateParFixed() saw a NULL $control and silently fell back to defaults.

  test_that("nmObjGetControl.default surfaces a raw control binding (issue #517)", {
    # An intermediate fit whose est has no method-specific nmObjGetControl
    # should still return its stored control instead of NULL.
    .e <- new.env(parent = emptyenv())
    assign("est", "none", envir = .e)
    assign("control", foceiControl(), envir = .e)
    .obj <- list(.e)
    class(.obj) <- "none"
    expect_true(inherits(nmObjGetControl(.obj), "foceiControl"))

    # With no control binding at all it must still return NULL.
    .e2 <- new.env(parent = emptyenv())
    assign("est", "none", envir = .e2)
    .obj2 <- list(.e2)
    class(.obj2) <- "none"
    expect_null(nmObjGetControl(.obj2))
  })

  test_that("FO/FOI fits never see a NULL control in .updateParFixed (issue #517)", {
    .seen <- new.env(parent = emptyenv())
    .seen$nullControl <- logical(0)
    trace(
      ".updateParFixed",
      where = asNamespace("nlmixr2est"),
      tracer = bquote({
        .env517 <- .(.seen)
        .env517$nullControl <- c(.env517$nullControl, is.null(.ret$control))
      }),
      print = FALSE
    )
    on.exit(suppressMessages(untrace(".updateParFixed", where = asNamespace("nlmixr2est"))), add = TRUE)

    fitFo <- .nlmixr(one.compartment, theo_sd, est = "fo", control = foControl(print = 0))
    fitFoi <- .nlmixr(one.compartment, theo_sd, est = "foi", control = foiControl(print = 0))

    # .updateParFixed ran on both the intermediate est="none" objects and the
    # final fits; none should have carried a NULL control.
    expect_gt(length(.seen$nullControl), 0L)
    expect_false(any(.seen$nullControl))

    # The final fits resolve their method control and produce a parFixed table.
    expect_true(inherits(fitFo$control, "foControl"))
    expect_true(inherits(fitFoi$control, "foiControl"))
    expect_s3_class(fitFo$parFixed, "data.frame")
    expect_s3_class(fitFoi$parFixed, "data.frame")
  })

  test_that("FO/FOI without posthoc report the FO objective (#1746)", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.3
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    for (.est in c("fo", "foi")) {
      .ctl <- function(posthoc) {
        list(print = 0, maxOuterIterations = 0L, covMethod = "", calcTables = FALSE, posthoc = posthoc)
      }
      .with <- suppressMessages(.nlmixr(one.cmt, theo_sd, .est, control = .ctl(TRUE)))
      .without <- suppressMessages(.nlmixr(one.cmt, theo_sd, .est, control = .ctl(FALSE)))
      # without posthoc the FOCE/FOCEi row was evaluated at eta = 0 and reported
      expect_identical(rownames(.without$objDf), "FO")
      expect_identical(.without$ofvType, "fo")
      expect_equal(.without$objf, .with$objDf["FO", "OBJF"], tolerance = 1e-6)
      # with posthoc the FOCE/FOCEi row at the EBEs stays the reported objective
      expect_identical(nrow(.with$objDf), 2L)
      expect_false(identical(.with$ofvType, "fo"))
    }
  })
})
