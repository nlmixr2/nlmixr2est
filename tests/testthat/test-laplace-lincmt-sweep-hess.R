# The inner Hessian of a default Laplace fit of a linCmt() model from rxode2lincmt's costate sweep, with and without
# estimated f(), alag(), rate() and dur(): against the same model written as ODEs, whose second-order model is exact.
nmTest({
  .sweepOk <- function() isTRUE(.foceiLinCmtAdjOk()) && isTRUE(unname(.rxode2Optional()["linCmtAdjSetThread"]))

  .fit <- function(model, data, cores = 1L, ...) {
    suppressMessages(nlmixr2(
      model,
      data,
      "laplace",
      laplaceControl(
        print = 0L,
        maxOuterIterations = 0L,
        covMethod = "",
        calcTables = FALSE,
        epsilon = 1e-8,
        rxControl = rxode2::rxControl(rtol = 1e-11, atol = 1e-11, cores = cores),
        ...
      )
    ))
  }

  test_that("linCmt() with estimated dose parameters has the inner Hessian of the ODE model", {
    skip_on_cran()
    skip_if_not(.sweepOk() && .rxFoceiLinCmtDoseLanes(), "rxode2 or rxode2lincmt without the sweep of one solve")
    .case <- list(
      list(TRUE, character(0), 0),
      list(TRUE, "alag", 0),
      list(TRUE, "f", 0),
      list(FALSE, "f", 30),
      list(FALSE, "rate", -1),
      list(FALSE, "dur", -2),
      list(FALSE, c("dur", "alag"), -2)
    )
    for (.x in .case) {
      .d <- .lcDoseData(.x[[1]], .x[[2]], .x[[3]])
      .lab <- paste(c(if (.x[[1]]) "oral" else "iv", .x[[2]]), collapse = " ")
      # by direction a lag has no derivative beside a log-density, which reads DV at the landing: the ODE form
      .ode <- .rxFoceiLinCmtDoseDirs() && "alag" %in% .x[[2]]
      expect_warning(.a <- .fit(.lcDoseModel(TRUE, .x[[1]], .x[[2]]), .d), if (.ode) "solved as ODEs" else NA)
      .b <- .fit(.lcDoseModel(FALSE, .x[[1]], .x[[2]]), .d)
      if (!.ode) {
        # every subject from the sweep, none from differences
        expect_gte(.a$env$nEtaHessLinCmt, 5L)
      }
      expect_equal(.a$objDf$OBJF, .b$objDf$OBJF, tolerance = 1e-7, label = .lab)
      expect_equal(.a$env$phiH, .b$env$phiH, tolerance = 1e-5, label = .lab)
    }
  })

  test_that("a dose parameter without an eta, `fast = TRUE` and threads", {
    skip_on_cran()
    skip_if_not(.sweepOk() && .rxFoceiLinCmtDoseLanes(), "rxode2 or rxode2lincmt without the sweep of one solve")
    .d <- .lcDoseData(TRUE, "alag")
    .a <- .fit(.lcDoseModel(TRUE, TRUE, "alag", eta = FALSE), .d)
    expect_equal(.a$objDf$OBJF, .fit(.lcDoseModel(FALSE, TRUE, "alag", eta = FALSE), .d)$objDf$OBJF, tolerance = 1e-7)
    .d <- .lcDoseData(FALSE, "dur", -2)
    .m <- .lcDoseModel(TRUE, FALSE, "dur")
    .a <- .fit(.m, .d)
    expect_identical(.fit(.m, .d, cores = 2L)$objDf$OBJF, .a$objDf$OBJF)
    # (the linCmt() form has no analytic gradient for dur(): `fast` is turned off, or the model is solved as ODEs)
    expect_equal(suppressWarnings(.fit(.m, .d, fast = TRUE))$objDf$OBJF, .a$objDf$OBJF, tolerance = 1e-7)
  })

  test_that("what the sweep does not serve keeps the finite difference and says so", {
    skip_on_cran()
    skip_if_not(.sweepOk(), "rxode2 or rxode2lincmt without the sweep of one solve")
    .ui <- function(...) rxode2::rxUiDecompress(rxode2::rxode2(.lcDoseModel(...)))
    .d <- .lcDoseData(FALSE, "dur", -2)
    expect_null(.foceiLinCmtInnerHessWhy(.ui(TRUE, FALSE, "dur"), .d))
    .d$SS <- ifelse(.d$EVID == 1 & .d$TIME == 0, 1, 0)
    .d$II <- 12 * .d$SS
    expect_match(.foceiLinCmtInnerHessWhy(.ui(TRUE, FALSE, "dur"), .d), "steady-state doses")
    expect_match(.foceiLinCmtInnerHessWhy(.ui(FALSE, FALSE, "dur"), .d), "linCmt()", fixed = TRUE)
  })
})
