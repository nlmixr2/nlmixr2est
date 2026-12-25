nmTest({
  test_that("foceiControl(stateTrim=) is passed to rxControl(stateTrim=) with a warning", {
    expect_warning(.ctl <- foceiControl(stateTrim = 50), "'stateTrim' is deprecated")
    expect_equal(.ctl$rxControl$stateTrim, 50)
    expect_null(.ctl[["stateTrim"]])
    # the tolerances are still those of sigdig
    expect_equal(.ctl$rxControl$rtol, foceiControl()$rxControl$rtol)
    # rebuilt and deparsed without the deprecated name
    expect_no_warning(.again <- do.call(foceiControl, .ctl))
    expect_equal(.again$rxControl$stateTrim, 50)
    expect_no_warning(.dep <- eval(rxode2::rxUiDeparse(.ctl, "x")))
    expect_equal(.dep$rxControl$stateTrim, 50)
    # the other methods of the family
    expect_warning(.ctl <- agqControl(stateTrim = c(0, 50)), "'stateTrim' is deprecated")
    expect_equal(.ctl$rxControl$stateTrim, c(0, 50))
  })

  test_that("a control saved with the old default, or two different bounds", {
    expect_no_warning(.ctl <- foceiControl(stateTrim = Inf))
    expect_equal(.ctl, foceiControl())
    .rx <- rxode2::rxControl(stateTrim = 20)
    expect_error(suppressWarnings(foceiControl(stateTrim = 50, rxControl = .rx)), "differs from")
    expect_warning(foceiControl(stateTrim = 20, rxControl = .rx), "is deprecated")
  })

  test_that("the bound reaches the solve of the fit", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .objf <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, maxOuterIterations = 0L, covMethod = "", calcTables = FALSE, ...)
      )))$objf
    }
    .free <- .objf()
    .trim <- .objf(stateTrim = 100)
    expect_gt(abs(.trim - .free), 1)
    expect_equal(.trim, .objf(rxControl = list(stateTrim = 100, maxsteps = 500000L)))
  })
})
