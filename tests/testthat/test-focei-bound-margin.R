nmTest({
  test_that("focei estimates that end at a bound stay inside it, and the fit can be fitted again", {
    skip_on_cran()
    .ctl <- foceiControl(print = 0L, covMethod = "", calcTables = FALSE)
    .fit <- function(model) suppressMessages(suppressWarnings(nlmixr2(model, nlmixr2data::theo_sd, "focei", .ctl)))
    .inside <- function(fit) {
      .ini <- fit$ui$iniDf[!is.na(fit$ui$iniDf$ntheta), ]
      expect_true(all(.ini$est >= .ini$lower & .ini$est <= .ini$upper))
    }
    # the margin once had the wrong sign for an upper bound below 1 and a lower bound below -1
    .upper <- function() {
      ini({
        tka <- 0.4
        tcl <- c(-1, 0.9, 0.95)
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    # close bounds: the margin is small enough that the estimate still counts as at its bound
    .f <- .fit(rxode2::ini(rxode2::rxode2(.upper), tcl <- c(0.945, 0.947, 0.95)))
    .inside(.f)
    expect_true(any(grepl("estimate at its bound: \"tcl\"", .f$runInfo, fixed = TRUE)))

    .f <- .fit(.upper)
    expect_equal(.f$theta[["tcl"]], 0.95, tolerance = 1e-4)
    .inside(.f)
    .f <- .fit(.f)
    expect_equal(.f$theta[["tcl"]], 0.95, tolerance = 1e-4)
    .inside(.f)

    .lower <- function() {
      ini({
        tka <- 0.4
        tcl <- 1
        tvi <- c(-3.4, -3.3, 0)
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(-tvi)
        linCmt() ~ add(add.sd)
      })
    }
    .f <- .fit(.lower)
    expect_equal(.f$theta[["tvi"]], -3.4, tolerance = 1e-4)
    .inside(.f)
  })
})
