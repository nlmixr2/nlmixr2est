# Subject-level values (rxode2 #1726) on a pooled fit leave the fit unchanged.

nmTest({
  test_that("subject-level values do not change a fit with a peer inner model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .flags <- rxode2::rxModelVars(rxode2::rxode2("d/dt(a) <- -exp(k) * a"))$flags
    skip_if_not("subjConst" %in% names(.flags), "rxode2 lacks subject-level values")
    m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fitWith <- function(on) {
      op <- options(rxode2.subjConst = on)
      on.exit(options(op))
      suppressWarnings(suppressMessages(
        nlmixr2(
          m,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            covMethod = "",
            fast = TRUE,
            calcTables = FALSE,
            maxOuterIterations = 30L,
            rxControl = rxode2::rxControl(cores = 1L)
          )
        )
      ))
    }
    fOn <- fitWith(TRUE)
    # the inner model is a peer of the larger outer-gradient pool model
    expect_identical(.odeSwapInfo()$poolName, "outer")
    fOff <- fitWith(FALSE)
    expect_identical(fOn$objf, fOff$objf)
    expect_identical(fOn$theta, fOff$theta)
    expect_identical(fOn$omega, fOff$omega)
  })
})
