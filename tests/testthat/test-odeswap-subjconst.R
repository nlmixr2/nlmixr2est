# Subject-level model values (rxode2 #1726) for the pooled peers: a fit whose
# inner model is a peer of a larger pool model caches its parameter-only
# statements, and the fit is identical to one that computes every statement per
# call (options(rxode2.subjConst = FALSE)).

nmTest({
  test_that("peer models use the subject-level values without changing the fit", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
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
            calcTables = FALSE,
            maxOuterIterations = 30L,
            rxControl = rxode2::rxControl(cores = 1L)
          )
        )
      ))
    }
    fOn <- fitWith(TRUE)
    fOff <- fitWith(FALSE)
    # the inner model is a peer of a larger pool model here
    expect_false(identical(fOn$env$odeSwapInfo$poolName, "inner"))
    expect_identical(fOn$objf, fOff$objf)
    expect_identical(fOn$theta, fOff$theta)
    expect_identical(fOn$omega, fOff$omega)
  })
})
