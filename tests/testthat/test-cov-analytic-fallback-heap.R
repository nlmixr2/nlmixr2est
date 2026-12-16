# covMethod = "analytic" declined (proportional error near a zero prediction) falls
# back to the finite-difference covariance.  Without the augmented solves'
# event-sensitivity shape put back, that fallback overran the solver's scratch
# buffers and aborted the R process with "free(): invalid next size".  Run in a
# subprocess so a crash fails the test instead of killing the test session.

nmTest({
  test_that("analytic covariance declining to the FD covariance does not corrupt the heap", {
    skip_on_cran()
    skip_if_not_installed("callr")

    .run <- function(covMethod) {
      callr::r(
        function(covMethod) {
          suppressPackageStartupMessages(library(nlmixr2est))
          .d <- nlmixr2data::theo_sd
          .d <- .d[.d$ID %in% unique(.d$ID)[1:4], ]
          .m <- function() {
            ini({
              tka <- 0.45
              tcl <- 1
              tv <- 3.45
              eta.ka ~ 0.6
              eta.cl ~ 0.3
              eta.v ~ 0.1
              prop.sd <- 0.2
            })
            model({
              ka <- exp(tka + eta.ka)
              cl <- exp(tcl + eta.cl)
              v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot
              d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v
              cp ~ prop(prop.sd)
            })
          }
          .f <- suppressMessages(nlmixr2(
            .m,
            .d,
            est = "focei",
            control = foceiControl(
              print = 0L,
              fast = TRUE,
              covMethod = covMethod,
              maxOuterIterations = 0L,
              calcTables = FALSE
            )
          ))
          .f$cov
        },
        args = list(covMethod = covMethod)
      )
    }

    .an <- .run("analytic")
    .rs <- .run("r,s")
    expect_true(is.matrix(.an))
    expect_equal(.an, .rs, tolerance = 1e-6)
  })
})
