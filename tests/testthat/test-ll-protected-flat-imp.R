nmTest({
  # The theta-sensitivity columns (est = "impmap", and the combined eta+theta build) of an ll() row that
  # rxode2's protected arithmetic freezes are zero (#2228): such rows are constants of the objective, so
  # the fit is the one without them.
  .llProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      llsd <- prop.sd * cp
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }

  test_that("impmap: ll() rows at a zero prediction do not move the theta M-step", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .z <- .d$EVID == 0 & .d$TIME == 0
    .d$DV[.z] <- 0
    .d2 <- .d[!.z, ]
    for (.cs in c(FALSE, TRUE)) {
      .fit <- function(dat) {
        suppressMessages(suppressWarnings(nlmixr2(
          .llProp,
          dat,
          "impmap",
          impmapControl(print = 0L, covMethod = "", calcTables = FALSE, combSens = .cs)
        )))
      }
      .f <- .fit(.d)
      .f2 <- .fit(.d2)
      expect_equal(.f$theta, .f2$theta, tolerance = 1e-3, info = paste("combSens =", .cs))
    }
  })
})
