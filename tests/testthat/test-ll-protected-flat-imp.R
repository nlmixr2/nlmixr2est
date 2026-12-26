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
      .lhs <- character(0)
      .fit <- function(dat) {
        .orig <- .nlmixr2estRxode2
        local_mocked_bindings(.nlmixr2estRxode2 = function(model, ...) {
          .m <- .orig(model, ...)
          .lhs <<- c(.lhs, rxode2::rxModelVars(.m)$lhs)
          .m
        })
        .ctl <- impmapControl(print = 0L, covMethod = "", calcTables = FALSE, combSens = .cs)
        .ui <- rxode2::.copyUi(rxode2::rxode2(.llProp))
        assign("control", .ctl, envir = .ui)
        unlink(.ui$foceiModelCache)
        suppressMessages(suppressWarnings(nlmixr2(.llProp, dat, "impmap", .ctl)))
      }
      .f <- .fit(.d)
      .info <- paste("combSens =", .cs)
      # the non-mu thetas (tka, prop.sd) have guarded sensitivity columns
      expect_true(all(c("rx_llflat_THETA_1__", "rx_llflat_THETA_4__") %in% .lhs), info = .info)
      .f2 <- .fit(.d2)
      # and the M-step moves them
      expect_false(
        isTRUE(all.equal(unname(.f2$theta[c("tka", "prop.sd")]), c(0.45, 0.2), tolerance = 1e-3)),
        info = .info
      )
      expect_equal(.f$theta, .f2$theta, tolerance = 1e-3, info = .info)
    }
  })
})
