nmTest({
  # the published FOCEi objective of an importance-sampling fit is evaluated with the fit's own rxControl():
  # nocb by control and by a nocb() line in the model are the same fit
  .dat <- nlmixr2data::theo_sd
  .dat$CVX <- 1 + 0.3 * sin(3 * seq_along(.dat$TIME))
  .line <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
    })
    model({
      nocb(CVX)
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * CVX
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .plain <- .line
  body(.plain)[[3]][[2]] <- body(.plain)[[3]][[2]][-2]
  .fit <- function(mod, est, ctl, interp) {
    .nlmixr(
      mod,
      .dat,
      est,
      ctl(
        print = 0L,
        nIter = 3L,
        covMethod = "",
        calcTables = FALSE,
        rxControl = rxode2::rxControl(covsInterpolation = interp)
      )
    )
  }

  test_that("est = 'imp' and 'impmap' publish the objective of the solve they estimated with", {
    for (.e in list(list("imp", impControl), list("impmap", impmapControl))) {
      .a <- .fit(.plain, .e[[1]], .e[[2]], "nocb")
      .b <- .fit(.line, .e[[1]], .e[[2]], "locf")
      expect_equal(.a$theta, .b$theta, tolerance = 1e-8, label = .e[[1]])
      expect_equal(.a$objf, .b$objf, tolerance = 1e-6, label = .e[[1]])
    }
  })

  test_that("setOfv(fit, 'imp') uses the fit's solve", {
    .ctl <- function(interp) {
      foceiControl(
        print = 0L,
        maxOuterIterations = 0L,
        covMethod = "",
        calcTables = FALSE,
        rxControl = rxode2::rxControl(covsInterpolation = interp)
      )
    }
    .a <- .nlmixr(.plain, .dat, "focei", .ctl("nocb"))
    .b <- .nlmixr(.line, .dat, "focei", .ctl("locf"))
    setOfv(.a, "imp")
    setOfv(.b, "imp")
    expect_equal(.a$objDf["IMP", "OBJF"], .b$objDf["IMP", "OBJF"], tolerance = 1e-5)
  })
})
