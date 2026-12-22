test_that("saem defines a lag()ged calculated variable without a tte() endpoint (#2296)", {
  skip_on_cran()
  .m <- function() {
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
      d/dt(central) <- ka * depot - cl / v * central
      c0 <- central / v
      cp <- c0 + 0.5 * lag0(c0)
      cp ~ add(add.sd)
    })
  }
  .f <- suppressMessages(nlmixr2(
    .m,
    nlmixr2data::theo_sd,
    est = "saem",
    control = saemControl(print = 0, nEm = 20, nBurn = 20)
  ))
  expect_true(is.finite(.f$objf))
})
