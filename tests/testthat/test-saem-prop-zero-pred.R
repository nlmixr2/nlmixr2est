nmTest({
  # a pre-dose observation has a prediction of exactly 0 at every eta, so a
  # proportional-only residual variance is 0 there
  .mod <- function() {
    ini({
      tcl <- log(4)
      eta.cl ~ 0.09
      prop.sd <- 0.1
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- 70
      linCmt() ~ prop(prop.sd)
    })
  }
  .testSeed(42)
  .times <- c(1.5, 2, 4, 8, 12, 24)
  .d <- do.call(
    rbind,
    lapply(1:8, function(i) {
      .eta <- rnorm(1, 0, 0.3)
      .f <- 320 / 70 * exp(-exp(log(4) + .eta) / 70 * (.times - 1))
      rbind(
        data.frame(ID = i, TIME = 0, DV = 0.1 * i, AMT = 0, EVID = 0),
        data.frame(ID = i, TIME = 1, DV = NA_real_, AMT = 320, EVID = 1),
        data.frame(ID = i, TIME = .times, DV = .f * (1 + rnorm(length(.times), 0, 0.1)), AMT = 0, EVID = 0)
      )
    })
  )
  .pre <- .d$EVID == 0 & .d$TIME == 0
  .fit <- function(d, propZero) {
    suppressMessages(nlmixr2(
      .mod,
      d,
      est = "saem",
      control = saemControl(nBurn = 40, nEm = 40, seed = 1, print = 0L, calcTables = FALSE, propZero = propZero)
    ))
  }
  # -2LL drop from zeroing the pre-dose DVs: each such row adds (DV/sd)^2
  .zeroDrop <- function(f) {
    .s <- f$saem
    .cfg <- attr(.s, "saem.cfg")
    .evt <- .cfg$evt
    .p <- .evt[.evt[, "EVID"] == 0, "TIME"] == 0
    expect_equal(sum(.p), 8L)
    .y0 <- .cfg$y[.p]
    expect_equal(unname(sort(.y0)), 0.1 * (1:8))
    .got <- suppressMessages(calc.2LL(.s, nnodes.gq = 3, nsd.gq = 1.6, f$phiM))
    expect_true(is.finite(.got))
    .cfg$y[.p] <- 0
    attr(.s, "saem.cfg") <- .cfg
    list(drop = .got - suppressMessages(calc.2LL(.s, nnodes.gq = 3, nsd.gq = 1.6, f$phiM)), y0 = .y0)
  }

  test_that("saem takes a zero residual variance as 1, as FOCEi does (#1625)", {
    .f <- .fit(.d, "focei")
    expect_equal(attr(.f$saem, "saem.cfg")$propZero, 0L)
    expect_true(is.finite(.f$objf))
    expect_true(is.finite(.f$parFixedDf["prop.sd", "SE"]))
    # the -2LL scores those rows with SD 1, as FOCEi's r = 1
    .z <- .zeroDrop(.f)
    expect_equal(.z$drop, sum(.z$y0^2), tolerance = 1e-8)
    # their variance holds no parameter, so their DV cannot move the estimates
    .d2 <- .d
    .d2$DV[.pre] <- 50 * .d2$DV[.pre]
    .f2 <- .fit(.d2, "focei")
    expect_equal(.f2$theta, .f$theta, tolerance = 1e-6)
    expect_equal(.f2$omega, .f$omega, tolerance = 1e-6)
  })

  test_that("saemControl(propZero = 'legacy') keeps the legacy zero-prediction rule (#1625)", {
    .f <- .fit(.d, "legacy")
    expect_equal(attr(.f$saem, "saem.cfg")$propZero, 1L)
    expect_true(is.finite(.f$objf))
    expect_true(is.finite(.f$parFixedDf["prop.sd", "SE"]))
    # a zero prediction is taken as 1, so those rows have SD prop.sd
    .z <- .zeroDrop(.f)
    expect_equal(.z$drop, sum((.z$y0 / .f$saem$resMat[1, 2])^2), tolerance = 1e-8)
    .d2 <- .d
    .d2$DV[.pre] <- 50 * .d2$DV[.pre]
    .f2 <- .fit(.d2, "legacy")
    expect_false(isTRUE(all.equal(.f2$theta[["prop.sd"]], .f$theta[["prop.sd"]], tolerance = 1e-3)))
  })
})

test_that("saemControl(propZero=) takes 'focei' or 'legacy'", {
  expect_equal(saemControl()$propZero, "focei")
  expect_equal(saemControl(propZero = "legacy")$propZero, "legacy")
  expect_error(saemControl(propZero = "zero"))
})

test_that(".saemResidSd follows the kernel's zero rule", {
  .f <- c(0, 2)
  expect_equal(as.vector(.saemResidSd(.f, 0, 0.1, propZero = 0L)), c(1, 0.2))
  expect_equal(attr(.saemResidSd(.f, 0, 0.1, propZero = 0L), "zero"), c(TRUE, FALSE))
  expect_equal(as.vector(.saemResidSd(.f, 0, 0.1, propZero = 1L)), c(0.1, 0.2))
  expect_equal(as.vector(.saemResidSd(.f, 0.5, 0.1, propZero = 0L)), c(0.5, 0.7))
  expect_equal(as.vector(.saemResidSd(.f, 0.5, 0.1, propZero = 1L)), c(0.6, 0.7))
  # a tiny SD is floored at FOCEi's variance floor
  expect_equal(as.vector(.saemResidSd(1e-30, 0, 1, propZero = 0L)), sqrt(.foceiRFloor))
  expect_equal(.saemPropZero(list()), 1L)
  expect_equal(.saemPropZero(list(propZero = 0L)), 0L)
})
