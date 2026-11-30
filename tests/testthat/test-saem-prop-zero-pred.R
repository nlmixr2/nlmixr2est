nmTest({
  test_that("saem -2LL and FIM are finite for prop() error at a zero prediction (#1625)", {
    # a pre-dose observation has a prediction of exactly 0 at every eta, so a
    # proportional-only residual SD is 0 there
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
    .f <- suppressMessages(nlmixr2(
      .mod,
      .d,
      est = "saem",
      control = saemControl(nBurn = 40, nEm = 40, seed = 1, print = 0L, calcTables = FALSE)
    ))
    .got <- suppressMessages(calc.2LL(.f$saem, nnodes.gq = 3, nsd.gq = 1.6, .f$phiM))
    expect_true(is.finite(.got))
    expect_true(is.finite(.f$objf))
    # the linearized FIM's residual block was NaN at the zero-SD rows
    expect_true(is.finite(.f$parFixedDf["prop.sd", "SE"]))

    # as in the kernel (handleF()), a zero prediction is taken as 1, so those rows
    # have SD prop.sd whatever the eta: zeroing their DV removes sum((DV/sd)^2)
    .s <- .f$saem
    .cfg <- attr(.s, "saem.cfg")
    .evt <- .cfg$evt
    .pre <- .evt[.evt[, "EVID"] == 0, "TIME"] == 0
    expect_equal(sum(.pre), 8L)
    .y0 <- .cfg$y[.pre]
    expect_equal(unname(sort(.y0)), 0.1 * (1:8))
    .cfg$y[.pre] <- 0
    attr(.s, "saem.cfg") <- .cfg
    .got0 <- suppressMessages(calc.2LL(.s, nnodes.gq = 3, nsd.gq = 1.6, .f$phiM))
    expect_equal(.got - .got0, sum((.y0 / .s$resMat[1, 2])^2), tolerance = 1e-8)
  })
})
