nmTest({
  # The censored DV imputed for the residual tables is drawn with the residual
  # sd, from tableControl(seed=)'s threefry seeds (#1937)
  test_that("censored table DV is drawn with the residual sd, from threefry seeds", {
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- fix(1)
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
    # every observation censored below a bound far above it: the imputed DV is
    # then N(IPRED, add.sd^2)
    .d <- nlmixr2data::theo_sd
    .d$CENS <- 0
    .w <- .d$EVID == 0
    .d$CENS[.w] <- 1
    .d$DV[.w] <- 1000
    .rxSeed <- rxode2::rxGetSeed()
    withr::defer(rxode2::rxSetSeed(.rxSeed))
    rxode2::rxSetSeed(-1)
    for (.sd in c(0.1, 10)) {
      .mod <- suppressMessages(rxode2::ini(.m, add.sd = fix(.sd)))
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "focei",
        foceiControl(print = 0, maxOuterIterations = 0, calcTables = FALSE)
      )))
      withr::local_seed(1)
      .t <- as.data.frame(suppressMessages(addTable(.fit)))
      expect_equal(sum(.t$CENS != 0), sum(.w))
      .res <- .t$DV - .t$IPRED
      expect_equal(sd(.res), .sd, tolerance = 0.2)
      # the same table under another R seed
      set.seed(2)
      expect_equal(as.data.frame(suppressMessages(addTable(.fit)))$DV, .t$DV)
      # and another table seed draws other values
      .t2 <- as.data.frame(suppressMessages(addTable(.fit, table = tableControl(seed = 1010))))
      expect_false(isTRUE(all.equal(.t2$DV, .t$DV)))
    }
  })
})
