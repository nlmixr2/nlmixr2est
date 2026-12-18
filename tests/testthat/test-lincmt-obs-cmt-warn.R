nmTest({
  # observations on a linCmt() depot/peripheral compartment warn (#2002)
  .oral <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl)
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .iv2 <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tq <- 1
      tv2 <- 3
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      q <- exp(tq)
      v2 <- exp(tv2)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .ode <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl / v * central
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  .multi <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      add.sd2 <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl)
      v <- exp(tv)
      cp <- linCmt()
      cp2 <- 2 * cp
      cp ~ add(add.sd)
      cp2 ~ add(add.sd2)
    })
  }

  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 2, ]
  .obs <- .dat$EVID == 0
  .withCmt <- function(cmt) {
    .d <- .dat
    .d$CMT[.obs] <- cmt
    .d
  }
  .run <- function(ui, data, est = "focei") {
    .preProcessLinCmtObsCmtWarn(rxode2::rxode2(ui), est, data, NULL)
  }

  test_that("depot and peripheral observations warn with their count", {
    .n <- sum(.obs)
    expect_warning(
      .run(.oral, .withCmt(1L)),
      paste0("^", .n, " obs on CMT 'depot' scored as endpoint 'cp'$")
    )
    expect_warning(.run(.oral, .withCmt("depot")), "CMT 'depot'")
    expect_warning(.run(.iv2, .withCmt(2L)), "CMT 'peripheral1'")
    expect_lt(nchar("100000 obs on CMT 'peripheral2' scored as endpoint 'a_long_endpoint_nm2'"), 75)
  })

  test_that("central, blank/zero CMT, simulation and other models are silent", {
    expect_no_warning(.run(.oral, .withCmt(2L)))
    expect_no_warning(.run(.oral, .withCmt("central")))
    expect_no_warning(.run(.oral, .withCmt(0L)))
    expect_no_warning(.run(.oral, .withCmt(NA_integer_)))
    expect_no_warning(.run(.oral, .withCmt(3L)))
    expect_no_warning(.run(.oral, .withCmt(1L), "rxSolve"))
    expect_no_warning(.run(.iv2, .withCmt(1L)))
    expect_no_warning(.run(.ode, .withCmt(1L)))
    expect_no_warning(.run(.multi, .withCmt(1L)))
    expect_no_warning(.run(.multi, .withCmt("cp2")))
  })

  test_that("dose records on the depot are not counted", {
    expect_no_warning(.run(.oral, .dat))
    .d <- .withCmt(1L)
    .d$MDV <- as.integer(!.obs)
    .d$MDV[.obs] <- 1L
    expect_no_warning(.run(.oral, .d))
  })
})
