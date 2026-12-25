nmTest({
  # rxode2 accepts cmt(0) on linCmt() compartments and rxode2lincmt reads the
  # subject's initial amounts (nlmixr2/rxode2#1843, rxode2lincmt#45)
  .linCmtIniCapable <- function() {
    .ok <- tryCatch(
      {
        rxode2::rxode2({
          cl <- 4
          v <- 20
          central(0) <- 2 * v
          cp <- linCmt()
        })
        TRUE
      },
      error = function(e) FALSE
    )
    .ok && "hostIni" %in% names(formals(rxode2lincmt::.linCmtHostSim))
  }

  .iniLin <- function() {
    ini({
      tka <- log(1.2)
      tcl <- log(2.7)
      tv <- log(30)
      tc0 <- log(2)
      eta.cl ~ 0.1
      eta.v ~ 0.05
      eta.c0 ~ 0.1
      add.sd <- 0.3
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      c0 <- exp(tc0 + eta.c0)
      central(0) <- c0 * v
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  .iniOde <- function() {
    ini({
      tka <- log(1.2)
      tcl <- log(2.7)
      tv <- log(30)
      tc0 <- log(2)
      eta.cl ~ 0.1
      eta.v ~ 0.05
      eta.c0 ~ 0.1
      add.sd <- 0.3
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      c0 <- exp(tc0 + eta.c0)
      central(0) <- c0 * v
      d / dt(depot) <- -ka * depot
      d / dt(central) <- ka * depot - cl / v * central
      cp <- central / v
      cp ~ add(add.sd)
    })
  }

  .iniData <- function() {
    .ev <- rxode2::et(amt = 100, cmt = "depot") |>
      rxode2::et(c(0.5, 1, 2, 4, 6, 8, 12, 24)) |>
      rxode2::et(id = 1:20)
    .sim <- rxode2::rxWithSeed(
      42,
      as.data.frame(rxode2::rxSolve(.iniOde, .ev, addDosing = TRUE))
    )
    data.frame(
      id = .sim$id,
      time = .sim$time,
      amt = ifelse(is.na(.sim$amt), 0, .sim$amt),
      evid = .sim$evid,
      cmt = ifelse(.sim$evid == 1, 1L, 2L),
      dv = ifelse(.sim$evid == 1, NA_real_, .sim$sim)
    )
  }

  test_that("FOCEi HdEta emits linCmtB(which1=-11) for an eta in cmt(0) (rxode2#1843)", {
    skip_if_not(.linCmtIniCapable(), "rxode2 / rxode2lincmt without linCmt() cmt(0)")
    s <- rxUiGet.foceiEnv(list(.iniLin()))
    # eta.c0 is ETA_3_; without the chain-rule term this row rendered as 0
    .line <- s$..HdEta[grepl("BY_ETA_3___", s$..HdEta, fixed = TRUE)]
    expect_true(any(grepl("linCmtB(", .line, fixed = TRUE)))
    expect_true(any(grepl("-11", .line, fixed = TRUE)))
    expect_false(any(grepl("^rx__sens_rx_pred__BY_ETA_3___=0$", .line)))
  })

  test_that("FOCEi with an eta in a linCmt() cmt(0) matches the ODE model (rxode2#1843)", {
    skip_on_cran()
    skip_if_not(.linCmtIniCapable(), "rxode2 / rxode2lincmt without linCmt() cmt(0)")
    .d <- .iniData()
    .ctl <- foceiControl(
      maxOuterIterations = 0,
      covMethod = "",
      print = 0,
      calcTables = FALSE
    )
    .fl <- suppressMessages(nlmixr2(.iniLin, .d, "focei", control = .ctl))
    .fo <- suppressMessages(nlmixr2(.iniOde, .d, "focei", control = .ctl))
    expect_lt(abs(.fl$objf - .fo$objf), 1e-3)
    expect_lt(max(abs(as.matrix(.fl$eta[, -1]) - as.matrix(.fo$eta[, -1]))), 1e-3)
    # the augmented outer model has no cmt(0) term, so fast = TRUE declines
    # to the finite-difference gradient
    expect_true(.foceiLinCmtIniModeled(.iniLin()))
    expect_false(.foceiLinCmtIniModeled(.iniOde()))
    .ctlFast <- foceiControl(
      maxOuterIterations = 0,
      covMethod = "",
      print = 0,
      calcTables = FALSE,
      fast = TRUE
    )
    .ff <- suppressMessages(nlmixr2(.iniLin, .d, "focei", control = .ctlFast))
    expect_null(.foceiGradDirect(.ff))
    expect_lt(abs(.ff$objf - .fo$objf), 1e-3)
  })

  test_that("an estimated FOCEi fit with an eta in a linCmt() cmt(0) matches the ODE fit (rxode2#1843)", {
    skip_on_cran()
    skip_if_not(.linCmtIniCapable(), "rxode2 / rxode2lincmt without linCmt() cmt(0)")
    .d <- .iniData()
    # the objective is flat near its optimum, so both fits need tight tolerances to agree (with the inner
    # modes finished tightly, #2110); a list (not an rxControl() object) keeps sigdig scaling the fields it does not name
    .ctl <- foceiControl(
      covMethod = "",
      print = 0,
      calcTables = FALSE,
      sigdig = 9,
      etaDecrementTol = 1e-8,
      rxControl = list(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    )
    .fl <- suppressMessages(nlmixr2(.iniLin, .d, "focei", control = .ctl))
    .fo <- suppressMessages(nlmixr2(.iniOde, .d, "focei", control = .ctl))
    expect_lt(abs(.fl$objf - .fo$objf), 1e-4)
    expect_equal(fixef(.fl), fixef(.fo), tolerance = 1e-3)
  })
})
