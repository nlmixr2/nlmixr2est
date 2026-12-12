nmTest({
  # A second-order model wider than the solve pool is walked through a private lhs
  # buffer; lag0() of an lhs (ar() residual) must read that walk's previous record,
  # not a stale ind->lhs.  linCmt() models reach this path (ODE models did not).
  .hess2LagMod <- function(lin) {
    .txt <- sprintf(
      "function() {
      ini({ tcl <- log(2); tv <- log(20); eta.cl ~ 0.09; eta.v ~ 0.04; add.sd <- 0.3; rho <- 0.5 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        %s
        cp ~ add(add.sd) + ar(rho)
      }) }",
      if (lin) "cp <- linCmt()" else "d/dt(A1) <- -cl/v*A1; cp <- A1/v"
    )
    eval(parse(text = .txt))
  }

  test_that("conditional det Hessian with ar(): linCmt() matches the ODE model", {
    skip_on_cran()
    .ids <- 1:8
    .obs <- c(0.37, 0.9, 1.6, 2.7, 4.3, 6.1, 9.2, 14.1, 21.3)
    .d <- do.call(
      rbind,
      lapply(.ids, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, EVID = 1, AMT = 100, CMT = 1, DV = 0),
          data.frame(ID = i, TIME = .obs, EVID = 0, AMT = 0, CMT = 1, DV = 0)
        )
      })
    )
    rxode2::rxWithSeed(3, {
      .o <- .d$EVID == 0
      .d$DV[.o] <- 4 * exp(-0.15 * .d$TIME[.o]) * exp(rxode2::rxnorm(0, 0.15, sum(.o)))
    })
    .tight <- rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10, cores = 1L)
    .fit <- function(lin) {
      suppressWarnings(suppressMessages(nlmixr2(
        .hess2LagMod(lin),
        .d,
        "focei",
        control = foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          fast = TRUE,
          detHessian = "conditional",
          rxControl = .tight
        )
      )))$objf
    }
    expect_equal(.fit(TRUE), .fit(FALSE), tolerance = 1e-5)
  })
})
