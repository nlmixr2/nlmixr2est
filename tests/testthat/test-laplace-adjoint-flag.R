nmTest({
  # An eta in a modeled bioavailability (f()) or lag (alag()) of a bolus on the Laplace adjoint gradient (#1891):
  # rxode2 forms the second-order dose jump of the contracted states, and an rxode2 that keeps those copies out of the
  # inner Hessian model's second-order states (`sens2DoseCopy`) lets the fit stay on the adjoint.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if(is.null(.nmRxFun(".rxAdjointDoseContracted")), "this rxode2 has no second-order dose jump")
    skip_if_not(.foceiAdjointDoseCaps()[["sens2DoseCopy"]], "this rxode2 doses the contracted copies into peers")
  }
  .mod <- function(lag, f) {
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- 2
        tlag <- -2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag + LAG)
        f(depot) <- 1 / (1 + exp(-(tf + FETA)))
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    body(.m) <- eval(substitute(substitute(b, list(LAG = lag, FETA = f)), list(b = body(.m))))
    .m
  }
  .ctl <- function(adj, eventSens = "jump") {
    laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = "none",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      eventSens = eventSens,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    )
  }
  .fitMsg <- function(mod, dat, adj, eventSens = "jump") {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "laplace", .ctl(adj, eventSens))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = grep("adjointGrad:", .msg, value = TRUE, fixed = TRUE))
  }
  # the adjoint fit stays on the adjoint and its gradient (with `par`'s entry moving) is the forward one
  .expectAdj <- function(mod, dat, par) {
    .f0 <- .fitMsg(mod, dat, FALSE)$fit
    .r <- .fitMsg(mod, dat, TRUE)
    expect_length(.r$msg, 0L)
    .th <- .f0$theta * 1.02
    .om <- .f0$omega * 1.1
    .fwd <- nlmixr2ObjGrad(.f0, theta = .th, omega = .om)
    .adj <- nlmixr2ObjGrad(.r$fit, theta = .th, omega = .om)
    expect_gt(attr(.adj, "nAdjSeeded"), 0L)
    expect_equal(attr(.fwd, "nAdjSeeded"), 0L)
    expect_gt(attr(.fwd, "nAnalyticGradDirect"), 0L)
    expect_gt(abs(.adj$gradient[[par]]), 1e-4)
    expect_equal(.adj$gradient, .fwd$gradient[names(.adj$gradient)], tolerance = 1e-6)
    expect_equal(.adj$objective, .fwd$objective, tolerance = 1e-6)
  }
  .d <- nlmixr2data::theo_sd

  test_that("an eta in a modeled bioavailability: the Laplace adjoint gradient is the forward one", {
    .skipAdj()
    .expectAdj(.mod(0, quote(eta.v)), .d, "tf")
  })

  test_that("an eta in a modeled lag: the Laplace adjoint gradient is the forward one", {
    .skipAdj()
    .expectAdj(.mod(quote(eta.cl), 0), .d, "tlag")
  })

  test_that("etas in the bioavailability and the lag together", {
    .skipAdj()
    .expectAdj(.mod(quote(eta.cl), quote(eta.v)), .d, "tf")
  })

  # the theophylline doses as fixed-rate infusions (2 hours) into the depot
  .dInf <- local({
    .x <- nlmixr2data::theo_sd
    .x$RATE <- ifelse(.x$EVID != 0, .x$AMT / 2, 0)
    .x
  })

  test_that("an eta in the lag of a fixed-rate infusion with a modeled F keeps the forward gradient and says why", {
    .skipAdj()
    .r <- .fitMsg(.mod(quote(eta.cl), 0), .dInf, TRUE)
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "lag of an infusion together with a modeled F", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
  })

  test_that("an eta in f() with steady-state doses keeps the forward gradient and says why", {
    .skipAdj()
    .ss <- nlmixr2data::theo_sd
    .ss$II <- ifelse(.ss$EVID != 0, 24, 0)
    .ss$SS <- ifelse(.ss$EVID != 0, 1L, 0L)
    .r <- .fitMsg(.mod(0, quote(eta.v)), .ss, TRUE)
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "an eta in a dosing modifier with steady-state doses", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
  })

  # the inner models ignore the copies' records only with the jump event sensitivities
  test_that("an eta in f() with eventSens = \"fd\" keeps the forward gradient and says why", {
    .skipAdj()
    .r <- .fitMsg(.mod(0, quote(eta.v)), .d, TRUE, "fd")
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "an eta in a dosing modifier with eventSens = \"fd\"", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
  })

  test_that("without rxode2's sens2DoseCopy an eta in f() keeps the forward gradient and says why", {
    .skipAdj()
    .r <- withr::with_options(
      list(nlmixr2est.adjointDoseCaps = c(sens2DoseCopy = FALSE)),
      .fitMsg(.mod(0, quote(eta.v)), .d, TRUE)
    )
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "an eta in a bioavailability or lag needs a newer rxode2", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
  })
})
