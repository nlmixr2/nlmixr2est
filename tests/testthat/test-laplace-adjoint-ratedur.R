nmTest({
  # An eta in a modeled duration (dur()) on the Laplace adjoint gradient (#1844): rxode2 adds the second-order
  # dose jump of the contracted states (the window's rate change and the moving stop's Jacobian term), so the fit
  # stays on the adjoint and its gradient is the forward Laplace gradient.  A modeled rate (rate()) still declines:
  # its stop term grows with the squared amount, which a dose copy cannot carry.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .f <- .nmRxFun(".rxAdjointDoseContractedDur")
    skip_if(is.null(.f), "this rxode2 has no second-order dose jump for a modeled duration")
  }
  .mod <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tdur <- 0.7
      eta.cl ~ 0.3
      eta.d ~ 0.1
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(center) <- -cl / v * center
      dur(center) <- exp(tdur + eta.d)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .modRate <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tr <- 5
      eta.cl ~ 0.3
      eta.r ~ 0.1
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(center) <- -cl / v * center
      rate(center) <- exp(tr + eta.r)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .data <- function(rate = -2) {
    .n <- 8L
    .t <- c(0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 24)
    .d <- rbind(
      data.frame(ID = seq_len(.n), TIME = 0, DV = 0, AMT = 320, RATE = rate, EVID = 1L),
      data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), DV = 0, AMT = 0, RATE = 0, EVID = 0L)
    )
    .o <- .d$EVID == 0L
    .cp <- 320 / 31.5 * exp(-exp(1) / 31.5 * pmax(.d$TIME[.o] - 2, 0)) * pmin(.d$TIME[.o] / 2, 1)
    .d$DV[.o] <- .cp + rxode2::rxWithSeed(11, rxode2::rxnorm(0, 0.7, n = sum(.o)))
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .ctl <- function(adj) {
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
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    )
  }
  .fitMsg <- function(mod, dat, adj) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "laplace", .ctl(adj))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = grep("adjointGrad:", .msg, value = TRUE, fixed = TRUE))
  }

  test_that("an eta in a modeled duration: the Laplace adjoint gradient is the forward one", {
    .skipAdj()
    .d <- .data()
    .f0 <- .fitMsg(.mod, .d, FALSE)$fit
    .r <- .fitMsg(.mod, .d, TRUE)
    expect_length(.r$msg, 0L)
    .th <- .f0$theta * 1.02
    .om <- .f0$omega * 1.1
    .fwd <- nlmixr2ObjGrad(.f0, theta = .th, omega = .om)
    .adj <- nlmixr2ObjGrad(.r$fit, theta = .th, omega = .om)
    expect_gt(attr(.adj, "nAdjSeeded"), 0L)
    expect_equal(attr(.fwd, "nAdjSeeded"), 0L)
    expect_gt(attr(.fwd, "nAnalyticGradDirect"), 0L)
    # the duration's own theta moves the gradient: a dropped jump would show here
    expect_gt(abs(.adj$gradient[["tdur"]]), 1e-4)
    expect_equal(.adj$gradient, .fwd$gradient[names(.adj$gradient)], tolerance = 1e-6)
    expect_equal(.adj$objective, .fwd$objective, tolerance = 1e-6)
  })

  test_that("an eta in a modeled rate keeps the forward gradient and says why", {
    .skipAdj()
    .r <- .fitMsg(.modRate, .data(-1), TRUE)
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "modeled rate", fixed = TRUE)
    expect_match(.r$msg, "fitting as with adjointGrad = FALSE", fixed = TRUE)
    expect_equal(as.integer(.r$fit$env$nAdjSeeded), 0L)
  })
})
