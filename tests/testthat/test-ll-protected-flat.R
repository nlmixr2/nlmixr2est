nmTest({
  # An ll() row that hits rxode2's protected arithmetic (log(0), x/0) has a constant value, so its
  # eta score, Hessian and gradient terms are zero (#2228).
  test_that(".foceiLlFlatLine() guards the parameter operands, per endpoint", {
    .l <- .foceiLlFlatLine(
      symengine::S("rxEq(CMT, 3)*log(THETA_1_*center) + rxEq(CMT, 4)*(DV - b)/ETA_1_ + log(WT) + DV/pi"),
      "center"
    )
    .t <- strsplit(sub("^rx_llflat_=", "", .l), "+", fixed = TRUE)[[1]]
    expect_setequal(.t, c("(CMT==3)*(center*THETA[1]<=0)", "(CMT==4)*(ETA[1]==0)"))
    expect_identical(.foceiLlFlatLine(symengine::S("-0.5*(DV - THETA_1_)^2 + log(WT)"), character(0)), character(0))
  })

  .llProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      llsd <- prop.sd * cp
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }

  .ctl <- function() {
    laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      etaPolish = "none",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    )
  }

  test_that("an ll() row at a zero prediction is a constant of the Laplace objective", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .z <- .d$EVID == 0 & .d$TIME == 0
    .d$DV[.z] <- 0 # observations right after the dose: the prediction and the ll() sd are 0
    .d2 <- .d[!.z, ]
    .fit <- function(dat) suppressMessages(suppressWarnings(nlmixr2(.llProp, dat, "laplace", .ctl())))
    .f <- .fit(.d)
    .f2 <- .fit(.d2)
    .th <- .f2$theta * 1.02
    .om <- .f2$omega * 1.1
    .g <- nlmixr2ObjGrad(.f, theta = .th, omega = .om)
    .g2 <- nlmixr2ObjGrad(.f2, theta = .th, omega = .om)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    # the gradient is the one without those rows, which differ from the objective by a constant
    expect_equal(.g$gradient, .g2$gradient, tolerance = 1e-6)
    .g1 <- nlmixr2ObjGrad(.f, theta = .th * 1.01, omega = .om)
    .g21 <- nlmixr2ObjGrad(.f2, theta = .th * 1.01, omega = .om)
    expect_equal(.g1$objective - .g21$objective, .g$objective - .g2$objective, tolerance = 1e-6)
    # and the central difference of the objective itself
    .fd <- vapply(
      seq_along(.th),
      function(.i) {
        .h <- 1e-3 * max(abs(.th[.i]), 0.1)
        .tp <- .tm <- .th
        .tp[.i] <- .tp[.i] + .h
        .tm[.i] <- .tm[.i] - .h
        (nlmixr2ObjGrad(.f, theta = .tp, omega = .om)$objective -
          nlmixr2ObjGrad(.f, theta = .tm, omega = .om)$objective) /
          (2 * .h)
      },
      numeric(1)
    )
    expect_equal(unname(.g$gradient[names(.th)]), .fd, tolerance = 1e-3)
  })
})
