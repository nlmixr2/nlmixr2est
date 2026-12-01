test_that("thetas with an exactly zero last gradient are named", {
  .ph <- data.frame(
    iter = c(1L, 1L, 2L, 2L),
    type = c("Forward Difference", "Unscaled", "Forward Sensitivity", "Unscaled"),
    objf = NA_real_,
    ta = c(0, 1, 0.5, 1),
    tb = c(0.5, 0, 0, 0),
    tc = c(1, 1, NA, 1)
  )
  # only the last gradient row counts
  expect_identical(.thetaZeroGrad(.ph, c("ta", "tb", "tc")), "tb")
  # only estimated thetas
  expect_identical(.thetaZeroGrad(.ph, "ta"), character(0))
  # gradient-free optimizers record no gradient rows
  expect_identical(.thetaZeroGrad(.ph[.ph$type == "Unscaled", ], c("ta", "tb")), character(0))
  expect_identical(.thetaZeroGrad(NULL, "ta"), character(0))
})

test_that("a bounded transform leaves gradient rows of parHistData alone", {
  .ph <- data.frame(
    iter = 1L,
    type = c("Forward Sensitivity", "Scaled", "Unscaled", "Back-Transformed"),
    rxBoundedTr.twt = c(0, 0.5, 0, 0)
  )
  .tr <- list(list(name = "twt", internalName = "rxBoundedTr.twt", type = "logit", lower = 0, upper = 10))
  .bt <- .backTransformParHist(.ph, .tr)
  expect_identical(.bt$twt, c(0, 0.5, 5, 5))
  expect_identical(.thetaZeroGrad(.bt, "twt"), "twt")
  # Back-Transformed rows come from the Unscaled value whatever the print did
  .ph$rxBoundedTr.twt[4] <- 5
  expect_identical(.backTransformParHist(.ph, .tr)$twt, c(0, 0.5, 5, 5))
  .tr1 <- list(list(name = "twt", internalName = "rxBoundedTr.twt", type = "upper_exp", lower = -Inf, upper = 10))
  expect_identical(.backTransformParHist(.ph, .tr1)$twt, c(0, 0.5, 9, 9))
  # without Unscaled rows (saem), the Scaled rows hold the internal values
  expect_identical(.backTransformParHist(.ph[1:2, ], .tr)$twt, c(0, 10 * plogis(0.5)))
})

test_that("Back-Transformed parHist rows get the model's own back-transform", {
  .ph <- data.frame(iter = 1L, type = c("Unscaled", "Back-Transformed"), tcl = c(1, 1), tf = c(0.5, 0.5), tz = 2)
  .tr <- list(
    list(name = "tcl", internalName = "rxBoundedTr.tcl"),
    list(name = "tf", internalName = "rxBoundedTr.tf"),
    list(name = "tz", internalName = "rxBoundedTr.tz")
  )
  .ui <- list(iniDf = data.frame(name = c("tcl", "tf", "tz"), ntheta = 1:3))
  .xf <- list(
    logNthetas = 1L,
    logitNthetas = 2L,
    logitNthetasLow = 0,
    logitNthetasHi = 2,
    probitNthetas = integer(0),
    probitNthetasLow = numeric(0),
    probitNthetasHi = numeric(0)
  )
  .ret <- .backTransformParHistModel(.ph, .tr, .ui, .xf)
  expect_equal(.ret$tcl, c(1, exp(1)))
  expect_equal(.ret$tf, c(0.5, 2 * plogis(0.5)))
  expect_equal(.ret$tz, c(2, 2))
})

test_that("a theta runInfo already reports as unused is not named again", {
  .fit <- list(
    control = list(),
    ui = list(iniDf = data.frame(name = c("ta", "tb"), ntheta = 1:2, fix = FALSE)),
    parHistData = data.frame(iter = 1L, type = "Forward Sensitivity", ta = 0, tb = 0),
    runInfo = "'ta' does not affect the objective function"
  )
  expect_warning(.z <- .thetaZeroGradWarn(.fit), "^zero final gradient: \"tb\"$")
  expect_identical(.z, "tb")
})

test_that("zeroGradWarn turns the check off", {
  expect_true(.thetaZeroGradWarnOn(list(control = list())))
  expect_false(.thetaZeroGradWarnOn(list(control = list(zeroGradWarn = FALSE))))
  for (.ctl in c(
    "foceiControl",
    "nlminbControl",
    "nlmControl",
    "lbfgsb3cControl",
    "n1qn1Control",
    "optimControl",
    "trustControl"
  )) {
    .f <- get(.ctl, mode = "function")
    expect_true(.f()$zeroGradWarn, label = .ctl)
    expect_false(.f(zeroGradWarn = FALSE)$zeroGradWarn, label = .ctl)
    expect_error(.f(zeroGradWarn = NA), "zeroGradWarn", label = .ctl)
  }
})

test_that("a theta the data never reaches is reported in runInfo (#1505)", {
  skip_on_cran()
  # twt only acts for WT > 1000, which no subject has
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- log(2.7)
      tv <- 3.45
      twt <- 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + twt * (WT > 1000))
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- suppressMessages(nlmixr2(.mod, theo_sd, "nlminb", nlminbControl(print = 0, covMethod = "")))
  expect_true(any(.fit$runInfo == "zero final gradient: \"twt\""))
  .fit <- suppressMessages(
    nlmixr2(.mod, theo_sd, "nlminb", nlminbControl(print = 0, covMethod = "", zeroGradWarn = FALSE))
  )
  expect_false(any(grepl("^zero final gradient", .fit$runInfo)))
  # a bounded theta (transformed for nlm) keeps its zero gradient
  .fit <- suppressMessages(
    nlmixr2(.mod |> ini(twt = c(0, 0.1, 10)), theo_sd, "nlm", nlmControl(print = 0, covMethod = ""))
  )
  expect_true(any(.fit$runInfo == "zero final gradient: \"twt\""))
  .last <- .fit$parHistData[.fit$parHistData$iter == max(.fit$parHistData$iter), ]
  expect_equal(.last$twt[.last$type %in% c("Unscaled", "Back-Transformed")], rep(.fit$theta[["twt"]], 2))
  # a one-sided bound, which the iteration print does not back-transform
  .fit <- suppressMessages(
    nlmixr2(.mod |> ini(twt = c(-Inf, 0.1, 10)), theo_sd, "nlm", nlmControl(print = 0, covMethod = ""))
  )
  expect_true(any(.fit$runInfo == "zero final gradient: \"twt\""))
  .last <- .fit$parHistData[.fit$parHistData$iter == max(.fit$parHistData$iter), ]
  expect_equal(.last$twt[.last$type %in% c("Unscaled", "Back-Transformed")], rep(.fit$theta[["twt"]], 2))
  # a theta the pre-fit check already reported is not named again
  .unused <- .mod |> model(junk <- twt, append = TRUE) |> model(cl <- exp(tcl))
  .fit <- suppressMessages(nlmixr2(.unused, theo_sd, "nlminb", nlminbControl(print = 0, covMethod = "")))
  expect_true(any(.fit$runInfo == "'twt' does not affect the objective function"))
  expect_false(any(grepl("^zero final gradient", .fit$runInfo)))
})

test_that("FOCEi's analytic gradient reports a zero gradient (#1505)", {
  skip_on_cran()
  # the finite-difference route resets a zero gradient instead of ending on it
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- log(2.7)
      tv <- 3.45
      twt <- 0.1
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl + twt * (WT > 1000))
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- suppressMessages(
    nlmixr2(.mod, theo_sd, "focei", foceiControl(print = 0, covMethod = "", fast = TRUE, calcTables = FALSE))
  )
  expect_true(any(.fit$parHistData$type == "Analytic Gradient"))
  expect_true(any(.fit$runInfo == "zero final gradient: \"twt\""))
})
