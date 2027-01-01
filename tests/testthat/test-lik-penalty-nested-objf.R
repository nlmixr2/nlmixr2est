## A penalty left out of the objective comes off it once, also when the method
## takes its objective from a nested FOCEi fit (#1809).

# nolint start: object_usage_linter. ini()/model() are rxode2 NSE blocks.
.likPenNestedMod <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    add.sd <- 0.7
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    d / dt(depot) <- -ka * depot
    d / dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    cp ~ add(add.sd)
  })
}
# nolint end

test_that("inObjf = FALSE takes a constant penalty off the objective once", {
  skip_on_cran()
  .ctls <- list(
    focei = foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L),
    imp = impControl(print = 0L, covMethod = "", nIter = 5L),
    emvi = emviControl(print = 0L, covMethod = "")
  )
  for (.est in names(.ctls)) {
    # a constant 100 on the -2LL scale: the estimates do not move
    .fit <- function(inObjf) {
      .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = c(0, 0, 100), inObjf = inObjf))
      suppressWarnings(nlmixr2(
        .likPenNestedMod,
        nlmixr2data::theo_sd,
        est = .est,
        control = .ctls[[.est]],
        likPenalty = .pen
      ))
    }
    .in <- .fit(TRUE)
    .out <- .fit(FALSE)
    expect_equal(.in$objDf$OBJF - .out$objDf$OBJF, rep(100, nrow(.in$objDf)), tolerance = 1e-6, label = .est)
    expect_equal(.out$likPenalty$population, 100, label = .est)
  }
})

test_that("a fit run after the estimation takes its penalty off too", {
  skip_on_cran()
  .fit <- function(est, control, inObjf = FALSE, mod = .likPenNestedMod) {
    .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = c(0, 0, 100), inObjf = inObjf))
    suppressWarnings(nlmixr2(mod, nlmixr2data::theo_sd, est = est, control = control, likPenalty = .pen))
  }
  # odeSettleCheck compares the fit with a refit at tighter tolerances
  .ctl <- foceiControl(print = 0L, covMethod = "", maxOuterIterations = 1L, odeSettleCheck = TRUE)
  .f <- .fit("focei", .ctl)
  expect_equal(.f$env$odeSettleObjf, .f$objf, tolerance = 1e-3)
  # agqRefine replaces the fit with a refit (single-eta models only)
  .mod1 <- suppressMessages(rmEta(.likPenNestedMod, c("eta.cl", "eta.v")))
  .ctl <- agqControl(
    print = 0L,
    covMethod = "",
    nAGQ = 2L,
    maxOuterIterations = 1L,
    agqCheck = TRUE,
    agqRefine = TRUE,
    agqCheckTol = 1e-8
  )
  .out <- .fit("agq", .ctl, mod = .mod1)
  .in <- .fit("agq", .ctl, inObjf = TRUE, mod = .mod1)
  expect_gt(.out$control$nAGQ, 2L)
  expect_equal(.in$objf - .out$objf, 100, tolerance = 1e-6)
  expect_equal(.out$likPenalty$population, 100)
  expect_null(nlmixr2global$likPenaltyActive)
  expect_false(isTRUE(nlmixr2global$likPenaltyInMethod))
})

test_that("saem's focei objective fallback takes the penalty off once", {
  skip_on_cran()
  testthat::local_mocked_bindings(calc.2LL = function(...) stop("no quadrature"), .package = "nlmixr2est")
  .objf <- function(inObjf) {
    .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = c(0, 0, 100), inObjf = inObjf))
    .ctl <- saemControl(print = 0L, seed = 42L, nBurn = 10L, nEm = 10L, covMethod = "")
    suppressWarnings(nlmixr2(
      .likPenNestedMod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = .ctl,
      table = tableControl(cwres = FALSE),
      likPenalty = .pen
    ))$objf
  }
  expect_equal(.objf(TRUE) - .objf(FALSE), 100, tolerance = 1e-6)
})

test_that("the stationarity check differences the penalized objective", {
  skip_on_cran()
  .ctl <- foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L)
  .f <- suppressWarnings(nlmixr2(.likPenNestedMod, nlmixr2data::theo_sd, est = "focei", control = .ctl))
  .env <- new.env(parent = emptyenv())
  .env$ui <- .f$finalUi
  .pen <- nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = c(0, 0, 100))
  .env$.nlmixr2Dots <- list(likPenalty = list(.pen))
  class(.env) <- c("focei", "nlmixr2Est")
  expect_true(.likPenaltyActivate(.env))
  on.exit(.likPenaltyDeactivate())
  .n <- .covNewtonFocei(.f$finalUi, .f, .covNewtonCtl(.f, FALSE))
  expect_equal(.n$objf - .f$objf, 100, tolerance = 1e-4)
  expect_false(isTRUE(nlmixr2global$likPenaltyInMethod))
})
