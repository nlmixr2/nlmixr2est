## Omega penalties on an IOV occasion variance under the shared rewrite, which
## estimates it as a magnitude theta or a repeated omega block (#1809).

# nolint start: object_usage_linter. ini()/model() are rxode2 NSE blocks.
.likPenFoceiIovMod <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    add.sd <- 0.7
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
    iov.cl ~ 0.1 | occ
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl + iov.cl)
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}
# nolint end

.likPenIovData <- function() {
  .d <- nlmixr2data::theo_md
  .d$occ <- 1
  .d$occ[.d$TIME >= 144] <- 2
  .d
}

test_that("the penalty omega map gives the user's omega and its theta gradient", {
  .ptr <- .nlmixr2LikPenaltyBuiltin("omegaL2")
  on.exit(.likPenaltyDeactivate())
  # user etas: eta.a, iov.a; estimated: eta.a, rx.iov.a.1, rx.iov.a.2
  .om <- diag(c(0.4, 1, 1))
  .val <- c(sd = 0.5, var = 0.25, logsd = log(0.5), logvar = log(0.25))
  for (.i in seq_along(.val)) {
    .Call(`_nlmixr2est_likPenaltyActivate`, list(.ptr), list(integer(0)), list(c(10, 0.05, 2)), list(NULL), NA_integer_)
    .Call(`_nlmixr2est_likPenaltyOmegaMap`, 3L, c(0L, 1L), c(-1L, 1L), c(0L, .i - 1L), c(1, 1))
    .pop <- function(x) .Call(`_nlmixr2est_likPenaltyPop`, c(1, x), .om, 10L)
    expect_equal(.pop(.val[[.i]]), 10 * 0.2^2, label = names(.val)[.i])
    # an omega that is not the estimated one is read as it is
    expect_equal(.Call(`_nlmixr2est_likPenaltyPop`, c(1, 9), diag(c(0.4, 0.1)), 10L), 10 * 0.05^2)
    # the occasion etas' own unit variances carry no estimated parameter, but
    # the between-subject one maps through unchanged
    .g <- .Call(`_nlmixr2est_likPenaltyPopOmegaGrad`, c(1, .val[[.i]]), .om, 10L)
    expect_equal(.g[1, 1], 0)
  }
  # the R twin used for the end-of-fit report finds the theta by name
  for (.i in seq_along(.val)) {
    .map <- list(slot = c(0L, 1L), thetaName = c(NA, "iov.a"), xform = c(0L, .i - 1L), fac = c(1, 1))
    expect_equal(.likPenaltyOmegaUser(.om, .map, c(ta = 1, tb = 2, iov.a = .val[[.i]])), diag(c(0.4, 0.25)))
  }
  # no theta left (a fixed magnitude): the constant applies
  .Call(`_nlmixr2est_likPenaltyOmegaMap`, 3L, c(0L, 1L), c(-1L, -1L), c(0L, 0L), c(1, 0.25))
  expect_equal(.Call(`_nlmixr2est_likPenaltyPop`, 1, .om, 10L), 10 * 0.2^2)
  .likPenaltyDeactivate()
  expect_null(.likPenaltyOmegaMap(rxode2::rxode2(.likPenFoceiIovMod), "tka"))
})

test_that("a focei omega penalty moves the occasion variance", {
  skip_on_cran()
  .d <- .likPenIovData()
  # iov.cl is ini() eta 4
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  .fit <- function(..., pen = .pen) {
    .ctl <- foceiControl(print = 0L, covMethod = "", ...)
    suppressWarnings(nlmixr2(.likPenFoceiIovMod, .d, est = "focei", control = .ctl, likPenalty = pen))
  }
  .f0 <- .fit(pen = NULL)
  expect_lt(.f0$omega$occ[1, 1], 0.05)
  .ctls <- list(
    sd = list(fast = FALSE),
    logvar = list(fast = FALSE, iovXform = "logvar"),
    omega = list(fast = FALSE, iovMethod = "omega"),
    fast = list(fast = TRUE)
  )
  for (.n in names(.ctls)) {
    .f1 <- do.call(.fit, .ctls[[.n]])
    expect_gt(.f1$omega$occ[1, 1], 0.2, label = .n)
    expect_equal(.f1$likPenalty$population, 1000 * (.f1$omega$occ[1, 1] - 0.3)^2, tolerance = 1e-6, label = .n)
    if (.n == "fast") expect_gt(.f1$env$nAnalyticGradDirect, 0)
  }
})

test_that("imp's nested objective reads the occasion variance on its own scale", {
  skip_on_cran()
  .d <- .likPenIovData()
  # imp's objective is a nested focei fit whose rewrite uses iovXform = "sd"
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4), inObjf = TRUE))
  .ctl <- impControl(print = 0L, covMethod = "", iovXform = "logvar", nIter = 5L)
  .f1 <- suppressWarnings(nlmixr2(.likPenFoceiIovMod, .d, est = "imp", control = .ctl, likPenalty = .pen))
  .p <- 1000 * (.f1$omega$occ[1, 1] - 0.3)^2
  expect_equal(.f1$likPenalty$population, .p, tolerance = 1e-6)
  .ctl0 <- foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L)
  .f0 <- suppressWarnings(nlmixr2(.f1$finalUi, .d, est = "focei", control = .ctl0))
  expect_equal(.f1$objf - .p, .f0$objf, tolerance = 1e-3)
})

test_that("a fit that keeps the IOV rewrite reports the penalty it used", {
  skip_on_cran()
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  .f <- suppressWarnings(nlmixr2(
    .likPenFoceiIovMod,
    .likPenIovData(),
    est = "emvi",
    control = list(print = 0L),
    likPenalty = .pen
  ))
  # emvi's fit keeps the magnitude theta
  .v <- .f$theta[["iov.cl"]]^2
  expect_gt(.v, 0.2)
  expect_equal(.f$likPenalty$population, 1000 * (.v - 0.3)^2, tolerance = 1e-6)
})

test_that("saem's nested focei reads the right pooled occasion variance", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      iov.cl ~ 0.1 | occ
      iov.v ~ 0.05 | occ
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + iov.cl)
      v <- exp(tv + iov.v)
      linCmt() ~ add(add.sd)
    })
  }
  # iov.v is ini() eta 4, but the rewrite's omega holds rx.iov.cl.2 there
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  .f <- suppressWarnings(nlmixr2(
    .mod,
    .likPenIovData(),
    est = "saem",
    control = saemControl(print = 0L, seed = 42L, nBurn = 20L, nEm = 20L, covMethod = "", iovMethod = "twoLevel"),
    table = tableControl(cwres = TRUE),
    likPenalty = .pen
  ))
  .om <- .omegaMatrix(.f$omega)
  .v <- .om[colnames(.om) %in% c("iov.v", "rx.iov.v.1"), colnames(.om) %in% c("iov.v", "rx.iov.v.1")]
  expect_length(.v, 1L)
  expect_equal(.f$likPenalty$population, 1000 * (.v - 0.3)^2, tolerance = 1e-6)
})

test_that("setOfv() on an IOV fit reads the occasion variance", {
  skip_on_cran()
  .mp <- nlmixr2LikPenaltyAdd(
    .likPenFoceiIovMod,
    nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4), inObjf = TRUE)
  )
  .foce <- function(mod, ...) {
    .ctl <- foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L, ...)
    .f <- suppressWarnings(nlmixr2(mod, .likPenIovData(), est = "focei", control = .ctl))
    suppressWarnings(setOfv(.f, "foce"))
    .f$objDf["FOCE", "OBJF"]
  }
  expect_equal(.foce(.mp) - .foce(.likPenFoceiIovMod), 1000 * (0.1 - 0.3)^2, tolerance = 1e-4)
  # a fixed theta is a literal in setOfv()'s fit but not in this one
  .fixed <- suppressMessages(rxode2::ini(.likPenFoceiIovMod, tcl = fix(1)))
  .excl <- nlmixr2LikPenaltyAdd(.fixed, nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  expect_equal(.foce(.excl, literalFix = FALSE), .foce(.fixed, literalFix = FALSE), tolerance = 1e-6)
  expect_null(nlmixr2global$likPenaltyOmMap)
})

test_that("the analytic gradient of the occasion variance includes the penalty", {
  skip_on_cran()
  .d <- .likPenIovData()
  .mp <- nlmixr2LikPenaltyAdd(
    .likPenFoceiIovMod,
    nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4), inObjf = TRUE)
  )
  # d(variance)/d(magnitude theta) at the ini() variance of 0.1
  .dv <- c(sd = 2 * sqrt(0.1), var = 1, logsd = 2 * 0.1, logvar = 0.1)
  for (.x in names(.dv)) {
    .grad <- function(mod) {
      .ctl <- foceiControl(print = 0L, covMethod = "", fast = TRUE, maxOuterIterations = 0L, iovXform = .x)
      .foceiGradDirect(suppressWarnings(nlmixr2(mod, .d, est = "focei", control = .ctl)))
    }
    .g <- .grad(.mp) - .grad(.likPenFoceiIovMod)
    expect_equal(.g[["iov.cl"]], 2 * 1000 * (0.1 - 0.3) * .dv[[.x]], tolerance = 1e-3, label = .x)
    expect_lt(max(abs(.g[names(.g) != "iov.cl"])), 0.05, label = .x)
  }
})
