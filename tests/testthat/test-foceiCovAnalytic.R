# Installing the analytic covariance (R/foceiCovAnalytic.R): the in-fit
# installer and foceiCovAnalytic(), without a fit.

.anNames <- c("tka", "tcl", "om.eta.cl")
.anPd <- matrix(c(0.04, 0.01, 0.002, 0.01, 0.09, 0.003, 0.002, 0.003, 0.05), 3, dimnames = list(.anNames, .anNames))
# indefinite, while its theta block is positive definite on its own (#1055)
.anBad <- matrix(c(0.04, 0.01, 0.05, 0.01, 0.09, 0.02, 0.05, 0.02, -0.01), 3, dimnames = list(.anNames, .anNames))

.anEnv <- function(covF, covMethod = "r", covFull = TRUE) {
  .e <- new.env(parent = emptyenv())
  .e$ui <- new.env(parent = emptyenv())
  .e$ui$control <- list(covMethod = 2L, covFull = covFull)
  .e$.analyticCov <- covF
  .e$.analyticThetaNames <- c("tka", "tcl")
  # the native step inverts the theta block of the analytic information
  .e$cov <- covF[c("tka", "tcl"), c("tka", "tcl")]
  .e$covMethod <- covMethod
  .e$objDf <- data.frame(OBJF = 1, "Condition#(Cov)" = 99, "Condition#(Cor)" = 99, check.names = FALSE)
  .e
}

test_that("a rejected analytic covariance names the theta block the native step kept", {
  .e <- .anEnv(.anBad)
  expect_warning(
    .foceiInstallAnalyticCov(.e),
    "\"analytic (full)\" is not PD: om.eta.cl negative; kept \"r (analytic)\"",
    fixed = TRUE
  )
  expect_identical(.e$covMethod, "r (analytic)")
  expect_equal(.e$cov, .anBad[1:2, 1:2])
  expect_false(exists("covList", envir = .e, inherits = FALSE))
  # a corrected native R keeps its decoration; an S-matrix fallback is a
  # finite-difference covariance and keeps its own name
  .e <- .anEnv(.anBad, "|r|", covFull = FALSE)
  expect_warning(
    .foceiInstallAnalyticCov(.e),
    "\"analytic\" is not PD: om.eta.cl negative; kept \"|r| (analytic)\"",
    fixed = TRUE
  )
  expect_identical(.e$covMethod, "|r| (analytic)")
  # with a long kept label the line still reads the same way
  .e <- .anEnv(.anBad, "|r|")
  .w <- tryCatch(.foceiInstallAnalyticCov(.e), warning = conditionMessage)
  expect_identical(.w, "\"analytic (full)\" is not PD: om.eta.cl negative; kept \"|r| (analytic)\"")
  expect_lt(cli::ansi_nchar(.w, type = "width"), 75L)
  # the native step did not use the analytic R (.covSelectFocei() already said why): nothing to install
  .e <- .anEnv(.anPd, "s")
  expect_no_warning(.foceiInstallAnalyticCov(.e))
  expect_identical(.e$covMethod, "s")
  for (.m in c("failed", "|s|", "r,s")) {
    .e <- .anEnv(.anPd, .m)
    .cov0 <- .e$cov
    expect_no_warning(.foceiInstallAnalyticCov(.e))
    expect_identical(.e$covMethod, .m)
    expect_identical(.e$cov, .cov0)
    expect_false(exists("covList", envir = .e, inherits = FALSE))
  }
})

test_that("a positive-definite analytic covariance installs one shape and caches the other", {
  .e <- .anEnv(.anPd)
  .foceiInstallAnalyticCov(.e)
  expect_identical(.e$covMethod, "analytic (full)")
  expect_equal(.e$cov, .anPd)
  expect_identical(names(.e$covList), "analytic")
  expect_equal(.e$covList$analytic, .anPd[1:2, 1:2])
  .ev <- eigen(.anPd, symmetric = TRUE, only.values = TRUE)$values
  expect_equal(.e$objDf[["Condition#(Cov)"]], max(.ev) / min(.ev))
  expect_false(.foceiInstallAnalyticCov(.anEnv(.anPd)))
  # over a repaired native R the parameter-table SEs were the repaired R's: the caller refreshes them
  for (.m in c("r+", "|r|")) {
    .e <- .anEnv(.anPd, .m)
    expect_true(.foceiInstallAnalyticCov(.e), label = .m)
    expect_identical(.e$covMethod, "analytic (full)")
    expect_equal(.e$cov, .anPd)
  }
  # where C++ repaired the full information by the native step's rule, that repair is installed
  .rep <- .anPd * 2
  .e <- .anEnv(.anBad, "|r|")
  .e$.analyticRepair <- list(cov = .rep, type = "|r|")
  expect_true(.foceiInstallAnalyticCov(.e))
  expect_identical(.e$covMethod, "|analytic| (full)")
  expect_equal(.e$cov, .rep)
  expect_equal(.e$covList[["|analytic|"]], .rep[1:2, 1:2])
  .e <- .anEnv(.anBad, "r+")
  .e$.analyticRepair <- list(cov = .rep, type = "r+")
  expect_true(.foceiInstallAnalyticCov(.e))
  expect_identical(.e$covMethod, "analytic (full)")
  expect_equal(.e$cov, .rep)
  .e <- .anEnv(.anPd)
  .e$.analyticRepair <- list(cov = .rep, type = "|r|")
  .foceiInstallAnalyticCov(.e)
  expect_equal(.e$cov, .anPd)
  .e <- .anEnv(.anPd, covFull = FALSE)
  .foceiInstallAnalyticCov(.e)
  expect_identical(.e$covMethod, "analytic")
  expect_equal(.e$cov, .anPd[1:2, 1:2])
  expect_equal(.e$covList[["analytic (full)"]], .anPd)
  .ev <- eigen(.anPd[1:2, 1:2], symmetric = TRUE, only.values = TRUE)$values
  expect_equal(.e$objDf[["Condition#(Cov)"]], max(.ev) / min(.ev))
})

test_that("foceiCovAnalytic() refreshes the SEs and condition numbers of what it installs", {
  .e <- .anEnv(.anPd)
  .e$covMethod <- "r,s (full)"
  .e$parFixedDf <- data.frame(
    Estimate = c(0.45, 1),
    SE = c(NA_real_, NA_real_),
    "%RSE" = c(NA_real_, NA_real_),
    check.names = FALSE,
    row.names = c("tka", "tcl")
  )
  local_mocked_bindings(.foceiCovAnalyticCalc = function(fit) {
    list(cov = .anPd, se = sqrt(diag(.anPd)), R = solve(.anPd), params = .anNames, method = "analytic", pd = TRUE)
  })
  .r <- foceiCovAnalytic(.e)
  expect_equal(.r$cov, .anPd)
  expect_identical(.e$covMethod, "analytic (full)")
  expect_equal(.e$parFixedDf$SE, c(0.2, 0.3))
  expect_equal(.e$parFixedDf[["%RSE"]], c(0.2 / 0.45, 0.3) * 100)
  .ev <- eigen(.anPd, symmetric = TRUE, only.values = TRUE)$values
  expect_equal(.e$objDf[["Condition#(Cov)"]], max(.ev) / min(.ev))
  # the covariance it replaced stays recoverable
  expect_equal(.e$covList[["r,s (full)"]], .anPd[1:2, 1:2])
  expect_equal(.e$covList$analytic, .anPd[1:2, 1:2])
})

test_that("foceiCovAnalytic() never installs an indefinite covariance, and says so on every call", {
  .e <- .anEnv(.anBad)
  .e$covMethod <- "r,s (full)"
  local_mocked_bindings(.foceiCovAnalyticCalc = function(fit) {
    list(
      cov = .anBad,
      se = sqrt(abs(diag(.anBad))),
      R = solve(.anBad),
      params = .anNames,
      method = "analytic",
      pd = FALSE
    )
  })
  .msg <- "\"analytic (full)\" is not positive definite; kept \"r,s (full)\""
  expect_warning(.r <- foceiCovAnalytic(.e), .msg, fixed = TRUE)
  expect_false(.r$pd)
  expect_warning(foceiCovAnalytic(.e), .msg, fixed = TRUE)
  expect_identical(.e$covMethod, "r,s (full)")
  expect_equal(.e$cov, .anBad[1:2, 1:2])
})

test_that("the analytic covariance names its residual-error rows whatever their ini() order", {
  skip_on_cran()
  # the fast add/prop assembly builds its sigma block additive first; a model that
  # declares prop.sd before add.sd got the two SEs under each other's names
  addFirst <- function() {
    ini({
      tka <- 0.4
      tcl <- 1.02
      tv <- 3.47
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.29
      prop.sd <- 0.13
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  propFirst <- function() {
    ini({
      tka <- 0.4
      tcl <- 1.02
      tv <- 3.47
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.13
      add.sd <- 0.29
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .ui <- rxode2::rxode2(propFirst)
  expect_identical(.ui$iniDf$name[!is.na(.ui$iniDf$ntheta)], c("tka", "tcl", "tv", "prop.sd", "add.sd"))
  .ctl <- foceiControl(print = 0, maxOuterIterations = 0L, covMethod = "analytic", covFull = FALSE, calcTables = FALSE)
  .a <- .nlmixr(addFirst, nlmixr2data::theo_sd, "focei", .ctl)
  .p <- .nlmixr(propFirst, nlmixr2data::theo_sd, "focei", .ctl)
  # both install an analytic covariance, under the same label
  expect_match(.p$covMethod, "analytic", fixed = TRUE)
  expect_identical(.p$covMethod, .a$covMethod)
  .nm <- c("tka", "tcl", "tv", "add.sd", "prop.sd")
  expect_equal(sqrt(diag(.p$cov))[.nm], sqrt(diag(.a$cov))[.nm], tolerance = 1e-6)
  # the proportional coefficient is the better determined of the two here
  expect_lt(sqrt(.p$cov["prop.sd", "prop.sd"]), sqrt(.p$cov["add.sd", "add.sd"]))
})

test_that(".foceiFitInteraction() takes the interaction of the fit's likelihood", {
  # saem, nlme, vae and vi fits: the FOCEi control has the method's likelihood, while the
  # control their finalUi keeps is the output step's (interaction = 0)
  .ui <- new.env(parent = emptyenv())
  .ui$control <- list(interaction = 0L)
  expect_identical(.foceiFitInteraction(list(foceiControl = list(interaction = 1L)), .ui), 1L)
  expect_identical(.foceiFitInteraction(list(foceiControl = list(interaction = 0L)), .ui), 0L)
  # no usable FOCEi control: the ui's
  expect_identical(.foceiFitInteraction(list(), .ui), 0L)
  expect_identical(.foceiFitInteraction(list(foceiControl = list(interaction = NA_integer_)), .ui), 0L)
  expect_identical(.foceiFitInteraction(list(foceiControl = list(interaction = 1:2)), .ui), 0L)
  # a FOCEi control that cannot be built
  .err <- new.env(parent = emptyenv())
  makeActiveBinding("foceiControl", function() stop("no control"), .err)
  expect_identical(.foceiFitInteraction(.err, .ui), 0L)
  # and FOCEI when neither says
  .ui$control <- list()
  expect_identical(.foceiFitInteraction(list(), .ui), 1L)
})
