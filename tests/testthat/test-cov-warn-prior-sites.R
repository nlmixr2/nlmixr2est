# The covariance warnings about a prior's curvature (#1988, #1989), driven so that
# test-cov-warning-gate.R finds each caller of .covWarn() driven by a test.

test_that("a prior with a sandwich covMethod warns that S omits it", {
  .s <- foceiControl(covMethod = "s")
  .w <- .covSite(".foceiPriorCovControl", {
    expect_warning(.foceiPriorCovControl(.s), "omits the prior from S")
  })
  expect_lte(cli::ansi_nchar(conditionMessage(.w), type = "width"), .covWarnWidth)
  expect_identical(
    conditionMessage(.w),
    "covMethod \"s\" omits the prior from S; \"r\" includes it"
  )
})

test_that("a prior's curvature that leaves the covariance indefinite is said", {
  .nm <- c("tka", "tcl", "tv")
  .cov <- diag(c(0.04, 0.05, 0.01))
  dimnames(.cov) <- list(.nm, .nm)
  .pt <- list(
    theta = c(tka = 0.01, tcl = 1, tv = 3.45, add.sd = 0.7),
    omega = diag(c(0.6, 0.3, 0.1)),
    etaNames = c("eta.ka", "eta.cl", "eta.v")
  )
  local_mocked_bindings(.likPenaltyCovPriorHess = function(x, ...) diag(-1e9, length(x)))
  .got <- NULL
  .covSite(".likPenaltyCovPriorAdd", {
    expect_warning(.got <- .likPenaltyCovPriorAdd(.cov, .pt), "not positive definite")
  })
  expect_null(.got)
})

test_that("a prior's curvature is not added to a sandwich covariance", {
  .nm <- c("tka", "tcl")
  .cov <- diag(c(0.04, 0.05))
  dimnames(.cov) <- list(.nm, .nm)
  .fit <- list(cov = .cov, covMethod = "s", env = new.env(parent = emptyenv()))
  local_mocked_bindings(
    .likPenaltyPriorActive = function() TRUE,
    .likPenaltyPriorViaPenalty = function(env) TRUE,
    .likPenaltyCovPoint = function(fit) list(theta = c(tka = 0, tcl = 1))
  )
  .got <- NULL
  .covSite(".likPenaltyCovPrior", {
    expect_warning(.got <- .likPenaltyCovPrior(.fit, new.env()), "not added to a sandwich covariance")
  })
  expect_false(.got)
})

test_that("a prior curvature that cannot be added to the covariance of a fit is said", {
  local_mocked_bindings(
    .iwresAutocorNote = function(...) NULL,
    .shrinkEtaWarn = function(...) NULL,
    .odeSettleCheck = function(...) NULL,
    .agqCheck = function(...) NULL,
    .likPenaltyCovPrior = function(...) stop("no point")
  )
  .env <- new.env(parent = emptyenv())
  .ret <- new.env(parent = emptyenv())
  .covSite(".nlmixr2EstPostFit", {
    expect_warning(.nlmixr2EstPostFit(.ret, .env), "prior curvature not added to the covariance")
  })
})
