.muRefUseModel <- function() {
  ini({
    tcl <- 1
    tv <- 3
    wt <- fix(0.1)
    wv <- 0.2
    eta.cl ~ 0.1
    eta.v ~ 0.1
    add.sd <- 1
  })
  model({
    cl <- exp(tcl + eta.cl + wt * WT)
    v <- exp(tv + eta.v + wv * WT)
    q <- 2 * tv + wt
    d / dt(c) <- -cl / v * c - q * c
    c ~ add(add.sd)
  })
}

test_that("the local muRefUse frames carry the sharing information", {
  .u <- suppressMessages(rxode2::rxode2(.muRefUseModel))
  .r <- .muRefUseLocal(.u)
  expect_equal(as.character(.r$pairs$theta), c("tcl", "tv"))
  expect_equal(.r$pairs$nEtaOnTheta, c(1L, 1L))
  expect_equal(.r$pairs$thetaUses, c(1L, 2L))
  expect_equal(.r$pairs$etaUses, c(1L, 1L))
  .cov <- .r$cov[order(.r$cov$covariateParameter), , drop = FALSE]
  expect_equal(as.character(.cov$covariateParameter), c("wt", "wv"))
  expect_equal(.cov$coefFixed, c(TRUE, FALSE))
  expect_equal(.cov$coefUses, c(2L, 1L))
})

test_that("two etas on one theta share it in nEtaOnTheta", {
  .u <- suppressMessages(rxode2::rxode2(function() {
    ini({
      tcl <- 1
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 1
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tcl + eta.v)
      d / dt(c) <- -cl / v * c
      c ~ add(add.sd)
    })
  }))
  expect_equal(.muRefUseLocal(.u)$pairs$nEtaOnTheta, c(2L, 2L))
})

test_that(".muRefUse() is rxode2's ui$muRefUse when rxode2 has it", {
  .u <- suppressMessages(rxode2::rxode2(.muRefUseModel))
  if (exists("rxUiGet.muRefUse", envir = asNamespace("rxode2"), inherits = FALSE)) {
    expect_identical(.muRefUse(.u), .u$muRefUse)
    expect_identical(.muRefUseLocal(.u), .u$muRefUse)
  } else {
    # fallback for an rxode2 without ui$muRefUse
    expect_null(.u$muRefUse)
    expect_identical(.muRefUse(.u), .muRefUseLocal(.u))
  }
})

test_that("the occurrence helpers read mu-referenced counts from .muRefUse()", {
  .u <- suppressMessages(rxode2::rxode2(.muRefUseModel))
  .lst <- .u$lstExpr
  .all <- .u$iniDf$name
  # same answer as counting every name directly
  expect_identical(.foceiNameOccurrence(.u, .all), .foceiNameCount(.lst, .all))
  expect_identical(.foceiSharedThetas(.u), c("tv", "wt"))
  expect_identical(.foceiEtaOccurrence(.u), c(eta.cl = 1L, eta.v = 1L))
  # mu-referenced names come from .muRefUse(); add.sd is not mu-referenced and is counted
  .r <- .muRefUseLocal(.u)
  .r$pairs$thetaUses <- c(7L, 8L)
  .r$pairs$etaUses <- c(5L, 6L)
  .r$cov$coefUses <- rep(9L, nrow(.r$cov))
  local_mocked_bindings(.muRefUse = function(ui) .r)
  expect_identical(
    .foceiNameOccurrence(.u, c("tcl", "eta.v", "wv", "add.sd")),
    c(tcl = 7L, eta.v = 6L, wv = 9L, add.sd = 1L)
  )
  expect_identical(.foceiEtaOccurrence(.u), c(eta.cl = 5L, eta.v = 6L))
})

test_that("use counts are 2 (more than once) without the model lines", {
  expect_identical(.foceiNameCount(NULL, c("a", "b")), c(a = 2L, b = 2L))
})
