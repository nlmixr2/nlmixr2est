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

# mu names also used in an if() block and in the error line, where counting the
# right-hand side only and counting the whole line differ
.muRefUseModelIfErr <- function() {
  ini({
    tcl <- 1
    tv <- 3
    eta.cl ~ 0.1
    eta.v ~ 0.1
    add.sd <- 1
  })
  model({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    if (WT > 70) {
      v <- v * exp(eta.cl)
    }
    d / dt(c) <- -cl / v * c
    c ~ add(add.sd) + prop(tv)
  })
}

test_that(".muRefUse() is rxode2's ui$muRefUse when rxode2 has it", {
  for (.m in list(.muRefUseModel, .muRefUseModelIfErr)) {
    .u <- suppressMessages(rxode2::rxode2(.m))
    .rx <- .u$muRefUse
    if (is.null(.rx)) {
      # fallback for an rxode2 without ui$muRefUse
      expect_identical(.muRefUse(.u), .muRefUseLocal(.u))
    } else {
      expect_identical(.muRefUse(.u), .rx)
      expect_identical(.muRefUseLocal(.u), .rx)
    }
    .all <- .u$iniDf$name
    expect_identical(.foceiNameOccurrence(.u, .all), .foceiNameCount(.u$lstExpr, .all))
  }
  .u <- suppressMessages(rxode2::rxode2(.muRefUseModelIfErr))
  .p <- .muRefUse(.u)$pairs
  expect_equal(.p$thetaUses[.p$theta == "tv"], 2L)
  expect_equal(.p$etaUses[.p$eta == "eta.cl"], 2L)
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

test_that("the mu classifier reads its sharing checks from .muRefUse()", {
  .u <- suppressMessages(rxode2::rxode2(.muRefUseModel))
  # tv is also used in q; wt is used twice but fixed, so only an offset
  expect_identical(.muRefSharedMu(.u), "tv")
  .cls <- .muRefClassify(.u)
  expect_identical(.cls$muCovThetas, "tcl")
  .r <- .muRefUseLocal(.u)
  .r$pairs$thetaUses <- c(2L, 1L)
  .r$pairs$etaUses <- c(1L, 1L)
  .r$cov$coefFixed <- c(FALSE, FALSE)
  local_mocked_bindings(.muRefUse = function(ui) .r)
  expect_identical(.muRefSharedMu(.u), "tcl")
  .cls <- .muRefClassify(.u)
  # tcl is shared now (and wt an estimated coefficient used twice); tv no longer is
  expect_identical(.cls$muCovThetas, "tv")
})

test_that("a theta shared by two etas is not a plain mu group", {
  .u <- suppressMessages(rxode2::rxode2(function() {
    ini({
      tcl <- 1
      tv <- 2
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 1
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(c) <- -cl / v * c
      c ~ add(add.sd)
    })
  }))
  expect_identical(.muRefClassify(.u)$muPlainThetas, c("tcl", "tv"))
  .r <- .muRefUseLocal(.u)
  .r$pairs$nEtaOnTheta <- c(2L, 1L)
  local_mocked_bindings(.muRefUse = function(ui) .r)
  expect_identical(.muRefClassify(.u)$muPlainThetas, "tv")
})
