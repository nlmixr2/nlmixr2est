## saem's penalized omega M-step on mixture-split and pooled (IOV) eta
## variances (#1591).

.likPenSplitData <- function() {
  rxode2::rxWithSeed(42, {
    .n <- 60
    .sp <- rbinom(.n, 1, 0.5) + 1
    .cl <- ifelse(.sp == 1, 1.2, 6.0) * exp(rnorm(.n, 0, ifelse(.sp == 1, 0.3, 0.1)))
    do.call(
      rbind,
      lapply(seq_len(.n), function(i) {
        .tm <- c(0.5, 1, 2, 4, 8, 12, 24)
        .k <- .cl[i] / 24
        .cp <- 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * .tm) - exp(-1.5 * .tm)) * exp(rnorm(7, 0, 0.05))
        data.frame(
          ID = i,
          TIME = c(0, .tm),
          AMT = c(100, rep(0, 7)),
          EVID = c(1, rep(0, 7)),
          DV = c(0, .cp),
          CMT = c(1, rep(2, 7))
        )
      })
    )
  })
}

# nolint start: object_usage_linter. ini()/model() are rxode2 NSE blocks.
.likPenSplitMod <- function() {
  ini({
    tka <- fix(log(1.5))
    tcl1 <- log(1.0)
    tcl2 <- log(5.0)
    tv <- fix(log(24))
    p1 <- 0.5
    eta.cl1 ~ 0.05
    eta.cl2 ~ 0.05
    prop.sd <- 0.05
  })
  model({
    ka <- exp(tka)
    cl <- mix(exp(tcl1 + eta.cl1), p1, exp(tcl2 + eta.cl2))
    v <- exp(tv)
    linCmt() ~ prop(prop.sd)
  })
}

.likPenIovMod <- function() {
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

test_that("saem penalizes a mixture-component eta variance like focei", {
  skip_on_cran()
  .d <- .likPenSplitData()
  # eta.cl2 (ini() eta 2) is the second component's own variance
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(2000, 0.3, 2)))
  .f1 <- suppressWarnings(nlmixr2(
    .likPenSplitMod,
    .d,
    est = "focei",
    control = foceiControl(print = 0L, covMethod = ""),
    likPenalty = .pen
  ))
  for (.m in c("parallel", "msaem")) {
    .ctl <- saemControl(print = 0L, seed = 42L, calcTables = FALSE, covMethod = "", mixSampleMethod = .m)
    .s0 <- suppressWarnings(nlmixr2(.likPenSplitMod, .d, est = "saem", control = .ctl))
    .s1 <- suppressWarnings(nlmixr2(.likPenSplitMod, .d, est = "saem", control = .ctl, likPenalty = .pen))
    expect_lt(.s0$omega["eta.cl2", "eta.cl2"], 0.05, label = .m)
    expect_lt(abs(.s1$omega["eta.cl2", "eta.cl2"] - .f1$omega["eta.cl2", "eta.cl2"]), 0.05, label = .m)
    expect_equal(
      .s1$likPenalty$population,
      2000 * (.s1$omega["eta.cl2", "eta.cl2"] - 0.3)^2,
      tolerance = 1e-6,
      label = .m
    )
  }
})

test_that("saem's two-level IOV M-step penalizes the pooled occasion variance", {
  skip_on_cran()
  .d <- nlmixr2data::theo_md
  .d$occ <- 1
  .d$occ[.d$TIME >= 144] <- 2
  # iov.cl is ini() eta 4
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  # "theta" pools the occasion etas the same way (#1319)
  for (.m in c("twoLevel", "theta")) {
    .ctl <- saemControl(print = 0L, seed = 42L, calcTables = FALSE, covMethod = "", iovMethod = .m)
    .s0 <- suppressWarnings(nlmixr2(.likPenIovMod, .d, est = "saem", control = .ctl))
    .s1 <- suppressWarnings(nlmixr2(.likPenIovMod, .d, est = "saem", control = .ctl, likPenalty = .pen))
    expect_lt(.s0$omega$occ[1, 1], 0.05, label = .m)
    expect_gt(.s1$omega$occ[1, 1], 0.2, label = .m)
    expect_equal(.s1$likPenalty$population, 1000 * (.s1$omega$occ[1, 1] - 0.3)^2, tolerance = 1e-6, label = .m)
  }
})

test_that("saemControl()'s penOmega* settings reach the penalized M-step", {
  skip_on_cran()
  .d <- nlmixr2data::theo_md
  .d$occ <- 1
  .d$occ[.d$TIME >= 144] <- 2
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  .fit <- function(...) {
    .ctl <- saemControl(print = 0L, seed = 42L, calcTables = FALSE, covMethod = "", ...)
    suppressWarnings(nlmixr2(.likPenIovMod, .d, est = "saem", control = .ctl, likPenalty = .pen))
  }
  expect_equal(saemControl(penOmegaMaxIter = 1L)$penOmegaMaxIter, 1L)
  expect_error(saemControl(penOmegaFdStep = -1))
  .s1 <- .fit()
  .s2 <- .fit(penOmegaMaxIter = 1L, penOmegaLineSearch = 1L)
  expect_false(isTRUE(all.equal(.s1$omega$occ[1, 1], .s2$omega$occ[1, 1], tolerance = 1e-8)))
})
