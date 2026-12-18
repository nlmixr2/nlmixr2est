## saem's penalized omega M-step on mixture-split and pooled (IOV) eta
## variances (#1591), and theta penalties under the collapsed IOV rewrite (#1810).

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

test_that("saem's collapsed IOV form gives the penalty omega in ini() eta order", {
  skip_on_cran()
  .d <- nlmixr2data::theo_md
  .d$occ <- 1
  .d$occ[.d$TIME >= 144] <- 2
  .ctl <- function(m) {
    saemControl(print = 0L, seed = 42L, calcTables = FALSE, covMethod = "", iovMethod = m)
  }
  .fit <- function(m, ...) suppressWarnings(nlmixr2(.likPenIovMod, .d, est = "saem", control = .ctl(m), ...))
  # the occasion variance (Psi, ini() eta 4)
  .pen <- list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.3, 4)))
  .c1 <- .fit("collapsed", likPenalty = .pen)
  .t1 <- .fit("twoLevel", likPenalty = .pen)
  expect_gt(.c1$omega$occ[1, 1], 0.2)
  expect_lt(abs(.c1$omega$occ[1, 1] - .t1$omega$occ[1, 1]), 0.05)
  # the between-subject variance it shares a block with stays a variance
  expect_gte(.c1$omega$id["eta.cl", "eta.cl"], 0)
  expect_equal(.c1$likPenalty$population, 1000 * (.c1$omega$occ[1, 1] - 0.3)^2, tolerance = 1e-6)
  # the between-subject variance (Omega, ini() eta 2), not a collapsed column
  .c0 <- .fit("collapsed")
  .c2 <- .fit("collapsed", likPenalty = list(nlmixr2LikPenaltySpec("omegaL2", par = c(1000, 0.2, 2))))
  expect_lt(.c0$omega$id["eta.cl", "eta.cl"], 0.1)
  expect_gt(.c2$omega$id["eta.cl", "eta.cl"], 0.15)
  expect_lt(abs(.c2$omega$occ[1, 1] - .c0$omega$occ[1, 1]), 0.01)
})

test_that("a theta penalty reaches the collapsed IOV form's shared mean (#1810)", {
  skip_on_cran()
  .d <- nlmixr2data::theo_md
  .d$occ <- 1
  .d$occ[.d$TIME >= 144] <- 2
  .fit <- function(m, ...) {
    .ctl <- saemControl(print = 0L, seed = 42L, calcTables = FALSE, covMethod = "", iovMethod = m)
    suppressWarnings(nlmixr2(.likPenIovMod, .d, est = "saem", control = .ctl, ...))
  }
  # tcl is split into rx.tcl.1/rx.tcl.2; the penalty names the user's theta
  .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tcl", par = c(1000, 2)))
  .c0 <- .fit("collapsed")
  .c1 <- .fit("collapsed", likPenalty = .pen)
  .t1 <- .fit("twoLevel", likPenalty = .pen)
  expect_lt(.c0$theta[["tcl"]], 1.5)
  expect_gt(.c1$theta[["tcl"]], 1.9)
  expect_lt(abs(.c1$theta[["tcl"]] - .t1$theta[["tcl"]]), 0.05)
  expect_equal(.c1$likPenalty$population, 1000 * (.c1$theta[["tcl"]] - 2)^2, tolerance = 1e-6)
})

test_that("the collapsed IOV rewrite maps its thetas back to the user's", {
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.likPenIovMod))
  .old <- .uiIovEnv$iovCollapsed
  on.exit(.uiIovEnv$iovCollapsed <- .old)
  .uiIovEnv$iovCollapsed <- NULL
  expect_identical(.likPenaltyThetaIni(.ui)$name, c("tka", "tcl", "tv", "add.sd"))
  # a rewritten iniDf: tcl split into two occasion copies
  .ini <- .ui$iniDf
  .th <- .ini[!is.na(.ini$ntheta), ]
  .rw <- .th[.th$name != "tcl", ]
  .cp <- .th[c(2, 2), ]
  .cp$name <- c("rx.tcl.1", "rx.tcl.2")
  .rw <- rbind(.rw, .cp)
  .rw$ntheta <- seq_len(nrow(.rw))
  .rwUi <- list(iniDf = rbind(.rw, .ini[is.na(.ini$ntheta), ]))
  .uiIovEnv$iovCollapsed <- list(
    pars = data.frame(theta = "tcl", eta = "eta.cl", iov = "iov.cl"),
    levels = 1:2,
    origIniDf = .ini
  )
  .p <- .likPenaltyThetaIni(.rwUi)
  expect_identical(.p$name, c("tka", "tcl", "tv", "add.sd"))
  expect_identical(
    unname(.p$map[c("rx.tcl.1", "rx.tcl.2", "tv")]),
    c("tcl", "tcl", "tv")
  )
  # a bounded theta is renamed after the rewrite; it keeps the internal name
  .bUi <- .rwUi
  .bUi$iniDf$name[.bUi$iniDf$name == "tka"] <- "rxBoundedTr.tka"
  .pb <- .likPenaltyThetaIni(.bUi)
  expect_identical(.pb$name, c("rxBoundedTr.tka", "tcl", "tv", "add.sd"))
  expect_identical(unname(.pb$map["rxBoundedTr.tka"]), "rxBoundedTr.tka")
  # process-global state left from another model is not applied
  .uiIovEnv$iovCollapsed$pars$theta <- "tq"
  expect_identical(.likPenaltyThetaIni(.rwUi)$name, .rw$name)
})

test_that("an IOV rewrite's omega reaches the penalty in ini() eta order", {
  # phi1: eta.ka, then a collapsed group (Omega + Psi = 0.5 diagonal, Omega =
  # 0.2 off it), then eta.v
  .g <- matrix(
    c(
      0.4,
      0.05,
      0.05,
      0,
      0.05,
      0.5,
      0.2,
      0,
      0.05,
      0.2,
      0.5,
      0,
      0,
      0,
      0,
      0.1
    ),
    4,
    4
  )
  # ini() order: eta.ka, eta.cl (Omega), eta.v, iov.cl (Psi)
  .cfg <- list(penOmOrd = c(0L, 1L, 3L, 1L), penOmOff = c(-1L, 2L, -1L, 2L), penOmKind = c(0L, 1L, 0L, 2L))
  .om <- .saemLikPenaltyOmega(.g, NULL, .cfg)
  expect_equal(diag(.om), c(0.4, 0.2, 0.1, 0.3))
  expect_equal(.om[1, 2], 0.05)
  expect_equal(.om[, 4], c(0, 0, 0, 0.3))
  # without a rewrite, penEtaOrd still reorders
  expect_equal(.saemLikPenaltyOmega(.g, c(3L, 0L), NULL), .g[c(4, 1), c(4, 1)])
})
