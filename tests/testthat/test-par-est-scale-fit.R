# $parEstScale against what the optimizer and the covariance step produced
skip_on_cran()

.iovMod <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    iov.cl ~ 0.1 | occ
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl + iov.cl)
    v <- exp(tv)
    linCmt() ~ add(add.sd)
  })
}

.mixMod <- function() {
  ini({
    tka <- 0.45
    tcl1 <- 0.4
    tcl2 <- 1.4
    tv <- 3.45
    p1 <- 0.4
    eta.cl ~ 0.1
    eta.ka ~ 0.4
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
    v <- exp(tv)
    linCmt() ~ add(add.sd)
  })
}

.dat <- nlmixr2data::theo_sd
.dat$occ <- ifelse(.dat$TIME < 5, 1, 2)

.fitQ <- function(...) suppressWarnings(suppressMessages(nlmixr2(...)))

# the optimizer's own last value and the Hessian inverse before any rotation
.expectRaw <- function(fit, par) {
  .r <- fit$parEstScale
  .h <- fit$env$parHistData
  .h <- .h[.h$type == "Unscaled", ]
  expect_equal(.r$name, par)
  expect_equal(.r$est, .h[nrow(.h), par], tolerance = 1e-6)
  expect_equal(.r$se, sqrt(fit$env$.fdFullCov[par, par]), tolerance = 1e-6)
}

test_that("focei: IOV magnitude on its iovXform scale", {
  .ctl <- foceiControl(print = 0, covMethod = "r", iovXform = "logvar")
  .f <- .fitQ(.iovMod, .dat, "focei", .ctl)
  .expectRaw(.f, "iov.cl")
  expect_equal(.f$parEstScale$scale, "logvar")
  expect_equal(
    exp(.f$parEstScale$est),
    .f$omega$occ["iov.cl", "iov.cl"],
    tolerance = 1e-6
  )
})

test_that("focei: mixture probability on the mlogit scale", {
  .f <- .fitQ(.mixMod, .dat, "focei", foceiControl(print = 0, covMethod = "r"))
  .expectRaw(.f, "p1")
  expect_equal(.f$parEstScale$scale, "mlogit")
  expect_equal(
    rxode2::mexpit(.f$parEstScale$est),
    .f$parFixedDf["p1", "Estimate"][[1]],
    tolerance = 1e-6
  )
})

test_that("iovMethod = \"omega\": the variance is estimated itself", {
  .ctl <- foceiControl(print = 0, covMethod = "r", iovMethod = "omega")
  .f <- .fitQ(.iovMod, .dat, "focei", .ctl)
  .r <- .f$parEstScale
  expect_equal(.r$scale, "var")
  expect_equal(.r$est, .f$omega$occ["iov.cl", "iov.cl"])
  expect_true(is.finite(.r$se))
  expect_equal(.r$se, sqrt(.f$cov["om.iov.cl", "om.iov.cl"]))
})

.saemCtl <- saemControl(print = 0, nBurn = 30, nEm = 30, seed = 42)

test_that("saem: the occasion variance is estimated itself", {
  .f <- .fitQ(.iovMod, .dat, "saem", .saemCtl)
  .r <- .f$parEstScale
  expect_equal(.r$scale, "var")
  expect_equal(.r$est, .f$omega$occ["iov.cl", "iov.cl"])
  expect_equal(.r$se, sqrt(.f$cov["om.iov.cl", "om.iov.cl"]))
})

test_that("saem: the mixture probability is estimated itself", {
  .f <- .fitQ(.mixMod, .dat, "saem", .saemCtl)
  .r <- .f$parEstScale
  expect_equal(.r$scale, "prob")
  expect_equal(.r$est, .f$parFixedDf["p1", "Estimate"][[1]])
  expect_equal(.r$se, .f$parFixedDf["p1", "SE"][[1]])
})
