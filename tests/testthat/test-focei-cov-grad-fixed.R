nmTest({
  # A linear mixed model: FOCEI's objective is the exact Gaussian -2 log likelihood, so the
  # covariance has a closed form to compare with.
  .dat <- function(iov) {
    set.seed(42)
    .tt <- c(0, 0.5, 1, 1.5, 2, 3, 4, 5)
    .occ <- rep(1:2, each = length(.tt) / 2)
    do.call(
      rbind,
      lapply(1:30, function(i) {
        .ea <- rnorm(1, 0, 1)
        .eb <- rnorm(1, 0, 0.5)
        .io <- rnorm(2, 0, 0.7)
        data.frame(
          ID = i,
          TIME = .tt,
          occ = .occ,
          DV = 10 + .ea + (if (iov) .io[.occ] else 0) + (2 + if (iov) 0 else .eb) * .tt + rnorm(length(.tt), 0, 0.6)
        )
      })
    )
  }

  # inverse of half the Richardson-extrapolated second differences of the closed form at p
  .closedSe <- function(d, p, omega) {
    .ofv <- function(q) {
      sum(vapply(
        split(d, d$ID),
        function(x) {
          .r <- x$DV - q[["a"]] - q[["b"]] * x$TIME
          .o <- omega(q, x)
          .v <- .o$z %*% .o$g %*% t(.o$z) + diag(q[["add.sd"]]^2, length(.r))
          as.numeric(determinant(.v)$modulus + crossprod(.r, solve(.v, .r)))
        },
        numeric(1)
      ))
    }
    .hess <- function(h) {
      .n <- length(p)
      outer(
        seq_len(.n),
        seq_len(.n),
        Vectorize(function(i, j) {
          .at <- function(si, sj) {
            q <- p
            q[i] <- q[i] + si * h[i]
            q[j] <- q[j] + sj * h[j]
            .ofv(q)
          }
          (.at(1, 1) - .at(1, -1) - .at(-1, 1) + .at(-1, -1)) / (4 * h[i] * h[j])
        })
      )
    }
    .h <- 1e-3 * pmax(abs(p), 0.5)
    stats::setNames(sqrt(diag(2 * solve((4 * .hess(.h / 2) - .hess(.h)) / 3))), names(p))
  }

  .fit <- function(model, d) {
    .nlmixr(model, d, "focei", foceiControl(print = 0L, fast = TRUE, covMethod = "r", sigdig = 6))
  }

  test_that("the exact-gradient covariance serves a model with a fixed omega", {
    d <- .dat(FALSE)
    m <- function() {
      ini({
        a <- 9
        b <- 1.5
        add.sd <- 1
        eta.a ~ 1
        eta.b ~ fix(0.25)
      })
      model({
        cp <- a + eta.a + (b + eta.b) * t
        cp ~ add(add.sd)
      })
    }
    f <- .fit(m, d)
    expect_true(isTRUE(f$env$covRGrad))
    p <- c(a = f$theta[["a"]], b = f$theta[["b"]], add.sd = f$theta[["add.sd"]], om.eta.a = f$omega["eta.a", "eta.a"])
    se <- .closedSe(d, p, function(q, x) list(z = cbind(1, x$TIME), g = diag(c(q[["om.eta.a"]], 0.25))))
    expect_equal(sqrt(diag(f$cov))[names(se)], se, tolerance = 1e-5)
  })

  test_that("the exact-gradient covariance serves inter-occasion variability", {
    d <- .dat(TRUE)
    m <- function() {
      ini({
        a <- 9
        b <- 1.5
        add.sd <- 1
        eta.a ~ 1
        iov.a ~ 0.5 | occ
      })
      model({
        cp <- a + eta.a + iov.a + b * t
        cp ~ add(add.sd)
      })
    }
    f <- .fit(m, d)
    expect_true(isTRUE(f$env$covRGrad))
    # the covariance is of the occasion standard deviation, the parameter the fit estimates
    p <- c(
      a = f$theta[["a"]],
      b = f$theta[["b"]],
      add.sd = f$theta[["add.sd"]],
      iov.a = sqrt(f$omega$occ[1, 1]),
      om.eta.a = f$omega$id[1, 1]
    )
    se <- .closedSe(d, p, function(q, x) {
      list(z = cbind(1, x$occ == 1, x$occ == 2), g = diag(c(q[["om.eta.a"]], q[["iov.a"]]^2, q[["iov.a"]]^2)))
    })
    expect_equal(sqrt(diag(f$cov))[names(se)], se, tolerance = 1e-5)
  })

  test_that("the exact-gradient covariance steps a small residual SD relative to itself", {
    mn <- c(9, 11, 9, 11)
    d <- do.call(
      rbind,
      lapply(1:4, function(i) data.frame(ID = i, TIME = 1:2, DV = mn[i] + c(-1, 1) * 2e-4 / sqrt(2)))
    )
    m <- function() {
      ini({
        a <- 10
        add.sd <- c(0, 2e-4)
        eta ~ fix(1)
      })
      model({
        cp <- a + eta
        cp ~ add(add.sd)
      })
    }
    f <- .fit(m, d)
    expect_true(isTRUE(f$env$covRGrad))
    # the within-subject differences alone inform the SD: 4 degrees of freedom
    expect_equal(sqrt(diag(f$cov))[["add.sd"]], f$theta[["add.sd"]] / sqrt(8), tolerance = 0.01)
  })

  test_that("the sweep serves the covariance of a model with a fixed omega", {
    withr::local_options(nlmixr2est.outerHessianSweep = TRUE)
    skip_if_not(.foceiHessianSweep())
    m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ fix(0.1)
        eta.v ~ 0.05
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
    f <- .fit(m, nlmixr2data::theo_sd)
    expect_true(isTRUE(f$env$covRSweep), info = f$env$covSweepWhy)
    # adjointGrad: the sweep has a model of its own
    .fa <- .nlmixr(
      m,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0L, fast = TRUE, covMethod = "r", sigdig = 6, adjointGrad = TRUE, outerOpt = "trust")
    )
    expect_true(isTRUE(.fa$env$covRSweep), info = .fa$env$covSweepWhy)
    expect_equal(sqrt(diag(.fa$cov)), sqrt(diag(f$cov)), tolerance = 1e-3)
  })

  test_that("the exact scores of an inter-occasion model match the objective's differences", {
    d <- .dat(TRUE)
    m <- function() {
      ini({
        a <- 9
        b <- 1.5
        add.sd <- 1
        eta.a ~ 1
        iov.a ~ 0.5 | occ
      })
      model({
        cp <- a + eta.a + iov.a + b * t
        cp ~ add(add.sd)
      })
    }
    .s <- function(covGrad) {
      .nlmixr(m, d, "focei", foceiControl(print = 0L, fast = TRUE, covMethod = "s", sigdig = 6, covGrad = covGrad))
    }
    f <- .s(TRUE)
    f0 <- .s(FALSE)
    expect_true(isTRUE(f$env$covRGrad))
    expect_false(isTRUE(f0$env$covRGrad))
    expect_identical(f$covMethod, f0$covMethod)
    expect_equal(sqrt(diag(f$cov)), sqrt(diag(f0$cov)), tolerance = 1e-3)
  })

  test_that("a theta frozen before the fit does not shift the covariance's rows", {
    # unused sits before tv and add.sd, whose rows it would shift
    m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        unused <- 0.5
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.1
        eta.v ~ 0.05
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v) + 0 * unused
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .run <- function(...) {
      .nlmixr(
        m,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, fast = TRUE, covMethod = "r", sigdig = 6, freezeFlatTheta = TRUE, ...)
      )
    }
    f0 <- .run(covGrad = FALSE)
    expect_identical(f0$env$frozenTheta, "unused")
    expect_identical(f0$covMethod, "r (full)")
    f <- .run()
    expect_true(isTRUE(f$env$covRGrad))
    expect_identical(f$covMethod, "r (full)")
    expect_equal(sqrt(diag(f$cov)), sqrt(diag(f0$cov)), tolerance = 1e-2)
    withr::local_options(nlmixr2est.outerHessianSweep = TRUE)
    skip_if_not(.foceiHessianSweep())
    f <- .run()
    expect_true(isTRUE(f$env$covRSweep), info = f$env$covSweepWhy)
    expect_identical(f$covMethod, "r (full)")
    expect_equal(sqrt(diag(f$cov)), sqrt(diag(f0$cov)), tolerance = 1e-2)
  })
})
