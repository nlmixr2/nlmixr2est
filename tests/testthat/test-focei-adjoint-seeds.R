# random (f, R) subject: eta block + one structural-theta direction (last column);
# second-derivative cubes symmetric in their first two direction indices
.seedBlock <- function(neta, nobs = 7L) {
  nd <- neta + 1L
  .sym <- function(sd) {
    x <- array(rnorm(nobs * nd * nd, sd = sd), c(nobs, nd, nd))
    for (o in seq_len(nobs)) {
      x[o, , ] <- (x[o, , ] + t(x[o, , ])) / 2
    }
    x
  }
  fv <- exp(rnorm(nobs))
  Rv <- 0.1 + 0.05 * fv^2
  list(
    a = matrix(rnorm(nobs * nd), nobs, nd),
    aR = matrix(rnorm(nobs * nd, sd = 0.1), nobs, nd),
    A = .sym(0.3),
    AR = .sym(0.03),
    fv = fv,
    Rv = Rv,
    yv = fv + rnorm(nobs) * sqrt(Rv),
    ehat = rnorm(neta, sd = 0.2),
    Oi = solve(diag(0.1, neta) + 0.02),
    cens = integer(nobs),
    lim = rep(-Inf, nobs)
  )
}
# make the last direction a copy of eta k (a mu-referenced theta)
.seedMu <- function(b, k) {
  nd <- ncol(b$a)
  b$a[, nd] <- b$a[, k]
  b$aR[, nd] <- b$aR[, k]
  for (o in seq_len(nrow(b$a))) {
    b$A[o, , nd] <- b$A[o, , k]
    b$A[o, nd, ] <- b$A[o, k, ]
    b$AR[o, , nd] <- b$AR[o, , k]
    b$AR[o, nd, ] <- b$AR[o, k, ]
  }
  b
}
.seedRun <- function(b, neta, censOpt = 0L) {
  foceiSeedsCheck_(b$a, b$A, b$aR, b$AR, b$fv, b$yv, b$Rv, b$ehat, b$Oi, neta, b$cens, b$lim, censOpt)
}
# M3-censor a few observations: left (cens 1) at y above f, right (cens -1) below
.seedCensor <- function(b) {
  b$cens[c(2, 5)] <- 1L
  b$yv[c(2, 5)] <- b$fv[c(2, 5)] + 0.3
  b$cens[4] <- -1L
  b$yv[4] <- b$fv[4] - 0.2
  b
}

test_that("adjoint seeds reproduce the FOCEI kernel's structural-theta gradient (#1496)", {
  set.seed(1496)
  for (neta in 1:3) {
    r <- .seedRun(.seedBlock(neta), neta)
    expect_equal(r[2], r[1], tolerance = 1e-10)
  }
})

test_that("adjoint seeds hold with M3-censored observations (#1496)", {
  set.seed(1497)
  for (neta in 1:3) {
    for (censOpt in c(0L, 1L)) {
      r <- .seedRun(.seedCensor(.seedBlock(neta)), neta, censOpt)
      expect_true(all(is.finite(r)))
      expect_equal(r[2], r[1], tolerance = 1e-10)
    }
  }
})

test_that("the kernel's mu-referenced theta gradient is Omega^-1 (v - 2 eta-hat) (#1496)", {
  # with the eta-k column as the direction, the -2LL gradient equals [Oi (v - 2 ehat)]_k for
  # any inner score, v = H^-1 (2 s + d log|Ht| / d eta) the seeds' multiplier
  set.seed(1498)
  for (neta in 1:3) {
    for (cens in c(FALSE, TRUE)) {
      b <- .seedBlock(neta)
      if (cens) {
        b <- .seedCensor(b)
      }
      for (k in seq_len(neta)) {
        r <- .seedRun(.seedMu(b, k), neta)
        v <- r[2 + seq_len(neta)]
        expect_equal(r[1], drop(b$Oi %*% (v - 2 * b$ehat))[k], tolerance = 1e-10)
        expect_equal(r[2], r[1], tolerance = 1e-10)
      }
    }
  }
})
