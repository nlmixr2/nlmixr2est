# omegaMap.cpp: Omega^-1 = U'U and its theta derivatives from the table of factor cells,
# against rxode2's rxSymInvCholCreate (all first-order quantities) and Richardson differences (second order)
skip_if_not_installed("rxode2")
skip_if_not_installed("lotri")
set.seed(176)
spd <- function(m) crossprod(matrix(rnorm(m * m), m)) + diag(0.5, m)
cases <- list(
  full1 = spd(1),
  full2 = spd(2),
  full3 = spd(3),
  full6 = spd(6),
  diag4 = diag(c(0.5, 1, 1.5, 2)),
  blocks = lotri::lotriMat(list(spd(2), spd(3))),
  band = {
    m <- diag(1.5, 4)
    m[cbind(1:3, 2:4)] <- m[cbind(2:4, 1:3)] <- 0.3
    m
  },
  zeroInBlock = {
    m <- spd(3) + diag(2, 3)
    m[1, 3] <- m[3, 1] <- 0
    m
  }
)
xfCode <- c(sqrt = 1L, log = 2L, identity = 3L)
.omega <- function(m, xf, theta = numeric(0), same = integer(0), order = 1L) {
  nlmixr2est:::omegaMapDerivs_(unname(unclass(m)), as.integer(same), xfCode[[xf]], theta, order)
}
# the matrix with the zero inside a block filled: the same map
.filled <- function(m) {
  if (nrow(m) == 3 && m[1, 3] == 0) {
    m[1, 3] <- m[3, 1] <- 0.1
  }
  m
}
.rx <- function(m, xf, same = NULL) {
  old <- rxode2::.rxSymInvBlockZeroFreeCallback(function() TRUE) # zeros inside a block are free cells
  on.exit(rxode2::.rxSymInvBlockZeroFreeCallback(old))
  suppressMessages(rxode2::rxSymInvCholCreate(unname(unclass(m)), diag.xform = xf, same = same))
}
.relErr <- function(a, b) max(abs(as.numeric(a) - as.numeric(b))) / max(abs(as.numeric(b)), 1e-300)
.shift <- function(th, map, xf) {
  th <- th + c(0.1, -0.07, 0.05, 0.12)[1 + seq_along(th) %% 4] * 0.5
  if (xf != "log") {
    th[map$k[map$i == map$j] + 1L] <- abs(th[map$k[map$i == map$j] + 1L]) + 0.3
  }
  th
}
.check <- function(m, xf, same = NULL) {
  v <- .rx(m, xf, same)
  th <- .shift(as.numeric(v$theta), .omega(m, xf, same = if (is.null(same)) integer(0) else same)$map, xf)
  v$theta <- th
  o <- .omega(m, xf, th, if (is.null(same)) integer(0) else same, 1L)
  expect_equal(o$ntheta, length(th))
  expect_lt(.relErr(o$Oi, v$omegaInv), 1e-12)
  expect_lt(.relErr(o$U, v$chol.omegaInv), 1e-12)
  expect_lt(.relErr(o$ld5, v$log.det.OMGAinv.5), 1e-12)
  expect_equal(o$ld, 2 * o$ld5)
  expect_lt(.relErr(o$tr28, v$tr.28), 1e-12)
  for (k in seq_along(th)) {
    expect_lt(.relErr(o$dOi[[k]], v$d.omegaInv[[k]]), 1e-12)
  }
}
for (xf in c("sqrt", "log", "identity")) {
  nm <- if (xf == "sqrt") names(cases) else c("full1", "full2", "full3", "blocks", "zeroInBlock")
  for (n in nm) {
    test_that(paste("omega map equals rxode2:", n, xf), .check(cases[[n]], xf))
  }
}
test_that("omega map: shared theta (BLOCK SAME) equals rxode2", {
  b <- spd(2)
  .check(lotri::lotriMat(list(b, b)), "sqrt", c(0L, 0L, 1L, 2L))
  expect_equal(.omega(lotri::lotriMat(list(b, b)), "sqrt", same = c(0L, 0L, 1L, 2L))$ntheta, 3L)
})
test_that("omega map: zero inside a block is the filled matrix", {
  m <- cases$zeroInBlock
  expect_equal(.omega(m, "sqrt")$map, .omega(.filled(m), "sqrt")$map)
})
# second derivatives: 5-point central differences with Richardson in h of the first derivatives
test_that("omega map: second derivatives equal Richardson differences of the first", {
  b <- spd(2)
  for (xf in c("sqrt", "log", "identity")) {
    for (n in c("full3", "blocks", "zeroInBlock", "same")) {
      m <- if (n == "same") lotri::lotriMat(list(b, b)) else cases[[n]]
      same <- if (n == "same") c(0L, 0L, 1L, 2L) else integer(0)
      K <- .omega(m, xf, same = same)$ntheta
      th <- .shift(rep(0.3, K), .omega(m, xf, same = same)$map, xf)
      f1 <- function(t, what) .omega(m, xf, t, same, 1L)[[what]]
      o2 <- .omega(m, xf, th, same, 2L)
      step <- function(l, h, what) {
        e <- numeric(K)
        e[l] <- h
        d <- function(t) as.numeric(simplify2array(f1(t, what)))
        (-d(th + 2 * e) + 8 * d(th + e) - 8 * d(th - e) + d(th - 2 * e)) / (12 * h)
      }
      rich <- function(l, what) (16 * step(l, 0.01, what) - step(l, 0.02, what)) / 15
      for (l in seq_len(K)) {
        r <- matrix(rich(l, "dOi"), ncol = K)
        a <- vapply(seq_len(K), function(k) as.numeric(o2$d2Oi[[(k - 1L) * K + l]]), numeric(length(o2$d2Oi[[1]])))
        expect_lt(max(abs(a - r)), 1e-8 * max(1, max(abs(r))))
        rt <- rich(l, "tr28")
        expect_lt(max(abs(o2$d2ld5[, l] - rt)), 1e-8 * max(1, max(abs(rt))))
      }
    }
  }
})
