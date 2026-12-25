# The FOCEI Hessian kernel (foceiRAllFR_) against differences of the objective it is the Hessian of, on a
# closed-form model with every derivative exact: thetas, and the Omega block on its own.
nmTest({
  .kernelCase <- function() {
    .t <- c(0.3, 0.8, 1.5, 3, 5, 8)
    .f <- quote(
      exp(x2) * exp(-exp(x1) * t) + exp(x1 + x2 / 2) * t / 10 + x3^2 * t / 5
    )
    .v <- quote((0.2 + 0.1 * F)^2)
    .v <- do.call(substitute, list(.v, list(F = .f)))
    .x <- paste0("x", 1:3)
    .ev <- function(e, x) {
      rep_len(
        eval(e, c(as.list(stats::setNames(x, .x)), list(t = .t))),
        length(.t)
      )
    }
    .d1 <- function(e) lapply(.x, function(a) stats::D(e, a))
    .tab <- lapply(list(f = .f, v = .v), function(e) {
      .g <- .d1(e)
      .h <- lapply(.g, .d1)
      list(e = e, g = .g, h = .h, k = lapply(.h, function(r) lapply(r, .d1)))
    })
    .arr <- function(w, x) {
      .m <- .tab[[w]]
      list(
        v = .ev(.m$e, x),
        a = sapply(.m$g, .ev, x = x),
        A = array(
          unlist(lapply(1:3, function(t) {
            lapply(1:3, function(s) .ev(.m$h[[s]][[t]], x))
          })),
          c(6, 3, 3)
        ),
        # (o, l, s + t * ndir)
        K = array(
          unlist(lapply(1:3, function(t) {
            lapply(1:3, function(s) {
              lapply(1:2, function(l) .ev(.m$k[[l]][[s]][[t]], x))
            })
          })),
          c(6, 2, 9)
        )
      )
    }
    .th <- c(-0.7, 0.4, 0.6)
    .om <- c(0.3, 0.05, 0.2)
    .y <- .ev(.f, .th + c(0.2, -0.15, 0)) +
      c(0.05, -0.08, 0.03, 0.06, -0.04, 0.05)
    .Om <- function(w) matrix(w[c(1, 2, 2, 3)], 2)
    .mode <- function(p) {
      .Oi <- solve(.Om(p[4:6]))
      .e <- c(0, 0)
      for (.i in 1:60) {
        .x0 <- p[1:3] + c(.e, 0)
        .F <- .arr("f", .x0)
        .R <- .arr("v", .x0)
        .r <- .y - .F$v
        .rf <- -.r / .R$v
        .rR <- 0.5 * (1 / .R$v - .r^2 / .R$v^2)
        .g <- drop(.Oi %*% .e) +
          drop(crossprod(.F$a[, 1:2], .rf) + crossprod(.R$a[, 1:2], .rR))
        .J <- .F$a[, 1:2]
        .S <- .R$a[, 1:2]
        .H <- .Oi + crossprod(.J / .R$v, .J) + 0.5 * crossprod(.S / .R$v^2, .S)
        .s <- solve(.H, .g)
        .e <- .e - .s
        if (max(abs(.s)) < 1e-14) break
      }
      list(eta = .e, F = .F, R = .R, H = .H, Oi = .Oi)
    }
    list(arr = .arr, mode = .mode, y = .y, Om = .Om, p = c(.th, .om))
  }

  test_that("foceiRAllFR_ is the Hessian of the FOCEI objective, thetas and Omega", {
    .k <- .kernelCase()
    .obj <- function(p) {
      .m <- .k$mode(p)
      .r <- .k$y - .m$F$v
      0.5 *
        sum(.r^2 / .m$R$v + log(.m$R$v)) +
        0.5 * sum(.m$eta * (.m$Oi %*% .m$eta)) +
        0.5 * as.numeric(determinant(.k$Om(p[4:6]))$modulus) +
        0.5 * as.numeric(determinant(.m$H)$modulus)
    }
    .m <- .k$mode(.k$p)
    .E <- list(
      matrix(c(1, 0, 0, 0), 2),
      matrix(c(0, 1, 1, 0), 2),
      matrix(c(0, 0, 0, 1), 2)
    )
    .Oi <- .m$Oi
    .dOi <- array(
      unlist(lapply(.E, function(e) -.Oi %*% e %*% .Oi)),
      c(2, 2, 3)
    )
    .d2Oi <- array(0, c(2, 2, 9))
    .d2LD <- matrix(0, 3, 3)
    for (.a in 1:3) {
      for (.b in 1:3) {
        .d2Oi[,, (.a - 1) * 3 + .b] <- .Oi %*%
          (.E[[.a]] %*% .Oi %*% .E[[.b]] + .E[[.b]] %*% .Oi %*% .E[[.a]]) %*%
          .Oi
        .d2LD[.a, .b] <- -sum(diag(.Oi %*% .E[[.a]] %*% .Oi %*% .E[[.b]]))
      }
    }
    .none <- matrix(0, 6, 0)
    .R <- foceiRAllFR_(
      .m$F$a,
      .m$F$A,
      .m$F$K,
      .m$R$a,
      .m$R$A,
      .m$R$K,
      .none,
      .none,
      integer(0),
      numeric(0),
      .m$F$v,
      .k$y,
      .m$R$v,
      matrix(.m$eta, 1),
      c(0L, 6L),
      .Oi,
      .dOi,
      .d2Oi,
      .d2LD,
      2L,
      3L,
      3L,
      3L,
      1:3,
      1L
    )
    .h <- 2e-3
    .fd <- function(h) {
      .e <- diag(h, 6)
      outer(
        1:6,
        1:6,
        Vectorize(function(i, j) {
          (.obj(.k$p + .e[i, ] + .e[j, ]) -
            .obj(.k$p + .e[i, ] - .e[j, ]) -
            .obj(.k$p - .e[i, ] + .e[j, ]) +
            .obj(.k$p - .e[i, ] - .e[j, ])) /
            (4 * h^2)
        })
      )
    }
    .ref <- (4 * .fd(.h) - .fd(2 * .h)) / 3
    expect_equal(.R, t(.R))
    expect_equal(.R[1:3, 1:3], .ref[1:3, 1:3], tolerance = 1e-6)
    expect_equal(.R[4:6, 4:6], .ref[4:6, 4:6], tolerance = 1e-6)
    expect_equal(.R[1:3, 4:6], .ref[1:3, 4:6], tolerance = 1e-6)
  })
})
