## A population penalty on an omega COVARIANCE (#1590): lambda * (omega[i,j] -
## target)^2 on the -2LL scale, par = c(lambda, target, i, j) (1-based).

.likPenOmegaBlock <- function() {
  ini({
    tka <- 0.45; tcl <- 1; tv <- 3.45
    eta.ka + eta.cl ~ c(0.6, 0.1, 0.3)
    eta.v ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
    d / dt(depot) <- -ka * depot
    d / dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    cp ~ add(add.sd)
  })
}

.likPenOffPtr <- function() {
  .api <- new.env(parent = globalenv())
  .hdr <- system.file("include", "nlmixr2estLikPenalty.h", package = "nlmixr2est")
  Rcpp::sourceCpp(
    code = paste0(
      '
#include <Rcpp.h>
#include "',
      gsub("\\\\", "/", .hdr),
      '"
static double penOff(nlmixrPenPop *p, const nlmixrPenCtx *ctx) {
  if (p->omega == NULL || ctx->npar < 4) return 0.0;
  int i = (int)ctx->par[2] - 1, j = (int)ctx->par[3] - 1;
  if (i < 0 || j < 0 || i >= p->neta || j >= p->neta) return 0.0;
  double d = p->omega[i + j * p->neta] - ctx->par[1];
  return ctx->par[0] * d * d;
}
static const nlmixrLikPenalty _penOff = {NLMIXR_PEN_ABI, 0, "omegaOff", NULL, penOff, NULL};
// [[Rcpp::export]]
SEXP penOffPtr() {
  return R_MakeExternalPtr((void *)&_penOff, R_NilValue, R_NilValue);
}
'
    ),
    env = .api,
    showOutput = FALSE
  )
  .api$penOffPtr()
}

test_that("a covariance-only penalty moves the emvi omega covariance", {
  skip_on_cran()
  .pen <- list(nlmixr2LikPenaltySpec(.likPenOffPtr(), par = c(1e4, -0.1, 2, 1), name = "omegaOff"))
  .fit <- function(...) {
    suppressWarnings(nlmixr2(.likPenOmegaBlock, nlmixr2data::theo_sd, est = "emvi", control = list(print = 0L), ...))
  }
  .f0 <- .fit()
  .f1 <- .fit(likPenalty = .pen)
  expect_lt(abs(.f1$omega[2, 1] + 0.1), abs(.f0$omega[2, 1] + 0.1) - 0.05)
  expect_lt(abs(.f1$omega[2, 1] + 0.1), 0.03)
  expect_equal(.f1$likPenalty$population, 1e4 * (.f1$omega[2, 1] + 0.1)^2, tolerance = 1e-4)
})
