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

.likPenOffFit <- function(cfg, ...) {
  suppressWarnings(nlmixr2(.likPenOmegaBlock, nlmixr2data::theo_sd, est = cfg$est, control = cfg$control, ...))
}

.likPenOffCfg <- list(
  emvi = list(est = "emvi", control = emviControl(print = 0L)),
  emviMeanField = list(est = "emvi", control = emviControl(print = 0L, viFamily = "meanField")),
  vae = list(est = "vae", control = vaeControl(print = 0L))
)

test_that("a covariance-only penalty moves the emvi and vae omega covariance", {
  skip_on_cran()
  .pen <- list(nlmixr2LikPenaltySpec(.likPenOffPtr(), par = c(1e4, -0.1, 2, 1), name = "omegaOff"))
  for (.nm in names(.likPenOffCfg)) {
    .cfg <- .likPenOffCfg[[.nm]]
    .f0 <- .likPenOffFit(.cfg)
    expect_equal(colnames(.f0$omega), c("eta.ka", "eta.cl", "eta.v"), label = .nm)
    .c0 <- .f0$omega["eta.cl", "eta.ka"]
    .f1 <- .likPenOffFit(.cfg, likPenalty = .pen)
    .c1 <- .f1$omega["eta.cl", "eta.ka"]
    expect_lt(abs(.c1 + 0.1), abs(.c0 + 0.1) - 0.05, label = .nm)
    expect_lt(abs(.c1 + 0.1), 0.03, label = .nm)
    # the fit keeps the model's eta order, so the reported penalty reads the
    # covariance the fit penalized
    expect_equal(colnames(.f1$omega), c("eta.ka", "eta.cl", "eta.v"), label = .nm)
    expect_equal(.f1$likPenalty$population, 1e4 * (.c1 + 0.1)^2, tolerance = 1e-4, label = .nm)
  }
})

test_that("a penalty on an unmodeled covariance leaves it at zero", {
  skip_on_cran()
  .pen <- list(nlmixr2LikPenaltySpec(.likPenOffPtr(), par = c(1e4, -0.1, 3, 1), name = "omegaOff"))
  for (.nm in names(.likPenOffCfg)) {
    .f1 <- .likPenOffFit(.likPenOffCfg[[.nm]], likPenalty = .pen)
    expect_equal(.f1$omega["eta.v", "eta.ka"], 0, label = .nm)
  }
})

test_that("a moderate covariance penalty trades off against the likelihood", {
  skip_on_cran()
  .pen <- list(nlmixr2LikPenaltySpec(.likPenOffPtr(), par = c(100, -0.1, 2, 1), name = "omegaOff"))
  .cf <- .likPenOffFit(list(est = "focei", control = foceiControl(print = 0L)), likPenalty = .pen)
  .cf <- .cf$omega["eta.cl", "eta.ka"]
  for (.nm in names(.likPenOffCfg)) {
    .cfg <- .likPenOffCfg[[.nm]]
    .c0 <- .likPenOffFit(.cfg)$omega["eta.cl", "eta.ka"]
    .c1 <- .likPenOffFit(.cfg, likPenalty = .pen)$omega["eta.cl", "eta.ka"]
    # pulled toward the target but held short of it by the likelihood
    expect_lt(.c1, .c0 - 0.01, label = .nm)
    expect_gt(.c1, -0.06, label = .nm)
    # emvi is a variational fit: even without the penalty its covariance is 0.009 (mean field) to
    # 0.012 (full) away from focei's, so the penalized ones are held to the same distance
    if (.cfg$est == "emvi") expect_lt(abs(.c1 - .cf), 0.02, label = .nm)
  }
})

test_that("a covariance penalty leaves held and fixed covariances alone", {
  skip_on_cran()
  .pen <- list(nlmixr2LikPenaltySpec(.likPenOffPtr(), par = c(1e4, -0.1, 2, 1), name = "omegaOff"))
  .fixed <- .likPenOmegaBlock |> ini(eta.ka + eta.cl ~ fix(0.6, 0.1, 0.3))
  for (.nm in names(.likPenOffCfg)) {
    .cfg <- .likPenOffCfg[[.nm]]
    # correlations held at zero for the whole run (an absolute iteration count)
    .held <- .cfg
    .held$control$perNoCor <- 1e6
    .f1 <- .likPenOffFit(.held, likPenalty = .pen)
    expect_equal(.f1$omega["eta.cl", "eta.ka"], 0, label = .nm)
    expect_equal(colnames(.f1$omega), c("eta.ka", "eta.cl", "eta.v"), label = .nm)
    .f2 <- suppressWarnings(nlmixr2(
      .fixed,
      nlmixr2data::theo_sd,
      est = .cfg$est,
      control = .cfg$control,
      likPenalty = .pen
    ))
    expect_equal(.f2$omega["eta.cl", "eta.ka"], 0.1, label = .nm)
  }
})
