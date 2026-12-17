#ifndef __CENSRESID_H__
#define __CENSRESID_H__
#include "armahead.h"
#define CENS_OMIT 1
#define CENS_CDF 2
#define CENS_TNORM 3
#define CENS_IPRED 4
#define CENS_PRED 5
#define CENS_EPRED 6

#if defined(__cplusplus)

#include <rxode2ptr.h>
#include "nmMcmcRng.h"
#include "nmSeqSeed.h"
#include "truncNorm.h"

// Gibbs sweeps of npde's censored imputation (npde.cpp), which owns the table
// seeds [seed, seed + nObs * (1 + 2 * NPDE_CENS_SWEEPS))
#define NPDE_CENS_SWEEPS 50

// Seed offset of the residual tables' censored-DV draws: the block after npde's
static inline uint64_t censResidSeedOffset(uint64_t nObs) {
  return nObs * (1 + 2 * (uint64_t)NPDE_CENS_SWEEPS);
}

bool censTruncatedMvnReturnInterestingLimits(arma::vec& dv, arma::vec& dvt,
                                             arma::vec& ipred, arma::vec &ipredt,
                                             arma::vec& pred, arma::vec &predt,
                                             arma::Col<int> &cens, arma::vec &limit,
                                             arma::vec& lambda, arma::vec &yj, arma::vec& low, arma::vec& hi,
                                             arma::vec &lowerLim, arma::vec &upperLim, arma::vec &ri,
                                             bool &doSim, int& censMethod,
                                             arma::uvec &normRelated, arma::uvec &normIdx,
                                             arma::uvec &nonNormIdx, int seed);

// tableControl(seed=) from a residual calculation's options
static inline int censResidSeed(Rcpp::List &opt) {
  if (opt.containsElementNamed("seed")) {
    Rcpp::RObject tmp = opt["seed"];
    if (TYPEOF(tmp) == INTSXP || TYPEOF(tmp) == REALSXP) {
      return Rcpp::as<int>(tmp);
    }
  }
  return 1009;
}

#endif

#endif
