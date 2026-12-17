#ifndef __NLMIXR2EST_OMEGAMAP_H__
#define __NLMIXR2EST_OMEGAMAP_H__
// Closed form for Omega^-1 = U'U from a table of factor cells.  One cell = (theta k, row i, col j,
// transform); off-diagonal cells are the identity, diagonal cells are sqrt (theta^2), log (exp) or
// identity.  A theta shared by several cells (BLOCK SAME) is several cells.  No R objects, no state.
#include <RcppArmadillo.h>
#include <vector>

enum OmegaXf { OMEGA_XF_ID = 0, OMEGA_XF_SQRT = 1, OMEGA_XF_LOG = 2 };

struct OmegaMap {
  int d = 0;       // number of etas
  int ntheta = 0;  // number of distinct thetas
  std::vector<int> k, i, j, xf;  // per cell: theta index, row, column, transform
  size_t size() const { return k.size(); }
};

struct OmegaInvOut {
  arma::mat U, Oi;                 // upper factor and Omega^-1
  double ld5 = 0.0, ld = 0.0;      // 0.5 log|Omega^-1| and log|Omega^-1|
  arma::cube dOi;                  // d Omega^-1 / d theta_k, slice k  (order >= 1)
  arma::vec tr28;                  // 0.5 tr(dOi_k Omega) = d ld5/d theta_k (order >= 1)
  arma::cube d2Oi;                 // slice k * ntheta + l             (order 2)
  arma::mat d2ld5;                 // d2 ld5 / d theta_k d theta_l   (order 2)
};

// pattern: d x d (non-zero = free, as the Omega matrix); same: 0 or the master's row numbers (empty = none);
// diagXform: 1 sqrt, 2 log, 3 identity (rxode2's numbering is mapped by the caller).
OmegaMap omegaMapBuild(const arma::mat &pattern, const arma::ivec &same, int xf);
OmegaInvOut omegaInvCompute(const OmegaMap &m, const arma::vec &theta, int order);
#endif
