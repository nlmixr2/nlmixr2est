#define STRICT_R_HEADER
#include "npde.h"
#include "rxProtect.h"
#include <rxode2ptr.h>
#include "nmMcmcRng.h"
#include "nmSeqSeed.h"
#include "nmParallel.h"
#include <algorithm>
#include <vector>
#include "truncNorm.h"

#ifdef _OPENMP
#include <omp.h>
#endif

arma::Col<int> getSimIdLoc(arma::Col<int>& id, arma::Col<int>& simId,
		      unsigned int &nid, unsigned int &K) {
  int i = 0, n = id.size();
  int lastId=id[0];
  int lastSimId = simId[0];
  int totNobs = 0;
  nid = 1;
  while (i < n && simId[i] == lastSimId) {
    if (lastId != id[i]) {
      nid++;
      lastId = id[i];
    }
    i++; totNobs++;
  }
  K =   id.size() /  totNobs;

  arma::Col<int> idLoc(nid+1);
  // the first subject starts at 0 even when it is the only one
  idLoc[0] = 0;
  unsigned int j = 1;
  lastId = id[0];
  for (i = 1; i < totNobs; i++) {
    if (lastId != id[i]){
      idLoc[j++] = i;
      lastId = id[i];
    }
  }
  idLoc[j] = totNobs;
  return idLoc;
}

arma::mat getSimMatById(arma::Col<int>& idLoc, arma::vec &sim, unsigned int& id,
                        unsigned int& K) {
  int nobs = idLoc[id+1]-idLoc[id];
  int totNobs = idLoc[idLoc.size()-1];
  arma::mat ret(nobs, K);
  for (unsigned int i = 0; i < K; ++i) {
    ret.col(i) = sim(arma::span(i*totNobs + idLoc[id], i * totNobs + idLoc[id+1]-1));
  }
  return ret;
}

arma::mat decorrelateNpdeEigenMat(arma::mat& varsim, unsigned int& warn) {
  arma::vec eigval;
  arma::mat eigvec;
  // This is the bool-returning form of eig_sym(): on failure (e.g. a non-finite
  // varsim from a degenerate fit) it leaves eigval/eigvec empty and returns
  // false, which would silently yield a 0x0 decorrelation matrix and later abort
  // the NPDE matrix multiply. Treat failure as an exception so decorrelateNpdeMat
  // falls through to its cholSE__/diagonal fallbacks.
  // symmatu(): varsim is accumulated from simulated replicates, so its two triangles can
  // differ in the last bits and eig_sym warns "given matrix is not symmetric" (it would
  // then silently use one triangle anyway).  Same guard as the FOCEi Hessian.
  if (!arma::eig_sym(eigval, eigvec, arma::symmatu(varsim), "std")) {
    throw std::runtime_error("eig_sym failed");
  }
  // Symmetric inverse square root V^(-1/2) = Q diag(1/sqrt(d)) Q'; eigenvalues at
  // rounding level are floored (a regularized inverse) rather than inverted.
  double dmax = eigval.max();
  if (!(dmax > 0) || !std::isfinite(dmax)) {
    throw std::runtime_error("no positive eigenvalue");
  }
  double lo = dmax * eigval.n_elem * arma::datum::eps;
  warn = NPDE_DECORRELATE_EIGEN;
  for (unsigned int i = eigval.n_elem; i--;) {
    if (eigval[i] <= lo) {
      eigval[i] = lo;
      warn = NPDE_DECORRELATE_EIGEN_PINV;
    }
  }
  return eigvec * diagmat(1.0 / sqrt(eigval)) * eigvec.t();
}

arma::mat varNpdMat(arma::mat& varsim) {
  // No decorrelation step
  arma::mat ret(varsim.n_rows, varsim.n_cols, fill::zeros);
  for (unsigned int i = varsim.n_rows; i--;) {
    ret(i,i) = 1/sqrt(varsim(i,i));
  }
  return ret;
}

// Returns W with W' V W = I; calculatePD whitens by W'.  With V = U'U (upper
// Cholesky) that is W = inv(U); the eigen fallback's W = V^(-1/2) is symmetric.
arma::mat decorrelateNpdeMat(arma::mat& varsim, unsigned int& warn, unsigned int &id, double &tolChol) {
  arma::mat ch, vYi;
  try {
    ch = chol(varsim);
  } catch (...){
    try {
      return decorrelateNpdeEigenMat(varsim, warn);
    } catch (...){
      try {
        ch = cholSE__(varsim, tolChol);
        warn = NPDE_CHOLSE;
      } catch (...) {
        warn = NPDE_NPD;
        return varNpdMat(varsim);
      }
    }
  }
  try{
    vYi = inv(trimatu(ch));
    if (warn != NPDE_CHOLSE) {
      warn = NPDE_CHOL;
    }
  } catch (...) {
    try {
      vYi = pinv(trimatu(ch));
      if (warn != NPDE_CHOLSE) {
        warn = NPDE_CHOL_PINV;
      } else {
        warn = NPDE_CHOLSE_PINV;
      }
    } catch (...){
      warn = NPDE_NPD;
      return varNpdMat(varsim);
    }
  }
  return vYi;
}



static inline void handleNpdeNAandCalculateEpred(calcNpdeInfoId& ret, unsigned int& K) {
  ret.namat = umat(ret.matsim.n_rows, ret.matsim.n_cols);
  // Replace NA with zeros
  for (unsigned int j = ret.namat.size(); j--;) {
    ret.namat[j] = ISNA(ret.matsim[j]) || std::isnan(ret.matsim[j]);
    if (ret.namat[j]) ret.matsim[j] = 0.0;
  }
  // mean = X/K * K/(K-sum(isNa))
  ret.epredt = mean(ret.matsim, 1) % (K/(K-mean(ret.namat, 1)));
  // Now replace NA with epredt for further calculations
  for (unsigned int i =ret.namat.n_rows; i--;) {
    for (unsigned int j = ret.namat.n_cols; j--;) {
      if (ret.namat(i,j)) {
        ret.matsim(i,j) = ret.epredt[i];
      }
    }
  }
}

static inline void calculatePD(calcNpdeInfoId& ret, unsigned int& id, unsigned int &K, double &tolChol) {
  ret.ydsim = ret.matsim.rows(ret.obs);
  ret.varsim = cov(trans(ret.ydsim));
  ret.ymat = decorrelateNpdeMat(ret.varsim, ret.warn, id, tolChol); // pd= npd
  ret.ymat2 = varNpdMat(ret.varsim); // pd2 = pd
  arma::mat ymatt = trans(ret.ymat);
  ret.ydsim.each_col() -= ret.epredt.elem(ret.obs);
  ret.ydsim2 = ret.ydsim;
  ret.ydsim = ymatt * ret.ydsim;
  ret.ydsim2 = ret.ymat2 * ret.ydsim2;
  ret.ydobs = ymatt * (ret.yobst.elem(ret.obs) - ret.epredt.elem(ret.obs));
  ret.ydobs2 = ret.ymat2 * (ret.yobst.elem(ret.obs) - ret.epredt.elem(ret.obs));
  // sim < obs
  ret.tcomp = ret.ydsim;
  ret.tcomp2 = ret.ydsim2;

  for (unsigned int j = K; j--;) {
    for (unsigned int i = ret.ydsim.n_rows; i--;) {
      ret.tcomp(i, j) = ret.tcomp(i, j) < ret.ydobs[i];
      ret.tcomp2(i, j) = ret.tcomp2(i, j) < ret.ydobs2[i];
    }
  }

  arma::mat pdObs = mean(ret.tcomp, 1);
  arma::mat pdObs2 = mean(ret.tcomp2, 1);

  ret.pd = arma::mat(ret.matsim.n_rows, 1, fill::zeros);
  ret.pd2 = arma::mat(ret.matsim.n_rows, 1, fill::zeros);
  ret.pd.rows(ret.obs) = pdObs;
  ret.pd2.rows(ret.obs) = pdObs2;
}

// EWRES: the observed residual whitened by the simulations' own mean and
// covariance, Sigma^(-1/2) (y - EPRED), by the symmetric inverse square root
// or by the inverse of the lower Cholesky factor.
// NA for a subject with a censored observation or too few simulations (K <= n).
static inline void calculateEwres(calcNpdeInfoId *retp,
                                  const arma::Col<int> &cens,
                                  const arma::Col<int> &evid, unsigned int K,
                                  int ewresMethod) {
  calcNpdeInfoId &ret = *retp;
  ret.ewres = arma::vec(ret.yobst.n_elem);
  ret.ewres.fill(NA_REAL);
  unsigned int n = ret.obs.n_elem;
  if (n == 0 || K <= n) return;
  if (arma::any(cens.elem(arma::find(evid == 0)) != 0)) return;
  arma::vec r = ret.yobst.elem(ret.obs) - ret.epredt.elem(ret.obs);
  arma::mat V = arma::symmatu(ret.varsim);
  arma::vec w;
  if (ewresMethod == EWRES_CHOL) {
    arma::mat L;
    if (!arma::chol(L, V, "lower")) return;
    arma::vec dl = L.diag();
    if (!(dl.min() * dl.min() > dl.max() * dl.max() * n * DBL_EPSILON)) return;
    if (!arma::solve(w, arma::trimatl(L), r)) return;
  } else {
    arma::vec d;
    arma::mat Q;
    if (!arma::eig_sym(d, Q, V, "std")) return;
    if (!(d.min() > d.max() * n * DBL_EPSILON)) return;
    w = Q * ((Q.t() * r) / arma::sqrt(d));
  }
  if (!w.is_finite()) return;
  ret.ewres.elem(ret.obs) = w;
}

static inline void calculateNPDEfromPD(calcNpdeInfoId &ret, unsigned int &K, bool &ties,
                                       arma::vec &ru, arma::vec &ru2) {
  ret.npde = arma::mat(ret.pd.n_rows, 1);
  ret.npd = arma::mat(ret.pd.n_rows, 1);
  if (ties){
    // Ties are allowed
    for (unsigned int j = ret.pd.n_rows; j--;) {
      if (fabs(ret.pd[j]) < DBL_EPSILON){
        ret.pd[j] = 1 / (2.0 * K);
      } else if (fabs(1-ret.pd[j]) < DBL_EPSILON){
        ret.pd[j] = 1 - 1 / (2.0 * K);
      }
      ret.npde[j] = Rf_qnorm5(ret.pd[j], 0.0, 1.0, 1, 0);
      if (fabs(ret.pd2[j]) < DBL_EPSILON){
        ret.pd2[j] = 1 / (2.0 * K);
      } else if (fabs(1-ret.pd2[j]) < DBL_EPSILON){
        ret.pd2[j] = 1 - 1 / (2.0 * K);
      }
      ret.npd[j] = Rf_qnorm5(ret.pd2[j], 0.0, 1.0, 1, 0);
    }
  } else {
    // Ties are discouraged with jitter
    for (unsigned int j = ret.pd.n_rows; j--;) {
      if (fabs(ret.pd[j]) < DBL_EPSILON){
        ret.pd[j] = ru[j] / K;
      } else if (fabs(1-ret.pd[j]) < DBL_EPSILON){
        ret.pd[j] = 1.0 - ru[j] / K;
      } else  {
        ret.pd[j] += ru[j]/K;
      }
      ret.npde[j] = Rf_qnorm5(ret.pd[j], 0.0, 1.0, 1, 0);
      if (fabs(ret.pd2[j]) < DBL_EPSILON){
        ret.pd2[j] = ru[j] / K;
      } else if (fabs(1-ret.pd2[j]) < DBL_EPSILON){
        ret.pd2[j] = 1.0 - ru[j] / K;
      } else  {
        ret.pd2[j] += ru2[j]/K;
      }
      ret.npd[j] = Rf_qnorm5(ret.pd2[j], 0.0, 1.0, 1, 0);
    }
  }
}

// Gibbs sweeps used when a subject has two or more censored observations:
// NPDE_CENS_SWEEPS (censResid.h)

// Censoring interval of a row on the transformed scale; its DV is the LOQ.
static inline void npdeCensBounds(int cens, double dvt, double limit, double lambda,
                                  double yj, double low, double hi,
                                  double &lo, double &up) {
  if (cens == 1) {
    lo = R_FINITE(limit) ? _powerD(limit, lambda, (int) yj, low, hi) : R_NegInf;
    up = dvt;
  } else {
    lo = dvt;
    up = R_FINITE(limit) ? _powerD(limit, lambda, (int) yj, low, hi) : R_PosInf;
  }
  if (ISNAN(lo)) lo = R_NegInf;
  if (ISNAN(up)) up = R_PosInf;
}

// Monotone map between a row's simulated values and normal scores: piecewise
// linear through (sorted sim, qnorm((rank - 0.5)/K)), ties averaged, with
// normal tails (slope 1/sd) past the simulated range.
struct npdeScoreMap {
  std::vector<double> x, z;
  double sd = 0.0;
  bool ok = false;
  void init(const arma::rowvec &sims) {
    arma::vec xs = arma::sort(arma::vec(sims.t()));
    unsigned int K = xs.n_elem;
    x.clear(); z.clear();
    sd = arma::stddev(xs);
    for (unsigned int i = 0; i < K;) {
      unsigned int j = i;
      while (j + 1 < K && xs[j + 1] == xs[i]) ++j;
      x.push_back(xs[i]);
      z.push_back(R::qnorm(((i + j) / 2.0 + 0.5) / K, 0.0, 1.0, 1, 0));
      i = j + 1;
    }
    ok = x.size() >= 2 && sd > 0 && R_FINITE(sd);
  }
  double toZ(double v) const {
    if (!R_FINITE(v)) return v;
    if (v <= x.front()) return z.front() + (v - x.front()) / sd;
    if (v >= x.back()) return z.back() + (v - x.back()) / sd;
    size_t k = std::upper_bound(x.begin(), x.end(), v) - x.begin();
    return z[k - 1] + (z[k] - z[k - 1]) * (v - x[k - 1]) / (x[k] - x[k - 1]);
  }
  double toX(double v) const {
    if (!R_FINITE(v)) return v;
    if (v <= z.front()) return x.front() + (v - z.front()) * sd;
    if (v >= z.back()) return x.back() + (v - z.back()) * sd;
    size_t k = std::upper_bound(z.begin(), z.end(), v) - z.begin();
    return x[k - 1] + (x[k] - x[k - 1]) * (v - z[k - 1]) / (z[k] - z[k - 1]);
  }
};

// A subject's censoring inputs and the global row of its first observation
struct npdeCensRows {
  const arma::Col<int> &cens;
  const arma::vec &limit, &lambda, &yj, &low, &hi;
  unsigned int row0;
  // the transformed-scale interval of the subject's row r, given its dvt
  void bounds(unsigned int r, double dvt, double &l, double &u) const {
    unsigned int g = row0 + r;
    npdeCensBounds(cens[r], dvt, limit[r], lambda[g], yj[g], low[g], hi[g],
                   l, u);
  }
};

// The score map of each observation; splits those with one into the censored
// (cv) and measured (uv) ones.  A censored point mass is imputed as its value.
static void npdeImputeMaps(calcNpdeInfoId *retp, const npdeCensRows &cr,
                           const arma::uvec &o, const arma::mat &sims,
                           std::vector<npdeScoreMap> *mp,
                           std::vector<unsigned int> *cv,
                           std::vector<unsigned int> *uv) {
  calcNpdeInfoId &ret = *retp;
  for (unsigned int i = 0; i < o.n_elem; ++i) {
    unsigned int r = o[i];
    (*mp)[i].init(sims.row(i));
    if ((*mp)[i].ok) {
      (cr.cens[r] != 0 ? cv : uv)->push_back(i);
    } else if (cr.cens[r] != 0) {
      double l, u, x0 = sims(i, 0);
      cr.bounds(r, ret.yobst[r], l, u);
      if (x0 >= l && x0 <= u) ret.yobst[r] = x0;
    }
  }
}

// Normal scores of the simulations (zs) and of the measured values (zy)
static void npdeImputeScores(const calcNpdeInfoId &ret, const npdeCensRows &cr,
                             const arma::uvec &o, const arma::mat &sims,
                             const std::vector<npdeScoreMap> &mp,
                             arma::mat *zs, arma::vec *zy) {
  unsigned int n = o.n_elem;
  zs->zeros(n, sims.n_cols);
  zy->zeros(n);
  for (unsigned int i = 0; i < n; ++i) {
    if (!mp[i].ok) continue;
    for (unsigned int j = 0; j < sims.n_cols; ++j) {
      (*zs)(i, j) = mp[i].toZ(sims(i, j));
    }
    if (cr.cens[o[i]] == 0) (*zy)[i] = mp[i].toZ(ret.yobst[o[i]]);
  }
}

// A start strictly inside the intervals lo <= y <= up of N(m, V): on a corner
// of active bounds no direction may be free.
static arma::vec npdeGibbsStart(const arma::vec &m, const arma::mat &V,
                                const arma::vec &lo, const arma::vec &up) {
  arma::vec y0 = m;
  for (unsigned int k = 0; k < m.n_elem; ++k) {
    double sd = sqrt(V(k, k));
    // a point mass (or an empty interval) stays at its mean
    if (!(lo[k] < up[k]) || !(sd > 1e-8) || !R_FINITE(sd)) continue;
    double a = lo[k], b = up[k];
    if (R_FINITE(a) && R_FINITE(b)) {
      double h = std::min(sd, (b - a) / 4.0);
      a += h;
      b -= h;
    } else {
      if (R_FINITE(a)) a += sd;
      if (R_FINITE(b)) b -= sd;
    }
    y0[k] = std::min(std::max(m[k], a), b);
  }
  return y0;
}

// V = L L' with its pseudo-inverse Li; false when V has no eigen
// decomposition.  A singular V can leave the start y0 outside its support; a
// small ridge makes it reachable while staying inside the intervals.
static bool npdeGibbsFactor(arma::mat *Vp, const arma::vec &y0,
                            const arma::vec &m, arma::mat *L, arma::mat *Li) {
  arma::mat &V = *Vp;
  arma::vec d;
  arma::mat U;
  for (int ridge = 0; ridge < 2; ++ridge) {
    if (!arma::eig_sym(d, U, V)) return false;
    d.transform([](double v) { return v > 0 ? sqrt(v) : 0.0; });
    *L = U * arma::diagmat(d);
    *Li = arma::pinv(*L);
    if (arma::norm(*L * (*Li * (y0 - m)) - (y0 - m)) <=
        1e-8 * (1.0 + arma::norm(y0 - m))) {
      break;
    }
    V.diag() += 1e-8 * std::max(1.0, V.diag().max());
  }
  return true;
}

// Each score given the other censored ones: m_k + b_k'(y_-k - m_-k), var_k
static void npdeGibbsCond(const arma::mat &V, arma::mat *Bk, arma::vec *vk) {
  unsigned int nc = V.n_rows;
  Bk->zeros(nc, nc);
  vk->set_size(nc);
  for (unsigned int k = 0; k < nc; ++k) {
    (*vk)[k] = V(k, k);
    if (nc == 1) continue;
    arma::uvec rest = arma::regspace<arma::uvec>(0, nc - 1);
    rest.shed_row(k);
    arma::rowvec b = V.submat(arma::uvec{k}, rest) * arma::pinv(V.submat(rest, rest));
    Bk->submat(arma::uvec{k}, rest) = b;
    (*vk)[k] -= arma::as_scalar(b * V.submat(rest, arma::uvec{k}));
  }
}

// The truncated censored block of N(m, V) and the Gibbs sampler that draws it
struct npdeGibbs {
  arma::vec m, lo, up, xlo, xup;
  arma::uvec gRow;
  arma::mat L, Li, Bk;
  arma::vec vk, y, w;
  int seed, nObs;
  // the range of whitened coordinate k that keeps y inside the intervals
  bool wRange(unsigned int k, double *wl, double *wu) const {
    const double eps = 1e-12;
    *wl = R_NegInf;
    *wu = R_PosInf;
    for (unsigned int i = 0; i < y.n_elem; ++i) {
      double a = L(i, k);
      if (fabs(a) <= eps) continue;
      double r = y[i] - a * w[k];
      double b1 = (lo[i] - r) / a, b2 = (up[i] - r) / a;
      if (a < 0) std::swap(b1, b2);
      if (b1 > *wl) *wl = b1;
      if (b2 < *wu) *wu = b2;
    }
    return *wl < *wu;
  }
  // a sweep over the whitened coordinates
  void sweepWhite(int sweep) {
    for (unsigned int k = 0; k < y.n_elem; ++k) {
      double wl, wu;
      if (!wRange(k, &wl, &wu)) continue;
      nmSetSeedEng1(nmSeqSeed(seed, (uint64_t)nObs * (1 + 2 * (uint64_t)sweep) + gRow[k]));
      double wk = rxTruncNorm(wl, wu);
      y += L.col(k) * (wk - w[k]);
      w[k] = wk;
    }
  }
  // a sweep over each score from its own conditional
  void sweepOwn(int sweep) {
    const double eps = 1e-12;
    for (unsigned int k = 0; k < y.n_elem; ++k) {
      if (!(vk[k] > eps) || !(lo[k] < up[k])) continue;
      double mk = m[k] + arma::dot(Bk.row(k), y - m);
      double sd = sqrt(vk[k]);
      nmSetSeedEng1(nmSeqSeed(seed, (uint64_t)nObs * (2 + 2 * (uint64_t)sweep) + gRow[k]));
      y[k] = mk + sd * rxTruncNorm((lo[k] - mk) / sd, (up[k] - mk) / sd);
    }
  }
  void run() {
    unsigned int nc = y.n_elem;
    int nSweep = (nc == 1) ? 1 : NPDE_CENS_SWEEPS;
    for (int sweep = 0; sweep < nSweep; ++sweep) {
      sweepWhite(sweep);
      if (nc == 1) break;
      sweepOwn(sweep);
      // keep the whitened coordinates in step with y
      w = Li * (y - m);
    }
  }
};

// The censored scores given the measured ones, N(g.m, V), and their intervals
static void npdeGibbsSetup(const calcNpdeInfoId &ret, const npdeCensRows &cr,
                           const arma::uvec &o, const arma::uvec &cpos,
                           const arma::uvec &upos,
                           const std::vector<npdeScoreMap> &mp,
                           const arma::mat &zs, const arma::vec &zy,
                           npdeGibbs *g, arma::mat *V) {
  arma::vec mu = arma::mean(zs, 1);
  arma::mat S = arma::symmatu(arma::cov(zs.t()));
  g->m = mu.elem(cpos);
  *V = S.submat(cpos, cpos);
  if (upos.n_elem > 0) {
    arma::mat B = S.submat(cpos, upos) * arma::pinv(S.submat(upos, upos));
    g->m += B * (zy.elem(upos) - mu.elem(upos));
    *V = arma::symmatu(*V - B * S.submat(upos, cpos));
  }
  unsigned int nc = cpos.n_elem;
  g->lo.set_size(nc);
  g->up.set_size(nc);
  g->xlo.set_size(nc);
  g->xup.set_size(nc);
  g->gRow.set_size(nc);
  for (unsigned int k = 0; k < nc; ++k) {
    unsigned int i = o[cpos[k]];
    g->gRow[k] = cr.row0 + i;
    cr.bounds(i, ret.yobst[i], g->xlo[k], g->xup[k]);
    g->lo[k] = mp[cpos[k]].toZ(g->xlo[k]);
    g->up[k] = mp[cpos[k]].toZ(g->xup[k]);
  }
}

// Impute a subject's censored observations for NPDE.  See PR #1221 for the
// derivation and the calibration study.
//
// Given what was observed (the measured values y_u and each censored y_c in
// its interval), the true y_c follows the predictive distribution conditional
// on y_u and truncated to the intervals.  A draw from it completes the vector
// as a draw from the untruncated model -- what the untouched simulations
// represent -- so the usual decorrelation and comparison stay calibrated.
// Truncating the simulations instead biases NPDE.
//
// The predictive distribution is a Gaussian copula of the simulations: each
// row is mapped to normal scores through its empirical CDF (npdeScoreMap),
// the scores are taken as multivariate normal, the censored block is
// conditioned on the measured one (Schur complement, valid when singular) and
// drawn truncated by Gibbs sampling, then mapped back through the empirical
// quantiles.  Each sweep updates the whitened coordinates (Rodriguez-Yam,
// Davis and Scharf 2004), which handles strong correlation, then each score
// from its own conditional, which handles a narrow neighbouring interval.  A
// row whose simulations are all equal is a point mass: it is imputed as that
// value and conditions nothing.
//
// Global row r is seeded with seed + nObs*(1 + 2*sweep) + r for its whitened
// update and seed + nObs*(2 + 2*sweep) + r for its own; the seeds below
// seed + nObs belong to the jitter uniforms.
static inline void imputeCensNpde(calcNpdeInfoId *retp,
                                  const arma::Col<int> &cens,
                                  const arma::vec &limit,
                                  const arma::vec &lambda, const arma::vec &yj,
                                  const arma::vec &low, const arma::vec &hi,
                                  unsigned int row0, int seed, int nObs) {
  calcNpdeInfoId &ret = *retp;
  arma::uvec o = arma::conv_to<arma::uvec>::from(ret.obs);
  if (!arma::any(cens.elem(o) != 0)) return;
  const npdeCensRows cr{cens, limit, lambda, yj, low, hi, row0};
  arma::mat sims = ret.matsim.rows(o);
  std::vector<npdeScoreMap> mp(o.n_elem);
  std::vector<unsigned int> cv, uv;
  npdeImputeMaps(&ret, cr, o, sims, &mp, &cv, &uv);
  if (cv.empty()) return;
  arma::uvec cpos = arma::conv_to<arma::uvec>::from(cv);
  arma::uvec upos = arma::conv_to<arma::uvec>::from(uv);
  arma::mat zs;
  arma::vec zy;
  npdeImputeScores(ret, cr, o, sims, mp, &zs, &zy);
  npdeGibbs g;
  g.seed = seed;
  g.nObs = nObs;
  arma::mat V;
  npdeGibbsSetup(ret, cr, o, cpos, upos, mp, zs, zy, &g, &V);
  // y = m + L w with w ~ N(0, I) truncated so that lo <= y <= up
  arma::vec y0 = npdeGibbsStart(g.m, V, g.lo, g.up);
  if (!npdeGibbsFactor(&V, y0, g.m, &g.L, &g.Li)) return;
  g.w = g.Li * (y0 - g.m);
  g.y = g.m + g.L * g.w;
  npdeGibbsCond(V, &g.Bk, &g.vk);
  g.run();
  for (unsigned int k = 0; k < cpos.n_elem; ++k) {
    double v = std::min(std::max(g.y[k], g.lo[k]), g.up[k]);
    if (!R_FINITE(v)) continue;
    // the score map's round trip can step past a bound by round-off
    double x = mp[cpos[k]].toX(v);
    ret.yobst[o[cpos[k]]] = std::min(std::max(x, g.xlo[k]), g.xup[k]);
  }
}

calcNpdeInfoId calcNpdeId(arma::Col<int>& idLoc, arma::vec &sim,
                          arma::vec &dvt, arma::Col<int> &evidIn, arma::Col<int> &censIn, arma::vec &limitIn,
                          int &censMethod,
                          unsigned int& id,
                          unsigned int& K, double &tolChol, bool &ties,
                          arma::vec &ruIn, arma::vec &ru2In,
                          arma::vec &lambda, arma::vec &yj, arma::vec &hi, arma::vec &low,
                          int seed, int nObs, int ewresMethod) {
  calcNpdeInfoId ret;
  ret.matsim = getSimMatById(idLoc, sim, id, K);
  // transformed y observations
  ret.yobst = dvt(span(idLoc[id], idLoc[id+1]-1));
  arma::vec ru = ruIn(span(idLoc[id], idLoc[id+1]-1));
  arma::vec ru2 = ru2In(span(idLoc[id], idLoc[id+1]-1));
  arma::Col<int> cens = censIn(span(idLoc[id], idLoc[id+1]-1));
  arma::vec limit = limitIn(span(idLoc[id], idLoc[id+1]-1));
  arma::Col<int> evid = evidIn(span(idLoc[id], idLoc[id+1]-1));
  handleNpdeNAandCalculateEpred(ret, K);
  unsigned int row0 = idLoc[id];
  if (censMethod == CENS_OMIT) {
    // censored rows are left out of the decorrelation and get no NPDE
    ret.obs = find(evid == 0 && cens == 0);
  } else {
    ret.obs = find(evid == 0);
    imputeCensNpde(&ret, cens, limit, lambda, yj, low, hi, row0, seed, nObs);
  }
  calculatePD(ret, id, K, tolChol);
  calculateEwres(&ret, cens, evid, K, ewresMethod);
  calculateNPDEfromPD(ret, K, ties, ru, ru2);
  ret.epred = arma::vec(ret.yobst.size());
  ret.yobs = arma::vec(ret.yobst.size());
  ret.eres = arma::vec(ret.yobst.size());
  for (unsigned int j = ret.yobst.size(); j--; ) {
    // Transfer back to original scale ie log(x) -> exp(log(x))
    unsigned int g = row0 + j;
    ret.epred[j] = _powerDi(ret.epredt[j], lambda[g], (int) yj[g], low[g], hi[g]);
    if (censMethod == CENS_EPRED && cens[j] != 0) {
      ret.yobst[j] = ret.epredt[j];
    }
    ret.yobs[j] = _powerDi(ret.yobst[j], lambda[g], (int) yj[g], low[g], hi[g]);
    ret.eres[j] = ret.yobs[j] - ret.epred[j];
    if (censMethod == CENS_OMIT && cens[j] != 0) {
      ret.yobs[j] = NA_REAL;
      ret.epred[j] = NA_REAL;
      ret.eres[j] = NA_REAL;
      ret.npde[j] = NA_REAL;
      ret.npd[j] = NA_REAL;
      ret.pd[j] = NA_REAL;
      ret.pd2[j] = NA_REAL;
    } else if (evid[j] != 0) {
      ret.yobs[j] = NA_REAL;
      ret.eres[j] = NA_REAL;
      ret.npde[j] = NA_REAL;
      ret.npd[j] = NA_REAL;
      ret.pd[j] = NA_REAL;
      ret.pd2[j] = NA_REAL;
    }
  }
  return ret;
}

// The ids of the subjects whose decorrelation ended in `code`, comma
// separated; returns their share of all subjects.
static inline double npdeWarnIds(const arma::Col<int> &warn, int code,
                                 std::string *ids) {
  int n = 0;
  for (unsigned int curid = 0; curid < warn.size(); ++curid) {
    if (warn[curid] != code) continue;
    if (n++ > 0) *ids += ", ";
    *ids += rxGetId(curid);
  }
  return (double)n / (double)warn.size();
}

static void npdeReportWarnings(const arma::Col<int> &warn) {
  std::string s;
  double r = npdeWarnIds(warn, NPDE_CHOL_PINV, &s);
  if (s != "") {
    Rf_warningcall(R_NilValue, _("npde decorrelation used Cholesky pseudo-inverse for %.1f%%, id: %s"), r*100, s.c_str());
  }
  s.clear();
  r = npdeWarnIds(warn, NPDE_DECORRELATE_EIGEN, &s);
  if (s != "") {
    Rf_warningcall(R_NilValue, _("npde decorrelation used Eigen-values for %.1f%%, id: %s"), r*100, s.c_str());
  }
  s.clear();
  r = npdeWarnIds(warn, NPDE_DECORRELATE_EIGEN_PINV, &s);
  if (s != "") {
    Rf_warningcall(R_NilValue, _("npde decorrelation used Eigen-value pseudo-inverse for %.1f%%, id: %s"), r*100, s.c_str());
  }
  s.clear();
  r = npdeWarnIds(warn, NPDE_CHOLSE, &s);
  if (s != "") {
    Rf_warningcall(R_NilValue, _("npde decorrelation used generalized Cholesky for %.1f%%, id: %s"), r*100, s.c_str());
  }
  s.clear();
  r = npdeWarnIds(warn, NPDE_CHOLSE_PINV, &s);
  if (s != "") {
    Rf_warningcall(R_NilValue, _("npde decorrelation used generalized Cholesky pseudo inverse for %.1f%%, id: %s"), r*100, s.c_str());
  }
  s.clear();
  r = npdeWarnIds(warn, NPDE_NPD, &s);
  if (s != "") {
    Rf_warningcall(R_NilValue, _("npde decorrelation failed (return normalized prediction discrepancies) for %.1f%% id: %s"), r*100, s.c_str());
  }
}

// The decorrelation matrix W and its warn code for a covariance V; eigen=TRUE
// skips the Cholesky attempt (used by the tests to reach the fallback)
extern "C" SEXP _nlmixr2est_npdeDecorrelate(SEXP vIn, SEXP eigenIn) {
  BEGIN_RCPP
  arma::mat V = as<arma::mat>(vIn);
  unsigned int warn = NPDE_NPD, id = 0;
  double tolChol = 6.055454e-06;
  arma::mat W;
  if (as<bool>(eigenIn)) {
    W = decorrelateNpdeEigenMat(V, warn);
  } else {
    W = decorrelateNpdeMat(V, warn, id, tolChol);
  }
  return List::create(_["W"] = W, _["warn"] = (int)warn);
  END_RCPP
}

// The option `name` of npdeCalc()'s list when it is of R type `type`
template <typename T>
static T npdeOpt1(const List &opt, const char *name, int type, T def) {
  if (!opt.containsElementNamed(name)) return def;
  RObject tmp = opt[name];
  return TYPEOF(tmp) == type ? as<T>(tmp) : def;
}

// An integer input, or zeros when it is NULL
static arma::Col<int> npdeIntOrZeros(SEXP in, int len) {
  if (Rf_isNull(in)) return arma::Col<int>(len, fill::zeros);
  return as<arma::Col<int>>(in);
}

extern "C" SEXP _nlmixr2est_npdeCalc(SEXP npdeSim, SEXP dvIn, SEXP evidIn, SEXP censIn, SEXP limitIn, SEXP npdeOpt) {
  BEGIN_RCPP
  rxProtect rx_protect;
  if (TYPEOF(npdeSim) != VECSXP) {
    stop("npdeSim needs to be a data.frame");
  }
  List opt = as<List>(npdeOpt);
  double tolChol = npdeOpt1<double>(opt, "tolChol", REALSXP, 6.055454e-06);
  bool ties = npdeOpt1<bool>(opt, "ties", LGLSXP, false);
  int censMethod = npdeOpt1<int>(opt, "censMethod", INTSXP, CENS_TNORM);
  int ewresMethod = npdeOpt1<int>(opt, "ewresMethod", INTSXP, EWRES_EIGEN);

  int dvLen = Rf_length(dvIn);
  arma::vec dv  = arma::vec(REAL(dvIn), dvLen, false, true);
  //arma::vec npde(REAL(npdeSEXP), dv.size(), false, true);
  SEXP s0 = rx_protect.protect(VECTOR_ELT(npdeSim, 0));
  int simLen = Rf_length(s0);
  if (simLen == 0) {
    // rx_protect (rxProtect RAII) unprotects on scope exit, including when
    // stop() throws, so no manual UNPROTECT is needed here.
    stop("npdeCalc: simulation input has zero rows");
  }
  List npdeSimL = as<List>(npdeSim);
  int nsim = getDfColIndex(npdeSimL, "sim");
  arma::Col<int> aSimIdVec(INTEGER(s0), simLen, false, true);
  arma::Col<int> aIdVec(INTEGER(VECTOR_ELT(npdeSim, 1)), simLen, false, true);
  unsigned int nid, K;
  arma::Col<int> idLoc = getSimIdLoc(aIdVec, aSimIdVec, nid, K);
  // every subject's span indexes the observations below, so a simulation
  // with other subjects or rows than the data's would read past them
  if ((int)idLoc[nid] != dvLen || (int)(K * idLoc[nid]) != simLen) {
    stop("npdeCalc: the simulation has %d observations per sample (%d samples, %d rows), but the data %d",
         (int)idLoc[nid], (int)K, simLen, dvLen);
  }
  arma::vec sim(REAL(VECTOR_ELT(npdeSim, nsim)), simLen, false, true);
  arma::vec lambda(REAL(VECTOR_ELT(npdeSim, nsim+1)), simLen, false, true);
  arma::vec yj(REAL(VECTOR_ELT(npdeSim, nsim+2)), simLen, false, true);
  arma::vec low(REAL(VECTOR_ELT(npdeSim, nsim+3)), simLen, false, true);
  arma::vec hi(REAL(VECTOR_ELT(npdeSim, nsim+4)), simLen, false, true);
  arma::vec dvt(dvLen);
  // dv -> dv transform
  for (unsigned int i = dvLen; i--; ) {
    // powerDi for log-normal transfers dv = log(dv)
    dvt[i] = _powerD(dv[i], lambda[i], (int) yj[i], low[i], hi[i]);
  }
  // sim -> sim transform; simulation is on untransformed scale
  for (unsigned int i = simLen; i--;) {
    sim[i] = _powerD(sim[i], lambda[i], (int) yj[i], low[i], hi[i]);
  }
  arma::Col<int> cens = npdeIntOrZeros(censIn, dvLen);
  arma::Col<int> evid = npdeIntOrZeros(evidIn, dvLen);
  arma::vec limit;
  int hasLimit=0;
  getLimitFromInput(limitIn, dvLen, limit, hasLimit);

  // threefry uniforms, one seed per observation (tableControl(seed=) + row),
  // drawn serially before the parallel per-subject loop
  const int npdeSeed = opt.containsElementNamed("seed") ? as<int>(opt["seed"]) : 1009;
  const int nObs = idLoc[idLoc.size() - 1];
  arma::vec ru(nObs), ru2(nObs);
  for (int i = 0; i < nObs; ++i) {
    nmSeqSeedSet(npdeSeed, 0u, (uint64_t)i);
    ru[i] = rxUnifEng(0.0, 1.0);
    ru2[i] = rxUnifEng(0.0, 1.0);
  }
  setRxThreadId(-1);

  SEXP npdeSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP npdSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP pdeSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP pdSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP epredSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP dvSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP eresSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  SEXP ewresSEXP = rx_protect.protect(Rf_allocVector(REALSXP, dvLen));
  arma::vec npde(REAL(npdeSEXP), dvLen, false, true);
  arma::vec npd(REAL(npdSEXP), dvLen, false, true);
  arma::vec pde(REAL(pdeSEXP), dvLen, false, true);
  arma::vec pd(REAL(pdSEXP), dvLen, false, true);
  arma::vec epred(REAL(epredSEXP), dvLen, false, true);
  arma::vec dvf(REAL(dvSEXP), dvLen, false, true);
  arma::vec eres(REAL(eresSEXP), dvLen, false, true);
  arma::vec ewres(REAL(ewresSEXP), dvLen, false, true);
  arma::Col<int> warn(idLoc.size()-1);

  // initialize for CRAN's valgrind
  npde.zeros();
  npd.zeros();
  pde.zeros();
  pd.zeros();
  epred.zeros();
  dvf.zeros();
  eres.zeros();
  ewres.zeros();

  {
    int _nid = (int)(idLoc.size() - 1);
    int _cores = 1;
    bool _doParallel = false;
#ifdef _OPENMP
    // Get rxode2 thread count; called here in R context, before any OMP region
    Rcpp::Function _rxGetThreads = Rcpp::Environment::namespace_env("rxode2")["getRxThreads"];
    _cores = Rcpp::as<int>(_rxGetThreads(false));
    _doParallel = (_cores > 1);
#endif
    nmForEach<nmRxThreadScope>(_nid, _cores, _doParallel, [&](int _curid) {
      unsigned int curid = (unsigned int)_curid;
      // A C++ exception must never escape this OMP region -- doing so calls
      // std::terminate() and aborts R. Any per-subject numerical failure (e.g. a
      // degenerate simulated covariance) is caught here and that subject's npde
      // is set NA instead.
      try {
        calcNpdeInfoId idInfo = calcNpdeId(idLoc, sim, dvt, evid, cens, limit, censMethod, curid, K, tolChol, ties, ru, ru2,
                                           lambda, yj, hi, low, npdeSeed, nObs, ewresMethod);
        npde(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.npde;
        npd(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.npd;
        pde(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.pd;
        pd(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.pd2;
        epred(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.epred;
        dvf(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.yobs;
        eres(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.eres;
        ewres(span(idLoc[curid], idLoc[curid+1]-1)) = idInfo.ewres;
        warn[curid] = idInfo.warn;
      } catch (...) {
        npde(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        npd(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        pde(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        pd(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        epred(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        dvf(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        eres(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        ewres(span(idLoc[curid], idLoc[curid+1]-1)).fill(NA_REAL);
        warn[curid] = NPDE_NPD;
      }
    });
  }
  npdeReportWarnings(warn);

  List ret(7);
  // epred, eres, npde, dv
  ret[0] = List::create(_["EPRED"]=epred);
  ret[1] = List::create(_["ERES"]=eres);
  ret[2] = List::create(_["NPDE"]=npde);
  ret[3] = List::create(_["NPD"]=npd);
  ret[4] = List::create(_["PDE"]=pde);
  ret[5] = List::create(_["PD"]=pd);
  ret[6] = List::create(_["EWRES"] = ewres);
  SEXP ret2 = rx_protect.protect(dfCbindList(wrap(ret)));
  return List::create(dvf, ret2);
  END_RCPP
 }
