// Per-subject analytic (f,R) kernels.  The FOCEI/FOCE/AGQ outer-gradient kernels are
// called from gradPooledCore (inner.cpp); the observed-information R kernels back the
// analytic covariance (foceiRAllFR_ / foceiRAllFoceFR_) and the analytic outer Hessian.
// Each does one subject's O(neta^2 * nobs) tensor contractions (H/Ht/N/dHtD/etaP); the
// gradient kernels return the length-np gradient of the objective (-2*logLik) plus etaP
// (d eta*/d p, Eq 46).
//
// Param order: nth structural theta, nsg residual sigma, nom Omega (Cholesky) params.
// dirTh is 1-based (a mu-ref theta reuses its eta's direction).
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "rxomp.h"
#include "nmParallelCore.h"
#include "foceiGrad.h"
#include "censEst.h"   // censNormalPartials: exact censored rho(f,R) partials (M2/M3/M4)
using namespace arma;

// Exact score partials rf..rRR of every censored (M2/M3/M4) obs -- censv[o]!=0 or a finite
// limv[o] -- then fn(o, cp) with all of its order-3 censNormalPartials cp[0..8].
template <typename F>
static inline void censObsPartials(const arma::ivec& censv, const arma::vec& limv,
                                   const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv, int nobs,
                                   arma::vec& rf, arma::vec& rR, arma::vec& rff, arma::vec& rfR, arma::vec& rRR,
                                   F fn) {
  if ((int)censv.n_elem != nobs) return;
  for (int o = 0; o < nobs; o++) {
    double lim = limv.n_elem == (unsigned) nobs ? limv[o] : R_NegInf;
    if (censv[o] == 0 && !(R_FINITE(lim) && !ISNA(lim))) continue;
    double cp[9] = {0.0};
    censNormalPartials((double)censv[o], yv[o], lim, fv[o], Rv[o], 3, cp);
    rf[o] = cp[0];  rR[o] = cp[1];  rff[o] = cp[2];  rfR[o] = cp[3];  rRR[o] = cp[4];
    fn(o, cp);
  }
}

// Fill the per-observation determinant coefficients dff/dfr/drr (2nd order) and their
// (f,R) partials p_fff/p_ffR/p_frf/p_fRR/p_RRR (3rd order), plus override the score/realized-H
// partials rf/rR/rff/rfR/rRR for censored observations.  Normal obs keep the Gaussian
// expected-info determinant (dff=1/R, dfr=0, drr=0.5/R^2; p_ffR=-1/R^2, p_RRR=-1/R^3,
// rest 0).  Censored obs always get the censored realized 2nd derivs (rf..rRR); the
// determinant coeffs follow only under censOption "laplace" (1) -- "gauss" (0) keeps the
// Gaussian determinant.
//
// p_frf = d(dfr)/df is carried separately from p_ffR = d(dff)/dR.  The two agree only when
// (dff,dfr,drr) are second partials of a potential, which the censored laplace determinant is
// (cp[2..4] are exact 2nd derivs of the censored log-density, cp[5..8] their 3rd derivs) and
// the Gauss-Newton expected-info determinant is not: there dfr is identically zero in f and R,
// so d(dfr)/df = 0 while d(dff)/dR = -1/R^2.
static inline void censGradCoefs(const arma::ivec& censv, const arma::vec& limv,
                                 const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                 int censOpt, int nobs,
                                 arma::vec& rf, arma::vec& rR, arma::vec& rff, arma::vec& rfR, arma::vec& rRR,
                                 arma::vec& dff, arma::vec& dfr, arma::vec& drr,
                                 arma::vec& pfff, arma::vec& pffR, arma::vec& pfRR, arma::vec& pRRR,
                                 arma::vec& pfrf) {
  // normal defaults for the determinant coeffs
  dff = 1.0 / Rv;  dfr = arma::zeros<arma::vec>(nobs);  drr = 0.5 / square(Rv);
  pfff = arma::zeros<arma::vec>(nobs);  pffR = -1.0 / square(Rv);
  pfRR = arma::zeros<arma::vec>(nobs);  pRRR = -1.0 / pow(Rv, 3);
  pfrf = arma::zeros<arma::vec>(nobs);   // dfr == 0 in f and R, so d(dfr)/df = 0 (not p_ffR)
  censObsPartials(censv, limv, fv, yv, Rv, nobs, rf, rR, rff, rfR, rRR, [&](int o, const double *cp) {
    if (censOpt != 1) return;   // laplace: exact censored determinant
    dff[o] = cp[2];  dfr[o] = cp[3];  drr[o] = cp[4];
    pfff[o] = cp[5]; pffR[o] = cp[6]; pfRR[o] = cp[7]; pRRR[o] = cp[8];
    pfrf[o] = cp[6];   // censored determinant is integrable, so d(dfr)/df = p_ffR
  });
}

// Overwrite the per-obs rho SCORE partials (1st..3rd order) with the exact censored
// (M2/M3/M4) values on censored observations; normal obs keep the Gaussian forms.  Used by
// the (f,R) covariance score terms (Gdd/N/Tn -> the true inner Hessian and its parameter
// chain).  The Laplace-determinant block (Ht/dHtD/d2HtDD) stays Gauss-Newton, matching the
// default censOption="gauss" fit; a laplace-censored cov (censored determinant) bows out to
// FD in R.  rfff is Gaussian-zero.
static inline void censScoreCoefs(const arma::ivec& censv, const arma::vec& limv,
                                  const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv, int nobs,
                                  arma::vec& rf, arma::vec& rR, arma::vec& rff, arma::vec& rfR, arma::vec& rRR,
                                  arma::vec& rffR, arma::vec& rfRR, arma::vec& rRRR, arma::vec& rfff) {
  rfff = arma::zeros<arma::vec>(nobs);            // Gaussian rho has rho_fff = 0
  censObsPartials(censv, limv, fv, yv, Rv, nobs, rf, rR, rff, rfR, rRR, [&](int o, const double *cp) {
    rfff[o] = cp[5]; rffR[o] = cp[6]; rfRR[o] = cp[7]; rRRR[o] = cp[8];
  });
}

// The eta block shared by the FOCEI kernel and its adjoint seeds: the per-observation
// rho(f,R,y) partials (normal; censored obs overridden), the determinant coefficients
// dff/dfr/drr and their (f,R) partials, the exact inner Hessian H, the determinant
// Hessian Ht (eta x eta) and the inner score (zero when not requested).
struct FoceiEtaBlock {
  vec rf, rR, rff, rfR, rRR, dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf;
  mat H, Ht;
  vec innerScore;
};
// A / AR NULL: the first-order block (no second-order output terms: the first-order
// route's H = Oi + H1 + C and the exact Ht), with no nobs x neta x neta zero cubes
static void foceiEtaBlock(const arma::mat& a, const arma::cube* A,
                          const arma::mat& aR, const arma::cube* AR,
                          const arma::ivec& censv, const arma::vec& limv, int censOpt,
                          const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                          const arma::vec& ehat, const arma::mat& Oi, int neta, bool innerScore_,
                          FoceiEtaBlock &b) {
  const int nobs = (int)a.n_rows;
  // per-observation rho(f,R,y) partials (normal); censored obs override rf..rRR below
  vec res = yv - fv;
  b.rf = -res / Rv; b.rR = 0.5 * (1.0 / Rv - square(res) / square(Rv));
  b.rff = 1.0 / Rv; b.rfR = res / square(Rv);
  b.rRR = 0.5 * (-1.0 / square(Rv) + 2.0 * square(res) / pow(Rv, 3));
  // determinant coefficients dff/dfr/drr (+ 3rd-order coeff partials pfff/pffR/pfRR/pRRR);
  // normal = Gauss-Newton expected info, censored+laplace = exact censored 2nd derivative.
  censGradCoefs(censv, limv, fv, yv, Rv, censOpt, nobs,
                b.rf, b.rR, b.rff, b.rfR, b.rRR, b.dff, b.dfr, b.drr, b.pfff, b.pffR, b.pfRR, b.pRRR, b.pfrf);
  const vec &rf = b.rf, &rR = b.rR, &rff = b.rff, &rfR = b.rfR, &rRR = b.rRR;
  const vec &dff = b.dff, &dfr = b.dfr, &drr = b.drr;
  // exact inner Hessian H (eta x eta) and determinant Ht
  b.H = Oi; b.Ht = Oi;
  // first-order block: the second-order terms are exact zeros (adding them changes no bit);
  // symmetric, so the upper triangle is mirrored
  const bool sym = A == nullptr || AR == nullptr;
  for (int l = 0; l < neta; l++)
    for (int m = sym ? l : 0; m < neta; m++) {
      double sh = 0.0, sht = 0.0;
      for (int o = 0; o < nobs; o++) {
        if (sym) {
          sh += rff[o] * a(o, l) * a(o, m) + rfR[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
            rRR[o] * aR(o, l) * aR(o, m);
        } else {
          sh += rff[o] * a(o, l) * a(o, m) + rfR[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
            rRR[o] * aR(o, l) * aR(o, m) + rf[o] * (*A)(o, l, m) + rR[o] * (*AR)(o, l, m);
        }
        sht += dff[o] * a(o, l) * a(o, m) + dfr[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
          drr[o] * aR(o, l) * aR(o, m);
      }
      b.H(l, m) += sh; b.Ht(l, m) += sht;
      if (sym && m != l) { b.H(m, l) += sh; b.Ht(m, l) += sht; }
    }
  // Finite inner tolerances leave a nonzero score: carry the ETA response
  // through the likelihood as well as the determinant. At the mode this vanishes.
  // Off by request for an eta that is not an inner mode (the VAE encoder's).
  b.innerScore.zeros(neta);
  if (innerScore_) {
    b.innerScore = Oi * ehat;
    for (int l = 0; l < neta; l++)
      for (int o = 0; o < nobs; o++)
        b.innerScore[l] += rf[o] * a(o, l) + rR[o] * aR(o, l);
  }
}

// dHt/d(direction s) (moving mode s=eta and explicit theta columns)
// d(dff)/ddir_s = pfff*a(s) + pffR*aR(s); d(dfr)/ddir_s = pfrf*a(s) + pfRR*aR(s);
// d(drr)/ddir_s = pfRR*a(s) + pRRR*aR(s)  (coeff (f,R) partials chained through dir s).
// The f-partial of dfr is pfrf, not pffR -- they differ for the Gauss-Newton
// determinant, where dfr is identically zero (see censGradCoefs).
// These are indexed (o, s) only, so compute them once per s instead of inside the l/m
// loops, which recomputed them neta^2 times per (s, o).
static mat foceiDHt(const FoceiEtaBlock &b, const arma::mat& a, const arma::cube& A,
                    const arma::mat& aR, const arma::cube& AR, int neta, int s) {
  const int nobs = (int)a.n_rows;
  vec ddff(nobs), ddfr(nobs), ddrr(nobs);
  for (int o = 0; o < nobs; o++) {
    ddff[o] = b.pfff[o] * a(o, s) + b.pffR[o] * aR(o, s);
    ddfr[o] = b.pfrf[o] * a(o, s) + b.pfRR[o] * aR(o, s);
    ddrr[o] = b.pfRR[o] * a(o, s) + b.pRRR[o] * aR(o, s);
  }
  mat D(neta, neta, fill::zeros);
  for (int l = 0; l < neta; l++)
    for (int m = 0; m < neta; m++) {
      double v = 0.0;
      for (int o = 0; o < nobs; o++) {
        v += ddff[o] * a(o, l) * a(o, m) + b.dff[o] * (A(o, l, s) * a(o, m) + a(o, l) * A(o, m, s)) +
          ddfr[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
          b.dfr[o] * (A(o, l, s) * aR(o, m) + a(o, l) * AR(o, m, s) + AR(o, l, s) * a(o, m) + aR(o, l) * A(o, m, s)) +
          ddrr[o] * aR(o, l) * aR(o, m) + b.drr[o] * (AR(o, l, s) * aR(o, m) + aR(o, l) * AR(o, m, s));
      }
      D(l, m) = v;
    }
  return D;
}

// The residual sigma pieces (df/dsigma=0): the eta x sigma block Nsg and dHt/dsigma_k.
// sigma moves R only: d(dff)/dsig = pffR*Rsig, d(dfr)/dsig = pfRR*Rsig, d(drr)/dsig =
// pRRR*Rsig; aR moves via RsigDir, a is fixed.
static void foceiSigBlock(const FoceiEtaBlock &b, const arma::mat& a, const arma::mat& aR,
                          const arma::mat& Rsig, const arma::cube& RsigDir, const arma::ivec& sigCol,
                          int neta, int nsg, arma::mat& Nsg, std::vector<arma::mat>& dHtSg) {
  const int nobs = (int)a.n_rows;
  const vec &rR = b.rR, &rfR = b.rfR, &rRR = b.rRR, &dfr = b.dfr, &drr = b.drr;
  const vec &pffR = b.pffR, &pfRR = b.pfRR, &pRRR = b.pRRR;
  Nsg.zeros(neta, nsg);
  for (int l = 0; l < neta; l++)
    for (int k = 0; k < nsg; k++) {
      int c = sigCol[k] - 1; double s = 0.0;
      for (int o = 0; o < nobs; o++)
        s += rfR[o] * a(o, l) * Rsig(o, c) + rRR[o] * aR(o, l) * Rsig(o, c) + rR[o] * RsigDir(o, l, c);
      Nsg(l, k) = s;
    }
  dHtSg.assign(nsg, mat());
  vec sdff(nobs), sdfr(nobs), sdrr(nobs);
  for (int k = 0; k < nsg; k++) {
    int c = sigCol[k] - 1; mat D(neta, neta, fill::zeros);
    for (int o = 0; o < nobs; o++) {
      sdff[o] = pffR[o] * Rsig(o, c); sdfr[o] = pfRR[o] * Rsig(o, c); sdrr[o] = pRRR[o] * Rsig(o, c);
    }
    for (int l = 0; l < neta; l++)
      for (int m = 0; m < neta; m++) {
        double v = 0.0;
        for (int o = 0; o < nobs; o++) {
          v += sdff[o] * a(o, l) * a(o, m) +
            sdfr[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
            dfr[o] * (a(o, l) * RsigDir(o, m, c) + RsigDir(o, l, c) * a(o, m)) +
            sdrr[o] * aR(o, l) * aR(o, m) + drr[o] * (RsigDir(o, l, c) * aR(o, m) + aR(o, l) * RsigDir(o, m, c));
        }
        D(l, m) = v;
      }
    dHtSg[k] = D;
  }
}

// (f,R) FOCEI per-subject outer gradient.
// The prediction f and the variance R are independent solved quantities: a/A are the
// prediction sensitivities, aR/AR the variance sensitivities, and a residual sigma is a
// pseudo-direction (df/dsigma=0, dR/dsigma=Rsig).  The rho(f,R,y) partials are
// model-independent closed forms computed here from f/y/R, so ANY variance structure works.
// Writes g_out (np) and etaP_out (neta x np).
void foceiGradSubjectFR_(const arma::mat& a, const arma::cube& A,
                         const arma::mat& aR, const arma::cube& AR,
                         const arma::mat& Rsig, const arma::cube& RsigDir,
                         const arma::mat& dvSens,
                         const arma::ivec& censv, const arma::vec& limv, int censOpt,
                         const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                         const arma::vec& ehat, const arma::mat& Oi,
                         const arma::cube& dOiEst, const arma::vec& tr28,
                         int neta, int nth, int nsg, int nom,
                         const arma::ivec& dirTh, const arma::ivec& sigCol,
                         arma::vec& g_out, arma::mat& etaP_out, bool innerScore_) {
  const int nobs = (int)a.n_rows;
  const int ndir = (int)a.n_cols;
  const int np = nth + nsg + nom;
  // DV-transform chain (estimated boxCox/yeoJohnson lambda): a lambda DIRECTION also
  // moves the DV (y'=tbs(DV,lambda)), so the residual pred sensitivity is a-dvSens
  // (dvSens=dy'/dlambda, nonzero only in the lambda column; the determinant keeps pred a).
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  // rho partials, determinant coefficients, exact inner Hessian H and determinant Ht
  FoceiEtaBlock b;
  foceiEtaBlock(a, &A, aR, &AR, censv, limv, censOpt, fv, yv, Rv, ehat, Oi, neta, innerScore_, b);
  const vec &rf = b.rf, &rR = b.rR, &rff = b.rff, &rfR = b.rfR, &rRR = b.rRR;
  const mat &H = b.H, &Ht = b.Ht;
  // N (eta x dir)
  mat N(neta, ndir, fill::zeros);
  for (int l = 0; l < neta; l++) {
    for (int d = 0; d < ndir; d++) {
      double s = 0.0;
      for (int o = 0; o < nobs; o++) {
        double ad = hasDv ? a(o, d) - dvSens(o, d) : a(o, d);  // residual pred sensitivity
        s += rff[o] * a(o, l) * ad + rfR[o] * (a(o, l) * aR(o, d) + aR(o, l) * ad) +
          rRR[o] * aR(o, l) * aR(o, d) + rf[o] * A(o, l, d) + rR[o] * AR(o, l, d);
      }
      N(l, d) = s;
    }
  }
  mat HiM = inv(H), Hti = inv(Ht);
  mat Nsg; std::vector<mat> dHtSg;
  foceiSigBlock(b, a, aR, Rsig, RsigDir, sigCol, neta, nsg, Nsg, dHtSg);
  // dHt/d(direction s) for every direction
  std::vector<mat> dHtD(ndir);
  for (int s = 0; s < ndir; s++) dHtD[s] = foceiDHt(b, a, A, aR, AR, neta, s);
  auto Mcol = [&](int pp) {
    vec r(neta, fill::zeros);
    if (pp < nth) r = N.col(dirTh[pp] - 1);
    else if (pp < nth + nsg) r = Nsg.col(pp - nth);
    else r = dOiEst.slice(pp - nth - nsg) * ehat;
    return r;
  };
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < np; pp++) etaP.col(pp) = -HiM * Mcol(pp);
  const vec &innerScore = b.innerScore;
  vec g(np, fill::zeros);
  for (int pp = 0; pp < np; pp++) {
    mat dHtStar; double dPhi;
    if (pp < nth) {
      int d = dirTh[pp] - 1; dHtStar = dHtD[d];
      double s = 0.0; for (int o = 0; o < nobs; o++)
        s += rf[o] * (hasDv ? a(o, d) - dvSens(o, d) : a(o, d)) + rR[o] * aR(o, d);
      dPhi = s;
    } else if (pp < nth + nsg) {
      int c = sigCol[pp - nth] - 1; dHtStar = dHtSg[pp - nth];
      double s = 0.0; for (int o = 0; o < nobs; o++) s += rR[o] * Rsig(o, c);
      dPhi = s;
    } else {
      int k = pp - nth - nsg; dHtStar = dOiEst.slice(k);
      dPhi = 0.5 * as_scalar(ehat.t() * dOiEst.slice(k) * ehat) - tr28[k];
    }
    for (int l = 0; l < neta; l++) dHtStar += etaP(l, pp) * dHtD[l];
    g[pp] = 2.0 * (dPhi + dot(innerScore, etaP.col(pp))) + trace(Hti * dHtStar);
  }
  g_out = g; etaP_out = etaP;
}

// Seeds of a structural-theta direction d from the eta block, for the seeded adjoint
// (#1496): with the determinant weight W (symmetric) and the multiplier v,
//   g_d = sum_o [ca a + caR aR + sum_l (cA A(.,l,.) + cAR AR(.,l,.))](o, d)
// is direct*d(2 Phi)/dd - v' N_d + sum W % dHt_d.
static void foceiSeedsCore(const FoceiEtaBlock &b, const arma::mat& a, const arma::mat& aR,
                           const arma::mat& W, const arma::vec& v, double direct, int neta,
                           arma::vec& ca, arma::vec& caR, arma::mat& cA, arma::mat& cAR) {
  const int nobs = (int)a.n_rows;
  const vec &rf = b.rf, &rR = b.rR, &rff = b.rff, &rfR = b.rfR, &rRR = b.rRR;
  const vec &dff = b.dff, &dfr = b.dfr, &drr = b.drr;
  const vec &pfff = b.pfff, &pffR = b.pffR, &pfRR = b.pfRR, &pRRR = b.pRRR, &pfrf = b.pfrf;
  ca.zeros(nobs); caR.zeros(nobs); cA.zeros(nobs, neta); cAR.zeros(nobs, neta);
  for (int o = 0; o < nobs; o++) {
    vec ao(neta), aRo(neta);
    for (int l = 0; l < neta; l++) { ao[l] = a(o, l); aRo[l] = aR(o, l); }
    vec Ta = W * ao, TaR = W * aRo;
    double qaa = dot(ao, Ta), qaR = 2.0 * dot(ao, TaR), qRR = dot(aRo, TaR);
    double va = 0.0, vaR = 0.0;
    for (int l = 0; l < neta; l++) {
      va += v[l] * (rff[o] * ao[l] + rfR[o] * aRo[l]);
      vaR += v[l] * (rfR[o] * ao[l] + rRR[o] * aRo[l]);
      cA(o, l) = -v[l] * rf[o] + 2.0 * dff[o] * Ta[l] + 2.0 * dfr[o] * TaR[l];
      cAR(o, l) = -v[l] * rR[o] + 2.0 * dfr[o] * Ta[l] + 2.0 * drr[o] * TaR[l];
    }
    ca[o] = 2.0 * direct * rf[o] - va + pfff[o] * qaa + pfrf[o] * qaR + pfRR[o] * qRR;
    caR[o] = 2.0 * direct * rR[o] - vaR + pffR[o] * qaa + pfRR[o] * qaR + pRRR[o] * qRR;
  }
}

// Shared by the first-order (lean) kernels (FOCEI here): the eta-hat solve and the Lagrangian rows
//   g_p = 2 dPhi_p - v'M_p + ld_p,   etaP_p = -H^-1 M_p,
// with H the exact inner Hessian, v = H^-1 rhs and ld_p the family's log-det term.
struct LeanEta {
  mat H, HiM;
  vec v, eOi;   // eOi = Oi (v - 2 eta): a mu-referenced theta's row
};
static void leanEtaSolve(const mat& H, const vec& rhs, const mat& Oi, const vec& ehat, LeanEta& e) {
  e.H = H; e.HiM = inv(H); e.v = e.HiM * rhs; e.eOi = Oi * (e.v - 2.0 * ehat);
}
static inline void leanRow(const LeanEta& e, int pp, double dPhi, const vec& M, double ld,
                           vec& g, mat& etaP) {
  g[pp] = 2.0 * dPhi - dot(e.v, M) + ld;
  etaP.col(pp) = -e.HiM * M;
}
// a mu-referenced theta (moves eta_d): by stationarity in eta, g = [Oi (v - 2 eta)]_d
static inline void leanMuRow(const LeanEta& e, const mat& Oi, int pp, int d, vec& g, mat& etaP) {
  g[pp] = e.eOi[d];
  etaP.col(pp) = -e.HiM * (e.H.col(d) - Oi.col(d));
}
// an Omega (Cholesky) parameter; Tld is the family's log-det weight
static inline void leanOmegaRow(const LeanEta& e, const mat& Tld, const vec& ehat, const mat& dOi,
                                double tr28k, int pp, vec& g, mat& etaP) {
  vec M = dOi * ehat;
  leanRow(e, pp, 0.5 * as_scalar(ehat.t() * M) - tr28k, M, trace(Tld * dOi), g, etaP);
}

// First-order (lean) FOCEI per-subject gradient (#1496, no S_etaeta): the second-order
// quantities come from the seeded sweep, already contracted --
//   C        = sum_o (rf A + rR AR) over eta x eta (nu_c pairs),
//   up[l]    = tr(T dHt/deta_l) (sweep A, eta quadratures),
//   Mx(., d) = sum_o (rf dA/dd + rR dAR/dd) and trT[d] = tr(T dHt/dd) for a structural
//              direction d (a non-eta column of a/aR: forward S_theta outputs; two-pass).
// H = Oi + H1 + C, v = H^-1 (2 s + up); the log-det weight is T = Ht^-1.  No DV transform.
void foceiGradSubjectLeanFR_(const arma::mat& a, const arma::mat& aR,
                             const arma::mat& Rsig, const arma::cube& RsigDir,
                             const arma::ivec& censv, const arma::vec& limv, int censOpt,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             const arma::mat& C, const arma::vec& up, const arma::mat& Mx,
                             const arma::vec& trT, int neta, int nth, int nsg, int nom,
                             const arma::ivec& dirTh, const arma::ivec& sigCol,
                             arma::vec& g_out, arma::mat& etaP_out, bool innerScore_) {
  const int nobs = (int)a.n_rows, np = nth + nsg + nom;
  FoceiEtaBlock b;
  foceiEtaBlock(a, nullptr, aR, nullptr, censv, limv, censOpt, fv, yv, Rv, ehat, Oi, neta, innerScore_, b);
  LeanEta e;
  leanEtaSolve(b.H + C, 2.0 * b.innerScore + up, Oi, ehat, e);
  mat T = inv(b.Ht);
  mat Nsg; std::vector<mat> dHtSg;
  foceiSigBlock(b, a, aR, Rsig, RsigDir, sigCol, neta, nsg, Nsg, dHtSg);
  vec g(np, fill::zeros);
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < nth; pp++) {
    int d = dirTh[pp] - 1;
    if (d >= 0 && d < neta) { leanMuRow(e, Oi, pp, d, g, etaP); continue; }
    if (d < 0 || d >= (int)Mx.n_cols) continue;   // an adjoint theta: the caller's sweep row
    double dPhi = 0.0;
    vec M = Mx.col(d);
    for (int o = 0; o < nobs; o++) {
      dPhi += b.rf[o] * a(o, d) + b.rR[o] * aR(o, d);
      for (int l = 0; l < neta; l++)
        M[l] += b.rff[o] * a(o, l) * a(o, d) + b.rfR[o] * (a(o, l) * aR(o, d) + aR(o, l) * a(o, d)) +
          b.rRR[o] * aR(o, l) * aR(o, d);
    }
    leanRow(e, pp, dPhi, M, trT[d], g, etaP);
  }
  for (int k = 0; k < nsg; k++) {
    int c = sigCol[k] - 1;
    double dPhi = 0.0; for (int o = 0; o < nobs; o++) dPhi += b.rR[o] * Rsig(o, c);
    leanRow(e, nth + k, dPhi, Nsg.col(k), trace(T * dHtSg[k]), g, etaP);
  }
  for (int k = 0; k < nom; k++) leanOmegaRow(e, T, ehat, dOiEst.slice(k), tr28[k], nth + nsg + k, g, etaP);
  g_out = g; etaP_out = etaP;
}

// Seeds of the lean three-pass sweep (#1496), from the first-order block.  Without C/up
// (pass 0): nu_c's output seeds (rf, rR), whose eta x eta pairs give C, and sweep A's
// seeds foceiSeedsCore(T, v = 0, direct = 0), whose eta quadratures give up.  With them
// (pass 1): v = (H1 + C)^-1 (rhs0 + up) and sweep B's seeds foceiSeedsCore(T, v, direct),
// whose theta quadratures are the adjoint thetas' gradient.  FOCEI: T = Ht^-1,
// rhs0 = 2 s, direct = 1; AGQ: T = W_agq, rhs0 = 2 gbar, direct = 0 (node seeds instead).
void foceiLeanSeedsFR_(const arma::mat& a, const arma::mat& aR,
                       const arma::ivec& censv, const arma::vec& limv, int censOpt,
                       const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                       const arma::vec& ehat, const arma::mat& Oi, int neta, bool innerScore_,
                       const arma::mat* C, const arma::vec* up,
                       arma::vec& rf, arma::vec& rR,
                       arma::vec& ca, arma::vec& caR, arma::mat& cA, arma::mat& cAR,
                       arma::vec* vOut, const arma::mat* W, const arma::vec* rhs0, double direct) {
  const int nobs = (int)a.n_rows;
  FoceiEtaBlock b;
  foceiEtaBlock(a, nullptr, aR, nullptr, censv, limv, censOpt, fv, yv, Rv, ehat, Oi, neta, innerScore_, b);
  mat T = W != nullptr ? *W : mat(inv(b.Ht));
  rf = b.rf; rR = b.rR;
  vec v(neta, fill::zeros);
  if (C != nullptr && up != nullptr)
    v = solve(b.H + *C, (rhs0 != nullptr ? *rhs0 : vec(2.0 * b.innerScore)) + *up);
  if (vOut != nullptr) *vOut = v;
  foceiSeedsCore(b, a, aR, T, v, C != nullptr ? direct : 0.0, neta, ca, caR, cA, cAR);
}

// The AGQ node score: d l/df and d l/dR of one observation at a node, censored included
// (the partials foceiGradSubjectAgqFR_'s node loop uses).
void foceiAgqNodeScore(int cens, double y, double lim, double f, double R, double &rf, double &rR) {
  double r = y - f;
  rf = -r / R;
  rR = 0.5 * (1.0 / R - r * r / (R * R));
  if (cens != 0 || R_FINITE(lim)) {
    double cp[9] = {};
    censNormalPartials(cens, y, lim, f, R, 2, cp);
    rf = cp[0]; rR = cp[1];
  }
}
// foceiAgqNodeScore of observation o at node k (node-major fN/RN; censv/limv shorter than
// nobs: uncensored)
static inline void agqNodeScoreAt(const ivec& censv, const vec& limv, const vec& yv, const vec& fN,
                                  const vec& RN, int nobs, int k, int o, double& rf, double& rR) {
  foceiAgqNodeScore((int)censv.n_elem == nobs ? censv[o] : 0, yv[o], limv.n_elem == (unsigned)nobs ? limv[o] : R_NegInf,
                    fN[k * nobs + o], RN[k * nobs + o], rf, rR);
}

// The AGQ node block shared by the seeds and the lean kernel (#1496), from the first-order
// eta-hat block: Ginv = chol(Ht)^-1, node etas etaN(., k) = ehat + sqrt2 Ginv x_k, weights
// pi_k, gbar = sum_k pi_k Phi_eta(eta_k) and, with C = sum_k pi_k sqrt2 x_k Phi_eta(eta_k)',
// the determinant weight W = Ht^-1 - 2 Ginv U Ginv' (U_ij = (C Ginv)_ji above the diagonal,
// half on it; symmetrised) that folds the node motion through dGinv.  The node loop mirrors
// foceiGradSubjectAgqFR_'s; false where that kernel would decline.
bool foceiAgqLeanPre_(const arma::mat& a, const arma::mat& aR,
                      const arma::ivec& censv, const arma::vec& limv, int censOpt,
                      const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                      const arma::mat& aN, const arma::mat& aRN, const arma::vec& fN, const arma::vec& RN,
                      const arma::mat& qx, const arma::mat& qw,
                      const arma::vec& ehat, const arma::mat& Oi, int neta,
                      arma::mat& W, arma::vec& pk, arma::vec& gbar, arma::mat& etaN) {
  const int nobs = (int)a.n_rows, nn = (int)qx.n_rows;
  FoceiEtaBlock b;
  foceiEtaBlock(a, nullptr, aR, nullptr, censv, limv, censOpt, fv, yv, Rv, ehat, Oi, neta, false, b);
  const mat &Ht = b.Ht;
  mat Hti, H0, Ginv;
  if (!inv(Hti, Ht) || !chol(H0, Ht) || !inv(Ginv, trimatu(H0))) return false;
  const bool hasCens = (int)censv.n_elem == nobs;
  // l(eta) at (f, R) = (fs, Rs)[off..] (the kernel's node loop), node score into g when given
  auto ll = [&](const arma::vec &fs, const arma::vec &Rs, int off, const arma::vec &eta, vec *g) {
    double sl = 0.0;
    for (int o = 0; o < nobs; o++) {
      double Rk = Rs[off + o], rk = yv[o] - fs[off + o], lo = -0.5 * (std::log(Rk) + rk * rk / Rk);
      double limit = limv.n_elem == (unsigned)nobs ? limv[o] : R_NegInf;
      sl += hasCens ? doCensNormal1(censv[o], yv[o], limit, lo, fs[off + o], Rk) : lo;
      if (g == nullptr) continue;
      double rfk, rRk;
      foceiAgqNodeScore(hasCens ? censv[o] : 0, yv[o], limit, fs[off + o], Rk, rfk, rRk);
      for (int l = 0; l < neta; l++) (*g)[l] += rfk * aN(off + o, l) + rRk * aRN(off + o, l);
    }
    return sl - 0.5 * as_scalar(eta.t() * Oi * eta);
  };
  double l0 = ll(fv, Rv, 0, ehat, nullptr);
  vec lognode(nn);
  mat gPhi(neta, nn);
  etaN.set_size(neta, nn);
  for (int k = 0; k < nn; k++) {
    vec x = qx.row(k).t();
    vec etaCur = ehat + M_SQRT2 * Ginv * x;
    vec g = Oi * etaCur;
    double lk = ll(fN, RN, k * nobs, etaCur, &g);
    double lw = 0.0, xx = 0.0;
    for (int j = 0; j < neta; j++) { lw += std::log(qw(k, j)); xx += qx(k, j) * qx(k, j); }
    lognode[k] = lw + xx + (lk - l0);
    gPhi.col(k) = g;
    etaN.col(k) = etaCur;
  }
  if (!lognode.is_finite()) return false;
  pk = exp(lognode - lognode.max());
  double sp = accu(pk);
  if (!(sp > 0.0) || !std::isfinite(sp)) return false;
  pk /= sp;
  gbar = gPhi * pk;
  mat C(neta, neta, fill::zeros);
  for (int k = 0; k < nn; k++) C += pk[k] * M_SQRT2 * qx.row(k).t() * gPhi.col(k).t();
  mat K = C * Ginv, U(neta, neta, fill::zeros);
  for (int i = 0; i < neta; i++) {
    U(i, i) = 0.5 * K(i, i);
    for (int j = i + 1; j < neta; j++) U(i, j) = K(j, i);
  }
  W = Hti - 2.0 * Ginv * U * Ginv.t();
  W = 0.5 * (W + W.t());
  return W.is_finite() && gbar.is_finite();
}

// First-order (lean) AGQ per-subject gradient (#1496): foceiGradSubjectAgqFR_ without
// A/AR.  From the sweep: C = sum_o (rf A + rR AR) (nu_c pairs) and w_l = tr(W dHt/deta_l)
// (sweep A with W_agq).  H = Oi + H1 + C, v = H^-1 (2 gbar + w); every row is the
// Lagrangian 2 sum_k pi_k dPhi_p(eta_k) - v'M_p + tr(W dHt_p):
//   mu theta d:  [Oi (v - 2 etabar)]_d, etabar = sum_k pi_k eta_k (stationarity in eta);
//   sigma:       dPhi from the node Rsig, M = Nsg, dHt = dHt/dsigma at eta-hat;
//   Omega:       dPhi = sum_k pi_k eta_k' dOi eta_k / 2 - tr28, M = dOi ehat, dHt = dOi.
// An adjoint theta's row is left to the caller (sweep B + node sweeps).
void foceiGradSubjectAgqLeanFR_(const arma::mat& a, const arma::mat& aR,
                                const arma::mat& Rsig, const arma::cube& RsigDir,
                                const arma::ivec& censv, const arma::vec& limv, int censOpt,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                                const arma::vec& fN, const arma::vec& RN,
                                const arma::mat& qx, const arma::mat& qw,
                                const arma::vec& ehat, const arma::mat& Oi,
                                const arma::cube& dOiEst, const arma::vec& tr28,
                                const arma::mat& C, const arma::vec& w,
                                int neta, int nth, int nsg, int nom,
                                const arma::ivec& dirTh, const arma::ivec& sigCol,
                                arma::vec& g_out, arma::mat& etaP_out, bool& ok_out) {
  ok_out = false;
  const int nobs = (int)a.n_rows, nn = (int)qx.n_rows, np = nth + nsg + nom;
  FoceiEtaBlock b;
  foceiEtaBlock(a, nullptr, aR, nullptr, censv, limv, censOpt, fv, yv, Rv, ehat, Oi, neta, false, b);
  mat W, etaN;
  vec pk, gbar;
  if (!foceiAgqLeanPre_(a, aR, censv, limv, censOpt, fv, yv, Rv, aN, aRN, fN, RN, qx, qw, ehat, Oi,
                        neta, W, pk, gbar, etaN)) return;
  LeanEta e;
  leanEtaSolve(b.H + C, 2.0 * gbar + w, Oi, etaN * pk, e);   // eOi = Oi (v - 2 etabar)
  mat Nsg; std::vector<mat> dHtSg;
  foceiSigBlock(b, a, aR, Rsig, RsigDir, sigCol, neta, nsg, Nsg, dHtSg);
  vec g(np, fill::zeros);
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < nth; pp++) {
    int d = dirTh[pp] - 1;
    if (d >= 0 && d < neta) leanMuRow(e, Oi, pp, d, g, etaP);
  }
  for (int k = 0; k < nsg; k++) {
    int c = sigCol[k] - 1;
    double dPhi = 0.0;
    for (int j = 0; j < nn; j++)
      for (int o = 0; o < nobs; o++) {
        double rf, rR;
        agqNodeScoreAt(censv, limv, yv, fN, RN, nobs, j, o, rf, rR);
        dPhi += pk[j] * rR * RsigN(j * nobs + o, c);
      }
    leanRow(e, nth + k, dPhi, Nsg.col(k), trace(W * dHtSg[k]), g, etaP);
  }
  mat E2 = etaN * diagmat(pk) * etaN.t();   // sum_k pi_k eta_k eta_k'
  for (int k = 0; k < nom; k++) {
    const mat &dOi = dOiEst.slice(k);
    leanRow(e, nth + nsg + k, 0.5 * accu(E2 % dOi) - tr28[k], dOi * ehat, trace(W * dOi), g, etaP);
  }
  g_out = g; etaP_out = etaP; ok_out = g.is_finite();
}

// Test wrapper: the kernel's gradient for one structural-theta direction (the last
// column of a/aR/A/AR, index neta) against the same gradient assembled from
// foceiSeedsFR_'s seeds, censored observations included (censv/limv, censOpt).
// Returns c(kernel, seeded, v), v the Lagrange multiplier.
// [[Rcpp::export]]
arma::vec foceiSeedsCheck_(const arma::mat& a, const arma::cube& A,
                           const arma::mat& aR, const arma::cube& AR,
                           const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                           const arma::vec& ehat, const arma::mat& Oi, int neta,
                           const arma::ivec& censv, const arma::vec& limv, int censOpt) {
  const int nobs = (int)a.n_rows;
  arma::mat Rsig(nobs, 0), dvSens;
  arma::cube RsigDir(nobs, a.n_cols, 0), dOiEst(neta, neta, 0);
  arma::vec tr28, g; arma::mat etaP;
  arma::ivec dirTh(1); dirTh[0] = neta + 1;
  arma::ivec sigCol;
  foceiGradSubjectFR_(a, A, aR, AR, Rsig, RsigDir, dvSens, censv, limv, censOpt, fv, yv, Rv, ehat, Oi,
                      dOiEst, tr28, neta, 1, 0, 0, dirTh, sigCol, g, etaP, true);
  arma::vec ca, caR, v; arma::mat cA, cAR;
  foceiSeedsFR_(a, A, aR, AR, censv, limv, censOpt, fv, yv, Rv, ehat, Oi, neta, true, ca, caR, cA, cAR, &v);
  double gs = 0.0;   // the sweep's quadrature for direction neta
  for (int o = 0; o < nobs; o++) {
    gs += ca[o] * a(o, neta) + caR[o] * aR(o, neta);
    for (int l = 0; l < neta; l++) gs += cA(o, l) * A(o, l, neta) + cAR(o, l) * AR(o, l, neta);
  }
  arma::vec out(2 + neta); out[0] = g[0]; out[1] = gs;
  for (int l = 0; l < neta; l++) out[2 + l] = v[l];
  return out;
}

// (f,R) FOCE per-subject outer gradient.  The
// inner problem is interaction-free (q0=-(y-f)/R0, q1=1/R0) with a frozen variance R0: the
// eta-block (gPhi/Hf/Ht/dHtD) uses aRe (0 for nonmem, live E$aR for foce+) and the parameter
// columns use aRc (E0's dR0/ddir for nonmem, live E$aR for foce+).  The determinant is the
// Gauss-Newton Ht=Omega^-1+sum(a a/R0).  `fp` = foce+ (1) vs nonmem (0): nonmem adds the
// aRc a0-chain to dHt/dtheta (dHtD used aRe=0 there).  No 3rd-order tensor (gradient only).
void foceiGradSubjectFoceFR_(const arma::mat& a, const arma::cube& A,
                             const arma::mat& aRe, const arma::mat& aRc,
                             const arma::mat& R0sig, const arma::mat& dvSens,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             int neta, int nth, int nsg, int nom,
                             const arma::ivec& dirTh, const arma::ivec& sigCol, int fp,
                             arma::vec& g_out, arma::mat& etaP_out, int censOpt) {
  const int nobs = (int)a.n_rows;
  const int ndir = (int)a.n_cols;
  const int np = nth + nsg + nom;
  // DV-transform chain: a lambda direction also moves y'=tbs(DV,lambda); the residual
  // pred sensitivity is a-dvSens (dvSens=dy'/dlambda, lambda column only).
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  vec res = yv - fv;
  vec rho_f = -res / R0v, rho_R = 0.5 * (1.0 / R0v - square(res) / square(R0v));
  // censored (M2/M3/M4) score overrides rho_f/rho_R, the frozen-R inner 2nd deriv rff, and the
  // R0-chain cross deriv rfR = d(rho_f)/dR0 (used by the EBE-sensitivity McolEBE).
  vec rff = 1.0/R0v, rfR = res/square(R0v), rRR = square(res)/pow(R0v,3)-0.5/square(R0v);
  vec dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf;
  censGradCoefs(censv,limv,fv,yv,R0v,censOpt,nobs,rho_f,rho_R,rff,rfR,rRR,
                dff,dfr,drr,pfff,pffR,pfRR,pRRR,pfrf);
  vec q0 = rho_f, q1 = rff;
  vec gPhi = Oi * ehat;
  for (int l = 0; l < neta; l++) { double s = 0.0; for (int o = 0; o < nobs; o++) s += rho_f[o] * a(o, l) + rho_R[o] * aRe(o, l); gPhi[l] += s; }
  mat Hf = Oi, Ht = Oi, Nf(neta, ndir, fill::zeros);
  for (int l = 0; l < neta; l++) {
    for (int m = 0; m < neta; m++) { double sh = 0.0, st = 0.0;
      for (int o = 0; o < nobs; o++) { sh += q1[o]*a(o,l)*a(o,m)+q0[o]*A(o,l,m)+rfR[o]*a(o,l)*aRe(o,m); st += a(o,l)*a(o,m)*dff[o]; }
      Hf(l, m) += sh; Ht(l, m) += st; }
    for (int d = 0; d < ndir; d++) { double s = 0.0; for (int o = 0; o < nobs; o++) {
      double ad = hasDv ? a(o, d) - dvSens(o, d) : a(o, d); s += q1[o] * a(o, l) * ad + q0[o] * A(o, l, d); } Nf(l, d) = s; }
  }
  mat HfInv = inv(Hf), Hti = inv(Ht);
  std::vector<mat> dHtD(ndir);
  for (int s = 0; s < ndir; s++) { mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
      for (int o = 0; o < nobs; o++) v += (pfff[o]*a(o,s)+pffR[o]*aRe(o,s))*a(o,l)*a(o,m)+
        (A(o,l,s)*a(o,m)+a(o,l)*A(o,m,s))*dff[o];
      D(l, m) = v; }
    dHtD[s] = D; }
  vec Cen(neta); for (int l = 0; l < neta; l++) Cen[l] = 0.5 * trace(Hti * dHtD[l]);
  auto ouRc = [&](const arma::vec& v) { mat M(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double s = 0.0; for (int o = 0; o < nobs; o++) s += v[o] * a(o, l) * a(o, m); M(l, m) = s; } return M; };
  auto typ = [&](int p) { return p < nth ? 0 : (p < nth + nsg ? 1 : 2); };
  // d(S_FOCE)/dparam explicit R0-chain uses d(rho_f)/dR0 = rfR (censored-exact; = res/R0^2 normal)
  auto McolEBE = [&](int p) -> vec { int t = typ(p);
    if (t == 0) { int d = dirTh[p] - 1; vec r = Nf.col(d);
      for (int l = 0; l < neta; l++) { double s = 0.0; for (int o = 0; o < nobs; o++) s += a(o, l) * rfR[o] * aRc(o, d); r[l] += s; } return r; }
    if (t == 1) { int c = sigCol[p - nth] - 1; vec r(neta);
      for (int l = 0; l < neta; l++) { double s = 0.0; for (int o = 0; o < nobs; o++) s += a(o, l) * rfR[o] * R0sig(o, c); r[l] = s; } return r; }
    return vec(dOiEst.slice(p - nth - nsg) * ehat); };
  auto dHt_p = [&](int p) -> mat { int t = typ(p);
    if (t == 0) { int d = dirTh[p] - 1; mat D = dHtD[d]; if (!fp) D += ouRc(aRc.col(d)%pffR); return D; }
    if (t == 1) { int c = sigCol[p - nth] - 1; return ouRc(R0sig.col(c)%pffR); }
    return dOiEst.slice(p - nth - nsg); };
  auto dPhiExplicit = [&](int p) -> double { int t = typ(p);
    if (t == 0) { int d = dirTh[p] - 1; double s = 0.0; for (int o = 0; o < nobs; o++) s += rho_f[o] * (hasDv ? a(o, d) - dvSens(o, d) : a(o, d)) + rho_R[o] * aRc(o, d); return s; }
    if (t == 1) { int c = sigCol[p - nth] - 1; double s = 0.0; for (int o = 0; o < nobs; o++) s += rho_R[o] * R0sig(o, c); return s; }
    int k = p - nth - nsg; return 0.5 * as_scalar(ehat.t() * dOiEst.slice(k) * ehat) - tr28[k]; };
  mat etaP(neta, np, fill::zeros);
  for (int p = 0; p < np; p++) etaP.col(p) = -HfInv * McolEBE(p);
  vec g(np, fill::zeros);
  for (int p = 0; p < np; p++) {
    double v = dPhiExplicit(p) + 0.5 * trace(Hti * dHt_p(p));
    for (int l = 0; l < neta; l++) v += (gPhi[l] + Cen[l]) * etaP(l, p);
    g[p] = 2.0 * v;
  }
  g_out = g; etaP_out = etaP;
}

// (f,R) FOCEI per-subject observed-information R.
// Analytic 1st/2nd-order sensitivities a/A (prediction) + aR/AR (variance); the 3rd-order
// tensors Ath/AthR come from Shi-FD and are passed reshaped to cubes (nobs, ndir, ndir*ndir):
// Ath[o,l,s,t] == Ath(o, l, s + t*ndir).  Every non-Omega param is a direction (dirP,
// 1-based); a residual sigma direction has a=A=Ath=0.  Omega derivatives: dOi
// (neta,neta,nom), d2Oi (neta,neta,nom*nom) with slice a*nom+b, d2LD (nom,nom).
// Shared core (called from the single-subject export and the batched OpenMP driver).
// AGQ curvature separates node motion, conditional density, and weighted moments.
struct FoceiAgqHessianWork {
  int neta, ndir, ndirP, nom, nobs, np;
  const FoceiHessianQuadrature *quadrature;
  const mat &Ht, &etaP, &Oi, &d2LD, &Cee;
  const vec &Cen, &ehat, &yv;
  const ivec &censv, &dirP;
  const vec &limv;
  const cube &dOi, &d2Oi;
  const std::vector<mat> &dHtD;
  const std::vector<std::vector<mat>> &d2HtDD;
  const std::vector<vec> &CpeRow;
  std::function<mat(int)> dHt_p;
  std::function<mat(int,int)> d2Ht_pp, d2HtEtaP;
  std::function<vec(int,int)> eta2;
  std::function<double(int,int)> Cpp;
  mat cholHt, inverseChol, omega, determinant;
  std::vector<mat> totalH, u, inverseFirst, inverseSecond;
  std::vector<vec> modeSecond;

  bool isDir(int p) const { return p < ndirP; }
  int dOf(int p) const { return dirP[p]-1; }
  int omc(int p) const { return p-ndirP; }

  void prepare() {
    if (!chol(cholHt,Ht) || rcond(Ht) < 1e-10 || !inv(inverseChol,trimatu(cholHt)))
      throw std::runtime_error("AGQ node covariance is singular");
    auto upperHalf = [](const mat &x) { mat out = trimatu(x); out.diag() *= 0.5; return out; };
    totalH.resize(np); u.resize(np); inverseFirst.resize(np); inverseSecond.resize(np*np);
    modeSecond.resize(np*np);
    determinant.zeros(np,np);
    for (int p = 0; p < np; ++p) {
      totalH[p] = dHt_p(p);
      for (int l = 0; l < neta; ++l) totalH[p] += dHtD[l]*etaP(l,p);
      u[p] = upperHalf(inverseChol.t()*totalH[p]*inverseChol);
      inverseFirst[p] = -inverseChol*u[p];
    }
    for (int p = 0; p < np; ++p) for (int q = p; q < np; ++q) {
      modeSecond[p*np+q] = eta2(p,q);
      modeSecond[q*np+p] = modeSecond[p*np+q];
      mat totalSecond = d2Ht_pp(p,q);
      for (int l = 0; l < neta; ++l) {
        totalSecond += d2HtEtaP(p,l)*etaP(l,q)+d2HtEtaP(q,l)*etaP(l,p)+dHtD[l]*modeSecond[p*np+q][l];
        for (int m = 0; m < neta; ++m) totalSecond += d2HtDD[l][m]*etaP(l,p)*etaP(m,q);
      }
      inverseSecond[p*np+q] = inverseChol*u[q]*u[p]-inverseChol*upperHalf(
        inverseFirst[q].t()*totalH[p]*inverseChol+inverseChol.t()*totalSecond*inverseChol+
        inverseChol.t()*totalH[p]*inverseFirst[q]);
      inverseSecond[q*np+p] = inverseSecond[p*np+q];
      determinant(p,q) = determinant(q,p) = Cpp(p,q)+dot(CpeRow[p],etaP.col(q))+
        dot(CpeRow[q],etaP.col(p))+as_scalar(etaP.col(p).t()*Cee*etaP.col(q))+dot(Cen,modeSecond[p*np+q]);
    }
    omega = inv(Oi);
  }

  double density(const vec &eta, const FoceiHessianNode &e, vec &score, mat &partial) const {
    vec residual = yv-e.f, df = -residual/e.R, dr = 0.5*(1/e.R-square(residual)/square(e.R));
    vec dff = 1/e.R, dfr = residual/square(e.R), drr = square(residual)/pow(e.R,3)-0.5/square(e.R);
    double phi = 0.5*as_scalar(eta.t()*Oi*eta);
    for (int o = 0; o < nobs; ++o) {
      double ll = -0.5*(std::log(e.R[o])+residual[o]*residual[o]/e.R[o]);
      int cens = censv.n_elem == (unsigned)nobs ? censv[o] : 0;
      double limit = limv.n_elem == (unsigned)nobs ? limv[o] : R_NegInf;
      phi -= doCensNormal1(cens, yv[o], limit, ll, e.f[o], e.R[o]);
      if (cens != 0 || R_FINITE(limit)) {
        double cp[9] = {};
        censNormalPartials(cens,yv[o],limit,e.f[o],e.R[o],2,cp);
        df[o] = cp[0]; dr[o] = cp[1]; dff[o] = cp[2]; dfr[o] = cp[3]; drr[o] = cp[4];
      }
    }
    score = e.a.t()*df+e.aR.t()*dr;
    partial.zeros(ndir,ndir);
    for (int p = 0; p < ndir; ++p) for (int q = p; q < ndir; ++q) {
      double v = 0;
      for (int o = 0; o < nobs; ++o) {
        double ap = e.a(o,p), aq = e.a(o,q);
        double rp = e.aR(o,p), rq = e.aR(o,q);
        v += dff[o]*ap*aq+dfr[o]*(ap*rq+rp*aq)+drr[o]*rp*rq+
          df[o]*e.A(o,p,q)+dr[o]*e.AR(o,p,q);
      }
      partial(p,q) = partial(q,p) = v;
    }
    return phi;
  }

  void nodeDerivatives(const vec &node, const vec &eta, const vec &score,
                       const mat &partial, vec &totalScore, mat &nodeHessian) const {
    vec etaScore = Oi*eta+score.head(neta);
    totalScore.set_size(np);
    mat etaHessian = Oi+partial.submat(0,0,neta-1,neta-1), mixed(neta,np), motion(neta,np);
    for (int p = 0; p < np; ++p) {
      double direct;
      if (isDir(p)) {
        mixed.col(p) = partial.submat(0,dOf(p),neta-1,dOf(p));
        direct = score[dOf(p)];
      } else {
        mixed.col(p) = dOi.slice(omc(p))*eta;
        direct = 0.5*as_scalar(eta.t()*dOi.slice(omc(p))*eta)-0.5*trace(omega*dOi.slice(omc(p)));
      }
      motion.col(p) = etaP.col(p)+M_SQRT2*inverseFirst[p]*node;
      totalScore[p] = direct+dot(etaScore,motion.col(p));
    }
    nodeHessian.zeros(np,np);
    for (int p = 0; p < np; ++p) for (int q = p; q < np; ++q) {
      double v = 0;
      if (isDir(p) && isDir(q)) v = partial(dOf(p),dOf(q));
      else if (!isDir(p) && !isDir(q)) v = 0.5*as_scalar(eta.t()*d2Oi.slice(omc(p)*nom+omc(q))*eta)+0.5*d2LD(omc(p),omc(q));
      v += dot(mixed.col(p),motion.col(q))+dot(mixed.col(q),motion.col(p))+
        as_scalar(motion.col(p).t()*etaHessian*motion.col(q))+
        dot(etaScore,modeSecond[p*np+q]+M_SQRT2*inverseSecond[p*np+q]*node);
      nodeHessian(p,q) = nodeHessian(q,p) = v;
    }
  }

  mat calculate() {
    prepare();
    mat sumH(np,np,fill::zeros), centeredGG(np,np,fill::zeros);
    vec meanG(np,fill::zeros);
    double maxLogWeight = -datum::inf, totalWeight = 0;
    for (unsigned int k = 0; k < quadrature->points.n_rows; ++k) {
      vec node = quadrature->points.row(k).t(), eta = ehat+M_SQRT2*inverseChol*node;
      FoceiHessianNode e;
      if (!quadrature->evaluate(eta,e)) throw std::runtime_error("AGQ sensitivity solve failed");
      vec score, totalScore;
      mat partial, nodeHessian;
      double phi = density(eta,e,score,partial);
      nodeDerivatives(node,eta,score,partial,totalScore,nodeHessian);
      double logWeight = accu(log(quadrature->weights.row(k)))+dot(node,node)-phi;
      if (!std::isfinite(logWeight) || !totalScore.is_finite() || !nodeHessian.is_finite())
        throw std::runtime_error("Non-finite AGQ curvature");
      if (logWeight > maxLogWeight) {
        double scale = std::exp(maxLogWeight-logWeight);
        sumH *= scale; centeredGG *= scale; totalWeight *= scale; maxLogWeight = logWeight;
      }
      // Centered weighted moments avoid subtracting two large score products.
      double weight = std::exp(logWeight-maxLogWeight), nextWeight = totalWeight+weight;
      vec delta = totalScore-meanG;
      centeredGG += weight*totalWeight/nextWeight*(delta*delta.t());
      meanG += weight/nextWeight*delta;
      sumH += weight*nodeHessian;
      totalWeight = nextWeight;
    }
    return determinant+(sumH-centeredGG)/totalWeight;
  }
};

// The (f,R) density chain shared by the observed-information kernel and the
// full-determinant gradient: G(s,t) = d2 l/(ds dt) over every direction (the eta block
// is H - Omega^-1, the eta rows are N), Tn(l,s,t) = d3 l/(d eta_l ds dt) from the probed
// Ath/AthR (Ai(T,o,l,s,t) = T(o,l,s+t*ndir)), and the first-order score partials.
//
// Censored (M2/M3/M4) SCORE partials overwrite the Gaussian rho derivs (rfff is 0 for a
// normal obs).  DV-transform chain (estimated boxCox/yeoJohnson lambda): the residual
// pred sensitivity ra = a - dy'/dlambda (dvSens, lambda column only) enters the RHO
// residual terms; the lambda-lambda 2nd derivative also carries d2y'/dlambda2 (dvSens2).
// All-zero (no-op) for non-transform models; Ath/AthR are DV-free.
struct FoceiDensityChain {
  vec rf, rR;
  mat G, N;
  cube Tn;
};

// rho(f,R) partials up to 3rd order; censored observations overwrite the score partials.
struct FoceiRhoCoefs {
  vec rf, rR, rff, rfR, rRR, rffR, rfRR, rRRR, rfff;
};
static FoceiRhoCoefs foceiRhoCoefs(const ivec &censv, const vec &limv, const vec &fv,
                                   const vec &yv, const vec &Rv, int nobs) {
  FoceiRhoCoefs c;
  vec res = yv - fv;
  c.rf = -res / Rv; c.rR = 0.5 * (1.0 / Rv - square(res) / square(Rv));
  c.rff = 1.0 / Rv; c.rfR = res / square(Rv); c.rRR = 0.5 * (-1.0 / square(Rv) + 2.0 * square(res) / pow(Rv, 3));
  c.rffR = -1.0 / square(Rv); c.rfRR = -2.0 * res / pow(Rv, 3); c.rRRR = 0.5 * (2.0 / pow(Rv, 3) - 6.0 * square(res) / pow(Rv, 4));
  censScoreCoefs(censv, limv, fv, yv, Rv, nobs, c.rf, c.rR, c.rff, c.rfR, c.rRR, c.rffR, c.rfRR, c.rRRR, c.rfff);
  return c;
}

// Pred sensitivity entering the residual: a - dy'/dlambda under an estimated DV transform.
struct FoceiResidSens {
  const mat &a, &dvSens, &dvSens2;
  bool hasDv;
  double ra(int o, int d) const { return hasDv ? a(o, d) - dvSens(o, d) : a(o, d); }
  double dvY(int o, int d) const { return hasDv ? dvSens2(o, d) : 0.0; }  // d2y'/dlambda2 (lambda col)
};

static mat foceiDensityG(const FoceiRhoCoefs &c, const FoceiResidSens &r, const cube &A,
                         const mat &aR, const cube &AR, int ndir) {
  const int nobs = (int)aR.n_rows;
  mat G(ndir, ndir, fill::zeros);
  for (int da = 0; da < ndir; da++) for (int db = 0; db < ndir; db++) {
    double s = 0.0;
    for (int o = 0; o < nobs; o++) {
      s += c.rff[o] * r.ra(o, da) * r.ra(o, db) + c.rfR[o] * (r.ra(o, da) * aR(o, db) + aR(o, da) * r.ra(o, db)) +
        c.rRR[o] * aR(o, da) * aR(o, db) + c.rf[o] * A(o, da, db) + c.rR[o] * AR(o, da, db);
      if (da == db) s += -c.rf[o] * r.dvY(o, da);         // (r/R) d2y'/dlambda2, lambda-lambda only
    }
    G(da, db) = s;
  }
  return G;
}

// Tn(l,s,t) = d2(rf a_l + rR aR_l)/ddir_s ddir_t
static double foceiDensityTn(const FoceiRhoCoefs &c, const FoceiResidSens &r, const cube &A,
                             const cube &Ath, const mat &aR, const cube &AR, const cube &AthR,
                             int l, int s, int t, int ndir) {
  const int nobs = (int)aR.n_rows;
  const mat &a = r.a;
  double v = 0.0;
  for (int o = 0; o < nobs; o++) {
    double ras = r.ra(o, s), rat = r.ra(o, t), Yst = (s == t) ? r.dvY(o, s) : 0.0;  // DV residual sens + d2y'/dl2
    double us = c.rff[o] * ras + c.rfR[o] * aR(o, s), ut = c.rff[o] * rat + c.rfR[o] * aR(o, t);
    double ust = c.rfff[o] * ras * rat + c.rffR[o] * (ras * aR(o, t) + aR(o, s) * rat) + c.rfRR[o] * aR(o, s) * aR(o, t) +
      c.rff[o] * A(o, s, t) - c.rff[o] * Yst + c.rfR[o] * AR(o, s, t);
    double ws = c.rfR[o] * ras + c.rRR[o] * aR(o, s), wt = c.rfR[o] * rat + c.rRR[o] * aR(o, t);
    double wst = c.rffR[o] * ras * rat + c.rfRR[o] * (ras * aR(o, t) + aR(o, s) * rat) +
      c.rRRR[o] * aR(o, s) * aR(o, t) + c.rfR[o] * A(o, s, t) - c.rfR[o] * Yst + c.rRR[o] * AR(o, s, t);
    v += ust * a(o, l) + us * A(o, l, t) + ut * A(o, l, s) + c.rf[o] * Ath(o, l, s + t * ndir) +
      wst * aR(o, l) + ws * AR(o, l, t) + wt * AR(o, l, s) + c.rR[o] * AthR(o, l, s + t * ndir);
  }
  return v;
}

static FoceiDensityChain foceiDensityChain(const mat &a, const cube &A, const cube &Ath,
                                           const mat &aR, const cube &AR, const cube &AthR,
                                           const mat &dvSens, const mat &dvSens2,
                                           const ivec &censv, const vec &limv,
                                           const vec &fv, const vec &yv, const vec &Rv,
                                           int neta, int ndir) {
  const int nobs = (int)a.n_rows;
  FoceiRhoCoefs c = foceiRhoCoefs(censv, limv, fv, yv, Rv, nobs);
  const FoceiResidSens r{a, dvSens, dvSens2,
                         dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs};
  FoceiDensityChain C;
  C.G = foceiDensityG(c, r, A, aR, AR, ndir);
  C.N = C.G.rows(0, neta - 1);
  C.Tn.zeros(neta, ndir, ndir);  // Tn(l,s,t) = Tn.slice(t)(l,s)
  for (int l = 0; l < neta; l++) for (int s = 0; s < ndir; s++) for (int t = 0; t < ndir; t++)
    C.Tn(l, s, t) = foceiDensityTn(c, r, A, Ath, aR, AR, AthR, l, s, t, ndir);
  C.rf = std::move(c.rf); C.rR = std::move(c.rR);
  return C;
}

// Full-determinant FOCEI gradient (detHessian="conditional").  Mirrors foceiGradSubjectFR_
// with Ht = H: dH/d(dir s) is the 3rd total derivative of the density, which needs the
// probed Ath/AthR.  Sigmas are directions here (a = 0, aR = Rsig), so every parameter
// but omega is one direction of the expanded layout.
void foceiGradSubjectFullFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                             const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                             arma::vec& g_out, arma::mat& etaP_out, bool innerScore_) {
  const int nobs = (int)a.n_rows;
  const int np = ndirP + nom;
  arma::mat noDv(nobs, 0);
  FoceiDensityChain C = foceiDensityChain(a, A, Ath, aR, AR, AthR, noDv, noDv, censv, limv,
                                          fv, yv, Rv, neta, ndir);
  mat H = Oi + C.G.submat(0, 0, neta - 1, neta - 1);
  mat HiM = inv(H);
  // dH/d(dir t) is the eta-eta block of Tn; the same H drives etaP and the determinant
  auto dHD = [&](int t) { mat D(neta, neta); for (int l = 0; l < neta; l++)
      for (int s = 0; s < neta; s++) D(l, s) = C.Tn(l, s, t); return D; };
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < np; pp++) {
    vec m = (pp < ndirP) ? vec(C.N.col(dirP[pp] - 1)) : vec(dOiEst.slice(pp - ndirP) * ehat);
    etaP.col(pp) = -HiM * m;
  }
  vec innerScore(neta, fill::zeros);
  if (innerScore_) {
    innerScore = Oi * ehat;
    for (int l = 0; l < neta; l++)
      for (int o = 0; o < nobs; o++)
        innerScore[l] += C.rf[o] * a(o, l) + C.rR[o] * aR(o, l);
  }
  vec g(np, fill::zeros);
  for (int pp = 0; pp < np; pp++) {
    mat dHStar; double dPhi;
    if (pp < ndirP) {
      int d = dirP[pp] - 1; dHStar = dHD(d);
      dPhi = dot(C.rf, a.col(d)) + dot(C.rR, aR.col(d));
    } else {
      int k = pp - ndirP; dHStar = dOiEst.slice(k);
      dPhi = 0.5 * as_scalar(ehat.t() * dOiEst.slice(k) * ehat) - tr28[k];
    }
    for (int l = 0; l < neta; l++) dHStar += etaP(l, pp) * dHD(l);
    g[pp] = 2.0 * (dPhi + dot(innerScore, etaP.col(pp))) + trace(HiM * dHStar);
  }
  g_out = g; etaP_out = etaP;
}

static void foceiHessianDeterminant(const mat &a, const cube &A, const cube &Ath,
                                    const mat &aR, const cube &AR, const cube &AthR,
                                    const vec &Rv, const mat &Oi, int neta, int ndir,
                                    mat &Ht, std::vector<mat> &dHtD,
                                    std::vector<std::vector<mat>> &d2HtDD) {
  int nobs = a.n_rows;
  vec iR = 1.0 / Rv, iR2 = square(iR), iR3 = pow(iR, 3), iR4 = pow(iR, 4);
  auto Ai = [&](const cube &T, int o, int l, int s, int t) { return T(o,l,s+t*ndir); };
  // determinant Ht = Oi + sum(a a / R + 0.5 aR aR / R^2); dHtD / d2HtDD by (f,R) chain
  Ht = Oi;
  for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) {
    double v = 0.0; for (int o = 0; o < nobs; o++) v += a(o, l) * a(o, m) * iR[o] + 0.5 * aR(o, l) * aR(o, m) * iR2[o];
    Ht(l, m) += v;
  }
  dHtD.resize(ndir);
  for (int s = 0; s < ndir; s++) { mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
      for (int o = 0; o < nobs; o++)
        v += (A(o, l, s) * a(o, m) + a(o, l) * A(o, m, s)) * iR[o] - a(o, l) * a(o, m) * aR(o, s) * iR2[o] +
          0.5 * (AR(o, l, s) * aR(o, m) + aR(o, l) * AR(o, m, s)) * iR2[o] - aR(o, l) * aR(o, m) * aR(o, s) * iR3[o];
      D(l, m) = v; }
    dHtD[s] = D; }
  d2HtDD.assign(ndir, std::vector<mat>(ndir));
  for (int s = 0; s < ndir; s++) for (int t = 0; t < ndir; t++) { mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
      for (int o = 0; o < nobs; o++)
        v += (Ai(Ath, o, l, s, t) * a(o, m) + A(o, l, s) * A(o, m, t) + A(o, l, t) * A(o, m, s) + a(o, l) * Ai(Ath, o, m, s, t)) * iR[o] -
          (A(o, l, s) * a(o, m) + a(o, l) * A(o, m, s)) * aR(o, t) * iR2[o] -
          (A(o, l, t) * a(o, m) + a(o, l) * A(o, m, t)) * aR(o, s) * iR2[o] - a(o, l) * a(o, m) * AR(o, s, t) * iR2[o] +
          2.0 * a(o, l) * a(o, m) * aR(o, s) * aR(o, t) * iR3[o] +
          0.5 * (Ai(AthR, o, l, s, t) * aR(o, m) + AR(o, l, s) * AR(o, m, t) + AR(o, l, t) * AR(o, m, s) + aR(o, l) * Ai(AthR, o, m, s, t)) * iR2[o] -
          (AR(o, l, s) * aR(o, m) + aR(o, l) * AR(o, m, s)) * aR(o, t) * iR3[o] -
          (AR(o, l, t) * aR(o, m) + aR(o, l) * AR(o, m, t)) * aR(o, s) * iR3[o] - aR(o, l) * aR(o, m) * AR(o, s, t) * iR3[o] +
          3.0 * aR(o, l) * aR(o, m) * aR(o, s) * aR(o, t) * iR4[o];
      D(l, m) = v; }
    d2HtDD[s][t] = D; }
}

arma::mat foceiRSubjectFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                           const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                           const arma::mat& dvSens, const arma::mat& dvSens2,
                           const arma::ivec& censv, const arma::vec& limv,
                           const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                           const arma::vec& ehat, const arma::mat& Oi,
                           const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                           int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                           const FoceiHessianQuadrature *quadrature) {
  const int nobs = (int)a.n_rows;
  const int np = ndirP + nom;
  FoceiDensityChain C = foceiDensityChain(a, A, Ath, aR, AR, AthR, dvSens, dvSens2, censv, limv,
                                          fv, yv, Rv, neta, ndir);
  const mat &N = C.N; const cube &Tn = C.Tn;
  auto Gdd = [&](int da, int db) { return C.G(da, db); };
  mat H = Oi + C.G.submat(0, 0, neta - 1, neta - 1);
  mat HiM = inv(H);
  mat Ht;
  std::vector<mat> dHtD;
  std::vector<std::vector<mat>> d2HtDD;
  foceiHessianDeterminant(a,A,Ath,aR,AR,AthR,Rv,Oi,neta,ndir,Ht,dHtD,d2HtDD);
  mat Hti = inv(Ht);
  vec Cen(neta); for (int l = 0; l < neta; l++) Cen[l] = 0.5 * trace(Hti * dHtD[l]);
  mat Cee(neta, neta, fill::zeros);
  for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++)
    Cee(s, t) = 0.5 * (trace(Hti * d2HtDD[s][t]) - trace(Hti * dHtD[s] * Hti * dHtD[t]));
  auto isDir = [&](int p) { return p < ndirP; };
  auto dOf = [&](int p) { return dirP[p] - 1; };
  auto omc = [&](int p) { return p - ndirP; };
  auto Mcol = [&](int p) { vec r(neta);
    if (isDir(p)) r = N.col(dOf(p)); else r = dOi.slice(omc(p)) * ehat; return r; };
  auto dHt_p = [&](int p) -> mat { if (isDir(p)) return dHtD[dOf(p)]; return dOi.slice(omc(p)); };
  auto d2HtEtaP = [&](int p, int l) -> mat { if (isDir(p)) return d2HtDD[dOf(p)][l]; return zeros<mat>(neta, neta); };
  auto d2Ht_pp = [&](int aa, int bb) -> mat {
    if (isDir(aa) && isDir(bb)) return d2HtDD[dOf(aa)][dOf(bb)];
    if (!isDir(aa) && !isDir(bb)) return d2Oi.slice(omc(aa) * nom + omc(bb));
    return zeros<mat>(neta, neta); };
  auto Smat = [&](int p) { mat M(neta, ndir, fill::zeros);
    if (!isDir(p)) { M.cols(0, neta - 1) = dOi.slice(omc(p)); return M; }
    for (int l = 0; l < neta; l++) for (int s = 0; s < ndir; s++) M(l, s) = Tn(l, dOf(p), s); return M; };
  auto Svec = [&](int aa, int bb) { vec v(neta, fill::zeros);
    if (isDir(aa) && isDir(bb)) { for (int l = 0; l < neta; l++) v[l] = Tn(l, dOf(aa), dOf(bb)); return v; }
    if (!isDir(aa) && !isDir(bb)) { v = d2Oi.slice(omc(aa) * nom + omc(bb)) * ehat; return v; }
    return v; };
  auto d2Phi = [&](int aa, int bb) {
    if (isDir(aa) && isDir(bb)) return Gdd(dOf(aa), dOf(bb));
    if (!isDir(aa) && !isDir(bb)) return 0.5 * as_scalar(ehat.t() * d2Oi.slice(omc(aa) * nom + omc(bb)) * ehat) + 0.5 * d2LD(omc(aa), omc(bb));
    return 0.0; };
  std::vector<vec> Mcols(np); for (int p = 0; p < np; p++) Mcols[p] = Mcol(p);
  mat etaP(neta, np); for (int p = 0; p < np; p++) etaP.col(p) = -HiM * Mcols[p];
  auto eta2 = [&](int aa, int bb) {
    mat SmA = Smat(aa).cols(0, neta - 1), SmB = Smat(bb).cols(0, neta - 1);
    vec b = Svec(aa, bb) + SmA * etaP.col(bb) + SmB * etaP.col(aa);
    for (int l = 0; l < neta; l++) { double acc = 0.0;
      for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++) acc += etaP(s, aa) * Tn(l, s, t) * etaP(t, bb);
      b[l] += acc; }
    return vec(-HiM * b); };
  auto Cpe = [&](int p, int l) { return 0.5 * (trace(Hti * d2HtEtaP(p, l)) - trace(Hti * dHt_p(p) * Hti * dHtD[l])); };
  auto Cpp = [&](int aa, int bb) { return 0.5 * (trace(Hti * d2Ht_pp(aa, bb)) - trace(Hti * dHt_p(aa) * Hti * dHt_p(bb))); };
  std::vector<vec> CpeRow(np);
  for (int p = 0; p < np; p++) { vec r(neta); for (int l = 0; l < neta; l++) r[l] = Cpe(p, l); CpeRow[p] = r; }
  if (quadrature != nullptr) {
    FoceiAgqHessianWork work{neta,ndir,ndirP,nom,nobs,np,quadrature,Ht,etaP,Oi,d2LD,Cee,
      Cen,ehat,yv,censv,dirP,limv,dOi,d2Oi,dHtD,d2HtDD,CpeRow,dHt_p,d2Ht_pp,d2HtEtaP,eta2,Cpp};
    return work.calculate();
  }
  mat R(np, np, fill::zeros);
  for (int aa = 0; aa < np; aa++) for (int bb = aa; bb < np; bb++) {
    double dat = d2Phi(aa, bb) - as_scalar(Mcols[aa].t() * HiM * Mcols[bb]);
    vec e2 = eta2(aa, bb);
    double ld = Cpp(aa, bb) + dot(CpeRow[aa], etaP.col(bb)) + dot(CpeRow[bb], etaP.col(aa)) +
      as_scalar(etaP.col(aa).t() * Cee * etaP.col(bb)) + dot(Cen, e2);
    R(aa, bb) = R(bb, aa) = dat + ld;
  }
  return R;
}

// Single-subject export (used by the tests): thin wrapper over foceiRSubjectFR_.
// [[Rcpp::export]]
arma::mat foceiSubjectRFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                           const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                           const arma::mat& dvSens, const arma::mat& dvSens2,
                           const arma::ivec& censv, const arma::vec& limv,
                           const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                           const arma::vec& ehat, const arma::mat& Oi,
                           const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                           int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP) {
  return foceiRSubjectFR_(a, A, Ath, aR, AR, AthR, dvSens, dvSens2, censv, limv, fv, yv, Rv, ehat, Oi, dOi, d2Oi, d2LD,
                          neta, ndir, ndirP, nom, dirP);
}

// Batched (f,R) FOCEI observed-information R summed over ALL subjects in one OpenMP call.
// Sensitivities (incl. the 3rd-order Ath/AthR, already Shi-FD'd per subject) are concatenated
// over observations (obsOffset[i]..obsOffset[i+1]-1 are subject i's rows); ehat is nsub x neta.
// [[Rcpp::export]]
arma::mat foceiRAllFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                       const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                       const arma::mat& dvSens, const arma::mat& dvSens2,
                       const arma::ivec& censv, const arma::vec& limv,
                       const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                       const arma::mat& ehat, const arma::ivec& obsOffset,
                       const arma::mat& Oi, const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                       int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP, int ncores) {
  const int nsub = (int)ehat.n_rows;
  const int np = ndirP + nom;
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir);
  const bool hasCens = ((int)censv.n_elem == (int)fv.n_elem);
  cube Rall(np, np, nsub, fill::zeros);
  // arma's inv() throws on a singular H/Ht (Makevars.in sets ARMA_DONT_USE_OPENMP but not
  // ARMA_DONT_USE_EXCEPTIONS), and an exception escaping an OpenMP structured block is
  // std::terminate -- the R PROCESS dies.  It is not an R condition, so the driver's
  // tryCatch(..., error=function(e) NULL) cannot intercept it and the FD fallback never
  // runs.  (innerOpt in inner.cpp wraps its region for exactly this reason.)  Catch per
  // subject and poison it: the result carries NaN and the R driver's is.finite() gate
  // degrades to finite differences, which is the intended behaviour.
  nmForEach(nsub, ncores, ncores > 1, nmStatic, [&](int i) {
    try {
      int o0 = obsOffset[i], o1 = obsOffset[i + 1] - 1;
      mat dvi = hasDv ? mat(dvSens.rows(o0, o1)) : mat(o1 - o0 + 1, 0);
      mat dv2i = hasDv ? mat(dvSens2.rows(o0, o1)) : mat(o1 - o0 + 1, 0);
      ivec censi = hasCens ? ivec(censv.subvec(o0, o1)) : ivec();
      vec limi = hasCens ? vec(limv.subvec(o0, o1)) : vec();
      Rall.slice(i) = foceiRSubjectFR_(a.rows(o0, o1), A.rows(o0, o1), Ath.rows(o0, o1),
                                       aR.rows(o0, o1), AR.rows(o0, o1), AthR.rows(o0, o1), dvi, dv2i, censi, limi,
                                       fv.subvec(o0, o1), yv.subvec(o0, o1), Rv.subvec(o0, o1),
                                       ehat.row(i).t(), Oi, dOi, d2Oi, d2LD,
                                       neta, ndir, ndirP, nom, dirP);
    } catch (...) {
      Rall.slice(i).fill(datum::nan);
    }
  });
  mat R = sum(Rall, 2);
  return R;
}

// (f,R) FOCE per-subject observed-information R.
// Interaction-free inner (Hf = Oi + sum(q1 a a + q0 A), q0 = -(y-f)/R0, q1 = 1/R0) with a
// frozen variance R0 and the non-envelope assembly (Phi_eta = S_FOCE ~ 0 at the EBE but the
// log-determinant's eta-gradient is not).  R0's theta-chain enters the parameter columns via
// aRc/ARc while the eta-block stays frozen: aRe/ARe drive the eta-block (0 for nonmem, the
// live E$aR/E$AR for foce+) and aRc/ARc the parameter columns (E0's dR0/ddir, d2R0/ddir2 for
// nonmem, the same live E for foce+).  Ath is reshaped as in foceiSubjectRFR_; a sigma
// direction has a=A=Ath=0 (only aRc/ARc).
// Shared core (called from the batched OpenMP driver and the analytic outer Hessian).
arma::mat foceiRSubjectFoceFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                               const arma::mat& aRe, const arma::mat& aRc,
                               const arma::cube& ARe, const arma::cube& ARc, const arma::mat& dvSens,
                               const arma::mat& dvSens2,
                               const arma::ivec& censv, const arma::vec& limv,
                               const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                               const arma::vec& ehat, const arma::mat& Oi,
                               const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                               int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP) {
  const int nobs = (int)a.n_rows;
  const int np = ndirP + nom;
  vec res = yv - fv;
  vec rf = -res / R0v, rR = 0.5 * (1.0 / R0v - square(res) / square(R0v));
  vec rff = 1.0 / R0v, rfR = res / square(R0v), rRR = 0.5 * (-1.0 / square(R0v) + 2.0 * square(res) / pow(R0v, 3));
  // R0-chain partials (score side): rffR = d(rho_ff)/dR0, rfRR = d(rho_fR)/dR0.  Normal forms
  // below; censored (M2/M3/M4) obs get the exact values (censScoreCoefs).  rRRR is unused by the
  // frozen-R FOCE cov; rfff feeds the Tnf 3rd-order term (0 for a normal frozen-R obs).
  vec rffR = -1.0 / square(R0v), rfRR = -2.0 * res / pow(R0v, 3), rRRR = arma::zeros<arma::vec>(nobs), rfff;
  censScoreCoefs(censv, limv, fv, yv, R0v, nobs, rf, rR, rff, rfR, rRR, rffR, rfRR, rRRR, rfff);
  vec q0 = rf, q1 = rff;                              // interaction-free inner (censored-aware)
  vec iR = 1.0 / R0v, iR2 = square(iR), iR3 = pow(iR, 3);
  auto Ai = [&](const arma::cube& T, int o, int l, int s, int t) { return T(o, l, s + t * ndir); };
  // DV-transform chain (estimated boxCox/yeoJohnson lambda): the residual pred sensitivity
  // ra = a - dy'/dlambda enters the RHO/inner data terms (Nf, Tnf, d2Phi, Smat/SvecEBE); the
  // lambda-lambda 2nd derivative carries d2y'/dlambda2.  The frozen-R0 determinant and the
  // 3rd-order Ath stay pure.  All-zero (no-op) for non-transform models.  Same DV correction
  // for nonmem-FOCE and foce+ (the DV moves the residual identically; only R0/aRe/aRc differ).
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  auto ra = [&](int o, int d) { return hasDv ? a(o, d) - dvSens(o, d) : a(o, d); };
  auto dvY = [&](int o, int d) { return hasDv ? dvSens2(o, d) : 0.0; };  // d2y'/dlambda2 (lambda col)
  // ---- Phi (data) tensors: H = Phi_etaeta, gPhi = Phi_eta (aRe eta-block) ----
  mat H = Oi;
  for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
    for (int o = 0; o < nobs; o++)
      v += rff[o] * a(o, l) * a(o, m) + rfR[o] * (a(o, l) * aRe(o, m) + aRe(o, l) * a(o, m)) +
        rRR[o] * aRe(o, l) * aRe(o, m) + rf[o] * A(o, l, m) + rR[o] * ARe(o, l, m);
    H(l, m) += v; }
  // Phi_eta MINUS the inner score S_FOCE = Omega^-1 eta + sum(q0 a) (q0 = rf), which the
  // inner problem zeroes: subtracting it symbolically keeps the residual out of R (#1056).
  // Zero for frozen-R FOCE (aRe=0) and any eta-independent R -> the FOCEI envelope form.
  vec gPhi(neta, fill::zeros);
  for (int l = 0; l < neta; l++) { double v = 0.0; for (int o = 0; o < nobs; o++) v += rR[o] * aRe(o, l); gPhi[l] = v; }
  // ---- FOCE inner (EBE) tensors: interaction-free q-based Hf/Nf/Tnf ----
  mat Hf = Oi; mat Nf(neta, ndir, fill::zeros);
  for (int l = 0; l < neta; l++) {
    for (int m = 0; m < neta; m++) { double v = 0.0; for (int o = 0; o < nobs; o++) v += q1[o]*a(o,l)*a(o,m)+q0[o]*A(o,l,m)+rfR[o]*a(o,l)*aRe(o,m); Hf(l,m) += v; }
    for (int d = 0; d < ndir; d++) { double v = 0.0; for (int o = 0; o < nobs; o++) v += q1[o] * a(o, l) * ra(o, d) + q0[o] * A(o, l, d); Nf(l, d) = v; } }
  mat HfInv = inv(Hf);
  auto scoreSecond = [&](int l, int s, int t, const mat &rs, const mat &rt, const cube &rst) {
    double value = 0;
    for (int o = 0; o < nobs; ++o) {
      double fs = ra(o,s), ft = ra(o,t), yst = s == t ? dvY(o,s) : 0;
      double qs = q1[o]*fs+rfR[o]*rs(o,s), qt = q1[o]*ft+rfR[o]*rt(o,t);
      double qst = rfff[o]*fs*ft+rffR[o]*(fs*rt(o,t)+rs(o,s)*ft)+rfRR[o]*rs(o,s)*rt(o,t)+
        q1[o]*(A(o,s,t)-yst)+rfR[o]*rst(o,s,t);
      value += qst*a(o,l)+qs*A(o,l,t)+qt*A(o,l,s)+q0[o]*Ai(Ath,o,l,s,t);
    }
    return value;
  };
  cube Tnf(neta,ndir,ndir,fill::zeros);
  for (int l = 0; l < neta; ++l) for (int s = 0; s < ndir; ++s) for (int t = 0; t < ndir; ++t)
    Tnf(l,s,t) = scoreSecond(l,s,t,aRe,aRe,ARe);
  // ---- determinant Ht = Oi + sum(a a / R0) (interaction-free) + its derivatives ----
  mat Ht = Oi; for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
    for (int o = 0; o < nobs; o++) v += a(o, l) * a(o, m) * iR[o]; Ht(l, m) += v; }
  mat Hti = inv(Ht);
  auto dHtDir = [&](int s, const arma::mat& aRv) -> mat { mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
      for (int o = 0; o < nobs; o++) v += (A(o, l, s) * a(o, m) + a(o, l) * A(o, m, s)) * iR[o] - a(o, l) * a(o, m) * aRv(o, s) * iR2[o];
      D(l, m) = v; } return D; };
  auto d2HtDir = [&](int s, int t, const arma::mat& aRvS, const arma::mat& aRvT, const arma::cube& ARv) -> mat {
    mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) { double v = 0.0;
      for (int o = 0; o < nobs; o++) v += (Ai(Ath, o, l, s, t) * a(o, m) + A(o, l, s) * A(o, m, t) + A(o, l, t) * A(o, m, s) + a(o, l) * Ai(Ath, o, m, s, t)) * iR[o] -
        (A(o, l, s) * a(o, m) + a(o, l) * A(o, m, s)) * aRvT(o, t) * iR2[o] -
        (A(o, l, t) * a(o, m) + a(o, l) * A(o, m, t)) * aRvS(o, s) * iR2[o] - a(o, l) * a(o, m) * ARv(o, s, t) * iR2[o] +
        2.0 * a(o, l) * a(o, m) * aRvS(o, s) * aRvT(o, t) * iR3[o];
      D(l, m) = v; } return D; };
  std::vector<mat> dHtE(neta); for (int l = 0; l < neta; l++) dHtE[l] = dHtDir(l, aRe);
  std::vector<std::vector<mat> > d2HtEE(neta, std::vector<mat>(neta));
  for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++) d2HtEE[s][t] = d2HtDir(s, t, aRe, aRe, ARe);
  vec Cen(neta); for (int l = 0; l < neta; l++) Cen[l] = 0.5 * trace(Hti * dHtE[l]);
  mat Cee(neta, neta, fill::zeros);
  for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++) Cee(s, t) = 0.5 * (trace(Hti * d2HtEE[s][t]) - trace(Hti * dHtE[s] * Hti * dHtE[t]));
  // ---- accessors ----
  auto isDir = [&](int p) { return p < ndirP; };
  auto dOf = [&](int p) { return dirP[p] - 1; };
  auto omc = [&](int p) { return p - ndirP; };
  auto McolEBE = [&](int p) -> vec { if (!isDir(p)) return vec(dOi.slice(omc(p)) * ehat);
    int d = dOf(p); vec r = Nf.col(d);
    for (int l = 0; l < neta; l++) { double v = 0.0; for (int o = 0; o < nobs; o++) v += a(o, l) * rfR[o] * aRc(o, d); r[l] += v; }
    return r; };
  auto McolData = [&](int p) -> vec {
    vec value = McolEBE(p);
    if (isDir(p)) for (int l = 0; l < neta; ++l) for (int o = 0; o < nobs; ++o) {
      int d = dOf(p);
      value[l] += rfR[o]*aRe(o,l)*ra(o,d)+rRR[o]*aRe(o,l)*aRc(o,d)+rR[o]*ARe(o,l,d);
    }
    return value;
  };
  auto dHtP = [&](int p) -> mat { if (isDir(p)) return dHtDir(dOf(p), aRc); return dOi.slice(omc(p)); };
  auto d2Phi = [&](int aa, int bb) -> double {
    if (!isDir(aa) && !isDir(bb)) return 0.5 * as_scalar(ehat.t() * d2Oi.slice(omc(aa) * nom + omc(bb)) * ehat) + 0.5 * d2LD(omc(aa), omc(bb));
    if (!isDir(aa) || !isDir(bb)) return 0.0;
    int da = dOf(aa), db = dOf(bb); double v = 0.0;
    for (int o = 0; o < nobs; o++) { double rada = ra(o, da), radb = ra(o, db);
      v += rff[o] * rada * radb + rf[o] * A(o, da, db) + rfR[o] * (rada * aRc(o, db) + aRc(o, da) * radb) +
        rRR[o] * aRc(o, da) * aRc(o, db) + rR[o] * ARc(o, da, db);
      if (da == db) v += -rf[o] * dvY(o, da); }        // (r/R0) d2y'/dlambda2, lambda-lambda only
    return v; };
  auto SmatEBE = [&](int p) -> mat {
    mat M(neta,ndir,fill::zeros);
    if (!isDir(p)) { M.cols(0,neta-1) = dOi.slice(omc(p)); return M; }
    for (int l = 0; l < neta; ++l) for (int s = 0; s < ndir; ++s)
      M(l,s) = scoreSecond(l,s,dOf(p),aRe,aRc,ARe);
    return M;
  };
  auto SvecEBE = [&](int p, int q) -> vec {
    vec value(neta,fill::zeros);
    if (!isDir(p) && !isDir(q)) return vec(d2Oi.slice(omc(p)*nom+omc(q))*ehat);
    if (isDir(p) && isDir(q)) for (int l = 0; l < neta; ++l)
      value[l] = scoreSecond(l,dOf(p),dOf(q),aRc,aRc,ARc);
    return value;
  };
  auto d2HtEtaP = [&](int p, int l) -> mat { if (!isDir(p)) return zeros<mat>(neta, neta); return d2HtDir(dOf(p), l, aRc, aRe, ARe); };
  auto d2Ht_pp = [&](int aa, int bb) -> mat { bool ta = isDir(aa), tb = isDir(bb);
    if (ta && tb) return d2HtDir(dOf(aa), dOf(bb), aRc, aRc, ARc);
    if (!ta && !tb) return d2Oi.slice(omc(aa) * nom + omc(bb));
    return zeros<mat>(neta, neta); };
  auto Cpe = [&](int p, int l) { return 0.5 * (trace(Hti * d2HtEtaP(p, l)) - trace(Hti * dHtP(p) * Hti * dHtE[l])); };
  auto Cpp = [&](int aa, int bb) { return 0.5 * (trace(Hti * d2Ht_pp(aa, bb)) - trace(Hti * dHtP(aa) * Hti * dHtP(bb))); };
  std::vector<vec> McolV(np); for (int p = 0; p < np; p++) McolV[p] = McolData(p);
  mat etaP(neta, np); for (int p = 0; p < np; p++) etaP.col(p) = -HfInv * McolEBE(p);
  auto eta2 = [&](int aa, int bb) -> vec {
    mat SmA = SmatEBE(aa).cols(0, neta - 1), SmB = SmatEBE(bb).cols(0, neta - 1);
    vec b = SvecEBE(aa, bb) + SmA * etaP.col(bb) + SmB * etaP.col(aa);
    for (int l = 0; l < neta; l++) { double acc = 0.0;
      for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++) acc += etaP(s, aa) * Tnf(l, s, t) * etaP(t, bb);
      b[l] += acc; }
    return vec(-HfInv * b); };
  std::vector<vec> CpeRow(np);
  for (int p = 0; p < np; p++) { vec r(neta); for (int l = 0; l < neta; l++) r[l] = Cpe(p, l); CpeRow[p] = r; }
  mat R(np, np, fill::zeros);
  for (int aa = 0; aa < np; aa++) for (int bb = aa; bb < np; bb++) {
    vec e2 = eta2(aa, bb);
    double dat = d2Phi(aa, bb) + dot(McolV[aa], etaP.col(bb)) + dot(McolV[bb], etaP.col(aa)) +
      as_scalar(etaP.col(aa).t() * H * etaP.col(bb)) + dot(gPhi, e2);
    double ld = Cpp(aa, bb) + dot(CpeRow[aa], etaP.col(bb)) + dot(CpeRow[bb], etaP.col(aa)) +
      as_scalar(etaP.col(aa).t() * Cee * etaP.col(bb)) + dot(Cen, e2);
    R(aa, bb) = R(bb, aa) = dat + ld;
  }
  return R;
}

// Batched (f,R) FOCE observed-information R summed over ALL subjects in one OpenMP call.
// aRe/aRc/ARe/ARc are the per-subject frozen-R0 sensitivities resolved in R (from E/E0),
// concatenated over observations (obsOffset[i]..obsOffset[i+1]-1 are subject i's rows).
// [[Rcpp::export]]
arma::mat foceiRAllFoceFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                           const arma::mat& aRe, const arma::mat& aRc,
                           const arma::cube& ARe, const arma::cube& ARc, const arma::mat& dvSens,
                           const arma::mat& dvSens2, const arma::ivec& censv, const arma::vec& limv,
                           const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                           const arma::mat& ehat, const arma::ivec& obsOffset,
                           const arma::mat& Oi, const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                           int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP, int ncores) {
  const int nsub = (int)ehat.n_rows;
  const int np = ndirP + nom;
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir);
  const bool hasCens = ((int)censv.n_elem == (int)fv.n_elem);
  cube Rall(np, np, nsub, fill::zeros);
  // arma's inv() throws on a singular H/Ht (Makevars.in sets ARMA_DONT_USE_OPENMP but not
  // ARMA_DONT_USE_EXCEPTIONS), and an exception escaping an OpenMP structured block is
  // std::terminate -- the R PROCESS dies.  It is not an R condition, so the driver's
  // tryCatch(..., error=function(e) NULL) cannot intercept it and the FD fallback never
  // runs.  (innerOpt in inner.cpp wraps its region for exactly this reason.)  Catch per
  // subject and poison it: the result carries NaN and the R driver's is.finite() gate
  // degrades to finite differences, which is the intended behaviour.
  nmForEach(nsub, ncores, ncores > 1, nmStatic, [&](int i) {
    try {
      int o0 = obsOffset[i], o1 = obsOffset[i + 1] - 1;
      mat dvi = hasDv ? mat(dvSens.rows(o0, o1)) : mat(o1 - o0 + 1, 0);
      mat dv2i = hasDv ? mat(dvSens2.rows(o0, o1)) : mat(o1 - o0 + 1, 0);
      ivec censi = hasCens ? ivec(censv.subvec(o0, o1)) : ivec();
      vec limi = hasCens ? vec(limv.subvec(o0, o1)) : vec();
      Rall.slice(i) = foceiRSubjectFoceFR_(a.rows(o0, o1), A.rows(o0, o1), Ath.rows(o0, o1),
                                           aRe.rows(o0, o1), aRc.rows(o0, o1), ARe.rows(o0, o1), ARc.rows(o0, o1), dvi, dv2i,
                                           censi, limi, fv.subvec(o0, o1), yv.subvec(o0, o1), R0v.subvec(o0, o1),
                                           ehat.row(i).t(), Oi, dOi, d2Oi, d2LD,
                                           neta, ndir, ndirP, nom, dirP);
    } catch (...) {
      Rall.slice(i).fill(datum::nan);
    }
  });
  mat R = sum(Rall, 2);
  return R;
}

// First-order (lean) FOCE (#1496).  The FOCE objective 2 Phi(R0) + log|Ht| is taken at the
// root of the interaction-free score S = Oi eta + sum q0 a, so with Hf = dS/deta (not
// symmetric under foce+) the Lagrangian L = 2 Phi + log|Ht| - v'S is stationary in eta for
// Hf' v = 2 dPhi/deta + up, up_l = tr(T dHt/deta_l).  Hf = Oi + sum (q1 a a' + rfR a aRe')
// + Cf, Cf = sum q0 A (nu_c pairs).  The per-observation partials of L over (f, R0, a):
//   f: 2 direct rf + pfff a'Ta - (a'v) q1,  R0: 2 direct rR + pffR a'Ta - (a'v) rfR,
//   a: 2 dff Ta - v q0.
// fp (foce+): R0 is the live R, its seed goes on R; nonmem: R0 is the eta = 0 R, its seed
// w is the population-prediction term's.  direct = 0, v = 0 gives sweep A (up).
struct FoceLeanBlock {
  vec rf, rR, q1, rfR, dff, pfff, pffR;
  mat Hf, Ht, T;
  vec gPhi;
};
static void foceLeanBlock(const mat& a, const mat& aRe, const ivec& censv, const vec& limv,
                          int censOpt, const vec& fv, const vec& yv, const vec& R0v,
                          const vec& ehat, const mat& Oi, int neta, const mat* Cf,
                          FoceLeanBlock& b) {
  const int nobs = (int)a.n_rows;
  vec res = yv - fv, rRR = square(res) / pow(R0v, 3) - 0.5 / square(R0v);
  b.rf = -res / R0v; b.rR = 0.5 * (1.0 / R0v - square(res) / square(R0v));
  b.q1 = 1.0 / R0v; b.rfR = res / square(R0v);
  vec dfr, drr, pfRR, pRRR, pfrf;
  censGradCoefs(censv, limv, fv, yv, R0v, censOpt, nobs, b.rf, b.rR, b.q1, b.rfR, rRR,
                b.dff, dfr, drr, b.pfff, b.pffR, pfRR, pRRR, pfrf);
  b.Hf = Oi; b.Ht = Oi; b.gPhi = Oi * ehat;
  for (int l = 0; l < neta; l++) {
    for (int o = 0; o < nobs; o++) b.gPhi[l] += b.rf[o] * a(o, l) + b.rR[o] * aRe(o, l);
    for (int m = 0; m < neta; m++) {
      double sh = 0.0, st = 0.0;
      for (int o = 0; o < nobs; o++) {
        sh += b.q1[o] * a(o, l) * a(o, m) + b.rfR[o] * a(o, l) * aRe(o, m);
        st += b.dff[o] * a(o, l) * a(o, m);
      }
      b.Hf(l, m) += sh; b.Ht(l, m) += st;
    }
  }
  if (Cf != nullptr) b.Hf += *Cf;
  b.T = inv(b.Ht);
}
// seeds at multiplier v; Rs = the R0 seed (caR under fp, else the pop seed w)
static void foceLeanSeedsCore(const FoceLeanBlock& b, const mat& a, const vec& v, double direct,
                              int neta, vec& ca, vec& Rs, mat& cA) {
  const int nobs = (int)a.n_rows;
  ca.zeros(nobs); Rs.zeros(nobs); cA.zeros(nobs, neta);
  for (int o = 0; o < nobs; o++) {
    vec ao = a.row(o).head(neta).t(), Ta = b.T * ao;
    double qaa = dot(ao, Ta), av = dot(ao, v);
    ca[o] = 2.0 * direct * b.rf[o] + b.pfff[o] * qaa - av * b.q1[o];
    Rs[o] = 2.0 * direct * b.rR[o] + b.pffR[o] * qaa - av * b.rfR[o];
    for (int l = 0; l < neta; l++) cA(o, l) = 2.0 * b.dff[o] * Ta[l] - v[l] * b.rf[o];
  }
}
static vec foceLeanV(const FoceLeanBlock& b, const vec& up) {
  return solve(b.Hf.t(), 2.0 * b.gPhi + up);
}
// R0-chain of column c of X (dR0) under the R0 seed wt: its L row g and dS/dp M
static void foceR0Row(const FoceLeanBlock& b, const mat& a, const vec& wt, const mat& X, int c, int neta,
                      double& g, vec& M) {
  g = 0.0; M.zeros(neta);
  for (int o = 0; o < (int)a.n_rows; o++) {
    g += wt[o] * X(o, c);
    for (int l = 0; l < neta; l++) M[l] += a(o, l) * b.rfR[o] * X(o, c);
  }
}
// mu-referenced thetas' rows: [Oi (v - 2 eta)]_d (+ nonmem: the R0 chain of aRc_d); an
// adjoint theta's row is the caller's sweep row
static void foceLeanMuRows(const FoceLeanBlock& b, const LeanEta& e, const mat& a, const mat& aRc,
                           const mat& Oi, const vec& wt, const ivec& dirTh, int nth, int neta, int fp,
                           vec& g, mat& etaP) {
  for (int pp = 0; pp < nth; pp++) {
    int d = dirTh[pp] - 1;
    if (d < 0 || d >= neta) continue;
    vec M = b.Hf.col(d) - Oi.col(d);
    g[pp] = e.eOi[d];
    if (!fp) { double gr; vec Mr; foceR0Row(b, a, wt, aRc, d, neta, gr, Mr); g[pp] += gr; M += Mr; }
    etaP.col(pp) = -e.HiM * M;
  }
}

// Seeds of the lean FOCE three-pass sweep: without Cf/up (pass 0) q0 (nu_c: Cf) and sweep A
// (up); with them (pass 1) sweep B and, under nonmem, the pop seeds w (else 0).  cAR is 0.
void foceLeanSeedsFR_(const arma::mat& a, const arma::mat& aRe,
                      const arma::ivec& censv, const arma::vec& limv, int censOpt,
                      const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                      const arma::vec& ehat, const arma::mat& Oi, int neta, int fp,
                      const arma::mat* Cf, const arma::vec* up,
                      arma::vec& q0, arma::vec& ca, arma::vec& caR, arma::mat& cA,
                      arma::vec& w, arma::vec* vOut) {
  FoceLeanBlock b;
  foceLeanBlock(a, aRe, censv, limv, censOpt, fv, yv, R0v, ehat, Oi, neta, Cf, b);
  const bool B = Cf != nullptr && up != nullptr;
  vec v = !B ? vec(neta, fill::zeros) : foceLeanV(b, *up);
  vec Rs;
  if (vOut != nullptr) *vOut = v;
  q0 = b.rf;
  foceLeanSeedsCore(b, a, v, B ? 1.0 : 0.0, neta, ca, Rs, cA);
  caR = fp ? Rs : vec(Rs.n_elem, fill::zeros);
  w = (fp || !B) ? vec(Rs.n_elem, fill::zeros) : Rs;
}

// First-order (lean) FOCE per-subject gradient, foceiGradSubjectFoceFR_'s layout without A:
// Cf and up come from the sweep.  A mu-referenced theta's row is [Oi (v - 2 eta)]_d plus,
// under nonmem, its R0 chain w'aRc_d; a sigma's is w'R0sig_c; an adjoint theta's row is the
// caller's (sweep B + explicit [+ pop sweep]).
void foceiGradSubjectFoceLeanFR_(const arma::mat& a, const arma::mat& aRe, const arma::mat& aRc,
                                 const arma::mat& R0sig, const arma::ivec& censv,
                                 const arma::vec& limv, const arma::vec& fv, const arma::vec& yv,
                                 const arma::vec& R0v, const arma::vec& ehat, const arma::mat& Oi,
                                 const arma::cube& dOiEst, const arma::vec& tr28,
                                 const arma::mat& Cf, const arma::vec& up,
                                 int neta, int nth, int nsg, int nom,
                                 const arma::ivec& dirTh, const arma::ivec& sigCol, int fp,
                                 arma::vec& g_out, arma::mat& etaP_out, int censOpt) {
  const int np = nth + nsg + nom;
  FoceLeanBlock b;
  foceLeanBlock(a, aRe, censv, limv, censOpt, fv, yv, R0v, ehat, Oi, neta, &Cf, b);
  LeanEta e;
  e.H = b.Hf; e.HiM = inv(b.Hf); e.v = e.HiM.t() * (2.0 * b.gPhi + up);
  e.eOi = Oi * (e.v - 2.0 * ehat);
  vec ca, Rs; mat cA;
  foceLeanSeedsCore(b, a, e.v, 1.0, neta, ca, Rs, cA);
  vec g(np, fill::zeros);
  mat etaP(neta, np, fill::zeros);
  foceLeanMuRows(b, e, a, aRc, Oi, Rs, dirTh, nth, neta, fp, g, etaP);
  for (int k = 0; k < nsg; k++) {
    double gr; vec Mr; foceR0Row(b, a, Rs, R0sig, sigCol[k] - 1, neta, gr, Mr);
    g[nth + k] = gr;
    etaP.col(nth + k) = -e.HiM * Mr;
  }
  for (int k = 0; k < nom; k++) leanOmegaRow(e, b.T, ehat, dOiEst.slice(k), tr28[k], nth + nsg + k, g, etaP);
  g_out = g; etaP_out = etaP;
}

// Test wrapper (#1496): seeds contracted with direction column d of a/aR/A (and of AR
// when cAR is given), the sweep quadrature the engine computes for d
static double seedQuad(const arma::vec &ca, const arma::vec &caR, const arma::mat &cA,
                       const arma::mat *cAR, const arma::mat &a, const arma::mat &aR,
                       const arma::cube &A, const arma::cube *AR, int d) {
  double s = 0.0;
  for (int o = 0; o < (int)a.n_rows; o++) {
    s += ca[o] * a(o, d) + caR[o] * aR(o, d);
    for (int l = 0; l < (int)cA.n_cols; l++)
      s += cAR != nullptr ? cA(o, l) * A(o, l, d) + (*cAR)(o, l) * (*AR)(o, l, d) : cA(o, l) * A(o, l, d);
  }
  return s;
}

// Unit test (#1496): one synthetic subject through the lean FOCE kernel and seeds, the sweeps
// replaced by contractions with A (eta-hat) and the direction columns.  Returns list(old, lean,
// etaPold, etaPlean), old from foceiGradSubjectFoceFR_.
extern "C" SEXP _nlmixr2est_foceLeanTest_(SEXP inS) {
BEGIN_RCPP
  Rcpp::List in(inS);
  const int neta = Rcpp::as<int>(in["neta"]), nth = Rcpp::as<int>(in["nth"]);
  const int nsg = Rcpp::as<int>(in["nsg"]), nom = Rcpp::as<int>(in["nom"]), fp = Rcpp::as<int>(in["fp"]);
  const int censOpt = Rcpp::as<int>(in["censOpt"]);
  arma::mat a = Rcpp::as<arma::mat>(in["a"]), aRe = Rcpp::as<arma::mat>(in["aRe"]);
  arma::mat aRc = Rcpp::as<arma::mat>(in["aRc"]), R0sig = Rcpp::as<arma::mat>(in["R0sig"]);
  arma::cube A = Rcpp::as<arma::cube>(in["A"]), dOi = Rcpp::as<arma::cube>(in["dOi"]);
  arma::ivec cens = Rcpp::as<arma::ivec>(in["cens"]), dirTh = Rcpp::as<arma::ivec>(in["dirTh"]);
  arma::ivec sigCol = Rcpp::as<arma::ivec>(in["sigCol"]);
  arma::vec lim = Rcpp::as<arma::vec>(in["lim"]), f = Rcpp::as<arma::vec>(in["f"]);
  arma::vec y = Rcpp::as<arma::vec>(in["y"]), R0 = Rcpp::as<arma::vec>(in["R0"]);
  arma::vec eta = Rcpp::as<arma::vec>(in["eta"]), tr28 = Rcpp::as<arma::vec>(in["tr28"]);
  arma::mat Oi = Rcpp::as<arma::mat>(in["Oi"]);
  const int nobs = (int)a.n_rows;
  arma::vec gOld, gNew;
  arma::mat eOld, eNew;
  foceiGradSubjectFoceFR_(a, A, aRe, aRc, R0sig, arma::mat(), cens, lim, f, y, R0, eta, Oi, dOi,
                          tr28, neta, nth, nsg, nom, dirTh, sigCol, fp, gOld, eOld, censOpt);
  // the sweeps: sum_o [ca a(o,d) + caR aR(o,d) + sum_l cA(o,l) A(o,l,d)] over a direction d
  arma::vec q0, ca, caR, w;
  arma::mat cA;
  auto sweep = [&](int d, const arma::mat& aR) { return seedQuad(ca, caR, cA, nullptr, a, aR, A, nullptr, d); };
  foceLeanSeedsFR_(a, aRe, cens, lim, censOpt, f, y, R0, eta, Oi, neta, fp, nullptr, nullptr,
                   q0, ca, caR, cA, w, nullptr);
  arma::mat Cf(neta, neta, arma::fill::zeros);
  arma::vec up(neta);
  for (int l = 0; l < neta; l++) {
    up[l] = sweep(l, aRe);
    for (int m = 0; m < neta; m++) for (int o = 0; o < nobs; o++) Cf(l, m) += q0[o] * A(o, l, m);
  }
  foceLeanSeedsFR_(a, aRe, cens, lim, censOpt, f, y, R0, eta, Oi, neta, fp, &Cf, &up,
                   q0, ca, caR, cA, w, nullptr);
  foceiGradSubjectFoceLeanFR_(a, aRe, aRc, R0sig, cens, lim, f, y, R0, eta, Oi, dOi, tr28, Cf, up,
                              neta, nth, nsg, nom, dirTh, sigCol, fp, gNew, eNew, censOpt);
  for (int pp = 0; pp < nth; pp++) {
    int d = dirTh[pp] - 1;
    if (d < neta) continue;
    gNew[pp] = sweep(d, aRc) + arma::dot(w, aRc.col(d));   // sweep B (+ the pop sweep)
  }
  return Rcpp::List::create(Rcpp::_["old"] = gOld, Rcpp::_["lean"] = gNew,
                            Rcpp::_["etaPold"] = eOld, Rcpp::_["etaPlean"] = eNew);
END_RCPP
}

// AGQ (nAGQ > 1) per-subject outer gradient.
// FOCEI with one term of the objective replaced (inner.cpp LikInner2): l(etahat) ->
// log(sum_k a_k), a_k = w_k exp(x_k'x_k) exp(l(etaCur_k)), etaCur_k = etahat +
// sqrt(2)*Ginv x_k, Ginv = chol(Ht)^-1 (the sqrt(2) node scaling and exp(x'x) untilt match
// inner.cpp).  The log-det/Omega/tbs terms are unchanged, so the FOCEI trace
// term carries over as-is:
//
//   g[p] = 2*sum_k pi_k*[dPhi_p(etaCur_k) + Phi_eta(etaCur_k)'(etaP[,p] + dGinv_p x_k)]
//          + tr(Hti * dHtStar_p),   pi_k = a_k / sum(a)
//
// The envelope theorem does not apply off the mode, so Phi_eta(etaCur_k) != 0 and the
// moving mode enters via both etaP and dGinv_p x_k.  dGinv_p = -Ginv * PhiU(Ginv'
// dHtStar_p Ginv) (PhiU = triu, diagonal halved; from dHt = dH0'H0 + H0'dH0) reuses the
// dHtStar_p the trace term already forms -- no new sensitivity tier.  2nd order only, as
// for FOCEI: the determinant Ht is the Gauss-Newton form (calcEtaHessian contracts only
// a/rp, no d2f/deta2), so d(log|Ht|)/dtheta needs only d2f/(deta dtheta).
//
// The eta-hat block MIRRORS foceiGradSubjectFR_ rather than refactoring that merged,
// validated kernel; the nAGQ=1 identity test guards the duplication against drift.
// Node arrays are node-major: node k occupies rows k*nobs .. k*nobs+nobs-1; y is
// node-invariant. Censored rows use the same likelihood and partials as the inner solve.
void foceiGradSubjectAgqFR_(const arma::mat& a, const arma::cube& A,
                            const arma::mat& aR, const arma::cube& AR,
                            const arma::mat& Rsig, const arma::cube& RsigDir,
                            const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                            const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                            const arma::vec& fN, const arma::vec& RN,
                            const arma::mat& qx, const arma::mat& qw,
                            const arma::vec& ehat, const arma::mat& Oi,
                            const arma::cube& dOiEst, const arma::vec& tr28,
                            int neta, int nth, int nsg, int nom,
                            const arma::ivec& dirTh, const arma::ivec& sigCol,
                            arma::vec& g_out, arma::mat& etaP_out, bool& ok_out,
                            const arma::ivec& censv, const arma::vec& limv, int censOpt) {
  ok_out = false;
  const int nobs = (int)a.n_rows;
  const int ndir = (int)a.n_cols;
  const int np = nth + nsg + nom;
  const int nn = (int)qx.n_rows;
  // ---- eta-hat block (mirrors foceiGradSubjectFR_) ----
  vec res = yv - fv;
  vec rf = -res / Rv, rR = 0.5 * (1.0 / Rv - square(res) / square(Rv));
  vec rff = 1.0 / Rv, rfR = res / square(Rv), rRR = 0.5 * (-1.0 / square(Rv) + 2.0 * square(res) / pow(Rv, 3));
  vec dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf;
  censGradCoefs(censv, limv, fv, yv, Rv, censOpt, nobs,
                rf, rR, rff, rfR, rRR, dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf);
  mat H = Oi, Ht = Oi, N(neta, ndir, fill::zeros);
  for (int l = 0; l < neta; l++) {
    for (int m = 0; m < neta; m++) {
      double sh = 0.0, sht = 0.0;
      for (int o = 0; o < nobs; o++) {
        sh += rff[o] * a(o, l) * a(o, m) + rfR[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
          rRR[o] * aR(o, l) * aR(o, m) + rf[o] * A(o, l, m) + rR[o] * AR(o, l, m);
        sht += dff[o] * a(o, l) * a(o, m) + dfr[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
          drr[o] * aR(o, l) * aR(o, m);
      }
      H(l, m) += sh; Ht(l, m) += sht;
    }
    for (int d = 0; d < ndir; d++) {
      double s = 0.0;
      for (int o = 0; o < nobs; o++)
        s += rff[o] * a(o, l) * a(o, d) + rfR[o] * (a(o, l) * aR(o, d) + aR(o, l) * a(o, d)) +
          rRR[o] * aR(o, l) * aR(o, d) + rf[o] * A(o, l, d) + rR[o] * AR(o, l, d);
      N(l, d) = s;
    }
  }
  mat HiM, Hti;
  if (!inv(HiM, H) || !inv(Hti, Ht)) return;
  mat Nsg(neta, nsg, fill::zeros);
  for (int l = 0; l < neta; l++)
    for (int k = 0; k < nsg; k++) {
      int c = sigCol[k] - 1; double s = 0.0;
      for (int o = 0; o < nobs; o++)
        s += rfR[o] * a(o, l) * Rsig(o, c) + rRR[o] * aR(o, l) * Rsig(o, c) + rR[o] * RsigDir(o, l, c);
      Nsg(l, k) = s;
    }
  // hoisted exactly as in foceiGradSubjectFR_: indexed (o, s) only, so computed once per
  // direction rather than neta^2 times per (s, o).  Kept identical to that kernel on
  // purpose -- this block mirrors it, and the nAGQ=1 identity test only guards the
  // numerics, not the shape.
  std::vector<mat> dHtD(ndir);
  vec ddff(nobs), ddfr(nobs), ddrr(nobs);
  for (int s = 0; s < ndir; s++) {
    for (int o = 0; o < nobs; o++) {
      ddff[o] = pfff[o] * a(o, s) + pffR[o] * aR(o, s);
      ddfr[o] = pfrf[o] * a(o, s) + pfRR[o] * aR(o, s);
      ddrr[o] = pfRR[o] * a(o, s) + pRRR[o] * aR(o, s);
    }
    mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++)
      for (int m = 0; m < neta; m++) {
        double v = 0.0;
        for (int o = 0; o < nobs; o++) {
          v += ddff[o] * a(o, l) * a(o, m) + dff[o] * (A(o, l, s) * a(o, m) + a(o, l) * A(o, m, s)) +
            ddfr[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
            dfr[o] * (A(o, l, s) * aR(o, m) + a(o, l) * AR(o, m, s) + AR(o, l, s) * a(o, m) + aR(o, l) * A(o, m, s)) +
            ddrr[o] * aR(o, l) * aR(o, m) + drr[o] * (AR(o, l, s) * aR(o, m) + aR(o, l) * AR(o, m, s));
        }
        D(l, m) = v;
      }
    dHtD[s] = D;
  }
  std::vector<mat> dHtSg(nsg);
  vec sdff(nobs), sdfr(nobs), sdrr(nobs);
  for (int k = 0; k < nsg; k++) {
    int c = sigCol[k] - 1; mat D(neta, neta, fill::zeros);
    for (int o = 0; o < nobs; o++) {
      sdff[o] = pffR[o] * Rsig(o, c); sdfr[o] = pfRR[o] * Rsig(o, c); sdrr[o] = pRRR[o] * Rsig(o, c);
    }
    for (int l = 0; l < neta; l++)
      for (int m = 0; m < neta; m++) {
        double v = 0.0;
        for (int o = 0; o < nobs; o++) {
          v += sdff[o] * a(o, l) * a(o, m) +
            sdfr[o] * (a(o, l) * aR(o, m) + aR(o, l) * a(o, m)) +
            dfr[o] * (a(o, l) * RsigDir(o, m, c) + RsigDir(o, l, c) * a(o, m)) +
            sdrr[o] * aR(o, l) * aR(o, m) + drr[o] * (RsigDir(o, l, c) * aR(o, m) + aR(o, l) * RsigDir(o, m, c));
        }
        D(l, m) = v;
      }
    dHtSg[k] = D;
  }
  auto Mcol = [&](int pp) {
    vec r(neta, fill::zeros);
    if (pp < nth) r = N.col(dirTh[pp] - 1);
    else if (pp < nth + nsg) r = Nsg.col(pp - nth);
    else r = dOiEst.slice(pp - nth - nsg) * ehat;
    return r;
  };
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < np; pp++) etaP.col(pp) = -HiM * Mcol(pp);
  // ---- Cholesky factor of Ht and its differential (the AGQ-specific algebra) ----
  // A non-PD Ht means the C++ objective took the nmNearPD/cholSE branch, which is a
  // different (non-smooth) function -- bail so the caller falls back to finite differences.
  mat H0;
  if (!chol(H0, Ht)) return;                       // Ht = H0'H0, H0 upper triangular
  mat Ginv;
  if (!inv(Ginv, trimatu(H0))) return;
  std::vector<mat> dHtStarL(np), dGinvL(np);
  for (int pp = 0; pp < np; pp++) {
    mat dS;
    if (pp < nth) dS = dHtD[dirTh[pp] - 1];
    else if (pp < nth + nsg) dS = dHtSg[pp - nth];
    else dS = dOiEst.slice(pp - nth - nsg);
    for (int l = 0; l < neta; l++) dS += etaP(l, pp) * dHtD[l];
    dHtStarL[pp] = dS;
    mat U = Ginv.t() * dS * Ginv;                  // = U' + U with U upper triangular
    mat Pu = trimatu(U); Pu.diag() *= 0.5;         // PhiU: triu with the diagonal halved
    dGinvL[pp] = -Ginv * Pu;
  }
  // ---- node loop ----
  // l(eta) up to an eta-independent constant (cancels in pi_k and in l - l0)
  double l0 = 0.0;
  bool hasCens = (int)censv.n_elem == nobs;
  for (int o = 0; o < nobs; o++) {
    double ll = -0.5*(std::log(Rv[o])+res[o]*res[o]/Rv[o]);
    double limit = limv.n_elem == (unsigned)nobs ? limv[o] : R_NegInf;
    l0 += hasCens ?
      doCensNormal1(censv[o], yv[o], limit, ll, fv[o], Rv[o]) : ll;
  }
  l0 -= 0.5*as_scalar(ehat.t()*Oi*ehat);
  vec lognode(nn, fill::zeros);
  mat perNode(nn, np, fill::zeros);
  vec rfk(nobs), rRk(nobs);
  for (int k = 0; k < nn; k++) {
    vec x = qx.row(k).t();
    vec etaCur = ehat + M_SQRT2 * Ginv * x;   // sqrt(2)*Ginv*x, matching inner.cpp node placement
    int b = k * nobs;                              // node k block start
    double lk = 0.0;
    for (int o = 0; o < nobs; o++) {
      double Rk = RN[b + o], rk = yv[o] - fN[b + o];
      double ll = -0.5*(std::log(Rk)+rk*rk/Rk);
      double limit = limv.n_elem == (unsigned)nobs ? limv[o] : R_NegInf;
      lk += hasCens ?
        doCensNormal1(censv[o], yv[o], limit, ll, fN[b + o], Rk) : ll;
      rfk[o] = -rk / Rk;
      rRk[o] = 0.5 * (1.0 / Rk - rk * rk / (Rk * Rk));
      if (hasCens && (censv[o] != 0 || R_FINITE(limit))) {
        double cp[9] = {};
        censNormalPartials(censv[o],yv[o],limit,fN[b+o],Rk,2,cp);
        rfk[o] = cp[0]; rRk[o] = cp[1];
      }
    }
    lk -= 0.5*as_scalar(etaCur.t()*Oi*etaCur);
    double lw = 0.0, xx = 0.0;
    for (int j = 0; j < neta; j++) { lw += std::log(qw(k, j)); xx += qx(k, j) * qx(k, j); }
    lognode[k] = lw + xx + (lk - l0);   // exp(x'x) untilt (was 0.5*x'x)
    // Phi_eta at the NODE: nonzero (no envelope theorem off the mode)
    vec gPhik = Oi * etaCur;
    for (int l = 0; l < neta; l++) {
      double s = 0.0;
      for (int o = 0; o < nobs; o++) s += rfk[o] * aN(b + o, l) + rRk[o] * aRN(b + o, l);
      gPhik[l] += s;
    }
    for (int pp = 0; pp < np; pp++) {
      double dphi;
      if (pp < nth) {
        int d = dirTh[pp] - 1; double s = 0.0;
        for (int o = 0; o < nobs; o++) s += rfk[o] * aN(b + o, d) + rRk[o] * aRN(b + o, d);
        dphi = s;
      } else if (pp < nth + nsg) {
        int c = sigCol[pp - nth] - 1; double s = 0.0;
        for (int o = 0; o < nobs; o++) s += rRk[o] * RsigN(b + o, c);
        dphi = s;
      } else {
        // the -tr28 constant is node-independent; sum_k pi_k = 1 passes it through
        int kk = pp - nth - nsg;
        dphi = 0.5 * as_scalar(etaCur.t() * dOiEst.slice(kk) * etaCur) - tr28[kk];
      }
      vec dEta = etaP.col(pp) + M_SQRT2 * dGinvL[pp] * x;   // sqrt(2) on dGinv*x
      perNode(k, pp) = dphi + dot(gPhik, dEta);
    }
  }
  if (!lognode.is_finite()) return;
  vec pk = exp(lognode - lognode.max());
  double sp = accu(pk);
  if (!(sp > 0.0) || !std::isfinite(sp)) return;
  pk /= sp;                                        // quadrature posterior weights
  vec g(np, fill::zeros);
  for (int pp = 0; pp < np; pp++)
    g[pp] = 2.0 * dot(pk, perNode.col(pp)) + trace(Hti * dHtStarL[pp]);
  g_out = g; etaP_out = etaP; ok_out = true;
}
