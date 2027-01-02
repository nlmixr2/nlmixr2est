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

// The Gaussian rho(f,R,y) partials: score (rf, rR) and second derivatives (rff, rfR, rRR)
static inline void foceiRhoPartials(const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                    arma::vec& rf, arma::vec& rR, arma::vec& rff, arma::vec& rfR, arma::vec& rRR) {
  vec res = yv - fv;
  rf = -res / Rv; rR = 0.5 * (1.0 / Rv - square(res) / square(Rv));
  rff = 1.0 / Rv; rfR = res / square(Rv); rRR = 0.5 * (-1.0 / square(Rv) + 2.0 * square(res) / pow(Rv, 3));
}

// The LIMIT's own move under an estimated lambda (#2043).  The kernels chain a lambda
// direction through a - dvSens, which moves a censored row's LIMIT as far as its DV; on an
// M2/M4 row e(o,d) = dLIMIT'/dlambda - dDV'/dlambda is the rest, taken through the
// LIMIT partials of rho.  All zero without a finite LIMIT or without limSens; the
// determinant terms ffL/frL/rrL only under censOption "laplace" (1).
struct CensLimMove {
  mat e;
  vec L, fL, rL, ffL, frL, rrL;
};
// One M2/M4 row's LIMIT partials; a non-finite partial is 0 as in censNormalDvPartials.
static void censLimRowFill(CensLimMove& m, int o, double cens, double y, double lim, double f,
                           double r, int censOpt) {
  double cp[6];
  censNormalLimPartials(cens, y, lim, f, r, cp);
  for (double &c : cp) if (!R_FINITE(c)) c = 0.0;
  m.L[o] = cp[0]; m.fL[o] = cp[1]; m.rL[o] = cp[2];
  if (censOpt != 1) return;   // only the laplace determinant reads the LIMIT
  m.ffL[o] = cp[3]; m.frL[o] = cp[4]; m.rrL[o] = cp[5];
}
static CensLimMove censLimMove(const mat& dvSens, const mat& limSens, const ivec& censv,
                               const vec& limv, const vec& fv, const vec& yv, const vec& Rv,
                               int nobs, int ndir, int censOpt) {
  CensLimMove m;
  m.e.zeros(nobs, ndir);
  m.L.zeros(nobs); m.fL.zeros(nobs); m.rL.zeros(nobs);
  m.ffL.zeros(nobs); m.frL.zeros(nobs); m.rrL.zeros(nobs);
  const bool shapeOk = limSens.n_rows == (uword)nobs && limSens.n_cols == (uword)ndir &&
    limv.n_elem == (uword)nobs && censv.n_elem == (uword)nobs &&
    dvSens.n_rows == (uword)nobs && dvSens.n_cols == (uword)ndir;
  if (!shapeOk) return m;
  const mat move = limSens - dvSens;
  for (int o = 0; o < nobs; o++) {
    if (!R_FINITE(limv[o])) continue;
    m.e.row(o) = move.row(o);
    censLimRowFill(m, o, (double)censv[o], yv[o], limv[o], fv[o], Rv[o], censOpt);
  }
  return m;
}

// (f,R) FOCEI per-subject outer gradient.
// The prediction f and the variance R are independent solved quantities: a/A are the
// prediction sensitivities, aR/AR the variance sensitivities, and a residual sigma is a
// pseudo-direction (df/dsigma=0, dR/dsigma=Rsig).  The rho(f,R,y) partials are
// model-independent closed forms computed here from f/y/R, so ANY variance structure works.
// Writes g_out (np) and etaP_out (neta x np).
// objective-as-Lagrangian multiplier: lambda = H^-1 (d log det Ht / d eta)^T (H the exact inner Hessian)
static void foceiLagrangeLam(arma::vec* lamOut, const mat& HiM, const mat& Hti, const std::vector<mat>& dHtD,
                             int neta) {
  if (lamOut == nullptr) return;
  vec u(neta);
  for (int l = 0; l < neta; l++) u[l] = trace(Hti * dHtD[l]);
  *lamOut = HiM * u;
}
// True when every block foceiGradSubjectFR_ reads matches a's nobs x ndir layout and
// every direction/sigma index is in range.
static bool foceiGradFRMatShapeOk(const mat& a, const cube& A, const mat& aR, const cube& AR,
                                  const vec& fv, const vec& yv, const vec& Rv) {
  const uword no = a.n_rows, nd = a.n_cols;
  if (fv.n_elem != no || yv.n_elem != no || Rv.n_elem != no) return false;
  if (aR.n_rows != no || aR.n_cols != nd) return false;
  if (A.n_rows != no || A.n_cols != nd || A.n_slices != nd) return false;
  return AR.n_rows == no && AR.n_cols == nd && AR.n_slices == nd;
}
static bool foceiGradFRSigOk(const mat& a, const mat& Rsig, const cube& RsigDir,
                             const arma::ivec& sigCol, int nsg) {
  if (nsg == 0) return true;
  const uword no = a.n_rows, nd = a.n_cols;
  if (Rsig.n_rows != no || RsigDir.n_rows != no || RsigDir.n_cols < nd) return false;
  for (int k = 0; k < nsg; k++) {
    const int c = sigCol[k];
    if (c < 1 || c > (int)Rsig.n_cols || c > (int)RsigDir.n_slices) return false;
  }
  return true;
}
static bool foceiGradFRShapeOk(const mat& a, const cube& A, const mat& aR, const cube& AR,
                               const mat& Rsig, const cube& RsigDir,
                               const vec& fv, const vec& yv, const vec& Rv, const mat& Oi,
                               int neta, int nth, int nsg,
                               const arma::ivec& dirTh, const arma::ivec& sigCol) {
  const int nd = (int)a.n_cols;
  if (neta > nd || Oi.n_rows != (uword)neta || Oi.n_cols != (uword)neta) return false;
  if (nth > (int)dirTh.n_elem || nsg > (int)sigCol.n_elem) return false;
  if (!foceiGradFRMatShapeOk(a, A, aR, AR, fv, yv, Rv)) return false;
  for (int p = 0; p < nth; p++) if (dirTh[p] < 1 || dirTh[p] > nd) return false;
  return foceiGradFRSigOk(a, Rsig, RsigDir, sigCol, nsg);
}
// The eta-hat block shared by the (f,R) FOCEI gradient and the AGQ gradient: the rho partials and
// determinant coefficients, the exact inner Hessian H, the determinant Ht, N (eta x dir), Nsg
// (eta x sigma) and dHt/d(direction) (dHtD) and dHt/dsigma (dHtSg).  The coefficient sums over
// observations are indexed (o, s) or (o, k) only, so they are computed once per s / k.
struct FoceiEtaBlock {
  vec rf, rR, rff, rfR, rRR, dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf;
  mat H, Ht, N, Nsg;
  CensLimMove lm;   // the LIMIT's own move under an estimated lambda (#2043)
  std::vector<mat> dHtD, dHtSg;
};
static void foceiEtaBlockHN(FoceiEtaBlock& B, const mat& a, const cube& A, const mat& aR, const cube& AR,
                            const mat& dvSens, const mat& Oi, int nobs, int ndir) {
  const int neta = (int)Oi.n_rows;
  // a lambda DIRECTION also moves the DV, so the residual pred sensitivity is a-dvSens
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  B.H = Oi; B.Ht = Oi; B.N = mat(neta, ndir, fill::zeros);
  for (int l = 0; l < neta; l++) {
    for (int m = 0; m < neta; m++) {
      double sh = 0.0, sht = 0.0;
      for (int o = 0; o < nobs; o++) {
        sh += B.rff[o] * a.at(o, l) * a.at(o, m) + B.rfR[o] * (a.at(o, l) * aR.at(o, m) + aR.at(o, l) * a.at(o, m)) +
          B.rRR[o] * aR.at(o, l) * aR.at(o, m) + B.rf[o] * A.at(o, l, m) + B.rR[o] * AR.at(o, l, m);
        sht += B.dff[o] * a.at(o, l) * a.at(o, m) + B.dfr[o] * (a.at(o, l) * aR.at(o, m) + aR.at(o, l) * a.at(o, m)) +
          B.drr[o] * aR.at(o, l) * aR.at(o, m);
      }
      B.H.at(l, m) += sh; B.Ht.at(l, m) += sht;
    }
    for (int d = 0; d < ndir; d++) {
      double s = 0.0;
      for (int o = 0; o < nobs; o++) {
        double ad = hasDv ? a.at(o, d) - dvSens.at(o, d) : a.at(o, d);  // residual pred sensitivity
        s += B.rff[o] * a.at(o, l) * ad + B.rfR[o] * (a.at(o, l) * aR.at(o, d) + aR.at(o, l) * ad) +
          B.rRR[o] * aR.at(o, l) * aR.at(o, d) + B.rf[o] * A.at(o, l, d) + B.rR[o] * AR.at(o, l, d);
        s += (B.lm.fL[o] * a.at(o, l) + B.lm.rL[o] * aR.at(o, l)) * B.lm.e(o, d);
      }
      B.N.at(l, d) = s;
    }
  }
}
// dHt/d(direction s) (moving mode s=eta and explicit theta columns):
// d(dff)/ddir_s = pfff*a(s) + pffR*aR(s); d(dfr)/ddir_s = pfrf*a(s) + pfRR*aR(s);
// d(drr)/ddir_s = pfRR*a(s) + pRRR*aR(s).  The f-partial of dfr is pfrf, not pffR -- they
// differ for the Gauss-Newton determinant, where dfr is identically zero.
static void foceiEtaBlockDHtD(FoceiEtaBlock& B, const mat& a, const cube& A, const mat& aR, const cube& AR,
                              const mat& dvSens, int nobs, int ndir, int neta) {
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  B.dHtD.assign(ndir, mat());
  vec ddff(nobs), ddfr(nobs), ddrr(nobs);
  for (int s = 0; s < ndir; s++) {
    for (int o = 0; o < nobs; o++) {
      // the coefficients read y - f too (censored laplace): residual sensitivity for their f-partials
      const double as = hasDv ? a.at(o, s) - dvSens.at(o, s) : a.at(o, s);
      ddff[o] = B.pfff[o] * as + B.pffR[o] * aR.at(o, s);
      ddfr[o] = B.pfrf[o] * as + B.pfRR[o] * aR.at(o, s);
      ddrr[o] = B.pfRR[o] * as + B.pRRR[o] * aR.at(o, s);
      ddff[o] += B.lm.ffL[o] * B.lm.e(o, s); ddfr[o] += B.lm.frL[o] * B.lm.e(o, s);
      ddrr[o] += B.lm.rrL[o] * B.lm.e(o, s);
    }
    mat D(neta, neta, fill::zeros);
    for (int l = 0; l < neta; l++)
      for (int m = 0; m < neta; m++) {
        double v = 0.0;
        for (int o = 0; o < nobs; o++) {
          v += ddff[o] * a.at(o, l) * a.at(o, m) + B.dff[o] * (A.at(o, l, s) * a.at(o, m) + a.at(o, l) * A.at(o, m, s)) +
            ddfr[o] * (a.at(o, l) * aR.at(o, m) + aR.at(o, l) * a.at(o, m)) +
            B.dfr[o] * (A.at(o, l, s) * aR.at(o, m) + a.at(o, l) * AR.at(o, m, s) + AR.at(o, l, s) * a.at(o, m) +
                        aR.at(o, l) * A.at(o, m, s)) +
            ddrr[o] * aR.at(o, l) * aR.at(o, m) + B.drr[o] * (AR.at(o, l, s) * aR.at(o, m) + aR.at(o, l) * AR.at(o, m, s));
        }
        D.at(l, m) = v;
      }
    B.dHtD[s] = D;
  }
}
// sigma moves R only: d(dff)/dsig = pffR*Rsig, d(dfr)/dsig = pfRR*Rsig, d(drr)/dsig = pRRR*Rsig;
// aR moves via RsigDir, a is fixed.  Nsg is the eta x sigma block (df/dsigma=0).
static void foceiEtaBlockSigma(FoceiEtaBlock& B, const mat& a, const mat& aR, const mat& Rsig,
                               const cube& RsigDir, const ivec& sigCol, int nobs, int nsg, int neta) {
  B.Nsg = mat(neta, nsg, fill::zeros);
  for (int l = 0; l < neta; l++)
    for (int k = 0; k < nsg; k++) {
      int c = sigCol[k] - 1; double s = 0.0;
      for (int o = 0; o < nobs; o++)
        s += B.rfR[o] * a.at(o, l) * Rsig.at(o, c) + B.rRR[o] * aR.at(o, l) * Rsig.at(o, c) + B.rR[o] * RsigDir.at(o, l, c);
      B.Nsg.at(l, k) = s;
    }
  B.dHtSg.assign(nsg, mat());
  vec sdff(nobs), sdfr(nobs), sdrr(nobs);
  for (int k = 0; k < nsg; k++) {
    int c = sigCol[k] - 1; mat D(neta, neta, fill::zeros);
    for (int o = 0; o < nobs; o++) {
      sdff[o] = B.pffR[o] * Rsig.at(o, c); sdfr[o] = B.pfRR[o] * Rsig.at(o, c); sdrr[o] = B.pRRR[o] * Rsig.at(o, c);
    }
    for (int l = 0; l < neta; l++)
      for (int m = 0; m < neta; m++) {
        double v = 0.0;
        for (int o = 0; o < nobs; o++) {
          v += sdff[o] * a.at(o, l) * a.at(o, m) +
            sdfr[o] * (a.at(o, l) * aR.at(o, m) + aR.at(o, l) * a.at(o, m)) +
            B.dfr[o] * (a.at(o, l) * RsigDir.at(o, m, c) + RsigDir.at(o, l, c) * a.at(o, m)) +
            sdrr[o] * aR.at(o, l) * aR.at(o, m) +
            B.drr[o] * (RsigDir.at(o, l, c) * aR.at(o, m) + aR.at(o, l) * RsigDir.at(o, m, c));
        }
        D.at(l, m) = v;
      }
    B.dHtSg[k] = D;
  }
}
static void foceiEtaBlockFill(FoceiEtaBlock& B, const arma::mat& a, const arma::cube& A,
                              const arma::mat& aR, const arma::cube& AR, const arma::mat& Rsig,
                              const arma::cube& RsigDir, const arma::mat& dvSens,
                              const arma::mat& limSens, const arma::ivec& censv,
                              const arma::vec& limv, int censOpt, const arma::vec& fv, const arma::vec& yv,
                              const arma::vec& Rv, const arma::mat& Oi, const arma::ivec& sigCol, int nsg) {
  const int nobs = (int)a.n_rows, ndir = (int)a.n_cols, neta = (int)Oi.n_rows;
  // rho(f,R,y) partials (normal); censored obs override them, and the determinant coefficients
  // (normal = Gauss-Newton expected info, censored+laplace = exact censored 2nd derivative)
  foceiRhoPartials(fv, yv, Rv, B.rf, B.rR, B.rff, B.rfR, B.rRR);
  censGradCoefs(censv, limv, fv, yv, Rv, censOpt, nobs, B.rf, B.rR, B.rff, B.rfR, B.rRR, B.dff, B.dfr,
                B.drr, B.pfff, B.pffR, B.pfRR, B.pRRR, B.pfrf);
  B.lm = censLimMove(dvSens, limSens, censv, limv, fv, yv, Rv, nobs, ndir, censOpt);
  foceiEtaBlockHN(B, a, A, aR, AR, dvSens, Oi, nobs, ndir);
  foceiEtaBlockDHtD(B, a, A, aR, AR, dvSens, nobs, ndir, neta);
  foceiEtaBlockSigma(B, a, aR, Rsig, RsigDir, sigCol, nobs, nsg, neta);
}
// d(Phi)/d(theta direction d) of the likelihood term: rho partials times the prediction sensitivity
// (minus the DV-transform sensitivity when a lambda moves the DV) and the censored LIMIT move.
static double foceiThetaDPhi(const arma::vec& rf, const arma::vec& rR, const CensLimMove& lm,
                             const arma::mat& a, const arma::mat& aR, const arma::mat& dvSens,
                             bool hasDv, int d, int nobs) {
  double s = 0.0;
  for (int o = 0; o < nobs; o++)
    s += rf[o] * (hasDv ? a.at(o, d) - dvSens.at(o, d) : a.at(o, d)) + rR[o] * aR.at(o, d) + lm.L[o] * lm.e(o, d);
  return s;
}
bool foceiEtasHeld = false;

void foceiGradSubjectFR_(const arma::mat& a, const arma::cube& A,
                         const arma::mat& aR, const arma::cube& AR,
                         const arma::mat& Rsig, const arma::cube& RsigDir,
                         const arma::mat& dvSens, const arma::mat& limSens,
                         const arma::ivec& censv, const arma::vec& limv, int censOpt,
                         const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                         const arma::vec& ehat, const arma::mat& Oi,
                         const arma::cube& dOiEst, const arma::vec& tr28,
                         int neta, int nth, int nsg, int nom,
                         const arma::ivec& dirTh, const arma::ivec& sigCol,
                         arma::vec& g_out, arma::mat& etaP_out, bool innerScore_,
                         arma::vec* lamOut) {
  const int nobs = (int)a.n_rows;
  const int ndir = (int)a.n_cols;
  const int np = nth + nsg + nom;
  // The loops below read with unchecked .at(), so refuse any shape they would overrun.
  if (!foceiGradFRShapeOk(a, A, aR, AR, Rsig, RsigDir, fv, yv, Rv, Oi, neta, nth, nsg, dirTh, sigCol)) {
    g_out.set_size(np); g_out.fill(datum::nan); etaP_out.zeros(neta, np);
    return;
  }
  // DV-transform chain (estimated boxCox/yeoJohnson lambda): a lambda DIRECTION also
  // moves the DV (y'=tbs(DV,lambda)), so the residual pred sensitivity is a-dvSens
  // (dvSens=dy'/dlambda, nonzero only in the lambda column; the determinant's a a' keeps
  // pred a, the f-partials of its coefficients take a-dvSens).
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  FoceiEtaBlock B;
  foceiEtaBlockFill(B, a, A, aR, AR, Rsig, RsigDir, dvSens, limSens, censv, limv, censOpt, fv, yv, Rv, Oi, sigCol, nsg);
  const vec &rf = B.rf, &rR = B.rR;
  const CensLimMove &lm = B.lm;
  const mat &N = B.N, &Nsg = B.Nsg;
  const std::vector<mat> &dHtD = B.dHtD, &dHtSg = B.dHtSg;
  mat HiM = inv(B.H), Hti = inv(B.Ht);
  auto Mcol = [&](int pp) {
    vec r(neta, fill::zeros);
    if (pp < nth) r = N.col(dirTh[pp] - 1);
    else if (pp < nth + nsg) r = Nsg.col(pp - nth);
    else r = dOiEst.slice(pp - nth - nsg) * ehat;
    return r;
  };
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < np; pp++) etaP.col(pp) = -HiM * Mcol(pp);
  foceiHoldEtaP(etaP);
  foceiLagrangeLam(lamOut, HiM, Hti, dHtD, neta);
  // Finite inner tolerances leave a nonzero score: carry the ETA response
  // through the likelihood as well as the determinant. At the mode this vanishes.
  // Off by request for an eta that is not an inner mode (the VAE encoder's).
  vec innerScore(neta, fill::zeros);
  if (innerScore_) {
    innerScore = Oi * ehat;
    for (int l = 0; l < neta; l++)
      for (int o = 0; o < nobs; o++)
        innerScore[l] += rf[o] * a.at(o, l) + rR[o] * aR.at(o, l);
  }
  vec g(np, fill::zeros);
  for (int pp = 0; pp < np; pp++) {
    mat dHtStar; double dPhi;
    if (pp < nth) {
      int d = dirTh[pp] - 1; dHtStar = dHtD[d];
      dPhi = foceiThetaDPhi(rf, rR, lm, a, aR, dvSens, hasDv, d, nobs);
    } else if (pp < nth + nsg) {
      int c = sigCol[pp - nth] - 1; dHtStar = dHtSg[pp - nth];
      double s = 0.0; for (int o = 0; o < nobs; o++) s += rR[o] * Rsig.at(o, c);
      dPhi = s;
    } else {
      int k = pp - nth - nsg; dHtStar = dOiEst.slice(k);
      dPhi = 0.5 * as_scalar(ehat.t() * dOiEst.slice(k) * ehat) - tr28[k];
    }
    for (int l = 0; l < neta; l++) dHtStar += etaP.at(l, pp) * dHtD[l];
    g[pp] = 2.0 * (dPhi + dot(innerScore, etaP.col(pp))) + trace(Hti * dHtStar);
  }
  g_out = g; etaP_out = etaP;
}

// ---- adjointGrad = TRUE: the FOCEI / FOCE gradient from adjoint quantities --------------------------
// Lagrangian L = 2 Phi + log det Ht - mu' (dPhi/deta) at the mode, with mu = H^-1 (2 G + u): G the
// inner score, u = d log det Ht / d eta, H the exact inner Hessian.  Every gradient entry is dL/dp at
// fixed eta and mu.  The model enters through (f, R, a = df/deta, aR = dR/deta) per observation: their
// seeds dL/d(f, R, a, aR) go back to the engine as output seeds.  The second-order sensitivities appear
// in u and in H's C = sum rf A + rR AR: the engine's sweeps give them as the eta quadratures of the seed sets.
// FOCE (foce = TRUE, "nonmem"): R is frozen at its eta = 0 value, an input with no eta
// sensitivity, so aR is dropped from every formula and R's seed (R0bar) leaves the sweeps at eta-hat.
// One backward sweep gives the q Hessian-row sets and the gradient set A' at once.
// the seeds through the R and dR/deta outputs of the observations in `rows`
static void adjZeroR(arma::mat& seed, const arma::uvec& rows, int q, bool all) {
  for (uword o = 0; o < seed.n_rows; o++) {
    bool z = all;
    for (uword r : rows) if (r == o) z = true;
    if (!z) continue;
    seed(o, 1) = 0.0;
    for (int l = 0; l < q; l++) seed(o, 2 + q + l) = 0.0;
  }
}
bool foceiAdjLd(FoceiAdj& K, const arma::mat& a, const arma::mat& aR0, const arma::ivec& censv,
                const arma::vec& limv, int censOpt, const arma::vec& fv, const arma::vec& yv,
                const arma::vec& Rv, const arma::uvec& floored, const arma::mat& Oi, bool foce, bool live) {
  const int n = (int)a.n_rows, q = (int)a.n_cols;
  const mat aR = foce ? mat(n, q, fill::zeros) : aR0;
  foceiRhoPartials(fv, yv, Rv, K.rf, K.rR, K.rff, K.rfR, K.rRR);
  vec dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf;
  censGradCoefs(censv, limv, fv, yv, Rv, censOpt, n, K.rf, K.rR, K.rff, K.rfR, K.rRR,
                dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf);
  mat cross = a.t() * (aR.each_col() % dfr);
  mat Ht = Oi + a.t() * (a.each_col() % dff) + cross + cross.t() + aR.t() * (aR.each_col() % drr);
  if (!arma::inv(K.Hti, Ht) || !K.Hti.is_finite()) return false;
  mat Ha = a * K.Hti, HaR = aR * K.Hti;
  vec qaa = sum(a % Ha, 1), qaR = sum(a % HaR, 1), qRR = sum(aR % HaR, 1);
  K.seedLd.set_size(n, 2 + 2 * q);
  K.seedLd.col(0) = pfff % qaa + 2.0 * pfrf % qaR + pfRR % qRR;
  K.seedLd.col(1) = pffR % qaa + 2.0 * pfRR % qaR + pRRR % qRR;
  K.seedLd.cols(2, 1 + q) = 2.0 * (Ha.each_col() % dff + HaR.each_col() % dfr);
  K.seedLd.cols(2 + q, 1 + 2 * q) = 2.0 * (Ha.each_col() % dfr + HaR.each_col() % drr);
  K.rR.elem(floored).zeros();   // a floored R is constant in every direction
  adjZeroR(K.seedLd, floored, q, false);
  if (foce) K.seedLd.cols(2 + q, 1 + 2 * q).zeros();
  // the two kinds of seed sets of the sweeps: A' = the objective's own seeds 2 rho plus the
  // log-determinant's (its eta quadratures give 2 G + u - 2 Oi eta), and one set per row l of the
  // inner score G (its eta quadratures give the exact Hessian H, its swept quadratures weigh
  // into the gradient with -mu_l).  FOCE leaves R and dR/deta out of both: R is frozen.
  K.seedA = K.seedLd;
  K.seedA.col(0) += 2.0 * K.rf;
  if (!foce || live) K.seedA.col(1) += 2.0 * K.rR;
  adjZeroR(K.seedA, floored, q, foce && !live);
  K.seedS.zeros(n, 2 + 2 * q, q);
  for (int l = 0; l < q; l++) {
    mat S(n, 2 + 2 * q, fill::zeros);
    S.col(0) = K.rff % a.col(l) + K.rfR % aR.col(l);
    S.col(1) = K.rfR % a.col(l) + K.rRR % aR.col(l);
    S.col(2 + l) = K.rf;
    // foce+: the inner score keeps R live but has no dR/deta term (the truncated score), so its row
    // reads R through rho_f alone; the frozen R of "nonmem" reads nothing of R
    if (!live) S.col(2 + q + l) = K.rR;
    adjZeroR(S, floored, q, foce && !live);
    K.seedS.slice(l) = S;
  }
  return K.seedLd.is_finite() && K.seedA.is_finite() && K.seedS.is_finite();
}

bool foceiAdjMu(FoceiAdj& K, const arma::mat& a, const arma::mat& aR0, const arma::mat& H,
                const arma::vec& rhs, const arma::uvec& floored, bool foce, bool popR, bool live) {
  const int n = (int)a.n_rows, q = (int)a.n_cols;
  const mat aR = foce ? mat(n, q, fill::zeros) : aR0;
  // held ETAs do not move: no multiplier (foceiAdjGrad then reads the mu scores from rhs)
  K.heldRhs.reset();
  if (foceiEtasHeld) {
    if (!rhs.is_finite()) return false;   // this subject alone is finite-differenced
    K.heldRhs = rhs;
    K.mu.zeros(q);
  } else if (!(live ? arma::solve(K.mu, H.t(), rhs) : arma::solve(K.mu, H, rhs)) || !K.mu.is_finite()) {
    // foce+: the truncated score's Jacobian H is not symmetric: mu' H = dF/deta
    return false;
  }
  vec ma = a * K.mu, maR = aR * K.mu;
  K.seedB.set_size(n, 2 + 2 * q);
  K.seedB.col(0) = 2.0 * K.rf + K.seedLd.col(0) - (K.rff % ma + K.rfR % maR);
  K.seedB.col(1) = 2.0 * K.rR + K.seedLd.col(1) - (K.rfR % ma + K.rRR % maR);
  K.seedB.cols(2, 1 + q) = K.seedLd.cols(2, 1 + q) - K.rf * K.mu.t();
  K.seedB.cols(2 + q, 1 + 2 * q) = K.seedLd.cols(2 + q, 1 + 2 * q) - K.rR * K.mu.t();
  adjZeroR(K.seedB, floored, q, false);
  K.R0bar = K.seedB.col(1);   // FOCE: the seeds on the frozen R
  if (foce) K.seedB.cols(2 + q, 1 + 2 * q).zeros();
  if (popR) K.seedB.col(1).zeros();   // the eta = 0 solve carries them
  return K.seedB.is_finite();
}

// The entries of the kernel's gradient the sweeps do not give: the mu-referenced thetas'
// value (Oi (mu - 2 eta))_k, the sigmas (explicit term of the R seeds; Rsig / RsigDir are those
// of the solve R comes from) and the omegas.
void foceiAdjGrad(const FoceiAdj& K, const arma::vec& ehat, const arma::mat& Oi,
                  const arma::cube& dOiEst, const arma::vec& tr28, const arma::mat& Rsig,
                  const arma::cube& RsigDir, const arma::ivec& sigCol, int nth, int nsg, int nom,
                  bool foce, arma::vec& muScore, arma::vec& g) {
  const int q = (int)ehat.n_elem;
  muScore = Oi * (K.mu - 2.0 * ehat);
  if ((int)K.heldRhs.n_elem == q) muScore += K.heldRhs;
  for (int k = 0; k < nsg; k++) {
    int c = sigCol[k] - 1;
    double s = dot(foce ? K.R0bar : vec(K.seedB.col(1)), Rsig.col(c));
    for (int l = 0; l < q && !foce; l++) {
      vec rd(K.seedB.n_rows);
      for (uword o = 0; o < rd.n_elem; o++) rd[o] = RsigDir(o, l, c);
      s += dot(K.seedB.col(2 + q + l), rd);
    }
    g[nth + k] = s;
  }
  for (int k = 0; k < nom; k++) {
    const mat& dOi = dOiEst.slice(k);
    g[nth + nsg + k] = as_scalar(ehat.t() * dOi * ehat) - 2.0 * tr28[k] + trace(K.Hti * dOi) -
      as_scalar(K.mu.t() * dOi * ehat);
  }
}

// FOCE's objective-Lagrangian multiplier H^-1 (d log det Ht / d eta)^T.  The caller asks for it
// by flavor: `fp` is also 1 for a "nonmem" fit whose variance does not depend on f (#2060).
static void foceiLagrangeLamFoce(arma::vec* lamOut, const mat& HfInv, const vec& Cen) {
  if (lamOut != nullptr) *lamOut = HfInv * (2.0 * Cen);
}

// The FOCE (frozen-R0) mode block one subject's gradient is built from: the mode's response etaP, the
// determinant Ht with dHt along each eta direction (dHtD) and each parameter at the fixed mode (dHtP), the
// explicit d Phi/d p (dPhiP), the mode's score gPhi and Cen = 0.5 d log|Ht|/d eta.
struct FoceModeBlock {
  mat Ht, Hti, HfInv, etaP;
  std::vector<mat> dHtD, dHtP;
  vec gPhi, Cen, dPhiP;
};

// One subject's FOCE mode-block inputs and the per-observation rho / determinant coefficients at R0
struct FoceModeIn {
  const mat &a;
  const cube &A;
  const mat &aRe, &aRc, &R0sig, &dvSens;
  const vec &ehat;
  const mat &Oi;
  const cube &dOiEst;
  const vec &tr28;
  int neta, nth, nsg, nom;
  const ivec &dirTh, &sigCol;
  int fp, nobs, ndir;
  bool hasDv;
  vec rho_f, rho_R, rff, rfR, rRR, dff, dfr, drr, pfff, pffR, pfRR, pRRR, pfrf;
  CensLimMove lm;
  // the residual pred sensitivity (a - dy'/dlambda under an estimated DV transform)
  double ad(int o, int d) const { return hasDv ? a(o, d) - dvSens(o, d) : a(o, d); }
  // 0 theta, 1 sigma, 2 omega
  int typ(int p) const { return p < nth ? 0 : (p < nth + nsg ? 1 : 2); }
};

// The rho partials at R0 (censored rows overridden), the determinant coefficients and the LIMIT move
static void foceModeCoefs(FoceModeIn &in, const ivec &censv, const vec &limv, const vec &fv, const vec &yv,
                          const vec &R0v, const mat &limSens, int censOpt) {
  vec res = yv - fv;
  in.rho_f = -res / R0v; in.rho_R = 0.5 * (1.0 / R0v - square(res) / square(R0v));
  // censored (M2/M3/M4) score overrides rho_f/rho_R, the frozen-R inner 2nd deriv rff, and the
  // R0-chain cross deriv rfR = d(rho_f)/dR0 (used by the EBE-sensitivity McolEBE).
  in.rff = 1.0/R0v; in.rfR = res/square(R0v); in.rRR = square(res)/pow(R0v,3)-0.5/square(R0v);
  censGradCoefs(censv,limv,fv,yv,R0v,censOpt,in.nobs,in.rho_f,in.rho_R,in.rff,in.rfR,in.rRR,
                in.dff,in.dfr,in.drr,in.pfff,in.pffR,in.pfRR,in.pRRR,in.pfrf);
  in.lm = censLimMove(in.dvSens, limSens, censv, limv, fv, yv, R0v, in.nobs, in.ndir, censOpt);
}

// The score gPhi, the frozen-variance inner Hessian Hf, the determinant Ht and the eta rows Nf
static void foceModeHessians(const FoceModeIn &in, FoceModeBlock &M, mat &Hf, mat &Nf) {
  const mat &a = in.a;
  const cube &A = in.A;
  const vec &q0 = in.rho_f, &q1 = in.rff;
  M.gPhi = in.Oi * in.ehat;
  for (int l = 0; l < in.neta; l++) { double s = 0.0; for (int o = 0; o < in.nobs; o++) s += in.rho_f[o] * a(o, l) + in.rho_R[o] * in.aRe(o, l); M.gPhi[l] += s; }
  Hf = in.Oi; Nf.zeros(in.neta, in.ndir);
  M.Ht = in.Oi;
  for (int l = 0; l < in.neta; l++) {
    for (int m = 0; m < in.neta; m++) { double sh = 0.0, st = 0.0;
      for (int o = 0; o < in.nobs; o++) { sh += q1[o]*a(o,l)*a(o,m)+q0[o]*A(o,l,m)+in.rfR[o]*a(o,l)*in.aRe(o,m); st += a(o,l)*a(o,m)*in.dff[o]; }
      Hf(l, m) += sh; M.Ht(l, m) += st; }
    for (int d = 0; d < in.ndir; d++) { double s = 0.0; for (int o = 0; o < in.nobs; o++) {
      s += q1[o] * a(o, l) * in.ad(o, d) + q0[o] * A(o, l, d);
      s += in.lm.fL[o] * a(o, l) * in.lm.e(o, d); } Nf(l, d) = s; }
  }
}

// dHt along each direction at the fixed variance (R moves along aRe only)
static void foceModeDHtD(const FoceModeIn &in, FoceModeBlock &M) {
  const mat &a = in.a;
  const cube &A = in.A;
  M.dHtD.resize(in.ndir);
  for (int s = 0; s < in.ndir; s++) { mat D(in.neta, in.neta, fill::zeros);
    for (int l = 0; l < in.neta; l++) for (int m = 0; m < in.neta; m++) { double v = 0.0;
      for (int o = 0; o < in.nobs; o++) v += (in.pfff[o]*in.ad(o,s)+in.pffR[o]*in.aRe(o,s)+in.lm.ffL[o]*in.lm.e(o,s))*a(o,l)*a(o,m)+
        (A(o,l,s)*a(o,m)+a(o,l)*A(o,m,s))*in.dff[o];
      D(l, m) = v; }
    M.dHtD[s] = D; }
}

// sum_o v_o a_l a_m
static mat foceModeOuter(const FoceModeIn &in, const vec &v) {
  mat O(in.neta, in.neta, fill::zeros);
  for (int l = 0; l < in.neta; l++) for (int m = 0; m < in.neta; m++) { double s = 0.0; for (int o = 0; o < in.nobs; o++) s += v[o] * in.a(o, l) * in.a(o, m); O(l, m) = s; }
  return O;
}

// d(S_FOCE)/dparam at the fixed mode; the explicit R0-chain uses d(rho_f)/dR0 = rfR (censored-exact; = res/R0^2 normal)
static vec foceModeMcol(const FoceModeIn &in, const mat &Nf, int p) {
  const int t = in.typ(p);
  if (t == 2) return vec(in.dOiEst.slice(p - in.nth - in.nsg) * in.ehat);
  const mat &Rc = t == 0 ? in.aRc : in.R0sig;
  const int d = t == 0 ? in.dirTh[p] - 1 : in.sigCol[p - in.nth] - 1;
  vec r = t == 0 ? vec(Nf.col(d)) : vec(in.neta);
  for (int l = 0; l < in.neta; l++) {
    double s = 0.0;
    for (int o = 0; o < in.nobs; o++) s += in.a(o, l) * in.rfR[o] * Rc(o, d);
    if (t == 0) r[l] += s; else r[l] = s;
  }
  return r;
}

// dHt/dparam at the fixed mode
static mat foceModeDHtP(const FoceModeIn &in, const FoceModeBlock &M, int p) {
  const int t = in.typ(p);
  if (t == 2) return in.dOiEst.slice(p - in.nth - in.nsg);
  if (t == 1) return foceModeOuter(in, in.R0sig.col(in.sigCol[p - in.nth] - 1) % in.pffR);
  const int d = in.dirTh[p] - 1;
  mat D = M.dHtD[d];
  if (!in.fp) D += foceModeOuter(in, in.aRc.col(d) % in.pffR);
  return D;
}

// d Phi/dparam at the fixed mode
static double foceModeDPhi(const FoceModeIn &in, int p) {
  const int t = in.typ(p);
  if (t == 2) {
    int k = p - in.nth - in.nsg;
    return 0.5 * as_scalar(in.ehat.t() * in.dOiEst.slice(k) * in.ehat) - in.tr28[k];
  }
  double s = 0.0;
  if (t == 1) {
    int c = in.sigCol[p - in.nth] - 1;
    for (int o = 0; o < in.nobs; o++) s += in.rho_R[o] * in.R0sig(o, c);
    return s;
  }
  int d = in.dirTh[p] - 1;
  for (int o = 0; o < in.nobs; o++) s += in.rho_f[o] * in.ad(o, d) + in.rho_R[o] * in.aRc(o, d) + in.lm.L[o] * in.lm.e(o, d);
  return s;
}

// (f,R) FOCE mode block.  The inner problem is interaction-free (q0=-(y-f)/R0, q1=1/R0) with a frozen
// variance R0: the eta-block (gPhi/Hf/Ht/dHtD) uses aRe (0 for nonmem, live E$aR for foce+) and the
// parameter columns use aRc (E0's dR0/ddir for nonmem, live E$aR for foce+).  The determinant is the
// Gauss-Newton Ht=Omega^-1+sum(a a/R0).  `fp` = foce+ (1) vs nonmem (0): nonmem adds the aRc a0-chain to
// dHt/dtheta (dHtD used aRe=0 there).  No 3rd-order tensor (gradient only).
static FoceModeBlock foceModeBlock(const arma::mat& a, const arma::cube& A,
                                   const arma::mat& aRe, const arma::mat& aRc,
                                   const arma::mat& R0sig, const arma::mat& dvSens, const arma::mat& limSens,
                                   const arma::ivec& censv, const arma::vec& limv,
                                   const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                                   const arma::vec& ehat, const arma::mat& Oi,
                                   const arma::cube& dOiEst, const arma::vec& tr28,
                                   int neta, int nth, int nsg, int nom,
                                   const arma::ivec& dirTh, const arma::ivec& sigCol, int fp, int censOpt) {
  const int nobs = (int)a.n_rows, ndir = (int)a.n_cols, np = nth + nsg + nom;
  // DV-transform chain: a lambda direction also moves y'=tbs(DV,lambda); the residual
  // pred sensitivity is a-dvSens (dvSens=dy'/dlambda, lambda column only).
  const bool hasDv = (dvSens.n_cols == (unsigned) ndir && dvSens.n_rows == (unsigned) nobs);
  FoceModeIn in{a, A, aRe, aRc, R0sig, dvSens, ehat, Oi, dOiEst, tr28, neta, nth, nsg, nom, dirTh, sigCol,
                fp, nobs, ndir, hasDv};
  foceModeCoefs(in, censv, limv, fv, yv, R0v, limSens, censOpt);
  FoceModeBlock M;
  mat Hf, Nf;
  foceModeHessians(in, M, Hf, Nf);
  M.HfInv = inv(Hf); M.Hti = inv(M.Ht);
  foceModeDHtD(in, M);
  M.Cen.set_size(neta); for (int l = 0; l < neta; l++) M.Cen[l] = 0.5 * trace(M.Hti * M.dHtD[l]);
  M.etaP.zeros(neta, np);
  M.dHtP.resize(np);
  M.dPhiP.set_size(np);
  for (int p = 0; p < np; p++) {
    M.etaP.col(p) = -M.HfInv * foceModeMcol(in, Nf, p);
    M.dHtP[p] = foceModeDHtP(in, M, p);
    M.dPhiP[p] = foceModeDPhi(in, p);
  }
  foceiHoldEtaP(M.etaP);
  return M;
}

// (f,R) FOCE per-subject outer gradient (the mode block above, see foceModeBlock).
void foceiGradSubjectFoceFR_(const arma::mat& a, const arma::cube& A,
                             const arma::mat& aRe, const arma::mat& aRc,
                             const arma::mat& R0sig, const arma::mat& dvSens, const arma::mat& limSens,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             int neta, int nth, int nsg, int nom,
                             const arma::ivec& dirTh, const arma::ivec& sigCol, int fp,
                             arma::vec& g_out, arma::mat& etaP_out, int censOpt, arma::vec* lamOut) {
  const int np = nth + nsg + nom;
  const FoceModeBlock M = foceModeBlock(a, A, aRe, aRc, R0sig, dvSens, limSens, censv, limv, fv, yv, R0v,
                                        ehat, Oi, dOiEst, tr28, neta, nth, nsg, nom, dirTh, sigCol, fp, censOpt);
  foceiLagrangeLamFoce(lamOut, M.HfInv, M.Cen);
  vec g(np, fill::zeros);
  for (int p = 0; p < np; p++) {
    double v = M.dPhiP[p] + 0.5 * trace(M.Hti * M.dHtP[p]);
    for (int l = 0; l < neta; l++) v += (M.gPhi[l] + M.Cen[l]) * M.etaP(l, p);
    g[p] = 2.0 * v;
  }
  g_out = g; etaP_out = M.etaP;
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
  // sweep route only: the mode's first-order arrays and its exact inner Hessian's inverse
  const mat *aMode = nullptr, *aRMode = nullptr, *HiMode = nullptr;
  const vec *fMode = nullptr, *RMode = nullptr;
  // FOCE-AGQ: every node keeps R at its eta = 0 value R0 with that solve's dR0/ddir and d2R0/ddir2 (no eta
  // sensitivity), in place of the node's own R
  const vec *frozenR = nullptr;
  const mat *frozenAR = nullptr;
  const cube *frozenARR = nullptr;

  // a node's -log density: its score and Hessian over the directions, and the eta rows the mode reads (with R
  // frozen these differ from the directions' eta block: R0 moves with a mu-referenced theta, not with its eta)
  struct NodeDensity { vec score, etaScore, rhoR; mat partial, etaEta, etaDir; };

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

  double density(const vec &eta, const FoceiHessianNode &e, NodeDensity &out) const {
    const bool frozen = frozenR != nullptr;
    const vec &R = frozen ? *frozenR : e.R;
    const mat &aR = frozen ? *frozenAR : e.aR;
    const cube &AR = frozen ? *frozenARR : e.AR;
    vec residual = yv-e.f, df = -residual/R, dr = 0.5*(1/R-square(residual)/square(R));
    vec dff = 1/R, dfr = residual/square(R), drr = square(residual)/pow(R,3)-0.5/square(R);
    double phi = 0.5*as_scalar(eta.t()*Oi*eta);
    for (int o = 0; o < nobs; ++o) {
      double ll = -0.5*(std::log(R[o])+residual[o]*residual[o]/R[o]);
      int cens = censv.n_elem == (unsigned)nobs ? censv[o] : 0;
      double limit = limv.n_elem == (unsigned)nobs ? limv[o] : R_NegInf;
      phi -= doCensNormal1(cens, yv[o], limit, ll, e.f[o], R[o]);
      if (cens != 0 || R_FINITE(limit)) {
        double cp[9] = {};
        censNormalPartials(cens,yv[o],limit,e.f[o],R[o],2,cp);
        df[o] = cp[0]; dr[o] = cp[1]; dff[o] = cp[2]; dfr[o] = cp[3]; drr[o] = cp[4];
      }
    }
    out.score = e.a.t()*df+aR.t()*dr;
    out.rhoR = dr;
    densityPartial(e, aR, AR, df, dr, dff, dfr, drr, out.partial);
    if (!frozen) {
      out.etaScore = out.score.head(neta);
      out.etaDir = out.partial.rows(0,neta-1);
      out.etaEta = out.partial.submat(0,0,neta-1,neta-1);
    } else {
      frozenEtaBlocks(e, aR, df, dff, dfr, out);
    }
    return phi;
  }

  // The node's second partials over every direction pair at fixed (f, R) arrays
  void densityPartial(const FoceiHessianNode &e, const mat &aR, const cube &AR, const vec &df, const vec &dr,
                      const vec &dff, const vec &dfr, const vec &drr, mat &partial) const {
    partial.zeros(ndir,ndir);
    for (int p = 0; p < ndir; ++p) for (int q = p; q < ndir; ++q) {
      double v = 0;
      if (e.T.n_elem != 0) v = e.T(p,q);   // sweep route: what the node's arrays lack
      for (int o = 0; o < nobs; ++o) {
        double ap = e.a(o,p), aq = e.a(o,q);
        double rp = aR(o,p), rq = aR(o,q);
        v += dff[o]*ap*aq+dfr[o]*(ap*rq+rp*aq)+drr[o]*rp*rq+
          df[o]*e.A(o,p,q)+dr[o]*AR(o,p,q);
      }
      partial(p,q) = partial(q,p) = v;
    }
  }

  // R0 does not move with eta: no R term on an eta, and d2R0/(deta d s) = 0
  void frozenEtaBlocks(const FoceiHessianNode &e, const mat &aR, const vec &df, const vec &dff, const vec &dfr,
                       NodeDensity &out) const {
    const mat ae = e.a.cols(0,neta-1);
    out.etaScore = ae.t()*df;
    out.etaDir = ae.t()*(e.a.each_col()%dff+aR.each_col()%dfr);
    for (int l = 0; l < neta; ++l) for (int s = 0; s < ndir; ++s)
      for (int o = 0; o < nobs; ++o) out.etaDir(l,s) += df[o]*e.A(o,l,s);
    out.etaEta = ae.t()*(ae.each_col()%dff);
    for (int l = 0; l < neta; ++l) for (int m = 0; m < neta; ++m)
      for (int o = 0; o < nobs; ++o) out.etaEta(l,m) += df[o]*e.A(o,l,m);
  }

  void nodeDerivatives(const vec &node, const vec &eta, const NodeDensity &nd,
                       vec &totalScore, mat &nodeHessian) const {
    const mat &partial = nd.partial;
    vec etaScore = Oi*eta+nd.etaScore;
    totalScore.set_size(np);
    mat etaHessian = Oi+nd.etaEta, mixed(neta,np), motion(neta,np);
    for (int p = 0; p < np; ++p) {
      double direct;
      if (isDir(p)) {
        mixed.col(p) = nd.etaDir.col(dOf(p));
        direct = nd.score[dOf(p)];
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

  // a node the llikLow/llikHi clamp holds constant: only the log|Omega| term the objective adds outside the clamp
  void clampedNode(vec &totalScore, mat &nodeHessian) const {
    totalScore.zeros(np);
    nodeHessian.zeros(np,np);
    for (int p = ndirP; p < np; ++p) {
      totalScore[p] = -0.5*trace(omega*dOi.slice(omc(p)));
      for (int q = ndirP; q < np; ++q) nodeHessian(p,q) = 0.5*d2LD(omc(p),omc(q));
    }
  }

  // Node k: its (clamped) log-weight, total score and Hessian, and the eta score the mode correction reads
  double nodeTerms(unsigned int k, vec &totalScore, mat &nodeHessian, vec &etaScore, vec &rhoR) const {
    vec node = quadrature->points.row(k).t(), eta = ehat+M_SQRT2*inverseChol*node;
    FoceiHessianNode e;
    if (!quadrature->evaluate(eta,e)) throw std::runtime_error("AGQ sensitivity solve failed");
    NodeDensity nd;
    double phi = density(eta,e,nd);
    double logWeight = accu(log(quadrature->weights.row(k)))+dot(node,node)-phi;
    const double clamped = std::min(std::max(logWeight,quadrature->low),quadrature->hi);
    if (clamped != logWeight) {
      // a clamped node does not move with the mode
      clampedNode(totalScore,nodeHessian);
      etaScore.zeros(neta);
      rhoR.zeros(nobs);
    } else {
      nodeDerivatives(node,eta,nd,totalScore,nodeHessian);
      etaScore = Oi*eta+nd.etaScore;
      rhoR = nd.rhoR;
    }
    if (!std::isfinite(clamped) || !totalScore.is_finite() || !nodeHessian.is_finite())
      throw std::runtime_error("Non-finite AGQ curvature");
    return clamped;
  }

  mat calculate() {
    prepare();
    mat sumH(np,np,fill::zeros), centeredGG(np,np,fill::zeros);
    vec meanG(np,fill::zeros);
    double maxLogWeight = -datum::inf, totalWeight = 0;
    const bool modeSweep = (bool)quadrature->mode;
    std::vector<double> logWeights;
    std::vector<vec> nodeScores, nodeRhoR;
    for (unsigned int k = 0; k < quadrature->points.n_rows; ++k) {
      vec totalScore, etaScore, rhoR;
      mat nodeHessian;
      double logWeight = nodeTerms(k,totalScore,nodeHessian,etaScore,rhoR);
      if (modeSweep) { logWeights.push_back(logWeight); nodeScores.push_back(etaScore); nodeRhoR.push_back(rhoR); }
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
    mat out = determinant+(sumH-centeredGG)/totalWeight;
    if (modeSweep) out += modeCorrection(logWeights,nodeScores,nodeRhoR,maxLogWeight,totalWeight);
    return out;
  }

  // Sweep route: see FoceiAgqHessianWork::modeCorrection below
  mat modeCorrection(const std::vector<double> &logWeights, const std::vector<vec> &scores,
                     const std::vector<vec> &rhoR, double maxLogWeight, double totalWeight);
  mat modeCorrectionFrozen(const mat &W, const vec &lam, const vec &nodeR) const;
  mat modeCorrectionFocePlus(const mat &W, const vec &c) const;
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

  // Sweep route: the mode's second-order tensors enter the Hessian through the second total derivative of
  // Ht (weight W = 1/2 Ht^-1 - sqrt2 G Q G', Q the upper-half moment of the node scores in the grid's
  // coordinates) and of the mode eta-hat (weight c = b + <W, dHt/deta_l>, b the weighted node score); the
  // multiplier lam = Hf^-1 c turns the second into the weights of the seeded sweep (the FOCEI ones with this W).
mat FoceiAgqHessianWork::modeCorrection(const std::vector<double> &logWeights, const std::vector<vec> &scores,
                                         const std::vector<vec> &rhoR, double maxLogWeight, double totalWeight) {
    const int nn = (int)logWeights.size();
    vec b(neta,fill::zeros), nodeR(nobs,fill::zeros);
    mat K(neta,neta,fill::zeros);
    for (int k = 0; k < nn; ++k) {
      double pk = std::exp(logWeights[k]-maxLogWeight)/totalWeight;
      vec node = quadrature->points.row(k).t();
      b += pk*scores[k];
      K += pk*(inverseChol.t()*scores[k])*node.t();
      nodeR += pk*rhoR[k];
    }
    // (one eta: no strict upper triangle; arma refuses trimatu(K, 1) on a 1 x 1 matrix)
    mat Q(neta,neta,fill::zeros);
    if (neta > 1) Q = 0.5*(trimatu(K,1)+trimatu(K,1).t());
    Q.diag() = 0.5*K.diag();
    mat Hti = inv(Ht);
    mat W = 0.5*Hti-M_SQRT2*inverseChol*Q*inverseChol.t();
    vec c = b;
    for (int l = 0; l < neta; ++l) c[l] += accu(W%dHtD[l]);
    if (quadrature->liveR) return modeCorrectionFocePlus(W,c);
    vec lam = (*HiMode)*c;
    if (frozenR != nullptr) return modeCorrectionFrozen(W,lam,nodeR);
    const int no = nobs;
    mat ae = aMode->cols(0,neta-1), aRe = aRMode->cols(0,neta-1);
    FoceiRhoCoefs rc = foceiRhoCoefs(censv,limv,*fMode,yv,*RMode,no);
    const vec &rf = rc.rf, &rR = rc.rR, &rff = rc.rff, &rfR = rc.rfR, &rRR = rc.rRR;
    const vec &Rv = *RMode;
    mat Wa = ae*W, WaR = aRe*W;
    vec la = ae*lam, lR = aRe*lam, iR = 1/Rv;
    vec gam = -la%rff-lR%rfR;
    vec del = -sum(Wa%ae,1)%square(iR)-sum(WaR%aRe,1)%pow(iR,3)-la%rfR-lR%rRR;
    mat alpha = 2*(Wa.each_col()%iR)-rf*lam.t();
    mat beta = WaR.each_col()%square(iR)-rR*lam.t();
    mat T;
    if (!quadrature->mode(gam,del,alpha,beta,T)) throw std::runtime_error("AGQ mode sweep failed");
    mat D(ndir,np,fill::zeros);
    for (int p = 0; p < np; ++p) {
      if (isDir(p)) D(dOf(p),p) = 1.0;
      D.submat(0,p,neta-1,p) += etaP.col(p);
    }
    return D.t()*T*D;
  }

// FOCE-AGQ (R frozen at eta = 0): the same weights over two trajectories.  At eta-hat gam on d2f and alpha on
// d2(df/deta) (Ht = Oi + sum a a'/R0 and the frozen-variance score read no R of that trajectory), along the total
// directions; at eta = 0 del on d2R0, which also carries the nodes' own weight nodeR = sum_k pi_k rho_R(node k),
// along the parameters' own directions (R0 does not move with eta).
mat FoceiAgqHessianWork::modeCorrectionFrozen(const mat &W, const vec &lam, const vec &nodeR) const {
  mat ae = aMode->cols(0,neta-1);
  FoceiRhoCoefs rc = foceiRhoCoefs(censv,limv,*fMode,yv,*frozenR,nobs);
  vec iR = 1/(*frozenR);
  mat Wa = ae*W;
  vec la = ae*lam;
  vec gam = -la%rc.rff, none(nobs,fill::zeros);
  vec del0 = nodeR-sum(Wa%ae,1)%square(iR)-la%rc.rfR;
  mat alpha = 2*(Wa.each_col()%iR)-rc.rf*lam.t(), beta(nobs,neta,fill::zeros);
  mat T, T0;
  if (!quadrature->mode(gam,none,alpha,beta,T)) throw std::runtime_error("AGQ mode sweep failed");
  if (!quadrature->population || !quadrature->population(del0,T0))
    throw std::runtime_error("AGQ eta = 0 sweep failed");
  mat D(ndir,np,fill::zeros), D0(ndir,np,fill::zeros);
  for (int p = 0; p < np; ++p) {
    if (isDir(p)) { D(dOf(p),p) = 1.0; D0(dOf(p),p) = 1.0; }
    D.submat(0,p,neta-1,p) += etaP.col(p);
  }
  return D.t()*T*D+D0.t()*T0*D0;
}

static mat foceiSweepDirs(const mat &etaP, int ndir, int np, int neta, int ndirP, const ivec &dirP, bool total);
// FOCE+-AGQ (R live): one trajectory at eta-hat, along the total directions.  Ht = Oi + sum a a'/R and the
// truncated score read no d2(dR/deta) (beta = 0); its Jacobian Hf is not symmetric, so lam = Hf^-T c.
mat FoceiAgqHessianWork::modeCorrectionFocePlus(const mat &W, const vec &c) const {
  mat ae = aMode->cols(0,neta-1);
  FoceiRhoCoefs rc = foceiRhoCoefs(censv,limv,*fMode,yv,*RMode,nobs);
  vec lam = HiMode->t()*c, iR = 1/(*RMode);
  mat Wa = ae*W;
  vec la = ae*lam;
  vec gam = -la%rc.rff, del = -sum(Wa%ae,1)%square(iR)-la%rc.rfR;
  mat alpha = 2*(Wa.each_col()%iR)-rc.rf*lam.t(), beta(nobs,neta,fill::zeros);
  mat T;
  if (!quadrature->mode(gam,del,alpha,beta,T)) throw std::runtime_error("AGQ mode sweep failed");
  mat D = foceiSweepDirs(etaP,ndir,np,neta,ndirP,dirP,true);
  return D.t()*T*D;
}

// Column l of slice k of a cube, as a raw pointer to nobs contiguous doubles.
static inline const double *foceiCubeCol(const cube &T, int l, int k) {
  return T.slice_memptr(k) + (size_t)l * T.n_rows;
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

// Tn(l,s,t) = d2(rf a_l + rR aR_l)/ddir_s ddir_t   (raw contiguous columns; the order of the arithmetic is the
// element-access form's, so the result is bitwise the same)
static double foceiDensityTn(const FoceiRhoCoefs &c, const FoceiResidSens &r, const cube &A,
                             const cube &Ath, const mat &aR, const cube &AR, const cube &AthR,
                             int l, int s, int t, int ndir) {
  const int nobs = (int)aR.n_rows;
  const double *rff = c.rff.memptr(), *rfR = c.rfR.memptr(), *rRR = c.rRR.memptr(), *rffR = c.rffR.memptr(),
    *rfRR = c.rfRR.memptr(), *rRRR = c.rRRR.memptr(), *rfff = c.rfff.memptr(), *rf = c.rf.memptr(), *rR = c.rR.memptr();
  const double *al = r.a.colptr(l), *as = r.a.colptr(s), *at = r.a.colptr(t);
  const double *dvs = r.hasDv ? r.dvSens.colptr(s) : nullptr, *dvt = r.hasDv ? r.dvSens.colptr(t) : nullptr;
  const double *dv2 = (r.hasDv && s == t) ? r.dvSens2.colptr(s) : nullptr;
  const double *aRl = aR.colptr(l), *aRs = aR.colptr(s), *aRt = aR.colptr(t);
  const double *Ast = foceiCubeCol(A, s, t), *ARst = foceiCubeCol(AR, s, t);
  const double *Alt = foceiCubeCol(A, l, t), *Als = foceiCubeCol(A, l, s);
  const double *ARlt = foceiCubeCol(AR, l, t), *ARls = foceiCubeCol(AR, l, s);
  const double *Athl = foceiCubeCol(Ath, l, s + t * ndir), *AthRl = foceiCubeCol(AthR, l, s + t * ndir);
  double v = 0.0;
  for (int o = 0; o < nobs; o++) {
    double ras = dvs ? as[o] - dvs[o] : as[o], rat = dvt ? at[o] - dvt[o] : at[o];
    double Yst = dv2 ? dv2[o] : 0.0;  // DV residual sens + d2y'/dl2
    double us = rff[o] * ras + rfR[o] * aRs[o], ut = rff[o] * rat + rfR[o] * aRt[o];
    double ust = rfff[o] * ras * rat + rffR[o] * (ras * aRt[o] + aRs[o] * rat) + rfRR[o] * aRs[o] * aRt[o] +
      rff[o] * Ast[o] - rff[o] * Yst + rfR[o] * ARst[o];
    double ws = rfR[o] * ras + rRR[o] * aRs[o], wt = rfR[o] * rat + rRR[o] * aRt[o];
    double wst = rffR[o] * ras * rat + rfRR[o] * (ras * aRt[o] + aRs[o] * rat) +
      rRRR[o] * aRs[o] * aRt[o] + rfR[o] * Ast[o] - rfR[o] * Yst + rRR[o] * ARst[o];
    v += ust * al[o] + us * Alt[o] + ut * Als[o] + rf[o] * Athl[o] +
      wst * aRl[o] + ws * ARlt[o] + wt * ARls[o] + rR[o] * AthRl[o];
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
  foceiHoldEtaP(etaP);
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

// Ht, dHtD and (when second) d2HtDD with raw contiguous loops over the observations; the order of the
// arithmetic is that of the element-access form, so the results are bitwise the same.
static void foceiHessianDeterminant(const mat &a, const cube &A, const cube &Ath,
                                    const mat &aR, const cube &AR, const cube &AthR,
                                    const vec &Rv, const mat &Oi, int neta, int ndir,
                                    mat &Ht, std::vector<mat> &dHtD,
                                    std::vector<std::vector<mat>> &d2HtDD, bool second = true) {
  const int nobs = a.n_rows;
  vec iR = 1.0 / Rv, iR2 = square(iR), iR3 = pow(iR, 3), iR4 = pow(iR, 4);
  const double *r1 = iR.memptr(), *r2 = iR2.memptr(), *r3 = iR3.memptr(), *r4 = iR4.memptr();
  // determinant Ht = Oi + sum(a a / R + 0.5 aR aR / R^2); dHtD / d2HtDD by (f,R) chain
  Ht = Oi;
  for (int l = 0; l < neta; l++) { const double *al = a.colptr(l), *Rl = aR.colptr(l);
    for (int m = 0; m < neta; m++) { const double *am = a.colptr(m), *Rm = aR.colptr(m);
      double v = 0.0; for (int o = 0; o < nobs; o++) v += al[o] * am[o] * r1[o] + 0.5 * Rl[o] * Rm[o] * r2[o];
      Ht(l, m) += v;
    } }
  dHtD.resize(ndir);
  for (int s = 0; s < ndir; s++) { mat D(neta, neta, fill::zeros);
    const double *aRs = aR.colptr(s);
    for (int l = 0; l < neta; l++) { const double *al = a.colptr(l), *Rl = aR.colptr(l),
        *Als = foceiCubeCol(A, l, s), *ARls = foceiCubeCol(AR, l, s);
      for (int m = 0; m < neta; m++) { const double *am = a.colptr(m), *Rm = aR.colptr(m),
          *Ams = foceiCubeCol(A, m, s), *ARms = foceiCubeCol(AR, m, s);
        double v = 0.0;
        for (int o = 0; o < nobs; o++)
          v += (Als[o] * am[o] + al[o] * Ams[o]) * r1[o] - al[o] * am[o] * aRs[o] * r2[o] +
            0.5 * (ARls[o] * Rm[o] + Rl[o] * ARms[o]) * r2[o] - Rl[o] * Rm[o] * aRs[o] * r3[o];
        D(l, m) = v; } }
    dHtD[s] = D; }
  d2HtDD.clear();
  if (!second) return;
  d2HtDD.assign(ndir, std::vector<mat>(ndir));
  // symmetric in (s, t) and in (l, m): each pair is formed once
  for (int s = 0; s < ndir; s++) for (int t = s; t < ndir; t++) { mat D(neta, neta, fill::zeros);
    const double *aRs = aR.colptr(s), *aRt = aR.colptr(t);
    const int st = s + t * ndir;
    const double *ARst = foceiCubeCol(AR, s, t);   // AR(o, s, t): row o, column s, slice t
    for (int l = 0; l < neta; l++) { const double *al = a.colptr(l), *Rl = aR.colptr(l),
        *Als = foceiCubeCol(A, l, s), *Alt = foceiCubeCol(A, l, t),
        *ARls = foceiCubeCol(AR, l, s), *ARlt = foceiCubeCol(AR, l, t),
        *Athl = foceiCubeCol(Ath, l, st), *AthRl = foceiCubeCol(AthR, l, st);
      for (int m = l; m < neta; m++) { const double *am = a.colptr(m), *Rm = aR.colptr(m),
          *Ams = foceiCubeCol(A, m, s), *Amt = foceiCubeCol(A, m, t),
          *ARms = foceiCubeCol(AR, m, s), *ARmt = foceiCubeCol(AR, m, t),
          *Athm = foceiCubeCol(Ath, m, st), *AthRm = foceiCubeCol(AthR, m, st);
        double v = 0.0;
        for (int o = 0; o < nobs; o++)
          v += (Athl[o] * am[o] + Als[o] * Amt[o] + Alt[o] * Ams[o] + al[o] * Athm[o]) * r1[o] -
            (Als[o] * am[o] + al[o] * Ams[o]) * aRt[o] * r2[o] -
            (Alt[o] * am[o] + al[o] * Amt[o]) * aRs[o] * r2[o] - al[o] * am[o] * ARst[o] * r2[o] +
            2.0 * al[o] * am[o] * aRs[o] * aRt[o] * r3[o] +
            0.5 * (AthRl[o] * Rm[o] + ARls[o] * ARmt[o] + ARlt[o] * ARms[o] + Rl[o] * AthRm[o]) * r2[o] -
            (ARls[o] * Rm[o] + Rl[o] * ARms[o]) * aRt[o] * r3[o] -
            (ARlt[o] * Rm[o] + Rl[o] * ARmt[o]) * aRs[o] * r3[o] - Rl[o] * Rm[o] * ARst[o] * r3[o] +
            3.0 * Rl[o] * Rm[o] * aRs[o] * aRt[o] * r4[o];
        D(l, m) = D(m, l) = v; } }
    if (t > s) d2HtDD[t][s] = D;
    d2HtDD[s][t] = std::move(D); }
}

// the AGQ mode's own solve, when the quadrature reads it
static void foceiAgqModeSet(FoceiAgqHessianWork &work, bool mode, const mat &a, const mat &aR, const mat &HiM,
                            const vec &fv, const vec &Rv) {
  if (mode) { work.aMode = &a; work.aRMode = &aR; work.HiMode = &HiM; work.fMode = &fv; work.RMode = &Rv; }
}
// the directions of the sweep's contractions: the parameters' own (1 at their direction), plus etaP when `total`
static mat foceiSweepDirs(const mat &etaP, int ndir, int np, int neta, int ndirP, const ivec &dirP, bool total) {
  mat D(ndir, np, fill::zeros);
  for (int p = 0; p < np; p++) {
    if (p < ndirP) D(dirP[p] - 1, p) = 1.0;
    if (total) D.submat(0, p, neta - 1, p) += etaP.col(p);
  }
  return D;
}
// the contractions the arrays do not hold, along the total directions (I ; etaP)
static void foceiSweepAdd(mat &R, const mat *sweep, const mat &etaP, int ndir, int np, int neta, int ndirP,
                          const ivec &dirP) {
  if (sweep == nullptr) return;
  mat D = foceiSweepDirs(etaP, ndir, np, neta, ndirP, dirP, true);
  R += D.t() * (*sweep) * D;
}
// FOCE: the contractions the arrays do not hold: along the total directions (I ; etaP) of the trajectory at
// eta-hat, and along the parameters' own directions (R0 does not move with eta) at eta = 0
static void foceiSweepAddFoce(mat &R, const mat *sweep, const mat *sweep0, const mat &etaP, int ndir, int np,
                              int neta, int ndirP, const ivec &dirP) {
  if (sweep == nullptr && sweep0 == nullptr) return;
  mat D1 = foceiSweepDirs(etaP, ndir, np, neta, ndirP, dirP, true);
  mat D0 = foceiSweepDirs(etaP, ndir, np, neta, ndirP, dirP, false);
  if (sweep != nullptr) R += D1.t() * (*sweep) * D1;
  if (sweep0 != nullptr) R += D0.t() * (*sweep0) * D0;
}
arma::mat foceiRSubjectFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                           const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                           const arma::mat& dvSens, const arma::mat& dvSens2,
                           const arma::ivec& censv, const arma::vec& limv,
                           const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                           const arma::vec& ehat, const arma::mat& Oi,
                           const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                           int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                           const FoceiHessianQuadrature *quadrature, const arma::mat *sweep,
                           arma::mat *etaPOut) {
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
  // tr(X Y) as the sum over the entries of X and Y' (no product is formed); Hti and the derivatives of Ht are symmetric
  auto trH = [&](const mat &D) { return accu(Hti % D); };
  std::vector<mat> HdE(neta), HdEt(neta);   // Hti dHt/deta_l and its transpose
  for (int l = 0; l < neta; l++) { HdE[l] = Hti * dHtD[l]; HdEt[l] = HdE[l].t(); }
  vec Cen(neta); for (int l = 0; l < neta; l++) Cen[l] = 0.5 * trH(dHtD[l]);
  mat Cee(neta, neta, fill::zeros);
  for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++)
    Cee(s, t) = 0.5 * (trH(d2HtDD[s][t]) - accu(HdE[s] % HdEt[t]));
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
  if (etaPOut != nullptr) *etaPOut = etaP;
  // per parameter: Sm[p] = Smat(p) on the etas, SmT[p] = Sm[p] + sum_s etaP(s, p) Tn(., s, .), HdP[p] = Hti dHt/dp
  std::vector<mat> Sm(np), SmT(np), HdP(np), HdPt(np);
  for (int p = 0; p < np; p++) {
    Sm[p] = Smat(p).cols(0, neta - 1); SmT[p] = Sm[p];
    for (int t = 0; t < neta; t++) SmT[p].col(t) += Tn.slice(t).cols(0, neta - 1) * etaP.col(p);
    HdP[p] = Hti * dHt_p(p); HdPt[p] = HdP[p].t();
  }
  auto eta2 = [&](int aa, int bb) { return vec(-HiM * (Svec(aa, bb) + SmT[aa] * etaP.col(bb) + Sm[bb] * etaP.col(aa))); };
  auto Cpe = [&](int p, int l) {
    return 0.5 * ((isDir(p) ? trH(d2HtDD[dOf(p)][l]) : 0.0) - accu(HdP[p] % HdEt[l])); };
  auto Cpp = [&](int aa, int bb) {
    const double d2 = isDir(aa) && isDir(bb) ? trH(d2HtDD[dOf(aa)][dOf(bb)]) : trH(d2Ht_pp(aa, bb));
    return 0.5 * (d2 - accu(HdP[aa] % HdPt[bb])); };
  std::vector<vec> CpeRow(np);
  for (int p = 0; p < np; p++) { vec r(neta); for (int l = 0; l < neta; l++) r[l] = Cpe(p, l); CpeRow[p] = r; }
  if (quadrature != nullptr) {
    FoceiAgqHessianWork work{neta,ndir,ndirP,nom,nobs,np,quadrature,Ht,etaP,Oi,d2LD,Cee,
      Cen,ehat,yv,censv,dirP,limv,dOi,d2Oi,dHtD,d2HtDD,CpeRow,dHt_p,d2Ht_pp,d2HtEtaP,eta2,Cpp};
    foceiAgqModeSet(work, (bool)quadrature->mode, a, aR, HiM, fv, Rv);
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
  foceiSweepAdd(R, sweep, etaP, ndir, np, neta, ndirP, dirP);
  return R;
}

void foceiHessianSweepSeedsNode(const arma::ivec& censv, const arma::vec& limv,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                arma::vec& gam, arma::vec& del) {
  FoceiRhoCoefs c = foceiRhoCoefs(censv, limv, fv, yv, Rv, (int)fv.n_elem);
  gam = c.rf;
  del = c.rR;
}

void foceiHessianSweepSeeds(const arma::mat& a, const arma::cube& A, const arma::mat& aR, const arma::cube& AR,
                            const arma::ivec& censv, const arma::vec& limv,
                            const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                            const arma::mat& Oi, int neta, int ndir,
                            arma::vec& gam, arma::vec& del, arma::mat& alpha, arma::mat& beta) {
  const int nobs = (int)a.n_rows;
  FoceiRhoCoefs c = foceiRhoCoefs(censv, limv, fv, yv, Rv, nobs);
  mat noDv(nobs, 0);
  const FoceiResidSens r{a, noDv, noDv, false};
  mat H = Oi + foceiDensityG(c, r, A, aR, AR, ndir).submat(0, 0, neta - 1, neta - 1);
  const cube none;   // the second derivatives of the determinant are not read here
  mat Ht;
  std::vector<mat> dHtD;
  std::vector<std::vector<mat>> d2HtDD;
  foceiHessianDeterminant(a, A, none, aR, AR, none, Rv, Oi, neta, ndir, Ht, dHtD, d2HtDD, false);
  mat Hti = inv(Ht);
  vec Cen(neta);
  for (int l = 0; l < neta; l++) Cen[l] = 0.5 * trace(Hti * dHtD[l]);
  vec lam = solve(H.t(), Cen);
  mat ae = a.cols(0, neta - 1), aRe = aR.cols(0, neta - 1);
  mat Ha = ae * Hti, HaR = aRe * Hti;            // rows (Hti a_o)', Hti symmetric
  vec la = ae * lam, lR = aRe * lam, iR = 1.0 / Rv;
  gam = c.rf - la % c.rff - lR % c.rfR;
  del = c.rR - 0.5 * sum(Ha % ae, 1) % square(iR) - 0.5 * sum(HaR % aRe, 1) % pow(iR, 3) - la % c.rfR - lR % c.rRR;
  alpha = Ha.each_col() % iR - c.rf * lam.t();
  beta = 0.5 * (HaR.each_col() % square(iR)) - c.rR * lam.t();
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
                               int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                               const arma::mat *sweep, const arma::mat *sweep0, arma::mat *etaPOut,
                               const FoceiHessianQuadrature *quadrature) {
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
  if (etaPOut != nullptr) *etaPOut = etaP;
  auto eta2 = [&](int aa, int bb) -> vec {
    mat SmA = SmatEBE(aa).cols(0, neta - 1), SmB = SmatEBE(bb).cols(0, neta - 1);
    vec b = SvecEBE(aa, bb) + SmA * etaP.col(bb) + SmB * etaP.col(aa);
    for (int l = 0; l < neta; l++) { double acc = 0.0;
      for (int s = 0; s < neta; s++) for (int t = 0; t < neta; t++) acc += etaP(s, aa) * Tnf(l, s, t) * etaP(t, bb);
      b[l] += acc; }
    return vec(-HfInv * b); };
  std::vector<vec> CpeRow(np);
  for (int p = 0; p < np; p++) { vec r(neta); for (int l = 0; l < neta; l++) r[l] = Cpe(p, l); CpeRow[p] = r; }
  if (quadrature != nullptr) {
    // FOCE-AGQ: the nodes replace the data term; every node holds R0 with its parameter sensitivities aRc/ARc
    // ("nonmem") or its own live R (foce+).  The sweep route seeds the trajectories inside the AGQ work, not
    // through sweep / sweep0
    if (sweep != nullptr || sweep0 != nullptr) throw std::runtime_error("FOCE-AGQ takes no Laplace sweep");
    FoceiAgqHessianWork work{neta,ndir,ndirP,nom,nobs,np,quadrature,Ht,etaP,Oi,d2LD,Cee,
      Cen,ehat,yv,censv,dirP,limv,dOi,d2Oi,dHtE,d2HtEE,CpeRow,dHtP,d2Ht_pp,d2HtEtaP,eta2,Cpp};
    if (!quadrature->liveR) { work.frozenR = &R0v; work.frozenAR = &aRc; work.frozenARR = &ARc; }
    foceiAgqModeSet(work, (bool)quadrature->mode, a, aRe, HfInv, fv, R0v);
    return work.calculate();
  }
  mat R(np, np, fill::zeros);
  for (int aa = 0; aa < np; aa++) for (int bb = aa; bb < np; bb++) {
    vec e2 = eta2(aa, bb);
    double dat = d2Phi(aa, bb) + dot(McolV[aa], etaP.col(bb)) + dot(McolV[bb], etaP.col(aa)) +
      as_scalar(etaP.col(aa).t() * H * etaP.col(bb)) + dot(gPhi, e2);
    double ld = Cpp(aa, bb) + dot(CpeRow[aa], etaP.col(bb)) + dot(CpeRow[bb], etaP.col(aa)) +
      as_scalar(etaP.col(aa).t() * Cee * etaP.col(bb)) + dot(Cen, e2);
    R(aa, bb) = R(bb, aa) = dat + ld;
  }
  foceiSweepAddFoce(R, sweep, sweep0, etaP, ndir, np, neta, ndirP, dirP);
  return R;
}

// Shared body of the two Hessian-sweep seed kernels.  aRe == nullptr: frozen-R FOCE;
// otherwise the R-dependent FOCE+ kernel, which adds the aRe terms to Hf, to the Cen
// trace matrix D and to the right-hand side of the lambda solve.
static void foceiSeedsImpl(const arma::mat& a, const arma::cube& A, const arma::mat* aRe,
                           const arma::ivec& censv, const arma::vec& limv,
                           const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                           const arma::mat& Oi, int neta,
                           arma::vec& gam, arma::vec& del, arma::mat& alpha) {
  const int nobs = (int)a.n_rows;
  vec res = yv - fv;
  vec rf = -res / Rv, rR = 0.5 * (1.0 / Rv - square(res) / square(Rv));
  vec rff = 1.0 / Rv, rfR = res / square(Rv), rRR = 0.5 * (-1.0 / square(Rv) + 2.0 * square(res) / pow(Rv, 3));
  vec rffR = -1.0 / square(Rv), rfRR = -2.0 * res / pow(Rv, 3), rRRR = arma::zeros<arma::vec>(nobs), rfff;
  censScoreCoefs(censv, limv, fv, yv, Rv, nobs, rf, rR, rff, rfR, rRR, rffR, rfRR, rRRR, rfff);
  vec iR = 1.0 / Rv;
  mat ae = a.cols(0, neta - 1);
  mat Hf = Oi, Ht = Oi + ae.t() * (ae.each_col() % iR);
  for (int l = 0; l < neta; l++) for (int m = 0; m < neta; m++) {
    double v = 0.0;
    for (int o = 0; o < nobs; o++)
      v += rff[o] * a(o, l) * a(o, m) + rf[o] * A(o, l, m) + (aRe ? rfR[o] * a(o, l) * (*aRe)(o, m) : 0.0);
    Hf(l, m) += v;
  }
  mat Hti = inv(Ht);
  vec Cen(neta);
  for (int l = 0; l < neta; l++) {
    mat D(neta, neta, fill::zeros);
    for (int m = 0; m < neta; m++) for (int n = 0; n < neta; n++) {
      double v = 0.0;
      for (int o = 0; o < nobs; o++)
        v += (A(o, m, l) * a(o, n) + a(o, m) * A(o, n, l)) * iR[o] -
          (aRe ? a(o, m) * a(o, n) * (*aRe)(o, l) * iR[o] * iR[o] : 0.0);
      D(m, n) = v;
    }
    Cen[l] = 0.5 * trace(Hti * D);
  }
  if (aRe) Cen += aRe->cols(0, neta - 1).t() * rR;
  vec lam = solve(Hf.t(), Cen);
  mat Ha = ae * Hti;
  vec la = ae * lam;
  gam = rf - la % rff;
  del = rR - 0.5 * sum(Ha % ae, 1) % square(iR) - la % rfR;
  alpha = Ha.each_col() % iR - rf * lam.t();
}

void foceiHessianSweepSeedsFoce(const arma::mat& a, const arma::cube& A,
                                const arma::ivec& censv, const arma::vec& limv,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                                const arma::mat& Oi, int neta,
                                arma::vec& gam, arma::vec& del, arma::mat& alpha) {
  foceiSeedsImpl(a, A, nullptr, censv, limv, fv, yv, R0v, Oi, neta, gam, del, alpha);
}

void foceiHessianSweepSeedsFocePlus(const arma::mat& a, const arma::cube& A, const arma::mat& aR,
                                    const arma::ivec& censv, const arma::vec& limv,
                                    const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                    const arma::mat& Oi, int neta,
                                    arma::vec& gam, arma::vec& del, arma::mat& alpha) {
  foceiSeedsImpl(a, A, &aR, censv, limv, fv, yv, Rv, Oi, neta, gam, del, alpha);
}

//' The partials of -logLik of an M2 or M3 row up to order 4 (for testing)
//'
//' @param cens,dv,lim the row's CENS, DV and LIMIT (NA for M3)
//' @param f,r prediction and variance
//' @return f, r, ff, fr, rr, fff, ffr, frr, rrr, ffff, fffr, ffrr, frrr, rrrr
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector censTailPartials_(double cens, double dv, double lim, double f, double r) {
  Rcpp::NumericVector out(censPartN(4));
  censTailPartials(cens, dv, lim, f, r, 4, out.begin());
  return out;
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

// What the AGQ node terms of one subject's gradient read: the mode (Ht, its inverse, etaP and dHtStar, the
// total derivative of Ht along each parameter), the mode's (f, y, R), the node solves (node-major), the grid,
// and etaR: whether a node's dR/deta enters its eta score (false for FOCE-AGQ, whose R is frozen at eta = 0;
// its aRN then holds only the parameter columns of dR0).
struct AgqNodeGradIn {
  const mat &Ht, &Hti, &etaP;
  const std::vector<mat> &dHtStar;
  const vec &fv, &yv, &Rv;
  const mat &aN, &aRN, &RsigN;
  const vec &fN, &RN;
  const mat &qx, &qw;
  const vec &ehat;
  const mat &Oi;
  const cube &dOiEst;
  const vec &tr28;
  int neta, nth, nsg, nom;
  const ivec &dirTh, &sigCol, &censv;
  const vec &limv;
  double aqLow, aqHi;
  bool etaR;
  const mat &dvSens;   // an estimated lambda's pred move (empty when none): subtracted from the theta columns of aN
};

// Node k's log-density l(eta_k) (up to an eta-independent constant) and its rho_f / rho_R partials
static double agqNodeLogLik(const AgqNodeGradIn &in, int b, const vec &etaCur, vec &rfk, vec &rRk) {
  const int nobs = (int)in.yv.n_elem;
  const bool hasCens = (int)in.censv.n_elem == nobs;
  double lk = 0.0;
  for (int o = 0; o < nobs; o++) {
    double Rk = in.RN[b + o], rk = in.yv[o] - in.fN[b + o];
    double ll = -0.5*(std::log(Rk)+rk*rk/Rk);
    double limit = in.limv.n_elem == (unsigned)nobs ? in.limv[o] : R_NegInf;
    lk += hasCens ? doCensNormal1(in.censv[o], in.yv[o], limit, ll, in.fN[b + o], Rk) : ll;
    rfk[o] = -rk / Rk;
    rRk[o] = 0.5 * (1.0 / Rk - rk * rk / (Rk * Rk));
    if (hasCens && (in.censv[o] != 0 || R_FINITE(limit))) {
      double cp[9] = {};
      censNormalPartials(in.censv[o],in.yv[o],limit,in.fN[b+o],Rk,2,cp);
      rfk[o] = cp[0]; rRk[o] = cp[1];
    }
  }
  return lk - 0.5*as_scalar(etaCur.t()*in.Oi*etaCur);
}

// d(Ginv)/dparam for Ginv = inv(chol(Ht)) along each parameter's total dHt
static std::vector<mat> agqDGinv(const AgqNodeGradIn &in, const mat &Ginv, int np) {
  std::vector<mat> dGinvL(np);
  for (int pp = 0; pp < np; pp++) {
    mat U = Ginv.t() * in.dHtStar[pp] * Ginv;              // = U' + U with U upper triangular
    mat Pu = trimatu(U); Pu.diag() *= 0.5;                 // PhiU: triu with the diagonal halved
    dGinvL[pp] = -Ginv * Pu;
  }
  return dGinvL;
}

// l(eta-hat) up to an eta-independent constant (cancels in pi_k and in l - l0)
static double agqModeLogLik(const AgqNodeGradIn &in) {
  const int nobs = (int)in.yv.n_elem;
  const bool hasCens = (int)in.censv.n_elem == nobs;
  double l0 = 0.0;
  for (int o = 0; o < nobs; o++) {
    double res = in.yv[o] - in.fv[o];
    double ll = -0.5*(std::log(in.Rv[o])+res*res/in.Rv[o]);
    double limit = in.limv.n_elem == (unsigned)nobs ? in.limv[o] : R_NegInf;
    l0 += hasCens ? doCensNormal1(in.censv[o], in.yv[o], limit, ll, in.fv[o], in.Rv[o]) : ll;
  }
  return l0 - 0.5*as_scalar(in.ehat.t()*in.Oi*in.ehat);
}

// Node k's explicit d(log density)/dparam at fixed eta
static double agqNodeDPhi(const AgqNodeGradIn &in, int b, int pp, const vec &etaCur, const vec &rfk, const vec &rRk) {
  const int nobs = (int)in.yv.n_elem;
  double s = 0.0;
  if (pp < in.nth) {
    int d = in.dirTh[pp] - 1;
    const bool hasDv = in.dvSens.n_rows == (arma::uword)nobs && in.dvSens.n_cols == in.aN.n_cols;
    for (int o = 0; o < nobs; o++)
      s += rfk[o] * (hasDv ? in.aN(b + o, d) - in.dvSens(o, d) : in.aN(b + o, d)) + rRk[o] * in.aRN(b + o, d);
    return s;
  }
  if (pp < in.nth + in.nsg) {
    int c = in.sigCol[pp - in.nth] - 1;
    for (int o = 0; o < nobs; o++) s += rRk[o] * in.RsigN(b + o, c);
    return s;
  }
  // the -tr28 constant is node-independent; sum_k pi_k = 1 passes it through
  int kk = pp - in.nth - in.nsg;
  return 0.5 * as_scalar(etaCur.t() * in.dOiEst.slice(kk) * etaCur) - in.tr28[kk];
}

// Node k's log-weight relative to the mode (lognode) and its row of d(log density)/dparam along the node's own
// move (eta-hat and the grid both move); a clamped node is a constant but still carries the -tr28 term
static double agqNodeRow(const AgqNodeGradIn &in, int k, const mat &Ginv, const std::vector<mat> &dGinvL,
                         double l0, vec &rfk, vec &rRk, mat &perNode) {
  const int nobs = (int)in.yv.n_elem, np = in.nth + in.nsg + in.nom;
  vec x = in.qx.row(k).t();
  vec etaCur = in.ehat + M_SQRT2 * Ginv * x;   // sqrt(2)*Ginv*x, matching inner.cpp node placement
  int b = k * nobs;                              // node k block start
  double lk = agqNodeLogLik(in, b, etaCur, rfk, rRk);
  double lw = 0.0, xx = 0.0;
  for (int j = 0; j < in.neta; j++) { lw += std::log(in.qw(k, j)); xx += in.qx(k, j) * in.qx(k, j); }
  // llikLow/llikHi clamp the node's log-weight as inner.cpp does
  double lc = std::min(std::max(lw + xx + lk, in.aqLow), in.aqHi);
  if (lc != lw + xx + lk) {
    for (int kk = 0; kk < in.nom; kk++) perNode(k, in.nth + in.nsg + kk) = -in.tr28[kk];
    return lc - l0;
  }
  // Phi_eta at the NODE: nonzero (no envelope theorem off the mode)
  vec gPhik = in.Oi * etaCur;
  for (int l = 0; l < in.neta; l++) {
    double s = 0.0;
    for (int o = 0; o < nobs; o++) s += rfk[o] * in.aN(b + o, l) + (in.etaR ? rRk[o] * in.aRN(b + o, l) : 0.0);
    gPhik[l] += s;
  }
  for (int pp = 0; pp < np; pp++) {
    vec dEta = in.etaP.col(pp) + M_SQRT2 * dGinvL[pp] * x;   // sqrt(2) on dGinv*x
    perNode(k, pp) = agqNodeDPhi(in, b, pp, etaCur, rfk, rRk) + dot(gPhik, dEta);
  }
  return lc - l0;   // exp(x'x) untilt (was 0.5*x'x)
}

// The AGQ part of a subject's gradient: the Cholesky factor of Ht and its differential, then the
// posterior-weighted node terms (see foceiGradSubjectAgqFR_).  False when the quadrature cannot be assembled.
static bool agqNodeGrad(const AgqNodeGradIn &in, vec &g) {
  const int nobs = (int)in.yv.n_elem, np = in.nth + in.nsg + in.nom, nn = (int)in.qx.n_rows;
  // A non-PD Ht means the C++ objective took the nmNearPD/cholSE branch, which is a
  // different (non-smooth) function -- bail so the caller falls back to finite differences.
  mat H0;
  if (!chol(H0, in.Ht)) return false;                    // Ht = H0'H0, H0 upper triangular
  mat Ginv;
  if (!inv(Ginv, trimatu(H0))) return false;
  const std::vector<mat> dGinvL = agqDGinv(in, Ginv, np);
  const double l0 = agqModeLogLik(in);
  vec lognode(nn, fill::zeros);
  mat perNode(nn, np, fill::zeros);
  vec rfk(nobs), rRk(nobs);
  for (int k = 0; k < nn; k++) lognode[k] = agqNodeRow(in, k, Ginv, dGinvL, l0, rfk, rRk, perNode);
  if (!lognode.is_finite()) return false;
  vec pk = exp(lognode - lognode.max());
  double sp = accu(pk);
  if (!(sp > 0.0) || !std::isfinite(sp)) return false;
  pk /= sp;                                        // quadrature posterior weights
  g.zeros(np);
  for (int pp = 0; pp < np; pp++)
    g[pp] = 2.0 * dot(pk, perNode.col(pp)) + trace(in.Hti * in.dHtStar[pp]);
  return true;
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
// The eta-hat block is shared with foceiGradSubjectFR_ (foceiEtaBlockFill).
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
                            const arma::ivec& censv, const arma::vec& limv, int censOpt,
                            double aqLow, double aqHi, const arma::mat& dvSens) {
  ok_out = false;
  const int nobs = (int)a.n_rows;
  const int ndir = (int)a.n_cols;
  const int np = nth + nsg + nom;
  const int nn = (int)qx.n_rows;
  // ---- eta-hat block (shared with foceiGradSubjectFR_) ----
  vec res = yv - fv;
  FoceiEtaBlock B;
  foceiEtaBlockFill(B, a, A, aR, AR, Rsig, RsigDir, dvSens, mat(), censv, limv, censOpt, fv, yv, Rv, Oi, sigCol, nsg);
  const mat &Ht = B.Ht, &N = B.N, &Nsg = B.Nsg;
  const std::vector<mat> &dHtD = B.dHtD, &dHtSg = B.dHtSg;
  mat HiM, Hti;
  if (!inv(HiM, B.H) || !inv(Hti, Ht)) return;
  auto Mcol = [&](int pp) {
    vec r(neta, fill::zeros);
    if (pp < nth) r = N.col(dirTh[pp] - 1);
    else if (pp < nth + nsg) r = Nsg.col(pp - nth);
    else r = dOiEst.slice(pp - nth - nsg) * ehat;
    return r;
  };
  mat etaP(neta, np, fill::zeros);
  for (int pp = 0; pp < np; pp++) etaP.col(pp) = -HiM * Mcol(pp);
  foceiHoldEtaP(etaP);
  std::vector<mat> dHtStarL(np);
  for (int pp = 0; pp < np; pp++) {
    mat dS;
    if (pp < nth) dS = dHtD[dirTh[pp] - 1];
    else if (pp < nth + nsg) dS = dHtSg[pp - nth];
    else dS = dOiEst.slice(pp - nth - nsg);
    for (int l = 0; l < neta; l++) dS += etaP(l, pp) * dHtD[l];
    dHtStarL[pp] = dS;
  }
  const AgqNodeGradIn in{Ht, Hti, etaP, dHtStarL, fv, yv, Rv, aN, aRN, RsigN, fN, RN, qx, qw, ehat, Oi, dOiEst,
                         tr28, neta, nth, nsg, nom, dirTh, sigCol, censv, limv, aqLow, aqHi, true, dvSens};
  vec g;
  if (!agqNodeGrad(in, g)) return;
  g_out = g; etaP_out = etaP; ok_out = true;
}

// The FOCE-AGQ gradient on a FOCE mode block: the nodes sit on the mode block's Ht, which moves along dHtStar
static void foceAgqNodeGrad(const FoceModeBlock &M, const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                            const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                            const arma::vec& fN, const arma::vec& RN, const arma::mat& qx, const arma::mat& qw,
                            const arma::vec& ehat, const arma::mat& Oi, const arma::cube& dOiEst, const arma::vec& tr28,
                            int neta, int nth, int nsg, int nom, const arma::ivec& dirTh, const arma::ivec& sigCol,
                            const arma::ivec& censv, const arma::vec& limv, double aqLow, double aqHi, bool etaR,
                            const arma::mat& dvSens, arma::vec& g_out, arma::mat& etaP_out, bool& ok_out) {
  const int np = nth + nsg + nom;
  std::vector<mat> dHtStarL(np);
  for (int p = 0; p < np; p++) {
    dHtStarL[p] = M.dHtP[p];
    for (int l = 0; l < neta; l++) dHtStarL[p] += M.etaP(l, p) * M.dHtD[l];
  }
  const AgqNodeGradIn in{M.Ht, M.Hti, M.etaP, dHtStarL, fv, yv, Rv, aN, aRN, RsigN, fN, RN, qx, qw, ehat, Oi,
                         dOiEst, tr28, neta, nth, nsg, nom, dirTh, sigCol, censv, limv, aqLow, aqHi, etaR, dvSens};
  vec g;
  if (!agqNodeGrad(in, g)) return;
  g_out = g; etaP_out = M.etaP; ok_out = true;
}

// FOCE-AGQ (agqControl(interaction = FALSE), foceType "nonmem"): every node keeps R at its eta = 0 value R0
// (the eta = 0 solve's), so a node reads R0 and its parameter sensitivities aRc / R0sig, and no dR/deta.
// The mode is FOCE's frozen-variance mode (foceModeBlock); the nodes are those of foceiGradSubjectAgqFR_.
// fN / aN are the node solves' prediction and its sensitivities, node-major.
void foceiGradSubjectFoceAgqFR_(const arma::mat& a, const arma::cube& A,
                                const arma::mat& aRc, const arma::mat& R0sig,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                                const arma::mat& aN, const arma::vec& fN,
                                const arma::mat& qx, const arma::mat& qw,
                                const arma::vec& ehat, const arma::mat& Oi,
                                const arma::cube& dOiEst, const arma::vec& tr28,
                                int neta, int nth, int nsg, int nom,
                                const arma::ivec& dirTh, const arma::ivec& sigCol,
                                arma::vec& g_out, arma::mat& etaP_out, bool& ok_out,
                                const arma::ivec& censv, const arma::vec& limv, int censOpt,
                                double aqLow, double aqHi) {
  ok_out = false;
  const int nobs = (int)a.n_rows, ndir = (int)a.n_cols, nn = (int)qx.n_rows;
  const mat aRe(nobs, ndir, fill::zeros), none(0, 0);
  const FoceModeBlock M = foceModeBlock(a, A, aRe, aRc, R0sig, none, none, censv, limv, fv, yv, R0v,
                                        ehat, Oi, dOiEst, tr28, neta, nth, nsg, nom, dirTh, sigCol, 0, censOpt);
  const vec RN = repmat(R0v, nn, 1);
  const mat aRN = repmat(aRc, nn, 1), RsigN = repmat(R0sig, nn, 1);
  foceAgqNodeGrad(M, fv, yv, R0v, aN, aRN, RsigN, fN, RN, qx, qw, ehat, Oi, dOiEst, tr28, neta, nth, nsg, nom,
                  dirTh, sigCol, censv, limv, aqLow, aqHi, false, none, g_out, etaP_out, ok_out);
}

// FOCE+-AGQ (foceType "foce+"): R is live at the mode and at every node.  The mode is FOCE+'s truncated-score
// root with its Gauss-Newton Ht (foceModeBlock, fp = 1); every node reads its own R, dR/deta included.
void foceiGradSubjectFocePlusAgqFR_(const arma::mat& a, const arma::cube& A,
                                    const arma::mat& aR, const arma::mat& Rsig,
                                    const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                    const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                                    const arma::vec& fN, const arma::vec& RN,
                                    const arma::mat& qx, const arma::mat& qw,
                                    const arma::vec& ehat, const arma::mat& Oi,
                                    const arma::cube& dOiEst, const arma::vec& tr28,
                                    int neta, int nth, int nsg, int nom,
                                    const arma::ivec& dirTh, const arma::ivec& sigCol,
                                    arma::vec& g_out, arma::mat& etaP_out, bool& ok_out,
                                    const arma::ivec& censv, const arma::vec& limv, int censOpt,
                                    double aqLow, double aqHi) {
  ok_out = false;
  const mat none(0, 0);
  const FoceModeBlock M = foceModeBlock(a, A, aR, aR, Rsig, none, none, censv, limv, fv, yv, Rv,
                                        ehat, Oi, dOiEst, tr28, neta, nth, nsg, nom, dirTh, sigCol, 1, censOpt);
  foceAgqNodeGrad(M, fv, yv, Rv, aN, aRN, RsigN, fN, RN, qx, qw, ehat, Oi, dOiEst, tr28, neta, nth, nsg, nom,
                  dirTh, sigCol, censv, limv, aqLow, aqHi, true, none, g_out, etaP_out, ok_out);
}
