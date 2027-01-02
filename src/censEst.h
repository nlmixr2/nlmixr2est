#ifndef __CENSEST_H__
#define __CENSEST_H__

#define STRICT_R_HEADER
#include <stdio.h>
#include <stdarg.h>
#include <thread>
#include <chrono>
#include <R_ext/Rdynload.h>
#include <RcppArmadillo.h>
#include "censM4.h"


// Cumulative distribution function of a standardized normal distribution (mean
// of zero, standard deviation of 1); x = (value - mean)/standard deviation
#define PHI(x) 0.5*(1.0+erf((x)/M_SQRT2))

#define hasFiniteLimit(lim) (R_FINITE(lim) && !ISNA(lim))
#define isM2(cens, lim) (cens == 0.0 && hasFiniteLimit(lim))
// M2 conditions on the side of LIMIT the observation is on: +1 (above, a lower
// limit) gives log P(y > lim), -1 log P(y < lim)
#define m2Sign(limDv, lim) ((lim <= limDv)*2.0 - 1.0)
#define isM3orM4(cens) (cens == 1.0 || cens == -1.0)

#define _safe_zero(a) ((a) == 0 ? DBL_EPSILON : (a))
#define _safe_sqrt(a) ((a) <= 0 ? sqrt(DBL_EPSILON) : sqrt(a))


#include "censTail.h"

#define censFlagM2 1
#define censFlagM3 2
#define censFlagM4 4

extern int globalCensFlag;

static inline void updateCensFlag(int censMethod) {
#pragma omp atomic update
  globalCensFlag |= censMethod;
}

static inline void resetCensFlag() {
  globalCensFlag=0;
}

static inline double logspace_sub(double logx, double logy) {
  if (logy > logx) {
    double tmp = logx;
    logx = logy;
    logy = tmp;
  }
  if (!R_FINITE(logy)) {
    return logx;
  }
  return logx + log1p(-exp(logy - logx));
}

static inline double finite_log_prob(double logp) {
  if (R_FINITE(logp)) {
    return logp;
  }
  return log(DBL_MIN);
}

// This is the core censoring likelihood function for nlmixr2
//
// @param cens Censoring input value, can be -1, 0, or 1, based on the CENS column
// @param limDv represents the limit captured in the DV column
// @param lim represents the upper or lower limit based on the LIMIT column
// @param ll is the log-liklihood if this was not censored
// @param f is the prediction
// @param r is the variance estimate
//
// @return the log-likelihood considering any adjustments from censoring for a normal distribution
//
// An M3/M4 row carries no log(2*pi) constant (as in NONMEM, where it is not a
// normally distributed data value); an M2 row keeps whatever constant `ll` has.
//
// @noRd
static inline double doCensNormal1(double cens, double limDv, double lim, double ll,
                                   double f, double r) {
  if (isM2(cens, lim)) {
    // M2 adds likelihood even when the observation is defined
    // Note the ll is the numerator of equation 1 in Beal 2001, Ways to fit a PK model with some data below the quantification limit
    // So the negative represents the fact this is the denominator
    // The M2 can also be applied for quantitation above the limit.  The side is
    // the observation's, not the prediction's (which made the objective kink at lim).
    updateCensFlag(censFlagM2);
    double z = m2Sign(limDv, lim)*(lim - f)/sqrt(r);
    return ll - finite_log_prob(R::pnorm5(z, 0.0, 1.0, 0, 1));
  } else if (isM3orM4(cens)) {
    if (hasFiniteLimit(lim)) {
      // M4 method
      updateCensFlag(censFlagM4);
      if (r > 0.0) {
        double ll4 = censM4LogLik(cens, limDv, lim, f, r).v;
        if (R_FINITE(ll4)) return ll4;
      }
      double sd = sqrt(r);
      double logCum1 = R::pnorm5(cens*(limDv-f)/sd, 0.0, 1.0, 1, 1);
      double logCum2 = R::pnorm5(cens*(lim - f)/sd, 0.0, 1.0, 1, 1);
      double logTail = R::pnorm5(cens*(lim - f)/sd, 0.0, 1.0, 0, 1);
      return finite_log_prob(logspace_sub(logCum1, logCum2)) -
        finite_log_prob(logTail);
    } else {
      // M3 method
      updateCensFlag(censFlagM3);
      return finite_log_prob(R::pnorm5(cens*(limDv-f)/sqrt(r), 0.0, 1.0, 1, 1));
    }
  }
  return ll;
}
// Calculate the censoring derivative
//
// @param cens Censoring input value, can be -1, 0, or 1, based on the CENS column
// @param limDv represents the limit captured in the DV column
// @param lim represents the upper or lower limit based on the LIMIT column
// @param dll is the derivative of the log-liklihood if this was not censored
// @param f is the prediction
// @param r is the variance estimate
// @param df is the prediction derivative
// @param dr is the variance derivative
// @return the derivatives of  the log-likelihood considering any adjustments from censoring for a normal distribution
//
// @noRd
static inline double dCensNormal1(double cens, double limDv, double lim,
                                  double dll,
                                  double f, double r,
                                  double df, double dr) {
  // M2 has the contribution of the dll as well as the censoring
  if (isM2(cens, lim)) {
    double t[2] = {0.0, 0.0};
    censAddLogPhi(lim, f, r, -m2Sign(limDv, lim), 1, -1.0, t);
    return dll + t[0]*df + t[1]*dr;
  } else if (isM3orM4(cens)) {
    // M3 and M4 has no contribution based on the "normal" likelihood slope
    if (hasFiniteLimit(lim)) {
      double cp[9];
      censM4Partials(cens, limDv, lim, f, r, 2, cp);
      return -(cp[0]*df + cp[1]*dr);
    } else {
      // M3 method
      double t[2] = {0.0, 0.0};
      censAddLogPhi(limDv, f, r, cens, 1, 1.0, t);
      return t[0]*df + t[1]*dr;
    }
  }
  return dll;
}

// M2/M3/M4 censored log-likelihood correction for a location-scale Student-t
// endpoint (`t(nu)`).  Cauchy is Student-t with nu=1 (armahead.h's
// rxDistributionT/rxDistributionCauchy both route here; cauchy call sites
// just pass nu=1.0) -- see #979.  f/r follow doCensNormal1's convention
// (r is the VARIANCE, sd=sqrt(r) is the scale fed to llikT()/llikCauchy()).
// `ll` is the full, already-normalized llikT()/llikCauchy() log-density
// (rxode2ll, Stan-backed autodiff).
//
// @noRd
static inline double doCensT1(double cens, double limDv, double lim, double ll,
                              double f, double r, double nu) {
  double sd = _safe_sqrt(r);
  if (isM2(cens, lim)) {
    // M2 adds likelihood even when the observation is defined; see
    // doCensNormal1 for the derivation this mirrors.
    updateCensFlag(censFlagM2);
    double z = m2Sign(limDv, lim)*(lim - f)/sd;
    return ll - finite_log_prob(R::pt(z, nu, 0, 1));
  } else if (isM3orM4(cens)) {
    if (hasFiniteLimit(lim)) {
      // M4 method
      updateCensFlag(censFlagM4);
      double ll4 = censM4LogLikT(cens, limDv, lim, f, sd, nu);
      if (R_FINITE(ll4)) return ll4;
      double logCum1 = R::pt(cens*(limDv-f)/sd, nu, 1, 1);
      double logCum2 = R::pt(cens*(lim - f)/sd, nu, 1, 1);
      double logTail = R::pt(cens*(lim - f)/sd, nu, 0, 1);
      return finite_log_prob(logspace_sub(logCum1, logCum2)) -
        finite_log_prob(logTail);
    } else {
      // M3 method
      updateCensFlag(censFlagM3);
      return finite_log_prob(R::pt(cens*(limDv-f)/sd, nu, 1, 1));
    }
  }
  return ll;
}

// First derivative (w.r.t. eta, via the df/dr chain rule) of doCensT1's
// correction.  Like dCensNormal1: M2 ADDS to dll (the observation is still
// scored by its ordinary density); M3/M4 REPLACE dll entirely (the whole
// contribution comes from the tail probability).  nu has no derivative
// term here -- it is a fixed/estimated THETA, not eta-dependent; its outer
// gradient is handled separately (nlm.cpp forces finite differences for
// ANY censored observation's theta columns, independent of distribution).
//
// @noRd
static inline double dCensT1(double cens, double limDv, double lim,
                             double dll, double f, double r, double nu,
                             double df, double dr) {
  double sd = _safe_sqrt(r);
  double dsd = dr/_safe_zero(2.0*sd);
  double sd2 = _safe_zero(sd*sd);
  auto dz = [&](double x, double sgn) {
    return sgn*(-df*sd - (x - f)*dsd)/sd2;
  };
  if (isM2(cens, lim)) {
    double sgn = m2Sign(limDv, lim);
    double z = sgn*(lim - f)/sd;
    double dzv = dz(lim, sgn);
    double upper = R::pt(z, nu, 0, 0);
    return dll + R::dt(z, nu, 0)*dzv/_safe_zero(upper);
  } else if (isM3orM4(cens)) {
    if (hasFiniteLimit(lim)) {
      double dll4;
      (void)censM4LogLikT(cens, limDv, lim, f, sd, nu, df, dsd, &dll4);
      return ISNAN(f + r + nu + df + dr) ? R_NaN : (R_FINITE(dll4) ? dll4 : 0.0);
    } else {
      double z = cens*(limDv - f)/sd;
      double dzv = dz(limDv, cens);
      double tcdf = R::pt(z, nu, 1, 0);
      return R::dt(z, nu, 0)*dzv/_safe_zero(tcdf);
    }
  }
  return dll;
}

// Analytic partials of the censored normal objective rho = -logLik-per-obs (kernel
// orientation, transformed scale) w.r.t. the prediction f and variance r, for M2/M3/M4.
// out[0..8] = rho_f, rho_r, rho_ff, rho_fr, rho_rr, rho_fff, rho_ffr, rho_frr, rho_rrr
// (order<3 fills only 0..4).  These are the second/third derivatives the analytic FOCEI
// gradient/covariance (and the exact censored inner Laplace Hessian) need -- the pieces
// dCensNormal1 (first derivative) does not provide.  cens/limDv/lim/f/r follow doCensNormal1.
//
// M2 and M3 rows: src/censTail.h, written by hand.  M4 rows:
// DERIVED + VERIFIED by tools/genCensPartials.R (symengine D of rho, rxOptExpr CSE, then
// translated to C, with the normal CDF via Rf_pnorm5 -- 1+erf/1-erf rewritten to
// 2*Phi(+/-sqrt2*.) so the deep-tail cancellation of the erf form is avoided and the function
// is numerically robust for ALL z, IN C (thread-safe for the inner problem)).  M2 uses the
// UPPER tail 1-Phi(z) = Phi(-z) to match doCensNormal1's pnorm5(z,lower=0).  Validated vs
// numDeriv of doCensNormal1 in f,r across M2/M3/M4, both cens signs, |z| up to ~14, no
// non-finite outputs.  Regenerate with that script; do NOT hand-edit.  M4 is censM4.h's.
static inline void censNormalPartials(double cens, double limDv, double lim,
                                      double f, double r, int order, double* out) {
  double dv = limDv;
  int hasFin = (R_FINITE(lim) && !ISNA(lim));
  if (cens == 0.0 && hasFin) {            // M2
    censTailPartials(cens, dv, lim, f, r, order >= 3 ? 3 : 2, out);
  } else if (hasFin) {                    // M4
    censM4Partials(cens, dv, lim, f, r, order, out);
  } else {                                // M3
    censTailPartials(cens, dv, R_PosInf, f, r, order >= 3 ? 3 : 2, out);
  }
}
// The fourth order of the same rho(f, r): out[0..4] = rho_ffff, rho_fffr, rho_ffrr, rho_frrr, rho_rrrr (the second
// derivative of the Laplace log-determinant's seeds).  Written by hand, NOT generated: the generated closed forms
// divide by the fourth power of a tail probability (underflow) and subtract two normal CDFs that both round to 1.
// Here rho is a truncated Taylor series in (df, dr) of total degree 4 pushed through the scalar functions
//   A(z) = -log Phi(z)      A' = -L, L = phi/Phi (the inverse Mills ratio, from log phi - log Phi: no under-flow)
//   M4:  log(Phi(a) - Phi(b)) - log(1 - Phi(b)), the interval probability from the tail the two arguments lie in
// so that every coefficient is a ratio of densities to probabilities computed in log space.
struct CensJet4 {
  double c[5][5];
  CensJet4() { for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) c[i][j] = 0.0; }
};
static inline CensJet4 censJetConst(double v) { CensJet4 s; s.c[0][0] = v; return s; }
static inline CensJet4 censJet4Var(double v, int which) {
  CensJet4 s;
  s.c[0][0] = v;
  if (which == 0) s.c[1][0] = 1.0; else s.c[0][1] = 1.0;
  return s;
}
static inline CensJet4 censJetAdd(const CensJet4 &a, const CensJet4 &b, double sb = 1.0) {
  CensJet4 s;
  for (int i = 0; i < 5; ++i) for (int j = 0; i + j < 5; ++j) s.c[i][j] = a.c[i][j] + sb * b.c[i][j];
  return s;
}
static inline CensJet4 censJetScale(const CensJet4 &a, double k) {
  CensJet4 s;
  for (int i = 0; i < 5; ++i) for (int j = 0; i + j < 5; ++j) s.c[i][j] = k * a.c[i][j];
  return s;
}
static inline CensJet4 censJetMul(const CensJet4 &a, const CensJet4 &b) {
  CensJet4 s;
  for (int i = 0; i < 5; ++i) for (int j = 0; i + j < 5; ++j) {
    if (a.c[i][j] == 0.0) continue;
    for (int k = 0; i + k < 5; ++k) for (int l = 0; i + j + k + l < 5; ++l) s.c[i + k][j + l] += a.c[i][j] * b.c[k][l];
  }
  return s;
}
// h(s) from h's derivatives at s's constant term: sum_k h[k] / k! (s - s0)^k, k = 0..4
static inline CensJet4 censJetCompose(const CensJet4 &s, const double *h) {
  CensJet4 d = s, p = censJetConst(1.0), out;
  d.c[0][0] = 0.0;
  double fact = 1.0;
  for (int k = 0; k < 5; ++k) {
    if (k > 0) { p = censJetMul(p, d); fact *= k; }
    out = censJetAdd(out, p, h[k] / fact);
  }
  return out;
}
// derivatives 0..4 of A(z) = -log Phi(z); L = phi/Phi and L' = -L (z + L)
static inline void censDerivA(double z, double *h) {
  const double lp = Rf_pnorm5(z, 0.0, 1.0, 1, 1);
  const double L = exp(Rf_dnorm4(z, 0.0, 1.0, 1) - lp);
  const double L1 = -L * (z + L);
  const double L2 = -L1 * z - L - 2.0 * L * L1;
  const double L3 = -L2 * z - 2.0 * L1 - 2.0 * L1 * L1 - 2.0 * L * L2;
  h[0] = -lp; h[1] = -L; h[2] = -L1; h[3] = -L2; h[4] = -L3;
}
// log(1 - exp(d)) for d < 0
static inline double censLog1mExp(double d) { return d > -M_LN2 ? log(-expm1(d)) : log1p(-exp(d)); }
// h[k] = phi^(k-1)(x) / D for k = 1..4 (h[0] = 0): the derivatives of Phi, scaled by 1/D = exp(-logD)
static inline void censDerivPhiScaled(double x, double logD, double *h) {
  const double sc = exp(Rf_dnorm4(x, 0.0, 1.0, 1) - logD);
  h[0] = 0.0; h[1] = sc; h[2] = -x * sc; h[3] = (x * x - 1.0) * sc; h[4] = -(x * x * x - 3.0 * x) * sc;
}
// the argument series of the Phi terms: (x - f - df) / sqrt(r + dr), times `sgn`
static inline CensJet4 censArgJet(double x, const CensJet4 &fS, const CensJet4 &ir, double sgn) {
  return censJetScale(censJetMul(censJetAdd(censJetConst(x), fS, -1.0), ir), sgn);
}
// M2: the density term plus log Phi(+-(lim - f)/sd)
static inline CensJet4 censRho4M2(double dv, double lim, double r, const CensJet4 &fS, const CensJet4 &rr,
                                  const CensJet4 &ir) {
  const CensJet4 t = censJetAdd(censJetConst(dv), fS, -1.0);
  const double hi[5] = {1.0 / r, -1.0 / (r * r), 2.0 / (r * r * r), -6.0 / (r * r * r * r), 24.0 / (r * r * r * r * r)};
  const double hl[5] = {log(r), 1.0 / r, -1.0 / (r * r), 2.0 / (r * r * r), -6.0 / (r * r * r * r)};
  CensJet4 rho = censJetAdd(censJetScale(censJetMul(censJetMul(t, t), censJetCompose(rr, hi)), 0.5),
                            censJetScale(censJetCompose(rr, hl), 0.5));
  // lim <= dv: Phi((f - lim)/sd), else Phi((lim - f)/sd)
  const CensJet4 w = censArgJet(lim, fS, ir, lim <= dv ? -1.0 : 1.0);
  double hA[5];
  censDerivA(w.c[0][0], hA);
  for (int k = 0; k < 5; ++k) hA[k] = -hA[k];   // log Phi = -A
  return censJetAdd(rho, censJetCompose(w, hA));
}
// M4: -(log(Phi(a) - Phi(b)) - log(1 - Phi(b))); a series of NaN when the interval is empty
static inline CensJet4 censRho4M4(double cens, double dv, double lim, const CensJet4 &fS, const CensJet4 &ir) {
  const CensJet4 a = censArgJet(dv, fS, ir, cens), b = censArgJet(lim, fS, ir, cens);
  const double a0 = a.c[0][0], b0 = b.c[0][0];
  const bool upper = a0 + b0 > 0.0;   // the interval from the tail the two arguments are in: no difference near 1
  const double la = Rf_pnorm5(a0, 0.0, 1.0, upper ? 0 : 1, 1), lb = Rf_pnorm5(b0, 0.0, 1.0, upper ? 0 : 1, 1);
  const double logD = a0 > b0 ? (upper ? lb + censLog1mExp(la - lb) : la + censLog1mExp(lb - la)) : R_NaN;
  if (!R_FINITE(logD)) return censJetScale(censJetConst(1.0), R_NaN);   // (every coefficient NaN)
  double ha[5], hb[5], hA[5];
  censDerivPhiScaled(a0, logD, ha);
  censDerivPhiScaled(b0, logD, hb);
  const CensJet4 u = censJetAdd(censJetCompose(a, ha), censJetCompose(b, hb), -1.0);   // (D - D0) / D0
  const double hl[5] = {0.0, 1.0, -1.0, 2.0, -6.0};                                    // log(1 + u)
  censDerivA(-b0, hA);
  for (int k = 0; k < 5; ++k) hA[k] = (k % 2 ? 1.0 : -1.0) * hA[k];   // log Phi(-b) = -A(-b), chain sign (-1)^k
  return censJetAdd(censJetScale(censJetCompose(u, hl), -1.0), censJetCompose(b, hA));
}
static inline void censNormalPartials4(double cens, double limDv, double lim, double f, double r, double* out) {
  const int hasFin = (R_FINITE(lim) && !ISNA(lim));
  for (int k = 0; k < 5; ++k) out[k] = R_NaN;
  if (!(r > 0.0) || !R_FINITE(r) || !R_FINITE(f)) return;
  const CensJet4 rr = censJet4Var(r, 1);
  const double sr = sqrt(r), r2 = r * r;
  // 1/sqrt(r + dr) and the shifted prediction f + df
  const double hs[5] = {1.0 / sr, -0.5 / (sr * r), 0.75 / (sr * r2), -1.875 / (sr * r2 * r), 6.5625 / (sr * r2 * r2)};
  const CensJet4 ir = censJetCompose(rr, hs);
  const CensJet4 fS = censJetAdd(censJetConst(f), censJet4Var(0.0, 0));
  CensJet4 rho;
  if (cens == 0.0 && hasFin) {
    rho = censRho4M2(limDv, lim, r, fS, rr, ir);
  } else if (hasFin) {
    rho = censRho4M4(cens, limDv, lim, fS, ir);
  } else {                                // M3: -log Phi(cens (dv - f)/sd)
    const CensJet4 a = censArgJet(limDv, fS, ir, cens);
    double hA[5];
    censDerivA(a.c[0][0], hA);
    rho = censJetCompose(a, hA);
  }
  out[0] = 24.0 * rho.c[4][0];
  out[1] = 6.0 * rho.c[3][1];
  out[2] = 4.0 * rho.c[2][2];
  out[3] = 6.0 * rho.c[1][3];
  out[4] = 24.0 * rho.c[0][4];
}

// Partials of the SAME rho = -logLik-per-obs w.r.t. the observed value dv and the
// LIMIT, given rho_f (censNormalPartials' out[0]).  Needed when the transformed DV
// itself moves with a parameter -- an estimated transform-both-sides lambda, whose
// h(y; lambda) shifts dv and limit as well as f (#949).
//
// rho depends on (dv, lim, f) only through (dv - f) and (lim - f), so
// rho_dv + rho_lim = -rho_f; the dv half is closed form per method and the limit
// half is the remainder:
//   M2 (cens 0, finite lim): dv enters only the ordinary normal density
//   M3 (cens +/-1, no lim):  the whole density is Phi(cens (dv-f)/sd), so rho_dv = -rho_f
//   M4 (cens +/-1, finite lim): dv enters only the upper cumulative of Phi1 - Phi2
// An uncensored observation returns the plain normal rho_dv (and no limit term).
static inline void censNormalDvPartials(double cens, double limDv, double lim,
                                        double f, double r, double rhoF,
                                        double* rhoDv, double* rhoLim) {
  double dv = limDv;
  int hasFin = (R_FINITE(lim) && !ISNA(lim));
  double rd;
  if (cens == 0.0) {
    rd = (dv - f) / _safe_zero(r);
  } else if (!hasFin) {
    rd = -rhoF;
  } else {
    rd = censM4DvPartial(cens, dv, lim, f, r);
  }
  if (!R_FINITE(rd)) rd = 0.0;
  // With no finite LIMIT (M3, and an uncensored row) there is no limit term at all.
  // Taking it as -rhoF - rd instead would be 0 only while rhoF is finite: a
  // non-finite rhoF leaves rhoLim non-finite, and dlim is identically zero on
  // those rows, so the score picks up Inf*0 = NaN for the whole subject.
  double rl = hasFin ? (-rhoF - rd) : 0.0;
  if (!R_FINITE(rl)) rl = 0.0;
  *rhoDv = rd;
  *rhoLim = rl;
}
// Partials of the same rho w.r.t. the LIMIT, out[0..5] = rho_L, rho_fL, rho_rL, rho_ffL,
// rho_frL, rho_rrL (all 0 without a finite LIMIT).  Needed when the transformed LIMIT
// moves with a parameter other than as the DV does (an estimated lambda, #2043).
// Generated by tools/genCensLimPartials.R; do NOT hand-edit.
static inline void censNormalLimPartials(double cens, double limDv, double lim,
                                         double f, double r, double* out) {
  double dv = limDv;
  for (int i = 0; i < 6; i++) out[i] = 0.0;
  if (!R_FINITE(lim) || ISNA(lim)) return;   // M3 / uncensored: no LIMIT term
  if (cens == 0.0) {                       // M2
    double t[9] = {0.0};
    censAddLogPhi(lim, f, r, lim <= dv ? -1.0 : 1.0, 3, 1.0, t);   // (rho_L is minus the tail's rho_f)
    out[0] = -t[0]; out[1] = -t[2]; out[2] = -t[3]; out[3] = -t[5]; out[4] = -t[6]; out[5] = -t[7];
  } else {                                 // M4
    censM4LimPartials(cens, dv, lim, f, r, out);
  }
  (void)dv;
}

// Partials of the censored Student-t objective rho = -logLik-per-obs (doCensT1(), transformed scale) in the
// prediction f and the variance r, up to the third order, for M2/M3/M4: out[0..8] = rho_f, rho_r, rho_ff, rho_fr,
// rho_rr, rho_fff, rho_ffr, rho_frr, rho_rrr (censNormalPartials()'s layout).  nu is a constant.
//
// Formed by forward propagation of third-order jets in (f, r): z = c (a - f) / sqrt(r) is a jet, and the log
// probabilities are univariate (log T(z)) or bivariate (log(T(z1) - T(z2)), M4) functions of it whose z
// derivatives need only the density: d/dz log T = p / T, and p' / p = -(nu + 1) z / (nu + z^2).

// a jet: value, gradient, Hessian and third derivative tensor in (f, r)
struct CensJet {
  double v = 0.0, g[2] = {0.0, 0.0}, h[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  double t[2][2][2] = {{{0.0, 0.0}, {0.0, 0.0}}, {{0.0, 0.0}, {0.0, 0.0}}};
};

static inline CensJet censJetVar(double v, int i) {
  CensJet x;
  x.v = v;
  x.g[i] = 1.0;
  return x;
}

static inline CensJet censJetAxpy(double a, const CensJet &x, double b, const CensJet &y) {
  CensJet o;
  o.v = a * x.v + b * y.v;
  for (int i = 0; i < 2; ++i) {
    o.g[i] = a * x.g[i] + b * y.g[i];
    for (int j = 0; j < 2; ++j) {
      o.h[i][j] = a * x.h[i][j] + b * y.h[i][j];
      for (int k = 0; k < 2; ++k) o.t[i][j][k] = a * x.t[i][j][k] + b * y.t[i][j][k];
    }
  }
  return o;
}

static inline CensJet censJetMul(const CensJet &x, const CensJet &y) {
  CensJet o;
  o.v = x.v * y.v;
  for (int i = 0; i < 2; ++i) {
    o.g[i] = x.g[i] * y.v + x.v * y.g[i];
    for (int j = 0; j < 2; ++j) {
      o.h[i][j] = x.h[i][j] * y.v + x.g[i] * y.g[j] + x.g[j] * y.g[i] + x.v * y.h[i][j];
      for (int k = 0; k < 2; ++k) {
        o.t[i][j][k] = x.t[i][j][k] * y.v + x.v * y.t[i][j][k] +
          x.h[i][j] * y.g[k] + x.h[i][k] * y.g[j] + x.h[j][k] * y.g[i] +
          x.g[i] * y.h[j][k] + x.g[j] * y.h[i][k] + x.g[k] * y.h[i][j];
      }
    }
  }
  return o;
}

// phi(x) for a scalar function with derivatives d[0..3] at x.v (Faa di Bruno)
static inline CensJet censJetApply(const CensJet &x, const double *d) {
  CensJet o;
  o.v = d[0];
  for (int i = 0; i < 2; ++i) {
    o.g[i] = d[1] * x.g[i];
    for (int j = 0; j < 2; ++j) {
      o.h[i][j] = d[2] * x.g[i] * x.g[j] + d[1] * x.h[i][j];
      for (int k = 0; k < 2; ++k) {
        o.t[i][j][k] = d[3] * x.g[i] * x.g[j] * x.g[k] +
          d[2] * (x.h[i][j] * x.g[k] + x.h[i][k] * x.g[j] + x.h[j][k] * x.g[i]) + d[1] * x.t[i][j][k];
      }
    }
  }
  return o;
}

// G(x, y) with value G[0], gradient G[1..2] (x, y), Hessian G[3..5] (xx, xy, yy), third G[6..9] (xxx, xxy, xyy, yyy)
static inline CensJet censJetApply2(const CensJet &x, const CensJet &y, const double *G) {
  const CensJet *u[2] = {&x, &y};
  const double G2[2][2] = {{G[3], G[4]}, {G[4], G[5]}};
  double G3[2][2][2];
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b)
      for (int c = 0; c < 2; ++c) G3[a][b][c] = G[6 + a + b + c];
  CensJet o;
  o.v = G[0];
  for (int i = 0; i < 2; ++i) {
    for (int a = 0; a < 2; ++a) o.g[i] += G[1 + a] * u[a]->g[i];
    for (int j = 0; j < 2; ++j) {
      for (int a = 0; a < 2; ++a) {
        o.h[i][j] += G[1 + a] * u[a]->h[i][j];
        for (int b = 0; b < 2; ++b) o.h[i][j] += G2[a][b] * u[a]->g[i] * u[b]->g[j];
      }
      for (int k = 0; k < 2; ++k) {
        double s = 0.0;
        for (int a = 0; a < 2; ++a) {
          s += G[1 + a] * u[a]->t[i][j][k];
          for (int b = 0; b < 2; ++b) {
            s += G2[a][b] * (u[a]->h[i][j] * u[b]->g[k] + u[a]->h[i][k] * u[b]->g[j] + u[a]->h[j][k] * u[b]->g[i]);
            for (int c = 0; c < 2; ++c) s += G3[a][b][c] * u[a]->g[i] * u[b]->g[j] * u[c]->g[k];
          }
        }
        o.t[i][j][k] = s;
      }
    }
  }
  return o;
}

// d log p / dz and its derivative for the t density
static inline void censTScore(double z, double nu, double *s, double *s1) {
  const double q = nu + z * z;
  *s = -(nu + 1.0) * z / q;
  *s1 = -(nu + 1.0) * (nu - z * z) / (q * q);
}

// log T(z) and its z derivatives up to the third order
static inline void censTLogCdf(double z, double nu, double *d) {
  const double lT = R::pt(z, nu, 1, 1);
  const double hz = exp(R::dt(z, nu, 1) - lT);
  double s, s1;
  censTScore(z, nu, &s, &s1);
  d[0] = lT;
  d[1] = hz;
  d[2] = hz * (s - hz);
  d[3] = d[2] * (s - hz) + hz * (s1 - d[2]);
}

// log(T(z1) - T(z2)), z1 > z2, and its partials (censJetApply2's layout)
static inline void censTLogDiff(double z1, double z2, double nu, double *G) {
  const double lD = logspace_sub(R::pt(z1, nu, 1, 1), R::pt(z2, nu, 1, 1));
  const double u1 = exp(R::dt(z1, nu, 1) - lD), u2 = -exp(R::dt(z2, nu, 1) - lD);
  double s1, s1p, s2, s2p;
  censTScore(z1, nu, &s1, &s1p);
  censTScore(z2, nu, &s2, &s2p);
  const double g11 = u1 * (s1 - u1), g12 = -u1 * u2, g22 = u2 * (s2 - u2);
  G[0] = lD;
  G[1] = u1;
  G[2] = u2;
  G[3] = g11;
  G[4] = g12;
  G[5] = g22;
  G[6] = g11 * (s1 - u1) + u1 * (s1p - g11);
  G[7] = g12 * (s1 - 2.0 * u1);
  G[8] = g12 * (s2 - 2.0 * u2);
  G[9] = g22 * (s2 - u2) + u2 * (s2p - g22);
}

// c (a - f) / sqrt(r) as a jet in (f, r), given s = r^-1/2 as a jet
static inline CensJet censTZ(double c, double a, const CensJet &f, const CensJet &s) {
  CensJet e = censJetAxpy(-c, f, 0.0, f);
  e.v += c * a;
  return censJetMul(e, s);
}

static inline void censTPartials(double cens, double limDv, double lim, double f0, double r0, double nu,
                                 double *out) {
  const CensJet f = censJetVar(f0, 0), r = censJetVar(r0, 1);
  const double sd = sqrt(r0);
  const double dS[4] = {1.0 / sd, -0.5 / (sd * r0), 0.75 / (sd * r0 * r0), -1.875 / (sd * r0 * r0 * r0)};
  const CensJet s = censJetApply(r, dS);   // r^-1/2
  CensJet rho;
  if (isM2(cens, lim)) {
    // -ll + log P(other side of lim): the t log-density of the observation plus the tail
    const CensJet e = censTZ(1.0, limDv, f, s);   // (dv - f) / sd
    double dL[4];
    // -ll = (nu + 1) / 2 log(1 + e^2 / nu) + log(sd) (+ a constant)
    dL[0] = 0.5 * (nu + 1.0) * log1p(e.v * e.v / nu);
    dL[1] = (nu + 1.0) * e.v / (nu + e.v * e.v);
    dL[2] = (nu + 1.0) * (nu - e.v * e.v) / ((nu + e.v * e.v) * (nu + e.v * e.v));
    dL[3] = 2.0 * (nu + 1.0) * e.v * (e.v * e.v - 3.0 * nu) /
      ((nu + e.v * e.v) * (nu + e.v * e.v) * (nu + e.v * e.v));
    const double dLr[4] = {0.5 * log(r0), 0.5 / r0, -0.5 / (r0 * r0), 1.0 / (r0 * r0 * r0)};
    const CensJet w = censTZ(-m2Sign(limDv, lim), lim, f, s);   // T(w) = P(the other side)
    double dT[4];
    censTLogCdf(w.v, nu, dT);
    rho = censJetAxpy(1.0, censJetApply(e, dL), 1.0, censJetApply(r, dLr));
    rho = censJetAxpy(1.0, rho, 1.0, censJetApply(w, dT));
  } else if (hasFiniteLimit(lim)) {
    // M4: -(log(T(z1) - T(z2)) - log T(-z2))
    const CensJet z1 = censTZ(cens, limDv, f, s), z2 = censTZ(cens, lim, f, s);
    double G[10], dT[4];
    censTLogDiff(z1.v, z2.v, nu, G);
    const CensJet mz2 = censJetAxpy(-1.0, z2, 0.0, z2);
    censTLogCdf(mz2.v, nu, dT);
    rho = censJetAxpy(-1.0, censJetApply2(z1, z2, G), 1.0, censJetApply(mz2, dT));
  } else {
    // M3: -log T(z)
    const CensJet z = censTZ(cens, limDv, f, s);
    double dT[4];
    censTLogCdf(z.v, nu, dT);
    rho = censJetAxpy(-1.0, censJetApply(z, dT), 0.0, z);
  }
  out[0] = rho.g[0];
  out[1] = rho.g[1];
  out[2] = rho.h[0][0];
  out[3] = rho.h[0][1];
  out[4] = rho.h[1][1];
  out[5] = rho.t[0][0][0];
  out[6] = rho.t[0][0][1];
  out[7] = rho.t[0][1][1];
  out[8] = rho.t[1][1][1];
}

#undef hasFiniteLimit
#undef isM2
#undef m2Sign
#undef isM3orM4
#undef PHI
#undef _safe_zero
#undef _safe_sqrt

#undef censFlagM2
#undef censFlagM3
#undef censFlagM4

SEXP censEstGetFactor();

#endif // __CENSEST_H__
