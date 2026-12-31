#ifndef __CENSEST_H__
#define __CENSEST_H__

#define STRICT_R_HEADER
#include <stdio.h>
#include <stdarg.h>
#include <thread>
#include <chrono>
#include <R_ext/Rdynload.h>
#include <RcppArmadillo.h>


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

// log(1 - exp(-d)) for d >= 0
static inline double censLog1mExp(double d) {
  return d < M_LN2 ? log(-expm1(-d)) : log1p(-exp(-d));
}

// log|P(hi) - P(lo)| - log(1 - P(b)) for hi >= lo and b one of them, from the
// log lower/upper tails of the three points; taken in the tail the interval is
// in, so a probability near 1 does not cancel.
static inline double censLogInterval(bool upperTail, bool bIsLo,
                                     double loHi, double loLo, double upHi, double upLo) {
  if (upperTail) {
    return censLog1mExp(upLo - upHi) + (bIsLo ? 0.0 : upLo - upHi);
  }
  return loHi + censLog1mExp(loHi - loLo) - (bIsLo ? upLo : upHi);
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
      double sd = sqrt(r);
      double a = cens*(limDv - f)/sd, b = cens*(lim - f)/sd;
      double hi = a >= b ? a : b, lo = a >= b ? b : a;
      updateCensFlag(censFlagM4);
      return finite_log_prob(censLogInterval(hi + lo > 0, a >= b,
                                             R::pnorm5(hi, 0.0, 1.0, 1, 1), R::pnorm5(lo, 0.0, 1.0, 1, 1),
                                             R::pnorm5(hi, 0.0, 1.0, 0, 1), R::pnorm5(lo, 0.0, 1.0, 0, 1)));
    } else {
      // M3 method
      updateCensFlag(censFlagM3);
      return finite_log_prob(R::pnorm5(cens*(limDv-f)/sqrt(r), 0.0, 1.0, 1, 1));
    }
  }
  return ll;
}
// log(Phi(z)) and its first three derivatives in out[0..3].  Below -5 the
// inverse Mills ratio comes from its continued fraction, so nothing underflows
// or cancels however far in the tail z is.
static inline void censLogPhi(double z, double *out) {
  out[0] = Rf_pnorm5(z, 0.0, 1.0, 1, 1);
  if (z < -5.0) {
    // phi/Phi = u + d, d = 1/(u + e), e = 2/(u + g), g = 3/(u + 4/(u + ...))
    double u = -z, g = 0.0;
    for (int k = (z < -20.0 ? 20 : 80); k >= 3; k--) g = k/(u + g);
    double e = 2.0/(u + g), d = 1.0/(u + e);
    out[1] = u + d;
    out[2] = -out[1]*d;
    out[3] = 2.0*out[1]*d*(g - e)/((u + e)*(u + g));
  } else {
    double h = exp(-0.5*z*z - M_LN_SQRT_2PI - out[0]);
    out[1] = h;
    out[2] = -h*(z + h);
    out[3] = -out[2]*(z + h) - h*(1.0 + out[2]);
  }
}

// value and f, r, ff, fr, rr, fff, ffr, frr, rrr derivatives of a function of (f, r)
typedef struct {
  double v[10];
} censJet;

// z = s*(x - f)/sqrt(r)
static inline censJet censJetZ(double s, double x, double f, double r) {
  double q = s/sqrt(r), z = q*(x - f);
  return {{z, -q, -0.5*z/r, 0.0, 0.5*q/r, 0.75*z/(r*r),
           0.0, 0.0, -0.75*q/(r*r), -1.875*z/(r*r*r)}};
}

// g(z) for the derivatives g[0..3] of g at z
static inline censJet censJetOf(const double *g, const censJet &z) {
  const double *a = z.v;
  double g1 = g[1], g2 = g[2], g3 = g[3];
  return {{g[0], g1*a[1], g1*a[2],
           g2*a[1]*a[1] + g1*a[3], g2*a[1]*a[2] + g1*a[4], g2*a[2]*a[2] + g1*a[5],
           g3*a[1]*a[1]*a[1] + 3.0*g2*a[1]*a[3] + g1*a[6],
           g3*a[1]*a[1]*a[2] + g2*(a[3]*a[2] + 2.0*a[4]*a[1]) + g1*a[7],
           g3*a[1]*a[2]*a[2] + g2*(a[5]*a[1] + 2.0*a[4]*a[2]) + g1*a[8],
           g3*a[2]*a[2]*a[2] + 3.0*g2*a[2]*a[5] + g1*a[9]}};
}

static inline censJet censJetAdd(const censJet &a, double w, const censJet &b) {
  censJet o;
  for (int i = 0; i < 10; i++) o.v[i] = a.v[i] + w*b.v[i];
  return o;
}

// product, through second order
static inline censJet censJetMul(const censJet &x, const censJet &y) {
  const double *a = x.v, *b = y.v;
  return {{a[0]*b[0], a[1]*b[0] + a[0]*b[1], a[2]*b[0] + a[0]*b[2],
           a[3]*b[0] + 2.0*a[1]*b[1] + a[0]*b[3],
           a[4]*b[0] + a[1]*b[2] + a[2]*b[1] + a[0]*b[4],
           a[5]*b[0] + 2.0*a[2]*b[2] + a[0]*b[5], 0.0, 0.0, 0.0, 0.0}};
}

// The M4 case of censNormalJet(); zL: d/d(limit) of the scaled distance to the limit
static inline censJet censIntervalJet(double cens, double limDv, double lim,
                                      double f, double r, const censJet &zL,
                                      censJet *dLim) {
  double k[4];
  // side = 1: lower tails of a and b; side = -1: upper tails
  double za = cens*(limDv - f), zb = cens*(lim - f);
  double side = za + zb > 0 ? -1.0 : 1.0;
  bool aFar = (za >= zb) == (side < 0); // a is the smaller of the two tails
  censJet ja = censJetZ(side*cens, limDv, f, r), jb = censJetZ(side*cens, lim, f, r);
  double ga[4], gb[4];
  censLogPhi(ja.v[0], ga);
  censLogPhi(jb.v[0], gb);
  censJet la = censJetOf(ga, ja), lb = censJetOf(gb, jb);
  const censJet &big = aFar ? lb : la, &small = aFar ? la : lb;
  // log(1 - exp(l)), l = log(small tail) - log(big tail) <= 0
  censJet l = censJetAdd(small, -1.0, big);
  double w = 1.0/expm1(-l.v[0]);
  if (!R_FINITE(w)) w = 0.0;
  k[0] = censLog1mExp(-l.v[0]);
  k[1] = -w;
  k[2] = -w*(1.0 + w);
  k[3] = k[2]*(1.0 + 2.0*w);
  censJet ret = censJetOf(k, l);
  // the upper tail of b: cancels the big tail exactly when that is what it is
  bool cancels = side < 0 && aFar;
  censJet jt = {{0.0}};
  double gt[4] = {0.0, 0.0, 0.0, 0.0};
  if (!cancels) {
    jt = censJetZ(-cens, lim, f, r);
    censLogPhi(jt.v[0], gt);
    ret = censJetAdd(censJetAdd(ret, 1.0, big), -1.0, censJetOf(gt, jt));
  }
  if (dLim != NULL) {
    // d(l)/d(limit) = -/+ d(log tail of b), and the same of `big` and the upper tail of b
    double kd[4] = {k[1], k[2], k[3], 0.0};
    double bd[4] = {side*cens*gb[1], side*cens*gb[2], side*cens*gb[3], 0.0};
    censJet lbL = censJetMul(censJetOf(bd, jb), zL);
    *dLim = censJetMul(censJetOf(kd, l), lbL);
    if (aFar) {
      for (int i = 0; i < 10; i++) dLim->v[i] = -dLim->v[i];
    }
    if (!cancels) {
      if (aFar) *dLim = censJetAdd(*dLim, 1.0, lbL);
      double td[4] = {-cens*gt[1], -cens*gt[2], -cens*gt[3], 0.0};
      *dLim = censJetAdd(*dLim, -1.0, censJetMul(censJetOf(td, jt), zL));
    }
  }
  return ret;
}

// The log-likelihood of an M3/M4 row, or the correction of an M2 row, as a
// function of (f, r); dLim (may be NULL) takes d/d(limit) through second order.
//
//  M2:  -log(Phi(-z))
//  M3:   log(Phi(a))
//  M4:   log|Phi(a) - Phi(b)| - log(Phi(-b)), formed in the tail the interval is in
static inline censJet censNormalJet(double cens, double limDv, double lim,
                                    double f, double r, censJet *dLim) {
  double g[4];
  if (r <= 0) r = DBL_EPSILON;
  if (dLim != NULL) *dLim = {{0.0}};
  // d/d(limit) of s*(lim - f)/sqrt(r)
  double q = 1.0/sqrt(r);
  censJet zL = {{q, 0.0, -0.5*q/r, 0.0, 0.0, 0.75*q/(r*r), 0.0, 0.0, 0.0, 0.0}};
  if (isM2(cens, lim)) {
    double s = m2Sign(limDv, lim);
    censJet z = censJetZ(-s, lim, f, r);
    censLogPhi(z.v[0], g);
    if (dLim != NULL) {
      double g1[4] = {s*g[1], s*g[2], s*g[3], 0.0};
      *dLim = censJetMul(censJetOf(g1, z), zL);
    }
    for (int i = 0; i < 4; i++) g[i] = -g[i];
    return censJetOf(g, z);
  }
  if (!hasFiniteLimit(lim)) {
    censJet z = censJetZ(cens, limDv, f, r);
    censLogPhi(z.v[0], g);
    return censJetOf(g, z);
  }
  return censIntervalJet(cens, limDv, lim, f, r, zL, dLim);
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
  bool m2 = isM2(cens, lim);
  if (!m2 && !isM3orM4(cens)) return dll;
  censJet j = censNormalJet(cens, limDv, lim, f, r, NULL);
  // M2 adds to the density of the observation; M3/M4 replace it
  return (m2 ? dll : 0.0) + j.v[1]*df + j.v[2]*dr;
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
      double a = cens*(limDv - f)/sd, b = cens*(lim - f)/sd;
      double hi = a >= b ? a : b, lo = a >= b ? b : a;
      updateCensFlag(censFlagM4);
      return finite_log_prob(censLogInterval(hi + lo > 0, a >= b,
                                             R::pt(hi, nu, 1, 1), R::pt(lo, nu, 1, 1),
                                             R::pt(hi, nu, 0, 1), R::pt(lo, nu, 0, 1)));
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
      double z1 = cens*(limDv - f)/sd;
      double z2 = cens*(lim - f)/sd;
      double dz1 = dz(limDv, cens);
      double dz2 = dz(lim, cens);
      // difference of the tails the interval is in
      double t12 = (z1 + z2 > 0) ? R::pt(z2, nu, 0, 0) - R::pt(z1, nu, 0, 0) :
        R::pt(z1, nu, 1, 0) - R::pt(z2, nu, 1, 0);
      double upper2 = R::pt(z2, nu, 0, 0);
      double pdf1 = R::dt(z1, nu, 0);
      double pdf2 = R::dt(z2, nu, 0);
      return (pdf1*dz1 - pdf2*dz2)/_safe_zero(t12) +
        pdf2*dz2/_safe_zero(upper2);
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
// (order<3 fills only 0..4).  cens/limDv/lim/f/r follow doCensNormal1.
static inline void censNormalPartials(double cens, double limDv, double lim,
                                      double f, double r, int order, double* out) {
  int n = order < 3 ? 5 : 9;
  for (int i = 0; i < n; i++) out[i] = 0.0;
  bool m2 = isM2(cens, lim);
  if (m2 || isM3orM4(cens)) {
    censJet j = censNormalJet(cens, limDv, lim, f, r, NULL);
    for (int i = 0; i < n; i++) out[i] = -j.v[i + 1];
  }
  if (!isM3orM4(cens)) {
    // the density of the observation: 0.5*e^2/r + 0.5*log(r)
    double e = limDv - f, ir = 1.0/_safe_zero(r), z2 = e*e*ir;
    out[0] -= e*ir;
    out[1] += 0.5*ir*(1.0 - z2);
    out[2] += ir;
    out[3] += e*ir*ir;
    out[4] += ir*ir*(z2 - 0.5);
    if (order >= 3) {
      out[6] -= ir*ir;
      out[7] -= 2.0*e*ir*ir*ir;
      out[8] += ir*ir*ir*(1.0 - 3.0*z2);
    }
  }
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
    // dv enters only Phi(z1) of log|Phi(z1) - Phi(z2)|; form the difference in
    // the tail the interval is in and restore its sign
    double sd = _safe_sqrt(r);
    double z1 = cens * (dv - f) / sd;
    double z2 = cens * (lim - f) / sd;
    int lower = z1 + z2 > 0 ? 0 : 1;
    double ld = logspace_sub(Rf_pnorm5(z1, 0.0, 1.0, lower, 1),
                             Rf_pnorm5(z2, 0.0, 1.0, lower, 1));
    double sgn = (z1 >= z2) ? 1.0 : -1.0;
    // z1 is already standardized, so the log density is exact inline (no dnorm call)
    double ldn = -0.5 * z1 * z1 - M_LN_SQRT_2PI;
    rd = -sgn * cens * exp(ldn - ld) / sd;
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
static inline void censNormalLimPartials(double cens, double limDv, double lim,
                                         double f, double r, double* out) {
  for (int i = 0; i < 6; i++) out[i] = 0.0;
  if (!hasFiniteLimit(lim)) return;   // M3 / uncensored: no LIMIT term
  censJet d;
  censNormalJet(cens, limDv, lim, f, r, &d);
  for (int i = 0; i < 6; i++) out[i] = -d.v[i];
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
