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
// derivative of the Laplace log-determinant's seeds).  GENERATED by tools/genCensPartials.R; do NOT hand-edit.
static inline void censNormalPartials4(double cens, double limDv, double lim, double f, double r, double* out) {
  double dv = limDv;
  int hasFin = (R_FINITE(lim) && !ISNA(lim));
  if (cens == 0.0 && hasFin) {            // M2
    if (lim <= dv) {
      double rx_expr_1 = 1.414213562373095;
      double rx_expr_2 = sqrt(r);
      double rx_expr_3 = R_pow(r, 3.500000000000000);
      double rx_expr_4 = R_pow(r, 2.500000000000000);
      double rx_expr_6 = sqrt(M_PI);
      double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
      double rx_expr_cse_0 = ((r) * (r));
      double rx_expr_10 = (rx_expr_cse_0);
      double rx_expr_11 = (3.000000000000000 * rx_expr_1);
      double rx_expr_13 = (((M_PI) * (M_PI)));
      double rx_expr_15 = (0.500000000000000 * rx_expr_1);
      double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
      double rx_expr_16 = (rx_expr_cse_1);
      double rx_expr_19 = (rx_expr_16 * M_PI);
      double rx_expr_20 = (rx_expr_3 * rx_expr_6);
      double rx_expr_21 = (rx_expr_4 * rx_expr_7);
      double rx_expr_22 = (rx_expr_4 * rx_expr_6);
      double rx_expr_32 = (rx_expr_15 * (((-f) + lim)));
      double rx_expr_cse_3 = ((((-f) + lim)) * (((-f) + lim)));
      double rx_expr_33 = (rx_expr_cse_3);
      double rx_expr_37 = (rx_expr_32 / _safe_zero(rx_expr_2));
      double rx_expr_38 = (-0.500000000000000 * rx_expr_33);
      double rx_expr_39 = (-1.500000000000000 * rx_expr_33);
      double rx_expr_40 = exp(((-rx_expr_33) / _safe_zero(r)));
      double rx_expr_41 = (rx_expr_38 / _safe_zero(r));
      double rx_expr_42 = (rx_expr_39 / _safe_zero(r));
      double rx_expr_43 = exp(((-2.000000000000000 * rx_expr_33) / _safe_zero(r)));
      double rx_expr_cse_7 = (rx_expr_cse_3 * (((-f) + lim)));
      double rx_expr_44 = (rx_expr_cse_7);
      double rx_expr_45 = erf(rx_expr_37);
      double rx_expr_46 = (2.0*Rf_pnorm5((-M_SQRT2)*(rx_expr_37), 0.0, 1.0, 1, 0));
      double rx_expr_47 = exp(rx_expr_41);
      double rx_expr_48 = exp(rx_expr_42);
      double rx_expr_50 = (rx_expr_11 * rx_expr_47);
      double rx_expr_54 = (rx_expr_20 * (rx_expr_46));
      double rx_expr_55 = (rx_expr_22 * (rx_expr_46));
      double rx_expr_cse_6 = ((rx_expr_46) * (rx_expr_46));
      double rx_expr_cse_9 = (rx_expr_cse_6 * (rx_expr_46));
      double rx_expr_cse_10 = (rx_expr_19 * (rx_expr_cse_6));
      double rx_expr_cse_15 = (rx_expr_cse_9 * (rx_expr_46));
      double rx_expr_cse_16 = (rx_expr_21 * (rx_expr_cse_9));
      out[0] = (((((((-24.000000000000000 * rx_expr_43) / _safe_zero((((rx_expr_10 * rx_expr_13) * (rx_expr_cse_15)))))
          + ((8.000000000000000 * rx_expr_40) / _safe_zero((((rx_expr_10 * M_PI) * (rx_expr_cse_6)))))) -
          (((14.000000000000000 * rx_expr_40) * rx_expr_33) / _safe_zero((rx_expr_cse_10)))) + (((rx_expr_1 *
          rx_expr_47) * rx_expr_44) / _safe_zero((rx_expr_54)))) + ((((24.000000000000000 * rx_expr_1) * rx_expr_48) *
          (((-f) + lim))) / _safe_zero((rx_expr_cse_16)))) - ((rx_expr_50 * (((-f) + lim))) /
          _safe_zero((rx_expr_55))));
      double rx_expr_5 = R_pow(r, 4.500000000000000);
      double rx_expr_14 = (1.500000000000000 * rx_expr_1);
      double rx_expr_23 = (rx_expr_5 * rx_expr_6);
      double rx_expr_24 = (rx_expr_3 * rx_expr_7);
      double rx_expr_cse_2 = (rx_expr_cse_1 * (r));
      double rx_expr_26 = (rx_expr_cse_2);
      double rx_expr_30 = (rx_expr_26 * M_PI);
      double rx_expr_cse_8 = (rx_expr_cse_7 * (((-f) + lim)));
      double rx_expr_49 = (rx_expr_cse_8);
      double rx_expr_56 = (rx_expr_23 * (rx_expr_46));
      double rx_expr_cse_11 = (rx_expr_30 * (rx_expr_cse_6));
      double rx_expr_cse_17 = (rx_expr_24 * (rx_expr_cse_9));
      out[1] = ((((((((((-6.000000000000000 * rx_expr_1) * rx_expr_48) / _safe_zero((rx_expr_cse_16))) + ((rx_expr_14 *
          rx_expr_47) / _safe_zero((rx_expr_55)))) - (((7.000000000000000 * rx_expr_40) * rx_expr_44) /
          _safe_zero((rx_expr_cse_11)))) - (((12.000000000000000 * rx_expr_43) * (((-f) + lim))) /
          _safe_zero((((rx_expr_16 * rx_expr_13) * (rx_expr_cse_15)))))) + (((13.000000000000000 * rx_expr_40) * (((-f)
          + lim))) / _safe_zero((rx_expr_cse_10)))) + ((((0.500000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_49) /
          _safe_zero((rx_expr_56)))) + ((((12.000000000000000 * rx_expr_1) * rx_expr_48) * rx_expr_33) /
          _safe_zero((rx_expr_cse_17)))) - ((rx_expr_50 * rx_expr_33) / _safe_zero((rx_expr_54))));
      double rx_expr_8 = R_pow(r, 5.500000000000000);
      double rx_expr_12 = (6.000000000000000 * rx_expr_1);
      double rx_expr_25 = (rx_expr_5 * rx_expr_7);
      double rx_expr_27 = (rx_expr_8 * rx_expr_6);
      double rx_expr_cse_4 = (rx_expr_cse_2 * (r));
      double rx_expr_31 = (rx_expr_cse_4);
      double rx_expr_34 = (rx_expr_31 * M_PI);
      double rx_expr_51 = (rx_expr_12 * rx_expr_48);
      double rx_expr_cse_14 = (rx_expr_cse_8 * (((-f) + lim)));
      double rx_expr_57 = (rx_expr_cse_14);
      double rx_expr_58 = (rx_expr_27 * (rx_expr_46));
      double rx_expr_cse_12 = (rx_expr_34 * (rx_expr_cse_6));
      double rx_expr_cse_18 = (rx_expr_25 * (rx_expr_cse_9));
      out[2] = (((((((((((-4.000000000000000 * rx_expr_40) / _safe_zero((rx_expr_cse_10))) - (((3.500000000000000 *
          rx_expr_40) * rx_expr_49) / _safe_zero((rx_expr_cse_12)))) - (((6.000000000000000 * rx_expr_43) * rx_expr_33)
          / _safe_zero((((rx_expr_26 * rx_expr_13) * (rx_expr_cse_15)))))) + (((12.500000000000000 * rx_expr_40) *
          rx_expr_33) / _safe_zero((rx_expr_cse_11)))) + ((((0.250000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_57)
          / _safe_zero((rx_expr_58)))) + ((rx_expr_51 * rx_expr_44) / _safe_zero((rx_expr_cse_18)))) -
          ((((2.500000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_44) / _safe_zero((rx_expr_56)))) -
          ((((7.000000000000000 * rx_expr_1) * rx_expr_48) * (((-f) + lim))) / _safe_zero((rx_expr_cse_17)))) +
          ((((3.750000000000000 * rx_expr_1) * rx_expr_47) * (((-f) + lim))) / _safe_zero((rx_expr_54)))) +
          (2.000000000000000 * R_pow(r, -3.000000000000000)));
      double rx_expr_0 = (dv - f);
      double rx_expr_9 = R_pow(r, 6.500000000000000);
      double rx_expr_17 = (1.875000000000000 * rx_expr_1);
      double rx_expr_28 = (rx_expr_9 * rx_expr_6);
      double rx_expr_29 = (rx_expr_8 * rx_expr_7);
      double rx_expr_cse_5 = (rx_expr_cse_4 * (r));
      double rx_expr_35 = (rx_expr_cse_5);
      double rx_expr_36 = (rx_expr_35 * M_PI);
      double rx_expr_52 = (rx_expr_17 * rx_expr_47);
      double rx_expr_59 = (rx_expr_28 * (rx_expr_46));
      double rx_expr_cse_20 = (rx_expr_cse_14 * (((-f) + lim)));
      double rx_expr_60 = (rx_expr_cse_20);
      double rx_expr_cse_13 = (rx_expr_36 * (rx_expr_cse_6));
      double rx_expr_cse_19 = (rx_expr_29 * (rx_expr_cse_9));
      out[3] = ((((((((((((6.000000000000000 * (rx_expr_0)) / _safe_zero(rx_expr_26)) - (rx_expr_52 /
          _safe_zero((rx_expr_54)))) - (((1.750000000000000 * rx_expr_40) * rx_expr_57) /
          _safe_zero((rx_expr_cse_13)))) - (((3.000000000000000 * rx_expr_43) * rx_expr_44) / _safe_zero((((rx_expr_31
          * rx_expr_13) * (rx_expr_cse_15)))))) + (((10.000000000000000 * rx_expr_40) * rx_expr_44) /
          _safe_zero((rx_expr_cse_12)))) - (((8.250000000000000 * rx_expr_40) * (((-f) + lim))) /
          _safe_zero((rx_expr_cse_11)))) + ((((0.125000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_60) /
          _safe_zero((rx_expr_59)))) + (((rx_expr_11 * rx_expr_48) * rx_expr_49) / _safe_zero((rx_expr_cse_19)))) -
          ((rx_expr_52 * rx_expr_49) / _safe_zero((rx_expr_58)))) - ((rx_expr_51 * rx_expr_33) /
          _safe_zero((rx_expr_cse_18)))) + ((((5.625000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_33) /
          _safe_zero((rx_expr_56))));
      double rx_expr_18 = (6.562500000000000 * rx_expr_1);
      double rx_expr_53 = (rx_expr_18 * rx_expr_47);
      out[4] = (((((((((((((12.000000000000000 * (((rx_expr_0) * (rx_expr_0)))) / _safe_zero(rx_expr_31)) -
          (((0.875000000000000 * rx_expr_40) * rx_expr_60) / _safe_zero((((((rx_expr_cse_5 * (r))) * M_PI) *
          (rx_expr_cse_6)))))) - (((1.500000000000000 * rx_expr_43) * rx_expr_49) / _safe_zero((((rx_expr_35 *
          rx_expr_13) * (rx_expr_cse_15)))))) + (((7.250000000000000 * rx_expr_40) * rx_expr_49) /
          _safe_zero((rx_expr_cse_13)))) - (((10.875000000000000 * rx_expr_40) * rx_expr_33) /
          _safe_zero((rx_expr_cse_12)))) + ((((0.062500000000000 * rx_expr_1) * rx_expr_47) * ((rx_expr_cse_20 * (((-f)
          + lim))))) / _safe_zero((((R_pow(r, 7.500000000000000) * rx_expr_6) * (rx_expr_46)))))) + (((rx_expr_14 *
          rx_expr_48) * rx_expr_57) / _safe_zero((((rx_expr_9 * rx_expr_7) * (rx_expr_cse_9)))))) -
          ((((1.312500000000000 * rx_expr_1) * rx_expr_47) * rx_expr_57) / _safe_zero((rx_expr_59)))) -
          ((((4.500000000000000 * rx_expr_1) * rx_expr_48) * rx_expr_44) / _safe_zero((rx_expr_cse_19)))) +
          ((rx_expr_53 * rx_expr_44) / _safe_zero((rx_expr_58)))) - ((rx_expr_53 * (((-f) + lim))) /
          _safe_zero((rx_expr_56)))) - (3.000000000000000 * R_pow(r, -4.000000000000000)));
    } else {
      double rx_expr_1 = 1.414213562373095;
      double rx_expr_2 = sqrt(r);
      double rx_expr_3 = R_pow(r, 3.500000000000000);
      double rx_expr_4 = R_pow(r, 2.500000000000000);
      double rx_expr_6 = sqrt(M_PI);
      double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
      double rx_expr_cse_0 = ((r) * (r));
      double rx_expr_10 = (rx_expr_cse_0);
      double rx_expr_11 = (3.000000000000000 * rx_expr_1);
      double rx_expr_13 = (((M_PI) * (M_PI)));
      double rx_expr_15 = (0.500000000000000 * rx_expr_1);
      double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
      double rx_expr_16 = (rx_expr_cse_1);
      double rx_expr_19 = (rx_expr_16 * M_PI);
      double rx_expr_20 = (rx_expr_3 * rx_expr_6);
      double rx_expr_21 = (rx_expr_4 * rx_expr_7);
      double rx_expr_22 = (rx_expr_4 * rx_expr_6);
      double rx_expr_32 = (rx_expr_15 * (((-f) + lim)));
      double rx_expr_cse_3 = ((((-f) + lim)) * (((-f) + lim)));
      double rx_expr_33 = (rx_expr_cse_3);
      double rx_expr_37 = (rx_expr_32 / _safe_zero(rx_expr_2));
      double rx_expr_38 = (-0.500000000000000 * rx_expr_33);
      double rx_expr_39 = (-1.500000000000000 * rx_expr_33);
      double rx_expr_40 = exp(((-rx_expr_33) / _safe_zero(r)));
      double rx_expr_41 = (rx_expr_38 / _safe_zero(r));
      double rx_expr_42 = (rx_expr_39 / _safe_zero(r));
      double rx_expr_43 = exp(((-2.000000000000000 * rx_expr_33) / _safe_zero(r)));
      double rx_expr_cse_7 = (rx_expr_cse_3 * (((-f) + lim)));
      double rx_expr_44 = (rx_expr_cse_7);
      double rx_expr_45 = erf(rx_expr_37);
      double rx_expr_46 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_37), 0.0, 1.0, 1, 0));
      double rx_expr_47 = exp(rx_expr_41);
      double rx_expr_48 = exp(rx_expr_42);
      double rx_expr_50 = (rx_expr_11 * rx_expr_47);
      double rx_expr_54 = (rx_expr_20 * (rx_expr_46));
      double rx_expr_55 = (rx_expr_22 * (rx_expr_46));
      double rx_expr_cse_6 = ((rx_expr_46) * (rx_expr_46));
      double rx_expr_cse_9 = (rx_expr_cse_6 * (rx_expr_46));
      double rx_expr_cse_10 = (rx_expr_19 * (rx_expr_cse_6));
      double rx_expr_cse_15 = (rx_expr_cse_9 * (rx_expr_46));
      double rx_expr_cse_16 = (rx_expr_21 * (rx_expr_cse_9));
      out[0] = (((((((-24.000000000000000 * rx_expr_43) / _safe_zero((((rx_expr_10 * rx_expr_13) * (rx_expr_cse_15)))))
          + ((8.000000000000000 * rx_expr_40) / _safe_zero((((rx_expr_10 * M_PI) * (rx_expr_cse_6)))))) -
          (((14.000000000000000 * rx_expr_40) * rx_expr_33) / _safe_zero((rx_expr_cse_10)))) - (((rx_expr_1 *
          rx_expr_47) * rx_expr_44) / _safe_zero((rx_expr_54)))) - ((((24.000000000000000 * rx_expr_1) * rx_expr_48) *
          (((-f) + lim))) / _safe_zero((rx_expr_cse_16)))) + ((rx_expr_50 * (((-f) + lim))) /
          _safe_zero((rx_expr_55))));
      double rx_expr_5 = R_pow(r, 4.500000000000000);
      double rx_expr_12 = (6.000000000000000 * rx_expr_1);
      double rx_expr_14 = (1.500000000000000 * rx_expr_1);
      double rx_expr_23 = (rx_expr_5 * rx_expr_6);
      double rx_expr_24 = (rx_expr_3 * rx_expr_7);
      double rx_expr_cse_2 = (rx_expr_cse_1 * (r));
      double rx_expr_26 = (rx_expr_cse_2);
      double rx_expr_30 = (rx_expr_26 * M_PI);
      double rx_expr_cse_8 = (rx_expr_cse_7 * (((-f) + lim)));
      double rx_expr_49 = (rx_expr_cse_8);
      double rx_expr_51 = (rx_expr_12 * rx_expr_48);
      double rx_expr_56 = (rx_expr_23 * (rx_expr_46));
      double rx_expr_cse_11 = (rx_expr_30 * (rx_expr_cse_6));
      double rx_expr_cse_17 = (rx_expr_24 * (rx_expr_cse_9));
      out[1] = ((((((((rx_expr_51 / _safe_zero((rx_expr_cse_16))) - ((rx_expr_14 * rx_expr_47) /
          _safe_zero((rx_expr_55)))) - (((7.000000000000000 * rx_expr_40) * rx_expr_44) /
          _safe_zero((rx_expr_cse_11)))) - (((12.000000000000000 * rx_expr_43) * (((-f) + lim))) /
          _safe_zero((((rx_expr_16 * rx_expr_13) * (rx_expr_cse_15)))))) + (((13.000000000000000 * rx_expr_40) * (((-f)
          + lim))) / _safe_zero((rx_expr_cse_10)))) - ((((0.500000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_49) /
          _safe_zero((rx_expr_56)))) - ((((12.000000000000000 * rx_expr_1) * rx_expr_48) * rx_expr_33) /
          _safe_zero((rx_expr_cse_17)))) + ((rx_expr_50 * rx_expr_33) / _safe_zero((rx_expr_54))));
      double rx_expr_8 = R_pow(r, 5.500000000000000);
      double rx_expr_25 = (rx_expr_5 * rx_expr_7);
      double rx_expr_27 = (rx_expr_8 * rx_expr_6);
      double rx_expr_cse_4 = (rx_expr_cse_2 * (r));
      double rx_expr_31 = (rx_expr_cse_4);
      double rx_expr_34 = (rx_expr_31 * M_PI);
      double rx_expr_cse_14 = (rx_expr_cse_8 * (((-f) + lim)));
      double rx_expr_57 = (rx_expr_cse_14);
      double rx_expr_58 = (rx_expr_27 * (rx_expr_46));
      double rx_expr_cse_12 = (rx_expr_34 * (rx_expr_cse_6));
      double rx_expr_cse_18 = (rx_expr_25 * (rx_expr_cse_9));
      out[2] = (((((((((((-4.000000000000000 * rx_expr_40) / _safe_zero((rx_expr_cse_10))) - (((3.500000000000000 *
          rx_expr_40) * rx_expr_49) / _safe_zero((rx_expr_cse_12)))) - (((6.000000000000000 * rx_expr_43) * rx_expr_33)
          / _safe_zero((((rx_expr_26 * rx_expr_13) * (rx_expr_cse_15)))))) + (((12.500000000000000 * rx_expr_40) *
          rx_expr_33) / _safe_zero((rx_expr_cse_11)))) - ((((0.250000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_57)
          / _safe_zero((rx_expr_58)))) - ((rx_expr_51 * rx_expr_44) / _safe_zero((rx_expr_cse_18)))) +
          ((((2.500000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_44) / _safe_zero((rx_expr_56)))) +
          ((((7.000000000000000 * rx_expr_1) * rx_expr_48) * (((-f) + lim))) / _safe_zero((rx_expr_cse_17)))) -
          ((((3.750000000000000 * rx_expr_1) * rx_expr_47) * (((-f) + lim))) / _safe_zero((rx_expr_54)))) +
          (2.000000000000000 * R_pow(r, -3.000000000000000)));
      double rx_expr_0 = (dv - f);
      double rx_expr_9 = R_pow(r, 6.500000000000000);
      double rx_expr_17 = (1.875000000000000 * rx_expr_1);
      double rx_expr_28 = (rx_expr_9 * rx_expr_6);
      double rx_expr_29 = (rx_expr_8 * rx_expr_7);
      double rx_expr_cse_5 = (rx_expr_cse_4 * (r));
      double rx_expr_35 = (rx_expr_cse_5);
      double rx_expr_36 = (rx_expr_35 * M_PI);
      double rx_expr_52 = (rx_expr_17 * rx_expr_47);
      double rx_expr_59 = (rx_expr_28 * (rx_expr_46));
      double rx_expr_cse_20 = (rx_expr_cse_14 * (((-f) + lim)));
      double rx_expr_60 = (rx_expr_cse_20);
      double rx_expr_cse_13 = (rx_expr_36 * (rx_expr_cse_6));
      double rx_expr_cse_19 = (rx_expr_29 * (rx_expr_cse_9));
      out[3] = ((((((((((((6.000000000000000 * (rx_expr_0)) / _safe_zero(rx_expr_26)) + (rx_expr_52 /
          _safe_zero((rx_expr_54)))) - (((1.750000000000000 * rx_expr_40) * rx_expr_57) /
          _safe_zero((rx_expr_cse_13)))) - (((3.000000000000000 * rx_expr_43) * rx_expr_44) / _safe_zero((((rx_expr_31
          * rx_expr_13) * (rx_expr_cse_15)))))) + (((10.000000000000000 * rx_expr_40) * rx_expr_44) /
          _safe_zero((rx_expr_cse_12)))) - (((8.250000000000000 * rx_expr_40) * (((-f) + lim))) /
          _safe_zero((rx_expr_cse_11)))) - ((((0.125000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_60) /
          _safe_zero((rx_expr_59)))) - (((rx_expr_11 * rx_expr_48) * rx_expr_49) / _safe_zero((rx_expr_cse_19)))) +
          ((rx_expr_52 * rx_expr_49) / _safe_zero((rx_expr_58)))) + ((rx_expr_51 * rx_expr_33) /
          _safe_zero((rx_expr_cse_18)))) - ((((5.625000000000000 * rx_expr_1) * rx_expr_47) * rx_expr_33) /
          _safe_zero((rx_expr_56))));
      double rx_expr_18 = (6.562500000000000 * rx_expr_1);
      double rx_expr_53 = (rx_expr_18 * rx_expr_47);
      out[4] = (((((((((((((12.000000000000000 * (((rx_expr_0) * (rx_expr_0)))) / _safe_zero(rx_expr_31)) -
          (((0.875000000000000 * rx_expr_40) * rx_expr_60) / _safe_zero((((((rx_expr_cse_5 * (r))) * M_PI) *
          (rx_expr_cse_6)))))) - (((1.500000000000000 * rx_expr_43) * rx_expr_49) / _safe_zero((((rx_expr_35 *
          rx_expr_13) * (rx_expr_cse_15)))))) + (((7.250000000000000 * rx_expr_40) * rx_expr_49) /
          _safe_zero((rx_expr_cse_13)))) - (((10.875000000000000 * rx_expr_40) * rx_expr_33) /
          _safe_zero((rx_expr_cse_12)))) - ((((0.062500000000000 * rx_expr_1) * rx_expr_47) * ((rx_expr_cse_20 * (((-f)
          + lim))))) / _safe_zero((((R_pow(r, 7.500000000000000) * rx_expr_6) * (rx_expr_46)))))) - (((rx_expr_14 *
          rx_expr_48) * rx_expr_57) / _safe_zero((((rx_expr_9 * rx_expr_7) * (rx_expr_cse_9)))))) +
          ((((1.312500000000000 * rx_expr_1) * rx_expr_47) * rx_expr_57) / _safe_zero((rx_expr_59)))) +
          ((((4.500000000000000 * rx_expr_1) * rx_expr_48) * rx_expr_44) / _safe_zero((rx_expr_cse_19)))) -
          ((rx_expr_53 * rx_expr_44) / _safe_zero((rx_expr_58)))) + ((rx_expr_53 * (((-f) + lim))) /
          _safe_zero((rx_expr_56)))) - (3.000000000000000 * R_pow(r, -4.000000000000000)));
    }
  } else if (hasFin) {                    // M4
    double rx_expr_0 = (dv - f);
    double rx_expr_1 = 1.414213562373095;
    double rx_expr_2 = sqrt(r);
    double rx_expr_3 = R_pow(r, 1.500000000000000);
    double rx_expr_4 = R_pow(r, 3.500000000000000);
    double rx_expr_5 = R_pow(r, 2.500000000000000);
    double rx_expr_7 = sqrt(M_PI);
    double rx_expr_8 = R_pow(M_PI, 1.500000000000000);
    double rx_expr_cse_0 = ((r) * (r));
    double rx_expr_12 = (rx_expr_cse_0);
    double rx_expr_13 = (0.500000000000000 * rx_expr_1);
    double rx_expr_14 = (1.500000000000000 * rx_expr_1);
    double rx_expr_15 = (((M_PI) * (M_PI)));
    double rx_expr_19 = (0.500000000000000 * rx_expr_1);
    double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
    double rx_expr_20 = (rx_expr_cse_1);
    double rx_expr_cse_2 = ((cens) * (cens));
    double rx_expr_28 = (rx_expr_cse_2);
    double rx_expr_32 = (rx_expr_2 * rx_expr_7);
    double rx_expr_33 = (rx_expr_3 * rx_expr_7);
    double rx_expr_34 = (rx_expr_4 * rx_expr_7);
    double rx_expr_35 = (rx_expr_5 * rx_expr_7);
    double rx_expr_36 = (rx_expr_20 * M_PI);
    double rx_expr_37 = (rx_expr_5 * rx_expr_8);
    double rx_expr_46 = (rx_expr_19 * cens);
    double rx_expr_48 = (rx_expr_19 * (rx_expr_0));
    double rx_expr_51 = (-0.500000000000000 * rx_expr_28);
    double rx_expr_cse_6 = (rx_expr_cse_2 * (cens));
    double rx_expr_52 = (rx_expr_cse_6);
    double rx_expr_53 = (-1.500000000000000 * rx_expr_28);
    double rx_expr_cse_4 = ((((-f) + lim)) * (((-f) + lim)));
    double rx_expr_54 = (rx_expr_cse_4);
    double rx_expr_56 = (rx_expr_48 * cens);
    double rx_expr_59 = (rx_expr_46 * (((-f) + lim)));
    double rx_expr_cse_16 = (rx_expr_cse_6 * (cens));
    double rx_expr_62 = (rx_expr_cse_16);
    double rx_expr_63 = (rx_expr_56 / _safe_zero(rx_expr_2));
    double rx_expr_cse_15 = (rx_expr_cse_4 * (((-f) + lim)));
    double rx_expr_64 = (rx_expr_cse_15);
    double rx_expr_65 = (rx_expr_59 / _safe_zero(rx_expr_2));
    double rx_expr_cse_18 = (rx_expr_cse_16 * (cens));
    double rx_expr_66 = (rx_expr_cse_18);
    double rx_expr_68 = erf(rx_expr_63);
    double rx_expr_69 = erf(rx_expr_65);
    double rx_expr_70 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_63), 0.0, 1.0, 1, 0));
    double rx_expr_72 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_65), 0.0, 1.0, 1, 0));
    double rx_expr_cse_29 = (rx_expr_cse_18 * (cens));
    double rx_expr_73 = (rx_expr_cse_29);
    double rx_expr_76 = (rx_expr_51 * rx_expr_54);
    double rx_expr_77 = (0.500000000000000 * (rx_expr_70));
    double rx_expr_78 = (rx_expr_53 * rx_expr_54);
    double rx_expr_80 = exp((((-rx_expr_28) * rx_expr_54) / _safe_zero(r)));
    double rx_expr_81 = (rx_expr_76 / _safe_zero(r));
    double rx_expr_82 = (0.500000000000000 * (rx_expr_72));
    double rx_expr_83 = (rx_expr_78 / _safe_zero(r));
    double rx_expr_85 = exp((((-2.000000000000000 * rx_expr_28) * rx_expr_54) / _safe_zero(r)));
    double rx_expr_86 = ((rx_expr_cse_29 * (cens)));
    double rx_expr_87 = (1.000000000000000 - rx_expr_82);
    double rx_expr_88 = exp(rx_expr_81);
    double rx_expr_89 = exp(rx_expr_83);
    double rx_expr_100 = (rx_expr_13 * rx_expr_88);
    double rx_expr_101 = (rx_expr_14 * rx_expr_88);
    double rx_expr_119 = (rx_expr_34 * (rx_expr_87));
    double rx_expr_120 = (rx_expr_35 * (rx_expr_87));
    double rx_expr_127 = (rx_expr_100 * cens);
    double rx_expr_151 = (rx_expr_100 * rx_expr_52);
    double rx_expr_152 = (rx_expr_127 / _safe_zero((rx_expr_32)));
    double rx_expr_170 = (rx_expr_151 * (((-f) + lim)));
    double rx_expr_177 = (rx_expr_101 * rx_expr_66);
    double rx_expr_178 = (rx_expr_100 * rx_expr_66);
    double rx_expr_189 = (rx_expr_177 * (((-f) + lim)));
    double rx_expr_198 = (rx_expr_170 / _safe_zero((rx_expr_33)));
    double rx_expr_199 = (rx_expr_100 * rx_expr_86);
    double rx_expr_232 = (rx_expr_199 * rx_expr_64);
    double rx_expr_cse_7 = (rx_expr_178 * rx_expr_54);
    double rx_expr_cse_12 = ((rx_expr_0) * (rx_expr_0));
    double rx_expr_cse_14 = ((rx_expr_87) * (rx_expr_87));
    double rx_expr_cse_17 = (-0.500000000000000 * (rx_expr_cse_12));
    double rx_expr_cse_19 = (rx_expr_cse_12 * (rx_expr_0));
    double rx_expr_cse_20 = (rx_expr_cse_7 / _safe_zero((rx_expr_35)));
    double rx_expr_cse_24 = (rx_expr_cse_14 * (rx_expr_87));
    double rx_expr_cse_25 = (rx_expr_36 * (rx_expr_cse_14));
    double rx_expr_cse_30 = (rx_expr_cse_17 * rx_expr_28);
    double rx_expr_cse_32 = (rx_expr_cse_30 / _safe_zero(r));
    double rx_expr_cse_34 = exp(rx_expr_cse_32);
    double rx_expr_cse_35 = (rx_expr_cse_24 * (rx_expr_87));
    double rx_expr_cse_36 = (rx_expr_37 * (rx_expr_cse_24));
    double rx_expr_cse_42 = (rx_expr_13 * rx_expr_cse_34);
    double rx_expr_cse_43 = ((((-0.500000000000000 * (rx_expr_72)) + rx_expr_77)) * (((-0.500000000000000 *
        (rx_expr_72)) + rx_expr_77)));
    double rx_expr_cse_44 = (rx_expr_14 * rx_expr_cse_34);
    double rx_expr_cse_53 = (rx_expr_cse_42 * cens);
    double rx_expr_cse_57 = (rx_expr_cse_42 * rx_expr_52);
    double rx_expr_cse_58 = (rx_expr_cse_42 * (rx_expr_0));
    double rx_expr_cse_66 = (rx_expr_cse_53 / _safe_zero((rx_expr_32)));
    double rx_expr_cse_69 = (rx_expr_cse_58 * rx_expr_52);
    double rx_expr_cse_71 = (rx_expr_cse_57 / _safe_zero((rx_expr_33)));
    double rx_expr_cse_75 = (rx_expr_152 - rx_expr_cse_66);
    double rx_expr_cse_80 = (rx_expr_cse_43 * (((-0.500000000000000 * (rx_expr_72)) + rx_expr_77)));
    double rx_expr_cse_81 = (rx_expr_cse_69 / _safe_zero((rx_expr_33)));
    double rx_expr_cse_92 = (rx_expr_198 - rx_expr_cse_81);
    double rx_expr_cse_101 = (rx_expr_cse_80 * (((-0.500000000000000 * (rx_expr_72)) + rx_expr_77)));
    double rx_expr_cse_cse_0 = (rx_expr_cse_42 * (rx_expr_cse_12));
    double rx_expr_cse_cse_8 = ((rx_expr_cse_75) * (rx_expr_cse_75));
    double rx_expr_cse_cse_10 = (rx_expr_cse_cse_0 * rx_expr_66);
    double rx_expr_cse_cse_18 = (rx_expr_cse_cse_8 * (rx_expr_cse_75));
    double rx_expr_cse_cse_20 = (rx_expr_cse_cse_10 / _safe_zero((rx_expr_35)));
    out[0] = (-(((((((((((((-6.000000000000000 * ((rx_expr_cse_cse_18 * (rx_expr_cse_75)))) /
        _safe_zero((rx_expr_cse_101))) - ((3.000000000000000 * (((rx_expr_cse_92) * (rx_expr_cse_92)))) /
        _safe_zero((rx_expr_cse_43)))) + ((((((rx_expr_232 / _safe_zero((rx_expr_34))) - (((rx_expr_cse_42 *
        (rx_expr_cse_19)) * rx_expr_86) / _safe_zero((rx_expr_34)))) - (rx_expr_189 / _safe_zero((rx_expr_35)))) +
        (((rx_expr_cse_44 * (rx_expr_0)) * rx_expr_66) / _safe_zero((rx_expr_35))))) / _safe_zero((((-0.500000000000000
        * (rx_expr_72)) + rx_expr_77))))) + (((12.000000000000000 * (rx_expr_cse_92)) * (rx_expr_cse_cse_8)) /
        _safe_zero((rx_expr_cse_80)))) - (((4.000000000000000 * ((((((((-0.500000000000000 * rx_expr_1) * rx_expr_88) *
        rx_expr_52) / _safe_zero((rx_expr_33))) + rx_expr_cse_71) + rx_expr_cse_20) - rx_expr_cse_cse_20))) *
        (rx_expr_cse_75)) / _safe_zero((rx_expr_cse_43)))) + (((1.500000000000000 * rx_expr_85) * rx_expr_62) /
        _safe_zero((((rx_expr_12 * rx_expr_15) * (rx_expr_cse_35)))))) - (((2.000000000000000 * rx_expr_80) *
        rx_expr_62) / _safe_zero((((rx_expr_12 * M_PI) * (rx_expr_cse_14)))))) + ((((3.500000000000000 * rx_expr_80) *
        rx_expr_73) * rx_expr_54) / _safe_zero((rx_expr_cse_25)))) - (rx_expr_232 / _safe_zero((rx_expr_119)))) -
        (((((3.000000000000000 * rx_expr_1) * rx_expr_89) * rx_expr_66) * (((-f) + lim))) /
        _safe_zero((rx_expr_cse_36)))) + (rx_expr_189 / _safe_zero((rx_expr_120))))));
    double rx_expr_6 = R_pow(r, 4.500000000000000);
    double rx_expr_16 = (0.750000000000000 * rx_expr_1);
    double rx_expr_17 = (0.250000000000000 * rx_expr_1);
    double rx_expr_38 = (rx_expr_6 * rx_expr_7);
    double rx_expr_39 = (rx_expr_4 * rx_expr_8);
    double rx_expr_cse_3 = (rx_expr_cse_1 * (r));
    double rx_expr_41 = (rx_expr_cse_3);
    double rx_expr_49 = (rx_expr_41 * M_PI);
    double rx_expr_cse_21 = (rx_expr_cse_15 * (((-f) + lim)));
    double rx_expr_75 = (rx_expr_cse_21);
    double rx_expr_104 = (rx_expr_16 * rx_expr_88);
    double rx_expr_105 = (rx_expr_17 * rx_expr_88);
    double rx_expr_106 = (rx_expr_16 * rx_expr_89);
    double rx_expr_123 = (rx_expr_38 * (rx_expr_87));
    double rx_expr_131 = (rx_expr_105 * cens);
    double rx_expr_140 = (rx_expr_131 * (((-f) + lim)));
    double rx_expr_153 = (rx_expr_104 * rx_expr_52);
    double rx_expr_154 = (rx_expr_105 * rx_expr_52);
    double rx_expr_155 = (rx_expr_106 * rx_expr_52);
    double rx_expr_171 = (rx_expr_153 * (((-f) + lim)));
    double rx_expr_172 = (rx_expr_140 / _safe_zero((rx_expr_33)));
    double rx_expr_180 = (rx_expr_105 * rx_expr_66);
    double rx_expr_200 = (rx_expr_105 * rx_expr_86);
    double rx_expr_201 = (rx_expr_171 / _safe_zero((rx_expr_35)));
    double rx_expr_222 = (rx_expr_180 * rx_expr_64);
    double rx_expr_234 = (rx_expr_222 / _safe_zero((rx_expr_34)));
    double rx_expr_237 = (rx_expr_200 * rx_expr_75);
    double rx_expr_cse_8 = (rx_expr_177 * rx_expr_54);
    double rx_expr_cse_9 = (rx_expr_154 * rx_expr_54);
    double rx_expr_cse_22 = (rx_expr_cse_9 / _safe_zero((rx_expr_35)));
    double rx_expr_cse_26 = (rx_expr_49 * (rx_expr_cse_14));
    double rx_expr_cse_33 = (rx_expr_cse_19 * (rx_expr_0));
    double rx_expr_cse_37 = (rx_expr_39 * (rx_expr_cse_24));
    double rx_expr_cse_45 = (rx_expr_16 * rx_expr_cse_34);
    double rx_expr_cse_46 = (rx_expr_17 * rx_expr_cse_34);
    double rx_expr_cse_54 = (rx_expr_cse_46 * cens);
    double rx_expr_cse_59 = (rx_expr_cse_46 * (rx_expr_0));
    double rx_expr_cse_60 = (rx_expr_cse_45 * (rx_expr_0));
    double rx_expr_cse_63 = (rx_expr_cse_59 * cens);
    double rx_expr_cse_67 = (rx_expr_cse_54 / _safe_zero((rx_expr_33)));
    double rx_expr_cse_70 = (rx_expr_cse_60 * rx_expr_52);
    double rx_expr_cse_76 = (rx_expr_cse_63 / _safe_zero((rx_expr_33)));
    double rx_expr_cse_82 = (rx_expr_cse_70 / _safe_zero((rx_expr_35)));
    double rx_expr_cse_89 = (rx_expr_172 - rx_expr_cse_76);
    double rx_expr_cse_91 = (6.000000000000000 * (rx_expr_cse_89));
    double rx_expr_cse_cse_1 = (rx_expr_cse_46 * (rx_expr_cse_12));
    double rx_expr_cse_cse_2 = (rx_expr_cse_46 * (rx_expr_cse_19));
    double rx_expr_cse_cse_11 = (rx_expr_cse_cse_1 * rx_expr_52);
    double rx_expr_cse_cse_12 = (rx_expr_cse_cse_2 * rx_expr_66);
    double rx_expr_cse_cse_21 = (rx_expr_cse_cse_11 / _safe_zero((rx_expr_35)));
    double rx_expr_cse_cse_22 = (rx_expr_cse_cse_12 / _safe_zero((rx_expr_34)));
    double rx_expr_cse_cse_28 = (rx_expr_234 - rx_expr_cse_cse_22);
    double rx_expr_cse_cse_32 = (rx_expr_cse_cse_28 - rx_expr_201);
    double rx_expr_cse_cse_36 = (rx_expr_cse_cse_32 + rx_expr_cse_82);
    double rx_expr_cse_cse_38 = (6.000000000000000 * ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_88) * cens) /
        _safe_zero((rx_expr_33))) + rx_expr_cse_67) + rx_expr_cse_22) - rx_expr_cse_cse_21)));
    out[1] = (-(((((((((((((((((((((((rx_expr_153 / _safe_zero((rx_expr_35))) - ((rx_expr_cse_45 * rx_expr_52) /
        _safe_zero((rx_expr_35)))) + (rx_expr_237 / _safe_zero((rx_expr_38)))) - (((rx_expr_cse_46 * (rx_expr_cse_33))
        * rx_expr_86) / _safe_zero((rx_expr_38)))) - (rx_expr_cse_8 / _safe_zero((rx_expr_34)))) + (((rx_expr_cse_44 *
        (rx_expr_cse_12)) * rx_expr_66) / _safe_zero((rx_expr_34))))) / _safe_zero((((-0.500000000000000 *
        (rx_expr_72)) + rx_expr_77)))) - ((rx_expr_cse_91 * (rx_expr_cse_cse_18)) / _safe_zero((rx_expr_cse_101)))) +
        ((rx_expr_cse_cse_38 * (rx_expr_cse_cse_8)) / _safe_zero((rx_expr_cse_80)))) - (((3.000000000000000 *
        ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_88) * cens) / _safe_zero((rx_expr_33))) + rx_expr_cse_67) +
        rx_expr_cse_22) - rx_expr_cse_cse_21))) * (rx_expr_cse_92)) / _safe_zero((rx_expr_cse_43)))) -
        ((((((((((-0.500000000000000 * rx_expr_1) * rx_expr_88) * rx_expr_52) / _safe_zero((rx_expr_33))) +
        rx_expr_cse_71) + rx_expr_cse_20) - rx_expr_cse_cse_20)) * (rx_expr_cse_89)) / _safe_zero((rx_expr_cse_43)))) -
        (((3.000000000000000 * (rx_expr_cse_cse_36)) * (rx_expr_cse_75)) / _safe_zero((rx_expr_cse_43)))) +
        (((rx_expr_cse_91 * (rx_expr_cse_92)) * (rx_expr_cse_75)) / _safe_zero((rx_expr_cse_80)))) + (rx_expr_155 /
        _safe_zero((rx_expr_cse_36)))) - (rx_expr_153 / _safe_zero((rx_expr_120)))) + ((((1.750000000000000 *
        rx_expr_80) * rx_expr_73) * rx_expr_64) / _safe_zero((rx_expr_cse_26)))) + ((((0.750000000000000 * rx_expr_85)
        * rx_expr_62) * (((-f) + lim))) / _safe_zero((((rx_expr_20 * rx_expr_15) * (rx_expr_cse_35)))))) -
        ((((3.250000000000000 * rx_expr_80) * rx_expr_62) * (((-f) + lim))) / _safe_zero((rx_expr_cse_25)))) -
        (rx_expr_237 / _safe_zero((rx_expr_123)))) - ((((rx_expr_14 * rx_expr_89) * rx_expr_66) * rx_expr_54) /
        _safe_zero((rx_expr_cse_37)))) + (rx_expr_cse_8 / _safe_zero((rx_expr_119))))));
    double rx_expr_9 = R_pow(r, 5.500000000000000);
    double rx_expr_18 = (1.250000000000000 * rx_expr_1);
    double rx_expr_21 = (0.125000000000000 * rx_expr_1);
    double rx_expr_22 = (1.875000000000000 * rx_expr_1);
    double rx_expr_23 = (0.375000000000000 * rx_expr_1);
    double rx_expr_40 = (rx_expr_6 * rx_expr_8);
    double rx_expr_42 = (rx_expr_9 * rx_expr_7);
    double rx_expr_cse_5 = (rx_expr_cse_3 * (r));
    double rx_expr_50 = (rx_expr_cse_5);
    double rx_expr_55 = (rx_expr_50 * M_PI);
    double rx_expr_cse_31 = (rx_expr_cse_21 * (((-f) + lim)));
    double rx_expr_90 = (rx_expr_cse_31);
    double rx_expr_107 = (rx_expr_18 * rx_expr_88);
    double rx_expr_109 = (rx_expr_21 * rx_expr_88);
    double rx_expr_110 = (rx_expr_22 * rx_expr_88);
    double rx_expr_111 = (rx_expr_23 * rx_expr_88);
    double rx_expr_129 = (rx_expr_42 * (rx_expr_87));
    double rx_expr_133 = (rx_expr_111 * cens);
    double rx_expr_142 = (rx_expr_133 * (((-f) + lim)));
    double rx_expr_156 = (rx_expr_110 * rx_expr_52);
    double rx_expr_157 = (rx_expr_109 * rx_expr_52);
    double rx_expr_161 = (rx_expr_133 / _safe_zero((rx_expr_35)));
    double rx_expr_173 = (rx_expr_156 * (((-f) + lim)));
    double rx_expr_174 = (rx_expr_142 / _safe_zero((rx_expr_35)));
    double rx_expr_181 = (rx_expr_107 * rx_expr_66);
    double rx_expr_182 = (rx_expr_109 * rx_expr_66);
    double rx_expr_203 = (rx_expr_109 * rx_expr_86);
    double rx_expr_208 = (rx_expr_157 * rx_expr_64);
    double rx_expr_223 = (rx_expr_181 * rx_expr_64);
    double rx_expr_226 = (rx_expr_208 / _safe_zero((rx_expr_34)));
    double rx_expr_231 = (rx_expr_182 * rx_expr_75);
    double rx_expr_241 = (rx_expr_231 / _safe_zero((rx_expr_38)));
    double rx_expr_243 = (rx_expr_203 * rx_expr_90);
    double rx_expr_cse_10 = (rx_expr_153 * rx_expr_54);
    double rx_expr_cse_23 = (rx_expr_cse_10 / _safe_zero((rx_expr_34)));
    double rx_expr_cse_27 = (rx_expr_55 * (rx_expr_cse_14));
    double rx_expr_cse_38 = (rx_expr_40 * (rx_expr_cse_24));
    double rx_expr_cse_41 = (rx_expr_cse_33 * (rx_expr_0));
    double rx_expr_cse_47 = (rx_expr_21 * rx_expr_cse_34);
    double rx_expr_cse_48 = (rx_expr_23 * rx_expr_cse_34);
    double rx_expr_cse_55 = (rx_expr_cse_48 * cens);
    double rx_expr_cse_61 = (rx_expr_cse_48 * (rx_expr_0));
    double rx_expr_cse_64 = (rx_expr_cse_61 * cens);
    double rx_expr_cse_68 = (rx_expr_cse_55 / _safe_zero((rx_expr_35)));
    double rx_expr_cse_77 = (rx_expr_cse_64 / _safe_zero((rx_expr_35)));
    double rx_expr_cse_78 = (rx_expr_161 - rx_expr_cse_68);
    double rx_expr_cse_90 = (rx_expr_cse_78 + rx_expr_241);
    double rx_expr_cse_cse_3 = (rx_expr_cse_47 * (rx_expr_cse_19));
    double rx_expr_cse_cse_4 = (rx_expr_cse_47 * (rx_expr_cse_33));
    double rx_expr_cse_cse_5 = (rx_expr_cse_45 * (rx_expr_cse_12));
    double rx_expr_cse_cse_9 = ((rx_expr_cse_89) * (rx_expr_cse_89));
    double rx_expr_cse_cse_13 = (rx_expr_cse_cse_3 * rx_expr_52);
    double rx_expr_cse_cse_14 = (rx_expr_cse_cse_4 * rx_expr_66);
    double rx_expr_cse_cse_15 = (rx_expr_cse_cse_5 * rx_expr_52);
    double rx_expr_cse_cse_23 = (rx_expr_cse_cse_13 / _safe_zero((rx_expr_34)));
    double rx_expr_cse_cse_24 = (rx_expr_cse_cse_14 / _safe_zero((rx_expr_38)));
    double rx_expr_cse_cse_25 = (rx_expr_cse_cse_15 / _safe_zero((rx_expr_34)));
    double rx_expr_cse_cse_29 = (rx_expr_226 - rx_expr_cse_cse_23);
    double rx_expr_cse_cse_31 = (rx_expr_cse_90 - rx_expr_cse_cse_24);
    double rx_expr_cse_cse_33 = (rx_expr_cse_cse_29 - rx_expr_174);
    double rx_expr_cse_cse_35 = (rx_expr_cse_cse_31 - rx_expr_cse_23);
    double rx_expr_cse_cse_37 = (rx_expr_cse_cse_33 + rx_expr_cse_77);
    double rx_expr_cse_cse_40 = (rx_expr_cse_cse_35 + rx_expr_cse_cse_25);
    out[2] = (-((((((((((((((((((((-2.000000000000000 * ((((((((((-0.250000000000000 * rx_expr_1) * rx_expr_88) * cens)
        / _safe_zero((rx_expr_33))) + rx_expr_cse_67) + rx_expr_cse_22) - rx_expr_cse_cse_21)) *
        ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_88) * cens) / _safe_zero((rx_expr_33))) + rx_expr_cse_67) +
        rx_expr_cse_22) - rx_expr_cse_cse_21))))) / _safe_zero((rx_expr_cse_43))) + ((((((((rx_expr_243 /
        _safe_zero((rx_expr_42))) - (((rx_expr_cse_47 * (rx_expr_cse_41)) * rx_expr_86) / _safe_zero((rx_expr_42)))) -
        (rx_expr_223 / _safe_zero((rx_expr_38)))) + ((((rx_expr_18 * rx_expr_cse_34) * (rx_expr_cse_19)) * rx_expr_66)
        / _safe_zero((rx_expr_38)))) + (rx_expr_173 / _safe_zero((rx_expr_34)))) - ((((rx_expr_22 * rx_expr_cse_34) *
        (rx_expr_0)) * rx_expr_52) / _safe_zero((rx_expr_34))))) / _safe_zero((((-0.500000000000000 * (rx_expr_72)) +
        rx_expr_77))))) - (((6.000000000000000 * (rx_expr_cse_cse_9)) * (rx_expr_cse_cse_8)) /
        _safe_zero((rx_expr_cse_101)))) + (((2.000000000000000 * (rx_expr_cse_cse_9)) * (rx_expr_cse_92)) /
        _safe_zero((rx_expr_cse_80)))) + (((2.000000000000000 * (rx_expr_cse_cse_37)) * (rx_expr_cse_cse_8)) /
        _safe_zero((rx_expr_cse_80)))) - (((rx_expr_cse_cse_37) * (rx_expr_cse_92)) / _safe_zero((rx_expr_cse_43)))) -
        (((2.000000000000000 * (rx_expr_cse_cse_36)) * (rx_expr_cse_89)) / _safe_zero((rx_expr_cse_43)))) -
        (((2.000000000000000 * (rx_expr_cse_cse_40)) * (rx_expr_cse_75)) / _safe_zero((rx_expr_cse_43)))) +
        ((((8.000000000000000 * ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_88) * cens) /
        _safe_zero((rx_expr_33))) + rx_expr_cse_67) + rx_expr_cse_22) - rx_expr_cse_cse_21))) * (rx_expr_cse_89)) *
        (rx_expr_cse_75)) / _safe_zero((rx_expr_cse_80)))) + ((rx_expr_80 * rx_expr_28) /
        _safe_zero((rx_expr_cse_25)))) + ((((0.875000000000000 * rx_expr_80) * rx_expr_73) * rx_expr_75) /
        _safe_zero((rx_expr_cse_27)))) + ((((0.375000000000000 * rx_expr_85) * rx_expr_62) * rx_expr_54) /
        _safe_zero((((rx_expr_41 * rx_expr_15) * (rx_expr_cse_35)))))) - ((((3.125000000000000 * rx_expr_80) *
        rx_expr_62) * rx_expr_54) / _safe_zero((rx_expr_cse_26)))) - (rx_expr_243 / _safe_zero((rx_expr_129)))) -
        (((rx_expr_106 * rx_expr_66) * rx_expr_64) / _safe_zero((rx_expr_cse_38)))) + (rx_expr_223 /
        _safe_zero((rx_expr_123)))) + (((((0.875000000000000 * rx_expr_1) * rx_expr_89) * rx_expr_52) * (((-f) + lim)))
        / _safe_zero((rx_expr_cse_37)))) - (rx_expr_173 / _safe_zero((rx_expr_119))))));
    double rx_expr_10 = R_pow(r, 6.500000000000000);
    double rx_expr_24 = (0.625000000000000 * rx_expr_1);
    double rx_expr_25 = (0.937500000000000 * rx_expr_1);
    double rx_expr_26 = (0.062500000000000 * rx_expr_1);
    double rx_expr_27 = (2.812500000000000 * rx_expr_1);
    double rx_expr_43 = (rx_expr_10 * rx_expr_7);
    double rx_expr_44 = (rx_expr_9 * rx_expr_8);
    double rx_expr_cse_13 = (rx_expr_cse_5 * (r));
    double rx_expr_57 = (rx_expr_cse_13);
    double rx_expr_61 = (rx_expr_57 * M_PI);
    double rx_expr_cse_40 = (rx_expr_cse_31 * (((-f) + lim)));
    double rx_expr_112 = (rx_expr_cse_40);
    double rx_expr_113 = (rx_expr_24 * rx_expr_88);
    double rx_expr_116 = (rx_expr_26 * rx_expr_88);
    double rx_expr_117 = (rx_expr_25 * rx_expr_88);
    double rx_expr_118 = (rx_expr_27 * rx_expr_88);
    double rx_expr_130 = (rx_expr_43 * (rx_expr_87));
    double rx_expr_134 = (rx_expr_117 * cens);
    double rx_expr_145 = (rx_expr_134 * (((-f) + lim)));
    double rx_expr_158 = (rx_expr_113 * rx_expr_52);
    double rx_expr_162 = (rx_expr_118 * rx_expr_52);
    double rx_expr_176 = (rx_expr_145 / _safe_zero((rx_expr_34)));
    double rx_expr_185 = (rx_expr_117 * rx_expr_66);
    double rx_expr_186 = (rx_expr_116 * rx_expr_66);
    double rx_expr_204 = (rx_expr_116 * rx_expr_86);
    double rx_expr_209 = (rx_expr_158 * rx_expr_64);
    double rx_expr_227 = (rx_expr_209 / _safe_zero((rx_expr_38)));
    double rx_expr_233 = (rx_expr_185 * rx_expr_75);
    double rx_expr_236 = (rx_expr_186 * rx_expr_90);
    double rx_expr_245 = (rx_expr_236 / _safe_zero((rx_expr_42)));
    double rx_expr_250 = (rx_expr_204 * rx_expr_112);
    double rx_expr_cse_11 = (rx_expr_162 * rx_expr_54);
    double rx_expr_cse_28 = (rx_expr_61 * (rx_expr_cse_14));
    double rx_expr_cse_39 = (rx_expr_44 * (rx_expr_cse_24));
    double rx_expr_cse_49 = (rx_expr_25 * rx_expr_cse_34);
    double rx_expr_cse_50 = (rx_expr_26 * rx_expr_cse_34);
    double rx_expr_cse_51 = (rx_expr_24 * rx_expr_cse_34);
    double rx_expr_cse_56 = (rx_expr_cse_41 * (rx_expr_0));
    double rx_expr_cse_62 = (rx_expr_cse_49 * (rx_expr_0));
    double rx_expr_cse_65 = (rx_expr_cse_62 * cens);
    double rx_expr_cse_79 = (rx_expr_cse_65 / _safe_zero((rx_expr_34)));
    double rx_expr_cse_cse_6 = (rx_expr_cse_50 * (rx_expr_cse_41));
    double rx_expr_cse_cse_7 = (rx_expr_cse_51 * (rx_expr_cse_19));
    double rx_expr_cse_cse_16 = (rx_expr_cse_cse_6 * rx_expr_66);
    double rx_expr_cse_cse_17 = (rx_expr_cse_cse_7 * rx_expr_52);
    double rx_expr_cse_cse_19 = (rx_expr_cse_cse_9 * (rx_expr_cse_89));
    double rx_expr_cse_cse_26 = (rx_expr_cse_cse_16 / _safe_zero((rx_expr_42)));
    double rx_expr_cse_cse_27 = (rx_expr_cse_cse_17 / _safe_zero((rx_expr_38)));
    double rx_expr_cse_cse_30 = (rx_expr_245 - rx_expr_cse_cse_26);
    double rx_expr_cse_cse_34 = (rx_expr_cse_cse_30 - rx_expr_227);
    double rx_expr_cse_cse_39 = (rx_expr_cse_cse_34 + rx_expr_cse_cse_27);
    double rx_expr_cse_cse_41 = (rx_expr_cse_cse_39 + rx_expr_176);
    double rx_expr_cse_cse_42 = (rx_expr_cse_cse_41 - rx_expr_cse_79);
    out[3] = (-((((((((((((((((((((((((((((((-0.937500000000000 * rx_expr_1) * rx_expr_88) * cens) /
        _safe_zero((rx_expr_34))) + ((rx_expr_cse_49 * cens) / _safe_zero((rx_expr_34)))) + (rx_expr_250 /
        _safe_zero((rx_expr_43)))) - (((rx_expr_cse_50 * (rx_expr_cse_56)) * rx_expr_86) / _safe_zero((rx_expr_43)))) -
        (rx_expr_233 / _safe_zero((rx_expr_42)))) + (((rx_expr_cse_49 * (rx_expr_cse_33)) * rx_expr_66) /
        _safe_zero((rx_expr_42)))) + (rx_expr_cse_11 / _safe_zero((rx_expr_38)))) - ((((rx_expr_27 * rx_expr_cse_34) *
        (rx_expr_cse_12)) * rx_expr_52) / _safe_zero((rx_expr_38))))) / _safe_zero((((-0.500000000000000 *
        (rx_expr_72)) + rx_expr_77)))) - (((6.000000000000000 * (rx_expr_cse_cse_19)) * (rx_expr_cse_75)) /
        _safe_zero((rx_expr_cse_101)))) + ((rx_expr_cse_cse_38 * (rx_expr_cse_cse_9)) / _safe_zero((rx_expr_cse_80))))
        - (((3.000000000000000 * (rx_expr_cse_cse_37)) * ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_88) * cens)
        / _safe_zero((rx_expr_33))) + rx_expr_cse_67) + rx_expr_cse_22) - rx_expr_cse_cse_21))) /
        _safe_zero((rx_expr_cse_43)))) - (((rx_expr_cse_cse_42) * (rx_expr_cse_75)) / _safe_zero((rx_expr_cse_43)))) -
        (((3.000000000000000 * (rx_expr_cse_cse_40)) * (rx_expr_cse_89)) / _safe_zero((rx_expr_cse_43)))) +
        ((((6.000000000000000 * (rx_expr_cse_cse_37)) * (rx_expr_cse_89)) * (rx_expr_cse_75)) /
        _safe_zero((rx_expr_cse_80)))) + (rx_expr_134 / _safe_zero((rx_expr_119)))) + ((((0.437500000000000 *
        rx_expr_80) * rx_expr_73) * rx_expr_90) / _safe_zero((rx_expr_cse_28)))) + ((((0.187500000000000 * rx_expr_85)
        * rx_expr_62) * rx_expr_64) / _safe_zero((((rx_expr_50 * rx_expr_15) * (rx_expr_cse_35)))))) -
        ((((2.500000000000000 * rx_expr_80) * rx_expr_62) * rx_expr_64) / _safe_zero((rx_expr_cse_27)))) +
        ((((2.062500000000000 * rx_expr_80) * rx_expr_28) * (((-f) + lim))) / _safe_zero((rx_expr_cse_26)))) -
        (rx_expr_250 / _safe_zero((rx_expr_130)))) - ((((rx_expr_23 * rx_expr_89) * rx_expr_66) * rx_expr_75) /
        _safe_zero((rx_expr_cse_39)))) + (rx_expr_233 / _safe_zero((rx_expr_129)))) + ((rx_expr_155 * rx_expr_54) /
        _safe_zero((rx_expr_cse_38)))) - (rx_expr_cse_11 / _safe_zero((rx_expr_123))))));
    double rx_expr_11 = R_pow(r, 7.500000000000000);
    double rx_expr_29 = (0.031250000000000 * rx_expr_1);
    double rx_expr_30 = (0.656250000000000 * rx_expr_1);
    double rx_expr_31 = (3.281250000000000 * rx_expr_1);
    double rx_expr_45 = (rx_expr_11 * rx_expr_7);
    double rx_expr_124 = (rx_expr_29 * rx_expr_88);
    double rx_expr_125 = (rx_expr_30 * rx_expr_88);
    double rx_expr_126 = (rx_expr_31 * rx_expr_88);
    double rx_expr_136 = (rx_expr_126 * cens);
    double rx_expr_139 = ((rx_expr_cse_40 * (((-f) + lim))));
    double rx_expr_146 = (rx_expr_136 * (((-f) + lim)));
    double rx_expr_166 = (rx_expr_126 * rx_expr_52);
    double rx_expr_187 = (rx_expr_125 * rx_expr_66);
    double rx_expr_205 = (rx_expr_124 * rx_expr_86);
    double rx_expr_212 = (rx_expr_166 * rx_expr_64);
    double rx_expr_238 = (rx_expr_187 * rx_expr_90);
    double rx_expr_253 = (rx_expr_205 * rx_expr_139);
    double rx_expr_cse_52 = (rx_expr_31 * rx_expr_cse_34);
    out[4] = (-(((((((((((((((((-6.000000000000000 * ((rx_expr_cse_cse_19 * (rx_expr_cse_89)))) /
        _safe_zero((rx_expr_cse_101))) - ((3.000000000000000 * (((rx_expr_cse_cse_37) * (rx_expr_cse_cse_37)))) /
        _safe_zero((rx_expr_cse_43)))) + ((((((((((rx_expr_253 / _safe_zero((rx_expr_45))) - ((((rx_expr_29 *
        rx_expr_cse_34) * ((rx_expr_cse_56 * (rx_expr_0)))) * rx_expr_86) / _safe_zero((rx_expr_45)))) - (rx_expr_238 /
        _safe_zero((rx_expr_43)))) + ((((rx_expr_30 * rx_expr_cse_34) * (rx_expr_cse_41)) * rx_expr_66) /
        _safe_zero((rx_expr_43)))) + (rx_expr_212 / _safe_zero((rx_expr_42)))) - (((rx_expr_cse_52 * (rx_expr_cse_19))
        * rx_expr_52) / _safe_zero((rx_expr_42)))) - (rx_expr_146 / _safe_zero((rx_expr_38)))) + (((rx_expr_cse_52 *
        (rx_expr_0)) * cens) / _safe_zero((rx_expr_38))))) / _safe_zero((((-0.500000000000000 * (rx_expr_72)) +
        rx_expr_77))))) + (((12.000000000000000 * (rx_expr_cse_cse_37)) * (rx_expr_cse_cse_9)) /
        _safe_zero((rx_expr_cse_80)))) - (((4.000000000000000 * (rx_expr_cse_89)) * (rx_expr_cse_cse_42)) /
        _safe_zero((rx_expr_cse_43)))) + ((((0.218750000000000 * rx_expr_80) * rx_expr_73) * rx_expr_112) /
        _safe_zero((((((rx_expr_cse_13 * (r))) * M_PI) * (rx_expr_cse_14)))))) + ((((0.093750000000000 * rx_expr_85) *
        rx_expr_62) * rx_expr_75) / _safe_zero((((rx_expr_57 * rx_expr_15) * (rx_expr_cse_35)))))) -
        ((((1.812500000000000 * rx_expr_80) * rx_expr_62) * rx_expr_75) / _safe_zero((rx_expr_cse_28)))) +
        ((((2.718750000000000 * rx_expr_80) * rx_expr_28) * rx_expr_54) / _safe_zero((rx_expr_cse_27)))) - (rx_expr_253
        / _safe_zero(((rx_expr_45 * (rx_expr_87)))))) - (((((0.187500000000000 * rx_expr_1) * rx_expr_89) * rx_expr_66)
        * rx_expr_90) / _safe_zero((((rx_expr_10 * rx_expr_8) * (rx_expr_cse_24)))))) + (rx_expr_238 /
        _safe_zero((rx_expr_130)))) + (((((0.562500000000000 * rx_expr_1) * rx_expr_89) * rx_expr_52) * rx_expr_64) /
        _safe_zero((rx_expr_cse_39)))) - (rx_expr_212 / _safe_zero((rx_expr_129)))) + (rx_expr_146 /
        _safe_zero((rx_expr_123))))));
  } else {                                // M3
    double rx_expr_0 = (dv - f);
    double rx_expr_1 = 1.414213562373095;
    double rx_expr_2 = sqrt(r);
    double rx_expr_3 = R_pow(r, 3.500000000000000);
    double rx_expr_4 = R_pow(r, 2.500000000000000);
    double rx_expr_6 = sqrt(M_PI);
    double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
    double rx_expr_cse_0 = ((r) * (r));
    double rx_expr_10 = (rx_expr_cse_0);
    double rx_expr_11 = (3.000000000000000 * rx_expr_1);
    double rx_expr_13 = (((M_PI) * (M_PI)));
    double rx_expr_15 = (0.500000000000000 * rx_expr_1);
    double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
    double rx_expr_16 = (rx_expr_cse_1);
    double rx_expr_cse_2 = ((cens) * (cens));
    double rx_expr_18 = (rx_expr_cse_2);
    double rx_expr_19 = (rx_expr_16 * M_PI);
    double rx_expr_20 = (rx_expr_3 * rx_expr_6);
    double rx_expr_21 = (rx_expr_4 * rx_expr_7);
    double rx_expr_22 = (rx_expr_4 * rx_expr_6);
    double rx_expr_31 = (rx_expr_15 * (rx_expr_0));
    double rx_expr_36 = (rx_expr_31 * cens);
    double rx_expr_cse_5 = (rx_expr_cse_2 * (cens));
    double rx_expr_cse_9 = (rx_expr_cse_5 * (cens));
    double rx_expr_42 = (rx_expr_cse_9);
    double rx_expr_43 = (rx_expr_36 / _safe_zero(rx_expr_2));
    double rx_expr_cse_12 = (rx_expr_cse_9 * (cens));
    double rx_expr_44 = (rx_expr_cse_12);
    double rx_expr_46 = erf(rx_expr_43);
    double rx_expr_47 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_43), 0.0, 1.0, 1, 0));
    double rx_expr_cse_19 = (rx_expr_cse_12 * (cens));
    double rx_expr_51 = (rx_expr_cse_19);
    double rx_expr_58 = ((rx_expr_cse_19 * (cens)));
    double rx_expr_60 = (rx_expr_20 * (rx_expr_47));
    double rx_expr_62 = (rx_expr_22 * (rx_expr_47));
    double rx_expr_cse_6 = ((rx_expr_0) * (rx_expr_0));
    double rx_expr_cse_8 = ((rx_expr_47) * (rx_expr_47));
    double rx_expr_cse_10 = (-0.500000000000000 * (rx_expr_cse_6));
    double rx_expr_cse_11 = (-1.500000000000000 * (rx_expr_cse_6));
    double rx_expr_cse_13 = (rx_expr_cse_6 * (rx_expr_0));
    double rx_expr_cse_14 = (rx_expr_cse_8 * (rx_expr_47));
    double rx_expr_cse_15 = (rx_expr_19 * (rx_expr_cse_8));
    double rx_expr_cse_20 = (rx_expr_cse_10 * rx_expr_18);
    double rx_expr_cse_21 = (rx_expr_cse_11 * rx_expr_18);
    double rx_expr_cse_22 = exp((((-(rx_expr_cse_6)) * rx_expr_18) / _safe_zero(r)));
    double rx_expr_cse_23 = (rx_expr_cse_20 / _safe_zero(r));
    double rx_expr_cse_24 = (rx_expr_cse_21 / _safe_zero(r));
    double rx_expr_cse_25 = exp((((-2.000000000000000 * (rx_expr_cse_6)) * rx_expr_18) / _safe_zero(r)));
    double rx_expr_cse_27 = exp(rx_expr_cse_23);
    double rx_expr_cse_28 = exp(rx_expr_cse_24);
    double rx_expr_cse_29 = (rx_expr_cse_14 * (rx_expr_47));
    double rx_expr_cse_30 = (rx_expr_21 * (rx_expr_cse_14));
    double rx_expr_cse_35 = (rx_expr_11 * rx_expr_cse_27);
    out[0] = ((((((((24.000000000000000 * rx_expr_cse_25) * rx_expr_42) / _safe_zero((((rx_expr_10 * rx_expr_13) *
        (rx_expr_cse_29))))) - (((8.000000000000000 * rx_expr_cse_22) * rx_expr_42) / _safe_zero((((rx_expr_10 * M_PI)
        * (rx_expr_cse_8)))))) + ((((14.000000000000000 * rx_expr_cse_22) * (rx_expr_cse_6)) * rx_expr_51) /
        _safe_zero((rx_expr_cse_15)))) + ((((rx_expr_1 * rx_expr_cse_27) * (rx_expr_cse_13)) * rx_expr_58) /
        _safe_zero((rx_expr_60)))) + (((((24.000000000000000 * rx_expr_1) * rx_expr_cse_28) * (rx_expr_0)) *
        rx_expr_44) / _safe_zero((rx_expr_cse_30)))) - (((rx_expr_cse_35 * (rx_expr_0)) * rx_expr_44) /
        _safe_zero((rx_expr_62))));
    double rx_expr_5 = R_pow(r, 4.500000000000000);
    double rx_expr_14 = (1.500000000000000 * rx_expr_1);
    double rx_expr_23 = (rx_expr_5 * rx_expr_6);
    double rx_expr_24 = (rx_expr_3 * rx_expr_7);
    double rx_expr_cse_3 = (rx_expr_cse_1 * (r));
    double rx_expr_26 = (rx_expr_cse_3);
    double rx_expr_32 = (rx_expr_26 * M_PI);
    double rx_expr_34 = (rx_expr_cse_5);
    double rx_expr_63 = (rx_expr_23 * (rx_expr_47));
    double rx_expr_cse_16 = (rx_expr_32 * (rx_expr_cse_8));
    double rx_expr_cse_26 = (rx_expr_cse_13 * (rx_expr_0));
    double rx_expr_cse_31 = (rx_expr_24 * (rx_expr_cse_14));
    out[1] = (((((((((((-6.000000000000000 * rx_expr_1) * rx_expr_cse_28) * rx_expr_34) / _safe_zero((rx_expr_cse_30)))
        + (((rx_expr_14 * rx_expr_cse_27) * rx_expr_34) / _safe_zero((rx_expr_62)))) + ((((7.000000000000000 *
        rx_expr_cse_22) * (rx_expr_cse_13)) * rx_expr_51) / _safe_zero((rx_expr_cse_16)))) + ((((12.000000000000000 *
        rx_expr_cse_25) * (rx_expr_0)) * rx_expr_42) / _safe_zero((((rx_expr_16 * rx_expr_13) * (rx_expr_cse_29)))))) -
        ((((13.000000000000000 * rx_expr_cse_22) * (rx_expr_0)) * rx_expr_42) / _safe_zero((rx_expr_cse_15)))) +
        (((((0.500000000000000 * rx_expr_1) * rx_expr_cse_27) * (rx_expr_cse_26)) * rx_expr_58) /
        _safe_zero((rx_expr_63)))) + (((((12.000000000000000 * rx_expr_1) * rx_expr_cse_28) * (rx_expr_cse_6)) *
        rx_expr_44) / _safe_zero((rx_expr_cse_31)))) - (((rx_expr_cse_35 * (rx_expr_cse_6)) * rx_expr_44) /
        _safe_zero((rx_expr_60))));
    double rx_expr_8 = R_pow(r, 5.500000000000000);
    double rx_expr_12 = (6.000000000000000 * rx_expr_1);
    double rx_expr_25 = (rx_expr_5 * rx_expr_7);
    double rx_expr_27 = (rx_expr_8 * rx_expr_6);
    double rx_expr_cse_4 = (rx_expr_cse_3 * (r));
    double rx_expr_33 = (rx_expr_cse_4);
    double rx_expr_35 = (rx_expr_33 * M_PI);
    double rx_expr_65 = (rx_expr_27 * (rx_expr_47));
    double rx_expr_cse_17 = (rx_expr_35 * (rx_expr_cse_8));
    double rx_expr_cse_32 = (rx_expr_25 * (rx_expr_cse_14));
    double rx_expr_cse_34 = (rx_expr_cse_26 * (rx_expr_0));
    double rx_expr_cse_36 = (rx_expr_12 * rx_expr_cse_28);
    out[2] = (((((((((((4.000000000000000 * rx_expr_cse_22) * rx_expr_18) / _safe_zero((rx_expr_cse_15))) +
        ((((3.500000000000000 * rx_expr_cse_22) * (rx_expr_cse_26)) * rx_expr_51) / _safe_zero((rx_expr_cse_17)))) +
        ((((6.000000000000000 * rx_expr_cse_25) * (rx_expr_cse_6)) * rx_expr_42) / _safe_zero((((rx_expr_26 *
        rx_expr_13) * (rx_expr_cse_29)))))) - ((((12.500000000000000 * rx_expr_cse_22) * (rx_expr_cse_6)) * rx_expr_42)
        / _safe_zero((rx_expr_cse_16)))) + (((((0.250000000000000 * rx_expr_1) * rx_expr_cse_27) * (rx_expr_cse_34)) *
        rx_expr_58) / _safe_zero((rx_expr_65)))) + (((rx_expr_cse_36 * (rx_expr_cse_13)) * rx_expr_44) /
        _safe_zero((rx_expr_cse_32)))) - (((((2.500000000000000 * rx_expr_1) * rx_expr_cse_27) * (rx_expr_cse_13)) *
        rx_expr_44) / _safe_zero((rx_expr_63)))) - (((((7.000000000000000 * rx_expr_1) * rx_expr_cse_28) * (rx_expr_0))
        * rx_expr_34) / _safe_zero((rx_expr_cse_31)))) + (((((3.750000000000000 * rx_expr_1) * rx_expr_cse_27) *
        (rx_expr_0)) * rx_expr_34) / _safe_zero((rx_expr_60))));
    double rx_expr_9 = R_pow(r, 6.500000000000000);
    double rx_expr_28 = (rx_expr_9 * rx_expr_6);
    double rx_expr_29 = (rx_expr_8 * rx_expr_7);
    double rx_expr_cse_7 = (rx_expr_cse_4 * (r));
    double rx_expr_37 = (rx_expr_cse_7);
    double rx_expr_41 = (rx_expr_37 * M_PI);
    double rx_expr_66 = (rx_expr_28 * (rx_expr_47));
    double rx_expr_cse_18 = (rx_expr_41 * (rx_expr_cse_8));
    double rx_expr_cse_33 = (rx_expr_29 * (rx_expr_cse_14));
    double rx_expr_cse_38 = (rx_expr_cse_34 * (rx_expr_0));
    out[3] = (((((((((((((-1.875000000000000 * rx_expr_1) * rx_expr_cse_27) * cens) / _safe_zero((rx_expr_60))) +
        ((((1.750000000000000 * rx_expr_cse_22) * (rx_expr_cse_34)) * rx_expr_51) / _safe_zero((rx_expr_cse_18)))) +
        ((((3.000000000000000 * rx_expr_cse_25) * (rx_expr_cse_13)) * rx_expr_42) / _safe_zero((((rx_expr_33 *
        rx_expr_13) * (rx_expr_cse_29)))))) - ((((10.000000000000000 * rx_expr_cse_22) * (rx_expr_cse_13)) *
        rx_expr_42) / _safe_zero((rx_expr_cse_17)))) + ((((8.250000000000000 * rx_expr_cse_22) * (rx_expr_0)) *
        rx_expr_18) / _safe_zero((rx_expr_cse_16)))) + (((((0.125000000000000 * rx_expr_1) * rx_expr_cse_27) *
        (rx_expr_cse_38)) * rx_expr_58) / _safe_zero((rx_expr_66)))) + ((((rx_expr_11 * rx_expr_cse_28) *
        (rx_expr_cse_26)) * rx_expr_44) / _safe_zero((rx_expr_cse_33)))) - (((((1.875000000000000 * rx_expr_1) *
        rx_expr_cse_27) * (rx_expr_cse_26)) * rx_expr_44) / _safe_zero((rx_expr_65)))) - (((rx_expr_cse_36 *
        (rx_expr_cse_6)) * rx_expr_34) / _safe_zero((rx_expr_cse_32)))) + (((((5.625000000000000 * rx_expr_1) *
        rx_expr_cse_27) * (rx_expr_cse_6)) * rx_expr_34) / _safe_zero((rx_expr_63))));
    double rx_expr_17 = (6.562500000000000 * rx_expr_1);
    double rx_expr_cse_37 = (rx_expr_17 * rx_expr_cse_27);
    out[4] = (((((((((((((0.875000000000000 * rx_expr_cse_22) * (rx_expr_cse_38)) * rx_expr_51) /
        _safe_zero((((((rx_expr_cse_7 * (r))) * M_PI) * (rx_expr_cse_8))))) + ((((1.500000000000000 * rx_expr_cse_25) *
        (rx_expr_cse_26)) * rx_expr_42) / _safe_zero((((rx_expr_37 * rx_expr_13) * (rx_expr_cse_29)))))) -
        ((((7.250000000000000 * rx_expr_cse_22) * (rx_expr_cse_26)) * rx_expr_42) / _safe_zero((rx_expr_cse_18)))) +
        ((((10.875000000000000 * rx_expr_cse_22) * (rx_expr_cse_6)) * rx_expr_18) / _safe_zero((rx_expr_cse_17)))) +
        (((((0.062500000000000 * rx_expr_1) * rx_expr_cse_27) * ((rx_expr_cse_38 * (rx_expr_0)))) * rx_expr_58) /
        _safe_zero((((R_pow(r, 7.500000000000000) * rx_expr_6) * (rx_expr_47)))))) + ((((rx_expr_14 * rx_expr_cse_28) *
        (rx_expr_cse_34)) * rx_expr_44) / _safe_zero((((rx_expr_9 * rx_expr_7) * (rx_expr_cse_14)))))) -
        (((((1.312500000000000 * rx_expr_1) * rx_expr_cse_27) * (rx_expr_cse_34)) * rx_expr_44) /
        _safe_zero((rx_expr_66)))) - (((((4.500000000000000 * rx_expr_1) * rx_expr_cse_28) * (rx_expr_cse_13)) *
        rx_expr_34) / _safe_zero((rx_expr_cse_33)))) + (((rx_expr_cse_37 * (rx_expr_cse_13)) * rx_expr_34) /
        _safe_zero((rx_expr_65)))) - (((rx_expr_cse_37 * (rx_expr_0)) * cens) / _safe_zero((rx_expr_63))));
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
