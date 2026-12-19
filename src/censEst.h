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
      double logCum1 = R::pnorm5(cens*(limDv-f)/sd, 0.0, 1.0, 1, 1);
      double logCum2 = R::pnorm5(cens*(lim - f)/sd, 0.0, 1.0, 1, 1);
      double logTail = R::pnorm5(cens*(lim - f)/sd, 0.0, 1.0, 0, 1);
      updateCensFlag(censFlagM4);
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
  if (isM2(cens, lim)) { /*
  #log(1.0 - PHI(m2Sign(limDv, lim)*(lim - f)/sqrt(r))) - adj;
# Case 1 lim <= limDv
# > rxToSE("log(1.0 - phi((lim - f)/sqrt(r)))")
# Then changed to 
# D(S("log(1-0.5*(1+erf(((lim-f(x))/sqrt(r(x)))/sqrt(2))))"),"x")
(Mul)	-1.0*exp((-1/2)*(lim - f(x))^2/r(x))*((-1/2)*sqrt(2)*Derivative(f(x), x)/sqrt(r(x)) + (-1/4)*sqrt(2)*Derivative(r(x), x)*(lim - f(x))/r(x)^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*(lim - f(x))/sqrt(r(x))))))

ll=-1.0*exp((-1/2)*(lim - f)^2/r)*((-1/2)*sqrt(2)*fpm/sqrt(r) + (-1/4)*sqrt(2)*dr*(lim - f)/r^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*(lim - f)/sqrt(r)))))

tmp <- rxode2(rxOptExpr("ll=-1.0*exp((-1/2)*(lim - f)^2/r)*((-1/2)*sqrt(2)*fpm/sqrt(r) + (-1/4)*sqrt(2)*dr*(lim - f)/r^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*(lim - f)/sqrt(r)))))"))
 */
    if (lim <= limDv) {
      double rx_expr_0 =lim-f;
      double rx_expr_1 = M_SQRT2;
      double rx_expr_2 =_safe_sqrt(r);
 return dll +exp((-0.5)*((rx_expr_0)*(rx_expr_0))/_safe_zero(r))*((-0.5)*rx_expr_1*df/_safe_zero(rx_expr_2)+(-0.25)*rx_expr_1*dr*(rx_expr_0)/_safe_zero(R_pow(r,(1.5))))/_safe_zero((M_SQRT_PI*(1-0.5*(1+erf((0.5)*rx_expr_1*(rx_expr_0)/_safe_zero(rx_expr_2))))));
    } else {
      /*
Case 2:

D(S("log(1-0.5*(1+erf(((f(x)-lim)/sqrt(r(x)))/sqrt(2))))"),"x")
(Mul)	-1.0*exp((-1/2)*(-lim + f)^2/r)*((1/2)*sqrt(2)*fpm/sqrt(r) + (-1/4)*sqrt(2)*dr*(-lim + f)/r^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*(-lim + f)/sqrt(r)))))
*/
      double rx_expr_0 =M_SQRT2;
      double rx_expr_1 =_safe_sqrt(r);
      double rx_expr_2 =(0.5)*rx_expr_0;
  return dll +exp((-0.5)*((-lim+f)*(-lim+f))/_safe_zero(r))*(rx_expr_2*df/_safe_zero(rx_expr_1)+(-0.25)*rx_expr_0*dr*(-lim+f)/_safe_zero(R_pow(r,(1.5))))/_safe_zero((M_SQRT_PI*(1-0.5*(1+erf(rx_expr_2*(-lim+f)/_safe_zero(rx_expr_1))))));
    }
  } else if (isM3orM4(cens)) {
    // M3 and M4 has no contribution based on the "normal" likelihood slope
    if (hasFiniteLimit(lim)) {                          /*
> rxToSE("log(phi(cens*(dv-f)/sqrt(g))-phi(cens*(lim-f)/sqrt(g)))-log(1-phi(cens*(lim-f)/sqrt(g))")

Then changed to

D(S("log(0.5*(1+erf((cens*(dv-f(x))/sqrt(g(x)))/sqrt(2)))-0.5*(1+erf((cens*(lim-f(x))/sqrt(g(x)))/sqrt(2))))-log(1-0.5*(1+erf((cens*(lim-f(x))/sqrt(g(x)))/sqrt(2))))"),"x")
(Add)	(-1.0*exp((-1/2)*cens^2*(lim - f(x))^2/g(x))*((-1/2)*sqrt(2)*Derivative(f(x), x)*cens/sqrt(g(x)) + (-1/4)*sqrt(2)*Derivative(g(x), x)*cens*(lim - f(x))/g(x)^(3/2))/sqrt(pi) + 1.0*exp((-1/2)*(dv - f(x))^2*cens^2/g(x))*((-1/2)*sqrt(2)*Derivative(f(x), x)*cens/sqrt(g(x)) + (-1/4)*sqrt(2)*Derivative(g(x), x)*(dv - f(x))*cens/g(x)^(3/2))/sqrt(pi))/(-0.5*(1 + erf((1/2)*sqrt(2)*cens*(lim - f(x))/sqrt(g(x)))) + 0.5*(1 + erf((1/2)*sqrt(2)*(dv - f(x))*cens/sqrt(g(x))))) + 1.0*exp((-1/2)*cens^2*(lim - f(x))^2/g(x))*((-1/2)*sqrt(2)*Derivative(f(x), x)*cens/sqrt(g(x)) + (-1/4)*sqrt(2)*Derivative(g(x), x)*cens*(lim - f(x))/g(x)^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*cens*(lim - f(x))/sqrt(g(x))))))


# Note that:
#  - Derivative(g(x), x) = dr
#  - Derivative(f(x), x) = df
#  - f(x)                = f
#  - g(x)                = r
#  - cens^2 = 1 (removed)

	(-1.0*exp((-1/2)*(lim - f)^2/r)*((-1/2)*sqrt(2)*df*cens/sqrt(r) + (-1/4)*sqrt(2)*dr*cens*(lim - f)/r^(3/2))/sqrt(pi) + 1.0*exp((-1/2)*(dv - f)^2/r)*((-1/2)*sqrt(2)*df*cens/sqrt(r) + (-1/4)*sqrt(2)*dr*(dv - f)*cens/r^(3/2))/sqrt(pi))/(-0.5*(1 + erf((1/2)*sqrt(2)*cens*(lim - f)/sqrt(r))) + 0.5*(1 + erf((1/2)*sqrt(2)*(dv - f)*cens/sqrt(r)))) + 1.0*exp((-1/2)*(lim - f)^2/r)*((-1/2)*sqrt(2)*df*cens/sqrt(r) + (-1/4)*sqrt(2)*dr*cens*(lim - f)/r^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*cens*(lim - f)/sqrt(r)))))

rxOptExpr(
rxode2({ll = (-1.0*exp((-1/2)*(lim - f)^2/r)*((-1/2)*sqrt(2)*df*cens/sqrt(r) + (-1/4)*sqrt(2)*dr*cens*(lim - f)/r^(3/2))/sqrt(pi) + 1.0*exp((-1/2)*(dv - f)^2/r)*((-1/2)*sqrt(2)*df*cens/sqrt(r) + (-1/4)*sqrt(2)*dr*(dv - f)*cens/r^(3/2))/sqrt(pi))/(-0.5*(1 + erf((1/2)*sqrt(2)*cens*(lim - f)/sqrt(r))) + 0.5*(1 + erf((1/2)*sqrt(2)*(dv - f)*cens/sqrt(r)))) + 1.0*exp((-1/2)*(lim - f)^2/r)*((-1/2)*sqrt(2)*df*cens/sqrt(r) + (-1/4)*sqrt(2)*dr*cens*(lim - f)/r^(3/2))/(sqrt(pi)*(1 - 0.5*(1 + erf((1/2)*sqrt(2)*cens*(lim - f)/sqrt(r)))))}))

rx_expr_0~dv-f
rx_expr_1~lim-f
rx_expr_2~sqrt(2)
rx_expr_3~sqrt(r)
rx_expr_4~r^(1.5)
rx_expr_5~sqrt(pi)
rx_expr_6~(0.5)*rx_expr_2
rx_expr_7~(-0.5)*rx_expr_2
rx_expr_8~(-0.25)*rx_expr_2
rx_expr_9~rx_expr_8*dr
rx_expr_10~rx_expr_7*df
rx_expr_11~rx_expr_6*cens
rx_expr_12~rx_expr_9*cens
rx_expr_13~rx_expr_10*cens
rx_expr_15~rx_expr_11*(rx_expr_1)
rx_expr_16~rx_expr_13/rx_expr_3
rx_expr_18~rx_expr_12*(rx_expr_1)
rx_expr_20~rx_expr_15/rx_expr_3
rx_expr_22~rx_expr_18/rx_expr_4
rx_expr_23~erf(rx_expr_20)
rx_expr_24~1+rx_expr_23
ll=(-exp((-0.5)*((rx_expr_1)*(rx_expr_1))/r)*(rx_expr_16+rx_expr_22)/rx_expr_5+exp((-0.5)*((rx_expr_0)*(rx_expr_0))/r)*(rx_expr_16+rx_expr_9*(rx_expr_0)*cens/rx_expr_4)/rx_expr_5)/(-0.5*(rx_expr_24)+0.5*(1+erf(rx_expr_6*(rx_expr_0)*cens/rx_expr_3)))+exp((-0.5)*((rx_expr_1)*(rx_expr_1))/r)*(rx_expr_16+rx_expr_22)/(rx_expr_5*(1-0.5*(rx_expr_24)))

rxOptExpr(x)
                    */
                    double rx_expr_0 =limDv-f;
                    double rx_expr_1 =lim-f;
                    double rx_expr_2 =M_SQRT2;
                    double rx_expr_3 =sqrt(r);
                    double rx_expr_4 =R_pow(r,(1.5));
                    double rx_expr_5 =M_SQRT_PI;
                    double rx_expr_6 =(0.5)*rx_expr_2;
                    double rx_expr_7 =(-0.5)*rx_expr_2;
                    double rx_expr_8 =(-0.25)*rx_expr_2;
                    double rx_expr_9 =rx_expr_8*dr;
                    double rx_expr_10 =rx_expr_7*df;
                    double rx_expr_11 =rx_expr_6*cens;
                    double rx_expr_12 =rx_expr_9*cens;
                    double rx_expr_13 =rx_expr_10*cens;
                    double rx_expr_15 =rx_expr_11*(rx_expr_1);
                    double rx_expr_16 =rx_expr_13/_safe_zero(rx_expr_3);
                    double rx_expr_18 =rx_expr_12*(rx_expr_1);
                    double rx_expr_20 =rx_expr_15/_safe_zero(rx_expr_3);
                    double rx_expr_22 =rx_expr_18/_safe_zero(rx_expr_4);
                    double rx_expr_23 =erf(rx_expr_20);
                    double rx_expr_24 =1+rx_expr_23;
    return  (-exp((-0.5)*((rx_expr_1)*(rx_expr_1))/_safe_zero(r))*(rx_expr_16+rx_expr_22)/_safe_zero(rx_expr_5)+exp((-0.5)*((rx_expr_0)*(rx_expr_0))/_safe_zero(r))*(rx_expr_16+rx_expr_9*(rx_expr_0)*cens/_safe_zero(rx_expr_4))/_safe_zero(rx_expr_5))/_safe_zero((-0.5*(rx_expr_24)+0.5*(1+erf(rx_expr_6*(rx_expr_0)*cens/_safe_zero(rx_expr_3)))))+exp((-0.5)*((rx_expr_1)*(rx_expr_1))/_safe_zero(r))*(rx_expr_16+rx_expr_22)/_safe_zero((rx_expr_5*(1-0.5*(rx_expr_24))));
    } else {
      // M3 method
      // logLik = log(phi((QL-f(x)/sqrt(g(x)))))
      // logLik = log(1/2*(1+erf((cens*(dv-f(x)))/sqrt(g(x))))/sqrt(2))
      // > D(S("log(1/2*(1+erf((cens*(dv-f(x)))/sqrt(g(x))/M_SQRT2)))"),"x")
      // (Mul) 2*exp(-(dv - f(x))^2*cens^2/(g(x)*M_SQRT2^2))*(-Derivative(f(x), x)*cens/(sqrt(g(x))*M_SQRT2) + (-1/2)*Derivative(g(x), x)*(limDv - f(x))*cens/(g(x)^(3/2)*M_SQRT2))/(sqrt(pi)*(1 + erf((limDv - f(x))*cens/(sqrt(g(x))*M_SQRT2))))
      // 2*exp(-(limDv - f)^2*cens^2/(r*M_SQRT2^2))*(-df*cens/(sqrt(r)*M_SQRT2) + (-0.5)*dr*(limDv - f)*cens/(r^(1.5)*M_SQRT2))/(sqrt(pi)*(1 + erf((limDv - f)*cens/(sqrt(r)*M_SQRT2))))
      double rx_expr_0=limDv-f;
      double rx_expr_1=_safe_sqrt(r);
      double rx_expr_2=rx_expr_1*M_SQRT2;
      return  2*exp(-(rx_expr_0*rx_expr_0)/_safe_zero(r*2))*(-df*cens/_safe_zero(rx_expr_2)-0.5*dr*rx_expr_0*cens/_safe_zero(R_pow(r,1.5)*M_SQRT2))/(M_SQRT_PI*(1+erf(rx_expr_0*cens/_safe_zero(rx_expr_2))));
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
      double logCum1 = R::pt(cens*(limDv-f)/sd, nu, 1, 1);
      double logCum2 = R::pt(cens*(lim - f)/sd, nu, 1, 1);
      double logTail = R::pt(cens*(lim - f)/sd, nu, 0, 1);
      updateCensFlag(censFlagM4);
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
      double z1 = cens*(limDv - f)/sd;
      double z2 = cens*(lim - f)/sd;
      double dz1 = dz(limDv, cens);
      double dz2 = dz(lim, cens);
      double t1 = R::pt(z1, nu, 1, 0);
      double t2 = R::pt(z2, nu, 1, 0);
      double upper2 = R::pt(z2, nu, 0, 0);
      double pdf1 = R::dt(z1, nu, 0);
      double pdf2 = R::dt(z2, nu, 0);
      return (pdf1*dz1 - pdf2*dz2)/_safe_zero(t1 - t2) +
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
// (order<3 fills only 0..4).  These are the second/third derivatives the analytic FOCEI
// gradient/covariance (and the exact censored inner Laplace Hessian) need -- the pieces
// dCensNormal1 (first derivative) does not provide.  cens/limDv/lim/f/r follow doCensNormal1.
//
// DERIVED + VERIFIED by tools/genCensPartials.R (symengine D of rho, rxOptExpr CSE, then
// translated to C, with the normal CDF via Rf_pnorm5 -- 1+erf/1-erf rewritten to
// 2*Phi(+/-sqrt2*.) so the deep-tail cancellation of the erf form is avoided and the function
// is numerically robust for ALL z, IN C (thread-safe for the inner problem)).  M2 uses the
// UPPER tail 1-Phi(z) = Phi(-z) to match doCensNormal1's pnorm5(z,lower=0).  Validated vs
// numDeriv of doCensNormal1 in f,r across M2/M3/M4, both cens signs, |z| up to ~14, no
// non-finite outputs.  Regenerate with that script; do NOT hand-edit.
static inline void censNormalPartials(double cens, double limDv, double lim,
                                      double f, double r, int order, double* out) {
  double dv = limDv;
  int hasFin = (R_FINITE(lim) && !ISNA(lim));
  if (cens == 0.0 && hasFin) {            // M2
    if (lim <= dv) {
      double rx_expr_0 = (dv - f);
      double rx_expr_2 = 1.414213562373095;
      double rx_expr_3 = sqrt(r);
      double rx_expr_6 = sqrt(M_PI);
      double rx_expr_7 = rx_expr_2;
      double rx_expr_10 = (0.500000000000000 * rx_expr_2);
      double rx_expr_15 = (rx_expr_10 * (((-f) + lim)));
      double rx_expr_16 = (((((-f) + lim)) * (((-f) + lim))));
      double rx_expr_17 = (-0.500000000000000 * rx_expr_16);
      double rx_expr_18 = (rx_expr_15 / _safe_zero(rx_expr_3));
      double rx_expr_20 = (rx_expr_17 / _safe_zero(r));
      double rx_expr_21 = erf(rx_expr_18);
      double rx_expr_22 = exp(rx_expr_20);
      double rx_expr_23 = (2.0*Rf_pnorm5((-M_SQRT2)*(rx_expr_18), 0.0, 1.0, 1, 0));
      double rx_expr_24 = (rx_expr_7 * rx_expr_22);
      out[0] = (((-(rx_expr_0)) / _safe_zero(r)) + (rx_expr_24 / _safe_zero((((rx_expr_3 * rx_expr_6) * (rx_expr_23))))));
      double rx_expr_1 = R_pow(r, -1.000000000000000);
      double rx_expr_4 = R_pow(r, 1.500000000000000);
      double rx_expr_8 = (((r) * (r)));
      double rx_expr_9 = (0.500000000000000 * rx_expr_2);
      double rx_expr_12 = (rx_expr_4 * rx_expr_6);
      double rx_expr_25 = (rx_expr_9 * rx_expr_22);
      double rx_expr_26 = (rx_expr_12 * (rx_expr_23));
      out[1] = ((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) / _safe_zero(rx_expr_8)) + ((rx_expr_25 * (((-f) + lim))) / _safe_zero((rx_expr_26)))) + (0.500000000000000 * rx_expr_1));
      double rx_expr_19 = exp(((-rx_expr_16) / _safe_zero(r)));
      out[2] = ((((-2.000000000000000 * rx_expr_19) / _safe_zero((((r * M_PI) * (((rx_expr_23) * (rx_expr_23))))))) + ((rx_expr_24 * (((-f) + lim))) / _safe_zero((rx_expr_26)))) + rx_expr_1);
      double rx_expr_5 = R_pow(r, 2.500000000000000);
      double rx_expr_13 = (rx_expr_5 * rx_expr_6);
      double rx_expr_27 = (rx_expr_13 * (rx_expr_23));
      out[3] = (((((rx_expr_0) / _safe_zero(rx_expr_8)) - (rx_expr_25 / _safe_zero((rx_expr_26)))) - ((rx_expr_19 * (((-f) + lim))) / _safe_zero((((rx_expr_8 * M_PI) * (((rx_expr_23) * (rx_expr_23)))))))) + ((rx_expr_25 * rx_expr_16) / _safe_zero((rx_expr_27))));
      double rx_expr_11 = ((((r) * (r)) * (r)));
      out[4] = ((((((((rx_expr_0) * (rx_expr_0))) / _safe_zero(rx_expr_11)) - (((0.500000000000000 * rx_expr_19) * rx_expr_16) / _safe_zero((((rx_expr_11 * M_PI) * (((rx_expr_23) * (rx_expr_23)))))))) + ((((0.250000000000000 * rx_expr_2) * rx_expr_22) * ((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))))) / _safe_zero((((R_pow(r, 3.500000000000000) * rx_expr_6) * (rx_expr_23)))))) - ((((0.750000000000000 * rx_expr_2) * rx_expr_22) * (((-f) + lim))) / _safe_zero((rx_expr_27)))) - (0.500000000000000 * R_pow(r, -2.000000000000000)));
      if (order >= 3) {
        double rx_expr_1 = 1.414213562373095;
        double rx_expr_2 = R_pow(r, 1.500000000000000);
        double rx_expr_3 = sqrt(r);
        double rx_expr_4 = R_pow(r, 2.500000000000000);
        double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
        double rx_expr_8 = sqrt(M_PI);
        double rx_expr_9 = rx_expr_1;
        double rx_expr_10 = (((r) * (r)));
        double rx_expr_13 = (rx_expr_10 * M_PI);
        double rx_expr_14 = (0.500000000000000 * rx_expr_1);
        double rx_expr_16 = (rx_expr_4 * rx_expr_8);
        double rx_expr_22 = (rx_expr_14 * (((-f) + lim)));
        double rx_expr_23 = (((((-f) + lim)) * (((-f) + lim))));
        double rx_expr_24 = (-1.500000000000000 * rx_expr_23);
        double rx_expr_25 = (rx_expr_22 / _safe_zero(rx_expr_3));
        double rx_expr_26 = (-0.500000000000000 * rx_expr_23);
        double rx_expr_27 = exp(((-rx_expr_23) / _safe_zero(r)));
        double rx_expr_28 = (rx_expr_24 / _safe_zero(r));
        double rx_expr_29 = (rx_expr_26 / _safe_zero(r));
        double rx_expr_31 = erf(rx_expr_25);
        double rx_expr_32 = exp(rx_expr_28);
        double rx_expr_33 = (2.0*Rf_pnorm5((-M_SQRT2)*(rx_expr_25), 0.0, 1.0, 1, 0));
        double rx_expr_34 = exp(rx_expr_29);
        double rx_expr_36 = (rx_expr_9 * rx_expr_34);
        double rx_expr_38 = (rx_expr_16 * (rx_expr_33));
        out[5] = ((((((4.000000000000000 * rx_expr_1) * rx_expr_32) / _safe_zero((((rx_expr_2 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33))))))) - (rx_expr_36 / _safe_zero((((rx_expr_2 * rx_expr_8) * (rx_expr_33)))))) - (((6.000000000000000 * rx_expr_27) * (((-f) + lim))) / _safe_zero(((rx_expr_13 * (((rx_expr_33) * (rx_expr_33)))))))) + ((rx_expr_36 * rx_expr_23) / _safe_zero((rx_expr_38))));
        double rx_expr_5 = R_pow(r, 3.500000000000000);
        double rx_expr_11 = (0.500000000000000 * rx_expr_1);
        double rx_expr_12 = (1.500000000000000 * rx_expr_1);
        double rx_expr_15 = ((((r) * (r)) * (r)));
        double rx_expr_17 = (rx_expr_15 * M_PI);
        double rx_expr_18 = (rx_expr_5 * rx_expr_8);
        double rx_expr_30 = ((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))));
        double rx_expr_37 = (rx_expr_12 * rx_expr_34);
        double rx_expr_39 = (rx_expr_18 * (rx_expr_33));
        out[6] = (((((((2.000000000000000 * rx_expr_27) / _safe_zero(((rx_expr_13 * (((rx_expr_33) * (rx_expr_33))))))) - (((3.000000000000000 * rx_expr_27) * rx_expr_23) / _safe_zero(((rx_expr_17 * (((rx_expr_33) * (rx_expr_33)))))))) + (((rx_expr_11 * rx_expr_34) * rx_expr_30) / _safe_zero((rx_expr_39)))) + ((((2.000000000000000 * rx_expr_1) * rx_expr_32) * (((-f) + lim))) / _safe_zero((((rx_expr_4 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33)))))))) - ((rx_expr_37 * (((-f) + lim))) / _safe_zero((rx_expr_38)))) - R_pow(r, -2.000000000000000));
        double rx_expr_0 = (dv - f);
        double rx_expr_6 = R_pow(r, 4.500000000000000);
        double rx_expr_19 = (rx_expr_6 * rx_expr_8);
        double rx_expr_20 = (((((r) * (r)) * (r)) * (r)));
        double rx_expr_21 = (rx_expr_20 * M_PI);
        double rx_expr_35 = (((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))));
        double rx_expr_40 = (rx_expr_19 * (rx_expr_33));
        out[7] = ((((((((-2.000000000000000 * (rx_expr_0)) / _safe_zero(rx_expr_15)) + (((0.750000000000000 * rx_expr_1) * rx_expr_34) / _safe_zero((rx_expr_38)))) - (((1.500000000000000 * rx_expr_27) * rx_expr_30) / _safe_zero(((rx_expr_21 * (((rx_expr_33) * (rx_expr_33)))))))) + (((2.500000000000000 * rx_expr_27) * (((-f) + lim))) / _safe_zero(((rx_expr_17 * (((rx_expr_33) * (rx_expr_33)))))))) + ((((0.250000000000000 * rx_expr_1) * rx_expr_34) * rx_expr_35) / _safe_zero((rx_expr_40)))) + (((rx_expr_9 * rx_expr_32) * rx_expr_23) / _safe_zero((((rx_expr_5 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33)))))))) - ((rx_expr_37 * rx_expr_23) / _safe_zero((rx_expr_39))));
        out[8] = (((((((((-3.000000000000000 * (((rx_expr_0) * (rx_expr_0)))) / _safe_zero(rx_expr_20)) - (((0.750000000000000 * rx_expr_27) * rx_expr_35) / _safe_zero((((((((((r) * (r)) * (r)) * (r)) * (r))) * M_PI) * (((rx_expr_33) * (rx_expr_33)))))))) + (((2.250000000000000 * rx_expr_27) * rx_expr_23) / _safe_zero(((rx_expr_21 * (((rx_expr_33) * (rx_expr_33)))))))) + ((((0.125000000000000 * rx_expr_1) * rx_expr_34) * ((((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))))) / _safe_zero((((R_pow(r, 5.500000000000000) * rx_expr_8) * (rx_expr_33)))))) + (((rx_expr_11 * rx_expr_32) * rx_expr_30) / _safe_zero((((rx_expr_6 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33)))))))) - ((((1.250000000000000 * rx_expr_1) * rx_expr_34) * rx_expr_30) / _safe_zero((rx_expr_40)))) + ((((1.875000000000000 * rx_expr_1) * rx_expr_34) * (((-f) + lim))) / _safe_zero((rx_expr_39)))) + R_pow(r, -3.000000000000000));
      }
    } else {
      double rx_expr_0 = (dv - f);
      double rx_expr_2 = 1.414213562373095;
      double rx_expr_3 = sqrt(r);
      double rx_expr_6 = sqrt(M_PI);
      double rx_expr_7 = rx_expr_2;
      double rx_expr_10 = (0.500000000000000 * rx_expr_2);
      double rx_expr_15 = (rx_expr_10 * (((-f) + lim)));
      double rx_expr_16 = (((((-f) + lim)) * (((-f) + lim))));
      double rx_expr_17 = (-0.500000000000000 * rx_expr_16);
      double rx_expr_18 = (rx_expr_15 / _safe_zero(rx_expr_3));
      double rx_expr_20 = (rx_expr_17 / _safe_zero(r));
      double rx_expr_21 = erf(rx_expr_18);
      double rx_expr_22 = exp(rx_expr_20);
      double rx_expr_23 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_18), 0.0, 1.0, 1, 0));
      double rx_expr_24 = (rx_expr_7 * rx_expr_22);
      out[0] = (((-(rx_expr_0)) / _safe_zero(r)) - (rx_expr_24 / _safe_zero((((rx_expr_3 * rx_expr_6) * (rx_expr_23))))));
      double rx_expr_1 = R_pow(r, -1.000000000000000);
      double rx_expr_4 = R_pow(r, 1.500000000000000);
      double rx_expr_8 = (((r) * (r)));
      double rx_expr_9 = (0.500000000000000 * rx_expr_2);
      double rx_expr_12 = (rx_expr_4 * rx_expr_6);
      double rx_expr_25 = (rx_expr_9 * rx_expr_22);
      double rx_expr_26 = (rx_expr_12 * (rx_expr_23));
      out[1] = ((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) / _safe_zero(rx_expr_8)) - ((rx_expr_25 * (((-f) + lim))) / _safe_zero((rx_expr_26)))) + (0.500000000000000 * rx_expr_1));
      double rx_expr_19 = exp(((-rx_expr_16) / _safe_zero(r)));
      out[2] = ((((-2.000000000000000 * rx_expr_19) / _safe_zero((((r * M_PI) * (((rx_expr_23) * (rx_expr_23))))))) - ((rx_expr_24 * (((-f) + lim))) / _safe_zero((rx_expr_26)))) + rx_expr_1);
      double rx_expr_5 = R_pow(r, 2.500000000000000);
      double rx_expr_13 = (rx_expr_5 * rx_expr_6);
      double rx_expr_27 = (rx_expr_13 * (rx_expr_23));
      out[3] = (((((rx_expr_0) / _safe_zero(rx_expr_8)) + (rx_expr_25 / _safe_zero((rx_expr_26)))) - ((rx_expr_19 * (((-f) + lim))) / _safe_zero((((rx_expr_8 * M_PI) * (((rx_expr_23) * (rx_expr_23)))))))) - ((rx_expr_25 * rx_expr_16) / _safe_zero((rx_expr_27))));
      double rx_expr_11 = ((((r) * (r)) * (r)));
      out[4] = ((((((((rx_expr_0) * (rx_expr_0))) / _safe_zero(rx_expr_11)) - (((0.500000000000000 * rx_expr_19) * rx_expr_16) / _safe_zero((((rx_expr_11 * M_PI) * (((rx_expr_23) * (rx_expr_23)))))))) - ((((0.250000000000000 * rx_expr_2) * rx_expr_22) * ((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))))) / _safe_zero((((R_pow(r, 3.500000000000000) * rx_expr_6) * (rx_expr_23)))))) + ((((0.750000000000000 * rx_expr_2) * rx_expr_22) * (((-f) + lim))) / _safe_zero((rx_expr_27)))) - (0.500000000000000 * R_pow(r, -2.000000000000000)));
      if (order >= 3) {
        double rx_expr_1 = 1.414213562373095;
        double rx_expr_2 = R_pow(r, 1.500000000000000);
        double rx_expr_3 = sqrt(r);
        double rx_expr_4 = R_pow(r, 2.500000000000000);
        double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
        double rx_expr_8 = sqrt(M_PI);
        double rx_expr_9 = rx_expr_1;
        double rx_expr_10 = (((r) * (r)));
        double rx_expr_13 = (rx_expr_10 * M_PI);
        double rx_expr_14 = (0.500000000000000 * rx_expr_1);
        double rx_expr_16 = (rx_expr_4 * rx_expr_8);
        double rx_expr_22 = (rx_expr_14 * (((-f) + lim)));
        double rx_expr_23 = (((((-f) + lim)) * (((-f) + lim))));
        double rx_expr_24 = (-1.500000000000000 * rx_expr_23);
        double rx_expr_25 = (rx_expr_22 / _safe_zero(rx_expr_3));
        double rx_expr_26 = (-0.500000000000000 * rx_expr_23);
        double rx_expr_27 = exp(((-rx_expr_23) / _safe_zero(r)));
        double rx_expr_28 = (rx_expr_24 / _safe_zero(r));
        double rx_expr_29 = (rx_expr_26 / _safe_zero(r));
        double rx_expr_31 = erf(rx_expr_25);
        double rx_expr_32 = exp(rx_expr_28);
        double rx_expr_33 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_25), 0.0, 1.0, 1, 0));
        double rx_expr_34 = exp(rx_expr_29);
        double rx_expr_36 = (rx_expr_9 * rx_expr_34);
        double rx_expr_38 = (rx_expr_16 * (rx_expr_33));
        out[5] = ((((((-4.000000000000000 * rx_expr_1) * rx_expr_32) / _safe_zero((((rx_expr_2 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33))))))) + (rx_expr_36 / _safe_zero((((rx_expr_2 * rx_expr_8) * (rx_expr_33)))))) - (((6.000000000000000 * rx_expr_27) * (((-f) + lim))) / _safe_zero(((rx_expr_13 * (((rx_expr_33) * (rx_expr_33)))))))) - ((rx_expr_36 * rx_expr_23) / _safe_zero((rx_expr_38))));
        double rx_expr_5 = R_pow(r, 3.500000000000000);
        double rx_expr_11 = (0.500000000000000 * rx_expr_1);
        double rx_expr_12 = (1.500000000000000 * rx_expr_1);
        double rx_expr_15 = ((((r) * (r)) * (r)));
        double rx_expr_17 = (rx_expr_15 * M_PI);
        double rx_expr_18 = (rx_expr_5 * rx_expr_8);
        double rx_expr_30 = ((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))));
        double rx_expr_37 = (rx_expr_12 * rx_expr_34);
        double rx_expr_39 = (rx_expr_18 * (rx_expr_33));
        out[6] = (((((((2.000000000000000 * rx_expr_27) / _safe_zero(((rx_expr_13 * (((rx_expr_33) * (rx_expr_33))))))) - (((3.000000000000000 * rx_expr_27) * rx_expr_23) / _safe_zero(((rx_expr_17 * (((rx_expr_33) * (rx_expr_33)))))))) - (((rx_expr_11 * rx_expr_34) * rx_expr_30) / _safe_zero((rx_expr_39)))) - ((((2.000000000000000 * rx_expr_1) * rx_expr_32) * (((-f) + lim))) / _safe_zero((((rx_expr_4 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33)))))))) + ((rx_expr_37 * (((-f) + lim))) / _safe_zero((rx_expr_38)))) - R_pow(r, -2.000000000000000));
        double rx_expr_0 = (dv - f);
        double rx_expr_6 = R_pow(r, 4.500000000000000);
        double rx_expr_19 = (rx_expr_6 * rx_expr_8);
        double rx_expr_20 = (((((r) * (r)) * (r)) * (r)));
        double rx_expr_21 = (rx_expr_20 * M_PI);
        double rx_expr_35 = (((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))));
        double rx_expr_40 = (rx_expr_19 * (rx_expr_33));
        out[7] = ((((((((-2.000000000000000 * (rx_expr_0)) / _safe_zero(rx_expr_15)) - (((0.750000000000000 * rx_expr_1) * rx_expr_34) / _safe_zero((rx_expr_38)))) - (((1.500000000000000 * rx_expr_27) * rx_expr_30) / _safe_zero(((rx_expr_21 * (((rx_expr_33) * (rx_expr_33)))))))) + (((2.500000000000000 * rx_expr_27) * (((-f) + lim))) / _safe_zero(((rx_expr_17 * (((rx_expr_33) * (rx_expr_33)))))))) - ((((0.250000000000000 * rx_expr_1) * rx_expr_34) * rx_expr_35) / _safe_zero((rx_expr_40)))) - (((rx_expr_9 * rx_expr_32) * rx_expr_23) / _safe_zero((((rx_expr_5 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33)))))))) + ((rx_expr_37 * rx_expr_23) / _safe_zero((rx_expr_39))));
        out[8] = (((((((((-3.000000000000000 * (((rx_expr_0) * (rx_expr_0)))) / _safe_zero(rx_expr_20)) - (((0.750000000000000 * rx_expr_27) * rx_expr_35) / _safe_zero((((((((((r) * (r)) * (r)) * (r)) * (r))) * M_PI) * (((rx_expr_33) * (rx_expr_33)))))))) + (((2.250000000000000 * rx_expr_27) * rx_expr_23) / _safe_zero(((rx_expr_21 * (((rx_expr_33) * (rx_expr_33)))))))) - ((((0.125000000000000 * rx_expr_1) * rx_expr_34) * ((((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))))) / _safe_zero((((R_pow(r, 5.500000000000000) * rx_expr_8) * (rx_expr_33)))))) - (((rx_expr_11 * rx_expr_32) * rx_expr_30) / _safe_zero((((rx_expr_6 * rx_expr_7) * ((((rx_expr_33) * (rx_expr_33)) * (rx_expr_33)))))))) + ((((1.250000000000000 * rx_expr_1) * rx_expr_34) * rx_expr_30) / _safe_zero((rx_expr_40)))) - ((((1.875000000000000 * rx_expr_1) * rx_expr_34) * (((-f) + lim))) / _safe_zero((rx_expr_39)))) + R_pow(r, -3.000000000000000));
      }
    }
  } else if (hasFin) {                    // M4
    double rx_expr_0 = (dv - f);
    double rx_expr_1 = 1.414213562373095;
    double rx_expr_2 = sqrt(r);
    double rx_expr_6 = sqrt(M_PI);
    double rx_expr_7 = (0.500000000000000 * rx_expr_1);
    double rx_expr_9 = (0.500000000000000 * rx_expr_1);
    double rx_expr_12 = (((cens) * (cens)));
    double rx_expr_13 = (rx_expr_2 * rx_expr_6);
    double rx_expr_17 = (rx_expr_9 * cens);
    double rx_expr_19 = (rx_expr_9 * (rx_expr_0));
    double rx_expr_20 = (-0.500000000000000 * rx_expr_12);
    double rx_expr_22 = (((((-f) + lim)) * (((-f) + lim))));
    double rx_expr_23 = (rx_expr_19 * cens);
    double rx_expr_25 = (rx_expr_17 * (((-f) + lim)));
    double rx_expr_26 = (rx_expr_23 / _safe_zero(rx_expr_2));
    double rx_expr_28 = (rx_expr_25 / _safe_zero(rx_expr_2));
    double rx_expr_29 = erf(rx_expr_26);
    double rx_expr_30 = erf(rx_expr_28);
    double rx_expr_31 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_26), 0.0, 1.0, 1, 0));
    double rx_expr_33 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_28), 0.0, 1.0, 1, 0));
    double rx_expr_35 = (rx_expr_20 * rx_expr_22);
    double rx_expr_36 = (0.500000000000000 * (rx_expr_31));
    double rx_expr_38 = (rx_expr_35 / _safe_zero(r));
    double rx_expr_39 = (0.500000000000000 * (rx_expr_33));
    double rx_expr_41 = (1.000000000000000 - rx_expr_39);
    double rx_expr_42 = exp(rx_expr_38);
    double rx_expr_45 = (rx_expr_7 * rx_expr_42);
    double rx_expr_53 = (rx_expr_45 * cens);
    double rx_expr_61 = (rx_expr_53 / _safe_zero((rx_expr_13)));
    out[0] = (-(((((rx_expr_61 - (((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_13))))) / _safe_zero((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)))) - (rx_expr_53 / _safe_zero(((rx_expr_13 * (rx_expr_41))))))));
    double rx_expr_3 = R_pow(r, 1.500000000000000);
    double rx_expr_8 = (0.250000000000000 * rx_expr_1);
    double rx_expr_14 = (rx_expr_3 * rx_expr_6);
    double rx_expr_47 = (rx_expr_8 * rx_expr_42);
    double rx_expr_51 = (rx_expr_14 * (rx_expr_41));
    double rx_expr_54 = (rx_expr_47 * cens);
    double rx_expr_57 = (rx_expr_54 * (((-f) + lim)));
    double rx_expr_66 = (rx_expr_57 / _safe_zero((rx_expr_14)));
    out[1] = (-(((((rx_expr_66 - ((((rx_expr_8 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_14))))) / _safe_zero((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)))) - (rx_expr_57 / _safe_zero((rx_expr_51))))));
    double rx_expr_21 = ((((cens) * (cens)) * (cens)));
    double rx_expr_37 = exp((((-rx_expr_12) * rx_expr_22) / _safe_zero(r)));
    double rx_expr_60 = (rx_expr_45 * rx_expr_21);
    double rx_expr_65 = (rx_expr_60 * (((-f) + lim)));
    out[2] = (-((((((-((((rx_expr_61 - (((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_13))))) * ((rx_expr_61 - (((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_13)))))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)) * (((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)))))) + ((((rx_expr_65 / _safe_zero((rx_expr_14))) - ((((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_21) / _safe_zero((rx_expr_14))))) / _safe_zero((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36))))) + (((0.500000000000000 * rx_expr_37) * rx_expr_12) / _safe_zero((((r * M_PI) * (((rx_expr_41) * (rx_expr_41)))))))) - (rx_expr_65 / _safe_zero((rx_expr_51))))));
    double rx_expr_4 = R_pow(r, 2.500000000000000);
    double rx_expr_15 = (rx_expr_4 * rx_expr_6);
    double rx_expr_52 = (rx_expr_15 * (rx_expr_41));
    double rx_expr_62 = (rx_expr_47 * rx_expr_21);
    out[3] = (-((((((((((((((-0.250000000000000 * rx_expr_1) * rx_expr_42) * cens) / _safe_zero((rx_expr_14))) + (((rx_expr_8 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_14)))) + ((rx_expr_62 * rx_expr_22) / _safe_zero((rx_expr_15)))) - ((((rx_expr_8 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_21) / _safe_zero((rx_expr_15))))) / _safe_zero((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)))) - ((((rx_expr_66 - ((((rx_expr_8 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_14))))) * ((rx_expr_61 - (((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_13)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)) * (((-0.500000000000000 * (rx_expr_33)) + rx_expr_36))))))) + (rx_expr_54 / _safe_zero((rx_expr_51)))) + ((((0.250000000000000 * rx_expr_37) * rx_expr_12) * (((-f) + lim))) / _safe_zero(((((((r) * (r))) * M_PI) * (((rx_expr_41) * (rx_expr_41)))))))) - ((rx_expr_62 * rx_expr_22) / _safe_zero((rx_expr_52))))));
    double rx_expr_5 = R_pow(r, 3.500000000000000);
    double rx_expr_10 = (0.125000000000000 * rx_expr_1);
    double rx_expr_11 = (0.375000000000000 * rx_expr_1);
    double rx_expr_16 = (rx_expr_5 * rx_expr_6);
    double rx_expr_27 = ((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))));
    double rx_expr_48 = (rx_expr_10 * rx_expr_42);
    double rx_expr_49 = (rx_expr_11 * rx_expr_42);
    double rx_expr_55 = (rx_expr_49 * cens);
    double rx_expr_58 = (rx_expr_55 * (((-f) + lim)));
    double rx_expr_63 = (rx_expr_48 * rx_expr_21);
    double rx_expr_69 = (rx_expr_63 * rx_expr_27);
    out[4] = (-(((((((-((((rx_expr_66 - ((((rx_expr_8 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_14))))) * ((rx_expr_66 - ((((rx_expr_8 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_14)))))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)) * (((-0.500000000000000 * (rx_expr_33)) + rx_expr_36)))))) + ((((((rx_expr_69 / _safe_zero((rx_expr_16))) - ((((rx_expr_10 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_21) / _safe_zero((rx_expr_16)))) - (rx_expr_58 / _safe_zero((rx_expr_15)))) + ((((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_12) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_15))))) / _safe_zero((((-0.500000000000000 * (rx_expr_33)) + rx_expr_36))))) + ((((0.125000000000000 * rx_expr_37) * rx_expr_12) * rx_expr_22) / _safe_zero((((((((r) * (r)) * (r))) * M_PI) * (((rx_expr_41) * (rx_expr_41)))))))) - (rx_expr_69 / _safe_zero(((rx_expr_16 * (rx_expr_41)))))) + (rx_expr_58 / _safe_zero((rx_expr_52))))));
    if (order >= 3) {
      double rx_expr_0 = (dv - f);
      double rx_expr_1 = 1.414213562373095;
      double rx_expr_2 = sqrt(r);
      double rx_expr_3 = R_pow(r, 1.500000000000000);
      double rx_expr_4 = R_pow(r, 2.500000000000000);
      double rx_expr_7 = sqrt(M_PI);
      double rx_expr_8 = R_pow(M_PI, 1.500000000000000);
      double rx_expr_10 = (((r) * (r)));
      double rx_expr_11 = (0.500000000000000 * rx_expr_1);
      double rx_expr_12 = (rx_expr_10 * M_PI);
      double rx_expr_15 = (0.500000000000000 * rx_expr_1);
      double rx_expr_22 = (((cens) * (cens)));
      double rx_expr_23 = (rx_expr_2 * rx_expr_7);
      double rx_expr_24 = (rx_expr_3 * rx_expr_7);
      double rx_expr_25 = (rx_expr_4 * rx_expr_7);
      double rx_expr_31 = (rx_expr_15 * cens);
      double rx_expr_33 = (rx_expr_15 * (rx_expr_0));
      double rx_expr_35 = (-0.500000000000000 * rx_expr_22);
      double rx_expr_36 = ((((cens) * (cens)) * (cens)));
      double rx_expr_37 = (-1.500000000000000 * rx_expr_22);
      double rx_expr_38 = (((((-f) + lim)) * (((-f) + lim))));
      double rx_expr_39 = (rx_expr_33 * cens);
      double rx_expr_41 = (rx_expr_31 * (((-f) + lim)));
      double rx_expr_43 = (((((cens) * (cens)) * (cens)) * (cens)));
      double rx_expr_44 = (rx_expr_39 / _safe_zero(rx_expr_2));
      double rx_expr_46 = (rx_expr_41 / _safe_zero(rx_expr_2));
      double rx_expr_47 = ((((((cens) * (cens)) * (cens)) * (cens)) * (cens)));
      double rx_expr_48 = erf(rx_expr_44);
      double rx_expr_49 = erf(rx_expr_46);
      double rx_expr_50 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_44), 0.0, 1.0, 1, 0));
      double rx_expr_52 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_46), 0.0, 1.0, 1, 0));
      double rx_expr_55 = (rx_expr_35 * rx_expr_38);
      double rx_expr_56 = (0.500000000000000 * (rx_expr_50));
      double rx_expr_57 = (rx_expr_37 * rx_expr_38);
      double rx_expr_58 = exp((((-rx_expr_22) * rx_expr_38) / _safe_zero(r)));
      double rx_expr_59 = (rx_expr_55 / _safe_zero(r));
      double rx_expr_60 = (rx_expr_57 / _safe_zero(r));
      double rx_expr_61 = (0.500000000000000 * (rx_expr_52));
      double rx_expr_63 = (1.000000000000000 - rx_expr_61);
      double rx_expr_64 = exp(rx_expr_59);
      double rx_expr_65 = exp(rx_expr_60);
      double rx_expr_72 = (rx_expr_11 * rx_expr_64);
      double rx_expr_83 = (rx_expr_25 * (rx_expr_63));
      double rx_expr_87 = (rx_expr_72 * cens);
      double rx_expr_100 = (rx_expr_72 * rx_expr_36);
      double rx_expr_101 = (rx_expr_87 / _safe_zero((rx_expr_23)));
      double rx_expr_110 = (rx_expr_100 * (((-f) + lim)));
      double rx_expr_114 = (rx_expr_72 * rx_expr_47);
      double rx_expr_124 = (rx_expr_110 / _safe_zero((rx_expr_24)));
      out[5] = (-(((((((((2.000000000000000 * (((((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))))) / _safe_zero(((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)))))) + (((((((((-0.500000000000000 * rx_expr_1) * rx_expr_64) * rx_expr_36) / _safe_zero((rx_expr_24))) + (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * rx_expr_36) / _safe_zero((rx_expr_24)))) + ((rx_expr_114 * rx_expr_38) / _safe_zero((rx_expr_25)))) - ((((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_47) / _safe_zero((rx_expr_25))))) / _safe_zero((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))) - (((3.000000000000000 * ((rx_expr_124 - ((((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_36) / _safe_zero((rx_expr_24)))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - (((rx_expr_11 * rx_expr_65) * rx_expr_36) / _safe_zero((((rx_expr_3 * rx_expr_8) * ((((rx_expr_63) * (rx_expr_63)) * (rx_expr_63)))))))) + (rx_expr_100 / _safe_zero(((rx_expr_24 * (rx_expr_63)))))) + ((((1.500000000000000 * rx_expr_58) * rx_expr_43) * (((-f) + lim))) / _safe_zero(((rx_expr_12 * (((rx_expr_63) * (rx_expr_63)))))))) - ((rx_expr_114 * rx_expr_38) / _safe_zero((rx_expr_83))))));
      double rx_expr_5 = R_pow(r, 3.500000000000000);
      double rx_expr_13 = (0.250000000000000 * rx_expr_1);
      double rx_expr_14 = (0.750000000000000 * rx_expr_1);
      double rx_expr_16 = ((((r) * (r)) * (r)));
      double rx_expr_26 = (rx_expr_5 * rx_expr_7);
      double rx_expr_27 = (rx_expr_16 * M_PI);
      double rx_expr_45 = ((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))));
      double rx_expr_74 = (rx_expr_13 * rx_expr_64);
      double rx_expr_75 = (rx_expr_14 * rx_expr_64);
      double rx_expr_85 = (rx_expr_26 * (rx_expr_63));
      double rx_expr_89 = (rx_expr_74 * cens);
      double rx_expr_94 = (rx_expr_89 * (((-f) + lim)));
      double rx_expr_102 = (rx_expr_75 * rx_expr_36);
      double rx_expr_103 = (rx_expr_74 * rx_expr_36);
      double rx_expr_111 = (rx_expr_102 * (((-f) + lim)));
      double rx_expr_112 = (rx_expr_94 / _safe_zero((rx_expr_24)));
      double rx_expr_115 = (rx_expr_74 * rx_expr_47);
      double rx_expr_134 = (rx_expr_115 * rx_expr_45);
      out[6] = (-(((((((((((((((rx_expr_134 / _safe_zero((rx_expr_26))) - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_47) / _safe_zero((rx_expr_26)))) - (rx_expr_111 / _safe_zero((rx_expr_25)))) + ((((rx_expr_14 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_36) / _safe_zero((rx_expr_25))))) / _safe_zero((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)))) + (((2.000000000000000 * ((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24)))))) * ((((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))))) / _safe_zero(((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - ((((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24))))) * ((rx_expr_124 - ((((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_36) / _safe_zero((rx_expr_24)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - (((2.000000000000000 * ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_64) * cens) / _safe_zero((rx_expr_24))) + (((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_24)))) + ((rx_expr_103 * rx_expr_38) / _safe_zero((rx_expr_25)))) - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_36) / _safe_zero((rx_expr_25)))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - (((0.500000000000000 * rx_expr_58) * rx_expr_22) / _safe_zero(((rx_expr_12 * (((rx_expr_63) * (rx_expr_63)))))))) + ((((0.750000000000000 * rx_expr_58) * rx_expr_43) * rx_expr_38) / _safe_zero(((rx_expr_27 * (((rx_expr_63) * (rx_expr_63)))))))) - (rx_expr_134 / _safe_zero((rx_expr_85)))) - ((((rx_expr_13 * rx_expr_65) * rx_expr_36) * (((-f) + lim))) / _safe_zero((((rx_expr_4 * rx_expr_8) * ((((rx_expr_63) * (rx_expr_63)) * (rx_expr_63)))))))) + (rx_expr_111 / _safe_zero((rx_expr_83))))));
      double rx_expr_6 = R_pow(r, 4.500000000000000);
      double rx_expr_17 = (0.375000000000000 * rx_expr_1);
      double rx_expr_18 = (0.125000000000000 * rx_expr_1);
      double rx_expr_28 = (rx_expr_6 * rx_expr_7);
      double rx_expr_29 = (((((r) * (r)) * (r)) * (r)));
      double rx_expr_34 = (rx_expr_29 * M_PI);
      double rx_expr_54 = (((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))));
      double rx_expr_77 = (rx_expr_17 * rx_expr_64);
      double rx_expr_78 = (rx_expr_18 * rx_expr_64);
      double rx_expr_86 = (rx_expr_28 * (rx_expr_63));
      double rx_expr_90 = (rx_expr_77 * cens);
      double rx_expr_95 = (rx_expr_90 * (((-f) + lim)));
      double rx_expr_104 = (rx_expr_78 * rx_expr_36);
      double rx_expr_113 = (rx_expr_95 / _safe_zero((rx_expr_25)));
      double rx_expr_116 = (rx_expr_78 * rx_expr_47);
      double rx_expr_127 = (rx_expr_104 * rx_expr_45);
      double rx_expr_135 = (rx_expr_127 / _safe_zero((rx_expr_26)));
      double rx_expr_136 = (rx_expr_116 * rx_expr_54);
      out[7] = (-((((((((((((((((((rx_expr_90 / _safe_zero((rx_expr_25))) - (((rx_expr_17 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_25)))) + (rx_expr_136 / _safe_zero((rx_expr_28)))) - ((((rx_expr_18 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_47) / _safe_zero((rx_expr_28)))) - ((rx_expr_102 * rx_expr_38) / _safe_zero((rx_expr_26)))) + ((((rx_expr_14 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_36) / _safe_zero((rx_expr_26))))) / _safe_zero((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)))) + (((2.000000000000000 * ((((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24))))) * ((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24)))))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))) / _safe_zero(((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - (((2.000000000000000 * ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_64) * cens) / _safe_zero((rx_expr_24))) + (((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_24)))) + ((rx_expr_103 * rx_expr_38) / _safe_zero((rx_expr_25)))) - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_36) / _safe_zero((rx_expr_25)))))) * ((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - ((((((rx_expr_135 - ((((rx_expr_18 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_36) / _safe_zero((rx_expr_26)))) - rx_expr_113) + ((((rx_expr_17 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_25))))) * ((rx_expr_101 - (((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_23)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) - (rx_expr_90 / _safe_zero((rx_expr_83)))) + ((((0.375000000000000 * rx_expr_58) * rx_expr_43) * rx_expr_45) / _safe_zero(((rx_expr_34 * (((rx_expr_63) * (rx_expr_63)))))))) - ((((0.625000000000000 * rx_expr_58) * rx_expr_22) * (((-f) + lim))) / _safe_zero(((rx_expr_27 * (((rx_expr_63) * (rx_expr_63)))))))) - (rx_expr_136 / _safe_zero((rx_expr_86)))) - ((((rx_expr_18 * rx_expr_65) * rx_expr_36) * rx_expr_38) / _safe_zero((((rx_expr_5 * rx_expr_8) * ((((rx_expr_63) * (rx_expr_63)) * (rx_expr_63)))))))) + ((rx_expr_102 * rx_expr_38) / _safe_zero((rx_expr_85))))));
      double rx_expr_9 = R_pow(r, 5.500000000000000);
      double rx_expr_19 = (0.625000000000000 * rx_expr_1);
      double rx_expr_20 = (0.062500000000000 * rx_expr_1);
      double rx_expr_21 = (0.937500000000000 * rx_expr_1);
      double rx_expr_30 = (rx_expr_9 * rx_expr_7);
      double rx_expr_66 = ((((((((-f) + lim)) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))) * (((-f) + lim))));
      double rx_expr_79 = (rx_expr_19 * rx_expr_64);
      double rx_expr_81 = (rx_expr_20 * rx_expr_64);
      double rx_expr_82 = (rx_expr_21 * rx_expr_64);
      double rx_expr_91 = (rx_expr_82 * cens);
      double rx_expr_97 = (rx_expr_91 * (((-f) + lim)));
      double rx_expr_105 = (rx_expr_79 * rx_expr_36);
      double rx_expr_118 = (rx_expr_81 * rx_expr_47);
      double rx_expr_128 = (rx_expr_105 * rx_expr_45);
      double rx_expr_137 = (rx_expr_118 * rx_expr_66);
      out[8] = (-(((((((((((2.000000000000000 * (((((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24))))) * ((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24)))))) * ((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24)))))))) / _safe_zero(((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)))))) + ((((((((rx_expr_137 / _safe_zero((rx_expr_30))) - ((((rx_expr_20 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * ((((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_47) / _safe_zero((rx_expr_30)))) - (rx_expr_128 / _safe_zero((rx_expr_28)))) + ((((rx_expr_19 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_36) / _safe_zero((rx_expr_28)))) + (rx_expr_97 / _safe_zero((rx_expr_26)))) - ((((rx_expr_21 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_26))))) / _safe_zero((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))) - (((3.000000000000000 * ((((rx_expr_135 - ((((rx_expr_18 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_36) / _safe_zero((rx_expr_26)))) - rx_expr_113) + ((((rx_expr_17 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_25)))))) * ((rx_expr_112 - ((((rx_expr_13 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_22) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_24)))))) / _safe_zero((((((-0.500000000000000 * (rx_expr_52)) + rx_expr_56)) * (((-0.500000000000000 * (rx_expr_52)) + rx_expr_56))))))) + ((((0.187500000000000 * rx_expr_58) * rx_expr_43) * rx_expr_54) / _safe_zero((((((((((r) * (r)) * (r)) * (r)) * (r))) * M_PI) * (((rx_expr_63) * (rx_expr_63)))))))) - ((((0.562500000000000 * rx_expr_58) * rx_expr_22) * rx_expr_38) / _safe_zero(((rx_expr_34 * (((rx_expr_63) * (rx_expr_63)))))))) - (rx_expr_137 / _safe_zero(((rx_expr_30 * (rx_expr_63)))))) - ((((rx_expr_20 * rx_expr_65) * rx_expr_36) * rx_expr_45) / _safe_zero((((rx_expr_6 * rx_expr_8) * ((((rx_expr_63) * (rx_expr_63)) * (rx_expr_63)))))))) + (rx_expr_128 / _safe_zero((rx_expr_86)))) - (rx_expr_97 / _safe_zero((rx_expr_85))))));
    }
  } else {                                // M3
    double rx_expr_0 = (dv - f);
    double rx_expr_1 = 1.414213562373095;
    double rx_expr_2 = sqrt(r);
    double rx_expr_5 = sqrt(M_PI);
    double rx_expr_6 = rx_expr_1;
    double rx_expr_8 = (0.500000000000000 * rx_expr_1);
    double rx_expr_9 = (((cens) * (cens)));
    double rx_expr_13 = (rx_expr_8 * (rx_expr_0));
    double rx_expr_15 = (rx_expr_13 * cens);
    double rx_expr_17 = (rx_expr_15 / _safe_zero(rx_expr_2));
    double rx_expr_18 = erf(rx_expr_17);
    double rx_expr_19 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_17), 0.0, 1.0, 1, 0));
    out[0] = (((rx_expr_6 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * cens) / _safe_zero((((rx_expr_2 * rx_expr_5) * (rx_expr_19)))));
    double rx_expr_3 = R_pow(r, 1.500000000000000);
    double rx_expr_7 = (0.500000000000000 * rx_expr_1);
    double rx_expr_10 = (rx_expr_3 * rx_expr_5);
    double rx_expr_25 = (rx_expr_10 * (rx_expr_19));
    out[1] = ((((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_25)));
    double rx_expr_14 = ((((cens) * (cens)) * (cens)));
    out[2] = ((((2.000000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * rx_expr_9) / _safe_zero((((r * M_PI) * (((rx_expr_19) * (rx_expr_19))))))) + ((((rx_expr_6 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_14) / _safe_zero((rx_expr_25))));
    double rx_expr_4 = R_pow(r, 2.500000000000000);
    double rx_expr_11 = (rx_expr_4 * rx_expr_5);
    double rx_expr_26 = (rx_expr_11 * (rx_expr_19));
    out[3] = ((((((-0.500000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_25))) + (((exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r))) * (rx_expr_0)) * rx_expr_9) / _safe_zero(((((((r) * (r))) * M_PI) * (((rx_expr_19) * (rx_expr_19)))))))) + ((((rx_expr_7 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_14) / _safe_zero((rx_expr_26))));
    out[4] = ((((((0.500000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero((((((((r) * (r)) * (r))) * M_PI) * (((rx_expr_19) * (rx_expr_19))))))) + (((((0.250000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_14) / _safe_zero((((R_pow(r, 3.500000000000000) * rx_expr_5) * (rx_expr_19)))))) - (((((0.750000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_9) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_26))));
    if (order >= 3) {
      double rx_expr_0 = (dv - f);
      double rx_expr_1 = 1.414213562373095;
      double rx_expr_2 = R_pow(r, 1.500000000000000);
      double rx_expr_3 = sqrt(r);
      double rx_expr_4 = R_pow(r, 2.500000000000000);
      double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
      double rx_expr_8 = sqrt(M_PI);
      double rx_expr_9 = rx_expr_1;
      double rx_expr_10 = (((r) * (r)));
      double rx_expr_13 = (rx_expr_10 * M_PI);
      double rx_expr_14 = (0.500000000000000 * rx_expr_1);
      double rx_expr_16 = (((cens) * (cens)));
      double rx_expr_17 = (rx_expr_4 * rx_expr_8);
      double rx_expr_23 = (rx_expr_14 * (rx_expr_0));
      double rx_expr_25 = ((((cens) * (cens)) * (cens)));
      double rx_expr_26 = (rx_expr_23 * cens);
      double rx_expr_30 = (((((cens) * (cens)) * (cens)) * (cens)));
      double rx_expr_31 = (rx_expr_26 / _safe_zero(rx_expr_3));
      double rx_expr_32 = ((((((cens) * (cens)) * (cens)) * (cens)) * (cens)));
      double rx_expr_34 = erf(rx_expr_31);
      double rx_expr_35 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_31), 0.0, 1.0, 1, 0));
      double rx_expr_44 = (rx_expr_17 * (rx_expr_35));
      out[5] = (((((((4.000000000000000 * rx_expr_1) * exp((((-1.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * rx_expr_25) / _safe_zero((((rx_expr_2 * rx_expr_7) * ((((rx_expr_35) * (rx_expr_35)) * (rx_expr_35))))))) - (((rx_expr_9 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * rx_expr_25) / _safe_zero((((rx_expr_2 * rx_expr_8) * (rx_expr_35)))))) + ((((6.000000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_30) / _safe_zero(((rx_expr_13 * (((rx_expr_35) * (rx_expr_35)))))))) + ((((rx_expr_9 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_32) / _safe_zero((rx_expr_44))));
      double rx_expr_5 = R_pow(r, 3.500000000000000);
      double rx_expr_11 = (0.500000000000000 * rx_expr_1);
      double rx_expr_12 = (1.500000000000000 * rx_expr_1);
      double rx_expr_15 = ((((r) * (r)) * (r)));
      double rx_expr_18 = (rx_expr_15 * M_PI);
      double rx_expr_19 = (rx_expr_5 * rx_expr_8);
      double rx_expr_45 = (rx_expr_19 * (rx_expr_35));
      out[6] = (((((((-2.000000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * rx_expr_16) / _safe_zero(((rx_expr_13 * (((rx_expr_35) * (rx_expr_35))))))) + ((((3.000000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_30) / _safe_zero(((rx_expr_18 * (((rx_expr_35) * (rx_expr_35)))))))) + ((((rx_expr_11 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_32) / _safe_zero((rx_expr_45)))) + (((((2.000000000000000 * rx_expr_1) * exp((((-1.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_25) / _safe_zero((((rx_expr_4 * rx_expr_7) * ((((rx_expr_35) * (rx_expr_35)) * (rx_expr_35)))))))) - ((((rx_expr_12 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_25) / _safe_zero((rx_expr_44))));
      double rx_expr_6 = R_pow(r, 4.500000000000000);
      double rx_expr_20 = (rx_expr_6 * rx_expr_8);
      double rx_expr_21 = (((((r) * (r)) * (r)) * (r)));
      double rx_expr_24 = (rx_expr_21 * M_PI);
      double rx_expr_46 = (rx_expr_20 * (rx_expr_35));
      out[7] = (((((((((0.750000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * cens) / _safe_zero((rx_expr_44))) + ((((1.500000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_30) / _safe_zero(((rx_expr_24 * (((rx_expr_35) * (rx_expr_35)))))))) - ((((2.500000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (rx_expr_0)) * rx_expr_16) / _safe_zero(((rx_expr_18 * (((rx_expr_35) * (rx_expr_35)))))))) + (((((0.250000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_32) / _safe_zero((rx_expr_46)))) + ((((rx_expr_9 * exp((((-1.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_25) / _safe_zero((((rx_expr_5 * rx_expr_7) * ((((rx_expr_35) * (rx_expr_35)) * (rx_expr_35)))))))) - ((((rx_expr_12 * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_25) / _safe_zero((rx_expr_45))));
      out[8] = (((((((((0.750000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_30) / _safe_zero((((((((((r) * (r)) * (r)) * (r)) * (r))) * M_PI) * (((rx_expr_35) * (rx_expr_35))))))) - ((((2.250000000000000 * exp((((-(((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(((rx_expr_24 * (((rx_expr_35) * (rx_expr_35)))))))) + (((((0.125000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * ((((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_32) / _safe_zero((((R_pow(r, 5.500000000000000) * rx_expr_8) * (rx_expr_35)))))) + ((((rx_expr_11 * exp((((-1.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_25) / _safe_zero((((rx_expr_6 * rx_expr_7) * ((((rx_expr_35) * (rx_expr_35)) * (rx_expr_35)))))))) - (((((1.250000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * ((((rx_expr_0) * (rx_expr_0)) * (rx_expr_0)))) * rx_expr_25) / _safe_zero((rx_expr_46)))) + (((((1.875000000000000 * rx_expr_1) * exp((((-0.500000000000000 * (((rx_expr_0) * (rx_expr_0)))) * rx_expr_16) / _safe_zero(r)))) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_45))));
    }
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
    // ll = log|Phi(z1) - Phi(z2)| - log tail; logspace_sub returns the magnitude, so
    // restore the sign of the difference (= sign of z1 - z2) before dividing by it.
    double sd = _safe_sqrt(r);
    double z1 = cens * (dv - f) / sd;
    double z2 = cens * (lim - f) / sd;
    double ld = logspace_sub(Rf_pnorm5(z1, 0.0, 1.0, 1, 1),
                             Rf_pnorm5(z2, 0.0, 1.0, 1, 1));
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
// Generated by tools/genCensLimPartials.R; do NOT hand-edit.
static inline void censNormalLimPartials(double cens, double limDv, double lim,
                                         double f, double r, double* out) {
  double dv = limDv;
  for (int i = 0; i < 6; i++) out[i] = 0.0;
  if (!R_FINITE(lim) || ISNA(lim)) return;   // M3 / uncensored: no LIMIT term
  if (cens == 0.0) {                       // M2
    if (lim <= dv) {
      double rx_expr_0 = 1.414213562373095;
      double rx_expr_1 = sqrt(r);
      double rx_expr_6 = sqrt(M_PI);
      double rx_expr_13 = (0.500000000000000 * rx_expr_0);
      double rx_expr_19 = (rx_expr_13 * (((-f) + lim)));
      double rx_expr_cse_2 = ((((-f) + lim)) * (((-f) + lim)));
      double rx_expr_20 = (rx_expr_cse_2);
      double rx_expr_21 = (-0.500000000000000 * rx_expr_20);
      double rx_expr_22 = (rx_expr_19 / _safe_zero(rx_expr_1));
      double rx_expr_25 = (rx_expr_21 / _safe_zero(r));
      double rx_expr_28 = erf(rx_expr_22);
      double rx_expr_29 = exp(rx_expr_25);
      double rx_expr_30 = (2.0*Rf_pnorm5((-M_SQRT2)*(rx_expr_22), 0.0, 1.0, 1, 0));
      out[0] = (((-rx_expr_0) * rx_expr_29) / _safe_zero((((rx_expr_1 * rx_expr_6) * (rx_expr_30)))));
      double rx_expr_2 = R_pow(r, 1.500000000000000);
      double rx_expr_8 = rx_expr_0;
      double rx_expr_15 = (rx_expr_2 * rx_expr_6);
      double rx_expr_24 = exp(((-rx_expr_20) / _safe_zero(r)));
      double rx_expr_32 = (rx_expr_8 * rx_expr_29);
      double rx_expr_35 = (rx_expr_15 * (rx_expr_30));
      double rx_expr_cse_3 = ((rx_expr_30) * (rx_expr_30));
      out[1] = (((2.000000000000000 * rx_expr_24) / _safe_zero((((r * M_PI) * (rx_expr_cse_3))))) - ((rx_expr_32 * (((-f) + lim))) / _safe_zero((rx_expr_35))));
      double rx_expr_3 = R_pow(r, 2.500000000000000);
      double rx_expr_cse_0 = ((r) * (r));
      double rx_expr_9 = (rx_expr_cse_0);
      double rx_expr_10 = (0.500000000000000 * rx_expr_0);
      double rx_expr_12 = (rx_expr_9 * M_PI);
      double rx_expr_16 = (rx_expr_3 * rx_expr_6);
      double rx_expr_33 = (rx_expr_10 * rx_expr_29);
      double rx_expr_36 = (rx_expr_16 * (rx_expr_30));
      double rx_expr_cse_5 = (rx_expr_12 * (rx_expr_cse_3));
      out[2] = (((rx_expr_33 / _safe_zero((rx_expr_35))) + ((rx_expr_24 * (((-f) + lim))) / _safe_zero((rx_expr_cse_5)))) - ((rx_expr_33 * rx_expr_20) / _safe_zero((rx_expr_36))));
      double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
      double rx_expr_23 = (-1.500000000000000 * rx_expr_20);
      double rx_expr_26 = (rx_expr_23 / _safe_zero(r));
      double rx_expr_31 = exp(rx_expr_26);
      double rx_expr_cse_6 = (rx_expr_cse_3 * (rx_expr_30));
      out[3] = ((((((-4.000000000000000 * rx_expr_0) * rx_expr_31) / _safe_zero((((rx_expr_2 * rx_expr_7) * (rx_expr_cse_6))))) + (rx_expr_32 / _safe_zero((rx_expr_35)))) + (((6.000000000000000 * rx_expr_24) * (((-f) + lim))) / _safe_zero((rx_expr_cse_5)))) - ((rx_expr_32 * rx_expr_20) / _safe_zero((rx_expr_36))));
      double rx_expr_4 = R_pow(r, 3.500000000000000);
      double rx_expr_11 = (1.500000000000000 * rx_expr_0);
      double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
      double rx_expr_14 = (rx_expr_cse_1);
      double rx_expr_17 = (rx_expr_14 * M_PI);
      double rx_expr_18 = (rx_expr_4 * rx_expr_6);
      double rx_expr_cse_4 = (rx_expr_cse_2 * (((-f) + lim)));
      double rx_expr_27 = (rx_expr_cse_4);
      double rx_expr_34 = (rx_expr_11 * rx_expr_29);
      double rx_expr_37 = (rx_expr_18 * (rx_expr_30));
      double rx_expr_cse_7 = (rx_expr_17 * (rx_expr_cse_3));
      out[4] = ((((((-2.000000000000000 * rx_expr_24) / _safe_zero((rx_expr_cse_5))) + (((3.000000000000000 * rx_expr_24) * rx_expr_20) / _safe_zero((rx_expr_cse_7)))) - ((rx_expr_33 * rx_expr_27) / _safe_zero((rx_expr_37)))) - ((((2.000000000000000 * rx_expr_0) * rx_expr_31) * (((-f) + lim))) / _safe_zero((((rx_expr_3 * rx_expr_7) * (rx_expr_cse_6)))))) + ((rx_expr_34 * (((-f) + lim))) / _safe_zero((rx_expr_36))));
      double rx_expr_5 = R_pow(r, 4.500000000000000);
      out[5] = ((((((((-0.750000000000000 * rx_expr_0) * rx_expr_29) / _safe_zero((rx_expr_36))) + (((1.500000000000000 * rx_expr_24) * rx_expr_27) / _safe_zero((((((rx_expr_cse_1 * (r))) * M_PI) * (rx_expr_cse_3)))))) - (((2.500000000000000 * rx_expr_24) * (((-f) + lim))) / _safe_zero((rx_expr_cse_7)))) - ((((0.250000000000000 * rx_expr_0) * rx_expr_29) * ((rx_expr_cse_4 * (((-f) + lim))))) / _safe_zero((((rx_expr_5 * rx_expr_6) * (rx_expr_30)))))) - (((rx_expr_8 * rx_expr_31) * rx_expr_20) / _safe_zero((((rx_expr_4 * rx_expr_7) * (rx_expr_cse_6)))))) + ((rx_expr_34 * rx_expr_20) / _safe_zero((rx_expr_37))));
    } else {
      double rx_expr_0 = 1.414213562373095;
      double rx_expr_1 = sqrt(r);
      double rx_expr_6 = sqrt(M_PI);
      double rx_expr_8 = rx_expr_0;
      double rx_expr_13 = (0.500000000000000 * rx_expr_0);
      double rx_expr_19 = (rx_expr_13 * (((-f) + lim)));
      double rx_expr_cse_2 = ((((-f) + lim)) * (((-f) + lim)));
      double rx_expr_20 = (rx_expr_cse_2);
      double rx_expr_21 = (-0.500000000000000 * rx_expr_20);
      double rx_expr_22 = (rx_expr_19 / _safe_zero(rx_expr_1));
      double rx_expr_25 = (rx_expr_21 / _safe_zero(r));
      double rx_expr_28 = erf(rx_expr_22);
      double rx_expr_29 = exp(rx_expr_25);
      double rx_expr_30 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_22), 0.0, 1.0, 1, 0));
      double rx_expr_32 = (rx_expr_8 * rx_expr_29);
      out[0] = (rx_expr_32 / _safe_zero((((rx_expr_1 * rx_expr_6) * (rx_expr_30)))));
      double rx_expr_2 = R_pow(r, 1.500000000000000);
      double rx_expr_15 = (rx_expr_2 * rx_expr_6);
      double rx_expr_24 = exp(((-rx_expr_20) / _safe_zero(r)));
      double rx_expr_35 = (rx_expr_15 * (rx_expr_30));
      double rx_expr_cse_3 = ((rx_expr_30) * (rx_expr_30));
      out[1] = (((2.000000000000000 * rx_expr_24) / _safe_zero((((r * M_PI) * (rx_expr_cse_3))))) + ((rx_expr_32 * (((-f) + lim))) / _safe_zero((rx_expr_35))));
      double rx_expr_3 = R_pow(r, 2.500000000000000);
      double rx_expr_cse_0 = ((r) * (r));
      double rx_expr_9 = (rx_expr_cse_0);
      double rx_expr_10 = (0.500000000000000 * rx_expr_0);
      double rx_expr_12 = (rx_expr_9 * M_PI);
      double rx_expr_16 = (rx_expr_3 * rx_expr_6);
      double rx_expr_33 = (rx_expr_10 * rx_expr_29);
      double rx_expr_36 = (rx_expr_16 * (rx_expr_30));
      double rx_expr_cse_5 = (rx_expr_12 * (rx_expr_cse_3));
      out[2] = (((((-0.500000000000000 * rx_expr_0) * rx_expr_29) / _safe_zero((rx_expr_35))) + ((rx_expr_24 * (((-f) + lim))) / _safe_zero((rx_expr_cse_5)))) + ((rx_expr_33 * rx_expr_20) / _safe_zero((rx_expr_36))));
      double rx_expr_7 = R_pow(M_PI, 1.500000000000000);
      double rx_expr_23 = (-1.500000000000000 * rx_expr_20);
      double rx_expr_26 = (rx_expr_23 / _safe_zero(r));
      double rx_expr_31 = exp(rx_expr_26);
      double rx_expr_cse_6 = (rx_expr_cse_3 * (rx_expr_30));
      out[3] = ((((((4.000000000000000 * rx_expr_0) * rx_expr_31) / _safe_zero((((rx_expr_2 * rx_expr_7) * (rx_expr_cse_6))))) - (rx_expr_32 / _safe_zero((rx_expr_35)))) + (((6.000000000000000 * rx_expr_24) * (((-f) + lim))) / _safe_zero((rx_expr_cse_5)))) + ((rx_expr_32 * rx_expr_20) / _safe_zero((rx_expr_36))));
      double rx_expr_4 = R_pow(r, 3.500000000000000);
      double rx_expr_11 = (1.500000000000000 * rx_expr_0);
      double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
      double rx_expr_14 = (rx_expr_cse_1);
      double rx_expr_17 = (rx_expr_14 * M_PI);
      double rx_expr_18 = (rx_expr_4 * rx_expr_6);
      double rx_expr_cse_4 = (rx_expr_cse_2 * (((-f) + lim)));
      double rx_expr_27 = (rx_expr_cse_4);
      double rx_expr_34 = (rx_expr_11 * rx_expr_29);
      double rx_expr_37 = (rx_expr_18 * (rx_expr_30));
      double rx_expr_cse_7 = (rx_expr_17 * (rx_expr_cse_3));
      out[4] = ((((((-2.000000000000000 * rx_expr_24) / _safe_zero((rx_expr_cse_5))) + (((3.000000000000000 * rx_expr_24) * rx_expr_20) / _safe_zero((rx_expr_cse_7)))) + ((rx_expr_33 * rx_expr_27) / _safe_zero((rx_expr_37)))) + ((((2.000000000000000 * rx_expr_0) * rx_expr_31) * (((-f) + lim))) / _safe_zero((((rx_expr_3 * rx_expr_7) * (rx_expr_cse_6)))))) - ((rx_expr_34 * (((-f) + lim))) / _safe_zero((rx_expr_36))));
      double rx_expr_5 = R_pow(r, 4.500000000000000);
      out[5] = ((((((((0.750000000000000 * rx_expr_0) * rx_expr_29) / _safe_zero((rx_expr_36))) + (((1.500000000000000 * rx_expr_24) * rx_expr_27) / _safe_zero((((((rx_expr_cse_1 * (r))) * M_PI) * (rx_expr_cse_3)))))) - (((2.500000000000000 * rx_expr_24) * (((-f) + lim))) / _safe_zero((rx_expr_cse_7)))) + ((((0.250000000000000 * rx_expr_0) * rx_expr_29) * ((rx_expr_cse_4 * (((-f) + lim))))) / _safe_zero((((rx_expr_5 * rx_expr_6) * (rx_expr_30)))))) + (((rx_expr_8 * rx_expr_31) * rx_expr_20) / _safe_zero((((rx_expr_4 * rx_expr_7) * (rx_expr_cse_6)))))) - ((rx_expr_34 * rx_expr_20) / _safe_zero((rx_expr_37))));
    }
  } else {                                 // M4
    double rx_expr_0 = (dv - f);
    double rx_expr_1 = 1.414213562373095;
    double rx_expr_2 = sqrt(r);
    double rx_expr_7 = sqrt(M_PI);
    double rx_expr_11 = (0.500000000000000 * rx_expr_1);
    double rx_expr_15 = (0.500000000000000 * rx_expr_1);
    double rx_expr_cse_2 = ((cens) * (cens));
    double rx_expr_19 = (rx_expr_cse_2);
    double rx_expr_20 = (rx_expr_2 * rx_expr_7);
    double rx_expr_26 = (rx_expr_15 * cens);
    double rx_expr_28 = (rx_expr_15 * (rx_expr_0));
    double rx_expr_29 = (-0.500000000000000 * rx_expr_19);
    double rx_expr_cse_3 = ((((-f) + lim)) * (((-f) + lim)));
    double rx_expr_32 = (rx_expr_cse_3);
    double rx_expr_33 = (rx_expr_28 * cens);
    double rx_expr_35 = (rx_expr_26 * (((-f) + lim)));
    double rx_expr_37 = (rx_expr_33 / _safe_zero(rx_expr_2));
    double rx_expr_39 = (rx_expr_35 / _safe_zero(rx_expr_2));
    double rx_expr_41 = erf(rx_expr_37);
    double rx_expr_42 = erf(rx_expr_39);
    double rx_expr_43 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_37), 0.0, 1.0, 1, 0));
    double rx_expr_44 = (2.0*Rf_pnorm5(M_SQRT2*(rx_expr_39), 0.0, 1.0, 1, 0));
    double rx_expr_48 = (rx_expr_29 * rx_expr_32);
    double rx_expr_49 = (0.500000000000000 * (rx_expr_43));
    double rx_expr_52 = (rx_expr_48 / _safe_zero(r));
    double rx_expr_53 = (0.500000000000000 * (rx_expr_44));
    double rx_expr_56 = (1.000000000000000 - rx_expr_53);
    double rx_expr_57 = exp(rx_expr_52);
    double rx_expr_62 = (rx_expr_11 * rx_expr_57);
    double rx_expr_73 = (rx_expr_62 * cens);
    out[0] = (-(((rx_expr_73 / _safe_zero(((rx_expr_20 * (rx_expr_56))))) - (rx_expr_73 / _safe_zero(((rx_expr_20 * (((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)))))))));
    double rx_expr_3 = R_pow(r, 1.500000000000000);
    double rx_expr_21 = (rx_expr_3 * rx_expr_7);
    double rx_expr_cse_4 = (rx_expr_cse_2 * (cens));
    double rx_expr_30 = (rx_expr_cse_4);
    double rx_expr_51 = exp((((-rx_expr_19) * rx_expr_32) / _safe_zero(r)));
    double rx_expr_69 = (rx_expr_21 * (rx_expr_56));
    double rx_expr_79 = (rx_expr_62 * rx_expr_30);
    double rx_expr_80 = (rx_expr_73 / _safe_zero((rx_expr_20)));
    double rx_expr_85 = (rx_expr_79 * (((-f) + lim)));
    double rx_expr_cse_8 = ((rx_expr_0) * (rx_expr_0));
    double rx_expr_cse_9 = ((rx_expr_56) * (rx_expr_56));
    double rx_expr_cse_12 = (-0.500000000000000 * (rx_expr_cse_8));
    double rx_expr_cse_17 = (rx_expr_cse_12 * rx_expr_19);
    double rx_expr_cse_18 = (rx_expr_cse_17 / _safe_zero(r));
    double rx_expr_cse_20 = exp(rx_expr_cse_18);
    double rx_expr_cse_21 = (rx_expr_11 * rx_expr_cse_20);
    double rx_expr_cse_22 = ((((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)) * (((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)));
    double rx_expr_cse_24 = (rx_expr_cse_21 * cens);
    double rx_expr_cse_26 = (rx_expr_20 * (rx_expr_cse_22));
    double rx_expr_cse_29 = (rx_expr_cse_24 / _safe_zero((rx_expr_20)));
    double rx_expr_cse_30 = (rx_expr_80 - rx_expr_cse_29);
    out[1] = (-(((((((-0.500000000000000 * rx_expr_51) * rx_expr_19) / _safe_zero((((r * M_PI) * (rx_expr_cse_9))))) + (rx_expr_85 / _safe_zero((rx_expr_69)))) - (rx_expr_85 / _safe_zero(((rx_expr_21 * (((-0.500000000000000 * (rx_expr_44)) + rx_expr_49))))))) + ((rx_expr_73 * (rx_expr_cse_30)) / _safe_zero((rx_expr_cse_26))))));
    double rx_expr_4 = R_pow(r, 2.500000000000000);
    double rx_expr_cse_0 = ((r) * (r));
    double rx_expr_9 = (rx_expr_cse_0);
    double rx_expr_12 = (0.250000000000000 * rx_expr_1);
    double rx_expr_13 = (rx_expr_9 * M_PI);
    double rx_expr_22 = (rx_expr_4 * rx_expr_7);
    double rx_expr_64 = (rx_expr_12 * rx_expr_57);
    double rx_expr_70 = (rx_expr_22 * (rx_expr_56));
    double rx_expr_74 = (rx_expr_64 * cens);
    double rx_expr_77 = (rx_expr_74 * (((-f) + lim)));
    double rx_expr_81 = (rx_expr_64 * rx_expr_30);
    double rx_expr_83 = (rx_expr_74 / _safe_zero((rx_expr_21)));
    double rx_expr_87 = (rx_expr_77 / _safe_zero((rx_expr_21)));
    double rx_expr_cse_5 = (rx_expr_81 * rx_expr_32);
    double rx_expr_cse_13 = (rx_expr_cse_5 / _safe_zero((rx_expr_22)));
    double rx_expr_cse_14 = (rx_expr_13 * (rx_expr_cse_9));
    double rx_expr_cse_19 = (rx_expr_83 - rx_expr_cse_13);
    double rx_expr_cse_23 = (rx_expr_12 * rx_expr_cse_20);
    double rx_expr_cse_25 = (rx_expr_cse_23 * (rx_expr_0));
    double rx_expr_cse_28 = (rx_expr_cse_25 * cens);
    double rx_expr_cse_31 = (rx_expr_cse_28 / _safe_zero((rx_expr_21)));
    double rx_expr_cse_33 = (rx_expr_87 - rx_expr_cse_31);
    out[2] = (-(((((((rx_expr_cse_19) / _safe_zero((((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)))) - (rx_expr_74 / _safe_zero((rx_expr_69)))) - ((((0.250000000000000 * rx_expr_51) * rx_expr_19) * (((-f) + lim))) / _safe_zero((rx_expr_cse_14)))) + (rx_expr_cse_5 / _safe_zero((rx_expr_70)))) + ((rx_expr_73 * (rx_expr_cse_33)) / _safe_zero((rx_expr_cse_26))))));
    double rx_expr_8 = R_pow(M_PI, 1.500000000000000);
    double rx_expr_10 = rx_expr_1;
    double rx_expr_31 = (-1.500000000000000 * rx_expr_19);
    double rx_expr_cse_11 = (rx_expr_cse_4 * (cens));
    double rx_expr_36 = (rx_expr_cse_11);
    double rx_expr_40 = ((rx_expr_cse_11 * (cens)));
    double rx_expr_50 = (rx_expr_31 * rx_expr_32);
    double rx_expr_54 = (rx_expr_50 / _safe_zero(r));
    double rx_expr_58 = exp(rx_expr_54);
    double rx_expr_61 = (rx_expr_10 * rx_expr_57);
    double rx_expr_68 = (rx_expr_61 * cens);
    double rx_expr_88 = (rx_expr_62 * rx_expr_40);
    double rx_expr_cse_6 = (rx_expr_88 * rx_expr_32);
    double rx_expr_cse_15 = (rx_expr_cse_9 * (rx_expr_56));
    double rx_expr_cse_27 = (rx_expr_21 * (rx_expr_cse_22));
    double rx_expr_cse_32 = (rx_expr_cse_22 * (((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)));
    double rx_expr_cse_34 = (rx_expr_20 * (rx_expr_cse_32));
    out[3] = (-((((((((((((rx_expr_79 / _safe_zero((rx_expr_21))) - (rx_expr_cse_6 / _safe_zero((rx_expr_22))))) / _safe_zero((((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)))) + (((rx_expr_11 * rx_expr_58) * rx_expr_30) / _safe_zero((((rx_expr_3 * rx_expr_8) * (rx_expr_cse_15)))))) - (rx_expr_79 / _safe_zero((rx_expr_69)))) - ((((1.500000000000000 * rx_expr_51) * rx_expr_36) * (((-f) + lim))) / _safe_zero((rx_expr_cse_14)))) + (rx_expr_cse_6 / _safe_zero((rx_expr_70)))) - ((rx_expr_68 * (((rx_expr_cse_30) * (rx_expr_cse_30)))) / _safe_zero((rx_expr_cse_34)))) + ((rx_expr_73 * (((rx_expr_85 / _safe_zero((rx_expr_21))) - (((rx_expr_cse_21 * (rx_expr_0)) * rx_expr_30) / _safe_zero((rx_expr_21)))))) / _safe_zero((rx_expr_cse_26)))) + ((((rx_expr_61 * rx_expr_30) * (((-f) + lim))) * (rx_expr_cse_30)) / _safe_zero((rx_expr_cse_27))))));
    double rx_expr_5 = R_pow(r, 3.500000000000000);
    double rx_expr_14 = (0.750000000000000 * rx_expr_1);
    double rx_expr_cse_1 = (rx_expr_cse_0 * (r));
    double rx_expr_16 = (rx_expr_cse_1);
    double rx_expr_23 = (rx_expr_5 * rx_expr_7);
    double rx_expr_24 = (rx_expr_16 * M_PI);
    double rx_expr_cse_10 = (rx_expr_cse_3 * (((-f) + lim)));
    double rx_expr_38 = (rx_expr_cse_10);
    double rx_expr_65 = (rx_expr_14 * rx_expr_57);
    double rx_expr_72 = (rx_expr_23 * (rx_expr_56));
    double rx_expr_82 = (rx_expr_65 * rx_expr_30);
    double rx_expr_86 = (rx_expr_82 * (((-f) + lim)));
    double rx_expr_cse_16 = (rx_expr_24 * (rx_expr_cse_9));
    out[4] = (-((((((((((((((((((-0.250000000000000 * rx_expr_1) * rx_expr_57) * rx_expr_40) * rx_expr_38) / _safe_zero((rx_expr_23))) + (rx_expr_86 / _safe_zero((rx_expr_22))))) / _safe_zero((((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)))) - (((rx_expr_cse_19) * (rx_expr_cse_30)) / _safe_zero((rx_expr_cse_22)))) + (((0.500000000000000 * rx_expr_51) * rx_expr_19) / _safe_zero((rx_expr_cse_14)))) - ((((0.750000000000000 * rx_expr_51) * rx_expr_36) * rx_expr_32) / _safe_zero((rx_expr_cse_16)))) + (((rx_expr_64 * rx_expr_40) * rx_expr_38) / _safe_zero((rx_expr_72)))) + ((((rx_expr_12 * rx_expr_58) * rx_expr_30) * (((-f) + lim))) / _safe_zero((((rx_expr_4 * rx_expr_8) * (rx_expr_cse_15)))))) - (rx_expr_86 / _safe_zero((rx_expr_70)))) + ((rx_expr_73 * ((((((((-0.250000000000000 * rx_expr_1) * rx_expr_57) * cens) / _safe_zero((rx_expr_21))) + ((rx_expr_cse_23 * cens) / _safe_zero((rx_expr_21)))) + rx_expr_cse_13) - (((rx_expr_cse_23 * (rx_expr_cse_8)) * rx_expr_30) / _safe_zero((rx_expr_22)))))) / _safe_zero((rx_expr_cse_26)))) + ((rx_expr_85 * (rx_expr_cse_33)) / _safe_zero((rx_expr_cse_27)))) - (((rx_expr_68 * (rx_expr_cse_33)) * (rx_expr_cse_30)) / _safe_zero((rx_expr_cse_34))))));
    double rx_expr_6 = R_pow(r, 4.500000000000000);
    double rx_expr_17 = (0.125000000000000 * rx_expr_1);
    double rx_expr_18 = (0.375000000000000 * rx_expr_1);
    double rx_expr_25 = (rx_expr_6 * rx_expr_7);
    double rx_expr_47 = ((rx_expr_cse_10 * (((-f) + lim))));
    double rx_expr_66 = (rx_expr_17 * rx_expr_57);
    double rx_expr_67 = (rx_expr_18 * rx_expr_57);
    double rx_expr_75 = (rx_expr_67 * cens);
    double rx_expr_89 = (rx_expr_66 * rx_expr_40);
    double rx_expr_97 = (rx_expr_89 * rx_expr_47);
    double rx_expr_cse_7 = (rx_expr_82 * rx_expr_32);
    out[5] = (-((((((((((((((((((-0.375000000000000 * rx_expr_1) * rx_expr_57) * cens) / _safe_zero((rx_expr_22))) - (rx_expr_97 / _safe_zero((rx_expr_25)))) + (rx_expr_cse_7 / _safe_zero((rx_expr_23))))) / _safe_zero((((-0.500000000000000 * (rx_expr_44)) + rx_expr_49)))) - (((2.000000000000000 * (rx_expr_cse_33)) * (rx_expr_cse_19)) / _safe_zero((rx_expr_cse_22)))) + (rx_expr_75 / _safe_zero((rx_expr_70)))) - ((((0.375000000000000 * rx_expr_51) * rx_expr_36) * rx_expr_38) / _safe_zero((((((rx_expr_cse_1 * (r))) * M_PI) * (rx_expr_cse_9)))))) + ((((0.625000000000000 * rx_expr_51) * rx_expr_19) * (((-f) + lim))) / _safe_zero((rx_expr_cse_16)))) + (rx_expr_97 / _safe_zero(((rx_expr_25 * (rx_expr_56)))))) + ((((rx_expr_17 * rx_expr_58) * rx_expr_30) * rx_expr_32) / _safe_zero((((rx_expr_5 * rx_expr_8) * (rx_expr_cse_15)))))) - (rx_expr_cse_7 / _safe_zero((rx_expr_72)))) - ((rx_expr_68 * (((rx_expr_cse_33) * (rx_expr_cse_33)))) / _safe_zero((rx_expr_cse_34)))) + ((rx_expr_73 * (((((((rx_expr_66 * rx_expr_30) * rx_expr_38) / _safe_zero((rx_expr_23))) - ((((rx_expr_17 * rx_expr_cse_20) * ((rx_expr_cse_8 * (rx_expr_0)))) * rx_expr_30) / _safe_zero((rx_expr_23)))) - ((rx_expr_75 * (((-f) + lim))) / _safe_zero((rx_expr_22)))) + ((((rx_expr_18 * rx_expr_cse_20) * (rx_expr_0)) * cens) / _safe_zero((rx_expr_22)))))) / _safe_zero((rx_expr_cse_26))))));
  }
  (void)dv;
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
