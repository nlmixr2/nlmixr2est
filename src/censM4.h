// The Gaussian M4 log-likelihood log|Phi(z1) - Phi(z2)| - log(1 - Phi(z2)), z = cens (x - f)/sqrt(r), and its
// partials in f and r, from the tail both bounds lie in: neither the difference of two cdfs near 1 nor a tail
// probability that underflows is ever formed (#2338).
#ifndef __CENSM4_H__
#define __CENSM4_H__

#include <float.h>
#include <math.h>
#include <Rmath.h>
#include <R_ext/Arith.h>

// Partials of a function of (f, r): d[0..8] = f, r, ff, fr, rr, fff, ffr, frr, rrr (the order of
// censNormalPartials), v its value.
struct CensPart {
  double v;
  double d[9];
};

static inline CensPart censPartConst(double v) {
  CensPart o;
  o.v = v;
  for (int i = 0; i < 9; ++i) o.d[i] = 0.0;
  return o;
}

static inline CensPart censPartAdd(const CensPart &a, const CensPart &b, double sb) {
  CensPart o;
  o.v = a.v + sb * b.v;
  for (int i = 0; i < 9; ++i) o.d[i] = a.d[i] + sb * b.d[i];
  return o;
}

// g(x) from g's value and first three derivatives at x.v
static inline CensPart censPartCompose(const double *g, const CensPart &x) {
  const double *a = x.d;
  CensPart o;
  o.v = g[0];
  o.d[0] = g[1] * a[0];
  o.d[1] = g[1] * a[1];
  o.d[2] = g[2] * a[0] * a[0] + g[1] * a[2];
  o.d[3] = g[2] * a[0] * a[1] + g[1] * a[3];
  o.d[4] = g[2] * a[1] * a[1] + g[1] * a[4];
  o.d[5] = g[3] * a[0] * a[0] * a[0] + 3.0 * g[2] * a[0] * a[2] + g[1] * a[5];
  o.d[6] = g[3] * a[0] * a[0] * a[1] + g[2] * (2.0 * a[0] * a[3] + a[2] * a[1]) + g[1] * a[6];
  o.d[7] = g[3] * a[0] * a[1] * a[1] + g[2] * (2.0 * a[1] * a[3] + a[4] * a[0]) + g[1] * a[7];
  o.d[8] = g[3] * a[1] * a[1] * a[1] + 3.0 * g[2] * a[1] * a[4] + g[1] * a[8];
  return o;
}

// k x^2
static inline CensPart censPartSq(const CensPart &x, double k) {
  const double g[4] = {k * x.v * x.v, 2.0 * k * x.v, 2.0 * k, 0.0};
  return censPartCompose(g, x);
}

// s (x - f)/sqrt(r)
static inline CensPart censPartZ(double x, double f, double r, double s) {
  const double v = s / sqrt(r), z = (x - f) * v;
  return {z, {-v, -0.5 * z / r, 0.0, 0.5 * v / r, 0.75 * z / (r * r), 0.0, 0.0,
              -0.75 * v / (r * r), -1.875 * z / (r * r * r)}};
}

// k log(r)
static inline CensPart censPartLogR(double r, double k) {
  return {k * log(r), {0.0, k / r, 0.0, 0.0, -k / (r * r), 0.0, 0.0, 0.0, 2.0 * k / (r * r * r)}};
}

// log Phi(z) and its first three derivatives
#define CENS_PHI_TAIL (-7.0)
static inline void censLogPhi(double z, double *g) {
  g[0] = Rf_pnorm5(z, 0.0, 1.0, 1, 1);
  if (z >= CENS_PHI_TAIL) {
    g[1] = exp(-0.5 * z * z - M_LN_SQRT_2PI - g[0]);
    g[2] = -g[1] * (z + g[1]);
    g[3] = -g[2] * (z + g[1]) - g[1] * (1.0 + g[2]);
    return;
  }
  // phi/Phi = x + K1, K_j = j/(x + K_{j+1}), x = -z: z + phi/Phi and 1 + g[2] would cancel
  const double x = -z;
  double k = 0.0;
  for (int j = 40; j >= 4; --j) k = j / (x + k);
  const double k3 = 3.0 / (x + k), k2 = 2.0 / (x + k3), k1 = 1.0 / (x + k2);
  g[1] = x + k1;
  g[2] = -g[1] * k1;
  g[3] = 2.0 * g[1] * k1 * (k3 - k2) / ((x + k2) * (x + k3));
}

static inline CensPart censPartLogPhi(const CensPart &z) {
  double g[4];
  censLogPhi(z.v, g);
  return censPartCompose(g, z);
}

// log(1 - exp(d)), d < 0
static inline double censLogOneMinusExp(double d) {
  return d > -M_LN2 ? log(-expm1(d)) : log1p(-exp(d));
}

// log(1 - Phi(lo)/Phi(hi)), lo < hi; gHi is censPartLogPhi(hi)
static inline CensPart censPartLogRatio(const CensPart &lo, const CensPart &hi, const CensPart &gHi) {
  double a[4], b[4];
  censLogPhi(lo.v, a);
  censLogPhi(hi.v, b);
  CensPart u = censPartAdd(censPartCompose(a, lo), gHi, -1.0);
  // Phi = phi/(phi/Phi): the two log cdfs are large and close here
  if (hi.v < CENS_PHI_TAIL) u.v = 0.5 * (hi.v - lo.v) * (hi.v + lo.v) + log(b[1] / a[1]);
  const double w = 1.0 / expm1(-u.v);
  const double g[4] = {censLogOneMinusExp(u.v), -w, -w * (1.0 + w), -w * (1.0 + w) * (1.0 + 2.0 * w)};
  return censPartCompose(g, u);
}

// log|Phi(z1) - Phi(z2)| of a narrow interval, by the density at its midpoint:
// log phi(m) + log w + w^2 (m^2 - 1)/24, w the width (the next term is O((w m)^4/2880))
#define CENS_M4_NARROW 1e-3
static inline CensPart censPartNarrow(double dv, double lim, double f, double r) {
  const double W = dv - lim, r2 = r * r, r3 = r2 * r;
  const double q0 = W * (0.5 * (dv + lim) - f) / r, s0 = W * W / r;
  const CensPart m = censPartZ(0.5 * (dv + lim), f, r, 1.0);
  const CensPart q = {q0, {-W / r, -q0 / r, 0.0, W / r2, 2.0 * q0 / r2, 0.0, 0.0, -2.0 * W / r3, -6.0 * q0 / r3}};
  const CensPart s = {s0, {0.0, -s0 / r, 0.0, 0.0, 2.0 * s0 / r2, 0.0, 0.0, 0.0, -6.0 * s0 / r3}};
  CensPart o = censPartAdd(censPartLogR(r, -0.5), censPartSq(m, -0.5), 1.0);
  o = censPartAdd(o, censPartSq(q, 1.0 / 24.0), 1.0);
  o = censPartAdd(o, s, -1.0 / 24.0);
  o.v += log(fabs(W)) - M_LN_SQRT_2PI;
  return o;
}

// The M4 log-likelihood of a row with r > 0.  `logD`, when asked for, is log|Phi(z1) - Phi(z2)|.
// An interval of no width keeps the objective's floor, constant in f and r (logD is then Inf, so that
// a density scaled by it is 0).
static inline CensPart censM4LogLik(double cens, double dv, double lim, double f, double r, CensPart *logD = NULL) {
  const CensPart z1 = censPartZ(dv, f, r, cens), z2 = censPartZ(lim, f, r, cens);
  const CensPart tail = censPartLogPhi(censPartAdd(censPartConst(0.0), z2, -1.0));
  const double width = fabs(dv - lim) / sqrt(r), mid = 0.5 * (z1.v + z2.v);
  CensPart d;
  if (width == 0.0) {
    d = censPartConst(log(DBL_MIN));
  } else if (width * fmax(1.0, fabs(mid)) < CENS_M4_NARROW) {
    d = censPartNarrow(dv, lim, f, r);
  } else {
    // an interval in the upper tail is the reflected one in the lower tail
    const double s = mid > 0.0 ? -1.0 : 1.0;
    const CensPart a = censPartAdd(censPartConst(0.0), z1, s), b = censPartAdd(censPartConst(0.0), z2, s);
    const bool aHi = s * cens * (dv - lim) > 0.0;
    const CensPart &hi = aHi ? a : b, &lo = aHi ? b : a;
    const CensPart gHi = censPartLogPhi(hi);
    const CensPart ratio = censPartLogRatio(lo, hi, gHi);
    if (logD != NULL) *logD = censPartAdd(gHi, ratio, 1.0);
    // reflected with the LIMIT the nearer bound, Phi(hi) is the conditioning tail and cancels
    if (mid > 0.0 && !aHi) return ratio;
    return censPartAdd(censPartAdd(gHi, ratio, 1.0), tail, -1.0);
  }
  if (logD != NULL) *logD = width == 0.0 ? censPartConst(R_PosInf) : d;
  return censPartAdd(d, tail, -1.0);
}

// Partials of rho = -logLik (censNormalPartials' M4 row; order < 3 fills out[0..4]).  A NaN f or r stays NaN, so
// that a caller sees the bad solve.
static inline void censM4Partials(double cens, double dv, double lim, double f, double r, int order, double *out) {
  const CensPart ll = censM4LogLik(cens, dv, lim, f, r <= 0.0 ? DBL_EPSILON : r);
  const bool bad = ISNAN(f) || ISNAN(r);
  const int n = order >= 3 ? 9 : 5;
  for (int i = 0; i < n; ++i) out[i] = bad ? R_NaN : (R_FINITE(ll.d[i]) ? -ll.d[i] : 0.0);
}

// rho_dv, the partial of the same rho in the observed bound
static inline double censM4DvPartial(double cens, double dv, double lim, double f, double r) {
  CensPart logD;
  if (r <= 0.0) r = DBL_EPSILON;
  (void)censM4LogLik(cens, dv, lim, f, r, &logD);
  const double z1 = (dv - f) / sqrt(r), sgn = cens * (dv - lim) >= 0.0 ? 1.0 : -1.0;
  return -sgn * cens * exp(-0.5 * z1 * z1 - M_LN_SQRT_2PI - logD.v) / sqrt(r);
}

// rho_L, rho_fL, rho_rL, rho_ffL, rho_frL, rho_rrL (censNormalLimPartials' M4 row; out comes in as 0)
static inline void censM4LimPartials(double cens, double dv, double lim, double f, double r, double *out) {
  CensPart logD;
  if (r <= 0.0) r = DBL_EPSILON;
  const CensPart ll = censM4LogLik(cens, dv, lim, f, r, &logD);
  const CensPart z2 = censPartZ(lim, f, r, cens);
  const CensPart tail = censPartLogPhi(censPartAdd(censPartConst(0.0), z2, -1.0));
  // log(phi(z2)/sqrt(r))
  CensPart lp = censPartAdd(censPartLogR(r, -0.5), censPartSq(z2, -0.5), 1.0);
  lp.v -= M_LN_SQRT_2PI;
  auto expOf = [](const CensPart &x) {
    const double e = exp(x.v), g[4] = {e, e, e, e};
    return censPartCompose(g, x);
  };
  const CensPart b = expOf(censPartAdd(lp, tail, -1.0));
  CensPart o;
  if (dv == lim) {
    o = censPartAdd(censPartConst(0.0), b, -1.0);
  } else if (cens * (dv - lim) > 0.0) {
    if (ll.v > -1e-150) return;   // the interval is the whole tail: the LIMIT cancels
    // phi(z2) (1/D - 1/tail) = phi(z2)/tail (exp(-ll) - 1): the two cancel in the upper tail
    const double w = 1.0 / expm1(-ll.v);
    const double g[4] = {-ll.v + censLogOneMinusExp(ll.v), -(1.0 + w), -w * (1.0 + w), 0.0};
    o = expOf(censPartAdd(censPartAdd(lp, tail, -1.0), censPartCompose(g, ll), 1.0));
  } else {
    // reversed bounds
    o = censPartAdd(censPartAdd(censPartConst(0.0), expOf(censPartAdd(lp, logD, -1.0)), -1.0), b, -1.0);
  }
  out[0] = cens * o.v;
  for (int i = 0; i < 5; ++i) out[i + 1] = cens * o.d[i];
}

// Is a Student-t interval narrow against both the density's scale and its log slope q at the midpoint?
static inline bool censNarrowT(double width, double mid, double q) {
  return width < 1e-6 * fmax(1.0, fabs(mid)) && width * fabs(q) < 1e-6;
}

// The Student-t M4 log-likelihood (sd > 0); `dll`, when asked for, is its derivative along (df, dsd)
static inline double censM4LogLikT(double cens, double dv, double lim, double f, double sd, double nu,
                                   double df = 0.0, double dsd = 0.0, double *dll = NULL) {
  auto dz = [&](double x) { return -cens * (df + (x - f) * dsd / sd) / sd; };
  const double x0 = 0.5 * (dv + lim);
  const double z1 = cens * (dv - f) / sd, z2 = cens * (lim - f) / sd, mid = cens * (x0 - f) / sd;
  const double width = fabs(dv - lim) / sd, tail = Rf_pt(z2, nu, 0, 1);
  const double dTail = -exp(Rf_dt(z2, nu, 1) - tail) * dz(lim);
  if (width == 0.0) {
    if (dll != NULL) *dll = -dTail;
    return log(DBL_MIN) - tail;
  }
  const double q = -(nu + 1.0) * mid / (nu + mid * mid);   // d log density
  if (z1 == z2 || censNarrowT(width, mid, q)) {
    if (dll != NULL) *dll = q * dz(x0) - dsd / sd - dTail;
    return Rf_dt(mid, nu, 1) + log(width) - tail;
  }
  // an interval in the upper tail is the reflected one in the lower tail
  const double s = mid > 0.0 ? -1.0 : 1.0;
  const bool hi1 = s * cens * (dv - lim) > 0.0;
  const double l1 = Rf_pt(s * z1, nu, 1, 1), l2 = Rf_pt(s * z2, nu, 1, 1);
  const double lHi = hi1 ? l1 : l2, u = (hi1 ? l2 : l1) - lHi;
  const bool cancels = mid > 0.0 && !hi1;   // cdf(hi) is the conditioning tail
  if (dll != NULL) {
    const double d1 = s * exp(Rf_dt(z1, nu, 1) - l1) * dz(dv), d2 = s * exp(Rf_dt(z2, nu, 1) - l2) * dz(lim);
    const double dHi = hi1 ? d1 : d2, dRatio = -((hi1 ? d2 : d1) - dHi) / expm1(-u);
    *dll = cancels ? dRatio : dRatio + dHi - dTail;
  }
  return cancels ? censLogOneMinusExp(u) : censLogOneMinusExp(u) + lHi - tail;
}

#endif
