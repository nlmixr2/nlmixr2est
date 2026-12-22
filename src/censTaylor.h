// Order-3 and order-4 partials of a censored (M2/M3/M4) log-density in the RAW prediction f and the
// variance r, for a Gaussian or Student-t endpoint under any rxode2 transform (#1911, #1871).  The value follows
// doCensNormal1()/doCensT1() on the transformed scale; the derivatives are carried by truncated
// Taylor polynomials in (f, r), so the transform and the tail probabilities compose exactly.
#ifndef __CENSTAYLOR_H__
#define __CENSTAYLOR_H__

#include "censEst.h"

// Taylor coefficients c[i][j] of (df)^i (dr)^j, i + j <= 4
#define CENS_TAY_N 5
struct CensTay {
  double c[CENS_TAY_N][CENS_TAY_N];
  CensTay() { for (int i = 0; i < CENS_TAY_N; ++i) for (int j = 0; j < CENS_TAY_N; ++j) c[i][j] = 0.0; }
  explicit CensTay(double v) : CensTay() { c[0][0] = v; }
};

static inline CensTay censTayAdd(const CensTay &a, const CensTay &b, double sb = 1.0) {
  CensTay r;
  for (int i = 0; i < CENS_TAY_N; ++i) for (int j = 0; i + j < CENS_TAY_N; ++j) r.c[i][j] = a.c[i][j] + sb * b.c[i][j];
  return r;
}

static inline CensTay censTayScale(const CensTay &a, double s) {
  CensTay r;
  for (int i = 0; i < CENS_TAY_N; ++i) for (int j = 0; i + j < CENS_TAY_N; ++j) r.c[i][j] = s * a.c[i][j];
  return r;
}

static inline CensTay censTayMul(const CensTay &a, const CensTay &b) {
  CensTay r;
  for (int i1 = 0; i1 < CENS_TAY_N; ++i1)
    for (int j1 = 0; i1 + j1 < CENS_TAY_N; ++j1) {
      if (a.c[i1][j1] == 0.0) continue;
      for (int i2 = 0; i1 + j1 + i2 < CENS_TAY_N; ++i2)
        for (int j2 = 0; i1 + j1 + i2 + j2 < CENS_TAY_N; ++j2) r.c[i1 + i2][j1 + j2] += a.c[i1][j1] * b.c[i2][j2];
    }
  return r;
}

// g(x) for a univariate g with derivatives g[0..4] at x's value
static inline CensTay censTayCompose(const double *g, const CensTay &x) {
  CensTay d = x;
  d.c[0][0] = 0.0;
  CensTay r(g[0]);
  CensTay p = d;
  double fact = 1.0;
  for (int k = 1; k < CENS_TAY_N; ++k) {
    fact *= k;
    if (g[k] != 0.0) r = censTayAdd(r, p, g[k] / fact);   // (a zero term adds nothing, even where p overflows)
    if (k + 1 < CENS_TAY_N) p = censTayMul(p, d);
  }
  return r;
}

static inline CensTay censTayLog(const CensTay &x) {
  const double v = x.c[0][0], v2 = v * v;
  const double g[5] = {log(v), 1.0 / v, -1.0 / v2, 2.0 / (v2 * v), -6.0 / (v2 * v2)};
  return censTayCompose(g, x);
}

static inline CensTay censTayRecip(const CensTay &x) {
  const double v = x.c[0][0], v2 = v * v;
  const double g[5] = {1.0 / v, -1.0 / v2, 2.0 / (v2 * v), -6.0 / (v2 * v2), 24.0 / (v2 * v2 * v)};
  return censTayCompose(g, x);
}

static inline CensTay censTaySqrt(const CensTay &x) {
  const double s = sqrt(x.c[0][0]), s2 = s * s;
  const double g[5] = {s, 0.5 / s, -0.25 / (s * s2), 0.375 / (s * s2 * s2), -0.9375 / (s * s2 * s2 * s2)};
  return censTayCompose(g, x);
}

// h = g o f from the derivative tuples of g (at f's value) and f, orders 0..4
static inline void censChain4(const double *g, const double *f, double *h) {
  const double f1 = f[1], f2 = f[2];
  h[0] = g[0];
  h[1] = g[1] * f1;
  h[2] = g[2] * f1 * f1 + g[1] * f2;
  h[3] = g[3] * f1 * f1 * f1 + 3.0 * g[2] * f1 * f2 + g[1] * f[3];
  h[4] = g[4] * f1 * f1 * f1 * f1 + 6.0 * g[3] * f1 * f1 * f2 + g[2] * (3.0 * f2 * f2 + 4.0 * f1 * f[3]) +
    g[1] * f[4];
}

// Box-Cox type power y^lambda: ((y^l - 1)/l) and its derivatives in y (l = 0 is log)
static inline void censPow4(double y, double l, double *d) {
  if (l == 0.0) {
    const double y2 = y * y;
    d[0] = log(y); d[1] = 1.0 / y; d[2] = -1.0 / y2; d[3] = 2.0 / (y2 * y); d[4] = -6.0 / (y2 * y2);
    return;
  }
  d[0] = (pow(y, l) - 1.0) / l;
  d[1] = pow(y, l - 1.0);
  d[2] = (l - 1.0) * pow(y, l - 2.0);
  d[3] = (l - 1.0) * (l - 2.0) * pow(y, l - 3.0);
  d[4] = (l - 1.0) * (l - 2.0) * (l - 3.0) * pow(y, l - 4.0);
}

// the identity shifted by `a`, as a derivative tuple
static inline void censLin4(double x, double a, double *d) {
  d[0] = x + a; d[1] = 1.0; d[2] = d[3] = d[4] = 0.0;
}

// Yeo-Johnson and its derivatives (rxode2 _powerD case 1)
static inline void censYj4(double x, double l, double *d) {
  if (l == 1.0) {
    censLin4(x, 0.0, d);
    return;
  }
  if (x >= 0.0) {
    censPow4(x + 1.0, l, d);
    return;
  }
  // -((1 - x)^(2 - l) - 1)/(2 - l): the power of 1 - x, reflected
  censPow4(1.0 - x, 2.0 - l, d);
  d[0] = -d[0];
  d[2] = -d[2];
  d[4] = -d[4];
}

// a power floored at _eps, as _powerD floors it (flat below)
static inline void censPowFloor4(double x, double l, double *d) {
  censPow4(x <= _eps ? _eps : x, l, d);
  if (x <= _eps) d[1] = d[2] = d[3] = d[4] = 0.0;
}

// logit (4, 5) or probit (6, 7) of x on (low, high) and its derivatives; false outside the interval
static inline bool censUnit4(double x, int trans, double low, double high, double *t) {
  if (trans == 4 || trans == 5) {
    if (!(x > low && x < high)) return false;
    const double a = x - low, b = high - x, a2 = a * a, b2 = b * b;
    t[0] = log(a) - log(b);
    t[1] = 1.0 / a + 1.0 / b;
    t[2] = -1.0 / a2 + 1.0 / b2;
    t[3] = 2.0 / (a2 * a) + 2.0 / (b2 * b);
    t[4] = -6.0 / (a2 * a2) + 6.0 / (b2 * b2);
    return true;
  }
  const double p = (x - low) / (high - low);
  if (!(p > 0.0 && p < 1.0)) return false;
  t[0] = Rf_qnorm5(p, 0.0, 1.0, 1, 0);
  const double z = t[0], z2 = z * z;
  t[1] = 1.0 / ((high - low) * Rf_dnorm4(z, 0.0, 1.0, 0));
  const double t12 = t[1] * t[1];
  t[2] = z * t12;
  t[3] = t12 * t[1] * (1.0 + 2.0 * z2);
  t[4] = t12 * t12 * z * (7.0 + 6.0 * z2);
  return true;
}

// The transform of an rxode2 endpoint (rxode2 _powerD, `trans` its split code) with its first four
// derivatives.  False when the prediction is outside the transform's domain.
static inline bool censTbs4(double x, double lambda, int trans, double low, double high, double *d) {
  double t[5], u[5];
  switch (trans) {
  case 2: // untransformed
    censLin4(x, 0.0, d);
    return true;
  case 3: // log, flat below _eps as _powerD floors it
    censPowFloor4(x, 0.0, d);
    return true;
  case 0: // Box-Cox
    if (lambda == 1.0) {
      censLin4(x, -1.0, d);
    } else {
      censPowFloor4(x, lambda, d);
    }
    return true;
  case 1: // Yeo-Johnson
    censYj4(x, lambda, d);
    return true;
  case 4: // logit
  case 5: // logit, then Yeo-Johnson
  case 6: // probit
  case 7: // probit, then Yeo-Johnson
    if (!censUnit4(x, trans, low, high, t)) return false;
    break;
  default:
    return false;
  }
  if (trans == 4 || trans == 6) {
    for (int i = 0; i < 5; ++i) d[i] = t[i];
    return true;
  }
  censYj4(t[0], lambda, u);
  censChain4(u, t, d);
  return true;
}

// the order-3 tuple of censTbs4 (#1911's callers)
static inline bool censTbs3(double x, double lambda, int trans, double low, double high, double *d) {
  double d4[5];
  if (!censTbs4(x, lambda, trans, low, high, d4)) return false;
  for (int i = 0; i < 4; ++i) d[i] = d4[i];
  return true;
}

// Standardized kernel: normal (nu <= 0) or Student-t with nu degrees of freedom.  log pdf, log cdf,
// and q = d log pdf / dz with its first two derivatives.
struct CensKern {
  double nu;
  double lpdf(double z) const { return nu > 0.0 ? Rf_dt(z, nu, 1) : Rf_dnorm4(z, 0.0, 1.0, 1); }
  double lcdf(double z) const { return nu > 0.0 ? Rf_pt(z, nu, 1, 1) : Rf_pnorm5(z, 0.0, 1.0, 1, 1); }
  double q(double z) const { return nu > 0.0 ? -(nu + 1.0) * z / (nu + z * z) : -z; }
  double dq(double z) const {
    if (nu <= 0.0) return -1.0;
    const double w = nu + z * z;
    return -(nu + 1.0) * (nu - z * z) / (w * w);
  }
  double d2q(double z) const {
    if (nu <= 0.0) return 0.0;
    const double w = nu + z * z;
    return 2.0 * (nu + 1.0) * (z / w) * ((3.0 * nu - z * z) / w) / w;
  }
};

// log M(x) far in the lower tail, x = -z, of log Phi(z) = -z^2/2 - log sqrt(2 pi) + log M(x), with the
// Mills ratio's asymptotic series M(x) = (1 - 1/x^2 + 3/x^4 - 15/x^6 ...)/x.  The ratio phi/Phi recurrence cancels
// there (z + phi/Phi is tiny), and its higher derivatives lose every digit.
// The series' terms, the same for every x past the switch (x > 7, x^2 > 2 * 24 - 1, so every term is smaller than
// the one before; its error is at most about exp(-24.5)): a count that moved with x would make the derivatives jump
#define CENS_TAY_TAIL_Z (-7.0)
#define CENS_TAY_TAIL_K 24
static inline CensTay censTayLogMills(const CensTay &z) {
  CensTay x = censTayScale(z, -1.0);
  const CensTay ix = censTayRecip(x), ix2 = censTayMul(ix, ix);
  CensTay S(1.0), t(1.0);
  for (int k = 1; k <= CENS_TAY_TAIL_K; ++k) {
    t = censTayScale(censTayMul(t, ix2), -(2.0 * k - 1.0));
    S = censTayAdd(S, t);
  }
  return censTayAdd(censTayLog(S), censTayLog(x), -1.0);
}

static inline CensTay censTayLogPhiTail(const CensTay &z) {
  CensTay ll = censTayAdd(censTayLogMills(z), censTayMul(z, z), -0.5);
  ll.c[0][0] -= M_LN_SQRT_2PI;
  return ll;
}

// log cdf(z) as a polynomial
static inline CensTay censTayLogCdf(const CensKern &K, const CensTay &z) {
  const double z0 = z.c[0][0], lc = K.lcdf(z0);
  if (ISNAN(lc)) {   // a failed solve: every coefficient NaN, so that a caller sees it
    CensTay bad;
    for (int i = 0; i < CENS_TAY_N; ++i) for (int j = 0; i + j < CENS_TAY_N; ++j) bad.c[i][j] = R_NaN;
    return bad;
  }
  if (!R_FINITE(lc)) return CensTay(log(DBL_MIN));   // finite_log_prob's clamp
  if (K.nu <= 0.0 && z0 < CENS_TAY_TAIL_Z) return censTayLogPhiTail(z);
  const double m = exp(K.lpdf(z0) - lc), qq = K.q(z0), q1 = K.dq(z0);
  const double m1 = m * (qq - m);
  const double m2 = m1 * (qq - m) + m * (q1 - m1);
  const double g[5] = {lc, m, m1, m2, m2 * (qq - m) + 2.0 * m1 * (q1 - m1) + m * (K.d2q(z0) - m2)};
  return censTayCompose(g, z);
}

// log(1 - exp(u)), u < 0, as a polynomial; w = e^u / (1 - e^u) is the derivatives' building block
static inline CensTay censTayLog1mExp(const CensTay &u) {
  const double u0 = u.c[0][0], w = 1.0 / expm1(-u0), w1 = 1.0 + w;
  const double g[5] = {censLogOneMinusExp(u0), -w, -w * w1, -w * w1 * (1.0 + 2.0 * w),
                       -w * w1 * (1.0 + 6.0 * w + 6.0 * w * w)};
  return censTayCompose(g, u);
}

// log(1 - cdf(lo)/cdf(hi)), lo < hi and hi - lo = w; lHi is log cdf(hi)
static inline CensTay censTayLogRatio(const CensKern &K, const CensTay &lo, const CensTay &hi, const CensTay &w,
                                      const CensTay &lHi) {
  if (K.nu > 0.0 || hi.c[0][0] >= CENS_TAY_TAIL_Z) return censTayLog1mExp(censTayAdd(censTayLogCdf(K, lo), lHi, -1.0));
  // (hi^2 - lo^2)/2 from the width: the two log cdfs are large and close here
  const CensTay sq = censTayScale(censTayMul(w, censTayAdd(hi, lo)), 0.5);
  return censTayLog1mExp(censTayAdd(sq, censTayAdd(censTayLogMills(lo), censTayLogMills(hi), -1.0)));
}

// log|cdf(z1) - cdf(z2)| of a narrow interval, by the density at its midpoint (censM4.h's forms)
static inline CensTay censTayLogNarrow(const CensKern &K, const CensTay &m, const CensTay &w) {
  const CensTay m2 = censTayMul(m, m);
  CensTay l = censTayLog(w);
  if (K.nu > 0.0) {
    l = censTayAdd(l, censTayLog(censTayAdd(CensTay(1.0), m2, 1.0 / K.nu)), -0.5 * (K.nu + 1.0));
  } else {
    const CensTay wm = censTayMul(w, m);
    l = censTayAdd(l, m2, -0.5);
    l = censTayAdd(l, censTayAdd(censTayMul(wm, wm), censTayMul(w, w), -1.0), 1.0 / 24.0);
  }
  l.c[0][0] += K.lpdf(0.0);
  return l;
}

// The M4 term log|cdf(z1) - cdf(z2)| - log(1 - cdf(z2)), with doCensNormal1's/doCensT1's branches (censM4.h);
// w = |z1 - z2| as a polynomial, `up` when z1 > z2.  An interval of no width keeps the objective's floor, a constant.
static inline CensTay censTayM4(const CensKern &K, const CensTay &z1, const CensTay &z2, const CensTay &w, bool up) {
  const CensTay tail = censTayLogCdf(K, censTayScale(z2, -1.0));
  const CensTay m = censTayScale(censTayAdd(z1, z2), 0.5);
  const double mid = m.c[0][0], w0 = w.c[0][0], size = fmax(1.0, fabs(mid));
  if (w0 == 0.0) return censTayAdd(CensTay(log(DBL_MIN)), tail, -1.0);
  const bool narrow = K.nu > 0.0 ? w0 < 1e-6 * size && w0 * fabs(K.q(mid)) < 1e-6 : w0 * size < CENS_M4_NARROW;
  if (narrow || z1.c[0][0] == z2.c[0][0]) {
    return censTayAdd(censTayLogNarrow(K, m, w), tail, -1.0);
  }
  const double s = mid > 0.0 ? -1.0 : 1.0;   // the upper tail reflected into the lower one
  const CensTay a = censTayScale(z1, s), b = censTayScale(z2, s);
  const bool first = up == (mid <= 0.0);
  const CensTay &hi = first ? a : b, &lo = first ? b : a;
  const CensTay lHi = censTayLogCdf(K, hi), ratio = censTayLogRatio(K, lo, hi, w, lHi);
  if (mid > 0.0 && !first) return ratio;     // cdf(hi) is the conditioning tail
  return censTayAdd(censTayAdd(lHi, ratio), tail, -1.0);
}

// The log-likelihood of a censored row (doCensNormal1/doCensT1 orientation) as a polynomial in the
// RAW prediction f and the variance r.  `tb` is the transform with its four derivatives at f; dv and
// lim are transformed; nu <= 0 is the normal kernel.  False when the row is not censored.
static inline bool censTaylorLl(double cens, double dv, double lim, const double *tb, double r, double nu,
                                CensTay &ll) {
  // censEst.h's isM2/isM3orM4/hasFiniteLimit/m2Sign (undefined at its end)
  const bool finLim = R_FINITE(lim) && !ISNA(lim);
  const bool m2 = cens == 0.0 && finLim;
  if (!m2 && cens != 1.0 && cens != -1.0) return false;
  const CensKern K{nu};
  CensTay F;
  double fact = 1.0;
  for (int i = 0; i < CENS_TAY_N; ++i) {
    if (i > 1) fact *= i;
    F.c[i][0] = tb[i] / fact;
  }
  CensTay R(r);
  R.c[0][1] = 1.0;
  const CensTay isd = censTayRecip(censTaySqrt(R));
  // z(x) = s (x - fT) / sd
  auto zOf = [&](double x, double s) {
    return censTayScale(censTayMul(censTayAdd(CensTay(x), F, -1.0), isd), s);
  };
  if (m2) {
    // the observation's own log-density, less the log of the tail beyond the limit
    const CensTay e = zOf(dv, 1.0);
    const CensTay e2 = censTayMul(e, e);
    if (nu > 0.0) {
      ll = censTayScale(censTayLog(censTayAdd(CensTay(1.0), e2, 1.0 / nu)), -0.5 * (nu + 1.0));
    } else {
      ll = censTayScale(e2, -0.5);
    }
    ll = censTayAdd(ll, censTayLog(isd));
    ll = censTayAdd(ll, censTayLogCdf(K, zOf(lim, lim <= dv ? -1.0 : 1.0)), -1.0);
  } else if (finLim) {
    ll = censTayM4(K, zOf(dv, cens), zOf(lim, cens), censTayScale(isd, fabs(dv - lim)), cens * (dv - lim) > 0.0);
  } else {
    ll = censTayLogCdf(K, zOf(dv, cens));
  }
  return true;
}

// Partials of rho = -logLik of a censored row in the RAW prediction f and the variance r: out[0..8] =
// rho_f, rho_r, rho_ff, rho_fr, rho_rr, rho_fff, rho_ffr, rho_frr, rho_rrr.  `tb` is the transform with its
// first three derivatives at f.  False when the row is not censored.
static inline bool censTaylorPartials(double cens, double dv, double lim, const double *tb, double r,
                                      double nu, double *out) {
  const double tb4[5] = {tb[0], tb[1], tb[2], tb[3], 0.0};   // (the fourth order is not read)
  CensTay ll;
  if (!censTaylorLl(cens, dv, lim, tb4, r, nu, ll)) return false;
  out[0] = -ll.c[1][0];
  out[1] = -ll.c[0][1];
  out[2] = -2.0 * ll.c[2][0];
  out[3] = -ll.c[1][1];
  out[4] = -2.0 * ll.c[0][2];
  out[5] = -6.0 * ll.c[3][0];
  out[6] = -2.0 * ll.c[2][1];
  out[7] = -2.0 * ll.c[1][2];
  out[8] = -6.0 * ll.c[0][3];
  return true;
}

// censTaylorPartials to the fourth order: out[0..8] as it, then out[9..13] = rho_ffff, rho_fffr, rho_ffrr,
// rho_frrr, rho_rrrr (censNormalPartials4's order).  `tb` carries four derivatives.
static inline bool censTaylorPartials4(double cens, double dv, double lim, const double *tb, double r,
                                       double nu, double *out) {
  CensTay ll;
  if (!censTaylorLl(cens, dv, lim, tb, r, nu, ll)) return false;
  // k! l! / (-1) for each coefficient c[k][l]
  static const int ord[14][2] = {{1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}, {3, 0}, {2, 1},
                                 {1, 2}, {0, 3}, {4, 0}, {3, 1}, {2, 2}, {1, 3}, {0, 4}};
  static const double fct[5] = {1.0, 1.0, 2.0, 6.0, 24.0};
  for (int k = 0; k < 14; ++k) out[k] = -fct[ord[k][0]] * fct[ord[k][1]] * ll.c[ord[k][0]][ord[k][1]];
  return true;
}

#endif
