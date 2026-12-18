// Order-3 partials of a censored (M2/M3/M4) log-density in the RAW prediction f and the variance r,
// for a Gaussian or Student-t endpoint under any rxode2 transform (#1911).  The value follows
// doCensNormal1()/doCensT1() on the transformed scale; the derivatives are carried by truncated
// Taylor polynomials in (f, r), so the transform and the tail probabilities compose exactly.
#ifndef __CENSTAYLOR_H__
#define __CENSTAYLOR_H__

#include "censEst.h"

// Taylor coefficients c[i][j] of (df)^i (dr)^j, i + j <= 3
struct CensTay {
  double c[4][4];
  CensTay() { for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) c[i][j] = 0.0; }
  explicit CensTay(double v) : CensTay() { c[0][0] = v; }
};

static inline CensTay censTayAdd(const CensTay &a, const CensTay &b, double sb = 1.0) {
  CensTay r;
  for (int i = 0; i < 4; ++i) for (int j = 0; i + j < 4; ++j) r.c[i][j] = a.c[i][j] + sb * b.c[i][j];
  return r;
}

static inline CensTay censTayScale(const CensTay &a, double s) {
  CensTay r;
  for (int i = 0; i < 4; ++i) for (int j = 0; i + j < 4; ++j) r.c[i][j] = s * a.c[i][j];
  return r;
}

static inline CensTay censTayMul(const CensTay &a, const CensTay &b) {
  CensTay r;
  for (int i1 = 0; i1 < 4; ++i1)
    for (int j1 = 0; i1 + j1 < 4; ++j1) {
      if (a.c[i1][j1] == 0.0) continue;
      for (int i2 = 0; i1 + j1 + i2 < 4; ++i2)
        for (int j2 = 0; i1 + j1 + i2 + j2 < 4; ++j2) r.c[i1 + i2][j1 + j2] += a.c[i1][j1] * b.c[i2][j2];
    }
  return r;
}

// g(x) for a univariate g with derivatives g[0..3] at x's value
static inline CensTay censTayCompose(const double *g, const CensTay &x) {
  CensTay d = x;
  d.c[0][0] = 0.0;
  CensTay r(g[0]);
  CensTay p = d;
  r = censTayAdd(r, p, g[1]);
  p = censTayMul(p, d);
  r = censTayAdd(r, p, 0.5 * g[2]);
  p = censTayMul(p, d);
  return censTayAdd(r, p, g[3] / 6.0);
}

static inline CensTay censTayLog(const CensTay &x) {
  const double v = x.c[0][0];
  const double g[4] = {log(v), 1.0 / v, -1.0 / (v * v), 2.0 / (v * v * v)};
  return censTayCompose(g, x);
}

static inline CensTay censTayRecip(const CensTay &x) {
  const double v = x.c[0][0];
  const double g[4] = {1.0 / v, -1.0 / (v * v), 2.0 / (v * v * v), -6.0 / (v * v * v * v)};
  return censTayCompose(g, x);
}

static inline CensTay censTaySqrt(const CensTay &x) {
  const double s = sqrt(x.c[0][0]);
  const double g[4] = {s, 0.5 / s, -0.25 / (s * s * s), 0.375 / (s * s * s * s * s)};
  return censTayCompose(g, x);
}

// h = g o f from the derivative tuples of g (at f's value) and f
static inline void censChain3(const double *g, const double *f, double *h) {
  h[0] = g[0];
  h[1] = g[1] * f[1];
  h[2] = g[2] * f[1] * f[1] + g[1] * f[2];
  h[3] = g[3] * f[1] * f[1] * f[1] + 3.0 * g[2] * f[1] * f[2] + g[1] * f[3];
}

// Box-Cox type power y^lambda: ((y^l - 1)/l) and its derivatives in y (l = 0 is log)
static inline void censPow3(double y, double l, double *d) {
  if (l == 0.0) {
    d[0] = log(y); d[1] = 1.0 / y; d[2] = -1.0 / (y * y); d[3] = 2.0 / (y * y * y);
    return;
  }
  d[0] = (pow(y, l) - 1.0) / l;
  d[1] = pow(y, l - 1.0);
  d[2] = (l - 1.0) * pow(y, l - 2.0);
  d[3] = (l - 1.0) * (l - 2.0) * pow(y, l - 3.0);
}

// Yeo-Johnson and its derivatives (rxode2 _powerD case 1)
static inline void censYj3(double x, double l, double *d) {
  if (l == 1.0) {
    d[0] = x; d[1] = 1.0; d[2] = 0.0; d[3] = 0.0;
    return;
  }
  if (x >= 0.0) {
    censPow3(x + 1.0, l, d);
    return;
  }
  // -((1 - x)^(2 - l) - 1)/(2 - l): the power of 1 - x, reflected
  censPow3(1.0 - x, 2.0 - l, d);
  d[0] = -d[0];
  d[2] = -d[2];
}

// The transform of an rxode2 endpoint (rxode2 _powerD, `trans` its split code) with its first three
// derivatives.  False when the prediction is outside the transform's domain.
static inline bool censTbs3(double x, double lambda, int trans, double low, double high, double *d) {
  double t[4], u[4];
  switch (trans) {
  case 2: // untransformed
    d[0] = x; d[1] = 1.0; d[2] = 0.0; d[3] = 0.0;
    return true;
  case 3: // log, flat below _eps as _powerD floors it
    censPow3(x <= _eps ? _eps : x, 0.0, d);
    if (x <= _eps) d[1] = d[2] = d[3] = 0.0;
    return true;
  case 0: // Box-Cox
    if (lambda == 1.0) {
      d[0] = x - 1.0; d[1] = 1.0; d[2] = 0.0; d[3] = 0.0;
      return true;
    }
    censPow3(x <= _eps ? _eps : x, lambda, d);
    if (x <= _eps) d[1] = d[2] = d[3] = 0.0;
    return true;
  case 1: // Yeo-Johnson
    censYj3(x, lambda, d);
    return true;
  case 4: // logit
  case 5: { // logit, then Yeo-Johnson
    if (!(x > low && x < high)) return false;
    const double a = x - low, b = high - x;
    t[0] = log(a) - log(b);
    t[1] = 1.0 / a + 1.0 / b;
    t[2] = -1.0 / (a * a) + 1.0 / (b * b);
    t[3] = 2.0 / (a * a * a) + 2.0 / (b * b * b);
    break;
  }
  case 6: // probit
  case 7: { // probit, then Yeo-Johnson
    const double p = (x - low) / (high - low);
    if (!(p > 0.0 && p < 1.0)) return false;
    t[0] = Rf_qnorm5(p, 0.0, 1.0, 1, 0);
    t[1] = 1.0 / ((high - low) * Rf_dnorm4(t[0], 0.0, 1.0, 0));
    t[2] = t[0] * t[1] * t[1];
    t[3] = t[1] * t[1] * t[1] * (1.0 + 2.0 * t[0] * t[0]);
    break;
  }
  default:
    return false;
  }
  if (trans == 4 || trans == 6) {
    for (int i = 0; i < 4; ++i) d[i] = t[i];
    return true;
  }
  censYj3(t[0], lambda, u);
  censChain3(u, t, d);
  return true;
}

// Standardized kernel: normal (nu <= 0) or Student-t with nu degrees of freedom.  log pdf, log cdf,
// and q = d log pdf / dz with its derivative.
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
  // derivatives of the pdf scaled by exp(-ls): {., pdf, pdf', pdf''} * exp(-ls)
  void pdfScaled(double z, double ls, double *g) const {
    const double p = exp(lpdf(z) - ls), qq = q(z);
    g[0] = 0.0; g[1] = p; g[2] = p * qq; g[3] = p * (dq(z) + qq * qq);
  }
};

// log cdf(z) as a polynomial
static inline CensTay censTayLogCdf(const CensKern &K, const CensTay &z) {
  const double z0 = z.c[0][0], lc = K.lcdf(z0);
  if (!R_FINITE(lc)) return CensTay(log(DBL_MIN));   // finite_log_prob's clamp
  const double m = exp(K.lpdf(z0) - lc), qq = K.q(z0);
  const double m1 = m * (qq - m);
  const double g[4] = {lc, m, m1, m1 * (qq - m) + m * (K.dq(z0) - m1)};
  return censTayCompose(g, z);
}

// log|cdf(z1) - cdf(z2)| as a polynomial (logspace_sub orders the two, as doCensNormal1 does)
static inline CensTay censTayLogCdfDiff(const CensKern &K, const CensTay &z1, const CensTay &z2) {
  const double l1 = K.lcdf(z1.c[0][0]), l2 = K.lcdf(z2.c[0][0]);
  const double ld = logspace_sub(l1, l2);
  // indistinguishable cdfs: finite_log_prob clamps the term to a constant in likInner0
  if (!R_FINITE(ld)) return CensTay(log(DBL_MIN));
  double g1[4], g2[4];
  K.pdfScaled(z1.c[0][0], ld, g1);
  K.pdfScaled(z2.c[0][0], ld, g2);
  // |cdf(z1) - cdf(z2)| / exp(ld) = 1 + increments
  CensTay r = censTayAdd(censTayCompose(g1, z1), censTayCompose(g2, z2), -1.0);
  if (l2 > l1) r = censTayScale(r, -1.0);
  r.c[0][0] = 1.0;
  CensTay l = censTayLog(r);
  l.c[0][0] = ld;
  return l;
}

// Partials of rho = -logLik of a censored row (doCensNormal1/doCensT1 orientation) in the RAW
// prediction f and the variance r: out[0..8] = rho_f, rho_r, rho_ff, rho_fr, rho_rr, rho_fff, rho_ffr,
// rho_frr, rho_rrr.  `tb` is the transform with its derivatives at f; dv and lim are transformed; nu
// <= 0 is the normal kernel.  False when the row is not censored.
static inline bool censTaylorPartials(double cens, double dv, double lim, const double *tb, double r,
                                      double nu, double *out) {
  // censEst.h's isM2/isM3orM4/hasFiniteLimit/m2Sign (undefined at its end)
  const bool finLim = R_FINITE(lim) && !ISNA(lim);
  const bool m2 = cens == 0.0 && finLim;
  if (!m2 && cens != 1.0 && cens != -1.0) return false;
  const CensKern K{nu};
  CensTay F;
  for (int i = 0; i < 4; ++i) F.c[i][0] = tb[i] / (i == 3 ? 6.0 : (i == 2 ? 2.0 : 1.0));
  CensTay R(r);
  R.c[0][1] = 1.0;
  const CensTay isd = censTayRecip(censTaySqrt(R));
  // z(x) = s (x - fT) / sd
  auto zOf = [&](double x, double s) {
    return censTayScale(censTayMul(censTayAdd(CensTay(x), F, -1.0), isd), s);
  };
  CensTay ll;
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
    const CensTay z1 = zOf(dv, cens), z2 = zOf(lim, cens);
    ll = censTayAdd(censTayLogCdfDiff(K, z1, z2), censTayLogCdf(K, censTayScale(z2, -1.0)), -1.0);
  } else {
    ll = censTayLogCdf(K, zOf(dv, cens));
  }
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

#endif
