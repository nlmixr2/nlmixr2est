// Partials of log Phi(z), z = s (x - f)/sqrt(r), in the prediction f and the variance r, for any z: the censored part
// of an M2 or M3 row.  No density is divided by an underflowing cdf and no two large terms cancel in the lower tail.
#ifndef __CENSTAIL_H__
#define __CENSTAIL_H__

#include <float.h>
#include <math.h>
#include <Rmath.h>
#include <R_ext/Arith.h>

// g[1..n] = the derivatives of log Phi at z, n <= 4.
// Upper part: L = phi/Phi and L' = -L (z + L).  Below z = -5 those terms cancel, and L = x + K1 with x = -z and the
// continued fraction K_j = j/(x + K_{j+1}) is carried as a Taylor series in x instead.
static inline void censLogPhiDer(double z, int n, double *g) {
  if (z >= -5.0) {
    const double L = exp(-0.5 * z * z - M_LN_SQRT_2PI - Rf_pnorm5(z, 0.0, 1.0, 1, 1)), u = z + L;
    g[1] = L;
    if (n > 1) g[2] = -L * u;
    if (n > 2) g[3] = -g[2] * u - L * (1.0 + g[2]);
    if (n > 3) g[4] = -g[3] * u - 2.0 * g[2] * (1.0 + g[2]) - L * g[3];
    return;
  }
  double k[4] = {0.0, 0.0, 0.0, 0.0};
  for (int j = 24; j >= 1; --j) {
    const double d[4] = {k[0] - z, k[1] + 1.0, k[2], k[3]};
    k[0] = j / d[0];
    for (int i = 1; i < n; ++i) {
      double s = 0.0;
      for (int l = 1; l <= i; ++l) s += d[l] * k[i - l];
      k[i] = -s / d[0];
    }
  }
  g[1] = k[0] - z;
  if (n > 1) g[2] = -1.0 - k[1];
  if (n > 2) g[3] = 2.0 * k[2];
  if (n > 3) g[4] = -6.0 * k[3];
}

// The order of the partials: f, r, ff, fr, rr, fff, ffr, frr, rrr, ffff, fffr, ffrr, frrr, rrrr
static const int censPartF[14] = {1, 0, 2, 1, 0, 3, 2, 1, 0, 4, 3, 2, 1, 0};
static const int censPartR[14] = {0, 1, 0, 1, 2, 0, 1, 2, 3, 0, 1, 2, 3, 4};
static inline int censPartN(int order) { return order * (order + 3) / 2; }

// out[] += k * the partials of G(z), z = s (x - f)/sqrt(r), from G's derivatives g[1..order].  An r derivative of
// r^(-p/2) z^m G^(a+m) gives r^(-p/2-1) (-(p + m)/2 z^m G^(a+m) - z^(m+1)/2 G^(a+m+1)).
static inline void censAddPartials(const double *g, double z, double r, double s, int order, double k, double *out) {
  const double v = 1.0 / sqrt(r);
  for (int i = 0; i < censPartN(order); ++i) {
    const int a = censPartF[i], b = censPartR[i];
    double c[5] = {1.0, 0.0, 0.0, 0.0, 0.0}, t = 0.0, scale = k;
    for (int q = 0; q < b; ++q)
      for (int m = q + 1; m >= 0; --m) c[m] = -(0.5 * (a + m) + q) * c[m] - (m > 0 ? 0.5 * c[m - 1] : 0.0);
    for (int m = b; m >= 0; --m) t = t * z + (a + m > 0 ? c[m] * g[a + m] : 0.0);
    for (int q = 0; q < a; ++q) scale *= -s * v;
    for (int q = 0; q < b; ++q) scale /= r;
    out[i] += scale * t;
  }
}

// out[] += k * the partials of log Phi(s (x - f)/sqrt(r)), order 1 to 4; NaN when f or r is not finite
static inline void censAddLogPhi(double x, double f, double r, double s, int order, double k, double *out) {
  if (r <= 0.0) r = DBL_EPSILON;
  const double z = s * (x - f) / sqrt(r);
  double g[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  if (R_FINITE(z) && R_FINITE(r)) {
    if (z < 40.0) censLogPhiDer(z, order, g);   // (0 in double precision above)
    censAddPartials(g, z, r, s, order, k, out);
  } else {
    for (int i = 0; i < censPartN(order); ++i) out[i] = R_NaN;
  }
}

// The partials of rho = -logLik of an M2 row (a finite lim: the density over the tail on dv's side of lim) or of an M3
// row (lim not finite)
static inline void censTailPartials(double cens, double dv, double lim, double f, double r, int order, double *out) {
  for (int i = 0; i < censPartN(order); ++i) out[i] = 0.0;
  if (!R_FINITE(lim)) {
    censAddLogPhi(dv, f, r, cens, order, -1.0, out);
    return;
  }
  censAddLogPhi(lim, f, r, lim <= dv ? -1.0 : 1.0, order, 1.0, out);
  if (r <= 0.0) r = DBL_EPSILON;
  const double z = (dv - f) / sqrt(r), g[5] = {0.0, z, 1.0, 0.0, 0.0};
  censAddPartials(g, z, r, 1.0, order, 1.0, out);
  double lr = 0.5;
  for (int b = 1; b <= order; ++b) {   // log(r)/2
    lr *= (b > 1 ? 1.0 - b : 1.0) / r;
    out[censPartN(b) - 1] += lr;
  }
}

#endif
