#ifndef __NLMIXR2EST_LIKPENALTY_OMEGA_H__
#define __NLMIXR2EST_LIKPENALTY_OMEGA_H__
// Penalized omega M-step shared by the EM-type methods (saem, imp family).
#include <RcppArmadillo.h>
#include <vector>
#include <cmath>
#include <algorithm>

// S holds the complete-data moments: the closed-form update minimizes
// nsub*(log|G| + tr(G^-1 S)).  With an omega-dependent population penalty pen(G)
// (-2LL scale) G0 becomes the minimizer of that plus pen(G) over its
// lower-triangle entries (fr[a], fc[a]), starting from G0's values; every other
// entry stays at its (constrained: masked or fixed) G0 value.  Damped Newton
// with an FD Hessian, G kept positive definite.  Returns false (G0 untouched)
// when the penalty does not depend on the free entries or no step was taken.
template <class Pen>
static bool penOmegaMstepCore(arma::mat &G0, const arma::mat &S, const std::vector<arma::uword> &fr,
                              const std::vector<arma::uword> &fc, double nsub, Pen pen) {
  const arma::uword nf = fr.size();
  if (nf == 0 || G0.n_elem == 0 || S.n_rows != G0.n_rows) return false;
  const arma::mat Gc = G0;
  auto build = [&](const arma::vec &x) {
    arma::mat G = Gc;
    for (arma::uword a = 0; a < nf; ++a) { G(fr[a], fc[a]) = x(a); G(fc[a], fr[a]) = x(a); }
    return G;
  };
  auto obj = [&](const arma::vec &x) {
    arma::mat G = build(x), L;
    if (!arma::chol(L, G)) return R_PosInf;
    arma::mat Gi = arma::inv_sympd(G);
    double v = 2.0 * nsub * arma::accu(arma::log(L.diag())) + nsub * arma::accu(Gi % S) + pen(G);
    return R_FINITE(v) ? v : R_PosInf;
  };
  arma::vec x(nf), hx(nf);
  for (arma::uword a = 0; a < nf; ++a) {
    x(a) = Gc(fr[a], fc[a]);
    hx(a) = 1e-5 * std::max(std::sqrt(std::fabs(Gc(fr[a], fr[a]) * Gc(fc[a], fc[a]))), 1e-8);
  }
  auto penGrad = [&](const arma::vec &xx) {
    arma::vec g(nf);
    for (arma::uword a = 0; a < nf; ++a) {
      arma::vec xp = xx, xm = xx;
      xp(a) += hx(a); xm(a) -= hx(a);
      g(a) = (pen(build(xp)) - pen(build(xm))) / (2.0 * hx(a));
    }
    return g;
  };
  arma::vec g0 = penGrad(x);
  if (!g0.is_finite() || arma::all(g0 == 0.0)) return false;
  auto grad = [&](const arma::vec &xx) {
    arma::mat Gi = arma::inv_sympd(build(xx));
    arma::mat D = nsub * (Gi - Gi * S * Gi);
    arma::vec g = penGrad(xx);
    for (arma::uword a = 0; a < nf; ++a) g(a) += (fr[a] == fc[a] ? 1.0 : 2.0) * D(fr[a], fc[a]);
    return g;
  };
  double fcur = obj(x);
  if (!R_FINITE(fcur)) return false;
  bool moved = false;
  for (int it = 0; it < 50; ++it) {
    arma::vec g = grad(x);
    if (!g.is_finite()) break;
    arma::mat H(nf, nf);
    bool hOk = true;
    for (arma::uword a = 0; a < nf; ++a) {
      double h = 10.0 * hx(a);
      arma::vec xp = x, xm = x;
      xp(a) += h; xm(a) -= h;
      if (!R_FINITE(obj(xp)) || !R_FINITE(obj(xm))) { hOk = false; break; }
      H.col(a) = (grad(xp) - grad(xm)) / (2.0 * h);
    }
    arma::vec step, ev;
    if (hOk) H = 0.5 * (H + H.t());
    if (!hOk || !arma::eig_sym(ev, H) || ev.min() <= 0.0 || !arma::solve(step, H, g) ||
        !step.is_finite()) {
      step = g * (std::max(1e-3, 0.1 * arma::norm(x)) / std::max(1e-300, arma::norm(g)));
    }
    double t = 1.0, fn = R_PosInf;
    arma::vec xn;
    for (int ls = 0; ls < 30; ++ls) {
      xn = x - t * step;
      fn = obj(xn);
      if (R_FINITE(fn) && fn <= fcur) break;
      t *= 0.5;
    }
    if (!(R_FINITE(fn) && fn <= fcur)) break;
    double dx = arma::norm(xn - x);
    x = xn; fcur = fn; moved = true;
    if (dx < 1e-10 * (1.0 + arma::norm(x))) break;
  }
  if (!moved) return false;
  G0 = build(x);
  return true;
}

// Add the free off-diagonals (isFree(i, j), i > j) to the penalized entries
// fr/fc, starting G0 there at the closed-form update Sm.
template <class F>
static void penOmegaAddFreeOff(arma::mat &G0, const arma::mat &Sm, F isFree,
                               std::vector<arma::uword> &fr, std::vector<arma::uword> &fc) {
  for (arma::uword j = 0; j < G0.n_rows; ++j)
    for (arma::uword i = j + 1; i < G0.n_rows; ++i) {
      if (!isFree(i, j)) continue;
      G0(i, j) = G0(j, i) = Sm(i, j);
      fr.push_back(i); fc.push_back(j);
    }
}

// Copy the penalized off-diagonals of G into off; true when there were any.
static bool penOmegaPutOff(const arma::mat &G, const std::vector<arma::uword> &fr,
                           const std::vector<arma::uword> &fc, arma::mat &off) {
  bool any = false;
  for (size_t a = 0; a < fr.size(); ++a) {
    if (fr[a] == fc[a]) continue;
    off(fr[a], fc[a]) = off(fc[a], fr[a]) = G(fr[a], fc[a]);
    any = true;
  }
  return any;
}

// Make G0 a usable start for penOmegaMstepCore(): halve its free off-diagonal
// entries (fr[a] != fc[a]) toward zero, then zero them.  False when G0 stays
// non positive definite (its held entries alone are infeasible).
static bool penOmegaPdStart(arma::mat &G0, const std::vector<arma::uword> &fr,
                            const std::vector<arma::uword> &fc) {
  arma::mat L;
  for (int t = 0; t <= 9; ++t) {
    if (G0.is_finite() && arma::chol(L, G0)) return true;
    for (size_t a = 0; a < fr.size(); ++a) {
      if (fr[a] == fc[a]) continue;
      double v = t == 8 ? 0.0 : 0.5 * G0(fr[a], fc[a]);
      G0(fr[a], fc[a]) = v; G0(fc[a], fr[a]) = v;
    }
  }
  return false;
}

#endif
