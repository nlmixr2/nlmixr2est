#ifndef __NLMIXR2EST_LIKPENALTY_OMEGA_H__
#define __NLMIXR2EST_LIKPENALTY_OMEGA_H__
// Penalized omega M-step shared by the EM-type methods (saem, imp family).
#include <RcppArmadillo.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <utility>

typedef std::vector<std::vector<std::pair<arma::uword, arma::uword> > > penOmegaCells;

// Newton settings (saemControl(penOmega*)); FD steps are fdStep * sd, at least
// fdStep * fdFloor, and the Hessian differences use hessStep times that.
struct penOmegaOpts {
  double fdStep = 1e-5;
  double fdFloor = 1e-8;
  double hessStep = 10.0;
  int maxIter = 50;
  int lineSearch = 30;
  double tol = 1e-10;
};

// the penOmega* settings of a control list (absent ones keep the defaults)
static inline penOmegaOpts penOmegaOptsFrom(const Rcpp::List &x) {
  penOmegaOpts o;
  if (x.containsElementNamed("penOmegaFdStep")) o.fdStep = Rcpp::as<double>(x["penOmegaFdStep"]);
  if (x.containsElementNamed("penOmegaFdFloor")) o.fdFloor = Rcpp::as<double>(x["penOmegaFdFloor"]);
  if (x.containsElementNamed("penOmegaHessStep")) o.hessStep = Rcpp::as<double>(x["penOmegaHessStep"]);
  if (x.containsElementNamed("penOmegaMaxIter")) o.maxIter = Rcpp::as<int>(x["penOmegaMaxIter"]);
  if (x.containsElementNamed("penOmegaLineSearch")) o.lineSearch = Rcpp::as<int>(x["penOmegaLineSearch"]);
  if (x.containsElementNamed("penOmegaTol")) o.tol = Rcpp::as<double>(x["penOmegaTol"]);
  return o;
}

// S holds the complete-data moments: the closed-form update minimizes
// nsub*(log|G| + tr(G^-1 S)).  With an omega-dependent population penalty pen(G)
// (-2LL scale) G0 becomes the minimizer of that plus pen(G) over the free
// parameters cells[a], each a set of lower-triangle entries held equal (tied),
// starting from G0's values; every other entry stays at its (constrained:
// masked or fixed) G0 value.  wDiag(c) >= 0 gives a diagonal-only column c its
// own moment count in place of nsub (< 0 keeps nsub); Gstart, when given, is a second start
// (the better end point wins).  Damped Newton with an FD Hessian, G kept
// positive definite.  Returns false (G0 untouched) when the penalty does not
// depend on the free parameters or no step was taken.
template <class Pen>
static bool penOmegaMstepCore(arma::mat &G0, const arma::mat &S, const penOmegaCells &cells,
                              double nsub, Pen pen, const arma::vec &wDiag = arma::vec(),
                              const arma::mat *Gstart = NULL,
                              const penOmegaOpts &opt = penOmegaOpts()) {
  const arma::uword nf = cells.size();
  if (nf == 0 || G0.n_elem == 0 || S.n_rows != G0.n_rows) return false;
  const bool useW = wDiag.n_elem == G0.n_rows;
  const arma::mat Gc = G0;
  auto build = [&](const arma::vec &x) {
    arma::mat G = Gc;
    for (arma::uword a = 0; a < nf; ++a) {
      for (const auto &rc : cells[a]) { G(rc.first, rc.second) = x(a); G(rc.second, rc.first) = x(a); }
    }
    return G;
  };
  auto obj = [&](const arma::vec &x) {
    arma::mat G = build(x), L;
    if (!arma::chol(L, G)) return R_PosInf;
    arma::mat Gi = arma::inv_sympd(G);
    double v = 2.0 * nsub * arma::accu(arma::log(L.diag())) + nsub * arma::accu(Gi % S) + pen(G);
    if (useW) {
      for (arma::uword c = 0; c < G.n_rows; ++c) {
        if (wDiag(c) >= 0.0) v += (wDiag(c) - nsub) * (std::log(G(c, c)) + S(c, c) / G(c, c));
      }
    }
    return R_FINITE(v) ? v : R_PosInf;
  };
  arma::vec x(nf);
  for (arma::uword a = 0; a < nf; ++a) {
    if (cells[a].empty()) return false;
    x(a) = Gc(cells[a][0].first, cells[a][0].second);
  }
  // FD steps scaled to the variances at xx, not at G0 (a second start can be far off)
  auto steps = [&](const arma::vec &xx) {
    arma::mat G = build(xx);
    arma::vec h(nf);
    for (arma::uword a = 0; a < nf; ++a) {
      const arma::uword r = cells[a][0].first, c = cells[a][0].second;
      h(a) = opt.fdStep * std::max(std::sqrt(std::fabs(G(r, r) * G(c, c))), opt.fdFloor);
    }
    return h;
  };
  auto penGrad = [&](const arma::vec &xx) {
    arma::vec g(nf), hx = steps(xx);
    for (arma::uword a = 0; a < nf; ++a) {
      arma::vec xp = xx, xm = xx;
      xp(a) += hx(a); xm(a) -= hx(a);
      g(a) = (pen(build(xp)) - pen(build(xm))) / (2.0 * hx(a));
    }
    return g;
  };
  const bool hasStart = Gstart != NULL && Gstart->n_rows == Gc.n_rows && Gstart->n_cols == Gc.n_cols;
  arma::vec xs(nf);
  if (hasStart) {
    for (arma::uword a = 0; a < nf; ++a) xs(a) = (*Gstart)(cells[a][0].first, cells[a][0].second);
  }
  // nothing to do when the penalty does not depend on the free parameters
  arma::vec g0 = penGrad(x);
  if (!g0.is_finite() && hasStart) g0 = penGrad(xs);
  if (!g0.is_finite() || arma::all(g0 == 0.0)) return false;
  auto grad = [&](const arma::vec &xx) {
    arma::mat G = build(xx);
    arma::mat Gi = arma::inv_sympd(G);
    arma::mat D = nsub * (Gi - Gi * S * Gi);
    if (useW) {
      for (arma::uword c = 0; c < G.n_rows; ++c) {
        if (wDiag(c) >= 0.0) D(c, c) += (wDiag(c) - nsub) * (1.0 / G(c, c) - S(c, c) / (G(c, c) * G(c, c)));
      }
    }
    arma::vec g = penGrad(xx);
    for (arma::uword a = 0; a < nf; ++a) {
      for (const auto &rc : cells[a]) g(a) += (rc.first == rc.second ? 1.0 : 2.0) * D(rc.first, rc.second);
    }
    return g;
  };
  // damped Newton from xd (updated in place); returns the objective reached
  auto descend = [&](arma::vec &xd, bool &mv) {
    double fcur = obj(xd);
    if (!R_FINITE(fcur)) return R_PosInf;
    for (int it = 0; it < opt.maxIter; ++it) {
      arma::vec g = grad(xd);
      if (!g.is_finite()) break;
      arma::mat H(nf, nf);
      bool hOk = true;
      const arma::vec hx = steps(xd);
      for (arma::uword a = 0; a < nf; ++a) {
        double h = opt.hessStep * hx(a);
        arma::vec xp = xd, xm = xd;
        xp(a) += h; xm(a) -= h;
        if (!R_FINITE(obj(xp)) || !R_FINITE(obj(xm))) { hOk = false; break; }
        H.col(a) = (grad(xp) - grad(xm)) / (2.0 * h);
      }
      arma::vec step, ev;
      if (hOk) H = 0.5 * (H + H.t());
      if (!hOk || !arma::eig_sym(ev, H) || ev.min() <= 0.0 || !arma::solve(step, H, g) ||
          !step.is_finite()) {
        step = g * (std::max(1e-3, 0.1 * arma::norm(xd)) / std::max(1e-300, arma::norm(g)));
      }
      double t = 1.0, fn = R_PosInf;
      arma::vec xn;
      for (int ls = 0; ls < opt.lineSearch; ++ls) {
        xn = xd - t * step;
        fn = obj(xn);
        if (R_FINITE(fn) && fn <= fcur) break;
        t *= 0.5;
      }
      if (!(R_FINITE(fn) && fn <= fcur)) break;
      double dx = arma::norm(xn - xd);
      xd = xn; fcur = fn; mv = true;
      if (dx < opt.tol * (1.0 + arma::norm(xd))) break;
    }
    return fcur;
  };
  bool moved = false;
  double fx = descend(x, moved);
  // the penalized objective can have a second minimum away from the moments
  if (hasStart) {
    bool movedS = false;
    double fs = descend(xs, movedS);
    if (R_FINITE(fs) && (!R_FINITE(fx) || fs < fx)) { x = xs; fx = fs; moved = true; }
  }
  if (!R_FINITE(fx)) return false;
  if (!moved) return false;
  G0 = build(x);
  return true;
}

// one free parameter per lower-triangle entry (fr[a], fc[a])
template <class Pen>
static bool penOmegaMstepCore(arma::mat &G0, const arma::mat &S, const std::vector<arma::uword> &fr,
                              const std::vector<arma::uword> &fc, double nsub, Pen pen,
                              const penOmegaOpts &opt = penOmegaOpts()) {
  penOmegaCells cells(fr.size());
  for (size_t a = 0; a < fr.size(); ++a) cells[a].emplace_back(fr[a], fc[a]);
  return penOmegaMstepCore(G0, S, cells, nsub, pen, arma::vec(), NULL, opt);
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
