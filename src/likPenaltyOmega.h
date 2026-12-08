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
// own moment count in place of nsub (< 0 keeps nsub); Gstart, when given, is a
// second start (the better end point wins); nonneg[a] keeps parameter a >= 0.
// Damped Newton with an FD Hessian, G kept positive definite.  Returns false
// (G0 untouched) when the penalty does not depend on the free parameters or no
// step was taken.
template <class Pen>
static bool penOmegaMstepCore(arma::mat &G0, const arma::mat &S, const penOmegaCells &cells,
                              double nsub, Pen pen, const arma::vec &wDiag = arma::vec(),
                              const arma::mat *Gstart = NULL,
                              const std::vector<char> &nonneg = std::vector<char>(),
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
  auto lb = [&](arma::uword a) { return a < nonneg.size() && nonneg[a]; };
  // a centered difference would reach a bound or a zero variance
  auto oneSided = [&](arma::uword a, double xm) {
    return (lb(a) || cells[a][0].first == cells[a][0].second) && xm <= 0.0;
  };
  // project onto the bounds
  auto proj = [&](arma::vec &v) {
    for (arma::uword a = 0; a < nf; ++a) if (lb(a) && v(a) < 0.0) v(a) = 0.0;
  };
  auto obj = [&](const arma::vec &x) {
    for (arma::uword a = 0; a < nf; ++a) {
      if (lb(a) && x(a) < 0.0) return R_PosInf;
    }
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
      // one-sided (second order) at a bound
      if (oneSided(a, xm(a))) {
        arma::vec xp2 = xx;
        xp2(a) += 2.0 * hx(a);
        g(a) = (-3.0 * pen(build(xx)) + 4.0 * pen(build(xp)) - pen(build(xp2))) / (2.0 * hx(a));
      } else {
        g(a) = (pen(build(xp)) - pen(build(xm))) / (2.0 * hx(a));
      }
    }
    return g;
  };
  const bool hasStart = Gstart != NULL && Gstart->n_rows == Gc.n_rows && Gstart->n_cols == Gc.n_cols;
  arma::vec xs(nf);
  if (hasStart) {
    for (arma::uword a = 0; a < nf; ++a) xs(a) = (*Gstart)(cells[a][0].first, cells[a][0].second);
    proj(xs);
  }
  // a start moved onto a bound is a change to G0 even if no step follows
  const arma::vec xRaw = x;
  proj(x);
  const bool projected = arma::any(x != xRaw);
  // nothing to do when the penalty does not depend on the free parameters;
  // probed off the bound too, since a penalty can be flat exactly at it
  auto flat = [&](const arma::vec &g) { return !g.is_finite() || arma::all(g == 0.0); };
  arma::vec xi = x;
  {
    const arma::vec hi = steps(x);
    for (arma::uword a = 0; a < nf; ++a) if (lb(a)) xi(a) = std::max(xi(a), opt.hessStep * hi(a));
  }
  arma::vec g0 = penGrad(x);
  if (flat(g0)) g0 = penGrad(xi);
  if (hasStart && flat(g0)) g0 = penGrad(xs);
  if (flat(g0)) return false;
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
      arma::vec hx = steps(xd);
      // within a step of the bound and pushed toward it: move onto it
      for (arma::uword a = 0; a < nf; ++a) {
        if (!(lb(a) && xd(a) > 0.0 && xd(a) <= opt.hessStep * hx(a) && g(a) > 0.0)) continue;
        arma::vec xt = xd;
        xt(a) = 0.0;
        const double ft = obj(xt);
        if (R_FINITE(ft) && ft <= fcur) { xd = xt; fcur = ft; mv = true; }
      }
      g = grad(xd);
      if (!g.is_finite()) break;
      hx = steps(xd);
      // a parameter held at its bound by the gradient stays out of the step
      std::vector<char> held(nf, 0);
      for (arma::uword a = 0; a < nf; ++a) held[a] = lb(a) && xd(a) <= 0.0 && g(a) > 0.0;
      arma::mat H(nf, nf, arma::fill::zeros);
      bool hOk = true;
      for (arma::uword a = 0; a < nf; ++a) {
        if (held[a]) continue;
        double h = opt.hessStep * hx(a);
        arma::vec xp = xd, xm = xd;
        xp(a) += h; xm(a) -= h;
        if (!R_FINITE(obj(xp))) { hOk = false; break; }
        if (oneSided(a, xm(a))) {
          H.col(a) = (grad(xp) - g) / h;
        } else {
          if (!R_FINITE(obj(xm))) { hOk = false; break; }
          H.col(a) = (grad(xp) - grad(xm)) / (2.0 * h);
        }
      }
      arma::vec gs = g;
      for (arma::uword a = 0; a < nf; ++a) {
        if (!held[a]) continue;
        gs(a) = 0.0;
        if (hOk) { H.row(a).zeros(); H.col(a).zeros(); H(a, a) = 1.0; }
      }
      if (arma::all(gs == 0.0)) break;
      arma::vec step, ev;
      const arma::vec sd = gs * (std::max(1e-3, 0.1 * arma::norm(xd)) / std::max(1e-300, arma::norm(gs)));
      if (hOk) H = 0.5 * (H + H.t());
      if (!hOk || !arma::eig_sym(ev, H) || ev.min() <= 0.0 || !arma::solve(step, H, gs) ||
          !step.is_finite()) {
        step = sd;
      }
      double fn = R_PosInf;
      arma::vec xn;
      bool clipped = false;
      // projection can make the Newton step uphill near a bound; then descend the gradient
      for (int k = 0; k < 2; ++k) {
        double t = 1.0;
        for (int ls = 0; ls < opt.lineSearch; ++ls) {
          xn = xd - t * step;
          const arma::vec xu = xn;
          proj(xn);
          clipped = arma::any(xn != xu);
          fn = obj(xn);
          if (R_FINITE(fn) && fn < fcur) break;
          t *= 0.5;
        }
        if ((R_FINITE(fn) && fn < fcur) || arma::all(step == sd)) break;
        step = sd;
      }
      if (!(R_FINITE(fn) && fn < fcur)) break;
      double dx = arma::norm(xn - xd);
      xd = xn; fcur = fn; mv = true;
      // a step cut short by a bound re-solves on the bound before stopping
      if (!clipped && dx < opt.tol * (1.0 + arma::norm(xd))) break;
    }
    return fcur;
  };
  bool moved = projected;
  double fx = descend(x, moved);
  // the penalized objective can have a second minimum away from the moments
  if (hasStart) {
    bool movedS = false;
    double fs = descend(xs, movedS);
    if (R_FINITE(fs) && (!R_FINITE(fx) || fs < fx)) { x = xs; fx = fs; moved = true; }
  }
  // a penalty undefined on the bound: start just inside it
  if (!R_FINITE(fx) && arma::any(xi != x)) {
    bool movedI = false;
    double fi = descend(xi, movedI);
    if (R_FINITE(fi)) { x = xi; fx = fi; moved = true; }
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
  return penOmegaMstepCore(G0, S, cells, nsub, pen, arma::vec(), NULL, std::vector<char>(), opt);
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
