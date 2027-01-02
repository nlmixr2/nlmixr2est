// Shared building blocks of the Newton steps the estimation methods take (saem, imp, npag, the
// likelihood-penalty M-step, the inner eta-mode polishes): a ridge-damped Newton solve, a
// backtracking step search and the polish loop.  Each caller passes its own schedule.
#ifndef NLMIXR2EST_NEWTON_STEP_H
#define NLMIXR2EST_NEWTON_STEP_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Ridge schedule shared by the damped solves and factorizations below: try k adds
// lam_k = b_k * scale to the diagonal, where b_0 = first, b_{k+1} = second when b_k == 0 (an
// undamped first try) and b_k * factor otherwise; b_k == 0 adds nothing.
struct NewtonRidge {
  double first, second, factor, scale;
  int tries;
  template <class Try>
  bool run(const arma::mat &H, Try tryOn) const {
    double b = first;
    for (int k = 0; k < tries; ++k) {
      arma::mat Hd = H;
      if (b != 0.0) Hd.diag() += b * scale;
      if (tryOn(Hd)) return true;
      b = (b == 0.0) ? second : b * factor;
    }
    return false;
  }
};

// Solve (H + lam I) step = rhs along the ridge schedule, keeping the first finite solution
// accept(step) takes.  A positive rcondMin also requires rcond(H + lam I) > rcondMin.
template <class Accept>
inline bool newtonRidgeSolve(const arma::mat &H, const arma::vec &rhs, arma::vec &step,
                             const NewtonRidge &ridge, const arma::solve_opts::opts &opts,
                             double rcondMin, Accept accept) {
  return ridge.run(H, [&](const arma::mat &Hd) {
    arma::vec cand;
    if ((rcondMin > 0.0 && !(arma::rcond(Hd) > rcondMin)) || !arma::solve(cand, Hd, rhs, opts) ||
        !cand.is_finite() || !accept(cand)) {
      return false;
    }
    step = cand;
    return true;
  });
}

inline bool newtonRidgeSolve(const arma::mat &H, const arma::vec &rhs, arma::vec &step,
                             const NewtonRidge &ridge, const arma::solve_opts::opts &opts,
                             double rcondMin = 0.0) {
  return newtonRidgeSolve(H, rhs, step, ridge, opts, rcondMin,
                          [](const arma::vec &) { return true; });
}

// Lower Cholesky factor L of H + lam I along the ridge schedule; `factored` (when given) gets
// the matrix that was factored.
inline bool newtonRidgeChol(const arma::mat &H, arma::mat &L, const NewtonRidge &ridge,
                            arma::mat *factored = nullptr) {
  return ridge.run(H, [&](const arma::mat &Hd) {
    if (!arma::chol(L, Hd, "lower")) return false;
    if (factored) *factored = Hd;
    return true;
  });
}

// Step length to the first bound a free direction d reaches from s; returns that coordinate
// (n when none is in reach) and sets alpha (at most 1) and side (-1 lo, 1 hi).
inline arma::uword newtonBoxFirstBound(const arma::vec &s, const arma::vec &d, const arma::uvec &idx,
                                       const arma::vec &lo, const arma::vec &hi, double &alpha, int &side) {
  const arma::uword n = s.n_elem;
  arma::uword block = n;
  alpha = 1.0;
  side = 0;
  for (arma::uword k = 0; k < idx.n_elem; ++k) {
    const arma::uword j = idx[k];
    const double to = d[k] < 0.0 ? lo[j] : hi[j];
    if (d[k] == 0.0 || !std::isfinite(to)) continue;
    const double a = (to - s[j]) / d[k];
    if (a < alpha) {
      alpha = std::max(a, 0.0);
      block = j;
      side = d[k] < 0.0 ? -1 : 1;
    }
  }
  return block;
}

// The held bound whose coordinate the gradient pulls back most (n when none).
inline arma::uword newtonBoxRelease(const arma::vec &rEnd, const std::vector<int> &at,
                                    const arma::vec &lo, const arma::vec &hi) {
  const arma::uword n = rEnd.n_elem;
  arma::uword rel = n;
  double worst = 0.0;
  for (arma::uword j = 0; j < n; ++j) {
    if (at[j] == 0) continue;
    const double in = -at[j] * rEnd[j];
    if (in > worst && lo[j] < hi[j]) {
      worst = in;
      rel = j;
    }
  }
  return rel;
}

// For positive definite H, maximize g's - s'Hs/2 over the box lo <= s <= hi (lo <= 0 <= hi) by a primal active set that
// starts at s = 0.  solveFree(Hf, gf, idx, d) solves for the direction d of the free coordinates
// idx, with s holding the part taken so far, and returns whether it could.  With no bound in
// reach this is one solve and s = d.
// Returns false when the first solve fails; a later failure keeps the feasible step so far.
template <class SolveFree>
inline bool newtonBoxStep(const arma::mat &H, const arma::vec &g, const arma::vec &lo,
                          const arma::vec &hi, arma::vec &s, SolveFree solveFree) {
  const arma::uword n = g.n_elem;
  s.zeros(n);
  std::vector<int> at(n, 0); // -1 held at lo, 1 held at hi, 0 free
  for (arma::uword pass = 0; pass < 10 * (n + 1); ++pass) {
    const arma::vec r = (pass == 0) ? g : arma::vec(g - H * s);
    std::vector<arma::uword> freeIdx;
    for (arma::uword j = 0; j < n; ++j) {
      if (at[j] == 0) freeIdx.push_back(j);
    }
    if (!freeIdx.empty()) {
      const arma::uvec idx(freeIdx);
      arma::vec d;
      if (!solveFree(arma::mat(H.submat(idx, idx)), arma::vec(r.elem(idx)), idx, d)) return pass > 0;
      // go to the first bound in the way
      double alpha = 1.0;
      int side = 0;
      const arma::uword block = newtonBoxFirstBound(s, d, idx, lo, hi, alpha, side);
      for (arma::uword k = 0; k < idx.n_elem; ++k) s[idx[k]] += alpha * d[k];
      if (block < n) {
        at[block] = side;
        s[block] = side > 0 ? hi[block] : lo[block];
        continue;
      }
    }
    // release the bound that holds its coordinate back the most
    const arma::uword rel = newtonBoxRelease(g - H * s, at, lo, hi);
    if (rel == n) break;
    at[rel] = 0;
  }
  return true;
}

// Backtracking: tryAt(t) for t = t0, t0 / div, t0 / div^2, ... (at most maxTry), stopping at
// the first t it accepts.  Returns whether one was accepted.
template <class Try>
inline bool newtonBacktrack(double t0, double div, int maxTry, Try tryAt) {
  double t = t0;
  for (int k = 0; k < maxTry; ++k, t /= div) {
    if (tryAt(t)) return true;
  }
  return false;
}

// The end game both inner-mode Newton polishes share (etaNewtonPolish, trustPolishEta): from a point with
// objective f and Newton-step size `size`, take at most maxIt steps while size > tol.  trial(f1) solves at
// the stepped point; nextSize() is the Newton-step size there.  A trial that fails or raises f by more than
// fSlack is undone; one whose step does not shrink below shrink * size is undone when rejectStall, else kept
// as the last step.  keep(size) commits a trial and sets the size for the next test (false: undo, stop).
// Returns the number of steps kept.
template <class Trial, class NextSize, class Keep, class Undo>
inline int etaNewtonPolishLoop(int maxIt, double tol, double fSlack, double shrink, bool rejectStall,
                               double &f, double size, Trial trial, NextSize nextSize, Keep keep, Undo undo) {
  int kept = 0;
  for (int it = 0; it < maxIt && size > tol; ++it) {
    double f1 = R_PosInf;
    if (!trial(f1) || !R_FINITE(f1) || !(f1 <= f + fSlack)) {
      undo();
      break;
    }
    const double size1 = nextSize();
    const bool stall = !(size1 < shrink * size);
    if (stall && rejectStall) {
      undo();
      break;
    }
    size = size1;
    if (!keep(size)) {
      undo();
      break;
    }
    f = f1;
    ++kept;
    if (stall) break;
  }
  return kept;
}

#endif // NLMIXR2EST_NEWTON_STEP_H
