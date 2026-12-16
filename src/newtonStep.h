// Shared building blocks of the Newton steps the estimation methods take (saem, imp, npag, the
// likelihood-penalty M-step, the inner eta-mode polishes): a ridge-damped Newton solve, a
// backtracking step search and the polish loop.  Each caller passes its own schedule.
#ifndef NLMIXR2EST_NEWTON_STEP_H
#define NLMIXR2EST_NEWTON_STEP_H

#include <RcppArmadillo.h>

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
