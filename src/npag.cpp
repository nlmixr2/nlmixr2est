// NPAG -- Nonparametric Adaptive Grid (Yamada 2021).  The estimation loop lives
// entirely here and reuses the FOCEI inner likelihood machinery in inner.cpp
// (via the np.h / imp.h numeric interfaces) to fill the Psi matrix of per-subject
// conditional likelihoods at each support point.  Called from foceiFitCpp_ in
// place of foceiOuter when est=="npag".
#include <RcppArmadillo.h>
#include "np.h"
#include "npCommon.h"
#include "minqaC.h"
#include "likInner0Trial.h"
#include "newtonStep.h"
#include "imp.h"   // M-step helpers (impSetEta/impSetOmega/impMapPass/...) reused for finalization

using namespace Rcpp;

// ---------------------------------------------------------------------------
// Residual-error theta optimization (per user: gamma is only a warm start).
// With the support points and weights FIXED, optimize the residual thetas
// (add/prop/lnorm/lambda/ar -- every endpoint) against the nonparametric -2LL
// with the bounded bobyqa optimizer.  This recovers what a single global gamma
// cannot: the add/prop ratio and per-endpoint magnitudes.
// Posterior-mean support eta of each subject given the current mixing distribution
// (support nspp x neta, weights nspp): E[eta | y_i] = sum_k w_k psi_ik phi_k /
// sum_k w_k psi_ik -- the individual random-effect estimate the residual step uses.
static arma::mat npPosteriorEta(const arma::mat& support, const arma::vec& weights,
                                int cores) {
  arma::mat psi;
  npBuildPsiCore(support, cores, psi);          // nsub x nspp
  arma::mat wpsi = psi;
  wpsi.each_row() %= weights.t();               // w_k psi_ik
  arma::vec denom = arma::sum(wpsi, 1);
  denom = arma::clamp(denom, 1e-300, arma::datum::inf);
  arma::mat num = wpsi * support;               // nsub x neta
  num.each_col() /= denom;
  return num;
}

// Context is passed to the R-callable objective through file-static pointers.  The
// residual (err) thetas and any structural "regressor" theta are optimized together
// against ONE extended-least-squares objective sum_obs((f-dv)^2/r + log(r)) at the
// posterior-mean etas.  The log(r) term keeps the residual scale from drifting to zero
// on a flexible support (the marginal likelihood rewards a vanishing residual because
// each support point can then fit its subjects arbitrarily well).  When the set
// includes a regressor (which shifts the ODE predictions), gNpReDerive re-derives the
// posterior-mean etas at each candidate so the eta grid cannot stale-absorb the
// structural shift -- that is what identifies the regressor.
namespace {
  std::vector<int> gNpOptIdx;              // fullTheta indices being optimized
  std::vector<int> gNpOptKind;            // 0 = free, 1 = positive (SD), 2 = corr
  arma::mat gNpPostEta;                    // per-subject etas for the ELS objective
  const arma::mat* gNpSupport = nullptr;   // support grid (for re-deriving the etas)
  const arma::vec* gNpWeights = nullptr;   // weights (for re-deriving the etas)
  int gNpCores = 1;
  bool gNpReDerive = false;                // re-derive the etas each candidate (regressor)

  // clamp a candidate to the parameter's natural range (belt-and-suspenders with
  // the bobyqa bounds): SD >= 0, continuous-AR correlation in (0,1).
  double npResidVal(double v, int kind) {
    if (kind == 1) return std::fabs(v);                                 // SD >= 0
    if (kind == 2) return std::max(0.0, std::min(0.999, v));            // AR corr in (0,1)
    return v;                                                           // lambda etc.
  }

  // Reference objective at the optimizer's starting point, used to scale the
  // out-of-domain penalty below.  R_PosInf when unset (nothing to scale against yet).
  double gNpResidRef = R_PosInf;

  // Out-of-domain penalty shape.  The penalty is
  //     ref + NP_RESID_PENALTY_MULT * (1 + |ref|)
  // which is strictly worse than `ref` for either sign of ref, and worse than any
  // objective within a factor of NP_RESID_PENALTY_MULT of the starting point -- the
  // multiplier is what buys the margin, so it wants to be large relative to how far a
  // feasible objective can move during one residual step, and small enough not to
  // wreck bobyqa's quadratic conditioning.  1e4 sits comfortably between: residual
  // steps move the objective by O(1)-O(100) here.
  const double NP_RESID_PENALTY_MULT = 1e4;
  // Unscaled fallback, used only if gNpResidRef were somehow unset.  npOptimizeResid
  // returns early when the starting objective is non-finite, so this is unreachable;
  // it is kept so the function is total.  It is deliberately NOT the primary path: an
  // absolute constant can be SMALLER than a legitimate objective on a large problem,
  // which would make the infeasible region look attractive.
  const double NP_RESID_PENALTY_ABS = 1e10;

  double npResidPenalty() {
    if (!std::isfinite(gNpResidRef)) return NP_RESID_PENALTY_ABS;
    return gNpResidRef + NP_RESID_PENALTY_MULT * (1.0 + std::fabs(gNpResidRef));
  }

  double npResidObjVal(const double *p) {
    // a candidate the optimizer may reject: its solve retries stay per subject
    LikInner0TrialScope trial;
    for (size_t j = 0; j < gNpOptIdx.size(); ++j)
      impSetThetaAll(gNpOptIdx[j], npResidVal(p[j], gNpOptKind[j]));
    if (gNpReDerive)
      gNpPostEta = npPosteriorEta(*gNpSupport, *gNpWeights, gNpCores);
    double v = npResidELS(gNpPostEta);
    if (std::isfinite(v)) return v;
    // A candidate the model itself rejects -- e.g. a hand-written ll() taking log() of
    // a parameter that went negative, which rxode2's safeLog=2 turns into NaN.  bobyqa
    // builds a quadratic from 2n+1 sampled points, so handing it R_PosInf makes the
    // interpolation coefficients NaN and the whole step is then garbage rather than a
    // rejection -- which is how a negative SD still survived the domain check.  Give it
    // a large FINITE value instead, scaled to the objective so it dominates without
    // wrecking conditioning.  It is a flat plateau: it stops the infeasible region from
    // attracting the optimizer, but carries no gradient back toward feasibility.
    return npResidPenalty();
  }
}

namespace {
  bool gNpRegNewton = false;      // regressors take Newton steps on the marginal likelihood
  int gNpRegN = 0;                // regressors appended at the end of the optimized set
  int gNpRegNewtonSteps = 0;      // accepted Newton steps (diagnostic)
  // one step per call in "alternate" mode, as the saem/imp M-steps do: iterating
  // to convergence with the support held drifts along the regressor/support ridge
  int gNpRegMaxIt = 1;
}

int npRegressNewtonSet(Rcpp::List control, int cores) {
  gNpRegNewtonSteps = 0;
  gNpRegNewton = control.containsElementNamed("npRegressNewton") &&
    Rcpp::as<bool>(control["npRegressNewton"]) &&
    npThetaSensWired();
  gNpRegN = control.containsElementNamed("npRegressIdx") ?
    Rf_length(control["npRegressIdx"]) : 0;
  // "final" mode calls the step once, at the converged support
  gNpRegMaxIt = (control.containsElementNamed("npResidMode") &&
                 Rcpp::as<int>(control["npResidMode"]) == 2) ? 20 : 1;
  // a theta-sens model wider than the inner one sizes the pool: run serial as imp does
  return (gNpRegNewton && impPoolSizing()) ? 1 : cores;
}

template <typename T>
static std::vector<T> npPick(const std::vector<T>& v, const std::vector<int>& at) {
  std::vector<T> out;
  for (int j : at) if (j < (int)v.size()) out.push_back(v[j]);
  return out;
}

// Puts the thetas idx back at th0 on scope exit unless kept (a throw included).
struct NpThetaRestore {
  const std::vector<int>& idx;
  std::vector<double> th0;
  bool keep = false;
  explicit NpThetaRestore(const std::vector<int>& i) : idx(i), th0(i.size()) {
    for (size_t j = 0; j < idx.size(); ++j) th0[j] = impGetFullThetaVal(idx[j]);
  }
  ~NpThetaRestore() {
    if (!keep) for (size_t j = 0; j < idx.size(); ++j) impSetThetaAll(idx[j], th0[j]);
  }
};

// Turns the Newton route off for a nested call, back on at scope exit.
struct NpRegNewtonOff {
  NpRegNewtonOff() { gNpRegNewton = false; }
  ~NpRegNewtonOff() { gNpRegNewton = true; }
};

// One step-halving trial: sets the thetas regIdx to th0 + h * step clamped to
// [lo, hi] and returns the marginal likelihood there; rel gets the largest
// relative theta move.  The halving may reject it, so its solve retries stay per
// subject (#2114).
static double npRegressTrial(const arma::mat& support, const arma::vec& w, int cores,
                             const std::vector<int>& regIdx, const std::vector<double>& th0,
                             const arma::vec& step, double h,
                             const std::vector<double>& lo, const std::vector<double>& hi,
                             arma::cube& resp, double& rel) {
  rel = 0.0;
  bool zero = false;
  for (size_t j = 0; j < regIdx.size(); ++j) {
    double v = th0[j] + h * step[j];
    if (j < lo.size() && std::isfinite(lo[j])) v = std::max(v, lo[j]);
    if (j < hi.size() && std::isfinite(hi[j])) v = std::min(v, hi[j]);
    rel = std::max(rel, std::fabs(v - th0[j]) / std::max(1.0, std::fabs(th0[j])));
    zero = zero || v == 0.0;
    impSetThetaAll(regIdx[j], v);
  }
  LikInner0TrialScope trial;
  impZeroVarReset();
  double ll = npPosteriorCube(support, w, cores, &resp);
  // an SD clamped to 0: the likelihood took a variance of 0 as 1
  return zero && impZeroVarSeen() ? R_NegInf : ll;
}

// Newton iterations on the thetas regIdx (regressors and scored residual thetas,
// all with sensitivity columns) against the marginal likelihood with the support
// and weights held, from the exact theta sensitivities (event jump sensitivities
// included).  Each step is clamped to the bounds and halved until the likelihood
// does not decrease.  False when the starting likelihood is not finite (the
// caller then uses bobyqa).
static bool npRegressNewton(const arma::mat& support, const arma::vec& w, int cores,
                            const std::vector<int>& regIdx,
                            const std::vector<double>& lo, const std::vector<double>& hi) {
  const int nr = (int)regIdx.size();
  std::vector<int> sensIdx = impThetaSensIdxVec();
  arma::uvec upos(nr);
  for (int j = 0; j < nr; ++j)
    upos[j] = std::find(sensIdx.begin(), sensIdx.end(), regIdx[j]) - sensIdx.begin();
  arma::cube resp;
  double ll = npPosteriorCube(support, w, cores, &resp);
  if (!std::isfinite(ll)) return false;
  for (int it = 0; it < gNpRegMaxIt; ++it) {
    arma::vec g; arma::mat H;
    npThetaSensScore(support, resp, cores, g, H);
    arma::vec gr = g.elem(upos);
    arma::mat Hr = H.submat(upos, upos);
    if (!gr.is_finite() || !Hr.is_finite()) break;
    arma::vec step;
    const double lm1 = 1e-6 * std::max(1.0, arma::max(arma::abs(Hr.diag())));
    if (!newtonRidgeSolve(Hr, gr, step, NewtonRidge{0.0, lm1, 100.0, 1.0, 8}, arma::solve_opts::none, 1e-12)) {
      break;
    }
    NpThetaRestore start(regIdx);
    const std::vector<double>& th0 = start.th0;
    double ll1 = R_NegInf, rel = 0.0;
    arma::cube resp1;
    // h = 1, 1/2, ..., 2^-9: the steps above 1e-3
    newtonBacktrack(1.0, 2.0, 10, [&](double h) {
      ll1 = npRegressTrial(support, w, cores, regIdx, th0, step, h, lo, hi, resp1, rel);
      start.keep = std::isfinite(ll1) && ll1 >= ll - 1e-10 * std::fabs(ll);
      return start.keep;
    });
    if (!start.keep) break;
    gNpRegNewtonSteps++;
    double dll = ll1 - ll;
    ll = ll1;
    resp = std::move(resp1);
    if (rel < 1e-6 || dll < 1e-8 * std::max(1.0, std::fabs(ll))) break;
  }
  return true;
}

// Optimize the residual thetas in idx (kinds in kind) at the posterior-mean etas
// given (support, weights), using bobyqa BOUNDED by the ini-block lower/upper on the
// extended-least-squares objective.  Warm-starts every variance-scale theta from the
// saem-style per-endpoint moment (additive: sqrt(mean err^2); proportional:
// sqrt(mean (err/f)^2)); when the optimized set is exactly one such scale per
// endpoint, the moment IS the ELS optimum, so it is used directly (no bobyqa) --
// EXCEPT when the endpoint actually had a censored (M3/M4) row dropped from its
// moment (npResidMoments()'s 4th column, issue #978): the variance of a truncated
// normal is always less than the untruncated one (a standard result -- see e.g. the
// inverse Mills ratio identity), so a moment built only from the surviving
// (uncensored) rows is a biased-low estimate of the true residual variance whenever
// the model is genuinely censored.  That case is now treated the same as a
// regressor -- disqualified from the fast path and refined against npResidELS,
// which correctly routes a censored row through doCensNormal1 instead of dropping
// it.  The (now merely biased, not catastrophic) moment is still used as bobyqa's
// starting point.
// optEnd[j]/optProp[j] describe idx[j]: optEnd 0-based endpoint (or -1 if not a
// variance scale), optProp 1 for proportional else 0.  obsEndpoint gives each
// observation's endpoint (subject-major getIndIx order) for the moment estimate.
// `freeze` is now vestigial (ELS always re-solves).  Leaves fullTheta at the
// optimum; returns the ELS value (R_PosInf if bobyqa failed, thetas left at start).
double npOptimizeResid(const arma::mat& support, const arma::vec& weights,
                       const std::vector<int>& idx,
                       const std::vector<int>& kind, int cores,
                       const std::vector<double>& lower,
                       const std::vector<double>& upper,
                       bool freeze,
                       const arma::ivec& obsEndpoint,
                       const std::vector<int>& optEnd,
                       const std::vector<int>& optProp,
                       bool reDerive, double rhoend) {
  int n = (int)idx.size();
  if (n == 0) return R_PosInf;
  if (reDerive && gNpRegNewton) {
    // every optimized theta with a sensitivity column (the regressors, and the
    // residual thetas imp also scores) takes the Newton step; the rest keep the
    // ELS bobyqa at the new structure
    std::vector<int> sensIdx = impThetaSensIdxVec(), onNewton, onEls;
    for (int j = 0; j < n; ++j) {
      bool has = std::find(sensIdx.begin(), sensIdx.end(), idx[j]) != sensIdx.end();
      (has ? onNewton : onEls).push_back(j);
    }
    // regressors are appended last; all of them need a column or bobyqa takes all
    bool regAll = true;
    for (int j = std::max(0, n - gNpRegN); j < n; ++j)
      regAll = regAll && std::find(onNewton.begin(), onNewton.end(), j) != onNewton.end();
    std::vector<double> lo(n, R_NegInf), hi(n, R_PosInf);
    for (int j = 0; j < n; ++j) {
      if (j < (int)lower.size()) lo[j] = lower[j];
      if (j < (int)upper.size()) hi[j] = upper[j];
    }
    if (regAll && npRegressNewton(support, weights, cores, npPick(idx, onNewton),
                                  npPick(lo, onNewton), npPick(hi, onNewton))) {
      if (onEls.empty()) return npResidELS(npPosteriorEta(support, weights, cores));
      // a mixture's posterior etas move with the residual scale: re-derive them
      // (Newton route off, so the call does not re-enter this branch)
      NpRegNewtonOff off;
      return npOptimizeResid(support, weights, npPick(idx, onEls), npPick(kind, onEls),
                                 cores, npPick(lower, onEls), npPick(upper, onEls), freeze,
                                 obsEndpoint, npPick(optEnd, onEls), npPick(optProp, onEls),
                                 impNmix() > 1, rhoend);
    }
  }
  gNpOptIdx = idx; gNpOptKind = kind;
  gNpSupport = &support; gNpWeights = &weights; gNpCores = cores;
  gNpReDerive = reDerive;
  gNpPostEta = npPosteriorEta(support, weights, cores);

  // saem-style moment warm start: per-endpoint additive / proportional SD at the
  // individual predictions.  Set each variance-scale theta to its moment.
  bool haveWarm = !optEnd.empty() && (int)optEnd.size() == n;
  // a lone scale per endpoint, no regressor; the moment reads component 0 only,
  // so a mixture refines it against the mixture-aware ELS
  bool allSimpleScale = haveWarm && !reDerive && impNmix() <= 1;
  if (haveWarm) {
    int nEnd = 0;
    for (int j = 0; j < n; ++j) nEnd = std::max(nEnd, optEnd[j] + 1);
    for (int j = 0; j < (int)obsEndpoint.n_elem; ++j) nEnd = std::max(nEnd, (int)obsEndpoint[j] + 1);
    arma::mat mom = npResidMoments(gNpPostEta, obsEndpoint, nEnd);
    std::vector<int> endCount(std::max(nEnd, 1), 0);
    for (int j = 0; j < n; ++j) if (optEnd[j] >= 0) endCount[optEnd[j]]++;
    for (int j = 0; j < n; ++j) {
      int e = optEnd[j];
      if (e < 0 || kind[j] != 1 || endCount[e] > 1) { allSimpleScale = false; continue; }
      double nn = mom(e, 2);
      if (nn <= 0.0) { allSimpleScale = false; continue; }
      // a censored row was dropped from this endpoint's moment -- it is a biased
      // warm start now, not the ELS optimum, so route through the optimizer (#978)
      if (mom(e, 3) > 0.0) allSimpleScale = false;
      double v = std::sqrt(mom(e, (optProp[j] == 1) ? 1 : 0) / nn);
      if (j < (int)lower.size() && std::isfinite(lower[j])) v = std::max(v, lower[j]);
      if (j < (int)upper.size() && std::isfinite(upper[j])) v = std::min(v, upper[j]);
      if (std::isfinite(v) && v > 0.0) impSetThetaAll(idx[j], v);
    }
    // simple path (one scale per endpoint, no regressor): the moment IS the estimate.
    if (allSimpleScale) return npResidELS(gNpPostEta);
  }

  std::vector<double> start(n);
  std::vector<double> par0(n), lo(n), hi(n);
  for (int j = 0; j < n; ++j) {
    double v = impGetFullThetaVal(idx[j]);
    if (kind[j] == 1) v = std::fabs(v);
    start[j] = v; par0[j] = v;
    lo[j] = (j < (int)lower.size()) ? lower[j] : R_NegInf;
    hi[j] = (j < (int)upper.size()) ? upper[j] : R_PosInf;
    // an unbounded regressor (kind 0, no ini bound) must not let bobyqa wander to an
    // extreme value where the profiled fit is spuriously flat; bracket it generously
    // around the start (in the parameter's own -- often log -- scale).
    if (kind[j] == 0) {
      if (!std::isfinite(lo[j])) lo[j] = v - 6.0;
      if (!std::isfinite(hi[j])) hi[j] = v + 6.0;
    }
  }
  // Scale for the out-of-domain penalty in npResidObjVal: the objective at the START.
  // Reset per call so a previous cycle (or the other engine -- npb shares this file's
  // statics) cannot leak its scale in.  If the START itself is infeasible there is
  // nothing to scale against and no feasible point to improve on, so do not run the
  // optimizer at all: leave the thetas where they are and report failure.  That also
  // keeps npResidObjVal's unscaled fallback unreachable, so it cannot ever be smaller
  // than a legitimate objective.
  gNpResidRef = R_PosInf;
  {
    double f0 = npResidELS(gNpPostEta);
    if (!std::isfinite(f0)) {
      for (int j = 0; j < n; ++j) impSetThetaAll(idx[j], npResidVal(start[j], kind[j]));
      return R_PosInf;
    }
    gNpResidRef = f0;
  }
  // PIN the current solve for a residual-only optimization: the err params do not
  // change f, so cache each subject's (per-component) states at the posterior
  // etas and freeze the ODE -- npResidELS then recomputes only r, no
  // re-integration (nMix-fold fewer solves for a mixture).  A structural
  // regressor (reDerive) DOES move f, so it must keep re-solving.
  bool doFreeze = freeze && !reDerive;
  if (doFreeze) npResidFreezeBuild(gNpPostEta);   // also sets op_focei.freezeOde
  // An SD of 0 can leave a variance of 0, which the likelihood takes as 1: where
  // the predictions move too, that can look like the optimum.
  auto objVal = [&](const double *p) {
    bool zero = false;
    for (int j = 0; !doFreeze && j < n; ++j) zero = zero || (kind[j] == 1 && p[j] == 0.0);
    if (!zero) return npResidObjVal(p);
    impZeroVarReset();
    double v = npResidObjVal(p);
    return impZeroVarSeen() ? npResidPenalty() : v;
  };
  // bobyqa (>=2 params) / bounded Brent (1 param), honoring the ini-block bounds
  // so the optimizer stays in the valid region.
  minqaCRes ret = boundedResidOptC(n, par0.data(), lo.data(), hi.data(),
                                   objVal,
                                   rhoend, 200 * n * n);
  // a lone parameter that moves the predictions can have several minima, and Brent
  // starts from the whole box: also search from the current value
  if (!freeze && !reDerive && n == 1) {
    auto inBox = [&](double v) { return v >= lo[0] && v <= hi[0]; };
    double x = min1D([&](double v) { return inBox(v) ? objVal(&v) : npResidPenalty(); },
                     par0[0], std::pow(DBL_EPSILON, 0.25));
    double fx = inBox(x) ? objVal(&x) : R_PosInf;
    if (fx < ret.value) { ret.x.assign(1, x); ret.value = fx; }
  }
  if (doFreeze) npResidFreezeClear();   // unfreezes op_focei.freezeOde
  double f = ret.value;
  bool didReDerive = gNpReDerive;
  gNpReDerive = false;
  if (!ISNA(f)) {
    const std::vector<double> &x = ret.x;
    for (int j = 0; j < n; ++j) impSetThetaAll(idx[j], npResidVal(x[j], kind[j]));
    // With a regressor, gNpPostEta was re-derived for every candidate bobyqa sampled, so
    // it currently belongs to the LAST point tried -- which is not the optimum it
    // returned.  Re-derive at the committed thetas before judging them, or the check
    // pairs the new thetas with someone else's etas.
    if (didReDerive) gNpPostEta = npPosteriorEta(*gNpSupport, *gNpWeights, gNpCores);
    // The optimizer's answer is only usable if the MODEL accepts it.  bobyqa returns the
    // best point it sampled, and with an out-of-domain penalty that is still a finite
    // number -- so `f` being non-NA says nothing about feasibility.  Committing an
    // infeasible x is how a hand-written ll() ended up fit at a NEGATIVE standard
    // deviation (nlmixr2/nlmixr2est#850): every later Psi was then built at a parameter
    // the likelihood cannot evaluate.  Re-check the committed point and fall back to the
    // start, which is feasible by construction, when it does not hold up.
    double fx = npResidELS(gNpPostEta);
    if (!std::isfinite(fx)) {
      for (int j = 0; j < n; ++j) impSetThetaAll(idx[j], npResidVal(start[j], kind[j]));
      return R_PosInf;
    }
    return fx;
  }
  for (int j = 0; j < n; ++j) impSetThetaAll(idx[j], npResidVal(start[j], kind[j]));
  return R_PosInf;
}

// NPAG tuning constants (Yamada 2021): eps convergence floor / objf tolerance /
// F-candidate tolerance / minimum scaled support-point distance.
struct npagCtl {
  int points = 2028;    // initial Sobol grid size
  int cycles = 100;     // maximum cycles
  int dfScan = -1;      // D(F) certificate scan size (-1 auto, 0 skip, >0 explicit)
  int cores = 1;
  double ratio = 1e-3;  // weight-threshold condensation (max*ratio)
  double qrTol = 1e-8;  // QR rank-revealing tolerance
  double epsInit = 0.2; // initial adaptive-grid fraction
  double thetaE = 1e-4; // eps floor
  double thetaG = 1e-4; // objf-change tolerance that halves eps
  double thetaF = 1e-2; // successive-F tolerance for the exit test
  double thetaD = 1e-4; // minimum scaled distance for daughter points
  double residRhoend = 1e-4; // bounded-bobyqa final trust-region radius (residual step)
  bool gammaOptimize = false; // optimize the residual-error magnitude (gamma)
  double gammaInit = 1.0;     // initial gamma multiplier
  double gammaDelta = 0.1;    // initial gamma step fraction
  bool trace = false;         // record the per-cycle parameter history (scale.h)
  arma::mat omModel;          // model Omega sparsity (for the trace push mask)
  int residMode = 1;          // residual theta opt: 0 none, 1 alternate, 2 final
  std::vector<int> residOptIdx;  // fullTheta indices of the non-fixed residual (err) thetas
  std::vector<int> residOptKind; // per-idx: 0 free (lambda), 1 SD (>0), 2 corr
  std::vector<double> residOptLower; // ini-block lower bounds (bobyqa)
  std::vector<double> residOptUpper; // ini-block upper bounds (bobyqa)
  std::vector<int> residScaleIdx; // variance-scale subset (gamma warm-start fold)
  std::vector<int> residOptEnd;   // per-idx 0-based endpoint (-1 if not a variance scale)
  std::vector<int> residOptProp;  // per-idx 1 if proportional, else 0 (moment warm start)
  arma::ivec obsEndpoint;         // per-observation endpoint (subject-major getIndIx order)
  std::vector<int> endpointCmt;   // per-endpoint cmt (inner-model basis, predDf order)
  std::vector<int> regressIdx;    // fullTheta indices of structural regressor thetas
  std::vector<double> regressLower;
  std::vector<double> regressUpper;
  bool mixOptimize = false;   // estimate mix() proportions via the in-cycle EM update
  bool residFreeze = true;    // freeze the ODE during resid opt (safe: err params only)
  std::vector<int> muExpandEtaIdx;   // 0-based eta indices of mu-expanded (injected) etas
  std::vector<int> muExpandThetaIdx; // paired 0-based theta (fullTheta) indices
  std::vector<int> keepMeanEtaIdx;   // 0-based etas whose mean stays in the eta
};

// Support covariance installed into op_focei, masked by the model's Omega
// sparsity (diagonal always + modeled off-diagonals), with fixed-Omega diagonals
// restored to the model (fixed) value -- those etas are pinned to 0 in the grid
// so their support-point variance is 0.
arma::mat npMaskedOmega(const arma::mat& Omega, const arma::mat& omModel) {
  int neta = (int)Omega.n_rows;
  arma::mat out(neta, neta, arma::fill::zeros);
  bool haveModel = ((int)omModel.n_rows == neta && (int)omModel.n_cols == neta);
  for (int i = 0; i < neta; ++i)
    for (int j = 0; j < neta; ++j)
      if (i == j || (haveModel && omModel(i, j) != 0.0)) out(i, j) = Omega(i, j);
  std::vector<int> fixedEta;
  impGetOmegaFixedEta(fixedEta);
  for (size_t f = 0; f < fixedEta.size(); ++f) {
    int fi = fixedEta[f];
    if (fi >= 0 && fi < neta && haveModel) out(fi, fi) = omModel(fi, fi);
  }
  return out;
}

// The NPAG adaptive-grid cycle (Yamada Alg 1).  Requires the FOCEi inner solve
// already set up (vaeInnerSetup_ / foceiSetup_), so npBuildPsiCore can fill Psi.
// Returns the final support points (eta space), their weights, the log-
// likelihood, cycle count, and a converged flag.
//
// objf is the nonparametric marginal log-likelihood
//   sum_i log(sum_k lambda_k p(y_i | support point k))
// using the inner conditional-density constant convention (and, in the gamma
// path, a per-subject log-sum-exp offset).  This is NOT the NONMEM/FOCEI OFV
// convention, so the resulting -2LL is not directly comparable to nlmixr2's
// FOCEI/SAEM/FOCE -2LL -- compare NPAG to NPAG (or to Pmetrics NPAG) instead.
struct npagResult {
  arma::mat theta;   // nspp x neta support points (eta space)
  arma::vec lambda;  // nspp weights (sum 1)
  arma::mat psi;     // nsub x nspp final conditional-likelihood matrix
  double objf;       // maximized log-likelihood
  double gamma;      // final residual-error multiplier (1 if not optimized)
  int cycle;
  bool converged;
};

static npagResult npagRunCycle(const arma::vec& lower, const arma::vec& upper,
                               const npagCtl& ctl) {
  arma::mat theta = npSobolGrid(ctl.points, lower, upper);
  arma::ivec obsEndpoint = ctl.obsEndpoint;
  double eps = ctl.epsInit, f0 = -1e30, f1 = 0.0, lastObj = -1e30, objf = R_NegInf;
  // gamma is held at 1: the per-cycle warm-start folds its multiplier straight
  // into the variance-scale thetas, so the main/condensation Psi builds and the
  // finalization all see gamma == 1.
  double gamma = 1.0, gDelta = ctl.gammaDelta;
  int cycle = 0;
  bool converged = false;
  arma::vec lam;
  arma::mat psi;
  // The residual step uses extended least squares (which does not collapse) at the
  // posterior-mean etas.  A structural regressor is appended to the SAME step (kind 0,
  // no endpoint) and identified by re-deriving those etas per candidate so the eta
  // grid cannot stale-absorb the structural shift.
  bool useResidOpt = !ctl.residOptIdx.empty();
  bool useRegress = !ctl.regressIdx.empty();
  bool doResidOpt = useResidOpt || useRegress;
  // combined optimized set: residual (err) thetas, then the regressor thetas.
  std::vector<int> optIdx = ctl.residOptIdx, optKind = ctl.residOptKind;
  std::vector<int> optEnd = ctl.residOptEnd, optProp = ctl.residOptProp;
  std::vector<double> optLo = ctl.residOptLower, optHi = ctl.residOptUpper;
  for (size_t g = 0; g < ctl.regressIdx.size(); ++g) {
    optIdx.push_back(ctl.regressIdx[g]);
    optKind.push_back(0);                       // free
    optEnd.push_back(-1);                       // not a variance scale
    optProp.push_back(0);
    optLo.push_back(g < ctl.regressLower.size() ? ctl.regressLower[g] : R_NegInf);
    optHi.push_back(g < ctl.regressUpper.size() ? ctl.regressUpper[g] : R_PosInf);
  }
  for (;;) {
    cycle++;
    if (cycle > 1) {
      theta = npExpandGrid(theta, eps, lower, upper, ctl.thetaD);
    }
    // estimation: Psi at the current gamma, then Burke weights.  The gamma path
    // builds Psi through likInner0 (npBuildPsiCoreScaled) so censoring and
    // transform-both-sides are handled at the scaled residual error.
    double obj0 = 0.0, offset = 0.0;
    // capture the per-row max (pre-normalization) at cycle 1 for the degeneracy
    // check below -- avoids a separate raw Psi build over the whole initial grid.
    arma::vec rowMax;
    arma::vec* rowMaxPtr = (cycle == 1) ? &rowMax : nullptr;
    if (ctl.gammaOptimize) {
      npBuildPsiCoreScaled(theta, ctl.cores, gamma, psi, &offset, rowMaxPtr);
    } else {
      // per-row log-sum-exp normalized (the removed maxima are returned in offset)
      // so a hard subject's conditional density cannot underflow a whole Psi row to
      // zero -- which would abort condensation (npCondenseQR).  Burke's weights are
      // invariant to per-row scaling; the objective adds offset back.
      npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &offset, rowMaxPtr);
    }
    // a subject whose conditional density is 0 at EVERY support point makes the
    // Burke IPM (and condensation) degenerate -- report it clearly.  The usual cause
    // is a transform-both-sides link evaluated where the structural prediction is
    // non-positive (e.g. lnorm/log at an observation whose model prediction is 0).
    // The build's per-row max (pre log-sum-exp normalization) is -Inf exactly for
    // such a subject, so it detects the degeneracy without a separate raw Psi build.
    if (cycle == 1) {
      arma::uvec bad = arma::find_nonfinite(rowMax);
      if (!bad.is_empty()) {
        throw std::runtime_error(
          "npag/npb: " + std::to_string(bad.n_elem) + " subject(s) (first at index " +
          std::to_string((int)bad[0] + 1) + ") have zero conditional density at every "
          "support point.  This usually means a transform-both-sides error model was "
          "evaluated where the model prediction is non-positive (e.g. an 'lnorm' or log "
          "link at an observation whose prediction is 0).  Check the residual error "
          "model and the observations near a zero prediction.");
      }
    }
    if (cycle == 1 && obsEndpoint.is_empty() && !ctl.endpointCmt.empty()) {
      obsEndpoint = npBuildObsEndpoint(ctl.endpointCmt);
    }
    lam = npBurke(psi, &obj0);
    // condensation: weight threshold, then QR rank-revealing
    arma::uvec wk = npCondenseWeights(lam, ctl.ratio);
    theta = theta.rows(wk); psi = psi.cols(wk);
    arma::uvec qk = npCondenseQR(psi, ctl.qrTol);
    theta = theta.rows(qk); psi = psi.cols(qk);
    // re-solve the weights on the condensed grid
    if (ctl.gammaOptimize) {
      npBuildPsiCoreScaled(theta, ctl.cores, gamma, psi, &offset);
      double bObj = 0.0; lam = npBurke(psi, &bObj); objf = bObj + offset;
    } else {
      npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &offset);
      double bObj = 0.0; lam = npBurke(psi, &bObj); objf = bObj + offset;
    }
    // residual-error magnitude warm-start (gamma): a fast global up/down search
    // from 1 on the condensed grid, then FOLD the winning multiplier into the
    // variance-scale thetas so the thetas carry the estimate (finalization needs
    // no fold; gamma stays effectively 1).  This only warm-starts the overall
    // magnitude -- the per-endpoint values and add/prop ratio come from the
    // Nelder-Mead step below.
    if (ctl.gammaOptimize) {
      double gUp = 1.0 * (1.0 + gDelta), gDn = 1.0 / (1.0 + gDelta);
      arma::mat psiU, psiD;
      double offU = 0.0, offD = 0.0, bU = 0.0, bD = 0.0;
      npBuildPsiCoreScaled(theta, ctl.cores, gUp, psiU, &offU);
      arma::vec lamU = npBurke(psiU, &bU); double objU = bU + offU;
      npBuildPsiCoreScaled(theta, ctl.cores, gDn, psiD, &offD);
      arma::vec lamD = npBurke(psiD, &bD); double objD = bD + offD;
      double gsel = 1.0;
      if (objU > objf) { gsel = gUp; objf = objU; lam = lamU; psi = psiU; gDelta *= 4.0; }
      if (objD > objf) { gsel = gDn; objf = objD; lam = lamD; psi = psiD; gDelta *= 4.0; }
      gDelta *= 0.5;
      if (gDelta <= 0.01) gDelta = 0.1;
      if (gDelta > 1.0) gDelta = 1.0;
      for (size_t s = 0; s < ctl.residScaleIdx.size(); ++s) {
        int idx = ctl.residScaleIdx[s];
        impSetThetaAll(idx, impGetFullThetaVal(idx) * gsel);
      }
    }
    // residual + regressor optimization (extended least squares at the posterior-mean
    // etas; the etas are re-derived per candidate when a regressor is present so the
    // structural shift is identified).  "alternate" runs it every cycle (block-
    // coordinate ascent), then re-solves the weights at the new thetas.
    if (ctl.residMode == 1 && doResidOpt) {
      npOptimizeResid(theta, lam, optIdx, optKind, ctl.cores, optLo, optHi,
                      ctl.residFreeze, obsEndpoint, optEnd, optProp, useRegress, ctl.residRhoend);
      double off = 0.0, b = 0.0;
      npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &off);
      lam = npBurke(psi, &b); objf = b + off;
    }
    // mixture-proportion EM update (support points + weights fixed): reweights the
    // components, then rebuild the marginalized Psi + Burke weights so the objf
    // reflects the new proportions -- block-coordinate ascent with the resid step.
    if (ctl.mixOptimize && impNmix() > 1) {
      npMixEMUpdate(theta, lam, ctl.cores);
      double off = 0.0, b = 0.0;
      npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &off);
      lam = npBurke(psi, &b); objf = b + off;
    }
    // per-cycle parameter-history row (shared scale.h printer).  Pushing Omega to
    // op_focei is safe here -- npag sums llikObs, which does not use omegaInv --
    // so impGetEstPar reflects the current support-point variance while the
    // objective is the nonparametric -2LL.
    if (ctl.trace) {
      arma::rowvec meanEta = lam.t() * theta;
      arma::mat Om(theta.n_cols, theta.n_cols, arma::fill::zeros);
      for (int k = 0; k < (int)theta.n_rows; ++k) {
        arma::rowvec d = theta.row(k) - meanEta; Om += lam[k] * (d.t() * d);
      }
      impSetOmega(npMaskedOmega(Om, ctl.omModel), impDiagXform());
      arma::vec par; impGetEstPar(par);
      impIterPrintRow(par, -2.0 * objf);
    }
    // evaluation (Yamada Alg 1 convergence controller); objf is the true
    // (offset-corrected) log-likelihood in both paths.
    if (std::fabs(lastObj - objf) <= ctl.thetaG && eps > ctl.thetaE) {
      eps /= 2.0;
      if (eps <= ctl.thetaE) {
        f1 = objf;
        if (std::fabs(f1 - f0) <= ctl.thetaF) { converged = true; break; }
        f0 = f1; eps = ctl.epsInit;
      }
    }
    if (cycle >= ctl.cycles) break;
    lastObj = objf;
  }
  // "final" mode: optimize the residual + regressor thetas once at the converged support.
  if (ctl.residMode == 2 && doResidOpt) {
    npOptimizeResid(theta, lam, optIdx, optKind, ctl.cores, optLo, optHi,
                    ctl.residFreeze, obsEndpoint, optEnd, optProp, useRegress, ctl.residRhoend);
    double off = 0.0, b = 0.0;
    npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &off);
    lam = npBurke(psi, &b); objf = b + off;
  }
  // final support refinement: with the residual + regressor thetas now held CONSTANT,
  // re-optimize the support (adaptive grid + Burke) against the marginal likelihood.
  // The saem-style ELS residual is larger than the marginal-likelihood-optimal residual,
  // which leaves the (sparse) support marginal-LL-suboptimal -- refining it at the fixed
  // residual restores the nonparametric MLE of the mixing distribution and the D(F)
  // certificate (~0) without changing the reported residual or any structural parameter.
  if (doResidOpt) {
    double eps2 = ctl.epsInit, g0 = -1e30, g1 = 0.0, last2 = -1e30;
    for (int rc = 0; rc < ctl.cycles; ++rc) {
      theta = npExpandGrid(theta, eps2, lower, upper, ctl.thetaD);
      double off = 0.0;
      npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &off);
      double b0 = 0.0; lam = npBurke(psi, &b0);
      arma::uvec wk = npCondenseWeights(lam, ctl.ratio);
      theta = theta.rows(wk); psi = psi.cols(wk);
      arma::uvec qk = npCondenseQR(psi, ctl.qrTol);
      theta = theta.rows(qk); psi = psi.cols(qk);
      npBuildPsiCoreScaled(theta, ctl.cores, 1.0, psi, &off);
      double b = 0.0; lam = npBurke(psi, &b); objf = b + off;
      if (std::fabs(last2 - objf) <= ctl.thetaG && eps2 > ctl.thetaE) {
        eps2 /= 2.0;
        if (eps2 <= ctl.thetaE) {
          g1 = objf;
          if (std::fabs(g1 - g0) <= ctl.thetaF) break;
          g0 = g1; eps2 = ctl.epsInit;
        }
      }
      last2 = objf;
    }
  }
  npagResult r;
  r.theta = theta; r.lambda = lam; r.psi = psi; r.objf = objf; r.gamma = gamma;
  r.cycle = cycle; r.converged = converged;
  return r;
}

// est="npag" driver.  Runs the adaptive-grid cycle, summarizes the discrete
// mixing distribution into a population mean (mu-referenced theta shift) +
// covariance (Omega) and per-subject posterior-mean etas, pushes them into the
// FOCEi state via the shared imp M-step helpers, builds the fit environment
// (impMapPass -> foceiOuterFinal), then overrides the objective with the
// nonparametric -2LL and attaches the support-point distribution.  Called from
// foceiFitCpp_ in place of foceiOuter.
void npagOuter(Environment e) {
  List control = e["control"];
  arma::vec lower = as<arma::vec>(control["npBoxLower"]);
  arma::vec upper = as<arma::vec>(control["npBoxUpper"]);
  npagCtl ctl;
  ctl.points = as<int>(control["npPoints"]);
  ctl.cycles = as<int>(control["npCycles"]);
  if (control.containsElementNamed("npDfScan"))
    ctl.dfScan = as<int>(control["npDfScan"]);
  ctl.cores = npRegressNewtonSet(control, impCores());
  ctl.gammaOptimize = as<bool>(control["npGammaOptimize"]);
  if (control.containsElementNamed("npResidRhoend"))
    ctl.residRhoend = as<double>(control["npResidRhoend"]);
  ctl.trace = true;
  if (control.containsElementNamed("npResidScaleIdx")) {
    IntegerVector ri = control["npResidScaleIdx"];
    ctl.residScaleIdx.assign(ri.begin(), ri.end());
  }
  if (control.containsElementNamed("npResidOptIdx")) {
    IntegerVector ro = control["npResidOptIdx"];
    ctl.residOptIdx.assign(ro.begin(), ro.end());
  }
  if (control.containsElementNamed("npResidOptKind")) {
    IntegerVector rk = control["npResidOptKind"];
    ctl.residOptKind.assign(rk.begin(), rk.end());
  }
  if (control.containsElementNamed("npResidMode"))
    ctl.residMode = as<int>(control["npResidMode"]);
  if (control.containsElementNamed("npMixOptimize"))
    ctl.mixOptimize = as<bool>(control["npMixOptimize"]);
  if (control.containsElementNamed("npResidFreeze"))
    ctl.residFreeze = as<bool>(control["npResidFreeze"]);
  if (control.containsElementNamed("npMuExpandEtaIdx")) {
    IntegerVector me = control["npMuExpandEtaIdx"];
    ctl.muExpandEtaIdx.assign(me.begin(), me.end());
  }
  if (control.containsElementNamed("npMuExpandThetaIdx")) {
    IntegerVector mt = control["npMuExpandThetaIdx"];
    ctl.muExpandThetaIdx.assign(mt.begin(), mt.end());
  }
  ctl.keepMeanEtaIdx = npKeepMeanEtaIdx(control);
  if (control.containsElementNamed("npResidOptLower")) {
    NumericVector rl = control["npResidOptLower"];
    ctl.residOptLower.assign(rl.begin(), rl.end());
  }
  if (control.containsElementNamed("npResidOptUpper")) {
    NumericVector ru = control["npResidOptUpper"];
    ctl.residOptUpper.assign(ru.begin(), ru.end());
  }
  if (control.containsElementNamed("npResidOptEnd")) {
    IntegerVector re = control["npResidOptEnd"];
    ctl.residOptEnd.assign(re.begin(), re.end());
  }
  if (control.containsElementNamed("npResidOptProp")) {
    IntegerVector rp = control["npResidOptProp"];
    ctl.residOptProp.assign(rp.begin(), rp.end());
  }
  // per-observation endpoint for the moment warm start, built from the cached CMT
  // covariate (rxode2 getIndCmt) so a multi-endpoint model warm-starts each endpoint's
  // residual from its own moment.  npEndpointCmt gives the per-endpoint cmt (predDf order).
  if (control.containsElementNamed("npEndpointCmt")) {
    IntegerVector ec = control["npEndpointCmt"];
    ctl.endpointCmt.assign(ec.begin(), ec.end());
  }
  if (control.containsElementNamed("npRegressIdx")) {
    IntegerVector gi = control["npRegressIdx"];
    ctl.regressIdx.assign(gi.begin(), gi.end());
  }
  if (control.containsElementNamed("npRegressLower")) {
    NumericVector gl = control["npRegressLower"];
    ctl.regressLower.assign(gl.begin(), gl.end());
  }
  if (control.containsElementNamed("npRegressUpper")) {
    NumericVector gu = control["npRegressUpper"];
    ctl.regressUpper.assign(gu.begin(), gu.end());
  }
  std::vector<int> residScaleIdx = ctl.residScaleIdx;  // for the finalization fold (no-op at gamma=1)
  // foceiSetup_ defers building op_focei.omegaInv on the maxOuterIterations=0
  // path; likInner0 still evaluates the Omega-prior term (omegaInv * eta), so
  // rebuild the inverse from the initial Omega before the cycle calls likInner0.
  // (npag ignores the prior -- it sums llikObs -- but likInner0 always forms it.)
  arma::mat omModel;            // model's initial Omega (for the sparsity mask)
  impGetOmega(omModel);
  if ((int)omModel.n_rows == impNeta() && omModel.n_rows > 0) {
    impSetOmega(omModel, impDiagXform());
  }
  ctl.omModel = omModel;
  impUpdateMixProbs();          // populate mixProb from the mix() proportion thetas (npag skips updateTheta)
  impIterPrintStart();          // shared scale.h iteration printer + parHist
  npagResult r;
  try {
    r = npagRunCycle(lower, upper, ctl);
  } catch (const std::exception& ex) {
    Rcpp::stop(std::string("npag cycle failed: ") + ex.what());
  }
  // A log/boxCox (lnorm) endpoint saw a non-positive prediction (floored by
  // rxode2); the fit still ran on the floored value -- surface it into $runInfo.
  if (impNpTbsDomainWarn()) {
    Rcpp::warning("lnorm/log endpoint has a <=0 prediction; drop 0-prediction obs");
  }

  int nsub = impNsub();
  int neta = impNeta();
  int nspp = (int)r.theta.n_rows;

  // per-subject posterior-mean eta: eta_i = sum_k w_ik phi_k,
  // w_ik = lambda_k psi(i,k) / sum_j lambda_j psi(i,j)  (row scaling of psi cancels)
  arma::mat postEta(nsub, neta, arma::fill::zeros);
  for (int i = 0; i < nsub; ++i) {
    arma::rowvec num = r.lambda.t() % r.psi.row(i);
    double den = arma::accu(num);
    arma::rowvec w = (den > 0.0) ? (num / den)
      : arma::rowvec(nspp, arma::fill::value(1.0 / (double)nspp));
    postEta.row(i) = w * r.theta;   // (1 x nspp)(nspp x neta)
  }
  // global-optimality certificate (Yamada Sec 2.9): D(F) = max_theta D(theta,F),
  // D(theta,F) = sum_i p(y_i|theta)/p(y_i|F) - N.  Evaluated at the FINAL gamma
  // (so p(y_i|theta) and p(y_i|F) share the fitted residual scale) over a fresh
  // Sobol scan of the box; at the NPML max D(theta,F) ~ 0 (a large positive value
  // means the grid missed a mode -- not the global optimum).
  // dfScan == 0 skips the certificate (leaves npagDF = NA); >0 sets the scan
  // size explicitly; -1 (default) auto-sizes it.  The scan is one-time overhead
  // that does not change the fit, so a smaller scan just weakens the certificate.
  double npagDF = NA_REAL;
  if (ctl.dfScan != 0) {
    arma::mat psiSup;
    npBuildPsiCoreGamma(r.theta, ctl.cores, r.gamma, psiSup);  // nsub x nspp (unnormalized)
    arma::vec pyf = psiSup * r.lambda;                 // p(y_i|F)
    pyf = arma::clamp(pyf, 1e-300, arma::datum::inf);
    int nScan = (ctl.dfScan > 0) ? ctl.dfScan : std::max(2048, 2 * ctl.points);
    arma::mat scan = npSobolGrid(nScan, lower, upper);
    arma::mat psiScan;
    npBuildPsiCoreGamma(scan, ctl.cores, r.gamma, psiScan);    // nsub x nScan
    double dmax = -arma::datum::inf;
    for (int k = 0; k < nScan; ++k) {
      double d = arma::accu(psiScan.col(k) / pyf) - (double)nsub;
      if (d > dmax) dmax = d;
    }
    // the support points themselves should give ~0; include them for the bound
    for (int k = 0; k < (int)psiSup.n_cols; ++k) {
      double d = arma::accu(psiSup.col(k) / pyf) - (double)nsub;
      if (d > dmax) dmax = d;
    }
    npagDF = dmax;
  }

  arma::mat finalSupport = r.theta;   // collapsed in-place for mu-expanded etas
  arma::mat Omega = npFinalizeFit(e, finalSupport, r.lambda, postEta, r.objf, omModel,
                                  r.gamma, residScaleIdx,
                                  ctl.muExpandEtaIdx, ctl.muExpandThetaIdx,
                                  ctl.keepMeanEtaIdx);
  impIterPrintGet(e);          // closing rule + stash e$parHistData
  e["npagDF"] = npagDF;        // global-optimality certificate
  // nonparametric outputs (support-point distribution + trace)
  e["npagSupport"] = wrap(finalSupport);   // nspp x neta (eta space)
  e["npagWeights"] = wrap(r.lambda);
  e["npagPosteriorEta"] = wrap(postEta);   // nsub x neta
  e["npagOmega"] = wrap(Omega);
  e["npagGamma"] = r.gamma;
  e["npagNspp"] = nspp;
  e["npagCycles"] = r.cycle;
  e["npagConverged"] = r.converged;
  e["npagLogLik"] = r.objf;
}

std::vector<int> npKeepMeanEtaIdx(List control) {
  std::vector<int> ret;
  if (control.containsElementNamed("npKeepMeanEtaIdx")) {
    IntegerVector km = control["npKeepMeanEtaIdx"];
    ret.assign(km.begin(), km.end());
  }
  return ret;
}

// An eta whose theta cannot absorb its mean (the theta also moves another line)
// keeps its location: Omega is taken about zero and the etas are not recentered.
static void npKeepMean(arma::rowvec& meanEta, const std::vector<int>& keepMeanEtaIdx) {
  for (size_t x = 0; x < keepMeanEtaIdx.size(); ++x) {
    int j = keepMeanEtaIdx[x];
    if (j >= 0 && j < (int)meanEta.n_elem) meanEta[j] = 0.0;
  }
}

// Shared finalization (see np.h): summarize the discrete mixing distribution into
// the population theta shift + Omega, push into the FOCEi state, build the fit
// env, and set the nonparametric objective.  Returns the full support covariance.
arma::mat npFinalizeFit(Environment e, arma::mat& support,
                        const arma::vec& weights, arma::mat postEta,
                        double objf, const arma::mat& omModel,
                        double gamma, const std::vector<int>& residScaleIdx,
                        const std::vector<int>& injEtaIdx,
                        const std::vector<int>& injThetaIdx,
                        const std::vector<int>& keepMeanEtaIdx) {
  int nsub = impNsub();
  int neta = impNeta();
  arma::rowvec meanEta = weights.t() * support;               // 1 x neta
  // mu-expanded (injected) etas -> recover the parameter as a FIXED effect: fold
  // the injected eta's support-weighted mean into its paired theta, then collapse
  // that eta's random effect (zero its support column + per-subject eta, so it
  // contributes no BSV).  This is the saem "fix eta to 0 (with the mean in theta)".
  for (size_t x = 0; x < injEtaIdx.size(); ++x) {
    int j = injEtaIdx[x];
    int t = (x < injThetaIdx.size()) ? injThetaIdx[x] : -1;
    if (j < 0 || j >= neta || t < 0) continue;
    impSetThetaAll(t, impGetFullThetaVal(t) + meanEta[j]);
    support.col(j).zeros();
    postEta.col(j).zeros();
    meanEta[j] = 0.0;
  }
  npKeepMean(meanEta, keepMeanEtaIdx); // after the injected fold used its own mean
  arma::mat Omega(neta, neta, arma::fill::zeros);
  for (int k = 0; k < (int)support.n_rows; ++k) {
    arma::rowvec d = support.row(k) - meanEta;
    Omega += weights[k] * (d.t() * d);
  }
  // push the population mean into the mu-referenced thetas (mean-shift), then
  // re-center the per-subject etas around it so individual params are unchanged.
  for (int i = 0; i < nsub; ++i) { arma::vec ev = postEta.row(i).t(); impSetEta(i, ev); }
  impMuInterceptStep();
  impUpdateMuThetas();
  for (int i = 0; i < nsub; ++i) {
    arma::vec ev = (postEta.row(i) - meanEta).t();
    impSetEta(i, ev);
  }
  // Install the support-point covariance masked by the MODEL's Omega sparsity:
  // the diagonal always, plus off-diagonals only where the model has correlated
  // etas (a full covariance on a diagonal model would create free parameters that
  // do not exist).  The full covariance is returned for reporting.
  // npMaskedOmega restores fixed-Omega diagonals to the model value; mirror that
  // in the reported covariance too.
  arma::mat omInstall = npMaskedOmega(Omega, omModel);
  std::vector<int> fixedEta;
  impGetOmegaFixedEta(fixedEta);
  bool haveModel = ((int)omModel.n_rows == neta && (int)omModel.n_cols == neta);
  for (size_t f = 0; f < fixedEta.size(); ++f) {
    int fi = fixedEta[f];
    if (fi >= 0 && fi < neta && haveModel) Omega(fi, fi) = omModel(fi, fi);
  }
  // positive-definite floor: a support dimension can collapse to ~0 variance (a
  // near-point-mass -- common for a mu-expanded fixed-effect eta), which makes the
  // installed Omega singular and the posthoc MAP's Omega^-1 fail.  Floor the
  // diagonal so the inverse is well-defined; the tiny variance still reads as "no
  // BSV" for that parameter.
  std::vector<int> floored;
  for (int d = 0; d < neta; ++d) {
    if (omInstall(d, d) < 1e-6) {
      omInstall(d, d) = 1e-6;
      if (std::find(injEtaIdx.begin(), injEtaIdx.end(), d) == injEtaIdx.end()) floored.push_back(d);
    }
  }
  // mu-expanded etas carry a FIXED omega only so they are excluded from the free
  // omega objective (and, in mixtures, do not trip the multi-free-eta omega setup).
  // At finalization they are collapsed to a fixed effect: their support-mean is
  // already folded into the theta, so force their installed AND reported BSV to ~0,
  // overriding the fixed-Omega restore above.
  for (size_t x = 0; x < injEtaIdx.size(); ++x) {
    int j = injEtaIdx[x];
    if (j >= 0 && j < neta) { omInstall(j, j) = 1e-6; Omega(j, j) = 0.0; }
  }
  impWarnOmegaFloor(e, floored);
  impSetOmega(omInstall, impDiagXform());
  // fold the fitted assay-error multiplier (gamma) into the variance-scale
  // residual coefficients: r was fit as gamma^2 * r(theta), which equals
  // r(gamma*theta) because r is homogeneous degree 2 in those coefficients.  The
  // post-cycle npResidScale is already back to 1, so scaling the thetas makes the
  // reported residual, the tables, and the objective all consistent.
  if (gamma != 1.0) {
    for (size_t s = 0; s < residScaleIdx.size(); ++s) {
      int idx = residScaleIdx[s];
      impSetThetaAll(idx, impGetFullThetaVal(idx) * gamma);
    }
  }
  impSyncInitParToFullTheta();
  impMapPass(e);
  e["objective"] = -2.0 * objf;
  return Omega;
}

//' Diagnostic: NPAG objective at a fixed grid and residual multiplier gamma
//' @param etaPoints support points, one per row
//' @param cores threads
//' @param gamma residual-error multiplier
//' @return offset-corrected marginal log-likelihood
//' @keywords internal
//' @export
// [[Rcpp::export]]
double npObjAtGamma_(arma::mat etaPoints, int cores, double gamma) {
  arma::mat psi; double offset = 0.0;
  npBuildPsiCoreScaled(etaPoints, cores, gamma, psi, &offset);
  double b = 0.0; arma::vec lam = npBurke(psi, &b);
  return b + offset;
}

//' Run the NPAG adaptive-grid cycle on a set-up inner problem
//'
//' Requires the FOCEi inner problem to be set up (\code{.npInnerSetup}).  Runs
//' the full Yamada adaptive-grid cycle (Sobol grid -> Psi -> Burke IPM ->
//' condensation -> expansion -> convergence) and returns the discrete mixing
//' distribution.  Exposed for testing ahead of the full fit-object wiring.
//'
//' @param lower,upper Numeric vectors, the per-eta support-point box.
//' @param points Initial Sobol grid size.
//' @param cycles Maximum cycles.
//' @param cores OpenMP threads.
//' @param gammaOptimize Optimize the residual-error magnitude (gamma) each cycle
//'   (only valid for uncensored normal endpoints).
//' @return A list with \code{support} (support points, eta space; one per row),
//'   \code{weights}, \code{objf} (log-likelihood), \code{gamma}, \code{cycles},
//'   and \code{converged}.
//' @keywords internal
//' @export
// [[Rcpp::export]]
Rcpp::List npagCycle_(arma::vec lower, arma::vec upper, int points = 2028,
                      int cycles = 100, int cores = 1, bool gammaOptimize = false) {
  npagCtl ctl;
  ctl.points = points; ctl.cycles = cycles; ctl.cores = cores;
  ctl.gammaOptimize = gammaOptimize;
  npagResult r = npagRunCycle(lower, upper, ctl);
  Rcpp::NumericMatrix support(r.theta.n_rows, r.theta.n_cols);
  std::copy(r.theta.begin(), r.theta.end(), support.begin());
  Rcpp::NumericVector weights(r.lambda.begin(), r.lambda.end());
  return Rcpp::List::create(
    Rcpp::Named("support") = support,
    Rcpp::Named("weights") = weights,
    Rcpp::Named("objf") = r.objf,
    Rcpp::Named("gamma") = r.gamma,
    Rcpp::Named("cycles") = r.cycle,
    Rcpp::Named("converged") = r.converged);
}

//' Burke interior-point weight solver (nonparametric maximum likelihood)
//'
//' Solves the convex nonparametric-maximum-likelihood weight problem for a fixed
//' set of support points: given the likelihood matrix \code{psi} (subjects in
//' rows, support points in columns) it returns the maximum-likelihood mixing
//' weights and the objective (log-likelihood).  Exposed for testing the C++
//' interior-point routine against golden fixtures.
//'
//' @param psi Numeric matrix, \code{psi[i, k] = p(y_i | support point k)}, with
//'   subjects in rows and support points in columns.
//' @return A list with \code{weights} (length \code{ncol(psi)}, non-negative,
//'   summing to 1) and \code{objective} (the maximized log-likelihood).
//' @keywords internal
//' @export
// [[Rcpp::export]]
Rcpp::List npIpmBurke(arma::mat psi) {
  double obj = 0.0;
  arma::vec lam = npBurke(psi, &obj);
  Rcpp::NumericVector weights(lam.begin(), lam.end());  // plain vector, not Nx1
  return Rcpp::List::create(Rcpp::Named("weights") = weights,
                            Rcpp::Named("objective") = obj);
}

//' Sobol initial grid over a box (nonparametric engines)
//'
//' @param n Number of support points.
//' @param lower,upper Numeric vectors giving the per-dimension box bounds.
//' @return Numeric matrix, one support point per row.
//' @keywords internal
//' @export
// [[Rcpp::export]]
Rcpp::NumericMatrix npSobolGrid_(int n, arma::vec lower, arma::vec upper) {
  arma::mat g = npSobolGrid(n, lower, upper);
  Rcpp::NumericMatrix out(g.n_rows, g.n_cols);
  std::copy(g.begin(), g.end(), out.begin());
  return out;
}

//' Condense support points (nonparametric engines)
//'
//' @param lambda Support-point weights.
//' @param psi Conditional-likelihood matrix (subjects x support points).
//' @param ratio Weight-threshold ratio (keep weight > max*ratio).
//' @param tol QR rank-revealing tolerance.
//' @return List with 1-based kept indices from the weight threshold
//'   (\code{weightKeep}) and from the subsequent QR pass (\code{qrKeep}).
//' @keywords internal
//' @export
// [[Rcpp::export]]
Rcpp::List npCondense_(arma::vec lambda, arma::mat psi, double ratio = 1e-3,
                       double tol = 1e-8) {
  arma::uvec wk = npCondenseWeights(lambda, ratio);
  // apply the weight keep to psi columns, then QR-condense the survivors
  arma::mat psiW = psi.cols(wk);
  arma::uvec qk = npCondenseQR(psiW, tol);
  arma::uvec qkOrig = wk.elem(qk);   // map QR keep back to original indices
  return Rcpp::List::create(
    Rcpp::Named("weightKeep") = Rcpp::IntegerVector(wk.begin(), wk.end()) + 1,
    Rcpp::Named("qrKeep") = Rcpp::IntegerVector(qkOrig.begin(), qkOrig.end()) + 1);
}

//[[Rcpp::export]]
int npRegressNewtonN_() { return gNpRegNewtonSteps; }

// Test hook: marginal log-likelihood and posterior responsibilities from a
// conditional log-likelihood cube lp(i, k, m) and mixture proportions mixProb.
//[[Rcpp::export]]
Rcpp::List npPosteriorFromLp_(arma::cube lp, arma::vec w, Rcpp::NumericVector mixProb) {
  arma::cube resp;
  double ll = npPosteriorFromLp(lp, w, mixProb.begin(), &resp);
  return Rcpp::List::create(Rcpp::Named("ll") = ll, Rcpp::Named("resp") = resp);
}

// Test hook on a set-up inner problem: sets the scored thetas (0-based idx) to
// val, then returns the marginal log-likelihood and its theta score there.
//[[Rcpp::export]]
Rcpp::List npThetaSensScore_(arma::mat support, arma::vec w, Rcpp::IntegerVector idx,
                             Rcpp::NumericVector val, int cores) {
  for (int j = 0; j < idx.size(); ++j) impSetThetaAll(idx[j], val[j]);
  arma::cube resp;
  double ll = npPosteriorCube(support, w, cores, &resp);
  arma::vec g; arma::mat H;
  npThetaSensScore(support, resp, cores, g, H);
  std::vector<int> sensIdx = impThetaSensIdxVec();
  return Rcpp::List::create(Rcpp::Named("ll") = ll, Rcpp::Named("g") = g,
                            Rcpp::Named("H") = H, Rcpp::Named("idx") = sensIdx);
}

// Test hook on a set-up inner problem: one npRegressNewton step-halving trial of
// the thetas idx (0-based) from their current values along step at fraction h,
// then a rejection (the thetas are put back).  Returns the trial likelihood and
// the tolerances before and after.
//[[Rcpp::export]]
Rcpp::List npRegressTrial_(arma::mat support, arma::vec w, Rcpp::IntegerVector idx,
                           arma::vec step, double h, int cores) {
  if (step.n_elem != (arma::uword)idx.size()) Rcpp::stop("'step' must match 'idx'");
  std::vector<int> regIdx(idx.begin(), idx.end());
  std::vector<double> none, tf0, tf;
  double atol0 = NA_REAL, rtol0 = NA_REAL, atol = NA_REAL, rtol = NA_REAL, rel = 0.0;
  likTolState(atol0, rtol0, tf0);
  double ll;
  {
    NpThetaRestore start(regIdx);
    arma::cube resp;
    ll = npRegressTrial(support, w, cores, regIdx, start.th0, step, h, none, none, resp, rel);
  }
  likTolState(atol, rtol, tf);
  return Rcpp::List::create(Rcpp::Named("ll") = ll, Rcpp::Named("rel") = rel,
                            Rcpp::Named("atol0") = atol0, Rcpp::Named("rtol0") = rtol0,
                            Rcpp::Named("atol") = atol, Rcpp::Named("rtol") = rtol,
                            Rcpp::Named("tolFactor0") = tf0, Rcpp::Named("tolFactor") = tf);
}
