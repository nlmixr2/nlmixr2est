// The Laplace adjoint gradient's Jacobian companion on jets (lapJetDydt()), and the test entry points of the jet
// evaluator (foceiJet.h).
#include "armahead.h"
#include "inner.h"
#include <string>
#include <memory>
#include <algorithm>
#include <cstring>
#include <mutex>
#include <R_ext/Rdynload.h>
#include "foceiJet.h"
#include "rxomp.h"

// operation k reads only earlier slots, and a real exponent is a constant
static void jetProgCheckOp(const JetProg &p, int k) {
  const int lim = p.nIn + p.nC + k, op = p.op[k];
  if (op < 0 || op >= JOP_COUNT) Rcpp::stop("operation %d: unknown code %d", k + 1, op);
  if (p.a[k] < 0 || p.a[k] >= lim) Rcpp::stop("operation %d: operand a out of range", k + 1);
  if (jetOpTakesSlotB(op) && (p.b[k] < 0 || p.b[k] >= lim)) Rcpp::stop("operation %d: operand b out of range", k + 1);
  if ((op == JOP_POWR || op == JOP_PLAIN + JOP_POWR) && p.b[k] < p.nIn)
    Rcpp::stop("operation %d: a real exponent must be a constant", k + 1);
}

static JetProg jetProgFromR(const Rcpp::IntegerVector &op, const Rcpp::IntegerVector &a, const Rcpp::IntegerVector &b,
                            const Rcpp::NumericVector &cst, int nIn, const Rcpp::IntegerVector &out) {
  JetProg p;
  p.nOps = op.size();
  p.nIn = nIn;
  p.nC = cst.size();
  if (a.size() != p.nOps || b.size() != p.nOps) Rcpp::stop("op, a and b must have the same length");
  p.op.assign(op.begin(), op.end());
  p.a.assign(a.begin(), a.end());
  p.b.assign(b.begin(), b.end());
  p.c.assign(cst.begin(), cst.end());
  p.out.assign(out.begin(), out.end());
  for (int k = 0; k < p.nOps; k++) jetProgCheckOp(p, k);
  for (int o : p.out)
    if (o < 0 || o >= p.nSlots()) Rcpp::stop("output slot out of range");
  return p;
}

static JetGuards jetGuardsFromR(const Rcpp::IntegerVector &g) {
  if (g.size() != 3) Rcpp::stop("guards: safeLog, safeZero, safePow");
  return JetGuards{g[0], g[1], g[2]};
}

//' Evaluate an operation list on jets at nPts points (test entry)
//' @param X inputs, (q + 2) x nIn x nPts, column-major
//' @return outputs, (q + 2) x nOut x nPts
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector foceiJetEval_(Rcpp::IntegerVector op, Rcpp::IntegerVector a, Rcpp::IntegerVector b,
                                  Rcpp::NumericVector cst, int nIn, Rcpp::IntegerVector out, Rcpp::NumericVector X,
                                  int q, int nPts, Rcpp::IntegerVector guards, int nThreads) {
  if (q < 1 || q > 8) Rcpp::stop("q must be 1 to 8");
  JetProg p = jetProgFromR(op, a, b, cst, nIn, out);
  JetGuards g = jetGuardsFromR(guards);
  const size_t S = (size_t)q + 2, nOut = p.out.size();
  if ((size_t)X.size() != S * nIn * nPts) Rcpp::stop("X has the wrong length");
  Rcpp::NumericVector res(S * nOut * nPts);
  const double *x = X.begin();
  double *r = res.begin();
  if (nThreads < 1) nThreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nThreads)
#endif
  {
    std::vector<double> w((size_t)p.nSlots() * S);  // one work array per thread, reused for every point
    jetInitWork(p, w.data(), q);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < nPts; i++) {
      for (size_t j = 0; j < S * nIn; j++) w[j] = x[(size_t)i * S * nIn + j];
      jetEvalRun(p, w.data(), q, g);
      for (size_t o = 0; o < nOut; o++)
        for (size_t j = 0; j < S; j++) r[((size_t)i * nOut + o) * S + j] = w[(size_t)p.out[o] * S + j];
    }
  }
  return res;
}

//' The same list on plain numbers at nPts points (test entry)
//' @param X inputs, nIn x nPts
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector foceiJetEvalPlain_(Rcpp::IntegerVector op, Rcpp::IntegerVector a, Rcpp::IntegerVector b,
                                       Rcpp::NumericVector cst, int nIn, Rcpp::IntegerVector out, Rcpp::NumericVector X,
                                       int nPts, Rcpp::IntegerVector guards) {
  JetProg p = jetProgFromR(op, a, b, cst, nIn, out);
  JetGuards g = jetGuardsFromR(guards);
  const size_t nOut = p.out.size();
  if ((size_t)X.size() != (size_t)nIn * nPts) Rcpp::stop("X has the wrong length");
  Rcpp::NumericVector res(nOut * nPts);
  std::vector<double> w(p.nSlots());
  jetInitWorkPlain(p, w.data());
  for (int i = 0; i < nPts; i++) {
    for (int j = 0; j < nIn; j++) w[j] = X[(size_t)i * nIn + j];
    jetEvalPlain(p, w.data(), g);
    for (size_t o = 0; o < nOut; o++) res[(size_t)i * nOut + o] = w[p.out[o]];
  }
  return res;
}

// ---- the Jacobian companion of E = (x, S = dx/deta, sigma) without a compiled model ----
// rxode2's reversal reads the companion as a dydt: "the nonzero entries at y".  Each entry is one lane of a first
// derivative F_v of f, of an output or of an initial value (R/foceiJet.R, .foceiLapJetComp()).  With W = B B' and the
// jet lanes along b_a = B[, a], an entry is
//   0 V     F_v                          rows x (and the diagonal blocks of S and sigma)
//   1 D(k)  sum_a (B^-1)_ak lane_a       rows S_k
//   2 C(k)  2 sum_a B_ka lane_a          row sigma, columns S_k
//   3 L     the L lane                   row sigma, columns x and the parameters
//   4 W(k)  2 W_kl F_vw                  row sigma, columns S_k and S_l (the sweep Hessian's companion; k: the weight)
// The sweep Hessian's companion (lapHessJetDydt()) has in addition such lanes of the second derivatives F_vw.
// The operations are in three groups: of parameters alone (once per parameter vector), read by every call, and read
// at the observations only (the gate state, as in the compiled companion).
struct LapJetEnt { int dst, slot, kind, k; };
struct LapJet {
  JetProg p;
  int q = 0, nB = 0, n = 0, nPre = 0, nEq = 0, gate = -1;
  std::vector<int> xS;                   // (q + 2) x states: the base states of (x, S_1..q, sigma), -1 none
  std::vector<int> eta, wt;              // parameter positions
  std::vector<int> cIn, cPar;            // plain inputs constant between parameter changes: input slot, position
  std::vector<int> vIn, vPar;            // the others (DV, CMT); position -1: time
  std::vector<LapJetEnt> entC, ent;      // entries of parameters alone (formed with them); the others
  int nEntEq = 0;                        // of `ent`: those every call reads, the rest are gated
  std::vector<int> val;                  // slots of the values the callback reads at the observations (L)
  std::vector<int> live;                 // the operations those values need, in order; liveB: the first one past nPre
  int liveB = 0;
  int kb[2][6] = {};                     // `ent` sorted by kind within each of its two parts: the part's kind runs
  std::vector<int> gi;                   // the positions the parameters-alone check reads, sorted (eta, weights,
                                         // plain constants)
  std::vector<int> runStart, runLen;     // `gi` as runs of consecutive positions
  std::vector<char> inC;                 // by position: a plain constant input (a covariate there changes with time)
  bool vNeed = false;                    // an operation of every call reads DV or CMT (the data columns are updated
                                         // each call)
  bool hasV = false;                     // some input reads a data column (DV, CMT)
};
struct LapJetWork {
  std::vector<double> w, par, B, Bi, W2;   // W2: 2 W_kl
  std::vector<double> dy;                // the companion's states with the entries of parameters alone filled in
  bool ok = false;                       // W has a Cholesky factor
  bool zw = false;                       // W = 0 (a sweep without weights): directions B = I, the W entries are 0
};
typedef void (*lapJetUpd_t)(double t, unsigned int id, rx_solve *rx, int idx);
// two lists: 0 the gradient's companion, 1 the sweep Hessian's
static LapJet _lapJet[2];
static lapJetUpd_t _lapJetUpd = nullptr;
// one work set per thread, allocated at its first call after a load (plain pointers: no thread-exit destructor)
static std::vector<std::unique_ptr<LapJetWork>> _lapJetPool[2];
static std::mutex _lapJetMutex;
static int _lapJetGen[2] = {0, 0};
static thread_local LapJetWork *_lapJetMine[2] = {nullptr, nullptr};
static thread_local int _lapJetMineGen[2] = {-1, -1};

static LapJetWork &lapJetWork(const LapJet &J, int which) {
  if (_lapJetMineGen[which] != _lapJetGen[which]) {
    std::unique_ptr<LapJetWork> k(new LapJetWork());
    k->w.resize((size_t)J.p.nSlots() * (J.q + 2));
    jetInitWork(J.p, k->w.data(), J.q);
    k->B.assign((size_t)J.q * J.q, 0.0);
    k->Bi = k->B;
    k->W2.assign(J.wt.size(), 0.0);
    k->dy.assign((size_t)J.n, 0.0);
    std::lock_guard<std::mutex> lock(_lapJetMutex);
    _lapJetMine[which] = k.get(); _lapJetMineGen[which] = _lapJetGen[which];
    _lapJetPool[which].push_back(std::move(k));
  }
  return *_lapJetMine[which];
}
// lower Cholesky factor B of the weights W_kl (k <= l, l outer); false when W is not positive definite
static bool lapJetChol(const LapJet &J, const double *pp, double *B) {
  const int q = J.q;
  for (int l = 0; l < q; ++l) for (int k = 0; k <= l; ++k) {   // row l, column k
    double s = pp[J.wt[l * (l + 1) / 2 + k]];
    for (int m = 0; m < k; ++m) s -= B[l * q + m] * B[k * q + m];
    if (k < l) B[l * q + k] = s / B[k * q + k];
    else { if (!(s > 0)) return false; B[l * q + l] = std::sqrt(s); }
  }
  return true;
}
// Bi = B^-1 for B lower triangular
static void lapJetInvLower(int q, const double *B, double *Bi) {
  for (int c = 0; c < q; ++c) for (int r = c; r < q; ++r) {
    double s = r == c ? 1.0 : 0.0;
    for (int m = c; m < r; ++m) s -= B[r * q + m] * Bi[m * q + c];
    Bi[r * q + c] = s / B[r * q + r];
  }
}
// W = B B' (B lower triangular) from the weights W_kl (k <= l, l outer), and B^-1
static bool lapJetFactor(const LapJet &J, const double *pp, LapJetWork &K) {
  const int q = J.q;
  double *B = K.B.data(), *Bi = K.Bi.data();
  K.zw = true;
  std::transform(J.wt.begin(), J.wt.end(), K.W2.begin(), [pp](int i) { return 2.0 * pp[i]; });
  for (size_t i = 0; i < J.wt.size() && K.zw; ++i) K.zw = pp[J.wt[i]] == 0.0;
  if (K.zw) {   // no weights (the inner Hessian's own sweep): D(k) along the unit directions, C and L are 0
    for (int r = 0; r < q; ++r) for (int c = 0; c < q; ++c) B[r * q + c] = Bi[r * q + c] = r == c ? 1.0 : 0.0;
    return true;
  }
  if (!lapJetChol(J, pp, B)) return false;
  lapJetInvLower(q, B, Bi);
  return true;
}
static inline double lapJetEntry(const LapJetEnt &e, const double *u, int q, const double *B, const double *Bi,
                                 const double *W2, bool zw) {
  double s = 0;
  if (zw && e.kind >= 2) return 0.0;
  switch (e.kind) {
  case 0: return u[0];
  case 1: for (int a = e.k; a < q; ++a) s += Bi[a * q + e.k] * u[1 + a]; return s;
  case 2: for (int a = 0; a <= e.k; ++a) s += B[e.k * q + a] * u[1 + a]; return 2.0 * s;
  case 4: return W2[e.k] * u[0];
  default: return u[q + 1];
  }
}
// the operations of parameters alone, when the subject's parameters changed
static void lapJetPars(const LapJet &J, const double *pp, const JetGuards &g, LapJetWork &K) {
  const size_t nE = J.eta.size(), nW = J.wt.size(), nC = J.cPar.size(), S = (size_t)J.q + 2, nP = J.gi.size();
  bool same = K.par.size() == nP;
  const int *gi = J.gi.data();
  if (same) {
    const double *kp = K.par.data();
    for (size_t r = 0; same && r < J.runStart.size(); ++r) {
      same = std::memcmp(kp, pp + J.runStart[r], sizeof(double) * (size_t)J.runLen[r]) == 0;
      kp += J.runLen[r];
    }
  }
  if (same) return;
  K.par.resize(nP);
  for (size_t i = 0; i < nP; ++i) K.par[i] = pp[gi[i]];
  K.ok = lapJetFactor(J, pp, K);
  const size_t e0 = J.xS.size() / S;
  for (size_t k = 0; k < nE; ++k) {
    double *u = &K.w[(e0 + k) * S];
    u[0] = pp[J.eta[k]];
    for (int a = 0; a < J.q; ++a) u[1 + a] = K.B[k * J.q + a];
  }
  (void)nW;
  for (size_t i = 0; i < nC; ++i) K.w[J.cIn[i] * S] = pp[J.cPar[i]];
  jetEvalRun(J.p, K.w.data(), J.q, g, 0, J.nPre);
  for (const LapJetEnt &e : J.entC)
    K.dy[e.dst] = lapJetEntry(e, &K.w[e.slot * S], J.q, K.B.data(), K.Bi.data(), K.W2.data(), K.zw);
}
// the entries of one part: the values, then the others by kind (q known at compile time)
template <int Q>
static inline double lapJetEntryQ(const LapJetEnt &e, const double *u, const double *B, const double *Bi, bool zw) {
  double s = 0;
  if (zw && e.kind >= 2) return 0.0;
  switch (e.kind) {
  case 1: for (int a = e.k; a < Q; ++a) s += Bi[a * Q + e.k] * u[1 + a]; return s;
  case 2: for (int a = 0; a <= e.k; ++a) s += B[e.k * Q + a] * u[1 + a]; return 2.0 * s;
  default: return u[Q + 1];
  }
}
template <int Q>
static inline void lapJetEntries(const LapJet &J, int part, const LapJetWork &K, double *dy) {
  constexpr size_t S = (size_t)Q + 2;
  const LapJetEnt *e = J.ent.data();
  const int *kb = J.kb[part];
  const double *w = K.w.data(), *B = K.B.data(), *Bi = K.Bi.data(), *W2 = K.W2.data();
  const bool zw = K.zw;
  for (int i = kb[0]; i < kb[1]; ++i) dy[e[i].dst] = w[(size_t)e[i].slot * S];
  for (int i = kb[1]; i < kb[4]; ++i) dy[e[i].dst] = lapJetEntryQ<Q>(e[i], w + (size_t)e[i].slot * S, B, Bi, zw);
  for (int i = kb[4]; i < kb[5]; ++i) dy[e[i].dst] = W2[e[i].k] * w[(size_t)e[i].slot * S];
}
// the covariates (record data, DV and CMT among them) are interpolated when something reads them: a plain input that
// is a covariate, a data column read by every call, or any of them at an observation
static inline bool lapJetNeedUpd(const LapJet &J, const rx_solve *rx, bool all) {
  if (J.vNeed || (all && J.hasV)) return true;
  if (!rx->op->do_par_cov) return false;
  const rx_solving_options *op = rx->op;
  for (int k = 0; k < op->ncov; ++k) {
    const int pos = op->par_cov[k] - 1;
    if (pos >= 0 && pos < (int)J.inC.size() && J.inC[pos]) return true;
  }
  return false;
}
// lane a of the state jets along column a of B
template <int Q>
static inline void lapJetStatesQ(const LapJet &J, const double *B, const double *y, const rx_solving_options_ind *ind,
                                 double *w) {
  constexpr size_t S = (size_t)Q + 2;
  auto rd = [&](int i) { return i < 0 ? 0.0 : y[i] * ind->on[i]; };
  for (size_t j = 0; j < J.xS.size() / S; ++j) {
    const int *b = &J.xS[j * S];
    double *u = w + j * S;
    u[0] = rd(b[0]); u[Q + 1] = rd(b[Q + 1]);
    for (int a = 0; a < Q; ++a) u[1 + a] = 0.0;
    for (int k = 0; k < Q; ++k) {
      const double s = rd(b[1 + k]);
      for (int a = 0; a <= k; ++a) u[1 + a] += B[k * Q + a] * s;
    }
  }
}
template <int Q>
static void lapJetDydtQ(int which, int *neq, double t, double *y, double *dy) {
  const LapJet &J = _lapJet[which];
  rx_solve *rx = getRxSolve_();
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, neq[1]);
  LapJetWork &K = lapJetWork(J, which);
  const bool all = J.gate < 0 || y[J.gate] > 0.5;
  if (lapJetNeedUpd(J, rx, all)) _lapJetUpd(t + ind->curShift, (unsigned int)neq[1], rx, ind->idx);
  const JetGuards g{rx->safeLog, rx->safeZero, rx->safePow};
  lapJetPars(J, ind->par_ptr, g, K);
  if (!K.ok) { std::fill(dy, dy + J.n, R_NaN); return; }
  // the states past the gate (outputs) are read only at observations: the engine does not read them otherwise
  std::memcpy(dy, K.dy.data(), sizeof(double) * (size_t)(all || J.gate < 0 ? J.n : J.gate));
  constexpr size_t S = (size_t)Q + 2;
  double *w = K.w.data();
  lapJetStatesQ<Q>(J, K.B.data(), y, ind, w);
  for (size_t i = 0; i < J.vIn.size(); ++i) {
    w[J.vIn[i] * S] = J.vPar[i] < 0 ? t + ind->curShift : ind->par_ptr[J.vPar[i]];
  }
  JetEval<Q>::run(J.p, w, g, J.nPre, all ? J.p.nOps : J.nEq);
  lapJetEntries<Q>(J, 0, K, dy);
  if (all) lapJetEntries<Q>(J, 1, K, dy);
}
static void lapJetDydtAny(int which, int *neq, double t, double *y, double *dy) {
  switch (_lapJet[which].q) {
  case 1: lapJetDydtQ<1>(which, neq, t, y, dy); break;
  case 2: lapJetDydtQ<2>(which, neq, t, y, dy); break;
  case 3: lapJetDydtQ<3>(which, neq, t, y, dy); break;
  case 4: lapJetDydtQ<4>(which, neq, t, y, dy); break;
  case 5: lapJetDydtQ<5>(which, neq, t, y, dy); break;
  case 6: lapJetDydtQ<6>(which, neq, t, y, dy); break;
  case 7: lapJetDydtQ<7>(which, neq, t, y, dy); break;
  default: lapJetDydtQ<8>(which, neq, t, y, dy); break;
  }
}
static void lapJetDydt(int *neq, double t, double *y, double *dy) { lapJetDydtAny(0, neq, t, y, dy); }
static void lapHessJetDydt(int *neq, double t, double *y, double *dy) { lapJetDydtAny(1, neq, t, y, dy); }
// is an entry's state, slot and (kind 4) weight in range?
static bool lapJetEntOk(const LapJet &J, int dst, int slot, int kind, int k) {
  if (dst < J.nB || dst >= J.n || slot < 0 || slot >= J.p.nSlots()) return false;
  return kind != 4 || (k >= 0 && k < (int)J.wt.size());
}
// The jets of the value of the log-density at an observation: for each value v the
// q + 2 numbers value, a_1 .. a_q (the derivatives along the etas) and the weighted second derivative kappa, at
// out[v * (q + 2)].  y: the solved states at time t.  The callback of the adjoint sweep fills these outputs of the
// forward model with them, so the model does not compute them.  The value and a_k run along the unit directions: they
// do not depend on the weights (the engine reads them again with weights not set); kappa runs along the columns of B
// (a second evaluation, only when asked).  Its own work array: the companion's holds the operations of the parameters
// alone along B.
static std::vector<std::unique_ptr<std::vector<double>>> _lapJetObsPool;
static thread_local std::vector<double> *_lapJetObsMine = nullptr;
static thread_local int _lapJetObsGen = -1;
// the companion of the setup in use is the jets' (a model with the compiled companion leaves the last list loaded
// behind)
int lapJetNVal(t_dydt companion) { return companion == &lapJetDydt ? (int)_lapJet[0].val.size() : 0; }
// is one of n values not finite, or (with a reference) not the reference's value?
static bool lapJetNotFinite(const double *v, const double *ref, int n) {
  for (int k = 0; k < n; ++k)
    if (!R_FINITE(v[k]) || (ref != nullptr && v[k] != ref[k])) return true;
  return false;
}
// (set by every lapJetObs: the observation just read is a constant of the objective; read by the read-back)
static thread_local bool _lapJetLastFlat = false;
bool lapJetLastFlat() { return _lapJetLastFlat; }
// the etas along the unit directions
static void lapJetUnitEta(const LapJet &J, double *w, const double *pp) {
  const size_t S = (size_t)J.q + 2, e0 = J.xS.size() / S;
  for (int k = 0; k < J.q; ++k) {
    double *u = w + (e0 + k) * S;
    u[0] = pp[J.eta[k]];
    for (int a = 0; a < J.q; ++a) u[1 + a] = a == k ? 1.0 : 0.0;
  }
}
// kappa: L of the values (0 for a constant observation, or a non-finite one of a finite prediction)
static void lapJetKappaOut(const LapJet &J, const double *w, bool fin, bool flat, double *out) {
  const size_t S = (size_t)J.q + 2;
  for (size_t v = 0; v < J.val.size(); ++v) {
    const double L = w[(size_t)J.val[v] * S + J.q + 1];
    out[v * S + J.q + 1] = (flat && v == 0) || (fin && !R_FINITE(L)) ? 0.0 : L;
  }
}
// this thread's work array for the observation reads, allocated at its first call after a load
static double *lapJetObsWork(const LapJet &J) {
  if (_lapJetObsGen != _lapJetGen[0]) {
    std::unique_ptr<std::vector<double>> k(new std::vector<double>((size_t)J.p.nSlots() * (J.q + 2)));
    jetInitWork(J.p, k->data(), J.q);
    std::lock_guard<std::mutex> lock(_lapJetMutex);
    _lapJetObsMine = k.get(); _lapJetObsGen = _lapJetGen[0];
    _lapJetObsPool.push_back(std::move(k));
  }
  return _lapJetObsMine->data();
}
// the subject at the observation: its states and parameters
struct LapJetObsAt {
  const LapJet &J;
  const double *y;
  const rx_solving_options_ind *ind;
  const double *pp;
};
// the plain inputs DV, CMT and time (vIn)
static void lapJetObsVIn(const LapJetObsAt &c, double t, double *w) {
  const size_t S = (size_t)c.J.q + 2;
  for (size_t i = 0; i < c.J.vIn.size(); ++i) w[c.J.vIn[i] * S] = c.J.vPar[i] < 0 ? t : c.pp[c.J.vPar[i]];
}
// lane a of the states along column a of B (B = null: the unit directions); sigma only with sig
static void lapJetObsStates(const LapJetObsAt &c, double *w, const double *B, bool sig) {
  const LapJet &J = c.J;
  const int q = J.q;
  const size_t S = (size_t)q + 2, e0 = J.xS.size() / S;
  auto rd = [&](int i) { return i < 0 ? 0.0 : c.y[i] * c.ind->on[i]; };
  for (size_t j = 0; j < e0; ++j) {
    const int *b = &J.xS[j * S];
    double *u = w + j * S;
    u[0] = rd(b[0]); u[q + 1] = sig ? rd(b[q + 1]) : 0.0;
    for (int a = 0; a < q; ++a) u[1 + a] = 0.0;
    for (int k = 0; k < q; ++k) {
      const double s = rd(b[1 + k]);
      if (B == nullptr) u[1 + k] = s;
      else for (int a = 0; a <= k; ++a) u[1 + a] += B[k * q + a] * s;
    }
  }
}
// the values' operations with the states and etas along column a of B (B = null: the unit directions)
// (B: the work array of the parameters, whose operations of parameters alone were done along B: only the rest runs)
static void lapJetObsRun(const LapJetObsAt &c, double *w, const double *B, bool sig, const JetGuards &gd) {
  lapJetObsStates(c, w, B, sig);
  if (B == nullptr) lapJetUnitEta(c.J, w, c.pp);
  jetEvalRun(c.J.p, w, c.J.q, gd, B ? c.J.liveB : 0, (int)c.J.live.size(), c.J.live.data());
}
// are the states the list reads finite?
static bool lapJetStatesFinite(const LapJet &J, const double *y) {
  for (size_t k = 0; k < J.xS.size(); ++k)
    if (J.xS[k] >= 0 && !R_FINITE(y[J.xS[k]])) return false;
  return true;
}
// an observation the protected arithmetic cannot differentiate (a zero prediction under a proportional sd) is a
// constant of the objective: the value is the protected one, its derivatives are zero.  It is found as the engine
// finds it (lapFlatObs): the same outputs with the protections off do not come back finite and unchanged.  Where no
// protection replaced a value (hit 0) the two reads are the same numbers: only L and its a_k need to be finite.
static bool lapJetObsFlat(const LapJetObsAt &c, double *w, const JetGuards &g, bool fin, int hit) {
  const int q = c.J.q;
  if (!fin || !(g.safeLog || g.safeZero || g.safePow)) return false;
  const double *lv = w + (size_t)c.J.val[0] * (q + 2);
  if (!hit) return lapJetNotFinite(lv, nullptr, q + 1);
  double kept[9];
  std::copy(lv, lv + q + 1, kept);
  lapJetObsRun(c, w, nullptr, false, JetGuards{0, 0, 0});
  const bool fl = lapJetNotFinite(lv, kept, q + 1);   // (L and its a_k, as lapFlatObs reads them)
  lapJetObsRun(c, w, nullptr, false, g);
  return fl;
}
// the values and their a_k (zero for a constant observation); kappa 0
static void lapJetValOut(const LapJet &J, const double *w, bool flat, double *out) {
  const int q = J.q;
  const size_t S = (size_t)q + 2;
  for (size_t v = 0; v < J.val.size(); ++v) {
    const double *u = w + (size_t)J.val[v] * S;
    double *o = out + v * S;
    o[0] = u[0];
    for (int k = 1; k <= q; ++k) o[k] = flat && v == 0 ? 0.0 : u[k];
    o[q + 1] = 0.0;
  }
}
// kappa along the columns of B, on the work array of the parameters
static void lapJetObsKappa(const LapJetObsAt &c, double t, const JetGuards &g, bool fin, bool flat, double *out) {
  const LapJet &J = c.J;
  const size_t S = (size_t)J.q + 2;
  LapJetWork &K = lapJetWork(J, 0);
  lapJetPars(J, c.pp, g, K);
  if (!K.ok) {
    for (size_t v = 0; v < J.val.size(); ++v) out[v * S + J.q + 1] = R_NaN;
    return;
  }
  double *wk = K.w.data();
  lapJetObsVIn(c, t, wk);
  lapJetObsRun(c, wk, K.B.data(), true, g);
  lapJetKappaOut(J, wk, fin, flat, out);
}
void lapJetObs(int id, double t, const double *y, double *out, bool kappa) {
  const LapJet &J = _lapJet[0];
  const size_t S = (size_t)J.q + 2;
  rx_solve *rx = getRxSolve_();
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  double *w = lapJetObsWork(J);
  _lapJetUpd(t, (unsigned int)id, rx, ind->idx);
  const JetGuards g{rx->safeLog, rx->safeZero, rx->safePow};
  const LapJetObsAt c{J, y, ind, ind->par_ptr};
  // plain inputs: the parameters alone (cIn) and DV, CMT, time (vIn)
  for (size_t i = 0; i < J.cIn.size(); ++i) w[J.cIn[i] * S] = c.pp[J.cPar[i]];
  lapJetObsVIn(c, t, w);
  const bool fin = lapJetStatesFinite(J, y);
  int hit = 0;
  lapJetObsRun(c, w, nullptr, false, JetGuards{g.safeLog, g.safeZero, g.safePow, &hit});
  const bool flat = lapJetObsFlat(c, w, g, fin, hit);
  _lapJetLastFlat = flat;
  lapJetValOut(J, w, flat, out);
  if (kappa) lapJetObsKappa(c, t, g, fin, flat, out);
}
// the operations the observation's values need (the rest, the differential equations among them, is not run there)
static void lapJetLive(LapJet &J) {
  std::vector<char> need((size_t)J.p.nSlots(), 0);
  const int b0 = J.p.nIn + J.p.nC;
  for (int v : J.val) need[(size_t)v] = 1;
  for (int o = J.p.nOps - 1; o >= 0; --o) {
    if (!need[(size_t)(b0 + o)]) continue;
    need[(size_t)J.p.a[o]] = 1;
    if (jetOpTakesSlotB(J.p.op[o])) need[(size_t)J.p.b[o]] = 1;
  }
  for (int o = 0; o < J.p.nOps; ++o) if (need[(size_t)(b0 + o)]) J.live.push_back(o);
  J.liveB = (int)(std::lower_bound(J.live.begin(), J.live.end(), J.nPre) - J.live.begin());
}
// the companion's entries: of parameters alone (entC) or not (ent, the first nEntEq of them read by every call)
static void lapJetLoadEnt(LapJet &J, const Rcpp::List &l) {
  auto iv = [&](const char *nm) { return Rcpp::as<std::vector<int>>(l[nm]); };
  const std::vector<int> dst = iv("dst"), slot = iv("slot"), kind = iv("kind"), k = iv("k");
  const size_t nEq = Rcpp::as<int>(l["nEntEq"]);
  for (size_t i = 0; i < dst.size(); ++i) {
    if (!lapJetEntOk(J, dst[i], slot[i], kind[i], k[i])) Rcpp::stop("jet companion: entry out of range");
    const bool cst = slot[i] >= J.p.nIn && slot[i] < J.p.nIn + J.p.nC + J.nPre;
    (cst ? J.entC : J.ent).push_back({dst[i], slot[i], kind[i], k[i]});
    if (!cst && i < nEq) J.nEntEq++;
  }
}
// the positions the parameters-alone check reads (sorted, as runs) and the plain constant inputs by position
static void lapJetParRuns(LapJet &J) {
  for (int e : J.eta) J.gi.push_back(e);
  for (int e : J.wt) J.gi.push_back(e);
  for (int e : J.cPar) J.gi.push_back(e);
  std::sort(J.gi.begin(), J.gi.end());
  J.gi.erase(std::unique(J.gi.begin(), J.gi.end()), J.gi.end());
  for (size_t i = 0; i < J.gi.size(); ++i) {
    if (i > 0 && J.gi[i] == J.gi[i - 1] + 1) J.runLen.back()++;
    else { J.runStart.push_back(J.gi[i]); J.runLen.push_back(1); }
  }
  int mx = 0;
  for (int e : J.cPar) mx = std::max(mx, e);
  J.inC.assign((size_t)mx + 1, 0);
  for (int e : J.cPar) if (e >= 0) J.inC[(size_t)e] = 1;
}
// the data columns (DV, CMT): is one read at all, and by an operation of every call?
static void lapJetDataNeed(LapJet &J) {
  std::vector<char> isV((size_t)J.p.nSlots(), 0);
  for (size_t i = 0; i < J.vIn.size(); ++i) if (J.vPar[i] >= 0) { isV[(size_t)J.vIn[i]] = 1; J.hasV = true; }
  for (int kk = J.nPre; kk < J.nEq; ++kk) {
    const int op = J.p.op[kk];
    if (isV[(size_t)J.p.a[kk]] || (jetOpTakesSlotB(op) && isV[(size_t)J.p.b[kk]])) J.vNeed = true;
  }
}
// the entries by kind within each part (every call; observations only)
static void lapJetKindBounds(LapJet &J) {
  const size_t nEntEqC = (size_t)J.nEntEq;
  auto byKind = [](const LapJetEnt &x, const LapJetEnt &y) { return x.kind < y.kind; };
  std::stable_sort(J.ent.begin(), J.ent.begin() + nEntEqC, byKind);
  std::stable_sort(J.ent.begin() + nEntEqC, J.ent.end(), byKind);
  for (int part = 0; part < 2; ++part) {
    const int lo = part == 0 ? 0 : (int)nEntEqC, hi = part == 0 ? (int)nEntEqC : (int)J.ent.size();
    int pos = lo;
    for (int kd = 0; kd < 5; ++kd) { J.kb[part][kd] = pos; while (pos < hi && J.ent[(size_t)pos].kind == kd) ++pos; }
    J.kb[part][5] = pos;
    if (pos != hi) Rcpp::stop("jet companion: entry kind out of range");
  }
}
// Load the list of .foceiLapJetComp() (slots and positions from 0); the companion's dydt, or NULL when this rxode2
// does not export the parameter update
t_dydt lapJetLoad(const Rcpp::List &l, bool hess) {
  const int which = hess ? 1 : 0;
  auto iv = [&](const char *nm) { return Rcpp::as<std::vector<int>>(l[nm]); };
  if (_lapJetUpd == nullptr) _lapJetUpd = (lapJetUpd_t) R_GetCCallable("rxode2", "_update_par_ptr");
  if (_lapJetUpd == nullptr) return nullptr;
  LapJet J;
  J.q = Rcpp::as<int>(l["q"]); J.nB = Rcpp::as<int>(l["nB"]); J.n = Rcpp::as<int>(l["n"]);
  J.nPre = Rcpp::as<int>(l["nPre"]); J.nEq = Rcpp::as<int>(l["nEq"]); J.gate = Rcpp::as<int>(l["gate"]);
  J.p = jetProgFromR(l["op"], l["a"], l["b"], l["const"], Rcpp::as<int>(l["nIn"]), l["out"]);
  J.xS = iv("xS"); J.eta = iv("eta"); J.wt = iv("wt");
  if (l.containsElementNamed("val")) J.val = iv("val");
  J.cIn = iv("cIn"); J.cPar = iv("cPar"); J.vIn = iv("vIn"); J.vPar = iv("vPar");
  lapJetLoadEnt(J, l);
  for (int v : J.val) if (v < 0 || v >= J.p.nSlots()) Rcpp::stop("jet companion: value slot out of range");
  if (J.q < 1 || J.q > 8) Rcpp::stop("jet companion: 1 to 8 etas");
  lapJetLive(J);
  lapJetParRuns(J);
  lapJetDataNeed(J);
  lapJetKindBounds(J);
  _lapJet[which] = J;
  _lapJetPool[which].clear();
  _lapJetGen[which]++;
  return hess ? &lapHessJetDydt : &lapJetDydt;
}

// ---- the exact eta Hessian of the log-density (the second-order inner model's rx__d2pred_ columns) on jets ----
// The model carries the states x, S_i = dx/deta_i and S2_ij = d2x/deta_i deta_j; the log-density L is an operation
// list of them (inputs in this order: the states, the etas, the plain parameters).  A jet pass with ONE lane along b
// gives b' H b as its second derivative when the state inputs carry S b and sigma = b' S2 b: the diagonal with
// b = e_i and, with b = e_i + e_j, the off-diagonal H_ij = (b' H b - H_ii - H_jj) / 2.
struct HessJet {
  JetProg p;
  int q = 0, nSt = 0, nS = 0;           // etas, states in the list, entries per state (x, S_1..q, S2 pairs)
  std::vector<int> xS;                  // nSt x nS positions of the model's states, -1 none
  std::vector<int> eta;                 // positions of the etas
  std::vector<int> plPar;               // positions of the plain inputs (-1: time)
  int cmtPos = -1, nPhys = 0, nSens = 0;  // CMT among the parameters (-1: none), the model's physical and
                                          // sensitivity compartments
};
static HessJet _hessJet;
static std::vector<std::unique_ptr<std::vector<double>>> _hessPool;
static int _hessGen = 0;
static thread_local std::vector<double> *_hessMine = nullptr;
static thread_local int _hessMineGen = -1;
bool hessJetLoad(const Rcpp::List &l) {
  if (_lapJetUpd == nullptr) _lapJetUpd = (lapJetUpd_t) R_GetCCallable("rxode2", "_update_par_ptr");
  if (_lapJetUpd == nullptr) return false;
  auto iv = [&](const char *nm) { return Rcpp::as<std::vector<int>>(l[nm]); };
  HessJet J;
  J.q = Rcpp::as<int>(l["q"]); J.nSt = Rcpp::as<int>(l["nSt"]);
  J.p = jetProgFromR(l["op"], l["a"], l["b"], l["const"], Rcpp::as<int>(l["nIn"]), l["out"]);
  J.nS = 1 + J.q + J.q * (J.q + 1) / 2;
  J.xS = iv("xS"); J.eta = iv("eta"); J.plPar = iv("plPar");
  J.cmtPos = Rcpp::as<int>(l["cmt"]); J.nPhys = Rcpp::as<int>(l["nPhys"]); J.nSens = Rcpp::as<int>(l["nSens"]);
  if (J.q < 1 || J.q > 8 || J.p.out.size() != 1 || J.xS.size() != (size_t)J.nSt * J.nS || J.eta.size() != (size_t)J.q ||
      J.p.nIn != J.nSt + J.q + (int)J.plPar.size())
    Rcpp::stop("Hessian jets: inconsistent list");
  _hessJet = J;
  _hessPool.clear();
  _hessGen++;
  return true;
}
// d2[r], r = 0 .. q (q + 1) / 2 - 1 in the order of rx__d2pred_: eta j outer, i <= j inner
// this thread's work array, allocated at its first call after a load
static double *hessJetWork(const HessJet &J) {
  if (_hessMineGen != _hessGen) {
    std::unique_ptr<std::vector<double>> k(new std::vector<double>((size_t)J.p.nSlots() * 3));
    jetInitWork(J.p, k->data(), 1);
    std::lock_guard<std::mutex> lock(_lapJetMutex);
    _hessMine = k.get(); _hessMineGen = _hessGen;
    _hessPool.push_back(std::move(k));
  }
  return _hessMine->data();
}
// an observation the protected arithmetic cannot differentiate (a zero prediction under a proportional sd) is a
// constant of the objective: its curvature is zero.  Not when a state it reads is not a number.
static void hessJetZeroFlat(const HessJet &J, const double *y, double *d2) {
  for (size_t k = 0; k < J.xS.size(); ++k)
    if (J.xS[k] >= 0 && !R_FINITE(y[J.xS[k]])) return;
  for (int k = 0; k < J.q * (J.q + 1) / 2; ++k) if (!R_FINITE(d2[k])) d2[k] = 0.0;
}
// CMT as the model's _CMT macro reads it: a compartment past the physical ones is offset by the model's own
// sensitivity compartments (the endpoint switch is compiled against the user's numbering)
static double hessJetCmt(const HessJet &J, rx_solve *rx, rx_solving_options_ind *ind) {
  double v = (double)getIndCmt(getSolvingOptions(rx), ind, getIndIx(ind, ind->idx));
  if (std::fabs(v) <= J.nPhys) return v;
  return v > 0 ? v - J.nSens : v + J.nSens;
}
// the plain inputs (time, CMT, parameters) and the etas
static void hessJetInputs(const HessJet &J, double t, rx_solve *rx, rx_solving_options_ind *ind, double *w) {
  const double *pp = ind->par_ptr;
  for (size_t i = 0; i < J.plPar.size(); ++i) {
    const int p = J.plPar[i];
    double *u = w + (size_t)(J.nSt + J.q + i) * 3;
    if (p < 0) *u = t;
    else *u = p == J.cmtPos ? hessJetCmt(J, rx, ind) : pp[p];
  }
  for (int k = 0; k < J.q; ++k) w[(size_t)(J.nSt + k) * 3] = pp[J.eta[k]];
}
// b' H b for b = e_i (i2 < 0) or e_i + e_j
static double hessJetPass(const HessJet &J, const double *y, const rx_solving_options_ind *ind, const JetGuards &g,
                          double *w, int i, int i2) {
  const int q = J.q;
  for (int j = 0; j < J.nSt; ++j) {
    const int *xs = &J.xS[(size_t)j * J.nS];
    auto at = [&](int c) { const int p = xs[c]; return p < 0 ? 0.0 : y[p] * ind->on[p]; };
    // S2 pairs (i <= j), j outer
    auto s2 = [&](int a, int b) { return at(1 + q + b * (b + 1) / 2 + a); };
    double *u = w + (size_t)j * 3;
    u[0] = at(0);
    if (i2 < 0) { u[1] = at(1 + i); u[2] = s2(i, i); }
    else { u[1] = at(1 + i) + at(1 + i2); u[2] = s2(i, i) + s2(i2, i2) + 2.0 * s2(i, i2); }
  }
  for (int k = 0; k < q; ++k) w[(size_t)(J.nSt + k) * 3 + 1] = (k == i || k == i2) ? 1.0 : 0.0;
  jetEvalRun(J.p, w, 1, g, 0, J.p.nOps);
  return w[(size_t)J.p.out[0] * 3 + 2];
}
void hessJetObs(int id, double t, const double *y, double *d2) {
  const HessJet &J = _hessJet;
  const int q = J.q;
  double *w = hessJetWork(J);
  rx_solve *rx = getRxSolve_();
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  _lapJetUpd(t, (unsigned int)id, rx, ind->idx);
  const JetGuards g{rx->safeLog, rx->safeZero, rx->safePow};
  hessJetInputs(J, t, rx, ind, w);
  auto pass = [&](int i, int i2) { return hessJetPass(J, y, ind, g, w, i, i2); };
  std::vector<double> dg((size_t)q);
  for (int i = 0; i < q; ++i) dg[(size_t)i] = pass(i, -1);
  int r = 0;
  for (int j = 0; j < q; ++j)
    for (int i = 0; i <= j; ++i) d2[r++] = i == j ? dg[(size_t)i] : 0.5 * (pass(i, j) - dg[(size_t)i] - dg[(size_t)j]);
  hessJetZeroFlat(J, y, d2);
}
