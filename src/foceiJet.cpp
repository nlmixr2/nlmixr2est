// The Laplace adjoint gradient's Jacobian companion on jets (lapJetDydt()), and the test entry points of the jet
// evaluator (foceiJet.h).
#include "armahead.h"
#include "inner.h"
#include <string>
#include <memory>
#include <mutex>
#include <R_ext/Rdynload.h>
#include "foceiJet.h"
#include "rxomp.h"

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
  const int base = nIn + p.nC;
  for (int k = 0; k < p.nOps; k++) {
    if (p.op[k] < 0 || p.op[k] >= JOP_COUNT) Rcpp::stop("operation %d: unknown code %d", k + 1, p.op[k]);
    if (p.a[k] < 0 || p.a[k] >= base + k) Rcpp::stop("operation %d: operand a out of range", k + 1);
    bool bs = jetOpTakesSlotB(p.op[k]);
    if (bs && (p.b[k] < 0 || p.b[k] >= base + k)) Rcpp::stop("operation %d: operand b out of range", k + 1);
    if ((p.op[k] == JOP_POWR || p.op[k] == JOP_PLAIN + JOP_POWR) && p.b[k] < nIn) Rcpp::stop("operation %d: a real exponent must be a constant", k + 1);
  }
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
  std::vector<int> val;                  // slots of the values the callback reads at the observations (L; f and r)
};
struct LapJetWork {
  std::vector<double> w, par, B, Bi;
  std::vector<double> dy;                // the companion's states with the entries of parameters alone filled in
  bool ok = false;                       // W has a Cholesky factor
};
typedef void (*lapJetUpd_t)(double t, unsigned int id, rx_solve *rx, int idx);
static LapJet _lapJet;
static lapJetUpd_t _lapJetUpd = nullptr;
// one work set per thread, allocated at its first call after a load (plain pointers: no thread-exit destructor)
static std::vector<std::unique_ptr<LapJetWork>> _lapJetPool;
static std::mutex _lapJetMutex;
static int _lapJetGen = 0;
static thread_local LapJetWork *_lapJetMine = nullptr;
static thread_local int _lapJetMineGen = -1;

static LapJetWork &lapJetWork(const LapJet &J) {
  if (_lapJetMineGen != _lapJetGen) {
    std::unique_ptr<LapJetWork> k(new LapJetWork());
    k->w.resize((size_t)J.p.nSlots() * (J.q + 2));
    jetInitWork(J.p, k->w.data(), J.q);
    k->B.assign((size_t)J.q * J.q, 0.0);
    k->Bi = k->B;
    k->dy.assign((size_t)J.n, 0.0);
    std::lock_guard<std::mutex> lock(_lapJetMutex);
    _lapJetMine = k.get(); _lapJetMineGen = _lapJetGen;
    _lapJetPool.push_back(std::move(k));
  }
  return *_lapJetMine;
}
// W = B B' (B lower triangular) from the weights W_kl (k <= l, l outer), and B^-1
static bool lapJetFactor(const LapJet &J, const double *pp, LapJetWork &K) {
  const int q = J.q;
  double *B = K.B.data(), *Bi = K.Bi.data();
  for (int l = 0; l < q; ++l) for (int k = 0; k <= l; ++k) {   // row l, column k
    double s = pp[J.wt[l * (l + 1) / 2 + k]];
    for (int m = 0; m < k; ++m) s -= B[l * q + m] * B[k * q + m];
    if (k < l) B[l * q + k] = s / B[k * q + k];
    else { if (!(s > 0)) return false; B[l * q + l] = std::sqrt(s); }
  }
  for (int c = 0; c < q; ++c) for (int r = c; r < q; ++r) {
    double s = r == c ? 1.0 : 0.0;
    for (int m = c; m < r; ++m) s -= B[r * q + m] * Bi[m * q + c];
    Bi[r * q + c] = s / B[r * q + r];
  }
  return true;
}
static inline double lapJetEntry(const LapJetEnt &e, const double *u, int q, const double *B, const double *Bi) {
  double s = 0;
  switch (e.kind) {
  case 0: return u[0];
  case 1: for (int a = e.k; a < q; ++a) s += Bi[a * q + e.k] * u[1 + a]; return s;
  case 2: for (int a = 0; a <= e.k; ++a) s += B[e.k * q + a] * u[1 + a]; return 2.0 * s;
  default: return u[q + 1];
  }
}
// the operations of parameters alone, when the subject's parameters changed
static void lapJetPars(const LapJet &J, const double *pp, const JetGuards &g, LapJetWork &K) {
  const size_t nE = J.eta.size(), nW = J.wt.size(), nC = J.cPar.size(), S = (size_t)J.q + 2;
  auto at = [&](size_t i) { return pp[i < nE ? J.eta[i] : (i < nE + nW ? J.wt[i - nE] : J.cPar[i - nE - nW])]; };
  bool same = K.par.size() == nE + nW + nC;
  for (size_t i = 0; same && i < K.par.size(); ++i) same = K.par[i] == at(i);
  if (same) return;
  K.par.resize(nE + nW + nC);
  for (size_t i = 0; i < K.par.size(); ++i) K.par[i] = at(i);
  K.ok = lapJetFactor(J, pp, K);
  const size_t e0 = J.xS.size() / S;
  for (size_t k = 0; k < nE; ++k) {
    double *u = &K.w[(e0 + k) * S];
    u[0] = pp[J.eta[k]];
    for (int a = 0; a < J.q; ++a) u[1 + a] = K.B[k * J.q + a];
  }
  for (size_t i = 0; i < nC; ++i) K.w[J.cIn[i] * S] = pp[J.cPar[i]];
  jetEvalRun(J.p, K.w.data(), J.q, g, 0, J.nPre);
  for (const LapJetEnt &e : J.entC) K.dy[e.dst] = lapJetEntry(e, &K.w[e.slot * S], J.q, K.B.data(), K.Bi.data());
}
static void lapJetDydt(int *neq, double t, double *y, double *dy) {
  const LapJet &J = _lapJet;
  rx_solve *rx = getRxSolve_();
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, neq[1]);
  LapJetWork &K = lapJetWork(J);
  _lapJetUpd(t + ind->curShift, (unsigned int)neq[1], rx, ind->idx);
  const JetGuards g{rx->safeLog, rx->safeZero, rx->safePow};
  lapJetPars(J, ind->par_ptr, g, K);
  if (!K.ok) { std::fill(dy, dy + J.n, R_NaN); return; }
  std::copy(K.dy.begin(), K.dy.end(), dy);
  const bool all = J.gate < 0 || y[J.gate] > 0.5;
  const int nE = all ? (int)J.ent.size() : J.nEntEq;
  if (nE == 0) return;
  const int q = J.q;
  const size_t S = (size_t)q + 2;
  double *w = K.w.data();
  const double *B = K.B.data(), *Bi = K.Bi.data();
  for (size_t j = 0; j < J.xS.size() / S; ++j) {
    const int *b = &J.xS[j * S];
    double *u = w + j * S;
    auto rd = [&](int i) { return i < 0 ? 0.0 : y[i] * ind->on[i]; };
    u[0] = rd(b[0]); u[q + 1] = rd(b[q + 1]);
    for (int a = 0; a < q; ++a) u[1 + a] = 0.0;
    for (int k = 0; k < q; ++k) {
      const double s = rd(b[1 + k]);
      for (int a = 0; a <= k; ++a) u[1 + a] += B[k * q + a] * s;
    }
  }
  for (size_t i = 0; i < J.vIn.size(); ++i) w[J.vIn[i] * S] = J.vPar[i] < 0 ? t + ind->curShift : ind->par_ptr[J.vPar[i]];
  jetEvalRun(J.p, w, q, g, J.nPre, all ? J.p.nOps : J.nEq);
  for (int i = 0; i < nE; ++i) dy[J.ent[i].dst] = lapJetEntry(J.ent[i], w + J.ent[i].slot * S, q, B, Bi);
}
// The jets of the values of the log-density (and of f and r of a censored fit) at an observation: for each value v the
// q + 2 numbers value, a_1 .. a_q (the derivatives along the etas) and the weighted second derivative kappa, at
// out[v * (q + 2)].  y: the solved states at time t.  The callback of the adjoint sweep fills these outputs of the
// forward model with them, so the model does not compute them.  The value and a_k run along the unit directions: they
// do not depend on the weights (the engine reads them again with weights not set); kappa runs along the columns of B
// (a second evaluation, only when asked).  Its own work array: the companion's holds the operations of the parameters
// alone along B.
static std::vector<std::unique_ptr<std::vector<double>>> _lapJetObsPool;
static thread_local std::vector<double> *_lapJetObsMine = nullptr;
static thread_local int _lapJetObsGen = -1;
// the companion of the setup in use is the jets' (a model with the compiled companion leaves the last list loaded behind)
int lapJetNVal(t_dydt companion) { return companion == &lapJetDydt ? (int)_lapJet.val.size() : 0; }
void lapJetObs(int id, double t, const double *y, double *out, bool kappa) {
  const LapJet &J = _lapJet;
  const int q = J.q;
  const size_t S = (size_t)q + 2;
  rx_solve *rx = getRxSolve_();
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  if (_lapJetObsGen != _lapJetGen) {
    std::unique_ptr<std::vector<double>> k(new std::vector<double>((size_t)J.p.nSlots() * S));
    jetInitWork(J.p, k->data(), q);
    std::lock_guard<std::mutex> lock(_lapJetMutex);
    _lapJetObsMine = k.get(); _lapJetObsGen = _lapJetGen;
    _lapJetObsPool.push_back(std::move(k));
  }
  double *w = _lapJetObsMine->data();
  _lapJetUpd(t, (unsigned int)id, rx, ind->idx);
  const JetGuards g{rx->safeLog, rx->safeZero, rx->safePow};
  const double *pp = ind->par_ptr;
  const size_t e0 = J.xS.size() / S;
  // plain inputs: the parameters alone (cIn) and DV, CMT, time (vIn)
  for (size_t i = 0; i < J.cIn.size(); ++i) w[J.cIn[i] * S] = pp[J.cPar[i]];
  for (size_t i = 0; i < J.vIn.size(); ++i) w[J.vIn[i] * S] = J.vPar[i] < 0 ? t : pp[J.vPar[i]];
  auto rd = [&](int i) { return i < 0 ? 0.0 : y[i] * ind->on[i]; };
  // lane a of the states and etas along column a of B (B = null: the unit directions)
  auto run = [&](const double *B, bool sig, const JetGuards &gd) {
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
    for (int k = 0; k < q; ++k) {
      double *u = w + (e0 + k) * S;
      u[0] = pp[J.eta[k]];
      for (int a = 0; a < q; ++a) u[1 + a] = B == nullptr ? (a == k ? 1.0 : 0.0) : B[k * q + a];
    }
    jetEvalRun(J.p, w, q, gd, 0, J.p.nOps);
  };
  bool fin = true;
  for (size_t k = 0; k < J.xS.size() && fin; ++k) fin = J.xS[k] < 0 || R_FINITE(y[J.xS[k]]);
  run(nullptr, false, g);
  // an observation the protected arithmetic cannot differentiate (a zero prediction under a proportional sd) is a
  // constant of the objective: the value is the protected one, its derivatives are zero.  It is found as the engine
  // finds it (lapFlatObs): the same outputs with the protections off do not come back finite and unchanged.  The read with the
  // protections off (that check) returns them as they are.
  bool flat = false;
  if (fin && (g.safeLog || g.safeZero || g.safePow)) {
    std::vector<double> keep(w, w + (size_t)J.p.nSlots() * S);
    run(nullptr, false, JetGuards{0, 0, 0});
    for (int k = 0; k <= q; ++k) flat = flat || !(R_FINITE(w[(size_t)J.val[0] * S + k]) && w[(size_t)J.val[0] * S + k] == keep[(size_t)J.val[0] * S + k]);   // (L and its a_k, as lapFlatObs reads them)
    std::copy(keep.begin(), keep.end(), w);
  }
  for (size_t v = 0; v < J.val.size(); ++v) {
    const double *u = w + (size_t)J.val[v] * S;
    double *o = out + v * S;
    o[0] = u[0];
    for (int k = 1; k <= q; ++k) o[k] = flat && v == 0 ? 0.0 : u[k];
    o[q + 1] = 0.0;
  }
  if (!kappa) return;
  LapJetWork &K = lapJetWork(J);
  lapJetPars(J, pp, g, K);
  if (!K.ok) {
    for (size_t v = 0; v < J.val.size(); ++v) out[v * S + q + 1] = R_NaN;
    return;
  }
  run(K.B.data(), true, g);
  for (size_t v = 0; v < J.val.size(); ++v) out[v * S + q + 1] = flat && v == 0 || (fin && !R_FINITE(w[(size_t)J.val[v] * S + q + 1])) ? 0.0 : w[(size_t)J.val[v] * S + q + 1];
}
// Load the list of .foceiLapJetComp() (slots and positions from 0); the companion's dydt, or NULL when this rxode2
// does not export the parameter update
t_dydt lapJetLoad(const Rcpp::List &l) {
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
  const std::vector<int> dst = iv("dst"), slot = iv("slot"), kind = iv("kind"), k = iv("k");
  const size_t nEq = Rcpp::as<int>(l["nEntEq"]);
  for (size_t i = 0; i < dst.size(); ++i) {
    if (dst[i] < J.nB || dst[i] >= J.n || slot[i] < 0 || slot[i] >= J.p.nSlots()) Rcpp::stop("jet companion: entry out of range");
    const bool cst = slot[i] >= J.p.nIn && slot[i] < J.p.nIn + J.p.nC + J.nPre;
    (cst ? J.entC : J.ent).push_back({dst[i], slot[i], kind[i], k[i]});
    if (!cst && i < nEq) J.nEntEq++;
  }
  for (int v : J.val) if (v < 0 || v >= J.p.nSlots()) Rcpp::stop("jet companion: value slot out of range");
  if (J.q < 1 || J.q > 8) Rcpp::stop("jet companion: 1 to 8 etas");
  _lapJet = J;
  _lapJetPool.clear();
  _lapJetGen++;
  return &lapJetDydt;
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
  int cmtPos = -1, nPhys = 0, nSens = 0;  // CMT among the parameters (-1: none), the model's physical and sensitivity compartments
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
  J.xS = iv("xS"); J.eta = iv("eta"); J.plPar = iv("plPar"); J.cmtPos = Rcpp::as<int>(l["cmt"]); J.nPhys = Rcpp::as<int>(l["nPhys"]); J.nSens = Rcpp::as<int>(l["nSens"]);
  if (J.q < 1 || J.q > 8 || J.p.out.size() != 1 || J.xS.size() != (size_t)J.nSt * J.nS || J.eta.size() != (size_t)J.q ||
      J.p.nIn != J.nSt + J.q + (int)J.plPar.size())
    Rcpp::stop("Hessian jets: inconsistent list");
  _hessJet = J;
  _hessPool.clear();
  _hessGen++;
  return true;
}
// d2[r], r = 0 .. q (q + 1) / 2 - 1 in the order of rx__d2pred_: eta j outer, i <= j inner
void hessJetObs(int id, double t, const double *y, double *d2) {
  const HessJet &J = _hessJet;
  const int q = J.q, nS = J.nS;
  if (_hessMineGen != _hessGen) {
    std::unique_ptr<std::vector<double>> k(new std::vector<double>((size_t)J.p.nSlots() * 3));
    jetInitWork(J.p, k->data(), 1);
    std::lock_guard<std::mutex> lock(_lapJetMutex);
    _hessMine = k.get(); _hessMineGen = _hessGen;
    _hessPool.push_back(std::move(k));
  }
  double *w = _hessMine->data();
  rx_solve *rx = getRxSolve_();
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  _lapJetUpd(t, (unsigned int)id, rx, ind->idx);
  const JetGuards g{rx->safeLog, rx->safeZero, rx->safePow};
  const double *pp = ind->par_ptr;
  // CMT as the model's _CMT macro reads it: a compartment past the physical ones is offset by the model's own
  // sensitivity compartments (the endpoint switch is compiled against the user's numbering)
  auto cmtOf = [&]() {
    double v = (double)getIndCmt(getSolvingOptions(rx), ind, getIndIx(ind, ind->idx));
    return std::fabs(v) <= J.nPhys ? v : v > 0 ? v - J.nSens : v + J.nSens;
  };
  for (size_t i = 0; i < J.plPar.size(); ++i)
    w[(size_t)(J.nSt + q + i) * 3] = J.plPar[i] < 0 ? t : J.plPar[i] == J.cmtPos ? cmtOf() : pp[J.plPar[i]];
  for (int k = 0; k < q; ++k) w[(size_t)(J.nSt + k) * 3] = pp[J.eta[k]];
  auto at = [&](int j, int c) { const int p = J.xS[(size_t)j * nS + c]; return p < 0 ? 0.0 : y[p] * ind->on[p]; };
  // b' H b for b = e_i (i2 < 0) or e_i + e_j
  auto pass = [&](int i, int i2) {
    for (int j = 0; j < J.nSt; ++j) {
      double *u = w + (size_t)j * 3;
      u[0] = at(j, 0);
      u[1] = at(j, 1 + i) + (i2 >= 0 ? at(j, 1 + i2) : 0.0);
      // S2 pairs (i <= j), j outer
      auto s2 = [&](int a, int b) { return at(j, 1 + q + b * (b + 1) / 2 + a); };
      u[2] = i2 < 0 ? s2(i, i) : s2(i, i) + s2(i2, i2) + 2.0 * s2(i, i2);
    }
    for (int k = 0; k < q; ++k) {
      double *u = w + (size_t)(J.nSt + k) * 3;
      u[1] = (k == i || k == i2) ? 1.0 : 0.0;
    }
    jetEvalRun(J.p, w, 1, g, 0, J.p.nOps);
    return w[(size_t)J.p.out[0] * 3 + 2];
  };
  std::vector<double> dg((size_t)q);
  for (int i = 0; i < q; ++i) dg[(size_t)i] = pass(i, -1);
  int r = 0;
  for (int j = 0; j < q; ++j)
    for (int i = 0; i <= j; ++i) d2[r++] = i == j ? dg[(size_t)i] : 0.5 * (pass(i, j) - dg[(size_t)i] - dg[(size_t)j]);
  // an observation the protected arithmetic cannot differentiate (a zero prediction under a proportional sd) is a
  // constant of the objective: its curvature is zero.  Not when a state it reads is not a number.
  bool fin = true;
  for (size_t k = 0; k < J.xS.size() && fin; ++k) fin = J.xS[k] < 0 || R_FINITE(y[J.xS[k]]);
  if (fin) for (int k = 0; k < q * (q + 1) / 2; ++k) if (!R_FINITE(d2[k])) d2[k] = 0.0;
}
