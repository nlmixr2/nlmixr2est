// [[Rcpp::plugins(openmp)]]
#define ARMA_WARN_LEVEL 1
#define STRICT_R_HEADER
#include "armahead.h"
#include "inner.h"
#include <set>
#include "odeSwap.h"
#include "nmParallel.h"
#include <algorithm>
#include <atomic>
#include <R_ext/Rdynload.h>
#include <memory>
#include <mutex>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef RXODE2_SUBJCONST_API
#include <rxMemoryCalc.h> // RX_SC_IHEAD
#endif

#define _(String) (String)

// Registry of the peer solvers sharing one rxode2 solve pool.  Written only
// during (serial) setup; read during parallel solve regions, so nothing here
// mutates after a fit starts.
struct OdeModelReg {
  rxSolveF *fns = NULL;
  // this model's own dosing modifiers (f/alag/rate/dur), modeled-time and per-record output
  // functions, passed to rxode2's ind_solve_peer(): the solve's own table is the pool model's
#ifdef RXODE2_PEER_SOLVE_SLOT
  rx_peer_fns peer;
  // the model's splitBolus() targets (peer.splitBolus points here)
  std::vector<int> splitBolus;
#ifdef NLMIXR2EST_PEER_STATE
  // the model's state names (peer.state points here): its own forward-sensitivity layout in a solve on a pool another
  // model sized, whichever model that is
  std::vector<std::string> stateNames;
  std::vector<const char *> statePtrs;
#endif
#endif
  bool peerOk = false;
  const char *name = NULL;
  std::vector<std::string> lhsNames;
  int neq = 0;
  int nlhs = 0;
  // The model's OWN parameter layout, from rxModelVars$params.  Generated calc_lhs
  // reads par_ptr BY INDEX (`THETA_1_ = _PP[0]` ...), while par_ptr is filled for
  // whichever model the pool was built from -- so the width alone does not make a
  // peer safe to read, its parameter ORDER has to be the pool's too.  Recorded
  // here (declare time, no DLL load) so odeSwapCheckLhsWidth can verify the layout
  // it is about to index into instead of trusting a count.
  int npars = 0;
  std::vector<std::string> parNames;
  // trailing parameters of this model alone (rx_lw_*: the per-subject weights of the contracted Laplace adjoint
  // model): not part of the pool's layout, read from the private copy OdeSwapParScope gives a subject
  int nPriv = 0;
  // parNameRead[i]: the compiled text reads parameter i (a name only DECLARED, e.g. a constant folded to a literal, is
  // not read)
  std::vector<char> parRead;
  // Endpoint (CMT) rebasing -- see odeSwapCmtRebase().  rxode2 compiles each
  // model's endpoint switch against the USER compartment numbering and emits
  //   #define _CMT ((fabs(CMT)<=nPhys) ? CMT : CMT - nSens)
  // so a model normalizes the raw CMT with its OWN sensitivity-compartment
  // count.  Peers sharing one pooled event table therefore need the raw value
  // rebased by the difference; nSens is recorded here so that can be done
  // without going back to R.
  int nSens = 0;      // length(rxModelVars(obj)$sens)
  int nTan = 0;       // adjoint model: tangent states rx_as_* (base states, not physical compartments)
  // rxModelVars(obj)$flags["ndiff"]: which linCmtB() structural-parameter
  // derivatives THIS model's calc_lhs actually calls linCmtB(which1=-2, ...)
  // for (a bitmask; 0 = none declared).  linCmtB() caches its Jacobian
  // (J/Jg, see stan::math::linCmtStan) on rx->ndiff, a single field on the
  // shared rx_solve struct -- NOT swapped per peer the way neq/nlhs/cmt-basis
  // are.  odeSwapSolveInd() restores it from here before every solve so a
  // peer whose OWN calc_lhs needs a Jg column does not read a stale Jacobian
  // left by whichever OTHER registered model last solved (nlmixr2est#1013-ish:
  // a linCmt() model differentiated by only ONE structural parameter read a
  // near-zero, iteration-old d(pred)/d(eta) from a sibling peer's cache).
  int ndiff = 0;
  bool ndiffSet = false;  // false if $flags carries no "ndiff" element (older rxode2)
  // rxModelVars(obj)$flags["ncmt"]: > 0 when the model uses linCmt()
  int ncmt = 0;
  // rxModelVars(obj)$flags["doseHist"]: reads tad(), tlast(), podo(), ...
  int doseHist = 0;
  // rxModelVars(obj)$flags["linCmtCarry"]: states of a linCmt() sensitivity carry
  int linCarry = 0;
  // The event ("jump") sensitivity SHAPE dims, read back with
  // rxode2EventSensGetDims() after the slot's FIRST install through R, so every
  // later swap can install them from C++ (rxode2EventSensLoadFull on the model's
  // `trans`).  `trans` is kept alongside the model in _odeTrans, so a cleared or
  // unloaded slot can never install a stale pointer set: rxode2 re-resolves the
  // model's functions from `trans` by name on every install.
  bool esDims = false;
  int esNState = 0, esNParam = 0, esNParam2 = 0, esNParam3 = 0, esUseCalcJac = 0;
  // event-sensitivity shape (see OdeSwapEsBatch); esActive == 0 for a model
  // with no jump sensitivities, e.g. rxPred
  int esActive = 0;   // does this model carry event ("jump") sensitivities?
  // adjoint layout (nmAdjLayout) of an adjoint-expanded model
  bool hasAdj = false;
  int adjLay[ODESWAP_ADJ_LAY_N];
  bool loaded = false;
  // Subject-level values (rxode2#1726): rxModelVars(obj)$flags["subjConst"],
  // the doubles this model keeps per thread (0 = none, or an older rxode2),
  // its enable function, and its own per-thread blocks.  The pool's models
  // differ in what they cache, so each has its own block; odeSwapSolveInd()
  // points the individual at it for the solve.
  int scN = 0;
#ifdef RXODE2_SUBJCONST_API
  rxSubjConstEnableFn_t scEnable = NULL;
#endif
  int scGen = -1;       // the rxode2 solve it was enabled and sized for
  bool scOwn = false;   // whether it keeps its own block in that solve
  std::string scMv;     // its model_vars name, to compare with the solved model's
  int scCores = 0;
  std::vector<double> scD;
  std::vector<int> scI;
  // odeSwapPeerOk()'s last answer and the installed model/width it was for
  int peerAns = -1;
  std::string peerMod;
  int peerNeq = -1;
};

static OdeModelReg _odeReg[odeSlotN];

#ifdef RXODE2_SUBJCONST_API
// rxode2 runs the SOLVED model's calc_lhs on every record of a pooled solve
// (updateSolve), on whatever block the individual points to.  Newer rxode2
// stamps every block with the model that filled it, so a model that finds
// another's block neither reads nor refills it and every pool model keeps its
// own.  Older rxode2 does not: a model other than the solved one then keeps its
// own block only while the solved model keeps none.
static inline bool odeSwapScOwn(const OdeModelReg &m, rx_solve *rx) {
#ifdef RXODE2_SUBJCONST_TAG
  (void)m; (void)rx;
  return true;
#else
  if (rx == NULL || rx->nSubjConst <= 0) return true;
  return rx->op != NULL && m.scMv == rx->op->modNamePtr;
#endif
}
#endif
// the solve each slot is enabled for, read without the lock on every solve
static std::atomic<int> _odeScGen[odeSlotN];
static std::mutex _odeScMutex;
static OdePoolPlan _odePlan;
static bool _odePlanStale = true;

// One preserved VECSXP holding each registered model, so the compiled rxode2
// objects cannot be collected while their entry points are live.  Mirrors
// storeCovSolveArgs_/releaseCovSolveArgs_ in inner.cpp.
static SEXP _odeModels = R_NilValue;
// per-slot rxModelVars(obj)$trans, preserved with the model (see esDims)
static SEXP _odeTrans = R_NilValue;
// per-slot rxModelVars(obj), for rxode2's rxPeerSolvable() (odeSwapPeerOk)
static SEXP _odeMv = R_NilValue;
// how the batches installed a shape: from the registry (C) or through R
static long _odeEsInstallC = 0, _odeEsInstallR = 0;

// a preserved per-slot list, made on first use
static void odeSwapSlotListInit(SEXP *lst) {
  if (*lst != R_NilValue) return;
  SEXP v = PROTECT(Rf_allocVector(VECSXP, odeSlotN));
  R_PreserveObject(v);
  UNPROTECT(1);
  *lst = v;
}

static void odeSwapModelsInit() {
  odeSwapSlotListInit(&_odeModels);
  odeSwapSlotListInit(&_odeTrans);
  odeSwapSlotListInit(&_odeMv);
}

static void odeSwapSlotListFree(SEXP *lst) {
  if (*lst == R_NilValue) return;
  R_ReleaseObject(*lst);
  *lst = R_NilValue;
}

static inline bool odeSlotOk(int slot) { return slot >= 0 && slot < odeSlotN; }

// does the model text READ the name: use it as a whole identifier (not as a part of a longer one) other than as the
// target of an assignment (`ke0=2000;` makes the parameter slot of ke0 dead: the model never reads what the vector
// holds)? is txt[at, e) a whole identifier (not part of a longer one)?
static bool odeSwapWholeIdent(const std::string &txt, size_t at, size_t e) {
  const std::string idc = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.";
  const bool lo = at == 0 || idc.find(txt[at - 1]) == std::string::npos;
  const bool hi = e >= txt.size() || idc.find(txt[e]) == std::string::npos;
  return lo && hi;
}

// is txt[at, e) the target of an assignment: first on its statement, then `=` (not `==`)?
static bool odeSwapAssignTarget(const std::string &txt, size_t at, size_t e) {
  size_t b = at;
  while (b > 0 && (txt[b - 1] == ' ' || txt[b - 1] == '\t')) --b;
  const bool first = b == 0 || txt[b - 1] == '\n' || txt[b - 1] == ';';
  size_t f = e;
  while (f < txt.size() && (txt[f] == ' ' || txt[f] == '\t')) ++f;
  const bool assign = f < txt.size() && txt[f] == '=' && !(f + 1 < txt.size() && txt[f + 1] == '=');
  return first && assign;
}

static bool odeSwapTextReads(const std::string &txt, const std::string &nm) {
  if (nm.empty()) return false;
  for (size_t at = txt.find(nm); at != std::string::npos; at = txt.find(nm, at + 1)) {
    const size_t e = at + nm.size();
    if (odeSwapWholeIdent(txt, at, e) && !odeSwapAssignTarget(txt, at, e)) return true;
  }
  return false;
}

//[[Rcpp::export]]
bool nmTextReads(std::string txt, std::string nm) { return odeSwapTextReads(txt, nm); }

// the number of tangent states rx_as_* of the model
static int odeSwapCountTan(const List &mv) {
  int nTan = 0;
  CharacterVector st = as<CharacterVector>(mv["state"]);
  for (int i = 0; i < st.size(); ++i)
    if (std::strncmp(CHAR(STRING_ELT(st, i)), "rx_as_", 6) == 0) nTan++;
  return nTan;
}
// which of the model's parameters its text reads (a constant folded to a literal is declared but read by nothing)
static void odeSwapReadPars(OdeModelReg &m, const List &mv) {
  m.nPriv = 0;
  while (m.nPriv < m.npars && m.parNames[(size_t)(m.npars - 1 - m.nPriv)].compare(0, 6, "rx_lw_") == 0) m.nPriv++;
  m.parRead.assign(m.parNames.size(), 1);
  if (mv.containsElementNamed("model")) {
    CharacterVector mdl = as<CharacterVector>(mv["model"]);
    CharacterVector mn = mdl.names();
    for (int k = 0; k < mdl.size() && !mn.isNULL(); ++k) {
      if (as<std::string>(mn[k]) != "normModel") continue;
      const std::string txt = as<std::string>(mdl[k]);
      for (size_t i = 0; i < m.parNames.size(); ++i) m.parRead[i] = odeSwapTextReads(txt, m.parNames[i]) ? 1 : 0;
    }
  }
}

// 1: the model carries event ("jump") sensitivities; 2: an eventSens = "fd" model, whose sensitivities rxode2 still
// resets at replace / multiply / turn-off records; 0: neither
static int odeSwapEsActive(SEXP obj) {
  int active = 0;
  try {
    RObject _o(obj);
    SEXP _v = R_NilValue;
    if (_o.hasAttribute("eventSensInfo")) {
      _v = _o.attr("eventSensInfo");
    } else if (TYPEOF(obj) == ENVSXP &&
               R_existsVarInFrame(obj, Rf_install("eventSensInfo"))) {
      // check the binding first: Rf_eval on a missing symbol raises an R error,
      // i.e. a longjmp past C++ destructors that try/catch cannot catch
      _v = Rf_eval(Rf_install("eventSensInfo"), obj);
    }
    if (!Rf_isNull(_v) && TYPEOF(_v) == VECSXP) {
      List _e(_v);
      bool _fd = _e.containsElementNamed("mode") &&
        as<std::string>(_e["mode"]) == "fd";
      if (!_fd && _e.containsElementNamed("map")) active = 1;
    }
    // an eventSens = "fd" model: rxode2 still resets its sensitivities at replace / multiply / turn-off records
    if (active == 0 && TYPEOF(obj) == ENVSXP && R_existsVarInFrame(obj, Rf_install("eventSensReset")) &&
        !Rf_isNull(Rf_eval(Rf_install("eventSensReset"), obj))) {
      active = 2;
    }
  } catch (...) {
    active = 0;
  }
  return active;
}

bool odeSwapDeclare(int slot, const char *name, SEXP obj) {
  if (!odeSlotOk(slot)) return false;
  odeSwapClear(slot);
  if (Rf_isNull(obj) || !rxode2::rxIs(RObject(obj), "rxode2")) return false;
  // Metadata only -- no rxDynLoad, no rxUpdateFuns.  See odeSwap.h.
  List mv = rxode2::rxModelVars_(RObject(obj));
  CharacterVector lhs = as<CharacterVector>(mv["lhs"]);
  OdeModelReg &m = _odeReg[slot];
  m.fns = NULL;
  m.name = name;
  // Matches rxode2's op->neq, which counts "state" only -- NOT stateExtra
  // (measured: state=8, stateExtra=1, op->neq=8).  Adding stateExtra pushes neq
  // above op->neq, and rxEffNeq() then ignores the override entirely, silently
  // disabling every compaction.
  m.neq = as<CharacterVector>(mv["state"]).size();
  m.nlhs = lhs.size();
  m.npars = as<CharacterVector>(mv["params"]).size();
  m.lhsNames.resize((size_t)lhs.size());
  for (int i = 0; i < lhs.size(); ++i) m.lhsNames[(size_t)i] = as<std::string>(lhs[i]);
  // CMT rebasing inputs (see the struct comment and odeSwapCmtRebase)
  m.nSens = mv.containsElementNamed("sens") ?
    as<CharacterVector>(mv["sens"]).size() : 0;
  // the adjoint model's tangent states (rx_as_*) are base states for rxode2 (nSens stays 0, the
  // endpoint compartments are numbered against that) but not physical compartments
  m.nTan = odeSwapCountTan(mv);
  // linCmtB() Jacobian-cache flag (see the struct comment).  named lookup
  // ("ndiff", not a positional RxMvFlag_ndiff index) so this tracks whatever
  // rxode2 calls the element; absent entirely on an older rxode2 or a model
  // with no linCmtB() calls, in which case odeSwapSolveInd() leaves rx->ndiff
  // untouched for this slot rather than stomping it to 0.
  m.ndiff = 0;
  m.ndiffSet = false;
  m.ncmt = 0;
  m.doseHist = 0;
  m.linCarry = 0;
  if (mv.containsElementNamed("flags")) {
    IntegerVector _flags = as<IntegerVector>(mv["flags"]);
    CharacterVector _fn = _flags.names();
    if (!_fn.isNULL()) {
      for (int i = 0; i < _fn.size(); ++i) {
        std::string _f = as<std::string>(_fn[i]);
        if (_f == "ndiff") {
          m.ndiff = _flags[i];
          m.ndiffSet = true;
        } else if (_f == "subjConst") {
          m.scN = _flags[i];
        } else if (_f == "ncmt") {
          m.ncmt = _flags[i];
        } else if (_f == "doseHist") {
          m.doseHist = _flags[i];
        } else if (_f == "linCmtCarry") {
          m.linCarry = _flags[i];
        }
      }
    }
  }
  m.npars = 0;
  m.parNames.clear();
  if (mv.containsElementNamed("params")) {
    CharacterVector pars = as<CharacterVector>(mv["params"]);
    m.npars = pars.size();
    m.parNames.resize((size_t)pars.size());
    for (int i = 0; i < pars.size(); ++i) {
      m.parNames[(size_t)i] = as<std::string>(pars[i]);
    }
  }
  odeSwapReadPars(m, mv);
  // Record only WHETHER this model carries event ("jump") sensitivities.  The
  // shape itself is installed through rxode2's R entry point, which derives the
  // dims from the model, so the registry does not need to duplicate them --
  // and must not try: eventSensInfo$map's fields are not all integer
  // (map2$q is character), so parsing them here throws.
  m.esActive = odeSwapEsActive(obj);
  m.esDims = false;
  m.loaded = true;
  odeSwapModelsInit();
  SET_VECTOR_ELT(_odeModels, slot, obj);
  SET_VECTOR_ELT(_odeTrans, slot, mv.containsElementNamed("trans") ? as<SEXP>(mv["trans"]) : R_NilValue);
  SET_VECTOR_ELT(_odeMv, slot, as<SEXP>(mv));
  _odePlanStale = true;
  return true;
}

static std::string odeSwapCanonPar(const std::string &s);
// The inner-family models (inner, pred, innerHess2) are solved through the POOL's parameter vector, which is laid out
// for the pool model.  When another model (the adjoint outer model, say) is the widest and so sizes the pool, those
// models read their parameters by position from a vector laid out in ITS order: finite, wrong values (a t endpoint's
// nu, DV and CMT read from the wrong slots gave an objective shifted by a constant per observation).  Nothing else
// checks that, so a fit whose pool is sized by another model must have these layouts match it, name for name (as a
// prefix), or it stops here. "" when a model that reads `mine` (position i of its parameter vector) can be solved from
// a vector laid out as `pool`; else what is wrong: a parameter the text reads at another position, or one the text
// reads that the pool does not have
static std::string odeSwapPoolLayoutProblem(const std::vector<std::string> &mine, const std::vector<char> &reads,
                                            const std::vector<std::string> &pool) {
  for (size_t i = 0; i < mine.size(); ++i) {
    bool found = false;
    for (size_t j = 0; j < pool.size(); ++j) {
      if (odeSwapCanonPar(mine[i]) != odeSwapCanonPar(pool[j])) continue;
      found = true;
      if (i != j && (i >= reads.size() || reads[i]))
        return "'" + mine[i] + "' sits at another position of the pool's vector: its value would be read from the "
               "wrong place";
      break;
    }
    if (!found && (i >= reads.size() || reads[i]))
      return "'" + mine[i] + "' is not a parameter of the pool model: its value would be read past (or from a "
             "neighbour in) the subject's slice";
  }
  return "";
}

//[[Rcpp::export]]
std::string nmPoolLayoutProblem(CharacterVector mine, LogicalVector reads, CharacterVector pool) {
  std::vector<std::string> a(mine.begin(), mine.end()), c(pool.begin(), pool.end());
  std::vector<char> r((size_t)reads.size());
  for (int i = 0; i < reads.size(); ++i) r[(size_t)i] = reads[i] ? 1 : 0;
  return odeSwapPoolLayoutProblem(a, r, c);
}

static void odeSwapCheckInnerFamilyLayouts() {
  const OdePoolPlan &p = odeSwapPlan();
  if (p.poolSlot < 0) return;
  static const int fam[] = {odeSlotInner, odeSlotPred, odeSlotHess2};
  for (size_t k = 0; k < sizeof(fam) / sizeof(fam[0]); ++k) {
    const int s = fam[k];
    if (s == p.poolSlot || !_odeReg[s].loaded) continue;
    // a parameter at ANOTHER position of the pool model is read from the wrong place; one the pool model does not have
    // at all is read past (or from a neighbour's place in) the subject's slice when the model's text reads it.  A name
    // that is only DECLARED (a constant folded to a literal in the compiled text) is read by nothing.
    const std::string bad =
      odeSwapPoolLayoutProblem(_odeReg[s].parNames, _odeReg[s].parRead, _odeReg[p.poolSlot].parNames);
    if (bad.empty()) continue;
    std::string a, b;
    for (size_t i = 0; i < _odeReg[s].parNames.size(); ++i) a += (i ? ", " : "") + _odeReg[s].parNames[i];
    for (size_t i = 0; i < _odeReg[p.poolSlot].parNames.size(); ++i)
      b += (i ? ", " : "") + _odeReg[p.poolSlot].parNames[i];
    Rcpp::stop("the solve pool is sized by the model in slot %d whose parameters are (%s), but the model in slot %d "
               "reads "
               "them in the order (%s): %s (a wrong objective); this fit stops",
               p.poolSlot, b.c_str(), s, a.c_str(), bad.c_str());
  }
}

#ifdef RXODE2_PEER_SOLVE_SLOT
// the model's own function table, by name from its compiled library (trans[14..18]: F, LAG, RATE,
// DUR, mtime), the way rxode2 resolves the installed model's
static void odeSwapRegisterPeer(OdeModelReg &r, SEXP tr, rxSolveF *fns) {
  std::memset(&r.peer, 0, sizeof(r.peer));
  const char *lib = CHAR(STRING_ELT(tr, 0));
  r.peer.fns.f = (t_F) R_GetCCallable(lib, CHAR(STRING_ELT(tr, 14)));
  r.peer.fns.lag = (t_LAG) R_GetCCallable(lib, CHAR(STRING_ELT(tr, 15)));
  r.peer.fns.rate = (t_RATE) R_GetCCallable(lib, CHAR(STRING_ELT(tr, 16)));
  // the records of the other models' sensitivity states (a table another model built) are not read by this one's rate()
  r.peer.cmtOwn = r.neq - r.nSens > 0 ? r.neq - r.nSens : 0;
  r.peer.fns.dur = (t_DUR) R_GetCCallable(lib, CHAR(STRING_ELT(tr, 17)));
  r.peer.fns.mtime = (t_calc_mtime) R_GetCCallable(lib, CHAR(STRING_ELT(tr, 18)));
  r.peer.calc_lhs = fns->calc_lhs;
  r.peer.nlhs = r.nlhs;
  r.peerOk = ind_solve_peer != NULL && r.peer.fns.f != NULL && r.peer.fns.lag != NULL &&
    r.peer.fns.dur != NULL && r.peer.calc_lhs != NULL;
}

// its own splitBolus() targets (the tangent compartments of an adjoint model): a steady-state dose finds its tangent
// doses by them
static void odeSwapRegisterPeerSplit(OdeModelReg &r, const List &mv) {
  r.splitBolus.clear();
  if (mv.containsElementNamed("splitBolus")) {
    IntegerVector sb = as<IntegerVector>(mv["splitBolus"]);
    r.splitBolus.assign(sb.begin(), sb.end());
  }
  r.peer.splitBolus = r.splitBolus.empty() ? NULL : r.splitBolus.data();
  r.peer.splitBolusN = (int)r.splitBolus.size();
}

#ifdef NLMIXR2EST_PEER_STATE
// the model's states by name: liblsoda's chord matrix of a peer is built from its own layout.  Without them the peer
// that is the installed model solves with that layout and another one with the dense matrix, so the same model gave
// different step sequences (objective differences at the solver tolerance) depending on which model sized the pool.
static void odeSwapRegisterPeerState(OdeModelReg &r, const List &mv) {
  CharacterVector st = as<CharacterVector>(mv["state"]);
  r.stateNames.resize((size_t)st.size());
  r.statePtrs.resize((size_t)st.size());
  for (int i = 0; i < st.size(); ++i) r.stateNames[(size_t)i] = as<std::string>(st[i]);
  for (size_t i = 0; i < r.stateNames.size(); ++i) r.statePtrs[i] = r.stateNames[i].c_str();
  r.peer.state = r.statePtrs.empty() ? NULL : r.statePtrs.data();
  r.peer.nState = (int)r.statePtrs.size();
}
#endif
#endif

#ifdef RXODE2_SUBJCONST_API
// the enable function is looked up through R, so here (serial); later
// solves enable the model from plain C in odeSwapScAttach()
static void odeSwapRegisterSubjConst(OdeModelReg &r, SEXP trans) {
  if (r.scN <= 0 || rxSubjConstEnable == NULL) return;
  r.scEnable = rxSubjConstEnable(trans);
  r.scMv = Rf_length(trans) > 6 ? CHAR(STRING_ELT(trans, 6)) : "";
  if (r.scEnable != NULL && !odeSwapScOwn(r, getRxSolve_())) {
    r.scEnable(-1);
  }
}
#endif

bool odeSwapRegister(int slot, const char *name, SEXP obj, rxSolveF *fns) {
  if (fns == NULL) return false;
  if (!odeSwapDeclare(slot, name, obj)) return false;
  // Deliberately NO rxDynLoad here.  The code this replaced called only
  // rxUpdateFuns for each peer model, and adding a load broke the modeled-dosing
  // (f/lag) analytic gradient: rxDynLoad rebinds rxode2's event-sensitivity
  // globals, and the f/lag jump sensitivities ARE event sensitivities, so
  // re-loading a peer mid-setup corrupts them.  R hands these models in already
  // loaded (foceiSetup_ rxDynLoads the inner model itself); if one were not,
  // rxUpdateFuns would fail loudly rather than silently compute a wrong result.
  List mv = rxode2::rxModelVars_(RObject(obj));
  rxUpdateFuns(as<SEXP>(mv["trans"]), fns);
  _odeReg[slot].fns = fns;
#ifdef RXODE2_PEER_SOLVE_SLOT
  odeSwapRegisterPeer(_odeReg[slot], as<SEXP>(mv["trans"]), fns);
  odeSwapRegisterPeerSplit(_odeReg[slot], mv);
#ifdef NLMIXR2EST_PEER_STATE
  odeSwapRegisterPeerState(_odeReg[slot], mv);
#endif
#endif
  odeSwapCheckInnerFamilyLayouts();
  for (int i = 0; i < ODESWAP_ADJ_LAY_N; ++i) _odeReg[slot].adjLay[i] = -1;
  _odeReg[slot].hasAdj = nmAdjLayout != NULL && nmAdjLayout(mv, 0, _odeReg[slot].adjLay) == 0;
#ifdef RXODE2_SUBJCONST_API
  odeSwapRegisterSubjConst(_odeReg[slot], as<SEXP>(mv["trans"]));
#endif
  return true;
}

OdeSwapAdjScope::OdeSwapAdjScope(int slot, rx_solving_options *op, int method) : op_(op), on_(false) {
  if (!odeSlotOk(slot) || !_odeReg[slot].hasAdj || nmAdjLayoutSwap == NULL || op == NULL) return;
  for (int i = 0; i < ODESWAP_ADJ_LAY_N; ++i) lay_[i] = _odeReg[slot].adjLay[i];
  lay_[ODESWAP_ADJ_LAY_METHOD] = method != 0 ? method : op->stiff;   // the fit's method unless the engine has its own
  nmAdjLayoutSwap(op, lay_);
  on_ = true;
}
OdeSwapAdjScope::~OdeSwapAdjScope() {
  if (on_) nmAdjLayoutSwap(op_, lay_);
}

bool odeSwapHasEs(int slot) {
  return odeSlotOk(slot) && _odeReg[slot].loaded && _odeReg[slot].esActive != 0;
}

// Which ROLE's ES shape is installed (odeEsUnknown = we have not recorded one),
// and which SLOT installed it.  Both are needed and they are NOT interchangeable:
// the ROLE decides whether a solve may compact, while restoring has to re-install
// a concrete slot's model.  Conflating them installed slot 1 (pred) when restoring
// role 1 (inner).
static int _odeEsSlot = odeEsUnknown;
static int _odeEsSlotIdx = -1;

int odeSwapEsModelForSlot(int slot) {
  switch (slot) {
  case odeSlotPred:
  case odeSlotTable:     return odeEsPred;
  case odeSlotInner:     return odeEsInner;
  case odeSlotHess2:     return odeEsHess2;
  case odeSlotThetaSens:
  case odeSlotOuter:
  case odeSlotOuterNode:
  case odeSlotOuterCov:  return odeEsOuter;
  default:               return odeEsUnknown;
  }
}

// the second-order model's shape for the threads of a subject loop (nmHess2EsFork())
static std::vector<char> _odeEsThreadShape;
static thread_local bool _odeEsThreadOn = false;

int  odeSwapEsInstalledModel()          { return _odeEsThreadOn ? odeEsHess2 : _odeEsSlot; }

// focei.R installs the inner model's shape from R before the fit; the library it
// resolved can be reloaded when the fit loads its models (rxDynLoad), leaving that
// shape's function pointers stale.  Once the pool is built, reinstall the inner
// slot's shape through the registry (by name, on the loaded library) and record
// the slot, so a batch puts back this shape and not the stale one.
static bool odeSwapEsInstall(int slot);
void odeSwapEsRebindInner() {
  if (_odeEsSlot != odeEsInner || !odeSwapHasEs(odeSlotInner)) return;
  if (odeSwapEsInstall(odeSlotInner)) _odeEsSlotIdx = odeSlotInner;
}
void odeSwapEsNoteInstalled(int esModel) { _odeEsSlot = esModel; _odeEsSlotIdx = -1; }

// a reset-only layout (active 2) has no sensitivity parameters
static bool odeSwapEsHasDims(const OdeModelReg &m, int active) {
  return active != 0 && m.esNState > 0 && (m.esNParam > 0 || active == 2);
}

// Install a slot's ES shape.
//
// A slot's FIRST install goes through R (rxEventSensLoadModel(), which owns the
// derivation of the six shape dims from model$eventSensInfo); the dims it installed
// are read back with rxode2EventSensGetDims() and every batch after that installs
// them with a C call, rxode2EventSensLoadFull() on the model's `trans`.  No R runs
// at a swap, which is what lets a derivative pass -- the outer gradient, the outer
// Hessian's probes, the AGQ node solves -- run entirely in C++.
//
// This is not a cached shape BUFFER (those were tried and removed: a saved shape
// holds pointers into the model's shared library, and rxUnload() is driven from R
// without going through odeSwapClear(), so a buffer could outlive the library it
// points into).  rxode2EventSensLoadFull() re-resolves the model's functions from
// `trans` by name on every install, exactly as the R entry point does, so it is as
// safe as the R route and only skips the R call.  The R route stays for a model
// whose dims cannot be read back (older rxode2, or no `trans`).
//
// The RESTORE is on the C API too (rxode2 5.1.6, PR #1175): see OdeSwapEsBatch,
// which snapshots the live shape with rxode2EventSensShapeSave().
static bool odeSwapEsInstall(int slot) {
  if (!odeSlotOk(slot) || !_odeReg[slot].loaded) return false;
  SEXP _m = odeSwapModelSEXP(slot);
  if (_m == R_NilValue) return false;
  OdeModelReg &m = _odeReg[slot];
  SEXP _t = _odeTrans == R_NilValue ? R_NilValue : VECTOR_ELT(_odeTrans, slot);
  if (m.esDims && _t != R_NilValue && rxode2EventSensLoadFull != NULL) {
    rxode2EventSensLoadFull(_t, m.esActive, m.esNState, m.esNParam, m.esNParam2, m.esNParam3, m.esUseCalcJac);
    _odeEsInstallC++;
    return true;
  }
  _odeEsInstallR++;
  try {
    Environment _rx = Environment::namespace_env("rxode2");
    Function _f = as<Function>(_rx["rxEventSensLoadModel"]);
    _f(RObject(_m));
  } catch (...) {
    // leave the shape as it was; the caller falls back rather than mis-solving
    return false;
  }
  // record what R installed so the next swap of this slot is the C call above
  if (!m.esDims && _t != R_NilValue && rxode2EventSensGetDims != NULL) {
    int active = 0;
    rxode2EventSensGetDims(&active, &m.esNState, &m.esNParam, &m.esNParam2, &m.esNParam3,
                           &m.esUseCalcJac);
    m.esDims = odeSwapEsHasDims(m, active);
  }
  return true;
}

static void odeSwapEsDeactivate() {
  rxode2EventSensDeactivate();
}

bool odeSwapEsSlotLive(int slot) { return slot >= 0 && slot == _odeEsSlotIdx; }

OdeSwapEsBatch::OdeSwapEsBatch(int slot)
  : prevSlot_(_odeEsSlot), prevSlotIdx_(_odeEsSlotIdx), armed_(false) {
  // Snapshot whatever shape is live, whoever installed it.  This is what lets the
  // destructor put back a shape the registry never saw -- focei.R's fit-wide
  // rxEventSensLoadModel(model$inner) -- without having to recognize it.
  int want = odeSwapEsModelForSlot(slot);
  // Compare the SLOT, not the role: thetaSens/outer/outerNode/outerCov all share the
  // odeEsOuter role but are DIFFERENT compiled models with different ES shapes, so a
  // role match would skip installing the one we are about to solve.
  if (slot == _odeEsSlotIdx) return;                       // already this model
  saveLive();                        // BEFORE anything is installed over it
  bool esOk = true;
  if (odeSwapHasEs(slot)) {
    esOk = odeSwapEsInstall(slot);
    // Record the role ONLY when the install actually happened.  Recording a role
    // we failed to install would tell OdeSwapScope it may compact against a shape
    // that is not there.
    if (!esOk) return;
  } else {
    // A model with no jump sensitivities must not be solved under another
    // model's shape either: the injection would fire with dims that belong to
    // a different model.  Deactivate for the batch.
    odeSwapEsDeactivate();
  }
  _odeEsSlot = want;
  _odeEsSlotIdx = slot;
  armed_ = true;
}

// Capture the live shape into prevShape_ (called before anything is installed).
bool OdeSwapEsBatch::saveLive() {
  int sz = rxode2EventSensShapeSize();
  if (sz <= 0) return false;
  prevShape_.resize((size_t)sz);
  if (!rxode2EventSensShapeSave(prevShape_.data(), sz)) { prevShape_.clear(); return false; }
  return true;
}

OdeSwapEsBatch::~OdeSwapEsBatch() {
  if (!armed_) return;
  // Restore the exact shape that was live on entry.  The snapshot covers the case
  // the old code had to special-case -- a shape installed OUTSIDE the registry, by
  // focei.R's fit-wide rxEventSensLoadModel(model$inner) -- because it puts back
  // what was there rather than reconstructing who put it there.  Leaving the
  // batch's shape live would mis-specify every inner solve after the first
  // gradient call of an iterating fit.
  // A shape the registry installed is put back by reinstalling its slot, which
  // re-resolves the model's functions by name: a model's library can be reloaded
  // while the batch runs, and a snapshot would put back its old addresses.
  bool restored = (prevSlotIdx_ >= 0 && odeSwapHasEs(prevSlotIdx_) &&
                   odeSwapEsInstall(prevSlotIdx_)) ||
    (!prevShape_.empty() &&
     rxode2EventSensShapeRestore(prevShape_.data(), (int)prevShape_.size()));
  if (!restored) {
    // saveLive() is unconditional and rxode2 only rejects a buffer it did not write,
    // so this does not happen; deactivate rather than leave the batch's shape live.
    odeSwapEsDeactivate();
  }
  _odeEsSlot = prevSlot_;
  _odeEsSlotIdx = prevSlotIdx_;
}

#ifdef RXODE2_ES_THREAD_SHAPE
// Looked up on the main thread only, under R_ToplevelExec: for an rxode2 without the function R_GetCCallable() raises
// an R error rather than returning NULL (see solveWarnHelper.h), and the subject loops stay serial instead
static rxode2EventSensThreadShape_t _odeThreadShapeFn = NULL;
static bool _odeThreadShapeLooked = false;
static std::string _odeThreadShapeName("rxode2EventSensThreadShape");

static void odeSwapThreadShapeLookup(void *fn) {
  *static_cast<DL_FUNC*>(fn) = R_GetCCallable("rxode2", _odeThreadShapeName.c_str());
}

static bool odeSwapThreadShapeFound() {
  if (!_odeThreadShapeLooked) {
    DL_FUNC fn = NULL;
    if (R_ToplevelExec(odeSwapThreadShapeLookup, &fn)) {
      _odeThreadShapeFn = reinterpret_cast<rxode2EventSensThreadShape_t>(fn);
    }
    _odeThreadShapeLooked = true;
  }
  return _odeThreadShapeFn != NULL;
}
#endif

// Can the subject loops give each thread its own shape?  For the tests: a name looks that function up instead, which
// stands for an rxode2 without it.
extern "C" SEXP _nlmixr2est_esThreadShape(SEXP name) {
#ifdef RXODE2_ES_THREAD_SHAPE
  if (!Rf_isNull(name)) {
    _odeThreadShapeName = CHAR(STRING_ELT(name, 0));
    _odeThreadShapeFn = NULL;
    _odeThreadShapeLooked = false;
    _odeEsThreadShape.clear();
  }
  return Rf_ScalarLogical(odeSwapThreadShapeFound());
#else
  return Rf_ScalarLogical(FALSE);
#endif
}

bool nmHess2EsFork() {
#ifdef RXODE2_ES_THREAD_SHAPE
  // the outer loop took the snapshot before it forked; without one, stay serial
  if (omp_in_parallel()) return !_odeEsThreadShape.empty();
  if (!odeSwapThreadShapeFound()) return false;
  // install, copy and put back: the models' libraries may have been reloaded since the last loop
  OdeSwapEsBatch batch(odeSlotHess2);
  if (!odeSwapEsSlotLive(odeSlotHess2)) return false;
  _odeEsThreadShape.resize((size_t)rxode2EventSensShapeSize());
  if (rxode2EventSensShapeSave(_odeEsThreadShape.data(), (int)_odeEsThreadShape.size()) != 0) return true;
  _odeEsThreadShape.clear();   // no snapshot: a nested loop must not take this one for one
  return false;
#else
  return false;
#endif
}

OdeSwapEsThread::OdeSwapEsThread() {
#ifdef RXODE2_ES_THREAD_SHAPE
  _odeEsThreadOn = !_odeEsThreadShape.empty() &&
    _odeThreadShapeFn(_odeEsThreadShape.data(), (int)_odeEsThreadShape.size()) != 0;
#endif
}

// this thread solves under the installed shape again
static void odeSwapEsThreadOff() {
#ifdef RXODE2_ES_THREAD_SHAPE
  if (_odeEsThreadOn) _odeThreadShapeFn(NULL, 0);
#endif
  _odeEsThreadOn = false;
}

OdeSwapEsThread::~OdeSwapEsThread() { odeSwapEsThreadOff(); }

void odeSwapClear(int slot) {
  if (!odeSlotOk(slot)) return;
  OdeModelReg &m = _odeReg[slot];
  if (m.fns != NULL) rxClearFuns(m.fns);
  m.fns = NULL; m.name = NULL; m.neq = 0; m.nlhs = 0; m.loaded = false;
  m.peerOk = false;
#ifdef RXODE2_PEER_SOLVE_SLOT
  std::memset(&m.peer, 0, sizeof(m.peer));
  m.splitBolus.clear();
#endif
  m.nSens = 0; m.npars = 0; m.nPriv = 0; m.ndiff = 0; m.ndiffSet = false;
  m.esDims = false; m.esNState = m.esNParam = m.esNParam2 = m.esNParam3 = m.esUseCalcJac = 0;
  m.scN = 0; m.scGen = -1; m.scCores = 0; m.scOwn = false; m.scMv.clear();
#ifdef RXODE2_SUBJCONST_API
  m.scEnable = NULL;
#endif
  m.scD.clear(); m.scI.clear();
  m.peerAns = -1; m.peerMod.clear(); m.peerNeq = -1;
  _odeScGen[slot].store(-1);
  m.lhsNames.clear();
  m.parNames.clear();
  // the adjoint layout and the model facts of an earlier fit do not stay with a cleared slot
  m.parRead.clear(); m.nTan = 0; m.hasAdj = false;
#ifdef NLMIXR2EST_PEER_STATE
  m.stateNames.clear(); m.statePtrs.clear();
#endif
  for (int i = 0; i < ODESWAP_ADJ_LAY_N; ++i) m.adjLay[i] = -1;
  if (_odeModels != R_NilValue) SET_VECTOR_ELT(_odeModels, slot, R_NilValue);
  if (_odeTrans != R_NilValue) SET_VECTOR_ELT(_odeTrans, slot, R_NilValue);
  if (_odeMv != R_NilValue) SET_VECTOR_ELT(_odeMv, slot, R_NilValue);
  _odePlanStale = true;
}

void odeSwapClearAll() {
  odeSwapEsThreadOff();      // (an R error on the main thread skips ~OdeSwapEsThread(); the other threads run theirs)
  _odeEsThreadShape.clear(); // no shape of an earlier fit
  for (int s = 0; s < odeSlotN; ++s) odeSwapClear(s);
  odeSwapSlotListFree(&_odeModels);
  odeSwapSlotListFree(&_odeTrans);
  odeSwapSlotListFree(&_odeMv);
  _odePlan = OdePoolPlan();
  _odePlanStale = true;
}

bool odeSwapLoaded(int slot) { return odeSlotOk(slot) && _odeReg[slot].loaded; }
int  odeSwapNSens(int slot)  { return odeSwapLoaded(slot) ? _odeReg[slot].nSens : 0; }

// rxode2lincmt's per-thread switch for the second-order steps (NULL with an
// rxode2lincmt that does not have it): set per solve to whether the solving
// slot's own model reads the second-order values, so the inner model solved
// while the second-order bit is shared does not pay for steps it never reads.
typedef void (*t_lcSetHessThread)(int);
static t_lcSetHessThread _lcSetHessThread = NULL;
extern "C" SEXP _nlmixr2est_lcHessThreadInit(SEXP on) {
  _lcSetHessThread = NULL;
  if (Rf_asLogical(on) == TRUE) {
    _lcSetHessThread = reinterpret_cast<t_lcSetHessThread>(
      R_GetCCallable("rxode2lincmt", "linCmtSetHessThread"));
  }
  return R_NilValue;
}

// Does this loaded slot's own model read linCmt()'s second-order values?
bool odeSwapSlotNdiffHess(int slot) {
  return odeSwapLoaded(slot) && _odeReg[slot].ndiffSet && (_odeReg[slot].ndiff & 128) != 0;
}

// Does this loaded slot's own model use linCmt()?
bool odeSwapSlotLinCmt(int slot) {
  return odeSwapLoaded(slot) && _odeReg[slot].ncmt > 0;
}

// The linCmt() second-order bit (rxode2lincmt's diffHess) if any loaded slot
// declares it, else 0 (see odeSwapSolveInd).
int odeSwapNdiffHess() {
  for (int s = 0; s < odeSlotN; ++s) {
    if (odeSwapSlotNdiffHess(s)) return 128;
  }
  return 0;
}

// True if ANY registered slot declared an ndiff (i.e. this fit has a linCmt()
// peer whose cached Jacobian depends on rx->ndiff).  Used to gate the extra
// cost of imp.cpp's impGetHessian() critical section (see below) so it is
// zero for the vast majority of models, which never register such a peer.
//
// The PRIMARY fix for the concurrent-solve race, though, lives in
// odeSwapSolveInd() itself: a slot whose own declared ndiff is 0 (e.g.
// odeSlotPred -- "rxPred implements no sensitivities") now skips the write
// entirely instead of stomping rx->ndiff with 0. That makes the CONFIRMED
// exposure -- a subject on the plain inner path (needs a nonzero ndiff)
// running concurrently, in the same omp loop, with a subject that fell back
// to doFD/pred (needs nothing) -- benign without any lock: only slots that
// actually need a derivative ever write here, and they all write their own
// fixed, slot-intrinsic value, so concurrent writers of the SAME slot agree.
// This is what makes impEStep's per-sample loop (imp.cpp) safe as-is; it was
// NOT additionally wrapped in a critical section, because doing so would
// serialize the E-step's actual ODE-solving work for exactly the model class
// (linCmt() + non-mu structural theta) combSens exists to speed up.
//
// impGetHessian()'s loop (imp.cpp) keeps its odeSwapAnyNdiffSet()-gated
// critical section anyway, as defense-in-depth: it is comparatively cheap
// (one Hessian per subject per EM iteration, not per sample), and covers a
// case the "skip zero writes" fix alone does not -- two DIFFERENT peers that
// both need a NONZERO but DIFFERING ndiff, running concurrently. That case
// is not the one this bug's own affected model class (linCmt() with a single
// non-mu structural theta; odeSlotPred is always 0 there) can trigger, and
// was not otherwise observed, but was not exhaustively ruled out either.
//
// KNOWN GAP: the other odeSwapSolveInd() call sites under a parallel region
// (the various omp loops in inner.cpp -- shi21ThetaGeneral, the M-step
// theta-sensitivity collection, nlm.cpp's thetaGrad path) were not audited
// for the two-different-nonzero-ndiff-peers pattern either. Most look safe
// by construction (a fixed slot per call, e.g. impThetaSensCollect's tsSlot
// does not vary within its own loop), but that was not proven exhaustively.
bool odeSwapAnyNdiffSet() {
  for (int s = 0; s < odeSlotN; ++s) {
    if (_odeReg[s].loaded && _odeReg[s].ndiffSet) return true;
  }
  return false;
}

// rxode2 bakes `- nSens` into each model's own _CMT macro, but the translated event table belongs to whichever model
// sized the pool, so a peer would de-normalize by the wrong offset.
// Re-base the endpoint rows of one subject's CMT covariate column.  See odeSwap.h.
//
// Goes through rxode2's accessor pair getIndCmt()/setIndCmt() (function-pointer
// table), so nothing here is ABI-linked to op->cmtCov / ind->cov_ptr any more --
// setIndCmt() landed in rxode2 5.1.6 (PR #1175) as the writer this needed.  Both
// no-op for a model with no CMT covariate and for an individual with no covariate
// array, so the callers need no separate guard for those.
//
// NA rows: getIndCmt() reports a missing CMT as 1 -- it cannot distinguish NA from
// compartment 1 -- but 1 is a physical compartment for any real model, so the
// base-state test below keeps those rows exactly as reading the raw NA did.
// That reasoning needs nPhys >= 1, which the constructor now requires.
//
// Only this subject's rows are touched, so it stays safe inside the per-subject
// parallel regions.  Sign handling mirrors the _CMT macro: a negative CMT offsets
// the other way.
void OdeSwapCmtScope::shift() {
  if (_op == NULL || _ind == NULL) return;
  int n = getIndNallTimes(_ind);
  if (n <= 0) return;
  _saved.clear();
  for (int kk = 0; kk < n; ++kk) {
    int v = getIndCmt(_op, _ind, kk);
    // A missing CMT reads as NA_INTEGER (rxode2 >= 5.1.6).  It MUST be skipped: it is
    // INT_MIN, so the arithmetic below would otherwise treat it as a real compartment.
    if (v == NA_INTEGER) continue;
    // Read the raw value the way the _CMT macro of the model whose basis it is in does (the pool's, or an enclosing
    // scope's: up to its base states it is the compartment itself, above them the compartment plus its sensitivity
    // states), then write it the way this model's macro expects it.  The two bases differ: a model with extra base
    // states (the sweep Hessian's rx_sg_* states) numbers the endpoints right after them, so a count of the
    // sensitivity states alone would leave an endpoint a plain 3 or 4 that a sensitivity model reads as a compartment
    // below zero (its endpoint rows then contribute nothing).
    const int a = v < 0 ? -v : v;
    const int lg = (a <= _fromBase) ? a : a - _fromSens;
    int out = (lg <= _slotBase) ? lg : lg + _slotSens;
    if (v < 0) out = -out;
    if (out == v) continue;
    _saved.push_back(std::make_pair(kk, v));      // remember the value in the basis it came from
    setIndCmt(_op, _ind, kk, out);
  }
}

// Put back exactly what shift() overwrote.
//
// Restoring the SAVED value rather than shifting again is what makes this exact.  Two
// ways a recomputed reverse goes wrong:
//   * re-testing the SHIFTED value against the base states: a CMT of the other basis just above them can land at or
//     below them, so the reverse pass would take it as physical and leave it in the peer's basis for later readers;
//   * re-deriving the direction from the shifted value: a positive CMT that shifts below
//     zero would take the negative branch and move further away instead of back.
// Neither can arise when the original value is simply written back.
void OdeSwapCmtScope::unshift() {
  if (_op == NULL || _ind == NULL) return;
  for (size_t i = 0; i < _saved.size(); ++i) {
    setIndCmt(_op, _ind, _saved[i].first, _saved[i].second);
  }
  _saved.clear();
}

// The subject whose CMT column this thread has rebased, and for which slot.  A solve's output function and the
// seed callback inside it both ask for the same basis: the inner scope finds the column already there.
static thread_local const rx_solving_options_ind *_cmtScopeInd = NULL;
static thread_local int _cmtScopeSlot = -1;

bool odeSwapCmtRebased(int slot) {
  const OdePoolPlan &p = odeSwapPlan();
  if (p.poolSlot < 0 || p.poolSlot == slot || !odeSwapLoaded(p.poolSlot) || !odeSwapLoaded(slot)) return false;
  return _odeReg[p.poolSlot].nSens != _odeReg[slot].nSens || _odeReg[p.poolSlot].neq != _odeReg[slot].neq;
}

OdeSwapCmtScope::OdeSwapCmtScope(int slot, rx_solving_options *op,
                                 rx_solving_options_ind *ind) {
  if (op == NULL || ind == NULL || !odeSwapLoaded(slot)) return;   // no cmtCov -> accessors no-op
  if (_cmtScopeInd == ind && _cmtScopeSlot == slot) return;   // already in this model's basis (nested scope)
  const OdePoolPlan &p = odeSwapPlan();
  if (p.poolSlot < 0 || !odeSwapLoaded(p.poolSlot)) return;
  // the basis the column is in now: an enclosing scope's model, otherwise the pool's
  const int from = _cmtScopeInd == ind ? _cmtScopeSlot : p.poolSlot;
  if (from == slot) return;
  const OdeModelReg &fm = _odeReg[from], &sm = _odeReg[slot];
  // the same sensitivity count and the same base states: the two models read a row alike
  if (fm.nSens == sm.nSens && fm.neq == sm.neq) return;
  // physical compartments = states that are not sensitivities; identical for every
  // peer (they share one user model), so the pool's own counts define it
  int nPhys = odeSwapNeq(p.poolSlot) - odeSwapNSens(p.poolSlot) - _odeReg[p.poolSlot].nTan;
  // >= 1, not >= 0: shift() relies on compartment 1 being physical so that an NA
  // CMT (which getIndCmt reports as 1) is skipped rather than shifted.
  if (nPhys < 1) return;
  _op = op; _ind = ind; _on = true;
  _fromBase = fm.neq - fm.nSens; _fromSens = fm.nSens;
  _slotBase = sm.neq - sm.nSens; _slotSens = sm.nSens;
  shift();                        // current basis -> this peer's basis
  _prevInd = _cmtScopeInd; _prevSlot = _cmtScopeSlot;
  _cmtScopeInd = ind; _cmtScopeSlot = slot;
}

OdeSwapCmtScope::~OdeSwapCmtScope() {
  if (!_on) return;
  unshift();                      // back to the basis it came from for the next reader
  _cmtScopeInd = _prevInd; _cmtScopeSlot = _prevSlot;
  _on = false;
}

int  odeSwapNeq(int slot)    { return odeSwapLoaded(slot) ? _odeReg[slot].neq  : 0; }
int  odeSwapNlhs(int slot)   { return odeSwapLoaded(slot) ? _odeReg[slot].nlhs : 0; }
bool odeSwapLinCarry(int slot) { return odeSwapLoaded(slot) && _odeReg[slot].linCarry != 0; }
bool odeSwapDoseHist(int slot) { return !odeSwapLoaded(slot) || _odeReg[slot].doseHist != 0; }

// `THETA[k]`/`ETA[k]` and `THETA_k_`/`ETA_k_` name the SAME par_ptr position.  The
// inner/pred/hess2 models carry rxode2's bracketed spelling; the augmented models are
// generated with the underscore one because param() cannot declare a bracketed name.
// Canonicalize so the layout comparison below sees positions rather than spellings --
// measured: every peer of a fast=TRUE fit differs from the pool model in spelling only.
static std::string odeSwapCanonPar(const std::string &s) {
  static const char *pre[2] = {"THETA", "ETA"};
  for (int i = 0; i < 2; ++i) {
    std::string p(pre[i]);
    if (s.size() <= p.size() + 2 || s.compare(0, p.size(), p) != 0) continue;
    std::string rest = s.substr(p.size());
    char a = rest[0], b = rest[rest.size() - 1];
    if (!((a == '[' && b == ']') || (a == '_' && b == '_'))) continue;
    std::string num = rest.substr(1, rest.size() - 2);
    if (num.find_first_not_of("0123456789") != std::string::npos) continue;
    return p + ":" + num;
  }
  return s;
}

// Does `slot`'s parameter layout match the one par_ptr was filled with?
//
// par_ptr is a per-subject slice of one gpars block, stride rx->npars, laid out for
// the model rxSolve_ was given -- the POOL model.  A peer's calc_lhs indexes it with
// ITS own positions, so the peer is only readable when its parameters are the pool's,
// name for name, at the same indices.  A wider peer runs off its subject's slice into
// the next one (past the end entirely for the last subject); an equally wide peer with
// a different ORDER reads finite garbage, which counting cannot catch.
//
// The pool model's own slot always matches itself, so a plain single-model fit and
// every standalone solve answer true without comparing anything.
// Pure form, so the comparison is testable without a fit -- as odeSwapPlanFor is for
// the pool decision.  `m` is the peer's parameter names, `pool` the pool model's.
bool odeSwapParLayoutMatch(const std::vector<std::string> &m,
                           const std::vector<std::string> &pool) {
  // A peer that reads NO parameters cannot mis-read them, whatever the pool holds.
  if (m.empty()) return true;
  // ... but a peer that DOES read them and has nothing to be checked against is
  // unverifiable, and unverifiable must decline.  Answering "true" here would accept
  // exactly the case this exists to catch.
  if (pool.empty() || m.size() > pool.size()) return false;
  for (size_t i = 0; i < m.size(); ++i) {
    if (odeSwapCanonPar(m[i]) != odeSwapCanonPar(pool[i])) return false;
  }
  return true;
}

static bool odeSwapParLayoutOk(int slot, rx_solve *rx) {
  if (rx == NULL || !odeSwapLoaded(slot)) return false;
  const OdeModelReg &m = _odeReg[slot];
  if (m.npars - m.nPriv > getRxNpars(rx)) return false;
  const OdePoolPlan &p = odeSwapPlan();
  if (p.poolSlot < 0 || p.poolSlot == slot) return m.nPriv == 0 || m.npars <= getRxNpars(rx);
  if (m.nPriv == 0) return odeSwapParLayoutMatch(m.parNames, _odeReg[p.poolSlot].parNames);
  // the shared parameters are a prefix of the pool's layout; the private ones follow them in the subject's copy
  return odeSwapParLayoutMatch(std::vector<std::string>(m.parNames.begin(), m.parNames.end() - m.nPriv),
                               _odeReg[p.poolSlot].parNames);
}
int odeSwapNPrivPars(int slot) { return odeSwapLoaded(slot) ? _odeReg[slot].nPriv : 0; }
OdeSwapParScope::OdeSwapParScope(int slot, rx_solve *rx, rx_solving_options_ind *ind) {
  if (rx == NULL || ind == NULL || !odeSwapLoaded(slot) || _odeReg[slot].nPriv == 0) return;
  const OdeModelReg &m = _odeReg[slot];
  const int nShared = m.npars - m.nPriv;
  if (nShared > getRxNpars(rx)) return;
  // (at least the pool's width: rxode2 refreshes covariates in par_ptr at the pool's indices)
  buf_.assign((size_t)std::max(m.npars, getRxNpars(rx)), 0.0);
  std::copy(ind->par_ptr, ind->par_ptr + nShared, buf_.begin());
  ind_ = ind; saved_ = ind->par_ptr; nShared_ = nShared;
  ind->par_ptr = buf_.data();
}
OdeSwapParScope::~OdeSwapParScope() {
  if (ind_ == NULL) return;
  // what the solve wrote to the shared parameters (covariates of the last record) stays with the subject
  std::copy(buf_.begin(), buf_.begin() + nShared_, saved_);
  ind_->par_ptr = saved_;
}

SEXP odeSwapModelSEXP(int slot) {
  if (!odeSwapLoaded(slot) || _odeModels == R_NilValue) return R_NilValue;
  return VECTOR_ELT(_odeModels, slot);
}

SEXP odeSwapModelVarsSEXP(int slot) {
  if (!odeSwapLoaded(slot) || _odeMv == R_NilValue) return R_NilValue;
  return VECTOR_ELT(_odeMv, slot);
}

rxSolveF *odeSwapFns(int slot) {
  return odeSwapLoaded(slot) ? _odeReg[slot].fns : NULL;
}

#ifdef RXODE2_SUBJCONST_API
// Enable (or disable) the slot's model for solve generation gen and size its
// per-thread blocks; call under _odeScMutex.
static void odeSwapScEnableGen(OdeModelReg &m, rx_solve *rx, int gen) {
  // otherwise disabled: computes every line per call
  m.scOwn = odeSwapScOwn(m, rx);
  if (m.scOwn) {
    // the solve's threads, or more if nlmixr2est runs more on this solve
    // (impSetSolveCores, outerSolveFill)
    int cores = rx->op->cores > 0 ? rx->op->cores : 1;
#ifdef _OPENMP
    if (omp_get_max_threads() > cores) cores = omp_get_max_threads();
#endif
    m.scEnable(gen);
    m.scD.assign((size_t)m.scN * cores, 0.0);
    m.scI.assign((size_t)RX_SC_IHEAD * cores, 0);
    m.scCores = cores;
  } else {
    m.scEnable(-1); // registration enabled it for the current solve
    m.scCores = 0;
  }
  m.scGen = gen;
}

// rxode2's thread slot: set by nlmixr2est's own parallel regions
// (nmParallel.h); outside them, the OpenMP thread
static inline int odeSwapScThread() {
  int th = getRxThreadId();
#ifdef _OPENMP
  if (th < 0) th = omp_get_thread_num();
#else
  if (th < 0) th = 0;
#endif
  return th;
}
#endif

// Point the individual at this slot's own block of subject-level values; a
// subject initialization or rxSubjConstClear() invalidates every model's block
// for the individual (its epoch).  The first solve of a slot in
// an rxode2 solve enables the model for it and sizes the blocks (under a lock:
// these solves run in parallel regions).  Returns whether a block was set.
static bool odeSwapScAttach(int slot, rx_solve *rx, rx_solving_options_ind *ind) {
#ifndef RXODE2_SUBJCONST_API
  (void)slot; (void)rx; (void)ind;
  return false;
#else
  OdeModelReg &m = _odeReg[slot];
  if (m.scN <= 0 || m.scEnable == NULL || rxSetIndCache == NULL || ind == NULL) return false;
  int gen = rx->subjConstGen;
  if (_odeScGen[slot].load(std::memory_order_acquire) != gen) {
    std::lock_guard<std::mutex> _lk(_odeScMutex);
    if (m.scGen != gen) {
      odeSwapScEnableGen(m, rx, gen);
      _odeScGen[slot].store(gen, std::memory_order_release);
    }
  }
  if (!m.scOwn) return false;
  int th = odeSwapScThread();
  if (th < 0 || th >= m.scCores) return false;
  rxSetIndCache(ind, m.scD.data() + (size_t)m.scN * th, m.scN,
                m.scI.data() + (size_t)RX_SC_IHEAD * th);
  return true;
#endif
}

void odeSwapSolveInd(int slot, int rxId) {
  rxSolveF *f = odeSwapFns(slot);
  if (f == NULL || f->dydt == NULL) return;
  rx_solve *rxl = getRxSolve_();
  // rx->ndiff selects which structural-parameter derivative(s) linCmtB()
  // computes THIS call and, critically, whether it refreshes its cached
  // Jacobian (J/Jg) at all -- rx->ndiff==0 skips the refresh entirely
  // (linCmt.cpp's fHCalcJac fast path), leaving J/Jg holding whatever the
  // PREVIOUSLY-SOLVED registered slot last wrote.  rx->ndiff is a single
  // field on the shared rx_solve struct (set once, in rxSolve_(), from
  // whichever model was passed to it), not something the pool's neq/nlhs/
  // cmt-basis rebasing already restores per peer -- so a slot solved after
  // a peer with a DIFFERENT (or absent) ndiff need can silently read a
  // stale, iteration-old d(pred)/d(eta) here.  Restore this slot's own
  // declared value immediately before every solve; leave rx->ndiff alone
  // when this slot's flags never reported one (older rxode2, or a model
  // with no linCmtB() calls at all -- nothing here needs its Jacobian).
  //
  // Only write when THIS slot's own need is nonzero.  A slot whose declared
  // ndiff is 0 (e.g. odeSlotPred -- "rxPred implements no sensitivities")
  // never reads rx->ndiff itself, so skip the write rather than stomp
  // whatever a DIFFERENT, concurrently-solving peer that DOES need a
  // nonzero value (e.g. odeSlotInner, solved by another thread for another
  // subject in the same omp loop -- impGetHessian's and impEStep's
  // per-subject loops both mix odeSlotInner/odeSlotPred within one parallel
  // region via the per-subject doFD fallback) just set it to.  This is what
  // makes those loops safe without a lock in the common case: every slot
  // that actually writes here writes its own fixed, slot-intrinsic value,
  // so concurrent writers of the SAME slot agree, and a slot that needs
  // nothing never participates.  A genuine mix of two DIFFERENT nonzero-
  // ndiff peers running concurrently is not covered by this alone -- see
  // odeSwapAnyNdiffSet()'s KNOWN GAP note.
  // every pooled solve says whether it reads the second-order steps, a slot
  // that never writes ndiff (the pred model) included
  int hessBit = odeSwapNdiffHess();
  bool hessThreadSet = hessBit != 0 && _lcSetHessThread != NULL;
  if (hessThreadSet) {
    _lcSetHessThread(odeSwapSlotNdiffHess(slot) ? 1 : 0);
  }
  if (odeSwapLoaded(slot) && _odeReg[slot].ndiffSet && _odeReg[slot].ndiff != 0) {
    // linCmt()'s second-order bit (rxode2lincmt's diffHess, 128) is shared:
    // the exact inner Hessian's model (hess2) is solved for one subject while
    // the inner model is solved for another, and a writer without the bit
    // would switch the second-order steps off mid-solve for the other --
    // its Hessian history then skips records and reads wrong.  Every writer
    // carries the bit while any loaded slot needs it, so concurrent writers
    // agree on it; the direction bits stay per slot.
    rxl->ndiff = _odeReg[slot].ndiff | hessBit;
  }
  // the individual uses this model's own cache of subject-level values
  odeSwapUseCache(slot, getSolvingOptionsInd(rxl, rxId));
#ifdef RXODE2_PEER_SOLVE_SLOT
  if (odeSwapLoaded(slot) && _odeReg[slot].peerOk) {
    // the slot's own dosing modifiers and per-record output function, not the pool model's
    ind_solve_peer(rxl, rxId, f->dydt_liblsoda, f->dydt_lsoda_dum,
                   f->jdum_lsoda, f->dydt, f->update_inis, f->global_jt, &_odeReg[slot].peer);
  } else {
    ind_solve(rxl, rxId, f->dydt_liblsoda, f->dydt_lsoda_dum,
              f->jdum_lsoda, f->dydt, f->update_inis, f->global_jt);
  }
#else
  ind_solve(rxl, rxId, f->dydt_liblsoda, f->dydt_lsoda_dum,
            f->jdum_lsoda, f->dydt, f->update_inis, f->global_jt);
#endif
  // the switch is thread_local: back to -1 (follow ndiff alone) so a later
  // solve on this thread outside the pool is not left with the steps off
  if (hessThreadSet) _lcSetHessThread(-1);
}

// The individual uses the given model's own cache of subject-level values: set
// whenever the pool runs a model on it.  A model outside the registry gets none
// and computes every line per call.
void odeSwapUseCache(int slot, rx_solving_options_ind *ind) {
  if (ind == NULL) return;
  if (odeSlotOk(slot) && odeSwapScAttach(slot, getRxSolve_(), ind)) return;
#ifdef RXODE2_SUBJCONST_API
  // a pool model's cache is attached: not this model's, so let go of it.  A
  // model outside the pool otherwise keeps rxode2's own cache (the solved
  // model's thread slice).
  if (rxSetIndCache != NULL && ind->subjConstUser != NULL) rxSetIndCache(ind, NULL, 0, NULL);
#endif
}

void odeSwapUseCacheFns(rxSolveF *fns, rx_solving_options_ind *ind) {
  int slot = -1;
  for (int s = 0; s < odeSlotN; ++s) {
    if (_odeReg[s].fns == fns) {
      slot = s;
      break;
    }
  }
  odeSwapUseCache(slot, ind);
}


int odeSwapLhsIndex(int slot, const char *nm) {
  if (!odeSwapLoaded(slot) || nm == NULL) return -1;
  const std::vector<std::string> &v = _odeReg[slot].lhsNames;
  for (size_t i = 0; i < v.size(); ++i) if (v[i] == nm) return (int)i;
  return -1;
}

// Pure: pick the pool model and decide whether a private lhs buffer is needed.
// Tie-break is max neq, then lowest slot -- deterministic, unlike the source-order
// "last writer wins" it replaces.  The lowest slot is the inner model, the one solved
// most: rxode2 runs the POOL model's calc_lhs on every record of every pooled solve
// (updateSolve, the evid_() firing point), so a wide augmented pool model made each
// inner solve pay for it.  A wider peer is read through the private lhs buffer.
// A slot counts as loaded iff neq > 0 OR nlhs > 0.  neq alone is not enough: a
// solved-form (linCmt) or purely algebraic model has zero ODE states but real
// lhs outputs, and skipping it would under-report maxNlhs and silently drop the
// scratch buffer it needs.
OdePoolPlan odeSwapPlanFor(const std::vector<int> &neq, const std::vector<int> &nlhs) {
  OdePoolPlan p;
  size_t n = std::min(neq.size(), nlhs.size());
  for (size_t i = 0; i < n; ++i) {
    if (neq[i] <= 0 && nlhs[i] <= 0) continue;
    p.nLoaded++;
    if (p.poolSlot < 0 || neq[i] > p.poolNeq) {
      p.poolSlot = (int)i; p.poolNeq = neq[i]; p.poolNlhs = nlhs[i];
    }
    if (p.maxNlhsSlot < 0 || nlhs[i] > p.maxNlhs) {
      p.maxNlhs = nlhs[i]; p.maxNlhsSlot = (int)i;
    }
  }
  if (p.poolSlot < 0) return p;
  for (size_t i = 0; i < n; ++i) {
    // same loaded predicate as above; a loaded 0-state model still needs the
    // override to compact the stride (rxEffNeq accepts 0)
    if ((neq[i] > 0 || nlhs[i] > 0) && neq[i] < p.poolNeq) { p.overrideNeeded = true; break; }
  }
  // The widest lhs does not belong to the pool model: rxode2's per-thread slice
  // is only poolNlhs wide, so reads of that model need our own buffer.
  if (p.maxNlhs > p.poolNlhs) p.scratchNlhs = p.maxNlhs;
  return p;
}

const OdePoolPlan &odeSwapPlan() {
  if (_odePlanStale) {
    std::vector<int> neq((size_t)odeSlotN, 0), nlhs((size_t)odeSlotN, 0);
    for (int s = 0; s < odeSlotN; ++s) {
      if (!_odeReg[s].loaded) continue;
      neq[(size_t)s] = _odeReg[s].neq;
      nlhs[(size_t)s] = _odeReg[s].nlhs;
    }
    _odePlan = odeSwapPlanFor(neq, nlhs);
    _odePlanStale = false;
  }
  return _odePlan;
}

SEXP odeSwapPoolModelSEXP() {
  const OdePoolPlan &p = odeSwapPlan();
  return (p.poolSlot < 0) ? R_NilValue : odeSwapModelSEXP(p.poolSlot);
}

// A model's lhs fits rxode2's slice, or the private buffer the plan sized for the
// pool (every pooled read goes through OdeSwapScope::lhs())
static bool odeSwapLhsFits(rx_solving_options *op, int nlhs) {
  return getOpNlhs(op) >= nlhs || odeSwapPlan().scratchNlhs >= nlhs;
}

static std::atomic<long> _odePeerAskedN(0), _odePeerRefusedN(0);
long odeSwapPeerAskedN() { return _odePeerAskedN.load(std::memory_order_relaxed); }
long odeSwapPeerRefusedN() { return _odePeerRefusedN.load(std::memory_order_relaxed); }
// slots odeSwapPeerOk() refuses regardless of rxode2 (tests reach refusal branches with it)
static unsigned _odePeerForceDeny = 0;

//[[Rcpp::export]]
int odeSwapPeerForceDeny_(int mask) {
  int old = (int)_odePeerForceDeny;
  _odePeerForceDeny = (unsigned)mask;
  return old;
}

// rxode2's rxPeerSolvable() on the live solve: a peer solved through ind_solve()
// uses the installed model's linCmt() storage, so a different linCmt() layout
// would be solved wrong without an error (rxode2#2300).  A yes depends only on
// the installed model and its width, so it is kept for them; a no (also given
// when no solve is set up) is asked again.  Serial only (reads R objects); true
// with an rxode2 that lacks the query.
bool odeSwapPeerOk(int slot) {
  if (nmPeerSolvable == NULL || !odeSwapLoaded(slot) || _odeMv == R_NilValue) return true;
  SEXP mv = VECTOR_ELT(_odeMv, slot);
  if (Rf_isNull(mv)) return true;
  rx_solve *rx = getRxSolve_();
  if (rx == NULL || rx->op == NULL) return false;
  OdeModelReg &m = _odeReg[slot];
  if ((_odePeerForceDeny >> slot) & 1u) {
    _odePeerRefusedN.fetch_add(1, std::memory_order_relaxed);
    return false;
  }
  int neq = getOpNeq(rx->op);
  if (m.peerAns == 1 && m.peerNeq == neq && m.peerMod == rx->op->modNamePtr) return true;
  _odePeerAskedN.fetch_add(1, std::memory_order_relaxed);
  m.peerAns = nmPeerSolvable(mv, m.neq) != 0 ? 1 : 0;
  m.peerMod = rx->op->modNamePtr;
  m.peerNeq = neq;
  if (m.peerAns == 0) _odePeerRefusedN.fetch_add(1, std::memory_order_relaxed);
  return m.peerAns == 1;
}

int odeSwapCanPool(int slot) {
  if (!odeSwapLoaded(slot) || _odeReg[slot].fns == NULL ||
      _odeReg[slot].fns->calc_lhs == NULL) return odeDenyNotLoaded;
  if (_odeReg[slot].nlhs <= 0) return odeDenyNlhsUnknown;
  const OdePoolPlan &p = odeSwapPlan();
  // rxEffNeq only ever compacts: an override above op->neq silently falls back,
  // so a model larger than the pool cannot be solved in it.
  if (p.poolSlot < 0 || _odeReg[slot].neq > p.poolNeq) return odeDenyPoolNotSized;
  // The registry records the pool as PLANNED; verify the LIVE solve still
  // matches.  Post-fit table generation (and any other re-solve) replaces the
  // global solve with one sized for the inner/pred model, while the registry
  // still describes the fit's pool -- solving this model there overflows the
  // state and lhs buffers (measured: post-fit analytic gradient after
  // calcTables=TRUE segfaulted exactly this way).
  rx_solve *_rx = getRxSolve_();
  if (_rx == NULL) return odeDenyPoolNotSized;
  rx_solving_options *_op = getSolvingOptions(_rx);
  // (a model with private trailing parameters, the Laplace adjoint model, is only ever read through a private lhs
  // buffer of its own width -- OdeSwapScope::lhs(), the seed callback's vector --, so its lhs may be wider than
  // the pool's: a censored fit adds the censored density's arguments to its outputs)
  if (_op == NULL ||
      getOpNeq(_op) < _odeReg[slot].neq ||
      (!odeSwapLhsFits(_op, _odeReg[slot].nlhs) && _odeReg[slot].nPriv == 0)) return odeDenyPoolNotSized;
  if (!odeSwapPeerOk(slot)) return odeDenyPeerLayout;
  return odeDenyNone;
}

// ---- per-individual solve scope -----------------------------------------

static std::atomic<long> _odeOverrideArmedN(0);
static std::atomic<long> _odeLhsWidthMismatchN(0);
static std::atomic<long> _odeOverrideNeutralizedN(0);
static std::atomic<long> _odeScratchUsedN(0);
static std::atomic<long> _odeScratchResizeN(0);
// cumulative, NOT reset by clearAll/unpin -- post-fit `pinned` is always FALSE
// because teardown unpins, so this is the only way a test can see it happened
static std::atomic<long> _odePinnedN(0);
// Counts COMPLETED pooled outer-gradient solves.  Cumulative and never reset, so
// a test can tell a working pooled path from a silent fallback to rxode2::rxSolve
// -- the two are numerically equivalent, which is how a dead path went unnoticed.
static std::atomic<long> _odePooledSolveN(0);
static std::atomic<int>  _odePooledSolveCores(NA_INTEGER);
static std::atomic<long> _odePinCalledN(0);
static std::atomic<int>  _odePinDeny(0);
// The probe bound subject 0 (iniSubjectE) before calling calc_lhs on it.
static std::atomic<long> _odeProbeIniN(0);
// The probe refused to run at all: the pool cannot hold what this model reads.
static std::atomic<long> _odeProbeDenyN(0);

long odeSwapOverrideArmedN() { return _odeOverrideArmedN.load(std::memory_order_relaxed); }
long odeSwapLhsWidthMismatchN() { return _odeLhsWidthMismatchN.load(std::memory_order_relaxed); }
long odeSwapOverrideNeutralizedN() { return _odeOverrideNeutralizedN.load(std::memory_order_relaxed); }
long odeSwapProbeIniN()  { return _odeProbeIniN.load(std::memory_order_relaxed); }
long odeSwapProbeDenyN() { return _odeProbeDenyN.load(std::memory_order_relaxed); }

static inline bool probeDeny() {
  _odeProbeDenyN.fetch_add(1, std::memory_order_relaxed);
  return false;
}

// Can the probe below safely CALL this slot's calc_lhs at all?
//
// Everything that call READS has to fit, not just the lhs vector it writes -- a buffer
// that is too small, or laid out for someone else, faults before the probe can return an
// answer, which is the one thing a gate like this must never do.
//
//   states:     it reads __zzStateVar__ = ind->solve, sized by the POOL;
//   parameters: it reads par_ptr by index, filled for the POOL model.
//
// Declining is the safe direction and what every other failure here does: the caller
// falls back to the rxode2::rxSolve reference path, which is correct, just slower.
static bool odeSwapProbeFits(int slot, rx_solve *rx, rx_solving_options *op,
                             int wantLhs, bool allowScratch) {
  if (wantLhs <= 0 || (!allowScratch && !odeSwapLhsFits(op, wantLhs))) return false;
  // neq == 0 is legitimate, not a failure: an ODE-free model (a pure `ll()` regression)
  // has real lhs outputs and symbolic sensitivities, and pools like any other -- see
  // test-focei-ll-fast-grad-fit.R.  It simply reads no state.
  int wantNeq = odeSwapNeq(slot);
  if (wantNeq < 0 || getOpNeq(op) < wantNeq) return probeDeny();
  if (!odeSwapParLayoutOk(slot, rx)) return probeDeny();
  return true;
}

// Bind subject 0's PER-THREAD pointers (ind->on, ind->lhs, the tolerance slices).
//
// iniSubject binds them; building the pool does NOT -- rx->subjects comes back zeroed
// from a fresh pool, and generated calc_lhs dereferences ind->on for every state it
// reports.  That is the crash in #870: the fit paths only ever probed after their inner
// solve, so the probe had never met a pool that had been set up and not yet solved.
//
// Done the way every real read site does it, rather than declining, so the probe still
// answers.  Unconditionally, NOT only when the pointers read NULL: rx->subjects is freed
// and re-allocated per pool, so a stale non-NULL pointer into a previous pool's buffers
// is just as unusable and cannot be told apart by inspection.
//
// tolFactor is pinned to 1 across the call because iniSubject MULTIPLIES this
// individual's tolerance slices by it in place.  Without the pin, probing would loosen
// subject 0's tolerances one extra step per gradient evaluation -- the probe would be
// changing the fit it exists to guard.
static void odeSwapProbeBind(rx_solving_options_ind *ind, rx_solve *rx,
                             rx_solving_options *op, rxSolveF *fns) {
  _odeProbeIniN.fetch_add(1, std::memory_order_relaxed);
  double tf = getIndTolFactor(ind);
  setIndTolFactor(ind, 1.0);
  iniSubjectE(0, 1, ind, op, rx, fns->update_inis);
  setIndTolFactor(ind, tf);
}

// Did the probe write every lhs slot the slot's model declares?  EVERY declared slot must
// be written, not merely the last one -- a writer that assigns lhs[0] and lhs[want-1] while
// skipping the middle would otherwise pass.
static bool odeSwapProbeAllWritten(const std::vector<double> &probe, int want, double sent) {
  for (int k = 0; k < want; ++k) if (probe[(size_t)k] == sent) return false;
  return true;
}

bool odeSwapCheckLhsWidth(int slot, rxSolveF *fns, rx_solve *rx, rx_solving_options *op,
                          bool allowScratch) {
  if (fns == NULL || fns->calc_lhs == NULL || rx == NULL || op == NULL) return false;
  int want = odeSwapNlhs(slot);
  if (!odeSwapProbeFits(slot, rx, op, want, allowScratch)) return false;
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, 0);   // base subject 0
  if (ind == NULL) return false;
  OdeSwapParScope _parScope(slot, rx, ind);
  odeSwapProbeBind(ind, rx, op, fns);
  double *st = getIndSolve(ind);
  if (getIndLhs(ind) == NULL || st == NULL) return probeDeny();
  // Only WHICH slots get written matters, not the values -- so use a sentinel no
  // model produces.  NaN would compare unequal and so read as "written".
  static const double _sent = -9.87654321e37;
  std::vector<double> probe((size_t)std::max(getOpNlhs(op), want), _sent);
  // Probe at this subject's own first time, not t=0: an lhs sitting inside a
  // time-dependent branch would go unassigned at an arbitrary time and look missing.
  odeLhs(*fns, 0, getTime(getIndIx(ind, 0), ind), st, probe.data());
  if (!odeSwapProbeAllWritten(probe, want, _sent)) {
    // A model whose lhs are all inside conditional branches could in principle
    // report missing here and lose the pooled route.  That is the safe direction:
    // the caller then takes the rxode2::rxSolve reference path, which is correct,
    // just slower -- and the counter plus the warning make it visible rather than
    // silent.  odeSwapCanPool() computes deny reasons on demand.
    if (_odeLhsWidthMismatchN.fetch_add(1, std::memory_order_relaxed) == 0) {
      Rf_warning("analytic gradient: pooled solve disabled (model/code mismatch)");
    }
    return false;
  }
  return true;
}
long odeSwapScratchUsedN()   { return _odeScratchUsedN.load(std::memory_order_relaxed); }
long odeSwapScratchResizeN() { return _odeScratchResizeN.load(std::memory_order_relaxed); }
long odeSwapPinnedN()        { return _odePinnedN.load(std::memory_order_relaxed); }
long odeSwapPooledSolveN()   { return _odePooledSolveN.load(std::memory_order_relaxed); }
// The thread count the last pooled solve actually ran its subject loop with, AFTER every
// clamp.  Recorded because the R-side cores it was asked for proves nothing on its own:
// the request is capped again in C++, and a cap back to 1 is exactly the defect that made
// this loop serial for the whole covariance step.
int  odeSwapPooledSolveCores() { return _odePooledSolveCores.load(std::memory_order_relaxed); }
void odeSwapNotePooledSolve(int cores) {
  _odePooledSolveN.fetch_add(1, std::memory_order_relaxed);
  _odePooledSolveCores.store(cores, std::memory_order_relaxed);
}
long odeSwapPinCalledN()     { return _odePinCalledN.load(std::memory_order_relaxed); }
int  odeSwapPinDeny()        { return _odePinDeny.load(std::memory_order_relaxed); }

// A private buffer is needed exactly when this model writes more lhs values than
// rxode2's per-thread slice holds.  That slice is op->nlhs wide, which is the
// POOL model's width -- so a peer narrower than or equal to the pool reads
// through rxode2's own slice, and only a wider one needs our buffer.
//
// Whether that happens is a property of the model set, not of which slot it is:
// est="impmap" gives each residual-error theta a d(V)/d(theta) lhs column but no
// sensitivity state, so with more residual parameters than etas the
// theta-sensitivity model is narrower in neq yet wider in lhs than the inner
// model and the buffer is required.  See test-odeswap-fit.R.
bool odeSwapWantsScratch(int slot, rx_solving_options *op) {
  if (op == NULL) return true;              // no pool to measure against; be safe
  return odeSwapNlhs(slot) > getOpNlhs(op);
}

static std::mutex _nmTlsMu;
static std::vector<std::vector<double> *> _nmTlsAll;
// Bumped by nmTlsFreeAll() so a thread's pointer from before a free (a DLL that
// stayed mapped across unload/reload) is treated as unset, not dereferenced.
static std::atomic<unsigned> _nmTlsGen{1};

std::vector<double> &nmTlsVec(int slot) {
  static thread_local std::vector<double> *mine[2] = {NULL, NULL};
  static thread_local unsigned mineGen[2] = {0, 0};
  const unsigned gen = _nmTlsGen.load(std::memory_order_acquire);
  if (mine[slot] == NULL || mineGen[slot] != gen) {
    std::unique_ptr<std::vector<double> > v(new std::vector<double>());
    {
      std::lock_guard<std::mutex> lk(_nmTlsMu);
      _nmTlsAll.push_back(v.get());
    }
    mine[slot] = v.release();
    mineGen[slot] = gen;
  }
  return *mine[slot];
}

extern "C" void nmTlsFreeAllC(void) { nmTlsFreeAll(); }

void nmTlsFreeAll() {
  std::lock_guard<std::mutex> lk(_nmTlsMu);
  _nmTlsGen.fetch_add(1, std::memory_order_acq_rel);
  for (size_t i = 0; i < _nmTlsAll.size(); ++i) delete _nmTlsAll[i];
  _nmTlsAll.clear();
}

// One buffer per thread, grown on demand and reused across subjects, replacing
// the three per-call std::vector allocations.
static std::vector<double> &odeSwapScratch(int want) {
  std::vector<double> &buf = nmTlsVec(0);
  if ((int)buf.size() < want) {
    if (!buf.empty()) _odeScratchResizeN.fetch_add(1, std::memory_order_relaxed);
    buf.resize((size_t)want);
  }
  return buf;
}

OdeSwapScope::OdeSwapScope(int slot, rx_solving_options_ind *ind, rx_solving_options *op)
  : ind_(ind), op_(op), slot_(slot), saved_(-1), neq_(0), wide_(false), armed_(false) {
  neq_ = odeSwapNeq(slot);
  wide_ = odeSwapWantsScratch(slot, op);
  // Only arm for a registered slot: odeSwapNeq() returns 0 for an unloaded one,
  // and compacting the stride to 0 would corrupt the solve rather than fail.
  // AND only when the event path is bound to THIS model's role.  handle_evid
  // callocs its scratch from the EFFECTIVE neq and then calls the INSTALLED model's
  // dydt, so an override taken against a different installed model overflows that
  // scratch (valgrind-confirmed).  Unknown (odeEsUnknown) never compacts.  pred is
  // exempt and has to be: it carries no event sensitivities of its own, so the jump
  // injection does not fire, and the finite-difference fallback REQUIRES compaction.
  int _esCur = odeSwapEsInstalledModel();
  int _esWant = odeSwapEsModelForSlot(slot);
  bool _pathMatches = (_esWant == odeEsPred) ||
    (_esCur != odeEsUnknown && _esCur == _esWant);
  if (ind_ != NULL && odeSwapLoaded(slot) && _pathMatches) {
    saved_ = getIndNeqOverride(ind_);
    setIndNeqOverride(ind_, neq_);
    armed_ = true;
    _odeOverrideArmedN.fetch_add(1, std::memory_order_relaxed);
  } else if (ind_ != NULL) {
    // Declining must mean "run at the POOL's full width" -- not "inherit whatever
    // override happens to be pinned".  A focei fast fit pins the inner override for
    // the whole fit, so inheriting it would integrate only the wider model's leading
    // states and leave every later one stale.
    // ANY pinned override, not just a narrower one: a WIDER one left in place would
    // integrate more states than this model has and run its dydt out of bounds.
    int _cur = getIndNeqOverride(ind_);
    if (_cur >= 0) {
      saved_ = _cur;
      setIndNeqOverride(ind_, -1);       // -1 = no override -> full op->neq
      armed_ = true;
      _odeOverrideNeutralizedN.fetch_add(1, std::memory_order_relaxed);
    }
  }
}

OdeSwapScope::~OdeSwapScope() {
  if (linked_ && ind_ != NULL) ind_->lhs = savedLhs_;
  if (armed_ && ind_ != NULL) setIndNeqOverride(ind_, saved_);
}

double *OdeSwapScope::lhs() const {
  if (!wide_) return getIndLhs(ind_);
  // Size against the live op->nlhs too: the registry can only under-predict if a
  // model was registered after the pool was built, and silently truncating there
  // would be the exact overflow this exists to prevent.
  int want = odeSwapNlhs(slot_);
  int opN = (op_ != NULL) ? getOpNlhs(op_) : 0;
  if (opN > want) want = opN;
  _odeScratchUsedN.fetch_add(1, std::memory_order_relaxed);
  double *buf = odeSwapScratch(want).data();
  // Relink whenever ind->lhs is not the scratch: iniSubjectE() rebinds it to the
  // thread slice, and each such rebind starts a new walk.
  if (ind_ != NULL && ind_->lhs != buf) {
    if (!linked_) {
      savedLhs_ = ind_->lhs;
      linked_ = true;
    }
    std::fill(buf, buf + want, NA_REAL);
    ind_->lhs = buf;
  }
  return buf;
}

// ---- persistent pin ------------------------------------------------------

static int   _odePinnedSlot = -1;
static rx_solve *_odePinnedRx = NULL;
static int   _odePinnedNsub = 0;

bool odeSwapPinned()     { return _odePinnedSlot >= 0; }
int  odeSwapPinnedSlot() { return _odePinnedSlot; }

static void odeSwapPinWalk(int neq) {
  rx_solve *rxl = getRxSolve_();
  if (rxl == NULL) return;
  int nsub = (int)getRxNsub(rxl);
  // Base subjects only: getRxId(id) is id % nsub in inner.cpp, i.e. the identity
  // over [0, nsub), and mixture pseudo-subjects share these same inds.
  for (int id = 0; id < nsub; ++id) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(rxl, id);
    if (ind != NULL) setIndNeqOverride(ind, neq);
  }
  _odePinnedRx = rxl;
  _odePinnedNsub = nsub;
}

void odeSwapPinAll(int slot) {
  _odePinCalledN.fetch_add(1, std::memory_order_relaxed);
  if (!odeSwapLoaded(slot)) { _odePinDeny.store(1, std::memory_order_relaxed); return; }
  const OdePoolPlan &p = odeSwapPlan();
  int neq = odeSwapNeq(slot);
  // Only meaningful when a larger peer sized the pool; otherwise the stride
  // already matches and pinning would just be state to unwind.
  if (p.poolSlot < 0) { _odePinDeny.store(2, std::memory_order_relaxed); return; }
  if (neq >= p.poolNeq) { _odePinDeny.store(3, std::memory_order_relaxed); return; }
  odeSwapPinWalk(odeSwapNeq(slot));
  _odePinnedSlot = slot;
  _odePinnedN.fetch_add(1, std::memory_order_relaxed);
}

void odeSwapUnpinAll() {
  if (_odePinnedSlot < 0) return;
  // Only walk when this is still the solve structure we pinned: after
  // rxSolveFree() the inds are gone, and after a rebuild they are different
  // objects that were never pinned.
  if (_odePinnedRx != NULL && getRxSolve_() == _odePinnedRx) {
    int nsub = (int)getRxNsub(_odePinnedRx);
    if (nsub > _odePinnedNsub) nsub = _odePinnedNsub;
    for (int id = 0; id < nsub; ++id) {
      rx_solving_options_ind *ind = getSolvingOptionsInd(_odePinnedRx, id);
      if (ind != NULL) setIndNeqOverride(ind, -1);
    }
  }
  _odePinnedSlot = -1; _odePinnedRx = NULL; _odePinnedNsub = 0;
}

// ---- override-aware solve-buffer scanning -------------------------------

int odeSwapIndSolveSpan(rx_solving_options *op, rx_solving_options_ind *ind) {
  if (op == NULL || ind == NULL) return 0;
  int full = getOpNeq(op);
  int eff = odeSwapEffNeq(ind, op);
  int nlin = getOpNlin(op);
  // rxode2 lays getAdvan() out from the FULL neq when numLin > 0, so an override
  // does not compact that part of the buffer.  Scan the full span there rather
  // than risk under-scanning a region the solve did write.
  if (nlin > 0 && eff != full) eff = full;
  int n = eff + nlin;
  if (n <= 0) return 0;
  return n * getIndNallTimes(ind);
}

static inline bool odeSwapNonFinite(double x) {
  return ISNA(x) || std::isnan(x) || std::isinf(x);
}

// True when any of the leading `width` values of `nrec` records spaced `stride` apart
// is non-finite.
static bool odeSwapBadRecords(const double *solve, size_t nrec, int stride, int width) {
  for (size_t r = 0; r < nrec; ++r) {
    const double *rec = solve + r * (size_t)stride;
    for (int i = 0; i < width; ++i) {
      if (odeSwapNonFinite(rec[i])) return true;
    }
  }
  return false;
}

bool odeSwapIndBadSolveSlot(rx_solving_options *op, rx_solving_options_ind *ind,
                            int slot) {
  int n = odeSwapIndSolveSpan(op, ind);
  if (n <= 0) return false;
  double *solve = getIndSolve(ind);
  if (solve == NULL) return false;
  int own = odeSwapNeq(slot);
  int eff = odeSwapEffNeq(ind, op);
  // A model narrower than the solve stride (a declined scope runs at pool width)
  // owns only the leading `own` states of each record; scan those in every record.
  if (own > 0 && own < eff && getOpNlin(op) <= 0) {
    return odeSwapBadRecords(solve, (size_t)getIndNallTimes(ind), eff, own);
  }
  return odeSwapBadRecords(solve, 1, n, n);
}

bool odeSwapIndBadSolve(rx_solving_options *op, rx_solving_options_ind *ind) {
  int n = odeSwapIndSolveSpan(op, ind);
  if (n <= 0) return false;
  double *solve = getIndSolve(ind);
  if (solve == NULL) return false;
  return odeSwapBadRecords(solve, 1, n, n);
}

// ---- R introspection ----------------------------------------------------
//
// Exposes the pool decision so tests can assert the MECHANISM (which model sized
// the pool, whether the scratch was needed, whether an override leaked), not just
// that the numbers came out the same.

// Drives odeSwapRetryCore -- the REAL loop, not a copy -- with stub side effects,
// so the retry logic is testable without a pathological ODE.  `nFail` solves
// report bad, then they succeed.
//[[Rcpp::export]]
List odeSwapRetryTest_(int nFail, int maxOdeRecalc, int stickyRecalcN,
                       double odeRecalcFactor, int relaxMode, int sticky0,
                       bool restoreTolOnSuccess) {
  OdeRetryOpts o;
  o.maxOdeRecalc = maxOdeRecalc;
  o.stickyRecalcN = stickyRecalcN;
  o.odeRecalcFactor = odeRecalcFactor;
  o.relaxMode = relaxMode;
  o.restoreTolOnSuccess = restoreTolOnSuccess;

  int solves = 0, indRelax = 0, globalRelax = 0, onRetry = 0, onSticky = 0;
  double tol = 1.0;
  int sticky = sticky0;

  struct StubHooks {
    int *r; int *s;
    void onRetry() { (*r)++; }
    void onSticky() { (*s)++; }
  } h; h.r = &onRetry; h.s = &onSticky;

  int retries = odeSwapRetryCore(
    sticky,
    [&]{ solves++; },
    [&]{ return solves <= nFail; },              // the first nFail solves "fail"
    [&](int mode) { if (mode == odeRelaxInd) { indRelax++; tol *= o.odeRecalcFactor; }
                    else globalRelax++; },
    [&]{ return tol; },
    [&](double x){ tol = x; },
    o, h);

  return List::create(_["retries"] = retries, _["solves"] = solves,
                      _["tolFactor"] = tol, _["stickyRecalcN2"] = sticky,
                      _["indRelax"] = indRelax, _["globalRelax"] = globalRelax,
                      _["onRetry"] = onRetry, _["onSticky"] = onSticky);
}

//[[Rcpp::export]]
List odeSwapPlanFor_(IntegerVector neq, IntegerVector nlhs) {
  std::vector<int> a(neq.begin(), neq.end()), b(nlhs.begin(), nlhs.end());
  OdePoolPlan p = odeSwapPlanFor(a, b);
  return List::create(_["poolSlot"] = p.poolSlot, _["poolNeq"] = p.poolNeq,
                      _["poolNlhs"] = p.poolNlhs, _["maxNlhs"] = p.maxNlhs,
                      _["maxNlhsSlot"] = p.maxNlhsSlot,
                      _["scratchNlhs"] = p.scratchNlhs,
                      _["needsScratch"] = (p.scratchNlhs > 0),
                      _["nLoaded"] = p.nLoaded,
                      _["overrideNeeded"] = p.overrideNeeded);
}

//' Would `model`'s parameter layout be readable in a pool built for `pool`?
//'
//' The pure form of the lhs probe's parameter check, so both directions -- accept a
//' peer that only spells the same slots differently, refuse one whose order differs --
//' are testable without rigging a live registry.
//' @param model peer model's `rxModelVars$params`
//' @param pool pool model's `rxModelVars$params`
//' @return TRUE when the peer may index the pool's parameter vector
//' @noRd
//[[Rcpp::export]]
bool odeSwapParLayoutFor_(CharacterVector model, CharacterVector pool) {
  std::vector<std::string> m((size_t)model.size()), p((size_t)pool.size());
  for (int i = 0; i < model.size(); ++i) m[(size_t)i] = as<std::string>(model[i]);
  for (int i = 0; i < pool.size(); ++i) p[(size_t)i] = as<std::string>(pool[i]);
  return odeSwapParLayoutMatch(m, p);
}

//' Record which model role rxode2's event path is bound to (R-side installs).
//' Roles: -1 unknown, 0 pred, 1 inner, 2 outer, 3 hess2.
//' @param slot role id
//' @return NULL
//' @noRd
//[[Rcpp::export]]
RObject odeSwapEsNoteInstalled_(int slot) {
  odeSwapEsNoteInstalled(slot);   // a ROLE, not a slot index
  return R_NilValue;
}

// Each subject's neq override, and the d/dt() calls of all subjects in *dadtN
static IntegerVector odeSwapIndInfo(rx_solve *rxl, double *dadtN) {
  int nsub = (int)getRxNsub(rxl);
  IntegerVector activeOv(nsub > 0 ? nsub : 0);
  for (int id = 0; id < nsub; ++id) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(rxl, id);
    if (ind == NULL) {
      activeOv[id] = NA_INTEGER;
      continue;
    }
    activeOv[id] = getIndNeqOverride(ind);
    if (ind->dadt_counter != NULL) *dadtN += ind->dadt_counter[0];
  }
  return activeOv;
}

//[[Rcpp::export]]
List odeSwapInfo_() {
  const OdePoolPlan &p = odeSwapPlan();
  CharacterVector nm(odeSlotN);
  IntegerVector neq(odeSlotN), nlhs(odeSlotN), npars(odeSlotN), deny(odeSlotN),
    esActive(odeSlotN), ndiff(odeSlotN), peerNState(odeSlotN, NA_INTEGER);
  LogicalVector loaded(odeSlotN), sizesPool(odeSlotN), parLayoutOk(odeSlotN),
    ndiffSet(odeSlotN);
  rx_solve *_rxl = getRxSolve_();
  for (int s = 0; s < odeSlotN; ++s) {
    nm[s] = _odeReg[s].name == NULL ? NA_STRING : Rf_mkChar(_odeReg[s].name);
    neq[s] = _odeReg[s].neq;
    nlhs[s] = _odeReg[s].nlhs;
    npars[s] = _odeReg[s].npars;
    loaded[s] = _odeReg[s].loaded;
    sizesPool[s] = (s == p.poolSlot);
    deny[s] = odeSwapCanPool(s);
    parLayoutOk[s] = _odeReg[s].loaded ? odeSwapParLayoutOk(s, _rxl) : NA_LOGICAL;
    esActive[s] = _odeReg[s].esActive;
    ndiff[s] = _odeReg[s].ndiff;
    ndiffSet[s] = _odeReg[s].ndiffSet;
#ifdef NLMIXR2EST_PEER_STATE
    // NA: this rxode2 takes no peer state names
    peerNState[s] = _odeReg[s].peer.nState;
#endif
  }
  List models = List::create(_["slot"] = seq_len(odeSlotN) - 1, _["name"] = nm,
                             _["neq"] = neq, _["nlhs"] = nlhs, _["npars"] = npars,
                             _["loaded"] = loaded, _["sizesPool"] = sizesPool,
                             _["parLayoutOk"] = parLayoutOk,
                             _["deny"] = deny, _["esActive"] = esActive,
                             _["ndiff"] = ndiff, _["ndiffSet"] = ndiffSet,
                             _["peerNState"] = peerNState);
  models.attr("class") = "data.frame";
  models.attr("row.names") = IntegerVector::create(NA_INTEGER, -odeSlotN);
  // op->neq / op->nlhs are only meaningful once a solve pool exists.
  int opNeq = NA_INTEGER, opNlhs = NA_INTEGER, rxNpars = NA_INTEGER,
    rxNdiff = NA_INTEGER;
  rx_solve *rxl = _rxl;
  IntegerVector activeOv(0);
  double dadtN = 0.0;
  if (rxl != NULL) {
    rx_solving_options *op = getSolvingOptions(rxl);
    if (op != NULL) { opNeq = getOpNeq(op); opNlhs = getOpNlhs(op); }
    rxNpars = getRxNpars(rxl);
    rxNdiff = rxl->ndiff;
    activeOv = odeSwapIndInfo(rxl, &dadtN);
  }
  return List::create(
    _["models"] = models,
    _["poolSlot"] = p.poolSlot,
    _["poolName"] = (p.poolSlot < 0 || _odeReg[p.poolSlot].name == NULL) ?
      CharacterVector::create(NA_STRING) : CharacterVector::create(_odeReg[p.poolSlot].name),
    _["poolNeq"] = p.poolNeq, _["poolNlhs"] = p.poolNlhs,
    _["maxNlhs"] = p.maxNlhs, _["maxNlhsSlot"] = p.maxNlhsSlot,
    _["scratchNlhs"] = p.scratchNlhs,
    _["needsScratch"] = (p.scratchNlhs > 0),
    _["overrideNeeded"] = p.overrideNeeded,
    _["nLoaded"] = p.nLoaded,
    _["opNeq"] = opNeq, _["opNlhs"] = opNlhs, _["rxNpars"] = rxNpars,
    _["rxNdiff"] = rxNdiff,
    _["pinned"] = odeSwapPinned(),
    _["pinnedSlot"] = odeSwapPinnedSlot(),
    // -1 per subject means "no override in force"; a non -1 left behind after a
    // fit is the leak this component exists to make impossible.
    _["activeOverride"] = activeOv,
    // d/dt() calls of the live solve since it was built (any model); read
    // after rxSolveFree() it is garbage, hence .odeSwapDadtSnapshot()
    _["dadtN"] = dadtN,
    _["overrideArmedN"] = (double)odeSwapOverrideArmedN(),
    _["overrideNeutralizedN"] = (double)odeSwapOverrideNeutralizedN(),
    _["lhsWidthMismatchN"] = (double)odeSwapLhsWidthMismatchN(),
    _["probeIniN"] = (double)odeSwapProbeIniN(),
    _["probeDenyN"] = (double)odeSwapProbeDenyN(),
    _["scratchUsedN"] = (double)odeSwapScratchUsedN(),
    _["scratchResizeN"] = (double)odeSwapScratchResizeN(),
    _["pinnedN"] = (double)odeSwapPinnedN(),
    _["pooledSolveN"] = (double)odeSwapPooledSolveN(),
    _["pooledSolveCores"] = odeSwapPooledSolveCores(),
    _["pinCalledN"] = (double)odeSwapPinCalledN(),
    _["esInstallC"] = (double)_odeEsInstallC,
    _["esInstallR"] = (double)_odeEsInstallR,
    _["pinDeny"] = (double)odeSwapPinDeny(),
    _["impThetaSensHarvestN"] = (double)impThetaSensHarvestN(),
    _["likDensityOnlyN"] = (double)likDensityOnlyN(),
    _["likTrialRelaxN"] = (double)likTrialRelaxN(),
    _["likTrialScopeN"] = (double)likTrialScopeN(),
    _["tablePoolSolveN"] = (double)tablePoolSolveN(),
    _["peerAskedN"] = (double)odeSwapPeerAskedN(),
    _["peerRefusedN"] = (double)odeSwapPeerRefusedN());
}
