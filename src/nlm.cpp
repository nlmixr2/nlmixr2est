// [[Rcpp::plugins(openmp)]]
#define ARMA_WARN_LEVEL 1
#define STRICT_R_HEADER
#include "armahead.h"
#include "utilc.h"
#include "censEst.h"
#include "nearPD.h"
#include "shi21.h"
#include "inner.h"
#include "odeSwap.h"
#include "nmParallel.h"
#include "rxomp.h"
#include "../inst/include/nlmixr2estLikContrib.h"
#include "likContribUtil.h"
#include "likPenalty.h"
#include "stopFile.h"
#include <atomic>
#include <exception>
#include <limits>

#define _(String) (String)

#include "scale.h"

// trust_solve_c_ptr/trust_result_free_ptr are extern-declared here and DEFINED
// exactly once, via the iniRcppTrust macro expansion already sitting in
// inner.cpp -- do not redefine iniRcppTrustPtrs here, just link against the
// same globals (ordinary linker-visible symbols within this one .so).
#include <RcppTrust.h>
#include "trustHessianUpdate.h"
#include <lbfgsb3ptr.h>
#include "lbfgsbTask.h"


// Solves go through odeSwapSolveInd(slot, id) -- see the note in inner.cpp.  nlm's
// "inner" slot holds the theta-sensitivity model (nlmSetup registers thetaGrad there).

struct nlmOptions {
  unsigned int ntheta=0;
  unsigned int nsub=0;
  int *thetaFD=NULL; // theta needs finite difference?
  int *nobs = NULL;
  int *idS  = NULL;
  int *idF  = NULL;
  unsigned int nobsTot = 0;
  double *thetahf=NULL; // Shi step size
  double *thetahh=NULL;
  double *initPar= NULL; // initial parameters
  double *thetaSave = NULL;
  double *valSave   = NULL;
  double *grSave    = NULL;
  double *hSave     = NULL;
  double *scaleC    = NULL;

  int eventType=3;
  int shi21maxFD=1000; //maxiter for shi
  int stickyTol=0;
  int stickyRecalcN=1;
  int stickyRecalcN2=0;
  // Per-subject retry counter (sized to nsub at setup()); avoids the data race
  // the old shared plain-int had under the parallel-for over subjects.
  std::vector<int> stickyRecalcN2Per;
  int stickyRecalcN1=0;
  int maxOdeRecalc;
  int reducedTol;
  int reducedTol2;
  double odeRecalcFactor;
  bool needFD=false;
  int optimHessType=3;
  int shi21maxHess=1000;
  double shiErr;
  double hessErr;
  int solveType;
#define solveType_none 0
#define solveType_pred 1
#define solveType_grad 2
#define solveType_hess 3
#define solveType_nls 10
#define solveType_nls_pred 11
  int saveType;
#define save_pred 1
#define save_grad 2
#define save_hess 3
  std::atomic<int> naZero{0};
  std::atomic<int> naGrad{0};
  // # of nlmTrustObjfun calls this fit -- proof the C++-resident est="trust"
  // loop actually ran (mirrors op_focei.nTrustInner/.nTrustInner()).
  std::atomic<int> nTrustOuter{0};
  // hessianMethod= on trustControl(): 1=fd (nlmCalcHessian, fresh every call),
  // 2=bfgs, 3=sr1, 4=bofill (quasi-Newton updates from consecutive gradients;
  // see trustHessianUpdate()). Set by nlmTrustFit() from control$hessianMethod.
  int trustHessMethod=1;
  // Running quasi-Newton Hessian state for trustHessMethod 2/3/4 -- the
  // previous outer call's theta/gradient and the Hessian estimate carried
  // forward between calls. Reset (trustHasPrev=0) at the top of every
  // nlmTrustFit() call, not just once at model load, since it is only valid
  // within a single trust_solve_c() run.
  arma::mat trustHessQN;
  arma::vec trustThetaPrev;
  arma::vec trustGradPrev;
  int trustHasPrev=0;
  int hasFR=0; // 1 if predOnly model has rx_pred_f_ (lhs[1]) and rx_r_ (lhs[2])
  // Index of rx_pred_ in each model's lhs.  The gradient (thetaGrad) model emits
  // the intermediate parameter assignments (eg ka/cl/v needed by the sensitivity
  // ODEs) as leading lhs, so rx_pred_ is not lhs[0]; the sensitivity columns and
  // rx_pred_f_/rx_r_ follow contiguously.  Located by name at setup so the reads
  // stay correct regardless of how many intermediates precede rx_pred_.
  int predOffset=0; // rx_pred_ index in the predOnly model (rxPred)
  int gradOffset=0; // rx_pred_ index in the thetaGrad model (rxInner)
  // rx_nu_ (Student-t degrees of freedom; cauchy's rx_nu_ is a constant 1) index,
  // or -1 when the endpoint has none (norm/dnorm, or no llik-forced endpoint at
  // all).  Looked up by name like predOffset/gradOffset rather than assumed
  // contiguous with rx_pred_f_/rx_r_ -- see #979.
  int predNuOffset=-1;
  int gradNuOffset=-1;
  // nls with a transformed endpoint: the columns of the DV transform's
  // log-Jacobian (rx_tbsl_) in the pred and the gradient model and of its theta
  // derivatives, -1 when absent, and their values of the current solve
  int nlsPredTbsOffset=-1;
  int nlsGradTbsOffset=-1;
  std::vector<int> nlsTbsDOffset;
  arma::vec nlsTbsJ;  // [nobsTot]
  arma::mat nlsTbsDJ; // [nobsTot, ntheta]
  scaling scale;
  bool loaded=false;
};

nlmOptions nlmOp;

// stopFile= (#1507): while an optimizer runs under .nlmStopOpt(), every printed
// objective evaluation keeps the lowest point and polls the stop file.
static bool _nlmStopOn = false;
static double _nlmStopBestF = R_PosInf;
static std::vector<double> _nlmStopBestX;

static inline void nlmPrintFun(double *theta, double f) {
  scalePrintFun(&(nlmOp.scale), theta, f);
  if (!_nlmStopOn) return;
  if (R_FINITE(f) && f < _nlmStopBestF) {
    _nlmStopBestF = f;
    _nlmStopBestX.assign(theta, theta + nlmOp.ntheta);
  }
  // only once there is a finite evaluation to continue from
  if (!_nlmStopBestX.empty() && nmStopFilePoll()) throw nmStopRequest();
}

// sampler iteration-print cadence counter for nlmixr2NlmEval (reset at
// nlmSetup); see the print block in nlmixr2NlmEval.  The header itself is
// printed by the R-side setup (.nlmSetupEnv -> nlmPrintHeader).
static long _nlmEvalPrintCn = 0;

// Likelihood penalty (likPenalty.h) for the population nlm objective.  The map
// sends each ui theta to its nlm parameter (-1 for fixed thetas, which keep
// their value in _nlmPenTheta).  Set by nlmPenaltySetup_() after nlmSetup().
static std::vector<int> _nlmPenMap;
static std::vector<double> _nlmPenTheta;
static int _nlmPenOn = 0;

//[[Rcpp::export]]
RObject nlmFree() {
  _nlmPenOn = 0;
  _nlmPenMap.clear();
  _nlmPenTheta.clear();
  if (nlmOp.thetaFD != NULL) R_Free(nlmOp.thetaFD);
  nlmOp.thetaFD = NULL;
  nlmOp.nobs    = NULL;
  nlmOp.idS     = NULL;
  nlmOp.idF     = NULL;
  if (nlmOp.thetahf != NULL) R_Free(nlmOp.thetahf);
  nlmOp.thetahf = NULL;
  nlmOp.thetahh = NULL;
  nlmOp.thetaSave = NULL;
  nlmOp.valSave = NULL;
  nlmOp.grSave = NULL;
  nlmOp.hSave = NULL;
  nlmOp.initPar = NULL;
  nlmOp.scaleC  = NULL;

  nlmOp.loaded = false;
  // The registry's entry points come from this fit's model DLLs; nlmSetup()
  // calls nlmFree() first, so clearing here also gives it a clean slate.
  odeSwapClearAll();
  return R_NilValue;
}

// Locate the log-Jacobian columns of an nls problem; none for the other methods
static void nlsTbsSetup() {
  bool grad = nlmOp.solveType == solveType_nls;
  bool pred = nlmOp.solveType == solveType_nls_pred;
  nlmOp.nlsPredTbsOffset = pred ? odeSwapLhsIndex(odeSlotPred, "rx_tbsl_") : -1;
  nlmOp.nlsGradTbsOffset = grad ? odeSwapLhsIndex(odeSlotInner, "rx_tbsl_") : -1;
  nlmOp.nlsTbsDOffset.assign(nlmOp.ntheta, -1);
  bool on = nlmOp.nlsPredTbsOffset >= 0 || nlmOp.nlsGradTbsOffset >= 0;
  nlmOp.nlsTbsJ.zeros(on ? nlmOp.nobsTot : 0);
  nlmOp.nlsTbsDJ.zeros(nlmOp.nlsGradTbsOffset >= 0 ? nlmOp.nobsTot : 0, nlmOp.ntheta);
  if (nlmOp.nlsGradTbsOffset < 0) return;
  for (unsigned int i = 0; i < nlmOp.ntheta; ++i) {
    std::string nm = "rx_tbsl_d" + std::to_string(i + 1) + "_";
    nlmOp.nlsTbsDOffset[i] = odeSwapLhsIndex(odeSlotInner, nm.c_str());
  }
}

//[[Rcpp::export]]
RObject nlmSetup(Environment e) {
  nlmFree();
  List control = e["control"];

  RObject pred = e["predOnly"];
  // Loud, not silent: the old code called rxModelVars_ directly and would have
  // thrown here, and a skipped registration would quietly zero predOffset/hasFR.
  if (!odeSwapRegister(odeSlotPred, "pred", pred, &rxPred)) {
    stop(_("nlm cannot be run without an rxode2 'predOnly' model"));
  }
  // Check if predOnly model has rx_pred_f_ and rx_r_ for censoring support
  nlmOp.hasFR = (odeSwapLhsIndex(odeSlotPred, "rx_pred_f_") >= 0 &&
                 odeSwapLhsIndex(odeSlotPred, "rx_r_") >= 0) ? 1 : 0;
  int _ip = odeSwapLhsIndex(odeSlotPred, "rx_pred_");
  nlmOp.predOffset = (_ip < 0) ? 0 : _ip;
  nlmOp.predNuOffset = odeSwapLhsIndex(odeSlotPred, "rx_nu_");
  resetCensFlag();

  nlmOp.solveType = as<int>(control["solveType"]);
  // the codes the solves below handle: an other would fall through every switch
  // (no objective, or a gradient column left uninitialized)
  if (nlmOp.solveType != solveType_pred && nlmOp.solveType != solveType_grad &&
      nlmOp.solveType != solveType_hess && nlmOp.solveType != solveType_nls &&
      nlmOp.solveType != solveType_nls_pred) {
    stop(_("unknown nlm 'solveType' code %d"), nlmOp.solveType);
  }
  RObject model;
  nlmOp.gradOffset = 0;
  if (e.exists("thetaGrad")) {
    model = e["thetaGrad"];
    // The sensitivity model takes the inner slot: it is nlm's largest structure
    // and (below) sizes the shared solve pool, exactly as rxInner does for focei.
    if (!odeSwapRegister(odeSlotInner, "thetaGrad", model, &rxInner)) {
      stop(_("nlm cannot be run without an rxode2 'thetaGrad' model"));
    }
    // rx_pred_ is preceded by the intermediate parameter assignments the
    // sensitivity ODEs need; locate it by name (the sensitivity columns and
    // rx_pred_f_/rx_r_ follow contiguously).
    int _ig = odeSwapLhsIndex(odeSlotInner, "rx_pred_");
    nlmOp.gradOffset = (_ig < 0) ? 0 : _ig;
    nlmOp.gradNuOffset = odeSwapLhsIndex(odeSlotInner, "rx_nu_");
  } else {
    if (nlmOp.solveType != solveType_nls_pred) {
      nlmOp.solveType = solveType_pred;
    }
    model = pred;
    nlmOp.gradNuOffset = -1;
  }

  List rxControl = as<List>(e["rxControl"]);

  NumericVector p = as<NumericVector>(e["param"]);
  nlmOp.ntheta = (unsigned int)p.size();

  nlmOp.stickyRecalcN=as<int>(control["stickyRecalcN"]);
  nlmOp.stickyTol=0;
  nlmOp.stickyRecalcN2=0;
  // per-subject sticky counter sized below, after rxSolve_ sets up `rx`
  nlmOp.stickyRecalcN1=0;
  nlmOp.reducedTol = 0;
  nlmOp.reducedTol2 = 0;
  nlmOp.naZero.store(0, std::memory_order_relaxed);
  nlmOp.saveType = 0;
  nlmOp.naGrad.store(0, std::memory_order_relaxed);
  nlmOp.nTrustOuter.store(0, std::memory_order_relaxed);
  nlmOp.trustHasPrev = 0;
  nlmOp.maxOdeRecalc = as<int>(control["maxOdeRecalc"]);
  nlmOp.odeRecalcFactor = as<double>(control["odeRecalcFactor"]);

  nlmOp.eventType = control["eventType"];
  nlmOp.shi21maxFD = control["shi21maxFD"];
  nlmOp.shiErr = control["shiErr"];

  nlmOp.optimHessType = control["optimHessType"];
  nlmOp.shi21maxHess = control["shi21maxHess"];
  nlmOp.hessErr = control["hessErr"];
  // 1 = forward, 2 = central are the only differences there are
  if (nlmOp.eventType != 1 && nlmOp.eventType != 2) {
    stop(_("'eventType' must be 1 (forward) or 2 (central), not %d"), nlmOp.eventType);
  }
  if (nlmOp.optimHessType != 1 && nlmOp.optimHessType != 2) {
    stop(_("'optimHessType' must be 1 (forward) or 2 (central), not %d"), nlmOp.optimHessType);
  }


  // Size the pool for the largest registered model rather than assuming it is
  // `model`.  Today thetaGrad always dominates predOnly, so this is the same
  // object -- but now it is derived, not assumed.
  SEXP _poolSEXP = odeSwapPoolModelSEXP();
  RObject poolModel = (_poolSEXP == R_NilValue) ? model : RObject(_poolSEXP);
  rxode2::rxSolve_(poolModel, rxControl,
                   R_NilValue,//const Nullable<CharacterVector> &specParams =
                   R_NilValue,//const Nullable<List> &extraArgs =
                   p,//const RObject &params =
                   e["data"],//const RObject &events =
                   R_NilValue, // inits
                   1);//const int setupOnly = 0
  // the objective solves pred as a peer of the pool (rxode2's rxPeerSolvable())
  if (!odeSwapPeerOk(odeSlotPred)) {
    stop(_("the 'predOnly' model cannot share the solve pool"));
  }
  rx = getRxSolve_();
  nlmOp.nsub = (unsigned int)getRxNsub(rx);
  // Size the per-subject inner-retry counter now that `rx` is valid.
  nlmOp.stickyRecalcN2Per.assign((size_t)getRxNsub(rx), 0);

  nlmOp.thetaFD = R_Calloc((size_t)nlmOp.ntheta + (size_t)getRxNsub(rx) * 3u, int); // [ntheta]
  nlmOp.nobs = nlmOp.thetaFD + nlmOp.ntheta; // [nsub]
  nlmOp.idS = nlmOp.nobs + getRxNsub(rx); // [nsub]
  nlmOp.idF = nlmOp.idS + getRxNsub(rx); // [nsub]

  // now calculate nobs per id
  nlmOp.nobsTot = 0U;
  for (unsigned int id = 0; id < (unsigned int)getRxNsub(rx); ++id) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(rx, (int)id);
    int no = 0;
    for (unsigned int j = 0; j < (unsigned int)getIndNallTimes(ind); ++j) {
      if (getIndEvid(ind, j) == 0) {
        nlmOp.nobsTot++;
        no++;
      }
    }
    nlmOp.nobs[id]=no;
    if (id == 0) {
      nlmOp.idS[0] = 0;
      nlmOp.idF[0] = no-1;
      continue;
    }
    nlmOp.idS[id] = nlmOp.idF[id-1]+1;
    nlmOp.idF[id] = nlmOp.idS[id] + no - 1;
  }

  IntegerVector needFD = as<IntegerVector>(e["needFD"]);


  // nlmOp.ntheta nlmOp.ntheta+1
  switch(nlmOp.solveType) {
  case solveType_nls:
    nlmOp.thetahf = R_Calloc(
      nlmOp.ntheta * (3 + (size_t)getRxNsub(rx)) +
      (size_t)nlmOp.nobsTot * ((size_t)1 + (size_t)nlmOp.ntheta),
      double); // [ntheta*nsub]
    nlmOp.thetaSave = nlmOp.thetahf + nlmOp.ntheta*getRxNsub(rx); // [ntheta]
    nlmOp.initPar = nlmOp.thetaSave + nlmOp.ntheta; // [ntheta]
    nlmOp.scaleC  = nlmOp.initPar   + nlmOp.ntheta; // [ntheta]
    nlmOp.valSave = nlmOp.scaleC    + nlmOp.ntheta; //[nlmOp.nobsTot]
    nlmOp.grSave  = nlmOp.valSave + nlmOp.nobsTot; // [nlmOp.nobsTot*ntheta]
    break;
  case solveType_nls_pred:
    nlmOp.thetahf = R_Calloc(nlmOp.ntheta*(2+(size_t)getRxNsub(rx)), double);// [ntheta*nsub]
    nlmOp.initPar = nlmOp.thetahf + nlmOp.ntheta*getRxNsub(rx); // [ntheta]
    nlmOp.scaleC  = nlmOp.initPar   + nlmOp.ntheta; // [ntheta]
    break;
  default:
    // 5*ntheta + nsub*ntheta + 1 + ntheta*ntheta
    // ntheta*(5+nsub+ntheta) + 1
#define ntheta nlmOp.ntheta
#define nsub getRxNsub(rx)
    //nsub*ntheta
    nlmOp.thetahf = R_Calloc(ntheta*((size_t)nsub + 5 + ntheta) + 1, double); //[nsub*ntheta]
    nlmOp.thetahh = nlmOp.thetahf   + ntheta*nsub; // [ntheta]
    nlmOp.thetaSave = nlmOp.thetahh + ntheta; // [ntheta]
    nlmOp.valSave = nlmOp.thetaSave + ntheta; // [1]
    nlmOp.grSave = nlmOp.valSave + 1; // [ntheta]
    nlmOp.hSave = nlmOp.grSave + ntheta;// [ntheta*ntheta]
    nlmOp.initPar = nlmOp.hSave + ntheta*ntheta; // [ntheta]
    nlmOp.scaleC  = nlmOp.initPar   + ntheta; // [ntheta]
#undef ntheta
#undef nsub
  }
  // An empty cache: no theta, not even an all-zero one, equals +Inf.
  if (nlmOp.thetaSave != NULL) std::fill_n(nlmOp.thetaSave, nlmOp.ntheta, R_PosInf);
  nlsTbsSetup();

  std::copy(&p[0], &p[0] + nlmOp.ntheta, nlmOp.initPar);

  // useColor/printNcol/print args below are placeholders, overwritten by
  // scaleApplyIterPrintControl() right after (mirrors saem/focei wiring).
  scaleSetup(&(nlmOp.scale),
             nlmOp.initPar,
             nlmOp.scaleC,
             as<CharacterVector>(e["thetaNames"]) ,
             /*useColor*/0, /*printNcol*/1, /*print*/0,
             as<int>(control["normType"]),
             as<int>(control["scaleType"]),
             as<double>(control["scaleCmin"]),
             as<double>(control["scaleCmax"]),
             as<double>(control["scaleTo"]),
             nlmOp.ntheta);
  scaleAttachXform(&(nlmOp.scale),
                   as<List>(control["xform"]));
  scaleApplyIterPrintControl(&(nlmOp.scale),
                             as<List>(control["iterPrintControl"]));
  // Optional: hide the objective ("Function Val.") column.  Engines driven by
  // an external optimizer that records parameters only -- e.g. nlmer via
  // nlmerSolveGrad(record=TRUE) -- set this so the header (printed right after
  // setup) and iteration rows agree.  Defaults to shown.
  if (control.containsElementNamed("showOfv")) {
    nlmOp.scale.showOfv = as<int>(control["showOfv"]);
  }
  nlmOp.needFD=false;
  for (int i = 0; i < nlmOp.ntheta; ++i) {
    nlmOp.thetaFD[i] = needFD[i];
    if (nlmOp.thetaFD[i]) {
      nlmOp.needFD=true;
    }
  }

  _nlmEvalPrintCn = 0;
  nlmOp.loaded = true;
  return R_NilValue;
}

//[[Rcpp::export]]
RObject nlmScalePar(RObject p0) {
  // nlmFree() releases the buffers scaleScalePar reads (initPar slices
  // nlmOp.thetahf) but leaves ntheta at its old value, so without this guard a
  // stale-length vector would pass the dimension check and read freed memory.
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (p0.sexp_type() != REALSXP) {
    return p0;
  }
  NumericVector p = as<NumericVector>(p0);
  if (p.size() != nlmOp.ntheta) stop("parameter dimension mismatch");
  NumericVector ret(nlmOp.ntheta);
  for (int i = 0; i < nlmOp.ntheta; i++) {
    ret[i] = scaleScalePar(&(nlmOp.scale), &p[0], i);
  }
  return ret;
}

//' Unscale an nlm-family parameter vector back to the natural scale
//'
//' Converts a parameter vector from the estimation (scaled) scale used by the
//' currently loaded nlm-family problem back to the natural scale, using the
//' scaling that \code{nlmSetup()} installed.  Exported so that external
//' engines driving the nlm-family objective (e.g. \code{babelmixr2}'s
//' FME-based methods) do not have to reach into the namespace for it (#940).
//'
//' @param p Numeric parameter vector on the estimation scale; its length must
//'   match the loaded problem's number of parameters.
//'
//' @return A numeric vector of the same length (names preserved) on the
//'   natural scale.
//'
//' @details An nlm-family problem must be loaded (via the internal
//'   \code{.nlmSetupEnv()}/\code{nlmSetup()} path) when this is called; the
//'   scaling is part of that problem's state.
//'
//' @author Matthew L. Fidler
//' @keywords internal
//' @export
//[[Rcpp::export]]
NumericVector nlmUnscalePar(NumericVector p) {
  // Same guard as every other nlm entry point: nlmFree() releases the buffers
  // scaleUnscalePar reads but leaves ntheta at its old value, so without this
  // a stale-length vector passes the dimension check and reads freed memory --
  // which matters more now that the function is exported (#940).
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (p.size() != nlmOp.ntheta) stop("parameter dimension mismatch");
  NumericVector ret(nlmOp.ntheta);
  for (int i = 0; i < nlmOp.ntheta; i++) {
    ret[i] = scaleUnscalePar(&(nlmOp.scale), &p[0], i);
  }
  ret.attr("names") = p.attr("names");
  return ret;
}

// nlm latches a different "reduced tolerance" flag per solve kind, and (unlike
// FOCEi) never un-sticks a subject that recovered -- see OdeRetryOpts.
struct NlmRetryHooks {
  int *reducedFlag;
  void onRetry() { *reducedFlag = 1; }
  void onSticky() { nlmOp.stickyTol = 1; }
};

static inline OdeRetryOpts nlmRetryOpts() {
  OdeRetryOpts o;
  o.maxOdeRecalc = nlmOp.maxOdeRecalc;
  o.stickyRecalcN = nlmOp.stickyRecalcN;
  o.odeRecalcFactor = nlmOp.odeRecalcFactor;
  o.relaxMode = odeRelaxGlobal;
  o.restoreTolOnSuccess = false;
  o.resetBadSolveEachRetry = false;
  return o;
}

void nlmSolveNlm(int id) {
  rx_solving_options *op = getSolvingOptions(rx);
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  NlmRetryHooks hk; hk.reducedFlag = &nlmOp.reducedTol;
  odeSwapSolveRetry(op, ind, nlmOp.stickyRecalcN2Per[(size_t)id],
                    [&]{ odeSwapSolveInd(odeSlotInner, id); }, nlmRetryOpts(), hk);
}

void nlmSolvePred(int &id) {
  rx_solving_options *op = getSolvingOptions(rx);
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  NlmRetryHooks hk; hk.reducedFlag = &nlmOp.reducedTol2;
  odeSwapSolveRetry(op, ind, nlmOp.stickyRecalcN2Per[(size_t)id],
                    [&]{ odeSwapSolveInd(odeSlotPred, id); }, nlmRetryOpts(), hk);
}

extern arma::vec calcGradForward(arma::vec &f0, arma::vec &grPH,  double h);
extern arma::vec calcGradCentral(arma::vec &grMH, arma::vec &f0, arma::vec &grPH,  double h);

static inline rx_solving_options_ind* updateParamRetInd(arma::vec &theta, int &id) {
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, id);
  for (int i = nlmOp.ntheta; i--;) {
    setIndParPtr(ind, i, scaleUnscalePar(&(nlmOp.scale), &theta[0], i));
  }
  return ind;
}

static inline bool isThetaSame(arma::vec &theta) {
  arma::vec thetaSave(nlmOp.thetaSave, nlmOp.ntheta, false, true);
  if (arma::approx_equal(theta, thetaSave, "absdiff",  std::numeric_limits<double>::epsilon())) return true;
  return false;
}

static inline void saveTheta(arma::vec &theta) {
  arma::vec thetaSave(nlmOp.thetaSave, nlmOp.ntheta, false, true);
  thetaSave = theta;
}

// optimFunC(), nlminbFunC() and solveGradNls() share one cache: valSave/grSave/hSave hold
// the solve at thetaSave up to level saveType (solveType_pred < solveType_grad <
// solveType_hess); nls keeps every observation's residual and gradient row.
static inline bool nlmSaved(arma::vec &theta, int level) {
  return nlmOp.saveType >= level && isThetaSame(theta);
}

// x on the endpoint's transform-both-sides scale (set by the row's calc_lhs)
static inline double nlmTbs(rx_solving_options_ind *ind, double x) {
  return _powerD(x, getIndLambda(ind), getIndLambdaYj(ind), getIndLogitLow(ind), getIndLogitHi(ind));
}

// d(nlmTbs(x))/d(x); 0 where _powerD() floors a log or boxCox argument, which is
// flat there although _powerDD() has the slope at the floor
static inline double nlmTbsD(rx_solving_options_ind *ind, double x) {
  const double lambda = getIndLambda(ind), low = getIndLogitLow(ind), hi = getIndLogitHi(ind);
  const int yj0 = getIndLambdaYj(ind);
  int yj = yj0, dist = 0, tr = 0;
  _splitYj(&yj, &dist, &tr);
  if (tr == 3 || ((tr == 0 || tr == 8 || tr == 9) && lambda != 1.0)) {
    double u = x; // what log() or boxCox() is given: x, its logit (8) or its probit (9)
    if (tr == 8) u = _powerD(x, lambda, 4, low, hi);
    if (tr == 9) u = _powerD(x, lambda, 6, low, hi);
    if (u <= _eps) return 0.0;
  }
  return _powerDD(x, lambda, yj0, low, hi);
}

// Censoring of observation kk, read for a censorable endpoint: normal/dnorm, or
// t()/cauchy() when the model emits rx_nu_ (nuOffset >= 0, see #979).
struct NlmCensObs {
  int dist = 0, cens = 0;
  double dv = 0.0, limit = R_NegInf;
  bool on = false; // a censored (M2/M3/M4) observation
  rx_solving_options_ind *ind = NULL;
  // -LL of the censored observation; val is its uncensored -LL, f/r its rx_pred_f_/rx_r_.
  // rx_r_ is on the transformed scale, rx_pred_f_ is not.
  // An ar() endpoint has rx_r_ = -1 (.nlmMarkArR(), R/nlm.R): without a scale to
  // correct with, its row stays uncensored (#1001).
  double negLL(double val, double f, double r, const double *lhs, int nuOffset) const {
    if (r < 0.0) return val;
    f = nlmTbs(ind, f);
    if (dist == rxDistributionT || dist == rxDistributionCauchy) {
      // cauchy is Student-t with nu=1 (#979); .fixCensRNuLine (R/focei.R)
      // already emits rx_nu_ ~ 1 for cauchy, so this always reads a real nu.
      return -doCensT1((double)cens, dv, limit, -val, f, r, lhs[nuOffset]);
    }
    return -doCensNormal1((double)cens, dv, limit, -val, f, r);
  }
};

static inline NlmCensObs nlmCensObs(rx_solving_options_ind *ind, int kk, int nuOffset) {
  NlmCensObs c;
  if (!nlmOp.hasFR || !(hasRxCens(rx) || hasRxLimit(rx))) return c;
  int yj = getIndYj(ind), yj0 = 0;
  _splitYj(&yj, &c.dist, &yj0);
  if (c.dist != rxDistributionNorm && c.dist != rxDistributionDnorm &&
      !((c.dist == rxDistributionT || c.dist == rxDistributionCauchy) && nuOffset >= 0)) {
    return c;
  }
  if (hasRxCens(rx)) c.cens = getIndCens(ind, kk);
  c.ind = ind;
  c.dv = nlmTbs(ind, getIndDv(ind, kk));
  if (hasRxLimit(rx)) {
    c.limit = getIndLimit(ind, kk);
    if (ISNA(c.limit)) c.limit = R_NegInf;
    else if (R_FINITE(c.limit)) c.limit = nlmTbs(ind, c.limit);
  }
  c.on = (c.cens != 0) || (R_FINITE(c.limit) && !ISNA(c.limit));
  return c;
}

// A failed solve (a NA/NaN prediction) scores this much, not 0: the objective is
// a sum of -LL (or squared residuals), so 0 beat every real value and the line
// search walked into points where the ODE cannot be solved.
static const double nlmNaObjective = 1e10;

// x is the objective value (NA or NaN) or a gradient entry (NA only: a NaN one
// is resolved with finite differences); true when x was replaced
static inline bool nlmFixNa(double &x, bool objective) {
  if (!ISNA(x) && !(objective && std::isnan(x))) return false;
  x = objective ? nlmNaObjective : 0.0;
  nlmOp.naZero.store(1, std::memory_order_relaxed);
  return true;
}

// An observation with a row in the subject's block, sized at set-up
static inline bool nlmIsDataObs(rx_solving_options_ind *ind, int kk, int k, int nobs) {
  return k < nobs && getIndEvid(ind, kk) == 0;
}

// a row without a finite log-Jacobian has no finite residual either
static inline double nlsTbsFinite(double x) {
  return R_FINITE(x) ? x : 0.0;
}

// Solve prediction
void nlmSolveFid(double *retD, int nobs, arma::vec &theta, int id) {
  arma::vec ret(retD, nobs, false, true);
  rx_solving_options_ind *ind =  updateParamRetInd(theta, id);
  rx_solving_options *op = getSolvingOptions(rx);
  // The shared pool is sized for nlm's SENSITIVITY model (nlmSetup gives it the inner
  // slot as nlm's largest structure), so a pred solve must be compacted to the pred
  // model's own state count.  The guard is held for the WHOLE function, not just around
  // the solve: getOpIndSolve() below strides ind->solve by the effective neq, so
  // releasing it after nlmSolvePred() would read the predictions back at the sensitivity
  // model's stride.  Same discipline as the inline pred fallback in likInner0.
  OdeSwapScope neqGuard(odeSlotPred, ind, op);
  iniSubjectE(id, 1, ind, op, rx, rxPred.update_inis);
  nlmSolvePred(id);
  // the walk replays the doses and time shifts from a reset subject, as
  // nlmSolveGradId()'s does
  iniSubjectE(id, 1, ind, op, rx, rxPred.update_inis);
  int kk, k=0;
  double curT;
  // external likelihood-contribution capture for the population (eta-free) nlm
  // objective: fire the SAME registry likInner0 cycles so a plugin (nlmixr2nn)
  // records the EXACT per-obs error-model cotangent d(LL)/d(f) here in C++ --
  // instead of re-deriving a Gaussian approximation in R.  neta == 0 (no random
  // effects).  Guarded so nlm is bit-identical when nothing is registered.
  const int _hasContrib = nlmixrHasLikContrib();
  if (_hasContrib) nlmixrLikContribBeginSubj(id, 0, nobs, NULL);
  LhsWalk lhsWalk;
  for (int j = 0; j < getIndNallTimes(ind); ++j) {
    setIndIdx(ind, j);
    kk = getIndIx(ind, j);
    curT = getTime(kk, ind);
    double *lhs = getIndLhs(ind);
    if (lhsWalkOnly(getIndEvid(ind, kk))) {
      lhsWalkRecord(ind, j, lhsWalk);
      odeLhs(rxPred, id, curT, getOpIndSolve(op, ind, j), lhs);
      continue;
    } else if (nlmIsDataObs(ind, kk, k, nobs)) {
      lhsWalkRecord(ind, j, lhsWalk);
      odeLhs(rxPred, id, curT, getOpIndSolve(op, ind, j), lhs);
      int po = nlmOp.predOffset; // rx_pred_ index (intermediates may precede it)
      bool failed = nlmFixNa(lhs[po], true);
      double val = lhs[po];
      NlmCensObs censObs = nlmCensObs(ind, kk, nlmOp.predNuOffset);
      // a failed solve keeps its large score: the censored -LL of NA f/r is NA
      if (censObs.on && !failed) val = censObs.negLL(val, lhs[po + 1], lhs[po + 2], lhs, nlmOp.predNuOffset);
      ret(k) = val;
      if (nlmOp.nlsPredTbsOffset >= 0) {
        nlmOp.nlsTbsJ(nlmOp.idS[id] + k) = nlsTbsFinite(lhs[nlmOp.nlsPredTbsOffset]);
      }
      if (_hasContrib) {
        int yjC = getIndYj(ind), distC = 0, yj0C = 0;
        _splitYj(&yjC, &distC, &yj0C);
        double dvi = getIndDv(ind, kk);
        double fO = val, rO = 1.0, dLLdf = 1.0, dLLdr = 0.0;
        // Gaussian endpoint with rx_pred_f_/rx_r_ available: exact cotangents,
        // honoring censoring exactly as the objective's doCensNormal1 does.  A
        // general ll() endpoint keeps d(LL)/d(f)=1 (f is itself the log-density),
        // matching likInner0's non-normal branch.
        if (nlmOp.hasFR && (distC == rxDistributionNorm || distC == rxDistributionDnorm)) {
          fO = lhs[po + 1]; rO = lhs[po + 2];
          if (rO < 0.0) {
            // an ar() endpoint: its conditional mean and variance are not outputs
            // of the model, so the cotangents are not known (#1001)
            rO = dLLdf = dLLdr = R_NaN;
          } else {
            // rx_r_ is on the transformed scale: take the cotangents there and
            // chain d(LL)/d(f) back to the untransformed rx_pred_f_
            nlmixrLikContribGaussCotan((double)censObs.cens, nlmTbs(ind, dvi), censObs.limit,
                                       nlmTbs(ind, fO), rO, &dLLdf, &dLLdr);
            dLLdf *= nlmTbsD(ind, fO);
          }
        }
        double _llAdd = nlmixrLikContribObs1(id, k, 0, fO, dvi, rO, dLLdf, dLLdr, NULL, NULL);
        ret(k) -= _llAdd;  // objective is -LL; a contributor LL lowers it
      }
      k++;
    }
  }
  if (_hasContrib) nlmixrLikContribEndSubj(id, 0, k, NULL);
}

arma::vec nlmSolveFid(arma::vec &theta, int id) {
  arma::vec ret(nlmOp.nobs[id]);
  double *retD = ret.memptr();
  nlmSolveFid(retD, nlmOp.nobs[id], theta, id);
  return ret;
}


// Penalty on the nlm -LL scale at `th` (natural ui thetas): P/2 - sum_i LL_i.
static double nlmPenValueAt(const double *th) {
  const int nt = (int)_nlmPenTheta.size();
  const int nsub = getRxNsub(rx);
  double v = 0.5 * nlmixrPenPopAll(nt, th, 0, NULL, nsub, NULL, NULL);
  if (nlmixrPenNSubject() > 0) {
    for (int id = 0; id < nsub; ++id) {
      v -= nlmixrPenSubjAll(id, 0, nlmOp.nobs[id], NULL, nt, th, NULL);
    }
  }
  return v;
}

static inline bool nlmPenActive() {
  return _nlmPenOn && nlmOp.solveType != solveType_nls &&
    nlmOp.solveType != solveType_nls_pred &&
    (nlmixrPenNPop() > 0 || nlmixrPenNSubject() > 0);
}

static void nlmPenFill(arma::vec &theta) {
  for (size_t t = 0; t < _nlmPenMap.size(); ++t) {
    int m = _nlmPenMap[t];
    if (m >= 0) _nlmPenTheta[t] = scaleUnscalePar(&(nlmOp.scale), &theta[0], m);
  }
}

// Penalty value at the (scaled) optimizer point; when g is non-NULL its
// gradient on the optimizer scale is added to g[0..ntheta).  Subject terms and
// gradient-less population terms are differenced (no ODE solve involved).
static double nlmPenAdd(arma::vec &theta, double *g) {
  nlmPenFill(theta);
  const int nt = (int)_nlmPenTheta.size();
  double v = nlmPenValueAt(_nlmPenTheta.data());
  if (g == NULL) return v;
  std::vector<double> gn((size_t)nt, 0.0);
  int ok = 1;
  nlmixrPenPopAll(nt, _nlmPenTheta.data(), 0, NULL, getRxNsub(rx), gn.data(), &ok);
  bool fd = !ok || nlmixrPenNSubject() > 0;
  for (int t = 0; t < nt; ++t) {
    int m = _nlmPenMap[(size_t)t];
    if (m < 0) continue;
    double d;
    if (fd) {
      double x = _nlmPenTheta[(size_t)t];
      double h = 1e-6 * std::max(1.0, std::fabs(x));
      _nlmPenTheta[(size_t)t] = x + h;
      double vp = nlmPenValueAt(_nlmPenTheta.data());
      _nlmPenTheta[(size_t)t] = x - h;
      double vm = nlmPenValueAt(_nlmPenTheta.data());
      _nlmPenTheta[(size_t)t] = x;
      d = (vp - vm) / (2.0 * h);
    } else {
      d = 0.5 * gn[(size_t)t];
    }
    g[m] += scaleAdjustGradScale(&(nlmOp.scale), d, m);
  }
  return v;
}

//[[Rcpp::export]]
RObject nlmPenaltySetup_(IntegerVector map, NumericVector theta) {
  if (map.size() != theta.size()) stop("penalty map/theta size mismatch");
  _nlmPenMap.assign(map.begin(), map.end());
  _nlmPenTheta.assign(theta.begin(), theta.end());
  _nlmPenOn = 1;
  return R_NilValue;
}

arma::vec nlmSolveF(arma::vec &theta) {
  arma::vec ret(nlmOp.nobsTot);
  double *retD = ret.memptr();
  rx_solving_options *op = getSolvingOptions(rx);
  int cores = getOpCores(op);
  nmForEachSubject(rx, getRxNsub(rx), cores, cores > 1, [&](int id) {
    nlmSolveFid(retD + nlmOp.idS[id], nlmOp.nobs[id], theta, id);
  });
  // consumers sum this vector, so the penalty rides on the first element
  if (nlmPenActive() && nlmOp.nobsTot > 0) ret(0) += nlmPenAdd(theta, NULL);
  return ret;
}

//[[Rcpp::export]]
double nlmSolveR(arma::vec &theta) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  arma::vec ret = nlmSolveF(theta);
  return arma::sum(ret);
}

// The log-Jacobian and its scaled theta derivatives of observation `row`
static inline void nlsTbsReadGrad(const double *lhs, int row) {
  nlmOp.nlsTbsJ(row) = nlsTbsFinite(lhs[nlmOp.nlsGradTbsOffset]);
  for (unsigned int i = 0; i < nlmOp.ntheta; ++i) {
    int o = nlmOp.nlsTbsDOffset[i];
    if (o < 0) continue;
    nlmOp.nlsTbsDJ(row, i) = scaleAdjustGradScale(&(nlmOp.scale), nlsTbsFinite(lhs[o]), i);
  }
}

// Solve gradient with finite difference thetas This is done for every
// observation so it could possibly be used in nls types of models
arma::mat nlmSolveGradId(arma::vec &theta, int id) {
  // first solve the nlm problem
  rx_solving_options_ind *ind =  updateParamRetInd(theta, id);
  rx_solving_options *op = getSolvingOptions(rx);
  arma::mat ret(nlmOp.nobs[id], nlmOp.ntheta+1);
  int kk, k=0;
  double curT;
  iniSubjectE(id, 1, ind, op, rx, rxInner.update_inis);
  nlmSolveNlm(id);
  // The solve runs the model's lhs at every record (rxode2's updateSolve()),
  // which advances the linCmt() carry to the last record.  The walk below
  // starts from a reset subject, as rxode2's own output pass and getPopR() do,
  // so the carry advances once per record from its start.
  iniSubjectE(id, 1, ind, op, rx, rxInner.update_inis);
  LhsWalk lhsWalk;
  for (int j = 0; j < getIndNallTimes(ind); ++j) {
    setIndIdx(ind, j);
    kk = getIndIx(ind, j);
    curT = getTime(kk, ind);
    double *lhs = getIndLhs(ind);
    if (lhsWalkOnly(getIndEvid(ind, kk))) {
      lhsWalkRecord(ind, j, lhsWalk);
      odeLhs(rxInner, id, curT, getOpIndSolve(op, ind, j), lhs);
      continue;
    } else if (nlmIsDataObs(ind, kk, k, nlmOp.nobs[id])) {
      lhsWalkRecord(ind, j, lhsWalk);
      odeLhs(rxInner, id, curT, getOpIndSolve(op, ind, j), lhs);
      // read before the loop below shadows kk
      NlmCensObs censObs = nlmCensObs(ind, kk, nlmOp.gradNuOffset);
      // rx_pred_ is at lhs[gradOffset]; the ntheta sensitivity columns follow
      // contiguously, then rx_pred_f_ and rx_r_.  ret column 0 is the objective
      // and columns 1..ntheta are the theta gradients (offset only the lhs read).
      int go = nlmOp.gradOffset;
      for (int kk = 0; kk <= (int)nlmOp.ntheta; ++kk) {
        bool failed = nlmFixNa(lhs[go + kk], kk == 0);
        if (kk == 0) {
          double val = lhs[go];
          if (censObs.on && !failed) {
            double f = lhs[go + nlmOp.ntheta + 1]; // rx_pred_f_
            double r = lhs[go + nlmOp.ntheta + 2]; // rx_r_
            if (!ISNA(f) && !ISNA(r)) val = censObs.negLL(val, f, r, lhs, nlmOp.gradNuOffset);
          }
          ret(k, 0) = val;
        } else if (censObs.on) {
          ret(k, kk) = R_NaN; // force finite differences for censored observations
        } else {
          ret(k, kk) = scaleAdjustGradScale(&(nlmOp.scale), lhs[go + kk], kk-1);
        }
      }
      if (nlmOp.nlsGradTbsOffset >= 0) nlsTbsReadGrad(lhs, nlmOp.idS[id] + k);
      k++;
    }
    if (k >= nlmOp.nobs[id]) {
      // With moving doses this may be at the very end, so drop out now if all the observations were accounted for
      break;
    }
  }
  // This subject's own FD steps: each is searched at the subject's first FD
  // request and read back only by this subject, so the steps do not depend on
  // the order (or the thread) the subjects are solved in.
  double *thetahf = nlmOp.thetahf + id*nlmOp.ntheta;

  // The differences are of the pred model (nlmSolveFid), so their base point is
  // the pred model's objective at theta, solved the first time a step search, a
  // forward difference or a one-sided fallback needs it (a central difference
  // does not).  Column 0 is the sensitivity model's, a solve of a different ODE
  // system that differs from it by the solver error, which a forward difference
  // divides by h.
  arma::vec f0;
  bool haveF0 = false;
  arma::vec grTheta(nlmOp.nobs[id]);
  arma::vec grPH(nlmOp.nobs[id]);
  arma::vec grMH(nlmOp.nobs[id]);

  arma::vec hTheta(nlmOp.ntheta);
  arma::vec curTheta = theta;
  auto needF0 = [&]() {
    if (!haveF0) {
      f0 = nlmSolveFid(curTheta, id);
      haveF0 = true;
    }
  };
  for (int ii = 0; ii < nlmOp.ntheta; ++ii) {
    if (nlmOp.thetaFD[ii] == 0) {
      if (!ret.col(ii+1).has_nan()) {
        continue;
      }
      nlmOp.naGrad.store(1, std::memory_order_relaxed);
    }
    if (thetahf[ii] == 0.0) {
      needF0();
      double h = 0;
      switch(nlmOp.eventType) {
      case 2: // central
        thetahf[ii] = shi21Central(nlmSolveFid, curTheta, h,
                                   f0, grTheta, id, ii,
                                   nlmOp.shiErr, // ef,
                                   1.5,//double rl = 1.5,
                                   4.5,//double ru = 4.5,
                                   3.0,//double nu = 8.0);
                                   nlmOp.shi21maxFD); // maxiter
        ret.col(ii+1) = grTheta;
        break;
      case 1: // forward
        thetahf[ii] = shi21Forward(nlmSolveFid, curTheta, h,
                                   f0, grTheta, id, ii,
                                   nlmOp.shiErr, // ef,
                                   1.5,  //double rl = 1.5,
                                   6.0,  //double ru = 6.0);;
                                   nlmOp.shi21maxFD); // maxiter
      }
      ret.col(ii+1) = grTheta;
      continue;
    }
    // already calculated optimum thetahf, now do the differences
    hTheta = curTheta;
    hTheta[ii] += thetahf[ii];
    grPH = nlmSolveFid(hTheta, id);
    bool useForward = false;
    if (nlmOp.eventType == 1) {
      // if this isn't true try backward
      if (grPH.is_finite()) {
        useForward = true;
        needF0();
        ret.col(ii+1) = calcGradForward(f0, grPH,  thetahf[ii]);
        continue;
      }
    }
    if (!useForward) {
      // stencil or central
      hTheta = curTheta;
      hTheta[ii] -= thetahf[ii];
      grMH = nlmSolveFid(hTheta, id);
      // central, or one-sided from f0 when a leg is not finite
      if (!grPH.is_finite() || !grMH.is_finite()) needF0();
      ret.col(ii+1) = calcGradCentral(grMH, f0, grPH,  thetahf[ii]);
    }
  }
  // restore save (may not be needed)
  //  }
  return ret;
}

// cs: the objective and gradient (column sums of nlmSolveGrad()).  At a point
// whose objective is finite, a gradient component that is not finite comes from
// finite differences that solved on neither side; the optimizers cannot step on
// it (optim and lbfgsb3c stall at it, n1qn1 returns NA), so the fit stops.  The
// first such component's index, or -1.
static int nlmNonFiniteGradIdx(const arma::vec &cs) {
  if (!std::isfinite(cs(0))) return -1;
  for (unsigned int i = 0; i < nlmOp.ntheta; ++i) {
    if (!std::isfinite(cs(i + 1))) return (int)i;
  }
  return -1;
}

static void nlmStopNonFiniteGradIdx(int i) {
  std::string nm = i < (int)nlmOp.scale.thetaNames.size() ?
    as<std::string>(nlmOp.scale.thetaNames[i]) : std::to_string(i + 1);
  Rcpp::stop(_("the gradient of '%s' is not finite: its finite differences solved on neither side"),
             nm.c_str());
}

static void nlmStopNonFiniteGrad(const arma::vec &cs) {
  int i = nlmNonFiniteGradIdx(cs);
  if (i >= 0) nlmStopNonFiniteGradIdx(i);
}

// the trust callback cannot throw through trust_solve_c(); it records the
// component here and nlmTrustFit() stops after the run
static int nlmTrustNaGrad = -1;

arma::mat nlmSolveGrad(arma::vec &theta) {
  arma::mat ret(nlmOp.nobsTot, nlmOp.ntheta+1);
  rx_solving_options *op = getSolvingOptions(rx);
  int cores = getOpCores(op);
  nmForEachSubject(rx, getRxNsub(rx), cores, cores > 1, [&](int id) {
    ret.rows(nlmOp.idS[id], nlmOp.idF[id]) = nlmSolveGradId(theta, id);
  });
  if (nlmPenActive() && nlmOp.nobsTot > 0) {
    std::vector<double> g(nlmOp.ntheta, 0.0);
    ret(0, 0) += nlmPenAdd(theta, g.data());
    for (unsigned int i = 0; i < nlmOp.ntheta; ++i) ret(0, i + 1) += g[i];
  }
  return ret;
}

//' Per-subject prediction and Jacobian for mixed-effects engines
//'
//' Like the population gradient solver but takes a per-subject
//' \code{nsub x ntheta} parameter matrix (\code{phi = beta + b}, as
//' supplied by \code{lme4::nlmer}) instead of one shared \code{theta}.
//' Requires \code{.nlmSetupEnv()} to already be loaded.
//'
//' @param thetaMat A \code{nsub x ntheta} matrix of per-subject
//'   parameter values.  Row \code{id} is solved against subject
//'   \code{id} (in the loaded \code{etTrans} order).
//'
//' @return A \code{nobsTot x (ntheta+1)} matrix in the loaded
//'   (\code{etTrans}) observation order: column 1 is the prediction
//'   (\code{rx_pred_}) and columns 2..(ntheta+1) are
//'   \code{d(pred)/d(THETA[i])}.
//'
//' @details This is an internal function and should not be called
//'   directly.
//'
//' @param record When \code{TRUE}, record this evaluation's population
//'   parameter estimate -- the per-subject mean of \code{thetaMat}'s columns
//'   (\code{phi = beta + b} averaged over subjects, which equals the fixed
//'   effect exactly for parameters without a random effect) -- into the
//'   resident nlm parameter history via the shared scale machinery.  This is
//'   how an external optimizer (e.g. \code{lme4::nlmer}) populates the
//'   iteration print and the history recovered by \code{nlmGetParHist()}.  No
//'   objective value is recorded (the scale's \code{showOfv} is expected to be
//'   0 for these engines).  Defaults to \code{FALSE}.
//'
//' @author Matthew L. Fidler
//' @keywords internal
//' @export
//[[Rcpp::export]]
RObject nlmerSolveGrad(arma::mat &thetaMat, bool record=false) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (nlmOp.solveType == solveType_pred) stop("incorrect solve type");
  int nsub = getRxNsub(rx);
  if ((int)thetaMat.n_rows != nsub) {
    stop("'thetaMat' must have one row per subject");
  }
  if ((int)thetaMat.n_cols != (int)nlmOp.ntheta) {
    stop("'thetaMat' must have one column per estimated parameter");
  }
  arma::mat ret(nlmOp.nobsTot, nlmOp.ntheta+1);
  rx_solving_options *op = getSolvingOptions(rx);
  int cores = getOpCores(op);
  nmForEachSubject(rx, nsub, cores, cores > 1, [&](int id) {
    arma::vec th = thetaMat.row(id).t();
    ret.rows(nlmOp.idS[id], nlmOp.idF[id]) = nlmSolveGradId(th, id);
  });
  if (record) {
    // Population parameter estimate = column means of the per-subject phi.
    // No objective is available here (lme4 owns the deviance), so record the
    // parameters only -- NA_REAL fills the unused Function-Val slot, which the
    // scale hides when showOfv == 0.
    arma::vec mu = arma::mean(thetaMat, 0).t();
    scalePrintFun(&(nlmOp.scale), mu.memptr(), NA_REAL);
  }
  return wrap(ret);
}

// The FD steps (per subject in thetahf, for the Hessian in thetahh) and the cached
// solve are in the scaled parameters, so a new scale invalidates them: forget them
// and let the next request search the steps again.
static inline void nlmResetScaled() {
  std::fill_n(nlmOp.thetahf, (size_t)nlmOp.ntheta*nlmOp.nsub, 0.0);
  if (nlmOp.thetahh != NULL) std::fill_n(nlmOp.thetahh, nlmOp.ntheta, 0.0);
  nlmOp.saveType = 0;
}

//[[Rcpp::export]]
RObject nlmSetScaleC(NumericVector scaleC) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (scaleC.size() != nlmOp.ntheta) {
    REprintf("ntheta %d\n", nlmOp.ntheta);
    stop("scaleC size mismatch");
  }
  std::copy(scaleC.begin(), scaleC.end(), nlmOp.scaleC);
  nlmResetScaled();
  return R_NilValue;
}

//[[Rcpp::export]]
NumericVector nlmGetScaleC(arma::vec &theta, double to) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (nlmOp.solveType == solveType_pred)  return NumericVector::create();
  if (to <= 0) return NumericVector::create();
  std::fill_n(nlmOp.scaleC, nlmOp.ntheta, 1.0);
  arma::mat ret0 = nlmSolveGrad(theta);
  arma::vec cs = (arma::sum(ret0, 0)).t();
  NumericVector scaleC(nlmOp.ntheta);
  for(int i = 0; i < nlmOp.ntheta; ++i) {
    // grad*C = to
    //
    scaleC[i] = fabs(to/cs(i+1));
  }
  std::copy(scaleC.begin(), scaleC.end(), nlmOp.scaleC);
  // the steps this gradient searched are for C = 1
  nlmResetScaled();
  return scaleC;
}



RObject nlmSolveGradR(arma::vec &theta) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (nlmOp.solveType == solveType_pred) stop("incorrect solve type");
  int ntheta = theta.size();
  arma::mat ret0 = nlmSolveGrad(theta);
  arma::vec cs = (arma::sum(ret0, 0)).t();
  nlmStopNonFiniteGrad(cs);
  NumericVector ret(1);
  NumericVector grad(ntheta);
  ret[0] = cs[0];
  grad = wrap(cs(span(1, ntheta)));
  ret.attr("gradient") = grad;
  nlmPrintFun(&theta[0], cs[0]);
  return ret;
}

arma::vec nlmSolveGrad1(arma::vec &theta, int id) {
  arma::mat ret0 = nlmSolveGrad(theta);
  ret0 = ret0.cols(1, nlmOp.ntheta);
  return (arma::sum(ret0, 0)).t();
}

// Least squares profiles the residual SD out of the normal likelihood, which
// leaves n/2*log(RSS) - sum(J) for the transform's log-Jacobian J.  That is
// n/2*log() of the RSS of the residuals times exp(-mean(J)), so minimizing the
// scaled residuals maximizes the likelihood of the observed DV.
static double nlsTbsScaleCur() {
  return nlmOp.nlsTbsJ.n_elem == 0 ? 1.0 : std::exp(-arma::mean(nlmOp.nlsTbsJ));
}

// Scales the residuals (column 0) and their gradient (the other columns, if any)
static void nlsTbsApply(arma::mat &ret) {
  if (nlmOp.nlsTbsJ.n_elem == 0) return;
  double s = nlsTbsScaleCur();
  for (arma::uword i = 1; i < ret.n_cols; ++i) {
    ret.col(i) = s * (ret.col(i) - ret.col(0) * arma::mean(nlmOp.nlsTbsDJ.col(i - 1)));
  }
  ret.col(0) *= s;
}

// What solveGradNls() multiplies the residuals by at theta (1 without a transform)
//[[Rcpp::export]]
double nlsTbsScale(arma::vec &theta) {
  if (!nlmOp.loaded) stop("'nls' problem not loaded");
  if (nlmOp.nlsTbsJ.n_elem == 0) return 1.0;
  if (nlmOp.solveType == solveType_nls_pred) {
    nlmSolveF(theta);
  } else {
    nlmSolveGrad(theta);
  }
  return nlsTbsScaleCur();
}

//[[Rcpp::export]]
NumericVector solveGradNls(arma::vec &theta, int returnType) {
  if (!nlmOp.loaded) stop("'nls' problem not loaded");
  if (nlmOp.solveType == solveType_nls_pred) {
    arma::mat resid = nlmSolveF(theta);
    nlsTbsApply(resid);
    arma::vec r2 = resid % resid;
    double rss = arma::sum(r2);
    nlmPrintFun(&theta[0], rss);
    return NumericVector(resid.begin(), resid.end());
  }
  if (nlmOp.solveType != solveType_nls) {
    stop(_("incorrect solve type"));
  }
  if (!nlmSaved(theta, solveType_grad)) {
    arma::mat ret0(nlmOp.valSave, nlmOp.nobsTot, nlmOp.ntheta+1, false, true);
    ret0 = nlmSolveGrad(theta);
    if (ret0.has_nan()) {
      nlmOp.naZero.store(1, std::memory_order_relaxed);
      ret0.replace(datum::nan, 0);
    }
    nlsTbsApply(ret0);
    arma::vec resid =ret0.col(0);
    resid = resid % resid;
    double rss = arma::sum(resid);
    nlmPrintFun(&theta[0], rss);
    nlmOp.saveType = solveType_grad;
    saveTheta(theta);
  }
  if (returnType == 1) {
    // vector with gradient attached
    NumericVector ret(nlmOp.nobsTot);
    NumericVector grad(nlmOp.nobsTot*nlmOp.ntheta);
    std::copy(nlmOp.valSave, nlmOp.valSave + nlmOp.nobsTot, ret.begin());
    std::copy(nlmOp.grSave, nlmOp.grSave + nlmOp.ntheta*nlmOp.nobsTot, grad.begin());
    grad.attr("dim") = IntegerVector::create(nlmOp.nobsTot, nlmOp.ntheta);
    ret.attr("gradient") = grad;
    return ret;
  } else if (returnType == 2) {
    // vector only
    NumericVector ret(nlmOp.nobsTot);
    std::copy(nlmOp.valSave, nlmOp.valSave + nlmOp.nobsTot, ret.begin());
    return ret;
  } else if (returnType == 3) {
    // gradient only
    NumericVector grad(nlmOp.nobsTot*nlmOp.ntheta);
    std::copy(nlmOp.grSave,
              nlmOp.grSave + nlmOp.ntheta*nlmOp.nobsTot,
              grad.begin());
    grad.attr("dim") = IntegerVector::create(nlmOp.nobsTot, nlmOp.ntheta);
    return grad;
  }
  return NumericVector::create();
}

// optimHessType: 1 = forward, 2 = central (shi21Hessian's own codes).  No hMax/hMin,
// so a searched step is bounded by the shi21 defaults.
arma::mat nlmCalcHessian(arma::vec &gr0, arma::vec &theta) {
  return shi21Hessian(nlmSolveGrad1, theta, gr0, 0, nlmOp.optimHessType,
                      nlmOp.thetahh, nlmOp.hessErr, nlmOp.shi21maxHess);
}

RObject nlmSolveGradHess(arma::vec &theta) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (nlmOp.solveType == solveType_pred) stop("incorrect solve type");
  arma::mat ret0 = nlmSolveGrad(theta);
  arma::vec cs = (arma::sum(ret0, 0)).t();
  nlmStopNonFiniteGrad(cs);
  double ll = cs[0];
  arma::vec gr0 = cs(span(1, nlmOp.ntheta));
  mat H = nlmCalcHessian(gr0, theta);
  NumericVector ret(1);
  ret[0] = ll;
  NumericVector grad = wrap(gr0(span(0, nlmOp.ntheta-1)));
  ret.attr("gradient") = grad;
  ret.attr("hessian") = wrap(H);
  nlmPrintFun(&theta[0], ll);
  scalePrintGrad(&(nlmOp.scale), &grad[0], iterTypeSens);
  return ret;
}

// est="trust": a trust_c_objfun_t-shaped C callback for the OUTER (population
// theta) problem -- value+gradient+Hessian every call, the same triad
// nlmSolveGradHess() above already computes, just returned via raw output
// pointers instead of R attributes so trust_solve_c() can drive the WHOLE
// optimization loop from C++ with no per-iteration R round-trip. Unlike
// src/inner.cpp's per-subject trustInnerObjfun (called from inside an
// OpenMP-parallel loop, so it must avoid the R API entirely), this callback
// is only ever reached from nlmTrustFit()'s single top-level .Call() -- the
// whole trust_solve_c() run stays on R's main thread throughout (nlmSolveGrad()
// opens and joins its own OpenMP region internally, returning control to the
// main thread before this function continues), so the same scalePrintFun()/
// scalePrintGrad() iteration-print calls nlmSolveGradHess() already makes are
// safe here too.
extern "C" int nlmTrustObjfun(int n, const double *par, double *value,
                               double *gradient, double *hessian, void *userdata) {
  if (!nlmOp.loaded || (unsigned int)n != nlmOp.ntheta) return -1;
  try {
    rx_solving_options *op = getSolvingOptions(rx);
    resetOpBadSolve(op);
    arma::vec theta(n);
    std::copy(par, par + n, theta.begin());
    arma::mat ret0 = nlmSolveGrad(theta);
    arma::vec cs = (arma::sum(ret0, 0)).t();
    int naGrad = nlmNonFiniteGradIdx(cs);
    if (naGrad >= 0) {
      nlmTrustNaGrad = naGrad;
      return -4;
    }
    if (!cs.is_finite()) {
      *value = std::numeric_limits<double>::infinity();
      return 1; // infeasible, per trust_c_objfun_t's contract
    }
    double ll = cs[0];
    arma::vec gr0 = cs(span(1, nlmOp.ntheta));
    // nlmCalcHessian() searches each theta's FD step only while
    // nlmOp.thetahh[k] is 0, then reuses it: nlm (solveType="hessian") and
    // nlminb call it at every Hessian request and keep the steps from their
    // first call for the whole fit.  trust calls this every outer iteration
    // as theta moves, so a step size calibrated at iteration 1 can become
    // stale (or, per this method's own benchmark history, simply unstable
    // near a bounded/transformed parameter regardless of caching) once theta
    // has moved away from where it was derived -- every FD Hessian it asks
    // for (each call under "fd", the quasi-Newton seed otherwise) is
    // searched afresh.
    //
    // The quasi-Newton methods update on every call: trust_solve_c() calls
    // this once per TRIAL point every outer iteration, whether or not that
    // trial is later accepted (verified directly in RcppTrust's
    // trust_core_run()) -- the secant equation y ~= H*s holds for any two
    // evaluated points regardless of trust's accept/reject bookkeeping, so
    // updating on every call is standard practice; the skip guards inside
    // trustHessianUpdate() protect against an unreliable (e.g.
    // reject-then-shrink, near-zero-step) secant pair corrupting the running
    // estimate.
    arma::mat H = trustHessian(nlmOp.trustHessMethod, nlmOp.trustHasPrev,
                               nlmOp.trustHessQN, nlmOp.trustThetaPrev,
                               nlmOp.trustGradPrev, theta, gr0, [&]() {
      std::fill(nlmOp.thetahh, nlmOp.thetahh + nlmOp.ntheta, 0.0);
      return nlmCalcHessian(gr0, theta);
    });
    if (!H.is_finite()) {
      *value = std::numeric_limits<double>::infinity();
      return 1;
    }
    *value = ll;
    std::copy(gr0.begin(), gr0.end(), gradient);
    // H is symmetric (nlmCalcHessian() already does H = 0.5*(H+H.t())), so the
    // row-major vs. column-major layout of the output buffer is immaterial --
    // same reasoning already used at the per-subject eta trust call site.
    std::copy(H.begin(), H.end(), hessian);
    nlmOp.nTrustOuter.fetch_add(1, std::memory_order_relaxed);
    // Unconditional, matching nlmSolveGradHess()/nlmSolveGradR()/optimFunC()'s
    // own convention: scalePrintFun()/scalePrintGrad() record every call into
    // the resident parHistData buffer regardless of print cadence (the print
    // *display* itself is gated internally by nlmOp.scale.every) -- a
    // C++-resident loop still needs a normal iteration history since R never
    // sees an intermediate iterate. nlmixr2NlmEval's EXTERNALLY-gated variant
    // is specific to that entry point's very-high-frequency sampler use (it
    // deliberately skips recording most of ~1e5 evaluations); a normal
    // optimization fit has few enough iterations that no such gate belongs
    // here.
    NumericVector gradR = wrap(gr0);
    nlmPrintFun(&theta[0], ll);
    scalePrintGrad(&(nlmOp.scale), &gradR[0], iterTypeSens);
    return 0;
  } catch (...) {
    return -4;
  }
}

// Runs `f` under Rcpp::unwindProtect(), which turns an R error (a longjmp)
// inside it into an Rcpp::LongjumpException thrown from here.  A C++ exception
// from `f`, such as checkUserInterrupt()'s on an interrupt, must not unwind
// through R_UnwindProtect()'s C frames: that skips its endcontext() and leaves
// R's context stack pointing at a dead frame.  It is caught inside and
// rethrown once unwindProtect() has returned.
template <class F>
static inline void nlmUnwindProtect(F &&f) {
  std::exception_ptr err = nullptr;
  Rcpp::unwindProtect([&]() -> SEXP {
    try {
      f();
    } catch (...) {
      err = std::current_exception();
    }
    return R_NilValue;
  });
  if (err) std::rethrow_exception(err);
}

// nlmUnwindProtect() for unit tests: `mode` 1 throws Rcpp::stop() inside it,
// 2 raises an R error (a longjmp) inside it, anything else returns 0.
//[[Rcpp::export]]
int nlmUnwindProtectTest(int mode) {
  nlmUnwindProtect([&]() {
    if (mode == 1) Rcpp::stop("thrown inside unwindProtect()");
    if (mode == 2) Rf_error("R error inside unwindProtect()");
  });
  return 0;
}

// est="lbfgsb3c": value and gradient come from one sensitivity solve, cached
// by theta, so the paired fn/gr calls at a point cost one solve.  Any error
// (including an R longjmp, turned into an exception by unwindProtect) is held
// and rethrown after lbfgsb3Cts returns, so nothing unwinds through it.
static std::exception_ptr nlmLbfgsErr = nullptr;

// Test hook: when > 0, counts down the protected solves of nlmLbfgsFill() and
// throws a C++ exception inside the one that reaches 0.
static int nlmLbfgsThrowAt = 0;

// Sets nlmLbfgsFill()'s throw countdown (0 turns it off); returns the old one.
//[[Rcpp::export]]
int nlmLbfgsThrowTest(int at) {
  int old = nlmLbfgsThrowAt;
  nlmLbfgsThrowAt = at;
  return old;
}

static bool nlmLbfgsFill(int n, double *x) {
  if (nlmLbfgsErr) return false;
  try {
    arma::vec theta(x, n);
    if (!isThetaSame(theta)) {
      nlmUnwindProtect([&]() {
        if (nlmLbfgsThrowAt > 0 && --nlmLbfgsThrowAt == 0) {
          Rcpp::stop("thrown inside the lbfgsb3c solve");
        }
        arma::mat ret0 = nlmSolveGrad(theta);
        arma::vec saveVec(nlmOp.valSave, nlmOp.ntheta + 1, false, true);
        saveVec = (arma::sum(ret0, 0)).t();
        saveTheta(theta);
        nlmPrintFun(&theta[0], nlmOp.valSave[0]);
        scalePrintGrad(&(nlmOp.scale), nlmOp.grSave, iterTypeSens);
      });
      arma::vec saved(nlmOp.valSave, nlmOp.ntheta + 1, false, true);
      nlmStopNonFiniteGrad(saved);
    }
    return true;
  } catch (...) {
    nlmLbfgsErr = std::current_exception();
  }
  return false;
}

extern "C" double nlmLbfgsF(int n, double *x, void *ex) {
  (void)ex;
  if (!nlmLbfgsFill(n, x)) return NA_REAL;
  return nlmOp.valSave[0];
}

extern "C" void nlmLbfgsG(int n, double *x, double *g, void *ex) {
  (void)ex;
  if (!nlmLbfgsFill(n, x)) {
    std::fill_n(g, n, NA_REAL);
    return;
  }
  std::copy(nlmOp.grSave, nlmOp.grSave + n, g);
}

//[[Rcpp::export]]
List nlmLbfgsb3cFit(arma::vec &theta, NumericVector lower, NumericVector upper,
                    List control) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (nlmOp.solveType != solveType_grad) stop(_("incorrect solve type"));
  if (lbfgsb3Cts == NULL) {
    stop(_("est=\"lbfgsb3c\" needs lbfgsb3c >= 2024-3.6 (thread-safe lbfgsb3Cts)"));
  }
  int n = (int)theta.n_elem;
  if (n != (int)nlmOp.ntheta) stop(_("'theta' does not match the loaded problem"));
  if ((lower.size() != 1 && lower.size() != n) ||
      (upper.size() != 1 && upper.size() != n)) {
    stop(_("'lower'/'upper' must have length 1 or length(theta)"));
  }
  std::vector<double> x(theta.begin(), theta.end()), low(n), up(n), g(n, 0.0);
  std::vector<int> nbd(n);
  for (int i = 0; i < n; ++i) {
    low[i] = lower.size() == 1 ? lower[0] : lower[i];
    up[i] = upper.size() == 1 ? upper[0] : upper[i];
    // 0 unbounded, 1 lower only, 2 both, 3 upper only
    nbd[i] = R_FINITE(low[i]) ? 1 : 0;
    if (R_FINITE(up[i])) nbd[i] = 3 - nbd[i];
  }
  // Force a fresh solve at the start rather than reusing another fit's cache.
  std::fill_n(nlmOp.thetaSave, nlmOp.ntheta, NA_REAL);
  nlmLbfgsErr = nullptr;
  double fmin = NA_REAL;
  int fail = 0, fncount = 0, grcount = 0;
  lbfgsb3Cts(n, as<int>(control["lmm"]), x.data(), low.data(), up.data(),
             nbd.data(), &fmin, nlmLbfgsF, nlmLbfgsG, &fail, NULL,
             as<double>(control["factr"]), as<double>(control["pgtol"]),
             &fncount, &grcount, as<int>(control["maxit"]), NULL, 0, -1,
             as<double>(control["abstol"]), as<double>(control["reltol"]),
             g.data());
  if (nlmLbfgsErr) {
    std::exception_ptr err = nlmLbfgsErr;
    nlmLbfgsErr = nullptr;
    std::rethrow_exception(err);
  }
  return List::create(_["par"] = x, _["grad"] = g,
                      _["value"] = fncount > 0 ? fmin : NA_REAL,
                      _["counts"] = IntegerVector::create(fncount, grcount),
                      _["convergence"] = lbfgsbConvergence(fail),
                      _["message"] = lbfgsbTaskName(fail));
}

//[[Rcpp::export]]
List nlmTrustFit(arma::vec &theta, List control) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  // hessianMethod= state is only valid within a single trust_solve_c() run
  // (see nlmOptions' comment) -- reset here, not just at model load.
  nlmOp.trustHessMethod = control.containsElementNamed("hessianMethod") ?
    as<int>(control["hessianMethod"]) : trustHessFd;
  nlmOp.trustHasPrev = 0;
  nlmOp.trustHessQN.reset();
  nlmOp.trustThetaPrev.reset();
  nlmOp.trustGradPrev.reset();
  double rinit  = as<double>(control["rinit"]);
  double rmax   = as<double>(control["rmax"]);
  trust_options_t topts = trust_options_default(rinit, rmax);
  // Deliberately no parscale layer: .nlmScalePar() (R side) already IS the
  // scaling every nlm-family method (bobyqa included) optimizes in -- stacking
  // RcppTrust's own parscale on top would silently redefine what rinit/rmax
  // mean relative to that shared scale. Contrast with the per-subject eta
  // trust use (src/inner.cpp), where RcppTrust's parscale is that problem's
  // ONLY scaling mechanism.
  topts.has_parscale = 0;
  topts.parscale = NULL;
  topts.iterlim = as<int>(control["iterlim"]);
  topts.fterm = as<double>(control["fterm"]);
  topts.mterm = as<double>(control["mterm"]);

  trust_result_t tres;
  nlmTrustNaGrad = -1;
  trust_solve_c_ptr((int)nlmOp.ntheta, theta.memptr(), nlmTrustObjfun,
                     nullptr, &topts, &tres);
  if (nlmTrustNaGrad >= 0) {
    trust_result_free_ptr(&tres);
    nlmStopNonFiniteGradIdx(nlmTrustNaGrad);
  }
  bool converged = false, underConverged = false;
  int ntheta = (int)nlmOp.ntheta;
  NumericVector par(ntheta), grad(ntheta);
  NumericMatrix hess(ntheta, ntheta);
  double value = NA_REAL;
  if (tres.error >= 0 && tres.argument != NULL) {
    std::copy(tres.argument, tres.argument + ntheta, par.begin());
    value = tres.value;
    converged = (bool)tres.converged;
    if (tres.gradient != NULL) std::copy(tres.gradient, tres.gradient + ntheta, grad.begin());
    if (tres.gradient != NULL && tres.hessian != NULL) {
      std::copy(tres.hessian, tres.hessian + (size_t)ntheta*(size_t)ntheta, hess.begin());
      arma::mat H(tres.hessian, ntheta, ntheta);
      arma::vec g(tres.gradient, ntheta);
      arma::vec step;
      // Newton-decrement stationarity check: tres.converged alone can be a
      // false positive off RcppTrust's own internal step-size tolerance (the
      // same caveat already established for the per-subject eta trust use).
      // No parscale layer here, so the step is already in the SAME units
      // rmax uses -- no conversion needed, unlike the inner-eta version. A
      // singular/indefinite Hessian or a non-descent step leaves
      // tres.converged as the sole signal, rather than fabricating a verdict
      // from an unusable estimate.
      if (arma::solve(step, H, -g, arma::solve_opts::no_approx) &&
          arma::dot(g, step) < 0) {
        double pushDist = arma::norm(step);
        if (converged && pushDist > std::sqrt(topts.fterm)) {
          converged = false;
          underConverged = true;
        }
      }
    }
  }
  int errCode = tres.error;
  int iterations = tres.iterations;
  trust_result_free_ptr(&tres);
  return List::create(_["par"] = par, _["value"] = value, _["gradient"] = grad,
                       _["hessian"] = hess, _["converged"] = converged,
                       _["underConverged"] = underConverged,
                       _["iterations"] = iterations, _["error"] = errCode);
}

//[[Rcpp::export(".nTrustOuter")]]
int nTrustOuterGet() {
  return nlmOp.nTrustOuter.load(std::memory_order_relaxed);
}

//[[Rcpp::export]]
RObject nlmSolveSwitch(arma::vec &theta) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  NumericVector ret;
  switch(nlmOp.solveType) {
  case solveType_pred:
    ret = wrap(nlmSolveR(theta));
    nlmPrintFun(&theta[0], ret[0]);
    return ret;
  case solveType_grad:
    return nlmSolveGradR(theta);
  case solveType_hess:
    return nlmSolveGradHess(theta);
  }
  return R_NilValue;
}


// The objective and gradient at theta (column sums of nlmSolveGrad) into valSave/grSave,
// unless the cache holds them already; true when it solved.
static inline bool nlmSolveGradSaved(arma::vec &theta) {
  if (nlmSaved(theta, solveType_grad)) return false;
  arma::vec saveVec(nlmOp.valSave, nlmOp.ntheta + 1, false, true);
  saveVec = (arma::sum(nlmSolveGrad(theta), 0)).t();
  nlmStopNonFiniteGrad(saveVec);
  nlmOp.saveType = solveType_grad;
  saveTheta(theta);
  return true;
}

//[[Rcpp::export]]
NumericVector optimFunC(arma::vec &theta, bool grad=false) {
  if (!nlmOp.loaded) stop("'optim' problem not loaded");
  if (nlmOp.solveType == solveType_pred) {
    if (grad) stop(_("incorrect solve type"));
    NumericVector ret(1);
    ret[0] = nlmSolveR(theta);
    nlmPrintFun(&theta[0], ret[0]);
    return ret;
  }
  if (nlmSolveGradSaved(theta)) {
    nlmPrintFun(&theta[0], nlmOp.valSave[0]);
    scalePrintGrad(&(nlmOp.scale), nlmOp.grSave, iterTypeSens);
  }
  if (grad) return NumericVector(nlmOp.grSave, nlmOp.grSave + nlmOp.ntheta);
  return NumericVector::create(nlmOp.valSave[0]);
}

//[[Rcpp::export]]
NumericVector nlminbFunC(arma::vec &theta, int type) {
  if (!nlmOp.loaded) stop("'nlminb' problem not loaded");
  switch (type) {
  case solveType_pred:
    if (!nlmSaved(theta, solveType_pred)) {
      nlmOp.valSave[0] = nlmSolveR(theta);
      nlmOp.saveType = solveType_pred;
      saveTheta(theta);
      nlmPrintFun(&theta[0], nlmOp.valSave[0]);
    }
    return NumericVector::create(nlmOp.valSave[0]);
  case solveType_grad:
    // You have to solve the full system for the grad anyway
    if (nlmSolveGradSaved(theta)) scalePrintGrad(&(nlmOp.scale), nlmOp.grSave, iterTypeSens);
    return NumericVector(nlmOp.grSave, nlmOp.grSave + nlmOp.ntheta);
  case solveType_hess: {
    if (nlmSaved(theta, solveType_grad) && nlmOp.saveType == solveType_grad) {
      // Just add hessian
      arma::vec gr0(nlmOp.grSave, nlmOp.ntheta);
      mat H = nlmCalcHessian(gr0, theta);
      std::copy(H.begin(), H.end(), nlmOp.hSave);
      nlmOp.saveType = solveType_hess;
    } else if (!nlmSaved(theta, solveType_hess)) {
      // Calculate everything
      NumericVector attrRet = as<NumericVector>(nlmSolveGradHess(theta));
      saveTheta(theta);
      nlmOp.saveType = solveType_hess;
      nlmOp.valSave[0] = attrRet[0];
      NumericVector grad = as<NumericVector>(attrRet.attr("gradient"));
      std::copy(grad.begin(), grad.end(), nlmOp.grSave);
      NumericVector hess = as<NumericVector>(attrRet.attr("hessian"));
      std::copy(hess.begin(), hess.end(), nlmOp.hSave);
    }
    NumericVector ret(nlmOp.hSave, nlmOp.hSave + nlmOp.ntheta * nlmOp.ntheta);
    ret.attr("dim") = IntegerVector::create(nlmOp.ntheta, nlmOp.ntheta);
    return ret;
  }
  }
  stop("Couldn't find solution type: %d", type);
  return NumericVector::create(NA_REAL);
}

//[[Rcpp::export]]
RObject nlmPrintHeader() {
  scalePrintHeader(&(nlmOp.scale));
  return R_NilValue;
}

//[[Rcpp::export]]
RObject nlmWarnings() {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  if (nlmOp.naGrad.load(std::memory_order_relaxed)) {
    warning(_("NaN symbolic gradients were resolved with finite differences"));
  }
  if (nlmOp.naZero.load(std::memory_order_relaxed)) {
    warning(_("NaN/NA solved items were scored as a large objective (1e10)"));
  }
  if (nlmOp.reducedTol){
    if (nlmOp.stickyTol){
      warning(_("tolerances (atol/rtol) were increased (after %d bad solves) for some difficult ODE solving during the optimization.\ncan control with foceiControl(stickyRecalcN=)\nconsider increasing sigdig/atol/rtol changing initial estimates or changing the structural model"), nlmOp.stickyRecalcN);
    } else {
      warning(_("tolerances (atol/rtol) were temporarily increased for some difficult ODE solving during the optimization.\nconsider increasing sigdig/atol/rtol changing initial estimates or changing the structural model"));
    }
  }
  return R_NilValue;
}

//[[Rcpp::export]]
SEXP nlmCensInfo() {
  Rcpp::IntegerVector ret = Rcpp::IntegerVector::create(globalCensFlag + 1);
  ret.attr("class") = "factor";
  ret.attr("levels") = Rcpp::CharacterVector::create("No censoring",
                                                     "M2 censoring",
                                                     "M3 censoring",
                                                     "M2 and M3 censoring",
                                                     "M4 censoring",
                                                     "M2 and M4 censoring",
                                                     "M3 and M4 censoring",
                                                     "M2, M3 and M4 censoring");
  return ret;
}

//' Recover and finalize the resident nlm parameter history
//'
//' Returns the parameter history accumulated in the resident nlm scaling
//' struct (one row per iteration type per recorded evaluation) as a data
//' frame, and stops further recording/printing (\code{save} and \code{every}
//' are reset to 0).  Must be called while \code{.nlmSetupEnv()} is still
//' loaded -- i.e. before \code{.nlmFreeEnv()}.  Used by \code{.nlmFinalizeList}
//' for the standard nlm-family estimators and directly by externally-optimized
//' engines such as \code{babelmixr2}'s nlmer.
//'
//' @param p When \code{TRUE} (default) also print the final iteration line.
//'
//' @return A data frame of the recorded parameter history.
//'
//' @details This is an internal function and should not be called directly.
//'
//' @author Matthew L. Fidler
//' @keywords internal
//' @export
//[[Rcpp::export]]
RObject nlmGetParHist(bool p=true) {
  nlmOp.scale.save = 0;
  nlmOp.scale.every = 0;
  if (p) {
    scalePrintLine(nlmOp.scale.showOfv, min2(nlmOp.scale.npars, nlmOp.scale.ncol));
  }
  return scaleParHisDf(&(nlmOp.scale));
}


//[[Rcpp::export]]
RObject nlmAdjustCov(RObject CovIn, arma::vec theta) {
  if (!nlmOp.loaded) stop("'nlm' problem not loaded");
  // J = d(natural)/d(scaled) is diagonal: every scaling is per parameter
  arma::mat J(nlmOp.ntheta, nlmOp.ntheta, arma::fill::zeros);
  arma::mat Cov = as<arma::mat>(CovIn);
  for (int i = 0; i < nlmOp.ntheta; ++i) {
    J(i, i) = scaleAdjustGradScale(&(nlmOp.scale), 1.0, i);
  }
  Cov = J * Cov * J;
  RObject ret = wrap(Cov);
  ret.attr("dimnames") = CovIn.attr("dimnames");
  return ret;
}

// ===========================================================================
// nlm population-likelihood C API (#953): plain-C, non-throwing entry points
// over the nlmObjectiveSetup()-loaded problem, exposed as an external-pointer
// table _nlmixr2est_nlmPtrs() -- same idiom as _nlmixr2est_foceiPtrs.  The
// downstream contract lives in inst/include/nlmixr2estNlmPtr.h.  Everything
// crossing the DSO boundary is double*/int; no entry longjmps or lets an
// exception escape, so they are safe inside a sampler's log-density
// evaluation.

extern "C" int nlmixr2NlmApiVersion(void) {
  return 1; // NLMIXR2EST_NLM_API
}

extern "C" int nlmixr2NlmDims(int *ntheta, int *nobs, int *flags) {
  if (!nlmOp.loaded) return -1;
  if (ntheta != NULL) *ntheta = nlmOp.ntheta;
  if (nobs != NULL) *nobs = nlmOp.nobsTot;
  if (flags != NULL) {
    int f = 0;
    // 0x01 gradient model loaded (grad or hessian solve types)
    if (nlmOp.solveType == solveType_grad ||
        nlmOp.solveType == solveType_hess) f |= 0x01;
    // 0x02 identity (natural) scale: scaleTypeNone + normTypeConstant
    if (nlmOp.scale.scaleType == 5 && nlmOp.scale.normType == 6) f |= 0x02;
    // 0x04 some theta's sensitivity is finite-differenced
    if (nlmOp.needFD) f |= 0x04;
    *flags = f;
  }
  return 0;
}

extern "C" int nlmixr2NlmEval(const double *theta, int ntheta,
                              double *value, double *dTheta) {
  if (!nlmOp.loaded) return -1;
  if (!(nlmOp.solveType == solveType_grad ||
        nlmOp.solveType == solveType_hess)) return -2;
  if (ntheta != nlmOp.ntheta || theta == NULL ||
      value == NULL || dTheta == NULL) return -3;
  try {
    // determinism: clear the shared bad-solve flag so a previous rejected
    // point cannot leak into this one; the nlm path re-solves every subject
    // from its inits on each call (no per-subject caching), so the value is
    // a pure function of theta
    rx_solving_options *op = getSolvingOptions(rx);
    resetOpBadSolve(op);
    arma::vec th(ntheta);
    std::copy(theta, theta + ntheta, th.begin());
    arma::mat ret0 = nlmSolveGrad(th);
    arma::vec cs = (arma::sum(ret0, 0)).t();
    *value = cs[0];
    if (!cs.is_finite()) {
      // the nlm convention is MINUS log-likelihood: a failed solve is
      // infinitely BAD, so +Inf (the caller's lp = -value becomes -Inf);
      // zero the gradient so no partial per-subject sum leaks out
      *value = R_PosInf;
      for (int i = 0; i < ntheta; ++i) dTheta[i] = 0.0;
      return 1;
    }
    for (int i = 0; i < ntheta; ++i) dTheta[i] = cs[i + 1];
    // iteration print through the residency's own scale machinery, at the
    // control's print cadence, external gating so parHistData records
    // exactly the printed rows (a sampler makes ~1e5 evaluations)
    if (nlmOp.scale.every > 0) {
      // post-increment: the FIRST evaluation prints (immediate feedback),
      // then every `every`-th thereafter -- same cadence as
      // nlmixr2FoceiIterPrintRow
      if ((_nlmEvalPrintCn++) % nlmOp.scale.every == 0) {
        struct ScaleEveryGuard {
          scaling *s;
          int sv;
          ScaleEveryGuard(scaling *s_) : s(s_), sv(s_->every) { s->every = 1; }
          ~ScaleEveryGuard() { s->every = sv; }
        } guard(&(nlmOp.scale));
        scalePrintFun(&(nlmOp.scale), &th[0], cs[0]);
      }
    }
    return 0;
  } catch (...) {
    return -4;
  }
}

extern "C" SEXP _nlmixr2est_nlmPtrs(void) {
  const char *nm[3] = {"apiVersion", "dims", "eval"};
  DL_FUNC fn[3] = {(DL_FUNC) &nlmixr2NlmApiVersion,
                   (DL_FUNC) &nlmixr2NlmDims,
                   (DL_FUNC) &nlmixr2NlmEval};
  SEXP ret  = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP retN = PROTECT(Rf_allocVector(STRSXP, 3));
  for (int i = 0; i < 3; ++i) {
    SET_VECTOR_ELT(ret, i, R_MakeExternalPtrFn(fn[i], R_NilValue, R_NilValue));
    SET_STRING_ELT(retN, i, Rf_mkChar(nm[i]));
  }
  Rf_setAttrib(ret, R_NamesSymbol, retN);
  UNPROTECT(2);
  return ret;
}

// R-facing shims over the SAME C entry points, so the API is testable from
// testthat and usable as the finite-difference oracle without a downstream
// package in the picture.

//[[Rcpp::export]]
List nlmLikDims_() {
  int ntheta = 0, nobs = 0, flags = 0;
  int rc = nlmixr2NlmDims(&ntheta, &nobs, &flags);
  return List::create(_["status"] = rc, _["ntheta"] = ntheta,
                      _["nobs"] = nobs, _["flags"] = flags);
}

//[[Rcpp::export]]
List nlmLikEvalC_(NumericVector theta) {
  const int ntheta = theta.size();
  double value = NA_REAL;
  std::vector<double> g(ntheta, 0.0);
  int rc = nlmixr2NlmEval(&theta[0], ntheta, &value, g.data());
  if (rc < 0) stop("nlmixr2NlmEval failed with status %d", rc);
  return List::create(_["value"] = value, _["grad"] = g,
                      _["nBad"] = rc);
}

// Starts (on=TRUE) or ends tracking the lowest evaluation and polling the stop file.
//[[Rcpp::export(".nlmStopOn")]]
bool nlmStopOn_(bool on) {
  bool was = _nlmStopOn;
  _nlmStopOn = on;
  if (on) {
    _nlmStopBestF = R_PosInf;
    _nlmStopBestX.clear();
  }
  return was;
}

// The lowest evaluation since .nlmStopOn(TRUE), on the optimizer's scale; NULL if none.
//[[Rcpp::export(".nlmStopBest")]]
RObject nlmStopBest_() {
  if (_nlmStopBestX.empty()) return R_NilValue;
  return List::create(_["par"] = NumericVector(_nlmStopBestX.begin(), _nlmStopBestX.end()),
                      _["f"] = _nlmStopBestF);
}
