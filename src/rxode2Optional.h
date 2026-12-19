#ifndef NLMIXR2EST_RXODE2_OPTIONAL_H
#define NLMIXR2EST_RXODE2_OPTIONAL_H
// rxode2 entry points newer than the oldest rxode2 nlmixr2est supports (its
// DESCRIPTION).  Each is taken from rxode2's pointer table at load, by its
// slot and its name, only when the installed rxode2's table has it
// (iniRxode2Optional() in inner.cpp); otherwise it is NULL, and its callers
// keep the behaviour they have without it.  .rxode2Optional() says which ones
// the installed rxode2 has.  To add one: a typedef and an extern here, its
// definition and a row of rxode2OptionalSlots in inner.cpp.
#if defined(__cplusplus)
extern "C" {
#endif

  // setIndNewind() (slot 104): the newind the next calc_lhs of a subject reads.
  // Remove with test-dependency-workarounds.R's slot-104 block.
  typedef void (*nmSetIndNewind_t)(rx_solving_options_ind *ind, int newind);
  extern nmSetIndNewind_t nmSetIndNewind;

  // rxode2's output-record walk (slots 105-107) and keep columns / factor
  // templates (slots 108-112): the rows, dose columns and keep columns
  // rxSolve() lays out, for the pooled post-fit tables (tablePool.cpp).
  // Remove with test-dependency-workarounds.R's slot-105 block.
  typedef int (*nmDfWalkInit_t)(void *state, int stateSize, rx_solve *rx,
                                rx_solving_options_ind *ind, int doDose, int countOnly);
  extern nmDfWalkInit_t nmDfWalkInit;
  typedef int (*nmDfWalkStep_t)(void *state, int i, double *out, int nOut);
  extern nmDfWalkStep_t nmDfWalkStep;
  typedef void (*nmDfWalkDull_t)(const void *state, int *dull);
  extern nmDfWalkDull_t nmDfWalkDull;
  typedef int (*nmDfKeepSetup_t)(rx_solve *rx);
  extern nmDfKeepSetup_t nmDfKeepSetup;
  typedef int (*nmDfKeepFirst_t)(rx_solve *rx, int solveid);
  extern nmDfKeepFirst_t nmDfKeepFirst;
  typedef void (*nmDfKeepRow_t)(rx_solve *rx, rx_solving_options_ind *ind, int solveid,
                                int fid, int i, double t, double *out);
  extern nmDfKeepRow_t nmDfKeepRow;
  typedef SEXP (*nmDfKeepCols_t)(SEXP vals);
  extern nmDfKeepCols_t nmDfKeepCols;
  typedef SEXP (*nmDfLevels_t)(const char *item, rx_solve *rx, R_xlen_t nrow);
  extern nmDfLevels_t nmDfLevels;
  // rxDfSolveRefused() (slot 113): whether rxSolve() refuses the current solve
  // instead of returning it.  Remove with test-dependency-workarounds.R's
  // slot-113 block.
  typedef int (*nmDfSolveRefused_t)(rx_solve *rx);
  extern nmDfSolveRefused_t nmDfSolveRefused;
  // rxPeerSolvable() (slot 146): 1 when a peer model (its rxModelVars()) can be
  // solved through ind_solve() at `neq` states on the current solve, 0 when its
  // linCmt() layout differs from the installed model's.  Remove with
  // test-dependency-workarounds.R's slot-146 block.
  typedef int (*nmPeerSolvable_t)(SEXP mv, int neq);
  extern nmPeerSolvable_t nmPeerSolvable;

  // rxode2's discrete adjoint (slots 122, 123, 128, 129, 135, 136): the seeded reverse sweep over a solve's recorded
  // steps with pair quadratures, as the sweep Hessian (R/foceiHessianSweep.R) and the adjoint gradient
  // (R/foceiAdjoint.R) use it; slot 122 is a model's adjoint layout
  typedef int (*nmAdjLayout_t)(SEXP mv, int method, int *lay);
  extern nmAdjLayout_t nmAdjLayout;
  typedef void (*nmAdjLayoutSwap_t)(rx_solving_options *op, int *lay);
  extern nmAdjLayoutSwap_t nmAdjLayoutSwap;
  typedef void (*nmAdjJacSet_t)(t_dydt fn, int nComp, int nz, const int *row, const int *col);
  extern nmAdjJacSet_t nmAdjJacSet;
  typedef void (*nmAdjJac2Set_t)(const int *val, int nH, const int *h2, int nb, int nh, int nOut, int dep);
  extern nmAdjJac2Set_t nmAdjJac2Set;
  typedef int (*nmAdjSeedKFn_t)(int cSub, int pass, int nPrev, const double *grad, const double *pair,
                                const double *pairOut, int nObs, const double *tObs, const double *zObs,
                                int neq, int nBase, int np, double *cover, double *outSeed,
                                int *pairSet, void *ctx);
  typedef void (*nmAdjSeedKSet_t)(nmAdjSeedKFn_t fn, void *ctx, int kMax);
  extern nmAdjSeedKSet_t nmAdjSeedKSet;
  // The linCmt() costate sweep (slots 149, 150; rxode2's inst/include/rxode2LinCmtAdj.h): the callback runs after a
  // pure-linCmt subject's forward solve and calls nmLinCmtAdjGrad with its seed sets
  // The request is est's own copy of rxode2's rxLcAdjReq (rxode2LinCmtAdj.h): that header and its nSet / aSeed / g /
  // d2slot fields do not exist in the oldest rxode2 nlmixr2est supports, so the package must not name them at compile
  // time.  The copy only has to agree with the installed rxode2's layout, which .foceiLinCmtDriverOk() checks (an
  // rxode2 whose driver does not report the nSet and d2slot capabilities is declined before any request is built).
  typedef struct nmLcAdjReq_s {
    int ncmt, oral, trans;
    const double *th;
    int slotsTv;
    int nSet;
    int nObs;
    const int *obsRow;
    const double *wPred;
    int nLane;
    const int *lane;
    const double *wLane;
    int ncs;
    const double *dslot;
    int nDose;
    const int *doseRec;
    const int *doseInf;
    const double *dA, *dLag, *dRate, *dDur;
    int nEta;
    const double *aSeed;
    const double *g;
    const double *d2slot;
    double *grad;
    int why;
    const char *msg;
  } nmLcAdjReq;
  typedef void (*nmLinCmtAdjSet_t)(void *fn, void *ctx);
  extern nmLinCmtAdjSet_t nmLinCmtAdjSet;
  typedef int (*nmLinCmtAdjGrad_t)(void *ind, void *req);
  extern nmLinCmtAdjGrad_t nmLinCmtAdjGrad;
  typedef void (*nmAdjPairSet_t)(const int *tan, const int *par, const int *kind, int nDir, int nBase,
                                 int nRec, int nh, int nOut, int hess);
  extern nmAdjPairSet_t nmAdjPairSet;
  // The a-posteriori check of the liblsodaadj reversal (slots 138, 139): a subject whose reversal passed through steps
  // past the stability limit of their formula on a mode the error control ignores is only trusted when rxode2's check
  // verified it (the reversed d x / d eta equals the forward tangents of the same solve).  nmAdjCheckSet() gives rxode2
  // the tangent map (tan[l + nE * c] the recorded state holding d x_c / d eta_l, -1 none; par[l] the index of eta_l
  // among the quadrature parameters; nB recorded states; tan NULL clears it); without it such a subject comes back
  // refused.  nmAdjCheckStat() says how the last seeded solve's subjects fared: status[i] 0 no check needed, 1
  // verified, 2 failed, 3 needed it without check information, 4 unverified (check = FALSE); returns the number that
  // needed it.  Without the slots a subject that needs the check is refused, as before.
  typedef void (*nmAdjCheckSet_t)(const int *tan, const int *par, int nE, int nB);
  extern nmAdjCheckSet_t nmAdjCheckSet;
  typedef int (*nmAdjCheckStat_t)(int nsub, int *status);
  extern nmAdjCheckStat_t nmAdjCheckStat;

// rxode2.h's RXDF_* codes, for an rxode2 whose headers predate them (the
// slots above are then NULL and never called)
#ifndef RXDF_OUT_N
#define RXDF_BAD -2
#define RXDF_SKIP -1
#define RXDF_LHS 0
#define RXDF_ROW 1
#define RXDF_KNOT 2
#define RXDF_OUT_LHS_TIME 0
#define RXDF_OUT_TIME 1
#define RXDF_OUT_RESETNO 2
#define RXDF_OUT_EVID 3
#define RXDF_OUT_CMT 4
#define RXDF_OUT_SS 5
#define RXDF_OUT_AMT 6
#define RXDF_OUT_RATE 7
#define RXDF_OUT_DUR 8
#define RXDF_OUT_II 9
#define RXDF_OUT_SIMERR 10
#define RXDF_OUT_NEWIND 11
#define RXDF_OUT_N 12
#endif

#if defined(__cplusplus)
}
#endif
#endif
