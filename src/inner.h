#ifndef __INNER_H__
#define __INNER_H__
struct rxSolveF {
  //
  // std::string estStr;
  // std::string gradStr;
  // std::string obfStr;
  //
  t_dydt dydt = NULL;
  t_calc_jac calc_jac = NULL;
  t_calc_lhs calc_lhs = NULL;
  t_update_inis update_inis = NULL;
  t_dydt_lsoda_dum dydt_lsoda_dum = NULL;
  t_dydt_liblsoda dydt_liblsoda = NULL;
  t_jdum_lsoda jdum_lsoda = NULL;
  t_set_solve set_solve = NULL;
  t_get_solve get_solve = NULL;
  int global_jt = 2;
  int global_mf = 22;
  int global_debug = 0;
  // No neq here: the state count lives in the odeSwap registry (src/odeSwap.h),
  // which is what the pool decision reads.  The field that used to sit here was
  // written in four places and never read.
};

extern rxSolveF rxInner;
extern rxSolveF rxPred;
extern rxSolveF rxThetaSens;
extern rxSolveF rxHess2;
extern rxSolveF rxVaeOuter;
extern rxSolveF rxOuterNode;
extern rxSolveF rxOuterCov;
extern void rxUpdateFuns(SEXP trans, rxSolveF *inner);
extern void rxClearFuns(rxSolveF *inner);

// #958: count of impEStep per-sample theta-sensitivity reads that reused the
// E-step's own inner solve (no M-step re-solve).  odeSwapInfo_() exposes it as
// $impThetaSensHarvestN; tests assert it is > 0 when combSens+harvesting engage.
extern int impThetaSensHarvestN();
// Density-only likInner0() solves (#1704; odeSwapInfo_()$likDensityOnlyN).
int likDensityOnlyN();
#include "likInner0Trial.h"
// Completed pooled post-fit table solves (tablePool.cpp; odeSwapInfo_()$tablePoolSolveN).
long tablePoolSolveN();
extern rx_solve *rx;

#include "rxode2Optional.h"
#include <rxode2EventTranslate.h>

// rxode2's handleTlast() and its rx_solve, bound at load (iniRxode2Optional()
// in inner.cpp) so the walks never call getRxSolve_(), which writes the
// struct, from a thread
extern "C" {
  typedef void (*nmHandleTlast_t)(double *time, rx_solving_options_ind *ind);
  extern nmHandleTlast_t nmHandleTlast;
  extern rx_solve *nmRxGlobal;
}

// One subject's post-solve calc_lhs walk: `next` is the first record not yet
// replayed and `evidPrev` the EVID of the record before it.  Declare one per
// walk, after the subject's iniSubjectE().
struct LhsWalk {
  int next = 0;
  int evidPrev = 0;
};

// A record whose calc_lhs a walk runs without reading an observation: every
// other record rxode2's output walk runs it for (all but EVID 9), such as a
// dose, or the hidden EVID 8 record at a lagged dose's data time, where its
// covariates start.  lag() of a calculated variable and the linCmt()
// sensitivity carry step from record to record, so none may be left out.
static inline bool lhsWalkOnly(int evid) {
  return evid != 0 && evid != 9;
}

// Every lhs walk here calls this before a record's calc_lhs, with the
// record's index j, so the record sees what rxode2's own output walk
// (rxode2_df.cpp's rxDfWalkStep()) would show it:
//
// - newind: 1 at a subject's first record and 2 after it, left at 1 until a
//   record other than an EVID 9 one has passed.  An rxode2 without
//   setIndNewind() leaves it as it was (the NULL check goes with
//   test-dependency-workarounds.R's slot-104 block).
// - tlast/dosenum and the time shift: iniSubjectE() clears them, so every
//   record up to j is replayed, even in a walk that skips some: the record
//   after an EVID 3 shifts time back by maxShift, and a dose goes through
//   handleTlast().  Otherwise tad(), tlast() and dosenum() read NA (#1626).
static inline void lhsWalkRecord(rx_solving_options_ind *ind, int j, LhsWalk &w) {
  if (nmHandleTlast != NULL && w.next <= j) {
    for (int i = w.next; i <= j; ++i) {
      if (w.evidPrev == 3) ind->curShift -= nmRxGlobal->maxShift;
      int kk = getIndIx(ind, i);
      int evid = getIndEvid(ind, kk);
      w.evidPrev = evid;
      if (evid == 8 || !isDose(evid)) continue;
      setIndIdx(ind, i);
      getWh(evid, &(ind->wh), &(ind->cmt), &(ind->wh100), &(ind->whI), &(ind->wh0));
      double t = getTime(kk, ind);
      nmHandleTlast(&t, ind);
    }
    setIndIdx(ind, j);
    w.next = j + 1;
  }
  if (nmSetIndNewind == NULL) return;
  int newind = 1;
  for (int i = 0; i < j; ++i) {
    if (getIndEvid(ind, getIndIx(ind, i)) != 9) {
      newind = 2;
      break;
    }
  }
  nmSetIndNewind(ind, newind);
}
#endif
