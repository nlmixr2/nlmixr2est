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
//
// `tRec`, when given, gets record j's time, read after a reset's time shift and
// before the record's own dose moves dosenum(); its alag() may read either.
static inline void lhsWalkRecord(rx_solving_options_ind *ind, int j, LhsWalk &w, double *tRec = NULL) {
  bool replay = nmHandleTlast != NULL && w.next <= j;
  if (tRec != NULL && !replay) *tRec = getTime(getIndIx(ind, j), ind);
  if (replay) {
    for (int i = w.next; i <= j; ++i) {
      if (w.evidPrev == 3) ind->curShift -= nmRxGlobal->maxShift;
      int kk = getIndIx(ind, i);
      int evid = getIndEvid(ind, kk);
      w.evidPrev = evid;
      if (tRec != NULL && i == j) {
        setIndIdx(ind, j);
        *tRec = getTime(kk, ind);
      }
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

// A subject's solved states together with the record order they are in.  Row j
// of ind->solve belongs to record ind->ix[j], and every solve sorts the records
// again: one at another parameter point (a finite difference leg, eta = 0)
// moves a dose past other records when the step moves its alag() there.  So
// states that are put back take their order with them.  Only with an rxode2 that
// sorts them again (see nmKeepRecordOrder): without it the order stays as the
// last solve left it, as before.
extern bool nmKeepRecordOrder;

struct IndSolveSnapshot {
  std::vector<double> rows, time;
  std::vector<int> ix;
  int ixds = 0;
  double curShift = 0.0;
  int nAll = 0; // records at save(), the doses the model pushed included
  bool pushed = false; // did the model push doses in the saved solve?

  bool empty() const { return rows.empty(); }

  // n is the number of state doubles to keep
  void save(rx_solving_options_ind *ind, size_t n) {
    const double *solve = getIndSolve(ind);
    rows.assign(solve, solve + n);
    nAll = ind->n_all_times;
    pushed = ind->n_all_times > ind->n_all_times_orig;
    if (!nmKeepRecordOrder) {
      ix.clear();
      return;
    }
    ix.assign(ind->ix, ind->ix + ind->n_all_times);
    time.assign(ind->timeThread, ind->timeThread + ind->n_all_times);
    ixds = ind->ixds;
    curShift = ind->curShift;
  }

  void restore(rx_solving_options_ind *ind) const {
    std::copy(rows.begin(), rows.end(), getIndSolve(ind));
    if (ix.empty()) return;
    // records pushed while solving only ever grow these buffers
    std::copy(ix.begin(), ix.end(), ind->ix);
    std::copy(time.begin(), time.end(), ind->timeThread);
    ind->n_all_times = (int)ix.size();
    ind->ixds = ixds;
    ind->curShift = curShift;
  }
};

// A snapshot has no dose amounts, so states with doses the model pushed cannot be frozen: another mixture component
// or a residual parameter in the dose changes them.  Such a residual step solves every candidate instead.
static inline bool nmSnapshotsPushed(const std::vector<IndSolveSnapshot> &cache) {
  for (const IndSolveSnapshot &c : cache) {
    if (c.pushed) return true;
  }
  return false;
}
#endif
