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
// Completed pooled post-fit table solves (tablePool.cpp; odeSwapInfo_()$tablePoolSolveN).
long tablePoolSolveN();
extern rx_solve *rx;

#include "rxode2Optional.h"

// A model reads `newind` as 1 at a subject's first record and 2 after it.
// rxode2's own walk over the records for the fit's table (rxode2_df.cpp,
// addDosing = FALSE) leaves it at 1 until it has passed a record other than an
// EVID 9 one.  Every lhs walk here calls this
// before a record's calc_lhs, with the record's index j, so a walk that skips
// some records gives each the value rxode2's output would.  An rxode2 without
// setIndNewind() leaves the walks' newind as it was (the NULL check goes with
// test-dependency-workarounds.R's slot-104 block).
static inline void lhsWalkNewind(rx_solving_options_ind *ind, int j) {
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
