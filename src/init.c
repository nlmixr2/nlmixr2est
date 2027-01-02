#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

#include "npde.h"
#include "cwres.h"
#include "res.h"
#include "ires.h"
#include "utilc.h"
#include "shrink.h"

/* Internal C calls, should not be called outside of C code. */
typedef void (*S_fp) (double *, double *);
extern void nelder_fn(S_fp func, int n, double *start, double *step,
                      int itmax, double ftol_rel, double rcoef, double ecoef, double ccoef,
                      int *iconv, int *it, int *nfcall, double *ynewlo, double *xmin,
                      int *iprint);

/* .Call calls */
extern SEXP neldermead_wrap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
/* extern SEXP n1qn1_wrap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP); */
extern SEXP _nlmixr2est_llik_binomial_c(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_impPropKernel_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_impQrPoints_(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_impSirIndex_(SEXP, SEXP, SEXP);

extern SEXP _nlmixr2est_llik_poisson(SEXP, SEXP);
extern SEXP _nlmixr2est_llik_normal(SEXP, SEXP);
extern SEXP _nlmixr2est_llik_betabinomial(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_llik_student_t(SEXP, SEXP);
extern SEXP _nlmixr2est_llik_beta(SEXP, SEXP);
extern SEXP _nlmixr2est_llik_neg_binomial(SEXP, SEXP);

// FOCEi
extern SEXP _nlmixr2est_nlmixr2Parameters(SEXP, SEXP);
extern SEXP _nlmixr2est_iwresAutocor_(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeEncoderFwdBwd(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeInnerSetup_(SEXP);
extern SEXP _nlmixr2est_vaeInnerUpdatePar_(SEXP, SEXP);
extern SEXP _nlmixr2est_vaeTrainCpp_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeClusterSwapOnly_(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeElboStepCpp_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeBestSubset_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeScoreSupports_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeDecoderPxz_(SEXP, SEXP);
extern SEXP _nlmixr2est_vaeDecoderSolveSubject_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeDecoderElboStep_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeInnerLik(SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeOuterSolve_(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiGradPooledSetupLoad_(SEXP);
extern SEXP _nlmixr2est_foceiLapChain(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLapCensPartials(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLapCensPartials4(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiGradPooledDirect_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_vaeInnerFree_(void);
extern SEXP _nlmixr2est_foceiDiffRows_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiDiffNaturalSize_(SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikLoad_(SEXP);
extern SEXP _nlmixr2est_censTailPartials_(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikUnload_(void);
extern SEXP _nlmixr2est_foceiFitRunning_(void);
extern SEXP _nlmixr2est_foceiLikSetTheta_(SEXP);
extern SEXP _nlmixr2est_foceiLikEval_(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikInnerObjective_(SEXP);
extern SEXP _nlmixr2est_foceiLikCondGrad_(SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikCondThetaGrad_(SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikCondBatchThetaGrad_(SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikDims_(void);
extern SEXP _nlmixr2est_foceiLikNMix_(void);
extern SEXP _nlmixr2est_foceiLikIterPrintStart_(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikIterPrintEnd_(void);
extern SEXP _nlmixr2est_foceiLagProbe_(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikRowTick_(SEXP, SEXP);
extern SEXP _nlmixr2est_foceiLikSetThetaC_(SEXP);
extern SEXP _nlmixr2est_foceiLikSetOmegaInvC_(SEXP);
extern SEXP _nlmixr2est_foceiLikThetaSensIdxC_(void);
extern SEXP _nlmixr2est_adviElboGrad_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_adviThetaSensInfo_(void);
extern SEXP _nlmixr2est_odeSwapInfo_(void);
extern SEXP _nlmixr2est_tablePoolFree_(void);
extern SEXP _nlmixr2est_tablePoolDeclare_(SEXP, SEXP);
extern SEXP _nlmixr2est_tablePoolRegister_(SEXP, SEXP);
extern SEXP _nlmixr2est_tablePoolSolve_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_tablePoolHasRxWalk_(void);
extern SEXP _nlmixr2est_tablePoolLevels_(SEXP);
extern SEXP _nlmixr2est_tablePoolSeedAdvance_(SEXP, SEXP);
extern SEXP _nlmixr2est_odeSwapEsNoteInstalled_(SEXP);
extern SEXP _nlmixr2est_odeSwapPlanFor_(SEXP, SEXP);
extern SEXP _nlmixr2est_odeSwapParLayoutFor_(SEXP, SEXP);
extern SEXP _nlmixr2est_odeSwapRetryTest_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_nmPoolLayoutProblem(SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_nmTextReads(SEXP, SEXP);
extern SEXP _nlmixr2est_adviElboGradFR_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _nlmixr2est_adviOptimize_(SEXP);

SEXP _nlmixr2est_foceiInnerLp(SEXP, SEXP);
SEXP _nlmixr2est_foceiLhsStoreN_(SEXP);
SEXP _nlmixr2est_foceiSubjectRFR_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_foceiRAllFR_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_foceiRAllFoceFR_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likInner(SEXP, SEXP);
SEXP _nlmixr2est_cholSE_(SEXP, SEXP);
SEXP _nlmixr2est_cholSEpd_(SEXP, SEXP);
SEXP _nlmixr2est_covAccept_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_covFullRepair_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_covProbeSolveTolSet_(void);
SEXP _nlmixr2est_covProbeSolveTolRestore_(SEXP);
SEXP _nlmixr2est_shi21CentralWrap(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_shi21SearchWrap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_shi21HessianWrap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_shi21RatioCensorSet(SEXP);
SEXP _nlmixr2est_shi21RatioTest(SEXP, SEXP);

SEXP _nlmixr2est_foceiOuterF(SEXP);
SEXP _nlmixr2est_nmStopFileSet_(SEXP);
SEXP _nlmixr2est_nmStopFileGet_(void);
SEXP _nlmixr2est_nmStopFilePoll_(void);
SEXP _nlmixr2est_omegaMapDerivs_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_nmStopFileRequested_(void);
SEXP _nlmixr2est_nmStopFileStopped_(void);
SEXP _nlmixr2est_nmStopTimeSet_(SEXP);
SEXP _nlmixr2est_nmStopActive_(void);
SEXP _nlmixr2est_nmStopTimedOut_(void);
SEXP _nlmixr2est_nmStopMessage_(void);
SEXP _nlmixr2est_nmStopFileConsume_(void);
SEXP _nlmixr2est_nlmStopOn_(SEXP);
SEXP _nlmixr2est_nlmStopBest_(void);
SEXP _nlmixr2est_foceiOuterRecord_(SEXP);
SEXP _nlmixr2est_foceiOuterHold_(SEXP);
SEXP _nlmixr2est_foceiOuterG(SEXP);
SEXP _nlmixr2est_foceiOuterH(SEXP, SEXP);
SEXP _nlmixr2est_foceiGradShareSweep(SEXP);
SEXP _nlmixr2est_foceiOuter(SEXP);
SEXP _nlmixr2est_sqrtm(SEXP);
SEXP _nlmixr2est_foceiFitCpp_(SEXP);
SEXP _nlmixr2est_lcHessThreadInit(SEXP);
SEXP _nlmixr2est_foceiCheckIndCounts_(SEXP);
SEXP _nlmixr2est_foceiIndEventCounts_(void);
SEXP _nlmixr2est_boxCox_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_iBoxCox_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_nlmixr2Gill83_(SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP);

SEXP _nlmixr2est_rxode2version4(SEXP);
SEXP _nlmixr2est_rxode2stateOde(SEXP);

SEXP _nlmixr2est_nlmixr2Grad_(SEXP, SEXP);
SEXP _nlmixr2est_nlmixr2Eval_(SEXP, SEXP);
SEXP _nlmixr2est_nlmixr2ParHist_(SEXP);
SEXP _nlmixr2est_nlmixr2Hess_(SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_nlmixr2Unscaled_(SEXP, SEXP);

SEXP _nlmixr2est_saem_fit(SEXP);
SEXP _nlmixr2est_saem_do_pred(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemPhi1RefineN_(void);
SEXP _nlmixr2est_saemPhi1AnalyticHessN_(void);
SEXP _nlmixr2est_saemFsaveRefresh_(void);
SEXP _nlmixr2est_saemGainFrozenSkipN_(void);
SEXP _nlmixr2est_saemSeedLayoutTest_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemAutoStopTest_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemPlateauTest_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemFormGTest(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemBurnTrendTest(SEXP, SEXP);
SEXP _nlmixr2est_saemGainsTest(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemNelderTest(SEXP, SEXP);
SEXP _nlmixr2est_boundedMin1DTest(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_newtonBoxStepTest(SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemPhi0NewtonN_(void);
SEXP _nlmixr2est_npRegressNewtonN_(void);
SEXP _nlmixr2est_npPosteriorFromLp_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_npThetaSensScore_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_npRegressTrial_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemPhi0NewtonCheck_(SEXP);
SEXP _nlmixr2est_saemPhi0RefBudget_(void);

SEXP _nlmixr2est_uninformativeEta(SEXP);

static const R_CMethodDef CEntries[] = {
  {NULL, NULL, 0}
};

SEXP _nlmixr2est_powerD(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_powerDLambda(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_powerDLambda2(SEXP, SEXP, SEXP, SEXP, SEXP);


SEXP _nlmixr2est_nlmixrExpandFdParNlme_(SEXP, SEXP);

SEXP _nlmixr2est_nmNearPDKeepDiag_(SEXP);
//SEXP _nlmixr2est_nmNearPD_()
SEXP _nlmixr2est_nmNearPD_(SEXP, SEXP, SEXP, SEXP, SEXP,
                           SEXP, SEXP, SEXP, SEXP, SEXP);

SEXP _nlmixr2est_filterNormalLikeAndDoses(SEXP, SEXP, SEXP);

SEXP _nlmixr2est_rxode2hasLlik(void);

SEXP _nlmixr2est_RcppExport_registerCCallable(void);

SEXP _nlmixr2est_nlmSetup(SEXP);
SEXP _nlmixr2est_nlmFree(void);
SEXP _nlmixr2est_nlmTrustFit(SEXP, SEXP);
SEXP _nlmixr2est_nlmLbfgsb3cFit(SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_nlmUnwindProtectTest(SEXP);
SEXP _nlmixr2est_nlmLbfgsThrowTest(SEXP);
SEXP _nlmixr2est_nTrustOuterGet(void);
SEXP _nlmixr2est_nlmerSolveGrad(SEXP, SEXP);
SEXP _nlmixr2est_nlmSolveR(SEXP);
SEXP _nlmixr2est_nlmSolveSwitch(SEXP);
SEXP _nlmixr2est_optimFunC(SEXP, SEXP);
SEXP _nlmixr2est_nlminbFunC(SEXP, SEXP);
SEXP _nlmixr2est_nlmWarnings(void);
SEXP _nlmixr2est_nlmCensInfo(void);
SEXP _nlmixr2est_censNormalLl(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

SEXP _nlmixr2est_nlmScalePar(SEXP);
SEXP _nlmixr2est_nlmUnscalePar(SEXP);

SEXP _nlmixr2est_nlsTbsScale(SEXP);
SEXP _nlmixr2est_solveGradNls(SEXP, SEXP);
SEXP _nlmixr2est_nlmGetScaleC(SEXP, SEXP);

SEXP _nlmixr2est_nlmAdjustCov(SEXP, SEXP);
SEXP _nlmixr2est_nlmSetScaleC(SEXP);
SEXP _nlmixr2est_nlmPenaltySetup_(SEXP, SEXP);
SEXP _nlmixr2est_nlmPrintHeader(void);
SEXP _nlmixr2est_nlmGetParHist(SEXP);

SEXP _nlmixr2est_iniLotriPtr(SEXP ptr);

SEXP _nlmixr2est_iniRxodePtrs(SEXP ptr);
SEXP _nlmixr2est_iniRxode2Optional(SEXP ptr);
SEXP _nlmixr2est_rxode2Optional(void);
SEXP _nlmixr2est_nmRxThreadIdTrack(SEXP on);
SEXP _nlmixr2est_esThreadShape(SEXP name);
SEXP _nlmixr2est_nmRxThreadIdMissTest(SEXP reset);

SEXP _nlmixr2est_iniN1qn1cPtrs(SEXP ptr);

SEXP _nlmixr2est_iniLbfgsb3ptr(SEXP ptr);

SEXP _nlmixr2est_iniRcppTrustPtrs(SEXP ptr);
SEXP _nlmixr2est_nTrustInnerGet(void);
SEXP _nlmixr2est_nHessianQNGet(void);
SEXP _nlmixr2est_foceiFinalOfvWorseR(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_foceiCalcGradGet(void);
SEXP _nlmixr2est_foceiEtaPolishWhyGet(void);
SEXP _nlmixr2est_foceiOuterDeclinedGet(void);

SEXP _rxode2version4(SEXP);
SEXP _nlmixr2est_rxode2stateOde(SEXP);
SEXP _nlmixr2est_npIpmBurke(SEXP);
SEXP _nlmixr2est_npBuildPsi(SEXP, SEXP);
SEXP _nlmixr2est_npBuildPsiTrial_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_npEndpointForCmt_(SEXP, SEXP);
SEXP _nlmixr2est_npSobolGrid_(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_npCondense_(SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_npagCycle_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_censRowPartials_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_npObjAtGamma_(SEXP, SEXP, SEXP);
SEXP _rxode2rxFixRes(SEXP, SEXP);

SEXP _nlmixr2est_registerTestContrib(void);
SEXP _nlmixr2est_removeTestContrib(void);
SEXP _nlmixr2est_getTestContrib(void);
SEXP _nlmixr2est_setTestContribAddLL(SEXP);
SEXP _nlmixr2est_setTestContribAddLLf(SEXP);
SEXP _nlmixr2est_setTestContribAddDEta(SEXP);
SEXP _nlmixr2est_setNnOuterFn(SEXP);
SEXP _nlmixr2est_likContribPtrs(void);
SEXP _nlmixr2est_likPenaltyBuiltin(SEXP);
SEXP _nlmixr2est_likPenaltyActivate(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likPenaltyDeactivate(void);
SEXP _nlmixr2est_likPenaltyThetaTr(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likPenaltyEval(SEXP, SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likPenaltyInfo(void);
SEXP _nlmixr2est_likPenaltySubjLL(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likPenaltyPop(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likPenaltyPopOmegaGrad(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_saemPenOmegaMstepTest(SEXP, SEXP, SEXP);
SEXP _nlmixr2est_likContribN(void);
SEXP _nlmixr2est_foceiPtrs(void);
SEXP _nlmixr2est_nlmPtrs(void);
SEXP _nlmixr2est_nlmLikDims_(void);
SEXP _nlmixr2est_nlmLikEvalC_(SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"_nlmixr2est_likContribPtrs", (DL_FUNC) &_nlmixr2est_likContribPtrs, 0},
  {"_nlmixr2est_likPenaltyBuiltin", (DL_FUNC) &_nlmixr2est_likPenaltyBuiltin, 1},
  {"_nlmixr2est_likPenaltyActivate", (DL_FUNC) &_nlmixr2est_likPenaltyActivate, 5},
  {"_nlmixr2est_likPenaltyDeactivate", (DL_FUNC) &_nlmixr2est_likPenaltyDeactivate, 0},
  {"_nlmixr2est_likPenaltyThetaTr", (DL_FUNC) &_nlmixr2est_likPenaltyThetaTr, 3},
  {"_nlmixr2est_likPenaltyEval", (DL_FUNC) &_nlmixr2est_likPenaltyEval, 4},
  {"_nlmixr2est_likPenaltyInfo", (DL_FUNC) &_nlmixr2est_likPenaltyInfo, 0},
  {"_nlmixr2est_likPenaltySubjLL", (DL_FUNC) &_nlmixr2est_likPenaltySubjLL, 3},
  {"_nlmixr2est_likPenaltyPop", (DL_FUNC) &_nlmixr2est_likPenaltyPop, 3},
  {"_nlmixr2est_likPenaltyPopOmegaGrad", (DL_FUNC) &_nlmixr2est_likPenaltyPopOmegaGrad, 3},
  {"_nlmixr2est_saemPenOmegaMstepTest", (DL_FUNC) &_nlmixr2est_saemPenOmegaMstepTest, 3},
  {"_nlmixr2est_likContribN", (DL_FUNC) &_nlmixr2est_likContribN, 0},
  {"_nlmixr2est_foceiPtrs", (DL_FUNC) &_nlmixr2est_foceiPtrs, 0},
  {"_nlmixr2est_nlmPtrs", (DL_FUNC) &_nlmixr2est_nlmPtrs, 0},
  {"_nlmixr2est_nlmLikDims_", (DL_FUNC) &_nlmixr2est_nlmLikDims_, 0},
  {"_nlmixr2est_nlmLikEvalC_", (DL_FUNC) &_nlmixr2est_nlmLikEvalC_, 1},
  {"_nlmixr2est_registerTestContrib", (DL_FUNC) &_nlmixr2est_registerTestContrib, 0},
  {"_nlmixr2est_removeTestContrib", (DL_FUNC) &_nlmixr2est_removeTestContrib, 0},
  {"_nlmixr2est_getTestContrib", (DL_FUNC) &_nlmixr2est_getTestContrib, 0},
  {"_nlmixr2est_setTestContribAddLL", (DL_FUNC) &_nlmixr2est_setTestContribAddLL, 1},
  {"_nlmixr2est_setTestContribAddLLf", (DL_FUNC) &_nlmixr2est_setTestContribAddLLf, 1},
  {"_nlmixr2est_setTestContribAddDEta", (DL_FUNC) &_nlmixr2est_setTestContribAddDEta, 1},
  {"_nlmixr2est_setNnOuterFn", (DL_FUNC) &_nlmixr2est_setNnOuterFn, 1},
  {"_nlmixr2est_impPropKernel_", (DL_FUNC) &_nlmixr2est_impPropKernel_, 7},
  {"_nlmixr2est_impQrPoints_", (DL_FUNC) &_nlmixr2est_impQrPoints_, 5},
  {"_nlmixr2est_impSirIndex_", (DL_FUNC) &_nlmixr2est_impSirIndex_, 3},
  {"_rxode2rxFixRes", (DL_FUNC) &_rxode2rxFixRes, 2},
  {"_rxode2version4", (DL_FUNC) &_rxode2version4, 1},
  {"_nlmixr2est_vaeEncoderFwdBwd", (DL_FUNC) &_nlmixr2est_vaeEncoderFwdBwd, 13},
  {"_nlmixr2est_vaeInnerSetup_", (DL_FUNC) &_nlmixr2est_vaeInnerSetup_, 1},
  {"_nlmixr2est_vaeInnerUpdatePar_", (DL_FUNC) &_nlmixr2est_vaeInnerUpdatePar_, 2},
  {"_nlmixr2est_vaeTrainCpp_", (DL_FUNC) &_nlmixr2est_vaeTrainCpp_, 11},
  {"_nlmixr2est_vaeClusterSwapOnly_", (DL_FUNC) &_nlmixr2est_vaeClusterSwapOnly_, 3},
  {"_nlmixr2est_vaeElboStepCpp_", (DL_FUNC) &_nlmixr2est_vaeElboStepCpp_, 11},
  {"_nlmixr2est_vaeBestSubset_", (DL_FUNC) &_nlmixr2est_vaeBestSubset_, 8},
  {"_nlmixr2est_vaeScoreSupports_", (DL_FUNC) &_nlmixr2est_vaeScoreSupports_, 8},
  {"_nlmixr2est_vaeDecoderPxz_", (DL_FUNC) &_nlmixr2est_vaeDecoderPxz_, 2},
  {"_nlmixr2est_vaeDecoderSolveSubject_", (DL_FUNC) &_nlmixr2est_vaeDecoderSolveSubject_, 6},
  {"_nlmixr2est_vaeDecoderElboStep_", (DL_FUNC) &_nlmixr2est_vaeDecoderElboStep_, 14},
  {"_nlmixr2est_vaeInnerLik", (DL_FUNC) &_nlmixr2est_vaeInnerLik, 4},
  {"_nlmixr2est_vaeOuterSolve_", (DL_FUNC) &_nlmixr2est_vaeOuterSolve_, 5},
  {"_nlmixr2est_foceiGradPooledSetupLoad_", (DL_FUNC) &_nlmixr2est_foceiGradPooledSetupLoad_, 1},
  {"_nlmixr2est_foceiLapChain", (DL_FUNC) &_nlmixr2est_foceiLapChain, 8},
  {"_nlmixr2est_foceiLapCensPartials", (DL_FUNC) &_nlmixr2est_foceiLapCensPartials, 10},
  {"_nlmixr2est_foceiLapCensPartials4", (DL_FUNC) &_nlmixr2est_foceiLapCensPartials4, 10},
  {"_nlmixr2est_foceiGradPooledDirect_", (DL_FUNC) &_nlmixr2est_foceiGradPooledDirect_, 6},
  {"_nlmixr2est_vaeInnerFree_", (DL_FUNC) &_nlmixr2est_vaeInnerFree_, 0},
  {"_nlmixr2est_foceiDiffRows_", (DL_FUNC) &_nlmixr2est_foceiDiffRows_, 9},
  {"_nlmixr2est_foceiDiffNaturalSize_", (DL_FUNC) &_nlmixr2est_foceiDiffNaturalSize_, 2},
  {"_nlmixr2est_censTailPartials_", (DL_FUNC) &_nlmixr2est_censTailPartials_, 5},
  {"_nlmixr2est_foceiLikLoad_", (DL_FUNC) &_nlmixr2est_foceiLikLoad_, 1},
  {"_nlmixr2est_foceiLikUnload_", (DL_FUNC) &_nlmixr2est_foceiLikUnload_, 0},
  {"_nlmixr2est_foceiFitRunning_", (DL_FUNC) &_nlmixr2est_foceiFitRunning_, 0},
  {"_nlmixr2est_foceiLikSetTheta_", (DL_FUNC) &_nlmixr2est_foceiLikSetTheta_, 1},
  {"_nlmixr2est_foceiLikEval_", (DL_FUNC) &_nlmixr2est_foceiLikEval_, 3},
  {"_nlmixr2est_foceiLikInnerObjective_", (DL_FUNC) &_nlmixr2est_foceiLikInnerObjective_, 1},
  {"_nlmixr2est_foceiLikCondGrad_", (DL_FUNC) &_nlmixr2est_foceiLikCondGrad_, 2},
  {"_nlmixr2est_foceiLikCondThetaGrad_", (DL_FUNC) &_nlmixr2est_foceiLikCondThetaGrad_, 2},
  {"_nlmixr2est_foceiLikCondBatchThetaGrad_", (DL_FUNC) &_nlmixr2est_foceiLikCondBatchThetaGrad_, 2},
  {"_nlmixr2est_foceiLikDims_", (DL_FUNC) &_nlmixr2est_foceiLikDims_, 0},
  {"_nlmixr2est_foceiLikNMix_", (DL_FUNC) &_nlmixr2est_foceiLikNMix_, 0},
  {"_nlmixr2est_foceiLikIterPrintStart_", (DL_FUNC) &_nlmixr2est_foceiLikIterPrintStart_, 5},
  {"_nlmixr2est_foceiLikIterPrintEnd_", (DL_FUNC) &_nlmixr2est_foceiLikIterPrintEnd_, 0},
  {"_nlmixr2est_foceiLagProbe_", (DL_FUNC) &_nlmixr2est_foceiLagProbe_, 3},
  {"_nlmixr2est_foceiLikRowTick_", (DL_FUNC) &_nlmixr2est_foceiLikRowTick_, 2},
  {"_nlmixr2est_foceiLikSetThetaC_", (DL_FUNC) &_nlmixr2est_foceiLikSetThetaC_, 1},
  {"_nlmixr2est_foceiLikSetOmegaInvC_", (DL_FUNC) &_nlmixr2est_foceiLikSetOmegaInvC_, 1},
  {"_nlmixr2est_foceiLikThetaSensIdxC_", (DL_FUNC) &_nlmixr2est_foceiLikThetaSensIdxC_, 0},
  {"_nlmixr2est_adviElboGrad_", (DL_FUNC) &_nlmixr2est_adviElboGrad_, 6},
  {"_nlmixr2est_adviThetaSensInfo_", (DL_FUNC) &_nlmixr2est_adviThetaSensInfo_, 0},
  {"_nlmixr2est_odeSwapInfo_", (DL_FUNC) &_nlmixr2est_odeSwapInfo_, 0},
  {"_nlmixr2est_tablePoolSeedAdvance_", (DL_FUNC) &_nlmixr2est_tablePoolSeedAdvance_, 2},
  {"_nlmixr2est_tablePoolFree_", (DL_FUNC) &_nlmixr2est_tablePoolFree_, 0},
  {"_nlmixr2est_tablePoolDeclare_", (DL_FUNC) &_nlmixr2est_tablePoolDeclare_, 2},
  {"_nlmixr2est_tablePoolRegister_", (DL_FUNC) &_nlmixr2est_tablePoolRegister_, 2},
  {"_nlmixr2est_tablePoolSolve_", (DL_FUNC) &_nlmixr2est_tablePoolSolve_, 10},
  {"_nlmixr2est_tablePoolHasRxWalk_", (DL_FUNC) &_nlmixr2est_tablePoolHasRxWalk_, 0},
  {"_nlmixr2est_tablePoolLevels_", (DL_FUNC) &_nlmixr2est_tablePoolLevels_, 1},
  {"_nlmixr2est_odeSwapEsNoteInstalled_", (DL_FUNC) &_nlmixr2est_odeSwapEsNoteInstalled_, 1},
  {"_nlmixr2est_odeSwapPlanFor_", (DL_FUNC) &_nlmixr2est_odeSwapPlanFor_, 2},
  {"_nlmixr2est_odeSwapParLayoutFor_", (DL_FUNC) &_nlmixr2est_odeSwapParLayoutFor_, 2},
  {"_nlmixr2est_odeSwapRetryTest_", (DL_FUNC) &_nlmixr2est_odeSwapRetryTest_, 7},
  {"_nlmixr2est_nmPoolLayoutProblem", (DL_FUNC) &_nlmixr2est_nmPoolLayoutProblem, 3},
  {"_nlmixr2est_nmTextReads", (DL_FUNC) &_nlmixr2est_nmTextReads, 2},
  {"_nlmixr2est_adviElboGradFR_", (DL_FUNC) &_nlmixr2est_adviElboGradFR_, 6},
  {"_nlmixr2est_adviOptimize_", (DL_FUNC) &_nlmixr2est_adviOptimize_, 1},
  {"_nlmixr2est_rxode2stateOde", (DL_FUNC) &_nlmixr2est_rxode2stateOde, 1},
  {"_nlmixr2est_iniLbfgsb3ptr", (DL_FUNC) &_nlmixr2est_iniLbfgsb3ptr, 1},
  {"_nlmixr2est_iniN1qn1cPtrs", (DL_FUNC) &_nlmixr2est_iniN1qn1cPtrs, 1},
  {"_nlmixr2est_iniRcppTrustPtrs", (DL_FUNC) &_nlmixr2est_iniRcppTrustPtrs, 1},
  {"_nlmixr2est_nTrustInnerGet", (DL_FUNC) &_nlmixr2est_nTrustInnerGet, 0},
  {"_nlmixr2est_nHessianQNGet", (DL_FUNC) &_nlmixr2est_nHessianQNGet, 0},
  {"_nlmixr2est_foceiFinalOfvWorseR", (DL_FUNC) &_nlmixr2est_foceiFinalOfvWorseR, 3},
  {"_nlmixr2est_foceiCalcGradGet", (DL_FUNC) &_nlmixr2est_foceiCalcGradGet, 0},
  {"_nlmixr2est_foceiEtaPolishWhyGet", (DL_FUNC) &_nlmixr2est_foceiEtaPolishWhyGet, 0},
  {"_nlmixr2est_foceiOuterDeclinedGet", (DL_FUNC) &_nlmixr2est_foceiOuterDeclinedGet, 0},
  {"_nlmixr2est_iniRxodePtrs", (DL_FUNC) &_nlmixr2est_iniRxodePtrs, 1},
  {"_nlmixr2est_iniRxode2Optional", (DL_FUNC) &_nlmixr2est_iniRxode2Optional, 1},
  {"_nlmixr2est_rxode2Optional", (DL_FUNC) &_nlmixr2est_rxode2Optional, 0},
  {"_nlmixr2est_nmRxThreadIdTrack", (DL_FUNC) &_nlmixr2est_nmRxThreadIdTrack, 1},
  {"_nlmixr2est_esThreadShape", (DL_FUNC) &_nlmixr2est_esThreadShape, 1},
  {"_nlmixr2est_nmRxThreadIdMissTest", (DL_FUNC) &_nlmixr2est_nmRxThreadIdMissTest, 1},
  {"_nlmixr2est_iniLotriPtr", (DL_FUNC) &_nlmixr2est_iniLotriPtr, 1},
  {"_nlmixr2est_uninformativeEta", (DL_FUNC) &_nlmixr2est_uninformativeEta, 1},
  {"_nlmixr2est_nlmGetParHist", (DL_FUNC) &_nlmixr2est_nlmGetParHist, 1},
  {"_nlmixr2est_nlmPrintHeader", (DL_FUNC) &_nlmixr2est_nlmPrintHeader, 0},
  {"_nlmixr2est_nlmSetScaleC", (DL_FUNC) &_nlmixr2est_nlmSetScaleC, 1},
  {"_nlmixr2est_nlmPenaltySetup_", (DL_FUNC) &_nlmixr2est_nlmPenaltySetup_, 2},
  {"_nlmixr2est_nlmAdjustCov", (DL_FUNC) &_nlmixr2est_nlmAdjustCov, 2},
  {"_nlmixr2est_nlmGetScaleC", (DL_FUNC) &_nlmixr2est_nlmGetScaleC, 2},
  {"_nlmixr2est_nlmScalePar", (DL_FUNC) &_nlmixr2est_nlmScalePar, 1},
  {"_nlmixr2est_nlmUnscalePar", (DL_FUNC) &_nlmixr2est_nlmUnscalePar, 1},
  {"_nlmixr2est_nlsTbsScale", (DL_FUNC) &_nlmixr2est_nlsTbsScale, 1},
  {"_nlmixr2est_solveGradNls", (DL_FUNC) &_nlmixr2est_solveGradNls, 2},
  {"_nlmixr2est_nlminbFunC", (DL_FUNC) &_nlmixr2est_nlminbFunC, 2},
  {"_nlmixr2est_nlmWarnings", (DL_FUNC) &_nlmixr2est_nlmWarnings, 0},
  {"_nlmixr2est_nlmCensInfo", (DL_FUNC) &_nlmixr2est_nlmCensInfo, 0},
  {"_nlmixr2est_censNormalLl", (DL_FUNC) &_nlmixr2est_censNormalLl, 6},
  {"_nlmixr2est_optimFunC", (DL_FUNC) &_nlmixr2est_optimFunC, 2},
  {"_nlmixr2est_nlmSolveSwitch", (DL_FUNC) &_nlmixr2est_nlmSolveSwitch, 1},
  {"_nlmixr2est_nlmSolveR", (DL_FUNC) &_nlmixr2est_nlmSolveR, 1},
  {"_nlmixr2est_nlmSetup", (DL_FUNC) &_nlmixr2est_nlmSetup, 1},
  {"_nlmixr2est_nlmerSolveGrad", (DL_FUNC) &_nlmixr2est_nlmerSolveGrad, 2},
  {"_nlmixr2est_nlmTrustFit", (DL_FUNC) &_nlmixr2est_nlmTrustFit, 2},
  {"_nlmixr2est_nlmLbfgsb3cFit", (DL_FUNC) &_nlmixr2est_nlmLbfgsb3cFit, 4},
  {"_nlmixr2est_nlmUnwindProtectTest", (DL_FUNC) &_nlmixr2est_nlmUnwindProtectTest, 1},
  {"_nlmixr2est_nlmLbfgsThrowTest", (DL_FUNC) &_nlmixr2est_nlmLbfgsThrowTest, 1},
  {"_nlmixr2est_nTrustOuterGet", (DL_FUNC) &_nlmixr2est_nTrustOuterGet, 0},
  {"_nlmixr2est_nlmFree", (DL_FUNC) &_nlmixr2est_nlmFree, 0},
  {"_nlmixr2est_RcppExport_registerCCallable", (DL_FUNC) &_nlmixr2est_RcppExport_registerCCallable, 0},
  {"_nlmixr2est_rxode2hasLlik", (DL_FUNC) &_nlmixr2est_rxode2hasLlik, 0},
  {"_nlmixr2est_filterNormalLikeAndDoses", (DL_FUNC) &_nlmixr2est_filterNormalLikeAndDoses, 3},
  {"neldermead_wrap",      (DL_FUNC) &neldermead_wrap,      11},
  /* {"n1qn1_wrap",           (DL_FUNC) &n1qn1_wrap,           13}, */
  {"_nlmixr2est_nlmixr2Parameters", (DL_FUNC) &_nlmixr2est_nlmixr2Parameters, 2},
  {"_nlmixr2est_iwresAutocor_", (DL_FUNC) &_nlmixr2est_iwresAutocor_, 3},
  // FOCEi
  {"_nlmixr2est_foceiInnerLp", (DL_FUNC) &_nlmixr2est_foceiInnerLp, 2},
  {"_nlmixr2est_foceiLhsStoreN_", (DL_FUNC) &_nlmixr2est_foceiLhsStoreN_, 1},
  {"_nlmixr2est_foceiSubjectRFR_", (DL_FUNC) &_nlmixr2est_foceiSubjectRFR_, 23},
  {"_nlmixr2est_foceiRAllFR_", (DL_FUNC) &_nlmixr2est_foceiRAllFR_, 25},
  {"_nlmixr2est_foceiRAllFoceFR_", (DL_FUNC) &_nlmixr2est_foceiRAllFoceFR_, 26},
  {"_nlmixr2est_cholSE_", (DL_FUNC) &_nlmixr2est_cholSE_, 2},
  {"_nlmixr2est_cholSEpd_", (DL_FUNC) &_nlmixr2est_cholSEpd_, 2},
  {"_nlmixr2est_covAccept_", (DL_FUNC) &_nlmixr2est_covAccept_, 3},
  {"_nlmixr2est_covFullRepair_", (DL_FUNC) &_nlmixr2est_covFullRepair_, 3},
  {"_nlmixr2est_covProbeSolveTolSet_", (DL_FUNC) &_nlmixr2est_covProbeSolveTolSet_, 0},
  {"_nlmixr2est_covProbeSolveTolRestore_", (DL_FUNC) &_nlmixr2est_covProbeSolveTolRestore_, 1},
  {"_nlmixr2est_shi21CentralWrap", (DL_FUNC) &_nlmixr2est_shi21CentralWrap, 5},
  {"_nlmixr2est_shi21SearchWrap", (DL_FUNC) &_nlmixr2est_shi21SearchWrap, 8},
  {"_nlmixr2est_shi21HessianWrap", (DL_FUNC) &_nlmixr2est_shi21HessianWrap, 6},
  {"_nlmixr2est_shi21RatioCensorSet", (DL_FUNC) &_nlmixr2est_shi21RatioCensorSet, 1},
  {"_nlmixr2est_shi21RatioTest", (DL_FUNC) &_nlmixr2est_shi21RatioTest, 2},
  {"_nlmixr2est_likInner", (DL_FUNC) &_nlmixr2est_likInner, 2},
  {"_nlmixr2est_foceiOuterF", (DL_FUNC) &_nlmixr2est_foceiOuterF, 1},
  {"_nlmixr2est_nmStopFileSet_", (DL_FUNC) &_nlmixr2est_nmStopFileSet_, 1},
  {"_nlmixr2est_nmStopFileGet_", (DL_FUNC) &_nlmixr2est_nmStopFileGet_, 0},
  {"_nlmixr2est_nmStopFilePoll_", (DL_FUNC) &_nlmixr2est_nmStopFilePoll_, 0},
  {"_nlmixr2est_nmStopFileRequested_", (DL_FUNC) &_nlmixr2est_nmStopFileRequested_, 0},
  {"_nlmixr2est_nmStopFileStopped_", (DL_FUNC) &_nlmixr2est_nmStopFileStopped_, 0},
  {"_nlmixr2est_nmStopTimeSet_", (DL_FUNC) &_nlmixr2est_nmStopTimeSet_, 1},
  {"_nlmixr2est_nmStopActive_", (DL_FUNC) &_nlmixr2est_nmStopActive_, 0},
  {"_nlmixr2est_nmStopTimedOut_", (DL_FUNC) &_nlmixr2est_nmStopTimedOut_, 0},
  {"_nlmixr2est_nmStopMessage_", (DL_FUNC) &_nlmixr2est_nmStopMessage_, 0},
  {"_nlmixr2est_nmStopFileConsume_", (DL_FUNC) &_nlmixr2est_nmStopFileConsume_, 0},
  {"_nlmixr2est_omegaMapDerivs_", (DL_FUNC) &_nlmixr2est_omegaMapDerivs_, 5},
  {"_nlmixr2est_nlmStopOn_", (DL_FUNC) &_nlmixr2est_nlmStopOn_, 1},
  {"_nlmixr2est_nlmStopBest_", (DL_FUNC) &_nlmixr2est_nlmStopBest_, 0},
  {"_nlmixr2est_foceiOuterRecord_", (DL_FUNC) &_nlmixr2est_foceiOuterRecord_, 1},
  {"_nlmixr2est_foceiOuterHold_", (DL_FUNC) &_nlmixr2est_foceiOuterHold_, 1},
  {"_nlmixr2est_foceiOuterG", (DL_FUNC) &_nlmixr2est_foceiOuterG, 1},
  {"_nlmixr2est_foceiOuterH", (DL_FUNC) &_nlmixr2est_foceiOuterH, 2},
  {"_nlmixr2est_foceiGradShareSweep", (DL_FUNC) &_nlmixr2est_foceiGradShareSweep, 1},
  {"_nlmixr2est_foceiOuter", (DL_FUNC) &_nlmixr2est_foceiOuter, 1},
  {"_nlmixr2est_sqrtm", (DL_FUNC) &_nlmixr2est_sqrtm, 1},
  {"_nlmixr2est_foceiFitCpp_", (DL_FUNC) &_nlmixr2est_foceiFitCpp_, 1},
  {"_nlmixr2est_lcHessThreadInit", (DL_FUNC) &_nlmixr2est_lcHessThreadInit, 1},
  {"_nlmixr2est_foceiCheckIndCounts_", (DL_FUNC) &_nlmixr2est_foceiCheckIndCounts_, 1},
  {"_nlmixr2est_foceiIndEventCounts_", (DL_FUNC) &_nlmixr2est_foceiIndEventCounts_, 0},
  {"_nlmixr2est_boxCox_", (DL_FUNC) &_nlmixr2est_boxCox_, 3},
  {"_nlmixr2est_iBoxCox_", (DL_FUNC) &_nlmixr2est_iBoxCox_, 3},
  {"_nlmixr2est_nlmixr2Gill83_", (DL_FUNC) &_nlmixr2est_nlmixr2Gill83_, 9},
  {"_nlmixr2est_nlmixr2Grad_", (DL_FUNC) &_nlmixr2est_nlmixr2Grad_, 2},
  {"_nlmixr2est_nlmixr2Eval_", (DL_FUNC) &_nlmixr2est_nlmixr2Eval_, 2},
  {"_nlmixr2est_nlmixr2ParHist_", (DL_FUNC) &_nlmixr2est_nlmixr2ParHist_, 1},
  {"_nlmixr2est_nlmixr2Hess_", (DL_FUNC) &_nlmixr2est_nlmixr2Hess_, 4},
  {"_nlmixr2est_nlmixr2Unscaled_", (DL_FUNC) &_nlmixr2est_nlmixr2Unscaled_, 2},
  {"_nlmixr2est_setSilentErr", (DL_FUNC) &_nlmixr2est_setSilentErr, 1},
  {"_nlmixr2est_saem_fit", (DL_FUNC) &_nlmixr2est_saem_fit, 1},
  {"_nlmixr2est_saem_do_pred", (DL_FUNC) &_nlmixr2est_saem_do_pred, 3},
  {"_nlmixr2est_saemPhi1RefineN_", (DL_FUNC) &_nlmixr2est_saemPhi1RefineN_, 0},
  {"_nlmixr2est_saemPhi1AnalyticHessN_", (DL_FUNC) &_nlmixr2est_saemPhi1AnalyticHessN_, 0},
  {"_nlmixr2est_saemFsaveRefresh_", (DL_FUNC) &_nlmixr2est_saemFsaveRefresh_, 0},
  {"_nlmixr2est_saemGainFrozenSkipN_", (DL_FUNC) &_nlmixr2est_saemGainFrozenSkipN_, 0},
  {"_nlmixr2est_saemSeedLayoutTest_", (DL_FUNC) &_nlmixr2est_saemSeedLayoutTest_, 12},
  {"_nlmixr2est_saemAutoStopTest_", (DL_FUNC) &_nlmixr2est_saemAutoStopTest_, 5},
  {"_nlmixr2est_saemPlateauTest_", (DL_FUNC) &_nlmixr2est_saemPlateauTest_, 5},
  {"_nlmixr2est_saemFormGTest", (DL_FUNC) &_nlmixr2est_saemFormGTest, 5},
  {"_nlmixr2est_saemBurnTrendTest", (DL_FUNC) &_nlmixr2est_saemBurnTrendTest, 2},
  {"_nlmixr2est_saemGainsTest", (DL_FUNC) &_nlmixr2est_saemGainsTest, 6},
  {"_nlmixr2est_saemNelderTest", (DL_FUNC) &_nlmixr2est_saemNelderTest, 2},
  {"_nlmixr2est_boundedMin1DTest", (DL_FUNC) &_nlmixr2est_boundedMin1DTest, 6},
  {"_nlmixr2est_newtonBoxStepTest", (DL_FUNC) &_nlmixr2est_newtonBoxStepTest, 4},
  {"_nlmixr2est_saemPhi0NewtonN_", (DL_FUNC) &_nlmixr2est_saemPhi0NewtonN_, 0},
  {"_nlmixr2est_npRegressNewtonN_", (DL_FUNC) &_nlmixr2est_npRegressNewtonN_, 0},
  {"_nlmixr2est_npPosteriorFromLp_", (DL_FUNC) &_nlmixr2est_npPosteriorFromLp_, 3},
  {"_nlmixr2est_npThetaSensScore_", (DL_FUNC) &_nlmixr2est_npThetaSensScore_, 5},
  {"_nlmixr2est_npRegressTrial_", (DL_FUNC) &_nlmixr2est_npRegressTrial_, 6},
  {"_nlmixr2est_saemPhi0NewtonCheck_", (DL_FUNC) &_nlmixr2est_saemPhi0NewtonCheck_, 1},
  {"_nlmixr2est_saemPhi0RefBudget_", (DL_FUNC) &_nlmixr2est_saemPhi0RefBudget_, 0},
  {"_nlmixr2est_powerD", (DL_FUNC) &_nlmixr2est_powerD, 5},
  {"_nlmixr2est_powerDLambda", (DL_FUNC) &_nlmixr2est_powerDLambda, 5},
  {"_nlmixr2est_powerDLambda2", (DL_FUNC) &_nlmixr2est_powerDLambda2, 5},
  {"_nlmixr2est_powerL", (DL_FUNC) &_nlmixr2est_powerL, 5},
  {"_nlmixr2est_trustBfgsUpdate", (DL_FUNC) &_nlmixr2est_trustBfgsUpdate, 3},
  {"_nlmixr2est_npdeCalc", (DL_FUNC) &_nlmixr2est_npdeCalc, 6},
  {"_nlmixr2est_npdeDecorrelate", (DL_FUNC) &_nlmixr2est_npdeDecorrelate, 2},
  {"_nlmixr2est_cwresCalc",  (DL_FUNC) &_nlmixr2est_cwresCalc, 12},
  {"_nlmixr2est_resCalc",  (DL_FUNC) &_nlmixr2est_resCalc, 12},
  {"_nlmixr2est_iresCalc", (DL_FUNC) &_nlmixr2est_iresCalc, 10},
  {"_nlmixr2est_calcShrinkOnly", (DL_FUNC) &_nlmixr2est_calcShrinkOnly, 3},
  {"_nlmixr2est_popResFinal", (DL_FUNC) &_nlmixr2est_popResFinal, 1},
  {"_nlmixr2est_nlmixrExpandFdParNlme_", (DL_FUNC) &_nlmixr2est_nlmixrExpandFdParNlme_, 2},
  {"_nlmixr2est_nmNearPD_", (DL_FUNC) &_nlmixr2est_nmNearPD_, 10},
  {"_nlmixr2est_nmNearPDKeepDiag_", (DL_FUNC) &_nlmixr2est_nmNearPDKeepDiag_, 1},
  {"_nlmixr2est_npIpmBurke", (DL_FUNC) &_nlmixr2est_npIpmBurke, 1},
  {"_nlmixr2est_npBuildPsi", (DL_FUNC) &_nlmixr2est_npBuildPsi, 2},
  {"_nlmixr2est_npBuildPsiTrial_", (DL_FUNC) &_nlmixr2est_npBuildPsiTrial_, 3},
  {"_nlmixr2est_npEndpointForCmt_", (DL_FUNC) &_nlmixr2est_npEndpointForCmt_, 2},
  {"_nlmixr2est_npSobolGrid_", (DL_FUNC) &_nlmixr2est_npSobolGrid_, 3},
  {"_nlmixr2est_npCondense_", (DL_FUNC) &_nlmixr2est_npCondense_, 4},
  {"_nlmixr2est_npagCycle_", (DL_FUNC) &_nlmixr2est_npagCycle_, 6},
  {"_nlmixr2est_censRowPartials_", (DL_FUNC) &_nlmixr2est_censRowPartials_, 6},
  {"_nlmixr2est_npObjAtGamma_", (DL_FUNC) &_nlmixr2est_npObjAtGamma_, 3},
  {NULL, NULL, 0}
};

extern _Thread_local int nmMainThread;
void R_init_nlmixr2est(DllInfo *dll)
{
  nmMainThread = 1;
  R_RegisterCCallable("nlmixr2est","nelder_fn", (DL_FUNC) &nelder_fn);
  R_registerRoutines(dll, CEntries, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, TRUE);
  R_forceSymbols(dll,FALSE);
}

void rxOptionsFreeFocei(void);
void nmTlsFreeAllC(void);
void R_unload_nlmixr2est(DllInfo *info){
  rxOptionsFreeFocei();
  nmTlsFreeAllC();
}
