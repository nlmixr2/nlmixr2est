#ifndef nlmixr2est_imp_h
#define nlmixr2est_imp_h
// Thin numeric interface between the FOCEI inner machinery (inner.cpp) and the
// importance-sampling EM kernel (imp.cpp).  imp.cpp holds the IS/EM algorithm
// and works only with plain arma/double types -- it never sees the internal
// focei_options / focei_ind structs, which stay private to inner.cpp.
#include <RcppArmadillo.h>

// ---- implemented in inner.cpp (see the live op_focei / inds_focei state) ----

// Number of (base) subjects and number of etas in the current setup.
int impNsub();
int impNeta();

// TRUE when a transform-both-sides (log/boxCox) endpoint saw a non-positive
// (rxode2-floored) prediction during the last np fit; the np drivers warn on it.
bool impNpTbsDomainWarn();

// Importance-sampling controls carried on op_focei (set in foceiSetup_ from the
// impmap control): samples per subject, proposal-variance inflation gamma, and
// the solve's OpenMP core count.
int impNsample();
double impGammaProp();
int impCores();
int impSetSolveCores(int cores);   // override solve cores (returns previous); forces mixture EM serial
bool impPoolSizing();              // true when the pool is sized for the theta-sens model (force serial)

// 0.5 * log|Omega^-1| = -0.5 * log|Omega| (importance-sampling objective normalizer).
double impLogDetOmegaInv5();
double impEtaPriorHalf(const arma::vec& eta);
bool impCovReuseOn();
bool impIsFo();

// Maximum EM iterations (from the impmap control).
int impNiter();

// Omega diagonal parameterization ("sqrt"/"log"/"identity") for the EM Omega update.
std::string impDiagXform();

// Convergence controller / proposal-scale adaptation controls (from impmapControl):
double impIaccept();      // target effective-sample fraction that gamma adapts toward
int impMapIter();         // MAP-assist period in EM iterations; 0 = never re-center
int impNburn();           // burn-in EM iterations run before the nIter budget
bool impBurnFreezeOmega();// hold Omega at its starting value during burn-in
double impDf();           // proposal degrees of freedom (NONMEM DF); 0 = Gaussian
void impNsampleVecGet(std::vector<int>& out); // per-subject ISAMPLE (empty = use the scalar)
int impNobs(int id);      // observation count for subject id (AUTO's sparsity test)
bool impAutoEnabled();    // AUTO=1 equivalent: per-subject df / isample / iaccept
bool impAutoNonNormal();  // model not transformably normal (tutorial's "categorical" trigger)
bool impAutoNonmemSparse(); // apply the tutorial's nobs<neta df trigger unconditionally
int  impAutoDfPatience();   // non-improving iterations tolerated before withdrawing df
int  impCovCrossLegs();     // points per theta-theta cross term of the cov Hessian (2 or 4)
bool impGammaIndividual();// TRUE for gammaMethod="individual" (per-subject NONMEM gamma_i)
bool impGammaRuleTarget();// TRUE for gammaRule="target" (two-sided xi -> iaccept)
double impIscaleMin();    // lower bound for the adapted gamma
double impIscaleMax();    // upper bound for the adapted gamma
int impNconvWindow();     // trailing-iteration window for the convergence check
double impCtol();         // relative windowed-convergence tolerance (derived from sigdig if unset)

int impMuGroupN();                    // number of mu-referenced covariate groups (diagnostic)

// M-step helpers (the EM loop is in impOuter):
void impSetEta(int id, const arma::vec& eta);      // overwrite subject id's eta
void impGetEta(int id, arma::vec& eta);            // read subject id's eta
void impGetOmega(arma::mat& Om);                   // current Omega (for its zero pattern)
bool impIsImp();                                   // est="imp": no MAP search, proposal at conditional mean
bool impIsIts();                                   // est="its": E-step = MAP mode + inverse Hessian
double impUpdateMuThetas();                        // mu-referenced covariate regression (updateMuGroups)
void impMuInterceptStep();                         // simple mu intercept EM update (no covariates)
void impReMap();                                   // re-optimize all conditional modes (innerOpt)
// install new Omega; returns the etas whose variance it floored at 1e-6
std::vector<int> impSetOmega(const arma::mat& Omega, const std::string& diagXform);
void impWarnOmegaFloor(Rcpp::Environment e, const std::vector<int>& idx); // warn, naming them
void impSyncInitParToFullTheta();                  // sync optimizer reference to converged fullTheta
void impGetEstPar(arma::vec& par);                 // current estimated free-parameter vector (EM convergence)

// Run a single MAP pass over all subjects at the initial parameters (reuses the
// FOCEI posthoc path, foceiOuterFinal) and populate the fit environment `e`.
void impMapPass(Rcpp::Environment e);

// Copy subject `id`'s current MAP mode (eta, length neta) into `mode`.
void impGetMode(int id, arma::vec& mode);

// Eta Hessian of the negative inner joint objective at subject `id`'s mode
// (the FOCEI Laplace information matrix; positive-definite at the mode).
// Returns false if the solve/Hessian could not be formed.
bool impGetHessian(int id, arma::mat& H);

// Joint log-density log(pi_i(eta)) = log(l(y_i|phi,theta) * h(eta|Omega)) at an
// arbitrary eta for subject `id` (the importance-sampling weight numerator).
// `mode` picks the model solved: the inner model (impLikFull), the pred-only
// model (impLikPred, nothing reads the solve afterwards) or the theta-sensitivity
// model (impLikThetaSens, the E-step harvest reads it).
enum { impLikFull = 0, impLikPred = 1, impLikThetaSens = 2 };
double impEvalJointLik(const arma::vec& eta, int id, int mode = impLikFull);

// Whether impLikThetaSens can be used: the separate theta-sensitivity model is
// loaded and the density needs nothing only the inner model has.
bool impThetaSensDensityOk();

// Accumulate subject `id`'s IS-weighted score (into `g`, length nSens) and
// Gauss-Newton Hessian (into `H`, nSens x nSens) for the non-mu structural
// thetas, from its samples `S` (nsamp x neta) and normalized weights `zk`.
void impThetaScore(int id, const arma::mat& S, const arma::vec& zk,
                   arma::vec& g, arma::mat& H);

// Split of impThetaScore into its solve-heavy half (impThetaSensCollect) and its
// cheap arithmetic accumulation (impThetaAccumOne), so the M-step can collect
// every subject's per-sample sensitivity outputs in parallel and then accumulate
// the score/Hessian serially in the original order -- keeping the summed g/H
// bit-identical to the serial loop.  Per-sample theta-sensitivity outputs for one
// subject: f, V, d(f)/d(theta), d(V)/d(theta) per sample plus the subject-constant
// DV / censoring vectors.
struct impThetaSensData {
  int nobs = 0;
  std::vector<double> dvv, limv;
  std::vector<int> censv;
  std::vector<int> distv;               // [nobs] per-obs distribution: rxDistributionNorm (f/V score) vs general LL (rx_pred_ IS the ll)
  std::vector<arma::vec> fvec, Vvec;    // [nsamp], each length nobs
  std::vector<arma::mat> dfmat, dVmat;  // [nsamp], each nobs x nSens
  std::vector<char> sampleOk;           // [nsamp], 0 = drop this sample
  // d(transformed DV)/d(theta) and d(transformed LIMIT)/d(theta), nobs x nSens.
  // Empty unless the transform-both-sides lambda is itself estimated (#949): then
  // the residual err = h(y; lambda) - h(f; lambda) moves on BOTH sides, and the
  // DV side is applied here because the sensitivity model never sees the DV.
  arma::mat ddvmat, dlimmat;
};
// reuseSolve (#958): the caller has JUST solved the combined inner model at
// this exact (theta, eta) point on this thread (single-sample case), so the
// read pass consumes that solution instead of re-solving.
void impThetaSensCollect(int id, const arma::mat& S, impThetaSensData& out,
                         bool reuseSolve = false);
void impThetaAccumOne(const impThetaSensData& c, const arma::vec& zk,
                      arma::vec& g, arma::mat& H);

// Parallel theta-sensitivity solve scope for the M-step (implemented in inner.cpp):
// only parallelize when the solve method is thread-safe (liblsoda); bracket the
// parallel region with impInnerParallelOn/Off (the inner-parallel flag that defers
// worker-thread R-API warnings).  Neither changes the numeric solve.
bool impMStepParallelOk();
void impInnerParallelOn();
void impInnerParallelOff();

// Number of non-mu structural thetas (the length of impThetaSensIdx).
int impThetaSensN();

// One-step MAP (Newton/Fisher-scoring) correction: folds the ini({}) prior's
// score/curvature for the non-mu structural thetas into the data-only score
// `g`/information `H` impThetaAccumOne() already accumulated (post-/nsub),
// before the caller's arma::solve(step, H, g).  No-op when there is no
// prior.  See src/inner.cpp for the sign convention and derivation.
void impPriorStructThetaCorrect(int nsub, arma::vec& g, arma::mat& H);

// MAP correction for the Omega EM moment-average update: `Omega` on entry
// is the plain ML moment average (mean_i(eta_i*eta_i' + condVar_i), BEFORE
// the caller's structure mask/fixed-row restore); corrected toward the
// prior in place (exact conjugate update for an invWishart term, a one-step
// Fisher-scoring correction otherwise).  No-op when there is no prior
// touching omega.  See src/inner.cpp for the derivation.
void impPriorOmegaCorrect(arma::mat& Omega, int nsub);
// population likelihood penalty in the omega M-step (inner.cpp)
bool impPenOmegaCorrect(arma::mat &Omega, int nsub, const arma::mat &omMask,
                        const std::vector<int> &omFixedEta, const arma::mat &Om0);

// Whether the combined eta+theta sensitivity build (#958) is loaded -- the
// INNER model carries the theta columns, so impEStep's harvest path applies.
bool impCombSensEnabled();
bool impSensMuRegressed(int s);  // its theta is moved by updateMuGroups
int impThetaSensEsSlot();   // event-sensitivity slot of the theta-sens columns

// Whether subject id's last impEvalJointLik() call solved the INNER model
// itself (TRUE) rather than falling back to the pred-model FD path (FALSE, in
// which case ind->solve does not hold the inner model's trajectory and a
// combSens harvest must not reuse it).
bool impLastInnerSolveUsable(int id);

// Count a successful impEStep harvest read (odeSwapInfo_()$impThetaSensHarvestN).
void impThetaSensHarvestTick();

// 0-based eta indices whose Omega diagonal is fixed (held across the EM update).
void impGetOmegaFixedEta(std::vector<int>& idx);

// Iteration print + parameter-history via the shared scale.h machinery.
void impIterPrintStart();                        // configure/reset op_focei.scale + print header
void impIterPrintRow(arma::vec& par, double obj);// record + (throttled) print one EM iteration
void impIterPrintGet(Rcpp::Environment e);       // closing rule + stash e$parHistData

// ---- mixture (sub-population) support ----
int impNmix();                                     // number of components (1 if none)
double impMixProb(int j);                          // population proportion of component j (0-based)
void impUpdateMixProbs();                          // recompute mixProb from the mix() proportion thetas (npag/npb setup)
void impSetMixThetas(const arma::vec& theta);      // install absolute mixture-proportion thetas (EM) + recompute proportions
void npMixEMUpdate(const arma::mat& etaPoints, const arma::vec& lam, int cores); // EM update of the mixture proportions (support/weights fixed)
void npbSampleMixProbs(const arma::mat& subEta, double alpha0, uint32_t seed);     // npb Gibbs: Dirichlet draw of the mixture proportions
double impMixLogSumExp(const std::vector<double>& ll);  // log(sum_m p_m exp(ll[m])); R_NegInf if nothing finite

// ---- Monte-Carlo covariance support (implemented in inner.cpp) ----
int impNtheta();                                   // number of thetas
bool impCovEnabled();                              // whether impCov=TRUE was requested
bool impFrozen();                                  // E-steps only, at the supplied parameters

// ---- quasi-random (QRPEM) + SIR controls (from impmapControl) ----
bool impQrEnabled();                               // qr=TRUE: Sobol importance samples
bool impQrShiftEnabled();                          // Cranley-Patterson shift randomization
bool impQrRefreshEnabled();                        // redraw the shift each iteration
int impQrScramble();                               // 0 none, 1 Owen, 2 linear matrix
int impProposalType();                             // 0 auto, 1 normal, 2 t, 3 laplace, 4 mixture
void impPropMixGet(std::vector<double>& c, std::vector<double>& w); // mixture scales/weights
bool impSirEnabled();                              // sir=TRUE: SIR-accelerated theta M-step
int impSirN();                                     // SIR resampled points per subject
int impBaseSeed();                                 // base seed for the per-(iter,subject) streams
void impGetCovParList(std::vector<int>& idx);      // fullTheta index of every free param (fixedTrans order)
double impGetFullThetaVal(int idx);                // current value of fullTheta[idx]
void impSetThetaAll(int idx, double val);          // set fullTheta[idx] on every subject (FD perturb)
void impZeroVarReset();                            // forget the variances of 0 seen by likInner0
bool impZeroVarSeen();                             // did likInner0 take a variance of 0 as 1 since?
void impForceResolve(int id);                      // force likInner0 to re-solve subject id
double impGetOmegaThetaVal(int m);                 // current value of Omega free parameter m
void impSetOmegaThetaAll(int m, double val);       // set Omega free param m + rebuild omegaInv/logdet
// d(Omega)/d(p_m) for every Omega parameter p_m = fullTheta[ntheta + m] at the
// current estimate (element m of the list is an neta x neta matrix), from the
// chol(Omega^-1) parameterization the inner problem uses.
Rcpp::List impOmegaParDeriv();

// The per-observation log-likelihoods the fit reports (addLlikObs) are those of the
// final objective at the estimates, and every covariance evaluation rewrites them:
// saved on construction, put back on destruction.
struct CovLlikObsGuard {
  std::vector<double> sav;
  CovLlikObsGuard();
  ~CovLlikObsGuard();
};

// Clear the persistent inner neqOverride (multi-endpoint pool) at fit end so it
// does not leak into a subsequent fit sharing the global solve context.
void impClearInnerNeqOverride();
// Apply a Newton step: add `step` (length nSens) to the non-mu structural thetas
// and propagate to the full parameter vector.
void impUpdateStructThetas(const arma::vec& step);
double impStructStepRel(const arma::vec& step);
// The box a Newton step on those thetas may take inside the ini() bounds.
void impStructStepBox(arma::vec& lo, arma::vec& hi);

// ---- implemented in imp.cpp ----

// Monte-Carlo observed-information covariance for the estimated thetas: FD
// Hessian of the importance-sampling -2LL over fixed (common-random-number)
// samples.  Stashes impCovTheta / impSeTheta / impCovThetaIdx on `e`.
// (declared in imp.cpp, which owns the impProp proposal type; not called
// outside that translation unit)
bool impCovProgress();                             // draw the cov-step progress bar?

// Importance-sampling EM driver; called from foceiFitCpp_ when est=="impmap"
// (in place of foceiOuter).  Module M1: a single MAP pass plus per-subject
// mode/Hessian/likelihood collection into `e`.
void impOuter(Rcpp::Environment e);

#endif // nlmixr2est_imp_h
