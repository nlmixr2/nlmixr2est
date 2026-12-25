#' Control Options for SAEM
#'
#' @param seed Random Seed for SAEM step.  (Needs to be set for
#'     reproducibility.)  By default this is 99.
#'
#' @param nBurn Number of iterations in the first phase, ie the  MCMC/Stochastic Approximation
#'     steps. This is equivalent to Monolix's \code{K_0} or \code{K_b}.
#'     \code{"auto"} ends the burn-in once no parameter still trends (see
#'     \code{nBurnMin}).
#'
#' @param nBurnMin,nBurnMax With \code{nBurn = "auto"}, the shortest and
#'     longest burn-in.  From \code{nBurnMin} on, the burn-in ends at the first
#'     iteration where no theta, log omega variance, omega correlation or log
#'     residual scale trends over the last 100 iterations (a slope t-test on 5
#'     batch means, two-sided 5\%).  A burn-in that reaches \code{nBurnMax}
#'     names the parameters still trending in \code{$runInfo}; the burn-in
#'     length used is noted there too.  The phases set as a fraction of the
#'     burn-in (\code{perSa}, \code{perNoCor}, \code{perFixOmega},
#'     \code{perFixResid}) are fractions of \code{nBurnMin}.
#'
#' @param nEm Number of iterations in the Expectation-Maximization
#'     (EM) Step. This is equivalent to Monolix's \code{K_1}.
#'
#' @param emStepExp Step-size exponent of the EM phase: the k-th EM iteration
#'     moves the parameters by \code{1/(k + 1)^emStepExp} of the way to their
#'     new estimate (\code{1/k^emStepExp} when \code{nBurn = 0}); the burn-in
#'     always takes the full step.  Default 1; Monolix uses 0.7, which decays
#'     more slowly.  Must be in (0.5, 1] for the stochastic approximation to
#'     converge.
#'
#' @param autoStop Boolean (default `FALSE`); stop the EM phase early once the
#'   parameter trajectory is stationary.  The window only sees EM iterations
#'   (after `nBurn`; when the non-mu thetas are sampled, as with
#'   `nonMuTheta = "eta"` or `nonMuThetaStart = "half"`, also after their
#'   variance annealing starts at half of `nBurn + nEm`), so `nEm` becomes a
#'   maximum.  A `covMethod="sa"` covariance
#'   phase still runs at the stopped estimate.  The stop is recorded in
#'   `fit$saemAutoStop`.
#'
#' @param stopWindow Number of recent EM iterates `autoStop` compares; the
#'   older half mean is compared with the newer half mean.
#'
#' @param stopConsecutive Number of consecutive stationary windows needed to
#'   stop.
#'
#' @param saCovAutoStop Boolean (default `TRUE`); stop the `covMethod="sa"`
#'   covariance phase early once the diagonal of its running Fisher information
#'   passes the same window test (`stopWindow`, `stopConsecutive`, `stopRtol`,
#'   `stopAtol`), so `nSaCov` becomes a maximum.  The stop is recorded in
#'   `fit$saemSaCovStop`.
#'
#' @param stopRtol,stopAtol Relative and absolute drift tolerances.  A
#'   parameter is stationary when its half-mean drift is at most
#'   `max(stopAtol, stopRtol * max(1, |older mean|), 2 * mcse)`, where `mcse`
#'   is the Monte-Carlo standard error of the drift estimated from the window.
#'
#' @param plateauStop When \code{TRUE}, end the EM phase early once every
#'   estimated theta, omega and residual parameter has plateaued; the fit's
#'   run information notes the stop iteration.  Default \code{FALSE}.
#'
#' @param plateauWindow Number of EM iterations the plateau must span.
#'
#' @param plateauTol Largest relative change (range over the window divided by
#'   the parameter's magnitude) allowed for every parameter at a plateau.
#'   Thetas below 1 in magnitude use the absolute change.
#'
#' @param plateauMinFrac Fraction of the \code{nEm} iterations that always run
#'   before a plateau can stop the EM phase.
#'
#' @param nmc Number of Markov Chains.  The default \code{"auto"} uses 3
#'     chains for 25 subjects or fewer, sparse sampling (see
#'     \code{rxode2::rxSparseRich()}; the sparsest endpoint decides), a
#'     \code{mix()} model or residual parameters sampled through temporary
#'     etas, 1 for 50 or more richly sampled subjects, and 2 otherwise.
#'     \code{"monolix"} uses Monolix's automatic rule, \code{ceiling(50 / N)}
#'     chains for \code{N} subjects.  A number fixes the chain count.  More
#'     chains make the MC integration more accurate at the cost of more
#'     computation.  In Monolix this is equivalent to \code{L}.
#'
#' @param nmcEm Number of Markov chains kept after the burn-in: the burn-in
#'     runs `nmc` chains, then the EM phase and any `"sa"` covariance phase
#'     keep the first `nmcEm`.  `NULL` (default) keeps `nmc`.  Must not
#'     exceed a numeric `nmc`; with `"auto"` or `"monolix"` it is capped at
#'     the chain count chosen for the data.  Ignored for mixture models.
#'
#' @param nu This is a vector of 3 integers. They represent the
#'     numbers of transitions of the three different kernels used in
#'     the Hasting-Metropolis algorithm.  The default value is \code{c(2,2,2)},
#'     representing 40 for each transition initially (each value is
#'     multiplied by `nuFirst`).  When unset, a residual error model that depends on
#'     an eta uses \code{c(4,4,4)}, since its chains mix more slowly.
#'
#'     The first value represents the initial number of multi-variate
#'     Gibbs samples are taken from a normal distribution.
#'
#'     The second value represents the number of uni-variate, or multi-
#'     dimensional random walk Gibbs samples are taken.
#'
#'     The third value represents the number of bootstrap/reshuffling or
#'     uni-dimensional random samples are taken.
#'
#' @param nuFirst Multiplier of every kernel's transitions (`nu`) in the
#'     first iteration only, between 1 and 1000; default `20`.  Lowering it
#'     shortens the first iteration, which costs about `nuFirst` ordinary ones.
#'
#' @param nu1B Sweeps per iteration of NONMEM's proposal kernel mode 1B
#'     (`ISAMPLE_M1B`), run after the first kernel: independence proposals
#'     from each subject's running conditional mean and covariance of its
#'     random effects.  `0` (default) turns it off.
#'
#' @param nb1B Iteration at which `nu1B` starts, once the subjects' moments
#'     have accumulated (NONMEM starts after the 10th iteration).
#'
#' @param kappa1B Power of the gain `n^-kappa1B` that accumulates the mode 1B
#'     moments (NONMEM's `IKAPPA`); `1` is a simple average over iterations.
#'
#' @param rmcmc Scale of the random-walk proposals (kernels 2 and 3) relative
#'     to the current between-subject SD.  Smaller values raise the MCMC
#'     acceptance rate (see `$mcmcAccept`); larger values lower it.
#'
#' @param rwProposal Shape of the joint random-walk proposal (kernel 2):
#'     `"diag"` (default) scales each coordinate by `rmcmc` times its
#'     between-subject SD; `"omega"` uses `rmcmc^2` times the full omega
#'     block, so correlated random effects move together.
#'
#' @param mcmcAcceptWarn Acceptance-rate range `c(low, high)`; when the mean
#'     acceptance of the random-walk kernels over the last 100 post-burn-in
#'     iterations falls outside it, the fit notes it in `$runInfo`.  `NULL` or
#'     `NA` turns the note off.
#'
#' @inheritParams iterPrintParams
#'
#' @param trace An integer indicating if you want to trace(1) the
#'     SAEM algorithm process.  Useful for debugging, but not for
#'     typical fitting.
#'
#' @param covMethod Method for calculating covariance.  In this
#'     discussion, R is the Hessian matrix of the objective
#'     function. The S matrix is the sum of each individual's
#'     gradient cross-product (evaluated at the individual empirical
#'     Bayes estimates).
#'
#'  "\code{sa}" (default) Use the stochastic-approximation Fisher Information
#'  Matrix.  After estimation, a dedicated covariance phase (\code{nSaCov}
#'  iterations) holds the parameters at the converged estimate and keeps
#'  resimulating the individual parameters, Monte-Carlo averaging the Louis
#'  observed-information integrand into a converged FIM decoupled from the cooling
#'  schedule (the approach used by Monolix; Kuhn & Lavielle 2005).  Always includes
#'  every estimated population parameter (theta, the \code{Omega} diagonal
#'  variances, and residual).
#'
#'  "\code{analytic}" Compute the FOCEI analytic observed-information covariance at
#'  the converged SAEM estimates.  When the model is out of analytic-covariance
#'  scope (e.g. \code{linCmt()}, a non-normal likelihood, or a non-SD IOV
#'  parameterization) or the result is not positive definite, it falls back to the
#'  linearized Fisher information (\code{linFim}) with a message.
#'
#'  "\code{linFim}" Use the Linearized Fisher Information Matrix to calculate the covariance.
#'
#'  "\code{fim}" Use the Fisher Information Matrix accumulated during SAEM
#'  estimation to calculate the covariance.  Like \code{sa} it inverts the observed
#'  information to a full theta + \code{Omega} diagonal + residual covariance, but
#'  uses the (noisier) estimation-phase matrix rather than a dedicated cov phase.
#'
#'  For both \code{fim} and \code{sa} the simulation-based Fisher information covers the
#'  structural theta, the \code{Omega} diagonal variances, and additive residual error.
#'  Off-diagonal \code{Omega} covariances and proportional/combined residual error are not
#'  estimated reliably by the simulation FIM (the complete-data correction is unstable when
#'  between-subject variability dominates the residual), so those variance-block standard
#'  errors are spliced in from the linearized FIM (\code{linFim}).
#'
#'  Neither is used for a general log-likelihood endpoint (\code{ll()}), which has
#'  no residual error to anchor the complete-data correction; such a model goes
#'  straight to \code{linFim} with a message.  This includes a residual error with
#'  modeled components (\code{a <- add.sd*exp(eta.sd); cp ~ add(a)}), which saem
#'  fits as \code{cp ~ add(a) + dnorm()}.
#'
#'  "\code{r,s}", "\code{r}" and "\code{s}" compute no R or S matrix in
#'  \code{saem}: all three invert the structural-theta block of the
#'  estimation-phase information matrix (\code{fit$saem$Ha}, the matrix
#'  \code{fim} inverts in full).  The result covers the estimated mu-referenced
#'  thetas only, conditional on the \code{Omega} and residual parameters; a
#'  theta without a random effect has no row in it and gets no standard error.
#'  It is installed as \code{fit$covMethod == "Ha"}, or
#'  \code{"|Ha|"} when the block was not positive definite and was
#'  replaced by \code{sqrtm(Ha \%*\% Ha)}.  For the finite-difference R and S
#'  covariances at the SAEM estimates use \code{setCov(fit, "r,s")}.  An integer
#'  \code{covMethod} is a \code{foceiControl()} slot: \code{0} is no covariance,
#'  \code{1}, \code{2} and \code{3} are \code{"r,s"}, \code{"r"} and \code{"s"}.
#'
#'  "" Does not calculate the covariance step.
#'
#' @param covMethodDeferred Internal.  When a foreign covariance ("sa"/"imp")
#'   is requested, it is stashed here and computed post-fit at the converged
#'   estimates by the decoupled recompute engine (\code{setCov()} uses the same
#'   path); \code{NA} otherwise.
#'
#' @param covFallback what each \code{covMethod} falls back to when it gives no
#'     usable covariance: a named list, one element per method, each the ordered
#'     methods to try instead (\code{"sa"}, \code{"fim"}, \code{"linFim"} or
#'     \code{"Ha"}, the inverse of the information matrix's theta block).  The
#'     default is the established behaviour: \code{"sa"}, \code{"fim"} and
#'     \code{"analytic"} fall to \code{"linFim"} then \code{"Ha"}, and
#'     \code{"linFim"} to \code{"Ha"}.  A list you give replaces the default: a
#'     method it does not name has no fallback.
#'
#' @param covFull Boolean (default \code{TRUE}) indicating the covariance
#'   should include every estimated population parameter -- the structural and
#'   residual thetas plus the \code{Omega} variance/covariance elements -- named
#'   \code{om.<eta>} / \code{cov.<eta>.<eta>}.  When \code{FALSE} the legacy
#'   structural-theta-only covariance is reported.  Ignored by
#'   \code{covMethod="sa"}, which is always full.
#'
#' @param covNewtonWarn Warn (in `$runInfo`) when the Newton decrement of the
#'   FOCEi objective at the estimate, `0.5 * g' H^-1 g` in OFV units, exceeds
#'   this value: the standard errors then belong to no optimum.  The value is
#'   kept as `fit$covNewtonDecrement`.  Use `NA` or `Inf` to skip it.
#'
#' @param nSaCov Number of iterations in the dedicated stochastic-approximation
#'   covariance phase used by \code{covMethod="sa"}, a whole number of at least 1
#'   (default \code{500}).  These
#'   iterations run at the converged estimate (parameters frozen) and only
#'   resimulate the individual parameters to build the observed Fisher
#'   information; a larger value gives a less noisy covariance.  Ignored by other
#'   covariance methods.
#'
#' @param nmcCov Number of Markov chains in the \code{covMethod="sa"} covariance
#'   phase.  \code{0} (default) keeps the \code{nmc} estimation chains; a larger
#'   value adds chains for that phase only, started from the estimation chains.
#'   Not used by mixture or general-likelihood models.
#'
#' @param logLik boolean indicating that log-likelihood should be
#'     calculate by Gaussian quadrature.
#'
#' @param nnodesGq number of nodes to use for the Gaussian
#'     quadrature when computing the likelihood with this method
#'     (defaults to 3; 1 is the Laplacian likelihood; at most 25)
#'
#' @param nsdGq span (in SD) over which to integrate when computing
#'     the likelihood by Gaussian quadrature. Defaults to 3 (eg 3
#'     times the SD)
#'
#' @param adjObf is a boolean to indicate if the objective function
#'     should be adjusted to be closer to NONMEM's default objective
#'     function.  By default this is \code{TRUE}
#'
#' @param tol This is the tolerance for the regression models used
#'   for complex residual errors (ie add+prop etc)
#'
#' @param propZero How a residual error that scales the prediction treats a
#'   prediction of exactly 0.  `"focei"` (default) uses the prediction as is,
#'   as every other estimation method does: a residual variance of 0 is taken
#'   as 1 and a tiny one is floored.  `"legacy"` is the rule of earlier versions,
#'   which takes a zero prediction as 1 in the proportional term.
#'
#' @param itmax This is the maximum number of iterations for the
#'   regression models used for complex residual errors.  The number
#'   of iterations is itmax*number of parameters
#'
#' @param type indicates the type of optimization for the residuals; Can be one of c("nelder-mead", "newuoa")
#' @param powRange This indicates the range that powers can take for residual errors;
#'   By default this is 10 indicating the range is c(-10, 10)
#' @param lambdaRange This indicates the range that Box-Cox and Yeo-Johnson parameters are
#'   constrained to be;  The default is 3 indicating the range c(-3,3)
#'
#' @param perSa This is the percent of the time the `nBurn`
#'   iterations in phase runs runs a simulated annealing.
#'
#' @param perNoCor This is the percentage of the MCMC phase of the SAEM
#'   algorithm where the variance/covariance matrix has no
#'   correlations. By default this is 0.75 or 75% of the
#'   Monte-carlo iteration.
#'
#'
#' @param perFixOmega This is the percentage of the `nBurn` phase
#'   where the omega values are unfixed to allow better exploration
#'   of the likelihood surface.  After this time, the omegas are
#'   fixed during optimization.
#'
#' @param perFixResid This is the percentage of the `nBurn` phase
#'   where the residual components are unfixed to allow better
#'   exploration of the likelihood surface.
#'
#' @param fixedNoEta How a `fix()`ed theta without an eta is handled
#'   when `literalFix = FALSE`: `"hold"` (default) keeps it at its fixed
#'   value for every subject throughout the fit; `"converge"` samples it
#'   per subject like the other thetas without an eta, so it moves during
#'   the fit and only arrives at the fixed value at the end (the earlier
#'   behavior).
#'
#' @param muRefCov This controls if mu-referenced covariates in `saem`
#'   are handled differently than non mu-referenced covariates.  When
#'   `TRUE`, mu-referenced covariates have special handling.  When
#'   `FALSE` mu-referenced covariates are treated the same as any
#'   other input parameter.
#'
#' @param muRefCovAlg This controls if algebraic expressions that can
#'   be mu-referenced are treated as mu-referenced covariates by:
#'
#'   1. Creating a internal data-variable `nlmixrMuDerCov#` for each
#'      algebraic mu-referenced expression
#'
#'   2. Change the algebraic expression to `nlmixrMuDerCov# * mu_cov_theta`
#'
#'   3. Use the internal mu-referenced covariate for saem
#'
#'   4. After optimization is completed, replace `model({})` with old
#'   `model({})` expression
#'
#'   5. Remove `nlmixrMuDerCov#` from nlmix2 output
#'
#' In general, these covariates should be more accurate since it
#' changes the system to a linear compartment model.  Therefore, by default this is `TRUE`.
#'
#' Every mu-referenced method (not with `fast = TRUE`) also fits these forms
#' as their mu-referenced equivalents, also when written over several lines,
#' and reports the parameters as written:
#'
#'   * mu5: `exp(tcl + eta.cl) * (1 + clSex*SEX)` (0/1 `SEX`) as
#'   `exp(tcl + eta.cl + log(1 + clSex)*SEX)`;
#'
#'   * mu6: `exp(tcl + eta.cl) * (WT/70)^clWt` as
#'   `exp(tcl + eta.cl + clWt*log(WT/70))`;
#'
#'   * mu7: `tcl * exp(eta.cl)` as `exp(log(tcl) + eta.cl)` (`-exp(log(-tcl) +
#'   eta.cl)` when `tcl` is negative; refused when finite bounds straddle 0).
#'
#' @param handleUninformativeEtas boolean that tells nlmixr2's saem to
#'   calculate uninformative etas and handle them specially (default
#'   is `TRUE`).
#'
#' @param revisitUninformativeEtas boolean (default `FALSE`); when
#'   `TRUE` the uninformative-eta test is run a second time at the end
#'   of burn-in and that verdict replaces the first.  The test asks
#'   whether perturbing an eta moves the subject's prediction, and it is
#'   otherwise only run at the *initial* estimates -- so those decide,
#'   for the whole fit, which etas `saem` may sample.  Re-running it
#'   once `theta` has moved decides on the estimates the data supports
#'   instead.  It reuses the fit's own model evaluation, so it costs a
#'   few extra solves at a single iteration and leaves the random number
#'   stream unchanged; where it changes no verdict the fit is identical.
#'   It is off by default because the two verdicts only disagree when
#'   `theta` moved a long way during burn-in, which usually means it has
#'   not settled -- and the second verdict can freeze an eta for the
#'   rest of the fit.  Skipped for mixture models and when
#'   `handleUninformativeEtas=FALSE`.
#'
#' @param mixProbMethod For mixture models (`mix()`, more than one
#'   component), stabilizes the mixing-probability estimate against
#'   collapsing onto a single component (the responsibility used to
#'   update it is itself weighted by the current mixing probability,
#'   which can create a runaway feedback loop). Three options:
#'
#'   * `"regress"` (default): treat per-subject mixture membership as a
#'     fixed regressor.  Each subject is hard-classified to a component up
#'     front, held fixed, and fed into the solve (via the existing
#'     mixture-index regressor), skipping the per-iteration soft-EM
#'     responsibility step entirely.  Avoids the responsibility feedback
#'     loop / collapse by construction and is lower-bias; on heavily
#'     overlapping components it is higher-variance (an early
#'     misclassification is not revisited), so prefer `"regularized"` when
#'     membership is genuinely uncertain.  When the classification leaves a
#'     component empty, the fit falls back to `"regularized"` with a warning.
#'
#'   * `"regularized"`: blend `mixProbPriorN` pseudo-subjects,
#'     distributed per the initial mixing probability, into the
#'     responsibility average each iteration (Dirichlet/MAP-EM-style).
#'     Prevents collapse even in difficult cases, at the cost of some
#'     bias toward the initial guess; may need larger `nBurn`/`nEm`.
#'
#'   * `"annealed"`: give the mixing-probability update its own decaying
#'     step-size schedule (`mixProbStepExp`) instead of the
#'     full-replacement step used during `nBurn`. Lower bias, but does
#'     not by itself fix a systematic (non-noise-driven) collapse.
#'
#' @param mixProbStepExp Only used when `mixProbMethod="annealed"`. Decay
#'   exponent for the mixing-probability step size
#'   (`1/iteration^mixProbStepExp`), applied from iteration 1. Default 1;
#'   smaller values decay more slowly.
#'
#' @param mixProbPriorN Only used when `mixProbMethod="regularized"`.
#'   Number of pseudo-subjects blended into the responsibility average
#'   each iteration. Larger values are more robust to collapse but bias
#'   the estimate more and need more `nBurn`/`nEm`. Default 20.
#'
#' @param mixSampleMethod For mixture models with per-component etas
#'   (split-ETA, e.g. `cl <- mix(tcl1 + eta.cl1, p1, tcl2 + eta.cl2)`),
#'   controls the MCMC/sufficient-statistic architecture for the
#'   individual random effects, independent of `mixProbMethod`. BSV
#'   (`$omega`) for split components is unreliable under `"parallel"`
#'   regardless of `mixProbMethod`.
#'
#'   * `"parallel"` (default): one full MCMC chain per component per
#'     subject per iteration, blended post hoc by responsibility. Mirrors
#'     NONMEM's `$MIX` and correctly estimates BSV shared across
#'     components, but cannot cleanly separate per-component BSV for
#'     split-ETA models (each "wrong-hypothesis" chain still explores its
#'     non-owned column(s) as unconstrained prior noise).
#'
#'   * `"msaem"` (experimental): the MSAEM algorithm (Lavielle & Mbogning
#'     2014), as used by Monolix. Simulates one random-effects trajectory
#'     per subject per iteration (label marginalized out via a
#'     closed-form responsibility) instead of parallel per-component
#'     chains, so no post-hoc blending is needed. Not compute-matched to
#'     `"parallel"` at equal `nmc` -- set `nmc` to roughly `nMix` times
#'     the `"parallel"` chain count for a fair comparison. Uses a model-aware stratified
#'     initialization for split-ETA components that reliably achieves
#'     full theta/fixed-effect separation. Split-ETA BSV recovery is
#'     improved (two numerical bugs fixed: an `IGamma2_phi1` blowup that
#'     locked variance to exactly zero, and an inverted responsibility
#'     sign) but still not reliable -- it often settles at a safety-floor
#'     value rather than the true variance. Prefer `"parallel"` unless
#'     specifically evaluating this method.
#'
#' @param nonMuTheta Controls how a population `theta` that is not
#'   mu-referenced (does not appear linearly with an eta -- the SAEM `phi0`
#'   fixed effects) is estimated.
#'
#'   * `"regress"` (default): keep the parameter as a plain directly-estimated
#'     `theta` regressor.  Each iteration `phi0` is estimated by a bounded
#'     direct optimization of the observation likelihood (robust coordinate
#'     descent within a local trust region, honoring the `ini` bounds), held
#'     fixed rather than drawn stochastically with a shrinking variance (it is
#'     not MCMC-sampled while the refinement owns it).  This
#'     recovers population parameters that have no associated random effect
#'     more accurately, at some extra runtime (the objective re-solves the
#'     ODE).
#'
#'   * `"eta"`: the historic SAEM treatment (the parameter is carried through
#'     the stochastic `phi0` block).
#'
#' @param nonMuThetaOpt Optimizer for the `nonMuTheta="regress"` refinement.
#'   `"newton"` (default) takes one step-halved Newton step from exact
#'   sensitivities of the model (Gauss-Newton information for Gaussian
#'   endpoints, BHHH for general likelihoods); models it cannot differentiate
#'   use `"nelderMead"` (bobyqa for general-likelihood fits) instead, as the
#'   fit's M-step note in `$runInfo` reports.  Normal-model `mix()` fits do
#'   not regress their non-mu thetas; they keep the stochastic update.  `"nelderMead"` (Monolix's
#'   derivative-free search and settings) and `"newuoa"` each run one
#'   optimization over all free `phi0`
#'   coordinates under the `nonMuThetaMaxEval` budget, so they move `phi0`
#'   toward the optimum rather than reaching it; `"newuoa"` needs at least two
#'   free coordinates, otherwise `"optimize"` is used.  `"optimize"` is
#'   coordinate descent with R's golden-section `optimize()`.
#'
#' @param nonMuThetaSweeps Number of coordinate-descent sweeps per refinement
#'   for `nonMuThetaOpt="optimize"` (default 2).
#'
#' @param nonMuThetaMaxEval Objective-evaluation budget of one refinement per
#'   free non-mu theta (default 20, Monolix's 20 x number of parameters), used
#'   by `nonMuThetaOpt="nelderMead"`, `"newuoa"` and the general-likelihood
#'   bobyqa refinement.  `newuoa` and bobyqa spend `2n+1` evaluations on their
#'   first quadratic model, so their budget is never below 20 per free non-mu
#'   theta.  For `"newton"` it caps the step-halving evaluations.
#'
#' @param nonMuThetaTol Convergence tolerance of the `nonMuTheta="regress"`
#'   refinement (default `1e-4`): the absolute objective tolerance of
#'   `"nelderMead"`, `newuoa`'s `rhoend`, or the `optimize()` `tol`.
#'
#' @param nonMuThetaStart When the `nonMuTheta="regress"` refinement starts:
#'   `"all"` (default) refines from the first iteration, in every phase;
#'   `"half"` starts at half of `nBurn + nEm`, as before, with `phi0` updated
#'   stochastically until then; a general likelihood (`ll()`, `tte()`) starts
#'   by half of `nBurn` at the latest.
#'
#' @param muNonCentered Boolean (default `FALSE`); after the M-step, shift each
#'   free intercept-only mu-referenced mean with every subject's eta held fixed,
#'   scored on the data likelihood by one BHHH step with NONMEM's step-halving
#'   rule (an interweaved, non-centered update; Yu and Meng 2011).  The ordinary
#'   SAEM mean update barely moves a mean whose random effect is small relative
#'   to the data's information about it; this step does.  It costs a few model
#'   solves per iteration, and on well-informed random effects it changes
#'   nothing.  Non-mixture fits only.
#'
#' @param omegaNonCentered Boolean (default `FALSE`); the scale counterpart of
#'   `muNonCentered`: rescale each estimated mu-referenced random effect with
#'   every subject's standardized deviation held fixed, scored on the data
#'   likelihood by one BHHH step.  Chains, `Omega` and SAEM's sufficient
#'   statistics are rescaled together.  Non-mixture fits only.
#'
#' @param nonCenteredPhase When `muNonCentered`/`omegaNonCentered` run:
#'   `"all"` (every iteration) or `"burnin"` (only while the stochastic
#'   approximation gain is 1, so the estimation phase is plain SAEM).
#'
#' @param nonMuThetaEvery Run the `nonMuTheta="regress"` refinement every
#'   `nonMuThetaEvery` iterations instead of every iteration (default 1).  In
#'   between, `phi0` keeps its last refined value.
#'
#' @param phi1ThetaMaxEval Objective-evaluation budget (bobyqa's `maxfun`) of
#'   one general-likelihood phi1 (mu-referenced theta) refinement (default
#'   50, and never below 20 per free coordinate). Applies only when the fit
#'   has a general-likelihood (`ll()`/`t()`/
#'   `cauchy()`) endpoint; ignored otherwise. Each evaluation solves the
#'   FOCEi-style phi1-inner sensitivity model across every chain-replicated
#'   row, so it is the dominant per-iteration cost while this refinement is
#'   active -- larger than `nonMuThetaMaxEval`'s default because the
#'   objective is also more expensive per call.
#'
#' @param phi1ThetaEvery Run the general-likelihood phi1 refinement every
#'   `phi1ThetaEvery` iterations instead of every iteration (default 1).  In
#'   between, phi1's mu keeps its last refined value (mirrors
#'   `nonMuThetaEvery`).
#'
#' @param phi1Hessian Boolean (default `FALSE`); include the Laplace
#'   `log|H|` eta-Hessian correction in the general-likelihood phi1
#'   refinement's objective (`-2*loglik + log|H|` instead of plain
#'   `-2*loglik`). Opt-in: an ablation check found the correction was not
#'   what fixed a diverging Gaussian general-likelihood twin -- the direct
#'   bobyqa optimization of the exact joint log-likelihood was already
#'   sufficient on its own, replacing the historic noisy Robbins-Monro
#'   stochastic-approximation recursion over MCMC-sampled phi. For a
#'   heavy-tailed endpoint (`t()`/`cauchy()`), `log|H|` can instead dominate
#'   the objective and cause divergence (its own curvature decays far from
#'   the data, unlike a normal's), so it defaults off. Set `TRUE` only to
#'   experiment with the Hessian-corrected form; when it builds, the exact
#'   analytic eta-Hessian is used, else a finite-difference one (e.g. for
#'   `linCmt()`).
#'
#' @param ebe Individual estimates reported as `fit$eta`: `"mode"` (default)
#'   is each subject's conditional mode, found with NEWUOA after the last SAEM
#'   iteration; `"saem"` is SAEM's approximate conditional mean.  The SAEM
#'   etas are always available as `fit$etaSaem`.
#'
#' @param ebeMaxEval Maximum objective evaluations per subject for the
#'   conditional-mode search (default 200).
#'
#' @param ebeTol Final NEWUOA trust-region radius of the conditional-mode
#'   search, in standard-deviation units of each eta.  `NULL` (default) uses
#'   `sqrt(rtol)` of the SAEM ODE solve (`rxControl`), the precision that solve
#'   can resolve a minimum to.
#'
#' @param burnRtol Relative ODE tolerance of the burn-in (`nBurn`) solves;
#'   the absolute tolerance is loosened by the same factor.  The EM phase,
#'   the covariance and everything after run at the `rxControl()` tolerance.
#'   `NA` (default) uses `10^(-sigdig - 1)` (`sigdig` floored at 2, so never
#'   looser than `1e-3`), or `1e-4` when `sigdig` is unset.  Any value is
#'   raised to at least `10` times the `rxControl()` `rtol` (capped at
#'   `0.1`), so the burn-in always solves looser than the EM phase; `NULL` keeps the burn-in at the
#'   full tolerance.
#'
#' @param llikLow,llikHi Lower and upper bound of each observation's
#'   log-likelihood for an `ll()` (or other non-normal) endpoint.  The default
#'   (`-Inf`, `700`) only keeps the sampler from chasing an unbounded
#'   log-density.  Other bounds also apply to the likelihood steps that
#'   estimate the thetas, and change what is estimated.  They are an error
#'   for a model without such an endpoint.  A failed solve is penalized
#'   whatever the bounds.  The quadrature methods take the same arguments,
#'   see [foceiControl()].
#'
#' @param residWarmStart Boolean (default `TRUE`); warm-start the residual-error
#'   parameters from the observed per-endpoint moments at the initial predictions
#'   (additive SD from `sqrt(mean(err^2))`, proportional SD from
#'   `sqrt(mean((err/f)^2))`), the same moment estimate `est="npag"` uses.  Gives
#'   the stochastic step a better starting residual scale.  Set `FALSE` to start
#'   from the `ini`-block residual values instead.
#'
#' @param etaMat Etas to start every MCMC chain at: a prior fit (its EBEs), a
#'   data frame with an `ID` column, or a matrix with one row per subject in ID
#'   order (or IDs as row names).  Columns are matched by eta name when named.  `NULL` (default)
#'   starts the chains from random draws around the population mean.
#'
#' @param ... Other arguments to control SAEM.
#'
#' @inheritParams rxode2::rxSolve
#' @inheritParams foceiControl
#' @param iovMethod How inter-occasion variability (`iov.x ~ v | occ`) is
#'   estimated.  \code{"theta"} uses the shared pre-processing rewrite; for
#'   saem it gives each occasion level its own eta, all sharing one variance
#'   estimated in closed form, and so covers models \code{"twoLevel"} does not
#'   (a non-mu-referenced parameter, several occasion variables).
#'   \code{"twoLevel"} (the default) keeps the occasion term as a second
#'   variance component and estimates it with the closed-form updates of Panhard
#'   and Samson (2009), which is what the SAEM kernel is built around for every
#'   other variance.  \code{"collapsed"} additionally uses that paper's own
#'   sampler: one parameter per occasion carrying \code{mu + b_i + c_ik}
#'   together, with a compound-symmetric prior, instead of sampling \code{b_i}
#'   and \code{c_ik} separately.  It targets the same estimates and differs only
#'   in how well the chain mixes; with only one observed occasion level it
#'   falls back to \code{"twoLevel"}.  A model the newer handling does not
#'   cover falls back to \code{"theta"} on its own.
#' @return List of options to be used in \code{\link{nlmixr2}} fit for
#'     SAEM.
#' @author Wenping Wang & Matthew L. Fidler
#' @references
#' Kuhn E, Lavielle M (2005). "Maximum likelihood estimation in nonlinear mixed
#' effects models." Computational Statistics & Data Analysis, 49(4), 1020-1038.
#' \doi{10.1016/j.csda.2004.07.002}
#'
#' Jiang L, Roy A, Balasubramanian K, Davis D, Drusvyatskiy D, Na S (2025).
#' "Online Covariance Estimation in Nonsmooth Stochastic Approximation."
#' arXiv:2502.05305. \doi{10.48550/arXiv.2502.05305}
#' @family Estimation control
#' @export
saemControl <- function(
  seed = 99,
  nBurn = 200,
  nEm = 300,
  emStepExp = 1,
  nBurnMin = 150L,
  nBurnMax = 500L,
  autoStop = FALSE,
  stopWindow = 50L,
  stopConsecutive = 4L,
  stopRtol = 1e-3,
  stopAtol = 1e-4,
  saCovAutoStop = TRUE,
  plateauStop = FALSE,
  plateauWindow = 50L,
  plateauTol = 1e-3,
  plateauMinFrac = 0.5,
  stopFile = NULL,
  maxTime = NULL,
  nmc = "auto",
  nu = c(2, 2, 2),
  nuFirst = 20L,
  nu1B = 0L,
  nb1B = 10L,
  kappa1B = 1,
  rmcmc = 0.5,
  rwProposal = c("diag", "omega"), # not "mcmc*": a rebuilt list's `mcmc` would partial-match it
  mcmcAcceptWarn = c(0.05, 0.8),
  print = 1L,
  trace = 0, # nolint
  covMethod = c("sa", "analytic", "linFim", "fim", "r,s", "r", "s", "imp", ""),
  covMethodDeferred = NA_character_,
  covFallback = list(sa = c("linFim", "Ha"), fim = c("linFim", "Ha"), analytic = c("linFim", "Ha"), linFim = "Ha"),
  covFull = TRUE,
  covNewtonWarn = 1,
  nSaCov = 500L,
  nmcCov = 0L,
  calcTables = TRUE,
  logLik = FALSE,
  nnodesGq = 3,
  nsdGq = 1.6,
  optExpression = TRUE,
  literalFix = FALSE,
  fixedNoEta = c("hold", "converge"),
  adjObf = TRUE,
  sumProd = FALSE,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  tol = NULL,
  itmax = 30,
  type = c("newuoa", "nelder-mead"),
  powRange = 10,
  lambdaRange = 3,
  odeRecalcFactor = 10^(0.5),
  maxOdeRecalc = 5L,
  indTolRelax = TRUE,
  perSa = 0.75,
  perNoCor = 0.75,
  perFixOmega = 0.1,
  perFixResid = 0.1,
  compress = TRUE,
  rxControl = NULL,
  sigdig = NULL,
  sigdigTable = NULL,
  shrinkEtaWarn = 30,
  ci = 0.95,
  muRefCov = TRUE,
  muRefCovAlg = TRUE,
  handleUninformativeEtas = TRUE,
  revisitUninformativeEtas = FALSE,
  iovXform = c("sd", "var", "logsd", "logvar"),
  iovMethod = c("twoLevel", "collapsed", "theta"),
  boundedTransform = TRUE,
  atolCheck = TRUE,
  eventSens = c("jump", "fd"),
  mixProbMethod = c("regress", "regularized", "annealed"),
  mixProbStepExp = 1,
  mixProbPriorN = 20,
  mixSampleMethod = c("parallel", "msaem"),
  nonMuTheta = c("regress", "eta"),
  nonMuThetaOpt = c("newton", "nelderMead", "newuoa", "optimize"),
  nonMuThetaSweeps = 2L,
  nonMuThetaMaxEval = 20L,
  nonMuThetaTol = 1e-4,
  nonMuThetaStart = c("all", "half"),
  nonMuThetaEvery = 1L,
  muNonCentered = FALSE,
  omegaNonCentered = FALSE,
  nonCenteredPhase = c("all", "burnin"),
  phi1ThetaMaxEval = 50L,
  phi1ThetaEvery = 1L,
  phi1Hessian = FALSE,
  llikLow = -Inf,
  llikHi = 700,
  residWarmStart = TRUE,
  censOption = c("gauss", "laplace"),
  ebe = c("mode", "saem"),
  ebeMaxEval = 200L,
  ebeTol = NULL,
  burnRtol = NA,
  etaMat = NULL,
  ...,
  covImpNIter = 1L,
  covImpIsample = 300L,
  covImpSeed = 42L,
  covImpCrossLegs = 2L,
  corWarn = 0.95,
  thetaBoundWarn = 1e-4,
  condWarn = 1000,
  nmcEm = NULL,
  priorMethod = c("auto", "general", "nwpri", "tnpri", "none")
) {
  # a modeled residual error with an eta raises an unset nu (see .saemAutoNu)
  .nuAuto <- missing(nu)
  .xtra <- list(...)
  .bad <- names(.xtra)
  .bad <- .bad[!(.bad %in% c("genRxControl", "mcmc", "DEBUG", "iterPrintControl", "saemHoldPar", "saemWarmState"))]
  if (length(.bad) > 0) {
    stop("unused argument: ", paste(paste0("'", .bad, "'", sep = ""), collapse = ", "), call. = FALSE)
  }

  iovXform <- match.arg(iovXform)
  iovMethod <- match.arg(iovMethod)
  checkmate::assertIntegerish(seed, any.missing = FALSE, len = 1)
  checkmate::assertIntegerish(nSaCov, lower = 1, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(nmcCov, lower = 0, len = 1, any.missing = FALSE)
  if (!is.null(.xtra$mcmc)) {
    #mcmc = list(niter = c(nBurn, nEm), nmc = nmc, nu = nu),
    checkmate::assertIntegerish(.xtra$mcmc$niter, len = 2, lower = 0, any.missing = FALSE, .var.name = "mcmc$niter")
    nBurn <- .xtra$mcmc$niter[1]
    nEm <- .xtra$mcmc$niter[2]
    if (isTRUE(.xtra$mcmc$nBurnAuto)) {
      # the schedule's burn-in is nBurnMax
      nBurnMax <- nBurn
      nBurnMin <- .xtra$mcmc$nBurnMin
      nBurn <- "auto"
    }
    nmc <- .xtra$mcmc$nmc
    nmcEm <- .xtra$mcmc$nmcEm
    checkmate::assertIntegerish(.xtra$mcmc$nu, len = 3, lower = 1, any.missing = FALSE, .var.name = "mcmc$nu")
    ## ASSIGNED, not only validated.  saem rebuilds its control from a plain
    ## list through do.call(saemControl, ...) (.saemFamilyControl), which lands
    ## here; without this line nBurn, nEm and nmc survived the rebuild and `nu`
    ## silently reverted to c(2, 2, 2) -- measured, saemControl(nu = c(10, 11,
    ## 12)) reached .configsaem as c(2, 2, 2) and fitted identically to the
    ## default.
    nu <- .xtra$mcmc$nu
    .nuAuto <- isTRUE(.xtra$mcmc$nuAuto)
    if (!is.null(.xtra$mcmc$rmcmc)) {
      rmcmc <- .xtra$mcmc$rmcmc
    }
    rwProposal <- c(.xtra$mcmc$proposal, rwProposal)[1] # a NULL proposal keeps the argument
  }
  .nBurnAuto <- identical(nBurn, "auto")
  if (.nBurnAuto) {
    checkmate::assertIntegerish(nBurnMax, any.missing = FALSE, len = 1, lower = 100)
    checkmate::assertIntegerish(nBurnMin, any.missing = FALSE, len = 1, lower = 0, upper = nBurnMax)
    nBurn <- nBurnMax
  }
  checkmate::assertIntegerish(nBurn, any.missing = FALSE, len = 1, lower = 0)
  checkmate::assertIntegerish(nEm, any.missing = FALSE, len = 1, lower = 0)
  checkmate::assertLogical(plateauStop, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(plateauWindow, len = 1, lower = 1, any.missing = FALSE)
  checkmate::assertNumber(plateauTol, lower = 0, finite = TRUE)
  checkmate::assertNumber(plateauMinFrac, lower = 0, upper = 1)
  checkmate::assertString(stopFile, min.chars = 1, null.ok = TRUE)
  checkmate::assertNumber(maxTime, lower = 0, finite = TRUE, null.ok = TRUE)
  if (!(identical(nmc, "auto") || identical(nmc, "monolix"))) {
    checkmate::assertIntegerish(nmc, any.missing = FALSE, len = 1, lower = 1)
    checkmate::assertIntegerish(nmcEm, any.missing = FALSE, len = 1, lower = 1, upper = nmc, null.ok = TRUE)
    if (!is.null(nmcEm) && nmcEm == nmc) {
      nmcEm <- NULL
    }
  } else {
    # the fit clamps nmcEm to the resolved chain count
    checkmate::assertIntegerish(nmcEm, any.missing = FALSE, len = 1, lower = 1, null.ok = TRUE)
  }
  checkmate::assertIntegerish(nu, any.missing = FALSE, len = 3, lower = 1)
  checkmate::assertIntegerish(nuFirst, any.missing = FALSE, len = 1, lower = 1, upper = 1000)
  checkmate::assertIntegerish(nu1B, any.missing = FALSE, len = 1, lower = 0)
  checkmate::assertIntegerish(nb1B, any.missing = FALSE, len = 1, lower = 2)
  checkmate::assertNumber(kappa1B, lower = 0.5, upper = 1)
  checkmate::assertNumber(rmcmc, finite = TRUE)
  if (rmcmc <= 0) {
    stop("'rmcmc' must be positive", call. = FALSE)
  }
  rwProposal <- match.arg(rwProposal)
  if (!is.null(mcmcAcceptWarn) && !all(is.na(mcmcAcceptWarn))) {
    checkmate::assertNumeric(mcmcAcceptWarn, lower = 0, upper = 1, len = 2, any.missing = FALSE, sorted = TRUE)
  } else {
    # NA rather than NULL so the off switch survives deparsing
    mcmcAcceptWarn <- NA
  }
  # `print` can be either a scalar print-frequency or a pre-built
  # iterPrintControl object; .absorbIterPrintControl validates either form
  # and returns the canonical iterPrintControl list.  list(...)$iterPrintControl
  # catches the round-trip case where the previous saemControl()'s return
  # value is passed back through do.call(saemControl, .ctl).
  .iterPrintControl <- .absorbIterPrintControl(print = print, iterPrintControl = .xtra$iterPrintControl)
  if (!is.null(.xtra$DEBUG)) {
    trace <- .xtra$DEBUG # nolint
  }
  checkmate::assertIntegerish(trace, any.missing = FALSE, lower = 0, upper = 1, len = 1) # nolint
  checkmate::assertLogical(calcTables, any.missing = FALSE, len = 1)
  checkmate::assertLogical(logLik, any.missing = FALSE, len = 1)
  checkmate::assertIntegerish(nnodesGq, any.missing = FALSE, lower = 1, upper = 25, len = 1)
  checkmate::assertNumeric(nsdGq, any.missing = FALSE, lower = 1, len = 1, finite = TRUE)
  checkmate::assertLogical(optExpression, any.missing = FALSE, len = 1)
  checkmate::assertLogical(literalFix, any.missing = FALSE, len = 1)
  fixedNoEta <- match.arg(fixedNoEta)
  checkmate::assertLogical(adjObf, any.missing = FALSE, len = 1)
  checkmate::assertLogical(sumProd, any.missing = FALSE, len = 1)
  # `tol` is the rhoend/tolerance of saem's inner residual-regression optimizer
  # (bounded bobyqa / newuoa / nelder-mead); tie it to sigdig with the FOCEi
  # mechanism.  A user value wins, sigdig=NULL keeps the historic default.
  if (is.null(tol)) {
    tol <- if (!is.null(sigdig)) .sigdigOptTol(sigdig) else 1e-6
  }
  checkmate::assertNumeric(tol, any.missing = FALSE, len = 1, finite = TRUE)
  checkmate::assertIntegerish(itmax, any.missing = FALSE, len = 1, lower = 1)
  checkmate::assertNumeric(powRange, any.missing = FALSE, len = 1, lower = 0)
  checkmate::assertNumeric(lambdaRange, any.missing = FALSE, len = 1, lower = 0)
  checkmate::assertNumeric(odeRecalcFactor, any.missing = FALSE, lower = 0, len = 1, finite = TRUE)
  checkmate::assertIntegerish(maxOdeRecalc, any.missing = FALSE, lower = 0, len = 1)
  checkmate::assertLogical(indTolRelax, any.missing = FALSE, len = 1)
  checkmate::assertNumeric(perSa, any.missing = FALSE, lower = 0, upper = 1, len = 1)
  checkmate::assertNumeric(perNoCor, any.missing = FALSE, lower = 0, upper = 1, len = 1)
  checkmate::assertNumeric(perFixOmega, any.missing = FALSE, lower = 0, upper = 1, len = 1)
  checkmate::assertNumeric(perFixResid, any.missing = FALSE, lower = 0, upper = 1, len = 1)
  checkmate::assertLogical(muRefCov, any.missing = FALSE, len = 1)
  checkmate::assertLogical(muRefCovAlg, any.missing = FALSE, len = 1)
  checkmate::assertLogical(handleUninformativeEtas, any.missing = FALSE, len = 1)
  checkmate::assertLogical(revisitUninformativeEtas, any.missing = FALSE, len = 1)
  checkmate::assertLogical(boundedTransform, any.missing = FALSE, len = 1)
  checkmate::assertLogical(atolCheck, any.missing = FALSE, len = 1)
  eventSens <- match.arg(eventSens)
  mixProbMethod <- match.arg(mixProbMethod)
  checkmate::assertNumeric(mixProbStepExp, any.missing = FALSE, len = 1, lower = 0, finite = TRUE)
  checkmate::assertNumber(emStepExp, lower = 0.5, upper = 1)
  if (emStepExp <= 0.5) {
    stop("'emStepExp' must be greater than 0.5", call. = FALSE)
  }
  checkmate::assertNumeric(mixProbPriorN, any.missing = FALSE, len = 1, lower = 0, finite = TRUE)
  mixSampleMethod <- match.arg(mixSampleMethod)
  nonMuTheta <- match.arg(nonMuTheta)
  nonMuThetaOpt <- match.arg(nonMuThetaOpt)
  nonMuThetaStart <- match.arg(nonMuThetaStart)
  checkmate::assertLogical(autoStop, any.missing = FALSE, len = 1)
  checkmate::assertLogical(saCovAutoStop, any.missing = FALSE, len = 1)
  checkmate::assertIntegerish(stopWindow, any.missing = FALSE, len = 1, lower = 4)
  checkmate::assertIntegerish(stopConsecutive, any.missing = FALSE, len = 1, lower = 1)
  checkmate::assertNumeric(stopRtol, any.missing = FALSE, len = 1, lower = 0, finite = TRUE)
  checkmate::assertNumeric(stopAtol, any.missing = FALSE, len = 1, lower = 0, finite = TRUE)
  checkmate::assertIntegerish(nonMuThetaSweeps, any.missing = FALSE, len = 1, lower = 1)
  checkmate::assertIntegerish(nonMuThetaMaxEval, any.missing = FALSE, len = 1, lower = 1)
  checkmate::assertNumeric(nonMuThetaTol, any.missing = FALSE, len = 1, lower = 0, finite = TRUE)
  checkmate::assertIntegerish(nonMuThetaEvery, any.missing = FALSE, len = 1, lower = 1)
  checkmate::assertLogical(muNonCentered, any.missing = FALSE, len = 1)
  checkmate::assertLogical(omegaNonCentered, any.missing = FALSE, len = 1)
  nonCenteredPhase <- match.arg(nonCenteredPhase)
  checkmate::assertIntegerish(phi1ThetaMaxEval, any.missing = FALSE, len = 1, lower = 0)
  checkmate::assertIntegerish(phi1ThetaEvery, any.missing = FALSE, len = 1, lower = 1)
  checkmate::assertLogical(phi1Hessian, any.missing = FALSE, len = 1)
  .llikClampAssert(llikLow, llikHi)
  checkmate::assertLogical(residWarmStart, any.missing = FALSE, len = 1)
  ebe <- match.arg(ebe)
  checkmate::assertIntegerish(ebeMaxEval, any.missing = FALSE, len = 1, lower = 1)

  type <- match.arg(type)
  if (inherits(addProp, "numeric")) {
    if (addProp == 1) {
      addProp <- "combined1"
    } else if (addProp == 2) {
      addProp <- "combined2"
    } else {
      stop("addProp must be 1, 2, \"combined1\" or \"combined2\"", call. = FALSE)
    }
  } else {
    addProp <- match.arg(addProp)
  }
  propZero <- match.arg(propZero)
  checkmate::assertLogical(compress, any.missing = FALSE, len = 1)
  .genRxControl <- FALSE
  if (!is.null(.xtra$genRxControl)) {
    .genRxControl <- .xtra$genRxControl
  }
  if (!is.null(sigdig)) {
    checkmate::assertNumeric(sigdig, lower = 1, finite = TRUE, any.missing = TRUE, len = 1)
    if (is.null(sigdigTable)) {
      sigdigTable <- round(sigdig)
    }
  }
  if (is.null(sigdigTable)) {
    sigdigTable <- 3
  }
  checkmate::assertIntegerish(sigdigTable, lower = 1, len = 1, any.missing = FALSE)
  checkmate::assertNumber(shrinkEtaWarn, lower = 0, na.ok = TRUE)
  .env <- nlmixr2global$nlmixrEvalEnv$envir
  if (!is.environment(.env)) {
    .env <- parent.frame(1)
  }
  if (is.null(rxControl)) {
    rxControl <- .rxControlScaleSigdig(rxode2::rxControl(sigdig = .sigdigTol(sigdig), envir = .env), sigdig)
    .genRxControl <- TRUE
  } else if (inherits(rxControl, "rxControl")) {} else if (is.list(rxControl)) {
    rxControl <- .rxControlScaleSigdig(do.call(rxode2::rxControl, rxControl), sigdig, skip = names(rxControl))
    rxControl$envir <- .env
  } else {
    stop("solving options 'rxControl' needs to be generated from 'rxode2::rxControl'", call = FALSE)
  }
  # an objective solved to relative error rtol locates its minimum only to
  # about sqrt(rtol); a tighter mode search just chases solver noise
  if (is.null(ebeTol)) {
    ebeTol <- sqrt(max(rxControl$rtol))
  }
  checkmate::assertNumeric(ebeTol, any.missing = FALSE, len = 1, lower = .Machine$double.eps, finite = TRUE)
  priorMethod <- match.arg(priorMethod)
  if (length(burnRtol) == 1L && is.na(burnRtol)) {
    # one digit past what the estimates need (1e-4 at the default sigdig = 3)
    burnRtol <- if (!is.null(sigdig) && !is.na(sigdig)) {
      max(10^(-.sigdigTol(sigdig) - 1), .Machine$double.eps)
    } else {
      1e-4
    }
  }
  checkmate::assertNumber(burnRtol, lower = .Machine$double.eps, upper = 0.1, null.ok = TRUE)
  if (!is.null(burnRtol)) {
    # the burn-in always solves at least an order looser than the main ODE solve
    burnRtol <- max(burnRtol, min(10 * max(rxControl$rtol), 0.1))
  }

  # "imp" is foreign to the SAEM kernel; skip the native cov and recompute the
  # importance-sampling covariance post-fit at the converged estimates.  The
  # covMethodDeferred formal carries a round-tripped request (default NA).
  # An integer is a foceiControl() slot (a round-tripped control carries one):
  # 0 is no covariance, 1/2/3 are "r,s"/"r"/"s".
  .covMethod <- .covMethodArg(covMethod, match.arg(covMethod))
  if (identical(.covMethod, "imp")) {
    covMethodDeferred <- "imp"
    .covMethod <- ""
  }

  if (identical(covMethodDeferred, "imp") || identical(.covMethod, "analytic")) {
    .llikClampRefuse(
      structure(list(llikLow = llikLow, llikHi = llikHi), class = "saemControl"),
      paste0("covMethod=\"", if (identical(.covMethod, "analytic")) "analytic" else "imp", "\"")
    )
  }

  covFallback <- .covFallbackCheck(
    covFallback,
    methods = c("sa", "fim", "analytic", "linFim", "r,s", "r", "s"),
    targets = c("sa", "fim", "linFim", "Ha")
  )
  # its own "sa" covariance is SAEM's covariance phase (nSaCov, ...), so only
  # the deferred "imp" has options here
  .covRe <- .covRecomputeArgs(mget(.covRecomputeArgNames("imp")))
  checkmate::assertLogical(covFull, len = 1, any.missing = FALSE)

  # censOption: FOCEI-family censored (M2/M3/M4) 2nd-derivative treatment -- "gauss" (historic
  # Gauss-Newton, default) or "laplace" (exact).  Accepted for a uniform interface but INERT for
  # SAEM (stochastic EM has no Laplace inner Hessian); kept for alignment with focei/nlm.
  if (checkmate::testIntegerish(censOption, len = 1, lower = 0, upper = 1, any.missing = FALSE)) {
    censOption <- as.integer(censOption)
  } else {
    censOption <- setNames(c("gauss" = 0L, "laplace" = 1L)[match.arg(censOption)], NULL)
  }
  .corWarnCheck(corWarn)
  .thetaBoundWarnCheck(thetaBoundWarn)
  .condWarnCheck(condWarn)
  .ret <- list(
    mcmc = c(
      list(niter = c(nBurn, nEm), nmc = nmc, nu = nu, nuAuto = .nuAuto, rmcmc = rmcmc, proposal = rwProposal),
      if (!is.null(nmcEm)) list(nmcEm = as.integer(round(nmcEm))),
      if (.nBurnAuto) list(nBurnAuto = TRUE, nBurnMin = as.integer(nBurnMin))
    ),
    plateauStop = plateauStop,
    plateauWindow = as.integer(plateauWindow),
    plateauTol = plateauTol,
    plateauMinFrac = plateauMinFrac,
    stopFile = stopFile,
    maxTime = maxTime,
    rxControl = rxControl,
    seed = seed,
    autoStop = autoStop,
    stopWindow = as.integer(stopWindow),
    stopConsecutive = as.integer(stopConsecutive),
    stopRtol = stopRtol,
    stopAtol = stopAtol,
    saCovAutoStop = saCovAutoStop,
    mcmcAcceptWarn = mcmcAcceptWarn,
    censOption = censOption,
    iterPrintControl = .iterPrintControl,
    DEBUG = trace, # nolint
    optExpression = optExpression,
    literalFix = literalFix,
    fixedNoEta = fixedNoEta,
    sumProd = sumProd,
    nnodesGq = nnodesGq,
    nsdGq = nsdGq,
    adjObf = adjObf,
    addProp = addProp,
    propZero = propZero,
    itmax = itmax,
    tol = tol,
    type = type,
    powRange = powRange,
    lambdaRange = lambdaRange,
    odeRecalcFactor = odeRecalcFactor,
    maxOdeRecalc = maxOdeRecalc,
    indTolRelax = indTolRelax,
    perSa = perSa,
    perNoCor = perNoCor,
    perFixOmega = perFixOmega,
    perFixResid = perFixResid,
    compress = compress,
    corWarn = corWarn,
    thetaBoundWarn = as.double(thetaBoundWarn),
    condWarn = condWarn,
    genRxControl = .genRxControl,
    sigdigTable = sigdigTable,
    shrinkEtaWarn = as.double(shrinkEtaWarn),
    ci = ci,
    covMethod = .covMethod,
    covMethodDeferred = covMethodDeferred,
    covFallback = covFallback,
    covFull = covFull,
    covNewtonWarn = .covNewtonWarnArg(covNewtonWarn),
    nSaCov = as.integer(nSaCov),
    nmcCov = as.integer(nmcCov),
    logLik = logLik,
    calcTables = calcTables,
    muRefCov = muRefCov,
    muRefCovAlg = muRefCovAlg,
    handleUninformativeEtas = handleUninformativeEtas,
    revisitUninformativeEtas = revisitUninformativeEtas,
    iovXform = iovXform,
    iovMethod = iovMethod,
    boundedTransform = boundedTransform,
    atolCheck = atolCheck,
    eventSens = eventSens,
    mixProbMethod = mixProbMethod,
    mixProbStepExp = mixProbStepExp,
    emStepExp = emStepExp,
    mixProbPriorN = mixProbPriorN,
    mixSampleMethod = mixSampleMethod,
    nonMuTheta = nonMuTheta,
    nonMuThetaOpt = nonMuThetaOpt,
    nonMuThetaSweeps = as.integer(nonMuThetaSweeps),
    nonMuThetaMaxEval = as.integer(nonMuThetaMaxEval),
    nonMuThetaTol = nonMuThetaTol,
    nonMuThetaEvery = as.integer(nonMuThetaEvery),
    nonMuThetaStart = nonMuThetaStart,
    muNonCentered = muNonCentered,
    omegaNonCentered = omegaNonCentered,
    nonCenteredPhase = nonCenteredPhase,
    phi1ThetaMaxEval = as.integer(phi1ThetaMaxEval),
    phi1ThetaEvery = as.integer(phi1ThetaEvery),
    phi1Hessian = isTRUE(phi1Hessian),
    llikLow = as.double(llikLow),
    llikHi = as.double(llikHi),
    residWarmStart = residWarmStart,
    nuFirst = as.integer(nuFirst),
    nu1B = as.integer(nu1B),
    nb1B = as.integer(nb1B),
    kappa1B = kappa1B,
    ebe = ebe,
    ebeMaxEval = as.integer(ebeMaxEval),
    ebeTol = ebeTol,
    burnRtol = burnRtol,
    priorMethod = priorMethod
  )
  etaMat <- .saemEtaMatArg(etaMat)
  if (!is.null(etaMat)) {
    .ret$etaMat <- etaMat
  }
  # internal: the "sa" covariance recompute at a fit's estimates holds every
  # population parameter where it was supplied (.covEngineControl, .saemHoldCfg)
  if (isTRUE(.xtra$saemHoldPar)) {
    .ret$saemHoldPar <- TRUE
  }
  # internal: that recompute continues a SAEM fit's chains (.saemChainState)
  if (!is.null(.xtra$saemWarmState)) {
    checkmate::assertList(.xtra$saemWarmState, .var.name = "saemWarmState")
    checkmate::assertMatrix(
      .xtra$saemWarmState$phiM,
      mode = "numeric",
      any.missing = FALSE,
      .var.name = "saemWarmState$phiM"
    )
    checkmate::assertNumeric(
      .xtra$saemWarmState$sigma2,
      lower = 0,
      finite = TRUE,
      null.ok = TRUE,
      .var.name = "saemWarmState$sigma2"
    )
    checkmate::assertMatrix(
      .xtra$saemWarmState$mpostPhi,
      mode = "numeric",
      any.missing = FALSE,
      null.ok = TRUE,
      .var.name = "saemWarmState$mpostPhi"
    )
    .ret$saemWarmState <- .xtra$saemWarmState
  }
  .ret <- c(.ret, .covRe)
  class(.ret) <- "saemControl"
  .ret
}

.saemDeparseProposal <- function(proposal) {
  if (identical(proposal, "omega")) {
    return(paste0("rwProposal=", deparse1(proposal)))
  }
  character(0)
}

.saemDeparseExtra <- function(default, name, value) {
  if (name == "DEBUG") {
    return(paste0("trace=", .deparseValue(value)))
  }
  if (name == "mcmc") {
    .ret <- character(0)
    # both are written when integer or named, since c(nBurn, nEm) is integer only then
    .both <- !identical(storage.mode(default$mcmc$niter), storage.mode(value$niter)) ||
      !is.null(names(value$niter))
    if (isTRUE(value$nBurnAuto)) {
      .ret <- c(.ret, 'nBurn="auto"')
      if (value$nBurnMin != formals(saemControl)$nBurnMin) {
        .ret <- c(.ret, paste0("nBurnMin=", .deparseValue(value$nBurnMin)))
      }
      if (.both || value$niter[1] != formals(saemControl)$nBurnMax) {
        .ret <- c(.ret, paste0("nBurnMax=", .deparseValue(value$niter[1])))
      }
      if (.both || default$mcmc$niter[2] != value$niter[2]) {
        .ret <- c(.ret, paste0("nEm=", .deparseValue(value$niter[2])))
      }
    } else if (!identical(default$mcmc$niter, value$niter)) {
      if (.both || default$mcmc$niter[1] != value$niter[1]) {
        .ret <- c(.ret, paste0("nBurn=", .deparseValue(value$niter[1])))
      }
      if (.both || default$mcmc$niter[2] != value$niter[2]) {
        .ret <- c(.ret, paste0("nEm=", .deparseValue(value$niter[2])))
      }
    }
    if (!identical(default$mcmc$nmc, value$nmc)) {
      .ret <- c(.ret, paste0("nmc=", .deparseValue(value$nmc)))
    }
    if (!is.null(value$nmcEm)) {
      .ret <- c(.ret, paste0("nmcEm=", .deparseValue(value$nmcEm)))
    }
    if (!is.null(value$rmcmc) && !identical(default$mcmc$rmcmc, value$rmcmc)) {
      .ret <- c(.ret, paste0("rmcmc=", .deparseValue(value$rmcmc)))
    }
    .ret <- c(.ret, .saemDeparseProposal(value$proposal))
    # nu is written only when supplied (nuAuto FALSE), even at its default; an
    # automatic nu may have been raised by the fit (.saemAutoNu) and is redone
    if (!isTRUE(value$nuAuto) && (!identical(default$mcmc$nu, value$nu) || isTRUE(default$mcmc$nuAuto))) {
      .ret <- c(.ret, paste0("nu=", .deparseValue(value$nu)))
    }
    return(paste0(.ret, collapse = ","))
  }
  NA_character_
}

#' @export
rxUiDeparse.saemControl <- function(object, var) {
  .ret <- .deparseControl(object, var, saemControl(), "genRxControl", fun = .saemDeparseExtra)
  # an rxControl generated at a sigdig that could not be recovered
  if (isTRUE(object$genRxControl) && !is.null(.ret[[3]]$rxControl)) {
    .ret[[3]]$genRxControl <- TRUE
  }
  .ret
}

#' Sampling density of a SAEM data set
#'
#' @param dat translated data set from `rxode2::etTrans()`
#' @param nObs observations of each subject, used when `rxode2` cannot
#'   classify `dat`
#' @return the sparsest of the overall and per-endpoint `rxode2::rxSparseRich()`
#'   types: `"sparse"`, `"mixed"` or `"rich"`
#' @noRd
.saemSampling <- function(dat, nObs) {
  .rsr <- get0("rxSparseRich", envir = asNamespace("rxode2"), inherits = FALSE)
  .sr <- NULL
  if (is.function(.rsr) && inherits(dat, "rxEtTran")) {
    .sr <- tryCatch(.rsr(dat), error = function(e) NULL)
  }
  if (is.null(.sr)) {
    # rxode2 before rxSparseRich(): the same rule on all observations
    .m <- mean(nObs)
    .s <- if (length(nObs) < 2L) 0 else stats::sd(nObs)
    .type <- if (.m < 4) {
      "sparse"
    } else if (.m - .s < 4) {
      "mixed"
    } else {
      "rich"
    }
  } else {
    .type <- c(.sr$type, .sr$endpoint$type)
  }
  c("sparse", "mixed", "rich")[min(match(.type, c("sparse", "mixed", "rich")))]
}

#' Number of SAEM chains for a data set
#'
#' @param nmc `saemControl(nmc=)`: a count, `"auto"` or `"monolix"`
#' @param nObs observations of each subject
#' @param residMcmc `TRUE` when the chains also sample residual parameters
#'   (saem's temporary etas)
#' @param mixture `TRUE` for a `mix()` model
#' @param sampling `"sparse"`, `"mixed"` or `"rich"` (`.saemSampling()`);
#'   computed from `nObs` when `NULL`
#' @return integer number of chains; `"auto"` gives 3 for 25 subjects or
#'   fewer, sparse sampling, `residMcmc` or `mixture`, 1 for 50 or more
#'   richly sampled subjects, else 2; `"monolix"` gives `ceiling(50 / N)`
#' @noRd
.saemNmc <- function(nmc, nObs, residMcmc = FALSE, mixture = FALSE, sampling = NULL) {
  .n <- length(nObs)
  if (identical(nmc, "monolix")) {
    return(as.integer(ceiling(50 / .n)))
  }
  if (!identical(nmc, "auto")) {
    return(as.integer(nmc))
  }
  if (is.null(sampling)) {
    sampling <- .saemSampling(NULL, nObs)
  }
  if (.n <= 25L || residMcmc || mixture || sampling == "sparse") {
    return(3L)
  }
  if (.n >= 50L && sampling == "rich") {
    return(1L)
  }
  2L
}
