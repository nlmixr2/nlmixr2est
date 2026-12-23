# est="impmap" -- importance-sampling EM.
#
# impmap centers a multivariate-normal proposal at each subject's MAP mode
# (produced by the mu-referenced FOCEI inner problem, muModel="lin"), draws
# importance samples, and updates the population parameters by an EM step.
# The numerical kernel lives in C++ (src/imp.cpp); this file is orchestration
# only: control construction, dispatch, and post-fit assembly.

# Per-model M-step index maps stamped on the RUNTIME control by
# .impmapFamilyFit.  They are neither impmapControl() nor foceiControl()
# arguments, so both the down-conversion and impmapControl()'s own `...` have to
# know about them.
.impmapIdxMapNames <- c("impMuThetaIdx", "impMuEtaIdx", "impThetaSensIdx", "impOmegaFixedEta")

#' Validate a control's `covCrossLegs`: 2 or 4
#' @param x value to check
#' @return integer
#' @noRd
.covCrossLegsArg <- function(x) {
  checkmate::assertIntegerish(x, len = 1, any.missing = FALSE, .var.name = "covCrossLegs")
  checkmate::assertChoice(as.integer(x), c(2L, 4L), .var.name = "covCrossLegs")
  as.integer(x)
}

# Importance-sampling / EM control names -- stripped when down-converting to a
# plain foceiControl for the MAP inner problem / output.
.impmapIsControlNames <- c(
  "isample",
  "covNewtonWarn",
  "covCrossLegs",
  "nIter",
  "mapIter",
  "gamma",
  "gammaMethod",
  "gammaMethodUser",
  "combSensUser",
  "gammaRule",
  "df",
  "auto",
  "autoNonNormal",
  "autoNonmemSparse",
  "autoDfPatience",
  "iscaleMin",
  "iscaleMax",
  "iaccept",
  "nBurn",
  "burnFreezeOmega",
  "ctol",
  "nConvWindow",
  "impSeed",
  "impCov",
  "impFrozen",
  "proposal",
  "propMixScale",
  "propMixWeight",
  "qr",
  "qrShift",
  "qrRefresh",
  "qrScramble",
  "sir",
  "sirSample",
  # est="its" marker set by itsControl()
  "its",
  # internal M-step index maps added in .impmapFamilyFit;
  # not foceiControl() arguments, so they must be dropped
  # when down-converting (e.g. .setOfvFo's do.call(foceiControl))
  .impmapIdxMapNames,
  # combined eta+theta sensitivity build (#958): an
  # impmap-internal request for the fused inner model;
  # not a foceiControl() argument either.
  "combSens",
  # whether the theta-sensitivity model scores the inner density (#1704)
  "impThetaSensDensity"
)

# Validate proposal / mixture arguments.  Every test is on the VALUE rather
# than missing(), so do.call(impmapControl, ctl) round-trips idempotently -- a
# round-trip supplies df=0 explicitly, which is conflict-free.
#' @noRd
.impmapAssertProposal <- function(proposal, df, propMixScale, propMixWeight) {
  checkmate::assertNumeric(df, len = 1, any.missing = FALSE, .var.name = "df")
  if (identical(proposal, "normal") && df > 0) {
    stop("'df' > 0 contradicts proposal=\"normal\"; use proposal=\"t\" or df=0", call. = FALSE)
  }
  if (identical(proposal, "t") && df <= 0) {
    stop("proposal=\"t\" needs 'df' > 0", call. = FALSE)
  }
  if (proposal %in% c("laplace", "mixture") && df > 0) {
    stop("'df' applies only to proposal=\"t\"", call. = FALSE)
  }
  checkmate::assertNumeric(
    propMixScale,
    min.len = 2,
    max.len = 3,
    any.missing = FALSE,
    lower = .Machine$double.eps,
    finite = TRUE,
    .var.name = "propMixScale"
  )
  checkmate::assertNumeric(
    propMixWeight,
    len = length(propMixScale),
    any.missing = FALSE,
    lower = .Machine$double.eps,
    finite = TRUE,
    .var.name = "propMixWeight"
  )
  # component 1 IS the Laplace-approximation covariance, which is what anchors
  # the meaning of gamma; a mixture of one is not a mixture (and would not be
  # bit-identical to "normal" anyway -- the log-sum-exp reassociates).
  if (!isTRUE(all.equal(propMixScale[1], 1))) {
    stop("'propMixScale' must start at 1", call. = FALSE)
  }
  if (any(diff(propMixScale) <= 0)) {
    stop("'propMixScale' must be strictly increasing", call. = FALSE)
  }
  # weights already normalized are kept, so a normalized set rebuilds the same
  .sum <- sum(propMixWeight)
  if (abs(.sum - 1) > 4 * .Machine$double.eps) {
    propMixWeight <- propMixWeight / .sum
  }
  list(scale = as.double(propMixScale), weight = as.double(propMixWeight))
}

#' Control options for the impmap (importance-sampling EM) estimation method
#'
#' A NONMEM-style Monte Carlo importance-sampling EM built on the mu-referenced
#' FOCEI MAP.  The proposal density for each subject is centered at the MAP mode
#' (`muModel="lin"`); mu-referenced population parameters are updated by the EM
#' gradient, while non-mu parameters (structural and residual error) are updated
#' by a symbolic-sensitivity Newton step -- the importance-sampling-weighted
#' score and Gauss-Newton information built from the analytic `d(f)/d(theta)` and
#' `d(V)/d(theta)` (exact censored partials for BLQ/M2/M3/M4 points).
#'
#' @inheritParams foceiControl
#' @param ... Parameters used in the default `foceiControl()`
#' @param isample Number of importance samples drawn per subject per iteration
#'   (NONMEM ISAMPLE).  Either a single count used for every subject, or a
#'   vector of length `nsub` giving a count **per subject**.
#'
#'   Per-subject counts are the NM7 Technical Guide's own remedy for poor
#'   coverage (its derivation is Gaussian throughout and never mentions a t
#'   proposal): a subject whose weights are badly behaved can be given more
#'   samples without charging every other subject for them.  Note this treats
#'   the symptom rather than the cause -- more draws from a proposal whose
#'   tails are too light still gives weights with infinite variance, which
#'   `fit$env$impPsisK` will show.  See `df` for the shape-based remedy.
#' @param nIter Maximum number of importance-sampling EM iterations.  `0`
#'   evaluates at the supplied parameters: one E-step with no M-step (like
#'   NONMEM `EONLY=1`); `nBurn` is ignored.
#' @param mapIter MAP-assist period, in EM iterations.  `1` (default)
#'   re-centers the proposal at each subject's MAP mode every iteration; `k > 1`
#'   re-centers every `k`th iteration; `0` never re-centers after the startup
#'   MAP pass.
#'
#'   The MAP search is the mu-referenced FOCEI inner problem and is the dominant
#'   per-iteration cost of `est="impmap"`, so raising `mapIter` trades proposal
#'   accuracy for speed.  It is worth raising once the population parameters are
#'   moving slowly enough that the mode barely shifts between iterations, and
#'   not before -- a proposal centered away from the mode costs effective sample
#'   size, which `fit$env$impNeffFrac` will show.
#'
#'   A skipped iteration does not freeze the proposal center: the M-step reseeds
#'   every subject's eta with its conditional mean, so the proposal still moves
#'   each iteration -- it is the MAP re-optimization, not the center, that is
#'   skipped.  The covariance is still built from the inner Hessian there, which
#'   is what distinguishes this from `est="imp"`; `est="imp"` uses the running
#'   conditional variance instead and is not the `mapIter = 0` case.
#'
#'   `mapIter` cannot change an `est="imp"` fit, which never re-centers at all.
#'
#'   **Measured trade-off.**  `mapIter = 3` against the default, same harness:
#'   theta RMSE 0.00102 vs 0.00157 (1 ETA), 0.00130 vs 0.00144 (3 ETAs), 0.00173
#'   vs 0.00173 (general `ll()`), with `Omega` RMSE, effective sample size and
#'   k-hat essentially unmoved.  On those fixtures skipping two MAP searches in
#'   three is close to free, which is the point of the knob.
#'
#'   At 8 ETAs it becomes a genuine trade rather than a free saving, and in a
#'   direction worth knowing: theta RMSE 0.0205 against 0.0146 (worse), but
#'   Pareto k-hat +0.88 against +0.97 and the number of subjects above 0.7 down
#'   from 2.1 to **0.25** -- by a wide margin the healthiest sampler of any
#'   setting measured on that fixture.  Re-optimizing the mode every iteration
#'   is not automatically the safer choice at high eta dimension.
#'
#'   `1` stays the default: it is the previous behaviour, and it never runs a
#'   stale proposal.  Raise it when the per-iteration MAP cost matters (it is
#'   the inner FOCEI problem, so it scales with how hard that is), and watch
#'   `fit$env$impNeffFrac` -- a proposal centred away from the mode costs
#'   effective sample size on a model whose mode moves quickly.
#' @param nBurn Number of burn-in EM iterations run before the `nIter` budget,
#'   to let the proposal-scale (`gamma`) and `auto` controllers settle before
#'   the estimates they influence are judged.  `0` (default) is no burn-in.
#'
#'   These are EXTRA iterations, not carved out of `nIter`, so raising `nBurn`
#'   never silently shortens the fit; a fit runs at most `nBurn + nIter`
#'   iterations.  Everything runs normally during them -- the E-step, both
#'   controllers, and the theta M-step -- except that convergence cannot fire,
#'   and `Omega` is held when `burnFreezeOmega = TRUE`.
#'
#'   Burn-in iterations are the first `nBurn` rows of `$parHist` and of
#'   `fit$env$impObjTrace`; `fit$env$impNburn` reports how many there were.
#'
#'   **Measured trade-off.**  `nBurn = 5, burnFreezeOmega = TRUE` against the
#'   default, same harness as `proposal`: theta RMSE 0.00140 vs 0.00157 (1 ETA),
#'   0.00185 vs 0.00144 (3 ETAs), 0.00104 vs 0.00173 (general `ll()`); `Omega`
#'   RMSE worse on all three (0.00404 / 0.00261 / 0.00249 against 0.00344 /
#'   0.00184 / 0.00170), for 2-5 extra iterations.
#'
#'   **It can be much worse than that, so do not switch it on speculatively.**
#'   On an 8-ETA warfarin PK/PD fit the same setting gave theta RMSE 0.149
#'   against 0.0146 for the default -- ten times worse -- with k-hat and the
#'   failing-subject count both degraded (+1.30 / 3.1 against +0.97 / 2.1).
#'   Holding `Omega` while the thetas move is a coherent thing to want, but on a
#'   high-dimensional model the thetas can travel a long way from an `Omega`
#'   that is not allowed to follow, and the fit does not recover the difference
#'   in the iterations that remain.
#'
#'   Off by default, and worth trying only when a fit's `Omega` visibly
#'   overshoots in the first rows of `$parHist` and then has to come back --
#'   which is the specific failure it addresses.
#' @param burnFreezeOmega When `TRUE`, hold `Omega` at its starting value for
#'   the `nBurn` burn-in iterations while the structural and residual-error
#'   thetas update normally.  Ignored when `nBurn = 0`.
#'
#'   The case for it: the first EM iterations run under a proposal whose scale
#'   the controller has not yet adapted, and `Omega`'s update is the one that
#'   absorbs that -- it is built from the conditional variances
#'   (`Omega = mean(eta eta' + condVar)`), which an over- or under-dispersed
#'   proposal estimates badly.  Freezing it lets the thetas move the model
#'   toward the data while the proposal settles, instead of chasing an `Omega`
#'   excursion the fit then has to undo.
#'
#'   Convergence is not tested until the whole trailing `nConvWindow` lies past
#'   the burn-in, so a frozen `Omega` cannot be mistaken for a settled one.
#' @param gamma Initial proposal-variance inflation factor (NONMEM ISCALE); the
#'   proposal covariance is `gamma` times the inverse of the inner information
#'   matrix at the mode.
#' @param df Degrees of freedom of the importance-sampling proposal (NONMEM
#'   `DF`).  `0` (default) uses a multivariate **normal** proposal; any value
#'   `> 0` uses a multivariate **t** with that many degrees of freedom.
#'
#'   This changes the proposal's SHAPE rather than its width, and that is the
#'   distinction that matters.  `gamma` can only make a Gaussian proposal
#'   wider; it cannot give it heavier tails.  When the target posterior has
#'   heavier tails than the proposal, the importance weights have infinite
#'   variance -- and neither `xi` nor the Kish effective sample size can detect
#'   it, because the offending mass lies where the proposal rarely lands.  The
#'   Pareto k-hat diagnostic (`fit$env$impPsisK`) does detect it: `k > 0.7`
#'   means that subject's weights are unreliable.  A t proposal has polynomial
#'   tails that dominate a Gaussian target's, which bounds the weights.
#'
#'   NONMEM's guidance (Bauer, *NONMEM Tutorial Part II*) is to set a nonzero
#'   `DF` when there are fewer data points than etas, or for categorical data.
#'   Small values (3-8) are heavy; large values approach the Gaussian.
#' @param proposal Importance-sampling proposal family.  `"auto"` (default)
#'   resolves to `"t"` when `df > 0` and `"normal"` otherwise, so the historical
#'   `df` behaviour is unchanged.
#'
#'   * `"normal"` / `"t"` -- the multivariate normal and t proposals `df`
#'     already selected.  See `df` for the shape-versus-width discussion these
#'     all turn on.
#'   * `"laplace"` -- a spherical (Kotz-type) multivariate Laplace,
#'     `f(x) ~ exp(-sqrt(x' S^-1 x))`.  Its exponential tail dominates the joint
#'     target's, which for a bounded likelihood is at worst Gaussian, so the
#'     importance weights are BOUNDED by construction -- without having to pick
#'     a `df`, and without the low-`df` t's cost in effective sample size.  Its
#'     scale is covariance-matched (`S = Sigma/(p+1)`), so `gamma`, `iscaleMin`
#'     and `iscaleMax` mean what they mean for `"normal"`.
#'   * `"mixture"` -- a defensive scale mixture about the same mode,
#'     `sum_k w_k N(mode, c_k gamma Sigma)`, with `propMixScale` and
#'     `propMixWeight`.  A broad component covers what a narrow one misses, so
#'     the mixture is deliberately over-dispersed relative to `gamma * Sigma`.
#'     Note this does NOT bound the weights: its widest component is still
#'     Gaussian-tailed, so use `"laplace"` when that is what you need.
#'
#'   `auto` adapts `df` only on the normal/t axis -- its ladder encodes
#'   "Gaussian" as `df <= 0` and its constants were tuned against a Gaussian
#'   baseline, so a subject on `"laplace"` or `"mixture"` keeps its family.
#'   The `isample` budget reallocation still applies to every family.
#'
#'   `fit$env$impProposal` reports the resolved family and `fit$env$impPropInd`
#'   the per-subject families actually used, so an `auto` escalation from normal
#'   to t is visible.
#'
#'   **Measured trade-off.**  8 seeds, `isample = 300`, RMSE against an
#'   `isample = 8000` reference (`design/qrpem/qrpem-options-bench.R`), reported
#'   as theta RMSE / `Omega` RMSE / max Pareto k-hat / mean effective-sample
#'   fraction:
#'
#'   \itemize{
#'     \item 1 ETA -- `"normal"` 0.00157 / 0.00344 / -1.18 / 0.624;
#'       `"laplace"` 0.00128 / 0.00367 / -0.86 / 0.753;
#'       `"mixture"` 0.00173 / 0.00510 / -1.33 / 0.592
#'     \item 3 ETAs -- `"normal"` 0.00144 / 0.00184 / -0.22 / 0.724;
#'       `"laplace"` 0.00110 / 0.00229 / +0.28 / 0.817;
#'       `"mixture"` 0.00140 / 0.00296 / -0.33 / 0.668
#'     \item general `ll()` -- `"normal"` 0.00173 / 0.00170 / -0.66 / 0.658;
#'       `"laplace"` 0.00214 / 0.00227 / -0.31 / 0.798;
#'       `"mixture"` 0.00144 / 0.00208 / -0.67 / 0.611
#'     \item 8 ETAs (warfarin PK/PD) -- `"normal"` 0.01459 / 0.01941 / +0.97 /
#'       0.551; `"laplace"` 0.01161 / 0.01430 / +1.07 / 0.576;
#'       `"mixture"` 0.01905 / 0.02003 / +1.19 / 0.527
#'   }
#'
#'   `"auto"` stays the default -- no family wins everywhere -- but the 8-ETA
#'   row is the informative one and it is worth reading carefully.  It is the
#'   only fixture here whose sampler actually fails (2.1 subjects above k-hat
#'   0.7 under the default), and there `"laplace"` gives the best theta RMSE of
#'   every setting measured, 20% better than the default, with the best
#'   effective sample size.  On the three easy fixtures no subject exceeds 0.7
#'   under any setting, so there is nothing for a bounded-weight proposal to
#'   repair and it merely costs accuracy.  That is the rule of thumb: reach for
#'   `"laplace"` when `fit$env$impPsisK` shows a tail the `df` ladder is not
#'   fixing, not otherwise.
#'
#'   One honest caveat on the mechanism.  `"laplace"` improved ACCURACY at 8
#'   ETAs without improving k-hat itself (+1.07 against +0.97).  Bounded weights
#'   are an asymptotic guarantee, and 300 samples in 8 dimensions is not the
#'   asymptotic regime; the tail here is also not the non-identified kind the
#'   `autoNonmemSparse` note describes, since every subject has 13 observations
#'   for its 8 random effects.  So take the accuracy gain as measured and the
#'   tail argument as theory that this fixture does not confirm.
#' @param propMixScale Component variance multipliers for
#'   `proposal="mixture"`, length 2 or 3, starting at `1` and strictly
#'   increasing.  Used as given: component 1 is the Laplace-approximation
#'   covariance itself and the rest are the wider defensive components, so the
#'   mixture's covariance is `(sum_k w_k c_k) * gamma * Sigma` -- deliberately
#'   wider than `gamma * Sigma`, which is the whole mechanism.  `gamma` still
#'   scales the entire mixture, so `iscaleMin`/`iscaleMax` still bound it.
#' @param propMixWeight Component weights for `proposal="mixture"`, same length
#'   as `propMixScale`, positive, normalized internally.
#' @param auto NONMEM `AUTO=1` equivalent: adapt the proposal degrees of
#'   freedom, the sample count and the acceptance target **per subject** rather
#'   than applying one global setting to everybody.
#'
#'   * **`df`** -- any subject gets a heavy-tailed t proposal when the model is
#'     not transformably normal, and any subject whose Pareto k-hat reports tail
#'     failure gets one on that evidence.  The tutorial's other trigger, "fewer
#'     data points than there are ETAs", is **not** applied on its own -- see
#'     `autoNonmemSparse`.  An escalation that fails to improve k-hat over two
#'     iterations is withdrawn, since a heavy tail the data creates is not
#'     repairable by proposal shape.
#'   * **`isample`** -- the total sample budget (`isample * nsub`) is
#'     reallocated toward subjects whose effective-sample fraction is lowest,
#'     the tutorial's "many ETAs or ... large stochastic fluctuations".  It is
#'     load-balancing, not a cost increase.  Note sample count is deliberately
#'     *not* driven by Pareto k-hat: a heavy tail is not repairable by more
#'     draws (see `df`).
#'   * **`iaccept`** -- lowered to 0.2 for the same sparse/categorical
#'     subjects, per the tutorial.
#'
#'   The concrete values (the `df` ladder, the k-hat thresholds, the budget
#'   reallocation rule) are **nlmixr2's choices**.  NONMEM does not publish what
#'   `AUTO=1` picks internally; only the triggers and `IACCEPT ~ 0.2` are
#'   documented.  Unlike NONMEM's AUTO, which its own tutorial warns "may result
#'   in lack of stochastic reproducibility", this remains seeded and
#'   thread-count independent.
#'
#'   Per-subject values are reported in `fit$env$impDfInd`,
#'   `fit$env$impNsampleInd` and `fit$env$impIacceptInd`.
#'
#'   **Measured trade-off.**  `auto = TRUE` (the default) improves the *tail*
#'   behaviour of the importance weights and the accuracy of `Omega`, at some
#'   cost in Monte-Carlo noise on the objective.  On theophylline with three
#'   ETAs -- a one-ETA model has no tail failure to fix, so it shows nothing
#'   either way -- against a reference computed at `isample = 8000`, over 8
#'   seeds:
#'
#'   \itemize{
#'     \item `auto = FALSE`: max Pareto k-hat 0.941, 2.38 subjects above 0.7;
#'       objective RMSE 0.0113, `Omega` RMSE 0.00406
#'     \item `auto = TRUE`: max Pareto k-hat 0.571, 0.25 subjects above 0.7;
#'       objective RMSE 0.0165, `Omega` RMSE 0.00301
#'   }
#'
#'   So `auto` removes the tail failure and estimates `Omega` about 26% more
#'   accurately, for about 46% more Monte-Carlo noise on the objective.  It is
#'   on by default because weights with infinite variance are a correctness
#'   problem -- their error is unbounded in the worst case -- whereas the extra
#'   noise is a bounded, measurable cost.  Setting `df` globally gives a better
#'   objective still on a model that is uniformly heavy-tailed, but costs 75%
#'   more objective RMSE on one that is not, which is why it is not the default.
#'
#'   Set `auto = FALSE` to recover the previous behaviour exactly (that path
#'   remains bit-identical to earlier versions), which is worth doing when you
#'   want the tightest possible objective on a model whose `fit$env$impPsisK`
#'   values are already comfortably below 0.7.
#' @param autoNonmemSparse Apply the NONMEM tutorial's `nobs < neta` trigger
#'   unconditionally, so a subject with fewer observations than random effects
#'   always gets a t proposal.  `FALSE` (default) leaves such subjects to the
#'   Pareto k-hat evidence like any other, and withdraws an escalation that does
#'   not improve k-hat within two iterations.
#'
#'   The default diverges from the tutorial deliberately, on measurement.  On a
#'   fixture built to the tutorial's own definition of sparse (2 observations, 3
#'   etas), 8 seeds against an `isample = 8000` reference, applying the rule made
#'   every number worse -- objective RMSE 0.1517 -> 0.2059, `Omega` RMSE 0.02379
#'   -> 0.03163, and *more* failing subjects (3.88 -> 4.88).  With fewer
#'   observations than random effects the individual posterior is not identified,
#'   so the heavy tail is structural and no proposal shape repairs it; the
#'   reference itself still reads max k-hat 0.794.
#'
#'   Set `TRUE` to get the documented NONMEM rule anyway.  NONMEM's own testing
#'   is not published and was not done on these models, so someone who measures
#'   the opposite on their own problem should be able to have it.
#' @param autoDfPatience Number of consecutive iterations an escalated `df` may
#'   fail to improve Pareto k-hat before that escalation is withdrawn and the
#'   subject returned to the proposal it had without it.  `0` never withdraws.
#'   Withdrawal is final, so escalation and withdrawal cannot oscillate, and it
#'   never goes below the `df` the model itself requires -- a non-normal endpoint
#'   keeps its t proposal.
#'
#'   A rung is judged against what the subject manages WITHOUT any escalation,
#'   measured while it sits there, so deterioration that happens before any
#'   escalation is tracked and an escalation is never credited for it.
#' @param gammaMethod How the proposal scale `gamma` is adapted during the EM.
#'
#'   `"auto"` (default) picks per model: `"individual"` when the model is not
#'   transformably normal -- a general log-likelihood (`ll()`) endpoint, or a
#'   count/categorical/time-to-event distribution -- and `"global"` otherwise.
#'   That is the split the hypothesis actually rests on: `gamma = 1` is already
#'   the efficient proposal when the individual posterior is close to Gaussian,
#'   so a normal model gains nothing from per-subject adaptation and would only
#'   pay for it in effective sample size, while a general-likelihood model is
#'   exactly where the posteriors go non-Gaussian and per-subject coverage
#'   starts to vary.  The test is `all(ui$predDf$distribution == "norm")`, the
#'   same line [rxode2::assertRxUiTransformNormal()] draws.  The resolved value
#'   is reported in the fit's `$runInfo`.
#'
#'   `"global"` keeps one scale shared by every subject, inflated (never
#'   relaxed) only when the *mean* Kish effective-sample fraction falls below
#'   `iaccept`.  It leaves `gamma` at its efficient starting value while
#'   coverage is healthy, which is the right behaviour when the individual
#'   posteriors are close to Gaussian.
#'
#'   `"individual"` gives every subject its own `gamma_i` and adapts it
#'   two-sided toward a target on that subject's `xi_i`, clamped to
#'   `[iscaleMin, iscaleMax]`.  This follows NONMEM's *objective* -- the NM7
#'   Technical Guide states that `gamma` is per-subject (eq. 1.90) and is
#'   "continually adjusted so that xi_i approximates IACCEPT" (note after
#'   eq. 1.76), bounded by `ISCALE_MIN`/`ISCALE_MAX` -- but the guide publishes
#'   no update formula, so the functional form used here is nlmixr2's own.
#'   Prefer this when the
#'   individual posteriors are heavy-tailed or the design is heterogeneous:
#'   a global scale is driven by the mean, so a handful of badly-covered
#'   subjects never trip it and their likelihood and `Omega` contributions end
#'   up carried by a few samples.
#'
#'   The two modes report *different* efficiency statistics -- `"individual"`
#'   targets `xi` (the mean normalized importance weight, NONMEM's `IACCEPT`
#'   quantity) while `"global"` targets the Kish effective-sample fraction.
#'   These are not comparable; the fit's `$runInfo` says which is in force.
#' @param gammaRule How the SHARED (`gammaMethod="global"`) proposal scale is
#'   adapted.  Ignored for `gammaMethod="individual"`, which always follows
#'   NONMEM's two-sided per-subject rule.
#'
#'   `"floor"` treats `iaccept` as a one-sided FLOOR on the mean Kish
#'   effective-sample fraction: `gamma` stays at its efficient starting value
#'   while coverage is healthy and is inflated only when coverage drops below the
#'   floor.  It never comes back down.
#'
#'   `"target"` (default) follows the NM7 Technical Guide, which says `gamma` is
#'   "continually adjusted so that xi_i approximates IACCEPT" -- adapted BOTH
#'   ways, on `xi` rather than the Kish fraction, using the same analytic
#'   inversion as the per-subject controller (`gamma * (xi/iaccept)^(2/neta)`,
#'   capped 1.25x each way and clamped to `[iscaleMin, iscaleMax]`).
#'
#'   The two rules settle at different operating points, so they are not
#'   interchangeable, and constants tuned against one do not carry over to the
#'   other.
#'
#'   **Measured trade-off** (theophylline, 6 seeds, `isample = 300`, RMSE against
#'   an `isample = 6000` reference):
#'
#'   \itemize{
#'     \item 3 ETAs -- `"floor"`: theta RMSE 0.00185, `Omega` RMSE 0.00298, max
#'       Pareto k-hat 0.604, 0.33 subjects above 0.7, converged 100% of seeds.
#'       `"target"`: theta RMSE 0.00257, `Omega` RMSE 0.00378, max k-hat -0.491,
#'       0 subjects above 0.7, converged 0%.
#'     \item 8 ETAs -- `"floor"` never adapts at all (`gamma` pinned at 1.0 with
#'       `xi` 1.35, i.e. a proposal far too narrow), because it watches the mean
#'       Kish fraction, which stays healthy while `xi` says the proposal is
#'       wrong.  `"target"` moves `gamma` to 1.25 and puts `xi` on 0.41.
#'   }
#'
#'   So `"target"` fixes the tail and is the only rule that reacts at high ETA
#'   dimension, but it pays for it: putting `xi` on `iaccept` deliberately widens
#'   the proposal (`gamma` 1.79 on the 3-ETA fixture), which costs effective
#'   sample size (0.96 to 0.70) and adds Monte-Carlo noise to the objective --
#'   enough that the fit often does not meet `ctol` within `nIter`.
#'
#'   `"target"` is the default: tuned against tuned, it wins every column at 3
#'   ETAs and is the only rule that adapts at all at 8 ETAs.  Its cost is on the
#'   1-ETA fixture, where it roughly doubles theta RMSE (0.00113 to 0.00224) and
#'   takes about twice as many iterations.  That trade follows the same weighting
#'   `auto` uses: weights with infinite variance are a correctness problem whose
#'   error is unbounded, while the extra Monte-Carlo noise is bounded and
#'   measurable.
#'
#'   Choose `"floor"` for the previous behaviour -- a proposal left at its
#'   efficient starting value while coverage is healthy.  It is also what the
#'   tail-machinery tests pin, because `"target"` repairs the tail itself and
#'   leaves the `df` ladder nothing to fix.
#'
#'   **The tuned constants travel with the rule.**  Selecting a rule also selects
#'   its tuned defaults (`nConvWindow` 20 for `"target"`, 10 for `"floor"`), so
#'   switching to the NONMEM method does not silently run NONMEM's law on the
#'   other rule's tuning.  An explicitly supplied value always wins.
#' @param iscaleMin,iscaleMax Lower/upper bounds for the adapted `gamma`
#'   (NONMEM ISCALE_MIN / ISCALE_MAX).  Both bounds are reachable under
#'   `gammaRule="target"`; under `"floor"` `gamma` only ever moves up, so only
#'   `iscaleMax` can bind.
#' @param iaccept Minimum importance-sampling effective-sample fraction
#'   (NONMEM IACCEPT).  The proposal scale `gamma` is kept at its efficient
#'   starting value while the achieved fraction stays at or above `iaccept`, and
#'   is inflated (toward `iscaleMax`) only when it drops below this floor.
#' @param ctol Convergence tolerance on the windowed objective-function change;
#'   `NULL` derives it from `sigdig`.
#' @param nConvWindow Length of the trailing iteration window used to average
#'   the objective-function change for convergence (NONMEM-style CTYPE).
#' @param muModel Mu-referencing variant for the MAP inner problem; for
#'   `impmapControl()` this is always `"lin"` and cannot be changed.
#' @param impSeed Base seed for the per-subject thread-safe (threefry) RNG
#'   streams; results are reproducible and independent of the thread count.
#' @param covMethod Covariance method.  `"imp"` (default) computes the
#'   Monte-Carlo importance-sampling observed-information covariance for the
#'   estimated thetas and Omega elements: a finite-difference Hessian of the
#'   importance-sampling objective over fixed common-random-number samples,
#'   taken in the parameterization the fit estimates Omega in (the entries of
#'   `chol(Omega^-1)`) and mapped to the Omega variances and covariances by the
#'   delta method.  It is stashed as `$impCov` / `$impSe` (`$impCovInternal` in
#'   the estimation parameterization, `$impCovJacobian` the map) and installed
#'   as the fit covariance when it is positive definite.  Otherwise the
#'   information is repaired as the FOCEI `"|r|"` covariance is, by
#'   `sqrtm(info %*% info)`, and its mapped inverse is installed as `"|imp|"`
#'   with a warning; when that fails too, a warning says why and no
#'   covariance is installed.  The theta standard
#'   errors match the Hessian-based FOCEI covariance, though the variance of a
#'   tightly-determined random effect (an Omega diagonal) can be
#'   over-estimated because the fixed samples barely span its prior variation.
#'   `"analytic"`, `"r,s"`, `"r"`, `"s"` instead compute the FOCEI covariance
#'   post-fit at the converged estimates (see [foceiControl()]); `""` skips the
#'   covariance step.
#' @param covCrossLegs Points the `covMethod = "imp"` finite-difference
#'   Hessian takes for each theta-theta cross term: `2` (default; the (+,+) and
#'   (-,-) corners with the diagonal legs) or `4` (all four corners).  A
#'   `covFallback` to `"imp"` uses the [impCovControl()] defaults instead.
#' @param qr When `TRUE`, draw quasi-random (Sobol low-discrepancy) importance
#'   samples instead of pseudo-random Gaussian samples (QRPEM, Leary &
#'   Dunlavey PAGE 2012); the E-step integrals converge at O(1/N) instead of
#'   O(1/sqrt(N)).
#' @param qrShift Only used with `qr=TRUE`.  When `TRUE` each (iteration,
#'   subject) applies a random Cranley-Patterson shift to the Sobol points
#'   (seeded, thread-count independent); `FALSE` reuses one fixed Sobol point
#'   set everywhere (fully deterministic E-step, no RNG in the draw).
#' @param qrRefresh Only used with `qr=TRUE` and `qrShift=TRUE`.  When `TRUE`
#'   the shift is redrawn each iteration so residual quasi-random error
#'   averages out over the EM; `FALSE` draws one shift per subject at the fit
#'   start, making each EM iteration a deterministic map (smoothest objective
#'   trace).
#' @param qrScramble Only used with `qr=TRUE`.  Scrambling of the Sobol point
#'   set: `"none"` (default) uses the raw sequence, randomized only by the
#'   Cranley-Patterson shift; `"owen"` applies a hash-based nested uniform
#'   (Owen) scramble; `"lms"` applies a linear matrix scramble with a digital
#'   shift.
#'
#'   A Cranley-Patterson shift randomizes the point set but leaves the
#'   correlation structure between the sequence's dimensions intact; scrambling
#'   permutes the digits and breaks it.
#'
#'   **Measured trade-off, and it is not the one the paragraph above suggests.**
#'   The scramble's advantage over the shift is real but does NOT grow with the
#'   number of random effects: on a smooth test integrand at `isample = 300` it
#'   is 1.79x at one dimension and 1.53x at twelve.  And it lands on the E-STEP
#'   INTEGRAL rather than on the estimates -- single-iteration importance-
#'   sampling `-2LL` RMSE 0.056 under `"owen"` against 0.080 unscrambled (3
#'   ETAs), while converged parameter accuracy is unmoved or worse.  Against an
#'   `isample = 8000` reference over 8 seeds, theta RMSE:
#'
#'   \itemize{
#'     \item 1 ETA -- shift 0.00022, `"owen"` 0.00018, `"lms"` 0.00022
#'     \item 3 ETAs -- shift 0.00031, `"owen"` 0.00045, `"lms"` 0.00049
#'     \item general `ll()` -- shift 0.00020, `"owen"` 0.00032, `"lms"` 0.00028
#'     \item 8 ETAs -- shift 0.01493, `"owen"` 0.01787, `"lms"` 0.01924
#'   }
#'
#'   So `"none"` stays the default: at the eta dimension where a scramble was
#'   expected to pay off most it is the worst of the three on theta, and it
#'   never improves Pareto k-hat.  Set `"owen"` when the quantity you care about
#'   is the reported importance-sampling objective (`fit$env$impObj`, e.g. for
#'   comparing models by IS likelihood) rather than the parameter estimates --
#'   that is the integral it measurably improves.
#'
#'   Scrambling IS the randomization, so it REPLACES the shift rather than
#'   composing with it: `qrShift` is ignored when this is not `"none"`, while
#'   `qrRefresh` still decides whether the randomization is redrawn each
#'   iteration (`FALSE` pins one scramble per subject, making each EM iteration
#'   a deterministic map).  The scramble key is derived arithmetically from
#'   `impSeed` and the (iteration, subject, dimension) indices rather than drawn
#'   from the RNG, so it consumes no draws and the fit stays reproducible and
#'   independent of the thread count.
#'
#'   `"lms"` is named for the method (Matousek/Tezuka linear matrix scrambling)
#'   and is not a claim to reproduce any particular vendor's variant.
#' @param sir When `TRUE`, accelerate the non-mu / residual-error M-step by
#'   SIR (sampling-importance-resampling): the theta-sensitivity Newton step
#'   uses `sirSample` equal-weight resampled points per subject instead of all
#'   `isample` weighted samples.
#' @param sirSample Number of SIR resampled points per subject; `NULL` uses
#'   `max(25, ceiling(isample/10))`.  Must be at most `isample`.
#' @param combSens Where the sensitivity columns of the non-mu (structural or
#'   residual-error) thetas live.  `TRUE` carries them on the inner model (the
#'   combined eta+theta build, #958); `FALSE` uses a separate model without
#'   eta sensitivities, which the E-step solves once per sample for both the
#'   weight and the M-step's Newton step (#1704).  `NULL` (the default) uses
#'   `FALSE` when every endpoint is an untransformed Gaussian, otherwise
#'   `TRUE`.
#' @inheritParams saemControl
#' @return impmapControl object
#' @export
#' @author Matthew L. Fidler
#' @examples
#'
#' impmapControl()
impmapControl <- function(
  sigdig = 3,
  ...,
  isample = 300L,
  nIter = 100L,
  mapIter = 1L,
  nBurn = 0L,
  burnFreezeOmega = FALSE,
  gamma = 1.0,
  gammaMethod = c("auto", "global", "individual"),
  gammaRule = c("target", "floor"),
  df = 0,
  proposal = c("auto", "normal", "t", "laplace", "mixture"),
  propMixScale = c(1, 9),
  propMixWeight = c(0.9, 0.1),
  auto = TRUE,
  autoNonmemSparse = FALSE,
  autoDfPatience = 2L,
  iscaleMin = 0.1,
  iscaleMax = 10.0,
  iaccept = 0.4,
  ctol = NULL,
  nConvWindow = 10L,
  impSeed = 42L,
  covMethod = c("imp", "analytic", "r,s", "r", "s", "sa", ""),
  covNewtonWarn = 1,
  covCrossLegs = 2L,
  qr = FALSE,
  qrShift = TRUE,
  qrRefresh = TRUE,
  qrScramble = c("none", "owen", "lms"),
  sir = FALSE,
  sirSample = NULL,
  muModel = c("lin", "none"),
  combSens = NULL
) {
  checkmate::assertLogical(combSens, len = 1, any.missing = FALSE, null.ok = TRUE)
  muModel <- match.arg(muModel)
  gammaMethod <- match.arg(gammaMethod)
  gammaRule <- match.arg(gammaRule)
  # RULE-DEPENDENT DEFAULTS.  The tuned constants belong to the RULE, so switching
  # to the NONMEM rule must bring its constants with it -- otherwise the user gets
  # NONMEM's law running on the floor rule's tuning, which is the unfair pairing
  # this whole comparison was redone to avoid.  Only defaults are substituted: an
  # explicitly supplied value always wins (and a control round-tripped through
  # do.call(impmapControl, ctl) supplies everything, so it is idempotent).
  #
  # nConvWindow: 10 for "floor", 20 for "target".  The target rule tracks a
  # Monte-Carlo statistic, so it needs a longer window to average the noise out.
  # Measured (3 ETAs, 6 seeds, isample=300, RMSE vs an isample=6000 reference):
  #
  #   target w=10   thetaRMSE 0.00196  omegaRMSE 0.00266  maxK -0.356  iter 16
  #   target w=20   thetaRMSE 0.00167  omegaRMSE 0.00196  maxK -0.429  iter 27
  #   target w=30   thetaRMSE 0.00199  omegaRMSE 0.00291  maxK -0.451  iter 34
  #
  # w=20 is the accuracy optimum; w=30 costs iterations for nothing.
  if (identical(gammaRule, "target") && missing(nConvWindow)) {
    nConvWindow <- 20L
  }
  checkmate::assertLogical(qr, any.missing = FALSE, len = 1, .var.name = "qr")
  checkmate::assertLogical(qrShift, any.missing = FALSE, len = 1, .var.name = "qrShift")
  checkmate::assertLogical(qrRefresh, any.missing = FALSE, len = 1, .var.name = "qrRefresh")
  qrScramble <- match.arg(qrScramble)
  proposal <- match.arg(proposal)
  .propMix <- .impmapAssertProposal(proposal, df, propMixScale, propMixWeight)
  checkmate::assertLogical(sir, any.missing = FALSE, len = 1, .var.name = "sir")
  # isample may be a single count or one count PER SUBJECT (NONMEM's per-subject
  # ISAMPLE): a badly covered subject can buy more samples without charging
  # every other subject for them.
  checkmate::assertIntegerish(isample, any.missing = FALSE, min.len = 1, lower = 1, .var.name = "isample")
  checkmate::assertIntegerish(impSeed, any.missing = FALSE, len = 1, .var.name = "impSeed")
  .isampleAll <- as.integer(isample)
  # A per-subject vector must be exactly nsub long.  nsub is not known here, so
  # the length is checked at fit time in the kernel (it used to fall back to a
  # uniform max() and ignore a wrong-length vector without a word).
  # the scalar used for sizing / sirSample defaults / reporting is the largest
  .isample <- max(.isampleAll)
  if (is.null(sirSample)) {
    .sirSample <- max(25L, as.integer(ceiling(.isample / 10)))
  } else {
    checkmate::assertIntegerish(sirSample, any.missing = FALSE, len = 1, lower = 1, .var.name = "sirSample")
    .sirSample <- as.integer(sirSample)
  }
  if (.sirSample > .isample) {
    stop("'sirSample' (", .sirSample, ") cannot exceed 'isample' (", .isample, ")", call. = FALSE)
  }
  # covMethod="imp" drives the Monte-Carlo importance-sampling covariance in the
  # C++ kernel (op_focei.impCov); every other token is the post-fit FOCEI
  # covariance, so hand foceiControl a valid token (the estimation pass forces
  # covMethod=0L regardless -- see .impmapFamilyFit).
  .dots <- list(...)
  .impCov <- isTRUE(.dots$impCov) # may already be set on a round-tripped control
  .dots$impCov <- NULL # internal field; do not forward to foceiControl
  # internal: the "imp" covariance recompute at a fit's estimates runs E-steps
  # only, holding the parameters (.covEngineControl)
  .impFrozen <- isTRUE(.dots$impFrozen)
  .dots$impFrozen <- NULL
  # itsControl() marker; kept on a round-tripped control
  .its <- isTRUE(.dots[["its"]])
  .dots$its <- NULL
  # gammaMethodUser is stamped on the RUNTIME control by .impmapFamilyFit (it
  # records what the user asked for before "auto" was resolved).  A control that
  # has been round-tripped therefore carries it; keep it, but do not forward it
  # to foceiControl, which has no such argument.
  .gammaMethodUser <- .dots$gammaMethodUser
  .dots$gammaMethodUser <- NULL
  # combSensUser and impThetaSensDensity are stamped the same way
  .combSensUser <- .dots$combSensUser
  .dots$combSensUser <- NULL
  .dots$impThetaSensDensity <- NULL
  # autoNonNormal is likewise stamped on the RUNTIME control (it records whether
  # the resolved gammaMethod came out "individual"), and is not an argument here
  # either.  Without this, do.call(impmapControl, <a fit's own control>) died
  # with "unused argument: 'autoNonNormal'" -- so re-validating a completed fit's
  # control never worked.
  .autoNonNormal <- .dots$autoNonNormal
  .dots$autoNonNormal <- NULL
  # The four M-step index maps are stamped on the RUNTIME control by
  # .impmapFamilyFit and are not arguments here either.  Without pulling them
  # out, do.call(impmapControl, <a fit's own control>) died with "unused
  # argument: 'impMuThetaIdx', ..." -- which is the path
  # getValidNlmixrCtl.impmap takes, so re-fitting ANY completed imp-family fit
  # from the fit object (nlmixr2(fit, est="impmap")) failed outright.  They are
  # per-model and .impmapFamilyFit recomputes all four before every fit, so
  # carrying them is only about keeping the round-trip idempotent.
  .impIdxMaps <- .dots[.impmapIdxMapNames]
  names(.impIdxMaps) <- .impmapIdxMapNames
  .dots[.impmapIdxMapNames] <- NULL
  if (is.character(covMethod)) {
    covMethod <- .covMethodArg(covMethod, match.arg(covMethod))
    .impCov <- identical(covMethod, "imp")
    .foceiCovMethod <- if (.impCov) "analytic" else covMethod
  } else {
    # round-trip: covMethod is already a resolved foceiControl integer slot;
    # keep the impCov flag from the incoming control (read above)
    .foceiCovMethod <- covMethod
  }
  .control <- do.call(foceiControl, c(list(sigdig = sigdig), .dots, list(covMethod = .foceiCovMethod, muModel = "lin")))
  .control$impCov <- .impCov
  if (.impFrozen) {
    .control$impFrozen <- TRUE
  }
  if (.its) {
    .control$its <- TRUE
  }
  if (!is.null(.autoNonNormal)) {
    .control$autoNonNormal <- .autoNonNormal
  }
  for (.nm in .impmapIdxMapNames) {
    if (!is.null(.impIdxMaps[[.nm]])) .control[[.nm]] <- .impIdxMaps[[.nm]]
  }
  .control$isample <- .isampleAll
  checkmate::assertIntegerish(nIter, lower = 0, len = 1, any.missing = FALSE, .var.name = "nIter")
  .control$nIter <- as.integer(nIter)
  checkmate::assertIntegerish(mapIter, lower = 0, len = 1, any.missing = FALSE, .var.name = "mapIter")
  .control$mapIter <- as.integer(mapIter)
  checkmate::assertIntegerish(nBurn, lower = 0, len = 1, any.missing = FALSE, .var.name = "nBurn")
  checkmate::assertLogical(burnFreezeOmega, len = 1, any.missing = FALSE, .var.name = "burnFreezeOmega")
  .control$nBurn <- as.integer(nBurn)
  .control$burnFreezeOmega <- burnFreezeOmega
  .control$gamma <- as.double(gamma)
  .control$gammaMethod <- gammaMethod
  .control$gammaRule <- gammaRule
  .control$df <- as.double(df)
  checkmate::assertLogical(auto, any.missing = FALSE, len = 1, .var.name = "auto")
  checkmate::assertLogical(autoNonmemSparse, any.missing = FALSE, len = 1, .var.name = "autoNonmemSparse")
  checkmate::assertIntegerish(autoDfPatience, lower = 0, len = 1, any.missing = FALSE, .var.name = "autoDfPatience")
  .control$auto <- auto
  .control$autoNonmemSparse <- autoNonmemSparse
  .control$autoDfPatience <- as.integer(autoDfPatience)
  if (!is.null(.gammaMethodUser)) {
    .control$gammaMethodUser <- .gammaMethodUser
  }
  if (!is.null(.combSensUser)) {
    .control$combSensUser <- .combSensUser
  }
  .control$iscaleMin <- as.double(iscaleMin)
  .control$iscaleMax <- as.double(iscaleMax)
  .control$iaccept <- as.double(iaccept)
  .control$ctol <- if (is.null(ctol)) NULL else as.double(ctol)
  .control$nConvWindow <- as.integer(nConvWindow)
  .control$impSeed <- as.integer(impSeed)
  .control$qr <- qr
  .control$qrShift <- qrShift
  .control$qrRefresh <- qrRefresh
  .control$qrScramble <- qrScramble
  .control$proposal <- proposal
  .control$propMixScale <- .propMix$scale
  .control$propMixWeight <- .propMix$weight
  .control$sir <- sir
  .control$sirSample <- .sirSample
  .control$combSens <- combSens
  .control$covNewtonWarn <- .covNewtonWarnArg(covNewtonWarn)
  .control$covCrossLegs <- .covCrossLegsArg(covCrossLegs)
  class(.control) <- "impmapControl"
  .control
}

#' The constructor an `impmapControl` came from
#' @param object `impmapControl` object
#' @return `"npagControl"`, `"npbControl"`, `"impControl"` or `"impmapControl"`
#' @noRd
.impmapDeparseType <- function(object) {
  .est <- if (is.character(object$est)) object$est else ""
  if (isTRUE(object$its)) {
    "itsControl"
  } else if (grepl("npag$", .est)) {
    "npagControl"
  } else if (grepl("npb$", .est)) {
    "npbControl"
  } else if (identical(object$mapIter, 0L)) {
    "impControl"
  } else {
    "impmapControl"
  }
}

#' Arguments of the np constructors stored under another name or value
#' @param name field name
#' @param value field value
#' @return the argument string, or `NA` for the default handling
#' @noRd
.impmapDeparseExtra <- function(name, value) {
  if (name == "npCores") {
    return(paste0("cores = ", if (is.na(value)) "NULL" else deparse1(value)))
  }
  if (name == "points" && length(value) == 1L && is.na(value)) {
    return("points = NULL")
  }
  NA_character_
}

#' @export
rxUiDeparse.impmapControl <- function(object, var) {
  # a fit resolves gammaMethod = "auto"; write what was asked for
  if (!is.null(object$gammaMethodUser)) {
    object$gammaMethod <- object$gammaMethodUser
  }
  if (!is.null(object$combSensUser)) {
    object["combSens"] <- list(if (is.na(object$combSensUser)) NULL else object$combSensUser)
  }
  # defaults that follow other arguments are compared with what those give
  .its <- isTRUE(object$its)
  .derived <- if (.its) {
    # itsControl() fixes these; nIter and ctol are written as maxIter and tol
    list(sirSample = 1L, nConvWindow = 1L, nIter = 50L, ctol = 1e-4)
  } else {
    list(
      sirSample = max(25L, as.integer(ceiling(max(object$isample) / 10))),
      nConvWindow = if (identical(object$gammaRule, "target")) 20L else 10L,
      ctol = NULL
    )
  }
  .argName <- c(nIter = "maxIter", ctol = "tol")
  .extra <- unlist(lapply(names(.derived), function(n) {
    if (!identical(object[[n]], .derived[[n]])) {
      .a <- if (.its && n %in% names(.argName)) .argName[[n]] else n
      paste0(.a, " = ", .deparseValue(object[[n]]))
    }
  }))
  .rxUiDeparseFoceiControl(
    object,
    var,
    type = .impmapDeparseType(object),
    internal = c(
      "impCov",
      "its",
      "autoNonNormal",
      "gammaMethodUser",
      "combSensUser",
      "impThetaSensDensity",
      "npEndpointCmt",
      .impmapIdxMapNames,
      names(.derived)
    ),
    covName = function(x) if (isTRUE(x$impCov)) "imp" else .foceiControlCovMethodName(x),
    fun = .impmapDeparseExtra,
    extra = as.character(.extra)
  )
}

#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.impmapControl <- function(control, env) assign("impmapControl", control, envir = env)

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.impmap <- function(control) {
  .impmapEstWins(.getValidCtl(control, "impmapControl", convert = "foceiControl"), class(control)[1])
}

#' `est` wins over the values another method's `est` stamped on its control.
#'
#' `nlmixr2(fit, est=)` adopts the prior fit's control, and several fields on a
#' COMPLETED fit's control were put there by that fit's `est` rather than by the
#' user: `est="imp"` stamps `mapIter = 0` (that IS what imp means -- never
#' re-center), and `est="qrpem"` stamps `qr = TRUE, sir = TRUE` (that is what
#' qrpem means).  Carrying those into a different method silently runs a
#' different algorithm than the one asked for -- a re-fit as `"qrpem"` that
#' inherited an `imp` control would draw plain Monte-Carlo samples and still be
#' labelled QRPEM.  `est` has to win, the same way `emviControl()` resolves
#' `pointEstimate`.
#'
#' Keyed on the `est` field a COMPLETED fit carries, never on the value alone,
#' so a control the user built themselves -- `impmapControl(mapIter = 0)`,
#' `qrpemControl(qr = FALSE)` -- has no `est` and is left exactly as written.
#' @param ctl validated impmapControl
#' @param est target estimation method
#' @return ctl, with any field the SOURCE est stamped restored to the TARGET
#'   est's own value
#' @noRd
.impmapEstWins <- function(ctl, est) {
  ctl <- .itsControlRestoreSampling(ctl, est)
  .src <- ctl$est
  # a freshly built control (no completed fit behind it) is the user's own
  if (is.null(.src) || !is.character(.src) || identical(.src, est)) {
    return(ctl)
  }
  .msg <- character(0)
  # est="imp" stamped mapIter = 0; every other method re-centers
  if (
    identical(.src, "imp") &&
      identical(as.integer(ctl$mapIter), 0L) &&
      (identical(est, "impmap") || identical(est, "qrpem"))
  ) {
    ctl$mapIter <- 1L
    .msg <- c(.msg, "mapIter=1")
  }
  # est="qrpem" IS impmapControl(qr=TRUE, sir=TRUE); neither travels
  if (identical(est, "qrpem")) {
    if (!isTRUE(ctl$qr)) {
      ctl$qr <- TRUE
      .msg <- c(.msg, "qr=TRUE")
    }
    if (!isTRUE(ctl$sir)) {
      ctl$sir <- TRUE
      .msg <- c(.msg, "sir=TRUE")
    }
  } else if (identical(.src, "qrpem")) {
    if (isTRUE(ctl$qr)) {
      ctl$qr <- FALSE
      .msg <- c(.msg, "qr=FALSE")
    }
    if (isTRUE(ctl$sir)) {
      ctl$sir <- FALSE
      .msg <- c(.msg, "sir=FALSE")
    }
  }
  if (length(.msg) > 0L) {
    .minfo(paste0(
      "`est=\"",
      est,
      "\"` restores ",
      paste(.msg, collapse = ", "),
      " (inherited from an `est=\"",
      .src,
      "\"` fit)"
    ))
  }
  ctl
}

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.impmap <- function(x, ...) .nmObjGetControlByClass(x, "impmapControl")

.impmapControlToFoceiControl <- function(env, assign = TRUE) {
  .impmapControl <- env$impmapControl
  .n <- setdiff(names(.impmapControl), .impmapIsControlNames)
  # np* internals (npBoxLower/npPoints/npResidFreeze ...) and the npag/npb user
  # knobs (points/cycles/gammaOptimize/... -- but NOT seed, a real foceiControl arg)
  # are nonparametric-engine control fields that foceiControl does not accept; drop
  # them so a downstream do.call(foceiControl, .) (e.g. .setOfvFo, general-likelihood
  # tables) does not error with "unused argument".
  .npKnobs <- c(
    "points",
    "cycles",
    "gammaOptimize",
    "residOptimize",
    "muExpand",
    "gridWidth",
    "gridBounds",
    "dfScan",
    "alpha",
    "burnin",
    "nsamp",
    "nchains",
    "propSd",
    "est"
  )
  .n <- .n[!grepl("^np[A-Z]", .n) & !(.n %in% .npKnobs)]
  .foceiControl <- setNames(lapply(.n, function(n) .impmapControl[[n]]), .n)
  class(.foceiControl) <- "foceiControl"
  if (assign) {
    env$control <- .foceiControl
  }
  .foceiControl
}

#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.impmap <- function(x, ...) {
  .env <- x[[1]]
  .impmapControlToFoceiControl(.env, assign = FALSE)
}

#' Resolve gammaMethod="auto" against the model
#'
#' `"individual"` when the model is NOT transformably normal -- a general
#' log-likelihood (`ll()`) endpoint, or a count / categorical / time-to-event
#' distribution -- and `"global"` otherwise.
#'
#' The rationale is the hypothesis the per-subject controller rests on: the
#' proposal is the Laplace approximation, so `gamma = 1` is already efficient
#' when the individual posterior is near-Gaussian.  A normal model therefore
#' gains nothing from per-subject adaptation and pays for it in effective
#' sample size (measured on theophylline: ESS 0.95 -> 0.70 for identical
#' estimates), whereas a general-likelihood model is where the posteriors are
#' genuinely non-Gaussian and per-subject coverage varies.
#'
#' The test is `all(predDf$distribution == "norm")`, the same line
#' `rxode2::assertRxUiTransformNormal()` draws between transformably-normal and
#' general likelihoods.
#'
#' @param gammaMethod Requested setting: "auto", "global" or "individual".
#' @param ui rxode2 ui object
#' @return "global" or "individual"
#' @noRd
.impmapResolveGammaMethod <- function(gammaMethod, ui) {
  if (!identical(gammaMethod, "auto")) {
    return(gammaMethod)
  }
  .dist <- tryCatch(ui$predDf$distribution, error = function(e) NULL)
  # No usable predDf (should not happen for a fittable model): fall back to the
  # conservative choice, which is the historical behaviour.  Same for an NA
  # distribution -- `all(NA == "x")` is NA, which would error an `if`.
  if (is.null(.dist) || length(.dist) == 0L) {
    return("global")
  }
  .dist <- as.character(.dist)
  if (anyNA(.dist)) {
    return("global")
  }
  # Canonicalize before comparing: rxode2 spells the Gaussian family both
  # "norm" and "dnorm" and treats them as identical (rxPreferredDistributionName
  # maps both to "dnorm"), so a literal == "norm" test would send an otherwise
  # ordinary normal model down the "individual" path.  That matters because
  # `linCmt() ~ add(add.sd) + dnorm()` -- the exact-likelihood (Laplace) form of
  # a plain normal endpoint -- reports "dnorm" while having a posterior every
  # bit as Gaussian as the add() form, so it should not pay for per-subject
  # adaptation.
  #
  # Note lognormal / boxCox / yeoJohnson residuals are carried in
  # predDf$transform with distribution still "norm", so they canonicalize to
  # "dnorm" here and correctly count as Gaussian.
  .canon <- tryCatch(rxode2::rxPreferredDistributionName(.dist), error = function(e) .dist)
  if (all(.canon == "dnorm")) "global" else "individual"
}

#' Resolve impmapControl(combSens=)
#'
#' `TRUE` carries the theta-sensitivity columns on the inner model (#958);
#' `FALSE` uses the separate theta-sensitivity model, which the E-step then
#' solves for both the weight and the M-step harvest without any eta
#' sensitivities (#1704).  `NULL` picks `FALSE` when the separate model scores
#' the inner model's density (`.impmapThetaSensDensityOk()`) and compiles.
#'
#' @param combSens The control's value: `TRUE`, `FALSE` or `NULL`
#' @param ui rxode2 ui object
#' @param thetaSensIdx 0-based indices of the thetas needing sensitivities
#' @param densityOk Result of `.impmapThetaSensDensityOk(ui)`
#' @return `TRUE` or `FALSE`
#' @noRd
.impmapResolveCombSens <- function(combSens, ui, thetaSensIdx, densityOk) {
  if (length(thetaSensIdx) == 0L) {
    return(FALSE)
  }
  if (!is.null(combSens)) {
    return(isTRUE(combSens))
  }
  if (!isTRUE(densityOk)) {
    return(TRUE)
  }
  # compiled here (rxode2 caches it for the build) so a model that fails to
  # compile keeps the fused build rather than an M-step with no sensitivities
  .ts <- tryCatch(
    .impmapThetaSensModel(ui, eventSens = rxode2::rxGetControl(ui, "eventSens", "jump")),
    error = function(e) NULL
  )
  is.null(.ts)
}

#' Warn about a `linCmt()` lag, rate or duration the M-step cannot move
#'
#' The fused inner model has no derivative by a theta on the lag, and the
#' theta-sensitivity model only where `.foceiLinCmtLagServed()` says so.
#' `rate()` and `dur()` have no derivative in either.  Without an eta to follow
#' such a theta keeps its initial estimate.
#' @inheritParams .impmapResolveCombSens
#' @param thetaSensIdx 0-based indices of the thetas the M-step moves by sensitivities
#' @param combSens the resolved `combSens`
#' @return invisibly NULL
#' @noRd
.impmapWarnLinCmtLag <- function(ui, thetaSensIdx, combSens) {
  .fns <- c("rate", "dur", if (isTRUE(combSens) || !.foceiLinCmtLagServed(ui)) c("alag", "lag"))
  if (!.foceiLinCmtDoseModeled(ui, .fns)) {
    return(invisible(NULL))
  }
  .ini <- ui$iniDf
  .bad <- intersect(.ini$name[.ini$ntheta %in% (thetaSensIdx + 1L)], .foceiLinCmtDoseSyms(ui, .fns))
  if (length(.bad) > 0L) {
    warning(
      "no sensitivity for a linCmt() lag, rate or duration: '",
      paste(.bad, collapse = "', '"),
      "' is not moved",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Build the $runInfo note naming the efficiency statistic in force
#'
#' Both statistics are always computed and stashed on the fit -- NONMEM-style
#' `xi` in `$impXiTrace`/`$impXi` and the Kish effective-sample fraction in
#' `$impNeffFrac`/`$impNeff` -- but only one of them drives the proposal-scale
#' adaptation, and they are NOT the same quantity even though both are governed
#' by `iaccept`.  Measured on theophylline at gamma = 1, mean xi = 1.009 while
#' the mean Kish fraction = 0.997; at gamma = 4 they read 0.503 and 0.667.
#' Reading one as if it were the other, or comparing a "global" fit's number
#' against an "individual" fit's, is a live mistake, so every fit says which is
#' which.
#'
#' @param resolved Resolved gammaMethod: "global" or "individual".
#' @param user What was requested ("auto", "global", "individual").
#' @param iaccept Target/floor value.
#' @return A single-line character message.
#' @noRd
.impmapGammaRunInfo <- function(resolved, user, iaccept) {
  .why <- if (identical(user, "auto")) {
    if (identical(resolved, "individual")) {
      " (auto: not every endpoint is Gaussian)"
    } else {
      " (auto: all endpoints are Gaussian)"
    }
  } else {
    ""
  }
  if (identical(resolved, "individual")) {
    paste0(
      "gammaMethod=\"individual\"",
      .why,
      ": the proposal scale is adapted per subject toward xi=",
      iaccept,
      " (NONMEM IACCEPT).  Sampling efficiency for this fit is xi",
      " ($impXi/$impXiTrace); the Kish effective-sample fraction",
      " ($impNeffFrac) is a DIFFERENT statistic and the two are not",
      " comparable -- nor is xi comparable across gammaMethod settings."
    )
  } else {
    paste0(
      "gammaMethod=\"global\"",
      .why,
      ": one shared proposal scale, adapted only when the mean Kish",
      " effective-sample fraction falls below ",
      iaccept,
      ".  Sampling efficiency for this fit is that fraction",
      " ($impNeff/$impNeffFrac); NONMEM-style xi ($impXiTrace) is also",
      " reported but is a DIFFERENT statistic and the two are not",
      " comparable."
    )
  }
}

#' Fit the impmap family of models
#'
#' @param env Environment from nlmixr2Est
#' @param ui rxode2 ui object
#' @param ... Other arguments
#' @return fit environment
#' @author Matthew L. Fidler
#' @noRd
.impmapFamilyFit <- function(env, ui, ...) {
  # the mu-referenced regression uses baseline covariates, so time-varying
  # ones stay with the M-step's Newton update
  .nlmixrSetMuRefTimeVarying(ui, .muRefTimeVarying(env$data, ui))
  .foceiNoteConstCovs(ui, env$data)
  on.exit(.nlmixrRmMuRefTimeVarying(ui), add = TRUE)
  # With est="impmap", foceiFitCpp_ runs impOuter() (src/imp.cpp) in place of
  # foceiOuter().  The FOCEI outer optimizer is turned off (maxOuterIterations=0)
  # because impOuter drives its own EM iteration; the in-fit covariance is off
  # (it would bail on muModel="lin" anyway) -- the covariance is computed
  # post-fit on the full model at the converged estimates (.foceiRecomputeMuCov).
  .control <- ui$control
  .covMethodUser <- .control$covMethod # restored on the fit env control below
  .control$maxOuterIterations <- 0L
  .control$covMethod <- 0L
  # Resolve gammaMethod="auto" here, where the ui (and therefore predDf) is in
  # scope; the C++ kernel only ever sees a concrete "global"/"individual".
  #
  # Resolve from the USER's original choice, not from whatever this control
  # currently holds: resolution overwrites gammaMethod in place, so a control
  # taken off a finished fit (fit$env$impmapControl) and reused on a different
  # model would otherwise carry the previous model's resolved value and never
  # re-resolve -- an "auto" control from a log-likelihood fit would silently
  # pin a normal model to "individual".  Keying off gammaMethodUser makes
  # resolution idempotent and re-runnable.
  .gmUser <- .control$gammaMethodUser
  if (is.null(.gmUser)) {
    .gmUser <- .control$gammaMethod
  }
  .control$gammaMethodUser <- .gmUser # kept for $runInfo
  .control$gammaMethod <- .impmapResolveGammaMethod(.gmUser, ui)
  # AUTO's "or data are categorical" trigger: reuse the same transformably-normal
  # test the gammaMethod resolution uses, so there is one notion of model class.
  .control$autoNonNormal <- identical(.impmapResolveGammaMethod("auto", ui), "individual")
  # Say which efficiency statistic this fit's number actually is.  Both are
  # always stashed but they are not the same quantity, and only one drives the
  # adaptation -- warning() here is the established route onto $runInfo
  # (collected in nlmixr2Est.R and printed under "Information about run").
  if (!isTRUE(.control$its)) {
    warning(.impmapGammaRunInfo(.control$gammaMethod, .gmUser, .control$iaccept), call. = FALSE)
  }
  if (identical(.control$nIter, 0L)) {
    .etaSrc <- if (
      inherits(nlmixr2global$etaMat, "nlmixr2FitCore") &&
        identical(.control$etaMat, nlmixr2global$etaMat$etaMat)
    ) {
      "etas from the last fit"
    } else if (!is.null(.control$etaMat)) {
      "etas from etaMat"
    } else {
      "etas 0"
    }
    warning("E-step only (nIter=0): fixed parameters, ", .etaSrc, call. = FALSE)
  }
  # 0-based theta indices of the estimated non-mu thetas (structural + residual
  # error) with sensitivity outputs in the sensitivity model; the M-step Newton
  # update maps its output columns back to these thetas.
  .control$impThetaSensIdx <- as.integer(.impmapEstTheta(ui)$all - 1L)
  # Where the theta-sensitivity columns live (#958, #1704); see
  # .impmapResolveCombSens().  Resolved from what the user asked for, so a
  # control taken off a fit re-resolves on another model (as gammaMethodUser).
  .control$impThetaSensDensity <- .impmapThetaSensDensityOk(ui)
  .csUser <- .control$combSensUser
  if (is.null(.csUser)) {
    .csUser <- if (is.null(.control$combSens)) NA else .control$combSens
  }
  .control$combSensUser <- .csUser
  .control$combSens <- .impmapResolveCombSens(
    if (is.na(.csUser)) NULL else .csUser,
    ui,
    .control$impThetaSensIdx,
    .control$impThetaSensDensity
  )
  .impmapWarnLinCmtLag(ui, .control$impThetaSensIdx, .control$combSens)
  # foceiOptEnv below builds the models from the ui's control
  rxode2::rxAssignControlValue(ui, "combSens", .control$combSens)
  # 0-based index maps for the SIMPLE mu-referenced intercepts (theta = population
  # mean of an eta, no covariates): impOuter's M-step shifts each such theta by
  # the mean conditional eta.  Covariate mu-groups are excluded here because they
  # are handled by the regression update (updateMuGroups) instead.
  ui$foceiOptEnv # builds foceiMuGroupTheta (the covariate-group thetas)
  .iniDf <- ui$iniDf
  .th <- .iniDf[!is.na(.iniDf$ntheta), ]
  .thNames <- .th[order(.th$ntheta), "name"]
  .etaRows <- .iniDf[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2, ]
  .etaNames <- .etaRows[order(.etaRows$neta1), "name"]
  .mr <- ui$muRefDataFrame
  .muThetaIdx <- as.integer(match(.mr$theta, .thNames) - 1L)
  .muEtaIdx <- as.integer(match(.mr$eta, .etaNames) - 1L)
  .covGroupTheta <- rxode2::rxGetControl(ui, "foceiMuGroupTheta", integer(0))
  # a theta or eta also used elsewhere is not shifted (it is Newton-estimated)
  .keep <- !is.na(.muThetaIdx) &
    !is.na(.muEtaIdx) &
    !(.muThetaIdx %in% .covGroupTheta) &
    !(.mr$theta %in% .muRefSharedMu(ui))
  .control$impMuThetaIdx <- .muThetaIdx[.keep]
  .control$impMuEtaIdx <- .muEtaIdx[.keep]
  .impmapWarnDelayHeld(ui)
  # 0-based eta indices whose Omega diagonal is FIXED; the EM Omega update
  # restores their rows/columns to the starting value so fix()ed variances hold.
  .etaOrd <- .etaRows[order(.etaRows$neta1), ]
  .control$impOmegaFixedEta <- as.integer(which(isTRUE(.etaOrd$fix) | .etaOrd$fix) - 1L)
  assign("control", .control, envir = ui)
  # Seed the importance-sampling RNG from the control (impSeed) right before the
  # fit, mirroring saem's set.seed(seed).  The E-step draws through rxode2's
  # threefry engine (getRxSeed1), so a fixed rxseed makes the fit reproducible
  # and independent of the thread count / ambient RNG state; rxWithSeed restores
  # the prior seed state afterward so it does not leak globally.
  .impSeed <- if (is.null(.control$impSeed)) 42L else as.integer(.control$impSeed)
  # est is "impmap" or "imp" (the no-MAP-search variant); pass it through so the
  # C++ kernel (impOuter) selects the proposal accordingly.
  .est <- if (exists("est", envir = env)) get("est", envir = env) else "impmap"
  .fit <- rxode2::rxWithSeed(.impSeed, rxseed = .impSeed, code = .foceiFamilyReturn(env, ui, ..., est = .est))
  .impRestoreCovMethod(.fit, .covMethodUser)
  # Capture THIS fit's pooled-solve layout before anything else runs.  The odeSwap
  # registry is process-global and describes the most recent registration, so the
  # objective recompute below -- which runs a nested focei fit -- re-registers the
  # slots and the global view stops describing this fit.  Stash it here so the
  # diagnostic travels with the fit and cannot be overwritten by a later one.
  tryCatch(
    {
      .fenv0 <- .fit$env
      if (is.environment(.fenv0)) assign("odeSwapInfo", .odeSwapInfo(), envir = .fenv0)
    },
    error = function(e) NULL
  )
  .impmapRecomputeObjf(.fit)
  # Tail-sensitive companion to xi / Kish ESS: computed post-fit from the
  # stashed final-iteration weights so it costs nothing during the EM.
  tryCatch(
    {
      .fenv <- .fit$env
      if (is.environment(.fenv)) {
        assign("impPsisK", .impPsisKAll(.fenv), envir = .fenv)
      }
    },
    error = function(e) NULL
  )
  .fit
}

#' Interaction for the recomputed objective (est="its" reports the one it was asked for)
#'
#' @param fit completed impmap-family fit
#' @param env the fit's environment
#' @return TRUE or FALSE
#' @noRd
.impmapRecomputeInteraction <- function(fit, env) {
  if (!identical(env$method, "its")) {
    return(TRUE)
  }
  !isFALSE(tryCatch(as.logical(fit$foceiControl$interaction), error = function(e) TRUE))
}

#' Publish the objective as a FOCEi evaluation at the converged estimates.
#'
#' The in-C++ finalize (`impMapPass` -> `foceiOuterFinal`) computes the individual
#' objective from an eta-Hessian that never receives its data term on this path:
#' `fInd->a` (d(pred)/d(eta)) is left at allocation residue, so
#' `sum(cHff * a * a)` vanishes and `H` collapses to `Omega^-1` alone.  Measured on
#' theophylline with one random effect: `log|H|` reads 2.17048 for EVERY subject
#' instead of the correct 3.63-3.96, and the published objective comes out 19.96
#' too LOW (173.63 against 193.60).  Models with 2+ random effects are unaffected.
#'
#' Rather than repair that C++ state, take the objective the same way `setOfv()`
#' does for SAEM (`.setOfvFo`, `R/ofv.R`): re-evaluate through the ordinary
#' `nlmixr2()` FOCEi path at the converged estimates.  `maxOuterIterations = 0`
#' pins the thetas and Omega; the INNER problem is deliberately left to optimize,
#' because the FOCEi objective is defined with the etas at their conditional mode
#' -- freezing them at the importance-sampling conditional means is a different
#' (and worse) quantity, measured at 193.615 against 193.601 for the mode.
#'
#' The EM's own estimates are untouched: only the published objective is replaced.
#' `$impObj` (the importance-sampling estimate) is left alone, so the two remain
#' separately readable.
#'
#' @param fit completed impmap-family fit
#' @return invisibly TRUE when the objective was replaced
#' @noRd
.impmapRecomputeObjf <- function(fit) {
  .env <- tryCatch(fit$env, error = function(e) NULL)
  if (!is.environment(.env)) {
    return(invisible(FALSE))
  }
  .ui <- .fitUiCopy(fit)
  if (is.null(.ui)) {
    return(invisible(FALSE))
  }
  .sigdig <- tryCatch(fit$foceiControl$sigdig, error = function(e) NULL)
  .inter <- .impmapRecomputeInteraction(fit, .env)
  # A nested nlmixr2() calls .nlmixr2globalReset(), which clears nlmixr2global --
  # including the timing environment (dropping the outer fit's "other" timing
  # row).  Snapshot and restore the whole thing, plus the mu-referencing global.
  .savedMuRef <- .muRefTrans$cur
  on.exit(.muRefTrans$cur <- .savedMuRef, add = TRUE)
  .savedGlobal <- as.list(nlmixr2global, all.names = TRUE)
  on.exit(
    {
      rm(list = ls(nlmixr2global, all.names = TRUE), envir = nlmixr2global)
      for (.gn in names(.savedGlobal)) {
        assign(.gn, .savedGlobal[[.gn]], envir = nlmixr2global)
      }
    },
    add = TRUE
  )
  .ctl <- try(
    foceiControl(
      print = 0L,
      covMethod = "",
      maxOuterIterations = 0L,
      calcTables = FALSE,
      compress = FALSE,
      interaction = .inter,
      sigdig = if (is.null(.sigdig)) 4 else .sigdig
    ),
    silent = TRUE
  )
  if (inherits(.ctl, "try-error")) {
    return(invisible(FALSE))
  }
  .f2 <- try(
    suppressMessages(suppressWarnings(
      .nlmixr2PriorGateBypass(
        nlmixr2(.ui, data = nlme::getData(fit), est = "focei", control = .ctl)
      )
    )),
    silent = TRUE
  )
  if (inherits(.f2, "try-error")) {
    return(invisible(FALSE))
  }
  .e2 <- tryCatch(.f2$env, error = function(e) NULL)
  if (!is.environment(.e2)) {
    return(invisible(FALSE))
  }
  # carry the objective AND the per-subject quantities derived from the same
  # (correct) Hessian, so $etaObf/$phiH do not disagree with the published number
  for (.n in c(
    "objective",
    "ofvType",
    "OBJF",
    "objf",
    "logLik",
    "AIC",
    "BIC",
    "etaObf",
    "etaObfFull",
    "phiH",
    "phiC",
    "phiR",
    "phiSE",
    "phiRSE"
  )) {
    if (exists(.n, envir = .e2, inherits = FALSE)) {
      assign(.n, get(.n, envir = .e2), envir = .env)
    }
  }
  # objDf is MERGED, not replaced: the re-fit runs covMethod="" so its objDf has no
  # Condition#(Cov)/Condition#(Cor), and replacing wholesale would drop the columns
  # the imp covariance had already filled in.
  if (exists("objDf", envir = .e2, inherits = FALSE)) {
    .newObjDf <- get("objDf", envir = .e2)
    .oldObjDf <- tryCatch(get("objDf", envir = .env, inherits = FALSE), error = function(e) NULL)
    if (is.data.frame(.oldObjDf) && is.data.frame(.newObjDf) && nrow(.oldObjDf) == nrow(.newObjDf)) {
      for (.c in intersect(names(.newObjDf), names(.oldObjDf))) {
        .oldObjDf[[.c]] <- .newObjDf[[.c]]
      }
      rownames(.oldObjDf) <- rownames(.newObjDf)
      assign("objDf", .oldObjDf, envir = .env)
    } else {
      assign("objDf", .newObjDf, envir = .env)
    }
  }
  invisible(TRUE)
}

#' Restore the requested covMethod on the fit env's stored control
#'
#' The estimation pass forces covMethod=0L (the in-fit C++ step would bail on
#' muModel="lin"), and that runtime control is what gets stored on the fit env;
#' the post-fit recompute (.foceiRecomputeMuCov) reads the covMethod from there,
#' so put the requested choice back.  The internal `impFrozen` flag of a
#' covariance recompute (`.covEngineControl()`) is dropped from it, so a
#' stored control never carries it into another fit.
#' @noRd
.impRestoreCovMethod <- function(fit, covMethod) {
  .fenv <- tryCatch(fit$env, error = function(e) NULL)
  if (
    is.environment(.fenv) &&
      exists("impmapControl", envir = .fenv, inherits = FALSE)
  ) {
    .ic <- get("impmapControl", envir = .fenv)
    .ic$covMethod <- covMethod
    .ic$impFrozen <- NULL
    assign("impmapControl", .ic, envir = .fenv)
  }
  invisible(fit)
}

#' The importance-sampling covariance on the reported scale
#'
#' `impComputeCov()` (src/imp.cpp) inverts the information of the free
#' parameters in their estimation order: the thetas, then the Omega
#' parameters, which are the entries of `chol(Omega^-1)` with a transformed
#' diagonal (`diagXform`).  The Omega rows are reported as the variances and
#' covariances `om.<eta>`/`cov.<eta>.<eta>`, so the delta method maps them
#' there: the covariance is `J V J'`, where `J` is the identity on the thetas
#' and holds `d(Omega_ab)/d(p_m)` on the Omega parameters.  With
#' `A = Omega^-1`, `d(Omega)/d(p_m) = -Omega (dA/dp_m) Omega`, and `dA/dp_m`
#' comes from the parameterization the fit used (`impOmegaParDeriv()`).
#' @param cov covariance of the free parameters in their estimation order
#' @param thetaIdx theta numbers (indices into `thetaNames`) of its first rows
#' @param dOm list of `d(Omega)/d(p_m)`, one per remaining row
#' @param omega Omega at the estimates
#' @param thetaNames,etaNames the fit's theta and eta names
#' @param iniDf the model's `iniDf`, for the estimated Omega elements
#' @return list(cov = named covariance, jacobian = `J`), or a string giving the
#'   reason when the rows cannot be mapped
#' @noRd
.impCovNatural <- function(cov, thetaIdx, dOm, omega, thetaNames, etaNames, iniDf) {
  .nTh <- length(thetaIdx)
  .nOm <- length(dOm)
  .n <- .nTh + .nOm
  if (!is.matrix(cov) || nrow(cov) != .n || ncol(cov) != .n) {
    return("could not be computed")
  }
  # the estimated Omega elements, each row c(a, b) with a >= b; none when
  # there is no Omega
  .pairs <- if (is.matrix(omega) && nrow(omega) > 0L) {
    .foceiOmegaPairs(omega, iniDf)
  } else {
    matrix(integer(0), 0L, 2L)
  }
  if (nrow(.pairs) != .nOm) {
    return("could not be mapped to the Omega variances")
  }
  .j <- matrix(0, .n, .n)
  .j[cbind(seq_len(.nTh), seq_len(.nTh))] <- 1
  for (.m in seq_len(.nOm)) {
    .j[.nTh + seq_len(.nOm), .nTh + .m] <- as.matrix(dOm[[.m]])[.pairs]
  }
  .nm <- c(thetaNames[thetaIdx], .foceiOmegaCovNames(.pairs, etaNames))
  .cov <- .covJacobian(cov, .j, .nm)
  rownames(.j) <- .nm
  list(cov = .cov, jacobian = .j)
}

#' Install the importance-sampling covariance on the reported scale
#'
#' Called from `impComputeCov()` (src/imp.cpp) before the fit tables are built,
#' so the standard errors and condition numbers come from what it installs.
#' Maps the matrix with `.impCovNatural()`, keeps it (and the Jacobian, and the
#' Omega parameter values it was taken at) as `$impCov`, `$impSe`,
#' `$impCovJacobian` and `$impCovOmegaPar`, and installs it as `"imp"` when it
#' passes `.covGuard()`.  An information matrix that is not positive definite
#' is repaired the way the FOCEi R matrix is, by `sqrtm(info %*% info)`, and
#' the inverse is installed as `"|imp|"` with a warning.  When neither can be
#' installed, a warning says why and none is.
#' @param env fit environment
#' @param cov,thetaIdx,dOm,omega see `.impCovNatural()`
#' @param omegaPar values of the Omega parameters in `cov`
#' @param info the information matrix `cov` inverts, in the same order
#' @return invisibly `TRUE` when installed
#' @noRd
.impCovInstall <- function(env, cov, thetaIdx, dOm, omega, omegaPar, info = NULL) {
  .r <- .impCovNaturalTry(cov, thetaIdx, dOm, omega, env)
  if (is.character(.r)) {
    .covRejectWarn(env, "imp", .r)
    return(invisible(FALSE))
  }
  env$impCov <- .r$cov
  .v <- diag(.r$cov)
  env$impSe <- ifelse(is.finite(.v) & .v > 0, sqrt(pmax(.v, 0)), NA_real_)
  env$impCovJacobian <- .r$jacobian
  env$impCovOmegaPar <- omegaPar
  .label <- "imp"
  .g <- .covGuard(.r$cov)
  if (!.g$ok) {
    .rep <- .impCovRepair(info)
    .rn <- if (is.matrix(.rep)) .impCovNaturalTry(.rep, thetaIdx, dOm, omega, env)
    .gr <- if (is.list(.rn)) .covGuard(.rn$cov)
    if (!isTRUE(.gr$ok)) {
      .covRejectWarn(env, "imp", .g$reason)
      return(invisible(FALSE))
    }
    .g <- .gr
    .label <- "|imp|"
    .covRepairWarn("imp", .label)
  }
  env$cov <- .g$cov
  env$covMethod <- .label
  invisible(TRUE)
}

#' `.impCovNatural()` for a fit environment, an error becoming a reason
#' @param cov,thetaIdx,dOm,omega see `.impCovNatural()`
#' @param env fit environment
#' @return what `.impCovNatural()` returns, or the error as a reason
#' @noRd
.impCovNaturalTry <- function(cov, thetaIdx, dOm, omega, env) {
  tryCatch(
    .impCovNatural(cov, thetaIdx, dOm, omega, env$thetaNames, env$etaNames, env$ui$iniDf),
    error = function(e) {
      "could not be mapped to the Omega variances"
    }
  )
}

#' Inverse of the repaired importance-sampling information
#'
#' `|info|`, by the `|x|` rung of the native covariance step (`covAccept_()`),
#' as the FOCEi `"|r|"` repair does for R; a numerically rank-deficient
#' information has none.
#' @param info information matrix (estimation parameterization)
#' @return the covariance, or `NULL` when there is none
#' @noRd
.impCovRepair <- function(info) {
  if (!is.matrix(info) || nrow(info) == 0L || !all(is.finite(info))) {
    return(NULL)
  }
  .s <- 0.5 * (info + t(info))
  # covAccept_()'s |A| rung accepts a numerically singular matrix; its inverse is noise
  .v <- abs(eigen(.s, symmetric = TRUE, only.values = TRUE)$values)
  if (!all(is.finite(.v)) || min(.v) <= sqrt(.Machine$double.eps) * max(.v)) {
    return(NULL)
  }
  .a <- .covAbs(.s)
  if (is.null(.a)) {
    return(NULL)
  }
  chol2inv(.a$U)
}

#' Validate the model and run an impmap-kernel method (qrpem, its)
#'
#' @param env nlmixr2Est environment
#' @param est estimation method name
#' @param ... passed to the control and fit
#' @return the fit
#' @noRd
.impmapFamilyEst <- function(env, est, ...) {
  .ui <- env$ui
  # general (dnorm/ll) likelihoods flow through the shared FOCEI inner problem
  if (!rxode2hasLlik()) {
    rxode2::assertRxUiTransformNormal(.ui, paste0(" for the estimation routine '", est, "'"), .var.name = .ui$modelName)
  }
  rxode2::assertRxUiIovNoCor(.ui, paste0(" for the estimation routine '", est, "'"), .var.name = .ui$modelName)
  rxode2::assertRxUiMixedOnly(.ui, .noRandomEffectMsg(est), .var.name = .ui$modelName)
  .foceiFamilyControl(env, ..., type = "impmapControl")
  .control <- env$control
  on.exit(
    {
      if (is.environment(.ui) && exists("control", envir = .ui, inherits = FALSE)) {
        rm("control", envir = .ui)
      }
    },
    add = TRUE
  )
  env$impmapControl <- .control
  env$est <- est
  .impmapFamilyFit(env, env$ui, ...)
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.impmap <- function(env, ...) {
  .ui <- env$ui
  # General (dnorm/ll) likelihoods flow through the shared FOCEI inner problem
  # (impEvalJointLik = likInner0), so only require transformable normality when
  # the rxode2 build has no llik support -- mirrors nlmixr2Est.focei.
  if (!rxode2hasLlik()) {
    rxode2::assertRxUiTransformNormal(.ui, " for the estimation routine 'impmap'", .var.name = .ui$modelName)
  }
  rxode2::assertRxUiIovNoCor(.ui, " for the estimation routine 'impmap'", .var.name = .ui$modelName)
  rxode2::assertRxUiMixedOnly(.ui, .noRandomEffectMsg("impmap"), .var.name = .ui$modelName)
  .control <- env$control
  .foceiFamilyControl(env, ..., type = "impmapControl")
  on.exit(
    {
      if (is.environment(.ui) && exists("control", envir = .ui, inherits = FALSE)) {
        rm("control", envir = .ui)
      }
    },
    add = TRUE
  )
  env$impmapControl <- .control
  env$est <- "impmap"
  .ui <- env$ui
  .impmapFamilyFit(env, .ui, ...)
}
attr(nlmixr2Est.impmap, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.impmap, "covPresent") <- TRUE
attr(nlmixr2Est.impmap, "unbounded") <- .foUnbounded
attr(nlmixr2Est.impmap, "iov") <- TRUE
# Activates the mu2/mu3/mu4 covariate-rewriting hook (.uiApplyMu2hook, R/mu2.R),
# gated on muModel/muRefCovAlg, exactly as the mfocei family does.
attr(nlmixr2Est.impmap, "mu") <- function(control) {
  isTRUE(!identical(control$muModel, "none")) && isTRUE(control$muRefCovAlg)
}
attr(nlmixr2Est.impmap, "nlmixr2Priors") <- "general"

#' Warn about thetas impmap cannot move because a delay() lag blocks their sensitivities
#'
#' A delay() duration depending on a parameter disables the theta-sensitivity model
#' (#1300), so the Newton-estimated structural thetas stay at their start.
#' @param ui rxode2 ui
#' @return invisible names of the held thetas
#' @noRd
.impmapWarnDelayHeld <- function(ui) {
  .struct <- .impmapEstTheta(ui)$struct
  if (length(.struct) == 0L || !any(grepl("delay(", deparse(ui$lstExpr), fixed = TRUE))) {
    return(invisible(character(0)))
  }
  .dl <- .foceiDelayLagParams(rxUiGet.loadPruneSens(list(ui)))
  if (length(.dl$theta) + length(.dl$eta) == 0L) {
    return(invisible(character(0)))
  }
  .idf <- ui$iniDf
  .held <- as.character(.idf$name[!is.na(.idf$ntheta) & .idf$ntheta %in% .struct])
  .txt <- paste(utils::head(.held, 3L), collapse = ", ")
  if (length(.held) > 3L) {
    .txt <- paste0(.txt, ", ...")
  }
  warning("delay() lag: no theta sensitivities, held: ", .txt, call. = FALSE)
  invisible(.held)
}
