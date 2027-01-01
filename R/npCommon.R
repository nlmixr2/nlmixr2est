# Shared setup for the nonparametric estimation methods (npag, npb) and their
# mu-referenced sugar (mnpag/inpag, mnpb/inpb).  All route through the shared
# FOCEI family plumbing (reusing the impmap family fit) so the inner model, mu
# index maps, covariance, and tables are inherited; the C++ driver (npagOuter /
# npbOuter) is selected by op_focei.isNpag / isNpb from the est string.
#
# `muModel` is NULL for the plain methods (respect the user control) or forced to
# "lin" (OLS covariate M-step) / "irls" (reweighted) for the sugar variants.  The
# lin-vs-irls covariate M-step itself is implemented in a later milestone; here
# the sugar records the intent and selects the same driver.

# TRUE when the model carries a generalized (non-normal) / user-`ll()` endpoint.
# The npag Psi sums the inner per-observation llikObs, which for a non-normal
# endpoint is exactly the user's log-likelihood -- so the nonparametric objective
# is already correct; the residual-error (gamma) scaling is a no-op (r == 1).
#' Ask rxode2 to treat a negative `log()` argument as a domain error, for a general
#' likelihood only.
#'
#' A hand-written `ll()` commonly writes `-log(sigma)`.  rxode2's default `safeLog`
#' returns `log(.Machine$double.eps)` for ANY non-positive argument, so an invalid
#' negative sigma comes back as about +36 per observation -- a large REWARD rather than a
#' rejection, and the optimizer settles there (nlmixr2/nlmixr2est#850).  `safeLog = 2`
#' keeps the floor at exactly 0 (a benign numerical touch) but makes a negative argument
#' `NaN`, which `likInner0` already refuses.
#'
#' Gaussian endpoints never take `log()` of an estimated parameter, so those fits are
#' left alone.  Older rxode2 validates `safeLog` as a 0/1 logical and errors on 2, so the
#' probe below keeps this a no-op there.
#'
#' @param rxControl the rxControl to adjust (returned unchanged when not applicable)
#' @param ui decompressed rxode2 ui
#' @return the rxControl
#' @noRd
.npSafeLogDomain <- function(rxControl, ui) {
  # The `safeLog %in% names()` test is REQUIRED, not defensive tidiness, and must not be
  # replaced by an unconditional assignment after the capability probe: rxode2 reads this
  # list POSITIONALLY -- `rxControl[Rxc_safeLog]` with `Rxc_safeLog == 93`
  # (rxode2 src/rxData.cpp, inst/include/rxode2_control.h).  Assigning into a list that
  # does not already carry the element APPENDS it, leaving index 93 holding some other
  # control's value: a silently corrupted solve rather than a merely missing option.
  # Replacing an element that is already present keeps its position, so only that is safe.
  if (is.null(rxControl) || !("safeLog" %in% names(rxControl))) {
    return(rxControl)
  }
  if (!.npIsGeneralLik(ui)) {
    return(rxControl)
  }
  if (!.rxode2HasSafeLogDomain()) {
    return(rxControl)
  }
  rxControl$safeLog <- 2L
  rxControl
}

#' Does the installed rxode2 understand `safeLog = 2` (floor at zero, but NaN for a
#' NEGATIVE argument)?  Older builds validate `safeLog` as a 0/1 logical and error on 2,
#' so probe once and cache the answer.
#' @noRd
.rxode2HasSafeLogDomain <- function() {
  if (is.null(nlmixr2global$rxSafeLogDomain)) {
    nlmixr2global$rxSafeLogDomain <-
      tryCatch(
        {
          rxode2::rxControl(safeLog = 2L)
          TRUE
        },
        error = function(e) FALSE
      )
  }
  isTRUE(nlmixr2global$rxSafeLogDomain)
}

#' @noRd
.npIsGeneralLik <- function(ui) {
  .dist <- tryCatch(ui$predDfFocei$distribution, error = function(e) NULL)
  if (is.null(.dist)) {
    .dist <- tryCatch(ui$predDf$distribution, error = function(e) NULL)
  }
  !is.null(.dist) && length(.dist) > 0L && any(as.character(.dist) != "norm")
}

# Auto initial-grid size when the user does not supply `points`.  Floors at 2028
# (the Pmetrics NPAG default, which covers a low-dimensional model well) and grows
# 512 points per support-point dimension (eta) beyond that, so a high-dimensional
# grid stays dense enough not to collapse.  Tested: theo (3 etas) -> 2028 matches
# Pmetrics; warfarin (8 etas) -> 4096 gives a non-degenerate PK/PD fit where a fixed
# 2028 collapsed.  The adaptive grid then refines from this seed.
#' @noRd
.npAutoPoints <- function(neta) {
  max(2028L, as.integer(512L * max(1L, as.integer(neta))))
}

# Validate the npag `dfScan` control: a single finite integer that is -1 (auto),
# 0 (skip the D(F) certificate), or a positive scan size.  Fails fast so a stray
# value (e.g. -5) cannot silently behave like auto.
#' @noRd
.npAssertDfScan <- function(dfScan) {
  if (length(dfScan) != 1L || is.na(dfScan) || !is.finite(dfScan) || as.integer(dfScan) != dfScan || dfScan < -1L) {
    stop("'dfScan' must be a single integer: -1 (auto), 0 (skip), or a positive scan size", call. = FALSE)
  }
  as.integer(dfScan)
}

# Validate the npag/npb `cores` control: NULL (use the current rxode2 thread
# count, stored as NA) or a single positive integer thread count.
#' @noRd
.npAssertCores <- function(cores) {
  if (is.null(cores)) {
    return(NA_integer_)
  }
  if (length(cores) != 1L || is.na(cores) || !is.finite(cores) || as.integer(cores) != cores || cores < 1L) {
    stop("'cores' must be NULL or a single positive integer number of threads", call. = FALSE)
  }
  as.integer(cores)
}

#' @noRd
.npEstCore <- function(env, est, muModel = NULL, ...) {
  .ui <- env$ui
  .what <- paste0(" for the estimation routine '", est, "'")
  # both npag and npb handle generalized (non-normal) / ll() endpoints: the
  # conditional likelihood sums the inner per-observation llikObs (correct for any
  # endpoint), which is all the npag grid and the npb Gibbs sweep need.
  if (!rxode2hasLlik()) {
    rxode2::assertRxUiTransformNormal(.ui, .what, .var.name = .ui$modelName)
  }
  rxode2::assertRxUiIovNoCor(.ui, .what, .var.name = .ui$modelName)
  .foceiFamilyControl(env, ..., type = "impmapControl")
  # .foceiFamilyControl populated ui$control with the full foceiControl fields
  # (needOptimHess, etc.); read that authoritative control, add the nonparametric
  # box + knobs to it, and write it back to both ui$control (read by
  # .impmapFamilyFit) and env$control so npagOuter (src/npag.cpp) sees them in
  # e$control while the standard foceiControl fields are preserved.
  .ctl <- get("control", envir = .ui)
  if (!is.null(muModel)) {
    # sugar variant: force mu-referencing on
    .ctl$muModel <- muModel
    .ctl$muRefCovAlg <- TRUE
  }
  .box <- .npEtaBox(.ui, .ctl)
  .ctl$npBoxLower <- as.numeric(.box$lower)
  .ctl$npBoxUpper <- as.numeric(.box$upper)
  .ctl$npEtaNames <- .box$names
  # initial grid size: when the user does not supply `points`, scale it with the
  # number of support-point dimensions (etas).  A fixed grid (Pmetrics uses 2028)
  # covers a low-dimensional model well but grows sparse in high dimensions, where
  # the support can collapse; scale it so each added dimension keeps coverage.  npb
  # supplies its own K (truncation) so it never hits this auto path.
  .ctl$npPoints <-
    if (is.null(.ctl$points) || is.na(.ctl$points)) {
      .npAutoPoints(length(.box$names))
    } else {
      as.integer(.ctl$points)
    }
  .ctl$npCycles <- as.integer(if (is.null(.ctl$cycles)) 100L else .ctl$cycles)
  # global-optimality (D(F)) Sobol scan size (npag only): -1 auto
  # (max(2048, 2*npPoints)), 0 to skip the certificate, >0 for an explicit count.
  .ctl$npDfScan <- as.integer(if (is.null(.ctl$dfScan)) -1L else .ctl$dfScan)
  # gamma scales the residual variance r; a generalized (non-normal) endpoint has
  # r == 1, so the gamma warm-start is a no-op -- force it off there.
  .isGenLik <- .npIsGeneralLik(.ui)
  .ctl$npGammaOptimize <- !.isGenLik &&
    isTRUE(if (is.null(.ctl$gammaOptimize)) TRUE else .ctl$gammaOptimize)
  .ctl$npResidMode <- as.integer(
    if (is.null(.ctl$residOptimize)) {
      1L
    } else {
      switch(.ctl$residOptimize, none = 0L, alternate = 1L, final = 2L, 1L)
    }
  )
  # npb (stick-breaking Gibbs) knobs; npPoints doubles as the truncation level K
  .ctl$npAlpha <- as.numeric(if (is.null(.ctl$alpha)) 1.0 else .ctl$alpha)
  .ctl$npBurnin <- as.integer(if (is.null(.ctl$burnin)) 500L else .ctl$burnin)
  .ctl$npNsamp <- as.integer(if (is.null(.ctl$nsamp)) 500L else .ctl$nsamp)
  .ctl$npPropSd <- as.numeric(if (is.null(.ctl$propSd)) 0.2 else .ctl$propSd)
  .ctl$npSeed <- as.integer(if (is.null(.ctl$seed)) 42L else .ctl$seed)
  assign("control", .ctl, envir = .ui)
  env$control <- .ctl
  .control <- .ctl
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
  .ui <- env$ui
  # honor npagControl(cores=)/npbControl(cores=): the parallel per-subject solves
  # in the kernels use the solve's thread count (op->cores), which rxode2 sizes
  # from getRxThreads() when the inner solve is built inside .npFamilyFit.  Set
  # the thread count for the fit (default: the current rxode2 threads) and restore
  # it afterwards; the fit results are independent of the thread count.
  .nCores <- if (is.null(.ctl$npCores) || is.na(.ctl$npCores)) {
    rxode2::getRxThreads()
  } else {
    as.integer(.ctl$npCores)
  }
  if (!is.na(.nCores) && .nCores >= 1L && rxode2::getRxThreads() != .nCores) {
    .oldThreads <- rxode2::getRxThreads()
    rxode2::setRxThreads(.nCores)
    on.exit(rxode2::setRxThreads(.oldThreads), add = TRUE)
  }
  .npFamilyFit(env, .ui, ...)
}

# 0-based endpoint (predDf row order) of each residual parameter, from the `condition`
# of its ini row; `endVar` is predDf$cond.  A condition naming no endpoint -- including
# the case where predDf was unavailable, so endVar is empty -- becomes -1, the "not a
# variance scale" sentinel the C++ warm start already skips.  Coercing it to 0 instead
# charged that parameter's moment to the FIRST endpoint (nlmixr2/nlmixr2est#856).
#' @noRd
.npResidEndpointIdx <- function(errCond, endVar) {
  .end <- match(as.character(errCond), as.character(endVar)) - 1L
  .bad <- is.na(.end)
  if (any(.bad)) {
    warning("residual param endpoint unknown; moment warm start skipped", call. = FALSE)
    .end[.bad] <- -1L
  }
  as.integer(.end)
}

# 1-based (ntheta order) structural "regressor" thetas: non-mu, non-fixed, no eta.
# Includes a mix() model's component parameters (the conditional likelihood
# marginalizes over components); only the mixture proportions are excluded.
#' @noRd
.npRegressTheta <- function(ui) {
  .th <- ui$iniDf[!is.na(ui$iniDf$ntheta), , drop = FALSE]
  .thOrd <- .th[order(.th$ntheta), , drop = FALSE]
  .isFix <- !is.na(.thOrd$fix) & .thOrd$fix
  .sharedMu <- setdiff(.muRefSharedMu(ui), nlmixr2global$npMuExpandPairs$theta)
  .isMuRef <- .thOrd$name %in% setdiff(ui$muRefDataFrame$theta, .sharedMu)
  .isMixP <- .thOrd$name %in% ui$mixProbs
  which(is.na(.thOrd$err) & !.isFix & !.isMuRef & !.isMixP)
}

# Fit driver for the nonparametric engines.  Turns off the FOCEI outer optimizer
# (npagOuter/npbOuter drive the cycle), builds the 0-based mu index maps that the
# finalization (impMuInterceptStep) reuses, and -- unlike .impmapFamilyFit --
# does NOT build or wire the theta-sensitivity model (npag/npb evaluate the
# conditional likelihood directly; the sens-augmented inner model breaks the
# per-observation offsets that npBuildPsiCore relies on).
#' @noRd
.npFamilyFit <- function(env, ui, ...) {
  .control <- ui$control
  # the nonparametric kernels do not compute the Monte-Carlo importance-sampling
  # ("imp") covariance in-kernel; the "imp" default (and explicit imp) recomputes
  # it post-fit at the converged NP estimates via the decoupled engine
  .wantImp <- isTRUE(.control$impCov)
  .control$impCov <- FALSE
  .covMethodUser <- .control$covMethod # restored on the fit env control below
  if (.wantImp) {
    # NP default: install the decoupled importance-sampling covariance post-fit
    .control$covMethodDeferred <- "imp"
    .covMethodUser <- 0L # no FOCEI recompute; the deferred hook installs imp
  } else if (is.null(.covMethodUser) || identical(as.integer(.covMethodUser), 0L)) {
    # an explicit non-imp request that resolved to none -> analytic FOCEI recompute
    .covMethodUser <- 2L
    .control$covType <- "analytic"
  }
  .control$maxOuterIterations <- 0L
  .control$covMethod <- 0L # covariance is computed post-fit (.foceiRecomputeMuCov)
  # This is the control that reaches foceiFitCpp_ -> foceiSetup_ -> rxSolve_, so it is
  # where the log-domain request has to be made (see .npSafeLogDomain).
  .control$rxControl <- .npSafeLogDomain(.control$rxControl, ui)
  # regressors take Newton steps from exact theta sensitivities; mixture
  # proportions keep their own EM (npag) / Gibbs (npb) update.  Every regressor
  # needs a sensitivity column (mu-ref covariate coefficients have none)
  .regressTheta <- .npRegressTheta(ui)
  .control$npRegressNewton <- identical(.control$nonMuThetaOpt, "newton") &&
    length(.regressTheta) > 0L &&
    all(.regressTheta %in% .impmapEstTheta(ui)$all)
  rxode2::rxAssignControlValue(ui, "npRegressNewton", .control$npRegressNewton)
  # the theta columns ride the inner model (#958) only when the Newton step reads
  # them; otherwise every Psi build would solve sensitivity states nobody reads
  .control$combSens <- isTRUE(.control$npRegressNewton)
  rxode2::rxAssignControlValue(ui, "combSens", .control$combSens)
  .env <- .foceiAsDataBuilds(ui, env$data, ui$foceiOptEnv) # builds foceiMuGroupTheta (covariate mu-groups)
  .iniDf <- ui$iniDf
  .th <- .iniDf[!is.na(.iniDf$ntheta), ]
  .thNames <- .th[order(.th$ntheta), "name"]
  .etaRows <- .iniDf[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2, ]
  .etaNames <- .etaRows[order(.etaRows$neta1), "name"]
  .mr <- ui$muRefDataFrame
  .muThetaIdx <- as.integer(match(.mr$theta, .thNames) - 1L)
  .muEtaIdx <- as.integer(match(.mr$eta, .etaNames) - 1L)
  .covGroupTheta <- rxode2::rxGetControl(ui, "foceiMuGroupTheta", integer(0))
  # fixed thetas are held constant: exclude them from the mean-shift (they keep
  # their ini value instead of being moved to the support-point mean).
  .thOrd <- .th[order(.th$ntheta), , drop = FALSE]
  .thFixed <- which(!is.na(.thOrd$fix) & .thOrd$fix) - 1L # 0-based fixed theta idx
  # a theta or eta also used elsewhere is not shifted (it is a regressor below)
  # an injected (muExpand) pair adds its eta at every use of the theta: still exact
  .sharedMu <- setdiff(.muRefSharedMu(ui), nlmixr2global$npMuExpandPairs$theta)
  .keep <- !is.na(.muThetaIdx) &
    !is.na(.muEtaIdx) &
    !(.muThetaIdx %in% .covGroupTheta) &
    !(.muThetaIdx %in% .thFixed) &
    !(.mr$theta %in% .sharedMu)
  .control$impMuThetaIdx <- .muThetaIdx[.keep]
  .control$impMuEtaIdx <- .muEtaIdx[.keep]
  # their etas keep the support mean at finalization (no theta absorbs it)
  .keepMean <- .muEtaIdx[!is.na(.muEtaIdx) & .mr$theta %in% .sharedMu]
  .control$npKeepMeanEtaIdx <- as.integer(unique(.keepMean))
  .control$impThetaSensIdx <- if (isTRUE(.control$npRegressNewton)) {
    as.integer(.impmapEstTheta(ui)$all - 1L)
  } else {
    integer(0)
  }
  .etaOrd <- .etaRows[order(.etaRows$neta1), ]
  .control$impOmegaFixedEta <- as.integer(which(isTRUE(.etaOrd$fix) | .etaOrd$fix) - 1L)
  # 0-based theta indices of the variance-scale residual parameters (add/prop/
  # lnorm/...).  The npag/npb assay-error multiplier (gamma) scales the residual
  # variance r; at finalization gamma is folded into these coefficients so the
  # reported parameter reflects the estimate.  Transform (boxCox/yeoJohnson) and
  # autocorrelation (ar) params are NOT variance scales and must not be folded.
  .errType <- as.character(.thOrd$err)
  .isFix <- !is.na(.thOrd$fix) & .thOrd$fix
  # variance-scale residual params (add/prop/lnorm/...) -- the ones the gamma
  # warm-start folds into.  Transform (boxCox/yeoJohnson), autocorrelation (ar)
  # and the power exponent (pw) are not variance scales.  Fixed ones are held.
  .errScale <- !is.na(.thOrd$err) &
    !(.errType %in% c("boxCox", "yeoJohnson", "ar", "pw")) &
    !.isFix
  .control$npResidScaleIdx <- as.integer(which(.errScale) - 1L)
  # ALL non-fixed residual (err-tagged) params are optimized by the residual step
  # (mixing distribution held fixed) against the extended-least-squares objective at
  # the posterior-mean etas.  kind selects the coordinate mapping: 1 = positive (SD),
  # 2 = correlation in (-1,1) (ar), 0 = free (lambda/exponent).
  .errOpt <- !is.na(.thOrd$err) & !.isFix
  .control$npResidOptIdx <- as.integer(which(.errOpt) - 1L)
  # inner bounded-bobyqa final trust-region radius for the residual step
  # (npagControl/npbControl `rhoend`); default 1e-4 matches the optimizer
  # convergence tolerance 10^-sigdig at sigdig=4
  .control$npResidRhoend <- if (is.null(.control$rhoend)) 1e-4 else as.numeric(.control$rhoend)
  .optType <- .errType[.errOpt]
  .kind <- rep(1L, length(.optType))
  .kind[.optType %in% c("ar")] <- 2L
  .kind[.optType %in% c("boxCox", "yeoJohnson", "pw")] <- 0L
  .control$npResidOptKind <- as.integer(.kind)
  # per-residual-param endpoint (0-based, predDf row order) and proportional flag,
  # for the saem-style moment warm start.  The err row's `condition` names its
  # endpoint variable; a proportional term uses (err/f), everything else (additive,
  # lognormal, box-cox -- all additive on the transform-both-sides scale) uses err.
  .endVar <- tryCatch(as.character(ui$predDf$cond), error = function(e) character(0))
  .control$npResidOptEnd <-
    .npResidEndpointIdx(.thOrd$condition[.errOpt], .endVar)
  # one that also moves the predictions is not the moment of the residuals (nor are the others of its endpoint), it is
  # no scale of the variance alone, and no solve can be reused for it
  .moves <- .thOrd$ntheta[.errOpt] %in% .residThetaInModel(ui)
  if (any(.moves)) {
    .control$npResidOptEnd[.control$npResidOptEnd %in% .control$npResidOptEnd[.moves]] <- -1L
    .control$npGammaOptimize <- FALSE
  }
  .control$npResidOptProp <- as.integer(startsWith(.optType, "prop"))
  # per-endpoint compartment (predDf order) so the C++ side can map each observation's
  # cmt (rxode2 getIndCmt, the CMT time-varying covariate) to its endpoint index for the
  # per-endpoint moment warm start.  The covariate is numbered in the INNER model's
  # basis -- its states (the user's plus the eta sensitivities) followed by the
  # endpoint pseudo-compartments -- not in the ui's `predDf$cmt` basis, which counts
  # only the user's states; matched against the ui numbers every observation of a
  # multi-endpoint model read as "no endpoint" (issue 1118).  The endpoint names are
  # the inner model's stateExtra, in predDf order.  The compiled inner model is
  # cached on disk (rxUiGet.foceiModel), so this does not build it twice.
  .control$npEndpointCmt <- tryCatch(
    {
      .inner <- rxode2::rxModelVars(.foceiAsDataBuilds(ui, env$data, ui$foceiModel)$inner)
      .basis <- c(.inner$state, .inner$stateExtra)
      .cmt <- match(as.character(ui$predDf$cond), .basis)
      if (anyNA(.cmt)) {
        .cmt <- match(as.character(ui$predDf$var), .basis)
      }
      if (anyNA(.cmt)) {
        stop("endpoint not found in the inner model's compartments")
      }
      as.integer(.cmt)
    },
    error = function(e) integer(0)
  )
  # ini-block bounds of the residual-opt params (for the bounded bobyqa step),
  # intersected with the parameter's natural range: an SD (kind 1) is >= 0 and the
  # continuous-AR correlation (kind 2) is in (0, 1).
  .lo <- as.numeric(.thOrd$lower[.errOpt])
  .hi <- as.numeric(.thOrd$upper[.errOpt])
  .lo[.kind == 1L] <- pmax(.lo[.kind == 1L], 0)
  .lo[.kind == 2L] <- pmax(.lo[.kind == 2L], 0)
  .hi[.kind == 2L] <- pmin(.hi[.kind == 2L], 0.999)
  .control$npResidOptLower <- .lo
  .control$npResidOptUpper <- .hi
  if (is.null(.control$npResidMode)) {
    .control$npResidMode <- 1L
  }
  .est <- if (exists("est", envir = env)) get("est", envir = env) else "npag"
  # mixture (mix()) proportions: npag estimates them via the in-cycle EM update; npb
  # samples them via a Dirichlet(alpha0 + component counts) Gibbs step.  Either way
  # the components are marginalized in the conditional likelihood.  Skip the update/
  # sampling (hold the ini proportions) only when every proportion is fixed.
  .mixNames <- ui$mixProbs
  .npMixOptimize <- FALSE
  if (length(.mixNames) > 0) {
    .mixRows <- .thOrd[.thOrd$name %in% .mixNames, , drop = FALSE]
    .npMixOptimize <- any(!(!is.na(.mixRows$fix) & .mixRows$fix))
  }
  .control$npMixOptimize <- isTRUE(.npMixOptimize)
  # the residual step reuses the solves unless a residual parameter moves them
  .control$npResidFreeze <- !any(.moves)
  # A non-mu, non-fixed structural fixed-effect theta (err==NA, no eta) is neither a
  # grid dimension nor a residual/likelihood parameter.  With muExpand=TRUE it has
  # been injected as a pseudo-eta (so it is now mu-referenced and not seen here);
  # otherwise, optimize it as a "regressor" against the MARGINAL likelihood over the
  # whole support (a structural shift is not identified by the residual ELS step at
  # fixed etas), re-solving the ODE per candidate.  Kept SEPARATE from the residual
  # (ELS) set -- mixing the two objectives mis-identifies both.
  .regress <- .npRegressTheta(ui)
  if (length(.regress) > 0L) {
    .control$npRegressIdx <- as.integer(.regress - 1L)
    .control$npRegressLower <- as.numeric(.thOrd$lower[.regress])
    .control$npRegressUpper <- as.numeric(.thOrd$upper[.regress])
    # residOptimize="none" (npResidMode 0) holds everything, regressors included --
    # do not override it here.
  } else {
    .control$npRegressIdx <- integer(0)
    .control$npRegressLower <- numeric(0)
    .control$npRegressUpper <- numeric(0)
  }
  # mu-expanded (injected) etas: finalization recovers each as a FIXED effect by
  # folding its support-mean into the paired theta and collapsing its random effect.
  # Pass the 0-based eta index (etaNames order) and theta index (thetaTrans/ntheta
  # order) of each injected pair to the C++ finalizer.
  .pairs <- nlmixr2global$npMuExpandPairs
  .injEta <- if (is.null(.pairs)) character(0) else .pairs$eta
  .injTh <- if (is.null(.pairs)) character(0) else .pairs$theta
  if (length(.injEta) > 0L) {
    .ei <- match(.injEta, .etaNames) - 1L
    .ti <- match(.injTh, .thNames) - 1L
    .ok <- !is.na(.ei) & !is.na(.ti)
    .control$npMuExpandEtaIdx <- as.integer(.ei[.ok])
    .control$npMuExpandThetaIdx <- as.integer(.ti[.ok])
  }
  assign("control", .control, envir = ui)
  .fit <- .foceiFamilyReturn(env, ui, ..., est = .est)
  .impRestoreCovMethod(.fit, .covMethodUser)
  # label the eta-space dimensions of the nonparametric outputs with the eta
  # names for readability: eta-per-column matrices (support points, per-subject
  # posterior etas, npb posterior mean draws) get column names, and the npb
  # per-eta R-hat vector gets element (row) names.
  .env <- .fit$env
  if (is.environment(.env)) {
    .nm <- .etaNames
    for (.o in c("npagSupport", "npagPosteriorEta", "npbSupport", "npbPosteriorEta", "npbMeanDraws")) {
      .m <- .env[[.o]]
      if (is.matrix(.m) && ncol(.m) == length(.nm)) {
        colnames(.m) <- .nm
        assign(.o, .m, envir = .env)
      }
    }
    # npbRhat is a per-eta column vector (wrapped as an neta x 1 matrix); name
    # its rows.  Guard the plain-vector case too.
    .rhat <- .env[["npbRhat"]]
    if (is.matrix(.rhat) && nrow(.rhat) == length(.nm)) {
      rownames(.rhat) <- .nm
      assign("npbRhat", .rhat, envir = .env)
    } else if (!is.null(.rhat) && is.null(dim(.rhat)) && length(.rhat) == length(.nm)) {
      names(.rhat) <- .nm
      assign("npbRhat", .rhat, envir = .env)
    }
  }
  .fit
}

# mu-attribute for the plain methods: gated on the control (mu only when the user
# asked for it), matching the imp / mfocei families.
.npMuAttr <- function(control) {
  isTRUE(!identical(control$muModel, "none")) && isTRUE(control$muRefCovAlg)
}

# Importance-sampling controls that npag/npb ACCEPT (they are impmapControl
# arguments) but never read.  There is no proposal density under a nonparametric
# engine, so none of these can mean anything; silently ignoring them let someone
# tune a fit with knobs that did nothing.  See plans/np-impmap-control-surface.md.
.npInertImpCtl <- c(
  "isample",
  "gamma",
  "gammaMethod",
  "df",
  "auto",
  "autoNonNormal",
  "autoNonmemSparse",
  "autoDfPatience",
  "iscaleMin",
  "iscaleMax",
  "iaccept",
  "mapIter",
  "nBurn",
  "burnFreezeOmega",
  "proposal",
  "propMixScale",
  "propMixWeight",
  "qr",
  "qrShift",
  "qrRefresh",
  "qrScramble",
  "sir",
  "sirSample",
  "covCrossLegs"
)

# Inert too, but with a real np counterpart worth naming.  npag has no seed of
# its own -- its grid is Sobol-deterministic -- so impSeed only remaps under npb.
.npRemapImpCtl <- c(nIter = "cycles", ctol = "rhoend", nConvWindow = "cycles")
.npRemapImpCtlNpb <- c(.npRemapImpCtl, impSeed = "seed")

# npbControl carries these as FORMALS and documents them unused for npb.
# list(), NOT c(): c(100L, FALSE) coerces to numeric, so gammaOptimize would be
# compared as 0 and all.equal(FALSE, 0) fails on mode -- rejecting every npb
# control that carried its own default.
.npbInertFormals <- list(cycles = 100L, gammaOptimize = FALSE)

# impmapControl()'s defaults, computed once.  Validation compares VALUES against
# these rather than trying to detect a "rebuild": a control being rebuilt carries
# the constructor's own defaults, while a caller asking for something carries a
# value that differs.  An earlier version keyed on the presence of an internal
# field (impCov) instead, which was bypassable in both directions --
# npagControl(isample = 500, impCov = TRUE) skipped validation entirely, and a
# pre-built impmapControl(isample = 500) handed to npag did too.
# Fields that .impmapFamilyFit RESOLVES or STAMPS onto a RUNTIME control, so
# their value on a real fit's control legitimately differs from what
# impmapControl() would return: gammaMethod is resolved from "auto" to
# "global"/"individual", and autoNonNormal/gammaMethodUser are stamped and are
# not impmapControl() arguments at all.  Comparing those against the constructor
# defaults rejected a completed fit's own control on re-validation.  For these,
# only a name the caller actually TYPED counts.
.npRuntimeStamped <- c("gammaMethod", "gammaMethodUser", "autoNonNormal")

.npImpDefEnv <- new.env(parent = emptyenv())
.npImpDefaults <- function() {
  if (is.null(.npImpDefEnv$d)) {
    .npImpDefEnv$d <- impmapControl()
  }
  .npImpDefEnv$d
}

#' Literal argument names of a call, defeating partial matching.
#'
#' `match.call()` normalises partial matching away, so a caller writing `gamma`
#' would arrive as `gammaOptimize`.  `sys.call()` keeps what was typed.  This
#' only sees a DIRECT call -- through a forwarding wrapper the names live in the
#' wrapper's call, which is why `gamma`/`df` are also declared as explicit inert
#' formals on the constructors (an exact match beats a partial one, on every
#' path).
#' @param sc the caller's own `sys.call()`
#' @return character vector of supplied argument names
#' @noRd
.npCallNames <- function(sc) {
  if (is.null(sc)) {
    return(character(0))
  }
  .n <- names(as.list(sc)[-1L])
  if (is.null(.n)) character(0) else .n[nzchar(.n)]
}

#' Reject importance-sampling controls a nonparametric engine cannot use
#'
#' @param vals named list of supplied control values (from `...`, a control
#'   object, or a raw list).  Names with no value -- e.g. literal names
#'   recovered from `sys.call()` -- may be supplied as `NA`.
#' @param engine estimation string; the mu/irls sugar (`mnpag`, `inpb`, ...) is
#'   normalised, so `impSeed` remaps under every npb flavour.
#' @return invisible(TRUE), or throws
#' @noRd
.npAssertImpCtl <- function(vals, engine = "npag", explicit = character(0)) {
  if (length(vals) == 0L && length(explicit) == 0L) {
    return(invisible(TRUE))
  }
  if (length(vals) && is.null(names(vals))) {
    return(invisible(TRUE))
  }
  .isNpb <- grepl("npb$", engine)
  .map <- if (.isNpb) .npRemapImpCtlNpb else .npRemapImpCtl
  .def <- .npImpDefaults()
  # A name only counts as "asked for" when its value differs from the default
  # the constructor would have produced anyway.
  # A name TYPED by the caller counts however it was valued -- asking for
  # mapIter = 1 is still asking for something inapplicable, even though 1 is its
  # default.  A name that only arrived because a control object carries it counts
  # solely when its value differs from what the constructor would have produced.
  .asked <- function(n) {
    if (n %in% explicit) {
      return(TRUE)
    }
    # resolved/stamped at fit time -- a differing value is the fit's doing, not
    # the caller's, so only an explicitly typed name counts (handled above)
    if (n %in% .npRuntimeStamped) {
      return(FALSE)
    }
    if (!n %in% names(vals)) {
      return(FALSE)
    }
    .v <- vals[[n]]
    if (length(.v) == 1L && is.atomic(.v) && is.na(.v)) {
      return(TRUE)
    } # name-only
    if (!n %in% names(.def)) {
      return(TRUE)
    }
    !isTRUE(all.equal(.v, .def[[n]]))
  }
  .nms <- Filter(.asked, union(names(vals), explicit))
  .bad <- intersect(.nms, .npInertImpCtl)
  if (!.isNpb) {
    .bad <- union(.bad, intersect(.nms, "impSeed"))
  }
  .remap <- intersect(.nms, names(.map))
  # npb's own inert formals reach here too, so a raw list gets the same check
  .npbBad <- character(0)
  if (.isNpb) {
    .npbBad <- Filter(
      function(n) {
        n %in% explicit || (n %in% names(vals) && !isTRUE(all.equal(vals[[n]], .npbInertFormals[[n]])))
      },
      union(intersect(names(vals), names(.npbInertFormals)), intersect(explicit, names(.npbInertFormals)))
    )
  }
  if (length(.bad) == 0L && length(.remap) == 0L && length(.npbBad) == 0L) {
    return(invisible(TRUE))
  }
  .msg <- character(0)
  if (length(.bad)) {
    .msg <- c(
      .msg,
      paste0(
        "'",
        paste(.bad, collapse = "', '"),
        "' configure the importance-sampling proposal, which est=\"",
        engine,
        "\" does not build"
      )
    )
  }
  if (length(.remap)) {
    .msg <- c(
      .msg,
      paste0(
        "use ",
        paste(paste0("'", unname(.map[.remap]), "'"), collapse = ", "),
        " instead of '",
        paste(.remap, collapse = "', '"),
        "'"
      )
    )
  }
  if (length(.npbBad)) {
    .msg <- c(.msg, paste0("'", paste(.npbBad, collapse = "', '"), "' is not used by est=\"", engine, "\""))
  }
  stop(paste(c(.msg, .npCovImpHint(.nms)), collapse = "; "), call. = FALSE)
}

#' Point an importance-sampling option meant for the "imp" covariance at its
#' `covImp*` option
#' @param nms option names the caller asked for
#' @return the hint, or `character(0)`
#' @noRd
.npCovImpHint <- function(nms) {
  .o <- .covRecomputeOpt$imp
  .o <- .o[.o %in% nms]
  if (length(.o) == 0L) {
    return(character(0))
  }
  paste0("for the \"imp\" covariance use ", paste0("'", names(.o), "'", collapse = ", "))
}

#' Reject inert controls that actually TOOK EFFECT on a built control
#'
#' The name-based check cannot see everything: R partial-matches `isampl` to
#' `isample` inside `impmapControl()`, and a forwarding wrapper hides the literal
#' names from `sys.call()`.  Checking the RESULT closes both, and is the more
#' honest question anyway -- an inert control matters exactly when it changed
#' something.  A value equal to the default changed nothing, so there is nothing
#' to report.
#' @param ctl a control built by impmapControl()
#' @param engine estimation string
#' @return invisible(TRUE), or throws
#' @noRd
.npAssertBuilt <- function(ctl, engine = "npag") {
  .def <- .npImpDefaults()
  .chk <- setdiff(union(.npInertImpCtl, names(.npRemapImpCtlNpb)), .npRuntimeStamped)
  .bad <- Filter(
    function(n) {
      n %in% names(ctl) && n %in% names(.def) && !isTRUE(all.equal(ctl[[n]], .def[[n]]))
    },
    .chk
  )
  # sirSample is DERIVED from isample, so it always travels with it; naming both
  # is noise when isample is already the thing that was set
  if (length(.bad) > 1L && "isample" %in% .bad) {
    .bad <- setdiff(.bad, "sirSample")
  }
  if (length(.bad) == 0L) {
    return(invisible(TRUE))
  }
  stop(
    paste(
      c(
        paste0(
          "'",
          paste(.bad, collapse = "', '"),
          "' configure the importance-sampling proposal, which est=\"",
          engine,
          "\" does not build"
        ),
        .npCovImpHint(.bad)
      ),
      collapse = "; "
    ),
    call. = FALSE
  )
}

# Validate a control for a nonparametric engine.  The impmap validator rebuilds
# the control via do.call(impmapControl, .), which rejects the npag-only fields
# (points/cycles/gammaOptimize/est), so strip them first, then re-attach.
#' @noRd
.npValidCtl <- function(control, est) {
  .in <- control[[1]]
  if (is.list(.in)) {
    .in <- .itsControlRestoreSampling(.in, est)
  }
  # raw lists reach here without passing through npagControl()/npbControl(), so
  # this is the path a bare list(isample = 500) would otherwise slip through
  if (is.list(.in)) {
    .npAssertImpCtl(.in, est)
  }
  .np <- list(
    points = NA_integer_,
    cycles = 100L,
    gammaOptimize = TRUE,
    residOptimize = "alternate",
    muExpand = FALSE,
    gridWidth = 4,
    gridBounds = "auto",
    dfScan = -1L,
    npCores = NA_integer_,
    alpha = 1.0,
    burnin = 500L,
    nsamp = 500L,
    nchains = 1L,
    propSd = 0.2,
    seed = 42L,
    nonMuThetaOpt = "newton"
  )
  for (.n in names(.np)) {
    if (!is.null(.in[[.n]])) .np[[.n]] <- .in[[.n]]
  }
  if (is.list(.in)) {
    for (.n in c(names(.np), "est")) {
      .in[[.n]] <- NULL
    } # strip npag/npb-only fields
  }
  .ctl <- getValidNlmixrCtl.impmap(list(.in))
  .ctl$est <- est
  .ctl$points <- as.integer(.np$points)
  .ctl$cycles <- as.integer(.np$cycles)
  .ctl$gammaOptimize <- isTRUE(.np$gammaOptimize)
  .ctl$residOptimize <- as.character(.np$residOptimize)
  .ctl$muExpand <- isTRUE(.np$muExpand)
  .ctl$gridWidth <- as.numeric(.np$gridWidth)
  .ctl$gridBounds <- as.character(.np$gridBounds)
  .ctl$dfScan <- as.integer(.np$dfScan)
  .ctl$npCores <- as.integer(.np$npCores)
  .ctl$alpha <- as.numeric(.np$alpha)
  .ctl$burnin <- as.integer(.np$burnin)
  .ctl$nsamp <- as.integer(.np$nsamp)
  .ctl$nchains <- as.integer(.np$nchains)
  .ctl$propSd <- as.numeric(.np$propSd)
  .ctl$seed <- as.integer(.np$seed)
  .ctl$nonMuThetaOpt <- match.arg(.np$nonMuThetaOpt, eval(formals(npagControl)$nonMuThetaOpt))
  .ctl
}

# Control validators / accessors for the nonparametric methods and their sugar.
# All delegate to the impmap family (the shared FOCEI-family control) and stamp
# the est string so the C++ driver dispatch is preserved.

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.mnpag <- function(control) {
  .ctl <- .npValidCtl(control, "mnpag")
  .ctl$muModel <- "lin"
  .ctl
}
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.inpag <- function(control) {
  .ctl <- .npValidCtl(control, "inpag")
  .ctl$muModel <- "irls"
  .ctl
}
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.mnpb <- function(control) {
  .ctl <- .npValidCtl(control, "mnpb")
  .ctl$muModel <- "lin"
  .ctl
}
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.inpb <- function(control) {
  .ctl <- .npValidCtl(control, "inpb")
  .ctl$muModel <- "irls"
  .ctl
}

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.mnpag <- function(x, ...) nmObjGetControl.impmap(x, ...)
#' @rdname nmObjGetControl
#' @export
nmObjGetControl.inpag <- function(x, ...) nmObjGetControl.impmap(x, ...)
#' @rdname nmObjGetControl
#' @export
nmObjGetControl.mnpb <- function(x, ...) nmObjGetControl.impmap(x, ...)
#' @rdname nmObjGetControl
#' @export
nmObjGetControl.inpb <- function(x, ...) nmObjGetControl.impmap(x, ...)

#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.mnpag <- function(x, ...) nmObjGetFoceiControl.impmap(x, ...)
#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.inpag <- function(x, ...) nmObjGetFoceiControl.impmap(x, ...)
#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.mnpb <- function(x, ...) nmObjGetFoceiControl.impmap(x, ...)
#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.inpb <- function(x, ...) nmObjGetFoceiControl.impmap(x, ...)
