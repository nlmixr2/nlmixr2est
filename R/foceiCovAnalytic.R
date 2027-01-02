# Analytic FOCEI observed-information covariance (covType="analytic"): the exact
# R-matrix from analytic 1st/2nd-order sensitivities (rxode2 .rxSens) with the
# 3rd-order tensor by Shi (2021) finite differences (keeps the augmented ODE at
# O(ndir^2), not O(ndir^3)).  Any solve/scope failure returns NULL and the caller
# falls back to the finite-difference Hessian.
#
# The sensitivity machinery runs over a "direction set": one direction per eta
# (ETA_i_) plus one direction per non-mu-referenced structural theta (THETA_j_,
# e.g. a covariate coefficient).  A mu-referenced theta reuses its eta's
# direction, so a fully mu-referenced model has ndir == neta.

#' Structural + residual theta names of an analytic covariance
#'
#' Prefers the enumeration the assembly recorded (`.analyticThetaNames`); falls
#' back to the free thetas in the fit's `iniDf` (the same set) for an
#' environment that no longer carries it.
#' @param env fit environment
#' @param cov analytic covariance (named)
#' @return character vector of names present in `cov`
#' @noRd
.covAnalyticThetaNames <- function(env, cov) {
  .th <- NULL
  if (is.environment(env) && exists(".analyticThetaNames", envir = env, inherits = FALSE)) {
    .th <- get(".analyticThetaNames", envir = env)
  }
  if (is.null(.th)) {
    .ini <- tryCatch(as.data.frame(env$ui$iniDf), error = function(e) NULL)
    if (is.null(.ini)) {
      return(character(0))
    }
    .fix <- if (is.null(.ini$fix)) rep(FALSE, nrow(.ini)) else .ini$fix
    .fix[is.na(.fix)] <- FALSE
    .th <- .ini$name[!is.na(.ini$ntheta) & !.fix]
  }
  .th[.th %in% rownames(cov)]
}

#' The residual-error parameters of an analytic observed information, in its row order
#'
#' The general (f,R) assembly follows the direction set (`dir$sgName`, in `ini()`
#' order); the fast add/prop assembly builds its sigma block additive first, then
#' proportional (`ef$sgName`), whatever their order in `ini()`.
#' @param dir the direction set (`.foceiAnalyticDirections()`)
#' @param ef the error machinery
#' @param general whether the general (f,R) assembly built the matrix
#' @return the names in row order, or `NULL` when the two sets disagree
#' @noRd
.foceiAnalyticSgNames <- function(dir, ef, general) {
  if (general) {
    return(dir$sgName)
  }
  .nm <- ef$sgName[ef$sgName %in% dir$sgName]
  if (!setequal(.nm, dir$sgName)) {
    return(NULL)
  }
  .nm
}

#' The requested shape of an analytic covariance
#'
#' The analytic assembly is always full; the theta-only shape is its structural +
#' residual theta submatrix (a submatrix of the inverse, so the theta SEs match
#' the full matrix -- unlike the FD path, which inverts the theta submatrix).
#' @param env fit environment
#' @param cov full analytic covariance
#' @param full `TRUE` for the full matrix, `FALSE` for the theta block
#' @return the covariance, or `NULL` when the theta block cannot be identified
#' @noRd
.covAnalyticScope <- function(env, cov, full) {
  if (!is.matrix(cov)) {
    return(NULL)
  }
  if (full) {
    return(cov)
  }
  .th <- .covAnalyticThetaNames(env, cov)
  if (length(.th) == 0L) {
    return(NULL)
  }
  cov[.th, .th, drop = FALSE]
}

#' Install the stashed analytic covariance as `fit$cov` (the native path fills
#' only the theta block).  No-op on the FD fallback (which foceiCalcR already
#' warned about).  `covFull=TRUE` (default) installs the full theta+sigma+Omega
#' matrix as `covMethod="analytic (full)"`; `covFull=FALSE` installs the
#' structural-theta submatrix (NONMEM-matched theta cov, backwards-compatible
#' shape) as `covMethod="analytic"` -- the assembly is always full, so the theta
#' SEs agree.  Both shapes are cached, so `setCov()` swaps between them without
#' reassembling.  Where the native step repaired its R, the full information is
#' the one C++ repaired by the same rule (`"|analytic|"` for the `|R|` repair).
#' @param .ret focei fit environment
#' @return invisibly `TRUE` when it replaced a repaired ("r+", "|r|") native covariance,
#'   whose parameter-table SEs then need refreshing from the installed one
#' @noRd
.foceiInstallAnalyticCov <- function(.ret) {
  # only covMethod="r" installs the analytic R^-1; "r,s"/"s" keep the native
  # sandwich / S-matrix cov (which the analytic R already fed via covR).
  # nor when the native step did not use the analytic R (not usable, or no variance left)
  if (
    .covMethodFromSlot(rxode2::rxGetControl(.ret$ui, "covMethod", 2L)) != "r" ||
      !exists(".analyticCov", envir = .ret, inherits = FALSE) ||
      !identical(.covFdType(get0("covMethod", envir = .ret, inherits = FALSE)), "r")
  ) {
    return(invisible(FALSE))
  }
  .covF <- get(".analyticCov", envir = .ret)
  # where the native step repaired its R ("r+" / "|r|"), the full information as C++
  # repaired it by the same rule (covFullRepair_()), as for the finite-difference full R
  .repaired <- !identical(.covBaseName(.ret$covMethod), "r")
  .rep <- if (.repaired) get0(".analyticRepair", envir = .ret, inherits = FALSE)
  if (!is.null(.rep)) {
    .covF <- .rep$cov
  }
  .base <- if (identical(.rep$type, "|r|")) "|analytic|" else "analytic"
  .covT <- .covAnalyticScope(.ret, .covF, FALSE)
  .full <- is.null(.covT) || isTRUE(rxode2::rxGetControl(.ret$ui, "covFull", TRUE))
  .label <- if (.full) .covFullName(.base) else .base
  # PD guard: an indefinite (near-boundary) inverse installs negative variances ->
  # NaN SEs.  Judge the FULL matrix even when installing the theta block -- a submatrix
  # of the inverse of an indefinite information can look positive definite on its own
  # (#1055).
  .g <- .covGuard(.covF)
  if (!.g$ok) {
    # what stays is the native step's inverse of this information's theta block, an
    # R-matrix covariance whose R came from the analytic assembly -- not an FD one
    .ret$covMethod <- paste0(.ret$covMethod, " (analytic)")
    .covRejectWarn(.ret, .label, .g$reason)
    return(invisible(FALSE))
  }
  .covInstall(.ret, if (.full) .covF else .covT, .label, stash = FALSE, refresh = "none")
  # both shapes are in hand; cache the one not installed so setCov() can swap to it
  .covCacheAdd(.ret, .base, .covT)
  .covCacheAdd(.ret, .covFullName(.base), .covF)
  .covCacheDrop(.ret, .ret$covMethod)
  # the native SEs were the repaired theta R's, not this matrix's: the caller refreshes them
  invisible(.repaired)
}

.foceiAnalyticErrWarn <- function(site) {
  # An error here is otherwise indistinguishable from an out-of-scope decline.  Surface
  # it as a warning so it reaches $runInfo (CLAUDE.md: <75 chars, no method prefix), and
  # NUMBER the site so the throwing entry point is identifiable from the fit alone:
  #   err1 = live-fit .foceiCalcRanalytic   err2 = standalone foceiCovAnalytic
  function(e) {
    .m <- .foceiAnalyticOneLine(conditionMessage(e))
    .covWarn(sprintf("analytic err%d: %s", site, .foceiAnalyticClip(.m)))
    .foceiAnalyticWhy$reason <- paste0("an error (", .m, ")")
    .foceiAnalyticWhy$short <- "an error"
    NULL
  }
}

#' A condition message or solve detail on one line (rxode2's errors span several)
#' @noRd
.foceiAnalyticOneLine <- function(x) {
  gsub("[[:space:]]+", " ", trimws(x))
}

#' A reason clipped for a warning or printed line (CLAUDE.md: $runInfo lines < 75 chars)
#'
#' 54 columns, not [.covClip()]'s `.covWarnWidth`, for its two uses: the
#' "analytic errN: " warning is 69 columns with a 54-column reason; and
#' `.analyticReasonShort`, which goes into [.covNotUsableMsg()] (the no-fallback
#' warning, and FOCEi's fallback summary through [.covTriedSummary()]), which
#' clips it again to the columns its own fixed text leaves.
#' @param x the text
#' @param width the most display columns to keep, the ellipsis included
#' @noRd
.foceiAnalyticClip <- function(x, width = 54L) {
  .covClip(x, width)
}

# The reason a decline gives when nothing recorded one: unreachable when every decline
# path names its reason (test-cov-analytic-declines.R), so it says it is a bug.  The
# C++ hook (foceiCalcRAnalytic) reads it from the namespace.  Short enough to stay
# whole on the printed line and in the no-fallback warning.
.foceiAnalyticNoReason <- "an internal error (please report it)"

# Why the analytic attempt in progress declined: `reason` is what the caller records
# in full (fit$env$covTried, setCov(), the message), `short` the step alone for the
# warning and printed line, `detail` what a solve or model build said before the step
# that called it gave up.  Each entry point clears them with .foceiAnalyticWhyReset().
.foceiAnalyticWhy <- new.env(parent = emptyenv())

.foceiAnalyticWhyReset <- function() {
  .foceiAnalyticWhy$reason <- NULL
  .foceiAnalyticWhy$short <- NULL
  .foceiAnalyticWhy$detail <- NULL
  invisible()
}

#' Record what a low-level solve or build found wrong, for the step that reports it
#' @param detail short phrase, or `NULL` to clear an earlier one
#' @return `NULL`
#' @noRd
.foceiAnalyticNote <- function(detail) {
  .foceiAnalyticWhy$detail <- if (is.null(detail)) NULL else .foceiAnalyticOneLine(detail)
  NULL
}

#' `solve(m)`, or `NULL` with what `solve()` said noted for the step that reports it
#' @noRd
.foceiAnalyticSolve <- function(m) {
  tryCatch(solve(m), error = function(e) .foceiAnalyticNote(conditionMessage(e)))
}

#' Emit the reason the analytic (covType="analytic") observed-information R-matrix
#' is unavailable for this model and return `NULL` so the caller drops to the
#' finite-difference Hessian.  Only reached in opted-in paths -- the native
#' `.foceiCalcRanalytic` hook checks `covType=="analytic"` first and
#' `foceiCovAnalytic` is an explicit call -- so nothing prints for the default
#' `covType="fd"`.  Kept as a plain `message()` (informational, not a warning):
#' falling back to FD is a valid result, not an error.  The reason is also kept in
#' `.foceiAnalyticWhy` for the entry point to report.
#' @param reason short human-readable phrase naming the out-of-scope feature or the
#'   failed step
#' @param scope `TRUE` when `reason` names a feature out of scope, `FALSE` when a step of
#'   an in-scope model failed (any detail noted by the failing solve is appended)
#' @param keep `TRUE` to keep, and not repeat, a reason a callee already gave
#' @return `NULL`, invisibly usable as `return(.foceiAnalyticFallback(...))`
#' @noRd
.foceiAnalyticFallback <- function(reason, scope = TRUE, keep = FALSE) {
  if (keep && !is.null(.foceiAnalyticWhy$reason)) {
    return(NULL)
  }
  .foceiAnalyticWhy$short <- reason
  if (!scope && !is.null(.foceiAnalyticWhy$detail)) {
    reason <- paste0(reason, " (", .foceiAnalyticWhy$detail, ")")
  }
  .foceiAnalyticWhy$detail <- NULL
  .foceiAnalyticWhy$reason <- reason
  message(
    "covType=\"analytic\": ",
    reason,
    if (scope) " is out of analytic-covariance scope",
    "; using the finite-difference covariance instead"
  )
  NULL
}

# Shared cholSECov analytic-cov guard, used by both .foceiCalcRanalytic (live hook) and
# .foceiCovAnalyticCalc (standalone entry) so the gate and its reason cannot diverge.
# foceiCalcCov() re-sets every subject's doChol from cholSECov before the cov step (see
# src/inner.cpp, `fInd->doChol = !op_focei.cholSECov`), so the objective's log|Ht| then
# comes from the generalized Cholesky, not chol().  For a non-PD Ht that is a different
# quantity than the analytic R differentiates.  (cholSEOpt is the OPTIMIZATION-phase flag
# and does not affect the cov step.)
.foceiCholSECovReason <- "cholSECov=TRUE (the covariance step re-factors the eta Hessian)"
.foceiCholSECovActive <- function(ui) isTRUE(rxode2::rxGetControl(ui, "cholSECov", FALSE))

# The analytic R is the unpenalised observed information; a likelihood penalty's
# curvature reaches only the FD Hessian of the (penalised) objective.
.foceiLikPenaltyReason <- "a likelihood penalty"

#' Transform the observed DV onto the rx_pred_ (transformed) scale for a both-sides
#' transform, using the solved per-observation transform parameters `trans`
#' (lambda/yj/low/hi, each length nobs).  Runs the SAME C++ transform the inner problem
#' uses (`_nlmixr2est_powerD` == `tbs()`), which requires all arguments the same length --
#' the per-observation vectors already are, so a multi-endpoint mix of transforms is
#' handled directly.  Returns `dv` unchanged when `trans` is NULL.
#' @noRd
.foceiAnalyticTbsY <- function(dv, trans) {
  if (is.null(trans)) {
    return(dv)
  }
  .Call(
    `_nlmixr2est_powerD`,
    as.double(dv),
    as.double(trans$lambda),
    as.integer(trans$yj),
    as.double(trans$low),
    as.double(trans$hi)
  )
}

#' Per-observation transform value lambda-derivative dy'/dlambda of the DV
#' (`d tbs(DV,lambda)/dlambda`), used to build the residual DV-transform chain
#' when lambda is estimated.  Same per-obs `trans` contract as `.foceiAnalyticTbsY`.
#' @noRd
.foceiAnalyticDvSensLambda <- function(dv, trans) {
  if (is.null(trans)) {
    return(rep(0, length(dv)))
  }
  .Call(
    `_nlmixr2est_powerDLambda`,
    as.double(dv),
    as.double(trans$lambda),
    as.integer(trans$yj),
    as.double(trans$low),
    as.double(trans$hi)
  )
}

#' Per-observation d2 tbs(DV,lambda)/dlambda2 (DV second lambda-derivative).
#' @noRd
.foceiAnalyticDvSensLambda2 <- function(dv, trans) {
  if (is.null(trans)) {
    return(rep(0, length(dv)))
  }
  .Call(
    `_nlmixr2est_powerDLambda2`,
    as.double(dv),
    as.double(trans$lambda),
    as.integer(trans$yj),
    as.double(trans$low),
    as.double(trans$hi)
  )
}

#' The DV-transform chain of every estimated lambda, one column each
#'
#' Each lambda takes a row by its weight `d lambda_row / d lambda_q` (`trans$lamD`): 1 on
#' its own endpoint's rows, 0 on any other.
#' @param dv untransformed DV
#' @param trans per-observation transform, with `lamD`
#' @param nLam number of estimated lambdas
#' @return list of `d1` and `d2`, `[length(dv), nLam]` matrices
#' @noRd
.foceiAnalyticDvSensLambdaCols <- function(dv, trans, nLam) {
  if (length(trans$lamD) != nLam) {
    stop("the augmented solve lacks the lambda weight columns", call. = FALSE)
  }
  .w <- matrix(unlist(trans$lamD), length(dv), nLam)
  list(
    d1 = .w * .foceiAnalyticDvSensLambda(dv, trans),
    d2 = .w * .foceiAnalyticDvSensLambda2(dv, trans)
  )
}

#' Literal uses of each of `.names` in the model lines `.lst`: an assignment counts
#' its right-hand side only, any other line (an `if()` block, an error line) counts
#' whole.  `2L` (">1", conservative -> no reuse) for every name when `.lst` is NULL.
#' @noRd
.foceiNameCount <- function(.lst, .names) {
  .names <- as.character(.names)
  if (is.null(.lst)) {
    return(stats::setNames(rep(2L, length(.names)), .names))
  }
  .count <- function(.e, .nm) {
    if (is.name(.e)) {
      return(as.integer(identical(as.character(.e), .nm)))
    }
    if (is.call(.e)) {
      return(sum(vapply(as.list(.e)[-1L], .count, integer(1), .nm)))
    }
    0L
  }
  .isAssign <- function(.ex) {
    is.call(.ex) && length(.ex) == 3L && (identical(.ex[[1]], as.name("<-")) || identical(.ex[[1]], as.name("=")))
  }
  stats::setNames(
    vapply(
      .names,
      function(.n) {
        sum(vapply(.lst, function(.ex) .count(if (.isAssign(.ex)) .ex[[3]] else .ex, .n), integer(1)))
      },
      integer(1)
    ),
    .names
  )
}

#' How each mu-referenced eta, theta and covariate coefficient is used:
#' rxode2's `ui$muRefUse` (`pairs` with `nEtaOnTheta`/`thetaUses`/`etaUses`,
#' `cov` with `coefFixed`/`coefUses`), or the same frames built here for an
#' rxode2 without it (work-around, see test-dependency-workarounds.R).  NULL
#' when the ui has no mu-reference frames.
#' @noRd
.muRefUse <- function(ui) {
  .u <- tryCatch(ui$muRefUse, error = function(e) NULL)
  if (is.list(.u) && all(c("pairs", "cov") %in% names(.u))) {
    return(.u)
  }
  .muRefUseLocal(ui)
}

#' `ui$muRefUse` for an rxode2 without it
#' @noRd
.muRefUseLocal <- function(ui) {
  .pairs <- tryCatch(ui$muRefDataFrame, error = function(e) NULL)
  .cov <- tryCatch(ui$muRefCovariateDataFrame, error = function(e) NULL)
  if (!is.data.frame(.pairs) || !is.data.frame(.cov)) {
    return(NULL)
  }
  .lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  .ini <- ui$iniDf
  .pairs$nEtaOnTheta <- vapply(.pairs$theta, function(.th) sum(.pairs$theta == .th), integer(1), USE.NAMES = FALSE)
  .pairs$thetaUses <- unname(.foceiNameCount(.lst, .pairs$theta))
  .pairs$etaUses <- unname(.foceiNameCount(.lst, .pairs$eta))
  .cov$coefFixed <- as.logical(.ini$fix[match(.cov$covariateParameter, .ini$name)])
  .cov$coefUses <- unname(.foceiNameCount(.lst, .cov$covariateParameter))
  list(pairs = .pairs, cov = .cov)
}

#' Literal uses of each of `.names` on the model lines (see `.foceiNameCount`).
#'
#' Shared by the eta-occurrence guard (a random effect reused across parameters breaks
#' the covariate/theta direction reuse) and the structural-theta guard (a structural
#' parameter appearing in more than one mu-expression breaks the eta-less covariate
#' reuse -- `df/dtheta` would then gain a path `df/db` lacks).  Mu-referenced names
#' take their count from `.muRefUse()`; only the others are counted here.  Returns a
#' named integer vector; `2L` (">1") when `lstExpr` is unavailable.
#' @noRd
.foceiNameOccurrence <- function(ui, .names) {
  .names <- as.character(.names)
  .u <- .muRefUse(ui)
  .known <- as.integer(c(.u$pairs$thetaUses, .u$pairs$etaUses, .u$cov$coefUses))
  names(.known) <- c(as.character(.u$pairs$theta), as.character(.u$pairs$eta), as.character(.u$cov$covariateParameter))
  .out <- stats::setNames(.known[match(.names, names(.known))], .names)
  .miss <- is.na(.out)
  if (any(.miss)) {
    .out[.miss] <- .foceiNameCount(tryCatch(ui$lstExpr, error = function(e) NULL), .names[.miss])
  }
  .out
}
#' Literal occurrence count of each diagonal eta across the model RHS.
#'
#' The sensitivity direction-reuse identities -- a mu-ref theta reusing its eta's
#' direction (`df/dtheta = df/deta`) and a mu-ref covariate coefficient scaling it
#' (`df/db = cov*df/deta`) -- are exact only when the eta enters the model through a
#' single additive position.  An eta shared across parameters (e.g. `eta.cl` in both
#' `cl` and `v`) makes `df/dtheta` (one parameter) differ from `df/deta` (all of
#' them), so the reuse would be wrong.  rxode2's mu-reference frames still map such an
#' eta, so its multiplicity is counted here.  Named by the diagonal-eta names in
#' `neta1` order; `2L` (conservative ">1") when `lstExpr` is unavailable.
#' @noRd
.foceiEtaOccurrence <- function(ui) {
  .idf <- ui$iniDf
  .etaRows <- .idf[!is.na(.idf$neta1) & .idf$neta1 == .idf$neta2, , drop = FALSE]
  .etaRows <- .etaRows[order(.etaRows$neta1), , drop = FALSE]
  .foceiNameOccurrence(ui, as.character(.etaRows$name))
}
#' Thetas used more than once in the model: a mu-ref theta that also moves another
#' line has `df/dtheta != df/deta`, so it cannot reuse its eta's direction.
#' @noRd
.foceiSharedThetas <- function(ui) {
  .idf <- ui$iniDf
  .o <- .foceiNameOccurrence(ui, as.character(.idf$name[!is.na(.idf$ntheta)]))
  names(.o)[.o > 1L]
}

#' Scope-relevant structural thetas + sensitivity direction map: one direction per
#' eta (ETA_i_) plus one per non-mu-ref structural theta (THETA_j_); a mu-ref theta
#' reuses its eta's direction (so a fully mu-ref model has ndir == neta).  Sigma and
#' IOV SD thetas (`sgName`/`iovVars`) are not structural.  `sharedEta` is a logical
#' flag per diagonal eta (in `neta1` order) marking an eta reused across parameters,
#' for which the theta reuse is invalid; `sharedTheta` names thetas used more than once,
#' likewise denied the reuse.  `rOnly` (`THETA_n_` names, [.foceiMuRefROnly()]) are
#' mu-ref thetas that keep the reuse although they also enter the residual variance; the
#' result lists them (by name) in `rOnly`.  `covScale` ([.foceiMuRefCovScale()]) are covariate
#' coefficients that point at their eta's direction (listed in `covScaled`), the gradient
#' scaling that row per subject.  `NULL` if none remain.
#' @noRd
.foceiAnalyticDirections <- function(
  ini,
  thetaForEta,
  sgName,
  neta,
  iovVars = character(0),
  sharedEta = logical(0),
  sharedTheta = character(0),
  rOnly = character(0),
  covScale = list()
) {
  thRows <- ini[!is.na(ini$ntheta), , drop = FALSE]
  thRows <- thRows[order(thRows$ntheta), , drop = FALSE]
  thStructRows <- thRows[
    !.iniIsFixed(ini, thRows$name) & !(thRows$name %in% sgName) & !(thRows$name %in% iovVars),
    ,
    drop = FALSE
  ]
  thStruct <- thStructRows$name
  nth <- length(thStruct)
  if (nth == 0L) {
    return(.foceiAnalyticFallback("no estimated structural parameter"))
  }
  etaDirs <- paste0("ETA_", seq_len(neta), "_")
  dirTh <- integer(nth)
  nonMuTheta <- character(0)
  .rOnly <- character(0)
  .cs <- character(0)
  for (p in seq_len(nth)) {
    .mt <- which(thetaForEta == thStruct[p]) # eta(s) this theta mu-references
    k <- if (length(.mt) == 1L) .mt else NA_integer_
    .thN <- paste0("THETA_", thStructRows$ntheta[p], "_")
    # a covariate coefficient in closed form: the eta's row, scaled per subject (covScale)
    if (is.na(k) && .thN %in% names(covScale)) {
      dirTh[p] <- match(covScale[[.thN]]$etaDir, etaDirs)
      .cs <- c(.cs, thStruct[p])
      next
    }
    # A mu-ref theta reuses its eta's state-sensitivity direction for free (df/dtheta = df/deta,
    # since theta and eta enter the mu identically) -- but ONLY when the eta enters the model in a
    # single additive position.  A shared eta (e.g. eta.cl in both cl and v) makes df/dtheta (this
    # parameter only) differ from df/deta (all parameters the eta appears in), so the reuse is
    # invalid; treat the theta as non-mu and give it its OWN true-sensitivity direction (the eta
    # keeps its own, correct, direction).  Stays analytic -- just one extra direction for that
    # theta, only in the rare shared-eta case.  A theta that is the mu-reference of MORE THAN ONE
    # eta (e.g. one typical value entering two parameters, each with its own eta) is the same
    # situation: k is NA, so it too takes its own direction, where the augmented model
    # differentiates df/dtheta symbolically -- the correct sum over the etas it mu-references.
    # an rOnly theta is used elsewhere only in the residual variance, so it keeps the reuse
    .shared <- (k <= length(sharedEta) && isTRUE(sharedEta[k])) || thStruct[p] %in% sharedTheta
    .reuse <- !is.na(k) && (!.shared || .thN %in% rOnly)
    if (.reuse && .thN %in% rOnly) {
      .rOnly <- c(.rOnly, thStruct[p])
    }
    if (.reuse) {
      dirTh[p] <- k # reuse eta k's direction (free)
    } else {
      nonMuTheta <- c(nonMuTheta, .thN)
      dirTh[p] <- neta + length(nonMuTheta) # its own true-sensitivity direction
    }
  }
  dirs <- c(etaDirs, nonMuTheta)
  # Estimated boxCox/yeoJohnson lambda is an error parameter that (unlike an ordinary
  # sigma with df/dsigma=0) has a NONZERO prediction sensitivity df'/dlambda=rxTBSdL(f,
  # lambda), so it enters as its OWN theta-like direction (appended to the theta block):
  # the kernels then handle its pred + variance sensitivities exactly like a theta, and
  # the DV-transform residual chain (dy'/dlambda) + the -2 log|J| Jacobian are applied on
  # top (in the driver / kernel).  Fixed lambda is filtered out here (static transform).
  .lamRows <- ini[
    ini$name %in% sgName & !is.na(ini$err) & ini$err %in% c("boxCox", "yeoJohnson") & !.iniIsFixed(ini, ini$name),
    ,
    drop = FALSE
  ]
  lamNames <- character(0)
  lamDir <- integer(0)
  if (nrow(.lamRows) > 0L) {
    .lamRows <- .lamRows[order(.lamRows$ntheta), , drop = FALSE]
    for (r in seq_len(nrow(.lamRows))) {
      dirs <- c(dirs, paste0("THETA_", .lamRows$ntheta[r], "_"))
      lamNames <- c(lamNames, .lamRows$name[r])
      lamDir <- c(lamDir, length(dirs))
    }
    thStruct <- c(thStruct, lamNames)
    dirTh <- c(dirTh, lamDir)
    nth <- nth + length(lamNames)
  }
  lamIdx <- if (length(lamNames)) seq(nth - length(lamNames) + 1L, nth) else integer(0) # 1-based theta-block positions
  # (f,R) covariance: fold the residual-error parameters (sigmas) into the DIRECTION set.
  # The NONMEM sigma (the unit N(0,1) residual variate) is FIXED to 1, so the estimated
  # error parameters enter ONLY through the weight/variance rx_r_ and NOT through the
  # prediction -- i.e. a sigma direction has df/dsigma=0 (a=A=Ath=0) and only carries the
  # variance sensitivities dR/dsigma (aR/AR/AthR).  Treating each sigma as its own direction
  # therefore lets the SAME 1st/2nd-order solve + Shi-FD 3rd-order machinery supply every
  # sigma derivative (including the 3rd-order mixed sigma-direction terms the determinant
  # block needs) with no special-casing.  NOTE: if the FOCEI methods are ever generalized so
  # the residual sigma itself is estimated (not fixed to 1), that estimated sigma would enter
  # the variance multiplicatively (R -> R*sigma^2) and would need its own chain here.
  .sgRows <- thRows[thRows$name %in% sgName & !(thRows$name %in% lamNames), , drop = FALSE]
  dirSg <- if (nrow(.sgRows) > 0L) seq_len(nrow(.sgRows)) + length(dirs) else integer(0)
  dirsCov <- c(dirs, if (nrow(.sgRows) > 0L) paste0("THETA_", .sgRows$ntheta, "_") else character(0))
  list(
    thStruct = thStruct,
    thStructRows = thStructRows,
    dirs = dirs,
    dirTh = dirTh,
    ndir = length(dirs),
    nth = nth,
    dirsCov = dirsCov,
    ndirCov = length(dirsCov),
    sgName = .sgRows$name,
    lamNames = lamNames,
    lamDir = lamDir,
    lamIdx = lamIdx,
    rOnly = .rOnly,
    covScaled = .cs,
    dirP = c(dirTh, dirSg)
  ) # every non-Omega param -> a direction
}

#' Factors that bring the stacked sensitivities of occasion (IOV) etas to the variance-w^2 basis
#'
#' The occasion etas are solved with unit variance and w = |v| in the predictor; the information is formed for
#' xi = w * eta, so every derivative with respect to such a direction is divided by w.
#' @param iovDirScale factor per estimated-effect direction (1/w on the occasion etas, else 1)
#' @param ndirCov number of directions, residual ones (factor 1) included
#' @param neta number of etas
#' @param nobs number of stacked observations
#' @return factors for the first derivatives (`a`), the second (`A`) and the third (`Ath`)
#' @noRd
.foceiIovScales <- function(iovDirScale, ndirCov, neta, nobs) {
  .s <- c(iovDirScale, rep(1, ndirCov - length(iovDirScale)))
  .s2 <- as.vector(outer(.s, .s))
  list(
    a = rep(.s, each = nobs),
    A = rep(.s2, each = nobs),
    Ath = rep(as.vector(outer(.s[seq_len(neta)], .s2)), each = nobs)
  )
}

#' Sum the per-subject general (f,R) observed-information R over subjects (FOCEI).
#' Builds the augmented model over the covariance direction set (etas + non-mu thetas +
#' SIGMA thetas), Shi-FDs the 3rd-order tensors (Ath + AthR), and assembles via
#' the C++ kernels (`foceiRAllFR_`, `foceiRAllFoceFR_`).  Handles any variance
#' structure; `NULL` on failure.
#' @noRd
.foceiAnalyticAssembleRFR <- function(
  ui,
  th,
  ebes,
  ids,
  data,
  Om,
  ef,
  neta,
  ndirP,
  dirP,
  omd,
  dirsCov,
  ndirCov,
  startedEnv = NULL,
  solveTol = 1e-10,
  interaction = 1L,
  foceType = 0L,
  lamDir = integer(0),
  iovDirScale = NULL,
  etaScale = NULL
) {
  # Route A (default ON; set FOCEI_NO_RSIG=1 to opt out): build the gradient's `dirs` model
  # (drop the sigma directions) so the (f,R) cov SHARES the gradient's already-compiled model
  # -- one augmented-model compile instead of two, and the sigma directions' wasted (all-zero)
  # state-sensitivity columns vanish.  The sigma tensor slots (aR/AR/AthR) are rebuilt from the
  # model's own rsig outputs in SolveAllFD3 (.foceiAnalyticExpandSigma), which expands the solved
  # E back to ndirCov -- numerically identical to carrying explicit sigma directions.
  .rsigA <- !nzchar(Sys.getenv("FOCEI_NO_RSIG"))
  .erN <- ui$iniDf$ntheta[!is.na(ui$iniDf$err) & !(ui$iniDf$err %in% c("boxCox", "yeoJohnson"))]
  .erN <- setdiff(.erN, .foceiResidReadThetas(ui))
  .sigDirs <- if (.rsigA) intersect(dirsCov, paste0("THETA_", .erN, "_")) else character(0)
  .dirsF <- dirsCov[!(dirsCov %in% .sigDirs)]
  # Flag BEFORE building the augmented model: .foceiAnalyticAugModelDirs loads a new
  # compiled model, which calls rxSolveFree() on the fit's global solve.  If the build
  # then declines (is.null(am)/ndir mismatch/no rx_r_), the C++ hook must still restore the
  # freed solve before the FD fallback -- otherwise the FD sandwich solves against freed memory.
  if (!is.null(startedEnv)) {
    assign(".analyticStarted", TRUE, startedEnv)
  }
  am <- .foceiAnalyticAugModelDirs(ui, if (.rsigA) .dirsF else dirsCov, llik = FALSE)
  # Which rsig columns correspond to the directions Route A dropped?  am$sigTh is the
  # model's sigma-theta list (sorted) and fixes the rx_rsig_ column order; .sigDirs is
  # what we removed.  Any dropped direction the model does not emit rsig for is an
  # inconsistency, not something to paper over -- decline instead of mis-shaping E.
  .sigSel <- NULL
  if (!is.null(am) && length(.sigDirs) > 0L) {
    .sigN <- suppressWarnings(as.integer(sub("^THETA_(\\d+)_$", "\\1", .sigDirs)))
    .sigSel <- match(.sigN, am$sigTh)
    if (anyNA(.sigSel)) {
      return(.foceiAnalyticFallback("a sigma direction the model omits from rsig"))
    }
  }
  if (is.null(am)) {
    return(.foceiAnalyticFallback("an augmented model that would not build", scope = FALSE))
  }
  if (am$ndir != (ndirCov - length(.sigDirs))) {
    return(.foceiAnalyticFallback(
      paste0("an augmented-model direction mismatch (", am$ndir, "/", ndirCov - length(.sigDirs), ")"),
      scope = FALSE
    ))
  }
  if (!isTRUE(am$hasRvar)) {
    return(.foceiAnalyticFallback("an augmented model without rx_r_", scope = FALSE))
  }
  np <- ndirP + omd$nom
  Oi <- solve(Om)
  etav <- paste0("ETA_", seq_len(neta), "_")
  # FOCE (interaction=0).  Like FOCEI, the covariance is formed at the FIT's EBEs: they are
  # part of its solution (fit$objf was evaluated at them), and re-optimizing them here would
  # give the curvature of an idealized objective the reported fit does not sit on.
  .foce <- identical(as.integer(interaction), 0L)
  .fp <- identical(as.integer(foceType), 1L) # foce+ keeps the live conditional R
  .idCode <- if (is.factor(ids)) as.integer(ids) else match(ids, sort(unique(ids)))
  # each subject's records and observations, in `ids` order
  .subj <- .nmSubjectObs(data, .idCode)
  if (any(vapply(.subj, is.null, logical(1L)))) {
    return(.foceiAnalyticFallback("a subject with no observations"))
  }
  .obsT <- lapply(.subj, `[[`, "times")
  R <- matrix(0, np, np)
  # occasion (IOV) etas are brought to their variance basis below, and solved per subject as in the symbolic assembly
  .rescale <- any(iovDirScale != 1)
  if (.foce) {
    # FOCE cov: the per-subject eta=0 population solve + 3rd-order Shi FD3 stay in R
    # (inherently per-subject), then ONE OpenMP C++ call (foceiRAllFoceFR_) sums the
    # observed information over subjects.  The frozen-R0 sensitivities are resolved per subject
    # (nonmem: aRe/ARe=0, aRc/ARc/R0 from E0; foce+: all from the eta-hat solve E).
    nsub <- length(ids)
    Elist <- vector("list", nsub)
    E0list <- vector("list", nsub)
    eta0list <- vector("list", nsub)
    nobsAll <- integer(nsub)
    # BATCHED (f,R) FOCE/foce+ solves: the eta=0 population solve (nonmem frozen R0) is batched,
    # then ONE batched SolveAllFD3 delivers f/a/A/Ath AND R/aR/AR for all subjects
    # (withR=FALSE: FOCE reads R/aR/AR from the base solve + Ath, but never AthR).
    # foce+ (foceType=1) keeps the live R (no eta=0 solve).  Per-subject Shi fallback.
    E0all <- if (.fp) {
      NULL
    } else if (.rescale) {
      lapply(seq_len(nsub), function(i) {
        .foceiAnalyticSolveFA(am, c(th, setNames(numeric(neta), etav)), .subj[[i]]$ev, .subj[[i]]$times, solveTol)
      })
    } else {
      .foceiAnalyticSolveAll(am, th, matrix(0, nsub, neta), .idCode, data, .obsT, solveTol, labels = ids)
    }
    if (!.fp && (is.null(E0all) || any(vapply(E0all, is.null, logical(1L))))) {
      return(.foceiAnalyticFallback("a failed eta=0 population solve", scope = FALSE))
    }
    # Route A: rebuild the frozen-R0 sigma slots (aR/AR) from rsig, as the FD3 routes
    # rebuild E's
    .ns0 <- if (.fp) 0L else .foceiAnalyticRouteA(E0all[[1L]], .sigSel)
    if (.ns0 > 0L) {
      E0all <- lapply(E0all, function(.E0) .foceiAnalyticExpandSigma(.E0, neta, NULL, NULL, .sigSel))
    }
    eta0Mat <- ebes # the fit's own EBEs -- see .foce above
    .batch <- !.rescale && !nzchar(Sys.getenv("FOCEI_NO_FD3_BATCH"))
    .EsAll <- if (.batch) {
      .foceiAnalyticSolveAllFD3(
        am,
        th,
        eta0Mat,
        .idCode,
        data,
        .obsT,
        tol = solveTol,
        withR = FALSE,
        sigSel = .sigSel,
        labels = ids
      )
    } else {
      NULL
    }
    if (.batch && is.null(.EsAll)) {
      .batch <- FALSE
      .foceiAnalyticNote(NULL)
    }
    for (i in seq_len(nsub)) {
      s <- .subj[[i]]
      eta0 <- eta0Mat[i, ]
      E0 <- if (.fp) NULL else E0all[[i]]
      E <- if (.batch) {
        .EsAll[[i]]
      } else {
        .foceiAnalyticSolveSubjectFD3(
          am,
          c(th, setNames(eta0, etav)),
          s$ev,
          s$times,
          tol = solveTol,
          withR = FALSE,
          sigSel = .sigSel,
          label = ids[i]
        )
      }
      if (is.null(E)) {
        return(.foceiAnalyticFallback(paste0("subject ", ids[i], ": a failed sensitivity solve"), scope = FALSE))
      }
      if (isTRUE(ef$canVanish)) {
        .fa <- abs(E$f)
        if (any(!is.finite(.fa)) || min(.fa) < 1e-6 * max(.fa)) {
          return(.foceiAnalyticFallback("proportional error near a zero prediction"))
        }
      }
      E$y <- .foceiAnalyticTbsY(s$y, E$trans)
      # E0list[i] <- list(E0) keeps a NULL slot (foce+) without shrinking the list.
      Elist[[i]] <- E
      E0list[i] <- list(E0)
      eta0list[[i]] <- eta0
      nobsAll[i] <- length(E$f)
    }
    .fpG <- identical(as.integer(foceType), 1L) || is.null(E0list[[1L]])
    totObs <- sum(nobsAll)
    off <- c(0L, cumsum(nobsAll))
    nd2 <- ndirCov * ndirCov
    aB <- matrix(0, totObs, ndirCov)
    aReB <- matrix(0, totObs, ndirCov)
    aRcB <- matrix(0, totObs, ndirCov)
    AB <- array(0, c(totObs, ndirCov, ndirCov))
    AReB <- array(0, c(totObs, ndirCov, ndirCov))
    ARcB <- array(0, c(totObs, ndirCov, ndirCov))
    AthB <- array(0, c(totObs, neta, nd2))
    fB <- numeric(totObs)
    yB <- numeric(totObs)
    R0B <- numeric(totObs)
    ehatB <- matrix(0, nsub, neta)
    dvSensB <- if (length(lamDir)) matrix(0, totObs, ndirCov) else matrix(0, totObs, 0L)
    dvSens2B <- dvSensB
    .hasCens <- (!is.null(data$CENS) && any(data$CENS != 0, na.rm = TRUE)) ||
      (!is.null(data$LIMIT) && any(is.finite(data$LIMIT)))
    censB <- if (.hasCens) integer(totObs) else integer(0)
    limB <- if (.hasCens) rep(NA_real_, totObs) else numeric(0)
    for (i in seq_len(nsub)) {
      E <- Elist[[i]]
      E0 <- E0list[[i]]
      no <- nobsAll[i]
      rows <- (off[i] + 1L):off[i + 1L]
      aB[rows, ] <- E$a
      AB[rows, , ] <- E$A
      AthB[rows, , ] <- array(E$Ath, c(no, neta, nd2))
      fB[rows] <- E$f
      yB[rows] <- E$y
      if (.fpG) {
        R0B[rows] <- E$R
        aReB[rows, ] <- E$aR
        aRcB[rows, ] <- E$aR
        AReB[rows, , ] <- E$AR
        ARcB[rows, , ] <- E$AR
      } else {
        R0B[rows] <- E0$R
        aRcB[rows, ] <- E0$aR
        ARcB[rows, , ] <- E0$AR
      } # aReB/AReB stay 0 (frozen)
      if (length(lamDir) || .hasCens) {
        s <- .subj[[i]]
        if (length(lamDir)) {
          # DV-transform chain (estimated lambdas, each on its own endpoint's rows)
          .dvl <- .foceiAnalyticDvSensLambdaCols(s$y, E$trans, length(lamDir))
          dvSensB[rows, lamDir] <- .dvl$d1
          dvSens2B[rows, lamDir] <- .dvl$d2
        }
        if (.hasCens) {
          censB[rows] <- s$cens
          limB[rows] <- .foceiAnalyticTbsY(s$limit, E$trans)
        }
      }
      ehatB[i, ] <- eta0list[[i]]
    }
    if (.rescale) {
      .sc <- .foceiIovScales(iovDirScale, ndirCov, neta, totObs)
      aB <- aB * .sc$a
      aReB <- aReB * .sc$a
      aRcB <- aRcB * .sc$a
      AB <- AB * .sc$A
      AReB <- AReB * .sc$A
      ARcB <- ARcB * .sc$A
      AthB <- AthB * .sc$Ath
      ehatB <- ehatB * rep(etaScale, each = nsub)
    }
    nom <- omd$nom
    dOiC <- array(0, c(neta, neta, max(nom, 1L)))
    if (nom > 0L) {
      for (k in seq_len(nom)) {
        dOiC[,, k] <- omd$dOi[[k]]
      }
    }
    d2OiC <- array(0, c(neta, neta, max(nom * nom, 1L)))
    if (nom > 0L) {
      for (aa in seq_len(nom)) {
        for (bb in seq_len(nom)) {
          d2OiC[,, (aa - 1L) * nom + bb] <- omd$d2Oi[[aa]][[bb]]
        }
      }
    }
    d2LD <- if (nom > 0L) omd$d2LD else matrix(0, 1, 1)
    ncores <- tryCatch(as.integer(rxode2::getRxThreads()), error = function(e) 1L)
    if (length(ncores) != 1L || is.na(ncores) || ncores < 1L) {
      ncores <- 1L
    }
    R <- tryCatch(
      foceiRAllFoceFR_(
        aB,
        AB,
        AthB,
        aReB,
        aRcB,
        AReB,
        ARcB,
        dvSensB,
        dvSens2B,
        as.integer(censB),
        as.numeric(limB),
        fB,
        yB,
        R0B,
        ehatB,
        as.integer(off),
        Oi,
        dOiC,
        d2OiC,
        d2LD,
        neta,
        ndirCov,
        ndirP,
        nom,
        as.integer(dirP),
        ncores
      ),
      error = function(e) .foceiAnalyticNote(conditionMessage(e))
    )
    if (is.null(R)) {
      return(.foceiAnalyticFallback("a failed observed-information kernel", scope = FALSE))
    }
    if (!all(is.finite(R))) {
      return(.foceiAnalyticFallback("a non-finite observed information", scope = FALSE))
    }
    return(R)
  }
  # FOCEI: per-subject FD3 (3rd-order Shi) solves collected in R, then ONE OpenMP C++ call
  # (foceiRAllFR_) sums the observed information over subjects -- no per-subject R<->C++ round-trip.
  nsub <- length(ids)
  Elist <- vector("list", nsub)
  nobsAll <- integer(nsub)
  # BATCHED (f,R) FOCEI solves: ONE SolveAllFD3 gives f/a/A/Ath AND R/aR/AR/AthR for all subjects
  # (withR=TRUE), instead of the per-subject Shi.  Per-subject Shi is the fallback.
  .batch <- !.rescale && !nzchar(Sys.getenv("FOCEI_NO_FD3_BATCH"))
  .EsAll <- if (.batch) {
    .foceiAnalyticSolveAllFD3(
      am,
      th,
      ebes,
      .idCode,
      data,
      .obsT,
      tol = solveTol,
      withR = TRUE,
      sigSel = .sigSel,
      labels = ids
    )
  } else {
    NULL
  }
  if (.batch && is.null(.EsAll)) {
    .batch <- FALSE
    .foceiAnalyticNote(NULL)
  }
  for (i in seq_len(nsub)) {
    s <- .subj[[i]]
    E <- if (.batch) {
      .EsAll[[i]]
    } else {
      .foceiAnalyticSolveSubjectFD3(
        am,
        c(th, setNames(ebes[i, ], etav)),
        s$ev,
        s$times,
        tol = solveTol,
        withR = TRUE,
        sigSel = .sigSel,
        label = ids[i]
      )
    }
    if (is.null(E)) {
      return(.foceiAnalyticFallback(paste0("subject ", ids[i], ": a failed sensitivity solve"), scope = FALSE))
    }
    if (isTRUE(ef$canVanish)) {
      .fa <- abs(E$f)
      if (any(!is.finite(.fa)) || min(.fa) < 1e-6 * max(.fa)) {
        return(.foceiAnalyticFallback("proportional error near a zero prediction"))
      }
    }
    E$y <- .foceiAnalyticTbsY(s$y, E$trans)
    Elist[[i]] <- E
    nobsAll[i] <- length(E$f)
  }
  totObs <- sum(nobsAll)
  off <- c(0L, cumsum(nobsAll))
  nd2 <- ndirCov * ndirCov
  aB <- matrix(0, totObs, ndirCov)
  aRB <- matrix(0, totObs, ndirCov)
  AB <- array(0, c(totObs, ndirCov, ndirCov))
  ARB <- array(0, c(totObs, ndirCov, ndirCov))
  AthB <- array(0, c(totObs, neta, nd2))
  AthRB <- array(0, c(totObs, neta, nd2))
  fB <- numeric(totObs)
  yB <- numeric(totObs)
  RB <- numeric(totObs)
  ehatB <- matrix(0, nsub, neta)
  dvSensB <- if (length(lamDir)) matrix(0, totObs, ndirCov) else matrix(0, totObs, 0L)
  dvSens2B <- dvSensB
  # censored (M2/M3/M4): per-obs CENS + transformed LIMIT drive the censored score partials
  # (the determinant stays Gauss-Newton, matching censOption="gauss"); empty when no censoring.
  .hasCens <- (!is.null(data$CENS) && any(data$CENS != 0, na.rm = TRUE)) ||
    (!is.null(data$LIMIT) && any(is.finite(data$LIMIT)))
  censB <- if (.hasCens) integer(totObs) else integer(0)
  limB <- if (.hasCens) rep(NA_real_, totObs) else numeric(0)
  for (i in seq_len(nsub)) {
    E <- Elist[[i]]
    no <- nobsAll[i]
    rows <- (off[i] + 1L):off[i + 1L]
    aB[rows, ] <- E$a
    aRB[rows, ] <- E$aR
    AB[rows, , ] <- E$A
    ARB[rows, , ] <- E$AR
    AthB[rows, , ] <- array(E$Ath, c(no, neta, nd2))
    AthRB[rows, , ] <- array(E$AthR, c(no, neta, nd2))
    fB[rows] <- E$f
    yB[rows] <- E$y
    RB[rows] <- E$R
    ehatB[i, ] <- ebes[i, ]
    if (length(lamDir) || .hasCens) {
      s <- .subj[[i]]
      if (length(lamDir)) {
        # DV-transform chain (estimated lambdas, each on its own endpoint's rows)
        .dvl <- .foceiAnalyticDvSensLambdaCols(s$y, E$trans, length(lamDir))
        dvSensB[rows, lamDir] <- .dvl$d1
        dvSens2B[rows, lamDir] <- .dvl$d2
      }
      if (.hasCens) {
        censB[rows] <- s$cens
        limB[rows] <- .foceiAnalyticTbsY(s$limit, E$trans) # transform the censoring bound like the DV
      }
    }
  }
  if (.rescale) {
    .sc <- .foceiIovScales(iovDirScale, ndirCov, neta, totObs)
    aB <- aB * .sc$a
    aRB <- aRB * .sc$a
    AB <- AB * .sc$A
    ARB <- ARB * .sc$A
    AthB <- AthB * .sc$Ath
    AthRB <- AthRB * .sc$Ath
    ehatB <- ehatB * rep(etaScale, each = nsub)
  }
  nom <- omd$nom
  dOiC <- array(0, c(neta, neta, max(nom, 1L)))
  if (nom > 0L) {
    for (k in seq_len(nom)) {
      dOiC[,, k] <- omd$dOi[[k]]
    }
  }
  d2OiC <- array(0, c(neta, neta, max(nom * nom, 1L)))
  if (nom > 0L) {
    for (aa in seq_len(nom)) {
      for (bb in seq_len(nom)) {
        d2OiC[,, (aa - 1L) * nom + bb] <- omd$d2Oi[[aa]][[bb]]
      }
    }
  }
  d2LD <- if (nom > 0L) omd$d2LD else matrix(0, 1, 1)
  ncores <- tryCatch(as.integer(rxode2::getRxThreads()), error = function(e) 1L)
  if (length(ncores) != 1L || is.na(ncores) || ncores < 1L) {
    ncores <- 1L
  }
  R <- tryCatch(
    foceiRAllFR_(
      aB,
      AB,
      AthB,
      aRB,
      ARB,
      AthRB,
      dvSensB,
      dvSens2B,
      as.integer(censB),
      as.numeric(limB),
      fB,
      yB,
      RB,
      ehatB,
      as.integer(off),
      Oi,
      dOiC,
      d2OiC,
      d2LD,
      neta,
      ndirCov,
      ndirP,
      nom,
      as.integer(dirP),
      ncores
    ),
    error = function(e) .foceiAnalyticNote(conditionMessage(e))
  )
  if (is.null(R)) {
    return(.foceiAnalyticFallback("a failed observed-information kernel", scope = FALSE))
  }
  if (!all(is.finite(R))) {
    return(.foceiAnalyticFallback("a non-finite observed information", scope = FALSE))
  }
  R
}

#' Sum the per-subject analytic observed-information R (theta+sigma+Omega) over
#' subjects; `NULL` on any build/solve/non-finite failure.  `startedEnv` (when
#' given) is flagged `.analyticStarted` before the first solve so the C++ hook
#' skips its FD fallback rather than run it on the replaced global solve.
#' @noRd
.foceiAnalyticAssembleR <- function(
  ui,
  th,
  ebes,
  ids,
  data,
  Om,
  ef,
  neta,
  nth,
  nsg,
  omd,
  dirs,
  dirTh,
  ndir,
  startedEnv = NULL,
  solveTol = 1e-10,
  iovDirScale = NULL,
  etaScale = NULL,
  interaction = 1L,
  foceType = 0L
) {
  # Flag BEFORE building the augmented model: .foceiAnalyticAugModelDirs loads a new
  # compiled model, which calls rxSolveFree() on the fit's global solve.  If the build
  # then declines (is.null(am)/ndir mismatch), the C++ hook must still restore the freed
  # solve before the FD fallback -- otherwise the FD sandwich solves against freed memory.
  if (!is.null(startedEnv)) {
    assign(".analyticStarted", TRUE, startedEnv)
  }
  am <- .foceiAnalyticAugModelDirs(ui, dirs, llik = FALSE)
  if (is.null(am)) {
    return(.foceiAnalyticFallback("an augmented model that would not build", scope = FALSE))
  }
  if (am$ndir != ndir) {
    return(.foceiAnalyticFallback(
      paste0("an augmented-model direction mismatch (", am$ndir, "/", ndir, ")"),
      scope = FALSE
    ))
  }
  # AGQ (nAGQ>1) swaps the objective's data half for -log(sum_k a_k); NULL keeps the
  # FOCEI/Laplace path byte-for-byte.
  .nAGQ <- as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L))
  .ag <- if (.nAGQ > 1L) {
    .agqRuleGrid(
      neta,
      list(
        nAGQ = .nAGQ,
        agqRule = rxode2::rxGetControl(ui, "agqRule", "hermite"),
        agqNsd = rxode2::rxGetControl(ui, "agqNsd", 3),
        agqGrid = rxode2::rxGetControl(ui, "agqGrid", c(3, 2, 0.6, 0.9))
      ),
      warnNodes = Inf
    )
  } else {
    NULL
  }
  np <- nth + nsg + omd$nom
  etav <- paste0("ETA_", seq_len(neta), "_")
  # FOCE (interaction=0); the covariance uses the fit's own EBEs -- see .foceiAnalyticAssembleRFR
  .foce <- identical(as.integer(interaction), 0L)
  # IOV reparameterization to xi = w * eta (unit occasion eta -> variance w^2): the
  # augmented model is solved at the ACTUAL (Param A) EBEs, then the occasion-eta
  # sensitivities are rescaled by 1/w (iovDirScale) and their EBEs by w (etaScale)
  # so the Omega-variance branch sees a genuine variance-w^2 random effect.
  rescale <- !is.null(iovDirScale) && any(iovDirScale != 1)
  R <- matrix(0, np, np)
  Oi <- solve(Om) # constant across subjects (invert once)
  # `data` (dataSav) keys on the etTrans integer code (1..N); `ids` (etaObf$ID /
  # fit$eta$ID) is a factor whose LABELS are the original dataset IDs.  Key BOTH on
  # the integer code so non-1..N IDs (e.g. 101,102,..) and permutations join right.
  .idCode <- if (is.factor(ids)) as.integer(ids) else match(ids, sort(unique(ids)))
  # each subject's records and observations, in `ids` order
  .subj <- .nmSubjectObs(data, .idCode)
  if (any(vapply(.subj, is.null, logical(1L)))) {
    return(.foceiAnalyticFallback("a subject with no observations"))
  }
  .obsT <- lapply(.subj, `[[`, "times")
  # Batch the 3rd-order solve across ALL subjects (FOCEI *and* FOCE, no IOV rescale) so both take
  # the IDENTICAL method and both get the speedup (1 + 2*neta population solves vs the per-subject
  # Shi's O(nsub*neta)).  CORRECTED FOCE freezes R0 at the eta=0 population solve (batched);
  # foce+ keeps the live R (no eta=0 solve).  Per-subject Shi is the fallback.
  .needF0 <- .foce && identical(as.integer(foceType), 0L) && isTRUE(ef$dependsF0)
  E0List <- vector("list", length(ids))
  if (.needF0) {
    # eta=0 population solve (frozen R0), batched
    E0List <- .foceiAnalyticSolveAll(
      am,
      th,
      matrix(0, length(ids), neta),
      .idCode,
      data,
      .obsT,
      solveTol,
      labels = ids
    )
    if (is.null(E0List)) {
      return(.foceiAnalyticFallback("a failed eta=0 population solve", scope = FALSE))
    }
  }
  eta0Mat <- ebes # the fit's own EBEs -- see .foce above
  .batch <- !rescale && !nzchar(Sys.getenv("FOCEI_NO_FD3_BATCH"))
  .EsAll <- NULL
  if (.batch) {
    .EsAll <- .foceiAnalyticSolveAllFD3(
      am,
      th,
      eta0Mat,
      .idCode,
      data,
      .obsT,
      tol = solveTol,
      withR = FALSE,
      labels = ids
    )
    if (is.null(.EsAll)) {
      # batched solve failed -> per-subject fallback, whose own failure is what to report
      .batch <- FALSE
      .foceiAnalyticNote(NULL)
    }
  }
  for (i in seq_along(ids)) {
    s <- .subj[[i]]
    eta0 <- eta0Mat[i, ]
    E0 <- E0List[[i]]
    E <- if (.batch) {
      .EsAll[[i]]
    } else {
      .foceiAnalyticSolveSubjectFD3(am, c(th, setNames(eta0, etav)), s$ev, s$times, tol = solveTol, label = ids[i])
    }
    if (is.null(E)) {
      return(.foceiAnalyticFallback(paste0("subject ", ids[i], ": a failed sensitivity solve"), scope = FALSE))
    }
    # near-zero-prediction guard for a vanishing residual variance (pure proportional
    # R = sp^2 f^2 -> 0): the 1/R observed-information terms blow up, so drop to FD.
    if (isTRUE(ef$canVanish)) {
      .fa <- abs(E$f)
      if (any(!is.finite(.fa)) || min(.fa) < 1e-6 * max(.fa)) {
        return(.foceiAnalyticFallback("proportional error near a zero prediction"))
      }
    }
    # R(f) here cannot express the objective's variance floor (#1132); the (f,R)
    # assembler reads the floored solve, so the caller reroutes there
    if (!is.null(ef$rvar)) {
      .rv <- ef$ev(ef$rvar, if (.needF0) E0$f else E$f, NA_real_)
      if (any(.rv < .foceiRFloor)) {
        return(structure(list(), class = "foceiFlooredR"))
      }
    }
    E$y <- .foceiAnalyticTbsY(s$y, E$trans)
    ehat <- eta0
    if (rescale) {
      E$a <- sweep(E$a, 2, iovDirScale, `*`) # a_B = a_A / w on occasion directions
      for (d1 in seq_len(ndir)) {
        for (d2 in seq_len(ndir)) {
          E$A[, d1, d2] <- E$A[, d1, d2] * iovDirScale[d1] * iovDirScale[d2]
        }
      }
      for (d1 in seq_len(neta)) {
        for (d2 in seq_len(ndir)) {
          for (d3 in seq_len(ndir)) {
            # Ath is [obs,neta,ndir,ndir]
            E$Ath[, d1, d2, d3] <- E$Ath[, d1, d2, d3] * iovDirScale[d1] * iovDirScale[d2] * iovDirScale[d3]
          }
        }
      }
      if (!is.null(E0)) {
        # population sensitivities share the rescaling
        E0$a <- sweep(E0$a, 2, iovDirScale, `*`)
        for (d1 in seq_len(ndir)) {
          for (d2 in seq_len(ndir)) {
            E0$A[, d1, d2] <- E0$A[, d1, d2] * iovDirScale[d1] * iovDirScale[d2]
          }
        }
      }
      ehat <- ehat * etaScale # xi_hat = w * eta_hat on occasion etas
    }
    # AGQ: the quadrature nodes are placed per subject (from that subject's Ht), so they are
    # solved inside the subject assembly via this callback.  Order 2 (`SolveFA`) is enough --
    # the nodes need a/A but never the 3rd-order Ath, which is an eta-hat-only quantity.
    .nodeState <- new.env(parent = emptyenv())
    .nodeState$floored <- FALSE
    .sn <- if (is.null(.ag)) {
      NULL
    } else {
      function(etak) {
        .Ek <- .foceiAnalyticSolveFA(am, c(th, setNames(etak, etav)), s$ev, s$times, tol = solveTol)
        # a node can floor R while eta-hat does not; stop and report it like eta-hat
        if (!is.null(.Ek) && !is.null(ef$rvar) && any(ef$ev(ef$rvar, .Ek$f, NA_real_) < .foceiRFloor)) {
          .nodeState$floored <- TRUE
          return(NULL)
        }
        .Ek
      }
    }
    Ri <- tryCatch(
      .foceiAnalyticSubjectR(
        E,
        ehat,
        Om,
        ef,
        neta,
        nth,
        nsg,
        ef$sgVar,
        omd,
        ndir = ndir,
        dirTh = dirTh,
        Oi = Oi,
        interaction = interaction,
        E0 = E0,
        foceType = foceType,
        qx = .ag$x,
        qw = .ag$w,
        solveNode = .sn
      ),
      error = function(e) .foceiAnalyticNote(conditionMessage(e))
    )
    if (.nodeState$floored) {
      return(structure(list(), class = "foceiFlooredR"))
    }
    if (is.null(Ri)) {
      return(.foceiAnalyticFallback(
        paste0("subject ", ids[i], ": an observed information that would not assemble"),
        scope = FALSE
      ))
    }
    if (!all(is.finite(Ri))) {
      return(.foceiAnalyticFallback(paste0("subject ", ids[i], ": a non-finite observed information"), scope = FALSE))
    }
    R <- R + Ri
  }
  R
}

#' C++ `foceiCalcR` hook for covType="analytic": from the live focei env `e`,
#' assemble the full theta+sigma+Omega observed-information R, stash the natural
#' cov (installed by [.foceiInstallAnalyticCov]), and return the theta `R.0` for
#' the native SE path -- or `NULL` to fall back to the FD Hessian.  A decline
#' leaves its reason in `e$covTried` and `e$.analyticReason` (in full), and in
#' `e$.analyticReasonShort` and `e$.analyticWarnNoFallback` (the step alone, for the
#' line and the warning the C++ hook gives).
#' @noRd
.foceiCalcRanalytic <- function(e) {
  .foceiAnalyticWhyReset()
  .rm <- c(".analyticReason", ".analyticReasonShort", ".analyticWarnNoFallback", ".analyticRfull", ".analyticRepair")
  rm(list = .rm[vapply(.rm, exists, logical(1), envir = e, inherits = FALSE)], envir = e)
  .R0 <- .foceiCalcRanalyticAssemble(e)
  if (is.null(.R0)) {
    .why <- .foceiAnalyticWhy$reason
    .short <- .foceiAnalyticWhy$short
    if (is.null(.why)) {
      # a bug, but the finite-difference fallback still runs
      .why <- .short <- .foceiAnalyticNoReason
    }
    assign(".analyticReason", .why, envir = e)
    assign(".analyticReasonShort", .foceiAnalyticClip(.short), envir = e)
    assign(
      ".analyticWarnNoFallback",
      .covNotUsableMsg("analytic", .short, "no fallback"),
      envir = e
    )
    assign("covTried", data.frame(method = "analytic", outcome = .why), envir = e)
  }
  .R0
}

#' The assembly behind [.foceiCalcRanalytic]
#' @noRd
.foceiCalcRanalyticAssemble <- function(e) {
  tryCatch(
    {
      ui <- get("ui", e)
      # covType="analytic" opt-in; anything else keeps the finite-difference Hessian
      if (!identical(rxode2::rxGetControl(ui, "covType", "fd"), "analytic")) {
        return(NULL)
      }
      if (!.hasRxSens()) {
        return(.foceiAnalyticFallback("an rxode2 without symbolic sensitivities"))
      }
      # its pooled solve integrates the registered outer model, an adjoint expansion in an
      # adjointGrad fit, with a different column layout
      if (!is.null(tryCatch(e$model$outerMeta[["adj"]], error = function(err) NULL))) {
        return(.foceiAnalyticFallback("the adjoint gradient"))
      }
      # bounded thetas are estimated on a transformed scale and the pre-final Jacobian
      # hook corrects env$cov to the natural scale; an analytic install would overwrite
      # that with the internal-scale cov -> bow out to the (Jacobian-correct) FD path.
      if (!is.null(ui$boundedTransforms) && length(ui$boundedTransforms) > 0L) {
        return(.foceiAnalyticFallback("a bounded parameter transform"))
      }
      # dose-history functions (tad/podo/tafd/tlast/tfirst/dosenum) are functions of
      # time and the dose record only -- they carry no eta/theta dependence, so rxode2
      # differentiates them to zero (.rxToSEDualVarFunction) and they no longer force
      # the finite-difference fallback.
      # scope: conditional methods only (FOCEI and both FOCE variance modes) with a
      # single Gaussian endpoint; FO/FOI and anything else -> FD.
      if (isTRUE(as.logical(rxode2::rxGetControl(ui, "fo", FALSE)))) {
        return(.foceiAnalyticFallback("the FO/FOI method"))
      }
      # linCmt() has no symbolic state sensitivities for the augmented model
      if (.foceiUsesLinCmt(ui)) {
        return(.foceiAnalyticFallback("a linCmt() model"))
      }
      if (.foceiUsesLagVar(ui)) {
        return(.foceiAnalyticFallback("lag() of a calculated variable"))
      }
      if (.foceiUsesAr(ui)) {
        return(.foceiAnalyticFallback("an ar() residual"))
      }
      if (.foceiCholSECovActive(ui)) {
        return(.foceiAnalyticFallback(.foceiCholSECovReason))
      }
      if (.likPenaltyInfo()[["n"]] > 0L) {
        return(.foceiAnalyticFallback(.foceiLikPenaltyReason))
      }
      interaction <- as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) # 1 FOCEI / 0 FOCE
      # foceType picks the FOCE variance mode (0 "nonmem" frozen R0, 1 "foce+" live R);
      # it only matters when interaction=0 (FOCEI always uses the live conditional R).
      foceType <- if (interaction == 0L) as.integer(rxode2::rxGetControl(ui, "foceType", 0L)) else 0L
      # AGQ is supported for FOCEI (interaction=1) only -- the node terms are derived on the
      # FOCEI conditional R.  This gate is load-bearing: .foceiAnalyticSubjectR routes
      # interaction=0 to the FOCE assembler, which takes no qx/qw and would silently return the
      # nAGQ=1 FOCE covariance for an AGQ fit.  Matches the analytic gradient, which declines
      # the same combination.
      if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L && interaction != 1L) {
        return(.foceiAnalyticFallback("adaptive Gaussian quadrature (nAGQ > 1) without interaction"))
      }
      ef <- .foceiAnalyticErrFull(ui)
      if (is.null(ef)) {
        return(.foceiAnalyticFallback("a residual error model the analytic covariance cannot read", keep = TRUE))
      }
      # Estimated boxCox/yeoJohnson lambda: both the FOCEI and FOCE (nonmem / foce+)
      # observed-information cov carry the DV-transform 2nd-order chain (dy'/dlambda residual
      # split in the rho DATA terms + d2y'/dlambda2 in the lambda-lambda block).
      # Both FOCEI and FOCE use the general (f,R) cov path for a general (foceiOnly)
      # variance structure; add/prop keeps the fast symbolic assembly.

      ini <- ui$iniDf
      .map <- .foceiEtaThetaMap(ui)
      etaNames <- .map$etaNames
      neta <- length(etaNames)
      if (neta == 0L) {
        return(.foceiAnalyticFallback("no random effects"))
      }
      thetaForEta <- .map$thetaForEta

      # IOV (inter-occasion variability): nlmixr rewrites `v ~ .. | occ` BEFORE the fit
      # into a SD-scale THETA `v` (in skipCov) plus k FIXED unit-variance per-occasion
      # etas `rx.v.<occ>` entering the predictor as `abs(v) * sum(rx.v.<occ>*(occ==j))`.
      # We treat the shared variance omega_v = v^2 as ONE Omega-variance parameter over
      # those k occasion etas (reusing the "om" branch), so the occasion etas are the
      # only permitted non-mu-referenced etas.
      iovVars <- .uiIovEnv$iovVars
      # This whole branch reads the magnitude THETA as the IOV standard
      # deviation (`iovW <- abs(thVals[v])` below), sets `Om[j,j] <- w^2` and
      # rescales the eta directions by `w`.  Under `iovMethod = "omega"` that
      # theta is FIXED AT ONE and the variance lives in a shared (`same()`)
      # omega block instead, so every one of those steps would overwrite the
      # estimated per-occasion variances with 1 -- a wrong covariance, not a
      # conservative one.  Bow out to FD until `.foceiOmegaPairs()` learns to
      # sum directions over the repeated blocks.
      # Detect the mode STRUCTURALLY rather than from the control: "auto"
      # is what the control still says after it resolved to "omega", and a
      # single-occasion dataset produces no repeated block for
      # `omegaSameMap` to report either.  The two expansions are told apart
      # by the occasion etas themselves -- "theta" fixes their variance at
      # one and scales them by the magnitude theta, "omega" estimates them.
      .idfA <- ui$iniDf
      .omegaIov <- vapply(
        iovVars,
        function(.v) {
          .w <- which(
            grepl(paste0("^rx\\.", gsub(".", "\\.", .v, fixed = TRUE), "\\.[0-9]+$"), .idfA$name) &
              !is.na(.idfA$neta1) &
              .idfA$neta1 == .idfA$neta2
          )
          ## "theta" leaves these etas FIXED AT ONE and puts the magnitude in
          ## the theta; anything else is the shared-block expansion.  Testing
          ## `fix` alone read an all-`fix()`ed correlated block as "theta"
          ## and, with a single occasion (so no repeated block for
          ## `omegaSameMap` to report), slipped past both gates.
          length(.w) > 0L && !all(.idfA$fix[.w] & .idfA$est[.w] == 1)
        },
        logical(1),
        USE.NAMES = FALSE
      )
      if (any(.omegaIov)) {
        return(.foceiAnalyticFallback("IOV with a shared (SAME) omega block"))
      }
      .sameMap0 <- ui$omegaSameMap
      if (length(.sameMap0) > 0L && any(.sameMap0 != 0L)) {
        return(.foceiAnalyticFallback("a repeated (SAME) omega block"))
      }
      # only the SD-scale IOV predictor (abs(v)*occ-eta) is implemented; var/logsd/logvar
      # use a different predictor + chain rule -> bow out to FD.
      if (
        length(iovVars) > 0L &&
          !identical(rxode2::rxGetControl(ui, "iovXform", "sd"), "sd")
      ) {
        return(.foceiAnalyticFallback("IOV with a non-SD parameterization"))
      }
      occEta <- lapply(iovVars, function(v) grep(paste0("^rx\\.", gsub(".", "\\.", v, fixed = TRUE), "\\."), etaNames))
      occEtaAll <- sort(unique(unlist(occEta)))
      naEta <- which(is.na(thetaForEta))
      # a plain non-mu-ref eta keeps its own ETA_i_ direction + eta-named Omega variance;
      # occasion (IOV) etas are the grouped shared-variance case handled below.
      if (length(occEtaAll) > 0L && !all(occEtaAll %in% naEta)) {
        return(.foceiAnalyticFallback("a mu-referenced occasion (IOV) eta"))
      } # sanity: occ etas must be non-mu-ref

      # converged estimates (e$theta, NOT ui$iniDf$est which holds the initials)
      thNames <- get("thetaNames", e)
      thVals <- get("theta", e)$theta
      names(thVals) <- thNames
      # cov parameters = non-skipped thetas (skipCov drops residual/fixed/IOV)
      skip <- get("skipCov", e)[seq_along(thNames)]
      covParams <- thNames[!skip]

      # converged residual sigma into the error-model evaluator (ef reads initials)
      .valc <- setNames(as.numeric(thVals[ef$sgName]), ef$sgVar)
      ef$ev <- local({
        v <- .valc
        function(expr, f, y, f0 = f) eval(expr, c(list(f = f, y = y, f0 = f0), as.list(v)))
      })

      # scope: fixed structural thetas break the eta<->theta indexing
      if (any(.iniIsFixed(ini, thetaForEta))) {
        return(.foceiAnalyticFallback("a fixed mu-referenced structural parameter"))
      }
      keep <- !.iniIsFixed(ini, ef$sgName)
      ef$sgVar <- ef$sgVar[keep]
      ef$sgName <- ef$sgName[keep] # drop fixed sigma

      Om <- get("omega", e)
      # Param B: give each occasion-eta group its shared variance w^2 (the internal
      # model fixes them to unit variance and carries w=|v| in the predictor); the
      # occasion-eta sensitivities/EBEs are rescaled to match in .foceiAnalyticAssembleR.
      iovW <- vapply(iovVars, function(v) abs(as.numeric(thVals[v])), numeric(1))
      etaScale <- rep(1, neta)
      iovGroups <- vector("list", length(iovVars))
      for (g in seq_along(iovVars)) {
        w <- iovW[g]
        oe <- occEta[[g]]
        if (length(oe) == 0L || !is.finite(w) || w <= 0) {
          # unidentified/zero IOV -> FD
          return(.foceiAnalyticFallback("an unidentified or zero IOV variance"))
        }
        for (j in oe) {
          Om[j, j] <- w^2
        }
        etaScale[oe] <- w
        iovGroups[[g]] <- list(idx = oe, w = w)
      }
      pairs <- .foceiOmegaPairs(Om, ini) # free Omega lower-triangle (declared blocks)
      # occasion-eta diagonals are grouped into the IOV param(s), so drop them from the
      # ordinary element list (they are FIXED and thus already dropped by .omegaFixed).
      if (length(occEtaAll) > 0L && nrow(pairs) > 0L) {
        pairs <- pairs[!(pairs[, 1] %in% occEtaAll | pairs[, 2] %in% occEtaAll), , drop = FALSE]
      }
      omd <- .omegaVarCovDeriv(Om, pairs, iov = if (length(iovGroups)) iovGroups else NULL)

      # Uniform direction assembly (shared with the standalone oracle).  IOV variance
      # thetas are NOT structural (predictor) thetas: they never get a THETA_j_ direction
      # (the occasion-eta sensitivities already carry the w factor).
      .dir <- .foceiAnalyticDirections(
        ini,
        thetaForEta,
        ef$sgName,
        neta,
        iovVars,
        sharedEta = unname(.foceiEtaOccurrence(ui) > 1L),
        sharedTheta = .foceiSharedThetas(ui)
      )
      if (is.null(.dir)) {
        return(.foceiAnalyticFallback("an unresolvable direction set"))
      }
      thStruct <- .dir$thStruct
      dirs <- .dir$dirs
      dirTh <- .dir$dirTh
      ndir <- .dir$ndir
      nth <- .dir$nth
      # occasion-eta directions carry a[,occ] = w * a_B; rescale by 1/w to the variance-w^2 basis
      iovDirScale <- rep(1, ndir)
      for (g in seq_along(iovVars)) {
        iovDirScale[occEta[[g]]] <- 1 / iovW[g]
      }

      nsg <- length(ef$sgVar)
      # om-param order matches .omegaVarCovDeriv: ordinary Omega elements THEN the IOV
      # shared-variance params (reported on the SD scale as `v`, matching the theta name).
      onm <- etaNames # Omega named by the eta (om.eta.cl)
      # R matrix param order = dirP = [dirTh (structural thetas THEN estimated-lambda) | dirSg
      # (sigmas)] then Omega.  An estimated boxCox/yeoJohnson lambda is a theta-like DIRECTION
      # (already in thStruct/dirTh), so it must NOT be re-listed as a sigma -- use the direction
      # set's sigma names (.dir$sgName, lambda-excluded), not ef$sgName, to avoid a duplicate
      # name that would make fullNm longer than Rfull.
      fullNm <- c(thStruct, .dir$sgName, .foceiOmegaCovNames(pairs, onm), iovVars) # full natural-scale order

      # op_focei cov-params (non-skipped structural + residual thetas) must all live in
      # the full natural-scale cov (structural thetas + estimated lambda in `thStruct`, residual
      # sigmas in `.dir$sgName`); the R.0 / covFull=FALSE block is taken from it by name below.
      if (!all(covParams %in% fullNm)) {
        return(.foceiAnalyticFallback(paste0(
          "covariance parameters the analytic assembly does not carry (",
          paste(setdiff(covParams, fullNm), collapse = ", "),
          ")"
        )))
      }

      th <- setNames(as.numeric(thVals[thNames]), paste0("THETA_", seq_along(thNames), "_"))
      etav <- paste0("ETA_", seq_len(neta), "_")
      etaObf <- get("etaObf", e)
      ebes <- as.matrix(etaObf[, paste0("ETA[", seq_len(neta), "]"), drop = FALSE])
      ids <- etaObf$ID
      data <- get("dataSav", e)
      # Censored data (M2/M3/M4): the analytic observed-information cov carries the censored
      # determinant partials through the general (f,R) path (AssembleRFR), matching the exact
      # censored analytic outer gradient.  Any censored/BLOQ observation (CENS != 0 or a finite
      # LIMIT) routes to that path (and uses the same batched FD3 solve as the uncensored (f,R) cov).
      .hasCensD <- .foceiAnalyticHasCens(data)
      .why <- .foceiAnalyticDataDecline(ui, data, .hasCensD)
      if (!is.null(.why)) {
        return(.foceiAnalyticFallback(.why))
      }

      # AGQ scope.  The node terms live only in .foceiAnalyticSubjectR, so every route that
      # leaves it returns the nAGQ=1 Laplace cov stamped covMethod="analytic" -- finite, no
      # error -- and the gate must sit above the routing, not in the assembler.  foceiOnly and
      # censored route to AssembleRFR (no qx/qw); IOV would hand the node callback xi-space
      # etas and un-rescaled a/A; agqLow/agqHi kinks the objective (inner.cpp clamps each
      # node's lik).  cholSECov is already declined at the top of this hook.
      if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L) {
        .agqLo <- suppressWarnings(as.numeric(rxode2::rxGetControl(ui, "agqLow", -Inf)))
        .agqHi <- suppressWarnings(as.numeric(rxode2::rxGetControl(ui, "agqHi", Inf)))
        .why <- if (isTRUE(ef$residRead)) {
          "a residual-error parameter that the predictions read"
        } else if (isTRUE(ef$foceiOnly)) {
          "a general or multi-endpoint residual variance"
        } else if (.hasCensD) {
          "censored observations"
        } else if (length(iovVars) > 0L) {
          "inter-occasion variability (IOV)"
        } else if (isTRUE(is.finite(.agqLo)) || isTRUE(is.finite(.agqHi))) {
          "a finite agqLow/agqHi node clamp"
        } else if (!identical(rxode2::rxGetControl(ui, "agqCenter", "mode"), "mode")) {
          "a grid not centred on each EBE"
        } else {
          NULL
        }
        if (!is.null(.why)) {
          return(.foceiAnalyticFallback(paste0("adaptive Gaussian quadrature (nAGQ > 1) with ", .why)))
        }
      }

      # Full natural-scale observed-information R (theta + sigma + Omega), summed over
      # subjects.  startedEnv=e flags `.analyticStarted` before the augmented solve so
      # the C++ hook skips its finite-difference fallback if the assembly then fails.
      # Every non-IOV fit without AGQ nodes uses the C++ (f,R) cov (sigmas as directions);
      # censored or general-variance AGQ fits also need it (the symbolic assembler has no
      # censored partials or general variance).
      .assembleRFR <- function() {
        .foceiAnalyticAssembleRFR(
          ui,
          th,
          ebes,
          ids,
          data,
          Om,
          ef,
          neta,
          length(.dir$dirP),
          .dir$dirP,
          omd,
          dirsCov = .dir$dirsCov,
          ndirCov = .dir$ndirCov,
          startedEnv = e,
          solveTol = .foceiAnalyticSolveTol(ui),
          interaction = interaction,
          foceType = foceType,
          lamDir = .dir$lamDir,
          iovDirScale = iovDirScale,
          etaScale = etaScale
        )
      }
      # the C++ (f,R) assembler serves every variance structure; the symbolic per-subject
      # assembly is kept for what it alone covers (IOV, AGQ nodes).  It has no term for a residual
      # parameter that the predictions read, nor for a censored row: the (f,R) assembler takes those with IOV too
      .general <- isTRUE(ef$residRead) ||
        .hasCensD ||
        (length(iovVars) == 0L &&
          (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) <= 1L || isTRUE(ef$foceiOnly)))
      Rfull <- if (.general) {
        .assembleRFR()
      } else {
        .foceiAnalyticAssembleR(
          ui,
          th,
          ebes,
          ids,
          data,
          Om,
          ef,
          neta,
          nth,
          nsg,
          omd,
          dirs = dirs,
          dirTh = dirTh,
          ndir = ndir,
          startedEnv = e,
          solveTol = .foceiAnalyticSolveTol(ui),
          iovDirScale = iovDirScale,
          etaScale = etaScale,
          interaction = interaction,
          foceType = foceType
        )
      }
      if (inherits(Rfull, "foceiFlooredR")) {
        if (length(iovVars) > 0L || as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L) {
          return(.foceiAnalyticFallback("a floored residual variance"))
        }
        Rfull <- .assembleRFR()
        .general <- TRUE
      }
      if (is.null(Rfull)) {
        return(.foceiAnalyticFallback("an observed information that would not assemble", scope = FALSE, keep = TRUE))
      }
      .sgNm <- .foceiAnalyticSgNames(.dir, ef, .general)
      if (is.null(.sgNm)) {
        return(.foceiAnalyticFallback("residual-error parameters the assembly did not order", scope = FALSE))
      }
      fullNm <- c(thStruct, .sgNm, .foceiOmegaCovNames(pairs, onm), iovVars)
      dimnames(Rfull) <- list(fullNm, fullNm)

      # full natural-scale cov -> fit$cov; theta SEs flow through the native path
      .covNat <- .foceiAnalyticSolve(Rfull)
      if (is.null(.covNat)) {
        return(.foceiAnalyticFallback("an observed information that would not invert", scope = FALSE))
      }
      dimnames(.covNat) <- list(fullNm, fullNm)
      # the op_focei cov-param block (structural + residual thetas, by name) decides
      # success; the native covR = Rinv path (issue #666 fix) reports these SEs directly.
      # An indefinite full information has no inverse to take a theta block from (the full
      # matrix is then rejected at install): what is reported is covMethod "r" of the thetas
      # alone, the inverse of the theta-only R
      .R0 <- if (.covGuard(.covNat)$ok) {
        .foceiAnalyticSolve(.covNat[covParams, covParams, drop = FALSE])
      } else {
        Rfull[covParams, covParams, drop = FALSE]
      }
      if (is.null(.R0)) {
        # inversion failed -> FD, and do NOT leave a stale .analyticCov
        return(.foceiAnalyticFallback("a theta block of the covariance that would not invert", scope = FALSE))
      }
      assign(".analyticCov", .covNat, envir = e) # stash only after the deciding inversion
      # the full information, which foceiCalcRAnalytic() repairs by the native step's rule
      assign(".analyticRfull", Rfull, envir = e)
      # covFull=FALSE installs the non-skipped theta block (structural + residual),
      # matching the covType="fd" shape (skipCov drops only fixed/IOV/mixProb thetas).
      assign(".analyticThetaNames", covParams, envir = e)
      .R0
    },
    error = .foceiAnalyticErrWarn(1L)
  )
}

#' Is the rxode2 symbolic-sensitivity machinery available (scope gate)?
#' @return logical, TRUE when `rxExpandSens2_` and symengine are present
#' @noRd
.hasRxSens <- function() {
  .ns <- asNamespace("rxode2")
  exists("rxExpandSens2_", envir = .ns, inherits = FALSE) &&
    exists("rxOmegaVarCovDeriv", envir = .ns, inherits = FALSE) &&
    requireNamespace("symengine", quietly = TRUE)
}

#' Augmented-solve tolerance for the SEs: `covSolveTol` if the user set it, else
#' tightened from `sigdig` (1e-9 at the default sigdig = 3).
#' @noRd
.foceiAnalyticSolveTol <- function(ui) {
  .user <- tryCatch(rxode2::rxGetControl(ui, "covSolveTol", NULL), error = function(e) NULL)
  if (!is.null(.user) && is.finite(.user) && .user > 0) {
    return(.user)
  }
  # fallback tracks the package default sigdig, not a frozen literal
  .sd <- suppressWarnings(as.numeric(rxode2::rxGetControl(ui, "sigdig", 3)))
  if (!is.finite(.sd)) {
    .sd <- 3
  }
  max(1e-12, min(1e-8, 10^-(.sd + 6)))
}

#' Non-Cholesky Omega derivatives for the analytic Omega block: Omega^{-1} and
#' log|Omega| first/second derivatives w.r.t. the free variance-covariance
#' elements `pairs` (each row `c(a, b)`, `a >= b`), from rxode2's
#' `rxOmegaVarCovDeriv`.  Returns `nom`, `dOi` (list of dOmega^{-1}/dw), `d2Oi`
#' (list-of-lists), and `d2LD` (the log-determinant second derivatives).
#'
#' `iov` (optional) is a list of IOV shared-variance parameters; each element is
#' `list(idx = <occasion-eta Omega positions>, w = <SD-scale value>)`.  The k
#' occasion diagonals all equal ONE parameter (variance omega = w^2), so its
#' Omega derivative is the SUM of the per-element derivatives over those positions
#' (the block is diagonal, so within-group cross second derivatives are summed and
#' cross-terms to the disjoint ordinary blocks vanish).  The group is chain-ruled
#' from the variance omega=w^2 to the reported SD scale w (`dOmega/dw = 2w`,
#' `d2Omega/dw^2 = 2`), so the resulting observed-information entry is directly
#' `var(w)` -- no separate delta method.  IOV params are appended AFTER `pairs`.
#' @noRd
.omegaVarCovDeriv <- function(Om, pairs, iov = NULL) {
  d <- rxode2::rxOmegaVarCovDeriv(Om, order = 2L)
  key <- function(P) paste(P[, 1], P[, 2], sep = "-")
  ek <- key(d$elements)
  ordIdx <- match(key(pairs), ek)
  nOrd <- length(ordIdx)
  nIov <- length(iov)
  nom <- nOrd + nIov
  Z <- matrix(0, nrow(Om), ncol(Om))
  dOi <- vector("list", nom)
  d2Oi <- lapply(seq_len(nom), function(i) lapply(seq_len(nom), function(j) Z))
  d2LD <- matrix(0, nom, nom)
  # dLD (1st derivative of log|Omega|): unused by the FOCEI R (only 2nd derivatives appear
  # there), but Cov_pi(Phi_p, Phi_q) needs Phi's 1st derivative on the Omega block.
  dLD <- numeric(nom)
  # ordinary variance/covariance parameters (one per row of `pairs`)
  if (nOrd > 0L) {
    for (a in seq_len(nOrd)) {
      dOi[[a]] <- d$dOmegaInv[[ordIdx[a]]]
      for (b in seq_len(nOrd)) {
        d2Oi[[a]][[b]] <- d$d2OmegaInv[[ordIdx[a]]][[ordIdx[b]]]
      }
    }
    d2LD[seq_len(nOrd), seq_len(nOrd)] <- d$d2LogDet[ordIdx, ordIdx, drop = FALSE]
    dLD[seq_len(nOrd)] <- d$dLogDet[ordIdx]
  }
  # IOV shared-variance parameters (grouped + chain-ruled to the SD scale w)
  if (nIov > 0L) {
    for (g in seq_len(nIov)) {
      p <- nOrd + g
      w <- iov[[g]]$w
      gi <- match(key(cbind(iov[[g]]$idx, iov[[g]]$idx)), ek) # (occ, occ) element rows
      sdOi <- Reduce(`+`, d$dOmegaInv[gi]) # sum_e dOmegaInv_e
      dOi[[p]] <- 2 * w * sdOi # dOmegaInv/dw
      s2 <- Z
      for (a in gi) {
        for (b in gi) {
          s2 <- s2 + d$d2OmegaInv[[a]][[b]]
        }
      }
      d2Oi[[p]][[p]] <- 4 * w^2 * s2 + 2 * sdOi # d2OmegaInv/dw^2
      d2LD[p, p] <- 4 * w^2 * sum(d$d2LogDet[gi, gi]) + 2 * sum(d$dLogDet[gi])
      dLD[p] <- 2 * w * sum(d$dLogDet[gi]) # dlog|Omega|/dw
    }
  }
  list(nom = nom, dOi = dOi, d2Oi = d2Oi, d2LD = d2LD, dLD = dLD)
}

#' Symbolic error machinery (rho/p f-derivatives + sigma partials) for one
#' Gaussian add/prop endpoint; `NULL` for anything else (multi-endpoint, lnorm,
#' propT/propF, a DV transform, combined1, or pure proportional) -> FD fallback.
#' @noRd
.foceiAnalyticErrFull <- function(ui) {
  # Distribution guard (Gaussian-only).  The analytic gradient AND covariance assemble a
  # conditional-GAUSSIAN observed information (rho = 0.5*((y-f)^2/R + log R)).  A non-normal
  # endpoint (t, cauchy, poisson, binomial, ordinal, ...) is built on the SAME norm-form
  # rx_pred_/rx_r_ as a Gaussian fit -- its real (heavier-tailed / discrete) density lives in a
  # SEPARATE ..Llik model the augmented sensitivity model never touches.  Such an endpoint that
  # still carries an add()/prop() location scale would slip past the err-based checks below and
  # be assembled as Gaussian (silently wrong).  The gradient is already shielded upstream by the
  # needOptimHess -> fast=FALSE downgrade (focei.R), but covType="analytic" has no such
  # downgrade, so gate it here.  "norm" and "dnorm" pass here (the gradient takes "dnorm" by its
  # ll() route); the covariance declines "dnorm" in .foceiAnalyticDataDecline().
  .dist <- tryCatch(as.character(ui$predDfFocei$distribution), error = function(e) NULL)
  if (!length(.dist)) {
    .dist <- tryCatch(as.character(ui$predDf$distribution), error = function(e) character(0))
  }
  if (length(.dist) && !all(.dist %in% c("norm", "dnorm"))) {
    return(.foceiAnalyticFallback("a non-normal likelihood endpoint"))
  }
  # Mixture models: the augmented sensitivity model differentiates ONE component's
  # conditional likelihood, not the marginal log(sum_m p_m L_m) the fit optimizes,
  # and there is no mixture-proportion block at all.  Assembling it anyway would
  # report a single-component observed information as "analytic".
  if (length(tryCatch(ui$mixProbs, error = function(e) NULL)) > 0L) {
    return(.foceiAnalyticFallback("a mixture (mix()) model"))
  }
  # Multiple modeled endpoints: rx_pred_ and rx_r_ are single dvid-conditional
  # expressions that already select the right endpoint per observation when solved
  # against the dataset, so the (f,R) path handles them -- but the single-endpoint
  # symbolic add/prop machinery (one rx_pred_) does not, so force the general path.
  .multiEndpoint <- !is.null(ui$predDf) && nrow(ui$predDf) > 1L
  ini <- ui$iniDf
  # Both-sides transforms: rx_pred_ is already the transformed prediction and rx_r_ the
  # transformed-scale variance, so the analytic path only transforms the DV to that scale
  # (y' = tbs(DV), via the C++ _powerD in the assemblers).  Exact for a STATIC transform
  # (lnorm, or a FIXED boxCox/yeoJohnson lambda): the transform Jacobian -2 log|dy'/dy| is
  # then constant (or linear in a fixed lambda) and drops out of the observed information.
  # An ESTIMATED lambda additionally makes the DV move with the parameter (a dy'/dlambda
  # chain in the residual): the GRADIENT carries it (lambda is a theta-like direction with
  # df'/dlambda plus the residual DV chain and the -2 log|J| Jacobian term); the cov path
  # gates estimated lambda separately (its 2nd-order lambda terms are not yet ported).
  .trans <- as.character(ui$predDf$transform)
  .estLam <- FALSE
  if (!all(.trans == "untransformed")) {
    .lamRows <- ini[!is.na(ini$err) & ini$err %in% c("boxCox", "yeoJohnson"), , drop = FALSE]
    .estLam <- any(!.lamRows$fix)
  }
  er <- ini[!is.na(ini$err), , drop = FALSE]
  if (nrow(er) == 0L) {
    # All residual-error parameters are fixed: the fit's working iniDf drops
    # them (they are baked into the compiled rx_r_ as constants), yet the model
    # still HAS a residual (predDf carries its errType).  Rather than fall back
    # to FD -- which re-solves the ODE per outer parameter (all omegas here,
    # which do not even enter the ODE) -- run the general (f,R) path with NO
    # free sigma direction (nsg = 0): rx_r_ is read from the solve, the omega
    # gradient uses the precomputed Omega derivatives, and R's constancy needs
    # no re-solve.  Only the plain conditional-Gaussian error types are ported;
    # anything else stays on FD.
    .et <- as.character(ui$predDf$errType)
    .tok <- unique(trimws(unlist(strsplit(.et, "[^A-Za-z0-9]+"))))
    .tok <- .tok[nzchar(.tok)]
    .known <- c("add", "prop", "pow", "combined1", "combined2")
    if (length(.tok) == 0L || !all(.tok %in% .known) || !all(.trans == "untransformed")) {
      return(.foceiAnalyticFallback("no estimated residual error"))
    }
    .hasAddFloor <- any(.tok %in% c("add", "combined1", "combined2"))
    return(list(
      sgVar = character(0),
      sgName = character(0),
      sc = NULL,
      per = NULL,
      pair = NULL,
      foce = NULL,
      focePlus = NULL,
      foceiOnly = TRUE,
      canVanish = !.hasAddFloor,
      dependsF0 = !all(.tok == "add"),
      estLam = .estLam,
      ev = function(e, f, y, f0 = f) NULL
    ))
  }
  # the error params excluded from the directions; one that the predictions read is a structural theta there
  .rd <- er$ntheta %in% .foceiResidReadThetas(ui)
  .residRead <- any(.rd)
  sgNameAll <- er$name[!.rd]
  # pure proportional / power error (no additive floor) vanishes as f -> 0, making the
  # 1/R observed-information terms blow up near zero predictions; the assembly guards it.
  # lnorm/logitNorm/probitNorm are additive on their transformed (log / logit / probit) scale
  # (R = sd^2 constant), so the variance never vanishes even though the transformed prediction
  # crosses zero (e.g. logit(cp) = 0 at the bound midpoint) -- the canVanish guard, meant for
  # pure proportional/power error whose R -> 0 with f, must not fire for them.
  # the residual terms of the model itself: a fix()ed (literalFixRes) or computed one has no
  # estimated row in `er`, but the variance has it all the same
  .terms <- unlist(strsplit(as.character(ui$predDf$errType), "[^A-Za-z0-9]+"))
  .kinds <- union(er$err, .terms[nzchar(.terms)])
  canVanish <- !any(.kinds %in% c("add", "lnorm", "logitNorm", "probitNorm"))
  .lit <- .foceiAnalyticLiteralRes(ui, setdiff(.kinds, er$err))
  # model-declared addProp wins; the control applies only when the model says "default"
  addPr <- as.character(ui$predDf$addProp)
  if (length(addPr) != 1L || is.na(addPr) || addPr == "default") {
    addPr <- tryCatch(rxode2::rxGetControl(ui, "addProp", "combined2"), error = function(e) "combined2")
  }
  # The general (f,R) path reads R and dR/dsigma from the model's own rx_r_ via the solve, so ANY
  # conditional-Gaussian variance structure is in scope -- including combined1 (sa+sp*f)^2, which
  # rx_r_ carries directly ((add + pred*prop)^2, the weight squared).  The symbolic add/prop path
  # below is only the FAST route for the plain untransformed add/prop/combined2 case; everything
  # else returns a minimal `ef` (foceiOnly=TRUE) and runs the general (f,R) assembler
  # (.foceiAnalyticAssembleRFR), which handles BOTH FOCEI and FOCE (interaction 0/1).
  # a both-sides transform is never the plain-scale symbolic add/prop machinery: force the
  # general (f,R) path (rx_pred_/rx_r_ carry the transform; only the DV is retransformed).
  .isAddProp <- !.multiEndpoint &&
    !.residRead &&
    all(.trans == "untransformed") &&
    all(.kinds %in% c("add", "prop")) &&
    # a part without an estimated row has to be a number in the model
    all(.kinds %in% c(er$err, names(.lit))) &&
    !identical(addPr, "combined1")
  # R0 (FOCE nonmem frozen variance) needs the eta=0 population solve only when R depends
  # on the prediction (any non-additive error term); pure additive R is constant.
  .dependsF0 <- !all(.kinds == "add")
  if (!.isAddProp) {
    return(list(
      sgVar = character(0),
      sgName = sgNameAll,
      sc = NULL,
      per = NULL,
      pair = NULL,
      foce = NULL,
      focePlus = NULL,
      foceiOnly = TRUE,
      residRead = .residRead,
      canVanish = canVanish,
      dependsF0 = .dependsF0,
      estLam = .estLam,
      ev = function(e, f, y, f0 = f) NULL
    ))
  }
  addN <- er$name[er$err == "add"]
  propN <- er$name[er$err == "prop"]
  estA <- length(addN) == 1L
  estP <- length(propN) == 1L
  hasA <- estA || "add" %in% names(.lit)
  hasP <- estP || "prop" %in% names(.lit)
  if (!hasA && !hasP) {
    return(.foceiAnalyticFallback("no additive or proportional residual error"))
  }
  # an estimated standard deviation is a symbol, a fix()ed one its number
  .sd <- function(est, kind, var) if (est) var else sprintf("%.17g", .lit[[kind]])
  Rstr <- paste(
    c(
      if (hasA) paste0(.sd(estA, "add", "sa"), "^2"),
      if (hasP) paste0(.sd(estP, "prop", "sp"), "^2*f^2")
    ),
    collapse = "+"
  )
  Rq <- parse(text = Rstr)[[1]]
  rhoE <- bquote(0.5 * ((y - f)^2 / .(Rq) + log(.(Rq))))
  pE <- bquote(1 / .(Rq) + 0.5 * (.(stats::D(Rq, "f")) / .(Rq))^2)
  # FOCE (interaction=0) pieces: the inner problem drops dR/deta, so its gradient
  # coefficient is the least-squares part only, qE = drho/df = -(y-f)/R
  # (q'=dq/df, q''=d2q/df2 build the FOCE inner Hessian Hf and its 3-tensor); the FOCE
  # Laplace determinant curvature is pFE = 1/R (no 0.5*(R'/R)^2 interaction term).
  # R here is written in the live prediction f, so D(, "f") carries the dR/df chain:
  # these are the "foce+" (live conditional R) pieces; the "nonmem" frozen-R0 variants
  # are built below with the separate f0 symbol.
  qE <- bquote(-(y - f) / .(Rq))
  pFE <- bquote(1 / .(Rq))
  DD <- function(e, ...) {
    for (v in c(...)) {
      e <- stats::D(e, v)
    }
    e
  }
  sgVar <- c(if (estA) "sa", if (estP) "sp")
  sgName <- c(if (estA) addN, if (estP) propN)
  val <- setNames(c(if (estA) er$est[er$name == addN], if (estP) er$est[er$name == propN]), sgVar)
  # r0 is rho itself: unused by the FOCEI R, but pi_k is a softmax over Phi(eta_k) and the
  # cov-path solve carries f/a/A with no $R to rebuild it from.
  sc <- list(
    r0 = rhoE,
    r1 = DD(rhoE, "f"),
    r2 = DD(rhoE, "f", "f"),
    r3 = DD(rhoE, "f", "f", "f"),
    p = pE,
    p1 = DD(pE, "f"),
    p2 = DD(pE, "f", "f"),
    q0 = qE,
    q1 = DD(qE, "f"),
    q2 = DD(qE, "f", "f"),
    pF = pFE,
    pF1 = DD(pFE, "f"),
    pF2 = DD(pFE, "f", "f")
  )
  per <- list()
  for (s in sgVar) {
    per[[s]] <- list(
      rf = DD(rhoE, "f", s),
      rff = DD(rhoE, "f", "f", s),
      ps = DD(pE, s),
      pf = DD(pE, "f", s),
      qs = DD(qE, s),
      qsf = DD(qE, "f", s),
      psF = DD(pFE, s),
      pfF = DD(pFE, "f", s),
      rs = DD(rhoE, s)
    )
  } # pure d(rho)/d(sigma): first-derivative (outer-gradient) sigma term
  pair <- list()
  for (i in seq_along(sgVar)) {
    for (j in i:length(sgVar)) {
      a <- sgVar[i]
      b <- sgVar[j]
      pair[[paste0(a, b)]] <- list(
        rss = DD(rhoE, a, b),
        rfss = DD(rhoE, "f", a, b),
        pss = DD(pE, a, b),
        qss = DD(qE, a, b),
        pssF = DD(pFE, a, b)
      )
    }
  }
  # CORRECTED FOCE variance R0 = R at the eta=0 POPULATION prediction (symbol `f0`),
  # while the residual/numerator keeps the eta-hat prediction `f` (the estimator freezes
  # R at eta=0: getPopR/likInner0).  Because f0 is a separate symbol, D(.,"f") treats R0
  # as constant (so q1=1/R0, q2=0, pF1=0, r3=0), and D(.,f0) gives the theta-chain (R0
  # varies with theta through the population prediction) supplied via a0/A0 in the
  # subject assembly.  Additive R0=sa^2 has no f0 -> all f0 fields vanish (== FOCEI-add).
  R0q <- parse(text = gsub("\\bf\\b", "f0", Rstr))[[1]]
  rho0E <- bquote(0.5 * ((y - f)^2 / .(R0q) + log(.(R0q))))
  q0E <- bquote(-(y - f) / .(R0q))
  pF0E <- bquote(1 / .(R0q))
  scF <- list(
    r1 = DD(rho0E, "f"),
    r2 = DD(rho0E, "f", "f"),
    r3 = DD(rho0E, "f", "f", "f"),
    q0 = q0E,
    q1 = DD(q0E, "f"),
    q2 = DD(q0E, "f", "f"),
    pF = pF0E,
    pF1 = DD(pF0E, "f"),
    pF2 = DD(pF0E, "f", "f")
  )
  perF <- list()
  for (s in sgVar) {
    perF[[s]] <- list(
      rf = DD(rho0E, "f", s),
      rff = DD(rho0E, "f", "f", s),
      qs = DD(q0E, s),
      qsf = DD(q0E, "f", s),
      psF = DD(pF0E, s),
      pfF = DD(pF0E, "f", s),
      rs = DD(rho0E, s)
    )
  } # pure d(rho)/d(sigma) for the FOCE first-derivative sigma term
  pairF <- list()
  for (i in seq_along(sgVar)) {
    for (j in i:length(sgVar)) {
      a <- sgVar[i]
      b <- sgVar[j]
      pairF[[paste0(a, b)]] <- list(
        rss = DD(rho0E, a, b),
        rfss = DD(rho0E, "f", a, b),
        qss = DD(q0E, a, b),
        pssF = DD(pF0E, a, b)
      )
    }
  }
  f0F <- list(
    qf0 = DD(q0E, "f0"),
    qff0 = DD(q0E, "f", "f0"),
    qf0f0 = DD(q0E, "f0", "f0"),
    pFf0 = DD(pF0E, "f0"),
    pFf0f0 = DD(pF0E, "f0", "f0"),
    rhof0 = DD(rho0E, "f0"),
    rhof0f0 = DD(rho0E, "f0", "f0")
  )
  perf0F <- list()
  for (s in sgVar) {
    perf0F[[s]] <- list(qf0s = DD(q0E, "f0", s), pFf0s = DD(pF0E, "f0", s), rhof0s = DD(rho0E, "f0", s))
  }
  foce <- list(sc = scF, per = perF, pair = pairF, f0 = f0F, perf0 = perf0F, dependsF0 = hasP)
  # "foce+" (foceType=1, live conditional R): the same truncated inner gradient and
  # determinant, but R follows the eta-hat prediction, so the live-R sc/per/pair pieces
  # apply as-is and there is no f0 population solve/chain.
  focePlus <- list(sc = sc, per = per, pair = pair, dependsF0 = FALSE)
  list(
    sgVar = sgVar,
    sgName = sgName,
    sc = sc,
    per = per,
    pair = pair,
    foce = foce,
    focePlus = focePlus,
    foceiOnly = FALSE,
    canVanish = canVanish,
    dependsF0 = .dependsF0,
    estLam = .estLam,
    rvar = Rq,
    ev = function(e, f, y, f0 = f) eval(e, c(list(f = f, y = y, f0 = f0), as.list(val)))
  )
}

#' The residual standard deviations that are numbers: `add(0.2)`, or a
#' parameter the model assigns one number and nothing else, as `literalFixRes`
#' does for a fix()ed one
#' @return named numeric vector for those of `kinds` found
#' @noRd
.foceiAnalyticLiteralRes <- function(ui, kinds) {
  .assigned <- function(e) {
    if (!is.call(e)) {
      return(list())
    }
    .own <- if ((identical(e[[1]], quote(`<-`)) || identical(e[[1]], quote(`=`))) && is.name(e[[2]])) {
      stats::setNames(list(e[[3]]), as.character(e[[2]]))
    }
    c(.own, unlist(lapply(as.list(e)[-1], .assigned), recursive = FALSE))
  }
  .all <- unlist(lapply(ui$lstExpr, .assigned), recursive = FALSE)
  .number <- function(e) {
    if (is.name(e)) {
      .set <- .all[names(.all) == as.character(e)]
      if (length(.set) == 1L) e <- .set[[1]]
    }
    if (is.numeric(e)) e
  }
  .walk <- function(e) {
    if (!is.call(e)) {
      return(NULL)
    }
    .kind <- deparse1(e[[1]])
    .v <- if (.kind %in% kinds && length(e) == 2L) .number(e[[2]])
    c(if (!is.null(.v)) stats::setNames(.v, .kind), unlist(lapply(as.list(e)[-1], .walk)))
  }
  .ret <- unlist(lapply(ui$predDf$line, function(.line) .walk(ui$lstExpr[[.line]])))
  if (is.null(.ret)) {
    return(numeric(0))
  }
  .ret[!duplicated(names(.ret), fromLast = TRUE)]
}

#' Augmented rxode2 model with state + 1st/2nd-order sensitivities and the
#' prediction chain f1/f2 over an arbitrary direction set `dirs` (each ETA_i_ or
#' THETA_j_).  State sensitivities use rxode2's `.rxSens`; the higher-order
#' prediction chain f1/f2 is built here.  O(ndir^2), so it compiles far more
#' cheaply than a 3rd-order model.
#' @return list(augMod, dirs, ndir, st, P2) or `NULL` on failure
#' @noRd
.foceiAnalyticAugCache <- new.env(parent = emptyenv()) # session cache: (model digest | dirs) -> aug model
#' Solve-output column names + index maps for the augmented model (from dirs, P2, sigTh).
#' Precomputed once on `am$cols` at build time so the matrix-extraction readers avoid per-call
#' paste0; recomputed on the fly for a reconstructed `am` (from foceiModel$outer) that predates it.
#' @noRd
.foceiAnalyticCols <- function(dirs, fDirs, P2, P2r, sigTh, csTh = integer(0)) {
  sigP2 <- if (length(sigTh)) {
    do.call(
      rbind,
      lapply(seq_along(sigTh), function(.a) {
        data.frame(a = .a, b = seq_along(sigTh)[seq_along(sigTh) >= .a])
      })
    )
  } else {
    NULL
  }
  # f-part (prediction a/A) spans f-directions only (sigma slots are zero-filled by the reader);
  # R-part (aR/AR) spans every direction.  iiF/jjF index the f2 pairs into the FULL dirs vector.
  list(
    f1 = paste0("rx_f1_", fDirs),
    fDirIdx = match(fDirs, dirs),
    # the nrow() guards are load-bearing: paste0 treats a zero-length argument as "", so an
    # empty P2 (order = 1) gives "rx_f2__" rather than character(0) -- a bogus column name
    # that makes the solve's column check fail and every node solve return NULL.
    f2 = if (nrow(P2)) paste0("rx_f2_", P2$i, "_", P2$j) else character(0),
    iiF = match(P2$i, dirs),
    jjF = match(P2$j, dirs),
    rvar1 = paste0("rx_rvar1_", dirs),
    rvar2 = if (nrow(P2r)) paste0("rx_rvar2_", P2r$i, "_", P2r$j) else character(0),
    ii = match(P2r$i, dirs),
    jj = match(P2r$j, dirs),
    rsig = if (length(sigTh)) paste0("rx_rsig_", sigTh, "_") else character(0),
    rsig1 = lapply(sigTh, function(.n) paste0("rx_rsig1_", .n, "_", dirs)),
    rsig2 = if (is.null(sigP2)) character(0) else paste0("rx_rsig2_", sigTh[sigP2$a], "_", sigTh[sigP2$b]),
    sigP2 = sigP2,
    cs = if (length(csTh)) paste0("rx_cs_", csTh, "_") else character(0)
  )
}
.foceiAnalyticEtCache <- new.env(parent = emptyenv()) # per-fit translated event table (etTrans reuse)
#' The augmented model's events are IDENTICAL across every solve of a fit (only the theta/eta
#' params vary), so translate them once with etTrans and reuse -- ~40% off each population solve
#' (validated: identical predictions).  Keyed by the model key + a content hash of the data
#' (`digest`, already a dependency), so distinct datasets that happen to share summary statistics
#' cannot collide onto the same translated event table; falls back to raw data.  The hash is far
#' cheaper than the etTrans it guards, so the per-solve lookup stays a net win.
#' @noRd
.foceiAnalyticEvents <- function(am, data) {
  if (is.null(am$key)) {
    return(data)
  }
  .fp <- tryCatch(digest::digest(list(data, am$rxControl)), error = function(e) NULL)
  if (is.null(.fp)) {
    return(data)
  } # cannot fingerprint -> translate fresh (no cache)
  .ek <- paste0(am$key, "|et|", nrow(data), "|", .fp)
  .et <- get0(.ek, envir = .foceiAnalyticEtCache, inherits = FALSE)
  if (is.null(.et)) {
    .et <- tryCatch(.nmEtTransSolve(data, am$augMod, am$rxControl), error = function(e) NULL)
    if (is.null(.et)) {
      return(data)
    }
    if (length(ls(.foceiAnalyticEtCache, all.names = TRUE)) >= 256L) {
      # bound memory in long sessions
      rm(list = ls(.foceiAnalyticEtCache, all.names = TRUE), envir = .foceiAnalyticEtCache)
    }
    assign(.ek, .et, envir = .foceiAnalyticEtCache)
  }
  .et
}
#' Covariate-coefficient directions that can be reconstructed by eta-scaling.
#'
#' A mu-referenced covariate coefficient `b` enters linearly through an eta's parameter
#' (`cl = exp(tcl + eta.cl + b*cov)`), so for a subject-constant covariate every sensitivity
#' of `b` equals the linked eta's scaled by the covariate value: df/db = cov*df/deta,
#' d2f/(db dx) = cov*d2f/(deta dx), d2f/db2 = cov^2*d2f/deta2 (verified exact).  We can therefore
#' skip integrating `b`'s state-sensitivity ODEs and emit its f1/f2/rvar/rsig columns as scaled
#' copies of the linked eta's columns.  Returns a named list `covDir -> list(etaDir, scale)`
#' (scale = the covariate expression in rxode2 syntax) for such thetas present in `fDirs`.
#'
#' Detection reuses rxode2's OWN mu-reference classification rather than re-parsing the model --
#' the same machinery the mu-referenced (muModel="lin"/"irls") family consumes (see #711/#712):
#'   * ui$muRefDataFrame                  : the theta<->eta link.  A well-formed mu-reference has
#'       the eta as a BARE `+eta` in the parameter; a scaled eta (`0.5*eta`) is simply absent, so
#'       such coefficients are auto-excluded with no extra check.
#'   * ui$muRefCovariateDataFrame         : BARE data-column covariate coefficients.
#'   * ui$mu2RefCovariateReplaceDataFrame : ALGEBRAIC covariate-expression coefficients (allometric
#'       `log(WT/70)`, centered `(WT-70)`, ...) -- exactly the set `muRefCovAlg` rewrites; its
#'       `covariate` column is the (equivalent) covariate expression used as the scale.
#' Both covariate frames carry (theta, covariateParameter, covariate); the theta is mapped to its
#' eta via muRefDataFrame.  The ONE structural condition rxode2's frames do not encode is an eta
#' REUSED in another parameter (then df/deta gains a path df/db lacks), so an eta-occurrence guard
#' is applied.  The scale being covariate-and-constant only is enforced downstream by the caller's
#' subject-constant gate.  Empty when the info is unavailable.
#' @noRd
.foceiAnalyticCovDirMap <- function(ui, fDirs) {
  .ini <- ui$iniDf
  # eta name -> ETA_k_ (k = order among diagonal etas, matching .foceiAnalyticDirections' etaDirs)
  .etaRows <- .ini[!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2, , drop = FALSE]
  .etaRows <- .etaRows[order(.etaRows$neta1), , drop = FALSE]
  .eta2Dir <- stats::setNames(paste0("ETA_", seq_len(nrow(.etaRows)), "_"), .etaRows$name)
  # id-level theta -> eta (occasion/IOV etas excluded -- IOV is out of analytic scope anyway).
  # May be empty: a covariate can also scale an ETA-LESS structural parameter (handled below), so
  # do NOT bail on an empty eta map -- only bail when there are no covariate coefficients at all.
  .mrd <- tryCatch(ui$muRefDataFrame, error = function(e) NULL)
  .theta2eta <- if (!is.null(.mrd) && is.data.frame(.mrd) && nrow(.mrd) > 0L) {
    .idRef <- .mrd[is.na(.mrd$level) | .mrd$level == "id", , drop = FALSE]
    stats::setNames(as.character(.idRef$eta), as.character(.idRef$theta))
  } else {
    character(0)
  }
  # (theta, coefficient, scale) rows from BOTH rxode2 covariate frames (bare + algebraic)
  .grab <- function(df, scaleCol) {
    if (
      is.null(df) ||
        !is.data.frame(df) ||
        nrow(df) == 0L ||
        !all(c("theta", "covariateParameter", scaleCol) %in% names(df))
    ) {
      return(NULL)
    }
    data.frame(
      theta = as.character(df$theta),
      coef = as.character(df$covariateParameter),
      scale = as.character(df[[scaleCol]]),
      stringsAsFactors = FALSE
    )
  }
  .cov <- do.call(
    rbind,
    list(
      .grab(tryCatch(ui$muRefCovariateDataFrame, error = function(e) NULL), "covariate"),
      .grab(tryCatch(ui$mu2RefCovariateReplaceDataFrame, error = function(e) NULL), "covariate")
    )
  )
  if (is.null(.cov) || nrow(.cov) == 0L) {
    return(list())
  }
  # A covariate coefficient's sensitivities are those of the parameter position it scales, times the
  # covariate value.  That position is either a random effect (`cl = exp(tcl + eta.cl + b*cov)` ->
  # df/db = cov*df/deta) or, for a covariate on an ETA-LESS parameter (`v = exp(tv + b*cov)`, no
  # eta.v), the structural theta itself (df/db = cov*df/dtheta, since theta and b enter the mu
  # identically -- tv's own direction is already integrated, so b reuses it for free).  Guard the
  # ONE structural condition the rxode2 frames don't encode: the reused position must occur exactly
  # once; a shared eta/theta gains a state path df/db lacks (counts are conservative -> `2L` when
  # lstExpr is unavailable, so uncertain cases fall back to the full symbolic build).
  .eo <- .foceiEtaOccurrence(ui)
  .to <- .foceiNameOccurrence(ui, unique(.cov$theta))
  # the coefficient itself must also occur once: a coefficient used in another line too
  # (`q <- 2*exp(b*log(WT/70))`) moves that line as well, so df/db != cov*df/deta there
  .co <- .foceiNameOccurrence(ui, unique(.cov$coef))
  .res <- list()
  .dup <- character(0)
  for (.r in seq_len(nrow(.cov))) {
    .thN <- .cov$theta[.r]
    .etN <- unname(.theta2eta[names(.theta2eta) == .thN])
    if (length(.etN) > 1L) {
      next
    } # theta mu-references several etas -> scaled eta unknown
    .etN <- if (length(.etN) == 1L) .etN else NA_character_
    if (!is.na(.etN)) {
      .ed <- .eta2Dir[[.etN]]
      if (is.null(.ed) || !(.ed %in% fDirs)) {
        next
      }
      if (!identical(.eo[[.etN]], 1L)) next # eta shared/reused -> scaling not exact
    } else {
      # eta-less parameter: reuse the structural theta's own (already integrated) direction
      .snt <- .ini$ntheta[.ini$name == .thN]
      if (length(.snt) != 1L || is.na(.snt)) {
        next
      }
      .ed <- paste0("THETA_", .snt, "_")
      if (!(.ed %in% fDirs)) {
        next
      }
      if (!identical(.to[[.thN]], 1L)) next # structural theta shared -> scaling not exact
    }
    .nt <- .ini$ntheta[.ini$name == .cov$coef[.r]]
    if (length(.nt) != 1L || is.na(.nt)) {
      next
    }
    # coefficient used elsewhere -> scaling not exact
    if (!identical(.co[[.cov$coef[.r]]], 1L)) {
      next
    }
    .cd <- paste0("THETA_", .nt, "_")
    if (!(.cd %in% fDirs) || .cd %in% .dup) {
      next
    }
    # `etaDir` names the source direction to scale (an eta direction, or a structural-theta
    # direction for an eta-less parameter); the downstream emitter treats both identically.
    .new <- list(etaDir = .ed, scale = .cov$scale[.r])
    if (!is.null(.res[[.cd]])) {
      # same coefficient re-listed identically (bare frame + algebraic frame overlap) -> no-op; a
      # different (etaDir, scale) is a genuine ambiguity (b*cov1 + b*cov2) -> drop, fall back.
      if (identical(.res[[.cd]], .new)) {
        next
      }
      .res[[.cd]] <- NULL
      .dup <- c(.dup, .cd)
      next
    }
    .res[[.cd]] <- .new
  }
  .res
}
#' The covariate-coefficient directions the builder reuses: [.foceiAnalyticCovDirMap()]
#' restricted to subject-constant covariates.
#'
#' The eta-scaling identity holds only for covariates that are constant within each subject
#' (a time-varying covariate makes d(state)/db != cov*d(state)/deta).  The constant-covariate
#' set is computed from the data and stashed on the control by the fit setup; with no set
#' (standalone use) nothing is reused -- the full build is always correct.
#' @param ui model UI
#' @param fDirs candidate directions
#' @return named list as [.foceiAnalyticCovDirMap()]
#' @noRd
.foceiAnalyticCovDirMapConst <- function(ui, fDirs) {
  .covMap <- .foceiAnalyticCovDirMap(ui, fDirs)
  if (length(.covMap) == 0L) {
    return(.covMap)
  }
  .constCovs <- tryCatch(rxode2::rxGetControl(ui, "foceiConstCovs", NULL), error = function(e) NULL)
  .covMap[vapply(
    .covMap,
    function(.m) {
      .e <- str2lang(.m$scale)
      .v <- all.vars(.e)
      length(.v) > 0L && all(.v %in% .constCovs) && !.foceiVaries(.e)
    },
    logical(1)
  )]
}

#' Mu-referenced covariate coefficients on an eta (`cl = exp(tcl + b*cov + eta.cl)`, `cov`
#' subject-constant) that the gradient takes in closed form: every first-order sensitivity of
#' `b` is `cov` times the eta's, so its gradient row and eta-hat response are the eta's
#' mu-row times the subject's `cov`, with no direction of its own.
#' @param ui model UI
#' @return named list `THETA_n_ -> list(etaDir, scale)` (empty when none)
#' @noRd
.foceiMuRefCovScale <- function(ui) {
  # a fit that forms the analytic outer Hessian keeps a direction of its own for each coefficient: the Hessian reads the
  # coefficient's second-order rows, which the closed-form row does not carry
  if (isTRUE(.foceiOuterWantsHessian(ui))) {
    return(list())
  }
  .ini <- ui$iniDf
  .neta <- sum(!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2)
  .cand <- c(paste0("ETA_", seq_len(.neta), "_"), paste0("THETA_", .ini$ntheta[!is.na(.ini$ntheta)], "_"))
  .m <- tryCatch(.foceiAnalyticCovDirMapConst(ui, .cand), error = function(e) list())
  .m <- .m[vapply(.m, function(.x) startsWith(.x$etaDir, "ETA_"), logical(1))]
  # b must act only through that position
  .nm <- .ini$name[match(as.integer(gsub("\\D", "", names(.m))), .ini$ntheta)]
  .m[.foceiNameOccurrence(ui, .nm) == 1L]
}

# Symbols a sensitivity-model expression reads: ETA[1]/THETA[1] spelled as ETA_1_/THETA_1_
.foceiSensVars <- function(e) {
  .t <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", rxode2::rxFromSE(e)))
  all.vars(str2lang(.t))
}
# Why the forward ll() gradient's 3rd-order (eta, eta, dir) states cannot be built, or NULL:
# an eta in any dosing modifier (f/alag/rate/dur), or a direction theta in alag() (the moving
# dose time).  Their dose jumps are not available there.  A theta-only f/rate/dur has zero
# 3rd-order jumps.
.foceiLLFwdDoseWhy <- function(s, dirs) {
  .v <- .foceiAnalyticDoseVars(s)
  for (.n in .v) {
    .e <- get(.n, envir = s) # rxFromSE() is NSE: hand it a plain variable
    .tok <- tryCatch(.foceiSensVars(.e), error = function(e) NULL)
    if (is.null(.tok)) {
      return("an unreadable dosing modifier")
    }
    if (any(grepl("^ETA_[0-9]+_$", .tok))) {
      return("an eta in a dosing modifier (f/alag/rate/dur)")
    }
    if (grepl("^rx_(a?lag)_", .n) && any(.tok %in% dirs)) {
      return("a modeled alag()")
    }
  }
  NULL
}
# Does any state's initial value depend on one of `dirs`?
.foceiIcDependsOn <- function(s, st, dirs) {
  any(vapply(
    st,
    function(.x) {
      .ic <- tryCatch(get(paste0("rx_", .x, "_ini_0__"), s), error = function(e) NULL)
      !is.null(.ic) && tryCatch(any(.foceiSensVars(.ic) %in% dirs), error = function(e) TRUE)
    },
    logical(1)
  ))
}
#' Write the outer model's derivative text from a shared expression graph?
#'
#' The forward outer model (the third-order one of an ll() / Laplace fit above all) repeats the same factors in
#' every sensitivity right-hand side and output line.  With sharing, rxode2 writes each distinct sub-expression once
#' (`rxode2:::.rxSeShare()`) and the text needs no `rxOptExpr()` pass; the values equal the unshared ones to
#' round-off.  Set by `foceiControl(outerShare=)`; a control without it (saem, nlm, vae) does not share.  Needs an
#' rxode2 whose `.rxSens()` takes `share`.
#'
#' A `linCmt()` model keeps the unshared text: the shared writer never makes a temporary of an expression holding a
#' `linCmtB()` call, while `rxOptExpr()` shares the calls that only read the record's state.
#' @param ui model UI holding the fit's control
#' @return logical
#' @noRd
.foceiOuterShare <- function(ui) {
  isTRUE(rxode2::rxGetControl(ui, "outerShare", FALSE)) &&
    !.foceiUsesLinCmt(ui) &&
    "share" %in% names(formals(rxode2::.rxSens)) &&
    exists(".rxSeShare", envir = asNamespace("rxode2"), inherits = FALSE)
}

#' rxode2's shared-expression writer
#' @noRd
.foceiSeShare <- function(...) {
  get(".rxSeShare", envir = asNamespace("rxode2"), inherits = FALSE)(...)
}

#' Sensitivity lines of `.rxSens(share = TRUE)` with each right-hand side replaced by a token
#'
#' rxode2 shares the sub-expressions within one order only; the right-hand sides are read back from the model
#' so that they can be written from one graph with everything else.  Its temporaries are dropped.
#' @param lines character, the lines of one `.rxSens()` call
#' @param s symengine env the call filled
#' @param tok function of an expression giving its token
#' @return the lines
#' @noRd
.foceiShareRetok <- function(lines, s, tok) {
  if (!length(lines)) {
    return(lines)
  }
  vapply(
    strsplit(as.character(lines), "\n", fixed = TRUE),
    function(.l) {
      .l <- .l[!grepl("^rx_expr_s[0-9]+_[0-9]+__~", .l)]
      .w <- grep("^d/dt\\(rx__sens_[^)]*\\)=", .l)
      for (.i in .w) {
        .n <- sub("^d/dt\\(([^)]*)\\)=.*$", "\\1", .l[.i])
        .l[.i] <- paste0("d/dt(", .n, ")=", tok(get(paste0("rx__d_dt_", .n, "__"), envir = s)))
      }
      paste(.l, collapse = "\n")
    },
    ""
  )
}

#' Put the shared text of the tokens into the model lines
#'
#' All expressions are written from one graph, in the order the lines read them, and each temporary goes just
#' before the first line that needs it: rxode2 then leaves those of the output lines out of `dydt()`.
#' @param lines model lines holding `rxShTok<k>q` tokens, each token the end of a line of text
#' @param exprs the tokens' expressions
#' @return the lines, temporaries included
#' @noRd
.foceiShareLines <- function(lines, exprs) {
  lines <- unlist(strsplit(as.character(lines), "\n", fixed = TRUE))
  .w <- grep("rxShTok[0-9]+q$", lines)
  .k <- as.integer(sub("^.*rxShTok([0-9]+)q$", "\\1", lines[.w]))
  .sh <- .foceiSeShare(exprs[.k], prefix = "rx_expr_sf_")
  lines[.w] <- paste0(sub("rxShTok[0-9]+q$", "", lines[.w]), .sh$text)
  # temporaries are numbered in the order they are first read
  .need <- vapply(
    regmatches(lines, gregexpr("rx_expr_sf_[0-9]+__", lines)),
    function(.m) max(0L, as.integer(sub("^rx_expr_sf_([0-9]+)__$", "\\1", .m))),
    integer(1)
  )
  .have <- cummax(.need)
  .from <- c(0L, .have[-length(.have)])
  unlist(Map(function(.l, .a, .b) c(.sh$defs[seq_len(.b - .a) + .a], .l), lines, .from, .have), use.names = FALSE)
}

# Is the model one whose state sensitivities carry more than the right-hand sides, initial values and
# dosing modifiers: a delay(), mtime(), an event-time variable or matExp()/indLin()?
.foceiSensExotic <- function(s) {
  if (length(s$..delayedStates) || length(s$..mtimeOrd) || length(s$..mtimeVars) || length(s$..eventVars)) {
    return(TRUE)
  }
  .mv <- tryCatch(rxode2::rxModelVars(s), error = function(e) NULL)
  is.null(.mv) || (is.list(.mv$indLin) && length(.mv$indLin) == 4L)
}
# The directions among `dirs` that move a state: those some right-hand side, initial value or dosing
# modifier reads.  The others (a residual-error parameter) have no state sensitivity at all.  All of `dirs`
# when that cannot be told (linCmt(), a delay() and the like) or when no direction moves a state.
.foceiStateDirs <- function(ui, s, st, dirs) {
  if (!length(dirs) || !length(st) || .foceiUsesLinCmt(ui) || .foceiSensExotic(s)) {
    return(dirs)
  }
  .nm <- c(paste0("rx__d_dt_", st, "__"), paste0("rx_", st, "_ini_0__"), .foceiAnalyticDoseVars(s))
  .nm <- .nm[vapply(.nm, exists, logical(1), envir = s, inherits = FALSE)]
  .v <- tryCatch(
    unique(unlist(lapply(.nm, function(.n) {
      .e <- get(.n, envir = s) # rxFromSE() is NSE: hand it a plain variable
      .foceiSensVars(.e)
    }))),
    error = function(e) NULL
  )
  .k <- dirs[dirs %in% .v]
  if (is.null(.v) || !length(.k)) dirs else .k
}
#' Residual-error thetas that the model reads besides the variance
#'
#' `cp <- central/v + 0.2*add.sd`, a bias correction `exp(add.sd^2/2)`, the SD in f(), an ODE, an initial value
#' or the time of a switch: such a theta moves the predictions, so it is a structural direction (df/dtheta and
#' dR/dtheta) in every analytic derivative, not a residual one (df/dsigma = 0).  Decided on the expanded model, not
#' on the lines: a parameter read only by lines that no prediction uses stays a residual one.  A fixed one needs no
#' derivative, and an estimated boxCox/yeoJohnson lambda has a direction of its own: neither is listed.
#' @param ui model UI
#' @return their theta numbers
#' @noRd
.foceiResidReadThetas <- function(ui) {
  .ini <- ui$iniDf
  .er <- !is.na(.ini$ntheta) & !is.na(.ini$err) & !(.ini$err %in% c("boxCox", "yeoJohnson"))
  .er <- .ini[which(.er & !.ini$fix), , drop = FALSE]
  if (nrow(.er) == 0L) {
    return(integer(0))
  }
  # no model is loaded unless a line names one outside the error specification
  .end <- seq_along(ui$lstExpr) %in% ui$predDf$line
  .read <- unlist(Map(function(x, end) all.vars(if (end) x[[2L]] else x), ui$lstExpr, .end))
  .th <- as.integer(.er$ntheta[.er$name %in% .read])
  if (length(.th) == 0L) {
    return(.th)
  }
  .v <- tryCatch(
    {
      .s <- .foceiLoadPruneSens(list(ui), linCmtLag = TRUE)
      if (.foceiSensExotic(.s)) {
        NULL
      } else {
        .st <- rxode2::rxStateOde(.s)
        .nm <- c("rx_pred_", paste0("rx__d_dt_", .st, "__"), paste0("rx_", .st, "_ini_0__"), .foceiAnalyticDoseVars(.s))
        # the time of a switch (`t >= 2*add.sd`) is kept apart from the line that reads it
        .ex <- c(mget(.nm[.nm %in% ls(.s, all.names = TRUE)], envir = .s), .s$..tswVal)
        unique(unlist(lapply(.ex, function(.e) .foceiSensVars(.e))))
      }
    },
    error = function(e) NULL
  )
  # a model that cannot be told: a direction with a zero derivative is still exact
  if (is.null(.v)) .th else .th[paste0("THETA_", .th, "_") %in% .v]
}
# Does the installed rxode2 address a symmetric second-order grid in its dose jumps?
.foceiSymDoseOk <- function() {
  is.function(tryCatch(utils::getFromNamespace(".rxEventSensSymLayout", "rxode2"), error = function(e) NULL))
}
# Does rxode2 accept the model's second-order layout with its modeled dose parameters?
.foceiSymGuardOk <- function(model) {
  .g <- tryCatch(utils::getFromNamespace(".rxSensSymmetricGuard", "rxode2"), error = function(e) NULL)
  is.function(.g) && !inherits(try(.g(model), silent = TRUE), "try-error")
}
#' Dosing-modifier variables (`rx_<f|lag|alag|rate|dur>_<state>_`) of a pruned sensitivity env.
#' @param .s pruned sensitivity environment
#' @return character vector of variable names
#' @noRd
.foceiAnalyticDoseVars <- function(.s) {
  grep("^rx_(f|lag|alag|rate|dur)_.+_$", ls(envir = .s, all.names = TRUE), value = TRUE)
}
#' Does the model have modeled dose parameters?  (`..eventVars` holds them before pruning)
#' @param .s pruned sensitivity environment
#' @return logical
#' @noRd
.foceiAnalyticDosed <- function(.s) {
  length(.foceiAnalyticDoseVars(.s)) > 0L || length(get0("..eventVars", envir = .s, inherits = FALSE)) > 0L
}
#' Can the 2nd-order sensitivities use rxode2's symmetric (unordered pair) layout?
#'
#' Modeled dose parameters need an rxode2 that addresses their jumps in that layout.  An `mtime()` or time
#' switch keeps the ordered grid: a moving one gives other values in the two layouts.
#' @param .s pruned sensitivity environment
#' @return logical
#' @noRd
.foceiAnalyticSymOk <- function(.s) {
  # ..mtime also carries rx_time_pk and fixed time switches, which are not jumps
  (!.foceiAnalyticDosed(.s) || .foceiSymDoseOk()) &&
    !any(grepl("^mtime\\(", get0("..mtime", envir = .s, inherits = FALSE))) &&
    !any(vapply(
      c("..mtimeOrd", "..mtimeVars"),
      function(.v) {
        length(get0(.v, envir = .s, inherits = FALSE)) > 0L
      },
      logical(1)
    ))
}
#' The estimated boxCox/yeoJohnson lambdas, by theta number
#'
#' In the order the gradient setup appends their directions (`lamDir`).  Not filtered by the
#' augmented model's directions: the adjoint model carries the eta directions only.
#' @param ui rxode2 ui
#' @return integer theta numbers
#' @noRd
.foceiAnalyticLamThetas <- function(ui) {
  .ini <- ui$iniDf
  .r <- !is.na(.ini$ntheta) & !is.na(.ini$err) & .ini$err %in% c("boxCox", "yeoJohnson") & !.iniIsFixed(.ini, .ini$name)
  sort(as.integer(.ini$ntheta[.r]))
}

.foceiAnalyticAugModelDirs <- function(
  ui,
  dirs,
  order = 2L,
  third = FALSE,
  llik = .foceiOuterLlik(ui),
  minimal = FALSE,
  adj = NULL,
  unify = NULL,
  sym = TRUE
) {
  order <- as.integer(order)
  # the ll() route (third) has its own symmetric layout (.symL below): the minimal grid is for FOCEI / FOCE
  minimal <- isTRUE(minimal) && !isTRUE(third) && order >= 2L && "symmetric" %in% names(formals(rxode2::.rxSens))
  .minAsked <- minimal
  .key <- tryCatch(
    paste0(
      rxUiGet.foceiModelDigest(list(ui)),
      "|",
      paste(dirs, collapse = ","),
      "|o",
      order, # sensitivity tier -> distinct cached model
      "|sk",
      .foceiSigmaSkip(ui), # skip flag -> distinct cached model
      # subject-constant covariate set -> which covariate directions get eta-scaling reuse
      "|cc",
      paste(sort(tryCatch(rxode2::rxGetControl(ui, "foceiConstCovs", NULL), error = function(e) NULL)), collapse = ","),
      "|muext",
      .foceiMuRefExt(ui),
      "|lcn",
      rxode2::rxGetControl(ui, "foceiLinCmtCarryN", 0L),
      if (isTRUE(rxode2::rxGetControl(ui, "foceiLinCmtSsNoGrad", FALSE))) "|ssng",
      if (isTRUE(third) && order >= 2L) "|f3",
      if (isTRUE(llik)) "|llk",
      if (.foceiOuterShare(ui)) "|shr",
      # the log-density partials are shared without it too (see .foceiLapPartials())
      if (isTRUE(llik) && isTRUE(rxode2::rxGetControl(ui, "outerShare", FALSE))) "|shl",
      if (minimal) "|min",
      if (!sym) "|nosym",
      if (minimal && .foceiHessianSweepPlan(ui)$ask) {
        paste0("|hs", .foceiHessianSweepDoses(ui), .foceiHessianSweepRecordTime(ui))
      },
      if (!is.null(adj)) {
        # the facts with their names: the per-compartment dose kinds differ only in which compartment holds them
        .fa <- unlist(adj$facts)
        paste(
          c(
            "|adj",
            adj$adjTheta,
            adj$type,
            adj$scale,
            paste0(names(.fa), "=", .fa),
            adj$focei,
            .foceiAdjointDoseCaps()
          ),
          collapse = ","
        )
      },
      if (!is.null(adj) && !is.null(unify)) paste0("|unify,", paste(unify$lhs, collapse = ",")),
      if (isTRUE(third) && .foceiLapCensOn(ui)) "|cens"
    ),
    error = function(e) NULL
  )
  if (!is.null(.key)) {
    .hit <- get0(.key, envir = .foceiAnalyticAugCache, inherits = FALSE)
    if (!is.null(.hit)) return(.foceiAugControl(.hit, ui))
  }
  .foceiAnalyticNote(NULL)
  .res <- tryCatch(
    {
      # dnorm/t/cauchy on the ll() route: rx_pred_ is the closed-form log-density
      .s <- if (isTRUE(llik)) {
        .foceiWithLlik(.foceiLoadPruneSens(list(ui), linCmtLag = TRUE))
      } else {
        .foceiLoadPruneSens(list(ui), linCmtLag = TRUE)
      }
      .st <- rxode2::rxStateOde(.s)
      .dl <- .foceiFdParams(.s, ui)
      if (.dl$dose) {
        return(.foceiAnalyticNote("a dose the model gives whose amount or time depends on a parameter"))
      }
      if (any(c(paste0("THETA_", .dl$theta, "_"), paste0("ETA_", .dl$eta, "_")) %in% dirs)) {
        return(.foceiAnalyticNote("a delay() duration parameter"))
      }
      # matExp()/indLin(): the base ODEs are materialized into the pruned env (via
      # .rxJacobian -> .rxInjectMatExpOdes) with correct RHS, but rxStateOde() can return
      # them reversed (an indLin() state parses as compartment 1).  The augmented model
      # numbers compartments by first d/dt() appearance, so emitting .baseOde in that
      # reversed order misplaces default dosing (the dose lands in the wrong compartment)
      # and the eta sensitivities collapse.  Reorder source-first, matching the inner model
      # (.rxInjectMatExpDdt / rxUiGet.foceiCmtPreModel).
      .mvS <- rxode2::rxModelVars(.s)
      if (is.list(.mvS$indLin) && length(.mvS$indLin) == 4L) {
        .st <- .rxMatExpStateOrder(.st, ls(envir = .s, all.names = TRUE))
      }
      # Sigma-skip (default ON; foceiControl(sigmaSkip = FALSE) opts out): the residual-error (sigma) directions have
      # df/dsigma=0, so their f-sensitivity columns (f1/f2) and state-sensitivities are all
      # ZERO -- pure wasted compile (each sigma direction costs a full structural parameter's
      # worth of gcc + states).  Build the prediction chain f1/f2 + state sensitivities over
      # the model-affecting directions only (.fDirs); the variance chain still spans EVERY
      # direction (sigma R-derivatives are algebraic, no state chain).  The reader zero-fills
      # the sigma a/A slots (the assembly already treats a=A=Ath=0 for a sigma direction).
      .erN <- ui$iniDf$ntheta[!is.na(ui$iniDf$err) & !(ui$iniDf$err %in% c("boxCox", "yeoJohnson"))]
      .rdTh <- if (isTRUE(llik)) integer(0) else .foceiResidReadThetas(ui)
      .erN <- setdiff(.erN, .rdTh)
      # (not for a closed-form log-density: there rx_pred_ moves with sigma)
      .sigDirs <- if (!isTRUE(llik) && .foceiSigmaSkip(ui)) {
        intersect(dirs, paste0("THETA_", .erN, "_"))
      } else {
        character(0)
      }
      .fDirs <- dirs[!(dirs %in% .sigDirs)]
      # Covariate-coefficient reuse (always on; the subject-constant gate below keeps it exact): a
      # mu-ref covariate direction's sensitivities are the linked eta's scaled by the covariate value,
      # so we build state sensitivities over the model directions .mfDirs only (no covariate-direction
      # ODEs) and emit the covariate columns algebraically below.  The covariate directions stay in the
      # full direction set (.fDirs/dirs/.P2/.P2r/am$cols) so the assembly and FD3 are unchanged -- they
      # read the algebraically-emitted covariate columns like any other.
      .covMap <- .foceiAnalyticCovDirMapConst(ui, .fDirs)
      .constCovs <- tryCatch(rxode2::rxGetControl(ui, "foceiConstCovs", NULL), error = function(e) NULL)
      # extended mu-referencing: thetas whose sensitivities are c(theta, constant covariates) x an eta's
      .covMap <- c(
        .covMap,
        tryCatch(
          .foceiAnalyticMuRefExtDirMap(ui, .s, .st, .fDirs, .covMap, .constCovs),
          error = function(e) list()
        )
      )
      .covDirs <- names(.covMap)
      # covariate coefficients the gradient takes in closed form: only their per-subject scale
      # (an adjoint expansion emits its own scales, rx_cs_<p>_ of .foceiAdjointBody())
      .csMap <- if (is.null(adj)) .foceiMuRefCovScale(ui) else list()
      .csMap <- .csMap[!(names(.csMap) %in% dirs) & vapply(.csMap, function(.m) .m$etaDir %in% dirs, logical(1))]
      .csTh <- as.integer(gsub("\\D", "", names(.csMap)))
      .mfDirs <- .fDirs[!(.fDirs %in% .covDirs)] # directions that get integrated state sensitivities
      # ll() route: a direction no right-hand side, initial value or dosing modifier reads (a residual-error
      # parameter) moves no state, so it gets no state-sensitivity compartment at all; its columns come from
      # the log-density alone.  .tDirs are the directions that do move a state.
      .tDirs <- if (isTRUE(third) && order >= 2L) .foceiStateDirs(ui, .s, .st, .mfDirs) else .mfDirs
      .e3t <- .tDirs[startsWith(.tDirs, "ETA_")]
      rxode2::.rxJacobian(.s, c(.st, .tDirs))
      # 1st-order sensitivities are already expanded for the gradient (free); if
      # unavailable the model is not differentiable, so bail before the 2nd-order build.
      # Gated on there being STATES to expand: a purely algebraic model (no d/dt(), e.g. a
      # generalized ll() endpoint) legitimately has no state sensitivities, and needs none --
      # .g1/.g2 below reduce to plain symbolic derivatives when .st is empty, which is exactly
      # right.  Bailing on the empty expansion made every such model fall back to finite
      # differences.
      .s1 <- .nmRxSens(.s, .tDirs, share = .foceiOuterShare(ui))
      # (dropZeroSens leaves every state out when none of them depends on the directions: that expansion is
      # empty by design, and the symbolic derivatives below are then exact)
      if (length(.st) > 0L && length(.s1) == 0L && !(isTRUE(.s$..nmSensPrune) && length(.s$..sensZero) > 0L)) {
        return(.foceiAnalyticNote("no state sensitivities"))
      }
      # modeled f()/alag()/rate()/dur(): the dose jumps need rxode2 to know the pair layout
      .dosed <- .foceiAnalyticDosed(.s)
      if (.dosed && minimal && !.foceiSymDoseOk()) {
        minimal <- FALSE
      }
      .etaM <- .e3t
      # the full grid (not the minimal one, not ll()) reads each unordered pair once (i before j), so the
      # symmetric layout stores each pair once (.foceiAnalyticSymOk() says when)
      .symF <- sym &&
        !minimal &&
        !isTRUE(third) &&
        order >= 2L &&
        "symmetric" %in% names(formals(rxode2::.rxSens)) &&
        .foceiAnalyticSymOk(.s)
      # stored name of the 2nd-order pair (a, b): the minimal grid keeps a theta first, the etas in order;
      # the symmetric full grid keeps the directions in the order of .tDirs
      .pair2 <- function(.d) {
        if (length(.d) == 2L) {
          if (.symF && match(.d[1L], .tDirs) > match(.d[2L], .tDirs)) {
            .d <- rev(.d)
          } else if (minimal) {
            .ie <- startsWith(.d, "ETA_")
            if ((.ie[1L] && !.ie[2L]) || (all(.ie) && match(.d[1L], .etaM) > match(.d[2L], .etaM))) .d <- rev(.d)
          }
        }
        .d
      }
      .pred <- get("rx_pred_", .s)
      # residual variance rx_r_ (any structure) with its own 1st/2nd sensitivity chains,
      # exactly like the prediction -- so R and dR/ddir, d2R/ddir2 come from the SOLVE
      # (matching the inner ODE model's d(R)/d(eta)); the assembly then treats the
      # transformed prediction f and the variance R as independent solved quantities.
      .rvar <- tryCatch(get("rx_r_", .s), error = function(e) NULL)
      # a time-varying linCmt() slot: the concentration and its direction derivatives
      # come from rxode2lincmt's direction carry, so f and R see it as a symbol
      .lcc <- .foceiOuterLinCmtCarry(ui, .s, .mfDirs, order)
      if (is.character(.lcc)) {
        return(.foceiAnalyticNote(.lcc))
      }
      if (!is.null(.lcc)) {
        .pred <- symengine::subs(symengine::S(.pred), .lcc$call, symengine::S(.lcc$conc))
        if (!is.null(.rvar)) .rvar <- symengine::subs(symengine::S(.rvar), .lcc$call, symengine::S(.lcc$conc))
      }
      # `symengine::S()` on the differentiand, not just the variable: a state
      # whose initial condition is a plain constant (`center(0) <- 0.03`) comes
      # back from the pruned env as an R numeric, and `D()` refuses one.  That
      # refusal used to be swallowed by `.toRx()` below and emitted as the
      # literal symbol `.l` into the model text (#1115).  `S()` is idempotent on
      # a Basic, so this is a no-op for every expression that already worked.
      .Dn <- function(.e, .v) symengine::D(symengine::S(.e), .foceiSEsym(.v))
      # Name of a sensitivity state.  A direction that moves no state has none (zero).  In the symmetric
      # layout (.symL) each unordered set of directions is one state: a direction that is not an eta first,
      # then the etas in order (a theta-theta pair has no state and is never asked for).
      .symL <- FALSE
      .sS <- function(.j, ...) {
        .d <- c(...)
        if (.symL && length(.d) > 1L) {
          .ie <- .d %in% .e3t
          if (sum(!.ie) > 1L) {
            stop("no symmetric sensitivity state for two non-eta directions", call. = FALSE)
          }
          .d <- c(.d[!.ie], .d[.ie][order(match(.d[.ie], .e3t))])
        } else {
          .d <- .pair2(.d)
        }
        paste0("rx__sens_", .j, "_BY_", paste(.d, collapse = "_BY_"), "__")
      }
      .sn1 <- function(.j, ...) {
        if (!all(c(...) %in% .tDirs)) {
          return(symengine::S(0))
        }
        .nmSensSym(.s, .sS(.j, ...))
      }
      # `rxFromSE()` is non-standard-evaluating: handed an argument whose promise
      # errors, it deparses the symbol instead of raising, which silently writes
      # `.l` into the model.  Force it here so a failure upstream is loud.
      .toRx <- function(.l) {
        force(.l)
        rxode2::rxFromSE(.l)
      }
      # Shared text (see .foceiOuterShare()): the heavy expressions (prediction / variance derivatives) are
      # collected as symengine expressions, each right-hand side stays a token until all are written at once
      # from one expression graph, every distinct sub-expression once.
      .shr <- .foceiOuterShare(ui)
      .shBox <- new.env(parent = emptyenv())
      .shBox$expr <- list()
      .toRxS <- function(.l) {
        force(.l)
        if (!.shr) {
          return(rxode2::rxFromSE(.l))
        }
        .shBox$expr[[length(.shBox$expr) + 1L]] <- symengine::S(.l)
        sprintf("rxShTok%dq", length(.shBox$expr))
      }
      # state-sensitivity chains only for model directions .mfDirs (a sigma or covariate-reuse
      # direction contributes no integrated state chain -- sigma has d(state)/dsigma=0, and a
      # covariate direction's columns are emitted by scaling below, not via .g1/.g2).
      .g1 <- function(.ex, .p) {
        .e <- .Dn(.ex, .p)
        if (.p %in% .tDirs) {
          for (.j in .st) {
            .e <- .e + .Dn(.ex, .j) * .sn1(.j, .p)
          }
          if (!is.null(.lcc)) .e <- .e + .Dn(.ex, .lcc$conc) * symengine::S(.lcc$c1[[.p]])
        }
        .e
      }
      .g2 <- function(.ex, .p, .q) {
        .gq <- .g1(.ex, .q)
        .e <- .Dn(.gq, .p)
        if (.p %in% .tDirs) {
          for (.k in .st) {
            .e <- .e + .Dn(.gq, .k) * .sn1(.k, .p)
          }
          if (!is.null(.lcc)) .e <- .e + .Dn(.gq, .lcc$conc) * symengine::S(.lcc$c1[[.p]])
        }
        if (.p %in% .tDirs && .q %in% .tDirs) {
          for (.j in .st) {
            .e <- .e + .Dn(.ex, .j) * .sn1(.j, .p, .q)
          }
          if (!is.null(.lcc)) .e <- .e + .Dn(.ex, .lcc$conc) * symengine::S(.lcc$c2(.p, .q))
        }
        .e
      }
      # Covariate-direction reuse: map a direction to its model substitute (the linked eta for a
      # covariate direction) + scale; emit a 1st/2nd-order line symbolically when it involves only
      # model directions, else algebraically from the (eta-substituted, reordered) model column
      # scaled by the covariate value(s).  `.emitScaled1` does the 1st-order (single-direction)
      # columns; `.emitPair` the 2nd-order (pair) columns.
      .covSub <- function(.d) {
        .m <- .covMap[[.d]]
        if (is.null(.m)) list(d = .d, s = NULL) else list(d = .m$etaDir, s = .m$scale)
      }
      .emitScaled1 <- function(.pre, .suf, .cd) {
        paste0(.pre, .cd, .suf, "=(", .covMap[[.cd]]$scale, ")*", .pre, .covMap[[.cd]]$etaDir, .suf)
      }
      .emitPair <- function(.pre, .i, .j, .symFn, .ord) {
        .si <- .covSub(.i)
        .sj <- .covSub(.j)
        if (is.null(.si$s) && is.null(.sj$s)) {
          return(paste0(.pre, .i, "_", .j, "=", .symFn(.i, .j)))
        }
        .a <- .si$d
        .b <- .sj$d
        if (match(.a, .ord) > match(.b, .ord)) {
          .t <- .a
          .a <- .b
          .b <- .t
        }
        paste0(
          .pre,
          .i,
          "_",
          .j,
          "=",
          paste(sprintf("(%s)", c(.si$s, .sj$s)), collapse = "*"),
          "*",
          .pre,
          .a,
          "_",
          .b,
          # a theta-dependent scale adds (dc_i/dtheta_j) * f1
          .foceiMuRefExtCurvTerm(.covMap, .i, .j, sub("2_$", "1_", .pre))
        )
      }
      # ll() endpoint (third): the log-density L = G(u) is carried as its few arguments u with their
      # derivatives to order 3 and the partials of G; C++ (`foceiLapChain`) forms the order-2 and
      # order-3 derivatives of L by the chain rule.  Declined (old expanded rx_f2_/rx_f3_ lines) for a
      # linCmt() carry, a log-density that does not split, or a covariate-reuse direction on which a
      # u does not follow its eta's column.
      .lapU <- NULL
      .ne <- sum(startsWith(dirs, "ETA_"))
      if (isTRUE(third) && order >= 2L && is.null(.lcc) && .ne > 0L && all(startsWith(dirs[seq_len(.ne)], "ETA_"))) {
        .lapU <- tryCatch(
          {
            .sp <- .foceiLapCensNodes(
              .foceiLapSplit(
                .pred,
                c(.st, dirs),
                preds = .foceiEndpointPreds(ui, .s),
                states = .st,
                cmts = .foceiEndpointCmts(ui)
              ),
              ui,
              .s,
              c(.st, dirs)
            )
            for (.cd in if (is.null(.sp)) character(0) else .covDirs) {
              .m <- .covMap[[.cd]]
              .sc <- .m$scaleSE
              if (is.null(.sc)) {
                .scTxt <- .m$scale # rxToSE() is NSE: a plain variable
                .sc <- .foceiSEparse(rxode2::rxToSE(.scTxt))
              }
              for (.nd in .sp$nodes) {
                .dd <- symengine::expand(.Dn(.nd, .cd) - .sc * .Dn(.nd, .m$etaDir))
                if (!.rxFoceiCarryIsZero(.dd)) {
                  .sp <- NULL
                }
                if (is.null(.sp)) break
              }
              if (is.null(.sp)) break
            }
            .sp
          },
          error = function(e) NULL
        )
      }
      # Symmetric layout of the ll() chain-rule route: the gradient reads x, x_a for every state direction,
      # x_ab for (eta, any direction) and x_abc for (eta, eta, any direction), each unordered index once.  Taken
      # when the build has none of the following, which keep the full ordered layout: a modeled dosing
      # parameter (f/alag/rate/dur: their jump sensitivities address the ordered layout), a linCmt()
      # carry, a delay(), mtime() or event-time variable, matExp()/indLin(), and a log-density that does not split.
      .symL <- !is.null(.lapU) &&
        order >= 2L &&
        length(.e3t) > 0L &&
        length(.st) > 0L &&
        is.null(.lcc) &&
        !.foceiUsesLinCmt(ui) &&
        !length(.foceiAnalyticDoseVars(.s)) &&
        !.foceiSensExotic(.s)
      # the ll() route reads no variance chain (rx_pred_ is the log-density), so it is not built
      if (.symL) {
        .rvar <- NULL
      }
      # 2nd order (model f-directions only): the expensive expansion.  order = 1 skips it
      # entirely -- no 2nd-order state-sensitivity compartments, no f2/rvar2 chains.
      .s2 <- if (order < 2L) {
        character(0)
      } else if (.symL) {
        .nmRxSens(.s, .tDirs, .e3t, symmetric = TRUE, share = .foceiOuterShare(ui))
      } else if (minimal) {
        # minimal grid: the gradient kernel reads only S_eta,dir, so integrate the eta x dir pairs
        # (eta-eta once, theta-eta once) instead of the full ordered d x d grid
        .nmRxSens(.s, c(.etaM, setdiff(.tDirs, .etaM)), .etaM, symmetric = TRUE, share = .foceiOuterShare(ui))
      } else {
        .nmRxSens(.s, .tDirs, .tDirs, symmetric = .symF, share = .foceiOuterShare(ui))
      }
      # f2_i_j == f2_j_i, so only the i<=j triangle is differentiated/compiled (~2x off
      # the dominant model-build cost); the reader mirrors A[,i,j]=A[,j,i].
      .P2 <- expand.grid(i = .fDirs, j = .fDirs, stringsAsFactors = FALSE) # prediction f2: f-directions only
      .P2 <- .P2[match(.P2$i, .fDirs) <= match(.P2$j, .fDirs), , drop = FALSE]
      .P2r <- expand.grid(i = dirs, j = dirs, stringsAsFactors = FALSE) # variance rvar2: every direction
      .P2r <- .P2r[match(.P2r$i, dirs) <= match(.P2r$j, dirs), , drop = FALSE]
      # order = 1: no 2nd-order pairs at all -- empties .fL2/.rL2, the 2nd-order IC block,
      # and cols$f2/cols$rvar2, so the reader zero-fills A/AR.
      if (order < 2L) {
        .P2 <- .P2[0L, , drop = FALSE]
        .P2r <- .P2r[0L, , drop = FALSE]
      }
      # symmetric layout: only the pairs with an eta (a covariate direction counts as its eta) are needed;
      # a (theta, theta) pair has no state and no consumer
      if (.symL) {
        .effD <- function(.d) {
          vapply(.d, function(.x) if (is.null(.covMap[[.x]])) .x else .covMap[[.x]]$etaDir, "")
        }
        .P2 <- .P2[startsWith(.effD(.P2$i), "ETA_") | startsWith(.effD(.P2$j), "ETA_"), , drop = FALSE]
      } else if (minimal) {
        # only pairs with an eta are integrated/read; the reader zero-fills the rest
        .P2 <- .P2[startsWith(.P2$i, "ETA_") | startsWith(.P2$j, "ETA_"), , drop = FALSE]
        .P2r <- .P2r[startsWith(.P2r$i, "ETA_") | startsWith(.P2r$j, "ETA_"), , drop = FALSE]
      }
      # model directions first (they define the columns the covariate columns scale), covariate
      # directions after -- rxode2 evaluates assignments in order.
      # (an ll() chain-rule build writes them from the chain below)
      .fL1 <- if (!is.null(.lapU)) {
        character(0)
      } else {
        c(
          vapply(.mfDirs, function(.p) paste0("rx_f1_", .p, "=", .toRxS(.g1(.pred, .p))), character(1)),
          vapply(.covDirs, function(.cd) .emitScaled1("rx_f1_", "", .cd), character(1))
        )
      }
      .p2mod <- !(.P2$i %in% .covDirs) & !(.P2$j %in% .covDirs)
      .fL2 <- if (!is.null(.lapU)) {
        character(0)
      } else {
        c(
          vapply(
            which(.p2mod),
            function(.r) .emitPair("rx_f2_", .P2$i[.r], .P2$j[.r], function(.a, .b) .toRxS(.g2(.pred, .a, .b)), .fDirs),
            character(1)
          ),
          vapply(which(!.p2mod), function(.r) .emitPair("rx_f2_", .P2$i[.r], .P2$j[.r], NULL, .fDirs), character(1))
        )
      }
      # The forward ll() gradient's exact dH/dX: the 3rd-order block d3 ll/(deta deta ddir)
      # through forward 3rd-order (eta, eta, dir) states.  Left out (dH/dX is then differenced)
      # when an eta or an alag() direction sits in a dosing modifier (the dose jumps of the
      # 3rd-order states are not available there) or when an initial condition depends on a
      # direction.  A linCmt() has no third derivatives: rxode2's derivative of its second-order
      # read is a finite difference of a read that does not depend on the call's arguments, i.e.
      # 0, so the block would silently miss the terms of the third derivative of the concentration.
      .s3 <- character(0)
      .P3 <- NULL
      .f3L <- character(0)
      .e3 <- .mfDirs[startsWith(.mfDirs, "ETA_")]
      if (
        isTRUE(third) &&
          order >= 2L &&
          length(.e3) &&
          !.foceiUsesLinCmt(ui) &&
          is.null(.foceiLLFwdDoseWhy(.s, .mfDirs)) &&
          (!is.null(.lapU) || !.foceiIcDependsOn(.s, .st, .mfDirs))
      ) {
        .k3 <- c(.e3, setdiff(.mfDirs, .e3))
        .s3 <- if (!length(.e3t)) {
          character(0)
        } else if (.symL) {
          .nmRxSens(.s, .tDirs, .e3t, .e3t, symmetric = TRUE, share = .foceiOuterShare(ui))
        } else {
          .nmRxSens(.s, .e3t, .e3t, c(.e3t, setdiff(.tDirs, .e3t)), share = .foceiOuterShare(ui))
        }
        .P3 <- expand.grid(i = .e3, j = .e3, k = .k3, stringsAsFactors = FALSE)
        .o3 <- function(.v) match(.v, .k3)
        .P3 <- .P3[.o3(.P3$i) <= .o3(.P3$j) & .o3(.P3$j) <= .o3(.P3$k), , drop = FALSE]
        .g3 <- function(.ex, .p, .q, .r) {
          .e2 <- .g2(.ex, .p, .q)
          .e <- .Dn(.e2, .r)
          for (.j in .st) {
            .e <- .e + .Dn(.e2, .j) * .sn1(.j, .r)
            for (.a in .e3t) {
              .e <- .e + .Dn(.e2, .sS(.j, .a)) * .sn1(.j, .a, .r)
              for (.b in .e3t) {
                # symmetric layout: x_ab is one state, counted once
                if (.symL && match(.b, .e3t) < match(.a, .e3t)) {
                  next
                }
                .e <- .e + .Dn(.e2, .sS(.j, .a, .b)) * .sn1(.j, .a, .b, .r)
              }
            }
          }
          .e
        }
        .f3L <- if (is.null(.lapU)) {
          vapply(
            seq_len(nrow(.P3)),
            function(.r) {
              sprintf(
                "rx_f3_%s_%s_%s=%s",
                .P3$i[.r],
                .P3$j[.r],
                .P3$k[.r],
                .toRxS(.g3(.pred, .P3$i[.r], .P3$j[.r], .P3$k[.r]))
              )
            },
            character(1)
          )
        } else {
          character(0)
        }
        .nP3m <- nrow(.P3)
        # a covariate-reuse direction's d3 ll/(deta deta dcov) is its eta's column times the
        # covariate (as .emitPair at 2nd order), after the columns it reads
        .cv3 <- .covDirs[vapply(.covDirs, function(.cd) .covMap[[.cd]]$etaDir %in% .e3, logical(1))]
        if (length(.cv3)) {
          .Pc <- expand.grid(i = .e3, j = .e3, k = .cv3, stringsAsFactors = FALSE)
          .Pc <- .Pc[.o3(.Pc$i) <= .o3(.Pc$j), , drop = FALSE]
          .cv3L <- function(.pre) {
            vapply(
              seq_len(nrow(.Pc)),
              function(.r) {
                .m <- .covMap[[.Pc$k[.r]]]
                .t <- c(.Pc$i[.r], .Pc$j[.r], .m$etaDir)
                .t <- .t[order(.o3(.t))]
                sprintf(
                  "%s%s_%s_%s=(%s)*%s%s_%s_%s",
                  .pre,
                  .Pc$i[.r],
                  .Pc$j[.r],
                  .Pc$k[.r],
                  .m$scale,
                  .pre,
                  .t[1L],
                  .t[2L],
                  .t[3L]
                )
              },
              character(1)
            )
          }
          if (is.null(.lapU)) {
            .f3L <- c(.f3L, .cv3L("rx_f3_"))
          }
          .P3 <- rbind(.P3, .Pc)
        }
      }
      # The chain-rule inputs of an ll() endpoint (see .lapU): u, its derivatives, the partials of G.
      .lapL <- character(0)
      .lapCols <- NULL
      if (!is.null(.lapU)) {
        .nA <- length(.lapU$syms)
        .triv <- vapply(
          .lapU$nodes,
          function(.n) symengine::get_type(.n) == "Symbol" && symengine::get_str(.n) %in% dirs,
          logical(1)
        )
        .p2m <- !(.P2$i %in% .covDirs) & !(.P2$j %in% .covDirs)
        for (.i in seq_len(.nA)) {
          .nd <- .lapU$nodes[[.i]]
          # the censoring arguments are read as value columns (cols$lap$cens), so they stay output columns
          .lapL <- c(.lapL, paste0(.lapU$syms[.i], if (.i %in% .lapU$cens) " = " else " ~ ", .toRx(.nd)))
          .p1 <- paste0("rx_u", .i, "f1_")
          if (.triv[.i]) {
            .lapL <- c(.lapL, paste0(.p1, symengine::get_str(.nd), "=1"))
            next
          }
          .p2 <- paste0("rx_u", .i, "f2_")
          .ndPw <- .foceiPw(.nd)
          .lapL <- c(
            .lapL,
            vapply(
              .mfDirs,
              function(.p) paste0(.p1, .p, "=", .foceiPwApply(.ndPw, function(.e) .g1(.e, .p), .toRx)),
              character(1)
            ),
            vapply(.covDirs, function(.cd) .emitScaled1(.p1, "", .cd), character(1)),
            vapply(
              which(.p2m),
              function(.r) {
                .emitPair(
                  .p2,
                  .P2$i[.r],
                  .P2$j[.r],
                  function(.a, .b) .foceiPwApply(.ndPw, function(.e) .g2(.e, .a, .b), .toRx),
                  .fDirs
                )
              },
              character(1)
            ),
            vapply(which(!.p2m), function(.r) .emitPair(.p2, .P2$i[.r], .P2$j[.r], NULL, .fDirs), character(1))
          )
          if (!is.null(.P3)) {
            .lapL <- c(
              .lapL,
              vapply(
                seq_len(.nP3m),
                function(.r) {
                  sprintf(
                    "rx_u%df3_%s_%s_%s=%s",
                    .i,
                    .P3$i[.r],
                    .P3$j[.r],
                    .P3$k[.r],
                    .foceiPwApply(.ndPw, function(.e) .g3(.e, .P3$i[.r], .P3$j[.r], .P3$k[.r]), .toRx)
                  )
                },
                character(1)
              ),
              if (length(.cv3)) .cv3L(paste0("rx_u", .i, "f3_"))
            )
          }
        }
        # a zero derivative is no column (the tables read it as zero); covariate-reuse lines read their eta's column
        if (!length(.covDirs)) {
          .lapL <- .lapL[!grepl("^rx_u[0-9]+f[123]_.*=0$", .lapL)]
        }
        # the symmetric layout reads the second partials of G with an eta-moving argument and the third ones with
        # two (see .foceiLapPartials); the partials of the residual-error arguments among themselves are not read
        .mv <- if (.symL) {
          .have0 <- sub("=.*$", "", .lapL)
          vapply(
            seq_len(.nA),
            function(.i) any(paste0("rx_u", .i, "f1_", c(.mfDirs[startsWith(.mfDirs, "ETA_")], .covDirs)) %in% .have0),
            logical(1)
          )
        }
        .lp <- .foceiLapPartials(
          .lapU,
          if (is.null(.P3)) 2L else 3L,
          .toRx,
          moving = .mv,
          share = isTRUE(rxode2::rxGetControl(ui, "outerShare", FALSE))
        )
        .lapCols <- .foceiLapCols(.nA, dirs, .ne, .P2, .P3, sub("=.*$", "", .lapL), names(.lp), .triv)
        .lapCols$cens <- .lapU$syms[.lapU$cens]
        if (length(.lapU$censAux)) {
          .lapL <- c(.lapL, paste0(names(.lapU$censAux), "=", vapply(.lapU$censAux, .toRx, character(1))))
          .lapCols$censAux <- names(.lapU$censAux)
        }
        .lapL <- c(.lapL, attr(.lp, "defs"), paste0(names(.lp), "=", .lp))
        # the first derivative of the log-density is the same chain: sum_k G_k u_k,p (a covariate direction
        # keeps its scaled line, written after the lines of the model directions it reads)
        .have <- sub("=.*$", "", .lapL)
        .lapL <- c(
          .lapL,
          vapply(
            .mfDirs,
            function(.p) {
              .k <- which(
                paste0("rx_Lp1_", seq_len(.nA), "_") %in%
                  names(.lp) &
                  paste0("rx_u", seq_len(.nA), "f1_", .p) %in% .have
              )
              paste0(
                "rx_f1_",
                .p,
                "=",
                if (length(.k)) paste0("rx_Lp1_", .k, "_*rx_u", .k, "f1_", .p, collapse = "+") else "0"
              )
            },
            character(1)
          ),
          vapply(.covDirs, function(.cd) .emitScaled1("rx_f1_", "", .cd), character(1))
        )
      }
      # Variance rx_r_ and its 1st/2nd direction sensitivities.  The `rx_..._` naming
      # matters: rxode2 keeps a constant assignment to an `rx_<name>_` variable as a
      # real lhs output column (like the inner model's rx__sens_*), whereas a plainly
      # named `x = <constant>` would be parsed as an initial value and drop out of the
      # solve.  So a constant sensitivity (e.g. d(R)/d(eta)=0 for additive error) still
      # comes back as a column of that constant -- no special-casing needed.
      .rvarL <- character(0)
      if (!is.null(.rvar)) {
        .rL1 <- c(
          vapply(
            dirs[!(dirs %in% .covDirs)],
            function(.p) paste0("rx_rvar1_", .p, "=", .toRxS(.g1(.rvar, .p))),
            character(1)
          ),
          vapply(.covDirs, function(.cd) .emitScaled1("rx_rvar1_", "", .cd), character(1))
        )
        .pr2mod <- !(.P2r$i %in% .covDirs) & !(.P2r$j %in% .covDirs)
        .rL2 <- c(
          vapply(
            which(.pr2mod),
            function(.r) {
              .emitPair("rx_rvar2_", .P2r$i[.r], .P2r$j[.r], function(.a, .b) .toRxS(.g2(.rvar, .a, .b)), dirs)
            },
            character(1)
          ),
          vapply(which(!.pr2mod), function(.r) .emitPair("rx_rvar2_", .P2r$i[.r], .P2r$j[.r], NULL, dirs), character(1))
        )
        .rvarL <- c(paste0("rx_rvarf_=", .toRxS(.rvar)), .rL1, .rL2)
      }
      # Residual-variance sigma sensitivities: for each error parameter the variance R
      # depends on (an error-model theta appearing in rx_r_), emit dR/dsigma
      # (rx_rsig_<n>_), its direction sensitivity d2R/(dsigma ddir) (rx_rsig1_<n>_<dir>)
      # and the sigma-pair 2nd derivative d2R/(dsigma dsigma') (rx_rsig2_<n>_<n'>).  In
      # the (f,R) assembly a sigma is a pseudo-direction with df/dsigma=0 and dR/dsigma
      # from here, so every parameter contracts through the same rho(f,R) machinery.
      .sigTh <- integer(0)
      .sigL <- character(0)
      if (!is.null(.rvar)) {
        .rvarStr <- as.character(.rvar)
        .erTh <- setdiff(ui$iniDf$ntheta[!is.na(ui$iniDf$err)], .rdTh)
        .frTh <- suppressWarnings(unique(as.integer(sub(
          "THETA_([0-9]+)_",
          "\\1",
          regmatches(.rvarStr, gregexpr("THETA_[0-9]+_", .rvarStr))[[1]]
        ))))
        # An ESTIMATED boxCox/yeoJohnson lambda is an error theta that occupies a sigma
        # slot in the parameter accounting, but rx_r_ never mentions it (dR/dlambda = 0 --
        # the transform moves f and the DV, not the variance).  The intersection above
        # therefore dropped it, leaving nsg = 2 sigma directions against ONE emitted
        # rx_rsig_ column, and the pooled kernel threw
        #   copy into submatrix: incompatible matrix dimensions: 11x2 and 11x1
        # which the bare catch(...) in analyticOuterGradDirect swallowed into a silent
        # "grad: fd".  Emit the full sigma set instead: dR/dlambda is identically zero, and
        # an `rx_rsig_<n>_ = 0` still comes back as a real solve column (the rx_<name>_
        # naming rule -- see CLAUDE.md), so the column count matches the direction count and
        # the zero contributes nothing.  Lambda's real gradient still arrives through its
        # theta direction and the -2*jacSum Jacobian term, unchanged.
        .li <- ui$iniDf
        .lamTh <- .li$ntheta[!is.na(.li$ntheta) & !is.na(.li$err) & !.li$fix & .li$err %in% c("boxCox", "yeoJohnson")]
        # a mu-ref theta that reuses its eta's direction but also enters rx_r_: its explicit
        # term D(R, theta) - D(R, eta) is a residual slot the gradient adds to its row
        .rOnly <- if (isTRUE(llik)) character(0) else .foceiMuRefROnly(ui, .s)
        .rOnly <- .rOnly[!(names(.rOnly) %in% dirs) & .rOnly %in% dirs]
        .sigTh <- sort(union(union(intersect(.erTh, .frTh), .lamTh), as.integer(gsub("\\D", "", names(.rOnly)))))
        for (.n in .sigTh) {
          .sg <- paste0("THETA_", .n, "_")
          .dRs <- .Dn(.rvar, .sg)
          if (.sg %in% names(.rOnly)) {
            .dRs <- .dRs - .Dn(.rvar, .rOnly[[.sg]])
          }
          .sigL <- c(
            .sigL,
            paste0("rx_rsig_", .n, "_=", .toRxS(.dRs)),
            vapply(
              dirs[!(dirs %in% .covDirs)],
              function(.p) paste0("rx_rsig1_", .n, "_", .p, "=", .toRxS(.g1(.dRs, .p))),
              character(1)
            ),
            vapply(.covDirs, function(.cd) .emitScaled1(paste0("rx_rsig1_", .n, "_"), "", .cd), character(1)),
            vapply(
              .sigTh[.sigTh >= .n],
              function(.n2) {
                paste0("rx_rsig2_", .n, "_", .n2, "=", .toRxS(.Dn(.dRs, paste0("THETA_", .n2, "_"))))
              },
              character(1)
            )
          )
        }
      }
      # Transform-of-both-sides parameters (rx_yj_/rx_lambda_/rx_low_/rx_hi_): emit copies
      # so the DV can be transformed in R (y = tbs(DV)) the same way the inner model does.
      .tvarL <- character(0)
      .hasTrans <- FALSE
      # none for a closed-form log-density: it transforms DV and f itself, and rx_predf_
      # is not a prediction the C++ clamp check could invert
      for (.tv in if (isTRUE(llik)) character(0) else c("yj", "lambda", "low", "hi")) {
        .tval <- tryCatch(get(paste0("rx_", .tv, "_"), .s), error = function(e) NULL)
        if (!is.null(.tval)) .tvarL <- c(.tvarL, paste0("rx_t", .tv, "_=", .toRx(.tval)))
      }
      .hasTrans <- length(.tvarL) > 0L && !identical(as.character(ui$predDf$transform), "untransformed")
      # d lambda / d (each estimated lambda) per row: which estimated lambda, if any, transforms that row
      .lamD <- character(0)
      if (.hasTrans) {
        .lamTh <- .foceiAnalyticLamThetas(ui)
        .lamV <- tryCatch(get("rx_lambda_", .s), error = function(e) NULL)
        if (length(.lamTh) && !is.null(.lamV)) {
          .lamD <- paste0("rx_tlamd", .lamTh, "_")
          .tvarL <- c(
            .tvarL,
            paste0(.lamD, "=", vapply(.lamTh, function(.n) .toRx(.Dn(.lamV, paste0("THETA_", .n, "_"))), ""))
          )
        }
      }
      .baseOde <- vapply(
        .st,
        function(.x) paste0("d/dt(", .x, ")=", .toRxS(get(paste0("rx__d_dt_", .x, "__"), .s))),
        character(1)
      )
      # State initial conditions (state(0) <- expr).  Emit the base IC AND its
      # per-direction 1st/2nd-order sensitivity-compartment ICs -- otherwise the
      # augmented model starts every state (and sensitivity compartment) at 0,
      # which for a model whose prediction is driven by a parameter-dependent IC
      # (e.g. y(0) <- exp(ta), or a DDE history amplitude) makes f -- and every
      # residual-weighted covariance term -- badly wrong.  The IC is a function of
      # parameters/covariates evaluated at t=0 (before integration), so its
      # direction derivatives are direct partials (no state-sensitivity chain).
      # Compartments whose IC .rxSens already emitted (e.g. the DDE delay-sensitivity
      # augmentation writes the sensitivity-compartment histories/ICs itself); skip
      # those to avoid a duplicate `cmt(0)=` assignment.
      # as.character(): with no ODE states .rxSens returns an empty LIST, not an empty
      # character vector, and strsplit() rejects it ("non-character argument").
      .icDone <- trimws(sub(
        "\\(0\\)=.*$",
        "",
        grep("\\(0\\)=", unlist(strsplit(as.character(c(.s1, .s2, .s3)), "\n")), value = TRUE)
      ))
      .emitIc <- function(.cmt, .expr) {
        .txt <- .toRx(.expr)
        if (.cmt %in% .s$..sensZero && !identical(.txt, "0")) {
          stop("pruned sensitivity with a nonzero initial value", call. = FALSE)
        }
        if (identical(.txt, "0") || .cmt %in% .icDone) {
          character(0)
        } else {
          paste0(.cmt, "(0)=", .txt)
        }
      }
      .icL <- character(0)
      for (.x in .st) {
        .ic <- tryCatch(get(paste0("rx_", .x, "_ini_0__"), .s), error = function(e) NULL)
        if (is.null(.ic)) {
          next
        }
        if (!(.x %in% .icDone)) {
          .icL <- c(.icL, paste0(.x, "(0)=", .toRx(.ic)))
        } # base state IC
        # only model directions have sensitivity compartments (covariate directions are emitted by
        # scaling, so their IC contribution is already in the scaled eta columns -- emitting a
        # phantom rx__sens_..._BY_<covDir>_(0)= for a non-existent compartment would break the model).
        for (.p in .tDirs) {
          .icL <- c(.icL, .emitIc(paste0("rx__sens_", .x, "_BY_", .p, "__"), .Dn(.ic, .p)))
        }
        .p2m <- which(!(.P2$i %in% .covDirs) & !(.P2$j %in% .covDirs))
        for (.r in .p2m) {
          if (!all(c(.P2$i[.r], .P2$j[.r]) %in% .tDirs) || (.symL && !any(c(.P2$i[.r], .P2$j[.r]) %in% .e3t))) {
            next
          }
          .icL <- c(
            .icL,
            .emitIc(.sS(.x, .P2$i[.r], .P2$j[.r]), .Dn(.Dn(.ic, .P2$i[.r]), .P2$j[.r]))
          )
        }
      }
      # Dosing modifiers (bioavailability f(), lag()/alag(), rate(), dur()) live in the
      # pruned env as rx_<mod>_<state>_ and are NOT part of rx__d_dt_*.  Emit them so the
      # augmented model doses correctly AND so eventSens="jump" (below) fills the analytic
      # dose-parameter ("jump") sensitivities for the rx__sens_* compartments -- otherwise
      # a modeled dosing parameter's sensitivity is silently zero.
      .dosVars <- .foceiAnalyticDoseVars(.s)
      .dose <- vapply(
        .dosVars,
        function(.v) {
          .m <- regmatches(.v, regexec("^rx_(f|lag|alag|rate|dur)_(.+)_$", .v))[[1]]
          .fun <- if (.m[2L] == "lag") "alag" else .m[2L] # rxode2 stores lag() as alag()
          paste0(.fun, "(", .m[3L], ")=", .toRx(get(.v, envir = .s)))
        },
        character(1)
      )
      # DDE non-constant delay() pre-history: base past(state,tau)<-expr + the
      # per-sensitivity-compartment 1st/2nd-order histories that .rxSens()
      # accumulated as a side effect of the .s1/.s2 calls above (rxode2's
      # .rxDelaySensAugment/.rxDelaySensAugment2).  Spliced after all d/dt +
      # sensitivity-ODE declarations so the referenced state/sens compartments
      # are already defined -- same convention as .rxFinalizeInner (focei.R).
      # NULL (no delay()) for ordinary models.
      .pastLines <- .s$..pastLines
      if (is.null(.pastLines)) {
        .pastLines <- character(0)
      }
      .predfL <- paste0("rx_predf_=", .toRxS(.pred))
      # shared text: the right-hand sides join the output lines in one expression graph, so a factor shared by
      # the model's ODEs, the sensitivity ODEs and the outputs is computed once per call.  (rxode2 writes these
      # unshared, with terms of their own, for a delay() or a modeled alag() moving tad().)
      if (.shr && is.null(get0("..tlSens", envir = .s)) && !length(.s$..delayedStates)) {
        .s1 <- .foceiShareRetok(.s1, .s, .toRxS)
        .s2 <- .foceiShareRetok(.s2, .s, .toRxS)
        .s3 <- .foceiShareRetok(.s3, .s, .toRxS)
      }
      .lines <- c(
        .baseOde,
        .dose,
        .s1,
        .s2,
        .s3,
        .icL,
        .pastLines,
        .lcc$lines,
        .foceiLinCmtCarryPad(ui, .s),
        .predfL,
        .fL1,
        .fL2,
        .f3L,
        .lapL,
        .rvarL,
        .sigL,
        .tvarL,
        if (length(.csMap)) paste0("rx_cs_", .csTh, "_=", vapply(.csMap, function(.m) .m$scale, ""))
      )
      if (.shr && length(.shBox$expr) > 0L) {
        .lines <- .foceiShareLines(.lines, .shBox$expr)
      }
      .modTxt <- paste(.lines, collapse = "\n")
      # shared text writes `pi` as M_PI (.nlmixr2estRxode2()); the reverse routes read this text before that
      if (.shr) {
        .modTxt <- .nlmixr2estModelPi(.modTxt)
        .dose <- vapply(.dose, .nlmixr2estModelPi, character(1))
      }
      # the sweep Hessian's companion of the minimal model
      # (a modeled dosing modifier keeps the full grid; the sweep then runs on it: its z is the leading block there too)
      .hsWhy <- .hs <- NULL
      if ((minimal || (.minAsked && .dosed)) && .foceiHessianSweepPlan(ui)$ask) {
        .mt <- as.character(.s$..mtime)
        .hsTxt <- .foceiAdjointMtimeInline(.modTxt, .mt)
        .hsWhy <- .foceiHessianSweepTimeWhy(ui, .hsTxt, .mt)
        if (is.null(.hsWhy) && identical(.foceiHessianSweepCurv(.covMap, .fDirs), NA)) {
          .hsWhy <- "an extended mu-referenced scale that reads a theta and a covariate is not covered by the sweep"
        }
        if (is.null(.hsWhy)) {
          .hs <- tryCatch(
            .foceiHessianSweepBody(
              .hsTxt,
              .st,
              .mfDirs,
              .fDirs,
              .covMap,
              .sigTh,
              .foceiHessianSweepDoses(ui)
            ),
            error = function(e) NULL
          )
        }
      }
      # adjointGrad: the first-order model becomes its adjoint expansion
      .adj <- NULL
      if (!is.null(adj)) {
        .adj <- .foceiAdjointBody(.modTxt, .st, .mfDirs, .dose, .pastLines, adj, as.character(.s$..mtime))
        if (is.character(.adj)) {
          return(.foceiAnalyticNote(.adj))
        }
        .modTxt <- .adj$text
        .adj$text <- NULL
      }
      .modTxt <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", .modTxt)
      .modTxt <- gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .modTxt)
      # Optimize common subexpressions exactly once: the augmented text is built from
      # symengine (no rx_expr_ temporaries), and re-optimizing optimized text can
      # make old and new temporaries collide.  rxOptExpr() chunks large models.
      # Shared text needs no pass, but its adjoint expansion does: the reverse lines are not shared.
      .cores <- .optExprCores(ui)
      if (isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE)) && (!.shr || !is.null(.adj))) {
        .modTxt <- tryCatch(
          rxode2::rxOptExpr(.modTxt, "FOCEi outer gradient model", parallel = .cores),
          error = function(e) .modTxt
        )
      }
      # Declare the theta/eta inputs AND the model covariates up front (param()) so the
      # solve parameter order is fixed and positional.  Reuse .uiGetThetaEtaParams -- the
      # SAME theta/eta/covariate ordering the inner sensitivity model uses -- so the
      # augmented outer/analytic model's parameter order matches the inner problem
      # exactly (thetas in ntheta order, etas in neta order, then covariates).
      .param <- .uiGetThetaEtaParams(ui, TRUE) # params(THETA[1], .., ETA[1], .., covs)
      .param <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .param))
      # Same compartment/endpoint prologue and epilogue the inner, predOnly and predNoLhs
      # models get from .toRx (which pastes toRxParam + body + toRxDvidCmt).  This model
      # builds its own text and calls .nlmixr2estRxode2 directly, so without this it was
      # the only peer with no cmt() pins and an EMPTY dvid, i.e. a different endpoint
      # contract from every model it shares the solve pool with.  Aligning it is right on
      # its own terms and is a prerequisite for ever pooling a multi-endpoint model.
      #
      # It is NOT sufficient, and multi-endpoint models still do not pool (see the
      # outerPoolOk gate in focei.R).  The endpoint cmt() is only legal AFTER the d/dt
      # block, so it is numbered after that model's generated sensitivity states -- 5/6
      # for the 4-state inner model, 63/64 for this 62-state one.  CMT reaches a model as
      # that solve-compartment index (measured: par_ptr last slot, 5 vs 63), so peers whose
      # state counts differ cannot share one translated event table and both resolve their
      # `CMT ==` endpoint switch.  Single-endpoint models have no switch, which is the only
      # reason they pool safely today.
      #
      # Verified neutral where it does apply: single-endpoint theo_sd fast=TRUE still pools
      # (pool = outer), still takes the analytic gradient, objf 133.654382798 against
      # fast=FALSE's 133.654382066.
      .cmtPre <- ui$foceiCmtPreModel
      # mtime() lines ride with the prologue (#919), so they are not in the text
      # rxOptExpr() sees -- it cannot parse them and would decline to optimize the
      # whole augmented model.  Renamed to match this model's THETA_#_/ETA_#_ form.
      .mtime <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .mtimeLinesStr(.s)))
      .cmtPre <- .addPreModelLines(.cmtPre, ui$interpLinesStr, .mtime)
      .epi <- .foceiToCmtLinesAndDvid(ui)
      .head <- c(.param, .cmtPre, .modTxt)
      # the inner model's own statements in the adjoint model: one compiled model serves both
      .unified <- FALSE
      if (!is.null(adj) && !is.null(unify)) {
        .body <- .foceiUnifyBody(unify, .modTxt, paste(c(.head, .epi), collapse = "\n"))
        if (!is.null(.body)) {
          .head <- c(.param, .cmtPre, .body)
          .unified <- TRUE
        }
      }
      .modTxt <- paste(c(.head, .epi), collapse = "\n")
      # (the forward model too: it can size the pool, and the peers it declares less than read by position)
      .modTxt <- .foceiPoolParamLine(.modTxt)
      # splitBolus() is added at compile time (.nlmixr2estSplitBolus())
      # eventSens="jump" attaches rxode2's analytic event/dosing-parameter sensitivities
      # (forward variational jumps at dose times) for the sensitivity compartments.  `cols`
      # precomputes solve-output column names/index maps; `cores` carries the fit's rxControl thread
      # count so the batched solves run parallel; `key` seeds the per-fit event-table reuse cache.
      .augMod <- local({
        # the sweep model compiles at -O1: gcc -O3 takes much longer on it and the solve is as fast
        if (!is.null(.hs)) {
          .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
          on.exit(options(.oO))
        }
        # joined here so a failed background build takes this tryCatch's fallback
        .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
      })
      if (.foceiStateLag(.augMod) && .foceiRxSortsAgain()) {
        return(.foceiAnalyticNote("an alag() reads a state"))
      }
      # a layout rxode2's dose jumps refuse: use the full ordered grid instead
      if ((minimal || .symF) && .dosed && !.foceiSymGuardOk(.augMod)) {
        return(.foceiAnalyticAugModelDirs(
          ui,
          dirs,
          order,
          third,
          llik,
          minimal = FALSE,
          adj = adj,
          unify = unify,
          sym = FALSE
        ))
      }
      list(
        augMod = .augMod,
        dirs = dirs,
        ndir = length(dirs),
        fDirs = .fDirs,
        st = .st,
        P2 = .P2,
        P2r = .P2r,
        hasRvar = !is.null(.rvar),
        sigTh = .sigTh,
        csTh = .csTh,
        hasTrans = .hasTrans,
        lamD = .lamD,
        cols = c(
          within(
            .foceiAnalyticCols(dirs, .fDirs, .P2, .P2r, .sigTh, .csTh),
            if (!is.null(.lapCols)) f2 <- character(0)
          ),
          if (!is.null(.P3)) {
            c(
              if (is.null(.lapCols)) list(f3 = paste0("rx_f3_", .P3$i, "_", .P3$j, "_", .P3$k)),
              list(i3 = match(.P3$i, dirs), j3 = match(.P3$j, dirs), k3 = match(.P3$k, dirs))
            )
          },
          if (!is.null(.lapCols)) list(lap = .lapCols)
        ),
        cores = .cores,
        key = .key,
        minimal = minimal,
        adj = .adj,
        hs = .hs,
        innerUnified = .unified,
        hsWhy = .hsWhy
      )
    },
    error = function(e) .foceiAnalyticNote(conditionMessage(e))
  )
  if (!is.null(.key) && !is.null(.res)) {
    if (length(ls(.foceiAnalyticAugCache, all.names = TRUE)) >= 64L) {
      # bound retained compiled models
      rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    }
    assign(.key, .res, envir = .foceiAnalyticAugCache)
  }
  .foceiAugControl(.res, ui)
}

#' The second-order sensitivities the third-order differencing works on, as one vector
#' @param E a solve's sensitivities
#' @param withR include the residual variance's (AR)
#' @param rsig include the sigma slots' (RsigDir, Rsig2), differenced under Route A
#' @return numeric vector
#' @noRd
.foceiAnalyticFD3Flat <- function(E, withR, rsig = FALSE) {
  c(as.vector(E$A), if (withR) as.vector(E$AR), if (rsig) c(as.vector(E$RsigDir), as.vector(E$Rsig2)))
}

#' The columns of each slot of [.foceiAnalyticFD3Flat]'s vector, per observation
#' @param nd,nsig directions and Route A sigma columns
#' @param withR,rsig as for [.foceiAnalyticFD3Flat]
#' @return named integer vector
#' @noRd
.foceiAnalyticFD3Widths <- function(nd, nsig, withR, rsig = FALSE) {
  .w <- c(A = nd * nd, AR = if (withR) nd * nd, RsigDir = if (rsig) nd * nsig, Rsig2 = if (rsig) nsig * nsig)
  storage.mode(.w) <- "integer"
  .w
}

#' The least size a change of each column of [.foceiAnalyticFD3Widths] is judged by
#'
#' Second derivatives that cancel (the log of an exponential) leave the error of the
#' solves, which must not be judged by its own size.
#' @param E a solve's sensitivities
#' @param widths the columns of each slot
#' @return numeric vector, 0 for a slot without a natural size
#' @noRd
.foceiAnalyticFD3Least <- function(E, widths) {
  .ret <- lapply(names(widths), function(.s) {
    .of <- switch(.s, A = list(E$f, E$a), AR = list(E$R, E$aR), list(NULL))
    .v <- if (any(vapply(.of, is.null, logical(1)))) NULL else foceiDiffNaturalSize_(.of[[1L]], .of[[2L]])
    if (length(.v) == widths[[.s]]) .v else numeric(widths[[.s]])
  })
  unlist(.ret)
}

#' The slots of a difference of [.foceiAnalyticFD3Flat]'s vector, by name
#' @param v the differenced vector
#' @param nobs,nd,nsig observations, directions and Route A sigma columns
#' @param withR,rsig as for [.foceiAnalyticFD3Flat]
#' @return list of `A`, and `AR`, `RsigDir` and `Rsig2` when present
#' @noRd
.foceiAnalyticFD3Unflat <- function(v, nobs, nd, nsig, withR, rsig = FALSE) {
  .n <- nobs * .foceiAnalyticFD3Widths(nd, nsig, withR, rsig)
  .dim <- list(A = c(nobs, nd, nd), AR = c(nobs, nd, nd), RsigDir = c(nobs, nd, nsig), Rsig2 = c(nobs, nsig, nsig))
  .end <- cumsum(.n)
  .ret <- lapply(names(.n), function(.s) array(v[.end[[.s]] - .n[[.s]] + seq_len(.n[[.s]])], .dim[[.s]]))
  setNames(.ret, names(.n))
}

#' Route A's sigma columns for a solve
#'
#' Route A (default on; `FOCEI_NO_RSIG` opts out) rebuilds the sigma slots from the
#' model's `rx_rsig_` outputs, but only for a caller that dropped sigma directions
#' (`sigSel`): expanding for a caller that did not widens `E` past its buffers.
#' @param E a solve's sensitivities
#' @param sigSel the sigma directions the caller dropped, or `NULL`
#' @return the number of `Rsig` columns to rebuild from, or 0
#' @noRd
.foceiAnalyticRouteA <- function(E, sigSel) {
  if (nzchar(Sys.getenv("FOCEI_NO_RSIG")) || length(sigSel) == 0L || length(E$Rsig) == 0L) {
    return(0L)
  }
  ncol(E$Rsig)
}

#' The third-order tensors one subject's differencing fills, one eta at a time
#' @param nobs,neta,nd,nsig observations, etas, directions and Route A sigma columns
#' @param withR include the residual variance's (`AthR`)
#' @param rsig include the sigma slots' eta-derivatives (with `withR` under Route A)
#' @return list of `Ath` and, when present, `AthR`, `RsigDirEta`, `Rsig2Eta`
#' @noRd
.foceiAnalyticFD3Alloc <- function(nobs, neta, nd, nsig, withR, rsig) {
  list(
    Ath = array(0, c(nobs, neta, nd, nd)),
    AthR = if (withR) array(0, c(nobs, neta, nd, nd)),
    RsigDirEta = if (rsig) array(0, c(nobs, neta, nd, nsig)),
    Rsig2Eta = if (rsig) array(0, c(nobs, neta, nsig, nsig))
  )
}

#' Store eta `li`'s derivatives `d` (slots as [.foceiAnalyticFD3Unflat] names them)
#' in the tensors from [.foceiAnalyticFD3Alloc]
#' @noRd
.foceiAnalyticFD3Store <- function(T3, li, d) {
  T3$Ath[, li, , ] <- d$A
  if (!is.null(T3$AthR)) {
    T3$AthR[, li, , ] <- d$AR
  }
  if (!is.null(T3$RsigDirEta)) {
    T3$RsigDirEta[, li, , ] <- d$RsigDir
    T3$Rsig2Eta[, li, , ] <- d$Rsig2
  }
  T3
}

#' Every subject's derivatives of the values across a difference that may straddle a
#' moving event: central, or one side per observation (`foceiDiffRows_()`) where the
#' two points jump, at a smaller step when both sides do
#' @param at list of each subject's values at the centre, observations in rows
#' @param pair function of the step that returns `list(p, m)` in the shape of `at`, or `NULL`
#' @param h the step
#' @param noise the relative noise of the solves
#' @param widths the columns of each slot, which have their own units ([.foceiAnalyticFD3Widths])
#' @param least list of each subject's least sizes ([.foceiAnalyticFD3Least])
#' @return `NULL` when a solve fails; a subject's element is `NULL` when an observation
#'   has a jump on both sides
#' @noRd
.foceiAnalyticJumpDiff <- function(at, pair, h, noise, widths = NULL, least = list(NULL)) {
  .diff <- function(at, p, m, least, h, p2 = NULL, m2 = NULL) {
    foceiDiffRows_(at, p, m, h, noise, p2, m2, widths, least)
  }
  .one <- function(h) {
    .s1 <- pair(h)
    if (is.null(.s1)) {
      return(NULL)
    }
    .d <- Map(.diff, at, .s1$p, .s1$m, least, h)
    if (!any(vapply(.d, is.null, logical(1)))) {
      return(.d)
    }
    .s2 <- pair(h / 2)
    if (is.null(.s2)) {
      return(NULL)
    }
    Map(.diff, at, .s1$p, .s1$m, least, h, .s2$p, .s2$m)
  }
  .d <- .one(h)
  if (!is.null(.d) && any(vapply(.d, is.null, logical(1)))) {
    .d <- .one(h / 16)
  }
  .d
}

#' One subject's difference by the step search, unless its two points straddle a moving
#' event: then by the rule of the batched route ([.foceiAnalyticJumpDiff])
#' @param sc the step search's result: difference `gr` and step `h`, which solved on both sides
#' @param at,pair,noise,widths,least as for [.foceiAnalyticJumpDiff], for the one subject
#' @param wide the batched route's step
#' @param label the subject's ID
#' @return the difference, as a vector
#' @noRd
.foceiAnalyticShiSides <- function(sc, at, pair, wide, noise, widths, least, label) {
  .jumps <- function(h) {
    .s <- pair(h)
    if (is.null(.s)) {
      NA
    } else {
      is.null(foceiDiffRows_(at, .s$p[[1L]], .s$m[[1L]], h, noise, widths = widths, least = least))
    }
  }
  .far <- .jumps(max(sc$h, wide))
  # NA: the probe left a parameter's domain, so the search's own two points are judged
  if (isFALSE(.far) || (is.na(.far) && !.jumps(sc$h))) {
    return(sc$gr)
  }
  # the wide step can be coarse for an eta on a small scale, where the search's own is not
  for (.h in unique(c(wide, min(wide, sc$h)))) {
    .d <- .foceiAnalyticJumpDiff(list(at), pair, .h, noise, widths, list(least))
    if (!is.null(.d) && !is.null(.d[[1L]])) {
      return(as.vector(.d[[1L]]))
    }
  }
  # no side is free of a jump at these steps: the search's difference stays
  if (.jumps(sc$h)) {
    .covWarn(paste0("covariance: subject ", label, ": observation between two moving event times"))
  }
  sc$gr
}

#' Solve the direction-set 2nd-order model for one subject and recover the
#' 3rd-order tensor `Ath` by Shi (2021) central differences of the analytic
#' 2nd-order sensitivities `A` (C++ `shi21CentralWrap`, perturbing one full-param
#' coordinate per direction), then symmetrize.  Returns `list(f, a, A, Ath)` (with the
#' residual-variance slots when the model has them) or `NULL` on failure.  The
#' per-subject fallback of [.foceiAnalyticSolveAllFD3], so it rebuilds the sigma slots
#' the same way.  (`rxode2::rxExpandSens3_` would give `Ath` analytically but at
#' O(ndir^3) augmented-model compile cost; the Shi FD keeps it at O(ndir^2).)
#' @param sigSel the sigma directions the caller dropped, as for
#'   [.foceiAnalyticSolveAllFD3]
#' @noRd
.foceiAnalyticSolveSubjectFD3 <- function(
  aug,
  params,
  ev,
  times,
  .fdEps = 7e-7,
  tol = 1e-10,
  withR = FALSE,
  sigSel = NULL,
  label = ""
) {
  dirs <- aug$dirs
  nd <- length(dirs)
  # base solve (f, a, A) via the shared helper; this tier adds the 3rd-order Ath by
  # Shi-differencing A.
  E0 <- .foceiAnalyticSolveFA(aug, params, ev, times, tol = tol)
  if (is.null(E0)) {
    return(NULL)
  }
  nobs <- length(E0$f)
  # 3rd-order sensitivities Ath = d3f/(deta ddir ddir') and (f,R cov) AthR the same for R,
  # by Shi-differencing the analytic 2nd-order A / AR.  The cov assembly only ever reads
  # these with the FIRST index an ETA (Tn[l,s,t], d2HtDD both have l,m in the eta set), so
  # only the eta directions need to be Shi-differenced -- the theta/sigma "slices" are never
  # used.  This is O(neta) solves instead of O(ndir): the returned tensors are
  # [obs, neta, ndir, ndir] with the eta (differencing) axis first.  A is symmetric in its
  # last two axes, so d(A)/deta is too -- no cross-axis symmetrization is needed.
  # withR=TRUE (the (f,R) cov) also differences AR; the symbolic add/prop cov (R=R(f)) skips it.
  .etaDir <- which(grepl("^ETA_[0-9]+_$", dirs))
  neta <- length(.etaDir)
  if (neta == 0L) {
    return(.foceiAnalyticNote("no eta directions"))
  }
  .hasR <- isTRUE(withR) && !is.null(E0$AR)
  # Route A, as .foceiAnalyticSolveAllFD3 applies it: the sigma slots come from the
  # model's rsig outputs, and with withR their eta-derivatives are differenced
  # alongside AR
  nsig <- .foceiAnalyticRouteA(E0, sigSel)
  .rsig <- nsig > 0L
  .dRsig <- .rsig && .hasR
  f0 <- .foceiAnalyticFD3Flat(E0, .hasR, .dRsig)
  # shi21CentralWrap differences the closure at a perturbed full-param vector; it
  # strips names, so re-attach names(params) before mapping back through the solve.
  # Each value of the differenced coordinate is recorded with whether it solved, so
  # the step's two sides are checked without solving again.
  .tried <- new.env(parent = emptyenv())
  Aflat <- function(.tt) {
    # a point the step search already solved is not solved again
    .k <- match(.tt[.tried$idx], .tried$x)
    if (!is.na(.k) && .tried$ok[.k]) {
      return(.tried$v[[.k]])
    }
    E <- .foceiAnalyticSolveFA(aug, setNames(.tt, names(params)), ev, times, tol = tol)
    .v <- if (is.null(E)) NULL else .foceiAnalyticFD3Flat(E, .hasR, .dRsig)
    # shi21Central takes a result of another length as a failed solve too
    if (!is.null(.v) && length(.v) != length(f0)) {
      .foceiAnalyticNote("a third-order solve of another size")
    }
    .ok <- length(.v) == length(f0) && all(is.finite(.v))
    .tried$x <- c(.tried$x, .tt[.tried$idx])
    .tried$ok <- c(.tried$ok, .ok)
    .tried$v <- c(.tried$v, list(.v))
    if (!.ok) {
      return(NULL)
    }
    .v
  }
  .T3 <- .foceiAnalyticFD3Alloc(nobs, neta, nd, nsig, .hasR, .dRsig)
  .noise <- max(1e-7, 1e3 * max(tol, na.rm = TRUE))
  .widths <- .foceiAnalyticFD3Widths(nd, nsig, .hasR, .dRsig)
  .least <- .foceiAnalyticFD3Least(E0, .widths)
  for (li in seq_len(neta)) {
    idx <- match(dirs[.etaDir[li]], names(params)) # this eta's coordinate in params
    if (is.na(idx)) {
      return(.foceiAnalyticNote(paste0("no parameter for direction ", dirs[.etaDir[li]])))
    }
    .tried$idx <- idx
    .tried$x <- numeric(0)
    .tried$ok <- logical(0)
    .tried$v <- list()
    sc <- shi21CentralWrap(Aflat, params, f0, idx, .fdEps) # C++ shi21Central
    # A failed solve reaches shi21Central as NaN.  With every solve failing, or the
    # plus side only, it returns a zero difference; with the minus side only, a
    # forward one.  So the chosen step must have solved on both sides (shi21Central
    # forms x +/- h as here, so the recorded values match exactly).
    .bothSides <- TRUE
    for (.x in params[idx] + c(sc$h, -sc$h)) {
      .k <- match(.x, .tried$x)
      # shi21Central solves both sides of the step it returns (the minus side only
      # once the plus side solved), so an unrecorded side is a change in it
      if (is.na(.k)) {
        return(.foceiAnalyticNote("a third-order step with a side the differencing did not solve"))
      }
      .bothSides <- .tried$ok[.k]
      if (!.bothSides) {
        break
      }
    }
    if (is.null(sc$gr) || !all(is.finite(sc$gr)) || !.bothSides) {
      # keep what the failing solve noted
      if (is.null(.foceiAnalyticWhy$detail)) {
        .foceiAnalyticNote("a non-finite third-order sensitivity")
      }
      return(NULL)
    }
    .pair <- function(h) {
      .p <- Aflat(replace(params, idx, params[idx] + h))
      .m <- if (is.null(.p)) NULL else Aflat(replace(params, idx, params[idx] - h))
      if (is.null(.m)) NULL else list(p = list(matrix(.p, nobs)), m = list(matrix(.m, nobs)))
    }
    .gr <- .foceiAnalyticShiSides(
      sc,
      matrix(f0, nobs),
      .pair,
      1e-3 * max(abs(params[idx]), 1),
      .noise,
      .widths,
      .least,
      label
    )
    .T3 <- .foceiAnalyticFD3Store(.T3, li, .foceiAnalyticFD3Unflat(.gr, nobs, nd, nsig, .hasR, .dRsig))
  }
  # the residual-variance slots whenever the solve has them, as the batched route
  # carries them; AthR only when differenced
  .out <- c(
    list(f = E0$f, a = E0$a, A = E0$A, Ath = .T3$Ath),
    if (!is.null(E0$AR)) {
      list(R = E0$R, aR = E0$aR, AR = E0$AR, Rsig = E0$Rsig, RsigDir = E0$RsigDir, Rsig2 = E0$Rsig2)
    } else {
      NULL
    },
    if (.hasR) list(AthR = .T3$AthR) else NULL,
    if (!is.null(E0$trans)) list(trans = E0$trans) else NULL
  )
  if (!all(is.finite(.out$f)) || !all(is.finite(.out$a)) || !all(is.finite(.out$A)) || !all(is.finite(.out$Ath))) {
    return(.foceiAnalyticNote("a non-finite sensitivity"))
  }
  if (.rsig) {
    .out <- .foceiAnalyticExpandSigma(.out, neta, .T3$RsigDirEta, .T3$Rsig2Eta, sigSel)
  }
  # a solve the differencing tried and recovered from must not explain a later decline
  .foceiAnalyticNote(NULL)
  .out
}

#' Route-A (default on; FOCEI_NO_RSIG opts out) sigma reconstruction: the (f,R) cov shares the gradient's `dirs` model
#' (no sigma directions) and rebuilds the sigma tensor slots from the model's own residual-sigma
#' outputs (Rsig=dR/dsigma, RsigDir=d2R/(dsigma ddir), Rsig2=d2R/(dsigma dsigma')) plus their
#' eta-derivatives (RsigDirEta, Rsig2Eta from the FD3).  A sigma has df/dsigma=0, so the prediction
#' slots (a/A/Ath) are zero; the variance slots (aR/AR/AthR) carry the rsig values.  The result is
#' the SAME ndirCov tensor the sigma-as-direction model produced -- but from a model shared with the
#' gradient.
#' @noRd
.foceiAnalyticExpandSigma <- function(E, neta, RsigDirEta, Rsig2Eta, sigSel) {
  # `sigSel` selects WHICH rsig columns to append: exactly the sigma directions the
  # caller dropped.  The model emits rx_rsig_ for every sigTh (lambda included), which
  # is a SUPERSET of what Route A drops (.erN excludes boxCox/yeoJohnson) -- appending
  # all of them widens E past the caller's ndirCov buffers and `aB[rows, ] <- E$a`
  # throws.  Every caller has one (.foceiAnalyticRouteA() > 0).
  E$Rsig <- E$Rsig[, sigSel, drop = FALSE]
  if (!is.null(E$RsigDir)) {
    E$RsigDir <- E$RsigDir[,, sigSel, drop = FALSE]
  }
  if (!is.null(E$Rsig2)) {
    E$Rsig2 <- E$Rsig2[, sigSel, sigSel, drop = FALSE]
  }
  if (!is.null(RsigDirEta)) {
    RsigDirEta <- RsigDirEta[,,, sigSel, drop = FALSE]
  }
  if (!is.null(Rsig2Eta)) {
    Rsig2Eta <- Rsig2Eta[,, sigSel, sigSel, drop = FALSE]
  }
  nsig <- length(sigSel)
  nd <- ncol(E$a)
  no <- nrow(E$a)
  ndc <- nd + nsig
  sg <- nd + seq_len(nsig)
  a <- cbind(E$a, matrix(0, no, nsig))
  A <- array(0, c(no, ndc, ndc))
  A[, seq_len(nd), seq_len(nd)] <- E$A
  .hasAth <- !is.null(E$Ath) # E0 (frozen-R0 solve) has no Ath
  Ath <- if (.hasAth) {
    .Y <- array(0, c(no, neta, ndc, ndc))
    .Y[,, seq_len(nd), seq_len(nd)] <- E$Ath
    .Y
  } else {
    NULL
  }
  aR <- cbind(E$aR, E$Rsig)
  AR <- array(0, c(no, ndc, ndc))
  AR[, seq_len(nd), seq_len(nd)] <- E$AR
  .hasAthR <- !is.null(E$AthR) && !is.null(RsigDirEta) # withR: 3rd-order sigma slots too
  AthR <- if (.hasAthR) {
    .X <- array(0, c(no, neta, ndc, ndc))
    .X[,, seq_len(nd), seq_len(nd)] <- E$AthR
    .X
  } else {
    NULL
  }
  for (k in seq_len(nsig)) {
    AR[, seq_len(nd), sg[k]] <- E$RsigDir[,, k]
    AR[, sg[k], seq_len(nd)] <- E$RsigDir[,, k]
    if (.hasAthR) {
      AthR[,, seq_len(nd), sg[k]] <- RsigDirEta[,,, k]
      AthR[,, sg[k], seq_len(nd)] <- RsigDirEta[,,, k]
    }
    for (l in seq_len(nsig)) {
      AR[, sg[k], sg[l]] <- E$Rsig2[, k, l]
      if (.hasAthR) AthR[,, sg[k], sg[l]] <- Rsig2Eta[,, k, l]
    }
  }
  E$a <- a
  E$A <- A
  if (.hasAth) {
    E$Ath <- Ath
  }
  E$aR <- aR
  E$AR <- AR
  if (.hasAthR) {
    E$AthR <- AthR
  }
  E
}

#' Batched analogue of [.foceiAnalyticSolveSubjectFD3]: recover the 3rd-order tensor `Ath` (and
#' `AthR` when `withR`) for ALL subjects at once by central-differencing the analytic 2nd-order
#' sensitivities `A` w.r.t. each ETA coordinate via BATCHED population solves ([.foceiAnalyticSolveAll],
#' 1 base + 2*neta perturbed) instead of the per-subject Shi (~O(nsub*neta) solves).  RICHARDSON-
#' extrapolated over steps (h, h/2) to 4th order, with the perturbed solves at a tighter tol, so the
#' batched Ath reproduces the per-subject adaptive-Shi Ath (the FOCEI-vs-FOCE analytic-R agreement,
#' not just the SEs).  Returns the per-subject E-list with `Ath` attached, or NULL (-> per-subject).
#' @noRd
.foceiAnalyticSolveAllFD3 <- function(
  am,
  thv,
  ebes,
  ids,
  data,
  obsTimes,
  tol,
  fdEps = 1e-3,
  withR = FALSE,
  sigSel = NULL,
  labels = ids
) {
  dirs <- am$dirs
  nd <- length(dirs)
  neta <- ncol(ebes)
  E0 <- .foceiAnalyticSolveAll(am, thv, ebes, ids, data, obsTimes, tol, labels)
  if (is.null(E0)) {
    return(NULL)
  }
  nsub <- length(E0)
  # Route A: am is the gradient's `dirs` model (no sigma directions); the sigma tensor
  # slots are rebuilt from the rsig outputs and their eta-derivatives (differenced
  # here alongside A/AR)
  nsig <- .foceiAnalyticRouteA(E0[[1L]], sigSel)
  .rsig <- nsig > 0L
  # the sigma slots' eta-derivatives are differenced with AR (withR) under Route A
  .dRsig <- withR && .rsig
  .T3 <- lapply(E0, function(E) .foceiAnalyticFD3Alloc(nrow(E$a), neta, nd, nsig, withR, .dRsig))
  # one central difference at the base's tolerance: its O(h^2) and tol/h errors stay far
  # below the solver's on R (a Richardson pair at 1e-12 cost ~10x for no visible change)
  .cdiff <- function(li, h) {
    ep <- ebes
    ep[, li] <- ebes[, li] + h
    em <- ebes
    em[, li] <- ebes[, li] - h
    # each failure returns at once, so the next solve does not clear what it noted
    Ep <- .foceiAnalyticSolveAll(am, thv, ep, ids, data, obsTimes, tol, labels)
    if (is.null(Ep) || length(Ep) != nsub) {
      return(NULL)
    }
    Em <- .foceiAnalyticSolveAll(am, thv, em, ids, data, obsTimes, tol, labels)
    if (is.null(Em) || length(Em) != nsub) {
      return(NULL)
    }
    list(Ep = Ep, Em = Em, h = h)
  }
  # one subject's values, observations in rows
  .flat <- function(E) matrix(.foceiAnalyticFD3Flat(E, withR, .dRsig), nrow(E$a))
  .f0 <- lapply(E0, .flat)
  .noise <- max(1e-7, 1e3 * max(tol, na.rm = TRUE))
  .widths <- .foceiAnalyticFD3Widths(nd, nsig, withR, .dRsig)
  .least <- lapply(E0, .foceiAnalyticFD3Least, .widths)
  for (li in seq_len(neta)) {
    # ETA_li coordinate == ebes column li
    h <- fdEps * max(abs(ebes[, li]), 1)
    .d <- .foceiAnalyticJumpDiff(
      .f0,
      function(h) {
        .s <- .cdiff(li, h)
        if (is.null(.s)) NULL else list(p = lapply(.s$Ep, .flat), m = lapply(.s$Em, .flat))
      },
      h,
      .noise,
      .widths,
      .least
    )
    if (is.null(.d)) {
      return(NULL)
    }
    # both sides jump for a subject: the callers go on subject by subject
    if (any(vapply(.d, is.null, logical(1)))) {
      return(NULL)
    }
    for (i in seq_len(nsub)) {
      .T3[[i]] <- .foceiAnalyticFD3Store(
        .T3[[i]],
        li,
        .foceiAnalyticFD3Unflat(as.vector(.d[[i]]), nrow(E0[[i]]$a), nd, nsig, withR, .dRsig)
      )
    }
  }
  for (i in seq_len(nsub)) {
    E0[[i]]$Ath <- .T3[[i]]$Ath
    if (withR) {
      E0[[i]]$AthR <- .T3[[i]]$AthR
    }
    if (.rsig) {
      E0[[i]] <- .foceiAnalyticExpandSigma(E0[[i]], neta, .T3[[i]]$RsigDirEta, .T3[[i]]$Rsig2Eta, sigSel)
    }
    if (!all(is.finite(E0[[i]]$A)) || !all(is.finite(E0[[i]]$Ath))) {
      return(.foceiAnalyticNote(paste0("subject ", labels[i], ": a non-finite sensitivity")))
    }
  }
  E0
}

#' Per-subject observed-information R over structural theta, sigma and Omega, from
#' already-evaluated sensitivities `E$a/A/Ath` + the error model `ef` + the Omega
#' derivatives `omd`.  The inner Hessian / sigma / Omega machinery is eta-indexed
#' (`ei`); the sensitivity slots (N, Tn, dHtD, d2HtDD, and the theta accessors) use
#' the direction index (`di`), and each structural theta differentiates in its own
#' direction-slot via `dirTh` (a mu-ref theta reuses its eta's direction, so a
#' fully mu-referenced model has ndir == neta).  Param order: `nth` theta, `nsg`
#' sigma, then Omega.
#' @noRd
.foceiAnalyticSubjectR <- function(
  E,
  ehat,
  Om,
  ef,
  neta,
  nth,
  nsg,
  sgVar,
  omd,
  ndir = neta,
  dirTh = seq_len(nth),
  Oi = solve(Om),
  interaction = 1L,
  E0 = NULL,
  foceType = 0L,
  qx = NULL,
  qw = NULL,
  solveNode = NULL
) {
  if (identical(as.integer(interaction), 0L)) {
    return(.foceiAnalyticSubjectRfoce(
      E,
      ehat,
      Om,
      ef,
      neta,
      nth,
      nsg,
      sgVar,
      omd,
      ndir = ndir,
      dirTh = dirTh,
      Oi = Oi,
      E0 = E0,
      foceType = foceType
    ))
  }
  tr <- function(M) sum(diag(M))
  a <- E$a
  A <- E$A
  Ath <- E$Ath
  f <- E$f
  y <- E$y
  evf <- function(e) ef$ev(e, f, y)
  rd <- list(r1 = evf(ef$sc$r1), r2 = evf(ef$sc$r2), r3 = evf(ef$sc$r3))
  pf <- list(p = evf(ef$sc$p), p1 = evf(ef$sc$p1), p2 = evf(ef$sc$p2))
  np <- nth + nsg + omd$nom
  ei <- seq_len(neta)
  di <- seq_len(ndir)
  ae <- a[, ei, drop = FALSE] # eta-cols for sigma/Omega
  .dirOf <- function(p) dirTh[p]
  H <- Oi
  for (l in ei) {
    for (m in ei) {
      H[l, m] <- H[l, m] + sum(rd$r2 * a[, l] * a[, m] + rd$r1 * A[, l, m])
    }
  }
  N <- matrix(0, neta, ndir)
  for (l in ei) {
    for (d in di) {
      N[l, d] <- sum(rd$r2 * a[, l] * a[, d] + rd$r1 * A[, l, d])
    }
  }
  HiM <- solve(H)
  Ht <- Oi
  for (l in ei) {
    for (m in ei) {
      Ht[l, m] <- Ht[l, m] + sum(pf$p * a[, l] * a[, m])
    }
  }
  Hti <- solve(Ht)
  ouAA <- function(v) {
    M <- matrix(0, neta, neta)
    for (l in ei) {
      for (m in ei) {
        M[l, m] <- sum(v * a[, l] * a[, m])
      }
    }
    M
  }
  dHtD <- lapply(di, function(s) {
    D <- matrix(0, neta, neta)
    for (l in ei) {
      for (m in ei) {
        D[l, m] <- sum(pf$p1 * a[, s] * a[, l] * a[, m] + pf$p * A[, l, s] * a[, m] + pf$p * a[, l] * A[, m, s])
      }
    }
    D
  })
  d2HtDD <- lapply(di, function(s) {
    lapply(di, function(t) {
      D <- matrix(0, neta, neta)
      for (l in ei) {
        for (m in ei) {
          D[l, m] <- sum(
            pf$p2 *
              a[, s] *
              a[, t] *
              a[, l] *
              a[, m] +
              pf$p1 *
                (A[, s, t] *
                  a[, l] *
                  a[, m] +
                  a[, s] * A[, l, t] * a[, m] +
                  a[, s] * a[, l] * A[, m, t] +
                  a[, t] * A[, l, s] * a[, m] +
                  a[, t] * a[, l] * A[, m, s]) +
              pf$p * (Ath[, l, s, t] * a[, m] + A[, l, s] * A[, m, t] + A[, l, t] * A[, m, s] + a[, l] * Ath[, m, s, t])
          )
        }
      }
      D
    })
  })
  Cen <- vapply(ei, function(l) 0.5 * tr(Hti %*% dHtD[[l]]), numeric(1))
  Cee <- matrix(0, neta, neta)
  for (s in ei) {
    for (t in ei) {
      Cee[s, t] <- 0.5 * (tr(Hti %*% d2HtDD[[s]][[t]]) - tr(Hti %*% dHtD[[s]] %*% Hti %*% dHtD[[t]]))
    }
  }
  Tn <- array(0, c(neta, ndir, ndir))
  for (l in ei) {
    for (s in di) {
      for (t in di) {
        Tn[l, s, t] <- sum(
          rd$r3 *
            a[, l] *
            a[, s] *
            a[, t] +
            rd$r2 * (A[, l, s] * a[, t] + A[, l, t] * a[, s] + A[, s, t] * a[, l]) +
            rd$r1 * Ath[, l, s, t]
        )
      }
    }
  }
  Ndd <- function(da, db) sum(rd$r2 * a[, da] * a[, db] + rd$r1 * A[, da, db])
  typ <- function(p) {
    if (p <= nth) {
      "th"
    } else if (p <= nth + nsg) {
      "sg"
    } else {
      "om"
    }
  }
  sgi <- function(p) sgVar[p - nth]
  omc <- function(p) p - nth - nsg
  PVper <- function(p) lapply(ef$per[[sgi(p)]], evf)
  PVpair <- function(aa, bb) {
    s1 <- sgi(aa)
    s2 <- sgi(bb)
    key <- if (paste0(s1, s2) %in% names(ef$pair)) paste0(s1, s2) else paste0(s2, s1)
    lapply(ef$pair[[key]], evf)
  }
  # Omega enters only the prior (1/2 eta' Omega^-1 eta + 1/2 ln|Omega|) and H~'s
  # +Omega^-1 term, so every Omega-block quantity is an E-basis contraction from
  # `omd` (non-Cholesky variance-covariance derivatives) -- diagonal or block.
  Mcol <- function(p) {
    t <- typ(p)
    if (t == "th") {
      return(N[, .dirOf(p)])
    }
    if (t == "sg") {
      return(as.numeric(crossprod(ae, PVper(p)$rf)))
    }
    as.numeric(omd$dOi[[omc(p)]] %*% ehat)
  }
  dHt_p <- function(p) {
    t <- typ(p)
    if (t == "th") {
      return(dHtD[[.dirOf(p)]])
    }
    if (t == "sg") {
      return(ouAA(PVper(p)$ps))
    }
    omd$dOi[[omc(p)]]
  }
  d2HtEtaP <- function(p, l) {
    t <- typ(p)
    if (t == "th") {
      return(d2HtDD[[.dirOf(p)]][[l]])
    }
    if (t == "om") {
      return(matrix(0, neta, neta))
    }
    P <- PVper(p)
    D <- matrix(0, neta, neta)
    for (s in ei) {
      for (m in ei) {
        D[s, m] <- sum(P$pf * a[, l] * a[, s] * a[, m] + P$ps * (A[, s, l] * a[, m] + a[, s] * A[, m, l]))
      }
    }
    D
  }
  d2Ht_pp <- function(aa, bb) {
    ta <- typ(aa)
    tb <- typ(bb)
    if (ta == "th" && tb == "th") {
      return(d2HtDD[[.dirOf(aa)]][[.dirOf(bb)]])
    }
    if (ta == "om" && tb == "om") {
      return(omd$d2Oi[[omc(aa)]][[omc(bb)]])
    }
    if (ta == "om" || tb == "om") {
      return(matrix(0, neta, neta))
    }
    if (ta == "sg" && tb == "sg") {
      return(ouAA(PVpair(aa, bb)$pss))
    }
    thp <- if (ta == "th") aa else bb
    sg <- if (ta == "th") bb else aa
    d2HtEtaP(sg, .dirOf(thp))
  }
  Smat <- function(p) {
    t <- typ(p)
    if (t == "th") {
      M <- matrix(0, neta, ndir)
      for (l in ei) {
        for (s in di) {
          M[l, s] <- Tn[l, .dirOf(p), s]
        }
      }
      return(M)
    }
    if (t == "om") {
      return(omd$dOi[[omc(p)]])
    }
    P <- PVper(p)
    M <- matrix(0, neta, ndir)
    for (l in ei) {
      for (s in di) {
        M[l, s] <- sum(P$rff * a[, s] * a[, l] + P$rf * A[, l, s])
      }
    }
    M
  }
  Svec <- function(aa, bb) {
    ta <- typ(aa)
    tb <- typ(bb)
    if (ta == "th" && tb == "th") {
      return(Tn[, .dirOf(aa), .dirOf(bb)])
    }
    if (ta == "om" && tb == "om") {
      return(as.numeric(omd$d2Oi[[omc(aa)]][[omc(bb)]] %*% ehat))
    }
    if (ta == "om" || tb == "om") {
      return(rep(0, neta))
    }
    if (ta == "sg" && tb == "sg") {
      return(as.numeric(crossprod(ae, PVpair(aa, bb)$rfss)))
    }
    thp <- if (ta == "th") aa else bb
    sg <- if (ta == "th") bb else aa
    Smat(sg)[, .dirOf(thp)]
  }
  d2Phi <- function(aa, bb) {
    ta <- typ(aa)
    tb <- typ(bb)
    if (ta == "th" && tb == "th") {
      return(Ndd(.dirOf(aa), .dirOf(bb)))
    }
    if (ta == "om" && tb == "om") {
      return(0.5 * as.numeric(t(ehat) %*% omd$d2Oi[[omc(aa)]][[omc(bb)]] %*% ehat) + 0.5 * omd$d2LD[omc(aa), omc(bb)])
    }
    if (ta == "om" || tb == "om") {
      return(0)
    }
    if (ta == "sg" && tb == "sg") {
      return(sum(PVpair(aa, bb)$rss))
    }
    thp <- if (ta == "th") aa else bb
    sg <- if (ta == "th") bb else aa
    as.numeric(crossprod(a[, .dirOf(thp)], PVper(sg)$rf))
  }
  npE <- np # full theta + sigma + Omega block
  .Mcols <- lapply(1:npE, Mcol) # Mcol(p) depends on ONE index -- cache
  # neta x npE (neta==1 safe)
  etaP <- matrix(vapply(1:npE, function(p) as.numeric(-HiM %*% .Mcols[[p]]), numeric(neta)), nrow = neta)
  eta2 <- function(aa, bb) {
    b <- Svec(aa, bb) + Smat(aa)[, ei, drop = FALSE] %*% etaP[, bb] + Smat(bb)[, ei, drop = FALSE] %*% etaP[, aa]
    for (l in ei) {
      b[l] <- b[l] + as.numeric(t(etaP[, aa]) %*% Tn[l, ei, ei] %*% etaP[, bb])
    }
    as.numeric(-HiM %*% b)
  }
  Cpe <- function(p, l) 0.5 * (tr(Hti %*% d2HtEtaP(p, l)) - tr(Hti %*% dHt_p(p) %*% Hti %*% dHtD[[l]]))
  Cpp <- function(aa, bb) 0.5 * (tr(Hti %*% d2Ht_pp(aa, bb)) - tr(Hti %*% dHt_p(aa) %*% Hti %*% dHt_p(bb)))
  .CpeRow <- lapply(1:npE, function(p) vapply(ei, function(l) Cpe(p, l), numeric(1))) # length-neta row per p
  .ldOf <- function(aa, bb, e2) {
    Cpp(aa, bb) +
      sum(.CpeRow[[aa]] * etaP[, bb]) +
      sum(.CpeRow[[bb]] * etaP[, aa]) +
      as.numeric(t(etaP[, aa]) %*% Cee %*% etaP[, bb]) +
      sum(Cen * e2)
  }
  if (is.null(qx)) {
    # ---- FOCEI/Laplace (nAGQ == 1) ----
    R <- matrix(0, npE, npE)
    for (aa in 1:npE) {
      for (bb in aa:npE) {
        # R is symmetric -- fill upper, mirror
        dat <- d2Phi(aa, bb) - as.numeric(t(.Mcols[[aa]]) %*% HiM %*% .Mcols[[bb]])
        R[aa, bb] <- R[bb, aa] <- dat + .ldOf(aa, bb, eta2(aa, bb))
      }
    }
    return(R)
  }
  # ---- AGQ (nAGQ > 1) ------------------------------------------------------------------
  # L_i = -log(sum_k a_k) + 0.5*log|Ht|, so only the DATA half changes; `ld` above is the
  # log-det half and is reused verbatim:
  #     R_i = ld + E_pi[Phi_pq^total(k)] - Cov_pi(Phi_p^total, Phi_q^total)
  # At nAGQ=1 there is one node at etahat with pi=1: Cov vanishes and E_pi[.] collapses to
  # the total d2Phi(etahat) = d2Phi - M'H^-1 M, i.e. exactly the `dat` branch above.
  .phiU <- function(M) {
    U <- M
    U[lower.tri(U)] <- 0
    diag(U) <- diag(U) / 2
    U
  }
  .ch <- tryCatch(chol(Ht), error = function(e) NULL) # non-PD Ht -> caller falls back to FD
  if (is.null(.ch)) {
    return(.foceiAnalyticNote("an eta Hessian that is not positive definite"))
  }
  # PD margin, as in the gradient path: chol() succeeding is not proof the objective placed
  # the nodes via chol(Ht).  arma's is_sympd() and R's chol() disagree near the PD boundary,
  # and at fit time calcEtaHessian switches to nmNearPD/cholSE when !is_sympd() -- so a
  # near-boundary Ht would mean the cov differentiates a different node placement than was
  # optimized.  Require the margin and fall back to FD otherwise.
  if (!is.finite(rcond(Ht)) || rcond(Ht) < 1e-10) {
    return(.foceiAnalyticNote("a near-singular eta Hessian"))
  }
  Ginv <- backsolve(.ch, diag(neta)) # chol(Ht)^-1 places the nodes
  # TOTAL derivatives of Ht through etahat(theta) -- the node placement moves with the mode
  dHtStar <- lapply(1:npE, function(p) {
    D <- dHt_p(p)
    for (l in ei) {
      D <- D + dHtD[[l]] * etaP[l, p]
    }
    D
  })
  .e2 <- lapply(1:npE, function(aa) vector("list", npE))
  for (aa in 1:npE) {
    for (bb in aa:npE) {
      v <- eta2(aa, bb)
      .e2[[aa]][[bb]] <- v
      .e2[[bb]][[aa]] <- v
    }
  }
  d2HtStar <- function(aa, bb) {
    D <- d2Ht_pp(aa, bb)
    for (l in ei) {
      D <- D + d2HtEtaP(aa, l) * etaP[l, bb] + d2HtEtaP(bb, l) * etaP[l, aa]
    }
    for (l in ei) {
      for (m in ei) {
        D <- D + d2HtDD[[l]][[m]] * etaP[l, aa] * etaP[m, bb]
      }
    }
    for (l in ei) {
      D <- D + dHtD[[l]] * .e2[[aa]][[bb]][l]
    }
    D
  }
  # dGinv_p = -Ginv*PhiU(Ginv' dHtStar_p Ginv); differentiate once more for d2Ginv
  UL <- lapply(1:npE, function(p) .phiU(t(Ginv) %*% dHtStar[[p]] %*% Ginv))
  dGinvL <- lapply(1:npE, function(p) -Ginv %*% UL[[p]])
  d2GinvF <- function(aa, bb) {
    Ginv %*%
      UL[[bb]] %*%
      UL[[aa]] -
      Ginv %*%
        .phiU(
          t(dGinvL[[bb]]) %*%
            dHtStar[[aa]] %*%
            Ginv +
            t(Ginv) %*% d2HtStar(aa, bb) %*% Ginv +
            t(Ginv) %*% dHtStar[[aa]] %*% dGinvL[[bb]]
        )
  }
  # Phi and its p/eta derivatives at a node.  Phi_eta(node) != 0 (unlike at etahat), which
  # is what makes the d2etaCur (w_kpq) term survive here and vanish in the FOCEI branch.
  .nodeParts <- function(Ek, etak) {
    ak <- Ek$a
    Ak <- Ek$A
    fk <- Ek$f
    evk <- function(e) ef$ev(e, fk, y)
    r1k <- evk(ef$sc$r1)
    r2k <- evk(ef$sc$r2)
    aek <- ak[, ei, drop = FALSE]
    Hk <- Oi
    for (l in ei) {
      for (m in ei) {
        Hk[l, m] <- Hk[l, m] + sum(r2k * ak[, l] * ak[, m] + r1k * Ak[, l, m])
      }
    }
    Nk <- matrix(0, neta, ndir)
    for (l in ei) {
      for (d in di) {
        Nk[l, d] <- sum(r2k * ak[, l] * ak[, d] + r1k * Ak[, l, d])
      }
    }
    gk <- as.numeric(Oi %*% etak) + vapply(ei, function(l) sum(r1k * ak[, l]), numeric(1))
    PVperk <- function(p) lapply(ef$per[[sgi(p)]], evk)
    PVpairk <- function(aa, bb) {
      s1 <- sgi(aa)
      s2 <- sgi(bb)
      key <- if (paste0(s1, s2) %in% names(ef$pair)) paste0(s1, s2) else paste0(s2, s1)
      lapply(ef$pair[[key]], evk)
    }
    Mk <- function(p) {
      t <- typ(p)
      if (t == "th") {
        return(Nk[, .dirOf(p)])
      }
      if (t == "sg") {
        return(as.numeric(crossprod(aek, PVperk(p)$rf)))
      }
      as.numeric(omd$dOi[[omc(p)]] %*% etak)
    }
    dPk <- function(p) {
      t <- typ(p)
      if (t == "th") {
        return(sum(r1k * ak[, .dirOf(p)]))
      }
      if (t == "sg") {
        return(sum(PVperk(p)$rs))
      }
      0.5 * as.numeric(t(etak) %*% omd$dOi[[omc(p)]] %*% etak) + 0.5 * omd$dLD[omc(p)]
    }
    d2Pk <- function(aa, bb) {
      ta <- typ(aa)
      tb <- typ(bb)
      if (ta == "th" && tb == "th") {
        return(sum(r2k * ak[, .dirOf(aa)] * ak[, .dirOf(bb)] + r1k * Ak[, .dirOf(aa), .dirOf(bb)]))
      }
      if (ta == "om" && tb == "om") {
        return(0.5 * as.numeric(t(etak) %*% omd$d2Oi[[omc(aa)]][[omc(bb)]] %*% etak) + 0.5 * omd$d2LD[omc(aa), omc(bb)])
      }
      if (ta == "om" || tb == "om") {
        return(0)
      }
      if (ta == "sg" && tb == "sg") {
        return(sum(PVpairk(aa, bb)$rss))
      }
      thp <- if (ta == "th") aa else bb
      sg <- if (ta == "th") bb else aa
      as.numeric(crossprod(ak[, .dirOf(thp)], PVperk(sg)$rf))
    }
    list(
      H = Hk,
      g = gk,
      M = Mk,
      dP = dPk,
      d2P = d2Pk,
      Phi = sum(evk(ef$sc$r0)) + 0.5 * as.numeric(t(etak) %*% Oi %*% etak)
    )
  }
  nn <- nrow(qx)
  P <- vector("list", nn)
  lg <- numeric(nn)
  vK <- vector("list", nn)
  for (k in seq_len(nn)) {
    x <- qx[k, ]
    etak <- ehat + sqrt(2) * as.numeric(Ginv %*% x) # sqrt(2)*Ginv*x, matching inner.cpp
    Ek <- solveNode(etak)
    if (is.null(Ek)) {
      return(.foceiAnalyticNote(paste0(
        "a failed quadrature-node solve",
        if (is.null(.foceiAnalyticWhy$detail)) "" else paste0(": ", .foceiAnalyticWhy$detail)
      )))
    }
    P[[k]] <- .nodeParts(Ek, etak)
    lg[k] <- sum(log(qw[k, ])) + sum(x^2) - P[[k]]$Phi # u_k = log a_k (exp(x'x) untilt)
    # matrix(, nrow=neta) is load-bearing: at neta==1 vapply drops the dim, vK[[k]][, p]
    # throws and the tryCatch silently falls back to FD.  Same guard as etaP above.
    vK[[k]] <- matrix(
      vapply(1:npE, function(p) etaP[, p] + sqrt(2) * as.numeric(dGinvL[[p]] %*% x), numeric(neta)),
      nrow = neta
    )
  }
  lg <- lg - max(lg)
  pk <- exp(lg)
  pk <- pk / sum(pk) # pi_k (softmax, shifted for stability)
  gp <- matrix(0, nn, npE) # Phi_p^total at each node
  for (k in seq_len(nn)) {
    for (p in 1:npE) {
      gp[k, p] <- P[[k]]$dP(p) + sum(P[[k]]$g * vK[[k]][, p])
    }
  }
  Eg <- as.numeric(crossprod(pk, gp))
  R <- matrix(0, npE, npE)
  for (aa in 1:npE) {
    for (bb in aa:npE) {
      d2G <- d2GinvF(aa, bb)
      e2 <- .e2[[aa]][[bb]]
      s <- 0
      for (k in seq_len(nn)) {
        va <- vK[[k]][, aa]
        vb <- vK[[k]][, bb]
        wab <- e2 + sqrt(2) * as.numeric(d2G %*% qx[k, ]) # d2etaCur_k/dp dq (sqrt(2) on d2Ginv*x)
        Pk <- P[[k]]
        s <- s +
          pk[k] *
            (Pk$d2P(aa, bb) +
              sum(Pk$M(aa) * vb) +
              sum(Pk$M(bb) * va) +
              as.numeric(t(va) %*% Pk$H %*% vb) +
              sum(Pk$g * wab))
      }
      cv <- sum(pk * gp[, aa] * gp[, bb]) - Eg[aa] * Eg[bb]
      R[aa, bb] <- R[bb, aa] <- .ldOf(aa, bb, e2) + s - cv
    }
  }
  R
}

#' Per-subject observed-information R for FOCE (interaction=0).
#'
#' Unlike FOCEI, the FOCE EBE eta-hat does NOT stationarize the full Laplace
#' objective Phi (the inner problem drops the dR/deta interaction term), so the
#' envelope/Schur shortcut used in [.foceiAnalyticSubjectR] fails.  This uses the
#' GENERAL total-derivative Hessian of F = Phi_full + 0.5 log|H~_FOCE|:
#'
#'   R_ab = F_ab + F_aeta eta_b + F_beta eta_a + eta_a' F_etaeta eta_b + F_eta eta_ab
#'
#' with eta_b, eta_ab the 1st/2nd parameter-derivatives of the EBE obtained by
#' implicit differentiation of the FOCE inner stationarity S_FOCE = sum(q a) +
#' Omega^-1 eta = 0 (q = -eps/R, the interaction-free gradient coefficient; its
#' Jacobian is the FOCE inner Hessian Hf = sum(q' a a' + q A) + Omega^-1 and its
#' 3-tensor Tnf).  Phi keeps the FULL rho derivatives (r1/r2 = Phi_eta / Phi_etaeta
#' and Phi_eta is nonzero here); the log-determinant uses p = 1/R (no interaction).
#' Splitting F into the Phi (data) and 0.5 log|H~| (log-det) parts, the data term is
#' the general (non-envelope) form and the log-det term is the same moving-mode
#' assembly as FOCEI but built from p=1/R.  Same parameter order as
#' [.foceiAnalyticSubjectR].
#' @noRd
.foceiAnalyticSubjectRfoce <- function(
  E,
  ehat,
  Om,
  ef,
  neta,
  nth,
  nsg,
  sgVar,
  omd,
  ndir = neta,
  dirTh = seq_len(nth),
  Oi = solve(Om),
  E0 = NULL,
  foceType = 0L
) {
  tr <- function(M) sum(diag(M))
  a <- E$a
  A <- E$A
  Ath <- E$Ath
  f <- E$f
  y <- E$y
  # CORRECTED FOCE (foceType=0): the variance R0 is frozen at the eta=0 POPULATION
  # prediction f0 (E0$f), with population sensitivities a0/A0 (E0$a/E0$A) supplying R0's
  # theta-chain.  The residual/numerator/inner sensitivities (y-f, f, a, A, Ath) stay at
  # eta-hat.  R0 is eta-independent (dR0/deta=0), so q1=1/R0, q2=0, pF1=0, r3=0; its
  # theta/sigma derivatives (through f0) enter as a0-chain corrections on the `th`
  # accessors only.  "foce+" (foceType=1) keeps the live conditional R: the live-R
  # pieces carry the dR/df chain through f's own sensitivities, so no f0 solve/chain.
  .fc <- if (identical(as.integer(foceType), 1L)) ef$focePlus else ef$foce
  f0 <- if (!is.null(E0)) E0$f else f
  evf <- function(e) ef$ev(e, f, y, f0)
  rd <- list(r1 = evf(.fc$sc$r1), r2 = evf(.fc$sc$r2), r3 = evf(.fc$sc$r3)) # full rho (Phi), R0
  qd <- list(q0 = evf(.fc$sc$q0), q1 = evf(.fc$sc$q1), q2 = evf(.fc$sc$q2)) # FOCE inner gradient coef, R0
  pf <- list(p = evf(.fc$sc$pF), p1 = evf(.fc$sc$pF1), p2 = evf(.fc$sc$pF2)) # FOCE determinant p = 1/R0
  np <- nth + nsg + omd$nom
  ei <- seq_len(neta)
  di <- seq_len(ndir)
  ae <- a[, ei, drop = FALSE]
  .dirOf <- function(p) dirTh[p]
  # a0-chain (only when the variance depends on the population prediction, i.e. prop part)
  .cf0 <- isTRUE(.fc$dependsF0) && !is.null(E0)
  a0 <- if (.cf0) E0$a else NULL
  A0 <- if (.cf0) E0$A else NULL
  fq <- if (.cf0) {
    list(
      qf0 = evf(.fc$f0$qf0),
      qff0 = evf(.fc$f0$qff0),
      qf0f0 = evf(.fc$f0$qf0f0),
      pFf0 = evf(.fc$f0$pFf0),
      pFf0f0 = evf(.fc$f0$pFf0f0),
      rhof0 = evf(.fc$f0$rhof0),
      rhof0f0 = evf(.fc$f0$rhof0f0)
    )
  } else {
    NULL
  }

  # ---- Phi (data) pieces: FULL rho derivatives ----
  H <- Oi
  for (l in ei) {
    for (m in ei) {
      H[l, m] <- H[l, m] + sum(rd$r2 * a[, l] * a[, m] + rd$r1 * A[, l, m])
    }
  } # Phi_etaeta
  Ndat <- matrix(0, neta, ndir)
  for (l in ei) {
    for (d in di) {
      Ndat[l, d] <- sum(rd$r2 * a[, l] * a[, d] + rd$r1 * A[, l, d])
    }
  } # Phi_(eta,theta)
  # Phi_eta MINUS the inner score S_FOCE = Omega^-1 eta + sum(q0 a), which the inner problem
  # zeroes: subtracting it symbolically leaves the interaction remainder Phi_f - q0 and keeps
  # the inner solver's residual (which multiplies a not-small eta_ab) out of R (#1056).  Zero
  # for frozen-R FOCE and any eta-independent R (additive) -> the FOCEI envelope form exactly.
  gPhi <- vapply(ei, function(l) sum((rd$r1 - qd$q0) * a[, l]), numeric(1))

  # ---- FOCE inner (EBE) pieces: q-based Jacobian S_eta = Hf and its 3-tensor ----
  Hf <- Oi
  for (l in ei) {
    for (m in ei) {
      Hf[l, m] <- Hf[l, m] + sum(qd$q1 * a[, l] * a[, m] + qd$q0 * A[, l, m])
    }
  } # S_eta = Hf
  HfInv <- solve(Hf)
  Nf <- matrix(0, neta, ndir)
  for (l in ei) {
    for (d in di) {
      Nf[l, d] <- sum(qd$q1 * a[, l] * a[, d] + qd$q0 * A[, l, d])
    }
  } # S_(eta,theta)
  Tnf <- array(0, c(neta, ndir, ndir))
  for (l in ei) {
    for (s in di) {
      for (t in di) {
        Tnf[l, s, t] <- sum(
          qd$q2 *
            a[, l] *
            a[, s] *
            a[, t] +
            qd$q1 * (A[, l, s] * a[, t] + A[, l, t] * a[, s] + A[, s, t] * a[, l]) +
            qd$q0 * Ath[, l, s, t]
        )
      }
    }
  } # S_etaeta

  # ---- determinant H~ (p = 1/R) pieces (same moving-mode assembly as FOCEI) ----
  Ht <- Oi
  for (l in ei) {
    for (m in ei) {
      Ht[l, m] <- Ht[l, m] + sum(pf$p * a[, l] * a[, m])
    }
  }
  Hti <- solve(Ht)
  ouAA <- function(v) {
    M <- matrix(0, neta, neta)
    for (l in ei) {
      for (m in ei) {
        M[l, m] <- sum(v * a[, l] * a[, m])
      }
    }
    M
  }
  dHtD <- lapply(di, function(s) {
    D <- matrix(0, neta, neta)
    for (l in ei) {
      for (m in ei) {
        D[l, m] <- sum(pf$p1 * a[, s] * a[, l] * a[, m] + pf$p * A[, l, s] * a[, m] + pf$p * a[, l] * A[, m, s])
      }
    }
    D
  })
  d2HtDD <- lapply(di, function(s) {
    lapply(di, function(t) {
      D <- matrix(0, neta, neta)
      for (l in ei) {
        for (m in ei) {
          D[l, m] <- sum(
            pf$p2 *
              a[, s] *
              a[, t] *
              a[, l] *
              a[, m] +
              pf$p1 *
                (A[, s, t] *
                  a[, l] *
                  a[, m] +
                  a[, s] * A[, l, t] * a[, m] +
                  a[, s] * a[, l] * A[, m, t] +
                  a[, t] * A[, l, s] * a[, m] +
                  a[, t] * a[, l] * A[, m, s]) +
              pf$p * (Ath[, l, s, t] * a[, m] + A[, l, s] * A[, m, t] + A[, l, t] * A[, m, s] + a[, l] * Ath[, m, s, t])
          )
        }
      }
      D
    })
  })
  Cen <- vapply(ei, function(l) 0.5 * tr(Hti %*% dHtD[[l]]), numeric(1))
  Cee <- matrix(0, neta, neta)
  for (s in ei) {
    for (t in ei) {
      Cee[s, t] <- 0.5 * (tr(Hti %*% d2HtDD[[s]][[t]]) - tr(Hti %*% dHtD[[s]] %*% Hti %*% dHtD[[t]]))
    }
  }

  typ <- function(p) {
    if (p <= nth) {
      "th"
    } else if (p <= nth + nsg) {
      "sg"
    } else {
      "om"
    }
  }
  sgi <- function(p) sgVar[p - nth]
  omc <- function(p) p - nth - nsg
  perR <- function(p) lapply(.fc$per[[sgi(p)]][c("rf", "rff")], evf) # rho sigma partials (Phi), R0
  perQ <- function(p) list(qs = evf(.fc$per[[sgi(p)]]$qs), qsf = evf(.fc$per[[sgi(p)]]$qsf)) # FOCE inner sigma, R0
  perP <- function(p) list(ps = evf(.fc$per[[sgi(p)]]$psF), pf = evf(.fc$per[[sgi(p)]]$pfF)) # FOCE det sigma, R0
  # sigma x population-prediction cross fields (a0-chain of the sigma x theta blocks)
  PVf0 <- function(p) lapply(.fc$perf0[[sgi(p)]], evf) # qf0s, pFf0s, rhof0s
  pairKey <- function(aa, bb) {
    s1 <- sgi(aa)
    s2 <- sgi(bb)
    if (paste0(s1, s2) %in% names(.fc$pair)) paste0(s1, s2) else paste0(s2, s1)
  }
  pairR <- function(aa, bb) lapply(.fc$pair[[pairKey(aa, bb)]][c("rss", "rfss")], evf)
  pairQ <- function(aa, bb) list(qss = evf(.fc$pair[[pairKey(aa, bb)]]$qss))
  pairP <- function(aa, bb) list(pss = evf(.fc$pair[[pairKey(aa, bb)]]$pssF))

  # ---- data-side accessors (Phi partials) ----
  # a0-correction to a theta-derivative of q0=Phi_f: d(q0)/d(theta) picks up qf0*a0 (the
  # population prediction moves with theta); rho_ff0 == qf0.
  McolData <- function(p) {
    t <- typ(p) # Phi_(eta,p)
    if (t == "th") {
      v <- Ndat[, .dirOf(p)]
      if (.cf0) {
        v <- v + as.numeric(crossprod(ae, fq$qf0 * a0[, .dirOf(p)]))
      }
      return(v)
    }
    if (t == "sg") {
      return(as.numeric(crossprod(ae, perR(p)$rf)))
    }
    as.numeric(omd$dOi[[omc(p)]] %*% ehat)
  }
  d2Phi <- function(aa, bb) {
    ta <- typ(aa)
    tb <- typ(bb) # Phi_(p,p) at fixed eta
    if (ta == "th" && tb == "th") {
      da <- .dirOf(aa)
      db <- .dirOf(bb)
      v <- sum(rd$r2 * a[, da] * a[, db] + rd$r1 * A[, da, db])
      if (.cf0) {
        v <- v +
          sum(
            fq$qf0 *
              (a[, da] * a0[, db] + a0[, da] * a[, db]) +
              fq$rhof0f0 * a0[, da] * a0[, db] +
              fq$rhof0 * A0[, da, db]
          )
      }
      return(v)
    }
    if (ta == "om" && tb == "om") {
      return(0.5 * as.numeric(t(ehat) %*% omd$d2Oi[[omc(aa)]][[omc(bb)]] %*% ehat) + 0.5 * omd$d2LD[omc(aa), omc(bb)])
    }
    if (ta == "om" || tb == "om") {
      return(0)
    }
    if (ta == "sg" && tb == "sg") {
      return(sum(pairR(aa, bb)$rss))
    }
    thp <- if (ta == "th") aa else bb
    sg <- if (ta == "th") bb else aa
    v <- as.numeric(crossprod(a[, .dirOf(thp)], perR(sg)$rf))
    if (.cf0) {
      v <- v + as.numeric(crossprod(a0[, .dirOf(thp)], PVf0(sg)$rhof0s))
    }
    v
  }

  # ---- EBE-side accessors (S_FOCE partials); S=Phi_eta, so S_p carries the same qf0*a0
  # theta-chain as McolData; the eta-role indices (contracted with etaP) get no a0 term ----
  McolEBE <- function(p) {
    t <- typ(p) # S_p
    if (t == "th") {
      v <- Nf[, .dirOf(p)]
      if (.cf0) {
        v <- v + as.numeric(crossprod(ae, fq$qf0 * a0[, .dirOf(p)]))
      }
      return(v)
    }
    if (t == "sg") {
      return(as.numeric(crossprod(ae, perQ(p)$qs)))
    }
    as.numeric(omd$dOi[[omc(p)]] %*% ehat)
  }
  SmatEBE <- function(p) {
    t <- typ(p) # S_(p,eta), eta-role s
    if (t == "th") {
      d <- .dirOf(p)
      M <- matrix(0, neta, ndir)
      for (l in ei) {
        for (s in di) {
          M[l, s] <- Tnf[l, d, s]
        }
      }
      if (.cf0) {
        for (l in ei) {
          for (s in ei) {
            M[l, s] <- M[l, s] + sum(fq$qff0 * a[, s] * a0[, d] * a[, l] + fq$qf0 * a0[, d] * A[, l, s])
          }
        }
      }
      return(M)
    }
    if (t == "om") {
      return(omd$dOi[[omc(p)]])
    }
    P <- perQ(p)
    M <- matrix(0, neta, ndir)
    for (l in ei) {
      for (s in di) {
        M[l, s] <- sum(P$qsf * a[, s] * a[, l] + P$qs * A[, l, s])
      }
    }
    M
  }
  SvecEBE <- function(aa, bb) {
    ta <- typ(aa)
    tb <- typ(bb) # S_(p,p)
    if (ta == "th" && tb == "th") {
      da <- .dirOf(aa)
      db <- .dirOf(bb)
      v <- Tnf[, da, db]
      if (.cf0) {
        w <- fq$qff0 *
          (a[, da] * a0[, db] + a0[, da] * a[, db]) +
          fq$qf0f0 * a0[, da] * a0[, db] +
          fq$qf0 * A0[, da, db]
        for (l in ei) {
          v[l] <- v[l] + sum(w * a[, l] + fq$qf0 * (a0[, da] * A[, l, db] + a0[, db] * A[, l, da]))
        }
      }
      return(v)
    }
    if (ta == "om" && tb == "om") {
      return(as.numeric(omd$d2Oi[[omc(aa)]][[omc(bb)]] %*% ehat))
    }
    if (ta == "om" || tb == "om") {
      return(rep(0, neta))
    }
    if (ta == "sg" && tb == "sg") {
      return(as.numeric(crossprod(ae, pairQ(aa, bb)$qss)))
    }
    thp <- if (ta == "th") aa else bb
    sg <- if (ta == "th") bb else aa
    v <- SmatEBE(sg)[, .dirOf(thp)]
    if (.cf0) {
      v <- v + as.numeric(crossprod(ae, PVf0(sg)$qf0s * a0[, .dirOf(thp)]))
    }
    v
  }

  # ---- determinant-side accessors (H~ partials, p = 1/R0).  dHtD/d2HtDD are eta-role
  # (pF1=pF2=0), so a theta-derivative of pF=1/R0 adds a pFf0*a0 chain on the `th` blocks. ----
  dHt_p <- function(p) {
    t <- typ(p)
    if (t == "th") {
      D <- dHtD[[.dirOf(p)]]
      if (.cf0) {
        d <- .dirOf(p)
        for (m in ei) {
          for (n in ei) {
            D[m, n] <- D[m, n] + sum(fq$pFf0 * a0[, d] * a[, m] * a[, n])
          }
        }
      }
      return(D)
    }
    if (t == "sg") {
      return(ouAA(perP(p)$ps))
    }
    omd$dOi[[omc(p)]]
  }
  d2HtEtaP <- function(p, l) {
    t <- typ(p)
    if (t == "th") {
      D <- d2HtDD[[.dirOf(p)]][[l]]
      if (.cf0) {
        d <- .dirOf(p)
        for (m in ei) {
          for (n in ei) {
            D[m, n] <- D[m, n] + sum(fq$pFf0 * a0[, d] * (A[, m, l] * a[, n] + a[, m] * A[, n, l]))
          }
        }
      }
      return(D)
    }
    if (t == "om") {
      return(matrix(0, neta, neta))
    }
    P <- perP(p)
    D <- matrix(0, neta, neta)
    for (s in ei) {
      for (m in ei) {
        D[s, m] <- sum(P$pf * a[, l] * a[, s] * a[, m] + P$ps * (A[, s, l] * a[, m] + a[, s] * A[, m, l]))
      }
    }
    D
  }
  d2Ht_pp <- function(aa, bb) {
    ta <- typ(aa)
    tb <- typ(bb)
    if (ta == "th" && tb == "th") {
      da <- .dirOf(aa)
      db <- .dirOf(bb)
      D <- d2HtDD[[da]][[db]]
      if (.cf0) {
        for (m in ei) {
          for (n in ei) {
            D[m, n] <- D[m, n] +
              sum(
                fq$pFf0f0 *
                  a0[, da] *
                  a0[, db] *
                  a[, m] *
                  a[, n] +
                  fq$pFf0 * A0[, da, db] * a[, m] * a[, n] +
                  fq$pFf0 * (a0[, da] * A[, m, db] + a0[, db] * A[, m, da]) * a[, n] +
                  fq$pFf0 * (a0[, da] * A[, n, db] + a0[, db] * A[, n, da]) * a[, m]
              )
          }
        }
      }
      return(D)
    }
    if (ta == "om" && tb == "om") {
      return(omd$d2Oi[[omc(aa)]][[omc(bb)]])
    }
    if (ta == "om" || tb == "om") {
      return(matrix(0, neta, neta))
    }
    if (ta == "sg" && tb == "sg") {
      return(ouAA(pairP(aa, bb)$pss))
    }
    thp <- if (ta == "th") aa else bb
    sg <- if (ta == "th") bb else aa
    d <- .dirOf(thp)
    D <- d2HtEtaP(sg, d)
    if (.cf0) {
      P <- PVf0(sg)
      for (m in ei) {
        for (n in ei) {
          D[m, n] <- D[m, n] + sum(P$pFf0s * a0[, d] * a[, m] * a[, n])
        }
      }
    }
    D
  }
  Cpe <- function(p, l) 0.5 * (tr(Hti %*% d2HtEtaP(p, l)) - tr(Hti %*% dHt_p(p) %*% Hti %*% dHtD[[l]]))
  Cpp <- function(aa, bb) 0.5 * (tr(Hti %*% d2Ht_pp(aa, bb)) - tr(Hti %*% dHt_p(aa) %*% Hti %*% dHt_p(bb)))

  npE <- np
  .McD <- lapply(1:npE, McolData) # Phi_(eta,p), cached
  # eta_p = -Hf^-1 S_p
  etaP <- matrix(vapply(1:npE, function(p) as.numeric(-HfInv %*% McolEBE(p)), numeric(neta)), nrow = neta)
  eta2 <- function(aa, bb) {
    # eta_ab (2nd EBE deriv)
    b <- SvecEBE(aa, bb) +
      SmatEBE(aa)[, ei, drop = FALSE] %*% etaP[, bb] +
      SmatEBE(bb)[, ei, drop = FALSE] %*% etaP[, aa]
    for (l in ei) {
      b[l] <- b[l] + as.numeric(t(etaP[, aa]) %*% Tnf[l, ei, ei] %*% etaP[, bb])
    }
    as.numeric(-HfInv %*% b)
  }
  .CpeRow <- lapply(1:npE, function(p) vapply(ei, function(l) Cpe(p, l), numeric(1)))
  R <- matrix(0, npE, npE)
  for (aa in 1:npE) {
    for (bb in aa:npE) {
      # R is symmetric -- fill upper, mirror
      e_ab <- eta2(aa, bb)
      # data term (general, non-envelope), Phi part:
      #   F_ab + F_aeta eta_b + F_beta eta_a + eta_a' F_etaeta eta_b + F_eta eta_ab
      dat <- d2Phi(aa, bb) +
        sum(.McD[[aa]] * etaP[, bb]) +
        sum(.McD[[bb]] * etaP[, aa]) +
        as.numeric(t(etaP[, aa]) %*% H %*% etaP[, bb]) +
        sum(gPhi * e_ab)
      # log-determinant term (moving mode), 0.5 log|H~| part
      ld <- Cpp(aa, bb) +
        sum(.CpeRow[[aa]] * etaP[, bb]) +
        sum(.CpeRow[[bb]] * etaP[, aa]) +
        as.numeric(t(etaP[, aa]) %*% Cee %*% etaP[, bb]) +
        sum(Cen * e_ab)
      R[aa, bb] <- R[bb, aa] <- dat + ld
    }
  }
  R
}

#' Whether a solve's observation rows are the caller's observations, in order
#' @param solved times of the solve's observation (EVID 0) rows
#' @param times the observation times the caller expects
#' @return `TRUE`, or `FALSE` with the mismatch noted for the step that reports it
#' @noRd
.foceiAnalyticObsAligned <- function(solved, times) {
  if (length(solved) == 0L) {
    .foceiAnalyticNote("the augmented solve returned no observation rows")
    return(FALSE)
  }
  if (length(solved) != length(times)) {
    .foceiAnalyticNote(sprintf("%d observation rows solved for %d observations", length(solved), length(times)))
    return(FALSE)
  }
  if (any(solved != times)) {
    .foceiAnalyticNote("solved observation times differ from the data's")
    return(FALSE)
  }
  TRUE
}

#' The augmented model with the fit's solve settings
#'
#' Set on every return and never cached: a model outlives its fit.
#' @param am augmented model, or `NULL`
#' @param ui the fit's ui
#' @return `am` with `rxControl`
#' @noRd
.foceiAugControl <- function(am, ui) {
  if (!is.null(am)) {
    am$rxControl <- rxode2::rxGetControl(ui, "rxControl", NULL)
    am$cores <- .optExprCores(ui)
  }
  am
}

# rxSolve() of an augmented model leaves its (wider) event-sensitivity shape installed;
# .foceiAnalyticRxSolve() puts back the shape that was live on entry.
.foceiEsShapeSave <- function() {
  tryCatch(get(".rxEventSensShapeSave", envir = asNamespace("rxode2"))(), error = function(e) NULL)
}

.foceiEsShapeRestore <- function(buf) {
  # .rxEventSensShapeRestore() returns NULL on success and errors on a foreign buffer
  .ok <- !is.null(buf) &&
    tryCatch(
      {
        get(".rxEventSensShapeRestore", envir = asNamespace("rxode2"))(buf)
        TRUE
      },
      error = function(e) FALSE
    )
  if (!.ok) {
    tryCatch(rxode2::rxEventSensDeactivate(), error = function(e) NULL)
  }
  invisible(.ok)
}

# The settings of a fit that its augmented solves leave out: rxSolve()'s defaults hold there
.foceiAnalyticSolveOwn <- list(
  # The integrator.  The augmented model is written as ODEs (also for matExp(), whose method = "indLin" does not
  # solve them), is solved forward (not by an adjoint method) and at a tolerance that low order methods do not reach
  method = c(
    "method",
    "stiff2",
    "dense",
    "cvodeLinSolver",
    "autoSwitchMaxStiff",
    "autoSwitchMaxNonstiff",
    "autoSwitchStiffFirst",
    "autoSwitchNonstifftol",
    "autoSwitchStifftol",
    "autoSwitchDtfac",
    "autoSwitchSwitchMax",
    "lsodaSensBlock",
    "band",
    "useLinCmt"
  ),
  # The sensitivities are the result here: not at the looser tolerances of the fit
  tolerance = c("atolSens", "rtolSens", "ssAtolSens", "ssRtolSens"),
  # One row for each observation, in memory
  rows = c("from", "to", "by", "length.out", "file", "chunkSize", "serializeFile", "updateObject", "keep", "drop"),
  # Nothing is simulated
  simulation = c("omega", "sigma", "thetaMat", "nStud", "nSub", "resample", "simVariability")
)

#' The rxSolve() settings of an augmented solve
#'
#' The fit's own solve settings (covariate interpolation, maxsteps, steady-state
#' tolerances, ...), but for those of `.foceiAnalyticSolveOwn`, with what the
#' augmented solve sets itself on top.
#' @inheritParams .foceiAnalyticRxSolve
#' @param extra further settings that win over the fit's
#' @return list of arguments
#' @noRd
.foceiAnalyticSolveArgs <- function(aug, tol, extra = list()) {
  .own <- c(
    list(
      cores = if (is.null(aug$cores)) 0L else aug$cores, # the fit's rxControl threads
      returnType = "data.frame",
      addDosing = NULL, # observation (EVID 0) records only
      atol = tol[1],
      rtol = tol[length(tol)]
    ),
    extra
  )
  .fit <- as.list(aug$rxControl)
  # a fit expands these to its inner model's states (rxControlUpdateSens()), the model's own first
  for (.n in intersect(c("ssAtol", "ssRtol"), names(.fit))) {
    .fit[[.n]] <- .fit[[.n]][1]
  }
  c(.fit[setdiff(names(.fit), c(names(.own), unlist(.foceiAnalyticSolveOwn)))], .own)
}

#' Solve an augmented sensitivity model at its observation (EVID 0) records
#'
#' The one rxSolve() of an augmented model, for a subject ([.foceiAnalyticSolveFA]) or
#' the population ([.foceiAnalyticSolveAll]'s fallback from the shared pool).  Benign
#' solver warnings are muffled; an error returns `NULL` with what rxSolve() said noted.
#' @param aug augmented model ([.foceiAnalyticAugModelDirs])
#' @param params named parameters, or a data frame with one row per subject
#' @param ev event data
#' @param tol `atol` then `rtol`; a single value is both
#' @return the solve as a data frame, or `NULL`
#' @noRd
.foceiAnalyticRxSolve <- function(aug, params, ev, tol) {
  .foceiAnalyticNote(NULL)
  .esKeep <- .foceiEsShapeSave()
  on.exit(.foceiEsShapeRestore(.esKeep), add = TRUE)
  # DDE: force pure dop853 (dense, no Jacobian).  Its 8th-order dense history reproduces the
  # delayed sensitivity solve exactly and needs no Jacobian, so it sidesteps the composite/ros4
  # on-the-fly Jacobian generation for this THETA/ETA-named augmented model.
  .ddeArgs <- if (isTRUE(rxode2::rxModelVars(aug$augMod)$flags[["hasDelay"]] == 1L)) {
    list(method = "dop853", stiff2 = 0L, dense = TRUE)
  } else {
    list()
  }
  tryCatch(
    withCallingHandlers(
      as.data.frame(do.call(
        rxode2::rxSolve,
        c(
          list(aug$augMod, params = params, events = .foceiAnalyticEvents(aug, ev)), # pre-translated events
          .foceiAnalyticSolveArgs(aug, tol, .ddeArgs)
        )
      )),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) .foceiAnalyticNote(paste0("rxSolve: ", conditionMessage(e)))
  )
}

#' Base subject solve: `f` plus the 1st/2nd analytic sensitivities (`a`, `A`), no
#' 3rd-order Shi tensor.  Shared by [.foceiAnalyticSolveSubjectFD3] (which adds `Ath`),
#' the AGQ node solves and the VAE decoder.  A failed solve returns `NULL` -> FD
#' fallback.  The rows are the solve's observation (EVID 0) records, so an EVID 2 or
#' missing-DV record at an observation time is not one; `times` only confirms they line
#' up with the caller's observations.
#' @noRd
.foceiAnalyticSolveFA <- function(aug, params, ev, times, tol = 1e-10) {
  dirs <- aug$dirs
  nd <- length(dirs)
  .d <- .foceiAnalyticRxSolve(aug, params, ev, tol)
  if (is.null(.d)) {
    return(NULL)
  }
  if (!.foceiAnalyticObsAligned(.d$time, times)) {
    return(NULL)
  }
  .fD <- if (is.null(aug$fDirs)) dirs else aug$fDirs # sigma-skip: f-sensitivities only over f-directions
  if (!all(c("rx_predf_", paste0("rx_f1_", .fD)) %in% names(.d))) {
    return(.foceiAnalyticNote("the augmented solve lacks sensitivity columns"))
  }
  no <- nrow(.d)
  a <- matrix(0, no, nd)
  a[, match(.fD, dirs)] <- vapply(.fD, function(q) .d[[paste0("rx_f1_", q)]], numeric(no))
  A <- array(0, c(no, nd, nd))
  for (r in seq_len(nrow(aug$P2))) {
    # only i<=j emitted -> mirror to i>j (f-dir pairs)
    .ii <- match(aug$P2$i[r], dirs)
    .jj <- match(aug$P2$j[r], dirs)
    .v2 <- .d[[paste0("rx_f2_", aug$P2$i[r], "_", aug$P2$j[r])]]
    A[, .ii, .jj] <- .v2
    A[, .jj, .ii] <- .v2
  }
  .out <- list(f = .d$rx_predf_, a = a, A = A)
  if (isTRUE(aug$hasRvar)) {
    .out <- c(.out, .foceiReadRvar(.d, aug, no))
  }
  .out
}

#' Read the residual variance R and its 1st/2nd direction sensitivities (aR, AR)
#' from an augmented solve (rx_rvarf_ / rx_rvar1_<dir> / rx_rvar2_<i>_<j>).  The
#' `rx_..._` naming keeps even constant sensitivities as real output columns, so
#' every piece is read directly from the solve.
#' @noRd
.foceiReadRvar <- function(.d, aug, no) {
  dirs <- aug$dirs
  nd <- length(dirs)
  P2 <- if (is.null(aug$P2r)) aug$P2 else aug$P2r # rvar2 spans every direction
  aR <- matrix(vapply(dirs, function(q) .d[[paste0("rx_rvar1_", q)]], numeric(no)), no, nd)
  AR <- array(0, c(no, nd, nd))
  for (r in seq_len(nrow(P2))) {
    .ii <- match(P2$i[r], dirs)
    .jj <- match(P2$j[r], dirs)
    .v2 <- .d[[paste0("rx_rvar2_", P2$i[r], "_", P2$j[r])]]
    AR[, .ii, .jj] <- .v2
    AR[, .jj, .ii] <- .v2
  }
  .out <- list(R = .d$rx_rvarf_, aR = aR, AR = AR)
  # sigma pseudo-directions: dR/dsigma (Rsig), d2R/(dsigma ddir) (RsigDir), and
  # d2R/(dsigma dsigma') (Rsig2), keyed by the error-parameter theta indices sigTh.
  .sig <- aug$sigTh
  if (length(.sig) > 0L) {
    .out$Rsig <- matrix(vapply(.sig, function(n) .d[[paste0("rx_rsig_", n, "_")]], numeric(no)), no, length(.sig))
    .out$RsigDir <- array(
      vapply(
        .sig,
        function(n) {
          vapply(dirs, function(q) .d[[paste0("rx_rsig1_", n, "_", q)]], numeric(no))
        },
        matrix(0, no, nd)
      ),
      c(no, nd, length(.sig))
    )
    .Rs2 <- array(0, c(no, length(.sig), length(.sig)))
    for (a in seq_along(.sig)) {
      for (b in seq_along(.sig)[seq_along(.sig) >= a]) {
        .v <- .d[[paste0("rx_rsig2_", .sig[a], "_", .sig[b])]]
        .Rs2[, a, b] <- .v
        .Rs2[, b, a] <- .v
      }
    }
    .out$Rsig2 <- .Rs2
  }
  .out <- .foceiFloorRvar(.out)
  if (isTRUE(aug$hasTrans)) {
    .out$trans <- list(yj = .d$rx_tyj_, lambda = .d$rx_tlambda_, low = .d$rx_tlow_, hi = .d$rx_thi_)
    # d lambda / d (each estimated lambda) per row: whose lambda transforms the row
    .out$trans$lamD <- lapply(aug$lamD, function(n) .d[[n]])
  }
  .out
}

#' The `interaction` of a fit's likelihood
#'
#' saem, nlme, vae, emvi and fbvi finalize their fits with an output pass that
#' evaluates the FOCE objective at their own ETAs, so the control
#' `fit$finalUi` carries says `interaction = 0` whatever likelihood the method
#' uses.  The fit's FOCEi control (`fit$foceiControl`) has the method's own; in
#' the FOCEI family the two are the same.
#' @param fit nlmixr2 fit
#' @param ui `fit$finalUi`, used when the fit has no FOCEi control
#' @return 1L (FOCEI) or 0L (FOCE)
#' @noRd
.foceiFitInteraction <- function(fit, ui) {
  .i <- tryCatch(fit$foceiControl$interaction, error = function(e) NULL)
  if (!checkmate::testIntegerish(.i, len = 1L, any.missing = FALSE)) {
    .i <- rxode2::rxGetControl(ui, "interaction", 1L)
  }
  as.integer(.i)
}

#' Does an estimated boxCox/yeoJohnson lambda meet a finite LIMIT (M2/M4)?
#'
#' The transformed LIMIT moves with lambda by its own derivative, which the
#' covariance kernels do not carry (#2043), so such fits keep the FD covariance.
#' @param ui the fit's ui
#' @param data the fit's data
#' @return `TRUE` when the analytic covariance has to decline
#' @noRd
.foceiAnalyticLambdaLimit <- function(ui, data) {
  .ini <- ui$iniDf
  .lam <- !is.na(.ini$err) & .ini$err %in% c("boxCox", "yeoJohnson") & !.iniIsFixed(.ini, .ini$name)
  any(.lam) && !is.null(data$LIMIT) && any(is.finite(data$LIMIT))
}

#' Is any observation censored (CENS != 0) or given a finite LIMIT?
#' @param data the fit's data
#' @return logical
#' @noRd
.foceiAnalyticHasCens <- function(data) {
  (!is.null(data$CENS) && any(data$CENS != 0, na.rm = TRUE)) ||
    (!is.null(data$LIMIT) && any(is.finite(data$LIMIT)))
}

#' Why the data or the objective's control keeps the analytic covariance on FD
#'
#' Only the laplace censored determinant stays on FD (gauss is analytic), and the
#' analytic R differentiates the Gauss-Newton determinant, not detHessian='conditional'
#' nor the exact Hessian of a Laplace or dnorm() objective.
#' @param ui the fit's ui
#' @param data the fit's data
#' @param hasCens `.foceiAnalyticHasCens(data)`
#' @return the decline reason, or `NULL` when in scope
#' @noRd
.foceiAnalyticDataDecline <- function(ui, data, hasCens) {
  if (hasCens && as.integer(rxode2::rxGetControl(ui, "censOption", 0L)) == 1L) {
    return("censoring with censOption='laplace'")
  }
  if (.foceiAnalyticLambdaLimit(ui, data)) {
    return("an estimated lambda with LIMIT (M2/M4) data")
  }
  if (identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional")) {
    return("detHessian='conditional'")
  }
  # a Laplace objective has the exact ETA Hessian in its log-determinant; so has a dnorm()
  # endpoint.  The est test covers setCov(), whose ui keeps the Gaussian endpoint.
  if (
    isTRUE(rxode2::rxGetControl(ui, "est", "") %in% c("laplace", "mlaplace", "ilaplace")) ||
      any(ui$predDfFocei$distribution == "dnorm")
  ) {
    return("the exact Laplace Hessian (est = \"laplace\" or a dnorm() endpoint)")
  }
  NULL
}

#' Compute the full analytic FOCEI covariance (theta + sigma + Omega) for a fitted
#' object, or `NULL` when out of scope / the augmented solve fails.  The cached,
#' env-installing entry point is [foceiCovAnalytic]; this is the raw compute.
#' @param fit a fitted nlmixr2 focei object
#' @return list(cov, se, R, params, method) or `NULL`
#' @noRd
.foceiCovAnalyticCalc <- function(fit) {
  .foceiAnalyticWhyReset()
  ui <- rxode2::rxUiDecompress(fit$finalUi)
  # a fit whose model was put back (a fix()ed parameter) has no control on it, where the gates, the
  # residual model and the solves read the fit's settings
  if (!exists("control", envir = ui, inherits = FALSE)) {
    .ctl <- unclass(tryCatch(fit$foceiControl, error = function(e) NULL))
    .ctl$rxControl <- fit$control$rxControl
    .ctl$est <- fit$est
    assign("control", .ctl, envir = ui)
    on.exit(rm("control", envir = ui), add = TRUE)
  }
  if (!.hasRxSens()) {
    return(.foceiAnalyticFallback("an rxode2 without symbolic sensitivities"))
  }
  # FO/FOI is out of scope (the analytic (f,R) path is a FOCEI/FOCE observed information).  The
  # runtime `fo` flag is not persisted to fit$finalUi, so this standalone entry also keys on the
  # persisted estimation method (ui$control$est) -- otherwise an FO fit would be silently assembled
  # as FOCE and mislabelled "analytic".  (The live covType="analytic" hook reads the in-fit ui
  # where `fo` is set, and FO forces covMethod=0, so the production path is already safe.)
  if (
    isTRUE(as.logical(rxode2::rxGetControl(ui, "fo", FALSE))) ||
      isTRUE(rxode2::rxGetControl(ui, "est", "") %in% c("fo", "foi"))
  ) {
    return(.foceiAnalyticFallback("the FO/FOI method"))
  }
  # linCmt() has no symbolic state sensitivities for the augmented model
  if (.foceiUsesLinCmt(ui)) {
    return(.foceiAnalyticFallback("a linCmt() model"))
  }
  if (.foceiUsesLagVar(ui)) {
    return(.foceiAnalyticFallback("lag() of a calculated variable"))
  }
  if (.foceiUsesAr(ui)) {
    return(.foceiAnalyticFallback("an ar() residual"))
  }
  if (.foceiCholSECovActive(ui)) {
    return(.foceiAnalyticFallback(.foceiCholSECovReason))
  }
  if (.likPenaltyInfo()[["n"]] > 0L || is.data.frame(fit$env$likPenalty)) {
    return(.foceiAnalyticFallback(.foceiLikPenaltyReason))
  }
  interaction <- .foceiFitInteraction(fit, ui) # 1 FOCEI / 0 FOCE
  # FOCE variance mode (0 "nonmem" frozen R0, 1 "foce+" live R); FOCEI ignores it
  foceType <- if (interaction == 0L) as.integer(rxode2::rxGetControl(ui, "foceType", 0L)) else 0L
  # AGQ needs interaction=1 -- see .foceiCalcRanalytic for why this gate is load-bearing.
  if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L && interaction != 1L) {
    return(.foceiAnalyticFallback("adaptive Gaussian quadrature (nAGQ > 1) without interaction"))
  }
  # IOV is out of scope; read from this fit's ui (.uiHasIov(), before or after the
  # IOV rewrite), not the process-global .uiIovEnv, which reflects the last
  # model preprocessed
  if (.uiHasIov(ui)) {
    return(.foceiAnalyticFallback("inter-occasion variability (IOV)"))
  }
  # a repeated (same()) block that is not IOV
  .sm0 <- ui$omegaSameMap
  if (length(.sm0) > 0L && any(.sm0 != 0L)) {
    return(.foceiAnalyticFallback("a repeated (SAME) omega block"))
  }
  # read the residual models before the data declines, as the fit does: a Laplace or dnorm()
  # reason must not stand in for a non-normal endpoint
  ef <- .foceiAnalyticErrFull(ui)
  if (is.null(ef)) {
    return(.foceiAnalyticFallback("a residual error model the analytic covariance cannot read", keep = TRUE))
  }
  # censored (M2/M3/M4): FOCEI and FOCE with censOption="gauss" are in scope (censored score
  # partials + Gauss-Newton determinant); only the laplace censored determinant uses FD.
  .hasCens <- .foceiAnalyticHasCens(fit$dataSav)
  .why <- .foceiAnalyticDataDecline(ui, fit$dataSav, .hasCens)
  if (!is.null(.why)) {
    return(.foceiAnalyticFallback(.why))
  }

  # AGQ scope -- see .foceiCalcRanalytic for why this must gate above the routing (IOV is
  # already declined outright on this path).
  if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L) {
    .agqLo <- suppressWarnings(as.numeric(rxode2::rxGetControl(ui, "agqLow", -Inf)))
    .agqHi <- suppressWarnings(as.numeric(rxode2::rxGetControl(ui, "agqHi", Inf)))
    .why <- if (isTRUE(ef$residRead)) {
      "a residual-error parameter that the predictions read"
    } else if (isTRUE(ef$foceiOnly)) {
      "a general or multi-endpoint residual variance"
    } else if (.hasCens) {
      "censored observations"
    } else if (isTRUE(is.finite(.agqLo)) || isTRUE(is.finite(.agqHi))) {
      "a finite agqLow/agqHi node clamp"
    } else if (!identical(rxode2::rxGetControl(ui, "agqCenter", "mode"), "mode")) {
      "a grid not centred on each EBE"
    } else {
      NULL
    }
    if (!is.null(.why)) {
      return(.foceiAnalyticFallback(paste0("adaptive Gaussian quadrature (nAGQ > 1) with ", .why)))
    }
  }

  ini <- ui$iniDf
  .map <- .foceiEtaThetaMap(ui) # theta <-> eta pairing
  etaNames <- .map$etaNames
  neta <- length(etaNames)
  if (neta == 0L) {
    return(.foceiAnalyticFallback("no random effects"))
  }
  thetaForEta <- .map$thetaForEta
  # a non-mu-ref (orphan) eta is in scope: it keeps its own ETA_i_ sensitivity direction
  # and an eta-named Omega variance (matching the production hook); no theta maps to it.
  if (any(.iniIsFixed(ini, thetaForEta))) {
    # fixed structural theta breaks eta indexing
    return(.foceiAnalyticFallback("a fixed mu-referenced structural parameter"))
  }
  keep <- !.iniIsFixed(ini, ef$sgName)
  ef$sgVar <- ef$sgVar[keep]
  ef$sgName <- ef$sgName[keep] # drop fixed sigma
  Om <- fit$omega
  pairs <- .foceiOmegaPairs(Om, ini) # free Omega lower-triangle (declared blocks)
  omd <- .omegaVarCovDeriv(Om, pairs)

  # Uniform direction assembly (shared with the production covType="analytic" hook).
  .dir <- .foceiAnalyticDirections(
    ini,
    thetaForEta,
    ef$sgName,
    neta,
    sharedEta = unname(.foceiEtaOccurrence(ui) > 1L),
    sharedTheta = .foceiSharedThetas(ui)
  )
  if (is.null(.dir)) {
    return(.foceiAnalyticFallback("an unresolvable direction set"))
  }
  thStruct <- .dir$thStruct
  dirs <- .dir$dirs
  dirTh <- .dir$dirTh
  ndir <- .dir$ndir
  nth <- .dir$nth

  thRows <- ini[!is.na(ini$ntheta), , drop = FALSE]
  thRows <- thRows[order(thRows$ntheta), , drop = FALSE]
  # converged estimates (fit$theta), not ui$iniDf$est which can hold initials
  .thv <- fit$theta[thRows$name]
  if (anyNA(.thv)) {
    .thv <- thRows$est
  }
  th <- setNames(as.numeric(.thv), paste0("THETA_", seq_len(nrow(thRows)), "_"))
  ebes <- as.matrix(fit$eta[, etaNames, drop = FALSE])
  nsg <- length(ef$sgVar)

  # The C++ (f,R) cov (sigmas as directions), matching the live covType="analytic" hook.
  # (IOV already bowed out above.)  An estimated boxCox/yeoJohnson lambda sits in thStruct as
  # a theta-like direction, so name the sigma block with the lambda-excluded .dir$sgName
  # (matching the live hook's fullNm).
  .assembleRFR <- function() {
    .foceiAnalyticAssembleRFR(
      ui,
      th,
      ebes,
      fit$eta$ID,
      fit$dataSav,
      Om,
      ef,
      neta,
      length(.dir$dirP),
      .dir$dirP,
      omd,
      dirsCov = .dir$dirsCov,
      ndirCov = .dir$ndirCov,
      solveTol = .foceiAnalyticSolveTol(ui),
      interaction = interaction,
      foceType = foceType,
      lamDir = .dir$lamDir
    )
  }
  # as in .foceiCalcRanalyticAssemble(): the symbolic assembly only for AGQ nodes
  .general <- as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) <= 1L || isTRUE(ef$foceiOnly) || .hasCens
  R <- if (.general) {
    .assembleRFR()
  } else {
    .foceiAnalyticAssembleR(
      ui,
      th,
      ebes,
      fit$eta$ID,
      fit$dataSav,
      Om,
      ef,
      neta,
      nth,
      nsg,
      omd,
      dirs = dirs,
      dirTh = dirTh,
      ndir = ndir,
      solveTol = .foceiAnalyticSolveTol(ui),
      interaction = interaction,
      foceType = foceType
    )
  }
  if (inherits(R, "foceiFlooredR")) {
    if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L) {
      return(.foceiAnalyticFallback("a floored residual variance"))
    }
    R <- .assembleRFR()
    .general <- TRUE
  }
  if (is.null(R)) {
    return(.foceiAnalyticFallback("an observed information that would not assemble", scope = FALSE, keep = TRUE))
  }
  cov <- .foceiAnalyticSolve(R)
  if (is.null(cov)) {
    return(.foceiAnalyticFallback("an observed information that would not invert", scope = FALSE))
  }
  onm <- etaNames # Omega named by the eta (om.eta.cl)
  .sgNm <- .foceiAnalyticSgNames(.dir, ef, .general)
  if (is.null(.sgNm)) {
    return(.foceiAnalyticFallback("residual-error parameters the assembly did not order", scope = FALSE))
  }
  nm <- c(thStruct, .sgNm, .foceiOmegaCovNames(pairs, onm))
  dimnames(R) <- dimnames(cov) <- list(nm, nm)
  # `pd` is the caller's install gate: an observed information with a negative eigenvalue
  # (the outer optimizer stopped at a point that is not a local minimum) inverts to
  # negative variances and NaN SEs.  Report it rather than making each caller re-decide.
  # The reason names the parameters from the information R, when it fails too.
  .g <- .covGuard(cov)
  .gR <- if (!.g$ok) .covGuard(R)
  list(
    cov = cov,
    se = setNames(suppressWarnings(sqrt(diag(cov))), nm), # NaN flags non-PD
    R = R,
    params = nm,
    method = "analytic",
    pd = .g$ok,
    reason = if (.g$ok) {
      ""
    } else if (!is.null(.gR) && !.gR$ok) {
      .gR$reason
    } else {
      .g$reason
    }
  )
}

#' Why an analytic covariance failed its positive-definite gate
#'
#' A result cached by an older build carries no `reason`.
#' @param r a `.foceiCovAnalyticCalc()` result
#' @return the `.covGuard()`-style reason
#' @noRd
.foceiAnalyticPdReason <- function(r) {
  if (is.character(r$reason) && length(r$reason) == 1L && nzchar(r$reason)) r$reason else "is not positive definite"
}

#' Full analytic FOCEI covariance (theta + sigma + Omega) for a fitted object, or
#' `NULL` when out of scope / the augmented solve fails.
#'
#' The result is cached on the fit environment (`.covAnalytic`) and its `$cov` is
#' installed as the fit's `$cov` on the first call, so repeated calls -- and
#' `getVarCov()` -- return the stored covariance instead of recomputing the
#' augmented sensitivity solve every time.  A covariance that is not positive
#' definite is still returned (the caller asked for the analytic pieces) but is
#' NOT installed -- see the `$pd` gate.  The warning that says so is repeated on
#' the cached path: a second call hands back the same indefinite matrix, and
#' saying it once would leave that one silent.
#' @param fit a fitted nlmixr2 focei object
#' @return list(cov, se, R, params, method, pd, reason) or `NULL`
#' @noRd
foceiCovAnalytic <- function(fit) {
  .env <- .setCovEnv(fit)
  .cached <- exists(".covAnalytic", envir = .env, inherits = FALSE)
  # Match the live covType="analytic" hook (.foceiCalcRanalytic), which wraps the whole assembly
  # in tryCatch and returns NULL on any error -> FD fallback.  A direct foceiCovAnalytic()/
  # getVarCov() call must fall back just as gracefully (e.g. a pure-proportional FOCE fit whose
  # near-zero-prediction branch can hit an NA), never throw.
  .ret <- if (.cached) {
    get(".covAnalytic", envir = .env)
  } else {
    tryCatch(.foceiCovAnalyticCalc(fit), error = .foceiAnalyticErrWarn(2L))
  }
  if (!.cached) {
    assign(".covAnalytic", .ret, envir = .env) # cache (incl. NULL) -- do not recompute
  }
  if (is.null(.ret) || !is.matrix(.ret$cov)) {
    return(.ret)
  }
  .covT <- .covAnalyticScope(.env, .ret$cov, FALSE)
  .full <- is.null(.covT) || isTRUE(tryCatch(rxode2::rxGetControl(.env$ui, "covFull", TRUE), error = function(e) TRUE))
  .label <- if (.full) .covFullName("analytic") else "analytic"
  # PD guard on the FULL matrix, as in .foceiInstallAnalyticCov.  A cached result is never
  # re-installed, so a covariance the caller replaced since (setCov(), a refit) stays.
  if (!isTRUE(.ret$pd)) {
    .covRejectWarn(.env, .label, .foceiAnalyticPdReason(.ret))
  } else if (!.cached && .covInstall(.env, if (.full) .ret$cov else .covT, .label)) {
    .covCacheAdd(.env, "analytic", .covT) # the other shape stays swappable
    .covCacheAdd(.env, .covFullName("analytic"), .ret$cov)
    .covCacheDrop(.env, .env$covMethod)
  }
  .ret
}
