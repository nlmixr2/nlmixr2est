# Dedicated sensitivity model for est="impmap".
#
# The importance-sampling EM updates the non-mu thetas (structural and residual-
# error) by a Newton step on the analytic gradient of the individual data
# log-likelihood.  For a Gaussian endpoint with mean f and variance V that needs,
# per theta, both d(f)/d(theta) and d(V)/d(theta).  This compiled model provides
# them as outputs rx__sens_rx_pred__BY_THETA_j___ = d(f)/d(theta_j) and
# rx__sens_rx_r__BY_THETA_j___ = d(V)/d(theta_j), solved alongside the inner/pred
# models.
#
# Only NON-MU thetas get sensitivities: mu-referenced thetas are updated by the EM
# closed form.  Among those, structural thetas (which enter the ODE states / f)
# carry a sensitivity ODE; residual-error (sigma) thetas reach f and V only
# algebraically and need no state sensitivity, so restricting the sensitivity ODEs
# to the structural thetas also keeps the state count bounded for the shared solve
# buffer.
#
# d(f)/d(theta_j) and d(V)/d(theta_j) share the chain rule
#   d(g)/d(theta_j) = D(g, THETA_j) + sum_state rx__sens_state_BY_THETA_j * D(g, state)
# where the state-sensitivity term is present only for the structural thetas.
#
# An ESTIMATED transform-both-sides lambda is a residual-error theta that DOES
# reach f (rx_pred_ applies rxTBS()), and it moves the transformed DV as well.
# The model therefore also outputs rx__sens_rx_lambda__BY_THETA_j___ =
# d(lambda)/d(theta_j) -- but only when some column is non-zero -- which the
# M-step multiplies by the analytic d(h(y; lambda))/d(lambda) on the DV side (#949).
#
# rx_pred_ / rx_r_ are retrieved with the `$` accessor via an intermediate
# variable (the sensitivity setup shadows base get/:: and the `$` NSE misbehaves
# when nested in a call).

#' 1-based theta indices (THETA_j_ / ntheta ordering) that impmap estimates by
#' the sensitivity Newton step: not mu-referenced (intercept or covariate).  This
#' is the union of the structural thetas (\code{$struct}, which get a sensitivity
#' ODE and d(f)/d(theta)) and the residual-error thetas (\code{$sigma}, which get
#' only d(V)/d(theta)).  \code{$all} is the sorted union.
#' @noRd
.impmapEstTheta <- function(ui) {
  .iniDf <- ui$iniDf
  .th <- .iniDf[!is.na(.iniDf$ntheta), ]
  .th <- .th[order(.th$ntheta), ]
  # a mu theta also used elsewhere has no closed-form update (.muRefSharedMu)
  .muNames <- setdiff(unique(ui$muRefDataFrame$theta), .muRefSharedMu(ui))
  .covNames <- character(0)
  .mrc <- try(ui$muRefCovariateReplaceDataFrame, silent = TRUE)
  if (!inherits(.mrc, "try-error") && is.data.frame(.mrc) && "covariateParameter" %in% names(.mrc)) {
    .covNames <- unique(.mrc$covariateParameter)
  }
  .isMu <- (.th$name %in% .muNames) | (.th$name %in% .covNames)
  .fixed <- !is.na(.th$fix) & .th$fix
  .struct <- .th$ntheta[!.isMu & !.fixed & is.na(.th$err)]
  .sigma <- .th$ntheta[!.isMu & !.fixed & !is.na(.th$err)]
  list(struct = .struct, sigma = .sigma, all = sort(unique(c(.struct, .sigma))))
}

#' Thetas whose column of the theta-sensitivity model is differenced instead
#'
#' The symbolic sensitivities miss the term of a delay() duration (#1300), of a dose the model gives, and of a
#' residual-error theta that reaches the predictions, so those columns are central differences of the pred model
#' (`impThetaSensCollect()`).  With a lag, rate or duration next to the model's doses it is every structural theta too.
#' @param ui rxode2 ui
#' @return 0-based theta indices; `NULL` when nothing of the model is differenced, so that the inner model can hold the
#'   columns (combSens)
#' @noRd
.impmapFdTheta <- function(ui) {
  .est <- .impmapEstTheta(ui)
  .moved <- intersect(.est$sigma, .residThetaInModel(ui))
  .fd <- list(any = FALSE, modified = FALSE, theta = integer(0))
  if (any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = c(.modelDoseFns(), "delay")))) {
    .fd <- .foceiFdParams(rxUiGet.loadPruneSens(list(ui)), ui)
  }
  if (!.fd$any && length(.moved) == 0L) {
    return(NULL)
  }
  as.integer(union(c(.moved, if (.fd$modified) .est$struct), intersect(.est$all, .fd$theta))) - 1L
}

#' Residual-error thetas read outside the endpoint lines (so that they move the predictions) or by two endpoints
#' @param ui rxode2 ui
#' @return their numbers (ntheta)
#' @noRd
.residThetaInModel <- function(ui) {
  .th <- ui$iniDf[!is.na(ui$iniDf$ntheta) & !is.na(ui$iniDf$err), ]
  .vars <- lapply(ui$lstExpr, function(x) unique(all.vars(x)))
  .end <- seq_along(.vars) %in% ui$predDf$line
  .shared <- unlist(.vars[.end])
  .th$ntheta[.th$name %in% c(unlist(.vars[!.end]), .shared[duplicated(.shared)])]
}

#' Does the theta-sensitivity model need the log-density form of rx_pred_?
#'
#' Same rule as `rxUiGet.focei()`'s llik inner build: a dnorm()/t()/cauchy()
#' endpoint is scored by its log-density.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.impmapThetaSensLlik <- function(ui) {
  any(ui$predDfFocei$distribution %in% c("t", "cauchy", "dnorm"))
}

#' Whether the theta-sensitivity model scores the inner model's density
#'
#' The E-step can take a weight from the separate theta-sensitivity model only
#' when its `rx_pred_`/`rx_r_` are the inner model's: every endpoint an
#' untransformed Gaussian, no `ar()` or lagged variable (the separate model is
#' not whitened) and no `matExp()` (it carries no matrix-exponential states).
#' @param ui rxode2 ui object
#' @return logical
#' @noRd
.impmapThetaSensDensityOk <- function(ui) {
  .pd <- tryCatch(ui$predDf, error = function(e) NULL)
  if (!is.data.frame(.pd) || nrow(.pd) == 0L) {
    return(FALSE)
  }
  if (
    !all(as.character(.pd$distribution) %in% "norm") ||
      !all(as.character(.pd$transform) %in% "untransformed")
  ) {
    return(FALSE)
  }
  if (any(ui$iniDf$err %in% "ar")) {
    return(FALSE)
  }
  .mv <- tryCatch(rxode2::rxModelVars(ui), error = function(e) NULL)
  if (is.null(.mv) || (is.list(.mv$indLin) && length(.mv$indLin) == 4L)) {
    return(FALSE)
  }
  !isTRUE(.foceiUsesLagVar(ui))
}

#' @noRd
.impmapChainRule <- function(s, target, j, stateVars, structIdx, lag = s$..lagEta) {
  if (!is.null(lag)) {
    # chained through the lagged variables (#1176)
    .e <- get(target, envir = s)
    return(lag$txt(lag$dfe(.e, paste0("THETA_", j, "_")), paste0("THETA_", j, "_")))
  }
  .terms <- paste0("D(", target, ", THETA_", j, "_)")
  if (j %in% structIdx && length(stateVars) > 0L) {
    .terms <- c(.terms, paste0("rx__sens_", stateVars, "_BY_THETA_", j, "___*D(", target, ", ", stateVars, ")"))
  }
  .l <- eval(parse(text = paste0("with(s, ", paste(.terms, collapse = "+"), ")")))
  rxode2::rxFromSE(.l)
}

# Build the symengine env carrying the impmap sensitivity model
# (\code{..thetaSens}).  For each estimated non-mu theta j it outputs
# rx__sens_rx_pred__BY_THETA_j___ = d(f)/d(theta_j) and
# rx__sens_rx_r__BY_THETA_j___ = d(V)/d(theta_j).

#' @export
rxUiGet.impmapThetaSens <- function(x, ...) {
  .ui <- x[[1]]
  .idx <- .impmapEstTheta(.ui)
  if (length(.idx$all) == 0L) {
    return(NULL)
  }
  # The M-step scores a dnorm()/t()/cauchy() endpoint from rx_pred_ as its
  # log-density, as the fused (combSens) inner model emits it; the plain build
  # gives f there, so those thetas never moved (#1713).
  .s <- if (.impmapThetaSensLlik(.ui)) {
    .foceiWithLlik(.foceiLoadPruneSens(x, linCmtLag = TRUE))
  } else {
    .foceiLoadPruneSens(x, linCmtLag = TRUE)
  }
  if (!exists("..maxTheta", .s)) {
    return(NULL)
  }
  .stateVars <- .rxode2stateOdeNoOutput(.s)
  # State sensitivities only for the structural thetas.
  # paste0 recycles a zero-length struct index to "" (R >= 4.0), which
  # would fabricate a malformed "THETA__" sensitivity variable when every
  # structural theta is mu-referenced and only sigma thetas remain
  .thetaVars <- if (length(.idx$struct) > 0L) {
    paste0("THETA_", .idx$struct, "_")
  } else {
    character(0)
  }
  .foceiLagIntoOde(.s)
  if (length(.thetaVars) > 0L) {
    rxode2::.rxJacobian(.s, c(.stateVars, .thetaVars))
    .nmRxSens(.s, .thetaVars, prune = FALSE)
  }
  # the operands rxode2's protected arithmetic freezes are constants to the derivatives (#2253); a
  # dnorm()/t()/cauchy() endpoint is its log-density here (.impmapThetaSensLlik())
  .foceiLlMaskInner(.s, .ui, on = .foceiLlFlatOn(.ui, FALSE))
  .lagLines <- character(0)
  if (.foceiUsesLagVar(.ui)) {
    .s$..lagEta <- .foceiLagSens(
      .s,
      .stateVars,
      paste0("THETA_", .idx$all, "_"),
      c("rx_pred_", "rx_r_", "rx_lambda_"),
      statePars = .thetaVars
    )
    .lagLines <- c(.foceiLagDefs(.s), .s$..lagEta$lines)
  }
  .pred <- if (is.null(.s$..llPredRaw)) .s$`rx_pred_` else .s$..llPredRaw
  .prd <- paste0("rx_pred_=", rxode2::rxFromSE(.pred))
  # The endpoint's distribution and DV transform, emitted like the inner/pred models do
  # (suppressed with `~`, so no output column and no offset shift).  rx_yj_ is a CMT
  # switch when there are several endpoints, and the M-step reads ind->yj / ind->lambda
  # per row off this model's calc_lhs.  Without these lines those fields keep whatever
  # the last OTHER model left, so every observation was scored with one arbitrary
  # endpoint's distribution and DV transform -- a lnorm() endpoint alongside an add()
  # one had its DV left untransformed (nlmixr2/nlmixr2est#838).
  # `$` through an intermediate, like rx_pred_/rx_r_ above -- base get() is shadowed
  # in this environment.
  .yj <- .s$`rx_yj_`
  .lambda <- .s$`rx_lambda_`
  .hi <- .s$`rx_hi_`
  .low <- .s$`rx_low_`
  .tbs <- c(
    paste0("rx_yj_~", rxode2::rxFromSE(.yj)),
    paste0("rx_lambda_~", rxode2::rxFromSE(.lambda)),
    paste0("rx_hi_~", rxode2::rxFromSE(.hi)),
    paste0("rx_low_~", rxode2::rxFromSE(.low))
  )
  # Also output the residual variance V so the M-step gradient reads f and V from
  # this one solve (no separate inner solve / context interleave).
  .rvar <- .s$`rx_r_`
  .rr <- paste0("rx_r_=", rxode2::rxFromSE(.rvar))
  # d(f)/d(theta_j): chain rule (state sensitivities only for the structural
  # thetas; .impmapChainRule already restricts them).  A residual-error theta
  # usually drops out of rx_pred_, but an ESTIMATED transform-both-sides lambda
  # does not -- it enters through rx_pred_'s rxTBS(), so hard-coding 0 here made
  # its column silently zero (#949).
  .dfOut <- vapply(
    .idx$all,
    function(j) {
      paste0("rx__sens_rx_pred__BY_THETA_", j, "___=", .impmapChainRule(.s, "rx_pred_", j, .stateVars, .idx$struct))
    },
    character(1)
  )
  # d(V)/d(theta_j): chain rule (structural) or direct partial (sigma).
  .dvOut <- vapply(
    .idx$all,
    function(j) {
      paste0("rx__sens_rx_r__BY_THETA_", j, "___=", .impmapChainRule(.s, "rx_r_", j, .stateVars, .idx$struct))
    },
    character(1)
  )
  # d(lambda)/d(theta_j), emitted only when some column is non-zero (an estimated
  # transform-both-sides lambda).  The conditional depends on lambda through the
  # TRANSFORMED DV as well, err = h(y; lambda) - h(f; lambda), and h(y) is applied
  # in C++ (it needs the DV), so the M-step multiplies this column by
  # d(h(y; lambda))/d(lambda) there (#949).
  # A constant rx_lambda_ is a plain number here, not a symengine expression, and
  # D() would dispatch to stats::D and error.  Test the CLASS rather than grepping
  # the rendered string for "THETA": boxCox()/yeoJohnson() accept a model variable,
  # so lambda can be any expression (exp(theta), or one reaching a state).  The
  # chain rule, not the direct partial, for the same reason.
  .dlOut <- character(0)
  if (inherits(.lambda, "Basic")) {
    .dl <- vapply(.idx$all, function(j) .impmapChainRule(.s, "rx_lambda_", j, .stateVars, .idx$struct), character(1))
    if (any(!(.dl %in% c("0", "0.0", "-0")))) {
      .dlOut <- paste0("rx__sens_rx_lambda__BY_THETA_", .idx$all, "___=", .dl)
    }
  }
  .ddt <- .s$..ddt
  if (is.null(.ddt)) {
    .ddt <- character(0)
  }
  .sens <- .s$..sens
  if (is.null(.sens)) {
    .sens <- character(0)
  }
  .llMask <- .foceiLlMaskLines(.s$..llMask)
  .s$..thetaSens <- paste(
    c(.ddt, .sens, .tbs, .lagLines, .prd, .llMask, .rr, .dfOut, .dvOut, .dlOut, ""),
    collapse = "\n"
  )
  .s$..thetaSensIdx <- .idx$all
  ## Return ONLY the lightweight result -- NEVER the symengine environment `.s`.
  ##
  ## rxUiGet caches a handler's return value on the `ui`, and `.s` carries the
  ## full AST/expression trees for d(f)/d(theta) and d(V)/d(theta).  Caching it
  ## meant a later `ui` holding an earlier one also held that earlier model's
  ## entire tree, so memory DOUBLED with every distinct model fitted in a session
  ## (measured x1.97, x1.99, x2.00) -- 41GB across test-impmap.R's ~21 models on
  ## theo_sd, which is 12 subjects.  focei stayed flat because its cached
  ## handlers return lightweight compiled-model wrappers.
  ##
  ## Model development -- fitting a series of related models in one session -- is
  ## exactly the workflow that leaked, so this was user-facing, not just a test
  ## problem.  Anything registered as an rxUiGet method must return a lightweight
  ## value for the same reason.
  ## ..mtime rides along for the same reason: the model builder cannot read it
  ## off `.s`, which is deliberately not returned (#919).  It is a short
  ## character vector, so it does not reintroduce the leak above.
  list(thetaSens = .s$..thetaSens, thetaSensIdx = .s$..thetaSensIdx, ..mtime = .s$..mtime)
}
attr(rxUiGet.impmapThetaSens, "rstudio") <- emptyenv()

#' Compile the impmap sensitivity model.
#'
#' @param ui rxode2 ui object
#' @param eventSens event-sensitivity mode for the compiled model: "jump"
#'   attaches rxode2's analytic event sensitivities, so a theta entering dose
#'   handling (alag/f/dur/rate) gets its jump condition at the event and its
#'   d(f)/d(theta) column is no longer silently zero (#946); "fd" preserves
#'   the legacy codegen.
#' @return a compiled rxode2 model outputting rx__sens_rx_pred__BY_THETA_j___ and
#'   rx__sens_rx_r__BY_THETA_j___ for each estimated non-mu theta j (plus
#'   rx__sens_rx_lambda__BY_THETA_j___ when the transform-both-sides lambda is
#'   itself estimated), or NULL if there are none.
#' @noRd
.impmapThetaSensModel <- function(ui, eventSens = "fd") {
  .s <- rxUiGet.impmapThetaSens(list(ui))
  if (is.null(.s)) {
    return(NULL)
  }
  ## Interpolation is carried like the inner model does; splitBolus() is not --
  ## this model solves the pre-split events, so declaring it would split the
  ## doses twice (see .foceiPreProcessData())
  .cmt <- ui$foceiCmtPreModel
  # mtime() lines are re-emitted here (#919); see .mtimeLinesStr()
  .cmt <- .addPreModelLines(.cmt, ui$interpLinesStr, .mtimeLinesStr(.s))
  nlmixr2global$toRxParam <-
    paste0(.uiGetThetaEtaParams(ui, TRUE), "\n", .cmt, "\n")
  nlmixr2global$toRxDvidCmt <- .foceiToCmtLinesAndDvid(ui)
  # Role-tagged artifact name so this sensitivity model cannot share a compiled .so
  # with another build of the same text (nlmixr2/rxode2#1171).
  .toRx(.s$thetaSens, "compiling sensitivity model...", role = "rxThetaSens", eventSens = eventSens, ui = ui)
}
