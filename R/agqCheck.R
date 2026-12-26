#' Number of etas the fit's quadrature integrates over
#'
#' An IOV fit integrates over its per-occasion etas, which the `etaMat` holds.
#' @param fit nlmixr2 fit
#' @return integer, or `NULL` when unknown
#' @noRd
.agqCheckNeta <- function(fit) {
  .m <- .fitEtaMat(fit)
  if (!is.null(.m)) {
    return(ncol(.m))
  }
  tryCatch(ncol(.omegaMatrix(fit$omega)), error = function(e) NULL)
}

#' Why an AGQ fit cannot be checked at `nAGQ + 2`
#'
#' @param control the fit's `foceiControl()`
#' @param neta number of etas
#' @return the `$runInfo` note, or `NULL` when the check can run
#' @noRd
.agqCheckSkip <- function(control, neta) {
  if (identical(control$agqRule, "stieltjes")) {
    return("agqCheck skipped: agqRule=\"stieltjes\" has no nAGQ")
  }
  # the same grid-size guard the fit's own rule uses
  .warn <- formals(.agqRuleGrid)$warnNodes
  .n <- as.integer(control$nAGQ) + 2L
  .nodes <- as.double(.n)^as.double(neta)
  if (.nodes > .warn) {
    return(sprintf(
      "agqCheck skipped: %d^%d node grid is too large",
      .n,
      as.integer(neta)
    ))
  }
  NULL
}

#' Objective and per-subject contributions at the final estimates with `nAGQ`
#'
#' @param fit nlmixr2 fit
#' @param nAGQ quadrature nodes per eta
#' @return list(objective, etaObf), or `NULL` when the re-entry fails
#' @noRd
.agqCheckObjf <- function(fit, nAGQ) {
  .ui <- .fitUiCopy(fit)
  if (is.null(.ui)) {
    return(NULL)
  }
  .foceiObjGradRefit(
    fit,
    .uiPinTheta(.ui, fit),
    update = list(nAGQ = as.integer(nAGQ), agqCheck = FALSE, agqRefine = FALSE, print = 0L, compress = FALSE)
  )
}

#' The `$runInfo` note for an objective that moves with `nAGQ`
#'
#' @param diff the objective at `nAGQ + 2` minus that at `nAGQ`
#' @param nAGQ the fit's `nAGQ`
#' @param tol the threshold
#' @return the message, or `NULL` when the objective is converged
#' @noRd
.agqCheckMsg <- function(diff, nAGQ, tol) {
  if (!is.finite(diff)) {
    return(sprintf("OFV not finite with nAGQ=%d", as.integer(nAGQ) + 2L))
  }
  if (abs(diff) <= tol) {
    return(NULL)
  }
  sprintf(
    "OFV moves %s from nAGQ=%d to %d; consider a larger nAGQ",
    format(signif(diff, 3)),
    as.integer(nAGQ),
    as.integer(nAGQ) + 2L
  )
}

#' Tabulate the two evaluations
#'
#' @param nAGQ the fit's `nAGQ`
#' @param r0 `.agqCheckObjf()` at `nAGQ`
#' @param r2 `.agqCheckObjf()` at `nAGQ + 2`
#' @return list(check, ind); `ind` is `NULL` without per-subject values
#' @noRd
.agqCheckTables <- function(nAGQ, r0, r2) {
  .o <- c(as.double(r0$objective), as.double(r2$objective))
  .check <- data.frame(
    nAGQ = as.integer(nAGQ) + c(0L, 2L),
    objf = .o,
    difference = .o - .o[1]
  )
  .e0 <- r0$etaObf
  .e2 <- r2$etaObf
  .ind <- NULL
  if (
    is.data.frame(.e0) &&
      is.data.frame(.e2) &&
      "OBJI" %in% names(.e0) &&
      "OBJI" %in% names(.e2) &&
      nrow(.e0) == nrow(.e2)
  ) {
    .ind <- data.frame(ID = .e0$ID, objf = .e0$OBJI, objfFine = .e2$OBJI)
    .ind$difference <- .ind$objfFine - .ind$objf
  }
  list(check = .check, ind = .ind)
}

#' Warn when an AGQ fit's objective is not converged with respect to `nAGQ`
#'
#' Opt-in with `agqControl(agqCheck = TRUE)`; only for `est="agq"` fits.
#' @param fit the finalized fit
#' @return the objective difference, invisibly (`NULL` when not checked)
#' @noRd
.agqCheck <- function(fit) {
  .ctl <- tryCatch(fit$foceiControl, error = function(e) NULL)
  if (!is.list(.ctl) || !isTRUE(.ctl[["agqCheck"]])) {
    return(invisible(NULL))
  }
  .env <- if (is.environment(fit)) fit else fit$env
  # a zero-iteration re-entry (covariance recompute, posthoc) is not checked
  if (
    !identical(.env$est, "agq") ||
      !isTRUE(.ctl$nAGQ >= 1L) ||
      identical(as.integer(.ctl$maxOuterIterations), 0L)
  ) {
    return(invisible(NULL))
  }
  .neta <- .agqCheckNeta(fit)
  if (!isTRUE(.neta >= 1L)) {
    return(invisible(NULL))
  }
  .skip <- .agqCheckSkip(.ctl, .neta)
  if (!is.null(.skip)) {
    warning(.skip, call. = FALSE)
    return(invisible(NULL))
  }
  # the nested fits reset the timing stack, so nlmixrWithTiming() cannot record this
  .pt <- proc.time()
  .r0 <- .agqCheckObjf(fit, .ctl$nAGQ)
  .r2 <- .agqCheckObjf(fit, .ctl$nAGQ + 2L)
  try(nlmixrAddTiming(.env, "agqCheck", (proc.time() - .pt)[["elapsed"]]), silent = TRUE)
  if (is.null(.r0) || is.null(.r2)) {
    warning("agqCheck failed: could not re-evaluate the objective", call. = FALSE)
    return(invisible(NULL))
  }
  .t <- .agqCheckTables(.ctl$nAGQ, .r0, .r2)
  assign("agqCheck", .t$check, envir = .env)
  if (!is.null(.t$ind)) {
    assign("agqCheckInd", .t$ind, envir = .env)
  }
  .diff <- .t$check$difference[2]
  .msg <- .agqCheckMsg(.diff, .ctl$nAGQ, .ctl$agqCheckTol)
  if (!is.null(.msg)) {
    warning(.msg, call. = FALSE)
  }
  invisible(.diff)
}

#' The `nAGQ` an `agqRefine` fit should be re-fit with
#'
#' @param control the fit's control
#' @param check the fit's `$agqCheck`, or `NULL`
#' @param neta number of etas
#' @return list(nAGQ, msg): the next `nAGQ` (`NA` for none) and a `$runInfo`
#'   note explaining a refinement that was needed but not done (or `NULL`)
#' @noRd
.agqRefineNext <- function(control, check, neta) {
  .none <- list(nAGQ = NA_integer_, msg = NULL)
  if (!isTRUE(control$agqRefine) || !is.data.frame(check) || nrow(check) != 2L) {
    return(.none)
  }
  .d <- check$difference[2]
  if (is.finite(.d) && abs(.d) <= control$agqCheckTol) {
    return(.none)
  }
  if (!isTRUE(neta == 1L)) {
    return(list(nAGQ = NA_integer_, msg = "agqRefine skipped: only single-eta models are refined"))
  }
  .n <- as.integer(check$nAGQ[2])
  if (.n > control$agqRefineMax) {
    return(list(nAGQ = NA_integer_, msg = sprintf("agqRefine stopped: nAGQ=%d exceeds agqRefineMax", .n)))
  }
  list(nAGQ = .n, msg = NULL)
}

#' Re-fit an `agqRefine` fit with a finer quadrature until `agqCheck` passes
#'
#' The re-fit starts from the fit's estimates and EBEs and is itself refined,
#' so the returned fit is the first that passes (or the last allowed).
#' @param fit the finalized fit
#' @return the fit to return
#' @noRd
.agqRefine <- function(fit) {
  if (!inherits(fit, "nlmixr2FitCore")) {
    return(fit)
  }
  .env <- if (is.environment(fit)) fit else fit$env
  .ctl <- tryCatch(fit$control, error = function(e) NULL)
  if (!is.list(.ctl) || !isTRUE(.ctl$agqRefine) || !identical(.env$est, "agq")) {
    return(fit)
  }
  .neta <- .agqCheckNeta(fit)
  .next <- .agqRefineNext(.ctl, get0("agqCheck", envir = .env, inherits = FALSE), .neta)
  if (!is.null(.next$msg)) {
    .nlmixr2EstSetRunInfo(fit, c(fit$runInfo, .next$msg))
  }
  if (is.na(.next$nAGQ)) {
    return(fit)
  }
  .from <- as.integer(.ctl$nAGQ)
  .ctl$nAGQ <- .next$nAGQ
  .ctl$etaMat <- .fitEtaMat(fit)
  .minfo(sprintf("agqRefine: re-fitting with nAGQ=%d", .next$nAGQ))
  .fit2 <- tryCatch(
    .nlmixr2PriorAsWritten(
      .nlmixr2Nested(
        fit,
        nlme::getData(fit),
        "agq",
        control = .ctl,
        table = NULL,
        likPenalty = .likPenaltyRefitSpecs(fit)
      ),
      fit
    ),
    error = function(e) NULL
  )
  if (!inherits(.fit2, "nlmixr2FitCore")) {
    .nlmixr2EstSetRunInfo(fit, c(fit$runInfo, sprintf("agqRefine failed at nAGQ=%d", .next$nAGQ)))
    return(fit)
  }
  # the re-fit starts at the estimates; the model as written is the first one
  assign("iniDf0", get0("iniDf0", envir = .env, inherits = FALSE), envir = .fit2$env)
  .msg <- sprintf("agqRefine: nAGQ raised from %d to %d", .from, .next$nAGQ)
  .nlmixr2EstSetRunInfo(.fit2, c(.msg, .fit2$runInfo))
  .fit2
}
