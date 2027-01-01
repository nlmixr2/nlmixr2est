#' Linearized `(X'X)^-1` covariance, degrading only rank-deficient
#' parameter(s) instead of erroring on the whole matrix
#'
#' @param X n x p design/derivative matrix (rows = stacked per-subject
#'   observation blocks, columns = parameters being estimated)
#' @param tol numeric tolerance passed to `qr()` for rank detection (default
#'   matches `qr()`'s own default of `1e-07`)
#' @return p x p matrix; well-identified parameters get the usual `(X'X)^-1`
#'   covariance, rank-deficient ones get `NA_real_` rows/columns instead of
#'   the whole calculation erroring.
#' @noRd
#' @author Matthew L. Fidler
.nlmixr2RobustCov <- function(X, tol = 1e-07) {
  p <- ncol(X)
  qrX <- qr(X, tol = tol)
  rank <- qrX$rank
  if (rank == p) {
    Ri <- backsolve(qr.R(qrX), diag(p))
    return(crossprod(t(Ri)))
  }
  ret <- matrix(NA_real_, p, p)
  if (rank > 0) {
    keep <- sort(qrX$pivot[seq_len(rank)])
    Xkeep <- X[, keep, drop = FALSE]
    qrKeep <- qr(Xkeep, tol = tol)
    Rikeep <- backsolve(qr.R(qrKeep), diag(rank))
    ret[keep, keep] <- crossprod(t(Rikeep))
  }
  ret
}

#' `chol()` on the finite submatrix of a covariance matrix that may have
#' `NA` rows/columns (see `.nlmixr2RobustCov()`)
#'
#' @param covm p x p covariance matrix, possibly with `NA_real_` rows/columns
#' @return `try()`-wrapped `chol()` result on the finite submatrix (or the
#'   whole matrix if none of it is `NA`)
#' @noRd
#' @author Matthew L. Fidler
.nlmixr2CholPartial <- function(covm) {
  .bad <- which(is.na(diag(covm)))
  if (length(.bad) == 0) {
    return(try(chol(covm), silent = TRUE))
  }
  .good <- setdiff(seq_len(nrow(covm)), .bad)
  if (length(.good) == 0) {
    return(try(stop("no identifiable parameters"), silent = TRUE))
  }
  try(chol(covm[.good, .good, drop = FALSE]), silent = TRUE)
}

#' Recompute the covariance eigen diagnostics + objDf condition numbers from the
#' fit's installed covariance (method-independent).  NA rows/columns from a
#' rank-deficient covariance (see `.nlmixr2RobustCov()`) are dropped before the
#' eigen decomposition.  Adds the `Condition#(Cov)`/`Condition#(Cor)` columns
#' when missing so every installed covariance reports its condition numbers.
#' @param env fit environment with `cov` installed
#' @return invisibly TRUE if the diagnostics were updated
#' @noRd
.nlmixr2CovConditionUpdate <- function(env) {
  if (!exists("cov", envir = env, inherits = FALSE)) {
    return(invisible(FALSE))
  }
  .cov <- get("cov", envir = env, inherits = FALSE)
  if (!inherits(.cov, "matrix") || nrow(.cov) == 0L) {
    return(invisible(FALSE))
  }
  .cn <- .cnr <- NA_real_
  .good <- which(!is.na(diag(.cov)))
  if (length(.good) > 0L) {
    .c <- .cov[.good, .good, drop = FALSE]
    .e <- try(eigen(.c, symmetric = TRUE), silent = TRUE)
    if (!inherits(.e, "try-error")) {
      assign("eigenCov", .e$values, envir = env)
      assign("eigenVecCov", .e$vectors, envir = env)
      .a <- abs(.e$values)
      if (length(.a) > 0L) .cn <- max(.a) / min(.a)
    }
    assign("fullCor", .cov2cor(.c), envir = env)
    .er <- try(eigen(stats::cov2cor(.c), symmetric = TRUE), silent = TRUE)
    if (!inherits(.er, "try-error")) {
      assign("eigenCor", .er$values, envir = env)
      assign("eigenVecCor", .er$vectors, envir = env)
      .a <- abs(.er$values)
      if (length(.a) > 0L) .cnr <- max(.a) / min(.a)
    }
  }
  assign("conditionNumberCov", .cn, envir = env)
  assign("conditionNumberCor", .cnr, envir = env)
  if (exists("objDf", envir = env, inherits = FALSE)) {
    .od <- get("objDf", envir = env)
    .od[["Condition#(Cov)"]] <- .cn
    .od[["Condition#(Cor)"]] <- .cnr
    assign("objDf", .od, envir = env)
  }
  invisible(TRUE)
}

# --- covariance scope naming -------------------------------------------------
# A focei covariance comes in two shapes (`foceiControl(covFull=)`): the
# structural-theta block, and the full theta + residual sigma + Omega matrix.
# Both are named by the estimator behind them ("r", "s", "r,s", "analytic"); the
# full shape carries a " (full)" suffix so `$covMethod` and the covList/setCov()
# cache can hold -- and swap between -- both at once.
.covFullSuffix <- " (full)"

#' Is `x` the name of a full (theta + sigma + Omega) covariance?
#' @param x covariance-method name
#' @return single logical
#' @noRd
.covIsFull <- function(x) {
  length(x) == 1L && is.character(x) && !is.na(x) && endsWith(x, .covFullSuffix)
}

#' Covariance-method name without the " (full)" scope suffix
#' @param x covariance-method name
#' @return `x` with the suffix removed
#' @noRd
.covBaseName <- function(x) {
  if (!.covIsFull(x)) {
    return(x)
  }
  substr(x, 1L, nchar(x) - nchar(.covFullSuffix))
}

#' Covariance-method name carrying the " (full)" scope suffix
#' @param x covariance-method name
#' @return `x` with the suffix added (idempotent)
#' @noRd
.covFullName <- function(x) {
  if (length(x) != 1L || !is.character(x) || is.na(x) || !nzchar(x)) {
    return(x)
  }
  if (.covIsFull(x)) x else paste0(x, .covFullSuffix)
}

#' Canonical FD covariance type behind a (possibly decorated) covMethod string
#'
#' The native strings carry correction decorations -- `r+`/`|r|`, `s+`/`|s|`, and
#' `"<r>,<s>"` for the sandwich -- which all name the same estimator.
#' @param x covariance-method name (any scope suffix is ignored)
#' @return "r,s", "r", "s", or "" when `x` is not an FD method
#' @noRd
.covFdType <- function(x) {
  x <- .covBaseName(x)
  if (length(x) != 1L || !is.character(x) || is.na(x)) {
    return("")
  }
  if (grepl("^(r\\+?|\\|r\\|),(s\\+?|\\|s\\|)$", x)) {
    return("r,s")
  }
  if (grepl("^(r\\+?|\\|r\\|)$", x)) {
    return("r")
  }
  if (grepl("^(s\\+?|\\|s\\|)$", x)) {
    return("s")
  }
  ""
}

#' Put a freshly assembled covariance on the scale `$cov` is reported in
#'
#' A mixture fit reports its mixture block on the probability scale; a matrix
#' that has not been through `.mixInstallProbScaleCov()` is still on the mlogit
#' estimation scale.  No-op for a non-mixture fit.
#' @param env fit environment
#' @param cov covariance matrix
#' @return `cov`, rotated when the fit is a mixture
#' @noRd
.covToReportedScale <- function(env, cov) {
  if (!is.matrix(cov)) {
    return(cov)
  }
  .mix <- .mixEnvPieces(env)
  if (is.null(.mix)) {
    return(cov)
  }
  tryCatch(.mixCovToProbScale(cov, .mix$names, .mix$p), error = function(e) cov)
}

#' Is `x` usable as a covariance-method name?
#' @param x candidate name
#' @return single logical
#' @noRd
.covIsName <- function(x) {
  length(x) == 1L && is.character(x) && !is.na(x) && nzchar(x)
}

#' Cache a computed covariance under `name` for `setCov()` to reinstall
#'
#' Never overwrites an existing entry; the caller is responsible for not caching
#' the covariance that is installed as `$cov`.
#' @param env fit environment
#' @param name covariance-method name
#' @param cov covariance matrix
#' @return invisibly TRUE when an entry was added
#' @noRd
.covCacheAdd <- function(env, name, cov) {
  if (!is.environment(env) || !is.matrix(cov) || !.covIsName(name)) {
    return(invisible(FALSE))
  }
  .cl <- .covCacheGet(env)
  if (!is.null(.cl[[name]])) {
    return(invisible(FALSE))
  }
  .cl[[name]] <- cov
  assign("covList", .cl, envir = env)
  invisible(TRUE)
}

#' The fit's covariance cache, or `NULL` when it has none
#' @param env fit environment
#' @return named list of covariance matrices, or `NULL`
#' @noRd
.covCacheGet <- function(env) {
  if (!is.environment(env) || !exists("covList", envir = env, inherits = FALSE)) {
    return(NULL)
  }
  get("covList", envir = env)
}

#' Drop `name` from the fit's covariance cache (it is the installed `$cov`)
#' @param env fit environment
#' @param name covariance-method name
#' @return invisibly TRUE when an entry was dropped
#' @noRd
.covCacheDrop <- function(env, name) {
  .cl <- .covCacheGet(env)
  if (is.null(.cl) || !.covIsName(name) || is.null(.cl[[name]])) {
    return(invisible(FALSE))
  }
  .cl[[name]] <- NULL
  if (length(.cl) == 0L) {
    rm(list = "covList", envir = env)
  } else {
    assign("covList", .cl, envir = env)
  }
  invisible(TRUE)
}

# --- installing a covariance on a fit -------------------------------------------
# foceiControl() stores covMethod as an integer slot; covType tells "analytic"
# apart from "r" on slot 2.
.covMethodSlot <- c("r,s" = 1L, "r" = 2L, "s" = 3L)

#' Covariance-method name of a `foceiControl()` covMethod slot
#' @param slot integer covMethod slot
#' @param covType `foceiControl()` covType
#' @return "r,s", "r", "s", "analytic", or "" for no (or an unknown) covariance
#' @noRd
.covMethodFromSlot <- function(slot, covType = "fd") {
  .n <- if (is.numeric(slot) && length(slot) == 1L) names(.covMethodSlot)[match(slot, .covMethodSlot)] else NA
  if (is.na(.n)) {
    return("")
  }
  if (.n == "r" && identical(covType, "analytic")) "analytic" else .n
}

#' A `foceiControl()` covMethod slot, checked
#' @param covMethod one integer-valued number
#' @return `covMethod` as an integer; a number that is not a slot is an error
#' @noRd
.covMethodSlotArg <- function(covMethod) {
  if (!(covMethod %in% c(0L, .covMethodSlot))) {
    stop(
      "an integer 'covMethod' is a foceiControl() slot: 0 (none), 1 (\"r,s\"), 2 (\"r\") or 3 (\"s\")",
      call. = FALSE
    )
  }
  as.integer(covMethod)
}

#' A control's covMethod argument as one of its names
#'
#' An integer is a `foceiControl()` slot, as a round-tripped control carries it,
#' and is decoded with `.covMethodFromSlot()`.  `""` (no covariance) is tested
#' next, because `match.arg()` cannot match it.
#' @param covMethod the argument as given
#' @param choice `match.arg(covMethod)` in the calling control; it is a promise,
#'   forced only when `covMethod` is a name other than `""`
#' @return the name, or `""`
#' @noRd
.covMethodArg <- function(covMethod, choice) {
  if (checkmate::testIntegerish(covMethod, len = 1, any.missing = FALSE)) {
    return(.covMethodFromSlot(.covMethodSlotArg(covMethod)))
  }
  # compared by value: a named "" is still "no covariance"
  if (is.character(covMethod) && length(covMethod) == 1L && !is.na(covMethod) && !nzchar(covMethod)) {
    return("")
  }
  choice
}

#' Check a covariance before it is installed or kept
#'
#' Symmetrizes first, then requires a finite, square matrix that is symmetric
#' to a relative `tol` and positive definite.
#' @param cov candidate covariance matrix
#' @param tol largest relative asymmetry accepted
#' @return list(ok, cov = the symmetrized matrix, or `NULL` when `cov` is not a
#'   finite square matrix, ev = its eigenvalues, reason = why it was rejected)
#' @noRd
.covGuard <- function(cov, tol = 1e-6) {
  .ret <- list(ok = FALSE, cov = NULL, ev = NULL, reason = "could not be computed")
  if (!is.matrix(cov) || !is.numeric(cov) || nrow(cov) == 0L || nrow(cov) != ncol(cov)) {
    return(.ret)
  }
  if (!all(is.finite(cov))) {
    .ret$reason <- "is not finite"
    return(.ret)
  }
  .ret$cov <- 0.5 * (cov + t(cov))
  if (max(abs(cov - .ret$cov)) > tol * max(abs(.ret$cov))) {
    .ret$reason <- "is not symmetric"
    return(.ret)
  }
  .ret$ev <- eigen(.ret$cov, symmetric = TRUE, only.values = TRUE)$values
  .ret$ok <- all(diag(.ret$cov) > 0) && min(.ret$ev) > 0
  .ret$reason <- if (.ret$ok) "" else "is not positive definite"
  if (!.ret$ok) {
    .ret$at <- .covSingularAt(.ret$cov)
    .why <- .covSingularWhy(.ret$at)
    if (nzchar(.why)) .ret$reason <- paste0("is not PD: ", .why)
  }
  .ret
}

# Relative floors below which an eigenvalue of the unit-free matrix, or a
# diagonal entry of the matrix as given (whose scale spans the parameters' own),
# counts as zero
.covSingularTol <- sqrt(.Machine$double.eps)
.covSingularDiagTol <- 100 * .Machine$double.eps

#' The parameters that make a symmetric matrix singular or indefinite
#'
#' Diagonal entries within `dtol` (relative) of zero are named first ("zero"),
#' then negative ones ("negative").
#' Otherwise the matrix is scaled to unit diagonal and the eigenvectors whose
#' eigenvalues fall below the floor (at least the smallest one) name the
#' parameters loading at least half as much as the largest ("collinear").
#' @param m symmetric matrix, dimnamed by parameter
#' @param tol the relative eigenvalue floor
#' @param dtol the relative diagonal floor
#' @return list(kind = "zero", "negative" or "collinear", names), or `NULL` when the matrix
#'   is unnamed or not finite
#' @noRd
.covSingularAt <- function(m, tol = .covSingularTol, dtol = .covSingularDiagTol) {
  .nm <- rownames(m)
  if (!is.matrix(m) || is.null(.nm) || nrow(m) != ncol(m) || !all(is.finite(m))) {
    return(NULL)
  }
  .d <- diag(m)
  .scale <- max(abs(.d))
  .zero <- if (.scale > 0) abs(.d) <= dtol * .scale else rep(TRUE, length(.d))
  if (any(.zero)) {
    return(list(kind = "zero", names = .nm[.zero]))
  }
  if (any(.d < 0)) {
    return(list(kind = "negative", names = .nm[.d < 0]))
  }
  .s <- 1 / sqrt(.d)
  .e <- eigen(m * outer(.s, .s), symmetric = TRUE)
  .ev <- .e$values
  .low <- which(.ev <= max(tol * max(.ev), min(.ev)))
  .load <- apply(abs(.e$vectors[, .low, drop = FALSE]), 2, function(v) v / max(v))
  .load <- apply(matrix(.load, nrow = nrow(m)), 1, max)
  .keep <- which(.load >= 0.5)
  list(kind = "collinear", names = .nm[.keep[order(-.load[.keep])]])
}

#' Say which parameters a `.covSingularAt()` result names, briefly
#'
#' At most three names are listed, so the warning that carries it stays on one
#' `$runInfo` line.
#' @param at a `.covSingularAt()` result, or `NULL`
#' @param n the most names listed
#' @return the text, or `""` when `at` names no parameter
#' @noRd
.covSingularWhy <- function(at, n = 3L) {
  .nm <- at$names
  if (length(.nm) == 0L) {
    return("")
  }
  .s <- paste(utils::head(.nm, n), collapse = ", ")
  if (length(.nm) > n) {
    .s <- paste0(.s, ", +", length(.nm) - n)
  }
  if (at$kind == "zero") {
    sprintf("%s uninformed", .s)
  } else if (at$kind == "negative") {
    sprintf("%s negative", .s)
  } else if (length(.nm) == 1L) {
    sprintf("%s unidentified", .s)
  } else {
    sprintf("%s collinear", .s)
  }
}

#' Warn that a covariance was not installed, naming the one the fit kept
#' @param env fit environment
#' @param what covariance-method name that was not installed
#' @param reason why (a `.covGuard()` reason)
#' @return the warning text, invisibly
#' @noRd
.covRejectWarn <- function(env, what, reason) {
  .kept <- if (!is.matrix(env$cov)) {
    "none installed"
  } else if (.covIsName(env$covMethod)) {
    sprintf("kept \"%s\"", env$covMethod)
  } else {
    "kept the previous one"
  }
  # a quoted method name stands for its covariance; only a bare "the" needs the noun
  .head <- if (.covIsName(what)) sprintf("\"%s\" ", what) else "the covariance "
  .tail <- paste0("; ", .kept)
  # the reason is clipped first, so the parameters it names never push out what was kept
  .fixed <- cli::ansi_nchar(paste0(.head, .tail), type = "width")
  .covWarn(paste0(.head, .covClip(reason, max(10L, .covWarnWidth - .fixed)), .tail))
}

# The most display columns a covariance warning keeps: a `$runInfo` line renders
# under 75 characters (CLAUDE.md)
.covWarnWidth <- 74L

#' Clip a covariance message to the width of a `$runInfo` line
#'
#' To `.covWarnWidth` display columns, with an ellipsis where it was cut.
#' @param w the text
#' @param width the most display columns to keep, the ellipsis included
#' @return the clipped text
#' @noRd
.covClip <- function(w, width = .covWarnWidth) {
  as.character(cli::ansi_strtrim(w, width, ellipsis = "..."))
}

#' Give a covariance warning on one line
#'
#' Covariance warnings name a method by its quoted label, which stands for its
#' covariance, and are clipped by [.covClip()].
#' @param w the warning text
#' @return the clipped text, invisibly
#' @noRd
.covWarn <- function(w) {
  .w <- .covClip(w)
  # a recompute suppresses its nested fit's warnings; these are handed to the caller
  if (is.environment(.covExactBusy$log)) {
    .covExactBusy$log$w <- c(.covExactBusy$log$w, .w)
  }
  warning(.w, call. = FALSE)
  invisible(.w)
}

#' Keep the installed covariance recoverable from covList before it is replaced
#' @param env fit environment
#' @param label covariance-method name about to be installed
#' @return invisibly `NULL`
#' @noRd
.covStash <- function(env, label) {
  .name <- if (.covIsName(env$covMethod)) env$covMethod else "prev"
  if (is.matrix(env$cov) && !identical(.name, label)) {
    .covCacheAdd(env, .name, env$cov)
  }
  invisible()
}

#' Install a covariance on a fit
#'
#' The one installer: the matrix must pass `.covGuard()` (it is installed
#' symmetrized), the replaced covariance stays recoverable from covList, and
#' the parameter-table SEs and the condition numbers are refreshed from it.  A
#' rejected matrix leaves the fit unchanged.
#' @param env fit environment
#' @param cov covariance matrix to install
#' @param label covariance-method name it is installed as
#' @param what requested covariance-method name, for the warnings
#' @param warn warn when the matrix is rejected, or when `label` names a
#'   different covariance than `what`
#' @param stash keep the replaced covariance in covList
#' @param extras named objects (a refit's parameter tables) assigned on the fit
#' @param refresh SEs refreshed from the matrix: "all", "missing" (rows without
#'   one) or "none"
#' @param mixAppend append the mixture-proportion block (`.mixCovAppendBlock()`)
#'   before the SEs are refreshed
#' @return invisibly `TRUE` when installed, else `FALSE` with a "reason" attribute
#' @noRd
.covInstall <- function(
  env,
  cov,
  label,
  what = label,
  warn = TRUE,
  stash = TRUE,
  extras = NULL,
  refresh = "all",
  mixAppend = FALSE
) {
  .g <- .covGuard(cov)
  if (!.g$ok) {
    if (warn) {
      .covRejectWarn(env, what, .g$reason)
    }
    return(invisible(structure(FALSE, reason = .g$reason)))
  }
  for (.n in names(extras)) {
    assign(.n, extras[[.n]], envir = env)
  }
  if (stash) {
    .covStash(env, label)
  }
  assign("cov", .g$cov, envir = env)
  assign("covMethod", label, envir = env)
  if (mixAppend) {
    .mixCovAppendBlock(env)
  }
  if (refresh != "none") {
    .updateParFixedRefreshSeFromCov(env, env$cov, onlyMissing = refresh == "missing")
  }
  .nlmixr2CovConditionUpdate(env)
  if (warn && .covIsName(what) && !.covSameName(.covBaseName(what), .covBaseName(label))) {
    .covWarn(.covInsteadMsg(label, what))
  } else if (warn && .covIsName(what) && .covIsName(label) && !identical(what, label)) {
    .covRepairWarn(what, label)
  }
  invisible(TRUE)
}

#' The warning that a covariance other than the requested one was installed
#' @param label the installed covariance's label
#' @param what the requested method
#' @return the warning text
#' @noRd
.covInsteadMsg <- function(label, what) {
  sprintf("\"%s\" installed instead of the requested \"%s\"", label, what)
}

#' Warn that a covariance was installed in its sqrtm-repaired form
#'
#' Says so only for the `|x|` repair of a non-FD covariance, and only when the
#' request was not already for the repaired one (a stashed `"|linFim|"` whose
#' repair was reported when it was computed); the FD decorations (`"|r|,s"`,
#' `"r+"`) are reported by the native step that made them.
#' @param what covariance-method name requested
#' @param label covariance-method name installed
#' @return invisibly `NULL`
#' @noRd
.covRepairWarn <- function(what, label) {
  .w <- .covUnrepaired(label)
  .wb <- .covBaseName(what)
  if (!identical(.w, label) && !nzchar(.covFdType(label)) && identical(.wb, .covUnrepaired(.wb))) {
    .covWarn(sprintf("\"%s\" is not positive definite; installed as \"%s\" (sqrtm)", .w, label))
  }
  invisible()
}

#' Stop a `setCov()` request that could not be computed or installed
#' @param method requested covariance-method name
#' @param reason what was wrong with the result, or `NULL`
#' @param why why no result was computed, or `NULL`
#' @return never returns
#' @noRd
.setCovFail <- function(method, reason = NULL, why = NULL) {
  stop(
    "covMethod=\"",
    method,
    "\" could not be computed for this fit",
    if (length(reason) == 1L && reason != "could not be computed") paste0(" (the result ", reason, ")"),
    if (length(why) == 1L) paste0(" (", why, ")"),
    "; the covariance is left unchanged",
    call. = FALSE
  )
}

#' Recompute a fit's covariance at its converged estimates
#'
#' Called by `getVarCov(force = TRUE)`; `...` are `foceiControl()` settings,
#' where `covMethod` may also be a covariance matrix to finalize the tables with.
#' @param obj nlmixr2 fit
#' @param ... control settings
#' @return the installed covariance
#' @noRd
.setCov <- function(obj, ...) {
  .pt <- proc.time()
  .env <- .setCovEnv(obj)
  .fit2 <- .setCovRefit(obj, ...)
  .ok <- .covInstall(
    .env,
    .fit2$cov,
    .fit2$covMethod,
    extras = list(parFixedDf = .fit2$parFixedDf, parFixed = .fit2$parFixed),
    refresh = "none"
  )
  if (.ok) {
    .parent <- parent.frame(2)
    .bound <- do.call(
      "c",
      lapply(ls(.parent), function(.cur) {
        if (identical(.parent[[.cur]], obj)) {
          return(.cur)
        }
        return(NULL)
      })
    )
    message(paste0("Updated original fit object ", ifelse(is.null(.bound), "", crayon::yellow(.bound))))
  }
  .env$time$covariance <- (proc.time() - .pt)["elapsed"]
  return(.env$cov)
}

#' Inner-iteration budget of a refit's covariance legs
#'
#' A refit at a fit's estimates evaluates the fit's ETAs without optimizing them
#' (`maxInnerIterations = 0`), so that it reports them; its finite-difference
#' covariance legs still re-optimize the ETAs at every probe (the control
#' element `covMaxInnerIterations`, read by the C++ covariance step).  They get
#' the fit's own budget, or `foceiControl()`'s default when the fit has none
#' (saem, nlme, vae and vi evaluate their ETAs).
#' @param control the fit's `foceiControl()`
#' @return integer budget
#' @noRd
.covInnerIterations <- function(control) {
  .n <- control$maxInnerIterations
  if (checkmate::testNumber(.n, lower = 1, finite = TRUE)) {
    return(as.integer(.n))
  }
  as.integer(formals(foceiControl)$maxInnerIterations)
}

#' Refit at the converged estimates with a covariance request
#'
#' A zero-iteration `est = "none"` output pass; nothing is installed on `obj`.
#' The refit evaluates the fit's ETAs, but its covariance differentiates the
#' fit's marginal likelihood: every finite-difference leg re-optimizes the ETAs
#' from the fit's (`.covInnerIterations()`), with the fit's `interaction`.
#' @param obj nlmixr2 fit
#' @param ... `foceiControl()` settings (see `.setCov()`)
#' @return the refit
#' @noRd
.setCovRefit <- function(obj, ...) {
  .env <- .setCovEnv(obj)
  .control <- .env$foceiControl
  .lst <- list(...)
  .control$covMaxInnerIterations <- .covInnerIterations(.control)
  .control$maxInnerIterations <- 0L
  .control$maxOuterIterations <- 0L
  .control$boundTol <- 0 # turn off boundary
  .control$calcTables <- FALSE
  .env2 <- new.env(parent = emptyenv())
  # obj$ui already holds the estimates; keep the fit's own original model
  if (is.data.frame(obj$iniDf0)) {
    .env2$iniDf0 <- obj$iniDf0
  }
  # what the refit's covariance step starts from (.covStoreFitStart() unpacks it): the
  # fit's covariance starting parameters, to the last bit (installed by the C++ covariance
  # step when they match the refit's estimates), and below, what an earlier covariance
  # step on this fit computed for these settings
  .inputs <- list(covHandoff = if (is.list(.env$covHandoff)) .env$covHandoff)
  for (.n in names(.lst)) {
    .control[[.n]] <- .lst[[.n]]
  }
  # a covGrad given here is explicit; a defaulted one follows the refit's fast
  if (!is.null(.lst$covGrad)) {
    .control$covGradDefault <- FALSE
  } else if (!is.null(.lst$fast) && isTRUE(.control$covGradDefault)) {
    .control$covGrad <- isTRUE(.control$fast)
  }
  if (!is.null(.lst$covMethod)) {
    if (rxode2::rxIs(.lst$covMethod, "character")) {
      .lst$covMethod <- match.arg(.lst$covMethod, c("analytic", names(.covMethodSlot)))
      .analytic <- identical(.lst$covMethod, "analytic")
      .control$covMethod <- .covMethodSlot[[if (.analytic) "r" else .lst$covMethod]]
      .control$covMethodExplicit <- TRUE
      # an explicit FD request must not re-run the analytic hook
      .control$covType <- if (.analytic) "analytic" else "fd"
    } else if (inherits(.lst$covMethod, "matrix")) {
      .env2$cov <- as.matrix(.lst$covMethod)
      .env2$ui <- obj$ui
      # A caller-supplied covariance -- setCov() with a matrix, and the cached
      # covList entry setCov() re-installs -- is ALREADY on the reported scale.
      # Without this the mixture block is rotated by the mexpit Jacobian a
      # second time on the refit, which silently shrinks the proportion's SE
      # by a factor of p(1-p) every round trip.
      .env2$.mixCovPreRotated <- TRUE
      .control$covMethod <- 0L
    } else if (length(.lst$covMethod) == 1) {
      if (.lst$covMethod == "") {
        .control$covMethod <- 0L
      }
    }
  } else if (.control$covMethod == 0L) {
    .control$covMethod <- 1L
    # not asked for, so a prior still moves it to "r" (#1989)
    .control$covMethodExplicit <- FALSE
  }
  .key <- if (.covStoreRefitOk(.lst)) .covStoreKey(.env, .control)
  .stored <- .covStoreGet(.env, .key)
  if (!is.null(.stored)) {
    .inputs$.fdFullStore <- .stored$full
    .inputs$covThetaStore <- .stored$theta
  }
  .inputs$.fdFullHint <- .covPrecursorHint(.env, .control, .key)
  .env2$.covRefitInputs <- .inputs
  .dat <- getData(obj)
  .ui <- obj$ui
  .mat <- obj$etaMat # as.matrix(nlme::random.effects(obj)[, -1])
  .control$skipCov <- obj$skipCov
  .control$etaMat <- .mat
  .ret <- nlmixr2CreateOutputFromUi(
    .ui,
    data = .dat,
    control = .control,
    table = .env$table,
    env = .env2,
    est = "none"
  )
  .renv <- tryCatch(.ret$env, error = function(e) NULL)
  if (is.environment(.renv)) {
    try(.covStoreRecord(.env, .key, .renv, fd = !identical(.control$covType, "analytic")), silent = TRUE)
    if (checkmate::testString(.renv$covMethod)) {
      .covPrecursorRecord(.env, .renv$covMethod, .renv)
    }
  }
  .ret
}

#' Base est whose full model the post-fit covariance recompute runs on
#'
#' `NULL` for ests without a post-fit recompute.
#' @param est estimation method string
#' @return base est string or NULL
#' @noRd
.foceiRecomputeBaseEst <- function(est) {
  # mu-referenced (lin/irls) families recompute on their own base method
  if (grepl("^(m|i)(focei|foce|focep|agq|laplace)$", est)) {
    return(sub("^(m|i)", "", est))
  }
  # methods whose estimation pass cannot produce a covariance (EM table pass,
  # nonparametric engines, or an external engine) recompute on a
  # zero-iteration focei model
  if (est %in% c("imp", "impmap", "qrpem", "its", "nlme") || grepl("^(m|i)?(npag|npb)$", est)) {
    return("focei")
  }
  NULL
}

#' Recompute a fit's covariance on the full base model (post-fit)
#'
#' The estimation-time covariance step bails for mu-referenced-FOCEI-family fits
#' (muModel = "lin"/"irls") -- see `foceiCalcCov()` in `src/inner.cpp` -- because
#' the mu->phi reduced parameterization used during estimation yields incorrect
#' standard errors on the mu-referenced/linear parameters.  The imp family
#' (imp/impmap/qrpem) and nlme never compute a focei covariance during
#' estimation at all.  This recomputes the covariance at the converged
#' estimates with `muModel = "none"`, i.e. on the full base model (all
#' structural thetas as ordinary parameters), and installs it; the C++
#' covariance step runs the usual analytic -> "r,s" -> "r"/"s" chain.  No-op
#' when no covariance was requested.  Must run before the fit env is
#' compressed (needs `etaMat`).
#' @param fit completed nlmixr2 fit (object or its env)
#' @param est estimation method string
#' @return `NULL` when no recompute applies, else list(cov, covMethod, extras,
#'   what = the requested covariance-method name); `cov` is `NULL` when the
#'   recompute failed
#' @noRd
.foceiRecomputeMuCov <- function(fit, est) {
  .baseEst <- .foceiRecomputeBaseEst(est)
  if (is.null(.baseEst)) {
    return(NULL)
  }
  # covMethod = "imp" on the imp family: impComputeCov() computes the
  # importance-sampling covariance, and repairs it when it is not positive
  # definite; a FOCEi covariance never stands in for it
  if (isTRUE(fit$control$impCov)) {
    return(NULL)
  }
  .foceiRecomputeCov(fit, .baseEst, tryCatch(fit$foceiControl, error = function(e) NULL))
}

#' Recompute a fit's FOCEi covariance at its converged estimates
#'
#' The work behind `.foceiRecomputeMuCov()`, also used by the methods that
#' estimate their own ETAs (`.foceiInstallOwnEtaCov()`).
#' @param fit completed nlmixr2 fit (object or its env)
#' @param baseEst FOCEI-family est the recompute runs
#' @param control `foceiControl()` with the covariance request, or `NULL`
#' @return as `.foceiRecomputeMuCov()`
#' @noRd
.foceiRecomputeCov <- function(fit, baseEst, control) {
  .baseEst <- baseEst
  .control <- control
  if (is.null(.control)) {
    return(NULL)
  }
  .cm <- .control$covMethod
  if (is.null(.cm) || identical(as.integer(.cm), 0L)) {
    return(NULL)
  }
  .what <- .covMethodFromSlot(.cm, .control$covType)
  .ui <- .fitUiCopy(fit)
  if (is.null(.ui)) {
    return(list(what = .what))
  }
  .control$muModel <- "none" # recompute the foceiModel on the full model
  # drop the mu-group wiring so the recompute treats every structural theta as an
  # ordinary parameter (nothing excluded/re-profiled by the mu machinery); keep `fast`
  # (and every other setting) as specified so the full model is rebuilt the same way.
  for (.mn in grep("^foceiMu", names(.control), value = TRUE)) {
    .control[[.mn]] <- NULL
  }
  # The covariance is evaluated AT the fit's converged point: maxOuterIterations=0 keeps the
  # final thetas, and maxInnerIterations=0 reports the final etas (etaMat) as they are.  Its
  # finite-difference legs still differentiate the marginal likelihood, re-optimizing the
  # etas from etaMat at every probe (covMaxInnerIterations, see .covInnerIterations()).
  # Runs through the FULL nlmixr2() path (the leaner nlmixr2CreateOutputFromUi posthoc cov is
  # not faithful); must run on the COMPLETED fit (post mu-finalization) or it corrupts the
  # mu-covariate rewrite.
  .control$est <- .baseEst
  .control$maxOuterIterations <- 0L
  .control$covMaxInnerIterations <- .covInnerIterations(.control)
  .control$maxInnerIterations <- 0L
  .control$boundTol <- 0
  .control$calcTables <- FALSE
  .control$skipCov <- NULL # recompute skipCov for the full model (keep mu thetas)
  # explicitly pin the final thetas (on the UI) and the final etas (etaMat)
  .ui <- .uiPinTheta(.ui, fit)
  .etaMat <- .fitEtaMat(fit)
  if (!is.null(.etaMat)) {
    .control$etaMat <- .etaMat
  }
  # the nested re-fit resets mu-referencing global state (.muRefTrans$cur); save + restore.
  .savedMuRef <- .muRefTrans$cur
  on.exit(.muRefTrans$cur <- .savedMuRef, add = TRUE)
  # fixed-parameter re-fit of an already-accepted model: run with the prior
  # gate bypassed (#938) -- .baseEst (e.g. "focei") declares no prior support,
  # and the try() below would otherwise silently swallow the gate error and
  # abort the covariance step of a prior-carrying fit
  # a converged theta of exactly 0 stays there (.preProcessZeroTheta() reads this)
  .pinned <- .covExactBusy$pinned
  .covExactBusy$pinned <- TRUE
  on.exit(.covExactBusy$pinned <- .pinned, add = TRUE)
  # the nested fit's covariance warnings, which are suppressed with the rest of its output
  .log <- new.env(parent = emptyenv())
  .oldLog <- .covExactBusy$log
  .covExactBusy$log <- .log
  on.exit(.covExactBusy$log <- .oldLog, add = TRUE)
  # nlmixr2() looks up user functions (backTransform("fun")) where the fit was called from
  .envir <- nlmixr2global$nlmixrEvalEnv$envir
  on.exit(nlmixr2global$nlmixrEvalEnv$envir <- .envir, add = TRUE)
  .fit2 <- try(
    suppressMessages(suppressWarnings(
      .nlmixr2PriorGateBypass(
        .nlmixr2KeepTiming(nlmixr2(
          .ui,
          data = getData(fit),
          est = .baseEst,
          control = .control,
          likPenalty = .likPenaltyRefitSpecs(fit),
          envir = .envir
        ))
      )
    )),
    silent = TRUE
  )
  if (inherits(.fit2, "try-error")) {
    return(list(what = .what, error = conditionMessage(attr(.fit2, "condition")), covWarn = unique(.log$w)))
  }
  if (is.null(.fit2$cov)) {
    return(list(
      what = .what,
      why = .fit2$env$covExactWhy,
      covTried = if (is.data.frame(.fit2$env$covTried)) .fit2$env$covTried,
      covWarn = unique(.log$w)
    ))
  }
  # the C++ step's own warnings (gradient problems, loosened tolerances, repaired or
  # approximated derivatives) are not .covWarn()s; the nested fit kept them
  .log$w <- c(.log$w, grep("covariance|eta Hessian|eta finite differences", .fit2$runInfo, value = TRUE))
  .env2 <- .fit2$env
  # The base-model re-fit rendered a correct parameter table (SEs computed from its
  # cov) for the SAME parameters at the SAME estimates, so carry its cov + already-
  # rendered tables (popDf/popDfSig/parFixed/se + skipCov and cov diagnostics) over --
  # the mu fit's own popDf$SE is empty (its cov step bailed) and .updateParFixed only
  # reformats it, it does not recompute SEs from the cov matrix.
  .extras <- list()
  for (.n in c(
    "covR",
    "covS",
    "covRS",
    "Rinv",
    "Sinv",
    "R",
    "S",
    "covLvl",
    "skipCov",
    "eigenCov",
    "eigenVecCov",
    "conditionNumberCov",
    "covList",
    "fullCor",
    "eigenCor",
    "eigenVecCor",
    "conditionNumberCor",
    "popDf",
    "popDfSig",
    "parFixedDf",
    "parFixed",
    "se",
    "covRGrad",
    "covExactNote",
    "covRSweep",
    "covRSource",
    "covSweepWhy",
    # the covariance step's own matrices and full-stage stash, as an in-fit step leaves them
    "R.0",
    "R.pd",
    "S0",
    "S.pd",
    ".fdFullR",
    ".fdFullH",
    ".fdFullX0",
    ".fdFullS",
    ".fdFullCov"
  )) {
    if (exists(.n, envir = .env2, inherits = FALSE)) .extras[[.n]] <- get(.n, envir = .env2)
  }
  list(
    cov = .fit2$cov,
    covMethod = .fit2$covMethod,
    extras = .extras,
    what = .what,
    covTried = if (is.data.frame(.env2$covTried)) .env2$covTried,
    # its message was suppressed with the rest of the nested fit's output
    sweepDecline = .env2$declines$covSweep,
    covWarn = unique(.log$w)
  )
}

#' Install the FOCEi covariance a method that estimates its own ETAs asked for
#'
#' vae, emvi and fbvi finalize their fits with an output pass that evaluates
#' the FOCE objective at their ETAs.  The covariance they report is computed
#' afterwards, at their estimates, by the post-fit recompute
#' (`.foceiRecomputeCov()`): it differentiates the marginal likelihood of the
#' method's `likelihood` (`control` carries its `interaction`), re-optimizing
#' the ETAs from the method's at every finite-difference leg.  A recompute that
#' fails, or gives a matrix `.covGuard()` rejects, installs nothing, with a
#' warning.  The method's own parameter tables are kept (the refit's are built
#' for a FOCEi fit of the same model and drop, for example, a fixed residual
#' parameter of a vae fit with covariate selection) and their SEs refreshed
#' from the installed matrix.
#' @param fit completed fit (object or its env)
#' @param control the method's `foceiControl()`, with the covariance request
#' @return invisibly `TRUE` if installed
#' @noRd
.foceiInstallOwnEtaCov <- function(fit, control) {
  .env <- tryCatch(.setCovEnv(fit), error = function(e) NULL)
  if (!is.environment(.env)) {
    return(invisible(FALSE))
  }
  .asked <- .covMethodFromSlot(control$covMethod, control$covType)
  .r <- tryCatch(.foceiRecomputeCov(fit, "focei", control), error = function(e) e)
  if (inherits(.r, "error")) {
    .foceiOwnEtaCovFail(.env, if (nzchar(.asked)) .asked else "focei", "computed", .r)
    return(invisible(FALSE))
  }
  if (is.null(.r)) {
    return(invisible(FALSE))
  }
  .tried <- if (.covIsName(.r$what)) {
    .r$what
  } else if (.covIsName(.r$covMethod)) {
    .r$covMethod
  } else {
    "focei"
  }
  if (!is.null(.r$error)) {
    # the refit stopped; keep its message rather than a bare "could not be computed"
    .foceiOwnEtaCovFail(.env, .tried, "computed", simpleError(.r$error))
    return(invisible(FALSE))
  }
  .extras <- .r$extras[setdiff(names(.r$extras), .covOwnTables)]
  # the fit is complete; a failed install leaves it without a covariance, not without
  # its estimates
  .ok <- tryCatch(
    .covInstall(.env, .r$cov, .r$covMethod, what = .r$what, extras = .extras, refresh = "all"),
    error = function(e) e
  )
  if (inherits(.ok, "error")) {
    .foceiOwnEtaCovFail(.env, .tried, "installed", .ok)
    return(invisible(FALSE))
  }
  if (!isTRUE(.ok)) {
    # .covInstall() warned that the matrix was rejected
    .covTriedNote(.env, .tried, paste0("not installed (", attr(.ok, "reason"), ")"))
  } else if (is.data.frame(.r$covTried)) {
    # the refit's own choice, e.g. why "r" was installed instead of "r,s"
    .env$covTried <- if (is.data.frame(.env$covTried)) rbind(.env$covTried, .r$covTried) else .r$covTried
  }
  invisible(.ok)
}

#' Warn that the FOCEi covariance of a completed fit was not computed or installed
#'
#' The warning clips the condition message; the fit's covariance history
#' (`covTried`) keeps it unclipped, on one line.
#' @param env fit environment
#' @param method the covariance method that was tried
#' @param what "computed" or "installed"
#' @param e the condition
#' @return invisibly `NULL`
#' @noRd
.foceiOwnEtaCovFail <- function(env, method, what, e) {
  .m <- .foceiAnalyticOneLine(conditionMessage(e))
  .covTriedNote(env, method, sprintf("not %s (%s)", what, .m))
  .covWarn(sprintf("FOCEi covariance not %s (%s)", what, .m))
  invisible()
}

#' One row of the record of a covariance choice (`covTried`)
#' @param method covariance method
#' @param outcome "used" or why it was not
#' @return a one-row data frame
#' @noRd
.covTriedRow <- function(method, outcome) {
  data.frame(method = method, outcome = outcome)
}

#' Add a method and its outcome to the covariance history of a fit
#' @param env fit environment
#' @param method covariance method
#' @param outcome why it was not used, whole
#' @return invisibly `env`
#' @noRd
.covTriedNote <- function(env, method, outcome) {
  .row <- .covTriedRow(method, outcome)
  env$covTried <- if (is.data.frame(env$covTried)) rbind(env$covTried, .row) else .row
  invisible(env)
}

#' Warn that thetas at a boundary left the fit without a covariance
#'
#' The thetas are clipped to the line; `$covMethod` of the fit lists them all.
#' @param names the thetas at a boundary
#' @return invisibly `NULL`
#' @noRd
.covBoundaryWarn <- function(names) {
  .tail <- " near boundary; covariance not calculated"
  .names <- unique(paste0("\"", names, "\""))
  .covWarn(paste0(.vaeTruncList(.names, prefix = .tail, budget = .covWarnWidth), .tail))
  invisible()
}

#' Parameter tables a fit that estimates its own ETAs keeps when its FOCEi
#' covariance is installed (`.foceiInstallOwnEtaCov()`)
#' @noRd
.covOwnTables <- c("popDf", "popDfSig", "parFixedDf", "parFixed", "se")

#' Install the full-model mu covariance onto a completed mu/irls fit (post-fit).
#'
#' The refit's parameter tables and covariance diagnostics come with it; the
#' covariance the fit had (e.g. nlme's tTable one) stays recoverable from
#' covList.  A recompute that fails, or gives a matrix `.covGuard()` rejects,
#' leaves the fit's covariance as it was, with a warning.
#' @param fit completed nlmixr2 fit (object or its env)
#' @param est estimation method string
#' @return invisibly TRUE if installed
#' @noRd
.foceiInstallMuCov <- function(fit, est) {
  .env <- if (is.environment(fit)) fit else tryCatch(fit$env, error = function(e) NULL)
  .r <- tryCatch(.foceiRecomputeMuCov(fit, est), error = function(e) list())
  if (is.null(.r) || !is.environment(.env)) {
    return(invisible(FALSE))
  }
  .ok <- .covInstall(.env, .r$cov, .r$covMethod, what = .r$what, extras = .r$extras, refresh = "none")
  # the nested fit's decline message was suppressed with the rest of its output
  if (isTRUE(.ok) && !is.null(.r$extras$covExactNote)) {
    .foceiExactCovSay(.env, .r$extras$covExactNote)
  }
  invisible(.ok)
}

#' Whether the quadrature grid stays put when the ETA modes move (`agqCenter` "start" / "prior")
#'
#' The analytic derivatives are of a grid centred on each mode, so none of them applies; that
#' includes the one-node grid (`nAGQ = 1`).
#' @param nAGQ,agqCenter as in `foceiControl()`
#' @return single logical
#' @noRd
.foceiAgqFixedGrid <- function(nAGQ, agqCenter) {
  isTRUE(nAGQ >= 1) && isTRUE(agqCenter %in% c("start", "prior"))
}

#' A one-node grid that does not follow the ETA modes (`nAGQ > 1` has its own declines)
#' @param ui rxode2 ui
#' @return single logical
#' @noRd
.foceiOneNodeFixedGrid <- function(ui) {
  .n <- rxode2::rxGetControl(ui, "nAGQ", 1L)
  isTRUE(.n == 1) && .foceiAgqFixedGrid(.n, rxode2::rxGetControl(ui, "agqCenter", "mode"))
}

#' Why the exact covariance route does not apply to a control, or `NULL` when it does
#' @param est estimation method string
#' @param control the fit's `foceiControl()`
#' @return `character(1)` reason, `""` when the fit is not eligible and nothing is to be
#'   said, or `NULL` when the route applies
#' @noRd
.foceiExactCovControlSkip <- function(est, control) {
  if (!est %in% c("focei", "foce", "laplace", "agq", "foceif", "focef", "focep") || !is.list(control)) {
    return("")
  }
  if (!isTRUE(control$covExact) || isTRUE(control$fast)) {
    return("")
  }
  .cm <- control$covMethod
  if (identical(est, "laplace") && is.numeric(.cm) && !identical(as.integer(.cm), 0L)) {
    # the exact Laplace covariance is the Laplace sweep Hessian (not in this build): the
    # exact-gradient recompute is slower than the stencil here, so the stencil stays
    return("Laplace has no exact route in this build")
  }
  if (!is.numeric(.cm) || identical(as.integer(.cm), 0L) || identical(control$covType, "analytic")) {
    return("")
  }
  .d <- control$covMethodDeferred
  if (length(.d) == 1L && !is.na(.d) && nzchar(.d)) {
    return("")
  }
  if (is.character(control$muModel) && !identical(control$muModel, "none")) {
    return("")
  }
  if (!est %in% c("focei", "foce", "agq")) {
    return(paste0("est = \"", est, "\" has no exact route"))
  }
  if (isFALSE(control$covGradDefault) && isFALSE(control$covGrad)) {
    return("covGrad = FALSE asks for no analytic gradient")
  }
  if (!isTRUE(control$covFull)) {
    return("covFull = FALSE has no exact route")
  }
  if (isTRUE(as.logical(control$fo))) {
    return("fo = TRUE has no exact route")
  }
  if (.foceiAgqFixedGrid(control$nAGQ, control$agqCenter)) {
    # the exact gradient moves the grid with the ETA modes, the objective does not; and a
    # second run would place a "start" grid at the estimates (another objective)
    return(paste0("agqCenter = \"", control$agqCenter, "\" has no exact route"))
  }
  if (isTRUE(.Call(`_nlmixr2est_hasNnOuterFn`))) {
    # the recompute is another fit: it would step the network weights again, on another model
    return("a neural network outer step is registered")
  }
  if (.foceiEtasHeld(control)) {
    # the exact routes differentiate the eta modes; held etas ask for the conditional covariance
    return("maxInnerIterations = 0 asks for the covariance conditional on the ETAs, which has no exact route")
  }
  NULL
}

#' The one decision whether a fit's covariance can take the exact route
#'
#' Asked by the post-fit install and by `setCov()`; a `fast = TRUE` fit takes the route inside its
#' covariance step, which asks `.foceiExactScoresWhy()` when the fit is set up.
#' @param est estimation method string
#' @param control the `foceiControl()` of the request
#' @param fit nlmixr2 fit (its model and data)
#' @return as `.foceiExactCovControlSkip()`
#' @noRd
.foceiExactCovSkip <- function(est, control, fit) {
  .skip <- .foceiExactCovControlSkip(est, control)
  if (!is.null(.skip)) {
    return(.skip)
  }
  if (.foceiInvWishartPrior(fit$ui)) {
    return("an invWishart() omega prior takes its scale from the initial values, which a recompute moves")
  }
  .foceiExactScoresWhy(fit$ui, getData(fit))
}

#' Whether an omega block has an `invWishart()` prior
#'
#' Its scale matrix is the block's own initial values, so a covariance recomputed with the
#' estimates pinned on the model would be taken under a different prior.
#' @param ui rxode2 ui
#' @return single logical
#' @noRd
.foceiInvWishartPrior <- function(ui) {
  .d <- ui$iniDf
  !is.null(.d$prior) && any(!is.na(.d$neta1) & grepl("invWishart", .d$prior, fixed = TRUE))
}

#' Leave the in-fit finite-difference covariance out when the exact route will replace it
#'
#' A `fast = FALSE` fit has no gradient model, so its covariance step can only run the stencil.
#' When the exact route applies (`.foceiExactCovControlSkip()` is `NULL`) the step is dropped
#' (`covMethod` slot 0) and the requested slot kept in `covExactSlot`; `.foceiInstallExactCov()`
#' restores it, and runs the stencil only if the exact route declines.
#' @param control the fit's `foceiControl()`
#' @param type class name of the control the caller works with
#' @param noOuter the caller runs no outer iterations whatever the control says
#' @return `control`, possibly with `covMethod = 0L` and `covExactSlot`
#' @noRd
.foceiExactCovDefer <- function(control, type, noOuter = FALSE) {
  .est <- c(foceiControl = "focei", foceControl = "foce", agqControl = "agq")[type]
  # only nlmixr2Est0() runs the post-fit install: a direct nlmixr2Est() call keeps its in-fit step
  if (isTRUE(noOuter) || is.na(.est) || !isTRUE(.covExactBusy$postFit)) {
    return(control)
  }
  if (!is.null(.foceiExactCovControlSkip(.est, control))) {
    return(control)
  }
  control$covExactSlot <- as.integer(control$covMethod)
  control$covMethod <- 0L
  control
}

#' State of a running covariance recompute
#'
#' `on`: exact routes only (the refit does not start another recompute); `postFit`: nlmixr2Est0() runs the post-fit
#' hooks; `pinned`: the refit stands at the estimates; `log`: the refit's covariance warnings.
#' @noRd
.covExactBusy <- new.env(parent = emptyenv())

#' Install the exact covariance on a `fast = FALSE` FOCEi fit (`covExact`)
#'
#' The fit's own covariance step ran the finite-difference stencil (a `fast = FALSE` fit has
#' no gradient model).  The covariance is recomputed at the converged estimates on the
#' analytic gradient model (`fast = TRUE`, `covGrad = TRUE`, no outer iteration), which takes R
#' from the exact sweep Hessian or the central difference of the exact gradient, and S from the
#' exact scores.  A recompute that did not serve the exact route (`covRGrad`) leaves the
#' stencil covariance and says why once.
#' @param fit completed nlmixr2 fit (object or its env)
#' @param est estimation method string
#' @return invisibly TRUE if installed
#' @noRd
.foceiInstallExactCov <- function(fit, est) {
  .env <- if (is.environment(fit)) fit else tryCatch(fit$env, error = function(e) NULL)
  if (!is.environment(.env)) {
    return(invisible(FALSE))
  }
  .control <- .foceiExactCovRestore(.env)
  if (isTRUE(.covExactBusy$on)) {
    # the refit of a recompute that lost its gradient model: its step was left out, and the recompute says why
    return(invisible(FALSE))
  }
  .has <- function(.n) isTRUE(get0(.n, envir = .env, inherits = FALSE))
  if (.has("covExactDeferred")) {
    # the covariance step runs here: its time goes where the in-fit step's would
    .pt <- proc.time()
    on.exit(.foceiExactCovTime(.env, (proc.time() - .pt)["elapsed"]), add = TRUE)
  }
  # the step left out of the fit prints its line and bar here; the recompute's own output is suppressed
  if (.has("covExactDeferred") && !.has("covBoundary")) {
    nmSuppressMsg()
    rxode2::rxSuppressMsg()
    .Call(`_nlmixr2est_covProgressTitle`)
    # (drawn at the end: the recompute's own bars would clear an open one)
    on.exit(
      {
        # the recompute ran under suppressMessages(), which silences the C output until asked again
        nmSuppressMsg()
        rxode2::rxSuppressMsg()
        .Call(`_nlmixr2est_covProgressDone`)
      },
      add = TRUE
    )
  }
  if (.has("covBoundary")) {
    # a theta at its bound: the in-fit step refused a covariance, neither route computes one
    return(invisible(FALSE))
  }
  .skip <- if (isTRUE(fit$env$covRGrad)) "" else .foceiExactCovSkip(est, .control, fit)
  if (!is.null(.skip)) {
    if (nzchar(.skip)) {
      .foceiExactCovSay(.env, .skip)
    }
    return(invisible(.foceiExactCovStencil(fit, est, .env, .control)))
  }
  .r <- .foceiExactCovRecompute(fit, est, .control)
  if (is.null(.r$cov) || !isTRUE(.r$extras$covRGrad)) {
    .tried <- unique(.r$covTried$outcome[.r$covTried$outcome != "used"])
    .tried <- if (length(.tried) > 0L) paste(.tried, collapse = "; ")
    .why <- c(.r$error, .r$why, .tried, "the analytic gradient model does not cover this fit")[[1L]]
    # linCmt()'s exact derivatives do not cover every modeled dose parameter: name the model's
    .dose <- .foceiLinCmtDoseLines(fit$ui)
    if (is.null(.r$error) && length(.dose) > 0L) {
      .why <- paste0("linCmt() with a modeled ", paste(.dose, collapse = ", "), " is not covered (", .why, ")")
    }
    if (!is.null(.tried)) {
      .covTriedNote(.env, .r$what, paste0("exact route: ", .tried))
    }
    .foceiExactCovSay(.env, .why)
    return(invisible(.foceiExactCovStencil(fit, est, .env, .control)))
  }
  .foceiExactCovRecord(.env, .r)
  .covInstall(.env, .r$cov, .r$covMethod, what = .r$what, extras = .r$extras, refresh = "none")
}

#' Add the post-fit covariance step to the fit's `covariance` time
#' @param env fit environment
#' @param elapsed seconds
#' @return invisibly `NULL`
#' @noRd
.foceiExactCovTime <- function(env, elapsed) {
  .time <- get0("time", envir = env, inherits = FALSE)
  if (is.data.frame(.time)) {
    .old <- if (is.null(.time$covariance)) 0 else .time$covariance
    .time$covariance <- .old + unname(elapsed)
    assign("time", .time, envir = env)
  }
  invisible()
}

#' Recompute a fit's covariance on the analytic gradient model, exact routes only
#' @inheritParams .foceiExactCovStencil
#' @return `.foceiRecomputeCov()`'s list, or `list(error = )`
#' @noRd
.foceiExactCovRecompute <- function(fit, est, control) {
  # the recompute is a zero-iteration fit: a gradient-based outer optimizer keeps `fast` on
  .ctl <- .foceiOuterOptSet(control, "trust")
  .ctl$fast <- TRUE
  .ctl$covGrad <- TRUE
  .ctl$covGradDefault <- TRUE
  if (isTRUE(.ctl$sensPruneDefault)) {
    .ctl$sensPrune <- TRUE
  }
  # exact routes only: when the sweep and the differenced exact gradient both decline at run time
  # the covariance step ends at once, not after a stencil on the (slow) fast-gradient model
  .oldOpt <- options(nlmixr2est.covExactOnly = TRUE)
  .old <- .covExactBusy$on
  .covExactBusy$on <- TRUE
  on.exit(.covExactBusy$on <- .old, add = TRUE)
  tryCatch(
    .foceiRecomputeCov(fit, est, .ctl),
    error = function(e) list(error = conditionMessage(e)),
    finally = options(.oldOpt)
  )
}

#' Is the full covariance of a recompute the one asked for?
#' @param r `.foceiRecomputeCov()`'s list
#' @return single logical
#' @noRd
.foceiExactCovAsked <- function(r) {
  .covIsName(r$covMethod) && identical(r$covMethod, .covFullName(r$what))
}

#' The suppressed covariance warnings of a recompute that describe its result
#' @inheritParams .foceiExactCovAsked
#' @return character vector or `NULL`
#' @noRd
.foceiExactCovWarnings <- function(r) {
  .w <- unique(r$covWarn)
  if (.foceiExactCovAsked(r)) {
    # the theta-only stage's rejection of the method does not describe the full covariance
    .w <- .w[!startsWith(.w, sprintf("\"%s\" not usable", r$what))]
  }
  .w
}

#' Keep the record of the covariance choice of a recompute (`covTried`) and give its warnings
#' @param env fit environment
#' @param r `.foceiRecomputeCov()`'s list
#' @return invisibly `NULL`
#' @noRd
.foceiExactCovRecord <- function(env, r) {
  .asked <- .foceiExactCovAsked(r)
  .w <- .foceiExactCovWarnings(r)
  if (is.data.frame(r$covTried)) {
    env$covTried <- if (is.data.frame(env$covTried)) rbind(env$covTried, r$covTried) else r$covTried
    .sum <- .covTriedSummary(r$what, r$covTried, if (!is.null(r$cov)) r$covMethod)
    if (!is.null(.sum) && !.asked) {
      .w <- c(.w, .covClip(.sum))
    }
  }
  for (.i in unique(.w)) {
    .covWarn(.i)
  }
  if (!is.null(r$sweepDecline)) {
    .foceiCovSweepDecline(env, r$sweepDecline, r$extras$covRSource)
  }
  invisible()
}

#' Give the covariance back to the requested slot on the fit's stored controls
#'
#' `.foceiExactCovDefer()` dropped the in-fit covariance step and kept its slot in
#' `covExactSlot`; the controls the fit carries get the slot back.
#' @param env fit environment
#' @return the fit's `foceiControl()` with the requested `covMethod` (or `NULL`)
#' @noRd
.foceiExactCovRestore <- function(env) {
  for (.n in c("control", "foceiControl0", "foceiControl", "laplaceControl", "foceControl", "agqControl")) {
    .c <- get0(.n, envir = env, inherits = FALSE)
    if (is.list(.c) && !is.null(.c$covExactSlot)) {
      .c$covMethod <- as.integer(.c$covExactSlot)
      .c$covExactSlot <- NULL
      assign(.n, .c, envir = env)
      assign("covExactDeferred", TRUE, envir = env)
    }
  }
  # an AGQ fit keeps its control as agqControl only
  .ret <- tryCatch(env$foceiControl, error = function(e) NULL)
  if (is.null(.ret)) get0("agqControl", envir = env, inherits = FALSE) else .ret
}

#' The finite-difference covariance of a fit whose in-fit step was left out
#'
#' Only a fit whose step `.foceiExactCovDefer()` dropped needs it: the covariance is recomputed
#' at the converged estimates on the model the fit used (`covExact = FALSE`, no gradient model).
#' @param fit completed nlmixr2 fit (object or its env)
#' @param est estimation method string
#' @param env fit environment
#' @param control the fit's `foceiControl()`
#' @return invisibly TRUE if installed
#' @noRd
.foceiExactCovStencil <- function(fit, est, env, control) {
  if (!isTRUE(get0("covExactDeferred", envir = env, inherits = FALSE))) {
    return(FALSE)
  }
  .ctl <- control
  .ctl$covExact <- FALSE
  .r <- tryCatch(.foceiRecomputeCov(fit, est, .ctl), error = function(e) list(error = conditionMessage(e)))
  .foceiExactCovRecord(env, .r)
  if (is.null(.r$cov)) {
    env$covMethod <- "failed"
    .covWarn(paste(c("covariance step failed", .r$error), collapse = ": "))
    return(FALSE)
  }
  .covInstall(env, .r$cov, .r$covMethod, what = .r$what, extras = .r$extras, refresh = "none")
}

#' Say once why the exact covariance was not used and the stencil was kept
#' @param env fit environment
#' @param why reason
#' @return invisibly `NULL`
#' @noRd
.foceiExactCovSay <- function(env, why) {
  assign("covExactNote", why, envir = env)
  message("covExact: using the finite-difference covariance, ", why)
  invisible()
}

#' Do two covariance-method names refer to the same estimator and shape?
#'
#' Ignores the `r+`/`|r|`/`s+`/`|s|` correction decorations the native strings
#' carry, so `"s"` matches `"|s|"` but not `"s (full)"`, and the `|x|` of any
#' other estimator repaired by `sqrtm(x %*% x)` (`"|imp|"`, `"|linFim|"`).
#' @param a,b covariance-method names
#' @return single logical
#' @noRd
.covSameName <- function(a, b) {
  if (identical(a, b)) {
    return(TRUE)
  }
  .ta <- .covFdType(a)
  if (nzchar(.ta)) {
    return(identical(.ta, .covFdType(b)) && identical(.covIsFull(a), .covIsFull(b)))
  }
  .covIsName(a) && .covIsName(b) && identical(.covUnrepaired(a), .covUnrepaired(b))
}

#' A covariance-method name without its `|x|` sqrtm-repair decoration
#' @param x covariance-method name
#' @return `x` with a leading `|name|` reduced to `name`
#' @noRd
.covUnrepaired <- function(x) {
  sub("^\\|([^|]+)\\|", "\\1", x)
}

#' A matrix as it is, or repaired by the `|x|` rung of the native covariance
#' step (`covAccept_()` with no `"+"` rung)
#' @param x square matrix
#' @return `covAccept_()`'s list (type `""` as it is, `"|"` for `|x|`: the matrix
#'   `M` and its factor `U`), or `NULL` when `x` is not finite, is numerically
#'   rank deficient or cannot be factored
#' @noRd
.covAbs <- function(x) {
  .a <- covAccept_(x, (.Machine$double.eps)^(1 / 3), -1)
  if (identical(.a$type, "failed")) NULL else .a
}

#' Set the covariance type based on prior calculated covariances
#'
#' Switches a completed fit's covariance to \code{method}.  A previously
#' computed covariance is re-installed from the cache; otherwise it is
#' recomputed at the converged estimates: \code{"r,s"}/\code{"r"}/\code{"s"} by
#' the finite-difference covariance step of the FOCEI family, \code{"analytic"}
#' as the analytic observed information at the fit's estimates and ETAs, and
#' \code{"sa"} (SAEM Louis FIM) / \code{"imp"} (importance-sampling Monte-Carlo)
#' via the decoupled recompute engine (the latter two require a mixed-effects
#' fit).  When a covariance cannot be computed it is left unchanged (it is never
#' silently downgraded to \code{"r,s"}).
#'
#' @details
#'
#' The finite-difference covariances differentiate the fit's marginal
#' likelihood, in the fit's own approximation (its \code{interaction}): at every
#' finite-difference step the ETAs are optimized again, starting from the fit's
#' ETAs.  So \code{setCov(fit, "r,s")} reproduces the \code{"r,s"} covariance a
#' FOCEI-family fit computes during estimation, and on a fit of another method
#' (saem, nlme, vae, emvi, fbvi) it is that covariance at the method's
#' estimates.
#'
#' Every focei covariance comes in two shapes (see \code{covFull} in
#' \code{\link{foceiControl}()}), and both are named: \code{"r,s"}, \code{"r"},
#' \code{"s"} and \code{"analytic"} are the structural-theta block, while
#' \code{"r,s (full)"}, \code{"r (full)"}, \code{"s (full)"} and
#' \code{"analytic (full)"} are the full theta + residual sigma + Omega matrix.
#' A focei fit computes both and caches the one it does not install, so swapping
#' between them costs nothing.  The shapes are not submatrices of one another on
#' the finite-difference path -- \code{"s"} inverts the theta block of the
#' cross-product while \code{"s (full)"} takes the theta block of the full
#' inverse, which also carries the Omega estimation uncertainty -- so the
#' standard errors differ.  On the analytic path the assembly is always full and
#' \code{"analytic"} is a submatrix of \code{"analytic (full)"}, so the theta
#' standard errors agree.
#'
#' \code{fit$covMethod} names the installed covariance and
#' \code{names(fit$covList)} the cached alternatives (the fit print shows both).
#'
#' @section Adding a covariance method:
#'
#' \code{setCov()} is an S3 generic dispatched on \code{method} (without any
#' \code{" (full)"} suffix), so another package (for example SIR or a bootstrap)
#' can add a covariance by registering a method:
#'
#' \preformatted{
#' # registered with S3method(nlmixr2est::setCov, sir) in NAMESPACE
#' setCov.sir <- function(fit, method, control = sirControl(), ...) {
#'   # compute on the estimation scale, named like fit$cov
#'   mySirCovariance(fit, control)
#' }
#' }
#'
#' A method that has options declares its own \code{control} holding only those
#' options, so \code{setCov(fit, "sir")} uses the defaults and
#' \code{setCov(fit, "sir", control = sirControl(...))} changes them.  The
#' method receives the fit and \code{method} (carrying dispatch classes; use
#' \code{unclass(method)} for the plain name) and either returns a named
#' covariance matrix, which \code{setCov()} checks for positive definiteness and
#' installs as \code{method} (updating the standard errors and keeping the prior
#' covariance in \code{fit$covList}), or installs the covariance itself and
#' returns \code{NULL}.  A mixture fit's matrix is rotated onto the probability
#' scale unless it carries \code{attr(, "mixRotated")} set to \code{TRUE}.  A
#' method that cannot compute the covariance should \code{stop()}.
#' \code{setCovAllMethods()} lists the available methods.
#'
#' A method's options are recorded under the key \code{\link{setCovOptions}()}
#' gives its control, by default the control itself.  A covariance that depends
#' on other state on the fit -- one seeded from another covariance, say -- adds
#' a \code{setCovOptions()} method for its control class that puts that state
#' in the key.  A package can also let an already-computed result be installed
#' with \code{setCov(fit) <- result} by adding a \code{\link{setCovValue}()}
#' method for the result's class.
#'
#' Each covariance remembers the options it was computed with (in
#' \code{fit$env$covOptions}).  A covariance already on the fit is reinstalled
#' from \code{fit$covList} only when the requested options -- the supplied
#' \code{control}, or the method's default one -- are the same; otherwise it is
#' recomputed.  A covariance computed during estimation used the fit's own
#' settings.
#'
#' @param fit nlmixr2 fit
#' @param method covariance method (see the \code{covMethod} argument of the
#'   control options for the choices)
#' @param ... arguments passed to the covariance method
#' @param control options for the covariance method itself, only needed to
#'   change its defaults: \code{\link{rsControl}()} for \code{"r,s"}, \code{"r"}
#'   and \code{"s"}, \code{\link{saControl}()} for \code{"sa"} and
#'   \code{\link{impCovControl}()} for \code{"imp"}
#' @return Fit object with covariance updated
#' @author Matt Fidler
#' @seealso \code{\link{foceiControl}()}, \code{\link{saemControl}()}
#' @export
setCov <- function(fit, method, ...) {
  if (inherits(method, "nlmixr2SetCov")) {
    UseMethod("setCov", method)
  }
  if (!inherits(fit, "nlmixr2FitCore")) {
    stop("'fit' must be a nlmixr2 fit", call. = FALSE)
  }
  if (!.covIsName(method)) {
    stop("'method' must be a single covariance method name", call. = FALSE)
  }
  .pt <- proc.time()
  .shi21RatioCensor()
  .env <- fit
  if (rxode2::rxIs(fit, "nlmixr2FitData")) {
    .env <- fit$env
  }
  # a covariance on the fit is reused only when computed with the same options
  .r <- .covOptionsRequested(fit, .env, method, list(...))
  .req <- .r$options
  .explicit <- .r$explicit
  if (
    .covSameName(method, .env$covMethod) &&
      .covOptionsMatch(.env, .env$covMethod, .req, .explicit)
  ) {
    stop("no need to switch covariance methods, already set to '", method, "'", call. = FALSE)
  }
  .cached <- !is.null(.covCacheGet(.env)[[method]]) &&
    .covOptionsMatch(.env, method, .req, .explicit)
  # covRGrad / covRSource describe the installed covariance: keep each one's own
  .covRouteKeep(.env)
  .was <- .covRouteOf(.env)
  .covRoutePut(.env, list())
  .done <- FALSE
  on.exit(if (!.done) .covRoutePut(.env, .was), add = TRUE)
  if (.cached && .setCovFromCache(.env, method)) {
    .covRoutePut(.env, .env$.covRoute[[method]])
  } else {
    .m <- structure(method, class = c(.covBaseName(method), "nlmixr2SetCov"))
    .setCovInstall(.env, method, setCov(fit, .m, ...))
    # a method that installed itself may have left an older copy in the cache
    if (.covSameName(method, .env$covMethod)) {
      .covCacheDrop(.env, method)
    }
    # also under the installed name, which can carry a correction decoration
    for (.n in unique(c(method, .env$covMethod))) {
      .covOptionsSet(.env, .n, .req)
    }
    .env$.covRoute[[.env$covMethod]] <- .covRouteOf(.env)
    .covRouteKeep(.env)
  }
  .done <- TRUE
  .env$time$covariance <- (proc.time() - .pt)["elapsed"]
  invisible(fit)
}

#' Install an already-computed covariance result on a fit
#'
#' \code{setCov(fit) <- value} installs the covariance carried by \code{value}
#' as the fit's covariance, the way \code{setCov(fit, method)} installs one it
#' computes: the matrix is checked for positive definiteness, the standard
#' errors are refreshed, and the prior covariance is kept in
#' \code{fit$covList}.  The options that produced \code{value} are recorded
#' too, so a later \code{setCov(fit, method, control = ...)} reuses it only
#' when the options it asks for are the same.
#'
#' \code{value} is dispatched on through \code{setCovValue()}: a covariance
#' matrix is installed as \code{method} (default \code{"user"}) with no
#' options, and other packages add methods for their own results (for example
#' a SIR run), returning the matrix, the method name and the options.
#'
#' @param fit nlmixr2 fit
#' @param method covariance-method name to install \code{value} as;
#'   \code{NULL} lets \code{setCovValue()} choose
#' @param ... passed to \code{setCovValue()}
#' @param value a covariance matrix named like \code{fit$cov}, or a result
#'   with a \code{setCovValue()} method
#' @return the fit, with its covariance updated
#' @author Matt Fidler
#' @seealso \code{\link{setCov}()}, \code{\link{setCovOptions}()}
#' @examples
#' \dontrun{
#' setCov(fit) <- fit$cov * 2
#' setCov(fit, "doubled") <- fit$cov * 2
#' }
#' @export
`setCov<-` <- function(fit, method = NULL, ..., value) {
  if (!inherits(fit, "nlmixr2FitCore")) {
    stop("'fit' must be a nlmixr2 fit", call. = FALSE)
  }
  if (!is.null(method) && !.covIsName(method)) {
    stop("'method' must be a single covariance method name", call. = FALSE)
  }
  .pt <- proc.time()
  .r <- setCovValue(value, fit, method = method, ...)
  if (!is.list(.r) || !.covIsName(.r$method) || !is.matrix(.r$cov)) {
    stop("setCovValue() must return list(cov = <matrix>, method = <name>, options = <list>)", call. = FALSE)
  }
  .env <- .setCovEnv(fit)
  .setCovInstall(.env, .r$method, .r$cov)
  .covOptionsSet(.env, .r$method, .r$options)
  # objects the result keeps on the fit, only once the install has succeeded
  for (.n in names(.r$extra)) {
    assign(.n, .r$extra[[.n]], envir = .env)
  }
  .env$time$covariance <- (proc.time() - .pt)["elapsed"]
  fit
}

#' The covariance, method name and options a result installs
#'
#' The generic behind \code{setCov(fit) <- value}.  A method returns
#' \code{list(cov =, method =, options =)}: the covariance named like
#' \code{fit$cov}, the covariance-method name to install it as, and the
#' options recorded for it (the same key \code{setCovOptions()} gives the
#' control that would compute it, so \code{setCov()} can reuse it).  It may
#' also return \code{extra}, a named list of objects stored in the fit
#' environment (so \code{fit$<name>} returns them) once the covariance is
#' installed -- the full result the covariance came from, say.
#'
#' @param value the result to install
#' @param fit nlmixr2 fit
#' @param method requested covariance-method name, or \code{NULL}
#' @param ... ignored by the built-in methods
#' @return \code{list(cov, method, options)}, optionally with \code{extra}
#' @author Matt Fidler
#' @seealso \code{\link{setCov<-}}
#' @export
setCovValue <- function(value, fit, method = NULL, ...) {
  UseMethod("setCovValue")
}

#' @rdname setCovValue
#' @export
setCovValue.default <- function(value, fit, method = NULL, ...) {
  .m <- as.character(utils::methods("setCovValue"))
  .m <- substr(.m, 13L, nchar(.m))
  .m <- .m[.m != "default"]
  stop(
    "cannot install a '",
    paste(class(value), collapse = "/"),
    "' as a covariance; supported: ",
    paste(.m, collapse = ", "),
    call. = FALSE
  )
}

#' @rdname setCovValue
#' @export
setCovValue.matrix <- function(value, fit, method = NULL, ...) {
  if (is.null(method)) {
    method <- "user"
  }
  list(cov = value, method = method, options = list())
}

#' List the covariance methods setCov() can compute
#'
#' @return character vector of methods, including those registered by other
#'   packages
#' @examples
#' setCovAllMethods()
#' @export
setCovAllMethods <- function() {
  .m <- as.character(utils::methods("setCov"))
  .m <- substr(.m, 8L, nchar(.m))
  .m[!(.m %in% c("default", "nlmixr2SetCov"))]
}

#' @rdname setCov
#' @export
setCov.default <- function(fit, method, ...) {
  stop(
    "covariance method '",
    unclass(method),
    "' not supported; can be one of: ",
    paste(setCovAllMethods(), collapse = "; "),
    call. = FALSE
  )
}

#' @rdname setCov
#' @export
setCov.analytic <- function(fit, method, ...) {
  .setCovAnalytic(fit, .setCovEnv(fit), unclass(method))
  invisible(NULL)
}

#' @rdname setCov
#' @export
`setCov.r,s` <- function(fit, method, control = rsControl(), ...) {
  .setCovFdMethod(fit, method, "r,s", control)
}

#' @rdname setCov
#' @export
setCov.r <- function(fit, method, control = rsControl(), ...) {
  .setCovFdMethod(fit, method, "r", control)
}

#' @rdname setCov
#' @export
setCov.s <- function(fit, method, control = rsControl(), ...) {
  .setCovFdMethod(fit, method, "s", control)
}

#' @rdname setCov
#' @export
setCov.sa <- function(fit, method, control = saControl(), ...) {
  .setCovDecoupledMethod(fit, method, control, "saControl")
}

#' @rdname setCov
#' @export
setCov.imp <- function(fit, method, control = impCovControl(), ...) {
  .setCovDecoupledMethod(fit, method, control, "impCovControl")
}

#' The environment of a fit
#' @param fit nlmixr2 fit (data or environment)
#' @return fit environment
#' @noRd
.setCovEnv <- function(fit) {
  if (rxode2::rxIs(fit, "nlmixr2FitData")) fit$env else fit
}

#' Error unless `control` came from the constructor `ctl`
#' @param method covariance-method name
#' @param control control object
#' @param ctl constructor (and class) name
#' @return invisibly `TRUE`
#' @noRd
.setCovAssertControl <- function(method, control, ctl) {
  if (!inherits(control, ctl)) {
    stop("covariance method '", method, "' needs 'control' from ", ctl, "()", call. = FALSE)
  }
  invisible(TRUE)
}

#' Shared body of the "r,s"/"r"/"s" `setCov()` methods
#' @param fit nlmixr2 fit
#' @param method covariance-method name (with dispatch classes)
#' @param base `method` without its scope suffix
#' @param control `rsControl()` object
#' @return `NULL`; installs on the fit
#' @noRd
.setCovFdMethod <- function(fit, method, base, control) {
  method <- unclass(method)
  .setCovAssertControl(method, control, "rsControl")
  .setCovFd(fit, .setCovEnv(fit), method, base, control)
  invisible(NULL)
}

#' Shared body of the "sa"/"imp" `setCov()` methods
#' @param fit nlmixr2 fit
#' @param method covariance-method name (with dispatch classes)
#' @param control covariance control object
#' @param ctl control constructor name
#' @return `NULL`; installs on the fit
#' @noRd
.setCovDecoupledMethod <- function(fit, method, control, ctl) {
  method <- unclass(method)
  if (.covIsFull(method)) {
    stop("covariance method '", method, "' not supported", call. = FALSE)
  }
  .setCovAssertControl(method, control, ctl)
  .setCovDecoupled(fit, .setCovEnv(fit), method, control)
  invisible(NULL)
}

#' Install what a `setCov()` method returned
#'
#' `NULL` means the method installed the covariance itself.
#' @param env fit environment
#' @param method covariance-method name
#' @param cov covariance matrix returned by the method, or `NULL`
#' @return invisibly `TRUE`
#' @noRd
.setCovInstall <- function(env, method, cov) {
  # the method runs when cov is forced; it may leave a fallback its covFallback
  # listed (.setCovFd); one left by an earlier request that stopped is not this one's
  if (exists(".setCovFallback", envir = env, inherits = FALSE)) {
    rm(list = ".setCovFallback", envir = env)
  }
  force(cov)
  .fb <- get0(".setCovFallback", envir = env, inherits = FALSE)
  if (!is.null(.fb)) {
    rm(list = ".setCovFallback", envir = env)
  }
  if (is.null(cov)) {
    if (!.covSameName(method, env$covMethod) && !identical(.fb, env$covMethod)) {
      stop("setCov() method '", method, "' returned NULL without installing '", method, "'", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  if (!is.matrix(cov) || nrow(cov) != ncol(cov) || is.null(rownames(cov)) || !identical(rownames(cov), colnames(cov))) {
    stop(
      "setCov() method '",
      method,
      "' must return a square covariance matrix with matching dimnames or NULL",
      call. = FALSE
    )
  }
  .rotated <- isTRUE(attr(cov, "mixRotated"))
  attr(cov, "mixRotated") <- NULL
  .ok <- .covInstallResult(env, list(cov = cov, covMethod = method, mixRotated = .rotated))
  if (!isTRUE(.ok)) {
    .setCovFail(method, attr(.ok, "reason"))
  }
  .covCacheDrop(env, method)
  invisible(TRUE)
}

#' Re-install an already-calculated covariance from the fit's cache
#'
#' No refit and no reassembly: the matrix was computed once and stored on the
#' reported scale, so it is installed as-is, through the same checks as any
#' other.
#' @param env fit environment
#' @param method covariance-method name
#' @return `TRUE` when the cache held `method` and it was installed
#' @noRd
.setCovFromCache <- function(env, method) {
  .cov <- if (.covIsName(method)) .covCacheGet(env)[[method]]
  if (is.null(.cov)) {
    return(FALSE)
  }
  # a cached covariance is already on the reported scale, so it must not be
  # rotated onto the probability scale a second time
  .setCovInstall(env, method, structure(.cov, mixRotated = TRUE))
}

#' Keep an error from the analytic assembly as the reason `setCov()` gives
#' @param e the condition
#' @return `NULL`
#' @noRd
.setCovAnalyticError <- function(e) {
  .foceiAnalyticWhy$reason <- paste0("an error (", .foceiAnalyticOneLine(conditionMessage(e)), ")")
  NULL
}

#' Assemble the exact analytic observed information and install the shape
#' `method` names
#'
#' On any failure the covariance is left UNCHANGED -- it is never silently
#' downgraded to the "r,s" finite-difference covariance (which the C++ cov chain
#' would otherwise fall back to and mislabel "analytic").
#' @param fit nlmixr2 fit
#' @param env fit environment
#' @param method covariance-method name
#' @return invisibly `TRUE`
#' @noRd
.setCovAnalytic <- function(fit, env, method) {
  .full <- .covIsFull(method)
  .r <- tryCatch(.foceiCovAnalyticCalc(fit), error = .setCovAnalyticError)
  if (is.null(.r)) {
    .why <- .foceiAnalyticWhy$reason
    .setCovFail(method, why = if (is.null(.why)) .foceiAnalyticNoReason else .why)
  }
  # `pd` judges the FULL matrix, which is the right gate for either shape: a
  # submatrix of the inverse of an indefinite information can look positive
  # definite on its own (#1055)
  if (!isTRUE(.r$pd)) {
    .setCovFail(method, .foceiAnalyticPdReason(.r))
  }
  .cov <- .covAnalyticScope(env, .r$cov, .full)
  if (is.null(.cov)) {
    .setCovFail(method, why = "its theta block could not be identified")
  }
  .setCovInstall(env, method, .cov)
  assign(".covAnalytic", .r, envir = env)
  # the assembly produced both shapes; keep the other one swappable
  .covCacheAdd(
    env,
    if (.full) "analytic" else .covFullName("analytic"),
    .covToReportedScale(env, .covAnalyticScope(env, .r$cov, !.full))
  )
  invisible(TRUE)
}

#' Recompute a finite-difference covariance at the converged estimates
#'
#' `.setCovRefit()` refits with `est="none"`; `covFull` selects the shape
#' `method` names.  The result keeps the label the refit computed, correction
#' decorations included; a refit that falls back to another covariance (`"r"`
#' for `"r,s"`, or the theta-only shape for a full one) installs nothing.
#' @param fit nlmixr2 fit
#' @param env fit environment
#' @param method covariance-method name
#' @param base `method` without its scope suffix
#' @param control `rsControl()` object, or `NULL` for the fit's own settings
#' @return invisibly `TRUE`
#' @noRd
.setCovFd <- function(fit, env, method, base, control = NULL) {
  .args <- unclass(control)
  # an explicit request falls back only as its control lists (none by default)
  .fb <- .args$covFallback
  .args$covFallback <- if (is.list(.fb)) .fb else list()
  # default rsControl(): no finite-difference setting is asked for
  .fit2 <- if (is.null(control) || identical(control, rsControl())) .setCovExact(fit, env, method, base)
  if (isTRUE(.fit2)) {
    return(invisible(TRUE))
  }
  if (is.null(.fit2)) {
    .fit2 <- do.call(.setCovRefit, c(list(fit, covMethod = base, covFull = .covIsFull(method)), .args))
  }
  .label <- .fit2$covMethod
  .listed <- nzchar(.covFdType(.label)) &&
    .covFdType(.label) %in% .args$covFallback[[base]] &&
    identical(.covIsFull(method), .covIsFull(.label))
  if (!.covSameName(method, .label)) {
    if (!.listed) {
      .setCovFail(method, if (.covIsName(.label)) sprintf("was \"%s\"", .label))
    }
    .covWarn(.covInsteadMsg(.label, method))
    assign(".setCovFallback", .label, envir = env)
  }
  .ok <- .covInstall(
    env,
    .fit2$cov,
    .label,
    warn = FALSE,
    extras = list(parFixedDf = .fit2$parFixedDf, parFixed = .fit2$parFixed),
    refresh = "none"
  )
  if (!.ok) {
    .setCovFail(method, attr(.ok, "reason"))
  }
  .covRoutePut(env, .covRouteOf(.fit2$env), note = FALSE)
  .covCacheDrop(env, method)
  invisible(TRUE)
}

#' `setCov()` of a FOCEi covariance by the exact route, whatever the fit's own covariance is
#' @inheritParams .setCovFd
#' @return `TRUE` when a theta-only shape was installed, the refit as `.setCovRefit()` gives it for
#'   a full shape, or `NULL` when the exact route does not serve (said once)
#' @noRd
.setCovExact <- function(fit, env, method, base) {
  .ctl <- env$foceiControl
  if (!is.list(.ctl)) {
    return(NULL)
  }
  .full <- .covIsFull(method)
  .ctl$covMethod <- .covMethodSlot[[base]]
  .ctl$covMethodExplicit <- TRUE
  .ctl$covType <- "fd"
  .ctl$covFallback <- list()
  if (.full) {
    .ctl$covFull <- TRUE
  } else if (!isTRUE(.ctl$covFull)) {
    # a theta-only shape of a covFull = FALSE fit is that fit's own (stencil) route
    return(NULL)
  }
  # (with covFull = TRUE the theta-only shapes come out of the full exact covariance)
  .skip <- .foceiExactCovSkip(as.character(env$est), .ctl, fit)
  if (!is.null(.skip)) {
    if (nzchar(.skip)) {
      .foceiExactCovSay(env, .skip)
    }
    return(NULL)
  }
  .r <- .foceiExactCovRecompute(fit, as.character(env$est), .ctl)
  .theta <- if (!.full) .r$extras$covList[[method]]
  if (is.null(.r$cov) || !isTRUE(.r$extras$covRGrad) || (!.full && is.null(.theta))) {
    .foceiExactCovSay(env, c(.r$error, .r$why, "the exact route declined")[[1L]])
    return(NULL)
  }
  # the recompute's warnings were suppressed with the rest of its output
  for (.w in .foceiExactCovWarnings(.r)) {
    .covWarn(.w)
  }
  if (!is.null(.r$sweepDecline)) {
    .foceiCovSweepDecline(env, .r$sweepDecline, .r$extras$covRSource)
  }
  if (!.full) {
    # not through the cache: it may hold this method computed with other options
    .setCovInstall(env, method, structure(.theta, mixRotated = TRUE))
    .covRoutePut(env, .r$extras, note = FALSE)
    return(TRUE)
  }
  list(
    cov = .r$cov,
    covMethod = .r$covMethod,
    parFixedDf = .r$extras$parFixedDf,
    parFixed = .r$extras$parFixed,
    env = list2env(.r$extras, parent = emptyenv())
  )
}

#' The record of the route a fit's covariance took
#' @noRd
.covRouteFields <- c("covRGrad", "covRSweep", "covRSource", "covSweepWhy", "covExactNote")

#' The route record as an environment holds it
#' @param env fit environment
#' @return named list, `NULL` entries for what it does not hold
#' @noRd
.covRouteOf <- function(env) {
  if (!is.environment(env)) {
    return(list())
  }
  mget(.covRouteFields, envir = env, ifnotfound = list(NULL))
}

#' Put a route record on the fit
#' @param env fit environment
#' @param route `.covRouteOf()`'s list
#' @param note also the message of a decline (`covExactNote`), which `setCov()` says itself
#' @return invisibly `NULL`
#' @noRd
.covRoutePut <- function(env, route, note = TRUE) {
  for (.n in if (note) .covRouteFields else setdiff(.covRouteFields, "covExactNote")) {
    if (!is.null(route[[.n]])) {
      assign(.n, route[[.n]], envir = env)
    } else if (exists(.n, envir = env, inherits = FALSE)) {
      rm(list = .n, envir = env)
    }
  }
  invisible()
}

#' Record the fit's present route for the covariances that have no record yet
#' @param env fit environment
#' @return invisibly `NULL`
#' @noRd
.covRouteKeep <- function(env) {
  .l <- as.list(get0(".covRoute", envir = env, inherits = FALSE))
  .names <- c(names(.covCacheGet(env)), if (.covIsName(env$covMethod)) env$covMethod)
  for (.n in setdiff(.names, names(.l))) {
    .l[[.n]] <- .covRouteOf(env)
  }
  assign(".covRoute", .l, envir = env)
  invisible()
}

#' Recompute a decoupled covariance ("sa"/"imp") at the converged estimates
#' @param fit nlmixr2 fit
#' @param env fit environment
#' @param method covariance-method name
#' @param control covariance control, or `NULL` for the defaults
#' @return invisibly `TRUE`
#' @noRd
.setCovDecoupled <- function(fit, env, method, control = NULL) {
  # an invalid control is the caller's error, not a failed computation
  .covEngineControl(method, control)
  .r <- tryCatch(.covRecompute(fit, method, control), error = function(e) NULL)
  # checked before anything is installed: the nested fit can fall back to
  # another covariance (an "sa" to "linFim"); a repaired one ("|imp|") keeps its
  # label
  if (!.covSameName(method, .r$covMethod)) {
    .setCovFail(method, if (.covIsName(.r$covMethod)) sprintf("was \"%s\"", .r$covMethod))
  }
  .setCovInstall(env, .r$covMethod, structure(.r$cov, mixRotated = isTRUE(.r$mixRotated)))
  .covRepairWarn(method, .r$covMethod)
}

##' @export
getVarCov.nlmixr2FitCore <- function(obj, ...) {
  .env <- obj
  if (rxode2::rxIs(obj, "nlmixr2FitData")) {
    .env <- obj$env
  }
  .force <- FALSE
  .args <- list(...)
  if (!is.null(.args$force)) {
    .force <- .args$force
  }
  if (exists("cov", envir = .env, inherits = FALSE) && !.force) {
    if (rxode2::rxIs(.env$cov, "matrix")) {
      return(.env$cov)
    }
  }
  .setCov(obj, ...)
}

##' @export
getVarCov.nlmixr2FitCoreSilent <- getVarCov.nlmixr2FitCore


#' Covariance of transformed parameters, `J cov J'` (the delta method)
#'
#' @param cov covariance of the original parameters
#' @param jac Jacobian, one row per transformed parameter and one column per
#'   row of `cov`, in its order
#' @param names dimnames of the result; `NULL` for none
#' @return the transformed covariance
#' @noRd
.covJacobian <- function(cov, jac, names = rownames(jac)) {
  .c <- jac %*% cov %*% t(jac)
  dimnames(.c) <- if (is.null(names)) NULL else list(names, names)
  .c
}

.cov2cor <- function(cov) {
  .sd2 <- sqrt(diag(cov))
  .cor <- stats::cov2cor(cov)
  dimnames(.cor) <- dimnames(cov)
  diag(.cor) <- .sd2
  .cor
}
