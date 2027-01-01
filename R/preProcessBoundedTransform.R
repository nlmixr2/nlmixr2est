# Pre-processing hook: automatic bounded parameter transformation
#
# For estimation methods that operate in unconstrained space, this hook
# automatically transforms bounded parameters by rewriting the model to
# include the appropriate back-transform:
#
#   - Two finite bounds (a, b): param <- expit(param_internal, a, b)
#   - Lower bound only (a, Inf): param <- a + exp(param_internal)
#   - Upper bound only (-Inf, b): param <- b - exp(param_internal)
#
# The model is rewritten before estimation. The estimator sees an
# unconstrained model. Results are back-transformed afterward, including
# Jacobian correction for the covariance matrix.
#
# Author: Hajar Besbassi & Matt Fidler

#' Methods that set a mixture proportion themselves, so do not use its bounds
#'
#' @noRd
.mixBoundsUnusedEst <- c(
  "saem",
  "imp",
  "impmap",
  "its",
  "qrpem",
  "npag",
  "mnpag",
  "inpag",
  "npb",
  "mnpb",
  "inpb",
  "vae"
)

#' Does an estimation leave the bounds of its mixture proportions unused?
#'
#' @param mix names of the mixture proportions
#' @param est estimation method, or NULL when not known
#' @param control control object; an unbounded outer optimizer uses no bounds,
#'   and a mixture proportion gets no bounded transform
#' @return TRUE for the methods of `.mixBoundsUnusedEst`, for an unbounded
#'   optimizer, and with more than two components (`.foceiMixBounds()`)
#' @noRd
.mixBoundsUnused <- function(mix, est, control = NULL) {
  length(mix) > 1L || .mixBoundsUnusedMethod(est, control)
}

#' Does a method leave them unused whatever the number of components?
#' @inheritParams .mixBoundsUnused
#' @return logical
#' @noRd
.mixBoundsUnusedMethod <- function(est, control = NULL) {
  if (is.null(est)) {
    return(FALSE)
  }
  # boundedTransform = FALSE does not make the optimizer a bounded one
  if (is.list(control)) {
    control$boundedTransform <- NULL
  }
  est %in% .mixBoundsUnusedEst || .isUnboundedMethod(est, control)
}

#' Does a run only evaluate, so that it leaves the mixture proportions alone?
#'
#' @param est estimation method
#' @param control control object
#' @return logical
#' @noRd
.mixEvalOnly <- function(est, control) {
  if (est %in% c("posthoc", "output", "none", "rxSolve", "simulate", "simulation", "predict")) {
    return(TRUE)
  }
  .n <- if (est %in% c("imp", "impmap", "its", "qrpem")) {
    control$nIter
  } else if (!(est %in% .mixBoundsUnusedEst)) {
    # the others of .mixBoundsUnusedEst estimate whatever maxOuterIterations is
    control$maxOuterIterations
  }
  length(.n) == 1L && isTRUE(.n == 0)
}

#' Warn when the bounds of an estimated mixture proportion are not applied
#'
#' @inheritParams .preProcessBoundedTransform
#' @return nothing, called for the warning
#' @noRd
.warnMixBounds <- function(ui, est, control) {
  .mix <- ui$mixProbs
  .iniDf <- ui$iniDf
  # a single free parameter goes to the bounded stats::optimize (.foceiFamilyControl())
  .unused <- .mixBoundsUnusedMethod(est, control) &&
    (est %in% .mixBoundsUnusedEst || sum(!.iniDf$fix) != 1L)
  if (!(.unused || length(.mix) > 1L) || .mixEvalOnly(est, control)) {
    return(invisible(NULL))
  }
  .w <- which(.iniDf$name %in% .mix & !.iniDf$fix)
  if (!any(.iniDf$lower[.w] > 0 | .iniDf$upper[.w] < 1, na.rm = TRUE)) {
    return(invisible(NULL))
  }
  if (.unused) {
    warning("bounds on mixture proportions are not applied with this method", call. = FALSE)
  } else {
    warning("bounds on mixture proportions need two components; ignored", call. = FALSE)
  }
  invisible(NULL)
}

#' Identify which parameters need a bounded transform
#'
#' Scans the ui's iniDf for theta parameters with finite lower and/or upper
#' bounds that are not fixed and not residual error terms. Skips parameters
#' with mu-referenced transforms (warns that mu-referencing will be lost).
#'
#' @param ui rxode2 ui object
#' @param est estimation routine name
#' @param control control object
#' @param data dataset, used to find saem's time-varying covariates
#' @return list of transform specifications (one element per bounded parameter)
#' @noRd
#' @author Hajar Besbassi & Matt Fidler
.getBoundedParams <- function(ui, est, control, data = NULL) {
  .iniDf <- ui$iniDf
  .thetaDf <- .iniDf[!is.na(.iniDf$ntheta), ]

  # saem keeps a mu-referenced typical value or covariate coefficient in its
  # closed-form M-step and holds it inside its bounds there (#1347, #1797)
  .saemCov <- if (identical(est, "saem")) {
    .saemLambda1BoundNames(ui, .saemTimeVaryingCovs(ui, data, control), control)
  } else {
    character(0)
  }
  # a mu7 log typical value keeps its log bounds for the method to enforce
  .mu7 <- .mu7LogThetas(ui)
  # mix() takes the proportion itself, which is estimated on the mlogit scale
  .mix <- ui$mixProbs
  .transforms <- list()
  for (i in seq_len(nrow(.thetaDf))) {
    .name <- .thetaDf$name[i]
    if (.name %in% c(.saemCov, .mu7, .mix)) {
      next
    }
    .lo <- .thetaDf$lower[i]
    .hi <- .thetaDf$upper[i]
    .est <- .thetaDf$est[i]

    # Skip fixed params
    if (.thetaDf$fix[i]) {
      next
    }
    # Skip residual error params (have non-NA err column), EXCEPT the
    # autoregressive correlation ar() when the OUTER optimizer estimates it
    # (nlm/focei): it has finite [0,1) bounds and needs the expit transform to
    # stay in range.  saem estimates ar() in the M-step (not the outer
    # optimizer), so leave it untransformed there.
    if (
      !is.na(.thetaDf$err[i]) &&
        !(identical(.thetaDf$err[i], "ar") && !(est %in% "saem"))
    ) {
      next
    }
    # Skip synthetic IOV helper thetas; their dedicated back-transform/finalize
    # path is handled in R/iov.R and should not be rewrapped here.
    if (
      !is.na(.thetaDf$backTransform[i]) &&
        grepl("^nlmixr2iov", .thetaDf$backTransform[i])
    ) {
      next
    }

    .hasLo <- is.finite(.lo)
    .hasHi <- is.finite(.hi)

    if (.hasLo && .hasHi) {
      .eps <- (.hi - .lo) * 1e-6
      .estClamped <- max(.lo + .eps, min(.hi - .eps, .est))
      .transforms[[length(.transforms) + 1]] <- list(
        name = .name,
        internalName = paste0("rxBoundedTr.", .name),
        type = "logit",
        lower = .lo,
        upper = .hi,
        initTrans = log((.estClamped - .lo) / (.hi - .estClamped)),
        initOrig = .est
      )
    } else if (.hasLo && !.hasHi) {
      .val <- .est - .lo
      if (.val <= 0) {
        .val <- 1e-6
      }
      .transforms[[length(.transforms) + 1]] <- list(
        name = .name,
        internalName = paste0("rxBoundedTr.", .name),
        type = "lower_exp",
        lower = .lo,
        upper = .hi,
        initTrans = log(.val),
        initOrig = .est
      )
    } else if (!.hasLo && .hasHi) {
      .val <- .hi - .est
      if (.val <= 0) {
        .val <- 1e-6
      }
      .transforms[[length(.transforms) + 1]] <- list(
        name = .name,
        internalName = paste0("rxBoundedTr.", .name),
        type = "upper_exp",
        lower = .lo,
        upper = .hi,
        initTrans = log(.val),
        initOrig = .est
      )
    }
  }
  .transforms
}

.warnOnLostBoundedMuRef <- function(ui, newUi, transforms, est, control) {
  if (!.isMuMethod(est, control)) {
    nlmixr2global$transformMu <- FALSE
    return(invisible(NULL))
  }
  .oldCe <- ui$muRefCurEval
  .newCe <- newUi$muRefCurEval
  .lostMuRef <- FALSE
  for (.tr in transforms) {
    .wOld <- which(.oldCe$parameter == .tr$name)
    if (length(.wOld) != 1L) {
      next
    }
    .oldEval <- .oldCe$curEval[.wOld]
    if (!.isCurEvalEncodedFunction(.oldEval) || nchar(.oldEval) == 0L) {
      next
    }
    .wNew <- which(.newCe$parameter == .tr$internalName)
    if (
      length(.wNew) == 1L &&
        .isCurEvalEncodedFunction(.newCe$curEval[.wNew]) &&
        nchar(.newCe$curEval[.wNew]) > 0L
    ) {
      next
    }
    .lostMuRef <- TRUE
    warning(
      " mu-reference transform (",
      .oldEval,
      ") for `",
      .tr$name,
      "` lost since bounded (and performance degraded)",
      call. = FALSE
    )
  }
  nlmixr2global$transformMu <- .lostMuRef
  invisible(NULL)
}
#' These are synthetic eta parameters from IOV
#'
#' @param ui rxode2 ui object
#' @return names of synthetic IOV eta parameters (character vector)
#' @noRd
#' @author Matthew L. Fidler
.getSyntheticIovEtaNames <- function(ui) {
  .iniDf <- ui$iniDf
  unique(.iniDf$name[
    is.na(.iniDf$ntheta) &
      !is.na(.iniDf$neta1) &
      grepl("^rx[.]", .iniDf$name)
  ])
}
#' Reduce the warning message to remove synthetic iov etas
#'
#' @param msg warning message
#' @param iovEtaNames character vector of synthetic IOV eta names to
#'   filter out
#' @return boolean: TRUE if the message is a synthetic IOV mu warning
#'   that should be filtered out, FALSE otherwise
#' @noRd
#' @author Matthew L. Fidler
.isSyntheticIovMuWarning <- function(msg, iovEtaNames) {
  .prefix <- "some etas defaulted to non-mu referenced, possible parsing error:"
  if (!startsWith(msg, .prefix)) {
    return(FALSE)
  }
  .line <- strsplit(msg, "\n", fixed = TRUE)[[1]][1]
  .etas <- trimws(strsplit(sub(.prefix, "", .line, fixed = TRUE), ",", fixed = TRUE)[[1]])
  length(.etas) > 0L && all(.etas %in% iovEtaNames)
}
#' filter the synthetic IOVs
#'
#' @param warnings character vector of warning messages
#' @param ui rxode2 ui object
#' @return character vector of warning messages with synthetic IOV mu
#'   warnings filtered out
#' @noRd
#' @author Matthew L. Fidler
.filterSyntheticIovMuWarnings <- function(warnings, ui) {
  if (length(warnings) == 0L) {
    return(warnings)
  }
  .iovEtaNames <- .getSyntheticIovEtaNames(ui)
  if (length(.iovEtaNames) == 0L) {
    return(warnings)
  }
  warnings[!vapply(warnings, .isSyntheticIovMuWarning, logical(1), iovEtaNames = .iovEtaNames)]
}
#' Evaluate without R's just-in-time compiler
#'
#' A model function is evaluated once per fit, from a new closure, whose body R's JIT compiles when it is
#' called: 1 s of the set-up of a warfarin fit, for code that runs once.  The result is the same.
#' @param expr expression to evaluate
#' @return value of `expr`
#' @noRd
.nmWithoutJit <- function(expr) {
  .jit <- compiler::enableJIT(0L)
  on.exit(compiler::enableJIT(.jit))
  expr
}

#' Decompress model functions
#'
#'
#' @param ui rxode2 ui object
#' @return rxode2 ui object with model functions decompressed, suppressing warnings
#' @noRd
#' @author Matthew L. Fidler
.rxUiDecompressModelFun <- function(ui) {
  .iovEtaNames <- .getSyntheticIovEtaNames(ui)
  withCallingHandlers(
    .nmWithoutJit(rxode2::rxUiDecompress(ui$fun())),
    warning = function(w) {
      .msg <- conditionMessage(w)
      if (.isSyntheticIovMuWarning(.msg, .iovEtaNames)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

#' Natural-scale value of a transformed theta
#'
#' @param tr transform specification
#' @param val internal-scale value(s)
#' @return natural-scale value(s)
#' @noRd
.boundedTransformBack <- function(tr, val) {
  switch(
    tr$type,
    "logit" = rxode2::expit(val, tr$lower, tr$upper),
    "lower_exp" = tr$lower + exp(val),
    "upper_exp" = tr$upper - exp(val),
    "log1p" = expm1(val),
    "log" = exp(val),
    "nlog" = -exp(val),
    val
  )
}

#' Bounds to restore on a back-transformed theta
#'
#' The mu-referenced `log(1+theta)` (mu5) and `log(theta)`/`log(-theta)` do not
#' enforce the user's bounds, so they are widened to hold the estimate.
#'
#' @param tr transform specification
#' @param nat natural-scale estimate
#' @return `c(lower, upper)`
#' @noRd
.boundedTransformBounds <- function(tr, nat) {
  if (tr$type %in% c("log1p", "log", "nlog") && is.finite(nat)) {
    return(c(min(tr$lower, nat), max(tr$upper, nat)))
  }
  c(tr$lower, tr$upper)
}

#' Build the transform expression for a parameter
#'
#' Returns a language object for the back-transform line to prepend to the
#' model block, e.g. \code{td1 <- expit(rxBoundedTr.td1, 0, 1)}.
#'
#' @param tr transform specification (named list from .getBoundedParams)
#' @return language object
#' @noRd
#' @author Hajar Besbassi
.buildTransformExpr <- function(tr) {
  switch(
    tr$type,
    "logit" = str2lang(paste0(tr$name, " <- expit(", tr$internalName, ", ", tr$lower, ", ", tr$upper, ")")),
    "lower_exp" = str2lang(paste0(tr$name, " <- ", tr$lower, " + exp(", tr$internalName, ")")),
    "upper_exp" = str2lang(paste0(tr$name, " <- ", tr$upper, " - exp(", tr$internalName, ")"))
  )
}

#' Rewrite the model UI with bounded-parameter transforms injected
#'
#' For each bounded parameter, renames it to \code{rxBoundedTr.<name>}
#' in iniDf, drops its bounds, and prepends a back-transform line to the
#' model block. Attaches the transform list and original UI state to the
#' returned ui so the post-estimation hook can restore natural-scale
#' values and parameter names.
#'
#' @param ui rxode2 ui object
#' @param transforms list of transform specifications
#' @return rewritten rxode2 ui with \code{boundedTransforms}
#' @noRd
#' @author Hajar Besbassi
.rewriteModelWithTransforms <- function(ui, transforms) {
  # Save original UI for post-estimation hook
  # Store in a new environment attached to the new UI so the post-estimation
  # hook can restore original parameter names and apply Jacobian corrections.
  .origEnv <- new.env(parent = emptyenv())
  .origEnv$iniDf <- ui$iniDf
  .origEnv$lstExpr <- ui$lstExpr
  .origEnv$muRefCurEval <- ui$muRefCurEval
  .origEnv$transforms <- transforms

  # Build new ini block: rename params, change bounds, set backTransform
  .iniDf <- ui$iniDf
  .env <- nlmixr2global$nlmixrEvalEnv$envir
  if (is.null(.env)) {
    .env <- globalenv()
  } # fallback
  for (.tr in transforms) {
    .w <- which(.iniDf$name == .tr$name)
    if (length(.w) == 1L) {
      .iniDf$name[.w] <- .tr$internalName
      .iniDf$lower[.w] <- -Inf
      .iniDf$upper[.w] <- Inf
      .iniDf$est[.w] <- .tr$initTrans
    }
  }

  # Build new model block: inject transform lines at the top
  # The transform line creates the original param name as a derived variable:
  #   td1 <- expit(rxBoundedTr.td1, 0, 1)
  # So existing model lines (e.g., f(depot) = td1) still reference td1 correctly.
  # We do NOT rename td1 in existing expressions - only in iniDf.
  .transformExprs <- lapply(transforms, .buildTransformExpr)

  .lstExpr <- ui$lstExpr

  # Prepend transform lines
  .newLstExpr <- c(.transformExprs, .lstExpr)

  # Reconstruct the model
  .modelStr <- paste0("model({", paste(vapply(.newLstExpr, .muDeparse, character(1)), collapse = "\n"), "})")
  .model <- str2lang(.modelStr)

  .ini <- as.expression(lotri::as.lotri(.iniDf))
  .ini[[1]] <- quote(`ini`)

  .mod <- .getUiFunFromIniAndModel(ui, .ini, .model)
  .iovEtaNames <- .getSyntheticIovEtaNames(ui)
  .newUi <- withCallingHandlers(
    .mod(),
    warning = function(w) {
      .msg <- conditionMessage(w)
      if (.isSyntheticIovMuWarning(.msg, .iovEtaNames)) {
        invokeRestart("muffleWarning")
      }
    }
  )

  # Store transform info and original model for post-estimation hook
  # keep the transforms an earlier hook added (mu5)
  .newUi$boundedTransforms <- c(ui$boundedTransforms, transforms)
  .newUi
}

#' Check if an estimation method is unbounded
#'
#' Uses the \code{"unbounded"} attribute on the \code{nlmixr2Est.<method>}
#' S3 method. This allows external packages (babelmixr2, etc.) to register
#' their own methods as bounded/unbounded without modifying this file.
#'
#' The attribute can be:
#' \itemize{
#'   \item \code{TRUE} - always unbounded
#'   \item \code{FALSE} - handles bounds natively
#'   \item \code{function(control)} returning logical - conditional
#'     (e.g., optim method-dependent, FOCEI outer optimizer-dependent)
#' }
#'
#' If \code{control$boundedTransform} is \code{FALSE}, returns \code{FALSE}
#' so the preprocessing hook is skipped entirely.
#'
#' @param est estimation routine name
#' @param control control object (may contain \code{boundedTransform} flag)
#' @return boolean
#' @noRd
#' @author Hajar Besbassi
.isUnboundedMethod <- function(est, control = NULL) {
  # Allow user to disable bounded-parameter transforms via control option
  if (!is.null(control) && isFALSE(control$boundedTransform)) {
    return(FALSE)
  }
  .v <- as.character(utils::methods("nlmixr2Est"))
  .method <- paste0("nlmixr2Est.", est)
  if (.method %in% .v) {
    .unbounded <- attr(utils::getS3method("nlmixr2Est", est), "unbounded")
    if (is.null(.unbounded)) {
      return(FALSE)
    }
    if (is.function(.unbounded)) {
      return(isTRUE(.unbounded(control)))
    }
    return(isTRUE(.unbounded))
  }
  FALSE
}

#' Pre-processing hook: inject bounded-parameter back-transforms
#'
#' Registered via \code{preProcessHooksAdd()}. Runs before estimation and,
#' for unbounded methods with bounded parameters, returns a rewritten ui
#' with internal unbounded parameters and prepended back-transform lines.
#' Returns \code{NULL} (no-op) for bounded-native methods or models with
#' no bounded parameters.
#'
#' @param ui rxode2 ui object
#' @param est estimation routine name
#' @param data dataset (unused, required by hook signature)
#' @param control control object
#' @return named list with \code{ui} element, or \code{NULL}
#' @noRd
#' @author Hajar Besbassi
.preProcessBoundedTransform <- function(ui, est, data, control) {
  nlmixr2global$preProcessBoundedTransform <- FALSE
  nlmixr2global$postEstimationBoundedTransform <- FALSE
  nlmixr2global$transformMu <- FALSE

  .warnMixBounds(ui, est, control)
  if (!.isUnboundedMethod(est, control)) {
    return(NULL)
  }

  .transforms <- .getBoundedParams(ui, est, control, data)
  if (length(.transforms) == 0L) {
    return(NULL)
  }

  nlmixr2global$preProcessBoundedTransform <- TRUE

  .newUi <- .rewriteModelWithTransforms(ui, .transforms)
  .warnOnLostBoundedMuRef(ui, .newUi, .transforms, est, control)

  list(ui = .newUi)
}

# -----------------------------------------------------------------------
# Back-transform helpers
# -----------------------------------------------------------------------

#' Back-transform parameter history (parHist) from internal to natural scale
#'
#' @param parHist data.frame with one row per iteration, columns for parameters.
#'   Transformed columns use the internal name (e.g., \code{rxBoundedTr.td1}).
#' @param transforms list of transform specifications
#' @return modified data.frame with back-transformed values and original names;
#'   gradient and scaled rows stay internal
#' @author Hajar Besbassi
#' @noRd
.backTransformParHist <- function(parHist, transforms) {
  if (is.null(parHist) || length(transforms) == 0) {
    return(parHist)
  }
  # the internal values sit in the Unscaled rows (Scaled when none were kept);
  # Back-Transformed rows take the same iteration's value, since the C++ print
  # back-transform covers only some bound types
  .rows <- rep(TRUE, nrow(parHist))
  .back <- integer(0)
  .src <- integer(0)
  if ("type" %in% names(parHist)) {
    .type <- as.character(parHist$type)
    .rows <- .type == if (any(.type == "Unscaled")) "Unscaled" else "Scaled"
    .back <- which(.type == "Back-Transformed")
    .src <- match(parHist$iter[.back], parHist$iter[.rows])
    .back <- .back[!is.na(.src)]
    .src <- which(.rows)[.src[!is.na(.src)]]
  }
  for (.tr in transforms) {
    .col <- .tr$internalName
    if (!.col %in% names(parHist)) {
      next
    }
    .nat <- .boundedTransformBack(.tr, parHist[[.col]])
    parHist[[.col]][.back] <- .nat[.src]
    parHist[[.col]][.rows] <- .nat[.rows]
    # Rename the column to the original parameter name
    names(parHist)[names(parHist) == .col] <- .tr$name
  }
  parHist
}
#' Apply the model's own back-transform to the Back-Transformed parHist rows
#'
#' Once the bounds are restored, a bounded theta's `exp()`/`expit()`/`probitInv()`
#' back-transform (as in `$parFixed`) applies to its Back-Transformed rows too.
#' @param parHist data.frame from `.backTransformParHist()`
#' @param transforms list of transform specifications
#' @param ui the restored ui
#' @param xform `.iterPrintXParFromUi(ui)`
#' @return modified data.frame
#' @noRd
.backTransformParHistModel <- function(parHist, transforms, ui, xform) {
  if (!("type" %in% names(parHist))) {
    return(parHist)
  }
  .back <- as.character(parHist$type) == "Back-Transformed"
  if (!any(.back)) {
    return(parHist)
  }
  .iniDf <- ui$iniDf
  for (.tr in transforms) {
    .n <- .iniDf$ntheta[match(.tr$name, .iniDf$name)]
    if (is.na(.n) || !(.tr$name %in% names(parHist))) {
      next
    }
    .v <- parHist[[.tr$name]][.back]
    if (.n %in% xform$logNthetas) {
      .v <- exp(.v)
    } else if (.n %in% xform$logitNthetas) {
      .w <- match(.n, xform$logitNthetas)
      .v <- rxode2::expit(.v, xform$logitNthetasLow[.w], xform$logitNthetasHi[.w])
    } else if (.n %in% xform$probitNthetas) {
      .w <- match(.n, xform$probitNthetas)
      .v <- rxode2::probitInv(.v, xform$probitNthetasLow[.w], xform$probitNthetasHi[.w])
    } else {
      next
    }
    parHist[[.tr$name]][.back] <- .v
  }
  parHist
}

#' Post estimation back transform the thetaDf (and a positional fullTheta)
#'
#' @param env environment to back-transform
#' @return nothing, called for side-effects
#' @noRd
#' @author Hajar Besbassi & Matthew L. Fidler
.postEstimationBoundedTransformThetaDf <- function(env, transforms) {
  # --- Back-transform theta ---
  # env$theta is a data.frame with columns: lower, theta, upper, fixed
  .thetaDf <- env$theta
  if (!is.null(.thetaDf) && is.data.frame(.thetaDf)) {
    .thetaNames <- if (exists("thetaNames", envir = env)) env$thetaNames else rownames(.thetaDf)
    # foceiOuterFinal()'s fullTheta is unnamed, in theta order, on the internal
    # scale; .nlmixr2FitUpdateParams() writes it into the restored ui by position
    .fullTheta <- if (exists("fullTheta", envir = env, inherits = FALSE)) env$fullTheta else NULL
    .byPos <- is.numeric(.fullTheta) && is.null(names(.fullTheta))
    for (.tr in transforms) {
      .w <- which(.thetaNames == .tr$internalName)
      if (length(.w) != 1L) {
        next
      }
      .val <- .thetaDf$theta[.w]
      # Back-transform the estimate
      .thetaDf$theta[.w] <- .boundedTransformBack(.tr, .val)
      if (.byPos && .w <= length(.fullTheta)) {
        .fullTheta[.w] <- .thetaDf$theta[.w]
      }
      # Restore original bounds
      .b <- .boundedTransformBounds(.tr, .thetaDf$theta[.w])
      .thetaDf$lower[.w] <- .b[1]
      .thetaDf$upper[.w] <- .b[2]
      # Restore original parameter name
      .thetaNames[.w] <- .tr$name
    }
    rownames(.thetaDf) <- .thetaNames
    env$theta <- .thetaDf
    env$thetaNames <- .thetaNames
    if (.byPos) {
      env$fullTheta <- .fullTheta
    }
  }
}
#' Bounded-transform Jacobian derivative at a natural-scale value
#'
#' @param tr transform specification (named list from .getBoundedParams)
#' @param natVal natural-scale (back-transformed) estimate
#' @return the derivative d(natural)/d(internal), or 1 when `natVal` is not finite
#' @noRd
#' @author Matthew L. Fidler
.boundedTransformDeriv <- function(tr, natVal) {
  # For logit: d(expit)/d(logit) = (natVal - lo) * (hi - natVal) / (hi - lo)
  # For lower_exp: d(lo + exp(x))/dx = natVal - lo
  # For upper_exp: d(hi - exp(x))/dx = -(hi - natVal) [negative sign preserved]
  if (is.null(natVal) || !is.finite(natVal)) {
    return(1.0)
  }
  switch(
    tr$type,
    "logit" = (natVal - tr$lower) * (tr$upper - natVal) / (tr$upper - tr$lower),
    "lower_exp" = natVal - tr$lower,
    "upper_exp" = -(tr$upper - natVal),
    "log1p" = 1 + natVal,
    "log" = natVal,
    # d(-exp(x))/dx = -exp(x)
    "nlog" = natVal,
    1.0
  )
}

#' Apply a full bounded-transform Jacobian to a named covariance matrix
#'
#' Builds a full diagonal Jacobian sized to `cov`: the back-transform derivative
#' (evaluated at the natural-scale estimate) for every column whose internal
#' (`rxBoundedTr.<name>`) name is present, and 1 for every other column
#' (untransformed structural thetas, Omega variances/covariances, and residual
#' error terms -- none of which are transformed).  Returns
#' \code{J \%*\% cov \%*\% t(J)} with the transformed columns renamed to their
#' original parameter names, so off-diagonal covariances with untransformed
#' parameters are corrected too.  A no-op when `cov` lacks dimnames (the focei
#' native cov, which is corrected positionally instead).
#'
#' @param cov covariance matrix
#' @param transforms list of transform specifications
#' @param natVals natural-scale estimates keyed by original parameter name
#' @return the Jacobian-corrected, renamed covariance matrix
#' @noRd
#' @author Matthew L. Fidler
.boundedTransformCovJacobian <- function(cov, transforms, natVals) {
  if (is.null(cov) || !is.matrix(cov)) {
    return(cov)
  }
  .rn <- rownames(cov)
  if (is.null(.rn)) {
    return(cov)
  }
  .jdiag <- rep(1.0, nrow(cov))
  for (.tr in transforms) {
    .w <- which(.rn == .tr$internalName)
    if (length(.w) != 1L) {
      next
    }
    .jdiag[.w] <- .boundedTransformDeriv(.tr, natVals[[.tr$name]])
    .rn[.w] <- .tr$name
  }
  .covJacobian(cov, diag(.jdiag, nrow = length(.jdiag)), .rn)
}

#' Back transform cov matrix with Jacobian
#'
#' @param env environment for back-transform
#' @return nothing, called for side-effects
#' @noRd
#' @author Matthew L. Fidler
.postEstimationBoundedTransformJacobian <- function(env, transforms) {
  # --- Jacobian correction on covariance matrix ---
  if (!(exists("cov", envir = env) && !is.null(env$cov) && is.matrix(env$cov))) {
    return(invisible())
  }
  .thetaDf <- env$theta
  # theta was already back-transformed and renamed, so these are natural-scale
  # estimates keyed by the original parameter name.
  .natVals <- stats::setNames(.thetaDf$theta, env$thetaNames)
  .rn <- rownames(env$cov)
  # Preferred path: the cov carries its own dimnames (saem's structural-theta and
  # full theta+Omega covariances).  Apply the full Jacobian by name -- robust to
  # the residual/Omega rows the positional skipCov map does not line up with, and
  # it renames the internal rxBoundedTr.* dimnames back to the original names.
  if (
    !is.null(.rn) &&
      any(vapply(transforms, function(.tr) .tr$internalName %in% .rn, logical(1)))
  ) {
    env$cov <- .boundedTransformCovJacobian(env$cov, transforms, .natVals)
    return(invisible())
  }
  # Positional fallback: the focei native cov has no dimnames, but skipCov lines
  # up its rows with the theta vector (fixed params are excluded via skipCov).
  .jdiag <- rep(1.0, nrow(.thetaDf))
  for (.tr in transforms) {
    .w <- which(env$thetaNames == .tr$name)
    if (length(.w) != 1L) {
      next
    }
    .jdiag[.w] <- .boundedTransformDeriv(.tr, .thetaDf$theta[.w])
  }
  # Apply Jacobian: Cov_natural = J * Cov_internal * J'
  .nCov <- nrow(env$cov)
  .nTheta <- length(.jdiag)
  if (.nCov <= .nTheta && exists("skipCov", envir = env)) {
    .skipCov <- env$skipCov
    .jCov <- numeric(0)
    for (k in seq_along(.jdiag)) {
      if (k <= length(.skipCov) && !.skipCov[k]) {
        .jCov <- c(.jCov, .jdiag[k])
      }
    }
    if (length(.jCov) == .nCov) {
      env$cov <- .covJacobian(env$cov, diag(.jCov, nrow = length(.jCov)), NULL)
    }
  }
  invisible()
}
#' Post-Estimation transform the UI back to the original
#'
#' @param env environment to back-transform
#' @return nothing, called for side effects
#' @noRd
#' @author Matthew L. Fidler
.postEstimationBoundedTransformUi <- function(env, transforms, ui) {
  # Remove transformation lines in the ui (and also the transformed injection)
  .trLhs <- lapply(seq_along(transforms), function(i) {
    str2lang(transforms[[i]]$name)
  })
  # saem's temporary etas (.saemAddPseudoEtas) also add a helper line and an eta
  .pseudo <- vapply(transforms, function(tr) isTRUE(tr$pseudoEta), logical(1))
  .pseudoNames <- vapply(transforms[.pseudo], function(tr) tr$name, character(1))
  .trLhs <- c(.trLhs, lapply(paste0("rx.l.", .pseudoNames), str2lang))

  .keep <- which(vapply(
    ui$lstExpr,
    function(expr) {
      if (is.call(expr) && length(expr) >= 3 && identical(expr[[1]], quote(`<-`))) {
        .lhs <- expr[[2]]
        if (
          any(vapply(
            seq_along(.trLhs),
            function(i) {
              identical(.lhs, .trLhs[[i]])
            },
            logical(1),
            USE.NAMES = FALSE
          ))
        ) {
          return(FALSE) # Remove this expression
        }
      }
      TRUE
    },
    logical(1),
    USE.NAMES = FALSE
  ))
  .lstExpr <- lapply(.keep, function(i) {
    ui$lstExpr[[i]]
  })

  # lines a transform rewrote (mu5, log typical values) go back, newest first:
  # one line can hold both rewrites
  for (.tr in rev(transforms)) {
    if (is.null(.tr$lineNew)) {
      next
    }
    for (.j in seq_along(.tr$lineNew)) {
      .lstExpr <- .muLinesRestore(.lstExpr, .tr$lineNew[[.j]], .tr$lineOrig[[.j]])
    }
  }
  .model <- rxode2::as.model(.lstExpr)

  # now restore the iniDf
  .iniDf <- ui$iniDf
  for (.tr in transforms) {
    .w <- which(.iniDf$name == .tr$internalName)
    if (length(.w) != 1L) {
      next
    }
    .val <- .iniDf$est[.w]
    # Back-transform the estimate
    .iniDf$est[.w] <- .boundedTransformBack(.tr, .val)
    # Restore original bounds
    .b <- .boundedTransformBounds(.tr, .iniDf$est[.w])
    .iniDf$lower[.w] <- .b[1]
    .iniDf$upper[.w] <- .b[2]
    # Restore original parameter name
    .iniDf$name[.w] <- .tr$name
  }
  if (length(.pseudoNames) > 0L) {
    .iniDf <- .iniDf[!(.iniDf$name %in% paste0("rx.eta.", .pseudoNames)), , drop = FALSE]
    .e <- !is.na(.iniDf$neta1)
    if (any(.e)) {
      .lev <- sort(unique(c(.iniDf$neta1[.e], .iniDf$neta2[.e])))
      .iniDf$neta1[.e] <- match(.iniDf$neta1[.e], .lev)
      .iniDf$neta2[.e] <- match(.iniDf$neta2[.e], .lev)
    }
  }

  .ini <- as.expression(lotri::as.lotri(.iniDf))
  .ini[[1]] <- quote(`ini`)
  if (exists("boundedTransforms", envir = ui$meta, inherits = FALSE)) {
    rm("boundedTransforms", envir = ui$meta)
  }
  .newUi <- .getUiFunFromIniAndModel(ui, .ini, .model)
  .newUi <- .newUi()
  assign("ui", .newUi, envir = env)
  if (nlmixr2global$transformMu) {
    warning("to keep mu-referencing remove bounds or use control=list(boundedTransform=FALSE)", call. = FALSE)
  }
}

#' Post-estimation hook: back-transform bounded parameters
#'
#' Registered via \code{preFinalParTableHooksAdd()}. Runs after estimation
#' but before the final parameter table is built (called from C++
#' \code{foceiFinalizeTables} via \code{.preFinalParTableHooksRun}).
#'
#' Modifies \code{env$theta}, \code{env$thetaNames}, an unnamed
#' \code{env$fullTheta}, and \code{env$cov} to
#' restore natural-scale parameter values, original parameter names, and
#' Jacobian-corrected covariance matrix. Also restores the original ui on
#' the fit object so downstream consumers see the user's model.
#'
#' @param env fit environment containing \code{ui}, \code{theta},
#'   \code{thetaNames}, \code{cov}
#' @return invisible \code{NULL}; called for its side effects on \code{env}
#' @noRd
#' @author Hajar Besbassi & Matt Fidler
.postEstimationBoundedTransform <- function(env) {
  on.exit(
    {
      nlmixr2global$transformMu <- FALSE
    },
    add = TRUE
  )
  .ui <- env$ui
  if (is.null(.ui)) {
    return(invisible(NULL))
  }

  .transforms <- .ui$boundedTransforms
  if (is.null(.transforms) || length(.transforms) == 0) {
    return(invisible(NULL))
  }

  nlmixr2global$postEstimationBoundedTransform <- TRUE
  .likPenaltyThetaTrClear()

  .postEstimationBoundedTransformThetaDf(env, .transforms)

  .postEstimationBoundedTransformJacobian(env, .transforms)

  # saem stashes the full theta+residual+Omega covariance in `.saemFullCov` and
  # installs it as `$cov` AFTER the fit is built (.saemInstallFullCov), by which
  # point the transforms have been stripped from the ui.  It carries the internal
  # (rxBoundedTr.*) names and an internal-scale structural-theta block, so
  # correct + rename it here (Omega/residual rows are untransformed -> Jacobian 1)
  # while the transforms are still available.
  if (exists(".saemFullCov", envir = env, inherits = FALSE)) {
    .full <- get(".saemFullCov", envir = env)
    if (is.matrix(.full)) {
      .natVals <- stats::setNames(env$theta$theta, env$thetaNames)
      assign(".saemFullCov", .boundedTransformCovJacobian(.full, .transforms, .natVals), envir = env)
    }
  }

  if (exists("parHistData", envir = env) && !is.null(env$parHistData)) {
    env$parHistData <- .backTransformParHist(env$parHistData, .transforms)
  }

  .postEstimationBoundedTransformUi(env, .transforms, .ui)
  # the tables solve the models with the natural-scale thetas
  .mu2FitModelsReset(env)
  .mu2FitDataReset(env)

  .newUi <- env$ui
  .xform <- .iterPrintXParFromUi(.newUi)
  # the parameter table's back-transform reads xform, not the *F fields
  if (exists("xform", envir = env, inherits = FALSE)) {
    env$xform <- .xform
  }
  if (exists("parHistData", envir = env) && !is.null(env$parHistData)) {
    env$parHistData <- .backTransformParHistModel(env$parHistData, .transforms, .newUi, .xform)
  }
  env$logThetasF <- .xform$logNthetas
  env$logitThetasF <- .xform$logitNthetas
  env$logitThetasLowF <- .xform$logitNthetasLow
  env$logitThetasHiF <- .xform$logitNthetasHi
  env$probitThetasF <- .xform$probitNthetas
  env$probitThetasLowF <- .xform$probitNthetasLow
  env$probitThetasHiF <- .xform$probitNthetasHi

  invisible(NULL)
}
#' Add internal ability to see if the bounded transform hooks ran (for testing purposes, so it isn't exported)
#'
#' @return a named list with two logical elements: \code{pre} is \code{TRUE} if the
#'   pre-processing hook ran and injected transforms, and \code{post} is \code{TRUE} if the
#'   post-estimation hook ran and applied back-transforms. Both are \code{FALSE} if the hooks
#'   were not triggered (e.g., because the method is bounded-native or there are no bounded
#'   parameters).
#' @keywords internal
#' @noRd
#' @author Matthew L. Fidler
.testBoundedTransform <- function() {
  c(pre = nlmixr2global$preProcessBoundedTransform, post = nlmixr2global$postEstimationBoundedTransform)
}

# -----------------------------------------------------------------------
# Register hooks
# -----------------------------------------------------------------------
preProcessHooksAdd(".preProcessBoundedTransform", .preProcessBoundedTransform)
preFinalParTableHooksAdd(".postEstimationBoundedTransform", .postEstimationBoundedTransform)
