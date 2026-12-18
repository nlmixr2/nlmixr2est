#' Is the estimation method a "mu method"?
#'
#'
#' @param est estimation routine
#' @param control control object.
#' @return boolean
#' @noRd
#' @author Matthew L. Fidler
.isMuMethod <- function(est, control = NULL) {
  .v <- as.character(utils::methods("nlmixr2Est"))
  .method <- paste0("nlmixr2Est.", est)
  if (.method %in% .v) {
    .mu <- attr(utils::getS3method("nlmixr2Est", est), "mu")
    if (is.null(.mu)) {
      return(FALSE)
    }
    if (is.function(.mu)) {
      return(isTRUE(.mu(control)))
    }
    return(isTRUE(.mu))
  }
  FALSE
}

mu2env <- new.env(parent = baseenv())
mu2env$pow <- function(x, y) {
  (x)^(y)
}
mu2env$erf <- rxode2::erf
#mu2env$erfinv <- rxode2::erfinv
mu2env$R_pow <- mu2env$pow
mu2env$R_pow_di <- mu2env$pow
mu2env$Rx_pow_di <- mu2env$pow
mu2env$Rx_pow <- mu2env$pow
mu2env$logit <- rxode2::logit
mu2env$expit <- rxode2::expit

#' UI modify covariates with reps
#'
#' @param expr expression to change
#' @param old old expression to change
#' @param new new expression to change
#' @return new expression with replacement
#' @author Matthew L. Fidler
#' @noRd
.uiModifyForCovsRep <- function(expr, old, new) {
  if (identical(expr, old)) {
    return(new)
  }
  if (is.call(expr)) {
    as.call(c(expr[[1]], lapply(expr[-1], .uiModifyForCovsRep, old = old, new = new)))
  } else {
    expr
  }
}

.muRefTrans <- new.env(parent = emptyenv())
.muRefTrans$cur <- vector("list", 0L)

#' Get mu3 covariate
#'
#' Evaluates an expression within the symengine/data context to build a
#' new data column for traditional mu referencing.
#'
#' @param data The data frame that will contain the new column.
#' @param .datEnv Environment holding the symengine used to evaluate
#'   expressions in the context of the data and model.
#' @param .tmp A string expression to evaluate.
#' @return The evaluated result of the expression
#' @noRd
#' @keywords internal
#' @author Matthew L. Fidler
.uiGetMu3 <- function(data, .datEnv, .tmp) {
  .tmp <- eval(str2lang(paste0("rxode2::rxToSE(", .tmp, ", NULL)")))
  .tmp <- str2lang(paste0("with(.datEnv$symengine, ", .tmp, ")"))
  .tmp <- eval(.tmp)
  .tmp <- as.character(.tmp)
  .tmp <- str2lang(paste0("rxode2::rxFromSE(", .tmp, ")"))
  .tmp <- eval(.tmp)
  .tmp <- str2lang(paste0("with(.datEnv, with(data,", .tmp, "))"))
  eval(.tmp)
}

#' Process and transform a call to change string assigment to integer
#' assigments according to `rxode2`'s rules
#'
#' Recursively walks call `x`, replacing `==`/`!=` comparisons against
#' names in `strAssign` with their numeric index. Used to transform mu4
#' covariates to mu covariates.
#'
#' @param x A call object to be processed.
#' @param strAssign A named list of string assignments used for transformation.
#' @return A transformed call object with parts replaced by numeric indices.
#' @noRd
.uiGetMu4f <- function(x, strAssign) {
  if (is.call(x)) {
    if (
      identical(x[[1]], quote(`==`)) ||
        identical(x[[1]], quote(`!=`))
    ) {
      .d1 <- deparse1(x[[2]])
      .w <- which(.d1 == names(strAssign))
      if (length(.w) == 1L) {
        .d2 <- x[[3]]
        .w <- which(.d2 == strAssign[[.d1]])
        if (length(.w) == 1) {
          x[[3]] <- as.numeric(.w)
          return(x)
        }
      } else {
        .d2 <- deparse1(x[[3]])
        .w <- which(.d2 == names(strAssign))
        if (length(.w) == 1L) {
          .d1 <- x[[2]]
          .w <- which(.d1 == strAssign[[.d2]])
          if (length(.w) == 1L) {
            x[[2]] <- as.numeric(.w)
            return(x)
          }
        }
      }
    }
    return(as.call(c(x[[1]], lapply(x[-1], .uiGetMu4f, strAssign = strAssign))))
  }
  x
}

#' Process mu4 expressions with symengine and string replacement
#'
#' @param data The data to be processed; may gain a new column for a
#'   traditional mu-expression in `nlmixr2`
#' @param .datEnv Environment containing the symengine (rxode2 model
#'   translated for symengine) and the ui
#' @param .tmp A temporary expression to be evaluated within the
#'   SymEngine context.
#' @return The result of evaluating the processed expression within
#'   the data environment.
#' @noRd
#' @keywords internal
#' @author Matthew L. Fidler
.uiGetMu4 <- function(data, .datEnv, .tmp) {
  .sa <- rxode2::rxModelVars(.datEnv$ui)$strAssign
  .lang <- str2lang(.tmp)
  .lang <- .uiGetMu4f(.lang, .sa)
  .tmp <- deparse1(.lang)
  .tmp <- eval(str2lang(paste0("rxode2::rxToSE(", .tmp, ", NULL)")))
  .tmp <- str2lang(paste0("with(.datEnv$symengine, ", .tmp, ")"))
  .tmp <- eval(.tmp)
  .tmp <- as.character(.tmp)
  .tmp <- str2lang(paste0("rxode2::rxFromSE(", .tmp, ")"))
  .tmp <- eval(.tmp)
  .tmp <- str2lang(paste0("with(.datEnv, with(data,", .tmp, "))"))
  eval(.tmp)
}
#' Evaluate a mu2/mu3/mu4 covariate expression in the data
#'
#' Tries the expression directly in the data (mu2), then through the model's
#' symengine (mu3, model variables), then with string assignments replaced by
#' their index (mu4).  The symengine is loaded on first need and kept in
#' `.datEnv`.
#'
#' @param .datEnv environment from `.mu2CovEnv()`
#' @param cov covariate expression (character)
#' @return `list(value=, type=)` with `type` one of `"mu2"`, `"mu3"`, `"mu4"`,
#'   or `NULL` when it cannot be evaluated
#' @noRd
.mu2CovValue <- function(.datEnv, cov) {
  .datEnv$cov <- cov
  .tmp <- try(with(.datEnv, with(data, eval(str2lang(cov)))), silent = TRUE)
  if (!inherits(.tmp, "try-error")) {
    return(list(value = .tmp, type = "mu2"))
  }
  if (is.null(.datEnv$symengine)) {
    .minfo(paste0("loading model to look for ", .datEnv$mu3, "/", .datEnv$mu4, " references"))
    .datEnv$symengine <- .datEnv$ui$loadPruneSaem
    .minfo("done")
  }
  .tmp <- try(.uiGetMu3(.datEnv$data, .datEnv, cov), silent = TRUE)
  if (!inherits(.tmp, "try-error")) {
    return(list(value = .tmp, type = "mu3"))
  }
  .tmp <- try(.uiGetMu4(.datEnv$data, .datEnv, cov), silent = TRUE)
  if (!inherits(.tmp, "try-error")) {
    return(list(value = .tmp, type = "mu4"))
  }
  NULL
}

#' Environment for evaluating mu2/mu3/mu4 covariates
#'
#' @param ui rxode2 ui
#' @param data input dataset
#' @return environment holding the data, model, ui and (lazily) symengine
#' @noRd
.mu2CovEnv <- function(ui, data) {
  .datEnv <- new.env(parent = mu2env)
  .datEnv$data <- data
  .datEnv$model <- rxode2::as.model(ui)
  .datEnv$ui <- ui
  .datEnv$symengine <- NULL
  if (use.utf()) {
    .datEnv$mu2 <- "\u03BC\u2082"
    .datEnv$mu3 <- "\u03BC\u2083"
    .datEnv$mu4 <- "\u03BC\u2084"
  } else {
    .datEnv$mu2 <- "mu2"
    .datEnv$mu3 <- "mu3"
    .datEnv$mu4 <- "mu4"
  }
  .datEnv
}

#' This function handles mu2 covariates
#'
#' In general the dataset is modified with nlmixrMuDerCov# and the mu2
#' expressions are changed to traditional mu-expressions
#'
#' @param data input dataset
#' @param ui input ui
#' @param offset number of `nlmixrMuDerCov#` columns already in `data`
#' @param note when `FALSE`, no mu2/mu3/mu4 fit note (the caller writes its own)
#' @param record when `FALSE`, the rewrite is not registered for the restore
#' @return a list with list(ui=mu referenced ui, data=mu referenced dataset)
#' @author Matthew L. Fidler
#' @noRd
.uiModifyForCovs <- function(ui, data, offset = 0L, note = TRUE, record = TRUE) {
  .datEnv <- .mu2CovEnv(ui, data)
  .df <- ui$mu2RefCovariateReplaceDataFrame
  lapply(seq_along(.df$covariate), function(i0) {
    i <- i0 + offset
    .datEnv$i <- i
    .r <- .mu2CovValue(.datEnv, .df$covariate[i0])
    if (is.null(.r)) {
      .txt <- paste0(
        "not ",
        .datEnv$mu2,
        ", ",
        .datEnv$mu3,
        " or ",
        .datEnv$mu4,
        " item: ",
        .df$covariate[i0]
      )
      .minfo(.txt)
      warning(.txt, call. = FALSE)
      return(invisible())
    }
    if (note) {
      .txt <- paste0(.datEnv[[.r$type]], " item: ", .df$covariate[i0])
      .minfo(.txt)
      # Will put into the fit information
      warning(.txt, call. = FALSE)
    }
    .datEnv$data[[paste0("nlmixrMuDerCov", i)]] <- .r$value
    .new <- str2lang(paste0("nlmixrMuDerCov", i, "*", .df$covariateParameter[i0]))
    .old <- str2lang(.df$modelExpression[i0])
    .datEnv$model <- .uiModifyForCovsRep(.datEnv$model, .old, .new)
    if (record) {
      .muRefTrans$cur[[length(.muRefTrans$cur) + 1L]] <- list(old = .old, new = .new)
    }
    invisible()
  })
  ui2 <- ui
  rxode2::model(ui2) <- .datEnv$model
  ui2 <- rxode2::rxUiDecompress(ui2)
  list(ui = ui2, data = .datEnv$data)
}
#' This is an internal function for modifying the UI to apply mu2 referencing
#'
#' mu2 referencing is algebraic mu-referencing by converting to the
#' transformation to a single value in the original dataset, and
#' moving that around
#'
#' @param ui the ui for the model
#'
#' @param est the estimation method
#'
#' @param data the data provided
#'
#' @param control the control object
#'
#' @return Either the original model({}) block (if changed) or NULL if
#'   not changed
#'
#' @export
#'
#' @author Matthew L. Fidler
#' @keywords internal
.uiApplyMu2 <- function(env) {
  if (
    isTRUE(env$control$muRefCovAlg) &&
      length(env$ui$mu2RefCovariateReplaceDataFrame$covariate) > 0L
  ) {
    .lst <- .uiModifyForCovs(env$ui, env$data)
    .model <- rxode2::as.model(env$ui)
    env$ui <- .lst$ui
    env$data <- .lst$data
    return(.model)
  }
  NULL
}

#' @rdname dot-uiApplyMu2
#' @export
.uiApplyMu2hook <- function(ui, est, data, control) {
  .muRefTrans$cur <- vector("list", 0L)
  if (!.isMuMethod(est, control)) {
    return(NULL)
  }
  # Common time-varying / non-time-varying mu-ref covariate split for every
  # mu-referenced method (saem, mu-focei family, vae): non-time-varying
  # covariates are absorbed into the phi term, time-varying ones stay as beta
  # regressors.  Only the split is shared -- the model expansion still differs
  # (saem drops lone etas into phi, mu-focei/vae keep them).  Removed in
  # .uiFinalizeMu2hook / each method's on.exit.
  .tv <- tryCatch(.nlmixrTimeVaryingCovariates(data, ui, control$rxControl), error = function(e) character(0))
  .nlmixrSetMuRefTimeVarying(ui, .tv)
  if (length(ui$mu2RefCovariateReplaceDataFrame$covariate) > 0L) {
    .uiModifyForCovs(ui, data)
  } else {
    NULL
  }
}


#' This is an internal function for replacing the ui with original
#' model and dropping artificial data in output
#'
#' @param ret The object that would be returned, without modification
#' @return modified fit updated to show the original model and without
#'   the internal transformations
#' @export
#' @author Matthew L. Fidler
#' @keywords internal
.uiFinalizeMu2 <- function(ret, model) {
  if (!is.null(model)) {
    return(.uiFinalizeMu2hook(ret))
  }
  # Reset symengine environments
  .saemModelEnv$symengine <- NULL
  .saemModelEnv$predSymengine <- NULL
  ret
}
#' A ui with the user's covariate expressions in place of `nlmixrMuDerCov#`
#'
#' @param ui ui estimated with the mu-referenced covariate rewrite
#' @return ui of the user's model
#' @noRd
#' @author Matthew L. Fidler
.uiMu2Restore <- function(ui) {
  .model <- rxode2::as.model(ui)
  # newest first: a mu6/mu7 line rewrite holds earlier mu2 columns
  for (.cur in rev(.muRefTrans$cur)) {
    .model <- if (is.null(.cur$lineNew)) {
      .uiModifyForCovsRep(.model, .cur$new, .cur$old)
    } else {
      .muLineRestore(.model, .cur$lineNew, .cur$lineOld)
    }
  }
  .ui2 <- rxode2::rxUiDecompress(ui)
  if (exists("control", envir = .ui2)) {
    rm("control", envir = .ui2)
  }
  rxode2::model(.ui2) <- .model
  .ui2
}

#' Compiled models of a fit, from its ui, that the mu2 finalizer dropped
#'
#' @param env fit environment
#' @return nothing; builds the models `.uiFinalizeMu2hook()` listed in
#'   `env$mu2Models`
#' @noRd
#' @author Matthew L. Fidler
.mu2FitModels <- function(env) {
  .models <- get0("mu2Models", envir = env, inherits = FALSE)
  if (is.null(.models)) {
    return(invisible())
  }
  rm("mu2Models", envir = env)
  .ui <- rxode2::rxUiDecompress(env$ui)
  # a population-only fit (nlm family) has no eta sensitivities to build
  if ("foceiModel" %in% .models && any(!is.na(.ui$iniDf$neta1))) {
    assign("foceiModel", .ui$focei, envir = env)
  }
  if ("saemModel" %in% .models) {
    assign("saemModel", .ui$saemModelPred, envir = env)
  }
  invisible()
}

#' Drop the fit's compiled models so they are rebuilt from its current ui
#'
#' The tables solve them with the reported (natural-scale) thetas, so a ui
#' whose lines were put back needs its models rebuilt (`.mu2FitModels()`).
#'
#' @param env fit environment
#' @return nothing
#' @noRd
.mu2FitModelsReset <- function(env) {
  .models <- intersect(c("foceiModel", "saemModel"), ls(env, all.names = TRUE))
  rm(list = .models, envir = env)
  # a fit still holding `model` files it under one of these names later
  .model <- get0("model", envir = env, inherits = FALSE)
  .models <- c(
    .models,
    if (inherits(.model, "saemModelList")) "saemModel",
    if (inherits(.model, "foceiModelList")) "foceiModel"
  )
  if (length(.models) > 0L) {
    assign("mu2Models", unique(c(get0("mu2Models", envir = env, inherits = FALSE), .models)), envir = env)
  }
  invisible()
}

#' Rebuild the fit's estimation data when its ui reads a covariate it lacks
#'
#' The data kept from the fit carries the `nlmixrMuDerCov#` columns, not
#' necessarily the covariates the restored lines read.
#'
#' @param env fit environment
#' @return nothing
#' @noRd
.mu2FitDataReset <- function(env) {
  .ds <- get0("dataSav", envir = env, inherits = FALSE)
  .od <- get0("origData", envir = env, inherits = FALSE)
  if (!is.data.frame(.ds) || !is.data.frame(.od)) {
    return(invisible())
  }
  .ui <- rxode2::rxUiDecompress(env$ui)
  .cov <- setdiff(.ui$covariates, names(.ds))
  if (length(.cov) == 0L || !all(.cov %in% names(.od))) {
    return(invisible())
  }
  .e <- new.env(parent = emptyenv())
  .foceiPreProcessData(.od, .e, .ui, get0("control", envir = env, inherits = FALSE)$rxControl)
  assign("dataSav", .e$dataSav, envir = env)
  invisible()
}

.uiFinalizeMu2hook <- function(ret) {
  if (length(.muRefTrans$cur) > 0L) {
    if (is.null(ret$ui)) {
      return(ret)
    }
    assign("ui", .uiMu2Restore(ret$ui), envir = ret$env)
    # the compiled models read the nlmixrMuDerCov# columns; .mu2FitModels()
    # builds them from the user's model when they are needed
    .mu2FitModelsReset(ret$env)
    if (inherits(ret, "data.frame")) {
      .w <- which(grepl("nlmixrMuDerCov[0-9]+", names(ret)))
      if (length(.w) > 0L) {
        .cls <- class(ret)
        class(ret) <- "data.frame"
        ret <- ret[, -.w]
        class(ret) <- .cls
      }
    }
  }
  # remove the shared time-varying mu-ref split staged in .uiApplyMu2hook
  if (!is.null(ret$env) && !is.null(ret$env$ui)) {
    .nlmixrRmMuRefTimeVarying(ret$env$ui)
  }
  # Reset symengine environments
  .saemModelEnv$symengine <- NULL
  .saemModelEnv$predSymengine <- NULL
  ret
}


# -----------------------------------------------------------------------
# Register hooks
# -----------------------------------------------------------------------
preProcessHooksAdd(".uiApplyMu2", .uiApplyMu2hook)
postFinalObjectHooksAdd(".uiFinalizeMu2", .uiFinalizeMu2hook)
