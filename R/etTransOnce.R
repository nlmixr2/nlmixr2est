#' Library name of a compiled model, which identifies it to `rxode2::etTrans()`
#'
#' @param obj rxode2 model
#' @return string
#' @noRd
.nmLibName <- function(obj) {
  rxode2::rxModelVars(obj)$trans[["lib.name"]]
}

#' Translate data for a model once per fit
#'
#' An unchanged repeat (same data, model and options) returns the table already
#' made, with its warnings.  A solve of that model uses the table as it is, so
#' nothing is translated twice.  Only the last tables are kept, until the fit ends.
#' @param inData data to translate
#' @param obj model the table is for
#' @param ... other `rxode2::etTrans()` arguments
#' @return `rxEtTran` table
#' @noRd
.nmEtTransOnce <- function(inData, obj, ...) {
  .key <- list(lib = .nmLibName(obj), args = list(...))
  for (.i in seq_along(nlmixr2global$etTransMemo)) {
    .m <- nlmixr2global$etTransMemo[[.i]]
    if (identical(.m$key, .key) && identical(.m$inData, inData)) {
      # newest first
      nlmixr2global$etTransMemo <- c(list(.m), nlmixr2global$etTransMemo[-.i])
      lapply(.m$warn, warning, call. = FALSE)
      return(.m$et)
    }
  }
  .acc <- new.env(parent = emptyenv())
  .acc$warn <- character(0)
  .et <- withCallingHandlers(
    rxode2::etTrans(inData, obj, ...),
    warning = function(w) {
      .acc$warn <- c(.acc$warn, conditionMessage(w))
    }
  )
  if (is.null(nlmixr2global$etTransMemo)) {
    return(.et) # not in a fit, which would clear the memo
  }
  .new <- list(key = .key, inData = inData, et = .et, warn = .acc$warn)
  nlmixr2global$etTransMemo <- utils::head(c(list(.new), nlmixr2global$etTransMemo), 4L)
  .et
}

#' Translate data the way `rxode2::rxSolve()` would, for repeated solves of one model
#'
#' @param data data to solve
#' @param model model that is solved
#' @param rxControl solve options, whose translation options are used
#' @param ... other `rxode2::etTrans()` arguments
#' @return `rxEtTran` table, which a solve of `model` does not translate again
#' @noRd
.nmEtTransSolve <- function(data, model, rxControl, ...) {
  .opt <- c("addlKeepsCov", "addlDropSs", "ssAtDoseTime", "tieOrder", "resetCancelsPending", "checkModeledRateDur")
  .opt <- rxControl[intersect(.opt, names(rxControl))]
  do.call(
    .nmEtTransOnce,
    c(list(inData = data, obj = model, addCmt = any(tolower(names(data)) == "cmt")), .opt, list(...))
  )
}

#' Time-varying covariate columns of a translated table
#'
#' @param et `rxEtTran` table
#' @param obj model it was translated for, needed when it was made with `allTimeVar = TRUE`
#' @return character vector of column names (possibly empty)
#' @noRd
.nmEtTimeVarying <- function(et, obj = NULL) {
  if (!is.null(obj)) {
    # its own table: rxode2 drops the constant columns without translating
    et <- rxode2::etTrans(et, obj)
  }
  .nTv <- attr(class(et), ".rxode2.lst")$nTv
  # nTv == 0 means no time-varying covariates; otherwise they follow the first 6 columns
  if (!is.null(.nTv) && .nTv == 0L) {
    return(character(0))
  }
  names(et)[-seq_len(6)]
}
