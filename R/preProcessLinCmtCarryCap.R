#' Carry columns a `linCmt()` model's eta-gradient carry would get wrong
#'
#' Zero when the model cannot be past `cap` (no `linCmt()`, no covariate, or
#' too few etas to fill the columns), so only a model that may be past the
#' cap pays for the symbolic eligibility check.  Past the cap, the build
#' drops the pairs whose covariates are constant within every subject first
#' (their standard gradient is exact), then others or stops
#' (`.rxFoceiLinCmtCarryCapKeep()`); only a dropped pair the data shows (or
#' may show) varying makes the model need the ODE translation.
#'
#' @param ui rxode2 ui
#' @param cap the carry columns the loaded rxode2 has
#' @param data the fit's data, or NULL
#' @return integer, the columns the carry needs when the build would stop or
#'   approximate a varying pair, else 0
#' @noRd
#' @author Matthew L. Fidler
.rxFoceiLinCmtCarryColumnsNeeded <- function(ui, cap, data = NULL) {
  if (rxode2::.rxLinNcmt(ui)["numLin"] <= 0L || length(ui$allCovs) == 0L) {
    return(0L)
  }
  .iniDf <- ui$iniDf
  .nEta <- sum(!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2)
  # one column per pair, one tracker per slot (7 slots), one amounts and one
  # lag column at most
  if (.nEta + min(.nEta, 7L) + 2L <= cap) {
    return(0L)
  }
  .pairs <- tryCatch(.foceiLinCmtCarryPairs(ui), error = function(e) NULL)
  if (isFALSE(attr(.pairs, "modelOk"))) {
    return(0L)
  }
  .pairs <- .rxFoceiLinCmtCarryJumpFilter(.pairs)
  if (is.null(.pairs)) {
    return(0L)
  }
  .need <- as.integer(.rxFoceiLinCmtCarryColumns(.pairs))
  .covs <- unique(unlist(strsplit(.pairs$covs, ",", fixed = TRUE)))
  .const <- .covs[!vapply(.covs, .linCmtCarryMayVary, logical(1), data = data)]
  .keep <- .rxFoceiLinCmtCarryCapKeep(.pairs, cap, .const)
  if (is.null(.keep)) {
    return(.need)
  }
  if (any(!.keep & !.rxFoceiLinCmtCarryConstPairs(.pairs, .const))) .need else 0L
}

#' Could any of these covariates vary within a subject in the data?
#'
#' A covariate the data cannot settle (no data, or no matching column) may.
#' @param covs covariate names
#' @param data the fit's data, or NULL
#' @return logical
#' @noRd
#' @author Matthew L. Fidler
.linCmtCarryMayVary <- function(covs, data) {
  if (!is.data.frame(data)) {
    return(TRUE)
  }
  .n <- names(data)
  any(vapply(
    covs,
    function(.cv) {
      .col <- .n[.n == .cv]
      if (length(.col) != 1L) {
        .col <- .n[tolower(.n) == tolower(.cv)]
      }
      if (length(.col) != 1L) {
        return(TRUE)
      }
      !isFALSE(.rxFoceiCarryCovVaries(data, .col))
    },
    logical(1)
  ))
}

#' The compartment each number names, in a ui's numbering
#'
#' States by name, then the endpoints that are not states by their position
#' in `ui$predDf` (`linToOde()` keeps their order but renames a bare
#' `linCmt()` endpoint).
#' @param ui rxode2 ui
#' @return character, indexed by compartment number (NA where unnamed)
#' @noRd
#' @author Matthew L. Fidler
.linCmtCarryCmtNames <- function(ui) {
  .state <- rxode2::rxModelVars(ui)$state
  .pd <- ui$predDf
  .ret <- rep(NA_character_, max(c(length(.state), .pd$cmt)))
  .ret[.pd$cmt] <- paste0("(endpoint ", seq_len(nrow(.pd)), ")")
  .ret[seq_along(.state)] <- .state
  .ret
}

#' Renumber a numeric `cmt` data column from one ui's numbering to another's
#'
#' `linToOde()` puts the peripheral compartments right after depot/central,
#' ahead of the endpoints, so a numeric `cmt` naming an endpoint would point
#' at a peripheral compartment.
#' @param data the fit's data
#' @param from the ui the data was written against
#' @param to the translated ui
#' @return `data` with its numeric `cmt` column renumbered
#' @noRd
#' @author Matthew L. Fidler
.linCmtCarryRemapCmt <- function(data, from, to) {
  .w <- which(tolower(names(data)) == "cmt")
  if (length(.w) == 1L && !is.numeric(data[[.w]])) {
    # a bare linCmt() endpoint gets another name
    .c <- as.character(data[[.w]])
    .k <- match(.c, from$predDf$cond)
    .ok <- !is.na(.k) & !(.c %in% to$predDf$cond)
    if (any(.ok)) {
      .c[.ok] <- as.character(to$predDf$cond)[.k[.ok]]
      data[[.w]] <- .c
    }
    return(data)
  }
  .linCmtRemapCmt(data, .linCmtCarryCmtNames(from), .linCmtCarryCmtNames(to))
}

#' Renumber a numeric `cmt` data column by the names of the compartments
#' @param data the fit's data
#' @param .from,.to names by compartment number, before and after
#' @return `data` with its numeric `cmt` column renumbered
#' @noRd
.linCmtRemapCmt <- function(data, .from, .to) {
  .w <- which(tolower(names(data)) == "cmt")
  if (length(.w) != 1L || !is.numeric(data[[.w]])) {
    return(data)
  }
  .c <- data[[.w]]
  .k <- abs(.c)
  .new <- match(.from[.k], .to)
  .ok <- !is.na(.c) & .k >= 1L & .k <= length(.from) & !is.na(.new)
  .c[.ok] <- sign(.c[.ok]) * .new[.ok]
  data[[.w]] <- .c
  data
}

#' Translate the uis a fit restores after estimation to ODEs as well
#'
#' With `fix()` or a zero omega, `.nlmixrEstUpdatesOrigModel()` puts the
#' stashed pre-hook ui back on the fit.  It must be the ODE model too, to
#' match the compiled models and the renumbered `$origData`.
#' @return the translated stash as a named list, or `NULL` when one cannot
#'   be translated
#' @noRd
#' @author Matthew L. Fidler
.linCmtCarryOdeRestoreUis <- function() {
  .env <- nlmixr2global$nlmixr2EstEnv
  .ret <- list()
  for (.nm in c("uiUnfix", "nlmixrPureInputUi")) {
    .u <- .env[[.nm]]
    if (is.null(.u)) {
      next
    }
    .o <- try(rxode2::linToOde(.u), silent = TRUE)
    if (inherits(.o, "try-error")) {
      return(NULL)
    }
    .ret[[.nm]] <- rxode2::rxUiDecompress(.o)
  }
  .ret
}

#' A `linCmt()` model as ODEs, with the fit's data renumbered to it
#' @param ui rxode2 ui
#' @param data the fit's data, or NULL
#' @return list with the translated ui and data, or `NULL` when a ui of the
#'   fit cannot be translated
#' @noRd
#' @author Matthew L. Fidler
.linCmtAsOde <- function(ui, data) {
  .ui <- try(rxode2::linToOde(ui), silent = TRUE)
  .restore <- .linCmtCarryOdeRestoreUis()
  if (inherits(.ui, "try-error") || is.null(.restore)) {
    return(NULL)
  }
  list2env(.restore, envir = nlmixr2global$nlmixr2EstEnv)
  # new data numbered as the user's model reads them (predict(), simulate())
  .ui <- .linCmtOdeKeepCmt(ui, .ui)
  if (is.data.frame(data)) {
    data <- .linCmtCarryRemapCmt(data, ui, .ui)
    attr(data, "linCmtOde") <- TRUE
    list(ui = .ui, data = data)
  } else {
    list(ui = .ui)
  }
}

#' Solve a `linCmt()` model past the carry cap as ODEs
#'
#' The eta-gradient carry has `.rxFoceiLinCmtCarryMaxPairs()` columns.  The
#' etas past them would keep the standard gradient, which is wrong when a
#' covariate changes a `linCmt()` parameter within a subject and makes the
#' objective depend on the order the etas are declared in (#1318).  The ODE
#' translation has exact sensitivities for every eta.  Named to run after
#' `.uiApplyIov()` and `.uiApplyMu2()`, so it sees the model the build does.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the translated ui and renumbered data, or `NULL` when
#'   nothing to do
#' @export
#' @author Matthew L. Fidler
.uiApplyOdeLinCmtCarryCap <- function(ui, est, data, control) {
  if (!(est %in% .linCmtFoceiEstFamily)) {
    return(NULL)
  }
  # .preProcessLinCmtOde() translates these
  if (.uiIsMixedLinCmtOde(ui)) {
    return(NULL)
  }
  .ctl <- if (is.list(control)) control else list()
  .carry <- .ctl$linCmtSensCarry
  if (is.null(.carry)) {
    .carry <- "auto"
  }
  if (!.rxFoceiLinCmtCarryOn(.carry, .ctl$rxControl$covsInterpolation)) {
    return(NULL)
  }
  .cap <- .rxFoceiLinCmtCarryMaxPairs()
  .need <- .rxFoceiLinCmtCarryColumnsNeeded(ui, .cap, data)
  if (.need <= .cap) {
    return(NULL)
  }
  .ret <- .linCmtAsOde(ui, data)
  if (is.null(.ret)) {
    return(NULL)
  }
  warning(
    sprintf("linCmt() solved as ODEs: etas need %d of %d carry columns", .need, .cap),
    call. = FALSE
  )
  .ret
}

preProcessHooksAdd(".uiApplyOdeLinCmtCarryCap", .uiApplyOdeLinCmtCarryCap)
