#' The dose flag (last two digits) of classic `EVID`s, `SS = 3` read as `SS = 1`
#'
#' The one place the steady-state event codes of a classic `EVID` are read, so every gate agrees with rxode2's
#' `getWh()`: 9 (lagged), 10 and 40 (constant infusion) are `SS = 1`; 19 (lagged) and 20 are `SS = 2`; 11, 12 and
#' 13 are the `SS = 3` forms of 10, 9 and 40, which rxode2 solves like `SS = 1` but seeded from the current state.
#' @param evid classic `EVID`s (> 100)
#' @return the flags, with 11, 12 and 13 returned as 10, 9 and 40
#' @noRd
.foceiClassicDoseFlag <- function(evid) {
  .wh0 <- evid %% 100
  .ss3 <- match(.wh0, 11:13)
  ifelse(is.na(.ss3), .wh0, c(10, 9, 40)[.ss3])
}

#' Does the data give a steady-state infusion at least as long as its interval?
#'
#' A modeled `rate()` / `dur()` (`RATE` < 0) has no duration in the data and counts, as does a classic `EVID`
#' infusion at steady state.
#' @param rd event records (`.foceiEventFrame()`)
#' @return logical(1)
#' @noRd
.foceiSsOverlapInfusion <- function(rd) {
  .col <- function(.n) if (.n %in% names(rd)) suppressWarnings(as.numeric(rd[[.n]])) else numeric(nrow(rd))
  .evid <- .col("EVID")
  .cls <- !is.na(.evid) & .evid > 100
  .ss <- .col("SS") > 0
  .ss[.cls] <- .foceiClassicDoseFlag(.evid[.cls]) %in% c(9, 10, 19, 20)
  .rate <- .col("RATE")
  .dur <- .col("DUR")
  # (a classic record carries its kind of infusion in the 10000s digit; 4 and 5 replace and multiply)
  .clsInf <- .cls & !((.evid %/% 10000) %% 10) %in% c(0, 4, 5)
  .long <- .rate < 0 | (.rate > 0 & .col("AMT") / .rate >= .col("II")) | (.dur > 0 & .dur >= .col("II")) | .clsInf
  any(.ss & .col("II") > 0 & .long, na.rm = TRUE)
}

#' Why the exact derivatives of this model cannot be used on this data, or `NULL` when they can
#'
#' The second-order reads of `linCmt()` are wrong for steady-state infusions that overlap, and after a reset
#' (`EVID` 3 or 4), until nlmixr2/rxode2lincmt#58, the first rxode2lincmt with `.linCmtCapabilities()`.
#' @param ui model UI
#' @param data the fit's data
#' @return `character(1)` or `NULL`
#' @noRd
.foceiExactScoresWhy <- function(ui, data) {
  if (!.foceiUsesLinCmt(ui) || exists(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE)) {
    return(NULL)
  }
  .rd <- .foceiEventFrame(data)
  if (is.null(.rd)) {
    return(NULL)
  }
  .what <- if (.foceiSsOverlapInfusion(.rd)) {
    "a steady-state infusion at least as long as its interval"
  } else if (any(suppressWarnings(as.numeric(.rd[["EVID"]])) %in% c(3, 4))) {
    "a reset (EVID 3 or 4)"
  } else {
    return(NULL)
  }
  paste0("linCmt() with ", .what, " needs a newer rxode2lincmt (nlmixr2/rxode2lincmt#58)")
}

#' Does the data give a lagged steady-state dose?
#'
#' The one rule for both ways of writing one: a classic `EVID` with the lagged flag (9, `SS = 1` or `SS = 3`; 19,
#' `SS = 2`), or a steady-state dose (an `SS` column amount, or a classic flag 10 or 20; not a constant infusion)
#' into a compartment with `alag()`, which rxode2 lags in either form.
#' @param rd event records (`.foceiEventFrame()`)
#' @param ui model UI, or `NULL` (then only the classic lag flags are read)
#' @return logical(1); a dose into a compartment that is not named counts when the model has any `alag()`
#' @noRd
.foceiLaggedSsDose <- function(rd, ui) {
  .col <- function(.n) if (.n %in% names(rd)) suppressWarnings(as.numeric(rd[[.n]])) else numeric(nrow(rd))
  .evid <- .col("EVID")
  .cls <- !is.na(.evid) & .evid > 100
  .flag <- rep(NA_real_, length(.evid))
  .flag[.cls] <- .foceiClassicDoseFlag(.evid[.cls])
  if (any(.flag %in% c(9, 19))) {
    return(TRUE)
  }
  .dose <- which((!.cls & .col("SS") > 0 & .col("AMT") != 0) | .flag %in% c(10, 20))
  if (!length(.dose) || is.null(ui)) {
    return(FALSE)
  }
  .mv <- rxode2::rxModelVars(ui)
  .lag <- .mv$state[.mv$alag]
  # (a classic record names its compartment in the EVID)
  .cmt <- if ("CMT" %in% names(rd)) as.character(rd[["CMT"]]) else rep(NA_character_, nrow(rd))
  .cmt[.cls] <- (.evid[.cls] %/% 1e5) * 100 + (.evid[.cls] %/% 100) %% 100
  .st <- .foceiMultCmt(ui, .cmt[.dose])
  length(.lag) > 0L && (is.na(.st) || any(strsplit(.st, ",", fixed = TRUE)[[1]] %in% .lag))
}
