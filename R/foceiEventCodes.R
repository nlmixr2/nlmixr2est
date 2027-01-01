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
  .classic <- .foceiClassicEvid(.evid)
  .cls <- .classic$cls
  .flag <- .classic$flag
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
  .cmt[.cls] <- .classic$cmt[.cls]
  .st <- .foceiMultCmt(ui, .cmt[.dose])
  if (length(.lag) == 0L || is.na(.st)) {
    return(length(.lag) > 0L)
  }
  .st <- strsplit(.st, ",", fixed = TRUE)[[1]]
  # the model's split directives move a dose into their targets, where the lag applies
  for (.s in .mv[c("splitBolus", "splitInfusion", "splitInfusionBolus", "splitBolusInfusion")]) {
    if (length(.s) > 1L && .mv$state[.s[1]] %in% .st) .st <- c(.st, .mv$state[.s[-1]])
  }
  any(.st %in% .lag)
}
