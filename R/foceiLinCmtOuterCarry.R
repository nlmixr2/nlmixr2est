#' Outer-gradient columns of a time-varying `linCmt()` model through the carry
#'
#' A `linCmt()` slot that reads a covariate changing within a subject changes the
#' kernel's parameter vector between records; the parameter-space reads then expand
#' around the wrong point and read `NA` (nlmixr2/rxode2lincmt#19), which sent every
#' subject to the per-subject finite difference.  rxode2lincmt's direction carry
#' (`linCmtB()` which1 = -30 .. -34) follows parameters that change between records,
#' so it is driven here over the outer gradient's model directions: per row each
#' slot's first and second direction derivatives go in (-30/-31), the carry advances
#' (-32) and the concentration's direction derivatives come back (-33/-34).
#' @param ui rxode2 ui
#' @param s pruned symengine env of the augmented build
#' @param dirs model directions (integrated, not covariate-scaled)
#' @param order 1 for a first-order build (no second-order carry reads)
#' @return NULL when out of scope (no time-varying slot), a decline reason (character),
#'   or list(lines, call, conc, c1, c2) with `c1[dir]` the first-order symbol name and
#'   `c2(p, q)` the second-order one
#' @noRd
.foceiOuterLinCmtCarry <- function(ui, s, dirs, order = 2L) {
  if (!.foceiUsesLinCmt(ui) || !.foceiLinCmtHasSecondOrder()) {
    return(NULL)
  }
  .a <- .rxFoceiCarryPredArgs(ui, s)
  if (is.null(.a)) {
    return(NULL)
  }
  .txt <- vapply(seq_along(.a), function(i) .foceiEcSe(.a[[i]]), character(1))
  .slotVars <- lapply(9:15, function(k) all.vars(str2lang(.txt[k])))
  .const <- tryCatch(rxode2::rxGetControl(ui, "foceiConstCovs", NULL), error = function(e) NULL)
  .tvSyms <- c(setdiff(ui$allCovs, .const), "t", "time")
  .tvSlot <- vapply(.slotVars, function(.v) any(.v %in% .tvSyms), logical(1))
  if (!any(.tvSlot)) {
    return(NULL)
  }
  # without the inner carry (linCmtSensCarry="none") the inner eta sensitivity is not
  # the carried one, so the carried outer gradient misses the evaluated objective
  .etaIn <- function(k) any(grepl("^ETA_[0-9]+_$", .rxFoceiCarryFreeSyms(.a[[k]])))
  if (rxode2::rxGetControl(ui, "foceiLinCmtCarryN", 0L) == 0L && any(vapply((9:15)[.tvSlot], .etaIn, logical(1)))) {
    return("an eta on a time-varying linCmt() parameter without the carry")
  }
  if (isTRUE(rxode2::rxGetControl(ui, "foceiLinCmtSsNoGrad", FALSE))) {
    return(
      "steady-state doses with a time-varying linCmt() parameter: this rxode2lincmt's carry has no derivative for them"
    )
  }
  if (any(grepl("^rx_(f|lag|alag|rate|dur)_.+_$", ls(envir = s, all.names = TRUE)))) {
    return("a modeled dose with a time-varying linCmt() parameter")
  }
  .dirMax <- .foceiEcDirMax()
  if (length(dirs) > .dirMax) {
    return(paste0("more than ", .dirMax, " directions for the linCmt() carry"))
  }
  .E <- .foceiEcStride(length(dirs))
  .g <- .foceiEcGradLines(.a, .txt, dirs, .E, order)
  if (length(.g) == 0L) {
    return(NULL)
  }
  .n <- length(dirs)
  .c1 <- setNames(sprintf("rx_ecC%d_", seq_len(.n)), dirs)
  .lines <- .foceiEcCarryLines(.g, .txt, .n, .E, order)
  .pc <- .rxFoceiCarryPredCall(s)
  list(
    lines = .lines,
    call = .pc$call,
    conc = "rx_lcConc_",
    c1 = .c1,
    c2 = function(p, q) {
      .i <- sort(match(c(p, q), dirs))
      sprintf("rx_ecC%d_%d_", .i[1], .i[2])
    }
  )
}

#' Record the inner model's `linCmt()` carry state count for the augmented builds
#' @param ui rxode2 ui
#' @param inner compiled inner model
#' @return nothing (sets the internal control `foceiLinCmtCarryN`)
#' @noRd
.foceiNoteLinCmtCarryN <- function(ui, inner) {
  if (inherits(inner, "rxode2")) {
    .n <- sum(rxode2::rxModelVars(inner)$flags["linCmtCarry"], na.rm = TRUE)
    rxode2::rxAssignControlValue(ui, "foceiLinCmtCarryN", .n)
  }
}

#' The inner model's `linCmt()` carry states, declared in an augmented model
#'
#' An eta on a time-varying `linCmt()` slot makes the inner model keep that
#' sensitivity carry as its last states (`linCmtB()` which1 = -5/-6/-7).  The
#' pooled solve takes the state layout (`op->neq`, `numLinCarry`, `linOffset`)
#' from one model for all of them, so a model of the pool declares as many
#' carry states through one unused carry read (#1583).
#' @param ui rxode2 ui (`foceiLinCmtCarryN`: the inner model's carry states)
#' @param s pruned symengine env of the augmented build
#' @return character line, or `character(0)` when the inner model has no carry
#' @noRd
.foceiLinCmtCarryPad <- function(ui, s) {
  .n <- as.integer(rxode2::rxGetControl(ui, "foceiLinCmtCarryN", 0L))
  .pc <- if (.n > 0L) .rxFoceiCarryPredCall(s)
  if (is.null(.pc)) {
    return(character(0))
  }
  .txt <- vapply(seq_along(.pc$args), function(i) .foceiEcSe(.pc$args[[i]]), character(1))
  .call <- .rxFoceiLinCmtCarryCall(paste(.txt[1:5], collapse = ","), -6L, .n - 1L, .txt[8], rep("0", 7))
  paste0("rx_lcCarryPad_~", .call)
}
