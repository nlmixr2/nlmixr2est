# Estimated dosing parameters of a linCmt() compartment.
#
# The event ("jump") sensitivities of f(), alag(), rate() and dur() live in the
# sensitivity states of the ODE compartments.  A linCmt() compartment has none:
# the inner model has closed-form terms for alag() and f()
# (foceiLinCmtAlagSens.R), which do not cover every dose, and no term at all for
# rate() and dur(), whose sensitivity is then 0.  Where a dose needs a term that
# is missing the model is solved as ODEs, which have all of them.

#' Dosing modifiers that depend on an estimated parameter
#'
#' Follows the assignments of the model from `f()`, `alag()`, `rate()` and
#' `dur()` back to the names in `iniDf`.
#' @param ui rxode2 ui
#' @return character, a subset of `"f"`, `"lag"`, `"rate"`, `"dur"`
#' @noRd
.linCmtDoseEstimated <- function(ui) {
  .kind <- c(f = "f", F = "f", alag = "lag", lag = "lag", rate = "rate", dur = "dur")
  .dep <- list()
  .dose <- list()
  .walk <- function(e, .cond = character(0)) {
    if (!is.call(e)) {
      return(invisible(NULL))
    }
    .op <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (.op %in% c("<-", "=", "~") && length(e) == 3L) {
      .lhs <- e[[2]]
      .vars <- c(all.vars(e[[3]]), .cond)
      if (is.name(.lhs)) {
        .n <- as.character(.lhs)
        .dep[[.n]] <<- union(.dep[[.n]], .vars)
      } else if (is.call(.lhs) && as.character(.lhs[[1]])[1] %in% names(.kind)) {
        .n <- .kind[[as.character(.lhs[[1]])[1]]]
        .dose[[.n]] <<- union(.dose[[.n]], .vars)
      }
      return(invisible(NULL))
    }
    if (.op == "if") {
      .cond <- c(.cond, all.vars(e[[2]]))
    }
    for (.x in as.list(e)[-1L]) {
      .walk(.x, .cond)
    }
  }
  for (.e in ui$lstExpr) {
    .walk(.e)
  }
  .est <- ui$iniDf$name[!(ui$iniDf$fix %in% TRUE)]
  .reaches <- function(vars) {
    repeat {
      .new <- union(vars, unlist(.dep[intersect(vars, names(.dep))]))
      if (length(.new) == length(vars)) {
        return(any(vars %in% .est))
      }
      vars <- .new
    }
  }
  names(.dose)[vapply(.dose, .reaches, logical(1))]
}

#' Does a data set hold infusions, and steady-state doses?
#'
#' From the `rate`, `dur`, `ss` and `evid` columns, or from the classic event
#' ids (100 and up), which carry it in the id.
#' @param data the fit's data
#' @return named logical: `inf`, `ss`, `ssInf` (both on one record); all
#'   `TRUE` when `data` is no data.frame
#' @noRd
.linCmtDoseKinds <- function(data) {
  if (!is.data.frame(data)) {
    return(c(inf = TRUE, ss = TRUE, ssInf = TRUE))
  }
  names(data) <- tolower(names(data))
  .col <- function(n) {
    if (!(n %in% names(data))) {
      return(rep(0, nrow(data)))
    }
    .v <- suppressWarnings(as.numeric(data[[n]]))
    .v[is.na(.v)] <- 0
    .v
  }
  .evid <- .col("evid")
  .classic <- .evid >= 100
  # classic: 1, 2 a rate or duration in the data, 6 to 9 modeled ones
  .inf <- .col("rate") != 0 | .col("dur") != 0 | (.classic & (.evid %/% 10000) %% 10 %in% c(1, 2, 6:9))
  .ss <- .col("ss") != 0 | (.classic & .evid %% 100 %in% c(9:13, 19, 20, 40))
  c(inf = any(.inf), ss = any(.ss), ssInf = any(.inf & .ss))
}

#' The dosing modifiers of a `linCmt()` model without a sensitivity for these data
#' @param ui rxode2 ui
#' @param est estimation method
#' @param data the fit's data
#' @return character, as `.linCmtDoseEstimated()`
#' @noRd
.linCmtDoseNoSens <- function(ui, est, data) {
  .mod <- .linCmtDoseEstimated(ui)
  if (length(.mod) == 0L || est %in% .linCmtNlmEstFamily) {
    return(.mod)
  }
  .kinds <- .linCmtDoseKinds(data)
  # with a covariate that changes within a subject the closed-form terms go
  # through the sensitivity carry, which follows plain bolus doses only
  .tv <- length(ui$allCovs) > 0L && .linCmtCarryMayVary(ui$allCovs, data)
  .no <- c(
    "rate",
    "dur",
    # an infusion given by its rate changes its length with f(), not its height
    if (.kinds[["inf"]] || (.tv && .kinds[["ss"]])) "f",
    if (.kinds[["ssInf"]] || (.tv && (.kinds[["inf"]] || .kinds[["ss"]]))) "lag"
  )
  intersect(.mod, .no)
}

#' Solve a `linCmt()` model as ODEs when a dose has no `linCmt()` sensitivity
#'
#' An eta or theta on `rate()` or `dur()` of a `linCmt()` compartment had a
#' sensitivity of 0, one on `f()` a wrong one with infusions, and one on
#' `alag()` none (`NA`) with a steady-state infusion.  The ODE translation has
#' the exact event sensitivities (`eventSens = "jump"`).  With
#' `eventSens = "fd"` the model keeps `linCmt()`.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the translated ui and renumbered data, or `NULL` when
#'   nothing to do
#' @export
.uiApplyOdeLinCmtDose <- function(ui, est, data, control) {
  # the rest of the nlm family uses no sensitivities
  if (!(est %in% c(.linCmtFoceiEstFamily, setdiff(.linCmtNlmEstFamily, c("bobyqa", "newuoa", "uobyqa"))))) {
    return(NULL)
  }
  # .preProcessLinCmtOde() translates a mixed model
  if (rxode2::.rxLinNcmt(ui)["numLin"] <= 0L || .uiIsMixedLinCmtOde(ui)) {
    return(NULL)
  }
  if (is.list(control) && identical(control$eventSens, "fd")) {
    return(NULL)
  }
  .mod <- .linCmtDoseNoSens(ui, est, data)
  if (length(.mod) == 0L) {
    return(NULL)
  }
  .ret <- .linCmtAsOde(ui, data)
  if (!is.null(.ret)) {
    .what <- paste0(sub("^lag$", "alag", .mod), "()", collapse = ", ")
    warning("linCmt() solved as ODEs: no linCmt() sensitivity for the estimated ", .what, call. = FALSE)
  }
  .ret
}

preProcessHooksAdd(".uiApplyOdeLinCmtDose", .uiApplyOdeLinCmtDose)
