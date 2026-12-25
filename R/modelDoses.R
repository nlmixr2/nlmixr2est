# Doses the model itself gives (`bolus()`, `evid_()`, `reset()`, ...).  The
# symengine load of the estimation models drops these calls, so they are captured
# the way rxode2 captures them for its own rebuilt models and put back into every
# generated model in `.nlmixr2estRxode2()`.

# rxode2's in-model dosing functions
.modelDoseFns <- function() {
  utils::getFromNamespace(".adaptiveDosingFns", "rxode2")
}

# Does the expression hold a dosing call?
.modelDoseHas <- function(x, fns = .modelDoseFns()) {
  if (!is.call(x)) {
    return(FALSE)
  }
  as.character(x[[1]])[1] %in% fns || any(vapply(as.list(x)[-1], .modelDoseHas, logical(1), fns = fns))
}

# Records the model adds that are no dose and no reset() (obs(), evid_() with evid 0 or 2) have
# no data behind them: a fit cannot use them.  An evid that is not a number could be one of them.
.modelDoseObs <- function(x) {
  if (!is.call(x)) {
    return(FALSE)
  }
  .fn <- as.character(x[[1]])[1]
  if (.fn == "obs") {
    return(TRUE)
  }
  if (.fn == "evid_") {
    .evid <- match.call(rxode2::evid_, x)$evid
    return(!is.numeric(.evid) || .evid %in% c(0, 2))
  }
  any(vapply(as.list(x)[-1], .modelDoseObs, logical(1)))
}

# An estimation solves each subject again and again, which needs an rxode2 that
# forgets the doses the solve before pushed; without it the fit is refused
.modelDoseCheck <- function(ui, est) {
  if (est %in% c("rxSolve", "simulate", "simulation", "predict")) {
    return(invisible())
  }
  if (any(vapply(ui$lstExpr, .modelDoseObs, logical(1)))) {
    stop(
      "a fit cannot use records the model adds: remove obs(), and give evid_() a number other than 0 and 2 ",
      "as its evid",
      call. = FALSE
    )
  }
  if (
    any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = .modelDoseFns())) &&
      is.null(.nmRxFun(".rxPushedDoseResolve"))
  ) {
    stop(
      "this model gives its own doses (bolus(), evid_(), reset(), ...) and the installed rxode2 cannot ",
      "solve a subject again after them: it is missing '.rxPushedDoseResolve', update rxode2",
      call. = FALSE
    )
  }
  invisible()
}

# The model the family of a generated model is pruned from
.modelDoseModel0 <- function(ui, role) {
  .model0 <- c(
    "^rxSaemPred" = "saemModelPred0",
    "^rxSaem" = "saemModel0",
    "^rxNlme" = "nlmeModel0",
    "^rxNlm" = "nlmModel0",
    "^rxNls" = "nlsModel0",
    "." = "foceiModel0"
  )
  .n <- .model0[[which(vapply(names(.model0), grepl, logical(1), x = role))[1L]]]
  eval(call("$", quote(ui), as.name(.n)))
}

# Give the values a dosing call reads their own variables, assigned right before
# the call, so that symengine expands them into what the generated model knows
.modelDoseArgs <- function(x, assigned, env) {
  if (!is.call(x) || !.modelDoseHas(x, env$fns)) {
    return(x)
  }
  if (as.character(x[[1]])[1] %in% env$fns) {
    .fn <- as.character(x[[1]])[1]
    # (replace(), multiply() and reset() are not exported)
    .cmt <- tryCatch(match.call(utils::getFromNamespace(.fn, "rxode2"), x)$cmt, error = function(e) NULL)
    .pre <- list()
    for (.i in seq_along(x)[-1]) {
      # a compartment name is no value; a state inside an expression (or as an amount) is
      if (is.name(x[[.i]]) && identical(x[[.i]], .cmt) && !(as.character(.cmt) %in% assigned)) {
        next
      }
      if (!any(all.vars(x[[.i]]) %in% c(assigned, env$state))) {
        next
      }
      env$n <- env$n + 1L
      .v <- as.name(paste0("rxDoseArg", env$n))
      .pre <- c(.pre, list(call("<-", .v, x[[.i]])))
      x[[.i]] <- .v
    }
    return(as.call(c(list(quote(`{`)), .pre, list(x))))
  }
  for (.i in seq_along(x)[-1]) {
    x[[.i]] <- .modelDoseArgs(x[[.i]], assigned, env)
  }
  x
}

# Names assigned anywhere in the expression
.modelDoseAssigned <- function(x) {
  if (!is.call(x)) {
    return(character(0))
  }
  .ret <- unlist(lapply(as.list(x)[-1], .modelDoseAssigned))
  if (
    (identical(x[[1]], quote(`<-`)) || identical(x[[1]], quote(`=`)) || identical(x[[1]], quote(`~`))) &&
      is.name(x[[2]])
  ) {
    .ret <- c(as.character(x[[2]]), .ret)
  }
  .ret
}

#' Lines that give the model's own doses in a generated model
#'
#' @param ui rxode2 ui
#' @param role role of the generated model (see `.nlmixr2estRxode2()`)
#' @return character vector of model lines, `NULL` without dosing calls
#' @noRd
.modelDoseLines <- function(ui, role) {
  .fns <- .modelDoseFns()
  if (!any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = .fns))) {
    return(NULL)
  }
  .m <- .modelDoseModel0(ui, role)[[-1]]
  .env <- new.env(parent = emptyenv())
  .env$fns <- .fns
  .env$n <- 0L
  .env$state <- ui$mv0$state
  .m <- .modelDoseArgs(.m, unique(c(.modelDoseAssigned(.m), ui$iniDf$name)), .env)
  .prune <- new.env(parent = emptyenv())
  .prune$.if <- NULL
  .prune$.def1 <- NULL
  .prune$..captureN <- 0L
  .prune$..capturedEvid <- list()
  .txt <- rxode2::.rxPrune(.m, envir = .prune, strAssign = rxode2::rxModelVars(ui)$strAssign)
  .s <- rxode2::rxS(rxode2::rxGetModel(.txt), TRUE, promoteLinSens = FALSE)
  .vars <- c(
    vapply(.prune$..capturedEvid, function(.c) .c$capVar, character(1)),
    if (.env$n > 0L) paste0("rxDoseArg", seq_len(.env$n))
  )
  .defs <- vapply(
    .vars,
    function(.v) {
      .e <- get(.v, envir = .s) # rxFromSE() captures its argument
      paste0(.v, "~", rxode2::rxFromSE(.e))
    },
    character(1)
  )
  .s$..restoreLines <- utils::getFromNamespace(".restoreAdaptiveDosing", "rxode2")(.prune$..capturedEvid)
  .lines <- utils::getFromNamespace(".rxRestoreDosingLines", "rxode2")(.s)
  unname(c(.defs, .lines))
}

# Add the model's own doses to generated model text that has none
.modelDoseAdd <- function(model, role, ui) {
  if (is.null(ui) || role %in% c("rxPruned", "modelAverage")) {
    return(model)
  }
  .lines <- .modelDoseLines(ui, role)
  if (is.null(.lines)) {
    return(model)
  }
  if (!is.character(model)) {
    model <- rxode2::rxNorm(rxode2::rxModelVars(model))
  }
  .call <- paste0("(^|[^[:alnum:]_.])(", paste(.modelDoseFns(), collapse = "|"), ")\\(")
  if (any(grepl(.call, model))) {
    return(model)
  }
  paste(c(model, .lines), collapse = "\n")
}

# Does a dose the model gives depend on what an estimation moves, and how?  Every
# method asks this one function.
#   eta, theta: the numbers of those an amount, rate, duration or time depends on (all
#     of them when one reads a state).  A condition only moves a dose between records,
#     so it is flat.
#   modified: a lag, rate or duration modifier acts next to the doses; their event
#     sensitivities at a pushed dose are not the derivative.
#   depends: no analytic sensitivity (of any order) follows the doses
.modelDoseDependence <- function(ui, role = "rxInner") {
  .fns <- .modelDoseFns()
  .none <- list(eta = integer(0), theta = integer(0), modified = FALSE, depends = FALSE)
  if (!any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = .fns))) {
    return(.none)
  }
  .ret <- .none
  .ret$modified <- any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = c("alag", "lag", "rate", "dur")))
  .args <- grep("^rxDoseArg", .modelDoseLines(ui, role), value = TRUE)
  .args <- sub("^[^~]*~", "", .args)
  .vars <- unlist(lapply(.args, function(.a) all.vars(str2lang(.a))))
  if (any(.vars %in% c(ui$mv0$state, "depot", "central")) || any(grepl("linCmt", .args))) {
    .ret$eta <- seq_len(max(0, ui$iniDf$neta1, na.rm = TRUE))
    .ret$theta <- seq_len(max(0, ui$iniDf$ntheta, na.rm = TRUE))
    .ret$depends <- TRUE
    return(.ret)
  }
  .num <- function(type) {
    .re <- paste0("(?<![A-Za-z0-9_.])", type, "(\\[|_)([0-9]+)(\\]|_)")
    .m <- unlist(regmatches(.args, gregexpr(.re, .args, perl = TRUE)))
    sort(unique(as.integer(gsub("[^0-9]", "", .m))))
  }
  .ret$eta <- .num("ETA")
  .ret$theta <- .num("THETA")
  .ret$depends <- .ret$modified || length(.ret$eta) + length(.ret$theta) > 0L
  .ret
}
