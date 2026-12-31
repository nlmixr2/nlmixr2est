# Doses the model itself gives (`bolus()`, `evid_()`, `reset()`, ...).  The
# symengine load of the estimation models drops these calls; rxode2's
# `.rxModelDoseLines()` gives them back for every generated model in
# `.nlmixr2estRxode2()`.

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

# Does the model give itself doses?  (The one question an rxode2 without `.rxModelDoseLines()` is asked too.)
.modelDoseOwn <- function(ui) {
  any(vapply(ui$lstExpr, .modelDoseHas, logical(1)))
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
  .own <- .modelDoseOwn(ui)
  .need <- c(".rxPushedDoseResolve", ".rxModelDoseLines")
  .miss <- .need[vapply(.need, function(.f) is.null(.nmRxFun(.f)), logical(1))]
  if (.own && length(.miss) > 0L) {
    stop(
      "this model gives its own doses (bolus(), evid_(), reset(), ...) and the installed rxode2 cannot ",
      "give them in a fit: it is missing '",
      .miss[1L],
      "', update rxode2",
      call. = FALSE
    )
  }
  if (.own && isTRUE(nrow(ui$predDf) > 1L) && is.null(.nmRxFun(".rxCmtByDataRow"))) {
    stop(
      "this model gives its own doses and has more than one endpoint, and the installed rxode2 reads the ",
      "endpoint of a record at the wrong place after such a dose: it is missing '.rxCmtByDataRow', update rxode2",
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

#' Lines that give the model's own doses in a generated model
#'
#' @param ui rxode2 ui
#' @param role role of the generated model (see `.nlmixr2estRxode2()`)
#' @return character vector of model lines, `NULL` without dosing calls
#' @noRd
.modelDoseLines <- function(ui, role) {
  if (!.modelDoseOwn(ui)) {
    return(NULL)
  }
  .nmRxFun(".rxModelDoseLines")(ui, .modelDoseModel0(ui, role)[[-1]])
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
  # (rxode2 writes the calls of some models itself, without the split)
  .split <- if (!any(grepl("(^|\n)\\s*split(Bolus|Infusion|InfusionBolus|BolusInfusion)\\(", model))) {
    .nmRxFun(".rxModelDoseSplit")(ui)
  }
  if (any(grepl(.call, model))) {
    return(paste(c(.split, model), collapse = "\n"))
  }
  if (grepl("^rxSaem", role)) {
    .modelDoseSaemEta(.lines, ui)
  }
  paste(c(.split, model, .lines), collapse = "\n")
}

# saem replaces a mu-referenced eta by its subject's parameter, which a dosing call cannot read
.modelDoseSaemEta <- function(lines, ui) {
  .eta <- ui$iniDf$name[!is.na(ui$iniDf$neta1) & ui$iniDf$neta1 == ui$iniDf$neta2]
  .vars <- unlist(lapply(
    grep("^rxDoseArg|^rxCaptureId", lines, value = TRUE),
    function(.l) all.vars(str2lang(sub("^[^~]*~", "", .l)))
  ))
  .bad <- setdiff(intersect(.eta, .vars), ui$nonMuEtas)
  if (length(.bad) > 0L) {
    stop(
      "saem cannot give a dose of the model that reads the random effect ",
      paste0("'", .bad, "'", collapse = ", "),
      " in the dosing call or its condition; assign the value to a model variable first, or use another method",
      call. = FALSE
    )
  }
  invisible()
}

# Does the model give itself an infusion?
.modelDoseInfuses <- function(ui) {
  if (!.modelDoseOwn(ui)) {
    return(FALSE)
  }
  .r <- .nmRxFun(".rxModelDoseRecords")(ui)
  any(.r$RATE != 0 | .r$DUR != 0)
}

#' The dose records of a fit: those of the data and those the model gives
#'
#' Every rule that asks what kind of records there are reads them here.  A record of the model stands for the call that
#' gives it (its time and amount are not known before the solve, and no rule reads them).
#' @param ui rxode2 ui
#' @param data the fit's data
#' @return `data` itself without dosing calls in the model, else its event records followed by the model's
#' @noRd
.foceiDoseData <- function(ui, data) {
  .d <- if (.modelDoseOwn(ui)) .foceiEventFrame(data)
  if (is.null(.d)) data else .nmRxFun(".rxModelDoseData")(ui, .d)
}

# The names that are states in the model.  mv0$state has no peripheral compartment of a linCmt(); without a linCmt() such
# a name may be a covariate.
.modelDoseStates <- function(ui) {
  .lin <- any(vapply(ui$lstExpr, function(x) "linCmt" %in% all.names(x), logical(1)))
  union(ui$mv0$state, if (.lin) c("depot", "central", "peripheral1", "peripheral2"))
}

# Does a rate() or dur() read a state, directly or through calculated variables and conditions?  rxode2 reads it again
# at every new sort of the records, and the outer and second-order models do not give its derivative: with them in the
# pool the objective of such a model was wrong (43.66 for 41.74)
.modelDoseStateWindow <- function(ui) {
  .acc <- new.env(parent = emptyenv())
  .acc$dep <- c(.modelDoseStates(ui), "linCmt")
  .acc$window <- FALSE
  .walk <- function(x, cond) {
    if (!is.call(x)) {
      return(invisible())
    }
    .fn <- as.character(x[[1]])[1]
    if (.fn == "if") {
      cond <- c(cond, all.names(x[[2]]))
    } else if (.fn %in% c("<-", "=", "~")) {
      .reads <- any(c(cond, all.names(x[[3]])) %in% .acc$dep)
      if (is.name(x[[2]])) {
        if (.reads) {
          .acc$dep <- union(.acc$dep, as.character(x[[2]]))
        }
      } else if (.reads && as.character(x[[2]][[1]])[1] %in% c("rate", "dur")) {
        .acc$window <- TRUE
      }
      return(invisible())
    }
    for (.a in as.list(x)[-1]) {
      .walk(.a, cond)
    }
  }
  # (twice: a variable may be read in a line above the one that sets it)
  for (.i in 1:2) {
    for (.x in ui$lstExpr) {
      .walk(.x, character(0))
    }
  }
  .acc$window
}

# Is the line a dose modifier, alag(cmt) <- , rate(cmt) <- , ...?
.modelDoseModifies <- function(x) {
  if (!is.call(x)) {
    return(FALSE)
  }
  if (as.character(x[[1]])[1] %in% c("<-", "=", "~") && is.call(x[[2]])) {
    return(as.character(x[[2]][[1]])[1] %in% c("alag", "lag", "rate", "dur"))
  }
  any(vapply(as.list(x)[-1], .modelDoseModifies, logical(1)))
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
  .none <- list(eta = integer(0), theta = integer(0), modified = FALSE, depends = FALSE)
  if (!.modelDoseOwn(ui)) {
    return(.none)
  }
  .ret <- .none
  # (the left hand side: `lag(WT)` on the right is the value of the record before)
  .ret$modified <- any(vapply(ui$lstExpr, .modelDoseModifies, logical(1)))
  .args <- grep("^rxDoseArg", .modelDoseLines(ui, role), value = TRUE)
  .args <- sub("^[^~]*~", "", .args)
  .vars <- unlist(lapply(.args, function(.a) all.vars(str2lang(.a))))
  if (any(.vars %in% .modelDoseStates(ui)) || any(grepl("linCmt", .args))) {
    .ret$eta <- seq_len(max(0, ui$iniDf$neta1, na.rm = TRUE))
    .ret$theta <- seq_len(max(0, ui$iniDf$ntheta, na.rm = TRUE))
    .ret$depends <- TRUE
    return(.ret)
  }
  .ret$eta <- .foceiParNums(.args, "ETA")
  .ret$theta <- .foceiParNums(.args, "THETA")
  .ret$depends <- .ret$modified || length(.ret$eta) + length(.ret$theta) > 0L
  .ret
}
