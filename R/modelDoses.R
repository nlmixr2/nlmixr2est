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
  .own <- any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = .modelDoseFns()))
  if (.own && is.null(.nmRxFun(".rxPushedDoseResolve"))) {
    stop(
      "this model gives its own doses (bolus(), evid_(), reset(), ...) and the installed rxode2 cannot ",
      "solve a subject again after them: it is missing '.rxPushedDoseResolve', update rxode2",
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

# Which argument of a dosing call names the compartment (0 without one)
.modelDoseCmtPos <- function(x) {
  # (replace(), multiply() and reset() are not exported)
  .marked <- x
  for (.i in seq_along(x)[-1]) {
    .marked[[.i]] <- as.name(paste0(".rxArg", .i))
  }
  .cmt <- tryCatch(
    match.call(utils::getFromNamespace(as.character(x[[1]])[1], "rxode2"), .marked)$cmt,
    error = function(e) NULL
  )
  if (is.null(.cmt)) 0L else as.integer(sub(".rxArg", "", as.character(.cmt), fixed = TRUE))
}

# Give the values a dosing call reads their own variables, assigned right before
# the call, so that symengine expands them into what the generated model knows
.modelDoseArgs <- function(x, assigned, env) {
  if (!is.call(x) || !.modelDoseHas(x, env$fns)) {
    return(x)
  }
  if (as.character(x[[1]])[1] %in% env$fns) {
    .fn <- as.character(x[[1]])[1]
    .cmt <- .modelDoseCmtPos(x)
    .pre <- list()
    for (.i in seq_along(x)[-1]) {
      # a compartment name is no value; the same name as an amount is one (`bolus(a, a)`)
      if (identical(.i, .cmt) && is.name(x[[.i]]) && !(as.character(x[[.i]]) %in% assigned)) {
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
  # (rxode2 writes the calls of some models itself, without the split)
  .split <- .modelDoseSplit(model, ui)
  if (any(grepl(.call, model))) {
    return(paste(c(.split, model), collapse = "\n"))
  }
  if (grepl("^rxSaem", role)) {
    .modelDoseSaemEta(.lines, ui)
  }
  paste(c(.split, model, .lines), collapse = "\n")
}

# The data's doses are split before the fit, but a dose the model gives is split by the model that solves, so it has to
# declare splitBolus() and its relatives
.modelDoseSplit <- function(model, ui) {
  .re <- "^\\s*split(Bolus|Infusion|InfusionBolus|BolusInfusion)\\("
  if (any(grepl(.re, unlist(strsplit(model, "\n", fixed = TRUE))))) {
    return(character(0))
  }
  vapply(Filter(function(.x) grepl(.re, deparse1(.x)), ui$lstExpr), deparse1, character(1))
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

# The dosing calls in an expression
.modelDoseCalls <- function(x, fns = .modelDoseFns()) {
  if (!is.call(x)) {
    return(list())
  }
  if (as.character(x[[1]])[1] %in% fns) {
    return(list(x))
  }
  unlist(lapply(as.list(x)[-1], .modelDoseCalls, fns = fns), recursive = FALSE)
}

# The record(s) one dosing call gives, in the columns of event data.  A value the
# model computes counts as a positive one, and a computed ss as both 1 and 2
.modelDoseRecord <- function(x) {
  .fn <- as.character(x[[1]])[1]
  if (.fn %in% c("phantom", "obs")) {
    return(NULL) # no dose
  }
  .x <- match.call(utils::getFromNamespace(.fn, "rxode2"), x)
  .num <- function(arg, missing = 0, computed = 1) {
    .v <- .x[[arg]]
    if (is.null(.v)) {
      return(missing)
    }
    if (length(all.vars(.v)) == 0L) as.numeric(eval(.v, baseenv())) else computed
  }
  .evid <- switch(.fn, reset = 3, replace = 5, multiply = 6, evid_ = .num("evid"), 1)
  .amt <- .num("amt")
  .cmt <- .x$cmt
  data.frame(
    EVID = .evid,
    # (a replace or multiply record counts whatever its amount)
    AMT = if (.evid == 3) {
      0
    } else if (.amt == 0) {
      1
    } else {
      .amt
    },
    CMT = if (is.null(.cmt)) {
      "1"
    } else if (is.name(.cmt) || is.character(.cmt)) {
      as.character(.cmt)
    } else {
      as.character(.num("cmt", computed = NA))
    },
    RATE = .num("rate"),
    DUR = .num("dur"),
    II = .num("ii"),
    ADDL = .num("addl"),
    SS = .num("ss", computed = c(1, 2))
  )
}

# Does the model give itself an infusion?
.modelDoseInfuses <- function(ui) {
  .calls <- unlist(lapply(ui$lstExpr, .modelDoseCalls), recursive = FALSE)
  any(vapply(
    .calls,
    function(.c) {
      .r <- .modelDoseRecord(.c)
      !is.null(.r) && (.r$RATE != 0 || .r$DUR != 0)
    },
    logical(1)
  ))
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
  .calls <- unlist(lapply(ui$lstExpr, .modelDoseCalls), recursive = FALSE)
  .rec <- do.call(rbind, lapply(.calls, .modelDoseRecord))
  .d <- if (!is.null(.rec)) .foceiEventFrame(data)
  if (is.null(.d)) {
    return(data)
  }
  # compartments as the data names them: by number or by name (rxode2's default is compartment 1)
  .states <- rxode2::rxModelVars(ui)$state
  .num <- suppressWarnings(as.integer(.rec$CMT))
  if (is.null(.d$CMT)) {
    .d$CMT <- rep(1L, nrow(.d))
  }
  if (is.factor(.d$CMT)) {
    .d$CMT <- as.character(.d$CMT)
  }
  if (is.numeric(.d$CMT)) {
    .rec$CMT <- ifelse(is.na(.num), match(.rec$CMT, .states), .num)
  } else {
    # (a negative number turns the compartment off: `-<name>`)
    .name <- .states[match(abs(.num), seq_along(.states))]
    .off <- which(.num < 0 & !is.na(.name))
    .name[.off] <- paste0("-", .name[.off])
    .rec$CMT <- ifelse(is.na(.num), .rec$CMT, .name)
  }
  for (.n in setdiff(names(.rec), names(.d))) {
    .d[[.n]] <- rep(0, nrow(.d))
  }
  .add <- .d[rep(NA_integer_, nrow(.rec)), , drop = FALSE]
  .add[names(.rec)] <- .rec
  .ret <- rbind(.d, .add)
  rownames(.ret) <- NULL
  .ret
}

# Does a rate() or dur() read a state, directly or through calculated variables and conditions?  rxode2 reads it again
# at every new sort of the records, and the outer and second-order models do not give its derivative: with them in the
# pool the objective of such a model was wrong (43.66 for 41.74)
.modelDoseStateWindow <- function(ui) {
  .acc <- new.env(parent = emptyenv())
  .acc$dep <- c(ui$mv0$state, "depot", "central", "linCmt")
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
  .fns <- .modelDoseFns()
  .none <- list(eta = integer(0), theta = integer(0), modified = FALSE, depends = FALSE)
  if (!any(vapply(ui$lstExpr, .modelDoseHas, logical(1), fns = .fns))) {
    return(.none)
  }
  .ret <- .none
  # (the left hand side: `lag(WT)` on the right is the value of the record before)
  .ret$modified <- any(vapply(ui$lstExpr, .modelDoseModifies, logical(1)))
  .args <- grep("^rxDoseArg", .modelDoseLines(ui, role), value = TRUE)
  .args <- sub("^[^~]*~", "", .args)
  .vars <- unlist(lapply(.args, function(.a) all.vars(str2lang(.a))))
  if (any(.vars %in% c(ui$mv0$state, "depot", "central")) || any(grepl("linCmt", .args))) {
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
