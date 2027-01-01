# Estimated dosing parameters of a linCmt() compartment.
#
# The event ("jump") sensitivities of f(), alag(), rate() and dur() live in the
# sensitivity states of the ODE compartments.  A linCmt() compartment has none:
# the inner model has closed-form terms for the etas of alag() and f()
# (foceiLinCmtAlagSens.R, foceiLinCmtCarryEvent.R), right for some doses only.
#
# A model is solved as ODEs only for a combination of method, dosing parameter
# and doses that linCmt() was shown to fit wrongly (test-lincmt-dose-ode.R);
# every other model keeps linCmt().  The same place decides for a linCmt()
# parameter that changes within a subject (.linCmtSlotWhy()).  est = "saem" keeps it too: only its Newton
# step needs the sensitivity (.saemNewtonOdeUi()).

#' The kinds of dosing modifiers, by the function that sets them
#' @noRd
.linCmtDoseKind <- c(f = "f", F = "f", alag = "lag", lag = "lag", rate = "rate", dur = "dur")

#' Dosing modifiers of a model and the names they depend on
#'
#' Follows the assignments of the model from `f()`, `alag()`, `rate()` and
#' `dur()`, and the conditions they are under, back to the model's inputs.
#' @param ui rxode2 ui
#' @param cmt only the modifiers of these compartments; `NULL`: all
#' @return named list with, for each of `"f"`, `"lag"`, `"rate"` and `"dur"`
#'   in the model, the names as [.foceiExprNames()] writes them; attribute
#'   `"cmt"` has the compartments in the same way
#' @noRd
.linCmtDoseDepends <- function(ui, cmt = NULL) {
  .acc <- new.env(parent = emptyenv())
  .acc$dep <- .acc$dose <- .acc$cmt <- list()
  .walk <- function(e, .cond = character(0)) {
    if (!is.call(e)) {
      return(invisible(NULL))
    }
    .op <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (.op %in% c("<-", "=", "~") && length(e) == 3L) {
      .lhs <- e[[2]]
      .vars <- c(.foceiExprNames(e[[3]]), .cond)
      if (is.name(.lhs)) {
        .n <- as.character(.lhs)
        .acc$dep[[.n]] <- union(.acc$dep[[.n]], .vars)
      } else if (is.call(.lhs) && as.character(.lhs[[1]])[1] %in% names(.linCmtDoseKind)) {
        .n <- .linCmtDoseKind[[as.character(.lhs[[1]])[1]]]
        .to <- as.character(.lhs[[2]])[1]
        if (is.null(cmt) || .to %in% cmt) {
          .acc$dose[[.n]] <- union(.acc$dose[[.n]], .vars)
          .acc$cmt[[.n]] <- union(.acc$cmt[[.n]], .to)
        }
      }
      return(invisible(NULL))
    }
    if (.op == "if") {
      .cond <- c(.cond, .foceiExprNames(e[[2]]))
    }
    for (.x in as.list(e)[-1L]) {
      .walk(.x, .cond)
    }
  }
  for (.e in ui$lstExpr) {
    .walk(.e)
  }
  .dep <- .acc$dep
  .ret <- lapply(.acc$dose, function(vars) {
    repeat {
      .new <- union(vars, unlist(.dep[intersect(vars, names(.dep))]))
      if (length(.new) == length(vars)) {
        return(vars)
      }
      vars <- .new
    }
  })
  attr(.ret, "cmt") <- .acc$cmt
  .ret
}

#' Methods that move a theta without an eta along the theta-sensitivity model
#' @noRd
.linCmtDoseThetaFamily <- c("impmap", "imp", "its", "qrpem", "emvi", "fbvi", .npEstFamily)

#' Estimated parameters whose dose sensitivity a method uses
#'
#' @param ui rxode2 ui
#' @param est estimation method
#' @param control control list of the fit
#' @return list with the names `theta` and `eta`, and `inner`: all estimated
#'   parameters of a method with an inner problem
#' @noRd
.linCmtDoseSensPars <- function(ui, est, control) {
  .ini <- ui$iniDf
  .theta <- NULL
  if (est %in% .linCmtNlmEstFamily && .linCmtDoseNlmGrad(est, control)) {
    .theta <- .ini$name[!is.na(.ini$ntheta) & is.na(.ini$err) & !(.ini$fix %in% TRUE)]
  } else if (est %in% .linCmtDoseThetaFamily && !identical(control$nonMuThetaOpt, "bobyqa")) {
    .theta <- .ini$name[match(.impmapEstTheta(ui)$struct, .ini$ntheta)]
  }
  # individual values are estimated for an eta with a fixed variance too
  .inner <- est %in% .linCmtFoceiEstFamily
  .eta <- if (.inner) .ini$name[!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2]
  list(theta = .theta, eta = .eta, inner = if (.inner) .foceiMovingPars(ui))
}

#' Does this fit differentiate the estimated lag of the `linCmt()` doses?
#'
#' Then it needs no ODE form.
#' @param ui rxode2 ui with the note of `.foceiNoteConstCovs()`
#' @param est,control estimation method and its control list
#' @return logical
#' @noRd
.linCmtDoseLagServed <- function(ui, est = "", control = list()) {
  # the inner model of a method that puts the thetas on it does not have the lag
  .fused <- isTRUE(control$combSens) ||
    est %in% .npEstFamily ||
    (est %in% c("impmap", "imp", "its", "qrpem") && is.null(control$combSens) && !.impmapThetaSensDensityOk(ui))
  !.fused && .foceiLinCmtLagServed(ui)
}

#' Does this nlm-family fit use the model's theta gradient?
#' @noRd
.linCmtDoseNlmGrad <- function(est, control) {
  if (est == "optim") {
    # optimControl()'s default is the first of its choices
    est <- c(control$method, eval(formals(optimControl)$method))[1]
  }
  if (tolower(est) %in% c("bobyqa", "newuoa", "uobyqa", "nelder-mead", "neldermead", "sann", "brent")) {
    return(FALSE)
  }
  !(length(control$solveType) == 1L && control$solveType %in% c("fun", "1"))
}

#' The kinds of dose records in a data set
#' @param data the fit's data
#' @return character, a subset of `"bolus"`, `"ss"` (a steady-state bolus),
#'   `"inf"` (an infusion), `"evid2"` and `"other"` (steady-state infusion,
#'   `ss = 2`, reset, replace, multiply and every record not known here)
#' @noRd
.linCmtDoseKinds <- function(data) {
  .d <- .rxFoceiCarryPlainEvid(data)
  .d <- .d[.d$EVID != 0, ]
  .inf <- .d$RATE != 0
  .kind <- ifelse(.inf, "inf", ifelse(.d$SS == 1, "ss", "bolus"))
  .kind[(.d$SS != 0 & .inf) | !(.d$SS %in% 0:1) | .d$EVID != 1] <- "other"
  .kind[.d$EVID == 2] <- "evid2"
  unique(.kind)
}

#' Records whose effect no `linCmt()` sensitivity was shown to follow
#'
#' A compartment turned off, `SS` = 3 and an unknown classic id; reset, replace and multiply are followed.
#' @param d `.rxFoceiCarryPlainEvid()`
#' @return logical
#' @noRd
.linCmtDoseUnusual <- function(d) {
  .off <- "CMT" %in% names(d) && any(startsWith(as.character(d$CMT[d$EVID != 0]), "-"), na.rm = TRUE)
  .off || !all(d$EVID %in% 0:6) || any(d$SS == 3)
}

#' Why the eta carry of the `linCmt()` parameters does not follow these data
#'
#' The one answer for the choice between `linCmt()` and ODEs and for the fit that keeps `linCmt()`.
#' @param pairs `.foceiLinCmtCarryPairs()`
#' @param data the fit's dose records, `.foceiDoseData()`
#' @return the reason, or `NULL`
#' @noRd
.linCmtCarryDataWhy <- function(pairs, data) {
  .d <- .rxFoceiCarryPlainEvid(data)
  if (any(.d$SS != 0 | .d$EVID == 2)) {
    return("ss/evid=2 rows")
  }
  if (.linCmtDoseUnusual(.d)) {
    return("unusual dose records")
  }
  # it advances over a multiplied amount with the wrong covariates or f(), an older kernel over a replaced one and a
  # modeled infusion too
  if (any(.d$EVID == 6 | (.d$EVID == 5 | .d$RATE < 0) & !.rxFoceiLinCmtDoseDirs())) {
    return("replace or multiply records or modeled infusions")
  }
  .rxFoceiCarryJumpDataProblem(pairs, data, attr(pairs, "oral0"))
}

#' Are the closed-form terms wrong for the etas of f() or alag()?
#'
#' @param ui rxode2 ui
#' @param mod `"f"` or `"lag"`
#' @param eta names of the etas in it
#' @param depends names it depends on, `.linCmtDoseDepends()`
#' @param data the fit's data
#' @param control control list of the fit
#' @param cmt the compartments with it
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseWrongEta <- function(ui, mod, eta, depends, data, control, cmt = NULL) {
  .dose <- .foceiDoseData(ui, data)
  .kinds <- .linCmtDoseKinds(.dose)
  .varies <- Filter(function(.cv) .linCmtCarryMayVary(.cv, data), ui$allCovs)
  # an infusion given by its rate changes its length with f(), not its height
  if (any(.kinds %in% c("other", if (mod == "f") c("ss", "inf")))) {
    return("infusions, steady state or resets in the data")
  }
  # (the carry below follows the covariates of f())
  if (any(depends %in% .foceiVaryNames(if (mod == "lag") .varies))) {
    return("it changes between doses")
  }
  if (!.linCmtDoseHasTerm(ui, eta, .linCmtDoseCallExtra(ui))) {
    return("a prediction that is not one linCmt() call")
  }
  if (length(.varies) == 0L || identical(control$linCmtSensCarry, "none")) {
    return(NULL)
  }
  # the sensitivity carry follows plain boluses into the one compartment
  .pairs <- .foceiLinCmtCarryPairs(ui)
  .row <- .pairs[.pairs$etaName %in% eta & !is.na(.pairs[[if (mod == "f") "fD" else "lagD"]]), ]
  if (nrow(.row) == 0L && !(length(cmt) > 1L && any(depends %in% .foceiVaryNames(.varies)))) {
    return(NULL)
  }
  if (nrow(.row) == 0L || any(.kinds != "bolus") || !is.null(.linCmtCarryDataWhy(.pairs, .dose))) {
    return("a covariate changes within a subject")
  }
  NULL
}

#' Why the `linCmt()` sensitivities by direction do not serve the etas of a dose parameter
#'
#' With the capability `"doseDirs"` of rxode2lincmt ([.rxFoceiLinCmtDoseDirs()]) the inner model reads the exact
#' derivative of every dose parameter, whatever compartment the doses go into.  What is left is a derivative taken on
#' another row than the solve's own: a covariate that changes between a dose and its landing, or during its infusion.
#' An eta that moves a changing `linCmt()` parameter too has that part from the eta carry ([.linCmtSlotWhy()]).
#' A log-density
#' (`llik`) reads `linCmt()` twice per record, after which a lagged infusion at steady state has no value; its Hessian
#' takes differences, which one infusion ending at the record of an `ss = 2` one makes meaningless.
#' @inheritParams .linCmtDoseWrongEta
#' @param lagged does the model have a lag, estimated or not?
#' @param llik is the inner model a log-density (`.linCmtDoseLlik()`)?
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseDirsWhy <- function(ui, mod, eta, depends, data, lagged, llik) {
  .d <- .rxFoceiCarryPlainEvid(.foceiDoseData(ui, data))
  .d <- .d[.d$EVID != 0, ]
  .inf <- .d$RATE != 0
  .ss <- .d$SS != 0
  if (.linCmtDoseUnusual(.d)) {
    return("a compartment turned off or an unusual dose record in the data")
  }
  # rxode2 does not compare CMT, the endpoint selector, between a dose and the row where it acts
  if ("CMT" %in% toupper(depends)) {
    return("it reads CMT")
  }
  if (llik && any(.inf & (.d$SS == 2 | (.ss & lagged)))) {
    return("infusions at steady state in the data, beside a log-likelihood")
  }
  .extra <- .linCmtDoseCallExtra(ui)
  if (!.linCmtDoseHasTerm(ui, eta, .extra)) {
    return("a prediction that is not one linCmt() call")
  }
  .cov <- Filter(function(.cv) .linCmtCarryMayVary(.cv, data), ui$allCovs)
  # rxode2 compares every covariate of the model between a lagged dose and its landing, read by a dose parameter or
  # not (rxode2LinCmtDoseCovMoves())
  if (lagged && length(.cov) > 0L) {
    return("a covariate changes within a subject")
  }
  .varies <- .foceiVaryNames(.cov)
  .slot <- any(.linCmtDoseSlotNames(.extra) %in% .varies)
  # past the kernel's number of directions the inner model reads one derivative for all doses
  .one <- mod != "f" || !isTRUE(attr(.extra, "dirs"))
  # (an infusion that lasts over the change of a linCmt() parameter reads NA: its stop moves with f())
  if ((any(depends %in% .varies) || .slot) && (.one || any(.inf | .ss))) {
    return("it changes within a subject, or a linCmt() parameter does")
  }
  NULL
}

#' Why `fast = TRUE` has no analytic outer gradient for a `linCmt()` model with an estimated dose parameter
#'
#' The ODE form has one; finite differences of the `linCmt()` objective can end a fit elsewhere.
#' @inheritParams .linCmtDoseNoSens
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseNoOuter <- function(ui, data, control) {
  # the forward outer model has every derivative, or the solve's tape gives them
  .tape <- get0(".foceiLinCmtTapeWhy", mode = "function")
  if (!.foceiLinCmtNoSecondOrder(ui) || (!is.null(.tape) && is.null(.tape(ui, control, data)))) {
    return(NULL)
  }
  "fast = TRUE needs its analytic gradient"
}

#' Does the inner model of this fit give the log-density of the observations?
#' @inheritParams .linCmtDoseNoSens
#' @noRd
.linCmtDoseLlik <- function(ui, est, control) {
  grepl("laplace|agq|stieltjes", est) ||
    isTRUE(control$laplace) ||
    isTRUE(as.integer(control$nAGQ)[1] > 0L) ||
    !all(ui$predDf$distribution == "norm")
}

#' The dose terms of the inner model's prediction, `.rxFoceiLinCmtEventPredExtra()`
#'
#' Attribute `"dirs"`: do they read every dose with its own derivative?
#' @noRd
.linCmtDoseCallExtra <- function(ui) {
  .s <- ui$foceiEtaS
  .ret <- .rxFoceiLinCmtEventPredExtra(list(ui), .s, paste0("ETA_", seq_len(.s$..maxEta), "_"))
  if (!is.null(.ret)) {
    attr(.ret, "dirs") <- exists("..linCmtDoseW", envir = .s, inherits = FALSE)
  }
  .ret
}

#' Has every one of these etas a dose term?
#'
#' An output other than the one `linCmt()` call has none (its etas stayed at 0).
#' @param extra `.linCmtDoseCallExtra()`
#' @noRd
.linCmtDoseHasTerm <- function(ui, eta, extra) {
  .n <- paste0("ETA_", ui$iniDf$neta1[match(eta, ui$iniDf$name)], "_")
  all(.n %in% names(attr(extra, "callExtra")))
}

#' The names the parameters of the `linCmt()` call read
#' @inheritParams .linCmtDoseHasTerm
#' @noRd
.linCmtDoseSlotNames <- function(extra) {
  .a <- symengine::get_args(attr(extra, "call"))
  unique(unlist(lapply(9:15, function(.k) .foceiExprNames(str2lang(.foceiEcSe(.a[[.k]]))))))
}

#' Is the analytic outer gradient (`fast = TRUE`) wrong for an estimated alag()?
#'
#' @param ui rxode2 ui
#' @param cmt compartments with a lag
#' @param data the fit's data
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseWrongFast <- function(ui, cmt, data) {
  .dose <- .rxFoceiCarryDoseRows(.foceiDoseData(ui, data))
  .oral <- as.integer("depot" %in% rxode2::rxModelVars(ui)$state)
  if (!is.null(.dose) && (length(cmt) != 1L || !.rxFoceiCarryDoseCmtOk(.dose, cmt, .oral))) {
    return("fast = TRUE with doses outside its compartment")
  }
  NULL
}

#' The arguments of the model's `linCmtB()` call
#'
#' A calculated variable that `lag0()` reads stays a symbol in `rx_pred_`: the call is then in its definition.
#' @param ui rxode2 ui
#' @param s symengine environment
#' @return list of symengine expressions, or `NULL` without one distinct call
#' @noRd
.linCmtSlotArgs <- function(ui, s) {
  .a <- .rxFoceiCarryPredArgs(ui, s)
  if (!is.null(.a)) {
    return(.a)
  }
  .def <- unique(sub("^[^=]*=", "", grep("linCmtB(", .foceiLagDefs(s), fixed = TRUE, value = TRUE)))
  .calls <- unlist(lapply(.def, function(.d) .rxFoceiCarryFindLinCmtB(symengine::S(rxode2::rxToSE(.d)))))
  if (length(unique(vapply(.calls, paste, character(1)))) != 1L) {
    return(NULL)
  }
  symengine::get_args(.calls[[1L]])
}

#' Which estimated parameters move a `linCmt()` parameter differently from record to record?
#'
#' The `linCmt()` sensitivities are those of its parameters over the whole history; the chain rule multiplies them by
#' the derivative of the parameter at the observation.  That derivative must be the same at every record, unless the
#' carry (of an eta, or of a theta in the nlm family) follows it, which it does for covariates, not for the time and
#' the functions of the dose history.
#' @inheritParams .linCmtDoseNoSens
#' @param par `.linCmtDoseSensPars()`
#' @return named character (the first such parameter, in quotes, with the reason) or `NULL`
#' @noRd
.linCmtSlotWhy <- function(ui, est, par, data, control) {
  .ini <- ui$iniDf
  .p <- c(par$theta, par$eta)
  .cov <- Filter(function(.cv) .linCmtCarryMayVary(.cv, data), ui$allCovs)
  # (the model's text first: the symbolic step takes time)
  if (length(.p) == 0L || !any(vapply(ui$lstExpr, .foceiVaries, logical(1), tv = .cov))) {
    return(NULL)
  }
  .s <- tryCatch(ui$loadPruneSens, error = function(e) NULL)
  .a <- if (!is.null(.s)) .linCmtSlotArgs(ui, .s)
  if (is.null(.a)) {
    return(NULL)
  }
  .carry <- if (is.null(control$linCmtSensCarry)) "auto" else control$linCmtSensCarry
  .on <- length(.cov) > 0L && .rxFoceiLinCmtCarryOn(.carry, control$rxControl$covsInterpolation)
  # the etas whose part through a changing parameter the build carries; the previous residual of ar() has no carry
  .carried <- if (.on && length(par$eta) > 0L && !.foceiUsesAr(ui)) {
    .pairs <- .foceiLinCmtCarryPairs(ui)
    # the carry gives the sensitivity of this record's call, not that of an earlier record that lag0() reads
    .ok <- isTRUE(attr(.pairs, "modelOk")) &&
      is.null(.linCmtCarryDataWhy(.pairs, .foceiDoseData(ui, data))) &&
      !any(grepl("linCmtB(", .foceiLagDefs(.s), fixed = TRUE))
    .pairs$etaName[.ok & !is.na(.pairs$slot)]
  }
  # only the nlm family carries thetas; the theta-sensitivity model of the others does not
  if (.on && length(par$theta) > 0L && est %in% .linCmtNlmEstFamily) {
    .carried <- c(.carried, .rxCarryThetaServed(ui, if (est == "nls") "nls" else "nlm", data))
  }
  for (.n in .p) {
    .w <- which(.ini$name == .n)
    .sym <- if (is.na(.ini$ntheta[.w])) paste0("ETA_", .ini$neta1[.w], "_") else paste0("THETA_", .ini$ntheta[.w], "_")
    .d <- lapply(.a[9:15], function(.e) symengine::D(.e, symengine::S(.sym)))
    .d <- lapply(Filter(function(.e) !.rxFoceiCarryIsZero(.e), .d), function(.e) str2lang(.foceiEcSe(.e)))
    .tv <- if (.on && !(.n %in% .carried)) .cov
    if (any(vapply(.d, .foceiVaries, logical(1), tv = .tv))) {
      return(stats::setNames("it moves a linCmt() parameter that changes within a subject", paste0("'", .n, "'")))
    }
  }
  NULL
}

#' The dosing modifiers `linCmt()` fits wrongly, with the reason
#' @inheritParams .linCmtDoseSensPars
#' @param data the fit's data
#' @return named character, reason by modifier (`"f"`, `"lag"`, `"rate"`,
#'   `"dur"`) or by parameter of [.linCmtSlotWhy()] (its name in quotes)
#' @noRd
.linCmtDoseNoSens <- function(ui, est, data, control = list()) {
  .dep <- .linCmtDoseDepends(ui)
  .par <- .linCmtDoseSensPars(ui, est, control)
  .slot <- .linCmtSlotWhy(ui, est, .par, data, control)
  if (length(.dep) == 0L) {
    return(.slot)
  }
  # a copy: the note is kept in the control of the ui
  .noted <- rxode2::rxUiDecompress(rxode2::rxUiCompress(ui))
  .foceiNoteConstCovs(.noted, data)
  .served <- .linCmtDoseLagServed(.noted, est, control) &&
    !.linCmtDoseUnusual(.rxFoceiCarryPlainEvid(.foceiDoseData(ui, data)))
  .fast <- isTRUE(control$fast) && length(.par$inner) > 0L
  .dirs <- .rxFoceiLinCmtDoseDirs()
  .llik <- .linCmtDoseLlik(ui, est, control)
  .noOuter <- if (.dirs && .fast) .linCmtDoseNoOuter(.noted, data, control)
  .why <- lapply(stats::setNames(names(.dep), names(.dep)), function(.mod) {
    .theta <- intersect(.dep[[.mod]], .par$theta)
    .eta <- intersect(.dep[[.mod]], .par$eta)
    if (length(.theta) > 0L && !(.mod == "lag" && .served)) {
      return(paste0("linCmt() has none for '", .theta[1], "'"))
    }
    .moves <- any(.dep[[.mod]] %in% .par$inner)
    if (!is.null(.noOuter) && .moves) {
      return(.noOuter)
    }
    if (.mod == "lag" && .fast && !.dirs && !.served && .moves) {
      .wrong <- .linCmtDoseWrongFast(ui, attr(.dep, "cmt")[[.mod]], data)
      if (!is.null(.wrong)) {
        return(.wrong)
      }
    }
    if (length(.eta) == 0L) {
      return(NULL)
    }
    if (.dirs) {
      return(.linCmtDoseDirsWhy(ui, .mod, .eta, .dep[[.mod]], data, "lag" %in% names(.dep), .llik))
    }
    if (.mod %in% c("rate", "dur")) {
      return("linCmt() has none")
    }
    .linCmtDoseWrongEta(ui, .mod, .eta, .dep[[.mod]], data, control, attr(.dep, "cmt")[[.mod]])
  })
  c(unlist(.why[!vapply(.why, is.null, logical(1))]), .slot)
}

#' Does the ODE form number the endpoints as the `linCmt()` model does?
#'
#' The peripheral compartments of the ODE form come before the endpoints.
#' @param from,to the `linCmt()` ui and its ODE form
#' @param data data to look for numbers in, or `NULL` for data that has them
#' @return logical
#' @noRd
.linCmtOdeSameCmt <- function(from, to, data = NULL) {
  if (nrow(from$predDf) == 1L || identical(from$predDf$cmt, to$predDf$cmt)) {
    return(TRUE)
  }
  .cmt <- data[[match("cmt", tolower(names(data)))[1]]]
  !is.null(data) && (!is.numeric(.cmt) || identical(.linCmtCarryRemapCmt(data, from, to), data))
}

#' Note the user's compartment numbers in the ODE form of a `linCmt()` model
#'
#' The data of the fit name the compartments, but new data may number them.
#' @param from,to the `linCmt()` ui and its ODE form
#' @return `to`, with the names by number in `meta$linCmtCmt` when they differ
#' @noRd
.linCmtOdeKeepCmt <- function(from, to) {
  if (.linCmtOdeSameCmt(from, to)) {
    return(to)
  }
  .names <- .linCmtCarryCmtNames(from)
  .env <- nlmixr2global$nlmixr2EstEnv
  # fix() puts one of the stashed uis on the fit
  for (.nm in c("uiUnfix", "nlmixrPureInputUi")) {
    if (!is.null(.env[[.nm]])) {
      assign("linCmtCmt", .names, envir = .env[[.nm]]$meta)
    }
  }
  to <- rxode2::rxUiDecompress(to)
  assign("linCmtCmt", .names, envir = to$meta)
  to
}

#' Read new data by the user's own compartment numbers
#'
#' The fit's own data (`fit$origData`) have the numbers of the ODE form already: `.linCmtAsOde()` marks them.
#' @param ui ui, perhaps with the note of `.linCmtOdeKeepCmt()`
#' @param est,data method and its data
#' @return list with the ui and the renumbered data, or `NULL`
#' @noRd
.linCmtOdeUserCmt <- function(ui, est, data) {
  .names <- ui$meta$linCmtCmt
  if (is.null(.names) || !is.data.frame(data) || isTRUE(attr(data, "linCmtOde"))) {
    return(NULL)
  }
  .new <- .linCmtRemapCmt(data, .names, .linCmtCarryCmtNames(ui))
  if (identical(.new, data)) {
    return(NULL)
  }
  # predict() and simulate() end in "rxSolve"
  if (est == "rxSolve") {
    return(list(ui = ui, data = .new))
  }
  if (!(est %in% .preProcessHooksSimulationEst)) {
    stop("name the compartments in the data: their numbers changed when linCmt() was solved as ODEs", call. = FALSE)
  }
  NULL
}

#' The ui that gives the conditional residuals of a fit
#'
#' They use the sensitivities to the etas, which a method such as saem did not
#' need for its estimates.
#' @param fit nlmixr2 fit
#' @return the fit's ui, or its ODE form
#' @noRd
.linCmtDoseTableUi <- function(fit) {
  .ui <- fit$ui
  if (rxode2::.rxLinNcmt(.ui)["numLin"] <= 0L || .uiIsMixedLinCmtOde(.ui)) {
    return(.ui)
  }
  .data <- fit$origData
  if (!is.data.frame(.data) || length(.linCmtDoseNoSens(.ui, "focei", .data)) == 0L) {
    return(.ui)
  }
  .ode <- try(rxode2::linToOde(.ui), silent = TRUE)
  if (inherits(.ode, "try-error") || !.linCmtOdeSameCmt(.ui, .ode)) {
    warning("CWRES and CPRED are not exact: no linCmt() sensitivity for an eta of a dose", call. = FALSE)
    return(.ui)
  }
  .ode
}

#' Solve a `linCmt()` model as ODEs when its dose has no `linCmt()` sensitivity
#'
#' Only where the `linCmt()` fit is known to be wrong: the estimation method
#' uses the sensitivity to a parameter of `f()`, `alag()`, `rate()` or `dur()`,
#' and `linCmt()` has none, or one that is wrong for the doses in the data.
#' The ODE translation has the exact event sensitivities
#' (`eventSens = "jump"`).  A model whose data name an endpoint by a number
#' that the translation would change keeps `linCmt()`, with a warning.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the translated ui and data, or `NULL` when nothing to do
#' @export
.uiApplyOdeLinCmtDose <- function(ui, est, data, control) {
  .user <- .linCmtOdeUserCmt(ui, est, data)
  if (!is.null(.user)) {
    return(.user)
  }
  if (!(est %in% .linCmtOdeEstFamily) || !is.data.frame(data)) {
    return(NULL)
  }
  # .preProcessLinCmtOde() translates a mixed model
  if (rxode2::.rxLinNcmt(ui)["numLin"] <= 0L || .uiIsMixedLinCmtOde(ui)) {
    return(NULL)
  }
  .ctl <- if (is.list(control)) control else list()
  .why <- .linCmtDoseNoSens(ui, est, data, .ctl)
  # finite differences of the doses serve the etas of the inner problem (not those of the linCmt() parameters)
  if (identical(.ctl$eventSens, "fd") && !(est %in% c(.linCmtNlmEstFamily, .linCmtDoseThetaFamily))) {
    .why <- .why[!(names(.why) %in% .linCmtDoseKind)]
  }
  if (length(.why) == 0L) {
    return(NULL)
  }
  .what <- paste0(
    sub("^(f|alag|rate|dur)$", "\\1()", sub("^lag$", "alag", names(.why))),
    " (",
    .why,
    ")",
    collapse = ", "
  )
  .wrong <- paste0("WRONG estimates, they can stay at their start: no exact linCmt() sensitivity for ", .what)
  .ode <- try(rxode2::linToOde(ui), silent = TRUE)
  .ok <- !inherits(.ode, "try-error")
  if (.ok && !.linCmtOdeSameCmt(ui, .ode, data)) {
    warning(
      .wrong,
      "; name the compartments in the data instead of numbering them, then the model is solved as ODEs",
      call. = FALSE
    )
    return(NULL)
  }
  .ret <- if (.ok) .linCmtAsOde(ui, data)
  if (is.null(.ret)) {
    warning(.wrong, "; write the model with d/dt()", call. = FALSE)
    return(NULL)
  }
  warning("linCmt() solved as ODEs: no exact linCmt() sensitivity for the estimated ", .what, call. = FALSE)
  .ret
}

preProcessHooksAdd(".uiApplyOdeLinCmtDose", .uiApplyOdeLinCmtDose)
