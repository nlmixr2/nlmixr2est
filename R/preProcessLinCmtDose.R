# Estimated dosing parameters of a linCmt() compartment.
#
# The event ("jump") sensitivities of f(), alag(), rate() and dur() live in the
# sensitivity states of the ODE compartments.  A linCmt() compartment has none:
# the inner model has closed-form terms for the etas of alag() and f()
# (foceiLinCmtAlagSens.R, foceiLinCmtCarryEvent.R), right for some doses only.
#
# A model is solved as ODEs only for a combination of method, dosing parameter
# and doses that linCmt() was shown to fit wrongly (test-lincmt-dose-ode.R);
# every other model keeps linCmt().  est = "saem" keeps it too: only its Newton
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
  .est <- !(.ini$fix %in% TRUE) & is.na(.ini$err)
  list(theta = .theta, eta = .eta, inner = if (.inner) .ini$name[.est])
}

#' Does this build differentiate the estimated lag of the `linCmt()` doses?
#'
#' True once nlmixr2est carries the lag as a `linCmtB()` argument, the
#' installed rxode2 has its derivative and the model qualifies (one lag that is
#' constant within a subject); such a lag needs no ODE form.
#' @param ui rxode2 ui
#' @param data the fit's data, for the covariates that are constant within a
#'   subject, or `NULL` when the ui's control has them
#' @param est,control estimation method and its control list
#' @return logical
#' @noRd
.linCmtDoseLagServed <- function(ui, data = NULL, est = "", control = list()) {
  .served <- get0(".foceiLinCmtLagServed", mode = "function")
  # the inner model of a method that puts the thetas on it does not have the lag
  .fused <- isTRUE(control$combSens) ||
    est %in% .npEstFamily ||
    (est %in% c("impmap", "imp", "its", "qrpem") && is.null(control$combSens) && !.impmapThetaSensDensityOk(ui))
  if (is.null(.served) || .fused) {
    return(FALSE)
  }
  .note <- get0(".foceiNoteConstCovs", mode = "function")
  if (!is.null(.note) && !is.null(data)) {
    # a copy: the note is kept in the control of the ui
    ui <- rxode2::rxUiDecompress(rxode2::rxUiCompress(ui))
    .note(ui, data)
  }
  isTRUE(.served(ui))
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

#' Are the closed-form terms wrong for the etas of f() or alag()?
#'
#' @param ui rxode2 ui
#' @param mod `"f"` or `"lag"`
#' @param eta names of the etas in it
#' @param depends names it depends on, `.linCmtDoseDepends()`
#' @param data the fit's data
#' @param control control list of the fit
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseWrongEta <- function(ui, mod, eta, depends, data, control) {
  .kinds <- .linCmtDoseKinds(data)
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
  if (nrow(.row) == 0L) {
    return(NULL)
  }
  if (any(.kinds != "bolus") || !is.null(.rxFoceiCarryJumpDataProblem(.pairs, data, attr(.pairs, "oral0")))) {
    return("a covariate changes within a subject")
  }
  NULL
}

#' Why the `linCmt()` sensitivities by direction do not serve the etas of a dose parameter
#'
#' With the capability `"doseDirs"` of rxode2lincmt ([.rxFoceiLinCmtDoseDirs()]) the inner model reads the exact
#' derivative of every dose parameter, whatever compartment the doses go into.  What is left is a derivative taken on
#' another row than the solve's own: a covariate that changes between a dose and its landing, or during its infusion;
#' and the eta carry of the other parameters, which does not follow steady-state records.  A log-density
#' (`llik`) reads `linCmt()` twice per record, after which a lagged infusion at steady state has no value; its Hessian
#' takes differences, which one infusion ending at the record of an `ss = 2` one makes meaningless.
#' @inheritParams .linCmtDoseWrongEta
#' @param lagged does the model have a lag, estimated or not?
#' @param llik is the inner model a log-density (`.linCmtDoseLlik()`)?
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseDirsWhy <- function(ui, mod, eta, depends, data, lagged, llik) {
  .d <- .rxFoceiCarryPlainEvid(data)
  .d <- .d[.d$EVID != 0, ]
  .inf <- .d$RATE != 0
  .ss <- .d$SS != 0
  # reset, replace and multiply are followed; not a compartment turned off, SS = 3 and an unknown classic id
  .off <- "CMT" %in% names(.d) && any(startsWith(as.character(.d$CMT), "-"), na.rm = TRUE)
  if (any(!(.d$EVID %in% 1:6)) || any(.d$SS == 3) || .off) {
    return("a compartment turned off or an unusual dose record in the data")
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
  .varies <- c("t", "time", "tad", "tafd", "podo", .cov)
  .own <- any(depends %in% .varies)
  .slot <- any(.linCmtDoseSlotNames(.extra) %in% .varies)
  if ((.own && (mod != "f" || any(.inf | .ss))) || (.slot && (mod != "f" || any(.ss)))) {
    return("a covariate changes within a subject")
  }
  # f() beside a changing parameter goes through the eta carry, which follows doses into its own compartment
  .pairs <- if (.slot) .foceiLinCmtCarryPairs(ui)
  .row <- .pairs[.pairs$etaName %in% eta & !is.na(.pairs$fD), ]
  if (!is.null(.row) && !is.null(.rxFoceiCarryJumpDataProblem(.row, data, attr(.pairs, "oral0")))) {
    return("a covariate changes within a subject")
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
  .tape <- get0(".foceiLinCmtTapeWhy", mode = "function")
  .why <- if (!is.null(.tape)) {
    # a copy: the note is kept in the control of the ui
    ui <- rxode2::rxUiDecompress(rxode2::rxUiCompress(ui))
    .foceiNoteConstCovs(ui, data)
    .tape(ui, control, data)
  }
  if (is.null(.tape) || (is.character(.why) && !is.na(.why))) "fast = TRUE needs its analytic gradient"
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
#' @noRd
.linCmtDoseCallExtra <- function(ui) {
  .s <- ui$foceiEtaS
  .rxFoceiLinCmtEventPredExtra(list(ui), .s, paste0("ETA_", seq_len(.s$..maxEta), "_"))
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
  unique(unlist(lapply(9:15, function(.k) all.names(str2lang(.foceiEcSe(.a[[.k]]))))))
}

#' Is the analytic outer gradient (`fast = TRUE`) wrong for an estimated alag()?
#'
#' @param ui rxode2 ui
#' @param cmt compartments with a lag
#' @param data the fit's data
#' @return the reason, for the warning, or `NULL`
#' @noRd
.linCmtDoseWrongFast <- function(ui, cmt, data) {
  .dose <- .rxFoceiCarryDoseRows(data)
  .oral <- as.integer("depot" %in% rxode2::rxModelVars(ui)$state)
  if (!is.null(.dose) && (length(cmt) != 1L || !.rxFoceiCarryDoseCmtOk(.dose, cmt, .oral))) {
    return("fast = TRUE with doses outside its compartment")
  }
  NULL
}

#' The dosing modifiers `linCmt()` fits wrongly, with the reason
#' @inheritParams .linCmtDoseSensPars
#' @param data the fit's data
#' @return named character, reason by modifier (`"f"`, `"lag"`, `"rate"`,
#'   `"dur"`)
#' @noRd
.linCmtDoseNoSens <- function(ui, est, data, control = list()) {
  .dep <- .linCmtDoseDepends(ui)
  .par <- .linCmtDoseSensPars(ui, est, control)
  .served <- .linCmtDoseLagServed(ui, data, est, control)
  .fast <- isTRUE(control$fast) && !(.served && est %in% c("focei", "foce", "focep")) && length(.par$inner) > 0L
  .dirs <- .rxFoceiLinCmtDoseDirs()
  .llik <- .linCmtDoseLlik(ui, est, control)
  .noOuter <- if (.dirs && .fast) .linCmtDoseNoOuter(ui, data, control)
  .why <- lapply(stats::setNames(names(.dep), names(.dep)), function(.mod) {
    .theta <- intersect(.dep[[.mod]], .par$theta)
    .eta <- intersect(.dep[[.mod]], .par$eta)
    if (length(.theta) > 0L && !(.mod == "lag" && .served)) {
      return(paste0("linCmt() has none for '", .theta[1], "'"))
    }
    if (.mod == "lag" && .fast && !(.dirs && is.null(.noOuter)) && any(.dep[[.mod]] %in% .par$inner)) {
      .wrong <- .linCmtDoseWrongFast(ui, attr(.dep, "cmt")[[.mod]], data)
      if (!is.null(.wrong)) {
        return(.wrong)
      }
    }
    if (length(.eta) == 0L) {
      return(NULL)
    }
    if (!is.null(.noOuter)) {
      return(.noOuter)
    }
    if (.dirs) {
      return(.linCmtDoseDirsWhy(ui, .mod, .eta, .dep[[.mod]], data, "lag" %in% names(.dep), .llik))
    }
    if (.mod %in% c("rate", "dur")) {
      return("linCmt() has none")
    }
    .linCmtDoseWrongEta(ui, .mod, .eta, .dep[[.mod]], data, control)
  })
  unlist(.why[!vapply(.why, is.null, logical(1))])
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
  # finite differences of the doses serve the etas of the inner problem
  if (
    length(.why) == 0L ||
      (identical(.ctl$eventSens, "fd") && !(est %in% c(.linCmtNlmEstFamily, .linCmtDoseThetaFamily)))
  ) {
    return(NULL)
  }
  .what <- paste0(sub("^lag$", "alag", names(.why)), "() (", .why, ")", collapse = ", ")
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
