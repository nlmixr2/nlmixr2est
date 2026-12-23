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

#' Dosing modifiers of a model and the names they depend on
#'
#' Follows the assignments of the model from `f()`, `alag()`, `rate()` and
#' `dur()` back to the names that are not assigned in the model.
#' @param ui rxode2 ui
#' @return named list with, for each of `"f"`, `"lag"`, `"rate"` and `"dur"`
#'   in the model, the names (parameters, covariates, `time`, ...); attribute
#'   `"cmt"` has the compartments in the same way
#' @noRd
.linCmtDoseDepends <- function(ui) {
  .kind <- c(f = "f", F = "f", alag = "lag", lag = "lag", rate = "rate", dur = "dur")
  .dep <- list()
  .dose <- list()
  .cmt <- list()
  .walk <- function(e, .cond = character(0)) {
    if (!is.call(e)) {
      return(invisible(NULL))
    }
    .op <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (.op %in% c("<-", "=", "~") && length(e) == 3L) {
      .lhs <- e[[2]]
      # functions too: tad(), podo(), ...
      .vars <- c(all.names(e[[3]]), .cond)
      if (is.name(.lhs)) {
        .n <- as.character(.lhs)
        .dep[[.n]] <<- union(.dep[[.n]], .vars)
      } else if (is.call(.lhs) && as.character(.lhs[[1]])[1] %in% names(.kind)) {
        .n <- .kind[[as.character(.lhs[[1]])[1]]]
        .dose[[.n]] <<- union(.dose[[.n]], .vars)
        .cmt[[.n]] <<- union(.cmt[[.n]], as.character(.lhs[[2]]))
      }
      return(invisible(NULL))
    }
    if (.op == "if") {
      .cond <- c(.cond, all.names(e[[2]]))
    }
    for (.x in as.list(e)[-1L]) {
      .walk(.x, .cond)
    }
  }
  for (.e in ui$lstExpr) {
    .walk(.e)
  }
  .ret <- lapply(.dose, function(vars) {
    repeat {
      .new <- union(vars, unlist(.dep[intersect(vars, names(.dep))]))
      if (length(.new) == length(vars)) {
        return(setdiff(vars, names(.dep)))
      }
      vars <- .new
    }
  })
  attr(.ret, "cmt") <- .cmt
  .ret
}

#' Methods that move a theta without an eta along the theta-sensitivity model
#' @noRd
.linCmtDoseThetaFamily <- c("impmap", "imp", "its", "qrpem", "npag", "npb", "emvi", "fbvi")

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
  # the inner pass of vae, emvi and fbvi has no event sensitivities, so their ODE form would not have them either
  .inner <- est %in% setdiff(.linCmtFoceiEstFamily, c("vae", "emvi", "fbvi"))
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
#' @return logical
#' @noRd
.linCmtDoseLagServed <- function(ui, data = NULL) {
  .served <- get0(".foceiLinCmtLagServed", mode = "function")
  if (is.null(.served)) {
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
#'
#' From the `evid`, `rate`, `dur` and `ss` columns, or from the classic event
#' ids (100 and up), which carry them in the id.
#' @param data the fit's data
#' @return character, a subset of `"bolus"`, `"ss"` (a steady-state bolus),
#'   `"inf"` (an infusion), `"evid2"` and `"other"` (steady-state infusion,
#'   `ss = 2`, reset, replace, multiply)
#' @noRd
.linCmtDoseKinds <- function(data) {
  data <- as.data.frame(data)
  names(data) <- tolower(names(data))
  .col <- function(n) {
    if (!(n %in% names(data))) {
      return(rep(0, nrow(data)))
    }
    .v <- suppressWarnings(as.numeric(as.character(data[[n]])))
    .v[is.na(.v)] <- 0
    .v
  }
  .evid <- if ("evid" %in% names(data)) .col("evid") else as.numeric(.col("amt") != 0)
  # classic: the last two digits are 1 (a dose), 10, 20 or 40 (steady state), the ten
  # thousands 1, 2 (rate or duration in the data), 6 to 9 (modeled), 4, 5 (replace, multiply)
  .cl <- .evid >= 100
  .how <- ifelse(.cl, (.evid %/% 10000) %% 10, 0)
  .ss <- ifelse(.cl, c(`10` = 1, `20` = 2, `40` = 2)[as.character(.evid %% 100)], .col("ss"))
  .ss[is.na(.ss)] <- 0
  .inf <- .col("rate") != 0 | .col("dur") != 0 | .how %in% c(1, 2, 6:9)
  .kind <- ifelse(.inf, "inf", "bolus")
  .kind[.ss == 1 & !.inf] <- "ss"
  .kind[(.ss != 0 & .inf) | .ss == 2 | .how %in% 4:5 | .evid %in% 3:6] <- "other"
  .kind[.evid == 2] <- "evid2"
  unique(.kind[.evid %in% 1:6 | (.cl & .evid %% 100 %in% c(1, 10, 20, 40))])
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
  if (mod == "lag" && any(depends %in% c(.varies, "t", "time", "tad", "tafd", "podo"))) {
    return("it changes between doses")
  }
  # an output other than the one linCmt() call has no term (its etas stayed at 0)
  .s <- ui$foceiEtaS
  .has <- attr(.rxFoceiLinCmtEventPredExtra(list(ui), .s, paste0("ETA_", seq_len(.s$..maxEta), "_")), "callExtra")
  if (!all(paste0("ETA_", ui$iniDf$neta1[match(eta, ui$iniDf$name)], "_") %in% names(.has))) {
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
  .etas <- ui$iniDf$name[!is.na(ui$iniDf$neta1)]
  if (est %in% c("emvi", "fbvi") && any(unlist(.dep) %in% .etas)) {
    # their ODE form has no gradient for the eta (yet)
    return(NULL)
  }
  .served <- .linCmtDoseLagServed(ui, data)
  .fast <- isTRUE(control$fast) && !(.served && est %in% c("focei", "foce", "focep")) && length(.par$inner) > 0L
  .why <- lapply(stats::setNames(names(.dep), names(.dep)), function(.mod) {
    .theta <- intersect(.dep[[.mod]], .par$theta)
    .eta <- intersect(.dep[[.mod]], .par$eta)
    if (length(.theta) > 0L && !(.mod == "lag" && .served)) {
      return(paste0("linCmt() has none for '", .theta[1], "'"))
    }
    if (.mod == "lag" && .fast && any(.dep[[.mod]] %in% .par$inner)) {
      .wrong <- .linCmtDoseWrongFast(ui, attr(.dep, "cmt")[[.mod]], data)
      if (!is.null(.wrong)) {
        return(.wrong)
      }
    }
    if (length(.eta) == 0L) {
      return(NULL)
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
  if (is.null(data)) {
    return(nrow(from$predDf) == 1L || identical(from$predDf$cmt, to$predDf$cmt))
  }
  identical(.linCmtCarryRemapCmt(data, from, to), data)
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
  .ode <- try(rxode2::linToOde(ui), silent = TRUE)
  .ok <- !inherits(.ode, "try-error")
  if (.ok && !.linCmtOdeSameCmt(ui, .ode, data)) {
    warning(
      "wrong linCmt() sensitivity for the estimated ",
      .what,
      "; name the compartments in the data (not numbers) to have it solved as ODEs",
      call. = FALSE
    )
    return(NULL)
  }
  .ret <- if (.ok) .linCmtAsOde(ui, data)
  if (is.null(.ret)) {
    warning("wrong linCmt() sensitivity for the estimated ", .what, ", and no ODE form", call. = FALSE)
    return(NULL)
  }
  warning("linCmt() solved as ODEs: no exact linCmt() sensitivity for the estimated ", .what, call. = FALSE)
  .ret
}

preProcessHooksAdd(".uiApplyOdeLinCmtDose", .uiApplyOdeLinCmtDose)
