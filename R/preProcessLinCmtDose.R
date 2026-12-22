# Estimated dosing parameters of a linCmt() compartment.
#
# The event ("jump") sensitivities of f(), alag(), rate() and dur() live in the
# sensitivity states of the ODE compartments.  A linCmt() compartment has none:
# the inner model has closed-form terms for the etas of alag() and f()
# (foceiLinCmtAlagSens.R, foceiLinCmtCarryEvent.R), right for some doses only.
#
# The rule: linCmt() stays only when each sensitivity the estimation method
# uses is one of those, for doses they are exact for.  Everything else, also
# what is merely unknown, is solved as ODEs, which have every sensitivity.

#' Dosing modifiers of a model and the names they depend on
#'
#' Follows the assignments of the model from `f()`, `alag()`, `rate()` and
#' `dur()` back to the names that are not assigned in the model.
#' @param ui rxode2 ui
#' @return named list with, for each of `"f"`, `"lag"`, `"rate"` and `"dur"`
#'   in the model, the names (parameters, covariates, `time`, ...)
#' @noRd
.linCmtDoseDepends <- function(ui) {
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
      # functions too: tad(), podo(), ... change from dose to dose
      .vars <- c(all.names(e[[3]]), .cond)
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
      .cond <- c(.cond, all.names(e[[2]]))
    }
    for (.x in as.list(e)[-1L]) {
      .walk(.x, .cond)
    }
  }
  for (.e in ui$lstExpr) {
    .walk(.e)
  }
  lapply(.dose, function(vars) {
    repeat {
      .new <- union(vars, unlist(.dep[intersect(vars, names(.dep))]))
      if (length(.new) == length(vars)) {
        return(setdiff(vars, names(.dep)))
      }
      vars <- .new
    }
  })
}

#' Functions of a dosing expression that only depend on their arguments
#' @noRd
.linCmtDosePureFun <- c(
  c("(", "{", "+", "-", "*", "/", "^", "**", "exp", "log", "log10", "log2", "log1p", "expm1", "sqrt", "abs"),
  c("pi", "expit", "logit", "probit", "probitInv", "pnorm", "phi", "tanh", "min", "max"),
  c("==", "!=", "<", "<=", ">", ">=", "&&", "||", "&", "|", "!", "if")
)

#' Estimated parameters a method takes d(prediction)/d(parameter) of
#'
#' Only a method known not to use a sensitivity leaves its parameters out.
#' @param ui rxode2 ui
#' @param est estimation method
#' @param control control list of the fit
#' @return list with the names `theta` and `eta`
#' @noRd
.linCmtDoseSensPars <- function(ui, est, control) {
  .ini <- ui$iniDf
  # individual values are estimated for an eta with a fixed variance too
  .eta <- .ini$name[!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2]
  .theta <- .ini$name[!is.na(.ini$ntheta) & is.na(.ini$err) & !(.ini$fix %in% TRUE)]
  .ctl <- if (is.list(control)) control else list()
  if (est %in% .linCmtNlmEstFamily) {
    return(list(theta = if (.linCmtDoseNlmGrad(est, .ctl)) .theta, eta = NULL))
  }
  if (est == "saem") {
    # only the Newton step of the thetas without an eta
    .newton <- (is.null(.ctl$nonMuThetaOpt) || "newton" %in% .ctl$nonMuThetaOpt) &&
      (is.null(.ctl$nonMuTheta) || "regress" %in% .ctl$nonMuTheta)
    # a mu-referenced theta that is also used without its eta counts as well
    .mu <- setdiff(ui$muRefDataFrame$theta, .muRefSharedMu(ui))
    return(list(theta = if (.newton) setdiff(.theta, .mu), eta = NULL))
  }
  if (est %in% .linCmtDoseEmFamily) {
    # a mu-referenced theta moves with its eta
    .theta <- intersect(.theta, .ini$name[match(.impmapEstTheta(ui)$struct, .ini$ntheta)])
  } else if (est %in% .linCmtDoseFdFamily && !isTRUE(.ctl$fast)) {
    # the outer gradient is differenced
    .theta <- NULL
  }
  list(theta = .theta, eta = .eta)
}

#' Methods that update a theta without an eta from the theta-sensitivity model
#' @noRd
.linCmtDoseEmFamily <- c("impmap", "imp", "its", "qrpem", "vae", "npag", "npb", "emvi", "fbvi")

#' Methods with a differenced outer gradient unless `fast = TRUE`
#' @noRd
.linCmtDoseFdFamily <- c("focei", "foce", "focep", "fo", "foi", "laplace", "agq", "posthoc")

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
#'   `"inf"` (an infusion), `"evid2"` and `"other"`: every other record
#'   (steady-state infusion, `ss = 2`, reset, replace, multiply, turning a
#'   compartment off), what cannot be read, and data that is no data.frame
#' @noRd
.linCmtDoseKinds <- function(data) {
  if (!is.data.frame(data)) {
    return("other")
  }
  data <- as.data.frame(data)
  names(data) <- tolower(names(data))
  .bad <- rep(FALSE, nrow(data))
  .col <- function(n) {
    if (!(n %in% names(data))) {
      return(rep(0, nrow(data)))
    }
    .txt <- trimws(as.character(data[[n]]))
    .v <- suppressWarnings(as.numeric(.txt))
    .bad <<- .bad | (is.na(.v) & !(.txt %in% c(NA, "", ".", "NA")))
    .v[is.na(.v)] <- 0
    .v
  }
  .evid <- if ("evid" %in% names(data)) .col("evid") else as.numeric(.col("amt") != 0)
  .rate <- .col("rate") != 0 | .col("dur") != 0
  .ss <- .col("ss")
  # classic: the last two digits are 1 (a dose) or 10 (steady state), the
  # ten thousands 0 (bolus), 1, 2 (rate or duration in the data), 6 to 9 (modeled)
  .cl <- .evid >= 100
  .flag <- .evid %% 100
  .inf <- ifelse(.cl, (.evid %/% 10000) %% 10, 0)
  .dose <- (.evid == 1 | (.cl & .flag %in% c(1, 10))) & .inf %in% c(0, 1, 2, 6:9)
  .rate <- .rate | .inf != 0
  .ss <- ifelse(.cl & .flag == 10, 1, .ss)
  .off <- "cmt" %in% names(data) & startsWith(as.character(if ("cmt" %in% names(data)) data$cmt else .evid), "-")
  .kind <- ifelse(
    .dose,
    ifelse(.ss == 0, ifelse(.rate, "inf", "bolus"), ifelse(.ss == 1 & !.rate, "ss", "other")),
    ifelse(.evid == 0, "none", ifelse(.evid == 2, "evid2", "other"))
  )
  .kind[.bad | (.off %in% TRUE & .evid != 0)] <- "other"
  setdiff(unique(.kind), "none")
}

#' Do the closed-form terms cover f() or alag() for this model and data?
#'
#' @param ui rxode2 ui
#' @param mod `"f"` or `"lag"`
#' @param eta names of the etas in it
#' @param depends names it depends on, `.linCmtDoseDepends()`
#' @param data the fit's data
#' @param control control list of the fit
#' @return `NULL` when they do, else the reason, for the warning
#' @noRd
.linCmtDoseUncovered <- function(ui, mod, eta, depends, data, control) {
  .covs <- ui$allCovs
  .kinds <- .linCmtDoseKinds(data)
  .time <- intersect(unlist(lapply(ui$lstExpr, all.names)), c("t", "time", "tad", "tafd", "tlast", "podo", "dosenum"))
  if (length(.time) > 0L || length(setdiff(depends, c(ui$iniDf$name, .covs, .linCmtDosePureFun))) > 0L) {
    return("it may change between doses")
  }
  # an infusion given by its rate changes its length with f(), not its height;
  # the f() term of a steady-state bolus is off by about 1e-3 in the etas
  if (length(setdiff(.kinds, c("bolus", "evid2", if (mod == "lag") c("ss", "inf")))) > 0L) {
    return("infusions, steady state or resets in the data")
  }
  if (length(.covs) == 0L || !.linCmtCarryMayVary(.covs, data)) {
    .s <- ui$foceiEtaS
    .etaVars <- paste0("ETA_", seq_len(.s$..maxEta), "_")
    .has <- names(attr(.rxFoceiLinCmtEventPredExtra(list(ui), .s, .etaVars), "callExtra"))
    .ok <- !is.null(.rxFoceiLinCmtEventCall(.s, get("rx_pred_", envir = .s))) &&
      all(paste0("ETA_", ui$iniDf$neta1[match(eta, ui$iniDf$name)], "_") %in% .has)
    return(if (!.ok) "a prediction that is not one linCmt() call")
  }
  # a covariate changes within a subject: the sensitivity carry, bolus doses only
  if (identical(control$linCmtSensCarry, "none")) {
    return(NULL)
  }
  if (isTRUE(control$fast)) {
    return("a covariate changes within a subject, with fast = TRUE")
  }
  if (length(setdiff(.kinds, "bolus")) > 0L) {
    return("a covariate changes within a subject, and doses are not all plain boluses")
  }
  .carry <- if (is.null(control$linCmtSensCarry)) "auto" else control$linCmtSensCarry
  if (!.rxFoceiLinCmtCarryOn(.carry, control$rxControl$covsInterpolation)) {
    return("a covariate changes within a subject")
  }
  .pairs <- .foceiLinCmtCarryPairs(ui)
  .d <- .pairs[[if (mod == "f") "fD" else "lagD"]]
  .has <- .pairs$etaName[!is.na(.d)]
  if (
    !isTRUE(attr(.pairs, "modelOk")) ||
      !all(eta %in% .has) ||
      !is.null(.rxFoceiCarryJumpDataProblem(.pairs, data, attr(.pairs, "oral0")))
  ) {
    return("a covariate changes within a subject")
  }
  NULL
}

#' The dosing modifiers that need the ODE form, with the reason
#' @inheritParams .linCmtDoseSensPars
#' @param data the fit's data
#' @return named character, reason by modifier (`"f"`, `"lag"`, `"rate"`,
#'   `"dur"`)
#' @noRd
.linCmtDoseNoSens <- function(ui, est, data, control = list()) {
  .dep <- .linCmtDoseDepends(ui)
  if (length(.dep) == 0L) {
    return(character(0))
  }
  .par <- .linCmtDoseSensPars(ui, est, control)
  # with fast = TRUE only the outer gradient of focei was right, and for alag() only
  .fastOk <- est == "focei" && isTRUE(control$fast)
  .why <- lapply(stats::setNames(names(.dep), names(.dep)), function(.mod) {
    .theta <- intersect(.dep[[.mod]], .par$theta)
    .eta <- intersect(.dep[[.mod]], .par$eta)
    if (length(.theta) + length(.eta) == 0L) {
      return(NULL)
    }
    if (.mod %in% c("rate", "dur")) {
      return("linCmt() has none")
    }
    if (length(.theta) > 0L && !(.fastOk && .mod == "lag")) {
      return(paste0("linCmt() has none for '", .theta[1], "'"))
    }
    tryCatch(
      .linCmtDoseUncovered(ui, .mod, .eta, .dep[[.mod]], data, control),
      error = function(e) "the linCmt() terms could not be checked"
    )
  })
  unlist(.why[!vapply(.why, is.null, logical(1))])
}

#' Solve a `linCmt()` model as ODEs when a dose has no `linCmt()` sensitivity
#'
#' The model keeps `linCmt()` only when every sensitivity to a parameter of
#' `f()`, `alag()`, `rate()` or `dur()` that the estimation method uses is one
#' `linCmt()` has for the doses in the data; otherwise the fit would go on
#' with a sensitivity that is 0, wrong or `NA`.  The ODE translation has the
#' exact event sensitivities (`eventSens = "jump"`).  The model keeps `linCmt()`
#' in the FOCEi family with `eventSens = "fd"` and `fast = FALSE`, and with
#' `linCmtSensCarry = "none"` where only the sensitivity carry is missing.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the translated ui and renumbered data, or `NULL` when
#'   nothing to do
#' @export
.uiApplyOdeLinCmtDose <- function(ui, est, data, control) {
  if (!(est %in% c(.linCmtOdeEstFamily, "saem"))) {
    return(NULL)
  }
  # .preProcessLinCmtOde() translates a mixed model
  if (rxode2::.rxLinNcmt(ui)["numLin"] <= 0L || .uiIsMixedLinCmtOde(ui)) {
    return(NULL)
  }
  .ctl <- if (is.list(control)) control else list()
  # finite differences of the etas' doses serve the inner problem only
  .fd <- identical(.ctl$eventSens, "fd") && est %in% .linCmtDoseFdFamily && !isTRUE(.ctl$fast)
  if (.fd) {
    return(NULL)
  }
  .why <- .linCmtDoseNoSens(ui, est, data, .ctl)
  if (length(.why) == 0L) {
    return(NULL)
  }
  .what <- paste0(sub("^lag$", "alag", names(.why)), "() (", .why, ")", collapse = ", ")
  .ret <- .linCmtAsOde(ui, data)
  if (is.null(.ret)) {
    warning(
      "no exact linCmt() sensitivity for the estimated ",
      .what,
      ", and no ODE form: check the fit",
      call. = FALSE
    )
    return(NULL)
  }
  warning("linCmt() solved as ODEs: no exact linCmt() sensitivity for the estimated ", .what, call. = FALSE)
  .ret
}

preProcessHooksAdd(".uiApplyOdeLinCmtDose", .uiApplyOdeLinCmtDose)
