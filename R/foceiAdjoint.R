#' An rxode2 function that older rxode2 versions lack, or `NULL`
#'
#' The adjoint routes call rxode2 internals that only a recent rxode2 has; looking
#' them up by name lets the package load, check and fit without them.
#' @param name function name in the rxode2 namespace
#' @return the function, or `NULL`
#' @noRd
.nmRxFun <- function(name) {
  get0(name, envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
}

#' Does the installed rxode2 carry the seeded discrete adjoint the routes need?
#'
#' The seeded sweep (`.rxAdjointSeeded()`) and the companion expansion
#' (`.rxAdjointExpand(vjp =)`); an older rxode2 keeps every fit on its own gradient.
#' @return logical
#' @noRd
.foceiAdjointRxOk <- function() {
  .expand <- .nmRxFun(".rxAdjointExpand")
  !is.null(.nmRxFun(".rxAdjointSeeded")) && !is.null(.nmRxFun(".rxSetErrNeq")) &&
    !is.null(.expand) &&
    all(c("vjp", "hvp", "outputs") %in% names(formals(.expand)))
}

# rxode2 methods with an exact seeded adjoint on every route (the explicit rk4s fill),
# then those whose adjoint is exact on some routes only (autos, the implicit-RK fills)
.foceiAdjointSNames <- c("dop853s", "dop5s", "rk4s", "eulers", "midpoints", "heuns", "rk3s", "rk43s",
  "ck54s", "bs32s", "vern65s", "vern76s", "dop87s", "dop54s", "vern98s", "f78s", "f45s", "t54s", "pp54s",
  "pp54bs", "bs54s", "ss54s", "dp65s", "c65s", "tp64s", "v65rs", "dverk65s", "tf65s", "tp75s", "v76rs",
  "ss76s", "v78s", "dverk78s", "dp85s", "tp86s", "v87es", "v87rs", "ev87s", "k87s", "v89s", "t98as",
  "v98rs", "s98s", "c108s", "b109s", "s1110as", "o129s")
.foceiAdjointSNamesAuto <- c("autos", "radauiia5s", "sdirk43s", "gauss6s", "iiic6s", "geng5s", "backwardEulers",
  "ros4s")
.foceiAdjointSCodes <- new.env(parent = emptyenv())

#' The seeded-adjoint (`s`) method an adjoint fit solves a base ODE method with
#'
#' The method itself when it is one of `.foceiAdjointSNames`, else its `s` variant
#' (base + 200) when that is one.  liblsoda and lsoda take `dop853s`.  Any other method
#' has none: NA.  Names the installed rxode2 does not know are left out.
#' @param method integer method (`rxControl()$method`)
#' @return integer s-method, or NA_integer_
#' @noRd
.foceiAdjointSMethod <- function(method) {
  .codes <- .foceiAdjointSCodes$codes
  if (is.null(.codes)) {
    .codes <- vapply(c(.foceiAdjointSNames, .foceiAdjointSNamesAuto), function(.m) {
      tryCatch(as.integer(rxode2::odeMethodToInt(.m)), error = function(e) NA_integer_)
    }, integer(1))
    .codes <- .codes[!is.na(.codes)]
    .foceiAdjointSCodes$codes <- .codes
  }
  method <- suppressWarnings(as.integer(method))
  if (length(method) != 1L || is.na(method)) return(NA_integer_)
  if (method %in% c(1L, 2L, 202L)) {
    return(if ("dop853s" %in% names(.codes)) .codes[["dop853s"]] else NA_integer_)
  }
  if (method %in% .codes) return(method)
  if (method < 200L && (method + 200L) %in% .codes) return(method + 200L)
  NA_integer_
}

#' The method's name as `odeMethodToInt()` lists it (messages)
#' @param method integer method
#' @return character
#' @noRd
.foceiMethodName <- function(method) {
  .m <- suppressWarnings(as.integer(method))
  if (length(method) == 1L && !is.null(names(method)) && nzchar(names(method))) return(names(method))
  .tab <- tryCatch(rxode2::odeMethodToInt(NULL), error = function(e) integer(0))
  .n <- names(.tab)[match(.m, .tab)]
  if (length(.n) != 1L || is.na(.n)) as.character(.m) else .n
}

#' Why `adjointGrad = TRUE` runs no adjoint route in this fit, from the control alone
#'
#' The reason names the first thing that rules it out: the installed rxode2, then the solve
#' method, then the route asked for (the first-order route has none yet).
#' @param rxControl the fit's `rxControl()`
#' @param order the fit's `adjointOrder`
#' @return list(why, method): the reason (NULL when none) and the method name the fit keeps
#' @noRd
.foceiAdjointDecline <- function(rxControl, order = 2L) {
  .m <- rxControl$method
  if (is.null(.m)) .m <- 2L
  .nm <- .foceiMethodName(.m)
  .why <- NULL
  if (!.foceiAdjointRxOk()) {
    .why <- "this rxode2 has no seeded discrete adjoint"
  } else if (is.na(.foceiAdjointSMethod(.m)) || isTRUE(rxControl$stiff2 > 0)) {
    if (isTRUE(rxControl$stiff2 > 0)) {
      .nm <- paste0(.nm, "+", .foceiMethodName(rxControl$stiff2))
      .why <- paste0("the AutoSwitch '", .nm, "' has no seeded discrete adjoint")
    } else {
      .why <- paste0("method '", .nm, "' has no seeded discrete adjoint")
    }
  } else if (!identical(as.integer(order), 2L)) {
    .why <- paste0(
      "this nlmixr2est has no first-order adjoint route (adjointOrder = 1L); ",
      "adjointOrder = 2L runs the order-2 one"
    )
  }
  list(why = .why, method = .nm)
}

#' Why an `adjointGrad = TRUE` fit runs no adjoint route, from the control and the model type
#'
#' [.foceiAdjointDecline()]'s reasons, then the fit shapes the order-2 route does not cover:
#' a gradient that is not the analytic one (`fast = FALSE`), FOCE, AGQ, an exact Laplace
#' (`ll()` endpoint) and the conditional determinant.  Known before any model is built.
#' @param ui model UI holding the fit's control
#' @return list(why, method), or NULL when `adjointGrad` is off or nothing rules the route out here
#' @noRd
.foceiAdjointUiWhy <- function(ui) {
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) return(NULL)
  .d <- .foceiAdjointDecline(rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl()),
    rxode2::rxGetControl(ui, "adjointOrder", 1L))
  if (is.null(.d$why)) {
    .what <- function(.w) paste0("this nlmixr2est's adjoint route does not cover ", .w)
    if (!isTRUE(rxode2::rxGetControl(ui, "fast", FALSE))) {
      .d$why <- "the adjoint gradient needs fast = TRUE"
    } else if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 0L)) > 0L) {
      .d$why <- .what("AGQ or Laplace (nAGQ > 0)")
    } else if (isTRUE(tryCatch(.foceiLLGradInScope(ui), error = function(e) FALSE))) {
      .d$why <- .what("an ll() endpoint (the exact Laplace)")
    } else if (as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) != 1L) {
      .d$why <- .what("FOCE")
    } else if (identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional")) {
      .d$why <- .what("detHessian = \"conditional\"")
    }
  }
  if (is.null(.d$why)) NULL else .d
}

#' Say once that an `adjointGrad = TRUE` fit runs no adjoint route
#'
#' The fit keeps the gradient `adjointGrad = FALSE` would use, on the method given.  Only
#' the reasons known from the control and the model type (`.foceiAdjointUiWhy()`); the model
#' and data shapes are said once the gradient setup is known (`.foceiAdjointUnswitch()`).
#' @param ui model UI holding the fit's control
#' @return invisibly the message, or NULL
#' @noRd
.foceiAdjointDeclineNote <- function(ui) {
  .d <- .foceiAdjointUiWhy(ui)
  if (is.null(.d)) return(invisible(NULL))
  .m <- sprintf("adjointGrad: %s; keeping the gradient adjointGrad = FALSE takes, on '%s'", .d$why, .d$method)
  .minfo(.m)
  invisible(.m)
}

#' Put the base ODE method back after a seeded-adjoint fit (#1496)
#'
#' The table, residual and prediction solves use models without the adjoint expansion and
#' the base method the user gave; the fit swapped it for its reversible variant
#' (`adjBaseMethod` holds it) after the models were built.
#' @param control the fit's control
#' @param env fit environment
#' @param ret fit result environment
#' @param ui the fit's ui, whose own control is restored as well
#' @return the control with the base method restored
#' @noRd
.foceiAdjointRestore <- function(control, env, ret, ui = NULL) {
  .foceiAdjointErrNeq(0L)
  .base <- NULL
  .uiCtl <- if (is.null(ui)) NULL else tryCatch(ui$control, error = function(e) NULL)
  for (.c in list(control, if (is.environment(env)) env$control, if (is.environment(ret)) ret$control, .uiCtl)) {
    if (!is.null(.c$adjBaseMethod)) .base <- .c$adjBaseMethod
  }
  if (is.null(.base)) return(control)
  # the ui's own control too: later solves and refits from fit$ui use the base method
  if (!is.null(ui)) {
    try({
      .rc <- rxode2::rxGetControl(ui, "rxControl", NULL)
      if (!is.null(.rc)) {
        .rc$method <- .base
        rxode2::rxAssignControlValue(ui, "rxControl", .rc)
      }
      rxode2::rxAssignControlValue(ui, "adjBaseMethod", NULL)
    }, silent = TRUE)
  }
  .fix <- function(.c) {
    if (!is.null(.c) && !is.null(.c$rxControl)) {
      .c$rxControl$method <- .base
      .c$adjBaseMethod <- NULL
    }
    .c
  }
  .fixIn <- function(.e, .n) if (is.environment(.e) && !is.null(.e[[.n]])) assign(.n, .fix(.e[[.n]]), envir = .e)
  .fixIn(env, "control")
  .fixIn(env, "foceiControl0")
  .fixIn(ret, "control")
  .fix(control)
}

#' States the adaptive step control covers in an adjoint fit (#1496)
#'
#' The longest block of states the inner model and the adjoint base both lead with (x,
#' then S_eta in the same order), so S_eta's truncation error is controlled too; at least
#' the model states.
#' @param inner inner model
#' @param adj the outer model's adjoint layout (`base`, `nBase`)
#' @param nx number of model ODE states
#' @return integer
#' @noRd
.foceiAdjointErrStates <- function(inner, adj, nx) {
  .st <- tryCatch(rxode2::rxModelVars(inner)$state, error = function(e) character(0))
  .st <- sub("^rx__sens_(.+)_BY_(ETA_[0-9]+_)__$", "rx_as_\\1_\\2", .st)
  .b <- as.character(adj$base)
  .n <- min(length(.st), length(.b))
  .k <- 0L
  if (.n > 0L) {
    .eq <- .st[seq_len(.n)] == .b[seq_len(.n)]
    .k <- if (all(.eq)) .n else which(!.eq)[1] - 1L
  }
  # the longest block both lead with; at least the model states
  as.integer(max(.k, nx))
}

#' Call an rxode2 function by name; an error when this rxode2 lacks it
#' @param name function name in the rxode2 namespace
#' @param ... its arguments
#' @return its value
#' @noRd
.nmRxCall <- function(name, ...) {
  .f <- .nmRxFun(name)
  if (is.null(.f)) stop("this rxode2 has no '", name, "'", call. = FALSE)
  .f(...)
}

#' Explicit-RK step-size control on the leading states only (#1496)
#'
#' Sets the states rxode2's adaptive `s` methods use for step-size control in the next
#' solve setup; `0` restores all states.  A no-op for an rxode2 without it.
#' @param n number of leading states the error norm covers
#' @return invisibly `NULL`
#' @noRd
.foceiAdjointErrNeq <- function(n) {
  .f <- .nmRxFun(".rxSetErrNeq")
  if (!is.null(.f)) .f(as.integer(n))
  invisible(NULL)
}

# why the last .foceiAdjointSplit() declined, for the one build-time message
# (.foceiAdjointUnswitch)
.foceiAdjointWhy <- new.env(parent = emptyenv())

.foceiAdjointNo <- function(why) {
  .foceiAdjointWhy$split <- why
  NULL
}

#' `THETA[n]`/`ETA[n]` -> `THETA_n_`/`ETA_n_` (rxFromSE() writes the bracket form)
#' @param txt character
#' @return character
#' @noRd
.foceiUnbracket <- function(txt) {
  gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", txt))
}

#' What the data say the adjoint build routes on (#1496)
#'
#' Replace / multiply / transit or compartment-off records act on a compartment's state but
#' not on its renamed eta tangents (`rx_as_*`, `rx__fwd_*`); steady-state doses are not
#' covered; the covariates that vary within a subject and whether they are interpolated
#' linearly decide what a dosing modifier may read.  Stored on the control before the model
#' is built, so the model bundle is keyed on them.
#' @param ui model UI
#' @param data the fit's data
#' @return list(evBad, tv, lin, ss), or NULL when the data cannot be read
#' @noRd
.foceiAdjointFacts <- function(ui, data) {
  .rd <- tryCatch(as.data.frame(data), error = function(e) NULL)
  if (is.null(.rd)) return(NULL)
  .rc <- .rd
  names(.rd) <- toupper(names(.rd))
  .evid <- if ("EVID" %in% names(.rd)) suppressWarnings(as.numeric(.rd[["EVID"]])) else numeric(0)
  # classic rxode2 EVIDs (> 100) carry the dose kind in their digits: the 10000s replace (4)
  # / multiply (5), the last two compartment off (30) / steady state
  .cls <- !is.na(.evid) & .evid > 100
  .wh0 <- .evid[.cls] %% 100
  .whI <- (.evid[.cls] %/% 10000) %% 10
  .ss <- ("SS" %in% names(.rd) && any(.rd[["SS"]] > 0, na.rm = TRUE)) || any(.wh0 %in% c(9, 10, 19, 20, 40))
  .cmt <- if ("CMT" %in% names(.rd)) .rd[["CMT"]] else NULL
  .cmtOff <- any(.wh0 == 30) || !is.null(.cmt) && (if (is.numeric(.cmt)) any(.cmt < 0, na.rm = TRUE) else
    any(grepl("^\\s*-", as.character(.cmt))))
  names(.rc) <- .nmUpcaseNonCov(names(.rc), ui$covariates)
  .cv <- tryCatch(ui$allCovs, error = function(e) character(0))
  .cv <- .cv[.cv %in% names(.rc)]
  .id <- if ("ID" %in% names(.rc)) .rc$ID else rep(1L, nrow(.rc))
  .tv <- .cv[vapply(.cv, function(.c) {
    any(tapply(.rc[[.c]], .id, function(.v) length(unique(.v[!is.na(.v)])) > 1L))
  }, logical(1))]
  .interp <- rxode2::rxGetControl(ui, "rxControl", NULL)$covsInterpolation
  list(evBad = any(.evid %in% c(5, 6, 7)) || any(.whI %in% c(4, 5)) || .cmtOff, tv = sort(.tv),
    lin = identical(as.integer(.interp), 0L) || identical(.interp, "linear"), ss = .ss)
}

#' Adjoint-mode body of the augmented outer-gradient model (#1496)
#'
#' Renames the eta-sensitivity states (`rx__sens_<x>_BY_<eta>__`, and the second-order
#' `..._BY_<eta>_BY_<eta>__`) to adjoint base states `rx_as_<x>_<eta>[<eta>]`, expands the
#' model with rxode2's discrete adjoint over `adjTheta` (no output slots) and appends the
#' covector lhs: the partials of the kernel outputs (f, R, df/deta, dR/deta) wrt each base
#' state (`rx_cvy_<o>_<j>_`) and wrt each `adjTheta` (`rx_cvp_<o>_<p>_`).
#' @param modTxt augmented-model body (ODEs, dosing, sensitivities, ICs, outputs)
#' @param st base ODE states
#' @param mfDirs eta directions with integrated state sensitivities
#' @param adjTheta structural `THETA_n_` directions for the adjoint
#' @param dose dosing-modifier lines
#' @param pastLines delay() history lines
#' @param facts data facts (`.foceiAdjointFacts()`)
#' @param pkTimeRec the fit solves with `rxControl(nonmem = TRUE)`, where `rx_time_pk` is the
#'   record time, not `t`
#' @return list(text, base, outs, nBase, adjTheta, cvy, cvp, nOut), or a decline reason
#' @noRd
.foceiAdjointBody <- function(modTxt, st, mfDirs, adjTheta, dose, pastLines, facts = NULL,
                              pkTimeRec = FALSE) {
  if (length(pastLines)) return("delay() with the adjoint gradient")
  # rxS(pkTime = TRUE) loads `t` in a statement that reads no state as rx_time_pk, defined
  # (rx_time_pk~t) only in the generated model's prologue (.rxPkTimeToPrologue): every text
  # built from this body would read it as an undefined parameter, 0.  It is `t` unless the
  # fit solves with nonmem = TRUE (the record time, which the reverse sweep does not follow)
  .pkRe <- "(?<![A-Za-z0-9_.])rx_time_pk(?![A-Za-z0-9_.])"
  .pkL <- strsplit(modTxt, "\n", fixed = TRUE)[[1]]
  .pkL <- .pkL[!grepl("^\\s*rx_time_pk\\s*(~|=)\\s*t\\s*;?\\s*$", .pkL)]
  if (any(grepl(.pkRe, c(.pkL, dose), perl = TRUE))) {
    if (isTRUE(pkTimeRec)) {
      return("rxControl(nonmem = TRUE) with time in a statement that reads no state and the adjoint gradient")
    }
    modTxt <- gsub(.pkRe, "t", paste(.pkL, collapse = "\n"), perl = TRUE)
    dose <- gsub(.pkRe, "t", dose, perl = TRUE)
  }
  # the tangent names rx_as_<x>_<p>[<q>] carry no separator: a state ending in _ETA_<n>
  # (or _THETA_<n>) could name another state's higher-order tangent
  if (any(grepl("_(ETA|THETA)_[0-9]+_?$", st))) {
    return("a state name ending in _ETA_<n> or _THETA_<n> with the adjoint gradient")
  }
  # an eta in a dosing modifier moves the eta tangents at the dose (an S-jump the renamed
  # states do not get)
  .etaDose <- grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", dose) # (not THETA[n])
  if (any(.etaDose)) return("an eta in a dosing modifier with the adjoint gradient")
  # the jumps read the dosing modifiers' parameter derivatives once per subject and take the
  # right-hand side's explicit time dependence at a moving dose time as zero
  .re <- function(.v) paste0("(^|[^A-Za-z0-9_.])(", paste(.v, collapse = "|"), ")($|[^A-Za-z0-9_.])")
  .tFun <- c("t", "time", "rx_time_pk", "tad", "tafd", "tlast", "tfirst", "dose", "podo", "tad0", "tafd0", "tlast0",
    "tfirst0", "dose0", "podo0")
  .doseTxt <- sub("^[^=]*=", "", dose)
  if (any(grepl(.re(c(.tFun, facts$tv)), .doseTxt))) {
    return("a dosing modifier reading time or a time-varying covariate with the adjoint gradient")
  }
  .odeL <- grep("^\\s*d/dt\\(", strsplit(modTxt, "\n", fixed = TRUE)[[1]], value = TRUE)
  if (any(grepl("^\\s*(alag|lag)\\(", dose)) && any(grepl(.re(.tFun[-(1:3)]), .odeL))) {
    return("a dose-time function (tad(), tlast(), ...) with a modeled lag time and the adjoint gradient")
  }
  if (isTRUE(facts$evBad)) {
    return("replace, multiply, transit or compartment-off records with the adjoint gradient")
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .ren <- character(0)
  for (.x in st) {
    for (.p in mfDirs) {
      .ren[.sens(.x, .p)] <- paste0("rx_as_", .x, "_", .p)
      for (.q in mfDirs) .ren[.sens(.x, .p, .q)] <- paste0("rx_as_", .x, "_", .p, .q)
    }
  }
  # longest first: a first-order name is a prefix of no other, but keep it safe
  for (.o in names(.ren)[order(-nchar(names(.ren)))]) modTxt <- gsub(.o, .ren[[.o]], modTxt, fixed = TRUE)
  if (grepl("rx__sens_", modTxt, fixed = TRUE)) return("unrecognized sensitivity states for the adjoint gradient")
  .lines <- strsplit(modTxt, "\n", fixed = TRUE)[[1]]
  # the base: the model states, their eta sensitivities and the second-order ones (their
  # covectors are zero: no seed reads the second-order outputs; they only follow the solve)
  .dt <- sub("^\\s*d/dt\\(([^)]+)\\).*$", "\\1", grep("^\\s*d/dt\\(", .lines, value = TRUE))
  .b2 <- unlist(lapply(st, function(.x) {
    as.vector(outer(mfDirs, mfDirs, function(.p, .q) paste0("rx_as_", .x, "_", .p, .q)))
  }))
  .base <- c(st, paste0("rx_as_", rep(st, each = length(mfDirs)), "_", mfDirs), .b2[.b2 %in% .dt])
  .isOde <- grepl("^\\s*d/dt\\(", .lines)
  .isDose <- grepl("^\\s*(f|alag|lag|rate|dur)\\(", .lines)
  .isIc <- grepl("^\\s*[A-Za-z0-9_.]+\\(0\\)\\s*=", .lines)
  .isOut <- !(.isOde | .isDose | .isIc)
  # the base states' initial values go through the expansion, which adds their
  # lambda(t0)' dX0/dtheta term
  .icState <- sub("^\\s*([A-Za-z0-9_.]+)\\(0\\).*$", "\\1", .lines)
  .isIcBase <- .isIc & .icState %in% .base
  .rev <- c(.lines[.isOde], .lines[.isDose], .lines[.isIcBase])
  # an adjoint theta only in the outputs (a residual parameter) has no reverse term, only
  # its explicit one: declare it so the expansion takes it
  .thIn <- vapply(adjTheta, function(.t) {
    any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), .rev))
  }, logical(1))
  if (any(!.thIn)) .rev <- c(sprintf("param(%s)", paste(adjTheta[!.thIn], collapse = ", ")), .rev)
  # kernel outputs: f, R, then df/deta_k and dR/deta_k
  .outRhs <- function(.nm) {
    .l <- grep(paste0("^\\s*", .nm, "\\s*="), .lines[.isOut], value = TRUE)
    if (length(.l) == 0L) "0" else sub("^[^=]*=\\s*", "", .l[1])
  }
  .outs <- c("rx_predf_", "rx_rvarf_", paste0("rx_f1_", mfDirs), paste0("rx_rvar1_", mfDirs))
  .x <- rxode2::.rxAdjointExpand(rxode2::rxModelVars(paste(.rev, collapse = "\n")), adjTheta,
    slots = FALSE)
  if (!setequal(.x$st, .base)) return("adjoint base-state layout mismatch")
  .nm <- function(.k, .n) {
    sprintf("rx_%s_%d_%d_", .k, rep(seq_along(.outs) - 1L, each = .n), rep(seq_len(.n) - 1L, length(.outs)))
  }
  .cvy <- .nm("cvy", length(.x$st))
  .cvp <- .nm("cvp", length(adjTheta))
  .cov <- character(0)
  .vars <- c(.x$st, adjTheta)
  for (.o in seq_along(.outs)) {
    .rhs <- .outRhs(.outs[.o]) # rxToSE() takes its argument unevaluated
    .se <- symengine::S(rxode2::rxToSE(.rhs))
    for (.v in .vars) {
      .d <- symengine::D(.se, symengine::S(.v)) # rxFromSE() takes its argument unevaluated
      # a literal 0 skips rxFromSE() (which would give "0")
      .cov <- c(.cov, if (identical(as.character(.d), "0")) "0" else rxode2::rxFromSE(.d))
    }
  }
  # .cov is (outputs) x (states, thetas) in that order
  .k <- matrix(.cov, ncol = length(.outs))
  .ns <- length(.x$st)
  .cov <- c(
    paste0(.cvy, "=", as.vector(.k[seq_len(.ns), , drop = FALSE])),
    paste0(.cvp, "=", as.vector(.k[.ns + seq_along(adjTheta), , drop = FALSE]))
  )
  list(
    text = .foceiUnbracket(paste(c(.x$text, .lines[.isIc & !.isIcBase], .lines[.isOut], .cov), collapse = "\n")),
    base = .x$st, outs = .outs, nBase = .ns, adjTheta = adjTheta, cvy = .cvy, cvp = .cvp,
    nOut = length(.outs)
  )
}

#' Split a FOCEI direction set for the seeded discrete adjoint (#1496)
#'
#' With `foceiControl(adjointGrad = TRUE, adjointOrder = 2L)` the non-mu structural thetas
#' lose their sensitivity directions and are differentiated by the adjoint instead.  A
#' mu-referenced covariate coefficient the builder rebuilds from its eta's columns
#' (`.foceiAnalyticCovDirMapConst()`, subject-constant covariates) keeps its direction: it costs
#' no ODE states.
#' @param ui model UI
#' @param dir direction set from `.foceiOuterDirs()`
#' @return list(dirs = eta (then eta-scaled covariate) directions, adjTheta = adjoint
#'   `THETA_n_` names), or NULL when the adjoint does not apply (the reason is in
#'   `.foceiAdjointWhy$split`)
#' @noRd
.foceiAdjointSplit <- function(ui, dir) {
  .foceiAdjointWhy$split <- NULL
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) return(NULL)
  .d <- .foceiAdjointUiWhy(ui)
  if (!is.null(.d)) return(.foceiAdjointNo(.d$why))
  .what <- function(.w) .foceiAdjointNo(paste0("this nlmixr2est's adjoint route does not cover ", .w))
  if (length(dir$lamNames)) return(.what("an estimated boxCox/yeoJohnson lambda"))
  # linCmt() is solved in closed form, not by a reversible ODE step
  if (.foceiUsesLinCmt(ui)) return(.what("a linCmt() model"))
  .facts <- rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
  if (isTRUE(.facts$ss)) return(.what("steady-state doses"))
  .eta <- grep("^ETA_[0-9]+_$", dir$dirs, value = TRUE)
  .th <- setdiff(dir$dirs, .eta)
  if (!all(grepl("^THETA_[0-9]+_$", .th))) return(.what("a non-theta direction"))
  # the same subject-constant covariate directions the builder rebuilds from an eta
  .cov <- tryCatch(.foceiAnalyticCovDirMapConst(ui, dir$dirs), error = function(e) list())
  .covEta <- names(.cov)[vapply(.cov, function(.m) grepl("^ETA_", .m$etaDir), logical(1))]
  .adj <- setdiff(.th, .covEta)
  if (length(.adj) == 0L) return(.what("a model with no structural theta outside the eta-scaled covariate directions"))
  list(dirs = dir$dirs[dir$dirs %in% c(.eta, .covEta)], adjTheta = .adj)
}

#' Every input of the adjoint routing the model digest does not key otherwise (#1496):
#' a reused bundle was built under the same decision as this fit
#' @param ui model UI
#' @return character(1)
#' @noRd
.foceiAdjointKey <- function(ui) {
  .rc <- rxode2::rxGetControl(ui, "rxControl", NULL)
  paste(c(paste0("stiff2=", paste(format(.rc$stiff2), collapse = ",")), paste0("nonmem=", isTRUE(.rc$nonmem)),
    paste0("ao=", rxode2::rxGetControl(ui, "adjointOrder", 1L))), collapse = ";")
}

#' The adjoint gradient's outer model (#1496)
#' @param ui model UI
#' @param dir direction set from `.foceiOuterDirs()`
#' @param split `.foceiAdjointSplit(ui, dir)`
#' @return `.foceiAnalyticAugModelDirs()` result, or NULL
#' @noRd
.foceiAdjointAugModel <- function(ui, dir, split) {
  if (is.null(split)) return(.foceiAnalyticAugModelDirs(ui, dir$dirs))
  .foceiAnalyticAugModelDirs(ui, split$dirs, adjTheta = split$adjTheta)
}

#' The method an adjoint fit solves with (#1496)
#'
#' The seeded-adjoint (`s`) variant of the fit's method: its own for an explicit
#' Runge-Kutta method, `dop853s` for liblsoda and lsoda.
#' @param method integer base method (`rxControl()$method`)
#' @param adj the outer model's adjoint layout (`outerMeta$adj`)
#' @param ui model UI
#' @return integer method
#' @noRd
.foceiAdjointFitMethod <- function(method, adj, ui) {
  .foceiAdjointSMethod(method)
}

#' One build-time note for an adjoint fit that solves with another method than the one given (#1496)
#'
#' `liblsoda` and `lsoda` run on `dop853s`; an explicit method runs on its own `s` variant,
#' which needs no note.
#' @param method integer base method (`rxControl()$method`)
#' @param sm the method the fit solves with (`.foceiAdjointFitMethod()`)
#' @return the message, or NULL
#' @noRd
.foceiAdjointMethodNote <- function(method, sm) {
  .m0 <- suppressWarnings(as.integer(method))
  if (length(.m0) != 1L || is.na(.m0) || !(.m0 %in% c(1L, 2L, 202L))) return(NULL)
  sprintf("adjointGrad: '%s' runs the adjoint fit on '%s' (no seeded LSODA adjoint here)",
    .foceiMethodName(method), .foceiMethodName(sm))
}

#' Undo an adjoint fit's build-time choices when its gradient setup is not adjoint (#1496)
#'
#' `.foceiOptEnvAssignTol()` switches the method when the outer model is an adjoint one; a
#' pooled setup that declines (or none) keeps the forward gradient, which then runs on the
#' user's method with the optimizer `fast = TRUE` would take when `outerOpt` was defaulted.
#' Says why, once, unless the control alone already did (`.foceiAdjointDeclineNote()`); with
#' the adjoint running it says which method the fit solves on.  A gradient that declines at
#' run time on every call (a sweep that refuses each subject) is not covered: its finite
#' differences keep the switched method.
#' @param env fit environment (`control`, `ui`, `.foceiGradPooledSetup`)
#' @return invisibly TRUE when the setup is not adjoint
#' @noRd
.foceiAdjointUnswitch <- function(env) {
  .mn <- nlmixr2global$.foceiAdjMethodNote
  nlmixr2global$.foceiAdjMethodNote <- NULL
  if (!isTRUE(env$control$adjointGrad)) return(invisible(FALSE))
  if (!is.null(env$.foceiGradPooledSetup$adjSlot)) {
    if (!is.null(.mn)) .minfo(.mn)
    return(invisible(FALSE))
  }
  if (!is.null(env$control$adjBaseMethod) ||
    !is.null(tryCatch(rxode2::rxGetControl(env$ui, "adjBaseMethod", NULL), error = function(e) NULL))) {
    .foceiAdjointRestore(env$control, env, NULL, env$ui)
  }
  .foceiAdjointErrNeq(0L)
  # one message: the control's own reason was already said
  if (is.null(.foceiAdjointUiWhy(env$ui))) {
    .why <- env$.foceiAdjWhy
    .minfo(sprintf("adjointGrad: %s; keeping the gradient adjointGrad = FALSE takes, on '%s'",
      if (length(.why)) .why else "the adjoint gradient setup declined",
      .foceiMethodName(if (is.null(env$control$rxControl$method)) 2L else env$control$rxControl$method)))
  }
  .c <- env$control
  if (isTRUE(.c$outerOptDefault) && identical(.c$outerOptTxt, "nlminb") &&
    isTRUE(as.logical(.c$interaction)) && isTRUE(.c$nAGQ == 0) && requireNamespace("RcppTrust", quietly = TRUE)) {
    .c$outerOpt <- -1L
    .c$outerOptFun <- .trustOuter
    .c$outerOptTxt <- "trust"
    env$control <- .c
  }
  invisible(TRUE)
}
