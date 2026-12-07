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

#' Does the installed rxode2 carry the seeded adjoint and its continuous engine?
#'
#' The seeded sweep (`.rxAdjointSeeded()`), the companion expansion
#' (`.rxAdjointExpand(vjp =)`) and the engine switch `.rxContAdj()`; an older rxode2
#' keeps every fit on its own gradient.  The engine runs the method the fit chose, so
#' no method is excluded here: a subject the engine cannot reverse (delay, `mtime()`,
#' ...) is declined by rxode2.
#' @return logical
#' @noRd
.foceiAdjointRxOk <- function() {
  .expand <- .nmRxFun(".rxAdjointExpand")
  !is.null(.nmRxFun(".rxAdjointSeeded")) &&
    !is.null(.nmRxFun(".rxContAdj")) &&
    !is.null(.expand) &&
    all(c("vjp", "hvp", "outputs") %in% names(formals(.expand)))
}

#' Does the installed rxode2 carry what the first-order route needs?
#'
#' The companions' scalar-Hessian text (`.rxAdjointExpand(hess =)`), the compiled VJP
#' companion (`.rxAdjointVjpModel()`) and the K-set, pair and VJP entries of the
#' pointer table (matched by name).
#' @return logical
#' @noRd
.foceiLeanRxOk <- function() {
  .expand <- .nmRxFun(".rxAdjointExpand")
  .o <- tryCatch(.rxode2Optional(), error = function(e) NULL)
  .need <- c("adjSeedKSet", "adjPairSet", "adjVjpSet")
  !is.null(.expand) &&
    "hess" %in% names(formals(.expand)) &&
    !is.null(.nmRxFun(".rxAdjointVjpModel")) &&
    !is.null(.o) &&
    all(.need %in% names(.o)) &&
    all(.o[.need])
}

#' What the installed rxode2's continuous adjoint covers of the data and model (`.rxContAdjCovers()`)
#'
#' `"events"`: modeled F / lag / rate / duration, replace / multiply, resets and an eta in a
#' dosing modifier or initial value; `"ss"`: steady-state doses.  Empty for an rxode2
#' without the query, which declines all of them.  The build-time declines
#' (`.foceiAdjointFacts()`, `.foceiAdjointBody()`) read only this.
#' @return character
#' @noRd
.foceiAdjointCovers <- function() {
  .f <- .nmRxFun(".rxContAdjCovers")
  if (is.null(.f)) {
    character(0)
  } else {
    as.character(.f())
  }
}

#' The method's name as `odeMethodToInt()` lists it (messages)
#' @param method integer method
#' @return character
#' @noRd
.foceiMethodName <- function(method) {
  .m <- suppressWarnings(as.integer(method))
  if (length(method) == 1L && !is.null(names(method)) && nzchar(names(method))) {
    return(names(method))
  }
  .tab <- tryCatch(rxode2::odeMethodToInt(NULL), error = function(e) integer(0))
  .n <- names(.tab)[match(.m, .tab)]
  if (length(.n) != 1L || is.na(.n)) as.character(.m) else .n
}

#' Why `adjointGrad = TRUE` runs no adjoint route in this fit, from the control alone
#'
#' The reason names the first thing that rules it out: the installed rxode2, then the solve
#' method, then the route asked for (the first-order route needs more of rxode2).
#' @param rxControl the fit's `rxControl()`
#' @param order the fit's `adjointOrder`
#' @return list(why, method): the reason (NULL when none) and the method name the fit keeps
#' @noRd
.foceiAdjointDecline <- function(rxControl, order = 2L) {
  .m <- rxControl$method
  if (is.null(.m)) {
    .m <- 2L
  }
  .nm <- .foceiMethodName(.m)
  .why <- NULL
  if (!.foceiAdjointRxOk()) {
    .why <- "this rxode2 has no continuous adjoint"
  } else if (identical(as.integer(order), 2L)) {
    .why <- "this nlmixr2est has no second-order adjoint route (adjointOrder = 2L)"
  } else if (!.foceiLeanRxOk()) {
    .why <- "this rxode2 has no first-order adjoint route"
  }
  list(why = .why, method = .nm)
}

#' Why an `adjointGrad = TRUE` fit runs no adjoint route, from the control and the model type
#'
#' [.foceiAdjointDecline()]'s reasons, then the fit shapes the route does not cover:
#' a gradient that is not the analytic one (`fast = FALSE`), AGQ with an `ll()` endpoint or a transformed DV,
#' steady-state doses on the exact Laplace route and the conditional determinant.  Known before any model is built.
#' @param ui model UI holding the fit's control
#' @return list(why, method), or NULL when `adjointGrad` is off or nothing rules the route out here
#' @noRd
.foceiAdjointUiWhy <- function(ui) {
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(NULL)
  }
  .d <- .foceiAdjointDecline(
    rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl()),
    rxode2::rxGetControl(ui, "adjointOrder", 1L)
  )
  if (is.null(.d$why)) {
    .what <- function(.w) paste0("this nlmixr2est's adjoint route does not cover ", .w)
    .facts <- rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
    if (!isTRUE(rxode2::rxGetControl(ui, "fast", FALSE))) {
      .d$why <- "the adjoint gradient needs fast = TRUE"
    } else if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 0L)) > 1L && !is.null(.w <- .foceiAdjointAgqWhy(ui))) {
      .d$why <- .what(.w)
    } else if (identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional")) {
      .d$why <- .what("detHessian = \"conditional\"")
    } else if (.foceiUsesLinCmt(ui)) {
      # linCmt() is solved in closed form, not by a reversible ODE step
      .d$why <- .what("a linCmt() model")
    } else if (isTRUE(.facts$ss) && (!"ss" %in% .facts$cov || .foceiAdjointLL(ui))) {
      .d$why <- .what("steady-state doses")
    } else if (isTRUE(.facts$evBad)) {
      .d$why <- .what("replace, multiply, transit, compartment-off, EVID = 2, missing-DV or MDV = 1 records")
    }
  }
  if (is.null(.d$why)) NULL else .d
}

#' Why an AGQ fit's endpoints are outside the adjoint route (#1496): an `ll()` endpoint or a DV transform
#' @param ui model UI
#' @return the shape that is not covered, or NULL
#' @noRd
.foceiAdjointAgqWhy <- function(ui) {
  .pd <- ui$predDfFocei
  if (!all(as.character(.pd$distribution) %in% c("norm", "dnorm"))) {
    "AGQ with an ll() endpoint"
  } else if (!all(as.character(.pd$transform) %in% "untransformed")) {
    "AGQ with a transformed DV (lnorm, boxCox, ...)"
  }
}

#' Call an rxode2 function by name; an error when this rxode2 lacks it
#' @param name function name in the rxode2 namespace
#' @param ... its arguments
#' @return its value
#' @noRd
.nmRxCall <- function(name, ...) {
  .f <- .nmRxFun(name)
  if (is.null(.f)) {
    stop("this rxode2 has no '", name, "'", call. = FALSE)
  }
  .f(...)
}

#' Switch the continuous adjoint on for the rest of the fit (#1496)
#'
#' rxode2 then reverses the method the fit solves with; `backward` (`adjointBackward`) is
#' passed when this rxode2 has more than the generic walk.  The caller switches it off.
#' @param backward `"retrace"` or `"generic"`
#' @return invisibly the settings before the change
#' @noRd
.foceiAdjointEngine <- function(backward) {
  .a <- list(1L)
  if ("backward" %in% names(formals(.nmRxFun(".rxContAdj")))) {
    .a$backward <- backward
  }
  invisible(do.call(.nmRxCall, c(list(".rxContAdj"), .a)))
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
#' Replace / multiply / transit, compartment-off and compartment-on (EVID = 2) records act on a
#' compartment's state but not on its renamed eta tangents (`rx_as_*`, `rx__fwd_*`), and
#' steady-state doses are not covered, unless rxode2's continuous adjoint says it does
#' (`.foceiAdjointCovers()`, kept in `cov`); the covariates that vary within a subject decide
#' what a dosing modifier may read.  Stored on the control before the model is built, so the
#' model bundle is keyed on them.
#' @param ui model UI
#' @param data the fit's data
#' @return list(evBad, tv, ss, cov), or NULL when the data cannot be read
#' @noRd
.foceiAdjointFacts <- function(ui, data) {
  .rd <- tryCatch(as.data.frame(data), error = function(e) NULL)
  if (is.null(.rd)) {
    return(NULL)
  }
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
  .cmtOff <- any(.wh0 == 30) ||
    !is.null(.cmt) &&
      (if (is.numeric(.cmt)) {
        any(.cmt < 0, na.rm = TRUE)
      } else {
        any(grepl("^\\s*-", as.character(.cmt)))
      })
  names(.rc) <- .nmUpcaseNonCov(names(.rc), ui$covariates)
  .cv <- tryCatch(ui$allCovs, error = function(e) character(0))
  .cv <- .cv[.cv %in% names(.rc)]
  .id <- if ("ID" %in% names(.rc)) .rc$ID else rep(1L, nrow(.rc))
  .tv <- .cv[vapply(
    .cv,
    function(.c) {
      any(tapply(.rc[[.c]], .id, function(.v) length(unique(.v[!is.na(.v)])) > 1L))
    },
    logical(1)
  )]
  # a missing DV (an EVID 0 row, DV = NA) is solved as an EVID 2 record, which rxode2's adjoint refuses
  # for the subject (its gradient is then differenced: 1e-5 off the forward one)
  .dv <- if ("DV" %in% names(.rd)) suppressWarnings(as.numeric(.rd[["DV"]])) else numeric(0)
  .noDv <- length(.dv) == length(.evid) && any(is.na(.dv) & (is.na(.evid) | .evid == 0))
  # an MDV = 1 observation row is not an observation either: same refusal, same 1e-5 difference
  .mdv <- if ("MDV" %in% names(.rd)) suppressWarnings(as.numeric(.rd[["MDV"]])) else numeric(0)
  .noDv <- .noDv || (length(.mdv) == length(.evid) && any(!is.na(.mdv) & .mdv != 0 & (is.na(.evid) | .evid == 0)))
  .cov <- .foceiAdjointCovers()
  .rm <- any(.evid %in% c(5, 6)) || any(.whI %in% c(4, 5))
  list(
    evBad = any(.evid %in% c(2, 7)) || .noDv || (.rm && !"events" %in% .cov) || .cmtOff,
    tv = sort(.tv),
    ss = .ss,
    cov = .cov
  )
}

#' Adjoint-mode body of the augmented outer-gradient model (#1496)
#'
#' Renames the eta-sensitivity states (`rx__sens_<x>_BY_<eta>__`) to adjoint base states
#' `rx_as_<x>_<eta>`, expands the model with rxode2's adjoint over `adjTheta` and the eta
#' directions (no output slots) and appends the covector lhs: the partials of the kernel outputs
#' (f, R, df/deta, dR/deta) wrt each base state (`rx_cvy_<o>_<j>_`) and wrt each `adjTheta`
#' (`rx_cvp_<o>_<p>_`).
#' @param modTxt augmented-model body (ODEs, dosing, sensitivities, ICs, outputs)
#' @param st base ODE states
#' @param mfDirs eta directions with integrated state sensitivities
#' @param adjTheta structural `THETA_n_` directions for the adjoint
#' @param dose dosing-modifier lines
#' @param pastLines delay() history lines
#' @param facts data facts (`.foceiAdjointFacts()`)
#' @param pkTimeRec the fit solves with `rxControl(nonmem = TRUE)`, where `rx_time_pk` is the
#'   record time, not `t`
#' @param lap first-order exact Laplace (`ll()` endpoint): also the states sigma = sum W_kl S_kl
#'   (W = H^-1 per subject) and the outputs (ll, dll/deta, tau = tr(W d2ll/deta2))
#' @return list(text, base, outs, nBase, adjTheta, cvy, cvp, nOut), or a decline reason
#' @noRd
.foceiAdjointBody <- function(
  modTxt,
  st,
  mfDirs,
  adjTheta,
  dose,
  pastLines,
  facts = NULL,
  pkTimeRec = FALSE,
  lap = FALSE
) {
  if (length(pastLines)) {
    return("delay() with the adjoint gradient")
  }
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
  if (any(.etaDose)) {
    return("an eta in a dosing modifier with the adjoint gradient")
  }
  # an eta in an initial condition moves dx0/deta, which the pair sweep has no term for
  if (
    any(grepl(
      paste0(
        "^\\s*[A-Za-z0-9_.]+\\(0\\)\\s*=.*(^|[^A-Za-z0-9_.])(",
        paste(mfDirs, collapse = "|"),
        ")($|[^A-Za-z0-9_.])"
      ),
      strsplit(modTxt, "\n", fixed = TRUE)[[1]]
    ))
  ) {
    return("an eta in an initial condition with the adjoint gradient")
  }
  # the jumps read the dosing modifiers' parameter derivatives once per subject and take the
  # right-hand side's explicit time dependence at a moving dose time as zero
  .re <- function(.v) paste0("(^|[^A-Za-z0-9_.])(", paste(.v, collapse = "|"), ")($|[^A-Za-z0-9_.])")
  .tFun <- c(
    "t",
    "time",
    "rx_time_pk",
    "tad",
    "tafd",
    "tlast",
    "tfirst",
    "dose",
    "podo",
    "tad0",
    "tafd0",
    "tlast0",
    "tfirst0",
    "dose0",
    "podo0"
  )
  .doseTxt <- sub("^[^=]*=", "", dose)
  if (any(grepl(.re(c(.tFun, facts$tv)), .doseTxt))) {
    return("a dosing modifier reading time or a time-varying covariate with the adjoint gradient")
  }
  # a modeled F, lag, rate or duration whose value moves with a swept theta is a nonzero
  # parameter block of the jumps: the reverse sweep's theta gradient through it is not the forward
  # one even where rxode2's adjoint covers events (those cover etas), so it is always declined
  # (a variable defined from the theta counts)
  if (length(adjTheta)) {
    .ln <- .foceiUnbracket(strsplit(modTxt, "\n", fixed = TRUE)[[1]])
    .ln <- .ln[!grepl("^\\s*d/dt\\(", .ln)]
    .def <- sub("^\\s*([A-Za-z0-9_.]+)\\s*(=|~|<-).*$", "\\1", .ln)
    .def[.def == .ln] <- NA_character_
    .rhs <- sub("^[^=~]*(=|~)", "", .ln)
    .rd <- adjTheta
    repeat {
      .new <- setdiff(.def[!is.na(.def) & grepl(.re(.rd), .rhs)], .rd)
      if (!length(.new)) {
        break
      }
      .rd <- c(.rd, .new)
    }
    if (any(grepl(.re(.rd), .foceiUnbracket(.doseTxt)))) {
      return("a dosing modifier (F, lag, rate or duration) reading a structural theta with the adjoint gradient")
    }
  }
  .odeL <- grep("^\\s*d/dt\\(", strsplit(modTxt, "\n", fixed = TRUE)[[1]], value = TRUE)
  if (any(grepl("^\\s*(alag|lag)\\(", dose)) && any(grepl(.re(.tFun[-(1:3)]), .odeL))) {
    return("a dose-time function (tad(), tlast(), ...) with a modeled lag time and the adjoint gradient")
  }
  if (isTRUE(facts$evBad)) {
    return(
      "replace, multiply, transit, compartment-off, EVID = 2, missing-DV or MDV = 1 records with the adjoint gradient"
    )
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .ren <- character(0)
  for (.x in st) {
    for (.p in mfDirs) {
      .ren[.sens(.x, .p)] <- paste0("rx_as_", .x, "_", .p)
    }
  }
  for (.o in names(.ren)) {
    modTxt <- gsub(.o, .ren[[.o]], modTxt, fixed = TRUE)
  }
  if (grepl("rx__sens_", modTxt, fixed = TRUE)) {
    return("unrecognized sensitivity states for the adjoint gradient")
  }
  .lines <- strsplit(modTxt, "\n", fixed = TRUE)[[1]]
  # the base: the model states and their eta sensitivities
  # (a structurally zero tangent a pruned sensitivity model leaves out is no state)
  .tan <- paste0("rx_as_", rep(st, each = length(mfDirs)), "_", mfDirs)
  .tan <- .tan[.tan %in% sub("^\\s*d/dt\\(([A-Za-z0-9_.]+)\\).*$", "\\1", .lines)]
  .base <- c(st, .tan)
  # first-order Laplace: sigma = sum W_kl S_kl reverses with (x, S_eta)
  if (isTRUE(lap)) {
    .base <- c(.base, paste0("rx__sig_", st, "__"))
  }
  .isOde <- grepl("^\\s*d/dt\\(", .lines)
  .isDose <- grepl("^\\s*(f|alag|lag|rate|dur)\\(", .lines)
  .isIc <- grepl("^\\s*[A-Za-z0-9_.]+\\(0\\)\\s*=", .lines)
  .isOut <- !(.isOde | .isDose | .isIc)
  # the base states' initial values go through the expansion, which adds their
  # lambda(t0)' dX0/dtheta term
  .icState <- sub("^\\s*([A-Za-z0-9_.]+)\\(0\\).*$", "\\1", .lines)
  .isIcBase <- .isIc & .icState %in% .base
  .rev <- c(.lines[.isOde], .lines[.isDose], .lines[.isIcBase])
  # the sweep's quadrature parameters: the adjoint thetas and the eta directions
  .cs <- c(adjTheta, mfDirs)
  # a quadrature parameter only in the outputs (a residual parameter) has no reverse term,
  # only its explicit one: declare it so the expansion takes it
  .thIn <- vapply(
    .cs,
    function(.t) {
      any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), .rev))
    },
    logical(1)
  )
  if (any(!.thIn)) {
    .rev <- c(sprintf("param(%s)", paste(.cs[!.thIn], collapse = ", ")), .rev)
  }
  # kernel outputs: f, R, then df/deta_k and dR/deta_k
  .outRhs <- function(.nm) {
    .l <- grep(paste0("^\\s*", .nm, "\\s*="), .lines[.isOut], value = TRUE)
    if (length(.l) == 0L) "0" else sub("^[^=]*=\\s*", "", .l[1])
  }
  .outs <- if (isTRUE(lap)) {
    c("rx_predf_", paste0("rx_f1_", mfDirs), "rx_tau_")
  } else {
    c("rx_predf_", "rx_rvarf_", paste0("rx_f1_", mfDirs), paste0("rx_rvar1_", mfDirs))
  }
  # the companion also carries the kernel outputs' Hessian-vector block over the eta
  # directions (nu_c's output pair terms) and the scalar Hessian of the states; the pair
  # outputs are (f, R) for FOCEI and the log-likelihood alone for the Laplace nu_c
  .outE <- if (isTRUE(lap)) "rx_predf_" else intersect(c("rx_predf_", "rx_rvarf_"), .outs)
  if (length(.outE) != (if (isTRUE(lap)) 1L else 2L)) {
    return("no first-order adjoint route (no residual variance output)")
  }
  .x <- do.call(
    rxode2::.rxAdjointExpand,
    list(
      rxode2::rxModelVars(paste(.rev, collapse = "\n")),
      .cs,
      slots = FALSE,
      vjp = TRUE,
      jac = FALSE,
      hvp = mfDirs,
      outputs = setNames(vapply(.outE, .outRhs, character(1)), .outE),
      hess = length(st)
    )
  )
  if (!setequal(.x$st, .base)) {
    return("adjoint base-state layout mismatch")
  }
  # nu_c's tangents along eta_l are the S_eta base states (x rows only, which lead the
  # base), and the VJP-only and x-only pair companions
  if (!identical(.x$st[seq_along(st)], st) || is.null(.x$pairXText)) {
    return("no first-order adjoint route (layout)")
  }
  .pairTan <- unlist(lapply(mfDirs, function(.l) {
    .n <- paste0("rx_as_", st, "_", .l)
    # a pruned (absent) tangent is -1, like the companion rows
    c(ifelse(.n %in% .tan, match(.n, .x$st) - 1L, -1L), rep(-1L, length(.x$st) - length(st)))
  }))
  if (anyNA(.pairTan)) {
    return("no first-order adjoint route (pair tangents)")
  }
  .h <- grep("rx__hvpW", .x$vjpText, fixed = TRUE)
  .vjpLean <- if (length(.h)) .x$vjpText[seq_len(min(.h) - 1L)]
  .nm <- function(.k, .n) {
    sprintf("rx_%s_%d_%d_", .k, rep(seq_along(.outs) - 1L, each = .n), rep(seq_len(.n) - 1L, length(.outs)))
  }
  .cvy <- .nm("cvy", length(.x$st))
  .cvp <- .nm("cvp", length(.cs))
  .cov <- character(0)
  .vars <- c(.x$st, .cs)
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
    if (length(.cs)) paste0(.cvp, "=", as.vector(.k[.ns + seq_along(.cs), , drop = FALSE]))
  )
  list(
    text = .foceiUnbracket(paste(c(.x$text, .lines[.isIc & !.isIcBase], .lines[.isOut], .cov), collapse = "\n")),
    base = .x$st,
    outs = .outs,
    nBase = .ns,
    adjTheta = adjTheta,
    cvy = .cvy,
    cvp = .cvp,
    nOut = length(.outs),
    lap = isTRUE(lap),
    vjpText = if (is.null(.x$vjpText)) NULL else .foceiUnbracket(.x$vjpText),
    hvp = mfDirs,
    outPar = .cs,
    nX = length(st),
    pairTan = .pairTan,
    pairNout = length(.outE),
    vjpLeanText = if (length(.vjpLean)) .foceiUnbracket(.vjpLean),
    pairXText = .foceiUnbracket(.x$pairXText),
    # the companion's layout with only its output block (the "out" kernel of nu_c's
    # output pair terms); the full vjpText is not kept with the fit
    vjpOutText = if (!is.null(.x$vjpText)) .foceiUnbracket(.foceiOutOnly(.x$vjpText))
  )
}

#' Split a FOCEI direction set for the seeded adjoint (#1496)
#'
#' With `foceiControl(adjointGrad = TRUE)` every structural theta that is not mu-referenced
#' (covariate coefficients included) loses its sensitivity direction and is swept by the
#' adjoint; only the eta directions keep first-order sensitivities (the second-order terms
#' come from backward pair quadratures), so the model has no second-order states.
#' @param ui model UI
#' @param dir direction set from `.foceiOuterDirs()`
#' @return list(dirs = eta directions, adjTheta = adjoint `THETA_n_` names), or NULL when the
#'   adjoint does not apply (the reason is in `.foceiAdjointWhy$split`)
#' @noRd
.foceiAdjointSplit <- function(ui, dir) {
  .foceiAdjointWhy$split <- NULL
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(NULL)
  }
  .d <- .foceiAdjointUiWhy(ui)
  if (!is.null(.d)) {
    return(.foceiAdjointNo(.d$why))
  }
  .what <- function(.w) .foceiAdjointNo(paste0("this nlmixr2est's adjoint route does not cover ", .w))
  if (length(dir$lamNames)) {
    return(.what("an estimated boxCox/yeoJohnson lambda"))
  }
  .eta <- grep("^ETA_[0-9]+_$", dir$dirs, value = TRUE)
  .th <- setdiff(dir$dirs, .eta)
  if (!all(grepl("^THETA_[0-9]+_$", .th))) {
    return(.what("a non-theta direction"))
  }
  # no swept theta is needed: every structural theta may be a mu-row; an ll() endpoint (the
  # exact Laplace) takes the Laplace form of the route
  list(dirs = dir$dirs[dir$dirs %in% .eta], adjTheta = .th, lap = .foceiAdjointLL(ui))
}

#' Every input of the adjoint routing the model digest does not key otherwise (#1496):
#' a reused bundle was built under the same decision as this fit
#' @param ui model UI
#' @return character(1)
#' @noRd
.foceiAdjointKey <- function(ui) {
  .rc <- rxode2::rxGetControl(ui, "rxControl", NULL)
  paste(
    c(paste0("stiff2=", paste(format(.rc$stiff2), collapse = ",")), paste0("nonmem=", isTRUE(.rc$nonmem))),
    collapse = ";"
  )
}

#' The adjoint gradient's outer model (#1496)
#' @param ui model UI
#' @param dir direction set from `.foceiOuterDirs()`
#' @param split `.foceiAdjointSplit(ui, dir)`
#' @param third forward model with the 3rd-order ll() block (no split only)
#' @return `.foceiAnalyticAugModelDirs()` result, or NULL
#' @noRd
.foceiAdjointAugModel <- function(ui, dir, split, third = FALSE) {
  if (is.null(split)) {
    return(.foceiAnalyticAugModelDirs(ui, dir$dirs, third = third))
  }
  # first-order eta sensitivities only: the second-order terms come from the pair sweep
  .foceiAnalyticAugModelDirs(
    ui,
    split$dirs,
    order = 1L,
    adjTheta = split$adjTheta,
    lean = TRUE,
    lap = isTRUE(split$lap)
  )
}

#' Give an adjoint fit's control back to what `adjointGrad = FALSE` would run (#1496)
#'
#' The fit declined: `adjointGrad` goes off; a `fast = TRUE` taken from its default goes back
#' (`adjointFastForced`, with the tolerance and optimizer defaults that follow it); a user's own
#' `fast = TRUE` stays, with the optimizer it takes when `outerOpt` was defaulted.
#' @param control focei control list
#' @return control
#' @noRd
.foceiAdjointOff <- function(control) {
  .forced <- isTRUE(control$adjointFastForced)
  control$adjointGrad <- FALSE
  control$adjointFastForced <- FALSE
  if (.forced) {
    return(.foceiDowngradeFast(control))
  }
  if (
    isTRUE(control$outerOptDefault) &&
      identical(control$outerOptTxt, "nlminb") &&
      isTRUE(as.logical(control$interaction)) &&
      isTRUE(control$nAGQ == 0) &&
      requireNamespace("RcppTrust", quietly = TRUE)
  ) {
    control$outerOpt <- -1L
    control$outerOptFun <- .trustOuter
    control$outerOptTxt <- "trust"
  }
  control
}

#' Say once that an adjoint fit runs on the `adjointGrad = FALSE` gradient
#' @param why the reason
#' @param method the fit's solving method (`rxControl$method`, NULL: the default)
#' @return invisibly the message
#' @noRd
.foceiAdjointSay <- function(why, method) {
  .m <- sprintf(
    "adjointGrad: %s; using the adjointGrad = FALSE gradient on '%s'",
    why,
    .foceiMethodName(if (is.null(method)) 2L else method)
  )
  .minfo(.m)
  invisible(.m)
}

#' Turn an `adjointGrad = TRUE` request off in the UI's control, saying why once (#1496)
#'
#' Used when the request is known to decline before anything is built (the control, the data
#' facts, a `linCmt()` model) and when the model bundle came back without its adjoint: the fit
#' is then the one `adjointGrad = FALSE` is, built the same way.
#' @param ui model UI
#' @param why the reason
#' @return invisibly the message
#' @noRd
.foceiAdjointOffUi <- function(ui, why) {
  .m <- .foceiAdjointSay(why, rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())$method)
  ui$control <- .foceiAdjointOff(ui$control)
  invisible(.m)
}

#' Say, once and before anything is built, that an `adjointGrad = TRUE` fit runs no adjoint route
#'
#' The reasons known from the control, the data facts and the model type
#' (`.foceiAdjointUiWhy()`); the fit becomes the `adjointGrad = FALSE` one.
#' @param ui model UI holding the fit's control
#' @return invisibly the message, or NULL
#' @noRd
.foceiAdjointDeclineNote <- function(ui) {
  .d <- .foceiAdjointUiWhy(ui)
  if (is.null(.d)) {
    return(invisible(NULL))
  }
  .foceiAdjointOffUi(ui, .d$why)
}

#' Rebuild an adjoint fit's model bundle as the `adjointGrad = FALSE` one when the adjoint did not build (#1496)
#'
#' A bundle built for an adjoint fit that took `fast = TRUE` from its default has no outer
#' model when the adjoint build declined (model text the adjoint does not cover: `delay()`, an
#' eta in a dosing modifier or an initial value, a dosing modifier reading a structural
#' theta, ...) and carries the reason (`adjWhy`).  The fit says it once and builds the bundle
#' `adjointGrad = FALSE` builds, so it is that fit.
#' @param ui model UI holding the fit's control
#' @param env the optimization environment built from `ui`
#' @param control the control the build started from
#' @return TRUE when `ui` was turned off and `env` has to be built again
#' @noRd
.foceiAdjointRebuild <- function(ui, env, control) {
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE)) || !is.null(env$model$outerMeta$adj)) {
    return(FALSE)
  }
  .w <- env$model$adjWhy
  if (is.null(.w) || !isTRUE(rxode2::rxGetControl(ui, "adjointFastForced", FALSE))) {
    return(FALSE)
  }
  ui$control <- control
  .foceiAdjointOffUi(ui, .w)
  TRUE
}

#' Did rxode2 refuse every subject of the adjoint solve at the fit's first gradient?
#' @param x result of `try(.foceiFitInternal())`
#' @return logical
#' @noRd
.foceiAdjointAllDeclined <- function(x) {
  inherits(x, "try-error") &&
    grepl("^adjointGrad: rxode2 declined every subject", conditionMessage(attr(x, "condition")))
}

#' Undo an adjoint fit's choices when its gradient setup is not adjoint (#1496)
#'
#' A pooled setup that declines keeps the forward gradient (a user's own `fast = TRUE`; a
#' defaulted one was rebuilt by `.foceiAdjointRebuild()`), on the optimizer `fast = TRUE` takes
#' when `outerOpt` was defaulted.  Says why, once; with the adjoint running it says only when a
#' companion did not build.  A gradient that declines for every subject at run time is
#' stopped in C++ and rebuilt by `.foceiFamilyReturn()` (`.foceiAdjointAllDeclined()`).
#' @param env fit environment (`control`, `ui`, `.foceiGradPooledSetup`)
#' @return invisibly TRUE when the setup is not adjoint
#' @noRd
.foceiAdjointUnswitch <- function(env) {
  if (!isTRUE(env$control$adjointGrad)) {
    return(invisible(FALSE))
  }
  if (!is.null(env$.foceiGradPooledSetup$adjSlot)) {
    # a first-order companion that did not build: the sweeps read the full VJP companion
    if (length(env$.foceiAdjCompNote)) {
      .minfo(sprintf(
        paste0(
          "adjointGrad: the %s companion did not build; ",
          "the sweeps read the full VJP companion (the same gradient, slower)"
        ),
        paste(env$.foceiAdjCompNote, collapse = " and ")
      ))
    }
    return(invisible(FALSE))
  }
  .why <- env$.foceiAdjWhy
  .foceiAdjointSay(if (length(.why)) .why else "the adjoint gradient setup declined", env$control$rxControl$method)
  env$control <- .foceiAdjointOff(env$control)
  invisible(TRUE)
}

#' Is the fit an exact Laplace one: an `ll()` endpoint (#1496)?
#' @param ui model UI
#' @return logical
#' @noRd
.foceiAdjointLL <- function(ui) {
  isTRUE(tryCatch(.foceiLLGradInScope(ui), error = function(e) FALSE))
}

#' Names of the first-order Laplace W = H^-1 parameters (#1496): the upper triangle,
#' column-major (`rx__W_<k>_<l>__`, k <= l, 1-based eta indices)
#' @param neta number of etas
#' @return character vector of length neta (neta + 1) / 2
#' @noRd
.foceiLapWNames <- function(neta) {
  if (neta < 1L) {
    return(character(0))
  }
  .l <- rep(seq_len(neta), seq_len(neta))
  .k <- sequence(seq_len(neta))
  sprintf("rx__W_%d_%d__", .k, .l)
}

#' Does this fit take the first-order Laplace adjoint route? (#1496)
#'
#' Decides whether the shared parameter list carries the W parameters, so every pooled
#' model has the same positional layout.
#' @param ui model UI
#' @return logical
#' @noRd
.foceiLapLeanOn <- function(ui) {
  isTRUE(tryCatch(rxode2::rxGetControl(ui, "adjointGrad", FALSE), error = function(e) FALSE)) &&
    .foceiAdjointLL(ui) &&
    as.integer(tryCatch(rxode2::rxGetControl(ui, "nAGQ", 0L), error = function(e) 0L)) <= 1L
}

#' Does this fit's inner take the exact Laplace H by Lemma A on the outer model? (#1496)
#'
#' TRUE when the first-order Laplace outer model is built (`$adj$lap`): the inner H comes
#' from it, so no 2nd-order inner model (innerHess2) is built.  Decided at build time; a
#' model the first-order route does not cover keeps innerHess2.
#' @param ui model UI
#' @return logical
#' @noRd
.foceiLapInnerH <- function(ui) {
  .foceiLapLeanOn(ui) && isTRUE(tryCatch(rxUiGet.foceiOuter(list(ui))$adj$lap, error = function(e) FALSE))
}

#' Zero the first-order Laplace adjoint's W parameters for a table solve
#'
#' The pooled models declare `rx__W_k_l__` (W = H^-1, read only by the outer model's sigma
#' source); the table solves of the inner and prediction models do not read them, but rxode2
#' requires every declared parameter.
#' @param par parameters: a data frame or matrix (one row per subject) or a named vector
#' @param models the models the parameters are solved with
#' @return `par` with any missing W parameter set to 0
#' @noRd
.foceiLapWZero <- function(par, models) {
  .p <- unlist(lapply(models, function(.m) {
    if (is.null(.m)) {
      return(NULL)
    }
    tryCatch(rxode2::rxModelVars(.m)$params, error = function(e) NULL)
  }))
  .have <- if (is.matrix(par)) colnames(par) else names(par)
  .w <- setdiff(unique(grep("^rx__W_[0-9]+_[0-9]+__$", .p, value = TRUE)), .have)
  if (length(.w) == 0L) {
    return(par)
  }
  if (is.data.frame(par)) {
    for (.n in .w) {
      par[[.n]] <- 0
    }
  } else if (is.matrix(par)) {
    par <- cbind(par, matrix(0, nrow(par), length(.w), dimnames = list(NULL, .w)))
  } else if (is.numeric(par)) {
    par <- c(par, stats::setNames(rep(0, length(.w)), .w))
  }
  par
}

#' A companion text with every d/dt() line but its output block (rx__ojvO_, rx__ohvO_,
#' rx__ohvP_) set to 0: the same states, so the same layout (#1496)
#' @param txt companion text lines
#' @return character vector of lines
#' @noRd
.foceiOutOnly <- function(txt) {
  .st <- sub("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$", "\\1", txt)
  .z <- grepl("^\\s*d/dt\\(", txt) & !grepl("^rx__o(jv|hv)[OP]_", .st)
  txt[.z] <- sprintf("d/dt(%s)=0", .st[.z])
  txt
}


#' The output-only companion text without the states its lines do not read (#1496)
#'
#' Keeps every non-`d/dt()` line, the output block's `d/dt()` lines and the `d/dt(s)=0`
#' inputs some kept line reads, in text order.
#' @param txt `.foceiOutOnly()` text (one string or lines)
#' @return list(text, st = its states), or NULL
#' @noRd
.foceiOutCompact <- function(txt) {
  .ln <- unlist(strsplit(paste(txt, collapse = "\n"), "\n", fixed = TRUE))
  .dd <- grepl("^\\s*d/dt\\(", .ln)
  .st <- ifelse(.dd, sub("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$", "\\1", .ln), NA_character_)
  .rhs <- sub("^[^=~]*[=~]", "", .ln)
  .zero <- .dd & grepl("^\\s*0\\s*;?\\s*$", .rhs)
  .out <- .dd & grepl("^rx__o(jv|hv)[OP]_", .st)
  .live <- !.dd | .out | !.zero
  .v <- tryCatch(
    unique(unlist(lapply(.rhs[.live & nzchar(trimws(.rhs))], function(.r) all.vars(str2lang(.r))))),
    error = function(e) NULL
  )
  if (is.null(.v)) {
    return(NULL)
  }
  .keep <- .live | (.dd & .st %in% .v)
  if (!any(.out)) {
    return(NULL)
  }
  list(text = paste(.ln[.keep], collapse = "\n"), st = unique(.st[.keep & .dd]))
}

#' Build a first-order adjoint fit's plain (hoisted) kernels (#1496)
#'
#' The VJP-only companion (sweeps A and B), the x-only pair one and the full companion's
#' output block; rxode2 builds each library once per session.
#' @param am augmented model (`augMod`, `adj`)
#' @return named list of kernels (roles lean, pairX, out), or NULL
#' @noRd
.foceiAdjointKernelsBuild <- function(am) {
  .out <- am$augMod
  .adj <- am$adj
  if (is.null(.adj) || !inherits(.out, "rxode2")) {
    return(NULL)
  }
  # the VJP-only sets read every quadrature (the adjoint thetas, then the etas); nu_c's
  # x-only pair sets read none
  .sp <- list()
  if (length(.adj$vjpLeanText)) {
    .sp$lean <- list(text = paste(.adj$vjpLeanText, collapse = "\n"))
  }
  if (length(.adj$pairXText)) {
    .sp$pairX <- list(text = paste(.adj$pairXText, collapse = "\n"), quad = integer(0))
  }
  if (length(.adj$vjpOutText)) {
    # (role out) the full companion's output block alone: nu_c's output pair terms read
    # only it, per observation and direction
    .sp$out <- list(text = paste(.adj$vjpOutText, collapse = "\n"), quad = integer(0))
    # compact: only the states its output lines read and the output block itself; the
    # kernel maps them onto the compiled companion's layout (rxode2 carries the map)
    .full <- tryCatch(rxode2::rxModelVars(.adj$vjpMod)$state, error = function(e) NULL)
    .cm <- if (length(.full)) .foceiOutCompact(.sp$out$text)
    if (!is.null(.cm) && all(.cm$st %in% .full)) {
      .sp$out <- list(text = .cm$text, quad = integer(0), full = .full)
    }
  }
  if (!length(.sp)) {
    return(NULL)
  }
  # per session: a warm fit re-parsed and re-optimized the kernel texts (~0.5 s on theo)
  # only to load the same cached library (.foceiAdjKernelCache, R/focei.R)
  .key <- digest::digest(list(rxode2::rxModelVars(.out)$md5, .sp, rxode2::rxTempDir()))
  .k <- .foceiAdjKernelCache[[.key]]
  if (!is.null(.k) && !all(.k$dll %in% names(getLoadedDLLs()))) {
    .k <- NULL
  }
  if (is.null(.k)) {
    .k <- tryCatch(get(".rxAdjointKernels", asNamespace("rxode2"))(.out, .sp), error = function(e) NULL)
    .k <- .k[!vapply(.k, is.null, logical(1))]
    if (!length(.k)) {
      return(NULL)
    }
    .dll <- grep("^rxk_", names(getLoadedDLLs()), value = TRUE)
    .k <- list(k = .k, dll = .dll)
    if (length(.dll)) assign(.key, .k, envir = .foceiAdjKernelCache)
  }
  .k$k
}

.foceiAdjointCompCache <- new.env(parent = emptyenv())

#' Load a compiled companion's library (the engine resolves its dydt by name)
#' @param m compiled model
#' @return FALSE when that fails
#' @noRd
.foceiDynLoadOk <- function(m) {
  .ld <- function() isTRUE(tryCatch(rxode2::rxDynLoad(m), error = function(e) FALSE))
  if (.ld()) {
    return(TRUE)
  }
  # a library removed since the model was built (eg its cache directory emptied) is
  # rebuilt by rxDynLoad(); inside a fit's background-compile scope that build is still
  # pending: join it (its failure raises here) and load again
  isTRUE(tryCatch(
    {
      .foceiCompileJoin(m)
      .ld()
    },
    error = function(e) FALSE
  ))
}

#' Join a model's background build now (rxode2's `.rxCompileAsyncJoinModel()`)
#'
#' Inside a fit's background-compile scope `rxode2()` returns before gcc ran; a caller
#' that decides on whether the model built joins it here, so a failed build raises in its
#' own `tryCatch()` exactly as a synchronous build does.  No-op for a model not pending
#' (or an rxode2 without background compiles).
#' @param m compiled model
#' @return invisibly `m`
#' @noRd
.foceiCompileJoin <- function(m) {
  .f <- get0(".rxCompileAsyncJoinModel", envir = asNamespace("rxode2"), inherits = FALSE)
  if (is.function(.f)) {
    .f(m)
  }
  invisible(m)
}

#' A companion, built and loaded, or an error (its build's, as a synchronous build gives)
#' @param m compiled companion (`rxode2::.rxAdjointVjpModel()` result)
#' @return `m`
#' @noRd
.foceiCompanionLoaded <- function(m) {
  .foceiCompileJoin(m)
  if (!isTRUE(rxode2::rxDynLoad(m))) {
    stop("the companion's library could not be loaded", call. = FALSE)
  }
  m
}

#' The engine's handle on a first-order companion (#1496)
#'
#' Its registered plain kernel when `kern` has that role, else the compiled companion
#' (compiled now and kept for the session).
#' @param am augmented model (`augMod`, `adj`)
#' @param role "lean" (VJP-only) or "pairX" (x-only pair)
#' @param kern `.foceiAdjointKernelsBuild()` result, registered for the fit's solves
#' @param opt share common subexpressions in a companion compiled here
#' @return list(trans, n, kern): `trans` NULL when there is no companion
#' @noRd
.foceiAdjointCompTrans <- function(am, role, kern = NULL, opt = TRUE) {
  if (!is.null(kern[[role]])) {
    .tr <- get(".rxAdjointKernelTrans", asNamespace("rxode2"))(role)
    return(list(trans = .tr, n = as.integer(kern[[role]]$n), kern = TRUE))
  }
  .m <- NULL
  .tx <- am$adj[[if (role == "lean") "vjpLeanText" else "pairXText"]]
  if (length(.tx)) {
    .key <- digest::digest(list(rxode2::rxModelVars(am$augMod)$md5, .tx, isTRUE(opt)))
    .m <- get0(.key, envir = .foceiAdjointCompCache, inherits = FALSE)
    if (is.null(.m)) {
      # joined here (a background build too): only a companion that built is kept
      .m <- tryCatch(
        .foceiCompanionLoaded(.nmRxCall(".rxAdjointVjpModel", am$augMod, .tx, optExpression = isTRUE(opt))),
        error = function(e) NULL
      )
      if (!is.null(.m)) {
        if (length(ls(.foceiAdjointCompCache, all.names = TRUE)) >= 64L) {
          rm(list = ls(.foceiAdjointCompCache, all.names = TRUE), envir = .foceiAdjointCompCache)
        }
        assign(.key, .m, envir = .foceiAdjointCompCache)
      }
    }
  }
  # `failed`: a companion this fit wanted did not build (the sweeps then read the full
  # VJP companion: the same gradient, slower), said once by .foceiAdjointRouteNote()
  if (is.null(.m) || !.foceiDynLoadOk(.m)) {
    return(list(trans = NULL, n = 0L, kern = FALSE, failed = length(.tx) > 0L))
  }
  .mv <- rxode2::rxModelVars(.m)
  list(trans = .mv$trans, n = length(.mv$state), kern = FALSE)
}
