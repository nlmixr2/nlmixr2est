#' An rxode2 function the installed rxode2 may lack, or `NULL`
#' @param name function name in the rxode2 namespace
#' @return the function, or `NULL`
#' @noRd
.nmRxFun <- function(name) {
  get0(name, envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
}

#' Does the installed rxode2 carry what the adjoint gradient needs?
#'
#' The discrete adjoint: the seeded sweep over a solve's recorded steps (its entries in rxode2's pointer
#' table, see `.rxode2Optional()`), a model's adjoint layout, and the expansion that gives the Jacobian
#' companion with output gradients.  An older rxode2 keeps every fit on the forward gradient.
#' @return logical
#' @noRd
.foceiAdjointRxOk <- function() {
  .expand <- .nmRxFun(".rxAdjointExpand")
  .need <- c("adjLayout", "adjLayoutSwap", "adjSeedKSet", "adjPairSet", "adjJacSet", "adjJac2Set")
  all(.rxode2Optional()[.need]) &&
    !is.null(.expand) &&
    all(c("jac", "hvp", "outputs", "hess", "outputs1") %in% names(formals(.expand))) &&
    !is.null(.nmRxFun(".rxAdjointVjpModel")) &&
    "liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL))
}

#' What the installed rxode2's adjoint gets right at doses
#'
#' The engine's pair rows were wrong (silently) for `SS = 2`, a lag or a modeled rate or duration with steady-state
#' doses, a lag with additional doses, and an eta in a modeled rate or duration of an infusion; the decline rows
#' below keep those fits on the forward gradient.  An rxode2 that fixes one of them reports it as `TRUE` in
#' `rxode2::.rxAdjointDoseFixes()` (a named logical with any of `ss2`, `lagSs`, `lagAddl`, `rateDurSs`,
#' `etaRateDur`, `etaDoseSs`, `etaLagInf`, `etaRateDurSs`, `etaRateDurSs2`, `ssInfusionThreads`,
#' `etaFixedRateF`, `etaFRateDur`, `etaLagInfRetrans`, `etaFRateDurTied`), and that row stops declining without any
#' change here.
#' `options(nlmixr2est.adjointDoseCaps)` (a named logical) overrides it, for tests.
#' @return named logical: `ss2`, `lagSs`, `lagAddl`, `rateDurSs`, `etaRateDur`, `etaDoseSs`, `etaLagInf`,
#'   `etaRateDurSs`, `etaRateDurSs2`, `ssInfusionThreads`, `etaFixedRateF`, `etaFRateDur`, `etaLagInfRetrans`,
#'   `etaFRateDurTied`
#' @noRd
.foceiAdjointDoseCaps <- function() {
  .k <- c(
    "ss2",
    "lagSs",
    "lagAddl",
    "rateDurSs",
    "etaRateDur",
    "etaDoseSs",
    "etaLagInf",
    "etaRateDurSs",
    "etaRateDurSs2",
    "ssInfusionThreads",
    "etaFixedRateF",
    "etaFRateDur",
    "etaLagInfRetrans",
    "etaFRateDurTied"
  )
  .r <- stats::setNames(rep(FALSE, length(.k)), .k)
  .f <- .nmRxFun(".rxAdjointDoseFixes")
  .v <- if (is.null(.f)) NULL else tryCatch(.f(), error = function(e) NULL)
  for (.n in intersect(names(.v), .k)) {
    .r[[.n]] <- any(vapply(which(names(.v) == .n), function(.i) isTRUE(unname(.v[.i])), logical(1)))
  }
  # an explicit option value wins over rxode2's, so FALSE can force the forward gradient
  .o <- getOption("nlmixr2est.adjointDoseCaps")
  for (.n in intersect(names(.o), .k)) {
    .r[[.n]] <- isTRUE(unname(.o[[.n]]))
  }
  .r
}

#' What the data say the adjoint route needs to know
#'
#' The sweep Hessian's facts (`ss`: steady-state doses; `evBad`: records the sweep does not transpose, the
#' replace/multiply ones included) and `tv`: the covariates that vary within a subject.
#' @param ui model UI
#' @param data the fit's data
#' @return list(evBad, ss, tv), or NULL when the data cannot be read
#' @noRd
.foceiAdjointFacts <- function(ui, data) {
  data <- .foceiDoseData(ui, data)
  .f <- .foceiHessianSweepFacts(ui, data)
  if (is.null(.f)) {
    return(NULL)
  }
  .cv <- tryCatch(ui$allCovs, error = function(e) character(0))
  .f$tv <- sort(setdiff(.cv, rxode2::rxGetControl(ui, "foceiConstCovs", NULL)))
  .d <- tryCatch(as.data.frame(data), error = function(e) NULL)
  if (!is.null(.d)) {
    names(.d) <- toupper(names(.d))
    .f$cens <- isTRUE(any(suppressWarnings(as.numeric(.d[["CENS"]])) != 0, na.rm = TRUE)) ||
      isTRUE(any(is.finite(suppressWarnings(as.numeric(.d[["LIMIT"]])))))
  }
  # additional doses (ADDL): a lag time with them is declined
  .rd <- tryCatch(as.data.frame(data), error = function(e) NULL)
  if (!is.null(.rd)) {
    names(.rd) <- toupper(names(.rd))
  }
  .f$addl <- is.null(.rd) ||
    ("ADDL" %in% names(.rd) && any(suppressWarnings(as.numeric(.rd[["ADDL"]])) > 0, na.rm = TRUE))
  .f$dose <- .foceiAdjointDoseKinds(data)
  .f$ownInfusion <- .modelDoseInfuses(ui)
  .f$states <- tryCatch(rxode2::rxModelVars(ui)$state, error = function(e) character(0))
  .f$doseCmt <- .foceiAdjointDoseKindsByCmt(data, .f$states)
  .f$nEndpoints <- tryCatch(nrow(ui$predDf), error = function(e) NA_integer_)
  # M2/M4 bounds (a finite LIMIT on an observation, whatever its CENS), which an estimated lambda also moves
  .f$limit <- !is.null(.rd) &&
    "LIMIT" %in% names(.rd) &&
    any(is.finite(suppressWarnings(as.numeric(.rd[["LIMIT"]]))) & .foceiAdjointObsRows(.rd))
  # replace / multiply records set a state, not its tangents (rx_as_*, base states of the adjoint model): declined
  # even where rxode2's pair rows cross them for the sweep
  .ev <- .rxFoceiCarryPlainEvid(data)$EVID
  .f$reset <- any(.ev %in% c(3, 4))
  if (any(.ev %in% c(5, 6))) {
    .f$evBad <- TRUE
  }
  .f
}

#' `rate()` and `dur()` on one compartment with modeled-duration doses
#'
#' rxode2 writes one derivative block per compartment and takes `rate()` when both are declared; a
#' modeled-duration (`RATE = -2`) record needs `dur()`.
#' @param dose dosing-modifier lines
#' @param facts `.foceiAdjointFacts()`
#' @return the reason this is not covered, or `NULL`
#' @noRd
.foceiAdjointRateDurBoth <- function(dose, facts) {
  .cmt <- function(.fn) sub("^[^(]*\\(\\s*([^) ]*).*$", "\\1", grep(paste0("^\\s*", .fn, "\\("), dose, value = TRUE))
  .both <- intersect(.cmt("rate"), .cmt("dur"))
  if (length(.both) && isTRUE(.foceiAdjointDoseKindsInto(facts, .both)$infModelDur)) {
    "rate() and dur() on one compartment with modeled-duration doses is not covered"
  }
}

#' The dose kinds of the data
#'
#' `bolus`: bolus records; `infDur`: infusions of a data duration (`DUR`);
#' `infRate`: infusions of a fixed (`RATE > 0`) or modeled (`RATE = -1`) rate
#' or of a modeled duration (`RATE = -2`: the translated start and stop of a split record
#' do not pair again when the pooled solve translates them once more).
#' @param data the fit's data
#' @param plain its records, `.rxFoceiCarryPlainEvid()`
#' @return list(bolus, infDur, infRate, infFixed, infModel, infModelRate, infModelDur)
#' @noRd
.foceiAdjointDoseKinds <- function(data, plain = .rxFoceiCarryPlainEvid(data)) {
  .is <- function(kind) {
    if (is.null(plain)) {
      return(TRUE)
    }
    # (a steady-state constant infusion, SS = 1 or 3, has AMT = 0 and a fixed or modeled rate)
    .const <- plain$SS %in% c(1, 3) & plain$KIND %in% c("infFixed", "infModelRate")
    # (replace and multiply records, EVID 5 and 6, count as well: `evBad` declines them first)
    any(plain$EVID %in% c(1, 4:6) & (plain$AMT != 0 | .const) & plain$KIND %in% kind)
  }
  .kinds <- c("bolus", "infDur", "infFixed", "infModelRate", "infModelDur")
  .ret <- lapply(stats::setNames(.kinds, .kinds), .is)
  .ret$infModel <- .ret$infModelRate || .ret$infModelDur
  .ret$infRate <- .ret$infFixed || .ret$infModel
  .ret[c("bolus", "infDur", "infRate", "infFixed", "infModel", "infModelRate", "infModelDur")]
}

#' The dose kinds of the data, by dosing compartment
#'
#' `.foceiAdjointDoseKinds()` of the dose records into each compartment (`CMT`, or the digits of a classic `EVID`);
#' records whose compartment cannot be named (no `CMT`, an unknown number) are under `.unknown` and count for every
#' compartment.
#' @param data the fit's data
#' @param states the model's states, in compartment-number order
#' @return named list, or `NULL` when the data cannot be read
#' @noRd
.foceiAdjointDoseKindsByCmt <- function(data, states) {
  .d <- .rxFoceiCarryPlainEvid(data)
  if (is.null(.d)) {
    return(NULL)
  }
  .cmt <- if ("CMT" %in% names(.d)) trimws(as.character(.d$CMT)) else rep(NA_character_, nrow(.d))
  .num <- suppressWarnings(as.integer(.cmt))
  .byNum <- !is.na(.num) & .num >= 1L & .num <= length(states)
  .cmt[.byNum] <- states[.num[.byNum]]
  .cmt[is.na(.cmt) | !(.cmt %in% states)] <- ".unknown"
  lapply(split(seq_len(nrow(.d)), factor(.cmt, levels = unique(.cmt))), function(.i) {
    .foceiAdjointDoseKinds(plain = .d[.i, , drop = FALSE])
  })
}

#' The dose kinds into some compartments
#' @param facts `.foceiAdjointFacts()`
#' @param cmt compartment names
#' @return the dose kinds, as `.foceiAdjointDoseKinds()`; the whole data's without the per-compartment ones
#' @noRd
.foceiAdjointDoseKindsInto <- function(facts, cmt) {
  .by <- facts$doseCmt
  if (!length(.by)) {
    return(facts$dose)
  }
  .k <- .by[intersect(c(cmt, ".unknown"), names(.by))]
  .kinds <- names(.foceiAdjointDoseKinds(plain = NULL))
  lapply(stats::setNames(.kinds, .kinds), function(.n) any(vapply(.k, function(.x) isTRUE(.x[[.n]]), logical(1))))
}

#' The dose kinds of the compartments whose dosing modifiers carry an eta
#'
#' Without steady state the tangent states jump only at the doses into such a compartment, so the other
#' compartments' records do not change the kind (a steady-state dose into any compartment does: its kinds are the
#' whole data's).  Without the per-compartment kinds, or with a compartment that is not named, the whole data's.
#' @param facts `.foceiAdjointFacts()`
#' @param dose dosing-modifier lines
#' @param ssGlobal with steady-state doses, the whole data's kinds
#' @return the dose kinds, as `.foceiAdjointDoseKinds()`
#' @noRd
.foceiAdjointDoseKindsActive <- function(facts, dose, ssGlobal = TRUE) {
  if (is.null(dose) || (ssGlobal && (isTRUE(facts$ss) || isTRUE(facts$anySs)))) {
    return(facts$dose)
  }
  .re <- "^\\s*(f|alag|lag|rate|dur)\\(\\s*([A-Za-z._][A-Za-z0-9._]*)\\s*\\)"
  .d <- dose[grepl(.re, dose) & grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", dose)]
  .cmt <- unique(sub(paste0(.re, ".*$"), "\\2", .d))
  if (!length(.cmt) || !all(.cmt %in% facts$states)) {
    return(facts$dose)
  }
  .foceiAdjointDoseKindsInto(facts, .cmt)
}

#' Does rxode2's adjoint serve a steady-state infusion with an eta in its modeled rate or duration for these data?
#' @param caps `.foceiAdjointDoseCaps()`
#' @param facts `.foceiAdjointFacts()`
#' @return logical
#' @noRd
.foceiAdjointServesEtaRateDurSs <- function(caps, facts) {
  caps[["ssInfusionThreads"]] && caps[["etaRateDurSs"]] && (!isTRUE(facts$anySs2) || caps[["etaRateDurSs2"]])
}

#' How the tangent states of an eta in a dose modifier get their dose jump
#'
#' Reads the dose lines and the data's dose kinds against what the installed rxode2 reports in
#' `.rxAdjointDoseFixes()` (`.foceiAdjointDoseCaps()`): `etaDoseSs` (an eta in `f()` / `alag()` of a
#' steady-state bolus), `etaLagInf` (an eta in `alag()` of a fixed infusion), `etaFixedRateF` (an eta in `f()` of a
#' fixed-rate infusion), `etaFRateDur` (an eta in `f()` of a modeled-rate or modeled-duration infusion, with or
#' without an eta in the rate or duration), `etaRateDurSs` (an eta in a modeled rate or duration of a steady-state
#' infusion; `etaRateDurSs2` for `SS = 2` doses), served only with `ssInfusionThreads` (before it the
#' steady-state solve of such a model depended on the number of threads).  What the engine does not serve stays
#' declined: a lag with a modeled rate or duration, a lag with an eta in `f()` of an infusion, a steady-state infusion
#' with an eta in `f()` / `alag()`,
#' bolus and infusion records together into a compartment whose dosing modifier carries the eta (the kinds are read
#' over that compartment's records, `.foceiAdjointDoseKindsActive()`).
#' @param facts `.foceiAdjointFacts()`
#' @param dose dosing-modifier lines (without them an eta in `f()` / `alag()` is assumed)
#' @return `"bolus"`, `"infusion"`, or the reason this data is not covered
#' @noRd
.foceiAdjointDoseKind <- function(facts, dose = NULL) {
  .k <- .foceiAdjointDoseKindsActive(facts, dose)
  if (is.null(.k)) {
    return("the dose records could not be read")
  }
  .caps <- .foceiAdjointDoseCaps()
  .etaRe <- "(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+"
  .has <- function(.fn) {
    if (is.null(dose)) {
      return(.fn %in% c("f", "alag"))
    }
    .d <- dose[grepl(paste0("^\\s*(", .fn, ")\\("), dose)]
    any(grepl(.etaRe, .d))
  }
  .etaF <- .has("f")
  .etaLag <- .has("alag|lag")
  .etaR <- .has("rate|dur")
  # rate() / dur() of a record that does not use it (a fixed rate or duration in the data, or the other modeled one)
  # is inert, but rxode2's tangent infusion would still move with its eta; the eta's compartment's records decide,
  # with steady state too
  .kc <- .foceiAdjointDoseKindsActive(facts, dose, ssGlobal = FALSE)
  if (.etaR && (isTRUE(.kc$infFixed) || isTRUE(.kc$infDur))) {
    return("an eta in a modeled rate or duration with a fixed rate or duration in the data is not covered")
  }
  if ((.has("rate") && isTRUE(.kc$infModelDur)) || (.has("dur") && isTRUE(.kc$infModelRate))) {
    return("an eta in rate() with modeled-duration doses, or in dur() with modeled-rate doses, is not covered")
  }
  .ss <- isTRUE(facts$ss) || isTRUE(facts$anySs)
  .inf <- isTRUE(.k$infRate) || isTRUE(.k$infDur)
  .fixedRate <- isTRUE(.k$infFixed) || (is.null(.k$infFixed) && isTRUE(.k$infRate))
  .modelRate <- isTRUE(.k$infModel) || (is.null(.k$infModel) && isTRUE(.k$infRate))
  .both <- paste(
    "both bolus and infusion records into a compartment with an eta in its bioavailability or lag",
    "are not covered"
  )
  if (.etaF || .etaLag) {
    if (.ss) {
      # (rxode2 doses the copies of a split ss BOLUS in the same ss cycle; an ss infusion with such an eta is
      # not served)
      if (!.caps[["etaDoseSs"]] || .inf) {
        return("a steady-state dose with an eta in a bioavailability or lag is not covered")
      }
      return("bolus")
    }
    if (isTRUE(.k$bolus) && .inf) {
      return(.both)
    }
    if (!.inf) {
      return("bolus")
    }
    if (.etaLag) {
      if (.modelRate) {
        return("a lag with a modeled rate or duration of an infusion is not covered")
      }
      if (!.caps[["etaLagInf"]] || !.caps[["etaLagInfRetrans"]]) {
        return("an eta in the lag of an infusion is not covered")
      }
    }
    if (.etaF) {
      if (.etaR && !.caps[["etaFRateDurTied"]]) {
        return("an eta in the bioavailability and another in the rate or duration of an infusion is not covered")
      }
      if (.fixedRate && !.caps[["etaFixedRateF"]]) {
        return("an eta in the bioavailability of a fixed-rate infusion is not covered")
      }
      if (.modelRate && !.caps[["etaFRateDur"]]) {
        return("an eta in the bioavailability of a modeled-rate or modeled-duration infusion is not covered")
      }
    }
    return("infusion")
  }
  # an eta only in a modeled rate or duration: the net-zero tangent infusion (and its steady state)
  if (.etaR && isTRUE(.k$infRate) && !isTRUE(.k$bolus)) {
    if (.ss && !.foceiAdjointServesEtaRateDurSs(.caps, facts)) {
      return("an eta in a modeled rate or duration with steady-state doses is not covered")
    }
    return("infusion")
  }
  if (isTRUE(.k$infRate)) {
    return("a rate or modeled-duration infusion with an eta in a bioavailability or lag is not covered")
  }
  if (isTRUE(.k$bolus) && isTRUE(.k$infDur)) {
    return(.both)
  }
  if (isTRUE(.k$infDur)) "infusion" else "bolus"
}

# why the last .foceiAdjointSplit() declined
.foceiAdjointWhy <- new.env(parent = emptyenv())

#' The solver of the fit, by name
#' @param ui model UI
#' @return character(1)
#' @noRd
.foceiAdjointSolver <- function(ui) {
  .m <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())$method
  .t <- rxode2::odeMethodToInt(NULL)
  if (is.character(.m)) .m else names(.t)[match(.m, .t)]
}

#' Does the model call a function, by its text?
#' @param ui model UI
#' @param fn function name
#' @return logical(1)
#' @noRd
.foceiModelCalls <- function(ui, fn) {
  .re <- paste0("(^|[^A-Za-z0-9_.])", fn, "\\s*\\(")
  .txt <- tryCatch(
    vapply(ui$lstExpr, function(.e) paste(deparse(.e), collapse = " "), character(1)),
    error = function(e) character(0)
  )
  any(grepl(.re, .txt))
}

#' The observation records of the data (no EVID column: every record with a DV)
#' @param rd data frame with upper-case names
#' @return logical, one per record
#' @noRd
.foceiAdjointObsRows <- function(rd) {
  if ("EVID" %in% names(rd)) {
    return(suppressWarnings(as.numeric(rd[["EVID"]])) %in% 0)
  }
  rep(TRUE, nrow(rd))
}

#' Why an estimated boxCox/yeoJohnson lambda keeps the forward gradient
#'
#' The adjoint route carries each estimated lambda's derivative of the transformed DV on its own endpoint's rows,
#' without M2/M4 bounds (`LIMIT`).
#' @param x the control stage's input (`dir`, `facts`)
#' @return character(1) or `NULL`
#' @noRd
.foceiAdjointLambdaWhy <- function(x) {
  if (length(x$dir$lamNames) == 0L || is.null(x$facts)) {
    return(NULL)
  }
  if (isTRUE(x$facts$limit)) {
    return("an estimated lambda with LIMIT (M2/M4) data is not covered")
  }
  NULL
}

#' The decline table: every reason `adjointGrad = TRUE` keeps the forward gradient
#'
#' One list of named checks, each `function(x)` returning the reason or `NULL`.  `control` is evaluated
#' from the UI and the data facts before anything is built; `text` is evaluated on the augmented model's
#' text (`x$lines`, `x$dose`, ...) while the adjoint expansion is built.
#' @noRd
.foceiAdjointTable <- list(
  control = list(
    rxode2 = function(x) if (!.foceiAdjointRxOk()) "the installed rxode2 does not provide the discrete adjoint",
    fast = function(x) {
      if (!isTRUE(rxode2::rxGetControl(x$ui, "fast", FALSE))) "the adjoint gradient needs fast = TRUE"
    },
    # the analytic outer Hessian is built from forward second-order sensitivities, which an adjoint fit never solves
    trustHessian = function(x) {
      # main's analytic Hessian needs the full forward grid, unless the sweep Hessian serves the fit
      .trust <- identical(rxode2::rxGetControl(x$ui, "outerTrustHessian", "auto")[1L], "analytic")
      # (control$hessian of a registered optimizer is the same Hessian)
      if (.trust || .foceiOuterOptUserHessian(x$ui)) {
        .p <- .foceiHessianSweepPlan(x$ui)
        # (the data's facts are read after this table: their refusal is checked when the model is built)
        .ok <- is.null(.p$why) || identical(.p$why, "the data could not be read")
        if (!(.foceiHessianSweepOpt(x$ui) && .p$ask && .ok)) {
          if (.trust) {
            "outerTrustHessian = \"analytic\" is not covered"
          } else {
            "an outer optimizer registered with hessian = TRUE is not covered"
          }
        }
      }
    },
    # the sweep reverses the recorded steps of rxode2's liblsodaadj engine; another solver has no such record
    solver = function(x) {
      .n <- .foceiAdjointSolver(x$ui)
      if (!identical(.n, "liblsoda")) paste0("the '", .n, "' solver is not covered (liblsoda only)")
    },
    # the polish takes its exact eta Hessian from the forward outer model, which the adjoint companion replaces
    etaPolish = function(x) {
      if (!identical(as.character(rxode2::rxGetControl(x$ui, "etaPolish", "none")), "none")) {
        "etaPolish is not covered (etaPolish = \"none\")"
      }
    },
    # quadrature nodes and the Laplace log-determinant need second-order eta terms the first-order sweep lacks
    agq = function(x) {
      .k <- as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 0L))
      if (identical(.k, 1L)) {
        "Laplace (nAGQ = 1) is not covered"
      } else if (.k > 1L && isTRUE(x$facts$cens)) {
        "censored observations are not covered with nAGQ > 1"
      } else if (.k > 1L && any(as.character(x$ui$predDfFocei$distribution) != "norm")) {
        "an ll() endpoint with nAGQ > 1 is not covered"
      } else if (.k > 1L && !identical(as.integer(rxode2::rxGetControl(x$ui, "interaction", 1L)), 1L)) {
        "nAGQ > 1 without interaction is not covered"
      }
    },
    ll = function(x) {
      if (isTRUE(tryCatch(.foceiLLGradInScope(x$ui), error = function(e) FALSE))) {
        "an ll() endpoint (the exact Laplace) is not covered"
      }
    },
    # the conditional log-determinant's gradient needs third-order eta terms the first-order sweep lacks
    det = function(x) {
      if (identical(rxode2::rxGetControl(x$ui, "detHessian", "focei"), "conditional")) {
        "detHessian = \"conditional\" is not covered"
      }
    },
    # a closed-form solution has no solver steps to reverse, and its forward sensitivities add no ODE states
    linCmt = function(x) if (.foceiUsesLinCmt(x$ui)) "a linCmt() model is not covered",
    lambda = function(x) .foceiAdjointLambdaWhy(x),
    ss2 = function(x) {
      if (isTRUE(x$facts$anySs2) && !.foceiAdjointDoseCaps()[["ss2"]]) "steady-state doses with SS = 2 are not covered"
    },
    events = function(x) {
      if (isTRUE(x$facts$evBad)) {
        "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
      }
    },
    # read from the model text, before the symbolic step that cannot expand it
    delay = function(x) if (.foceiModelCalls(x$ui, "delay")) "delay() is not covered"
  ),
  text = list(
    delay = function(x) if (length(x$pastLines)) "delay() is not covered",
    # an event time that moves with a parameter needs a time-jump term rxode2's sweep does not have (rxode2
    # itself refuses one); a fixed one (constants, covariates) is only a stop.  `x$mtime` holds the generated
    # mtime() lines, the time switches rxode2 declares for `t >= g(theta, eta)` included
    mtime = function(x) {
      # (the prologue lines that ride with them, rx_time_pk among them, are not event times)
      .rhs <- sub("^[^~=]*[~=]", "", grep("^\\s*mtime\\(", x$mtime, value = TRUE))
      if (any(grepl("(^|[^A-Za-z0-9_.])(THETA|ETA)(\\[|_)[0-9]+", .rhs))) {
        return("an mtime() or time switch moving with a parameter is not covered")
      }
      # the fixed value is inlined into the expansion (.foceiAdjointMtimeInline()), which reads it at every step
      .re <- paste0(
        "(^|[^A-Za-z0-9_.])(",
        paste(c("t", "time", "tad", "tafd", "tlast", "tfirst", x$facts$tv), collapse = "|"),
        ")($|[^A-Za-z0-9_.])"
      )
      if (any(grepl(.re, .rhs))) "an mtime() reading time or a time-varying covariate is not covered"
    },
    pkTime = function(x) {
      if (any(grepl("(?<![A-Za-z0-9_.])rx_time_pk(?![A-Za-z0-9_.])", c(x$lines, x$dose), perl = TRUE))) {
        "time in a statement that reads no state is not covered"
      }
    },
    etaDose = function(x) {
      # an eta in a rate or duration of an infusion is declined by the rateDur row; in a
      # bioavailability or lag the tangent states jump at the dose: they get it as the dose of the
      # tangent state (rxode2::.rxAdjointDoseTangents(), see .foceiAdjointBody()), for bolus or
      # fixed/modeled-duration infusion records without steady state
      .d <- x$dose[grepl("^\\s*(f|alag|lag)\\(", x$dose)]
      if (any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", .d))) {
        # without rxode2's .rxAdjointDoseTangents() the decline is the one it always was
        if (is.null(.nmRxFun(".rxAdjointDoseTangents"))) {
          return("an eta in a bioavailability or lag is not covered")
        }
        .k <- .foceiAdjointDoseKind(x$facts, x$dose)
        if (!.k %in% c("bolus", "infusion")) .k
      }
    },
    # What the engine's pair rows get wrong (adjoint gradient against the forward analytic one and finite differences),
    # decided from the model's dose lines and the data's facts, so it holds whatever the installed rxode2 does itself.
    # `ss` is the sweep Hessian's notion (FALSE with an rxode2 that crosses steady-state records),
    # `anySs` the data's own.
    lagSs = function(x) {
      if (
        (isTRUE(x$facts$anySs) || isTRUE(x$facts$ss)) &&
          any(grepl("^\\s*(alag|lag)\\(", x$dose)) &&
          !.foceiAdjointDoseCaps()[["lagSs"]]
      ) {
        "a lag with steady-state doses is not covered"
      }
    },
    lagAddl = function(x) {
      if (isTRUE(x$facts$addl) && any(grepl("^\\s*(alag|lag)\\(", x$dose)) && !.foceiAdjointDoseCaps()[["lagAddl"]]) {
        "a lag with additional doses (ADDL) is not covered"
      }
    },
    rateDur = function(x) {
      .why <- if (!isTRUE(x$facts$jump)) .foceiAdjointRateDurBoth(x$dose, x$facts)
      if (!is.null(.why)) {
        return(.why)
      }
      .d <- x$dose[grepl("^\\s*(rate|dur)\\(", x$dose)]
      if (!length(.d) || !isTRUE(x$facts$anyInf)) {
        return(NULL)
      }
      .caps <- .foceiAdjointDoseCaps()
      .ss <- isTRUE(x$facts$anySs) || isTRUE(x$facts$ss)
      .eta <- any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", .d))
      if (.ss && .eta && !.foceiAdjointServesEtaRateDurSs(.caps, x$facts)) {
        "an eta in a modeled rate or duration with steady-state doses is not covered"
      } else if (.ss && !.caps[["rateDurSs"]]) {
        "a modeled rate or duration with steady-state doses is not covered"
      } else if (!.caps[["etaRateDur"]] && .eta) {
        "an eta in a modeled rate or duration of an infusion is not covered"
      }
    },
    timeDose = function(x) .foceiAdjointTimeDose(x$dose, x$facts)
  )
)

#' Which dosing modifiers reading time or a time-varying covariate the adjoint serves
#'
#' A bioavailability of bolus doses read at the dose time is exact (checked against the forward gradient); a lag
#' reading them makes rxode2 refuse the subject, and a modeled rate, duration or the bioavailability of an infusion
#' reading them gives a wrong gradient, so those keep the forward gradient.  Time since a dose and the dose amount
#' are not covered.
#' @param dose dosing-modifier lines
#' @param facts `.foceiAdjointFacts()`
#' @return the reason, or `NULL`
#' @noRd
.foceiAdjointTimeDose <- function(dose, facts) {
  .rd <- function(.v) {
    paste0("(^|[^A-Za-z0-9_.])(", paste(.v, collapse = "|"), ")($|[^A-Za-z0-9_.])")
  }
  .rhs <- trimws(sub("^[^=]*=", "", dose))
  if (any(grepl(.rd(c("tad", "tafd", "tlast", "tfirst", "dose", "podo")), .rhs))) {
    return("a dosing modifier reading time since a dose or a dose amount is not covered")
  }
  .rt <- vapply(.rhs, function(.l) .foceiVaries(str2lang(sub(";$", "", .l)), facts$tv), logical(1), USE.NAMES = FALSE)
  if (!any(.rt)) {
    return(NULL)
  }
  .is <- function(.fn) grepl(paste0("^\\s*(", .fn, ")\\("), dose)
  if (any(.rt & .is("alag|lag"))) {
    return("a lag reading time or a time-varying covariate is not covered")
  }
  if (any(.rt & .is("rate|dur"))) {
    return("a rate or duration reading time or a time-varying covariate is not covered")
  }
  # (anyInf also sees a zero-amount steady-state infusion, which the dose kinds skip)
  .inf <- isTRUE(facts$anyInf) || !isFALSE(facts$dose$infDur) || !isFALSE(facts$dose$infRate)
  if (any(.is("alag|lag")) || .inf) {
    return("a bioavailability reading time or a time-varying covariate with a lag or infusion is not covered")
  }
  NULL
}

#' First reason of one stage of the decline table
#' @param stage `"control"` or `"text"`
#' @param x the stage's input (see `.foceiAdjointTable`)
#' @return character(1) or `NULL`
#' @noRd
.foceiAdjointDeclines <- function(stage, x) {
  for (.chk in .foceiAdjointTable[[stage]]) {
    .why <- .chk(x)
    if (!is.null(.why)) {
      return(.why)
    }
  }
  NULL
}

#' Classify the structural thetas of an adjoint fit and pick the directions it integrates
#'
#' Only the eta directions keep first-order sensitivities.  A mu-referenced theta follows from the adjoint
#' vector alone (type 0); a covariate coefficient of a mu-referenced position is that position's value
#' times its covariate (type 2, `scale`); every other structural theta (type 1) is swept by the backward
#' quadrature.
#' @param ui model UI
#' @param dir direction set from `.foceiOuterDirs()`
#' @param sweep `TRUE`: for the Laplace sweep Hessian's model, whatever the fit's gradient route
#' @return list(dirs, adjTheta, type, src, scale, facts, focei), or NULL when the adjoint does not apply
#'   (the reason is in `.foceiAdjointWhy$split`)
#' @noRd
.foceiAdjointSplit <- function(ui, dir, sweep = FALSE) {
  .foceiAdjointWhy$split <- NULL
  if (!sweep && !isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(NULL)
  }
  .facts <- rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
  .x <- list(ui = ui, dir = dir, facts = .facts)
  # an ll() / est = "laplace" fit has its own table (foceiAdjointLaplace.R)
  .why <- if (.foceiLapAdjScope(ui)) {
    .foceiLapAdjDecline(.x, if (sweep) .foceiLapSweepSkip else c("agqSweep", "censSweep"))
  } else {
    .foceiAdjointDeclines("control", .x)
  }
  if (is.null(.why) && is.null(.facts)) {
    .why <- "the data could not be read"
  }
  if (is.null(.why) && is.null(dir)) {
    .why <- "the analytic gradient does not apply to this fit"
  }
  if (!is.null(.why)) {
    .foceiAdjointWhy$split <- .why
    return(NULL)
  }
  .neta <- sum(grepl("^ETA_[0-9]+_$", dir$dirs))
  .nth <- length(dir$thStruct)
  .cm <- .foceiAnalyticCovDirMapConst(ui, dir$dirs)
  .nm <- dir$dirs[dir$dirTh]
  .type <- ifelse(dir$dirTh <= .neta, 0L, 1L)
  .src <- ifelse(.type == 0L, dir$dirTh, 0L)
  .scale <- rep("", .nth)
  # a closed-form covariate coefficient (dir$covScaled) points at its eta's direction: here it is type 2
  .csMap <- .foceiMuRefCovScale(ui)
  for (.p in which(dir$thStruct %in% dir$covScaled)) {
    .m <- .csMap[[paste0("THETA_", ui$iniDf$ntheta[match(dir$thStruct[.p], ui$iniDf$name)], "_")]]
    if (is.null(.m)) {
      .foceiAdjointWhy$split <- "a covariate scale could not be read"
      return(NULL)
    }
    .type[.p] <- 2L
    .src[.p] <- dir$dirTh[.p]
    .scale[.p] <- .m$scale
  }
  for (.p in which(.type == 1L)) {
    .m <- .cm[[.nm[.p]]]
    .e <- if (is.null(.m)) NA_integer_ else match(.m$etaDir, dir$dirs)
    if (!is.na(.e) && .e <= .neta) {
      .type[.p] <- 2L
      .src[.p] <- .e
      .scale[.p] <- .m$scale
    }
  }
  # a covariate coefficient of an eta-less parameter follows that (swept) parameter
  for (.p in which(.type == 1L)) {
    .m <- .cm[[.nm[.p]]]
    .s <- if (is.null(.m)) NA_integer_ else which(.nm == .m$etaDir & .type == 1L)
    if (length(.s) == 1L && !is.na(.s) && .s != .p) {
      .type[.p] <- 2L
      .src[.p] <- -.s
      .scale[.p] <- .m$scale
    }
  }
  list(
    dirs = dir$dirs[seq_len(.neta)],
    adjTheta = .nm[.type == 1L],
    type = .type,
    src = .src,
    scale = .scale,
    facts = .facts,
    focei = isTRUE(as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) == 1L)
  )
}

#' The dose jump of the eta tangent states
#'
#' With an eta in a modeled bioavailability or lag the tangent state of a dosed compartment is dosed too
#' (`splitBolus()`/`splitInfusion()` with the tangent's own `f()`): rxode2's
#' `.rxAdjointDoseTangents()` writes the lines.
#' @param base the base states' ODE lines and the dosing modifiers
#' @param dose dosing-modifier lines
#' @param mfDirs eta directions with integrated state sensitivities
#' @param tan function(state, eta direction) giving the tangent state, `NA` when there is none
#' @param facts `.foceiAdjointFacts()`
#' @param lap the Laplace route's contracted states and weights, `list(sg = function(state), weight = function(k, l))`:
#'   they get the second-order dose jump too
#' @return list(lines), or the reason this model is not covered
#' @noRd
.foceiAdjointDoseJumps <- function(base, dose, mfDirs, tan, facts, lap = NULL) {
  .d <- dose[grepl("^\\s*(f|alag|lag|rate|dur)\\(", dose)]
  if (!any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", .d))) {
    return(list(lines = character(0)))
  }
  # the tangent copies are doses of the translated data: an infusion of the model has none
  if (isTRUE(facts$ownInfusion)) {
    return("an eta in a bioavailability next to an infusion the model gives itself is not covered")
  }
  .kind <- .foceiAdjointDoseKind(facts, dose)
  if (!.kind %in% c("bolus", "infusion")) {
    return(.kind)
  }
  .f <- .nmRxFun(".rxAdjointDoseTangents")
  if (is.null(.f)) {
    return("the installed rxode2 does not jump the tangents at a dose")
  }
  .args <- list(paste(base, collapse = "\n"), mfDirs[startsWith(mfDirs, "ETA_")], tan, .kind)
  if (!is.null(lap)) {
    if (!"contracted" %in% names(formals(.f))) {
      return("the installed rxode2 does not form the second-order dose jump")
    }
    .args <- c(.args, list(contracted = lap$sg, weight = lap$weight, covs = as.character(facts$tv)))
  }
  .r <- tryCatch(do.call(.f, .args), error = function(e) NULL)
  if (is.null(.r)) {
    return("the dose jump of the tangents could not be built")
  }
  if (!is.null(.r$why)) {
    return(paste0(.r$why, " (an eta in a dosing modifier)"))
  }
  .r <- .foceiAdjointTangentConst(.r, dose, .kind, facts$dose)
  if (is.character(.r)) {
    return(.r)
  }
  .why <- .foceiAdjointDoseUntested(.r, dose, facts)
  if (is.null(.why)) .r else .why
}

#' The combinations of dosing modifiers of one compartment whose tangent jumps are checked against the forward gradient
#'
#' By the kind of the compartment's dose records, a pattern for `.foceiAdjointDoseSignature()`: each modifier the
#' compartment declares is `n` (a number), `x` (an expression without an eta) or `e` (an eta); `same` marks an eta that
#' `f()` shares with `rate()` or `dur()`.  A combination that does not match keeps the forward gradient.
#' @noRd
.foceiAdjointDoseList <- c(
  # (an eta only in rate() / dur() writes no tangent line for boluses: reached with steady state only)
  bolus = "f=e( lag=[enx]| (rate|dur)=[nx])?|f=x lag=e|lag=e( (rate|dur)=[nx])?|(rate|dur)=e",
  infDur = "f=e( (rate|dur)=[nx])?|lag=e( rate=n)?",
  infFixed = "f=e( rate=[nx])?|lag=e( rate=n)?",
  infModelRate = "f=e rate=([nx]|e( same)?)|f=x rate=e|rate=e( dur=[nx])?",
  infModelDur = "f=e dur=([nx]|e( same)?)|f=e lag=(n dur=[enx]|x dur=x)|f=e rate=n dur=n|(f=x )?(lag=n )?dur=e"
)

#' How one compartment declares its dosing modifiers, as in `.foceiAdjointDoseList`
#' @param dose dosing-modifier lines
#' @param cmt compartment
#' @return character(1)
#' @noRd
.foceiAdjointDoseSignature <- function(dose, cmt) {
  .re <- "^\\s*(f|alag|lag|rate|dur)\\(\\s*([^ )]+)\\s*\\)\\s*=\\s*(.*)$"
  .d <- dose[grepl(.re, dose)]
  .d <- .d[sub(.re, "\\2", .d) == cmt]
  .mod <- sub("^alag$", "lag", sub(.re, "\\1", .d))
  .rhs <- sub(.re, "\\3", .d)
  .eta <- regmatches(.rhs, gregexpr("(?<![A-Za-z0-9_.])ETA(\\[|_)[0-9]+", .rhs, perl = TRUE))
  .state <- ifelse(lengths(.eta) > 0L, "e", ifelse(is.na(suppressWarnings(as.numeric(.rhs))), "x", "n"))
  .i <- order(match(.mod, c("f", "lag", "rate", "dur")))
  .same <- any(unlist(.eta[.mod == "f"]) %in% unlist(.eta[.mod %in% c("rate", "dur")]))
  paste(c(paste0(.mod, "=", .state)[.i], if (.same) "same"), collapse = " ")
}

#' Why the compartment the tangent states jump for is not on the list of checked combinations
#'
#' A reset (`EVID` 3 or 4) is not on it either for an eta in `f()` or `alag()` of a compartment with infusions.
#' @param jump `.rxAdjointDoseTangents()` result
#' @param dose dosing-modifier lines
#' @param facts `.foceiAdjointFacts()`
#' @return the reason, naming the compartment and its combination, or `NULL` when it is checked
#' @noRd
.foceiAdjointDoseUntested <- function(jump, dose, facts) {
  if (!length(jump$lines)) {
    return(NULL)
  }
  # the split directive's first argument is the compartment
  .cmt <- trimws(sub("^[^(]*\\(([^,]*),.*$", "\\1", jump$lines[1L]))
  .sig <- .foceiAdjointDoseSignature(dose, .cmt)
  .label <- c(
    bolus = "bolus",
    infDur = "data DUR",
    infFixed = "fixed RATE",
    infModelRate = "modeled rate",
    infModelDur = "modeled duration"
  )
  .has <- names(which(unlist(.foceiAdjointDoseKindsInto(facts, .cmt))[names(.label)]))
  .what <- sprintf("compartment %s (%s; %s doses)", .cmt, .sig, paste(.label[.has], collapse = ", "))
  if (isTRUE(facts$reset) && grepl("(f|lag)=e", .sig) && any(.has != "bolus")) {
    return(paste("an infusion with a reset (EVID 3 or 4) into", .what, "is not covered"))
  }
  if (!all(vapply(sprintf("^(%s)$", .foceiAdjointDoseList[.has]), grepl, logical(1), x = .sig))) {
    paste("this combination of dosing modifiers in", .what, "is not covered")
  }
}

#' Give each tangent copy the constant lag and duration of the dose it differentiates
#'
#' `.rxAdjointDoseTangents()` writes a copy's `alag()` and `dur()` only when the modifier is a symbolic
#' expression, so a constant one left the copy dosed at the wrong time or over the wrong window (a silently
#' wrong gradient).  The infusion forms rxode2 itself declines for a symbolic modifier are declined here too.
#' @param jump `.rxAdjointDoseTangents()` result
#' @param dose dosing-modifier lines
#' @param kind `"bolus"` or `"infusion"`
#' @param kinds `.foceiAdjointDoseKinds()` of the data
#' @return `jump` with the missing lines, or the reason this model is not covered
#' @noRd
.foceiAdjointTangentConst <- function(jump, dose, kind, kinds) {
  .sp <- regmatches(jump$lines[1L], regexec("^\\s*split[A-Za-z]+\\(([^)]*)\\)", jump$lines[1L]))[[1]]
  if (length(.sp) < 2L) {
    return(jump)
  }
  .args <- trimws(strsplit(.sp[2L], ",", fixed = TRUE)[[1]])
  .re <- function(.fn, .s) {
    paste0("^\\s*", .fn, "\\(\\s*", gsub("([.\\\\|()^$*+?{}\\[\\]])", "\\\\\\1", .s, perl = TRUE), "\\s*\\)\\s*=")
  }
  .rhs <- function(.fn) sub("^[^=]*=\\s*", "", grep(.re(.fn, .args[1L]), dose, value = TRUE))
  .tg <- .args[-(1:2)]
  .lacks <- function(.fn) .tg[!vapply(.tg, function(.t) any(grepl(.re(.fn, .t), jump$lines)), logical(1))]
  .lag <- .rhs("(alag|lag)")
  .dur <- .rhs("dur")
  .add <- character(0)
  .mLag <- if (length(.lag)) .lacks("alag") else character(0)
  if (length(.mLag)) {
    # (only a modeled-duration infusion carries the copy's window; checked against the forward gradient)
    if (kind != "bolus" && (!length(.dur) || !isFALSE(kinds$infFixed) || !isFALSE(kinds$infDur))) {
      return("an eta in the bioavailability of a lagged infusion without a modeled duration is not covered")
    }
    .add <- c(.add, sprintf("alag(%s)=%s", .mLag, .lag[1L]))
  }
  # a copy that declares rate() (the same eta in f() and dur()) runs on its source's window: a dur() would take
  # that rate() out of use
  .mDur <- if (kind != "bolus" && length(.dur)) intersect(.lacks("dur"), .lacks("rate")) else character(0)
  if (length(.mDur)) {
    if (any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", .lag))) {
      return("an eta in the lag of an infusion with a modeled duration is not covered")
    }
    .add <- c(.add, sprintf("dur(%s)=%s", .mDur, .dur[1L]))
  }
  jump$lines <- c(jump$lines, .add)
  jump
}

#' Write each fixed `mtime()` variable as its value in the text the adjoint expands
#'
#' The variable is defined by the `mtime()` line of the model's prologue, which neither the expansion nor its
#' companion sees; its value (constants and covariates only, a moving one is declined) is read directly.  The
#' last declaration goes first: one may read an earlier one, whose own pass then expands it.
#' @param modTxt augmented-model body
#' @param mtime the model's generated `mtime()` lines
#' @return `modTxt` with each mtime variable replaced by its parenthesized value
#' @noRd
.foceiAdjointMtimeInline <- function(modTxt, mtime) {
  .re <- "^\\s*mtime\\(\\s*([A-Za-z._][A-Za-z0-9._]*)\\s*\\)\\s*[~=]\\s*(.*?);?\\s*$"
  for (.l in rev(grep(.re, .foceiUnbracket(mtime), value = TRUE, perl = TRUE))) {
    .v <- gsub(".", "\\.", sub(.re, "\\1", .l, perl = TRUE), fixed = TRUE)
    modTxt <- gsub(
      paste0("(?<![A-Za-z0-9_.])", .v, "(?![A-Za-z0-9_.])"),
      paste0("(", sub(.re, "\\2", .l, perl = TRUE), ")"),
      modTxt,
      perl = TRUE
    )
  }
  modTxt
}

#' Zero initial values of the tangent states of the states with an assigned initial value
#'
#' A steady-state dose assigns the initial values again before its search, but only those written as an
#' expression.  The tangents (`rx_as_<x>_<eta>`, and the second-order states `rx_sg_<x>`) of such a state
#' start again with it: a tangent that is zero there needs its own line (`0*THETA_1_`, not a numeric 0).
#' @param ic the initial-value lines of the base states
#' @param base all base states
#' @param st model states
#' @return character, the lines to add
#' @noRd
.foceiAdjointIcZero <- function(ic, base, st) {
  .lhs <- sub("^\\s*([A-Za-z0-9_.]+)\\(0\\).*$", "\\1", ic)
  .rhs <- trimws(sub(";\\s*$", "", sub("^[^=]*=", "", ic)))
  .x <- intersect(st, .lhs[is.na(suppressWarnings(as.numeric(.rhs)))])
  .copy <- unlist(lapply(.x, function(.s) {
    .b <- base[startsWith(base, paste0("rx_as_", .s, "_")) | base == paste0("rx_sg_", .s)]
    # (`rx_as_r_c_ETA_1_` belongs to state `r_c`, not to `r`)
    .long <- st[nchar(st) > nchar(.s) & startsWith(st, paste0(.s, "_"))]
    .b[!vapply(.b, function(.n) any(startsWith(.n, paste0("rx_as_", .long, "_"))), logical(1))]
  }))
  .copy <- setdiff(.copy, .lhs)
  if (length(.copy) == 0L) character(0) else paste0(.copy, "(0)=0*THETA_1_")
}

#' Replace the augmented model by its adjoint expansion
#'
#' Renames the eta-sensitivity states (`rx__sens_<x>_BY_<eta>__`) to base states `rx_as_<x>_<eta>`,
#' expands the model with rxode2's adjoint over the swept thetas and the eta directions (no output slots)
#' and keeps the kernel outputs (f, R, df/deta, dR/deta) as the expansion's output seeds: the engine forms
#' the covers and explicit terms of each seed set from the companion's output gradients, so the model has
#' no covector lhs.  The covariate scale of every covariate coefficient is an lhs (`rx_cs_<p>_`).
#' @param modTxt augmented-model body (ODEs, dosing, sensitivities, ICs, outputs)
#' @param st base ODE states
#' @param mfDirs eta directions with integrated state sensitivities
#' @param dose dosing-modifier lines
#' @param pastLines delay() history lines
#' @param split `.foceiAdjointSplit()`
#' @param mtime the model's generated `mtime()` lines
#' @param outs names of the seeded outputs (`NULL`: the kernel's f, R and their eta derivatives)
#' @param plain `TRUE`: the plain node model, without the one-pass blocks
#' @param lap the Laplace route's contracted states (`rx_sg_<x>`) and weight names, see `.foceiAdjointDoseJumps()`
#' @return list(text, ...) the expansion's metadata, or the reason it declines (character)
#' @noRd
.foceiAdjointBody <- function(
  modTxt,
  st,
  mfDirs,
  dose,
  pastLines,
  split,
  mtime = character(0),
  outs = NULL,
  plain = FALSE,
  lap = NULL
) {
  modTxt <- .foceiUnbracket(modTxt)
  dose <- .foceiUnbracket(dose)
  .lines <- strsplit(modTxt, "\n", fixed = TRUE)[[1]]
  .why <- .foceiAdjointDeclines(
    "text",
    list(lines = .lines, dose = dose, pastLines = pastLines, mfDirs = mfDirs, facts = split$facts, mtime = mtime)
  )
  if (!is.null(.why)) {
    return(.why)
  }
  modTxt <- .foceiAdjointMtimeInline(modTxt, mtime)
  .sens <- function(.x, .p) paste0("rx__sens_", .x, "_BY_", .p, "__")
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
    return("unrecognized sensitivity states")
  }
  .lines <- strsplit(modTxt, "\n", fixed = TRUE)[[1]]
  # plain: the first-order node model of an AGQ gradient: the states alone (no eta tangents), the outputs f and R
  # and their explicit sigma terms; every line that reads a tangent is dropped
  if (plain) {
    .lines <- .lines[!grepl("rx_as_", .lines, fixed = TRUE)]
  }
  .isOde <- grepl("^\\s*d/dt\\(", .lines)
  # the base: the model states and their eta sensitivities (a pruned tangent has no state)
  .base <- sub("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$", "\\1", .lines[.isOde])
  # (a model state named like a surviving tangent: checked here, the expansion merges the two)
  if (anyDuplicated(.base)) {
    return("a model state is named like an eta-sensitivity state")
  }
  .isDose <- grepl("^\\s*(f|alag|lag|rate|dur)\\(", .lines)
  .isIc <- grepl("^\\s*[A-Za-z0-9_.]+\\(0\\)\\s*=", .lines)
  .isOut <- !(.isOde | .isDose | .isIc)
  # the base states' initial values go through the expansion, which adds their
  # lambda(t0)' dX0/dtheta term
  .icState <- sub("^\\s*([A-Za-z0-9_.]+)\\(0\\).*$", "\\1", .lines)
  .isIcBase <- .isIc & .icState %in% .base
  .rev <- c(.lines[.isOde], .lines[.isDose], .lines[.isIcBase], .foceiAdjointIcZero(.lines[.isIcBase], .base, st))
  # an eta in a bioavailability or lag: the tangent states of the dosed compartments get the dose jump
  .tan <- function(.j, .k) {
    .n <- .ren[.sens(.j, .k)]
    if (is.na(.n) || !.n %in% .base) NA_character_ else unname(.n)
  }
  .lapJ <- if (!is.null(lap)) {
    list(
      sg = function(.j) {
        .n <- paste0("rx_sg_", .j)
        if (.n %in% .base) .n else NA_character_
      },
      weight = lap$weight
    )
  }
  .jump <- .foceiAdjointDoseJumps(c(.lines[.isOde][.base %in% st], dose), dose, mfDirs, .tan, split$facts, .lapJ)
  if (is.character(.jump)) {
    return(.jump)
  }
  # (rxFromSE() writes the bracket form of the eta and theta names)
  .jump$lines <- .foceiUnbracket(.jump$lines)
  # the directive stays in the model (rxode2's split is idempotent): its translation finds the copies of a
  # steady-state dose through the model's splitBolus() targets
  .rev <- c(.jump$lines, .rev)
  # the sweep's quadrature parameters: the swept thetas, then the eta directions
  .cs <- c(split$adjTheta, mfDirs)
  # a quadrature parameter that only the outputs read has no reverse term, only its explicit
  # one: declare it so the expansion takes it
  .thIn <- vapply(
    .cs,
    function(.t) any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), .rev)),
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
  .outs <- outs
  if (is.null(.outs)) {
    .outs <- if (plain) {
      c("rx_predf_", "rx_rvarf_")
    } else {
      c("rx_predf_", "rx_rvarf_", paste0("rx_f1_", mfDirs), paste0("rx_rvar1_", mfDirs))
    }
  }
  .x <- rxode2::.rxAdjointExpand(
    rxode2::rxModelVars(paste(.rev, collapse = "\n")),
    .cs,
    slots = FALSE,
    vjp = FALSE,
    jac = FALSE,
    stiff = {
      .stiff <- .nmRxFun(".rxAdjointMethodStiff")
      !is.null(.stiff) && isTRUE(.stiff("liblsodaadj"))
    },
    outputs1 = vapply(.outs, .outRhs, character(1))
  )
  if (!setequal(.x$st, .base)) {
    return("adjoint base-state layout mismatch")
  }
  .h <- .x$jacComp$h2
  if (is.null(.x$jacComp) || is.null(.h) || !length(.h$nb) || !identical(.h$nOutAll, length(.outs))) {
    return("the adjoint expansion has no output gradients")
  }
  # the a-posteriori check of rxode2's liblsodaadj reversal: the recorded state
  # holding d x_c / d eta_l (0-based, -1 when the tangent was pruned or c is not
  # a model state) at [l + nE * c], and the index of eta_l among the quadrature
  # parameters
  .nE <- length(mfDirs)
  .chkTan <- rep(-1L, .nE * length(.x$st))
  # only the generated tangent states can be a tangent's copy: a physical state whose name looks like one is not
  .tanSt <- ifelse(.x$st %in% st, NA_character_, .x$st)
  for (.c in if (plain) integer(0) else which(.x$st %in% st)) {
    .t <- match(paste0("rx_as_", .x$st[.c], "_", mfDirs), .tanSt) - 1L
    .chkTan[seq_len(.nE) + .nE * (.c - 1L)] <- ifelse(is.na(.t), -1L, .t)
  }
  # the blocks of the base states that repeat the model states' layout, for the engine's sweep on adjoints of
  # the states alone: one row per eta direction (its tangent states); entry = the base state (0-based) that is
  # the block's copy of base state c, else -1
  # (an eta direction whose tangents are all pruned gets no block: each block costs a seed buffer)
  .blk <- lapply(mfDirs, function(.p) match(paste0("rx_as_", .x$st, "_", .p), .tanSt) - 1L)
  # (the contracted states of the Laplace model obey the model states' linearized equations too: one more block)
  if (!is.null(.lapJ)) {
    .sg <- vapply(.x$st, function(.c) if (.c %in% st) .lapJ$sg(.c) else NA_character_, "")
    .blk <- c(.blk, list(match(.sg, .x$st) - 1L))
  }
  .blk <- unlist(.blk[vapply(.blk, function(.b) !all(is.na(.b)), logical(1))])
  .blk[is.na(.blk)] <- -1L
  # (rxode2 takes a base state outside every block for a model state and refuses every subject when that is wrong: then
  # no declaration, the sweep on all base states gives the same gradient)
  if (!all(.x$st %in% st | seq_along(.x$st) %in% (.blk + 1L))) {
    .blk <- integer(0)
  }
  .csL <- if (any(split$type == 2L)) sprintf("rx_cs_%d_=%s", which(split$type == 2L), split$scale[split$type == 2L])
  # (the first-order layout's fingerprint line is not the adjoint model's: rxode2() would refuse the adjoint states as
  # "other d/dt()" and the fit would fall back to the forward route)
  .txt <- .foceiUnbracket(paste(c(.x$text, .lines[.isIc & !.isIcBase], .lines[.isOut], .csL), collapse = "\n"))
  .txt <- paste(
    grep("^rx__sensEvFp__", strsplit(.txt, "\n", fixed = TRUE)[[1]], value = TRUE, invert = TRUE),
    collapse = "\n"
  )
  # the tangent states' dose records: the event table is translated once for every model of the fit, with
  # the model's own states, so the translation adds the split of the dose directive (.foceiAdjointDoseSplit())
  .dsp <- if (length(.jump$lines)) {
    list(
      states = .x$st,
      line = .jump$lines[1L],
      # which dosing modifiers each tangent state declares (the values are irrelevant to the translation)
      props = sub("=.*$", "=1", grep("^\\s*(f|alag|rate|dur)\\(rx_(as|sg)_", .jump$lines, value = TRUE))
    )
  }
  # the tangent states of the split come before the endpoints in the translation: dvid() would not follow
  if (length(.dsp) && !isTRUE(split$facts$nEndpoints == 1L)) {
    return("an eta in a dosing modifier with several endpoints is not covered")
  }
  if (length(.dsp) && !identical(.x$st[seq_along(st)], st)) {
    return("adjoint base-state order mismatch")
  }
  list(
    text = .txt,
    doseSplit = .dsp,
    nBase = length(.x$st),
    nOut = length(.outs),
    nPar = length(.cs),
    cs = if (length(.csL)) sprintf("rx_cs_%d_", which(split$type == 2L)),
    # the Jacobian companion: its entries, and its second table (the output gradients and, for a dosing
    # modifier or initial condition, their rows)
    jacComp = list(
      text = .foceiUnbracket(.x$jacComp$text),
      row = .x$jacComp$row,
      col = .x$jacComp$col,
      val = .x$jacComp$val,
      h2 = as.integer(rbind(.h$row, .h$u, .h$r, .h$val)),
      h2dim = as.integer(c(.h$nb, .h$nh, .h$nOut))
    ),
    chkTan = if (plain) integer(0) else as.integer(.chkTan),
    blk = if (plain) integer(0) else as.integer(.blk),
    chkPar = if (plain) integer(0) else length(split$adjTheta) + seq_len(.nE) - 1L,
    type = split$type,
    src = split$src,
    adjTheta = split$adjTheta,
    plain = plain
  )
}

#' Is the adjoint gradient of this fit the sweep Hessian's own?
#'
#' A trust fit the sweep Hessian serves takes its gradient, Hessian and covariance from the sweep model's forward
#' solve: the adjoint model's Jacobian companion is never built, and a point the sweep cannot serve stops the adjoint
#' fit (the forward gradient runs it again).
#' @param ui model UI holding the fit's control
#' @return logical(1)
#' @noRd
.foceiAdjointSweepOnly <- function(ui) {
  .p <- .foceiHessianSweepPlan(ui)
  isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE)) &&
    identical(rxode2::rxGetControl(ui, "outerOptTxt", ""), "trust") &&
    # the Laplace adjoint has no sweep Hessian
    !.foceiLapAdjScope(ui) &&
    .p$ask &&
    is.null(.p$why)
}

#' The inner model's statements inside an adjoint model
#'
#' The adjoint model integrates the inner model's system (the base states and their eta tangents, renamed
#' `rx_as_<x>_<eta>`) and has its f, R and eta derivatives as outputs, written in other expressions that round
#' differently, so its solve takes other steps.  To serve as the inner model it takes the inner model's own
#' statements (equations, dosing modifiers, initial values, outputs; states and temporaries renamed) in place of its
#' own for the same states: the objective is then the number the inner model gives.
#' @param inner `rxModelVars()` of the inner model
#' @param body the adjoint model's statements
#' @param txt the adjoint model's text (`body` with its parameter, compartment and endpoint lines)
#' @return the new statements, or `NULL` when the models differ (other outputs, other states) or a statement is of a
#'   kind that is not moved
#' @noRd
.foceiUnifyBody <- function(inner, body, txt) {
  .mv <- rxode2::rxModelVars(txt)
  .m <- regmatches(inner$state, regexec("^rx__sens_(.*)_BY_(ETA_[0-9]+_)__$", inner$state))
  .st <- vapply(
    seq_along(inner$state),
    function(.i) {
      if (length(.m[[.i]]) == 3L) paste0("rx_as_", .m[[.i]][2L], "_", .m[[.i]][3L]) else inner$state[.i]
    },
    character(1)
  )
  if (!identical(.st, .mv$state) || !any(inner$lhs == "rx_pred_")) {
    return(NULL)
  }
  # an output of the inner model the adjoint model does not have: other endpoints, censoring, a likelihood
  .has <- sub("^rx__sens_rx_pred__BY_(ETA_[0-9]+_)__$", "rx_f1_\\1", inner$lhs)
  .has <- sub("^rx__sens_rx_r__BY_(ETA_[0-9]+_)__$", "rx_rvar1_\\1", .has)
  .has[.has == "rx_pred_"] <- "rx_predf_"
  .has[.has == "rx_r_"] <- "rx_rvarf_"
  if (!all(.has %in% .mv$lhs)) {
    return(NULL)
  }
  .split <- function(.x) {
    .l <- trimws(unlist(strsplit(paste(.x, collapse = "\n"), "\n", fixed = TRUE)))
    sub(";$", "", .l[nzchar(.l)])
  }
  .in <- .split(inner$model[["normModel"]])
  .in <- .in[!grepl("^(params?|cmt|dvid|mtime|locf|linear|nocb|midpoint)\\(", .in)]
  .in <- gsub("(ETA|THETA)\\[([0-9]+)\\]", "\\1_\\2_", .in)
  .lhsRe <- "^((d/dt|f|F|alag|lag|rate|dur)\\([^()]+\\)|[A-Za-z_.][A-Za-z0-9_.]*(\\(0\\))?)[=~]"
  if (!all(grepl(.lhsRe, .in)) || any(grepl("[{}]|linCmt|delay\\(|past\\(", .in))) {
    return(NULL)
  }
  .target <- function(.l) sub("[=~].*$", "", .l)
  .out <- .target(.in) %in% c(inner$lhs, "rx_yj_", "rx_lambda_", "rx_hi_", "rx_low_")
  # the other assignments are temporaries: their own names, apart from the adjoint model's
  .tmp <- .target(.in)[!.out]
  .tmp <- unique(.tmp[!grepl("(", .tmp, fixed = TRUE) & !startsWith(.tmp, "rx__")])
  .from <- c(inner$state, .tmp)
  .to <- c(.st, sub("^(rx_)?", "rx_in_", .tmp))
  .words <- gregexpr("[A-Za-z_.][A-Za-z0-9_.]*", .in)
  regmatches(.in, .words) <- lapply(regmatches(.in, .words), function(.w) {
    .i <- match(.w, .from)
    ifelse(is.na(.i), .w, .to[.i])
  })
  .own <- .split(rxode2::rxModelVars(paste(body, collapse = "\n"))$model[["normModel"]])
  .own <- .own[!grepl("^params?\\(", .own)]
  .own <- .own[!(grepl(.lhsRe, .own) & .target(.own) %in% .target(.in))]
  # equations where the adjoint model's first one stood (after its temporaries), outputs at the end
  .i <- max(0L, which(startsWith(.own, "d/dt("))[1L] - 1L, na.rm = TRUE)
  c(append(.own, .in[!.out], after = .i), .in[.out])
}

#' The adjoint route's part of the pooled gradient setup
#'
#' The lhs column of every covariate scale, the structural thetas' types and the compiled companion with
#' its tables.
#' @param am augmented model (`augMod`, `adj`)
#' @param ui model UI (the data's facts)
#' @return list for the C++ loader, or NULL when the companion does not build
#' @noRd
.foceiAdjointSetup <- function(am, ui = NULL, sweepOnly = FALSE) {
  .a <- am[["adj"]]
  # a steady-state dose with a modeled rate() / dur(): rxode2 refuses a subject whose infusion is as long as the
  # interval (or longer), and the finite difference that takes over for a refused subject is not exact there
  .fa <- if (!is.null(ui)) rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
  .ssMod <- (isTRUE(.fa$ss) || isTRUE(.fa$anySs)) && isTRUE(.fa$dose$infModel)
  .lhs <- rxode2::rxModelVars(am$augMod)$lhs
  .cs <- rep(NA_integer_, length(.a$type))
  .cs[.a$type == 2L] <- match(.a$cs, .lhs)
  # sweepOnly: the sweep Hessian's solve serves every gradient, so the Jacobian companion is not compiled
  .comp <- if (sweepOnly) {
    list(trans = character(0), n = 0L)
  } else {
    .foceiHessianSweepCompanion(am, .a$jacComp$text)
  }
  if (is.null(.comp) || is.null(.comp$trans) || anyNA(.cs[.a$type == 2L])) {
    return(NULL)
  }
  .cs[is.na(.cs)] <- 0L
  list(
    adjType = as.integer(.a$type),
    adjSrc = as.integer(.a$src),
    adjScale = as.integer(.cs - 1L),
    adjNbase = as.integer(.a$nBase),
    adjNout = as.integer(.a$nOut),
    adjNp = as.integer(.a$nPar),
    adjChkTan = if (isTRUE(getOption("nlmixr2est.adjointCheck", TRUE))) as.integer(.a$chkTan) else integer(0),
    adjChkPar = as.integer(.a$chkPar),
    adjBlk = if (isTRUE(getOption("nlmixr2est.adjointBlocks", TRUE))) as.integer(.a$blk) else integer(0),
    adjTrans = .comp$trans,
    adjN = .comp$n,
    adjSweepOnly = sweepOnly,
    adjJacRow = as.integer(.a$jacComp$row),
    adjJacCol = as.integer(.a$jacComp$col),
    adjJacVal = as.integer(.a$jacComp$val),
    adjH2 = as.integer(.a$jacComp$h2),
    adjH2Dim = as.integer(.a$jacComp$h2dim),
    adjMethod = as.integer(rxode2::odeMethodToInt(NULL)[["liblsodaadj"]]),
    adjRefuseAll = as.integer(.ssMod)
  )
}

#' Declare an adjoint model's parameters in the solve pool's order
#'
#' A subject's parameter vector is laid out once, for the model that sizes the solve pool, and every model of the fit
#' reads it by position.  A generated model orders the parameters it does not declare (DV, CMT) by first use in its own
#' text, which is not the inner models' order: when the adjoint model then sizes the pool, the inner model reads them
#' from the wrong slot (the objective of a `t` endpoint changed with the flag), and when it does not, the adjoint
#' model cannot be solved in the pool.  The model bundle hands the inner models' order over in
#' `nlmixr2global$foceiPoolParams` while it builds the outer model.
#' @param modTxt model text
#' @param private parameters of this model alone, declared last
#' @param drop pool parameters this model is not given (the Laplace weights of a plain node model)
#' @return the text with a leading `param()` line (unchanged without the pool's order and without private ones)
#' @noRd
.foceiPoolParamLine <- function(modTxt, private = character(0), drop = character(0)) {
  .p0 <- setdiff(rxode2::rxModelVars(modTxt)$params, private)
  .pool <- setdiff(.foceiUnbracket(nlmixr2global$foceiPoolParams), drop)
  if (length(.pool) && all(.p0 %in% .pool)) {
    .p0 <- .pool
  } else if (!length(private)) {
    return(modTxt)
  }
  paste0("param(", paste(c(.p0, private), collapse = ", "), ")\n", modTxt)
}

#' The parameter order the solve pool's model declares
#'
#' The models that read their parameters by position from the pool's vector (the inner family) need every parameter
#' they READ in the pool model, in their order: the first model's parameters, then each further model's that its
#' compiled text reads and the pool does not have yet.  A name a model only declares (a constant assigned in the model)
#' stays out.
#' @param ... rxode2 models (`NULL` is skipped); the first one gives the order
#' @param extra parameters of peers not built yet that they read, appended when the pool lacks them
#' @return character vector, or `NULL` without a model
#' @noRd
.foceiPoolParams <- function(..., extra = character(0)) {
  .pool <- NULL
  for (.m in list(...)) {
    if (is.null(.m)) {
      next
    }
    .mv <- rxode2::rxModelVars(.m)
    if (is.null(.pool)) {
      .pool <- .mv$params
      next
    }
    .txt <- .mv$model[["normModel"]]
    for (.p in setdiff(.mv$params, .pool)) {
      if (nmTextReads(.txt, .p)) {
        .pool <- c(.pool, .p)
      }
    }
  }
  if (!is.null(.pool)) {
    .pool <- c(.pool, setdiff(extra, .pool))
  }
  .pool
}

#' Say once that an `adjointGrad = TRUE` fit runs the forward gradient
#' @param why the reason
#' @param ui the fit's ui, which keeps the reason in its `declines`
#' @return invisibly the message
#' @noRd
.foceiAdjointSay <- function(why, ui = NULL) {
  # (the fit of the same call without the flag: the forward analytic gradient only where that call has fast = TRUE)
  .m <- sprintf("adjointGrad: %s; fitting as with adjointGrad = FALSE", why)
  .foceiDecline(ui, "adjointGrad", why, .m, fun = .minfo)
  invisible(.m)
}

#' A declined adjoint fit is the fit of the same call without `adjointGrad`
#'
#' `adjointGrad = TRUE` defaults `fast`, `etaPolish` and, through them, the outer optimizer and more; a decline of the
#' route must give back every default the flag changed, so that the fit is identical (objective, estimates, evaluation
#' counts) to the same call without the flag: the flag leaves no trace.  The control of that call is rebuilt from the
#' arguments as they were passed (`control$adjointPassed`).
#' @param ui decompressed model UI holding the control
#' @return invisibly NULL
#' @noRd
.foceiAdjointUndo <- function(ui) {
  .ctl <- tryCatch(get("control", envir = ui), error = function(e) NULL)
  rxode2::rxAssignControlValue(ui, "adjointGrad", FALSE)
  .pass <- .ctl$adjointPassed
  if (is.null(.ctl) || is.null(.pass)) {
    return(invisible(NULL))
  }
  # the control of the same call without the flag: every default the flag changed (fast, etaPolish, the outer
  # optimizer, ...) is what that call would have had.  Only the fields where the two builds differ are given
  # back, so what the fit changed in its control since (the data facts, the model's own settings) stays.
  .quiet <- function(x) suppressWarnings(suppressMessages(x))
  .with <- .quiet(do.call(foceiControl, c(.pass, list(adjointGrad = TRUE))))
  .plain <- .quiet(do.call(foceiControl, .pass))
  for (.n in union(names(.with), names(.plain))) {
    if (!identical(.with[[.n]], .plain[[.n]]) && !.n %in% c("adjointGrad", "adjointPassed")) {
      rxode2::rxAssignControlValue(ui, .n, .plain[[.n]])
    }
  }
  rxode2::rxAssignControlValue(ui, "adjointPassed", NULL)
  invisible(NULL)
}

#' The sweep serves an `adjointGrad = TRUE` fit and no adjoint is run: the polish the flag switched off is given back
#'
#' `etaPolish = "none"` is what the adjoint needs; an `etaPolish` the caller passed stays.
#' @param ui model UI holding the fit's control
#' @param env the fit environment, whose control is already built
#' @return invisibly NULL
#' @noRd
.foceiAdjointSweepPolish <- function(ui, env) {
  .pass <- rxode2::rxGetControl(ui, "adjointPassed", NULL)
  if (is.null(.pass) || !is.null(.pass[["etaPolish"]])) {
    return(invisible(NULL))
  }
  .polish <- suppressWarnings(suppressMessages(do.call(foceiControl, .pass)))$etaPolish
  rxode2::rxAssignControlValue(ui, "etaPolish", .polish)
  env$control$etaPolish <- .polish
  invisible(NULL)
}

#' Set up an `adjointGrad = TRUE` fit: the data facts, and the forward gradient when the decline table
#' rules the route out before anything is built
#' @param ui model UI holding the fit's control
#' @param data the fit's data
#' @return invisibly NULL
#' @noRd
.foceiAdjointPrepare <- function(ui, data) {
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(invisible(NULL))
  }
  .facts <- .foceiAdjointFacts(ui, data)
  rxode2::rxAssignControlValue(ui, "adjointDataFacts", .facts)
  # (a censored fit the Laplace route does not cover has already lost `fast` for this reason: say it)
  .why <- if (isTRUE(.facts$cens)) .foceiLapAdjCensWhy(ui)
  if (is.null(.why)) {
    .dir <- tryCatch(if (.foceiLapAdjScope(ui)) .foceiOuterDirsLL(ui) else .foceiOuterDirs(ui), error = function(e) {
      NULL
    })
    if (is.null(.foceiAdjointSplit(ui, .dir))) .why <- .foceiAdjointWhy$split
  }
  if (!is.null(.why)) {
    .foceiAdjointSay(.why, ui)
    .foceiAdjointUndo(ui)
  }
  invisible(NULL)
}

#' Does an error message say that rxode2 refused a subject of the adjoint solve at run time?
#' @param msg error message
#' @return logical
#' @noRd
.foceiAdjointRefusedMsg <- function(msg) {
  grepl(
    paste0(
      "^adjointGrad: (rxode2 declined|the second-order sensitivities of the adjoint solve",
      "|the adjoint gradient was refused|the quadrature grid or its weights)"
    ),
    msg
  )
}

#' Did rxode2 refuse a subject of the adjoint solve at run time (the C++ gradient stopped the fit)?
#' @param x result of `try(.foceiFitInternal())`
#' @return logical
#' @noRd
.foceiAdjointRefused <- function(x) {
  .foceiAdjointRefusedMsg(conditionMessage(attr(x, "condition")))
}

#' The model text of the event translation of an adjoint fit with dose-jump tangents
#'
#' The tangent states are states of the adjoint's forward model only, so the one translation of the data
#' (`.foceiPreProcessData()`) gets them as dummy states in the adjoint's order together with the split
#' directive; the other models of the fit ignore a dose into a compartment they do not have.
#' @param mod model text the data are translated with
#' @param cmt the compartment and endpoint lines that follow the model
#' @param env fit environment
#' @return the text, extended when the adjoint expansion splits the doses
#' @noRd
.foceiAdjointDoseSplit <- function(mod, cmt, env) {
  .ds <- tryCatch(env$model$outerMeta[["adj"]]$doseSplit, error = function(e) NULL)
  if (is.null(.ds)) {
    return(paste0(mod, "\n", cmt))
  }
  .st <- rxode2::rxModelVars(mod)$state
  if (!identical(.ds$states[seq_along(.st)], .st)) {
    stop("adjointGrad: the states of the adjoint model do not follow the states of the model", call. = FALSE)
  }
  # (the tangent states declare the dosing modifiers of the adjoint model, so the translation marks the tangent
  # records for the model that solves them, whichever model sizes the pool)
  paste(c(mod, sprintf("d/dt(%s)=0", .ds$states[-seq_along(.st)]), .ds$props, .ds$line, cmt), collapse = "\n")
}
