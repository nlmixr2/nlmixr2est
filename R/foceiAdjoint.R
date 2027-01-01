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
    all(c("jac", "hvp", "outputs", "hess", "outputs1", "stiffSp") %in% names(formals(.expand))) &&
    !is.null(.nmRxFun(".rxAdjointVjpModel")) &&
    "liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL))
}

#' Does the installed rxode2 move the tangent states of an adjoint model at every dosing record?
#'
#' The event jumps of `eventSens = "jump"` then move them, at steady states too, and the backward sweep of every adjoint
#' engine is the transpose of these jumps (nlmixr2/rxode2#2928).
#' @return logical
#' @noRd
.foceiAdjointTanJump <- function() {
  .f <- .nmRxFun(".rxAdjointDoseFixes")
  !is.null(.f) && isTRUE(unname(.f()["tanJumpSs"]))
}

#' The steady-state and dosing-modifier fixes of the installed rxode2
#'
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
  # M2/M4 bounds (a finite LIMIT on an observation, whatever its CENS), which an estimated lambda also moves
  .f$limit <- !is.null(.d) &&
    "LIMIT" %in% names(.d) &&
    any(is.finite(suppressWarnings(as.numeric(.d[["LIMIT"]]))) & .foceiAdjointObsRows(.d))
  # replace / multiply records set a state and its tangents (rx_as_*, base states of the adjoint model)
  if (any(.rxFoceiCarryPlainEvid(data)$EVID %in% c(5, 6))) {
    .f$evBad <- TRUE
  }
  # (the event jumps do not move the second-order states of the Laplace model)
  .f$jump <- .foceiAdjointTanJump() && !.foceiLapAdjScope(ui)
  .f
}

#' Do some dosing modifiers read an eta?
#' @param dose dosing-modifier lines, or their right-hand sides
#' @return logical(1)
#' @noRd
.foceiAdjointEtaDose <- function(dose) {
  any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", dose))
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

#' The adjoint engines: the fit's solver (`rxControl(method =)`) and the rxode2 method that runs it forward and
#' backward, the recorded steps of that same solver reversed exactly
#'
#' One row per covered solver.  The engine is chosen from the user's method at set-up, here, and nowhere else.
#' A solver without a row is declined by name.
#' @noRd
.foceiAdjointEngines <- c(
  liblsoda = "liblsodaadj",
  dop853 = "dop853s",
  ros4 = "ros4s",
  radauiia5 = "radauiia5s"
)

#' The adjoint engine of a solver, by name
#' @param method solver name
#' @return the rxode2 adjoint method name, or `NA_character_` when the solver is not covered (or this rxode2 lacks
#'   its engine)
#' @noRd
.foceiAdjointEngine <- function(method) {
  .e <- unname(.foceiAdjointEngines[method])
  if (length(.e) == 1L && (identical(.e, "liblsodaadj") || .foceiAdjointTanJump())) .e else NA_character_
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
    trustHessian = function(x) {
      if (identical(rxode2::rxGetControl(x$ui, "outerTrustHessian", "auto")[1L], "analytic")) {
        "outerTrustHessian = \"analytic\" is not covered"
      }
    },
    solver = function(x) {
      .n <- .foceiAdjointSolver(x$ui)
      if (is.na(.foceiAdjointEngine(.n))) {
        .ok <- Filter(function(.m) !is.na(.foceiAdjointEngine(.m)), names(.foceiAdjointEngines))
        paste0("the '", .n, "' solver is not covered (", paste(.ok, collapse = ", "), " only)")
      }
    },
    etaPolish = function(x) {
      if (!identical(as.character(rxode2::rxGetControl(x$ui, "etaPolish", "none")), "none")) {
        "etaPolish is not covered (etaPolish = \"none\")"
      }
    },
    agq = function(x) {
      if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 0L)) > 0L) "AGQ or Laplace (nAGQ > 0) is not covered"
    },
    ll = function(x) {
      if (isTRUE(tryCatch(.foceiLLGradInScope(x$ui), error = function(e) FALSE))) {
        "an ll() endpoint (the exact Laplace) is not covered"
      }
    },
    det = function(x) {
      if (identical(rxode2::rxGetControl(x$ui, "detHessian", "focei"), "conditional")) {
        "detHessian = \"conditional\" is not covered"
      }
    },
    linCmt = function(x) if (.foceiUsesLinCmt(x$ui)) "a linCmt() model is not covered",
    lambda = function(x) .foceiAdjointLambdaWhy(x),
    events = function(x) {
      if (isTRUE(x$facts$evBad) && !isTRUE(x$facts$jump)) {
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
    # an rxode2 whose event jumps do not move the tangent states; with them the backward sweep is still not the
    # transpose of a modeled rate or duration that moves with the clock or a covariate
    dose = function(x) {
      .re <- paste(
        c("t", "time", "tad0?", "tafd0?", "tlast0?", "tfirst0?", "dose0?", "dosenum", "podo0?", x$facts$tv),
        collapse = "|"
      )
      .moves <- function(.d) any(.foceiReads(sub("^[^=]*=", "", .d), paste0("(", .re, ")")))
      if (isTRUE(x$facts$jump)) {
        if (.moves(grep("^\\s*(rate|dur)\\(", x$dose, value = TRUE))) {
          return("a modeled rate or duration reading time or a time-varying covariate is not covered")
        }
        return(NULL)
      }
      if (.foceiAdjointEtaDose(x$dose)) {
        return("an eta in a dosing modifier needs an rxode2 whose event jumps move the tangent states")
      }
      # (one that reads thetas alone moves no tangent: the reverse of the jumps serves it, in the Laplace model too)
      if (!.foceiAdjointTanJump() && isTRUE(x$facts$anySs) && any(grepl("^\\s*(rate|dur)\\(", x$dose))) {
        return("a modeled rate or duration with steady-state doses is not covered")
      }
      .rhs <- trimws(sub("^[^=]*=", "", x$dose))
      if (any(vapply(.rhs, function(.l) .foceiVaries(str2lang(sub(";$", "", .l)), x$facts$tv), logical(1)))) {
        "a dosing modifier reading time or a time-varying covariate is not covered"
      }
    }
  )
)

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
#' @return list(dirs, adjTheta, type, src, scale, facts, focei), or NULL when the adjoint does not apply
#'   (the reason is in `.foceiAdjointWhy$split`)
#' @noRd
.foceiAdjointSplit <- function(ui, dir) {
  .foceiAdjointWhy$split <- NULL
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(NULL)
  }
  .facts <- rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
  .x <- list(ui = ui, dir = dir, facts = .facts)
  # an ll() / est = "laplace" fit has its own table (foceiAdjointLaplace.R)
  .why <- if (.foceiLapAdjScope(ui)) .foceiLapAdjDecline(.x) else .foceiAdjointDeclines("control", .x)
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
    focei = isTRUE(as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) == 1L),
    engine = .foceiAdjointEngine(.foceiAdjointSolver(ui))
  )
}

#' The dose kinds of the data
#'
#' `bolus`: bolus records; `infDur`: infusions of a data duration (`DUR`); `infRate`: infusions of a
#' fixed (`RATE > 0`) or modeled (`RATE = -1`) rate or of a modeled duration (`RATE = -2`: the
#' translated start and stop of a split record do not pair again when the pooled solve translates them once more).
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
#' @return list(text, ...) the expansion's metadata, or the reason it declines (character)
#' @noRd
.foceiAdjointBody <- function(modTxt, st, mfDirs, dose, pastLines, split, mtime = character(0), outs = NULL) {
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
  .isOde <- grepl("^\\s*d/dt\\(", .lines)
  # the base: the model states and their eta sensitivities (a pruned tangent has no state)
  .base <- sub("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$", "\\1", .lines[.isOde])
  .isDose <- grepl("^\\s*(f|alag|lag|rate|dur)\\(", .lines)
  .isIc <- grepl("^\\s*[A-Za-z0-9_.]+\\(0\\)\\s*=", .lines)
  .isOut <- !(.isOde | .isDose | .isIc)
  # the base states' initial values go through the expansion, which adds their
  # lambda(t0)' dX0/dtheta term
  .icState <- sub("^\\s*([A-Za-z0-9_.]+)\\(0\\).*$", "\\1", .lines)
  .isIcBase <- .isIc & .icState %in% .base
  .rev <- c(.lines[.isOde], .lines[.isDose], .lines[.isIcBase], .foceiAdjointIcZero(.lines[.isIcBase], .base, st))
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
    .outs <- c("rx_predf_", "rx_rvarf_", paste0("rx_f1_", mfDirs), paste0("rx_rvar1_", mfDirs))
  }
  # (the stiff engines read dJ/dy and dJ/dtheta as rows of the companion too)
  .stiff <- rxode2::.rxAdjointMethodStiff(split$engine)
  .x <- rxode2::.rxAdjointExpand(
    rxode2::rxModelVars(paste(.rev, collapse = "\n")),
    .cs,
    slots = FALSE,
    vjp = FALSE,
    jac = FALSE,
    stiff = .stiff,
    stiffSp = .stiff,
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
  for (.c in which(.x$st %in% st)) {
    .t <- match(paste0("rx_as_", .x$st[.c], "_", mfDirs), .x$st) - 1L
    .chkTan[seq_len(.nE) + .nE * (.c - 1L)] <- ifelse(is.na(.t), -1L, .t)
  }
  .csL <- if (any(split$type == 2L)) sprintf("rx_cs_%d_=%s", which(split$type == 2L), split$scale[split$type == 2L])
  .txt <- .foceiUnbracket(paste(c(.x$text, .lines[.isIc & !.isIcBase], .lines[.isOut], .csL), collapse = "\n"))
  list(
    text = .txt,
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
    engine = split$engine,
    chkTan = as.integer(.chkTan),
    chkPar = length(split$adjTheta) + seq_len(.nE) - 1L,
    type = split$type,
    src = split$src,
    adjTheta = split$adjTheta
  )
}

#' The adjoint route's part of the pooled gradient setup
#'
#' The lhs column of every covariate scale, the structural thetas' types and the compiled companion with
#' its tables.
#' @param am augmented model (`augMod`, `adj`)
#' @return list for the C++ loader, or NULL when the companion does not build
#' @noRd
.foceiAdjointSetup <- function(am) {
  .a <- am$adj
  .lhs <- rxode2::rxModelVars(am$augMod)$lhs
  .cs <- rep(NA_integer_, length(.a$type))
  .cs[.a$type == 2L] <- match(.a$cs, .lhs)
  .comp <- .foceiHessianSweepCompanion(am, .a$jacComp$text)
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
    # (liblsodaadj's reversal is checked afterwards; the one-step engines reverse their recorded stages exactly)
    adjChkTan = if (identical(.a$engine, "liblsodaadj") && isTRUE(getOption("nlmixr2est.adjointCheck", TRUE))) {
      as.integer(.a$chkTan)
    } else {
      integer(0)
    },
    adjChkPar = as.integer(.a$chkPar),
    adjTrans = .comp$trans,
    adjN = .comp$n,
    adjJacRow = as.integer(.a$jacComp$row),
    adjJacCol = as.integer(.a$jacComp$col),
    adjJacVal = as.integer(.a$jacComp$val),
    adjH2 = as.integer(.a$jacComp$h2),
    adjH2Dim = as.integer(.a$jacComp$h2dim),
    adjMethod = as.integer(rxode2::odeMethodToInt(NULL)[[.a$engine]])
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
#' @return the text with a leading `param()` line (unchanged without the pool's order and without private ones)
#' @noRd
.foceiPoolParamLine <- function(modTxt, private = character(0)) {
  .p0 <- setdiff(rxode2::rxModelVars(modTxt)$params, private)
  .pool <- .foceiUnbracket(nlmixr2global$foceiPoolParams)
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

#' Did rxode2 refuse a subject of the adjoint solve at run time (the C++ gradient stopped the fit)?
#' @param x result of `try(.foceiFitInternal())`
#' @return logical
#' @noRd
.foceiAdjointRefused <- function(x) {
  grepl(
    paste0(
      "^adjointGrad: (rxode2 declined|the second-order sensitivities of the adjoint solve",
      "|the adjoint gradient was refused)"
    ),
    conditionMessage(attr(x, "condition"))
  )
}
