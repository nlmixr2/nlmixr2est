#' Is the trust-region outer Hessian formed by one backward sweep?
#'
#' Internal switch `options(nlmixr2est.outerHessianSweep = TRUE)`: the third-order contractions (and
#' the theta-theta second-order ones) of the exact outer Hessian come from one seeded reverse sweep
#' of liblsoda's recorded steps (the sweep's own solve, whatever solver the fit uses) with pair quadratures, over
#' the minimal second-order model, instead of
#' finite differences of the full second-order model along every eta.  Needs an rxode2 with the
#' second-derivative block of the Jacobian companion.
#' @return logical
#' @noRd
.foceiHessianSweep <- function() {
  isTRUE(getOption("nlmixr2est.outerHessianSweep", FALSE)) &&
    all(.rxode2Optional()[c("adjSeedKSet", "adjPairSet", "adjJacSet", "adjJac2Set", "adjLayoutSwap")]) &&
    "jac" %in% names(formals(rxode2::.rxAdjointExpand))
}

#' Does the fit's ODE solver leave the sweep Hessian out?
#'
#' The sweep solves the outer model itself, by liblsoda with its steps recorded, whatever solver the fit uses.
#' Its Hessian is the fit's to the solver tolerance when that solver controls its error; a fixed-step
#' solver's objective can be further from the ODE solution, so such a fit keeps main's Hessian.
#' @param rxControl the fit's `rxode2::rxControl()`
#' @return the reason, or `NULL` when the sweep serves the solver
#' @noRd
.foceiHessianSweepSolverWhy <- function(rxControl) {
  .t <- rxode2::odeMethodToInt(NULL)
  .int <- function(.m) if (is.character(.m)) unname(.t[.m]) else as.integer(.m)
  .m <- .int(rxControl$method)
  # a composite method ("dop853+ros4") also has a stiff secondary
  .s2 <- rxControl$stiff2
  if (!is.null(.s2) && .int(.s2) > 0L) {
    .m <- c(.m, .int(.s2))
  }
  # rxode2's error-controlled methods: lsoda, dop853, liblsoda, the Boost and libode pairs, cvode, lsode, bdf
  .ok <- c(0:2, 5L, 7L, 10L, 11L, 13L, 21L, 24:31, 38L, 65:108)
  .bad <- .m[!(.m %in% .ok)]
  if (length(.bad) == 0L) {
    return(NULL)
  }
  paste0("the '", names(.t)[match(.bad[1], .t)], "' solver is not covered (error-controlled CPU solvers only)")
}

#' Why a trust fit asked for the sweep Hessian keeps main's exact Hessian (finite-differenced third-order
#' sensitivities over the full second-order model), or `NULL` when the sweep serves it
#' @param ui model UI holding the fit's control
#' @return character(1) or `NULL`
#' @noRd
.foceiHessianSweepWhy <- function(ui) {
  .f <- rxode2::rxGetControl(ui, "hessianSweepFacts", NULL)
  .solver <- .foceiHessianSweepSolverWhy(rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl()))
  if (!is.null(.solver)) {
    .solver
  } else if (.foceiUsesLinCmt(ui)) {
    # by design (#1860): solving the ODE translation for the sweep was no faster for one- and
    # two-compartment models, and the fit keeps the closed-form solution the model asks for
    paste0(
      "a linCmt() model is not covered (the sweep reverses the steps of an ODE solve; ",
      "the fit keeps the closed-form solution)"
    )
  } else if (is.null(.f)) {
    "the data could not be read"
  } else if (isTRUE(.f$ss)) {
    if (isTRUE(.f$evPairs)) {
      "lagged steady-state doses in classic EVID form are not covered"
    } else {
      "steady-state doses are not covered"
    }
  } else if (isTRUE(.f$evBad) && !(isTRUE(.f$evPairs) && .foceiHessianSweepOffEvents())) {
    if (isTRUE(.f$evPairs)) {
      "compartment-off or EVID = 7 records are not covered"
    } else {
      "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
    }
  } else if (isTRUE(.f$evOff) && .foceiHessianSweepLagReadsDir(ui)) {
    # (the engine's pair rows are NA there: a lag that reads an eta at an off, on or phantom record)
    "compartment-off or EVID = 7 records with a lag time that reads an eta or an estimated parameter are not covered"
  } else if (isTRUE(.f$resetModInf)) {
    "a reset (EVID = 3 or 4) after the start of a modeled rate() or dur() infusion, which it may cut, is not covered"
  } else {
    NULL
  }
}

#' Does a lag time (`alag()` / `lag()`) of the model read an eta or an estimated theta, through any chain of
#' assignments?  A model whose lag cannot be read counts as reading one.
#' @param ui model UI
#' @return logical
#' @noRd
.foceiHessianSweepLagReadsDir <- function(ui) {
  .ex <- tryCatch(ui$lstExpr, error = function(e) NULL)
  .df <- tryCatch(ui$iniDf, error = function(e) NULL)
  if (is.null(.ex) || is.null(.df)) {
    return(TRUE)
  }
  .dir <- .df$name[
    !is.na(.df$neta1) | (!is.na(.df$ntheta) & is.na(.df$err) & !.df$fix)
  ]
  .st <- new.env(parent = emptyenv()) # what the walk collects
  .st$reads <- list()
  .st$lag <- character(0)
  .walk <- function(.e, .ctx) {
    if (!is.call(.e)) {
      return(invisible())
    }
    .f <- as.character(.e[[1L]])[1L]
    if (.f %in% c("<-", "=") && length(.e) == 3L) {
      .l <- .e[[2L]]
      .v <- unique(c(.ctx, all.vars(.e[[3L]])))
      if (is.call(.l) && as.character(.l[[1L]])[1L] %in% c("alag", "lag")) {
        .st$lag <- c(.st$lag, .v)
      } else if (is.name(.l)) {
        .st$reads[[as.character(.l)]] <- unique(c(.st$reads[[as.character(.l)]], .v))
      }
    } else if (.f == "if" && length(.e) >= 3L) {
      .c <- unique(c(.ctx, all.vars(.e[[2L]])))
      for (.i in 3:length(.e)) {
        .walk(.e[[.i]], .c)
      }
    } else if (.f == "{") {
      for (.i in seq_along(.e)[-1L]) {
        .walk(.e[[.i]], .ctx)
      }
    }
    invisible()
  }
  for (.e in .ex) {
    .walk(.e, character(0))
  }
  .seen <- character(0)
  .todo <- unique(.st$lag)
  while (length(.todo)) {
    .x <- .todo[1L]
    .todo <- .todo[-1L]
    if (!(.x %in% .seen)) {
      .seen <- c(.seen, .x)
      .todo <- c(.todo, .st$reads[[.x]])
    }
  }
  any(.seen %in% .dir)
}

#' Is the outer optimizer one the sweep Hessian serves: `"trust"`, or a function (`outerOpt = <function>`)
#' that reads `control$hessian`?
#' @param ui model UI holding the fit's control
#' @return logical
#' @noRd
.foceiHessianSweepOpt <- function(ui) {
  rxode2::rxGetControl(ui, "outerOptTxt", "") %in% c("trust", "custom") || .foceiOuterOptUserHessian(ui)
}

#' The grid decision of a trust fit that may use the sweep Hessian
#'
#' Made once, at model-build time, from the option, the control and the data facts (the cache digest
#' records it).  `ask`: the sweep Hessian is on and applies to this kind of fit (FOCEI or FOCE,
#' `outerOpt = "trust"` with the analytic outer Hessian); `why`: the reason it cannot serve it, or
#' `NULL` when it can (the model-dependent reason, that the sweep model does not build, is added by
#' `rxUiGet.foceiOuter`).
#' @param ui model UI holding the fit's control
#' @param caller `.analyticGradCaller(ui)`
#' @param dirLL the ll() direction set, or `NULL`
#' @return list(ask, why)
#' @noRd
.foceiHessianSweepPlan <- function(ui, caller = .analyticGradCaller(ui), dirLL = NULL) {
  .ask <- isTRUE(getOption("nlmixr2est.outerHessianSweep", FALSE)) &&
    .foceiHessianSweepOpt(ui) &&
    .foceiOuterWantsHessian(ui) &&
    identical(caller, "focei")
  # an ll() / est = "laplace" fit: the sweep runs over the contracted model of its own (`rxUiGet.foceiOuterSweep`),
  # with the Laplace adjoint's decline table (what that model and the engine cover)
  .ll <- .ask && (!is.null(dirLL) || .foceiLapAdjScope(ui))
  .why <- if (!.ask) {
    NULL
  } else if (!.foceiHessianSweep()) {
    "the installed rxode2 does not provide the sweep (pair quadratures)"
  } else if (.ll) {
    .facts <- rxode2::rxGetControl(ui, "adjointDataFacts", NULL)
    .foceiLapAdjDecline(list(ui = ui, dir = dirLL, facts = .facts), skip = .foceiLapSweepSkip)
  } else if (
    as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L &&
      as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) == 0L
  ) {
    "AGQ without interaction is not covered"
  } else if (identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional")) {
    "the conditional determinant Hessian is not covered"
  } else {
    .foceiHessianSweepWhy(ui)
  }
  list(ask = .ask, why = .why)
}

#' Say once per fit that the sweep Hessian was asked for and main's route runs
#' @param ui model UI
#' @param why the reason
#' @param keep what the fit keeps instead
#' @noRd
.foceiHessianSweepSay <- function(
  ui,
  why,
  keep = "the exact Hessian from finite-differenced third-order sensitivities"
) {
  # (a model bundle served from the cache says it again: rxUiGet.foceiModel)
  nlmixr2global$hsDecline <- list(why = why)
  .foceiDecline(
    ui,
    "outerHessianSweep",
    why,
    sprintf("outer Hessian sweep: %s; keeping %s", why, keep),
    fun = .minfo
  )
}

#' The theta-curvature of the covariate directions' scales, as a function of the thetas
#'
#' A covariate direction i reads its eta's column times a scale c_i(theta) (a multiplicative mu-referenced
#' typical value: c_i = 1 / theta_i).  The pair (i, j) of two thetas then holds the extra term
#' (dc_i / dtheta_j) df/deta, which the scaled sweep directions do not carry: the C++ sweep adds it
#' (`hsCorrection`) from the matrix this function returns.
#' @param covMap covariate directions (`.foceiAnalyticCovDirMap()` with the extended mu-referenced ones)
#' @param fDirs every prediction direction
#' @return `NULL` when no scale moves with a theta; `NA` when one reads more than the thetas (a covariate:
#'   not covered); else `function(theta)`, the matrix `M[s, t] = dc_s / dtheta_t` over `fDirs`
#' @noRd
.foceiHessianSweepCurv <- function(covMap, fDirs) {
  .th <- grep("^THETA_[0-9]+_$", fDirs, value = TRUE)
  .ex <- list()
  for (.i in names(covMap)) {
    .s <- match(.i, fDirs)
    .sc <- covMap[[.i]]$scaleSE
    if (is.na(.s) || is.null(.sc)) {
      next
    }
    for (.j in .th) {
      .d <- symengine::D(.sc, symengine::S(.j))
      if (.rxFoceiCarryIsZero(.d)) {
        next
      }
      if (!all(grepl("^THETA_[0-9]+_$", vapply(symengine::free_symbols(.d), as.character, "")))) {
        return(NA)
      }
      .ex[[length(.ex) + 1L]] <- list(s = .s, t = match(.j, fDirs), e = parse(text = rxode2::rxFromSE(.d))[[1]])
    }
  }
  if (length(.ex) == 0L) {
    return(NULL)
  }
  .n <- length(fDirs)
  .env <- new.env(parent = baseenv())
  .env$Rx_pow_di <- function(a, b) a^b
  .env$Rx_pow <- function(a, b) a^b
  function(theta) {
    .env$THETA <- theta
    .m <- matrix(0, .n, .n)
    for (.e in .ex) {
      .m[.e$s, .e$t] <- eval(.e$e, .env)
    }
    .m
  }
}

#' The z part of the model (the states and their eta sensitivities, the leading states of the
#' solve) with the outputs f, R, df/deta, dR/deta: its Jacobian and the second derivatives over
#' (z, model directions, residual thetas), as rxode2's Jacobian companion.
#' @param modTxt augmented-model body
#' @param st base ODE states
#' @param mfDirs model directions with integrated state sensitivities
#' @param fDirs every prediction direction (covariate directions included)
#' @param covMap covariate directions (`.foceiAnalyticCovDirMap()`)
#' @param sigTh theta numbers of the residual parameters, in rsig column order
#' @param doses what the data's doses are (`.foceiHessianSweepDoses()`), which decides whether a dosing
#'   modifier that reads a direction is covered (rxode2's modifier rows of the companion): letters `m`
#'   (multiply records), `2` (ss = 2 doses), `s` (steady-state doses), `i` (infusions), then `;` and the
#'   multiplied states, or `NA` (not known)
#' @param extra further base states after z (the Laplace sweep's contracted states sigma)
#' @param outs the seeded outputs (`NULL`: f, R and their eta derivatives)
#' @return list, or NULL when the sweep does not apply
#' @noRd
.foceiHessianSweepBody <- function(
  modTxt,
  st,
  mfDirs,
  fDirs,
  covMap,
  sigTh,
  doses = NA_character_,
  extra = character(0),
  outs = NULL
) {
  # a theta-dependent extended mu-referenced scale adds (dc/dtheta) df/deta to the theta-theta block,
  # which the scaled sweep directions do not carry: the C++ sweep adds it from `curv`
  .curv <- .foceiHessianSweepCurv(covMap, fDirs)
  if (identical(.curv, NA)) {
    return(NULL)
  }
  .lines <- strsplit(.foceiUnbracket(modTxt), "\n", fixed = TRUE)[[1]]
  .eta <- mfDirs[startsWith(mfDirs, "ETA_")]
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .zn <- c(st, unlist(lapply(.eta, function(.e) .sens(st, .e))), extra)
  .ren <- stats::setNames(c(st, unlist(lapply(.eta, function(.e) paste0("rx_as_", st, "_", .e))), extra), .zn)
  .state <- function(.re) ifelse(grepl(.re, .lines), sub(.re, "\\1", .lines), "")
  .ode <- .state("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$")
  .ic <- .state("^\\s*([A-Za-z0-9_.]+)\\(0\\)\\s*=.*$")
  .isDose <- grepl("^\\s*(f|alag|lag|rate|dur)\\(", .lines)
  # z: the states present (a pruned tangent has none), in the solve's order
  .zx <- c(rep(st, 1L + length(.eta)), extra)[.zn %in% .ode]
  .ze <- c(rep("", length(st)), rep(.eta, each = length(st)), rep("", length(extra)))[.zn %in% .ode]
  .zn <- .zn[.zn %in% .ode]
  .rev <- c(.lines[.ode %in% .zn], .lines[.isDose], .lines[.ic %in% .zn])
  .outRhs <- function(.nm) {
    .l <- grep(paste0("^\\s*", .nm, "\\s*="), .lines, value = TRUE)
    if (length(.l) == 0L) "0" else sub("^[^=]*=\\s*", "", .l[1])
  }
  .outs <- if (is.null(outs)) c("rx_predf_", "rx_rvarf_", paste0("rx_f1_", .eta), paste0("rx_rvar1_", .eta)) else outs
  .outE <- vapply(.outs, .outRhs, character(1))
  .fix <- function(.t) {
    for (.o in names(.ren)[.ren != names(.ren)]) {
      .t <- gsub(.o, .ren[[.o]], .t, fixed = TRUE)
    }
    .t
  }
  .rev <- .fix(.rev)
  .outE <- .fix(.outE)
  # the z equations and the outputs must be closed over z
  if (any(grepl("rx__sens_", c(.rev, .outE), fixed = TRUE)) || any(grepl("rx_time_pk|delay\\(", .rev))) {
    return(NULL)
  }
  .hvp <- c(mfDirs, sprintf("THETA_%d_", sigTh))
  .in <- vapply(.hvp, function(.t) any(.foceiReads(.rev, .t)), logical(1))
  if (any(!.in)) {
    .rev <- c(sprintf("param(%s)", paste(.hvp[!.in], collapse = ", ")), .rev)
  }
  .x <- rxode2::.rxAdjointExpand(
    rxode2::rxModelVars(paste(.rev, collapse = "\n")),
    character(0),
    slots = FALSE,
    jac = FALSE,
    hvp = .hvp,
    outputs = .outE,
    hess = TRUE
  )
  .j <- .x$jacComp
  # a dosing modifier that reads a direction has second-order event terms.  The engine forms them for
  # boluses when only bioavailabilities read one (`depBolus`), and for boluses and infusions when no modifier
  # reads a state and the equations do not read time (`depMove`): then not at steady state, but for a bolus
  # whose lag time reads no direction.  A multiply record is served when none of the multiplied compartments has a
  # lag time that reads a direction (also when its bioavailability does, if rxode2 reports `sweepMultFdep`), and is
  # refused in R before the model is built otherwise: a refusal raised mid-fit cannot fall back to main's Hessian.
  # Never with ss = 2 doses.
  .dl <- if (is.na(doses)) NA_character_ else strsplit(doses, ";", fixed = TRUE)[[1]]
  .fl <- if (is.na(doses)) NULL else strsplit(.dl[1], "", fixed = TRUE)[[1]]
  .bio <- isTRUE(.j$h2$depBolus) &&
    !is.na(doses) &&
    !("2" %in% .fl) &&
    (!("m" %in% .fl) || .foceiHessianSweepMultOk(.rev, .hvp, .dl[2])) &&
    if (isTRUE(.j$h2$depMove)) {
      !("s" %in% .fl) || (!("i" %in% .fl) && !isTRUE(.j$h2$depKinds[["lag"]]))
    } else {
      !("i" %in% .fl)
    }
  if (is.null(.j$h2$nb) || (any(.j$h2$dep) && !.bio) || !identical(.x$st, unname(.ren[.zn]))) {
    return(NULL)
  }
  .src <- match(fDirs, mfDirs)
  for (.d in which(is.na(.src))) {
    .src[.d] <- match(covMap[[fDirs[.d]]]$etaDir, mfDirs)
  }
  if (anyNA(.src)) {
    return(NULL)
  }
  list(
    text = .foceiUnbracket(.j$text),
    row = .j$row,
    col = .j$col,
    val = .j$val,
    h2 = as.integer(rbind(.j$h2$row, .j$h2$u, .j$h2$r, .j$h2$val)),
    dim = as.integer(c(
      .j$h2$nb,
      .j$h2$nh,
      .j$h2$nOut,
      if (!.bio) {
        any(.j$h2$dep)
      } else if (isTRUE(.j$h2$depMove)) {
        3L
      } else {
        2L
      }
    )),
    z = .zn,
    zx = .zx,
    ze = .ze,
    mfDirs = mfDirs,
    nsig = length(sigTh),
    dirSrc = as.integer(.src - 1L),
    # the direction that is its source's own (a covariate direction scales it; it need not come first)
    dirOwn = as.integer(fDirs == mfDirs[.src]),
    curv = .curv
  )
}

#' The sweep's part of the pooled gradient setup: the compiled companion and the tangent map
#'
#' `tan[d, c]`: the solve's state holding the tangent of z state `c` along direction `d` (the first-
#' and second-order sensitivity states; a residual direction has none).
#' @param am augmented model (`augMod`, `hs`)
#' @return list for the C++ loader, or NULL
#' @noRd
.foceiHessianSweepSetup <- function(am) {
  .h <- am$hs
  if (is.null(.h) || !.foceiHessianSweep()) {
    return(NULL)
  }
  .fst <- rxode2::rxModelVars(am$augMod)$state
  .nz <- length(.h$z)
  if (!identical(.fst[seq_len(.nz)], .h$z)) {
    return(NULL)
  }
  .comp <- .foceiHessianSweepCompanion(am, .h$text)
  if (is.null(.comp)) {
    return(NULL)
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .tan <- matrix(-1L, length(.h$mfDirs) + .h$nsig, .nz)
  for (.d in seq_along(.h$mfDirs)) {
    .dn <- .h$mfDirs[.d]
    for (.c in seq_len(.nz)) {
      .x <- .h$zx[.c]
      .e <- .h$ze[.c]
      .t <- if (!nzchar(.e)) {
        match(.sens(.x, .dn), .fst)
      } else {
        .m <- match(c(.sens(.x, .dn, .e), .sens(.x, .e, .dn)), .fst)
        .m[!is.na(.m)][1]
      }
      if (!is.na(.t)) .tan[.d, .c] <- .t - 1L
    }
  }
  list(
    hsTrans = .comp$trans,
    hsN = .comp$n,
    hsRow = as.integer(.h$row),
    hsCol = as.integer(.h$col),
    hsVal = as.integer(.h$val),
    hsH2 = .h$h2,
    hsDim = .h$dim,
    hsTan = as.integer(t(.tan)),
    hsNz = .nz,
    hsNeq = length(.fst),
    hsDirSrc = .h$dirSrc,
    hsDirOwn = .h$dirOwn,
    hsCurv = .h$curv
  )
}

#' Does a line read a symbol (as a whole name)?
#' @param txt character, the lines
#' @param sym the symbol
#' @return logical, per line
#' @noRd
.foceiReads <- function(txt, sym) {
  grepl(paste0("(^|[^A-Za-z0-9_.])", sym, "($|[^A-Za-z0-9_.])"), txt)
}

#' Does rxode2 reverse a multiply record on a compartment whose bioavailability reads a direction?
#'
#' nlmixr2/rxode2#2681 reports it as `sweepMultFdep` in `rxode2::.rxAdjointDoseFixes()`.
#' @return logical
#' @noRd
.foceiHessianSweepMultFdep <- function() {
  .f <- .nmRxFun(".rxAdjointDoseFixes")
  !is.null(.f) && isTRUE(unname(.f()["sweepMultFdep"]))
}

#' Can the sweep reverse the data's multiply records?
#'
#' Only when no multiplied compartment has a lag time that reads a direction.  A bioavailability may, with an
#' rxode2 that reports `sweepMultFdep`.
#' @param rev the sweep model's lines (dosing modifiers inlined)
#' @param dirs the directions
#' @param cmts the multiplied compartments, comma separated (`NA` when not known)
#' @return logical
#' @noRd
.foceiHessianSweepMultOk <- function(rev, dirs, cmts) {
  if (is.na(cmts) || !nzchar(cmts)) {
    return(FALSE)
  }
  .mods <- if (.foceiHessianSweepMultFdep()) "(alag|lag)" else "(f|alag|lag)"
  .re <- paste0("^\\s*", .mods, "\\(\\s*([^) ]+)\\s*\\)\\s*(=|<-)(.*)$")
  .mod <- rev[grepl(.re, rev)]
  .rd <- Reduce(`|`, lapply(dirs, function(.t) .foceiReads(sub(.re, "\\4", .mod), .t)), logical(length(.mod)))
  !any(strsplit(cmts, ",", fixed = TRUE)[[1]] %in% sub(.re, "\\2", .mod[.rd]))
}

#' What the data say the sweep needs to know
#'
#' `evBad`: records the sweep does not transpose; `ss`: steady-state doses it does not cover.  With an
#' rxode2 whose pair rows cross event records (`evPairs`, nlmixr2/rxode2#2180) these are compartment-off
#' and EVID 7 records (and lagged steady-state doses in classic EVID form); EVID 2, missing-DV, MDV = 1,
#' replace and multiply records and steady-state doses (ss = 1 and ss = 2) are covered.  With an older
#' rxode2 all of them are refused.  `evBad` keeps what the rxode2 of the adjoint gradient needs; the sweep Hessian
#' serves compartment-off and EVID 7 records when `.foceiHessianSweepOffEvents()` (not with a lag time that reads
#' an eta or an estimated parameter).  `resetModInf`: see `.foceiResetAfterModeledInf()`.
#' @param ui model UI
#' @param data the fit's data
#' @return list(evOff, evBad, ss, evPairs, anySs, anyInf, anyMult, multCmt, anySs2, cens, resetModInf), or NULL when
#'   the data cannot be read (`evOff`: compartment-off or EVID 7 records are in the data)
#' @noRd
.foceiHessianSweepFacts <- function(ui, data) {
  .rd <- .foceiEventFrame(data)
  if (is.null(.rd)) {
    return(NULL)
  }
  .col <- function(.n) if (.n %in% names(.rd)) suppressWarnings(as.numeric(.rd[[.n]])) else numeric(0)
  .evid <- .col("EVID")
  # classic rxode2 EVIDs (> 100) carry the dose kind in their digits: the 10000s replace (4)
  # / multiply (5), the last two compartment off (30) / steady state
  .classic <- .foceiClassicEvid(.evid)
  .wh0 <- .classic$flag[.classic$cls]
  .whI <- .classic$kind[.classic$cls]
  .ss <- any(.col("SS") > 0, na.rm = TRUE) || any(.wh0 %in% c(9, 10, 19, 20, 40))
  .cmt <- if ("CMT" %in% names(.rd)) .rd[["CMT"]] else NULL
  .cmtOff <- .foceiHasCmtOff(.cmt, .classic)
  # a missing DV or an MDV = 1 observation is solved as an EVID 2 record
  .obs <- is.na(.evid) | .evid == 0
  .dv <- .col("DV")
  .mdv <- .col("MDV")
  .noObs <- (length(.dv) == length(.evid) && any(is.na(.dv) & .obs)) ||
    (length(.mdv) == length(.evid) && any(!is.na(.mdv) & .mdv != 0 & .obs))
  .rm <- any(.evid %in% c(5, 6)) || any(.whI %in% c(4, 5))
  .evPairs <- .foceiHessianSweepEvents()
  if (.evPairs && .ss) {
    # (the classic EVIDs of a lagged steady-state dose: not looked at)
    .ss <- any(.wh0 %in% c(9, 19))
  }
  list(
    # compartment-off and EVID 7 records: what an rxode2 that forms their rows serves (.foceiHessianSweepOffEvents())
    evOff = any(.evid == 7) || .cmtOff,
    evBad = if (.evPairs) any(.evid == 7) || .cmtOff else any(.evid %in% c(2, 7)) || .noObs || .rm || .cmtOff,
    ss = .ss,
    evPairs = .evPairs,
    resetModInf = .foceiResetAfterModeledInf(.rd, .evid, .whI),
    # for a model whose dosing modifiers read a direction: steady-state doses, infusions, multiply records
    anySs = any(.col("SS") > 0, na.rm = TRUE) || any(.wh0 %in% c(9, 10, 19, 20, 40)),
    anyInf = any(.col("RATE") != 0, na.rm = TRUE) ||
      any(.col("DUR") != 0, na.rm = TRUE) ||
      any(!(.whI %in% c(0, 4, 5))) ||
      any(!(.wh0 %in% c(1, 10))),
    anyMult = any(.evid == 6) || any(.whI == 5),
    multCmt = if (any(.whI == 5)) NA_character_ else .foceiMultCmt(ui, .cmt[!is.na(.evid) & .evid == 6]),
    anySs2 = any(.col("SS") == 2, na.rm = TRUE) || any(.wh0 %in% c(19, 20)),
    cens = any(.col("CENS") != 0, na.rm = TRUE) || any(is.finite(.col("LIMIT")), na.rm = TRUE)
  )
}

#' Does a reset come after the start of a modeled infusion of the same subject?
#'
#' The sweep's Hessian is wrong when a reset cuts a running infusion with a modeled `rate()` or `dur()` (`RATE`
#' -1 or -2); where such an infusion ends depends on the parameters, so the data cannot tell that a later reset
#' falls after it.
#' @param rd event data frame with upper-case names
#' @param evid its `EVID` column
#' @param whI the rate digit of the classic EVIDs (8: modeled duration, 9: modeled rate)
#' @return logical(1)
#' @noRd
.foceiResetAfterModeledInf <- function(rd, evid, whI) {
  .mod <- logical(length(evid))
  .mod[!is.na(evid) & evid > 100] <- whI %in% c(8, 9)
  if ("RATE" %in% names(rd)) {
    .mod <- .mod | suppressWarnings(as.numeric(rd[["RATE"]])) %in% c(-1, -2)
  }
  .reset <- evid %in% c(3, 4)
  if (!any(.mod) || !any(.reset)) {
    return(FALSE)
  }
  .id <- if ("ID" %in% names(rd)) as.character(rd[["ID"]]) else character(length(evid))
  .time <- if ("TIME" %in% names(rd)) suppressWarnings(as.numeric(rd[["TIME"]])) else numeric(0)
  if (length(.time) != length(evid) || anyNA(.time[.mod | .reset])) {
    return(TRUE) # clock times: the order is not known here
  }
  .start <- tapply(.time[.mod], .id[.mod], min)
  any(.time[.reset] > .start[.id[.reset]], na.rm = TRUE)
}

#' The states the multiply records hit
#' @param ui model UI
#' @param cmt the records' `CMT` values (numbers or names)
#' @return sorted state names, comma separated, or `NA` when one is not known
#' @noRd
.foceiMultCmt <- function(ui, cmt) {
  if (length(cmt) == 0L) {
    return(NA_character_)
  }
  .st <- tryCatch(rxode2::rxModelVars(ui)$state, error = function(e) character(0))
  .n <- suppressWarnings(as.numeric(as.character(cmt)))
  .s <- ifelse(is.na(.n), trimws(as.character(cmt)), .st[ifelse(.n >= 1 & .n <= length(.st), .n, NA)])
  if (anyNA(.s) || !all(.s %in% .st)) {
    return(NA_character_)
  }
  paste(sort(unique(.s)), collapse = ",")
}

#' The fit's data as the event records it is read as
#'
#' A data frame with upper-case column names and an `EVID` column (from `AMT` / `MDV` when the data has none).
#' @param data the fit's data
#' @return data frame, or `NULL` when the data cannot be read
#' @noRd
.foceiEventFrame <- function(data) {
  # `as.data.frame(NULL)` is an empty data frame, not an error
  if (is.null(data)) {
    return(NULL)
  }
  .rd <- tryCatch(as.data.frame(data), error = function(e) NULL)
  if (is.null(.rd)) {
    return(NULL)
  }
  names(.rd) <- toupper(names(.rd))
  tryCatch(.nmWithEvid(.rd), error = function(e) .rd)
}

#' The digits of classic rxode2 EVIDs (> 100)
#' @param evid numeric EVID column
#' @return list: `cls`, the record is a classic one; `kind`, its 10000s digit (1 rate, 2 duration infusion,
#'   4 replace, 5 multiply, 6-9 modeled rate / duration); `flag`, its last two digits (30 compartment off,
#'   9, 10 and 40 steady state, 40 a constant infusion, 19 and 20 `SS = 2`) with the `SS = 3` forms 12, 11 and 13
#'   read as 9, 10 and 40; `ss3`, it is one of these; `cmt`, the compartment counted from 1.  As rxode2's
#'   `.getWh()` reads them.  0 / `FALSE` / `NA` (`cmt`) for other records.
#' @noRd
.foceiClassicEvid <- function(evid) {
  .cls <- is.finite(evid) & evid > 100
  .n <- length(evid)
  .ret <- list(cls = .cls, kind = rep(0, .n), flag = rep(0, .n), ss3 = rep(FALSE, .n), cmt = rep(NA_real_, .n))
  if (any(.cls)) {
    .code <- unique(evid[.cls])
    .wh <- vapply(.code, rxode2::.getWh, integer(5))[, match(evid[.cls], .code), drop = FALSE]
    .ret$kind[.cls] <- .wh["whI", ]
    .ret$flag[.cls] <- .wh["wh0", ]
    # .getWh() reads the SS = 3 flags as their SS = 1 forms
    .ret$ss3[.cls] <- .wh["wh0", ] != evid[.cls] %% 100
    # .getWh() counts compartments from 0
    .ret$cmt[.cls] <- .wh["cmt", ] + 1
  }
  .ret
}

#' Do event records turn a compartment off (classic EVID xx30, or a negative `CMT`)?
#' @param cmt the `CMT` column (numbers or names), or `NULL` without one
#' @param classic `.foceiClassicEvid()` of the `EVID` column
#' @return logical
#' @noRd
.foceiHasCmtOff <- function(cmt, classic) {
  if (any(classic$flag == 30)) {
    return(TRUE)
  }
  if (is.numeric(cmt)) any(cmt < 0, na.rm = TRUE) else any(grepl("^\\s*-", as.character(cmt)))
}

#' Do the installed rxode2's pair rows cross event records (steady-state doses, replace / multiply,
#' records without a jump: nlmixr2/rxode2#2180)?  That rxode2 has the `allBase` argument of
#' `.rxAdjointSeeded()`.
#' @return logical
#' @noRd
.foceiHessianSweepEvents <- function() {
  .f <- .nmRxFun(".rxAdjointSeeded")
  !is.null(.f) && "allBase" %in% names(formals(.f))
}

#' Does the installed rxode2 form first-order and pair rows across compartment-off and EVID 7 records
#' (nlmixr2/rxode2#2253)?
#'
#' `rxode2::.rxAdjointDoseFixes()` reports it (an entry `cmtOff`), together with `allBase`: an engine that has both
#' reports the dose history and the on / off flags of each recorded interval.
#' `options(nlmixr2est.hessianSweepOffEvents)` (a logical) overrides it, for tests.
#' @return logical
#' @noRd
.foceiHessianSweepOffEvents <- function() {
  .o <- getOption("nlmixr2est.hessianSweepOffEvents")
  if (is.logical(.o) && length(.o) == 1L && !is.na(.o)) {
    return(.o)
  }
  .f <- .nmRxFun(".rxAdjointDoseFixes")
  .v <- if (is.null(.f)) NULL else tryCatch(.f(), error = function(e) NULL)
  .foceiHessianSweepEvents() && isTRUE(unname(.v["cmtOff"]))
}

#' `THETA[n]`/`ETA[n]` -> `THETA_n_`/`ETA_n_` (rxFromSE() writes the bracket form)
#' @param txt character
#' @return character
#' @noRd
.foceiUnbracket <- function(txt) {
  # (most texts have no bracket: the jet build calls this once per derivative)
  .w <- grepl("[", txt, fixed = TRUE)
  txt[.w] <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", txt[.w]))
  txt
}

# compiled companions, kept for the session
.foceiHessianSweepCompCache <- new.env(parent = emptyenv())

#' A compiled companion of an adjoint expansion, loaded
#' @param am augmented model (`augMod`, `adj`; `comp`: the bundle's compiled companion, when it has one)
#' @param text the companion's text (the VJP companion)
#' @return its `trans`, state count and model, or NULL when it does not build
#' @noRd
.foceiHessianSweepCompanion <- function(am, text) {
  .key <- digest::digest(list(rxode2::rxModelVars(am$augMod)$md5, text))
  .m <- get0(.key, envir = .foceiHessianSweepCompCache, inherits = FALSE)
  # the fit's model bundle carries the compiled companion (from this session or the on-disk cache)
  if (is.null(.m) && inherits(am$comp, "rxode2")) {
    .m <- am$comp
    assign(.key, .m, envir = .foceiHessianSweepCompCache)
  }
  # a library another fit unloaded is loaded again; the engine resolves the dydt by name
  if (!is.null(.m) && !isTRUE(tryCatch(rxode2::rxDynLoad(.m), error = function(e) FALSE))) {
    .m <- NULL
  }
  if (is.null(.m)) {
    .m <- tryCatch(
      {
        .m <- rxode2::.rxAdjointVjpModel(am$augMod, text, optExpression = TRUE)
        .j <- get0(".rxCompileAsyncJoinModel", envir = asNamespace("rxode2"), inherits = FALSE)
        if (is.function(.j)) {
          .j(.m)
        }
        if (!isTRUE(rxode2::rxDynLoad(.m))) {
          stop("the companion's library could not be loaded", call. = FALSE)
        }
        .m
      },
      error = function(e) NULL
    )
    if (is.null(.m)) {
      return(NULL)
    }
    if (length(ls(.foceiHessianSweepCompCache, all.names = TRUE)) >= 64L) {
      rm(list = ls(.foceiHessianSweepCompCache, all.names = TRUE), envir = .foceiHessianSweepCompCache)
    }
    assign(.key, .m, envir = .foceiHessianSweepCompCache)
  }
  .mv <- rxode2::rxModelVars(.m)
  list(trans = .mv$trans, n = length(.mv$state), model = .m)
}

#' The compiled companion of an outer model (its sweep or adjoint tables), for the fit's model bundle
#' @param am outer-model list (`hs` or `adj`), or NULL
#' @return rxode2 model, or NULL
#' @noRd
.foceiHessianSweepCompanionOf <- function(am) {
  .text <- if (!is.null(am$hs)) am$hs$text else am$adj$jacComp$text
  if (is.null(.text)) {
    return(NULL)
  }
  tryCatch(.foceiHessianSweepCompanion(am, .text)$model, error = function(e) NULL)
}

#' Read the data facts the sweep Hessian's decline table needs (trust fits that ask for it)
#' @param ui model UI holding the fit's control
#' @param data the fit's data
#' @return invisibly NULL
#' @noRd
.foceiHessianSweepPrepare <- function(ui, data) {
  if (.foceiHessianSweep() && .foceiHessianSweepOpt(ui)) {
    rxode2::rxAssignControlValue(ui, "hessianSweepFacts", .foceiHessianSweepFacts(ui, .foceiDoseData(ui, data)))
    # an ll() / est = "laplace" fit: the facts the Laplace decline table reads
    if (isTRUE(getOption("nlmixr2est.outerHessianSweep", FALSE)) && .foceiLapAdjScope(ui)) {
      rxode2::rxAssignControlValue(ui, "adjointDataFacts", .foceiAdjointFacts(ui, data))
    }
  }
  invisible(NULL)
}

#' What the fit's doses are, for a sweep model whose dosing modifiers read a direction
#' @param ui model UI holding the fit's control (the data facts of a trust fit that asks for the sweep)
#' @return letters `m` (multiply records), `2` (ss = 2 doses), `s` (steady-state doses), `i` (infusions), then
#'   `;` and the multiplied states when they are known; `NA` when
#'   the data facts are not known or the installed rxode2's pair rows do not cross event records
#' @noRd
.foceiHessianSweepDoses <- function(ui) {
  .f <- rxode2::rxGetControl(ui, "hessianSweepFacts", NULL)
  if (!isTRUE(.f$evPairs)) {
    return(NA_character_)
  }
  paste0(
    "",
    if (isTRUE(.f$anyMult)) "m",
    if (isTRUE(.f$anySs2)) "2",
    if (isTRUE(.f$anySs)) "s",
    if (isTRUE(.f$anyInf)) "i",
    if (isTRUE(.f$anyMult) && !is.na(.f$multCmt)) paste0(";", .f$multCmt)
  )
}
