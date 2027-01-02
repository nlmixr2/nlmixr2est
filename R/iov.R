#' Check if an estimation method supports iov
#'
#' Uses the \code{"iov"} attribute on the \code{nlmixr2Est.<method>} S3
#' method (so external packages can register IOV support without editing
#' this file). The attribute may be \code{TRUE}/\code{FALSE}, or a
#' \code{function(control)} returning logical for conditional support.
#'
#' @param est estimation routine name
#' @param control control object
#' @return boolean
#' @noRd
#' @author Matthew Fidler
.isIovMethod <- function(est, control = NULL) {
  .v <- as.character(utils::methods("nlmixr2Est"))
  .method <- paste0("nlmixr2Est.", est)
  if (.method %in% .v) {
    .iov <- attr(utils::getS3method("nlmixr2Est", est), "iov")
    if (is.null(.iov)) {
      return(FALSE)
    }
    if (is.function(.iov)) {
      return(isTRUE(.iov(control)))
    }
    return(isTRUE(.iov))
  }
  FALSE
}

#' Reason a method's own IOV handling cannot cover this model
#'
#' Read from the optional \code{"iovNativeScope"} attribute on the
#' \code{nlmixr2Est.<method>} S3 method, a \code{function(ui, data, control)}
#' returning \code{NULL} when the method's own handling covers the model and a
#' short reason when it does not.  A reason makes the shared rewrite run after
#' all, so a model outside the newer handling still fits.
#'
#' @param ui rxode2 user interface model
#' @param est estimation routine name
#' @param data data set for the fit
#' @param control control object
#' @return \code{NULL}, or a short character reason
#' @noRd
#' @author Matthew L. Fidler
.iovNativeDecline <- function(ui, est, data, control) {
  .v <- as.character(utils::methods("nlmixr2Est"))
  if (!(paste0("nlmixr2Est.", est) %in% .v)) {
    return(NULL)
  }
  .f <- attr(utils::getS3method("nlmixr2Est", est), "iovNativeScope")
  if (!is.function(.f)) {
    return(NULL)
  }
  .f(ui, data, control)
}

.nlmixr2iov <- function(val, type, transform) {
  # get the standard deviation
  if (transform == "logvar") {
    sd <- sqrt(exp(val))
  } else if (transform == "logsd") {
    sd <- exp(val)
  } else if (transform == "sd") {
    sd <- abs(val)
  } else if (transform == "var") {
    sd <- sqrt(abs(val))
  } else {
    stop("Unknown transform")
  }
  if (type == "exp") {
    100 * sqrt(exp(sd^2) - 1)
  } else {
    sd
  }
}

#' Transform the estimated value to \%CV for IOV
#'
#' @param val estimated value
#' @return IOV value
#' @export
#' @author Matthew L. Fidler
#' @keywords internal
nlmixr2iovLogvarCv <- function(val) {
  .nlmixr2iov(val, "exp", "logvar")
}
#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovLogvarSd <- function(val) {
  .nlmixr2iov(val, "", "logvar")
}
#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovLogsdCv <- function(val) {
  .nlmixr2iov(val, "exp", "logsd")
}

#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovLogsdSd <- function(val) {
  .nlmixr2iov(val, "", "logsd")
}

#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovSdCv <- function(val) {
  .nlmixr2iov(val, "exp", "sd")
}

#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovSdSd <- function(val) {
  .nlmixr2iov(val, "", "sd")
}

#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovVarCv <- function(val) {
  .nlmixr2iov(val, "exp", "var")
}

#' @rdname nlmixr2iovLogvarCv
#' @export
nlmixr2iovVarSd <- function(val) {
  .nlmixr2iov(val, "", "var")
}
# This stores information about the IOV model that can be used
# in nlmixr2 fits
.uiIovEnv <- new.env(parent = emptyenv())
.uiIovEnv$iovVars <- NULL

#' Put .uiIovEnv back as a snapshot had it
#'
#' A simulation's pre-process hooks clear the rewrite's state;
#' `.preProcessHookStateRestore()` puts it back after one run inside a fit,
#' so the fit's `.uiFinalizeIov()` still sees its own rewrite.
#'
#' @param state `as.list(.uiIovEnv, all.names = TRUE)`, taken before
#' @return nothing
#' @noRd
#' @author Matthew L. Fidler
.uiIovEnvRestore <- function(state) {
  rm(list = ls(.uiIovEnv, all.names = TRUE), envir = .uiIovEnv)
  list2env(state, envir = .uiIovEnv)
  invisible()
}
#' Estimation methods that honour a repeated (`same()`) omega block
#'
#' `iovMethod="omega"` only means anything for a method that actually
#' shares the repeated block's parameters while estimating.  That
#' sharing lives in `.foceiOptEnvSetupBounds()` (`R/focei.R`), which
#' passes `same=` to `rxSymInvCholCreate()`, so the FOCEi family gets it
#' and nothing else does.
#'
#' SAEM in particular must NOT be given this expansion: its omega is a
#' moment M-step in C++ (`Gamma2_phi1`) with no notion of a shared
#' block, so each occasion's block would be estimated independently and
#' `.uiFinalizeIov()` would then report occasion one and silently
#' discard the rest.  The same goes for the variational (`vae`, `fbvi`,
#' `emvi`), nonparametric (`npag`, `npb`, ...) and importance-sampling
#' (`imp`, `impmap`, `qrpem`) methods, which build their own omega.
#'
#' A method left out here keeps the long standing behaviour: a
#' correlated occasion block is refused outright.
#'
#' @noRd
.iovSameMethods <- c(
  "focei",
  "foce",
  "focep",
  "laplace",
  "agq",
  "foceif",
  "afoceif",
  "focef",
  "focepf",
  "agqf",
  "ifoce",
  "ifocep",
  "ifocei",
  "ilaplace",
  "iagq",
  "ifoceif",
  "ifocef",
  "ifocepf",
  "iagqf",
  "mfoce",
  "mfocep",
  "mfocei",
  "mlaplace",
  "magq",
  "mfoceif",
  "mfocef",
  "mfocepf",
  "magqf",
  ## the "full" conditional-Hessian delegates (R/foceiFull.R)
  ## dispatch to the base Laplace/AGQ method listed above, so
  ## they honour the block for the same reason it does
  "flaplace",
  "mflaplace",
  "iflaplace",
  "fagq",
  "mfagq",
  "ifagq"
)

#' Does this estimation method honour a repeated (`same()`) omega block?
#'
#' @param est estimation method name
#' @return TRUE when the shared-block expansion may be used
#' @noRd
#' @author Matthew L. Fidler
.isIovSameMethod <- function(est) {
  if (length(est) != 1L || is.na(est)) {
    return(FALSE)
  }
  if (est %in% .iovSameMethods) {
    return(TRUE)
  }
  ## an out-of-tree method can opt in the way it declares `iov` itself
  .fn <- utils::getS3method("nlmixr2Est", est, optional = TRUE)
  !is.null(.fn) && isTRUE(attr(.fn, "iovSame"))
}

#' Methods outside `.iovSameMethods` that keep a user's repeated (`same()`)
#' omega block, each with the reason
#'
#' A method in neither list is refused a model with a repeated block
#' (`.nlmixr0preProcessAssertSameBlock()`).  An out-of-tree method opts in
#' with `attr(nlmixr2Est.<est>, "sameBlock")`, `TRUE` or `"fixed"` (see
#' `?nlmixr2Est`), or with `"iovSame"`.
#'
#' @noRd
.sameBlockMethods <- c(
  fo = "keeps the tie, measured",
  foi = "keeps the tie, measured",
  vae = "keeps the tie, measured",
  fbvi = "keeps the tie, measured",
  emvi = "keeps the tie, measured",
  posthoc = "does not estimate omega",
  output = "does not estimate omega",
  predict = "does not estimate omega",
  rxSolve = "does not estimate omega",
  simulate = "does not estimate omega",
  simulation = "does not estimate omega"
)

#' Does this estimation method keep a repeated (`same()`) omega block?
#'
#' @param est estimation method name
#' @return `TRUE` or `FALSE`
#' @noRd
.isSameBlockMethod <- function(est) {
  if (length(est) != 1L || is.na(est)) {
    return(FALSE)
  }
  if (est %in% .iovSameMethods || est %in% names(.sameBlockMethods)) {
    return(TRUE)
  }
  .fn <- utils::getS3method("nlmixr2Est", est, optional = TRUE)
  !is.null(.fn) && (.sameBlockKeeps(.fn) || identical(attr(.fn, "sameBlock"), "fixed"))
}

#' Whether a registered method declares it estimates a repeated block's copies
#' as one ("sameBlock" TRUE, or "iovSame" TRUE); "fixed", omega taken as
#' given, is accepted but is no alternative to name
#' @param fn the method
#' @return `TRUE` or `FALSE`
#' @noRd
.sameBlockKeeps <- function(fn) {
  isTRUE(attr(fn, "sameBlock")) || isTRUE(attr(fn, "iovSame"))
}

#' The methods a refusal names: the user-facing ones that keep the tie, then
#' any other registered method that opted in
#' @return character vector
#' @noRd
.sameBlockAlternatives <- function() {
  .alt <- Filter(.isSameBlockMethod, names(.nlmixr2EstTypeInfo))
  .v <- sub("^nlmixr2Est[.]", "", as.character(utils::methods("nlmixr2Est")))
  .v <- setdiff(.v, c(.iovSameMethods, names(.sameBlockMethods), names(.nlmixr2EstTypeInfo), "default"))
  c(.alt, Filter(.sameBlockKeepsName, .v))
}

#' `.sameBlockKeeps()` of the nlmixr2Est method named `est`; `FALSE` when none
#' is found
#' @param est method name
#' @return `TRUE` or `FALSE`
#' @noRd
.sameBlockKeepsName <- function(est) {
  .sameBlockKeeps(utils::getS3method("nlmixr2Est", est, optional = TRUE))
}

#' Refuse a repeated (`same()`) omega block to a method that would drop the tie
#'
#' Runs before the IOV hooks, so it sees only the user's own blocks; a model
#' without one costs one condition test.  The alternatives named are
#' `.sameBlockAlternatives()`.
#' @param ui rxode2 ui
#' @param est estimation method name
#' @param data,control unused; the hook signature
#' @return `NULL`, or an error
#' @noRd
.nlmixr0preProcessAssertSameBlock <- function(ui, est, data, control) {
  if (!checkmate::testString(est)) {
    return(NULL)
  }
  .idf <- ui$iniDf
  .cnd <- .idf$condition[!is.na(.idf$neta1)]
  if (!any(.cnd != lotri::lotriBaseCondition(.cnd), na.rm = TRUE)) {
    return(NULL)
  }
  # an est with no nlmixr2Est method (foceiLikLoad(est = "mystan")) asks
  # nothing of the block; nlmixr2() refuses an unknown est itself
  if (is.null(utils::getS3method("nlmixr2Est", est, optional = TRUE)) || .isSameBlockMethod(est)) {
    return(NULL)
  }
  .alt <- .sameBlockAlternatives()
  stop(
    "'",
    est,
    "' does not honour a repeated (same()) omega block\nuse ",
    paste(.alt[-length(.alt)], collapse = ", "),
    " or ",
    .alt[length(.alt)],
    call. = FALSE
  )
}

#' Does this estimation method pool the occasion etas' variances itself?
#'
#' A method with `attr(nlmixr2Est.<est>, "iovPool")` TRUE estimates one
#' variance across a `(occ == 1)*eta1 + (occ == 2)*eta2 + ...` line in closed
#' form (saem's `poolOmegaGroups`), so the rewrite gives it that line instead
#' of a magnitude theta it would have to move as a fixed effect (#1319).
#'
#' @param est estimation method name
#' @return `TRUE` or `FALSE`
#' @noRd
.isIovPoolMethod <- function(est) {
  if (length(est) != 1L || is.na(est)) {
    return(FALSE)
  }
  .fn <- utils::getS3method("nlmixr2Est", est, optional = TRUE)
  !is.null(.fn) && isTRUE(attr(.fn, "iovPool"))
}

#' Per-occasion etas sharing one estimated variance, for a pooling method
#'
#' @param v occasion parameter name
#' @param lvls the observed levels of the occasion variable
#' @param l1 the occasion variable's name
#' @param row the user's `v ~ est | l1` row
#' @param eta1 template eta row
#' @param env accumulating environment (`etas`, `maxeta`, `drop`,
#'   `extraEtas`)
#' @return the model line combining the etas behind occasion indicators
#' @noRd
.uiIovPoolEtas <- function(v, lvls, l1, row, eta1, env) {
  .nm <- paste0("rx.", v, ".", lvls)
  for (.i in seq_along(lvls)) {
    .cur <- eta1
    .cur$name <- .nm[.i]
    .cur$label <- paste0(v, "(", l1, "==", lvls[.i], ")")
    .cur$est <- row$est
    .cur$fix <- row$fix
    env$drop <- c(env$drop, .cur$name)
    env$maxeta <- .cur$neta1 <- .cur$neta2 <- env$maxeta + 1L
    env$etas <- rbind(env$etas, .cur)
    env$extraEtas <- c(env$extraEtas, .cur)
  }
  env$pool[[v]] <- .nm
  str2lang(paste0("rx.", v, " <- ", paste0("(", l1, " == ", lvls, ")*", .nm, collapse = " + ")))
}

#' Build the per-occasion eta blocks for `iovMethod="omega"`
#'
#' Occasion one IS the estimated block: it takes the variances and
#' covariances the user wrote on the `| occ` rows.  Every later occasion
#' repeats it, recorded the way `lotri`'s `same()` records a repeated
#' block -- in the `condition` column, pointing at the element it
#' mirrors -- so only one set of parameters is estimated however many
#' occasions there are.
#'
#' The etas are laid out occasion-major, with the parameters inside each
#' occasion, so that each occasion's block is contiguous.  The "theta"
#' expansion lays them out parameter-major instead, which is fine there
#' because each is an independent 1x1.
#'
#' @param var occasion parameter names riding on this level
#' @param lvls the observed levels of the occasion variable
#' @param l1 the occasion variable's name
#' @param iniDf the ORIGINAL ini data frame, read for the user's block
#' @param eta1 template eta row
#' @param env accumulating environment (`etas`, `maxeta`, `drop`,
#'   `extraEtas`)
#' @return nothing, called for its effect on `env`
#' @noRd
#' @author Matthew L. Fidler
.uiIovOmegaEtas <- function(var, lvls, l1, iniDf, eta1, env) {
  .nm <- function(v, n) paste0("rx.", v, ".", n)
  ## the user's block for this level, read by name
  .diagRow <- function(v) which(iniDf$name == v & is.na(iniDf$ntheta))[1]
  .diagEst <- vapply(var, function(v) iniDf$est[.diagRow(v)], double(1), USE.NAMES = TRUE)
  ## `iov.cl ~ fix(0.1) | occ` fixes the VARIANCE.  Under "theta" that
  ## rides on the magnitude theta; here the variance is the omega block,
  ## so the flag has to land on the block or the parameter is quietly
  ## estimated while `.uiFinalizeIov()` still reports it as fixed.
  .diagFix <- vapply(var, function(v) isTRUE(iniDf$fix[.diagRow(v)]), logical(1), USE.NAMES = TRUE)
  ## `as.data.frame()` names an off diagonal "(smaller,larger)" by
  ## matrix position, so try both spellings rather than guessing
  .covRow <- function(a, b) {
    .w <- which(iniDf$name %in% c(paste0("(", a, ",", b, ")"), paste0("(", b, ",", a, ")")) & is.na(iniDf$ntheta))
    if (length(.w) == 0L) {
      return(NA_integer_)
    }
    .w[1]
  }
  .covEst <- function(a, b) {
    .w <- .covRow(a, b)
    if (is.na(.w)) {
      return(0)
    }
    iniDf$est[.w]
  }
  .covFix <- function(a, b) {
    .w <- .covRow(a, b)
    if (is.na(.w)) {
      return(FALSE)
    }
    isTRUE(iniDf$fix[.w])
  }
  .masterOf <- character(0)
  for (.oi in seq_along(lvls)) {
    .n <- lvls[.oi]
    .first <- env$maxeta + 1L
    ## diagonal rows for this occasion
    for (.vi in seq_along(var)) {
      .v <- var[.vi]
      .cur <- eta1
      .cur$name <- .nm(.v, .n)
      ## NO per-occasion label: `same()` is only re-emitted when the
      ## copy block matches its master in values, `fix` AND labels, and a
      ## distinct "iov.cl(occ==2)" label would silently break the
      ## repetition on the next `.ui$fun()` round trip.  These etas are
      ## internal; `.uiFinalizeIov()` restores the user's own labeled rows.
      .cur$label <- NA_character_
      .cur$fix <- .diagFix[[.v]]
      .cur$est <- .diagEst[[.v]]
      env$drop <- c(env$drop, .cur$name)
      env$maxeta <- .cur$neta1 <- .cur$neta2 <- env$maxeta + 1L
      .cur$condition <- if (.oi == 1L) {
        "id"
      } else {
        paste0("id:same:", .masterOf[[.v]])
      }
      env$etas <- rbind(env$etas, .cur)
      env$extraEtas <- c(env$extraEtas, .cur)
      if (.oi == 1L) {
        .masterOf[[.v]] <- .cur$name
        ## the block `.uiFinalizeIov()` reads the estimate back off,
        ## since the magnitude theta is fixed at one in this mode
        .uiIovEnv$iovMaster[[.v]] <- .cur$name
      }
    }
    ## and the covariances within it
    if (length(var) > 1L) {
      for (.i in seq_along(var)[-1L]) {
        for (.j in seq_len(.i - 1L)) {
          .est <- .covEst(var[.i], var[.j])
          if (.est == 0) {
            next
          }
          .cur <- eta1
          .cur$name <- paste0("(", .nm(var[.j], .n), ",", .nm(var[.i], .n), ")")
          .cur$label <- NA_character_
          .cur$fix <- .covFix(var[.i], var[.j])
          .cur$est <- .est
          .cur$neta1 <- .first + .i - 1L
          .cur$neta2 <- .first + .j - 1L
          .cur$condition <- if (.oi == 1L) {
            "id"
          } else {
            paste0("id:same:", .masterOf[[var[.j]]], ":", .masterOf[[var[.i]]])
          }
          env$etas <- rbind(env$etas, .cur)
        }
      }
    }
  }
  invisible()
}

#' The ini rows of occasion (IOV) etas, before the IOV rewrite
#'
#' An eta row (diagonal or off-diagonal) whose level is not "id".  The level is
#' the condition's base: a repeated (`same()`) block carries a `:same:<master>`
#' suffix, which is not a level of variability.
#' @param iniDf a ui's `iniDf`
#' @return logical, one per row
#' @noRd
.iovOccRows <- function(iniDf) {
  .cnd <- iniDf$condition
  !is.na(.cnd) & lotri::lotriBaseCondition(.cnd) != "id" & is.na(iniDf$err)
}

#' The inter-occasion variables of a ui
#'
#' Read from the ui itself, not from `.uiIovEnv`, which holds the last fit's
#' rewrite.  Before `.uiApplyIov()` they are the occasion etas ([.iovOccRows()]);
#' after it, the thetas that carry their magnitude, the only thetas the rewrite
#' gives an `nlmixr2iov*` back-transformation.
#' @param ui rxode2 ui
#' @return character vector of names
#' @noRd
.uiIovNames <- function(ui) {
  .idf <- ui$iniDf
  .occ <- .iovOccRows(.idf) & !is.na(.idf$neta1) & .idf$neta1 == .idf$neta2
  .mag <- !is.na(.idf$ntheta) & grepl("^nlmixr2iov", .idf$backTransform)
  unique(c(.idf$name[.occ], .idf$name[.mag]))
}

#' Whether a ui carries inter-occasion variability, before or after the IOV rewrite
#' @param ui rxode2 ui
#' @return `TRUE` or `FALSE`
#' @noRd
.uiHasIov <- function(ui) {
  length(.uiIovNames(ui)) > 0L
}

#' `locf()` for each occasion variable of the IOV rewrite
#'
#' The rewrite reads an occasion variable as a covariate (`occ == 1`), which
#' `covsInterpolation` would interpolate.  rxode2 steps an occasion variable
#' whatever the interpolation, declaring `locf()` in its nesting expansion
#' (`rxExpandNestingLocf()` in rxode2's src/expandGrid.cpp), so the rewrite
#' declares it too.  A variable the model already declares `locf()` needs no
#' line; any other declared interpolation stops, with rxode2's message.
#'
#' @param ui the user's rxode2 ui, before the rewrite
#' @param lvls occasion variable names
#' @return list of `locf(<occ>)` calls
#' @noRd
.iovLocfLines <- function(ui, lvls) {
  .interp <- ui$mv0$interp
  .cur <- if (is.factor(.interp)) as.character(.interp[lvls]) else rep(NA_character_, length(lvls))
  .cur[is.na(.cur)] <- "default"
  .bad <- !(.cur %in% c("default", "locf"))
  if (any(.bad)) {
    stop(
      "occasion variable(s) ",
      paste0("'", lvls[.bad], "' (", .cur[.bad], ")", collapse = ", "),
      " must use 'locf' interpolation",
      call. = FALSE
    )
  }
  lapply(sprintf("locf(%s)", lvls[.cur == "default"]), str2lang)
}

#' This applies the IOV method to the model based on the data used
#'
#' @return nothing, called for side effects
#' @noRd
#' @author Matthew L. Fidler
.uiApplyIov <- function(ui, est, data, control) {
  .fellBack <- FALSE
  if (!.isIovMethod(est, control)) {
    # the method's own IOV handling is in force -- unless this model is outside
    # its scope, in which case fall back to the rewrite below so the fit still
    # runs.  The reason is short because it is collected into the fit's $runInfo.
    .why <- .iovNativeDecline(ui, est, data, control)
    if (is.null(.why)) {
      .uiIovEnv$ui <- NULL
      .uiIovEnv$iovDrop <- NULL
      .uiIovEnv$iovVars <- NULL
      .uiIovEnv$iovRename <- NULL
      .uiIovEnv$lines <- NULL
      .uiIovEnv$muModel <- NULL
      .uiIovEnv$iovTwoLevel <- NULL
      .uiIovEnv$iovCollapsed <- NULL
      # this env outlives one fit, so a stale "omega" here would make the
      # NEXT model's finalize read estimates off a block that is not there
      .uiIovEnv$iovMethod <- NULL
      .uiIovEnv$iovMaster <- list()
      return(NULL)
    }
    warning(.why, "; used iovMethod='theta'", call. = FALSE)
    control$iovMethod <- "theta"
    .fellBack <- TRUE
  }
  .uiIovEnv$iovVars <- NULL
  .uiIovEnv$muModel <- NULL
  .uiIovEnv$iovTwoLevel <- NULL
  .uiIovEnv$iovCollapsed <- NULL
  .uiIovEnv$iovMaster <- list()
  .xform <- control$iovXform
  if (length(.xform) != 1) {
    .xform <- "sd"
  }
  if (!(.xform %in% c("sd", "var", "logsd", "logvar"))) {
    .xform <- "sd"
  }
  .ui <- ui
  .iniDf <- .ui$iniDf
  ## the level is the BASE condition (.iovOccRows())
  .baseCnd <- lotri::lotriBaseCondition(.iniDf$condition)
  .wOcc <- which(.iovOccRows(.iniDf))
  .wOff <- .wOcc[which(
    !is.na(.iniDf$neta1[.wOcc]) &
      .iniDf$neta1[.wOcc] != .iniDf$neta2[.wOcc]
  )]
  ## How the occasion parameters are expanded before estimation.
  ##
  ## "theta" is the long standing shape: one magnitude theta per occasion
  ## parameter, with per-occasion unit-variance etas fixed to it.  It
  ## cannot represent a correlation between two occasion parameters -- an
  ## off diagonal row would be treated as one more occasion parameter
  ## named "(iov.a,iov.b)".
  ##
  ## "omega" fixes the magnitude at one and estimates the per-occasion eta
  ## blocks instead, occasion one being the block and the rest repeating
  ## it, so a correlation is carried by the block itself.
  ## `control$iovMethod` is overloaded: `saemControl()` uses it for SAEM's
  ## NATIVE handling ("twoLevel"/"collapsed"/"theta"), `foceiControl()` for
  ## which REWRITE to use ("auto"/"theta"/"omega").  Only read it as the
  ## latter for a method that can honour a shared block; for anything else
  ## the rewrite is the long standing one, whatever the native value said.
  ## (A native handler that declined has already set it to "theta" above.)
  .sameOk <- .isIovSameMethod(est)
  ## asked for outright on a method that ignores it: refuse by name rather
  ## than silently downgrade, since the fit would look fine and estimate
  ## each occasion's block on its own
  if (!.sameOk && identical(control$iovMethod, "omega")) {
    stop(
      "'iovMethod=\"omega\"' repeats one estimated omega block per ",
      "occasion, which the estimation method '",
      est,
      "' does not ",
      "honour; use a FOCEi family method for correlated ",
      "inter-occasion random effects",
      call. = FALSE
    )
  }
  .iovMethod <- if (.sameOk) control$iovMethod else "theta"
  if (
    length(.iovMethod) != 1L ||
      !(.iovMethod %in% c("auto", "theta", "omega"))
  ) {
    .iovMethod <- if (.sameOk) "auto" else "theta"
  }
  ## Resolved PER LEVEL of variability, not per model: a correlation on
  ## `occ` is no reason to change how an unrelated diagonal `occ2` is
  ## expanded, and "theta" is the better conditioned inner problem.
  .offLvls <- unique(.baseCnd[.wOff])
  .resolveLvl <- function(l1) {
    if (.iovMethod != "auto") {
      return(.iovMethod)
    }
    if (l1 %in% .offLvls && .sameOk) "omega" else "theta"
  }
  .anyOmega <- .iovMethod == "omega" ||
    (.iovMethod == "auto" && length(.offLvls) > 0L && .sameOk)
  ## a level whose expansion resolves to "theta" cannot carry a
  ## correlation, however it was chosen
  .badOff <- .wOff[vapply(
    .baseCnd[.wOff],
    function(l1) {
      .resolveLvl(l1) == "theta"
    },
    logical(1),
    USE.NAMES = FALSE
  )]
  if (length(.badOff) > 0L) {
    stop(
      "correlated inter-occasion random effects are not supported",
      if (.sameOk) "" else paste0(" by '", est, "'"),
      ": ",
      paste0("'", .iniDf$name[.badOff], "'", collapse = ", "),
      "; give each occasion parameter its own variance",
      if (.sameOk) ", or use `iovMethod=\"omega\"`" else "",
      call. = FALSE
    )
  }
  .uiIovEnv$iovMethod <- if (.anyOmega) "omega" else "theta"
  if (.anyOmega) {
    ## the magnitude theta is fixed at one, so the way it is
    ## parameterized no longer means anything; "sd" is what the model
    ## line and the analytic covariance expect to see
    if (
      !identical(control$iovXform, "sd") &&
        !is.null(control$iovXform)
    ) {
      .minfo(paste0(
        "'iovXform' is ignored when 'iovMethod=\"omega\"'; ",
        "the magnitude is fixed at one and the variability ",
        "is estimated in the omega block"
      ))
    }
  }
  # one entry per occasion VARIABLE, however many parameters ride on it
  .lvls <- unique(.baseCnd[.wOcc])

  .uiIovEnv$iovRename <- NULL
  if (length(.lvls) > 0) {
    ## DIAGONAL rows only: an occasion block may now carry covariances,
    ## and `(iov.a,iov.b)` is a cell of the block, not a parameter to
    ## rename
    .n <- .iniDf[which(.baseCnd %in% .lvls & !is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2), "name"]
    .ui <- suppressWarnings(eval(str2lang(paste0(
      "rxode2::rxRename(.ui, ",
      paste(paste0("rx.", .n, "=", .n), collapse = ", "),
      ")"
    ))))
    .uiIovEnv$iovRename <- str2lang(paste0(
      "rxode2::rxRename(.ui, ",
      paste(paste0(.n, "=", "rx.", .n), collapse = ", "),
      ")"
    ))
    # For the new iniDf, we will take out all the level variables and
    # then renumber the etas
    .thetas <- .iniDf[is.na(.iniDf$neta1), , drop = FALSE]
    .etas <- .iniDf[is.na(.iniDf$ntheta), , drop = FALSE]
    if (length(.thetas$name) > 0) {
      .maxtheta <- max(.thetas$ntheta, na.rm = TRUE)
      .theta1 <- .thetas[1, ]
      .theta1$ntheta <- .maxtheta
    } else {
      .maxtheta <- 0L
      .theta1 <- .etas[1, ]
      .theta1$ntheta <- 0L
      .theta1$neta1 <- NA_real_
      .theta1$neta2 <- NA_real_
    }
    .theta1$label <- NA_character_
    .eta1 <- .etas[1, ]
    .eta1$fix <- TRUE
    .eta1$neta1 <- .eta1$neta2 <- 0
    .eta1$est <- 1
    # the occasion etas are subject-level etas; with no subject-level eta in
    # the model the row copied is an occasion eta's own
    .eta1$condition <- "id"
    # Both rows are COPIES of an unrelated parameter's row used as a
    # template; a `prior` carried over from it belongs to that parameter,
    # not to the IOV magnitude / occasion eta this becomes.  The magnitude
    # gets the prior declared on the occasion eta itself below.
    if (any(names(.theta1) == "prior")) {
      .theta1$prior <- NA_character_
    }
    if (any(names(.eta1) == "prior")) {
      .eta1$prior <- NA_character_
    }

    .etas <- .etas[
      which(
        !(lotri::lotriBaseCondition(.etas$condition) %in%
          .lvls)
      ),
      ,
      drop = FALSE
    ]
    if (length(.etas$name) > 0) {
      .etas$neta1 <- factor(.etas$neta1, levels = sort(unique(.etas$neta1)))
      .etas$neta2 <- factor(.etas$neta2, levels = sort(unique(.etas$neta2)))
      .etas$neta1 <- as.integer(.etas$neta1)
      .etas$neta2 <- as.integer(.etas$neta2)
      .maxeta <- max(.etas$neta1, na.rm = TRUE)
    } else {
      .maxeta <- 0L
    }

    .data <- data
    .lvls <- setNames(
      lapply(.lvls, function(l) {
        .v <- sort(unique(.data[[l]]))
        if (is.null(.v)) {
          stop(paste0("IOV variable '", l, "' is not present in the data "), call. = FALSE)
        }
        if (!is.numeric(.v)) {
          stop(paste0("IOV variable '", l, "' must be numeric"), call. = FALSE)
        }
        .v
      }),
      .lvls
    )
    .env <- new.env(parent = emptyenv())
    .env$thetas <- .thetas
    .env$etas <- .etas
    .env$maxtheta <- .maxtheta
    .env$maxeta <- .maxeta
    .env$drop <- NULL
    # Now we have enough information to create the IOV variables
    # changed to etas on id
    .env$extraThetas <- NULL
    .env$extraEtas <- NULL
    .env$pool <- NULL
    .pool <- .isIovPoolMethod(est)
    .lines <- lapply(names(.lvls), function(l1) {
      ## this LEVEL's expansion; `iovXform` parameterizes
      ## the "theta" magnitude and means nothing once the
      ## magnitude is fixed at one
      .m1 <- .resolveLvl(l1)
      .xf1 <- if (.m1 == "omega") "sd" else .xform
      ## again diagonal rows only -- these are the
      ## occasion PARAMETERS, not the cells of their block
      .w <- which(
        .baseCnd == l1 &
          !is.na(.iniDf$neta1) &
          .iniDf$neta1 == .iniDf$neta2
      )
      .var <- .iniDf$name[.w]
      .lst <- c(
        lapply(.var, function(v) {
          # Add theta to dataset; represents variance of iov,
          # converted below based on the xform
          .curTheta <- .theta1
          # this occasion parameter's OWN row -- `.var` can
          # hold several parameters riding on one occasion
          # variable, so every per-parameter field has to be
          # read from here rather than from a vector over the
          # whole condition
          .wv <- which(.iniDf$name == v & is.na(.iniDf$ntheta))
          if (length(.wv) != 1L) {
            # rxode2 does build a ui with the same occasion
            # parameter declared twice; every field read from
            # .wv below would then be a vector, and the
            # rewrite would die on "replacement has 2 rows,
            # data has 1" without naming the parameter
            stop(
              "the inter-occasion parameter '",
              v,
              "' has ",
              length(.wv),
              " variance ",
              "declarations; it needs exactly one",
              call. = FALSE
            )
          }
          if (.pool && .m1 == "theta") {
            # a variance the method's M-step pools in closed form; as a
            # magnitude theta saem moves it as a fixed effect and shrinks it
            .uiIovEnv$iovVars <- c(.uiIovEnv$iovVars, v)
            return(.uiIovPoolEtas(v, .lvls[[l1]], l1, .iniDf[.wv, ], .eta1, .env))
          }
          .est <- .iniDf[.wv, "est"]
          if (.xf1 == "var") {
            .curTheta$est <- .est
          } else if (.xf1 == "sd") {
            .curTheta$est <- sqrt(.est)
          } else if (.xf1 == "logvar") {
            .curTheta$est <- log(.est)
          } else if (.xf1 == "logsd") {
            .curTheta$est <- log(sqrt(.est))
          }
          if (.m1 == "omega") {
            ## the magnitude is carried by the omega block,
            ## so the theta is a constant multiplier of one.
            ## It is kept rather than dropped so the model
            ## line, `rxUiGet.foceiSkipCov` and the theta
            ## deletion in `.uiFinalizeIov()` all keep
            ## working unchanged; `foceiSetupTheta_()`
            ## removes a fixed theta from the optimizer.
            .curTheta$est <- 1
            .curTheta$fix <- TRUE
            .curTheta$lower <- -Inf
          }
          .curTheta$name <- v
          .uiIovEnv$iovVars <- c(.uiIovEnv$iovVars, v)
          if (.m1 != "omega") {
            ## in "omega" mode the magnitude is fixed at one
            ## above and the user's `fix` belongs to the
            ## omega block instead
            .curTheta$fix <- .iniDf$fix[.wv]
          }
          # the prior the user declared with `prior(iov.x)`
          # describes this magnitude: carry it across the
          # rewrite, which deletes the row it was written on.
          # No `fix` guard is needed -- lotri refuses a prior
          # on a fixed parameter while the ui is built, so a
          # fixed magnitude reaching here always has none.
          if (any(names(.curTheta) == "prior")) {
            .curTheta$prior <- .iniDf$prior[.wv]
          }

          .w <- which(ui$muRefCurEval$parameter == v)
          if (length(.w) == 1L) {
            .curEval <- ui$muRefCurEval$curEval[.w]
          } else {
            .curEval <- ""
          }
          .curTheta$backTransform <-
            paste0(
              switch(
                .xf1,
                "sd" = "nlmixr2iovSd",
                "var" = "nlmixr2iovVar",
                "logsd" = "nlmixr2iovLogsd",
                "logvar" = "nlmixr2iovLogvar"
              ),
              ifelse(.curEval == "exp", "Cv", "Sd")
            )
          if (.xf1 %in% c("sd", "var")) {
            .curTheta$lower <- 0 # doesn't work with saem
          }
          .env$maxtheta <- .curTheta$ntheta <- .env$maxtheta + 1L
          .env$thetas <- rbind(.env$thetas, .curTheta)

          .env$extraThetas <- c(.env$extraThetas, .curTheta)
          if (.m1 != "omega") {
            ## "theta" mode: one unit-variance eta per
            ## occasion, fixed, scaled by the magnitude
            ## theta above.  Under "omega" the etas are
            ## built occasion-major after this loop, since
            ## each occasion's parameters form one block.
            for (n in .lvls[[l1]]) {
              .curEta <- .eta1
              .curEta$name <- paste0("rx.", v, ".", n)
              .curEta$label <- paste0(v, "(", l1, "==", n, ")")
              .env$drop <- c(.env$drop, .curEta$name)
              .env$maxeta <- .curEta$neta1 <-
                .curEta$neta2 <- .env$maxeta + 1L
              .env$etas <- rbind(.env$etas, .curEta)
              .env$extraEtas <- c(.env$extraEtas, .curEta)
            }
          }
          if (.xf1 == "logsd") {
            str2lang(paste0(
              "rx.",
              v,
              " <- exp(",
              v,
              ")*(",
              paste(paste0("rx.", v, ".", .lvls[[l1]], "*(", l1, " == ", .lvls[[l1]], ")"), collapse = "+"),
              ")"
            ))
          } else if (.xf1 == "logvar") {
            str2lang(paste0(
              "rx.",
              v,
              " <- sqrt(exp(",
              v,
              "))*(",
              paste(paste0("rx.", v, ".", .lvls[[l1]], "*(", l1, " == ", .lvls[[l1]], ")"), collapse = "+"),
              ")"
            ))
          } else if (.xf1 == "sd") {
            # |theta| written as sqrt(theta^2): identical value,
            # but symengine differentiates it EXACTLY
            # (theta/sqrt(theta^2) = sign) -- abs() is rewritten
            # to an indicator form whose derivative is a
            # tanh-SMOOTHED step, making the theta-sensitivity
            # column wrong by a theta-dependent factor (#952)
            str2lang(paste0(
              "rx.",
              v,
              " <- sqrt((",
              v,
              ")^2)*(",
              paste(paste0("rx.", v, ".", .lvls[[l1]], "*(", l1, " == ", .lvls[[l1]], ")"), collapse = "+"),
              ")"
            ))
          } else if (.xf1 == "var") {
            # sqrt(|theta|) as (theta^2)^(1/4), same reasoning
            # as the "sd" branch above (#952)
            str2lang(paste0(
              "rx.",
              v,
              " <- ((",
              v,
              ")^2)^0.25*(",
              paste(paste0("rx.", v, ".", .lvls[[l1]], "*(", l1, " == ", .lvls[[l1]], ")"), collapse = "+"),
              ")"
            ))
          }
        }),
        lapply(.var, function(v) {
          str2lang(paste0(v, ".rx <- rx.", v))
        })
      )
      if (.m1 == "omega") {
        .uiIovOmegaEtas(.var, .lvls[[l1]], l1, .iniDf, .eta1, .env)
      }
      .lst
    })
    # the locf() lines are the rewrite's own, so .uiFinalizeIov() strips them
    # with the others; a model's own locf(occ) gets none and stays
    .uiIovEnv$lines <- c(.iovLocfLines(ui, names(.lvls)), do.call(`c`, .lines))
    .lines <- c(.uiIovEnv$lines, .ui$lstExpr)
    .ui <- rxode2::rxUiDecompress(.ui)
    # Now the lines can be added to the model
    assign("iniDf", rbind(.env$thetas, .env$etas), envir = .ui)
    assign("lstExpr", .lines, envir = .ui)
    .uiIovEnv$ui <- ui
    .uiIovEnv$iovDrop <- .env$drop # extra variables to drop
    # finalized like saem's two-level handling: the variance is the pooled eta's
    .uiIovEnv$iovTwoLevel <- .env$pool
    .ret <- list(ui = rxode2::rxUiDecompress(suppressWarnings(suppressMessages(.ui$fun()))))
    if (.fellBack) {
      .ret$control <- control
    }
    .ret
  } else {
    .uiIovEnv$ui <- NULL
    .uiIovEnv$iovDrop <- NULL
    NULL
  }
}
#' Expand a fit's occasion etas for a FOCEi refit that skips `nlmixr2()`'s hooks
#'
#' Sets `.uiIovEnv`, so the caller saves and restores the hook state.
#' `$etaMat` is laid out for this expansion.
#'
#' @param ui the fit's ui
#' @param data the fit's data
#' @param control the refit's `foceiControl()`
#' @return the expanded ui
#' @noRd
#' @author Matthew L. Fidler
.iovRefitUi <- function(ui, data, control) {
  .uiApplyIov(rxode2::rxUiDecompress(ui), "focei", data, control)$ui
}

#' Parameters the expanded model counts beyond the pooled variances
#'
#' The K per-occasion etas of an estimated pool are one parameter, so the
#' expanded model's count is K - 1 too high for each.
#'
#' @param groups named list, occasion parameter -> its per-occasion eta names
#' @param iniDf the user's `iniDf`, before the rewrite
#' @return integer count
#' @noRd
.iovPoolExtraDf <- function(groups, iniDf) {
  .k <- 0L
  for (.v in names(groups)) {
    .fix <- iniDf$fix[iniDf$name == .v & !is.na(iniDf$neta1)]
    if (!isTRUE(any(.fix))) {
      .k <- .k + length(groups[[.v]]) - 1L
    }
  }
  .k
}

#' Take pooled-variance duplicates out of a fit's df, AIC and BIC
#'
#' Everything is read with `get0()`: `$` on a fit environment computes a
#' deferred objective, which for saem is a quadrature over every per-occasion
#' eta.  Only the `df` needs changing then; a later objective uses it.
#'
#' @param env fit environment
#' @param k parameters to remove
#' @return nothing, called for side effects
#' @noRd
.iovPoolAdjustDf <- function(env, k) {
  .get <- function(name) get0(name, envir = env, inherits = FALSE)
  .l <- .get("logLik")
  if (k <= 0L || is.null(attr(.l, "df"))) {
    return(invisible())
  }
  attr(.l, "df") <- attr(.l, "df") - k
  assign("logLik", .l, envir = env)
  .n <- attr(.l, "nobs")
  .aic <- .get("AIC")
  if (is.numeric(.aic)) {
    assign("AIC", .aic - 2 * k, envir = env)
  }
  .bic <- .get("BIC")
  if (is.numeric(.bic)) {
    assign("BIC", .bic - log(.n) * k, envir = env)
  }
  .o <- .get("objDf")
  if (is.data.frame(.o)) {
    .o$AIC <- .o$AIC - 2 * k
    .o$BIC <- .o$BIC - log(.n) * k
    assign("objDf", .o, envir = env)
  }
  invisible()
}

#' Pool the per-occasion shrinkage columns of one occasion parameter
#'
#' A statistic an occasion has too few subjects for is left out of its average.
#'
#' @param cols data frame, one `$shrink` column per occasion
#' @param n number of subjects that have each occasion
#' @param est occasion variance
#' @return data frame with the pooled column, rows as in `cols`
#' @noRd
.iovShrinkPool <- function(cols, n, est) {
  # plain average when every occasion has the same subjects
  .avg <- function(x, w) {
    .w <- which(w > 0 & is.finite(x))
    if (length(.w) == 0L) {
      return(NA_real_)
    }
    if (all(n == n[1])) {
      return(sum(x[.w]) / length(.w))
    }
    sum(x[.w] * w[.w]) / sum(w[.w])
  }
  .row <- function(r) unlist(cols[r, ], use.names = FALSE)
  .m <- .row("mean")
  .mean <- .avg(.m, n)
  .var <- .avg(.row("var"), n - 1)
  .sd <- sqrt(.var)
  .tot <- sum(n)
  .tv <- .mean * sqrt(.tot) / .sd
  # uncentred: mean(eta^2) pooled over the occasions
  .ms <- .avg(.m^2, n)
  if (any(n > 1)) {
    .within <- ifelse(n > 1, .row("var") * (n - 1) / n, 0)
    .ms <- .ms + .avg(.within, n)
  }
  data.frame(
    v = c(
      .mean,
      .var,
      .sd,
      .avg(.row("skewness"), n),
      .avg(.row("kurtosis") + 3, n) - 3,
      (1 - .var / est) * 100, # var shrinkage
      (1 - sqrt(.var) / sqrt(est)) * 100, # sd shrinkage
      .tv,
      2 * stats::pt(-abs(.tv), df = .tot - 1),
      (1 - sqrt(.ms / est)) * 100 # uncentred sd shrinkage
    ),
    row.names = row.names(cols)
  )
}

#' Finalizes IOV model
#'
#' @param ret data frame with some iov information dropped
#' @return fit with iov information dropped
#' @noRd
#' @author Matthew L. Fidler
.uiFinalizeIov <- function(ret) {
  # the collapsed sampler has its own restoration (.saemIovFinalizeCollapsed,
  # R/saemIov.R): it removed the user's line entirely and has no magnitude theta,
  # so almost none of the mechanism below applies
  if (!is.null(.uiIovEnv$ui) && is.null(.uiIovEnv$iovCollapsed)) {
    if (is.null(ret$ui)) {
      return(ret)
    }

    if (is.environment(ret$env)) {
      #.preFinalParTableHooksRun(.uiIovEnv)
      .ui <- ret$env$ui
      .lstExpr <- .ui$lstExpr
      .w <- which(vapply(
        seq_along(.lstExpr),
        function(i) {
          any(vapply(
            seq_along(.uiIovEnv$lines),
            function(j) {
              if (identical(.lstExpr[[i]], .uiIovEnv$lines[[j]])) {
                return(TRUE)
              }
              FALSE
            },
            logical(1),
            USE.NAMES = FALSE
          ))
        },
        logical(1),
        USE.NAMES = FALSE
      ))
      if (length(.w) > 0L) {
        .lstExpr <- lapply(seq_along(.lstExpr)[-.w], function(i) {
          .lstExpr[[i]]
        })
      }
      # Get the IOV variables that are present as thetas in the model
      .iovName <- new.env(parent = emptyenv())
      .iovDf <- .uiIovEnv$ui$iniDf
      .iovDf <- .iovDf[.iovOccRows(.iovDf), , drop = FALSE]
      .iovName$var <- .iovDf$name

      getEstimateDf <- function(iniDf) {
        .iniDf <- iniDf
        # Final thetaDf & etaDf
        .thetaDf <- .iniDf[is.na(.iniDf$neta1), , drop = FALSE]
        .etaDf <- .iniDf[!is.na(.iniDf$neta1), , drop = FALSE]

        # Drop the dummy etas
        .etaDf <- .etaDf[!(.etaDf$name %in% .uiIovEnv$iovDrop), , drop = FALSE]
        # A correlated occasion block also produced `(a,b)` covariance rows.
        # Those are not in `iovDrop` -- it names variables, and a covariance
        # is not one -- so drop whatever still points at an eta that just
        # went away, or it survives with a dangling `neta2` and the
        # regenerated `ini({})` no longer parses.
        .keptEta <- .etaDf$neta1[.etaDf$neta1 == .etaDf$neta2]
        .etaDf <- .etaDf[.etaDf$neta1 %in% .keptEta & .etaDf$neta2 %in% .keptEta, , drop = FALSE]

        # Renumber etas, just in case
        .etaDf$neta1 <- factor(.etaDf$neta1)
        .etaDf$neta2 <- factor(.etaDf$neta2, levels = levels(.etaDf$neta1))
        .etaDf$neta1 <- as.integer(.etaDf$neta1)
        .etaDf$neta2 <- as.integer(.etaDf$neta2)

        .maxEta <- if (nrow(.etaDf) == 0L) 0L else max(.etaDf$neta1)

        # Go through each IOV variable and calculate the variance from the back-transform
        # Add it to the .etaDf afterward, and remove from .thetaDf
        # Use a template row; fall back to .iniDf when .etaDf is empty (all ETAs
        # were IOV dummy ETAs that got dropped above).
        .etaTemplate <- if (nrow(.etaDf) > 0L) {
          .etaDf[1, , drop = FALSE]
        } else {
          .tmp <- .iniDf[1, , drop = FALSE]
          .tmp$ntheta <- NA_real_
          .tmp
        }
        ## PER VARIABLE, since the expansion is chosen per level of
        ## variability: `iovMaster` holds an entry exactly for the
        ## occasion parameters that got the shared-block treatment
        .omegaVar <- function(v) !is.null(.uiIovEnv$iovMaster[[v]])
        # in "omega" mode the magnitude theta is FIXED AT ONE and the
        # variability lives in the shared (`same()`) block, so the estimate
        # is read off that block's master row rather than back-transformed
        # out of the theta
        .masterEst <- function(nm) {
          .wm <- which(.iniDf$name == nm)
          ## nocov start
          if (length(.wm) != 1L) {
            stop("cannot find the occasion master estimate '", nm, "'", call. = FALSE)
          }
          ## nocov end
          .iniDf$est[.wm]
        }
        # a correlated occasion block puts off-diagonal `(a,b)` rows in
        # `.iovDf` as well; they can only be numbered once every diagonal
        # they point at has a new eta number, so walk the diagonals first
        .diagI <- which(.iovDf$neta1 == .iovDf$neta2)
        .offI <- which(.iovDf$neta1 != .iovDf$neta2)
        .newEta <- integer(0)
        .rmTheta <- function(df, w) {
          # `x[-integer(0)]` is EMPTY, not everything -- never let an
          # unmatched name silently drop every theta
          if (length(w) == 1L) df[-w, , drop = FALSE] else df
        }
        .fillRow <- function(i, cur) {
          cur$fix <- .iovDf$fix[i]
          cur$upper <- .iovDf$upper[i]
          cur$lower <- .iovDf$lower[i]
          cur$label <- .iovDf$label[i]
          cur$backTransform <- .iovDf$backTransform[i]
          cur$err <- .iovDf$err[i]
          cur$condition <- .iovDf$condition[i]
          # .etaTemplate is a COPY of the first remaining eta (or of the
          # first iniDf row): its prior belongs to that parameter.  This row
          # is the user's own `iov.x ~ v | occ` being restored, so it takes
          # the prior they wrote on it.
          if (any(names(cur) == "prior")) {
            cur$prior <- .iovDf$prior[i]
          }
          cur
        }
        for (i in .diagI) {
          .v <- .iovDf$name[i]
          .w <- which(.thetaDf$name == .v)
          if (.omegaVar(.v)) {
            # shared (`same()`) block: the magnitude theta is fixed at one,
            # so the variance is the block's own master row
            .est <- .masterEst(.uiIovEnv$iovMaster[[.v]])
          } else if (is.null(.uiIovEnv$iovTwoLevel)) {
            # shared rewrite: the variance is a magnitude theta on the
            # iovXform scale, converted back through its own back-transform
            .fun <- sub("Cv$", "Sd", .thetaDf[.w, "backTransform"])
            .fun <- get(.fun)
            .est <- .fun(.thetaDf[.w, "est"])^2
          } else {
            # two-level: the variance IS an omega entry already, shared by every
            # occasion level (poolOmegaGroups, src/saem.cpp), so read it off the
            # first one.  This runs over the FINAL frame and over iniDf0, and
            # iniDf0 is the user's own frame -- it never went through the
            # expansion, so its `iov.x ~ v | occ` row is already what we would
            # be rebuilding.  Leave it alone.
            .w <- integer(0)
            .poolEta <- .uiIovEnv$iovTwoLevel[[.v]][1]
            if (!(.poolEta %in% .iniDf$name)) {
              next
            }
            .est <- .iniDf$est[.iniDf$name == .poolEta]
          }
          .maxEta <- .maxEta + 1L
          .newEta[[.v]] <- .maxEta
          .cur <- .etaTemplate
          .cur$neta1 <- .cur$neta2 <- .maxEta
          .cur$est <- .est
          .cur$name <- paste0("rx.", .v) # Matches replacement
          .etaDf <- rbind(.etaDf, .fillRow(i, .cur))
          .thetaDf <- .rmTheta(.thetaDf, .w)
        }
        for (i in .offI) {
          .nm <- .iovDf$name[i]
          .pair <- strsplit(substr(.nm, 2L, nchar(.nm) - 1L), ",", fixed = TRUE)[[1]]
          ## nocov start
          if (length(.pair) != 2L || !all(.pair %in% names(.newEta))) {
            stop("cannot restore the occasion covariance '", .nm, "'", call. = FALSE)
          }
          ## nocov end
          .ma <- .uiIovEnv$iovMaster[[.pair[1]]]
          .mb <- .uiIovEnv$iovMaster[[.pair[2]]]
          # `as.data.frame()` names an off diagonal by matrix position, so
          # accept either spelling rather than guessing the order
          .wo <- which(.iniDf$name %in% c(paste0("(", .ma, ",", .mb, ")"), paste0("(", .mb, ",", .ma, ")")))
          if (length(.wo) == 0L) {
            next
          }
          .e1 <- .newEta[[.pair[1]]]
          .e2 <- .newEta[[.pair[2]]]
          .cur <- .etaTemplate
          .cur$neta1 <- max(.e1, .e2)
          .cur$neta2 <- min(.e1, .e2)
          .cur$est <- .iniDf$est[.wo[1]]
          .cur$name <- paste0("(rx.", .pair[1], ",rx.", .pair[2], ")")
          .etaDf <- rbind(.etaDf, .fillRow(i, .cur))
        }

        # Renumber
        .thetaDf$ntheta <- as.integer(factor(.thetaDf$ntheta))
        rbind(.thetaDf, .etaDf)
      }

      .finalDf <- getEstimateDf(.ui$iniDf)
      .iniDf0 <- getEstimateDf(ret$env$iniDf0)
      assign("iniDf0", .iniDf0, envir = ret$env)

      # Save with final estimates
      .ini <- as.expression(lotri::as.lotri(.finalDf))
      .ini[[1]] <- quote(`ini`)
      .model <- rxode2::as.model(.lstExpr)
      .ui <- .getUiFunFromIniAndModel(.ui, .ini, .model)
      # apply renames and evaluate new model
      .ui <- eval(.uiIovEnv$iovRename)
      assign("ui", .ui, envir = ret$env)

      .finalDf <- .ui$iniDf
      .est <- setNames(.finalDf$est, .finalDf$name)

      # Adjust Matrices to remove dummy IOV components
      .omega <- ret$env$omega
      .d1 <- dimnames(.omega)[[1]]
      .d1 <- .d1[!(.d1 %in% .uiIovEnv$iovDrop)]
      assign("omega", .ui$omega, envir = ret$env)

      .omega <- .ui$omega
      .n <- names(.omega)
      .n <- .n[.n != "id"]
      .omega <- lapply(.n, function(x) {
        .omega[[x]]
      })
      names(.omega) <- .n

      .nid <- length(ret$env$eta$ID)

      # the shared rewrite's occasion etas are unit-variance, so they have to be
      # rescaled by the fitted SD; the two-level ones already carry c_ik
      .sdIov <- if (is.null(.uiIovEnv$iovTwoLevel)) sqrt(.est) else NULL
      .omegaModeFin <- function(d) !is.null(.uiIovEnv$iovMaster[[d]])

      ## The per-occasion columns of an occasion parameter `d` are named
      ## `rx.<d>.<occ>`.  A SUBSTRING match also picks up `rx.<d>2.<occ>`
      ## whenever one parameter's name is a prefix of another's
      ## (`iov.v` and `iov.v2`), which silently mixed the two
      ## parameters' columns together and left the occasion NA.
      .iovOccCols <- function(d, nms) {
        which(grepl(paste0("^rx\\.", gsub(".", "\\.", d, fixed = TRUE), "\\.[^.]+$"), nms))
      }
      # Fix shrinkage, now split out by iov variable
      .shrink <- get0("shrink", envir = ret$env, inherits = FALSE)
      .w <- which(names(.shrink) %in% .uiIovEnv$iovDrop)
      .shrink0 <- .shrink[, -.w, drop = FALSE]
      .shrinkN <- cbind(data.frame(type = row.names(.shrink0)), .shrink)
      .shrink1 <- lapply(.n, function(var) {
        .cur <- .omega[[var]]
        .dn <- dimnames(.cur)[[1]]
        do.call(
          `cbind`,
          lapply(.dn, function(d) {
            .w <- .iovOccCols(d, names(.shrinkN))
            ## nocov start
            # simply testing edge cases with warnings
            if (length(.w) == 0L) {
              warning(
                "IOV variable '",
                d,
                "' is not present in the shrinkage results, check your model and dataset",
                call. = FALSE
              )
              return(NULL)
            }
            if (length(.w) == 1L) {
              warning(
                "IOV variable '",
                d,
                "' has the same number of levels as the random effect, check your dataset",
                call. = FALSE
              )
            }
            ## nocov end
            .curd <- .shrinkN[, .w, drop = FALSE]
            # put unit-variance occasion etas back on the eta scale, as $iov is;
            # the shrinkage, t and shape rows are scale-free
            if (!is.null(.sdIov) && !.omegaModeFin(d)) {
              .sc <- c(mean = 1, var = 2, sd = 1)
              .curd[names(.sc), ] <- .curd[names(.sc), ] * .sdIov[[d]]^.sc
            }

            # an occasion's statistics are over the subjects that have it
            .cnt <- rep(.nid, ncol(.curd))
            for (.i in seq_along(.cnt)) {
              .l <- sub(paste0("rx.", d, "."), "", names(.curd)[.i], fixed = TRUE)
              .re <- ret$env$ranef
              .has <- .iovPresentRows(ret$env$origData, .re$ID, rep(.l, nrow(.re)), var)
              if (all(.has)) {
                next
              }
              .cnt[.i] <- sum(.has)
              .x <- .re[[names(.curd)[.i]]][.has]
              if (!is.null(.sdIov) && !.omegaModeFin(d)) {
                .x <- .x * .sdIov[[d]]
              }
              .om <- matrix(.est[[d]], dimnames = list(d, d))
              .eta <- setNames(data.frame(.re$ID[.has], .x), c("ID", d))
              .curd[[.i]] <- .saemIovShrinkCols(.om, .eta, row.names(.curd))[[1]]
            }
            .curi <- .iovShrinkPool(.curd, .cnt, .est[[d]])
            names(.curi) <- d
            .curd <- cbind(.curd, .curi)
          })
        )
      })
      names(.shrink1) <- .n
      .shrink <- c(list(id = .shrink0), .shrink1)
      assign("shrink", .shrink, envir = ret$env)

      # Now fix the random effect matrix
      .ranef <- ret$env$ranef

      .w <- which(names(.ranef) %in% .uiIovEnv$iovDrop)
      .iov <- .ranef
      .ranef <- .ranef[, -.w, drop = FALSE]
      assign("ranef", .ranef, envir = ret$env)

      .w <- which(names(.iov) %in% c(.uiIovEnv$iovDrop, "ID"))
      .iov <- .iov[, .w]

      .dt <- NULL
      .iov <- lapply(.n, function(var) {
        .cur <- .omega[[var]]
        .dn <- dimnames(.cur)[[1]]
        # `.dt` is created on the FIRST dimname and later ones only add a
        # column, so its occasion-label column always carries that first
        # parameter's `rx.<name>.<occ>` spellings
        .dFirst <- .dn[1]
        for (d in .dn) {
          .w <- c(1L, .iovOccCols(d, names(.iov)))
          .curd <- data.table::data.table(.iov[, .w])
          .curd <- data.table::melt(
            .curd,
            id.vars = names(.curd)[1],
            measure.vars = names(.curd)[-1],
            variable.name = var,
            value.name = d
          )
          # rescale the derived eta (fixed to 1) by the IOV variable's sd.
          # Under the shared-block expansion the eta already carries the
          # whole magnitude -- its theta is fixed at one -- so there is
          # nothing to rescale; the two-level path sets `.sdIov` NULL for
          # the same reason.
          if (!is.null(.sdIov) && !.omegaModeFin(d)) {
            .curd[[d]] <- .curd[[d]] * .sdIov[d]
          }
          if (is.null(.dt)) {
            .dt <- .curd
          } else {
            .dt[[d]] <- .curd[[d]]
          }
        }
        # strip the FIRST parameter's prefix -- `d` here is whatever the
        # loop above left behind, and with two occasion parameters that is
        # the wrong one, which silently turned every occasion into NA
        .dt[[var]] <- as.integer(sub(paste0("rx.", .dFirst, "."), "", as.character(.dt[[var]]), fixed = TRUE))
        .dt <- as.data.frame(.dt)
        .dt <- .dt[order(.dt[[1]], .dt[[2]]), , drop = FALSE]
        rownames(.dt) <- NULL
        .dt
      })
      names(.iov) <- .n
      assign("iov", .iov, envir = ret$env)
      # saem's own two-level handling estimated these deviations, not the
      # rewrite's unit-variance etas (nmObjGet.etaMat())
      if (!is.null(.uiIovEnv$iovTwoLevel)) {
        assign("iovNative", "twoLevel", envir = ret$env)
      }

      # Now fixed effects
      .fixef <- ret$env$fixef
      .w <- which(names(.fixef) %in% .iovName$var)
      # `x[-integer(0)]` empties the vector, and the two-level path has no
      # magnitude theta in fixef to begin with
      if (length(.w) > 0L) {
        .fixef <- .fixef[-.w]
        assign("fixef", .fixef, envir = ret$env)
      }

      .parFixedDf <- ret$env$parFixedDf
      .bck <- which(grepl("Back", names(.parFixedDf)))
      .bsv <- which(grepl("BSV", names(.parFixedDf)))
      .est <- which(grepl("Est", names(.parFixedDf)))

      # a two-level or pooled occasion variance has no magnitude theta, so give
      # each occasion parameter the row the shared rewrite's theta would have had
      .parFixed <- ret$env$parFixed
      if (!is.null(.uiIovEnv$iovTwoLevel)) {
        .tl <- .iovTwoLevelParFixed(.parFixedDf, .parFixed, ret$env, .uiIovEnv$iovVars, .uiIovEnv$ui)
        .parFixedDf <- .tl$df
        .parFixed <- .tl$chr
      }
      .hasIovTheta <- all(.uiIovEnv$iovVars %in% rownames(.parFixedDf))
      .valCharPrep <- NULL
      if (.hasIovTheta) {
        # For a shared-block occasion parameter the magnitude theta is fixed
        # at one, so its back-transformed cell is `nlmixr2iovSdCv(1)` -- a
        # constant 131%, not an estimate.  Take the CV from the variance
        # that WAS estimated: the restored occasion block on the final
        # `iniDf`.  Only those parameters; a level expanded the old way
        # still reports its magnitude theta.
        .omegaVars <- intersect(.uiIovEnv$iovVars, names(.uiIovEnv$iovMaster))
        if (length(.omegaVars) > 0L) {
          .finIni <- ret$env$ui$iniDf
          .parFixedDf[.omegaVars, .bck] <-
            vapply(
              .omegaVars,
              function(.v) {
                .wv <- which(.finIni$name == .v & !is.na(.finIni$neta1) & .finIni$neta1 == .finIni$neta2)
                if (length(.wv) != 1L) {
                  return(NA_real_)
                } # nocov
                nlmixr2iovSdCv(sqrt(.finIni$est[.wv]))
              },
              double(1),
              USE.NAMES = FALSE
            )
        }
        # the CV stays in the NUMERIC `Back-transformed` column (pinned by
        # test-iov-same.R); only the printed table below moves it under BSV,
        # where a CV reads naturally.  The chained assignment is just how
        # `.valCharPrep` picks the value up -- the numeric BSV cell is a theta
        # row's, so it goes back to NA.
        .valCharPrep <-
          .parFixedDf[.uiIovEnv$iovVars, .bsv] <-
            .parFixedDf[.uiIovEnv$iovVars, .bck]
        .parFixedDf[.uiIovEnv$iovVars, .bsv] <- NA_real_
        .parFixedDf[.uiIovEnv$iovVars, .est] <- NA_real_
      }

      .parFixedDf <- .parFixedDf[!grepl("^rx[.]", rownames(.parFixedDf)), ]
      assign("parFixedDf", .parFixedDf, envir = ret$env)

      .bck2 <- which(grepl("Back", names(.parFixed)))
      .bsv2 <- which(grepl("BSV", names(.parFixed)))
      .est2 <- which(grepl("Est", names(.parFixed)))

      .sigdig <- .parFixedSigdigTable(ret$env)
      if (.hasIovTheta) {
        .parFixed[.uiIovEnv$iovVars, .bck2] <- ""
        .parFixed[.uiIovEnv$iovVars, .est2] <- ""
        .parFixed[.uiIovEnv$iovVars, .bsv2] <- .formatBsvChar(.valCharPrep, .sigdig)
      }
      .parFixed <- .parFixed[!grepl("^rx[.]", rownames(.parFixed)), ]
      assign("parFixed", .parFixed, envir = ret$env)
      .iovTwoLevelSe(ret$env)
      .iovPoolAdjustDf(ret$env, .iovPoolExtraDf(.uiIovEnv$iovTwoLevel, .uiIovEnv$ui$iniDf))
    }
    # In this approach the model is simply kept,
    # but the data drops the iovDrop
    if (inherits(ret, "data.frame")) {
      .w <- which(names(ret) %in% .uiIovEnv$iovDrop)
      .cls <- class(ret)
      if (length(.w) > 0L) {
        class(ret) <- "data.frame"
        ret <- ret[, -.w]
      }
      .rename <- paste0(.uiIovEnv$iovVars, ".rx")
      names(ret) <- vapply(
        names(ret),
        function(n) {
          if (n %in% .rename) {
            sub("[.]rx$", "", n)
          } else {
            n
          }
        },
        character(1),
        USE.NAMES = FALSE
      )
      class(ret) <- .cls
    }
    .stripFastmatchHash(ret$env)
  }
  ret
}

#' Add the two-level IOV occasion parameters' rows to the parameter tables
#'
#' Mirrors the row `iovMethod = "theta"` reports for its magnitude theta: no
#' estimate, the occasion CV (an `exp()`-transformed parameter) or SD in
#' `Back-transformed`, which the caller moves under BSV.  The SE is filled in
#' by `.iovTwoLevelSe()` once a covariance is installed.
#'
#' @param df numeric `$parFixedDf`
#' @param chr formatted `$parFixed`
#' @param env fit environment
#' @param vars occasion parameter names
#' @param ui the user's ui, before the IOV rewrite
#' @return list(df, chr) with the rows appended
#' @noRd
.iovTwoLevelParFixed <- function(df, chr, env, vars, ui) {
  vars <- setdiff(vars, rownames(df))
  if (length(vars) == 0L || !is.data.frame(df) || nrow(df) == 0L) {
    return(list(df = df, chr = chr))
  }
  .ini <- env$ui$iniDf
  .ce <- ui$muRefCurEval
  .bt <- vapply(
    vars,
    function(.v) {
      .w <- which(.ini$name == .v & !is.na(.ini$neta1) & .ini$neta1 == .ini$neta2)
      if (length(.w) != 1L) {
        return(NA_real_)
      }
      .sd <- sqrt(.ini$est[.w])
      .e <- .ce$curEval[.ce$parameter == .v]
      if (length(.e) == 1L && .e == "exp") nlmixr2iovSdCv(.sd) else nlmixr2iovSdSd(.sd)
    },
    double(1)
  )
  .rows <- df[rep(1L, length(vars)), , drop = FALSE]
  .rows[] <- lapply(.rows, function(x) x[NA_integer_])
  rownames(.rows) <- vars
  .bck <- which(grepl("Back", names(.rows)))
  if (length(.bck) == 1L) {
    .rows[[.bck]] <- unname(.bt)
  }
  df <- rbind(df, .rows)
  if (is.data.frame(chr) && nrow(chr) > 0L) {
    .r <- chr[rep(1L, length(vars)), , drop = FALSE]
    .r[] <- lapply(.r, function(x) rep("", length(x)))
    rownames(.r) <- vars
    chr <- rbind(chr, .r)
  }
  assign("iovTwoLevelVars", vars, envir = env)
  list(df = df, chr = chr)
}

#' Fill the two-level IOV rows of the parameter tables from `$cov`
#'
#' The SE of the occasion SD, by the delta method on the `om.<iov>` row of the
#' installed covariance; NA when it has none.  Also puts the formatted row back
#' the way `.uiFinalizeIov()` lays it out (CV/SD under BSV), since regenerating
#' `$parFixed` from `$parFixedDf` loses that.
#'
#' @param env fit environment
#' @return nothing, called for side effects
#' @noRd
.iovTwoLevelSe <- function(env) {
  .vars <- get0("iovTwoLevelVars", envir = env, inherits = FALSE)
  .pf <- get0("parFixedDf", envir = env, inherits = FALSE)
  if (length(.vars) == 0L || !is.data.frame(.pf) || !all(.vars %in% rownames(.pf))) {
    return(invisible())
  }
  .cv <- env$cov
  .omN <- paste0("om.", .vars)
  .var <- rep(NA_real_, length(.vars))
  if (is.matrix(.cv) && !is.null(rownames(.cv))) {
    .w <- match(.omN, rownames(.cv))
    .var[!is.na(.w)] <- diag(.cv)[.w[!is.na(.w)]]
  }
  .ini <- env$ui$iniDf
  .psi <- vapply(
    .vars,
    function(.v) {
      .w <- which(.ini$name == .v & !is.na(.ini$neta1) & .ini$neta1 == .ini$neta2)
      if (length(.w) == 1L) .ini$est[.w] else NA_real_
    },
    double(1)
  )
  .se <- ifelse(
    is.finite(.var) & .var > 0 & is.finite(.psi) & .psi > 0,
    sqrt(pmax(.var, 0)) / (2 * sqrt(.psi)),
    NA_real_
  )
  .pf[.vars, "SE"] <- unname(.se)
  env$parFixedDf <- .pf
  .chr <- get0("parFixed", envir = env, inherits = FALSE)
  if (!is.data.frame(.chr) || !all(.vars %in% rownames(.chr))) {
    return(invisible())
  }
  .digits <- .parFixedSigdigTable(env)
  .bck <- which(startsWith(names(.chr), "Back"))
  .bsv <- which(startsWith(names(.chr), "BSV("))
  .bt <- .pf[.vars, which(startsWith(names(.pf), "Back"))[1]]
  .chr[.vars, "SE"] <- formatMinWidth(unname(.se), digits = .digits, naValue = "")
  .chr[.vars, .bck] <- ""
  if (length(.bsv) == 1L) {
    .chr[.vars, .bsv] <- formatMinWidth(unname(.bt), digits = .digits, naValue = "")
  }
  env$parFixed <- .chr
  invisible()
}

#' Keep the model an IOV fit estimated, for its tables
#'
#' Registered as the first post-final hook, before any finalizer restores the
#' user's model.  The fit's own tables come from the estimated (rewritten)
#' model, its thetas and its etas; `addTable()`, `addNpde()`, `addCwres()` and
#' `setOfv()` evaluate the same ones (`.iovTablesFit()`).
#'
#' @param ret fit object
#' @return `ret`
#' @noRd
#' @author Matthew L. Fidler
.nlmixr0iovKeepTables <- function(ret) {
  if (is.null(.uiIovEnv$ui) || !is.environment(ret$env)) {
    return(ret)
  }
  .env <- ret$env
  if (!is.data.frame(.env$ranef)) {
    return(ret)
  }
  .ui <- .env$ui
  .models <- mget(intersect(c("foceiModel", "saemModel"), ls(.env, all.names = TRUE)), envir = .env)
  .mu2Models <- NULL
  if (length(.muRefTrans$cur) > 0L) {
    # the tables read the user's covariates, as .uiFinalizeMu2hook() leaves the fit
    .ui <- .uiMu2Restore(rxode2::rxUiCompress(.ui))
    .mu2Models <- names(.models)
    .models <- list()
  }
  assign(
    "iovTables",
    list(
      ui = .ui,
      fixef = .env$fixef,
      ranef = .env$ranef,
      omega = .env$omega,
      models = .models,
      mu2Models = .mu2Models,
      # the columns the finalizers drop from, and rename in, the fit's table
      drop = .uiIovEnv$iovDrop,
      dropRx = !is.null(.uiIovEnv$iovCollapsed),
      rename = .uiIovEnv$iovVars
    ),
    envir = .env
  )
  ret
}

#' A fit's environment with the model it estimated, for its tables
#'
#' @param fit nlmixr2 fit with IOV
#' @param keep data columns the table keeps
#' @return a copy of the fit's environment with the estimated model, its
#'   compiled models, thetas, omega and etas of `.nlmixr0iovKeepTables()`
#' @noRd
#' @author Matthew L. Fidler
.iovTablesFit <- function(fit, keep = NULL) {
  .keep <- get0("iovTables", envir = fit$env, inherits = FALSE)
  if (is.null(.keep)) {
    stop("this IOV fit does not keep the model it estimated; refit it", call. = FALSE)
  }
  .env <- .cloneEnv(fit$env)
  # as the fit's environment is in its own table step
  class(.env) <- "nlmixr2FitCore"
  for (.n in c("ui", "fixef", "ranef", "omega")) {
    assign(.n, .keep[[.n]], envir = .env)
  }
  # these describe the user's model, or come from it
  .rm <- c(
    "iov",
    "iovNative",
    "iovTables",
    "dataSav",
    "idLvl",
    "covLvl",
    "model",
    "foceiModel",
    "saemModel",
    "mu2Models"
  )
  rm(list = intersect(.rm, ls(.env, all.names = TRUE)), envir = .env)
  list2env(.keep$models, envir = .env)
  if (length(.keep$mu2Models) > 0L) {
    assign("mu2Models", .keep$mu2Models, envir = .env)
  }
  # the estimated model's data, with the columns the table keeps
  .data <- new.env(parent = emptyenv())
  .data$table <- list(keep = setdiff(keep, "nlmixrRowNums"))
  .foceiPreProcessData(.env$origData, .data, rxode2::rxUiDecompress(.keep$ui), .env$control$rxControl)
  for (.n in c("dataSav", "idLvl", "covLvl")) {
    assign(.n, .data[[.n]], envir = .env)
  }
  .env
}

#' The etas of the model an IOV fit estimated, as an `etaMat`
#'
#' @param fit nlmixr2 fit with IOV
#' @return eta matrix in the estimated model's eta order
#' @noRd
#' @author Matthew L. Fidler
.iovTablesEtaMat <- function(fit) {
  .keep <- fit$env$iovTables
  .ini <- rxode2::rxUiDecompress(.keep$ui)$iniDf
  .eta <- as.matrix(.nmDropNonEtaCols(.keep$ranef))
  .eta[, .ini$name[which(.ini$neta1 == .ini$neta2)], drop = FALSE]
}

#' The table of an IOV fit's estimated model, as its finalizer leaves it
#'
#' @param df table from `.calcTables()` on `.iovTablesFit()`
#' @param fit nlmixr2 fit with IOV
#' @return `df` without the rewrite's occasion etas, with its occasion
#'   variables named as the user's
#' @noRd
#' @author Matthew L. Fidler
.iovTablesFinish <- function(df, fit) {
  .keep <- fit$env$iovTables
  .drop <- names(df) %in% .keep$drop
  if (.keep$dropRx) {
    .drop <- .drop | grepl("^rx[.]", names(df))
  }
  df <- df[, !.drop, drop = FALSE]
  .w <- which(names(df) %in% paste0(.keep$rename, ".rx"))
  names(df)[.w] <- sub("[.]rx$", "", names(df)[.w])
  df
}

preProcessHooksAdd(".nlmixr0preProcessAssertSameBlock", .nlmixr0preProcessAssertSameBlock)
preProcessHooksAdd(".uiApplyIov", .uiApplyIov)
postFinalObjectHooksAdd(".nlmixr0iovKeepTables", .nlmixr0iovKeepTables)
postFinalObjectHooksAdd(".uiFinalizeIov", .uiFinalizeIov)
