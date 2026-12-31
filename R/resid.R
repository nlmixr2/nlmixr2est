#' Get theta/eta parameters needed for residuals/shrinkage calculations
#'
#' @param fit focei style fit
#' @return list with rxode2 `params` datasets for `pred`/`ipred`, plus
#'   `eta.lst` (mean/sd/variance/kurtosis/skewness per ETA; more filled in
#'   later for shrinkage)
#' @author Matthew Fidler
#' @noRd

# Since it can be accessed by the object, simply export it
#' @rdname nmObjGet
#' @export
nmObjGet.foceiThetaEtaParameters <- function(x, ...) {
  .fit <- x[[1]]
  .etas <- .fit$ranef
  .thetas <- .fit$fixef
  .w <- which(names(.etas) %in% c("mixnum", "MIXEST"))
  if (length(.w) > 0L) {
    .etas <- .etas[, -.w, drop = FALSE]
  }
  .Call(`_nlmixr2est_nlmixr2Parameters`, .thetas, .etas)
}
#attr(nmObjGet.foceiThetaEtaParameters, "desc") <- "nmObjGet.foceiThetaEtaParameters"

#' This adjusts the names in the IPRED data frame to calculate censoring output correctly
#'
#' @param df ipred data frame
#'
#' @return ipred data frame with lower names dv, evid, cens, and limit
#'   in lower case (regardless of input)
#'
#' @author Matthew L. Fidler
#' @noRd
.residAdjustIpredNames <- function(df) {
  for (.v in c("dv", "evid", "cens", "limit")) {
    .w <- which(tolower(names(df)) == .v)
    if (length(.w) == 1L) {
      names(df)[.w] <- .v
    }
  }
  df
}


#' Whether a solved model has only `linCmt()` compartments
#'
#' @param state states of the solved model
#' @return `TRUE` when no state is an ODE of the model's own
#' @noRd
.onlyLinCmtStates <- function(state) {
  all(state[!startsWith(state, "rx__")] %in% c("depot", "central", "peripheral1", "peripheral2"))
}

#' The CMT number a solve reports for each endpoint
#'
#' rxode2 shifts a CMT past the model's own compartments over its sensitivity
#' states; one at or below them is reported as it is in the data.
#'
#' @param predDf the ui's `predDf`
#' @param state states of the solved model
#' @return integer vector in `predDf` order
#' @noRd
.endpointSolveCmt <- function(predDf, state) {
  .nSens <- sum(startsWith(state, "rx__sens_") | startsWith(state, "rx__carry_"))
  .cmt <- as.integer(predDf$cmt)
  ifelse(.cmt > length(state) - .nSens, .cmt + .nSens, .cmt)
}

#' Renumber the observations' CMT to their endpoint's place in the model
#'
#' `predDf$cmt` of a pure `linCmt()` model numbers the endpoints after
#' depot/central, but the solved model also has the peripheral compartments, so
#' an endpoint's CMT would be labeled with a peripheral or another endpoint
#' (#2343).
#'
#' @param df solved table frame
#' @param predDf the ui's `predDf`
#' @param model model `df` was solved with
#' @return `df` with CMT indexing `c(model$state, model$stateExtra)`
#' @noRd
.residEndpointCmt <- function(df, predDf, model) {
  .w <- which(tolower(names(df)) == "cmt")
  .state <- model$state
  if (length(.w) == 0L || is.null(predDf) || !.onlyLinCmtStates(.state)) {
    return(df)
  }
  .from <- .endpointSolveCmt(predDf, .state)
  .to <- match(as.character(predDf$cond), c(.state, model$stateExtra))
  if (anyNA(.to) || identical(.from, .to)) {
    return(df)
  }
  .obs <- if (is.null(df$evid)) rep(TRUE, nrow(df)) else df$evid %in% c(0L, 2L)
  for (.i in .w) {
    .new <- .to[match(as.integer(df[[.i]]), .from)]
    .fix <- .obs & !is.na(.new)
    df[[.i]][.fix] <- .new[.fix]
  }
  df
}

#' Solve making sure that ID is dropped
#'
#' This also suppresses the warning for id sorting
#' @param ... All parameters set to `rxode2::rxSolve()`
#' @param fit focei style fit
#' @return solved tataset
#' @author Matthew Fidler
#' @noRd
.foceiSolveWithId <- function(model, pars, ...) {
  .residIdDv(.rxSolveNonmem(model, .foceiParsForModel(model, pars), ..., warnIdSort = FALSE))
}

#' The table solve's parameters named as the model spells them
#'
#' The inner model of an adjoint fit is the adjoint model (`THETA_1_`, `ETA_1_`), the tables' parameters are named as
#' the inner model of any other fit (`THETA[1]`, `ETA[1]`).
#' @param model compiled model
#' @param pars named parameters (vector, list, data frame or matrix)
#' @return `pars` with the names the model declares
#' @noRd
.foceiParsForModel <- function(model, pars) {
  .mat <- is.matrix(pars)
  .n <- if (.mat) colnames(pars) else names(pars)
  if (is.null(.n) || !inherits(model, "rxode2")) {
    return(pars)
  }
  .p <- rxode2::rxModelVars(model)$params
  .u <- grepl("^(THETA|ETA)_[0-9]+_$", .p)
  if (!any(.u)) {
    return(pars)
  }
  .b <- sub("^(THETA|ETA)_([0-9]+)_$", "\\1[\\2]", .p[.u])
  .w <- match(.n, .b)
  .n[!is.na(.w)] <- .p[.u][.w[!is.na(.w)]]
  if (.mat) {
    colnames(pars) <- .n
  } else {
    names(pars) <- .n
  }
  pars
}

#' The ID and dv columns of a table solve
#'
#' rxSolve() drops the id column for a single subject; put an `ID` of 1 back
#' (also under `addDosing = TRUE`, where the frame starts at `evid`, not
#' `time`), and name the dv column `dv`.  Shared by the rxSolve() and pooled
#' table routes.
#'
#' @param ret solved frame
#' @return `ret` with those columns
#' @noRd
.residIdDv <- function(ret) {
  if (!any(tolower(names(ret)) == "id")) {
    ## For single subject ID is dropped.
    ret <- data.frame(ID = 1L, ret)
  }
  .w <- which(tolower(names(ret)) == "dv")
  names(ret)[.w] <- "dv"
  ret
}


#' Name of the ODE method a fit used
#'
#' `rxControl()` stores the method as rxode2's integer code.  Read the name
#' back from rxode2's own table (`odeMethodToInt(NULL)`) rather than a copy
#' of it here: a copy of only the first methods (`dop853`, `lsoda`,
#' `liblsoda`, `indLin`) turned any newer code (`cvode` is 21, `lsode` 106)
#' into a malformed factor, and the table step of the fit failed.
#'
#' @param method `fit$methodOde`, a name or rxode2's integer code
#' @return the method name
#' @author Matthew L. Fidler
#' @noRd
.residOdeMethodName <- function(method) {
  if (is.character(method)) {
    return(method)
  }
  .codes <- rxode2::odeMethodToInt(NULL)
  .name <- names(.codes)[match(as.integer(method), .codes)]
  if (length(.name) != 1L || is.na(.name)) {
    stop("unknown rxode2 ODE method code: ", paste(method, collapse = ", "), call. = FALSE)
  }
  .name
}

#' Build the ODE-method fallback list for a post-fit table/residual solve
#'
#' @param currentOdeMethod character ODE method the fit itself used
#'   (`fit$methodOde`, coerced to a name)
#' @return list of candidate `method=` values to try in order,
#'   `currentOdeMethod` first
#' @author Matthew Fidler
#' @noRd
.residOdeFallbackMethods <- function(currentOdeMethod) {
  allOdeMethods <- eval(formals(rxode2::rxSolve)$method)
  # Fallback ODE methods, see nlmixr2/nlmixr2est#254
  if (currentOdeMethod %in% "dop853") {
    allOdeMethods <- "liblsoda"
  } else if (currentOdeMethod %in% c("liblsoda", "lsoda")) {
    allOdeMethods <- "dop853"
  } # otherwise, use all the methods (nlmixr2/nlmixr2est#858 stopped excluding "indLin" here)
  append(
    list(currentOdeMethod),
    as.list(setdiff(allOdeMethods, currentOdeMethod))
  )
}

#' Covariate interpolation settings a fit was estimated with
#'
#' @param fit focei style fit
#' @return named list of the fit's `covsInterpolation` and
#'   `naInterpolation` (rxode2 integer codes; `NULL` when unset)
#' @author Matthew L. Fidler
#' @noRd
.residCovsInterpolation <- function(fit) {
  # the estimation control's own rxControl; $foceiControl can rewrite a
  # non-focei fit's control
  .rxControl <- fit$rxControl
  list(
    covsInterpolation = .rxControl$covsInterpolation,
    naInterpolation = .rxControl$naInterpolation,
    # PK-type statements read the record time (#1167); NULL unless set, since
    # an rxode2 without rxControl(nonmem=) rejects the argument
    nonmem = if (isTRUE(.rxControl$nonmem)) TRUE
  )
}

#' `rxode2::rxSolve()` that passes `nonmem = TRUE` only when it is set
#'
#' @param ... passed to `rxode2::rxSolve()`
#' @param nonmem `TRUE` to solve with `rxControl(nonmem = TRUE)`; `NULL`
#'   or `FALSE` leaves it out (older rxode2 does not know the argument)
#' @return solved data
#' @noRd
.rxSolveNonmem <- function(..., nonmem = NULL) {
  if (isTRUE(nonmem)) {
    return(rxode2::rxSolve(..., nonmem = TRUE))
  }
  rxode2::rxSolve(...)
}

#' Each subject's mixture assignment for a table solve (`iCov`)
#'
#' A mixture fit keeps the assignments in its environment (`mixIcov`); rxode2
#' reads them into each subject's mixest.  `ID` is the subject index
#' `fit$dataSav` is solved with: output creation may already have re-leveled it
#' to a factor labeled with the original IDs, so the factor's codes are taken,
#' never its labels.
#'
#' @param fit focei style fit (or its environment)
#' @return the iCov data frame, or `NULL` when the fit has none
#' @noRd
.residMixIcov <- function(fit) {
  .env <- fit
  if (!is.environment(.env) && is.environment(fit$env)) {
    .env <- fit$env
  }
  if (!is.environment(.env) || !exists("mixIcov", envir = .env, inherits = FALSE)) {
    return(NULL)
  }
  .iCov <- get("mixIcov", envir = .env, inherits = FALSE)
  if (!is.null(.iCov) && !is.null(.iCov$ID)) {
    .iCov$ID <- as.integer(.iCov$ID)
    if (anyNA(.iCov$ID)) .iCov <- NULL
  }
  .iCov
}

#' Whether a table solve can pass the mixture assignments
#'
#' An rxode2 without nlmixr2/rxode2#1358 does not reject the iCov, it never
#' reads a mixture out of a model whose mix() symengine expanded away: nothing
#' errors, so this says so, or mixest/mixnum and everything mix() feeds would
#' silently read 0.
#'
#' @param fit focei style fit
#' @param models the models the solve uses
#' @return environment: `iCov` and `ok` (pass it), shared by the solves so a
#'   rejected iCov is not tried again
#' @noRd
.residMixIcovState <- function(fit, models) {
  .st <- new.env(parent = emptyenv())
  .st$iCov <- .residMixIcov(fit)
  .st$ok <- !is.null(.st$iCov)
  if (.st$ok) {
    for (.m in models) {
      .flags <- try(rxode2::rxModelVars(.m)$flags, silent = TRUE)
      if (!inherits(.flags, "try-error") && !is.null(.flags) && "mix" %in% names(.flags) && .flags[["mix"]] == 0L) {
        warning("mixture not passed to table; mixest/mixnum read 0", call. = FALSE)
        .st$ok <- FALSE
        break
      }
    }
  }
  .st
}

#' Run a table solve with the mixture assignments
#'
#' An rxode2 that predates per-individual mixest for an expanded mix() rejects
#' the iCov (an older one overran its covariate list, SET_VECTOR_ELT, when an
#' iCov mixest came with another covariate); then the solve is repeated without
#' it, and says so.
#'
#' @param state `.residMixIcovState()`
#' @param solve `function(iCov)` running the solve
#' @return the solve's value
#' @noRd
.residMixIcovSolve <- function(state, solve) {
  if (!state$ok) {
    return(solve(NULL))
  }
  tryCatch(solve(state$iCov), error = function(e) {
    if (!grepl("iCov|mixest|mixunif|time.varying|SET_VECTOR_ELT", conditionMessage(e), ignore.case = TRUE)) {
      stop(e)
    }
    state$ok <- FALSE
    warning("mixture not passed to table; mixest/mixnum read 0", call. = FALSE)
    solve(NULL)
  })
}

#' Which rows of a table solve are mtime() records
#'
#' mtime() records are model output, not data (#919): the solve emits one extra
#' row per subject per mtime, which is not an observation and has no source row
#' in the input dataset, so it would land in the fit table as a DV=NA row.  Only
#' looked for when the solved model actually declares an mtime.  Shared by the
#' rxSolve() and pooled table routes.
#'
#' @param res solved frame
#' @param model the model it was solved with
#' @return logical, `TRUE` for the rows to drop (`NULL` for none)
#' @noRd
.residMtimeRows <- function(res, model) {
  .hasMtime <- tryCatch(rxode2::rxModelVars(model)$nMtime > 0L, error = function(e) FALSE)
  if (!isTRUE(.hasMtime)) {
    return(NULL)
  }
  .evidW <- which(tolower(names(res)) == "evid")
  if (length(.evidW) == 1L) {
    # addDosing: dose rows are in the output, so the EVID is too -- use it.
    .ev <- res[[.evidW]]
    .drop <- !is.na(.ev) & .ev >= 10 & .ev <= 99
  } else if (!is.null(res$nlmixrRowNums)) {
    # No EVID column means dose rows were left out, so the only rows with no
    # source row left are the mtime ones.  Do NOT use this when doses are kept:
    # an ADDL-expanded dose also has no source row and must stay.
    .drop <- is.na(res$nlmixrRowNums)
  } else {
    return(NULL)
  }
  if (!any(.drop)) {
    return(NULL)
  }
  .drop
}

#' Drop a table solve's mtime() records (`.residMtimeRows()`)
#'
#' @inheritParams .residMtimeRows
#' @return `res` without them
#' @noRd
.residDropMtimeRows <- function(res, model) {
  .drop <- .residMtimeRows(res, model)
  if (is.null(.drop)) {
    return(res)
  }
  res <- res[!.drop, , drop = FALSE]
  rownames(res) <- NULL
  res
}

#' Solve a table model, loosening tolerances and switching ODE method on failure
#'
#' A solve fails when any `rx_pred_` is `NA`; it is then repeated with
#' atol/rtol multiplied by `odeRecalcFactor` (up to `stickyRecalcN` times,
#' capped at `maxAtolRtolFactor`), then with the next method of
#' `.residOdeFallbackMethods()`.  Shared by the rxSolve() and pooled routes.
#'
#' @param fit focei style fit
#' @param what what is solved, for the warning
#' @param solveOnce `function(method, atol, rtol)` returning the solve
#' @param predOf `function(res)` returning its `rx_pred_`
#' @return the solve
#' @author Matthew L. Fidler
#' @noRd
.residSolveWithFallback <- function(fit, what, solveOnce, predOf = function(x) x$rx_pred_) {
  currentOdeMethod <- .residOdeMethodName(fit$methodOde)
  odeMethods <- .residOdeFallbackMethods(currentOdeMethod)
  failedMethods <- character()
  isFirstFit <- TRUE
  recalc <- TRUE
  maxAtolRtol <- fit$foceiControl$rxControl$maxAtolRtolFactor
  recalcFactor <- fit$foceiControl$odeRecalcFactor
  while (recalc && length(odeMethods) > 0) {
    recalcN <- 0
    currentOdeMethod <- odeMethods[[1]]
    odeMethods <- odeMethods[-1]
    .atol <- fit$atol[1]
    .rtol <- fit$rtol[1]
    while (recalc && recalcN < fit$foceiControl$stickyRecalcN) {
      .res <- solveOnce(currentOdeMethod, .atol, .rtol)
      # the two options make a solve fail on purpose, to test this loop
      recalc <- any(is.na(predOf(.res))) ||
        currentOdeMethod %in% getOption("nlmixr2.tableFailMethods", character(0)) ||
        .atol <= getOption("nlmixr2.tableFailAtol", -Inf)
      recalcN <- recalcN + 1
      if (recalc) {
        .atol <- min(.atol * recalcFactor, maxAtolRtol)
        .rtol <- min(.rtol * recalcFactor, maxAtolRtol)
        if (.atol == maxAtolRtol && .rtol == maxAtolRtol) {
          recalcN <- fit$foceiControl$stickyRecalcN + 1
        }
      }
    }
    if (recalc) {
      failedMethods <- c(failedMethods, currentOdeMethod)
    }
    if (isFirstFit) {
      isFirstFit <- FALSE
      .resFirst <- .res
    }
  }
  if (recalc) {
    .res <- .resFirst
    warning(
      "Problems solving ",
      what,
      " with ",
      paste(failedMethods, collapse = ", "),
      ", returning results from the first method"
    )
  } else if (length(failedMethods) > 0) {
    warning(
      "Problems solving ",
      what,
      " with ",
      paste(failedMethods, collapse = ", "),
      ", returning results from ",
      currentOdeMethod
    )
  }
  .res
}

#' Solve for pred/ipred types of calculations (including residuals)
#'
#' @param fit focei style fit
#' @param model rxode2 model
#' @param pars parameters to solve
#' @param keep vector of columns to keep
#' @param what string of what type of calculation is being performed
#' @inheritParams rxode2::rxSolve
#' @return Solved rxode2 data
#' @author Matthew Fidler
#' @noRd
.foceiSolvePars <- function(
  fit,
  model,
  pars = NULL,
  returnType = "data.frame",
  keep = NULL,
  what = "pred",
  addDosing = FALSE,
  subsetNonmem = TRUE,
  addCov = FALSE
) {
  if (is.null(model)) {
    stop("cannot solve with `model` NULL", call. = FALSE)
  }
  keep <- unique(c(keep, "nlmixrRowNums"))
  .tolFactor <- fit$env$tolFactor
  # the table must interpolate covariates the way the fit did (#1137)
  .covsi <- .residCovsInterpolation(fit)
  # mixture models solve with each subject's mixture assignment (iCov)
  .mix <- .residMixIcovState(fit, list(model))
  .solveOnce <- function(method, atol, rtol) {
    .res <- .residMixIcovSolve(.mix, function(iCov) {
      .foceiSolveWithId(
        model,
        pars,
        fit$dataSav,
        returnType = returnType,
        atol = atol,
        rtol = rtol,
        maxsteps = fit$maxstepsOde,
        hmin = fit$hmin,
        hmax = fit$hmax,
        hini = fit$hini,
        maxordn = fit$maxordn,
        maxords = fit$maxords,
        method = rxode2::odeMethodToInt(method),
        tolFactor = .tolFactor,
        covsInterpolation = .covsi$covsInterpolation,
        naInterpolation = .covsi$naInterpolation,
        nonmem = .covsi$nonmem,
        iCov = iCov,
        keep = keep,
        addDosing = addDosing,
        subsetNonmem = subsetNonmem,
        addCov = addCov
      )
    })
    rxode2::rxSolveFree()
    .res
  }
  .res <- .residSolveWithFallback(fit, what, .solveOnce)
  .residDropMtimeRows(.res, model)
}

#' Create a ipred/pred list from the focei style model
#'
#' @param fit focei style fit
#' @param thetaEtaParameters Theta/eta parameter list generated from `nmObjGet.foceiThetaEtaParameters()`
#' @param predOnly Pred Only for .ipred model (useful for mean/population models)
#' @inheritParams rxode2::rxSolve
#' @return list with ipred and pred datasets
#' @author Matthew Fidler
#' @noRd
.foceiPredIpredList <- function(
  fit,
  data = fit$dataSav,
  thetaEtaParameters = fit$foceiThetaEtaParameters,
  keep = NULL,
  predOnly = is.null(fit$innerModel),
  addDosing = FALSE,
  subsetNonmem = TRUE
) {
  keep <- unique(c(keep, "nlmixrRowNums"))
  if (!predOnly && is.null(fit$innerModel)) {
    # Add inner problem calculation for cwres calculation
    fit$innerModelForce
  }
  .keep <- keep
  .names <- names(data)
  .lowerNames <- tolower(.names)
  for (.n in c("dv", "cens", "limit")) {
    .w <- which(.lowerNames == .n)
    if (length(.w) == 1L) .keep <- c(.keep, .names[.w])
  }
  .keep <- unique(.keep)
  .ipredModel <- fit$innerModel
  if (is.null(.ipredModel)) {
    predOnly <- TRUE
  }
  .pooled <- .tablePoolPredIpredList(fit, thetaEtaParameters, .keep, predOnly, addDosing, subsetNonmem)
  if (!is.null(.pooled)) {
    return(.pooled)
  }
  if (predOnly) {
    # Use predOnlyModel (which outputs the user-defined lhs like ka/cl/v and
    # tad/dosenum) instead of ipredModel (only rx_pred_/rx_r_ + sensitivities).
    # This keeps the output columns consistent with the cwres=TRUE path, which
    # solves predOnlyModel for these display columns; see nlmixr2/nlmixr2est#497.
    .ipredModel <- fit$predOnlyModel
  }
  .ret <- list(
    ipred = .residAdjustIpredNames(
      .foceiSolvePars(
        fit,
        .ipredModel,
        thetaEtaParameters$ipred,
        returnType = "data.frame.TBS",
        keep = .keep,
        what = "ipred",
        addDosing = addDosing,
        subsetNonmem = subsetNonmem,
        addCov = predOnly
      )
    ),
    pred = .foceiSolvePars(
      fit,
      .ipredModel,
      thetaEtaParameters$pred,
      returnType = "data.frame",
      what = "pred",
      addDosing = addDosing,
      subsetNonmem = subsetNonmem
    ),
    etaLst = thetaEtaParameters$eta.lst
  )
  if (!predOnly) {
    .ret <- c(
      .ret,
      list(
        predOnly = .foceiSolvePars(
          fit,
          fit$predOnlyModel,
          thetaEtaParameters$ipred,
          returnType = "data.frame",
          keep = .keep,
          what = "ebe",
          addDosing = addDosing,
          subsetNonmem = subsetNonmem,
          addCov = TRUE
        )
      )
    )
  }
  .ret
}

.getRelevantLhs <- function(fit, keep = NULL, ipred = NULL) {
  .ret <- setdiff(fit$predOnlyModel$lhs, fit$ui$ini$name)
  .w <- which(regexpr("^rx", .ret) == -1)
  .ret <- unique(c(.ret[.w], keep))
  if (any(.ret == "tad")) {
    if (all(is.na(ipred$tad))) {
      .ret <- setdiff(.ret, c("tad", "dosenum"))
    }
  }
  .ret
}

#' The simulated rows of the subjects the fit estimated
#'
#' The NPDE simulation solves the fit's original data, so a subject with no
#' observation, which the fit dropped, is in it; its rows would misalign every
#' later subject's against the fit's observations.
#'
#' @param sim `vpcSim()` result, whose `id` is the original subject label
#' @param idLvl the fit's subject labels
#' @param nobs the number of observations the NPDE is computed for
#' @return `sim` without the subjects the fit did not estimate
#' @noRd
#' @author Matthew L. Fidler
.npdeSimFitSubjects <- function(sim, idLvl, nobs) {
  .keep <- as.character(sim$id) %in% as.character(idLvl)
  if (!all(.keep)) {
    sim <- sim[.keep, , drop = FALSE]
  }
  .perSim <- sum(sim$sim.id == sim$sim.id[1])
  if (.perSim != nobs) {
    stop("the NPDE simulation has ", .perSim, " observations per sample, but the fit has ", nobs, call. = FALSE)
  }
  sim
}

.calcCwres0 <- function(
  fit,
  data = fit$dataSav,
  thetaEtaParameters = fit$foceiThetaEtaParameters,
  table = tableControl(),
  dv = NULL,
  predOnly = FALSE,
  addDosing = FALSE,
  subsetNonmem = TRUE,
  keep = NULL,
  npde = FALSE,
  .prdLst
) {
  assertNlmixrFit(fit)
  checkmate::assertDataFrame(data)
  checkmate::assertLogical(predOnly, len = 1, any.missing = FALSE)
  checkmate::assertLogical(addDosing, len = 1, any.missing = FALSE)
  checkmate::assertLogical(subsetNonmem, len = 1, any.missing = FALSE)
  checkmate::assertLogical(npde, len = 1, any.missing = FALSE)
  keep <- unique(c(keep, "nlmixrRowNums"))
  # npde's DV (censored rows imputed) arrives as a one-column matrix
  if (!is.numeric(dv)) {
    dv <- .prdLst$ipred$dv
    table$doSim <- TRUE
  } else {
    dv <- as.vector(dv)
    table$doSim <- FALSE
  }

  if (npde) {
    .ni <- fit$dataNormInfo
    # the npde compares observations only; addDosing just adds display rows,
    # so it must not change the simulations
    .sim <- vpcSim(fit, n = table$nsim, seed = table$seed, addDosing = FALSE, subsetNonmem = subsetNonmem)
    .w <- which(names(.sim) == "ipred")
    if (length(.w) == 1) {
      .sim <- .sim[, -.w]
    }
    .w <- which(names(.sim) == "sim")
    .n0 <- c(names(.sim)[seq_len(.w)], "rxLambda", "rxYj", "rxLow", "rxHi")
    .sim <- .sim[, .n0]
    .ipred <- .prdLst$ipred
    .ipred <- .ipred[.ipred$nlmixrRowNums %in% .ni$nlmixrRowNums, ]
    if (addDosing && !is.null(.ipred$evid)) {
      # the rows of the same table without dosing rows, which the simulation has
      .ipred <- .ipred[.ipred$evid %in% c(0L, 2L), ]
    }
    .ipred <- .ipred[order(.ipred$nlmixrRowNums), ]
    .sim <- .npdeSimFitSubjects(.sim, fit$idLvl, nrow(.ipred))
    .ret <- .Call(`_nlmixr2est_npdeCalc`, .sim, .ipred$dv, .ipred$evid, .ipred$cens, .ipred$limit, table)
    # back onto the table's rows, in their order; a row with no observation
    # (a dose under addDosing) gets NA.  merge() re-sorted by row number and
    # multiplied the rows sharing one, so dosing tables came out misaligned.
    .idx <- match(.prdLst$ipred$nlmixrRowNums, .ipred$nlmixrRowNums)
    .ret2 <- .ret[[2]][.idx, , drop = FALSE]
    rownames(.ret2) <- NULL
    .ret1 <- as.matrix(.ret[[1]])[.idx, , drop = FALSE]
    list(.ret1, .ret2)
  } else {
    if (predOnly) {
      .prdLst$ipred <- .residEndpointCmt(.prdLst$ipred, fit$ui$predDf, fit$predOnlyModel)
      .state <- c(fit$predOnlyModel$state, fit$predOnlyModel$stateExtra)
      .lhs <- setdiff(unique(.getRelevantLhs(fit, keep, .prdLst$ipred)), .state)
      .params <- setdiff(intersect(names(fit$dataSav), fit$predOnlyModel$params), c("CMT", "cmt", "Cmt", .state, .lhs))
      .ret <- .Call(
        `_nlmixr2est_resCalc`,
        .prdLst,
        fit$omega,
        fit$eta,
        dv,
        .prdLst$ipred$evid,
        .prdLst$ipred$cens,
        .prdLst$ipred$limit,
        .lhs,
        .state,
        .params,
        fit$IDlabel,
        table
      )
    } else {
      .prdLst$predOnly <- .residEndpointCmt(.prdLst$predOnly, fit$ui$predDf, fit$predOnlyModel)
      .state <- c(fit$predOnlyModel$state, fit$predOnlyModel$stateExtra)
      .lhs <- setdiff(unique(.getRelevantLhs(fit, keep, .prdLst$predOnly)), .state)
      .params <- setdiff(intersect(names(fit$dataSav), fit$predOnlyModel$params), c("CMT", "cmt", "Cmt", .state, .lhs))
      .ret <- .Call(
        `_nlmixr2est_cwresCalc`,
        .prdLst,
        fit$omega,
        fit$eta,
        dv,
        .prdLst$ipred$evid,
        .prdLst$ipred$cens,
        .prdLst$ipred$limit,
        .lhs,
        .state,
        .params,
        fit$IDlabel,
        table
      )
    }
    if (!table$doSim) {
      .ret[[3]] <- .residCensLimits(.ret[[3]], dv, .prdLst$ipred)
    }
    .ret
  }
}

#' Put the censoring limits back to the data's DV
#'
#' The residual pass takes a censored row's LOQ limit from the DV it is given,
#' which is npde's imputed value when one is handed on.
#'
#' @param df residual table with `lowerLim`/`upperLim` columns
#' @param dv DV the residuals were computed from
#' @param ipred predictions holding the data's `dv` and `cens`
#' @return `df` with the limits taken from the data's DV
#' @noRd
.residCensLimits <- function(df, dv, ipred) {
  if (is.null(df$upperLim) || is.null(ipred$cens)) {
    return(df)
  }
  .w <- which(ipred$cens == 1 & df$upperLim == dv)
  df$upperLim[.w] <- ipred$dv[.w]
  .w <- which(ipred$cens == -1 & df$lowerLim == dv)
  df$lowerLim[.w] <- ipred$dv[.w]
  df
}

.calcCwres <- function(
  fit,
  data = fit$dataSav,
  thetaEtaParameters = fit$foceiThetaEtaParameters,
  table = tableControl(),
  dv = NULL,
  predOnly = TRUE,
  addDosing = FALSE,
  subsetNonmem = TRUE,
  keep = NULL,
  npde = FALSE,
  .prdLst = NULL
) {
  if (!inherits(table, "tableControl")) {
    table <- do.call(tableControl, table)
  }
  keep <- unique(c(keep, "nlmixrRowNums"))
  if (is.null(.prdLst)) {
    .prdLst <- .foceiPredIpredList(
      fit,
      data = data,
      keep = keep,
      thetaEtaParameters = thetaEtaParameters,
      predOnly = predOnly,
      addDosing = addDosing,
      subsetNonmem = subsetNonmem
    )
  }
  ## Split out so that .prdLst can be shared between npde/cwres npde/res
  .ret <- .calcCwres0(
    fit,
    data,
    thetaEtaParameters,
    table,
    dv = dv,
    predOnly,
    addDosing,
    subsetNonmem,
    keep,
    npde,
    .prdLst = .prdLst
  )
  .dups <- which(duplicated(names(.ret)))
  if (length(.dups) > 0) {
    warning("some duplicate columns were dropped", call. = FALSE)
    .ret <- .ret[, -.dups]
  }
  .ret
}

.calcNpde <- function(..., npde = TRUE, predOnly = TRUE) {
  .calcCwres(..., npde = npde, predOnly = predOnly)
}

.calcIres <- function(
  fit,
  data = fit$dataSav,
  table = tableControl(),
  dv = NULL,
  addDosing = FALSE,
  subsetNonmem = TRUE,
  keep = NULL
) {
  keep <- unique(c(keep, "nlmixrRowNums"))
  if (!inherits(table, "tableControl")) {
    table <- do.call(tableControl, table)
  }
  .keep <- keep
  .names <- names(data)
  .lowerNames <- tolower(.names)
  for (.n in c("dv", "cens", "limit")) {
    .w <- which(.lowerNames == .n)
    if (length(.w) == 1L) .keep <- c(.keep, .names[.w])
  }
  .thetas <- fit$fixef
  names(.thetas) <- paste0("THETA[", seq_along(.thetas), "]")
  .eta <- fit$eta
  if (inherits(.eta, "data.frame")) {
    .n <- length(.eta) - 1
    .thetas <- c(.thetas, setNames(rep(0, .n), paste0("ETA[", seq_len(.n), "]")))
  }
  .pars <- fit$ipredModel$params
  .cmt <- which(tolower(.pars) == "cmt")
  if (length(.cmt) == 1) {
    .cmt <- .pars[.cmt]
    .keep <- c(.cmt, .keep)
  }
  .ipred <- .residAdjustIpredNames(.foceiSolvePars(
    fit,
    fit$ipredModel,
    .thetas,
    returnType = "data.frame.TBS",
    keep = .keep,
    what = "ipred",
    addDosing = addDosing,
    subsetNonmem = subsetNonmem
  ))
  if (!inherits(dv, "numeric")) {
    dv <- .ipred$dv
    table$doSim <- TRUE
  } else {
    table$doSim <- FALSE
  }
  .ipred <- .residEndpointCmt(.ipred, fit$ui$predDf, fit$ipredModel)
  .state <- c(fit$ipredModel$state, fit$ipredModel$stateExtra)
  .lhs <- setdiff(unique(.getRelevantLhs(fit, keep, .ipred)), .state)
  .params <- setdiff(intersect(names(fit$dataSav), fit$ipredModel$params), c("CMT", "cmt", "Cmt", .state, .lhs))
  .ret <- .Call(
    `_nlmixr2est_iresCalc`,
    .ipred,
    dv,
    .ipred$evid,
    .ipred$cens,
    .ipred$limit,
    .lhs,
    .state,
    .params,
    fit$IDlabel,
    table
  )
  .dups <- which(duplicated(names(.ret)))
  if (length(.dups) > 0) {
    warning("some duplicate columns were dropped", call. = FALSE)
    .ret <- .ret[, -.dups]
  }
  .addLevels(fit, .ret)
}

#' Add factor levels to data based on fit object
#'
#' @param fit A list with a `ui` element containing `levels` to apply.
#' @param data A data frame to modify.
#' @return Data frame with the specified variables converted to factors;
#'   out-of-range values become `NA`.
#' @author Matthew L. Fidler
#' @noRd
.addLevels <- function(fit, data) {
  .levels <- fit$ui$levels
  if (!is.null(.levels)) {
    for (i in seq_along(.levels)) {
      .cur <- .levels[[i]] # levels() expression
      .var <- deparse1(.cur[[2]][[2]]) # levels variable name
      .w <- which(names(data) == .var) # does an output var match?
      if (length(.w) == 1) {
        # convert to factor
        data[[.var]] <- as.integer(data[[.var]])
        .w <- which(data[[.var]] < 1L)
        data[[.var]][.w] <- NA_integer_
        .lvls <- eval(.cur[[3]])
        .w <- which(data[[.var]] > length(.lvls))
        data[[.var]][.w] <- NA_integer_
        attr(data[[.var]], "levels") <- .lvls
        attr(data[[.var]], "class") <- "factor"
      }
    }
  }
  data
}

#' Does the fit already report a calculated focei-family objective function?
#'
#' `addCwres()` attaches the CWRES columns together with the objective function
#' row it calculates ("FOCEi", or "FOCE"/"lFOCEi" for `focei=FALSE`) and cannot
#' add a row the fit already has, so a fit reporting one has to calculate CWRES
#' in its own table step.  An uncalculated (NA) objective function is replaced
#' rather than appended, so it does not count.
#'
#' @param fit fit environment
#' @return `TRUE` when `addCwres()` could not add CWRES to this fit later
#' @author Matthew L. Fidler
#' @noRd
.foceiObjfWithoutCwres <- function(fit) {
  # read the fit environment directly; the `$` fallback for a name the
  # environment does not have re-derives it from the ui, which is not free
  .objDf <- if (is.environment(fit)) {
    if (exists("objDf", envir = fit, inherits = FALSE)) {
      get("objDf", envir = fit, inherits = FALSE)
    } else {
      NULL
    }
  } else {
    fit$objDf
  }
  if (!is.data.frame(.objDf)) {
    return(FALSE)
  }
  if (!any(rownames(.objDf) %in% c("FOCEi", "lFOCEi", "FOCE"))) {
    return(FALSE)
  }
  any(!is.na(.objDf$OBJF))
}

.calcTables <- function(
  fit,
  data = fit$dataSav,
  thetaEtaParameters = fit$foceiThetaEtaParameters,
  table = tableControl(),
  keep = NULL
) {
  keep <- unique(c(keep, "nlmixrRowNums"))

  if (!inherits(table, "tableControl")) {
    table <- do.call(tableControl, table)
  }
  if (is.null(table$cwres)) {
    table$cwres <- !is.null(fit$innerModel) || .foceiObjfWithoutCwres(fit)
  }
  if (table$cwres) {
    fit$innerModelForce
  }
  if (is.null(table$npde)) {
    table$npde <- FALSE
  }
  .predOnly <- !table$cwres
  .censMethod <- table$censMethod
  .ret <- vector("list", 2)
  .thetaEtaParameters <- fit$foceiThetaEtaParameters
  .prdLst <- .foceiPredIpredList(
    fit,
    data = fit$dataSav,
    keep = keep,
    thetaEtaParameters = .thetaEtaParameters,
    predOnly = .predOnly,
    addDosing = table$addDosing,
    subsetNonmem = table$subsetNonmem
  )
  if (.censMethod %in% c(2L, 6L)) {
    if (!table$npde) {
      warning("censoring method requires npde, adding npde", call. = FALSE)
      table$npde <- TRUE
    }
    .npde1 <- TRUE
    .npde2 <- FALSE
  } else {
    .npde1 <- FALSE
    .npde2 <- TRUE
  }
  if ((.npde1 && table$npde) || !.npde1) {
    .ret[[1]] <- .calcCwres(
      fit,
      data = fit$dataSav,
      thetaEtaParameters = .thetaEtaParameters,
      table = table,
      predOnly = .predOnly,
      addDosing = table$addDosing,
      subsetNonmem = table$subsetNonmem,
      keep = keep,
      .prdLst = .prdLst,
      npde = .npde1
    )
  }
  if ((.npde2 && table$npde) || !.npde2) {
    .ret[[2]] <- .calcCwres(
      fit,
      data = fit$dataSav,
      thetaEtaParameters = .thetaEtaParameters,
      table = table,
      dv = .ret[[1]][[1]],
      predOnly = .predOnly,
      addDosing = table$addDosing,
      subsetNonmem = table$subsetNonmem,
      keep = keep,
      .prdLst = .prdLst,
      npde = .npde2
    )
  }
  .ret <- .Call(`_nlmixr2est_popResFinal`, .ret)
  .dups <- which(duplicated(names(.ret)))
  if (length(.dups) > 0) {
    warning("some duplicate columns were dropped", call. = FALSE)
    .ret <- .ret[, -.dups]
  }
  .ret[[1]] <- .addLevels(fit, .ret[[1]])
  .ret[[1]] <- .addMixestColumn(fit, .ret[[1]])
  .ret
}

#' Add the fitted mixture component per subject as a `mixest` column
#'
#' @param fit nlmixr2 fit environment
#' @param df output table with an `ID` column
#' @return `df`, with `mixest` added when the fit is a mixture fit
#' @noRd
.addMixestColumn <- function(fit, df) {
  .env <- fit
  if (!is.environment(.env) && is.environment(fit$env)) {
    .env <- fit$env
  }
  if (
    !is.environment(.env) ||
      !exists("mixNum", envir = .env, inherits = FALSE) ||
      is.null(df$ID) ||
      "mixest" %in% names(df)
  ) {
    return(df)
  }
  .mn <- get("mixNum", envir = .env, inherits = FALSE)
  if (!is.data.frame(.mn) || is.null(.mn$ID) || is.null(.mn$mixnum)) {
    return(df)
  }
  # both IDs are the solve's subject index here (a factor's codes, if releveled)
  df$mixest <- as.integer(.mn$mixnum)[match(as.integer(df$ID), as.integer(.mn$ID))]
  df
}

#' Re-insert subjects dropped during preprocessing into an output table
#'
#' Adds subjects dropped by `.foceiPreProcessData()` back into the table with a population `PRED`
#' and NA individual columns.
#'
#' @param df assembled output data.frame (one row per output record for the
#'   subjects that were estimated)
#' @param object the nlmixr2 fit object
#' @param table the `tableControl()` list
#' @return `df` with the dropped subjects re-inserted (population `PRED`, NA
#'   individual columns), `ID` factor extended to the full `origData` levels, and
#'   rows re-sorted by ID/TIME.  Unchanged when nothing was dropped.
#' @author Matthew L. Fidler
#' @noRd
.reinsertNoObsSubjects <- function(df, object, table) {
  .orig <- object$origData
  if (is.null(.orig) || is.null(.orig$ID) || is.null(df$ID)) {
    return(df)
  }
  # normalize origData names to match the output table (uppercase except covariates)
  .cov <- tryCatch(object$ui$covariates, error = function(e) character(0))
  names(.orig) <- .nmUpcaseNonCov(names(.orig), .cov)
  .have <- levels(df$ID)
  if (is.null(.have)) {
    .have <- unique(as.character(df$ID))
  }
  .full <- unique(as.character(.orig$ID))
  .miss <- setdiff(.full, .have)
  if (length(.miss) == 0L) {
    return(df)
  }
  .rows <- .orig[as.character(.orig$ID) %in% .miss, , drop = FALSE]
  # only observation/other records (EVID 0 or 2), plus dosing if addDosing is requested
  if (!is.null(.rows$EVID) && !isTRUE(table$addDosing)) {
    .rows <- .rows[.rows$EVID %in% c(0, 2), , drop = FALSE]
  }
  if (nrow(.rows) == 0L) {
    return(df)
  }
  # NA rows with output column types, filled from origData below
  .add <- df[rep(1L, nrow(.rows)), , drop = FALSE]
  for (.cn in names(.add)) {
    .add[[.cn]][] <- NA
  }
  for (.cn in intersect(names(.add), names(.rows))) {
    if (.cn == "ID") {
      next
    }
    if (is.factor(df[[.cn]])) {
      .add[[.cn]] <- factor(as.character(.rows[[.cn]]), levels = levels(df[[.cn]]))
    } else {
      .add[[.cn]] <- as.vector(.rows[[.cn]])
    }
  }
  .add <- .fillNoObsPred(.add, .rows, object, table)
  # rebuild ID factor on both halves with the full origData level order for rbind
  .add$ID <- factor(as.character(.rows$ID), levels = .full)
  df$ID <- factor(as.character(df$ID), levels = .full)
  .out <- rbind(df, .add)
  .out <- .out[order(as.integer(.out$ID), .out$TIME), , drop = FALSE]
  rownames(.out) <- NULL
  .out
}
#' Fill the population PRED column for re-inserted no-observation subjects
#'
#' Solves at the population estimates (eta = 0) and writes `PRED` into `add`; best-effort, leaves `PRED` NA on failure.
#'
#' @param add the NA-filled re-insertion rows (output-table columns)
#' @param rows the matching origData records for the dropped subjects
#' @param object the nlmixr2 fit object
#' @param table the `tableControl()` list
#' @return `add` with `PRED` filled where it could be solved
#' @author Matthew L. Fidler
#' @noRd
.fillNoObsPred <- function(add, rows, object, table) {
  if (!("PRED" %in% names(add)) || is.null(rows$ID) || is.null(rows$TIME)) {
    return(add)
  }
  .orig <- object$origData
  if (is.null(.orig) || is.null(.orig$ID)) {
    return(add)
  }
  .cov <- tryCatch(object$ui$covariates, error = function(e) character(0))
  names(.orig) <- .nmUpcaseNonCov(names(.orig), .cov)
  .dvCol <- which(names(.orig) == "DV")
  # solve one subject at a time to align rows by order and avoid ID renumbering;
  # dummy DV avoids the predict run dropping these subjects again
  for (.id in unique(as.character(rows$ID))) {
    .subj <- .orig[as.character(.orig$ID) == .id, , drop = FALSE]
    if (length(.dvCol) == 1L) {
      .subj[[.dvCol]][is.na(.subj[[.dvCol]])] <- 0
    }
    .p <- tryCatch(
      suppressMessages(suppressWarnings(
        as.data.frame(stats::predict(object, newdata = .subj, level = "population"))
      )),
      error = function(e) NULL
    )
    if (is.null(.p)) {
      next
    }
    .pc <- which(tolower(names(.p)) == "pred")
    if (length(.pc) != 1L) {
      next
    }
    .w <- which(as.character(rows$ID) == .id)
    if (length(.w) == nrow(.p)) {
      add$PRED[.w] <- .p[[.pc]]
    } else {
      .tc <- which(tolower(names(.p)) == "time")
      if (length(.tc) == 1L) {
        add$PRED[.w] <- .p[[.pc]][match(rows$TIME[.w], .p[[.tc]])]
      }
    }
  }
  add
}
#' Add table information to nlmixr2 fit object without tables
#'
#' @param object nlmixr2 family of objects
#' @param updateObject Update the object (default FALSE)
#' @param data Saved data from
#' @param thetaEtaParameters Internal theta/eta parameters
#' @param table a `tableControl()` list of options
#' @param keep Character Vector of items to keep
#' @param drop Character Vector of items to drop or NULL
#' @param envir Environment to search for updating
#' @return Fit with table information attached
#' @author Matthew Fidler
#' @export
#' @examples
#'
#' \donttest{
#'
#' one.cmt <- function() {
#'   ini({
#'     ## You may label each parameter with a comment
#'     tka <- 0.45 # Log Ka
#'     tcl <- log(c(0, 2.7, 100)) # Log Cl
#'     ## This works with interactive models
#'     ## You may also label the preceding line with label("label text")
#'     tv <- 3.45; label("log V")
#'     ## the label("Label name") works with all models
#'     eta.ka ~ 0.6
#'     eta.cl ~ 0.3
#'     eta.v ~ 0.1
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka + eta.ka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv + eta.v)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#'
#' # run without tables step
#' f <- nlmixr2(one.cmt, theo_sd, "saem", control=list(calcTables=FALSE))
#'
#' print(f)
#'
#' # Now add the tables
#'
#' f <- addTable(f)
#'
#' print(f)
#'
#' }
addTable <- function(
  object,
  updateObject = FALSE,
  data = object$dataSav,
  thetaEtaParameters = object$foceiThetaEtaParameters,
  table = tableControl(),
  keep = NULL,
  drop = NULL,
  envir = parent.frame(1)
) {
  nlmixr2global$finalUiCompressed <- FALSE
  on.exit(nlmixr2global$finalUiCompressed <- TRUE)
  ## event bus: `object` is forced first, outside the scope; one fitUpdate is
  ## emitted on exit.  updateObject = TRUE keeps (and modifies) the shared
  ## environment, so "in place" is environment identity here (see rxEvents.R)
  force(object)
  # a finished fit with IOV gets its tables from the model it estimated
  # (.iovTablesFit()); the fit's own table step calls addTable() with
  # updateObject = "no"
  .iovTables <- missing(data) &&
    missing(thetaEtaParameters) &&
    !identical(updateObject, "no") &&
    inherits(object, "nlmixr2FitCore") &&
    .uiHasIov(object$ui)
  .nlmixr2EventEnter()
  .evOrig <- object
  .evOrigEnv <- if (inherits(object, "nlmixr2FitCore")) object$env else NULL
  .evName <- .nlmixr2EventObjName(substitute(object))
  on.exit(
    .nlmixr2EventExitUpdate(
      returnValue(),
      .evOrig,
      .evName,
      "table",
      inherits(returnValue(), "nlmixr2FitCore") && identical(returnValue()$env, .evOrigEnv)
    ),
    add = TRUE
  )
  nlmixrWithTiming(
    "table",
    {
      # the table's keep and drop count as the arguments do, as in the fit's
      # own table step
      keep <- unique(c(keep, table$keep, "nlmixrRowNums"))
      drop <- unique(c(drop, table$drop))
      .malert("Calculating residuals/tables")
      .objName <- substitute(object)
      .objName <- if (is.name(.objName)) as.character(.objName) else NULL
      if (!inherits(object, "nlmixr2FitCore")) {
        stop("requires a nlmixr2 fit object", call. = FALSE)
      }
      .fit <- object$env
      if (exists("origControl", .fit)) {
        .control <- .fit$origControl
      } else if (exists("control", .fit)) {
        .control <- .fit$control
      } else {
        .control <- foceiControl()
      }
      if (is.null(.fit$omega)) {
        .df <- .calcIres(
          .fit,
          data = data,
          table = table,
          dv = NULL,
          addDosing = table$addDosing,
          subsetNonmem = table$subsetNonmem,
          keep = keep
        )
      } else if (.iovTables) {
        # the fit's shrinkage is already the user's model's
        .tabObj <- .iovTablesFit(object, keep)
        .tabs <- .calcTables(.tabObj, table = table, keep = keep)
        .df <- .iovTablesFinish(.tabs$resid, object)
      } else {
        .tabs <- .calcTables(.fit, data = data, table = table, keep = keep)
        assign("shrink", .mixOwnedEtaShrink(.tabs$shrink, .fit), .fit)
        .df <- .tabs$resid
      }
      .rownum <- as.integer(.df$nlmixrRowNums)
      assign(".rownum", .rownum, envir = .fit)
      drop <- c(
        drop,
        "rxLambda",
        "rxYj",
        "nlmixrRowNums",
        "rx__sens_central_BY_p1",
        "rx__sens_central_BY_v1",
        "rx__sens_central_BY_p2",
        "rx__sens_central_BY_p3",
        "rx__sens_central_BY_p4",
        "rx__sens_central_BY_ka",
        "rx__sens_peripheral1_BY_p1",
        "rx__sens_peripheral1_BY_v1",
        "rx__sens_peripheral1_BY_p2",
        "rx__sens_peripheral1_BY_p3",
        "rx__sens_peripheral1_BY_p4",
        "rx__sens_peripheral1_BY_ka",
        "rx__sens_peripheral2_BY_p1",
        "rx__sens_peripheral2_BY_v1",
        "rx__sens_peripheral2_BY_p2",
        "rx__sens_peripheral2_BY_p3",
        "rx__sens_peripheral2_BY_p4",
        "rx__sens_peripheral2_BY_ka",
        "rx__sens_depot_BY_ka"
      )
      .w <- -which(names(.df) %in% drop)
      if (length(.w) > 0) {
        .df <- .df[, .w, drop = FALSE]
      }
      class(.df) <- "data.frame"
      # the subjects, factors and covariates of the model the table comes from
      if (!.iovTables) {
        .tabObj <- object
      }
      .id <- .df$ID
      if (is.null(.id)) {
        .df$ID <- 1L
      } else {
        attr(.id, "levels") <- .tabObj$idLvl
        class(.id) <- "factor"
        .df$ID <- .id
      }
      .covLvl <- .tabObj$covLvl
      # a covariate the table solve did not return has nothing to relabel
      for (.v in intersect(names(.covLvl), names(.df))) {
        .l <- as.integer(.df[[.v]])
        attr(.l, "levels") <- .covLvl[[.v]]
        class(.l) <- "factor"
        .df[[.v]] <- .l
      }
      # re-insert subjects dropped for having no usable observation
      .df <- .reinsertNoObsSubjects(.df, .tabObj, table)
      .isDplyr <- requireNamespace("tibble", quietly = TRUE)
      if (!.isDplyr) {
        .isDataTable <- requireNamespace("data.table", quietly = TRUE)
        if (.isDataTable) {
          .df <- data.table::data.table(.df)
        }
      } else {
        .df <- tibble::as_tibble(.df)
      }
      .cls <- class(.df)
      if (!any(names(.control) == "interaction")) {
        .control$interaction <- FALSE
      }
      if (.fit$method == "population only") {
        .cls <- c("nlmixr2FitData", "nlmixr2FitCore", "pop", paste0("nlmixr2.", .fit$env$est), .cls)
      } else {
        .cls <- c("nlmixr2FitData", "nlmixr2FitCore", paste0("nlmixr2.", .fit$env$est), .cls)
      }
      if (inherits(updateObject, "logical")) {
        if (!updateObject) {
          .fit <- .cloneEnv(.fit)
        }
      }
      class(.fit) <- "nlmixr2FitCoreSilent"
      .tablesDroppedSet(.fit, FALSE)
      attr(.cls, ".foceiEnv") <- .fit
      class(.df) <- .cls
      if (inherits(updateObject, "logical")) {
        if (updateObject) {
          .parent <- envir
          .bound <- do.call(
            "c",
            lapply(ls(.parent, all.names = TRUE), function(.cur) {
              if (!is.null(.objName) && identical(.cur, .objName) && identical(.parent[[.cur]]$env, .fit$env)) {
                return(.cur)
              }
              return(NULL)
            })
          )
          if (length(.bound) == 1) {
            if (exists(.bound, envir = .parent)) {
              assign(.bound, .df, envir = .parent)
            }
          }
        }
      }
      .msuccess("done")
      .df
    },
    envir = object
  )
}

#' Output table/data.frame options
#'
#' @param npde When TRUE, request npde regardless of the algorithm used.
#'
#' @param cwres When TRUE, request CWRES and FOCEi likelihood
#'     regardless of the algorithm used.
#'
#' @param censMethod Handle censoring method:
#'
#'  - `"truncated-normal"` Simulates from a truncated normal distribution under the assumption of
#'    the model and censoring.
#'
#'  - `"cdf"` Impute censored observations with NPDE (below) and use the
#'    imputed values as the DV of the other residuals (`cwres` etc).
#'
#'  - `"omit"` omit the residuals for censoring
#'
#'  - `"ipred"`, `"pred"` and `"epred"` replace a censored DV with the IPRED,
#'    PRED or EPRED in the residuals.
#'
#'   For NPDE, every method but `"omit"` replaces each censored
#'   observation by a draw from the subject's simulated predictive
#'   distribution (a Gaussian copula of the simulations), conditional on its
#'   measured observations and truncated to its censoring interval; `"omit"`
#'   gives censored observations no NPDE and leaves them out of the
#'   decorrelation.
#'
#'   The NPDE that `"omit"` keeps are not expected to be N(0,1) under
#'   censoring, even for a true model: only the quantified observations are
#'   kept, while the simulations they are compared with are not censored.
#'   Below a lower limit the kept observations are the high ones, so their
#'   mean drifts upward as more is censored (downward above an upper limit).
#'   This holds for any NPDE restricted to the uncensored rows; to check a
#'   model's fit with censored data, use a method that keeps the censored
#'   rows, such as `"truncated-normal"`.
#'
#' @param ewresMethod How `EWRES` (see [addNpde()]) is decorrelated: `"eigen"`
#'   (default, as NONMEM) uses the symmetric inverse square root of the
#'   simulated covariance, `"cholesky"` the inverse of its lower Cholesky
#'   factor.  Both give the same per-subject sum of squares.  It does not change
#'   the NPDE decorrelation.
#'
#' @param ties When `TRUE` jitter prediction-discrepancy points to discourage ties in cdf.
#'
#' @param cholSEtol The tolerance for the `rxode2::choleSE` function
#'
#' @param eta is a Boolean indicating if `eta` values will be included (default `TRUE`)
#'
#' @param state is a Boolean indicating if `state` values will be included (default `TRUE`)
#'
#' @param lhs is a Boolean indicating if remaining `lhs` values will be included (default `TRUE`)
#'
#' @param covariates is a Boolean indicating if covariates will be included (default `TRUE`)
#'
#' @param keep is the keep sent to the table
#'
#' @param iwresAutocor When `TRUE` (default), add a run note when the
#'   within-subject Durbin-Watson statistic of IWRES (`fit$iwresAutocor`) is
#'   below 1.5 (positive autocorrelation) or above 2.5 (negative).
#'
#' @param drop is the dropped variables sent to the table
#'
#' @inheritParams addNpde
#' @inheritParams rxode2::rxSolve
#'
#' @details Use \code{\link{addCwres}} to add CWRES/FOCEi objective
#'   function, or \code{\link{addNpde}} to add NPDE/EPRED columns.
#'
#' @return A list of table options for nlmixr2
#' @author Matthew L. Fidler
#' @export
tableControl <- function(
  npde = NULL,
  cwres = NULL,
  nsim = 300,
  ties = TRUE,
  censMethod = c("truncated-normal", "cdf", "ipred", "pred", "epred", "omit"),
  ewresMethod = c("eigen", "cholesky"),
  seed = 1009,
  cholSEtol = (.Machine$double.eps)^(1 / 3),
  state = TRUE,
  lhs = TRUE,
  eta = TRUE,
  covariates = TRUE,
  addDosing = FALSE,
  subsetNonmem = TRUE,
  cores = NULL,
  keep = NULL,
  drop = NULL,
  iwresAutocor = TRUE
) {
  checkmate::assertLogical(iwresAutocor, any.missing = FALSE, len = 1)
  checkmate::assertLogical(npde, any.missing = FALSE, len = 1, null.ok = TRUE)
  checkmate::assertLogical(cwres, any.missing = FALSE, len = 1, null.ok = TRUE)
  checkmate::assertLogical(ties, any.missing = FALSE, len = 1, null.ok = FALSE)
  checkmate::assertIntegerish(nsim, lower = 0, len = 1)
  checkmate::assertIntegerish(seed, lower = 0, len = 1)
  checkmate::assertNumeric(cholSEtol, lower = 0, len = 1)
  checkmate::assertLogical(state, len = 1, any.missing = FALSE)
  checkmate::assertLogical(lhs, len = 1, any.missing = FALSE)
  checkmate::assertLogical(eta, len = 1, any.missing = FALSE)
  checkmate::assertLogical(covariates, len = 1, any.missing = FALSE)
  checkmate::assertLogical(addDosing, len = 1, any.missing = FALSE)
  checkmate::assertLogical(subsetNonmem, len = 1, any.missing = FALSE)
  checkmate::assertCharacter(
    keep,
    null.ok = TRUE,
    pattern = "^[.]*[a-zA-Z]+[a-zA-Z0-9._]*$",
    any.missing = FALSE,
    min.chars = 1
  )
  .invalidKeep <- c("id", "sim.id", "resetno", "time", "nlmixrRowNums")
  .invalidKeep <- intersect(tolower(keep), tolower(.invalidKeep))
  if (length(.invalidKeep) > 0) {
    .w <- which(tolower(keep) %in% .invalidKeep)
    keep <- keep[-.w]
    warning(
      "'keep' contains ",
      paste(.invalidKeep, collapse = ", "),
      "\nwhich are output when needed, ignoring these items",
      call. = FALSE
    )
  }
  .invalidKeep <- c("evid", "ss", "amt", "rate", "dur", "ii")
  .invalidKeep <- intersect(tolower(keep), tolower(.invalidKeep))
  if (length(.invalidKeep) > 0) {
    stop(
      "'keep' cannot contain ",
      paste(.invalidKeep, collapse = ", "),
      "\nconsider using addDosing=TRUE or merging to original dataset\nfor a fit the merge can be called by fit$dataMergeLeft fit$dataMergeRight or fit$dataMergeInner", # nolint: line_length_linter.
      call. = FALSE
    )
  }
  .invalidKeep <- c("rxLambda", "rxYj", "rxLow", "rxHi")
  .invalidKeep <- intersect(tolower(keep), tolower(.invalidKeep))
  if (length(.invalidKeep) > 0) {
    stop("'keep' cannot contain ", paste(.invalidKeep, collapse = ", "), call. = FALSE)
  }

  checkmate::assertCharacter(drop, null.ok = TRUE)
  if (inherits(censMethod, "character")) {
    .censMethod <- setNames(
      c("truncated-normal" = 3L, "cdf" = 2L, "omit" = 1L, "pred" = 5L, "ipred" = 4L, "epred" = 6L)[match.arg(
        censMethod
      )],
      NULL
    )
  } else {
    checkmate::assertIntegerish(censMethod)
    .censMethod <- as.integer(censMethod)
  }
  if (is.character(ewresMethod)) {
    .ewresMethod <- c("eigen" = 1L, "cholesky" = 2L)[match.arg(ewresMethod)]
  } else {
    checkmate::assertIntegerish(ewresMethod, len = 1, lower = 1, upper = 2, any.missing = FALSE)
    .ewresMethod <- as.integer(ewresMethod)
  }
  if (is.null(cores)) {
    cores <- rxode2::rxCores()
  } else {
    checkmate::assertIntegerish(cores, len = 1, lower = 1)
  }
  .ret <- list(
    npde = npde,
    cwres = cwres,
    nsim = nsim,
    ties = ties,
    seed = seed,
    censMethod = .censMethod,
    ewresMethod = setNames(.ewresMethod, NULL),
    cholSEtol = cholSEtol,
    state = state,
    lhs = lhs,
    eta = eta,
    covariates = covariates,
    addDosing = addDosing,
    subsetNonmem = subsetNonmem,
    cores = cores,
    keep = keep,
    drop = drop,
    iwresAutocor = iwresAutocor
  )
  class(.ret) <- "tableControl"
  .ret
}

#' @export
rxUiDeparse.tableControl <- function(object, var) .deparseControl(object, var, tableControl())
