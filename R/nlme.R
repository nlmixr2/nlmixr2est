#' Control Values for nlme Fit with extra options for nlmixr
#'
#' The values supplied in the function call replace the defaults and
#' a list with all possible arguments is returned.  The returned list
#' is used as the `control` argument to the `nlme` function.
#'
#' @inheritParams nlme::nlmeControl
#' @inheritParams nlme::nlme
#' @param returnNlme Returns the nlme object instead of the nlmixr
#'   object (by default FALSE).  If any of the nlme specific options
#'   of `random`, `fixed`, `sens`, the nlme object is returned
#' @inheritParams foceiControl
#' @inheritParams saemControl
#' @param print Convenience alias for the shared nlmixr `print` control.
#'   `nlme` prints progress through its own `verbose` option, so `print`
#'   maps to it: `print=0` runs quietly (`verbose=FALSE`) and any positive
#'   value is verbose (`verbose=TRUE`).  When `print` is not supplied an
#'   explicit `verbose` is used as given.
#' @param covMethod Covariance method: `"analytic"` (default) computes the
#'   focei observed-information covariance at the converged nlme estimates
#'   post-fit (falling back to the finite-difference `"r,s"` -> `"r"`/`"s"`
#'   chain when out of analytic scope); `"r,s"`, `"r"`, `"s"` request the
#'   finite-difference forms directly; `"nlme"` and `""` skip the recompute
#'   and keep nlme's own standard errors.  When the recompute fails the
#'   `"nlme"` covariance is kept.
#' @return a nlmixr-nlme list
#' @examples
#' nlmeControl()
#' nlmixr2NlmeControl()
#' @family Estimation control
#' @export
nlmixr2NlmeControl <- function(
  maxIter = 100,
  pnlsMaxIter = 100,
  msMaxIter = 100,
  minScale = 0.001,
  tolerance = NULL,
  niterEM = 25,
  pnlsTol = NULL,
  msTol = NULL,
  returnObject = FALSE,
  msVerbose = FALSE,
  msWarnNoConv = TRUE,
  gradHess = TRUE,
  apVar = TRUE,
  .relStep = .Machine$double.eps^(1 / 3),
  minAbsParApVar = 0.05,
  opt = c("nlminb", "nlm"),
  natural = TRUE,
  sigma = NULL,
  optExpression = TRUE,
  literalFix = TRUE,
  sumProd = FALSE,
  rxControl = NULL,
  method = c("ML", "REML"),
  random = NULL,
  fixed = NULL,
  weights = NULL,
  verbose = TRUE,
  returnNlme = FALSE,
  addProp = c("combined2", "combined1"),
  calcTables = TRUE,
  compress = TRUE,
  adjObf = TRUE,
  ci = 0.95,
  sigdig = 3,
  sigdigTable = NULL,
  shrinkEtaWarn = 30,
  muRefCovAlg = TRUE,
  eventSens = c("jump", "fd"),
  print = NULL,
  covMethod = c("nlme", "analytic", "r,s", "r", "s", "sa", "imp", ""),
  covNewtonWarn = 1,
  ...,
  covSaNBurn = 100L,
  covSaNEm = 100L,
  covSaNCov = 500L,
  covSaSeed = 99L,
  covSaWarmStart = TRUE,
  covSaAutoStop = TRUE,
  covImpNIter = 1L,
  covImpIsample = 300L,
  covImpSeed = 42L,
  covImpCrossLegs = 2L,
  corWarn = 0.95,
  thetaBoundWarn = 1e-4,
  condWarn = 1000
) {
  .covRe <- .covRecomputeArgs(mget(.covRecomputeArgNames()))
  checkmate::assertLogical(optExpression, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFix, len = 1, any.missing = FALSE)
  checkmate::assertLogical(sumProd, len = 1, any.missing = FALSE)
  checkmate::assertLogical(returnObject, len = 1, any.missing = FALSE)
  checkmate::assertLogical(msVerbose, len = 1, any.missing = FALSE)
  checkmate::assertLogical(msWarnNoConv, len = 1, any.missing = FALSE)
  checkmate::assertLogical(gradHess, len = 1, any.missing = FALSE)
  checkmate::assertLogical(apVar, len = 1, any.missing = FALSE)
  checkmate::assertLogical(natural, len = 1, any.missing = FALSE)
  checkmate::assertLogical(verbose, len = 1, any.missing = FALSE)
  checkmate::assertLogical(returnNlme, len = 1, any.missing = FALSE)
  checkmate::assertLogical(calcTables, len = 1, any.missing = FALSE)
  checkmate::assertLogical(compress, len = 1, any.missing = TRUE)
  checkmate::assertLogical(adjObf, len = 1, any.missing = TRUE)

  checkmate::assertIntegerish(pnlsMaxIter, len = 1, any.missing = FALSE, lower = 1)
  checkmate::assertIntegerish(msMaxIter, len = 1, any.missing = FALSE, lower = 1)
  checkmate::assertIntegerish(niterEM, len = 1, any.missing = FALSE, lower = 1)
  checkmate::assertNumeric(minScale, len = 1, any.missing = FALSE, lower = 0)
  # nlme optimizer tolerances from sigdig: reproduce the tuned values at sigdig=4 and
  # tighten one order per significant digit; a user value wins, sigdig=NULL keeps
  # the defaults (sigdig=5 -> tolerance=1e-6, msTol=1e-7, pnlsTol=1e-4).  The
  # anchor is 4 while the default sigdig is 3, so these run one order looser by
  # default than they historically did.
  if (is.null(tolerance)) {
    tolerance <- if (!is.null(sigdig)) .sigdigScale(1e-5, sigdig) else 1e-05
  }
  if (is.null(msTol)) {
    msTol <- if (!is.null(sigdig)) .sigdigScale(1e-6, sigdig) else 1e-06
  }
  if (is.null(pnlsTol)) {
    pnlsTol <- if (!is.null(sigdig)) .sigdigScale(1e-3, sigdig) else 0.001
  }
  checkmate::assertNumeric(pnlsTol, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(msTol, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(tolerance, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(.relStep, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(minAbsParApVar, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(ci, lower = 0, upper = 1, any.missing = FALSE, len = 1)
  checkmate::assertLogical(muRefCovAlg, any.missing = FALSE, len = 1)

  method <- match.arg(method)
  addProp <- match.arg(addProp)
  eventSens <- match.arg(eventSens)
  covMethod <- .covMethodArg(covMethod, match.arg(covMethod))

  # 'print' is the common nlmixr control alias; nlme prints through 'verbose',
  # so map it (print=0 means quiet) and let an explicit 'verbose' stand when
  # 'print' is not supplied.
  if (!is.null(print)) {
    checkmate::assertIntegerish(print, len = 1, lower = 0, any.missing = FALSE)
    verbose <- print > 0
  }

  .xtra <- list(...)
  .bad <- names(.xtra)
  .bad <- .bad[!(.bad %in% "genRxControl")]
  if (length(.bad) > 0) {
    stop("unused argument: ", paste(paste0("'", .bad, "'", sep = ""), collapse = ", "), call. = FALSE)
  }

  .genRxControl <- FALSE
  if (!is.null(.xtra$genRxControl)) {
    .genRxControl <- .xtra$genRxControl
  }
  if (is.null(rxControl)) {
    if (!is.null(sigdig)) {
      rxControl <- .rxControlScaleSigdig(rxode2::rxControl(sigdig = .sigdigTol(sigdig)), sigdig)
    } else {
      rxControl <- rxode2::rxControl(atol = 1e-4, rtol = 1e-4)
    }
    .genRxControl <- TRUE
  } else if (inherits(rxControl, "rxControl")) {} else if (is.list(rxControl)) {
    rxControl <- .rxControlScaleSigdig(do.call(rxode2::rxControl, rxControl), sigdig, skip = names(rxControl))
  } else {
    stop("solving options 'rxControl' needs to be generated from 'rxode2::rxControl'", call = FALSE)
  }

  if (is.null(sigma)) {
    sigma <- 0
  } else if (!is.finite(sigma) || length(sigma) != 1 || sigma < 0) {
    stop("Within-group std. dev. must be a positive numeric value")
  }

  if (!is.null(sigdig)) {
    checkmate::assertNumeric(sigdig, lower = 1, finite = TRUE, any.missing = TRUE, len = 1)
    if (is.null(sigdigTable)) {
      sigdigTable <- round(sigdig)
    }
  }
  if (is.null(sigdigTable)) {
    sigdigTable <- 3
  }
  checkmate::assertIntegerish(sigdigTable, lower = 1, len = 1, any.missing = FALSE)
  checkmate::assertNumber(shrinkEtaWarn, lower = 0, na.ok = TRUE)

  .corWarnCheck(corWarn)

  .thetaBoundWarnCheck(thetaBoundWarn)
  .condWarnCheck(condWarn)
  .ret <- list(
    maxIter = maxIter,
    pnlsMaxIter = pnlsMaxIter,
    msMaxIter = msMaxIter,
    minScale = minScale,
    tolerance = tolerance,
    niterEM = niterEM,
    pnlsTol = pnlsTol,
    msTol = msTol,
    returnObject = returnObject,
    msVerbose = msVerbose,
    msWarnNoConv = msWarnNoConv,
    gradHess = gradHess,
    apVar = apVar,
    .relStep = .relStep,
    minAbsParApVar = minAbsParApVar,
    opt = match.arg(opt),
    natural = natural,
    sigma = sigma,
    optExpression = optExpression,
    literalFix = literalFix,
    sumProd = sumProd,
    rxControl = rxControl,
    method = method,
    verbose = verbose,
    returnNlme = returnNlme,
    addProp = addProp,
    calcTables = calcTables,
    compress = compress,
    corWarn = corWarn,
    thetaBoundWarn = as.double(thetaBoundWarn),
    condWarn = condWarn,
    random = random,
    fixed = fixed,
    weights = weights,
    ci = ci,
    sigdig = sigdig,
    sigdigTable = sigdigTable,
    shrinkEtaWarn = as.double(shrinkEtaWarn),
    muRefCovAlg = muRefCovAlg,
    eventSens = eventSens,
    covMethod = covMethod,
    covNewtonWarn = .covNewtonWarnArg(covNewtonWarn),
    genRxControl = .genRxControl
  )
  .ret <- c(.ret, .covRe)
  class(.ret) <- "nlmeControl"
  .ret
}

#' @export
rxUiDeparse.nlmeControl <- function(object, var) .deparseControl(object, var, nlmeControl())


#' @rdname nlmixr2NlmeControl
#' @export
nlmeControl <- nlmixr2NlmeControl
#' Get the nlme family control
#'
#' @param env nlme optimization environment
#' @param ... Other arguments
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.nlmeFamilyControl <- function(env, ...) {
  .ui <- env$ui
  .control <- env$control
  if (is.null(.control)) {
    .control <- nlmixr2est::nlmeControl()
  }
  if (!inherits(.control, "nlmeControl")) {
    .control <- do.call(nlmixr2est::nlmeControl, .control)
  }
  assign("control", .control, envir = .ui)
}

#' Translated events of the subjects an nlme objective evaluation solves
#'
#' nlme asks for the same subjects at nearly every evaluation, so the last table
#' is kept and the solve does not translate it again.
#' @param ids subject numbers, in solve order
#' @param hasMtime does the model have `mtime()`?
#' @return `rxEtTran` table for the nlme model
#' @noRd
.nlmeFitEvents <- function(ids, hasMtime) {
  .last <- nlmixr2global$nlmeFitEvents
  if (identical(.last$ids, ids)) {
    return(.last$et)
  }
  .all <- nlmixr2global$nlmeFitDataAll
  .dat <- do.call(
    rbind,
    lapply(seq_along(ids), function(i) {
      .cur <- .all[.all$ID == ids[i], ]
      .cur$ID <- i
      .cur
    })
  )
  .ctl <- nlmixr2global$nlmeFitRxControl
  .keep <- unique(c(.ctl$keep, if (hasMtime) "nlmixrRowNums"))
  .et <- .nmEtTransSolve(.dat, nlmixr2global$nlmeFitRxModel, .ctl, keep = as.character(.keep))
  nlmixr2global$nlmeFitEvents <- list(ids = ids, et = .et)
  .et
}

#' A surrogate function for nlme to call for ode solving
#'
#' @param pars Parameters that will be estimated
#' @param id The patient identifiers for the estimated data.
#' @return Predictions
#' @details
#' This is an internal function and should not be called directly.
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
.nlmixrNlmeFun <- function(pars, id) {
  .hasMtime <- isTRUE(nlmixr2global$nlmeFitHasMtime)
  .datF <- .nlmeFitEvents(as.character(unique(id)), .hasMtime)
  .pars <- as.data.frame(c(pars, list(ID = id)))
  .pars <- .pars[!duplicated(.pars$ID), ]
  .pars$ID <- seq_along(.pars$ID)
  row.names(.pars) <- NULL
  .args <- c(
    list(object = nlmixr2global$nlmeFitRxModel, params = .pars, events = .datF),
    nlmixr2global$nlmeFitRxControl
  )
  # mtime() records are model output, not data: the solve adds one row per
  # subject per mtime, and nlme has no observation to match it to (#919).  Keep
  # the source row number so those rows can be told apart -- dose rows are not
  # in the output, so an NA there is an mtime record.
  if (.hasMtime) {
    .args$keep <- unique(c(.args$keep, "nlmixrRowNums"))
  }
  .args["addDosing"] <- list(NULL) # predictions at EVID=0 only
  .retF <- do.call(rxode2::rxSolve, .args)
  .ret <- .retF$rx_pred_
  if (.hasMtime) {
    # Prefer the solve's own EVID when it is there (it is whenever dose rows
    # are kept); the row-number test alone only tells mtime records apart while
    # the doses are left out, since an ADDL-expanded dose has no source row either.
    .evidW <- which(tolower(names(.retF)) == "evid")
    if (length(.evidW) == 1L) {
      .ev <- .retF[[.evidW]]
      .ret <- .ret[!(!is.na(.ev) & .ev >= 10 & .ev <= 99)]
    } else if (!is.null(.retF$nlmixrRowNums)) {
      .ret <- .ret[!is.na(.retF$nlmixrRowNums)]
    }
  }
  .ret
}

#' Setup the data for nlme estimation
#'
#' @param dataSav Formatted Data
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.nlmeFitDataSetup <- function(dataSav) {
  # EVID=2 records (also those with a missing DV) stay: they carry covariates
  nlmixr2global$nlmeFitDataAll <- dataSav
  nlmixr2global$nlmeFitEvents <- NULL
}

.nlmeFitModel <- function(ui, dataSav, timeVaryingCovariates) {
  .nlmeFitDataSetup(dataSav)
  on.exit(nlmixr2global$nlmeFitEvents <- NULL, add = TRUE)
  nlmixr2global$nlmeFitRxModel <- .nlmixr2estRxode2(ui$nlmeRxModel, "rxNlme", ui = ui)
  # read once, not per objective evaluation (see .nlmixrNlmeFun())
  nlmixr2global$nlmeFitHasMtime <-
    tryCatch(rxode2::rxModelVars(nlmixr2global$nlmeFitRxModel)$nMtime > 0L, error = function(e) FALSE)
  nlmixr2global$nlmeFitRxControl <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())

  .ctl <- ui$control
  class(.ctl) <- NULL
  .fixed <- rxode2::rxGetControl(ui, "fixed", NULL)
  if (is.null(.fixed)) {
    .fixed <- ui$nlmeFixedFormula
  } else {
    rxode2::rxAssignControlValue(ui, "returnNlme", TRUE)
  }
  .random <- rxode2::rxGetControl(ui, "random", NULL)
  if (is.null(.random)) {
    .random <- ui$nlmePdOmega
  } else {
    rxode2::rxAssignControlValue(ui, "returnNlme", TRUE)
  }
  .verbose <- rxode2::rxGetControl(ui, "verbose", TRUE)
  .method <- rxode2::rxGetControl(ui, "method", "ML")
  .obs <- dataSav[dataSav$EVID == 0, ]
  .info <- .nlmeResidInfo(ui)
  .vc <- NULL
  if (!is.null(.info)) {
    .vc <- .nlmeResidVarCov(.info, .obs)
    .obs$rxNlmeResidV <- .vc$v
    .obs$rxNlmeResidZ <- .vc$z
  }
  .weights <- rxode2::rxGetControl(ui, "weights", NULL)
  if (is.null(.weights) && !is.null(.vc)) {
    .weights <- .nlmeResidWeights(.info, .vc)
  } else if (is.null(.weights)) {
    .weights <- ui$nlmeWeights
    # a fixed residual parameter: nlme's sigma, or a fixed variance coefficient
    .rf <- .nlmeResidFixed(ui)
    if (.rf$sigma > 0) {
      .ctl$sigma <- .rf$sigma
    }
    # sigma, const and prop of varConstProp are not separately identifiable;
    # as nlme recommends, fix sigma at 1 so const and prop are the sds
    # a fixed coefficient is the sd only when sigma is 1, so it overrides one
    if (
      inherits(.weights, "varConstProp") &&
        (isTRUE(.ctl$sigma == 0) || length(.rf$fixed) > 0L)
    ) {
      .ctl$sigma <- 1
    }
  } else {
    rxode2::rxAssignControlValue(ui, "returnNlme", TRUE)
  }
  ret <-
    eval(bquote(nlme::nlme(
      model = .(ui$nlmeModel),
      data = nlme::groupedData(DV ~ TIME | ID, .obs),
      method = .(.method),
      fixed = .(.fixed),
      random = .(.random),
      start = .(ui$nlmeStart),
      weights = .(.weights),
      control = .(.ctl),
      verbose = .(.verbose),
      na.action = function(object, ...) {
        object
      }
    )))
  # which residual theta nlme's sigma and varExp estimate (.nlmeGetTheta())
  attr(ret, "nlmixr2ResidVarCov") <- .vc[c("s", "k")]
  ret
}

#' Get the theta estimates from nlme using roxde2 ui
#'
#' @param nlme nlme object
#' @param ui rxode2 object
#' @return named theta vector
#' @author Matthew L. Fidler
#' @noRd
.nlmeGetTheta <- function(nlme, ui) {
  .f <- nlme::fixef(nlme)
  .predDf <- ui$predDf
  .iniDf <- ui$iniDf
  .errType <- .predDf$errType
  .info <- .nlmeResidInfo(ui)
  if (!is.null(.info)) {
    .vc <- attr(nlme, "nlmixr2ResidVarCov")
    .ret <- c(.f, setNames(nlme$sigma, .vc$s), .info$fixed)
    if (!is.null(.vc$k)) {
      .ret <- c(.ret, setNames(.nlmeVarCoef(nlme, "varExp"), .vc$k))
    }
    if (.errType == "pow") {
      # a fixed exponent has no coefficient in the fit
      .pw <- .info$pow$ini
      if (!isTRUE(.info$pow$fix)) {
        .pw <- .nlmeVarCoef(nlme, "varPower")
      }
      .ret <- c(.ret, setNames(.pw, .info$pow$name))
    }
    return(.ret)
  }
  if (.errType == "prop") {
    .w <- which(ui$iniDf$err == "prop")
    .prop <- setNames(nlme$sigma, ui$iniDf$name[.w])
    return(c(.f, .prop))
  } else if (.errType == "pow") {
    .nlmePars <- coef(nlme$modelStruct$varStruct, allCoef = TRUE)
    .w <- which(ui$iniDf$err == "pow2")
    .pw <- setNames(.nlmePars["power"], ui$iniDf$name[.w])
    .w <- which(ui$iniDf$err == "pow")
    .coef <- setNames(nlme$sigma, ui$iniDf$name[.w])
    return(c(.f, .coef, .pw))
  } else if (.errType == "add") {
    .w <- which(ui$iniDf$err == "add")
    .add <- setNames(nlme$sigma, ui$iniDf$name[.w])
    return(c(.f, .add))
  }
  .addProp <- .predDf$addProp
  if (.addProp == "default") {
    .addProp <- rxode2::rxGetControl(ui, "addProp", "combined2")
  }
  # nlme's residual sd is sigma times its variance function, so each
  # coefficient of that function is scaled by sigma
  .nlmePars <- coef(nlme$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  .w <- which(ui$iniDf$err == "add")
  .add <- setNames(nlme$sigma * .nlmePars[["const"]], ui$iniDf$name[.w])
  if (.addProp == "combined1") {
    # varConstPower: sd = sigma * (const + |f|^power)
    if (.errType == "add + prop") {
      .w <- which(ui$iniDf$err == "prop")
      .prop <- setNames(nlme$sigma, ui$iniDf$name[.w])
      c(.f, .add, .prop)
    } else {
      .w <- which(ui$iniDf$err == "pow")
      .prop <- setNames(nlme$sigma, ui$iniDf$name[.w])
      .w <- which(ui$iniDf$err == "pow2")
      .pow <- setNames(.nlmePars[["power"]], ui$iniDf$name[.w])
      c(.f, .add, .prop, .pow)
    }
  } else {
    # varConstProp: sd = sigma * sqrt(const^2 + (prop * f)^2); nlme keeps
    # const > 0 but leaves prop's sign free, and the ui needs a non-negative sd
    if (.errType == "add + prop") {
      .w <- which(ui$iniDf$err == "prop")
      .prop <- setNames(abs(nlme$sigma * .nlmePars[["prop"]]), ui$iniDf$name[.w])
      c(.f, .add, .prop)
    } else {
      stop("add+prop combined2 does not support nlme power currently", call. = FALSE)
    }
  }
}

#' Get non mu referenced names from mu referenced theta
#'
#' @param names Names to translate
#' @param ui rxode2 ui
#' @return non mu referenced names
#' @author Matthew L. Fidler
#' @export
#' @keywords internal
.nlmeGetNonMuRefNames <- function(names, ui) {
  .muRef <- ui$muRefDataFrame
  vapply(
    names,
    function(n) {
      .w <- which(.muRef$theta == n)
      if (length(.w) == 1) {
        return(.muRef$eta[.w])
      }
      n
    },
    character(1),
    USE.NAMES = FALSE
  )
}

#' Get the nlme eta matrix as expected for focei
#'
#' @param nlme nlme object
#' @param ui rxode2 ui object
#' @return matrix of eta estimates, ordered by ID and named by the eta names in focei.
#' @author Matthew L. Fidler
#' @noRd
.nlmeGetEtaMat <- function(nlme, ui) {
  .etaMat <- nlme::ranef(nlme)
  .etaMat <- .etaMat[order(as.numeric(row.names(.etaMat))), , drop = FALSE]
  names(.etaMat) <- .nlmeGetNonMuRefNames(names(.etaMat), ui)
  row.names(.etaMat) <- NULL
  # nlme orders the columns by omega block; the fit maps them by position
  as.matrix(.etaMat[, dimnames(ui$omega)[[1]], drop = FALSE])
}

#' Get the covariance from nlme
#'
#' nlme's covariance of the fixed effects as is (`varFix`, what `vcov()`
#' returns).
#'
#' @param nlme nlme object
#' @return named covariance matrix of the fixed effects
#' @author Matthew L. Fidler
#' @noRd
.nlmeGetCov <- function(nlme) {
  .ret <- as.matrix(nlme$varFix)
  # a single fixed effect can come back unnamed, so name it from the fixed effects
  .n <- names(nlme::fixef(nlme))
  dimnames(.ret) <- list(.n, .n)
  .ret
}

#' Get the omega matrix from nlme
#'
#' nlme keeps the random-effect covariance relative to the residual variance,
#' so the estimate is `sigma^2` times its `pdMat`, the same matrix `VarCorr()`
#' prints (without its rounding).  Its structure is the one `ini()` declares
#' (`rxUiGet.nlmePdOmega()`).
#'
#' @param nlme nlme object
#' @param ui rxode2 object
#' @return omega matrix, named and ordered as `ui$omega`
#' @author Matthew L. Fidler
#' @noRd
.nlmeGetOmega <- function(nlme, ui) {
  .ome <- nlme::pdMatrix(nlme$modelStruct$reStruct[[1]]) * nlme$sigma^2
  .name <- .nlmeGetNonMuRefNames(rownames(.ome), ui)
  dimnames(.ome) <- list(.name, .name)
  .eta <- dimnames(ui$omega)[[1]]
  .ome[.eta, .eta, drop = FALSE]
}

#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.nlmeControl <- function(control, env) assign("nlmeControl", control, envir = env)

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.nlme <- function(x, ...) .nmObjGetControlByClass(x, "nlmeControl")

.nlmeControlToFoceiControl <- function(env, assign = TRUE, covMethod = 0L) {
  .nlmeControl <- env$nlmeControl
  .foceiControl <- .foceiOwnEtaControl(
    .nlmeControl,
    env$etaMat,
    covMethod = covMethod,
    literalFix = .nlmeControl$literalFix,
    literalFixRes = FALSE,
    scaleTo = 0,
    skipCov = env$ui$foceiSkipCov,
    indTolRelax = TRUE
  )
  if (assign) {
    env$control <- .foceiControl
  }
  .foceiControl
}

#' @export
#' @rdname nmObjGetFoceiControl
nmObjGetFoceiControl.nlme <- function(x, ...) {
  .env <- x[[1]]
  # the post-fit recompute (.foceiRecomputeMuCov) reads its covMethod from this
  # control; "nlme"/"" keep the legacy nlme covariance/no covariance (0L)
  .cm <- tryCatch(.env$nlmeControl$covMethod, error = function(e) NULL)
  if (is.null(.cm) || !nzchar(.cm) || identical(.cm, "nlme")) {
    .cm <- 0L
  }
  .nlmeControlToFoceiControl(.env, covMethod = .cm)
}

.nlmeFamilyFit <- function(env, ...) {
  .ui <- env$ui
  .control <- .ui$control
  .data <- env$data
  .ret <- new.env(parent = emptyenv())
  # .ret env fields: table, origData, dataSav, idLvl, covLvl, ui, etaObf, cov,
  # covMethod, adjObf, objective, extra, method, omega, theta, model, message,
  # est, ofvType (a foceiControl object is also needed downstream)
  .ret$table <- env$table
  # Just like saem, nlme can use mu-referenced covariates
  .tv <- .foceiPreProcessData(.data, .ret, .ui, .control$rxControl)
  if (is.null(.tv)) {
    .tv <- .nlmixrTimeVaryingCovariates(.ret$dataSav, .ui, .control$rxControl)
  }
  .nlme <- .collectWarn(.nlmeFitModel(.ui, .ret$dataSav, timeVaryingCovariates = .tv), lst = TRUE)
  .ret$nlme <- .nlme[[1]]
  .ret$message <- NULL
  lapply(.nlme[[2]], function(x) {
    warning(x, call. = FALSE)
    if (regexpr("PNLS", x) != -1) {
      .ret$message <- c(.ret$message, paste0(x, " (carefully review results)"))
    }
  })
  if (is.null(.ret$message)) {
    .ret$message <- ""
  } else {
    .ret$message <- paste(.ret$message, collapse = "\n")
  }
  if (rxode2::rxGetControl(.ui, "returnNlme", FALSE)) {
    return(.ret$nlme)
  }
  .ret$ui <- .ui
  .ret$adjObf <- rxode2::rxGetControl(.ui, "adjObf", TRUE)
  .ret$fullTheta <- .nlmeGetTheta(.ret$nlme, .ui)
  .ret$cov <- .nlmeGetCov(.ret$nlme)
  .ret$covMethod <- "nlme"
  .ret$etaMat <- .nlmeGetEtaMat(.ret$nlme, .ui)
  .ret$etaObf <- data.frame(ID = seq_along(.ret$etaMat[, 1]), as.data.frame(.ret$etaMat), OBJI = NA)
  .ret$omega <- .nlmeGetOmega(.ret$nlme, .ui)
  .ret$control <- .control
  .ret$extra <- paste0(" by ", crayon::bold$yellow(ifelse(.control$method == "REML", "REML", "maximum likelihood")))
  .nlmixr2FitUpdateParams(.ret)
  nmObjHandleControlObject(.ret$control, .ret)
  .ret$est <- "nlme"
  # There is no parameter history for nlme
  .ret$objective <- -2 * as.numeric(logLik(.ret$nlme))
  .ret$model <- .ui$ebe
  # The control must stay on the ui until the EBE model is built; the build reads
  # optExpression/sumProd/eventSens off of it (#864)
  if (exists("control", .ui)) {
    rm(list = "control", envir = .ui)
  }
  .ret$est <- "nlme"
  .ret$ofvType <- "nlme"
  .nlmeControlToFoceiControl(.ret)
  .ret$theta <- .ret$ui$saemThetaDataFrame
  .ret <- nlmixr2CreateOutputFromUi(
    .ret$ui,
    data = .ret$origData,
    control = .ret$control,
    table = .ret$table,
    env = .ret,
    est = "nlme"
  )
  .env <- .ret$env
  .env$method <- "nlme"
  .ret
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.nlme <- function(env, ...) {
  .ui <- env$ui
  if (length(.ui$mixProbs) > 0) {
    stop("mix() models are not supported by est=\"nlme\" yet; use est=\"saem\" or est=\"focei\"", call. = FALSE)
  }
  rxode2::assertRxUiNoAutoregressive(.ui, " for the estimation routine 'nlme', try 'focei'", .var.name = .ui$modelName)
  rxode2::assertRxUiMixedOnly(.ui, .noRandomEffectMsg("nlme"), .var.name = .ui$modelName)
  rxode2::assertRxUiNormal(.ui, " for the estimation routine 'nlme'", .var.name = .ui$modelName)
  rxode2::assertRxUiSingleEndpoint(.ui, " for the estimation routine 'nlme'", .var.name = .ui$modelName)
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'nlme'", .var.name = .ui$modelName)
  .nlmeResidInfo(.ui)
  .fixOme <- .ui$iniDf$name[!is.na(.ui$iniDf$neta1) & .ui$iniDf$fix]
  if (length(.fixOme) > 0L) {
    # nlme's pdMat classes have no way to hold one element at its value
    stop(
      "fixed omega elements are not supported by est=\"nlme\": ",
      paste(.fixOme, collapse = ", "),
      "; use est=\"focei\" or est=\"saem\"",
      call. = FALSE
    )
  }
  .nlmeFamilyControl(env, ...)
  on.exit(
    {
      if (exists("control", envir = .ui)) rm("control", envir = .ui)
    },
    add = TRUE
  )
  .nlmeFamilyFit(env, ...)
}
attr(nlmixr2Est.nlme, "covPresent") <- TRUE
attr(nlmixr2Est.nlme, "unbounded") <- TRUE
attr(nlmixr2Est.nlme, "mu") <- function(control) {
  isTRUE(control$muRefCovAlg)
}
