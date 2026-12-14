#' Control for bobyqa estimation method in nlmixr2
#'
#' @inheritParams iterPrintParams
#' @inheritParams foceiControl
#' @inheritParams saemControl
#'
#' @param covMethod Method for calculating the covariance.  \code{"r"} (the
#'   default) uses nlmixr2's \code{nlmixr2Hess()} Hessian; \code{""} skips the
#'   covariance step.
#'
#' @param returnBobyqa return the bobyqa output instead of the nlmixr2
#'   fit
#'
#' @param npt Number of points for the quadratic approximation to the
#'   objective; must be in `[n+2, (n+1)(n+2)/2]`. Defaults to `min(n*2, n+2)`.
#'
#' @param rhobeg Initial trust region radius (with `rhoend`, must satisfy
#'   `0 < rhoend < rhobeg`). Defaults to `min(0.95, 0.2*max(abs(par)))`;
#'   adjusted upward if smaller than `abs(upper-lower)/2`.
#' @param rhoend Final trust region radius.  When `NULL` (default) it is derived
#'   from `sigdig` the way `foceiControl()` does (`10^(-sigdig)`); otherwise the
#'   RcppTrust `1e-6*rhobeg` default applies.
#' @param iprint Controls amount of printing (`0`=none, `1`=start/end only,
#'   `2`=each new rho, `3`=every function evaluation, `>3`=every `iprint`
#'   evaluations). Default `0`.
#' @param maxfun The maximum allowed number of function
#'   evaluations. If this is exceeded, the method will terminate.
#' @return bobqya control structure
#' @export
#' @author Matthew L. Fidler
#' @examples
#'
#' \donttest{
#' # A logit regression example with emax model
#'
#' dsn <- data.frame(i=1:1000)
#' dsn$time <- exp(rnorm(1000))
#' dsn$DV=rbinom(1000,1,exp(-1+dsn$time)/(1+exp(-1+dsn$time)))
#'
#' mod <- function() {
#'  ini({
#'    E0 <- 0.5
#'    Em <- 0.5
#'    E50 <- 2
#'    g <- fix(2)
#'  })
#'  model({
#'    v <- E0+Em*time^g/(E50^g+time^g)
#'    ll(bin) ~ DV * v - log(1 + exp(v))
#'  })
#' }
#'
#' fit2 <- nlmixr(mod, dsn, est="bobyqa")
#'
#' print(fit2)
#'
#' # you can also get the bobyqa output with
#'
#' fit2$bobyqa
#' }
bobyqaControl <- function(
  npt = NULL,
  rhobeg = NULL,
  rhoend = NULL,
  iprint = 0L,
  maxfun = 100000L,
  returnBobyqa = FALSE,
  stopFile = NULL,
  maxTime = NULL,
  stickyRecalcN = 4,
  maxOdeRecalc = 5,
  odeRecalcFactor = 10^(0.5),
  indTolRelax = TRUE,

  useColor = NULL,
  printNcol = NULL, #
  print = 1L, #

  normType = c("rescale2", "mean", "rescale", "std", "len", "constant"), #
  scaleType = c("nlmixr2", "norm", "mult", "multAdd"), #
  scaleCmax = 1e5, #
  scaleCmin = 1e-5, #
  scaleC = NULL,
  scaleTo = 1.0,

  rxControl = NULL,
  optExpression = TRUE,
  sumProd = FALSE,
  literalFix = TRUE,
  literalFixRes = TRUE,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  calcTables = TRUE,
  compress = FALSE,
  covMethod = c("r", ""),
  adjObf = TRUE,
  aboveStartTol = 0.01,
  ci = 0.95,
  sigdig = 3,
  sigdigTable = NULL,
  eventSens = c("jump", "fd"),
  ...,
  corWarn = 0.95,
  thetaBoundWarn = 1e-4,
  condWarn = 1000
) {
  checkmate::assertIntegerish(npt, null.ok = TRUE, any.missing = FALSE, lower = 2, len = 1)
  # bobyqa final trust-region radius from sigdig (FOCEi mechanism, matches
  # foceiControl rhoend); a user value wins, sigdig=NULL leaves the RcppTrust default
  if (is.null(rhoend) && !is.null(sigdig)) {
    rhoend <- .sigdigOptTol(sigdig)
  }
  checkmate::assertNumeric(rhobeg, null.ok = TRUE, any.missing = FALSE, lower = 0, len = 1)
  checkmate::assertNumeric(rhoend, null.ok = TRUE, any.missing = FALSE, lower = 0, len = 1)
  checkmate::assertIntegerish(iprint, any.missing = FALSE, lower = 0, len = 1)
  checkmate::assertIntegerish(maxfun, any.missing = FALSE, lower = 10, len = 1)

  checkmate::assertLogical(optExpression, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFix, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFixRes, len = 1, any.missing = FALSE)
  checkmate::assertLogical(sumProd, len = 1, any.missing = FALSE)
  checkmate::assertLogical(returnBobyqa, len = 1, any.missing = FALSE)
  checkmate::assertLogical(calcTables, len = 1, any.missing = FALSE)
  checkmate::assertLogical(compress, len = 1, any.missing = TRUE)
  checkmate::assertLogical(adjObf, len = 1, any.missing = TRUE)
  checkmate::assertNumber(aboveStartTol, lower = 0, na.ok = TRUE)
  eventSens <- match.arg(eventSens)

  .xtra <- list(...)
  .bad <- names(.xtra)
  .bad <- .bad[!(.bad %in% c("genRxControl", "iterPrintControl"))]
  if (length(.bad) > 0) {
    stop("unused argument: ", paste(paste0("'", .bad, "'", sep = ""), collapse = ", "), call. = FALSE)
  }

  checkmate::assertIntegerish(stickyRecalcN, any.missing = FALSE, lower = 0, len = 1)
  checkmate::assertIntegerish(maxOdeRecalc, any.missing = FALSE, len = 1)
  checkmate::assertNumeric(odeRecalcFactor, len = 1, lower = 1, any.missing = FALSE)
  checkmate::assertLogical(indTolRelax, any.missing = FALSE, len = 1)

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

  .iterPrintControl <- .absorbIterPrintControl(
    print = print,
    printNcol = printNcol,
    useColor = useColor,
    iterPrintControl = .xtra$iterPrintControl
  )
  scaleType <- .ctlIdx(scaleType, .scaleTypeIdx, match.arg(scaleType))

  normType <- .ctlIdx(normType, .normTypeIdx, match.arg(normType))
  checkmate::assertNumeric(scaleCmax, lower = 0, any.missing = FALSE, len = 1)
  checkmate::assertNumeric(scaleCmin, lower = 0, any.missing = FALSE, len = 1)
  if (!is.null(scaleC)) {
    checkmate::assertNumeric(scaleC, lower = 0, any.missing = FALSE)
  }
  checkmate::assertNumeric(scaleTo, len = 1, lower = 0, any.missing = FALSE)

  .corWarnCheck(corWarn)

  .thetaBoundWarnCheck(thetaBoundWarn)
  .condWarnCheck(condWarn)
  checkmate::assertString(stopFile, min.chars = 1, null.ok = TRUE)
  checkmate::assertNumber(maxTime, lower = 0, finite = TRUE, null.ok = TRUE)
  .ret <- list(
    aboveStartTol = as.double(aboveStartTol),
    stopFile = stopFile,
    maxTime = maxTime,
    npt = npt,
    rhobeg = rhobeg,
    rhoend = rhoend,
    iprint = iprint,
    maxfun = maxfun,
    covMethod = .nlmCtlCovMethod(covMethod, match.arg(covMethod)),
    optExpression = optExpression,
    literalFix = literalFix,
    literalFixRes = literalFixRes,
    sumProd = sumProd,
    rxControl = rxControl,
    returnBobyqa = returnBobyqa,

    stickyRecalcN = as.integer(stickyRecalcN),
    maxOdeRecalc = as.integer(maxOdeRecalc),
    odeRecalcFactor = odeRecalcFactor,
    indTolRelax = indTolRelax,

    iterPrintControl = .iterPrintControl,
    scaleType = scaleType,
    normType = normType,

    scaleCmax = scaleCmax,
    scaleCmin = scaleCmin,
    scaleC = scaleC,
    scaleTo = scaleTo,

    addProp = match.arg(addProp),
    propZero = match.arg(propZero),
    calcTables = calcTables,
    compress = compress,
    corWarn = corWarn,
    thetaBoundWarn = as.double(thetaBoundWarn),
    condWarn = condWarn,
    ci = ci,
    sigdig = sigdig,
    sigdigTable = sigdigTable,
    eventSens = eventSens,
    genRxControl = .genRxControl
  )
  class(.ret) <- "bobyqaControl"
  .ret
}

#' @export
rxUiDeparse.bobyqaControl <- function(object, var) .deparseControl(object, var, bobyqaControl())

#' Get the bobyqa family control
#'
#' @param env bobyqa optimization environment
#' @param ... Other arguments
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.bobyqaFamilyControl <- function(env, ...) {
  .nlmFamilyControlGeneric(env, nlmixr2est::bobyqaControl, "bobyqaControl")
}

#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.bobyqaControl <- function(control, env) assign("bobyqaControl", control, envir = env)

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.bobyqa <- function(x, ...) .nmObjGetControlByClass(x, "bobyqaControl")

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.bobyqa <- function(control) .getValidCtl(control, "bobyqaControl", "bobyqa")

.bobyqaControlToFoceiControl <- function(env, assign = TRUE) {
  .nlmFamilyControlToFoceiControl(env, "bobyqaControl", assign)
}

.bobyqaFitModel <- function(ui, dataSav) {
  # Use nlmEnv and function for DRY principle
  .ctl <- ui$control
  .keep <- c("npt", "rhobeg", "rhoend", "iprint", "maxfun")
  .keep <- .keep[vapply(
    .keep,
    function(opt) {
      !is.null(.ctl[[opt]])
    },
    logical(1),
    USE.NAMES = FALSE
  )]

  .oCtl <- setNames(
    lapply(.keep, function(x) {
      .ctl[[x]]
    }),
    .keep
  )
  class(.ctl) <- NULL
  .p <- setNames(ui$nlmParIni, ui$nlmParName)
  .mi <- ui$nlmRxModel
  .env <- .nlmSetupEnv(.p, ui, dataSav, .mi, .ctl, lower = ui$optimParLower, upper = ui$optimParUpper)
  on.exit({
    .nlmFreeEnv()
  })
  # support gradient
  .ret <- bquote(RcppTrust::bobyqa(
    par = .(.env$par.ini),
    fn = .(nlmixr2est::.nlmixrOptimFunC),
    lower = .(.env$lower),
    upper = .(.env$upper),
    control = .(.oCtl)
  ))
  .ret <- .nlmStopOpt(eval(.ret), "par", "fval")
  .nlmFinalizeList(.env, .ret, par = "par", printLine = TRUE, hessianCov = TRUE)
}

.bobyqaFamilyFit <- function(env, ...) {
  .nlmFamilyFitGeneric(
    env,
    "bobyqa",
    .bobyqaFitModel,
    "par",
    objective = "fval",
    controlToFocei = .bobyqaControlToFoceiControl,
    returnFlag = "returnBobyqa"
  )
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.bobyqa <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiPopulationOnly(.ui, " for the estimation routine 'bobyqa', try 'focei'", .var.name = .ui$modelName)
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'bobyqa'", .var.name = .ui$modelName)
  .bobyqaFamilyControl(env, ...)
  on.exit(
    {
      if (exists("control", envir = .ui)) rm("control", envir = .ui)
    },
    add = TRUE
  )
  .bobyqaFamilyFit(env, ...)
}
attr(nlmixr2Est.bobyqa, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.bobyqa, "covPresent") <- TRUE
attr(nlmixr2Est.bobyqa, "unbounded") <- FALSE

#RcppTrust::bobyqa()
