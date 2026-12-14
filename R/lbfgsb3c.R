#' Control for lbfgsb3c estimation method in nlmixr2
#'
#' @inheritParams iterPrintParams
#' @inheritParams foceiControl
#' @inheritParams saemControl
#' @inheritParams lbfgsb3c::lbfgsb3c
#' @inheritParams nlmControl
#'
#' @param covMethod Method for calculating the covariance.  \code{"r"} (the
#'   default) uses nlmixr2's \code{nlmixr2Hess()} Hessian; \code{""} skips the
#'   covariance step.
#'
#' @param returnLbfgsb3c return the lbfgsb3c output instead of the nlmixr2
#'   fit
#'
#' @param trace Ignored: the thread-safe C++ L-BFGS-B prints nothing; use
#'   `print` for the iteration log.  Kept so existing calls still work.
#'
#' @param factr Convergence tolerance factor for "L-BFGS-B"; converges when
#'   the objective reduction is within this factor of machine tolerance.
#'   `NULL` (default) uses `10^(-sigdig-2) / .Machine$double.eps` (at least
#'   10), two orders tighter than `sigdig`, as `foceiControl(lbfgsFactr=)` does.
#'
#' @param pgtol Tolerance on the projected gradient for "L-BFGS-B"; 0
#'   (default) suppresses the check.
#'
#' @param abstol Absolute x-value tolerance for "L-BFGS-B"; 0 (default)
#'   suppresses the check.
#'
#' @param reltol Relative x-value tolerance for "L-BFGS-B"; 0 (default)
#'   suppresses the check.
#'
#' @param lmm Number of BFGS updates retained in "L-BFGS-B" (default 5).
#'
#' @param maxit maximum number of objective function evaluations.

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
#' fit2 <- nlmixr(mod, dsn, est="lbfgsb3c")
#'
#' print(fit2)
#'
#' # you can also get the nlm output with fit2$lbfgsb3c
#'
#' fit2$lbfgsb3c
#'
#' # The nlm control has been modified slightly to include
#' # extra components and name the parameters
#' }
lbfgsb3cControl <- function(
  trace = 0,
  factr = NULL,
  pgtol = 0,
  abstol = 0,
  reltol = 0,
  lmm = 5L,
  maxit = 10000L,
  returnLbfgsb3c = FALSE,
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
  gradTo = 1.0,

  rxControl = NULL,
  optExpression = TRUE,
  sumProd = FALSE,
  literalFix = TRUE,
  literalFixRes = TRUE,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  eventSens = c("jump", "fd"),
  sensMethod = c("default", "forward"),
  calcTables = TRUE,
  compress = FALSE,
  covMethod = c("r", ""),
  adjObf = TRUE,
  aboveStartTol = 0.01,
  ci = 0.95,
  sigdig = 3,
  sigdigTable = NULL,
  thetaBoundWarn = 1e-4,
  zeroGradWarn = TRUE,
  ...,
  condWarn = 1000
) {
  .thetaBoundWarnCheck(thetaBoundWarn)
  checkmate::assertFlag(zeroGradWarn)
  checkmate::assertIntegerish(trace, len = 1, any.missing = FALSE, lower = 0)
  # L-BFGS-B factr from sigdig, two orders tighter like foceiControl(lbfgsFactr=):
  # factr tests one step's objective reduction, so 10^-sigdig stopped early
  # (~1.6 OFV short at sigdig=3).  A user value wins; sigdig=NULL keeps 1e7.
  if (is.null(factr)) {
    factr <- if (!is.null(sigdig)) .sigdigFactr(sigdig, floor = 10) else 1e7
  }
  checkmate::assertNumeric(factr, len = 1, any.missing = FALSE, lower = 10)
  checkmate::assertNumeric(pgtol, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(abstol, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertNumeric(reltol, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertIntegerish(lmm, len = 1, any.missing = FALSE, lower = 1)
  checkmate::assertIntegerish(maxit, len = 1, any.missing = FALSE, lower = 1)

  checkmate::assertLogical(optExpression, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFix, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFixRes, len = 1, any.missing = FALSE)
  checkmate::assertLogical(sumProd, len = 1, any.missing = FALSE)
  checkmate::assertLogical(returnLbfgsb3c, len = 1, any.missing = FALSE)
  checkmate::assertLogical(calcTables, len = 1, any.missing = FALSE)
  checkmate::assertLogical(compress, len = 1, any.missing = TRUE)
  checkmate::assertLogical(adjObf, len = 1, any.missing = TRUE)
  checkmate::assertNumber(aboveStartTol, lower = 0, na.ok = TRUE)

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
  checkmate::assertNumeric(gradTo, len = 1, lower = 0, any.missing = FALSE)

  .condWarnCheck(condWarn)
  checkmate::assertString(stopFile, min.chars = 1, null.ok = TRUE)
  checkmate::assertNumber(maxTime, lower = 0, finite = TRUE, null.ok = TRUE)
  .ret <- list(
    aboveStartTol = as.double(aboveStartTol),
    stopFile = stopFile,
    maxTime = maxTime,
    trace = trace,
    factr = factr,
    pgtol = pgtol,
    abstol = abstol,
    reltol = reltol,
    lmm = lmm,
    maxit = as.integer(maxit),

    covMethod = .nlmCtlCovMethod(covMethod, match.arg(covMethod)),
    optExpression = optExpression,
    literalFix = literalFix,
    literalFixRes = literalFixRes,
    sumProd = sumProd,
    rxControl = rxControl,
    returnLbfgsb3c = returnLbfgsb3c,
    thetaBoundWarn = as.double(thetaBoundWarn),
    zeroGradWarn = zeroGradWarn,
    gradTo = gradTo,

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
    eventSens = match.arg(eventSens),
    sensMethod = match.arg(sensMethod),
    calcTables = calcTables,
    compress = compress,
    condWarn = condWarn,
    ci = ci,
    sigdig = sigdig,
    sigdigTable = sigdigTable,
    genRxControl = .genRxControl
  )
  class(.ret) <- "lbfgsb3cControl"
  .ret
}

#' @export
rxUiDeparse.lbfgsb3cControl <- function(object, var) .deparseControl(object, var, lbfgsb3cControl())

#' Get the lbfgsb3c family control
#'
#' @param env lbfgsb3c optimization environment
#' @param ... Other arguments
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.lbfgsb3cFamilyControl <- function(env, ...) {
  .nlmFamilyControlGeneric(env, nlmixr2est::lbfgsb3cControl, "lbfgsb3cControl")
}

#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.lbfgsb3cControl <- function(control, env) assign("lbfgsb3cControl", control, envir = env)

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.lbfgsb3c <- function(x, ...) .nmObjGetControlByClass(x, "lbfgsb3cControl")

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.lbfgsb3c <- function(control) .getValidCtl(control, "lbfgsb3cControl", "lbfgsb3c")

.lbfgsb3cControlToFoceiControl <- function(env, assign = TRUE) {
  .nlmFamilyControlToFoceiControl(env, "lbfgsb3cControl", assign)
}

.lbfgsb3cFitModel <- function(ui, dataSav) {
  # Use nlmEnv and function for DRY principle
  .ctl <- ui$control
  class(.ctl) <- NULL
  .oCtl <- list(
    factr = .ctl$factr,
    pgtol = .ctl$pgtol,
    abstol = .ctl$abstol,
    reltol = .ctl$reltol,
    lmm = as.integer(.ctl$lmm),
    maxit = as.integer(.ctl$maxit)
  )
  .p <- setNames(ui$nlmParIni, ui$nlmParName)
  .mi <- ui$nlmSensModel
  .env <- .nlmSetupEnv(.p, ui, dataSav, .mi, .ctl, lower = ui$optimParLower, upper = ui$optimParUpper)
  on.exit({
    .nlmFreeEnv()
  })
  # lbfgsb3c's thread-safe L-BFGS-B, driven from C++ with no R callbacks
  .ret <- .nlmStopOpt(nlmLbfgsb3cFit(.env$par.ini, .env$lower, .env$upper, .oCtl), "par", "value")
  if (!is.null(.ret$grad)) {
    names(.ret$grad) <- .env$thetaNames
  }
  .nlmFinalizeList(.env, .ret, par = "par", printLine = TRUE, hessianCov = TRUE)
}
.lbfgsb3cFamilyFit <- function(env, ...) {
  .nlmFamilyFitGeneric(
    env,
    "lbfgsb3c",
    .lbfgsb3cFitModel,
    "par",
    objective = "value",
    controlToFocei = .lbfgsb3cControlToFoceiControl,
    returnFlag = "returnLbfgsb3c"
  )
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.lbfgsb3c <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiPopulationOnly(
    .ui,
    " for the estimation routine 'lbfgsb3c', try 'focei'",
    .var.name = .ui$modelName
  )
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'lbfgsb3c'", .var.name = .ui$modelName)
  .lbfgsb3cFamilyControl(env, ...)
  on.exit(
    {
      if (exists("control", envir = .ui)) rm("control", envir = .ui)
    },
    add = TRUE
  )
  .lbfgsb3cFamilyFit(env, ...)
}
attr(nlmixr2Est.lbfgsb3c, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.lbfgsb3c, "covPresent") <- TRUE
attr(nlmixr2Est.lbfgsb3c, "unbounded") <- FALSE
