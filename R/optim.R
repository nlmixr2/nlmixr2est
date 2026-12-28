#' nlmixr2 optim defaults
#'
#'
#' @inheritParams iterPrintParams
#' @inheritParams stats::optim
#' @inheritParams foceiControl
#' @inheritParams saemControl
#' @inheritParams nlmControl
#'
#' @param method The method `stats::optim()` uses.  Only "L-BFGS-B" and
#'   "Brent" take bounds; for the other methods bounded parameters are
#'   transformed (see `boundedTransform`) and residual error parameters
#'   are kept inside theirs by a log or logit scale
#'
#' @param solveType controls whether `optim` uses nlmixr2's analytical
#'   gradients (event-related parameters like lag time/duration/rate/F use
#'   Shi2021 finite differences instead). `"gradient"` supplies the gradient
#'   and lets `optim` compute the finite-difference Hessian; `"fun"` lets
#'   `optim` compute both by finite differences. Only applies to the
#'   gradient-based methods: "BFGS", "CG", "L-BFGS-B".
#'
#' @param returnOptim logical; when TRUE this will return the optim
#'   list instead of the nlmixr2 fit object
#'
#' @param covMethod allows selection of "r", which uses nlmixr2's
#'   `nlmixr2Hess()` for the hessian calculation or "optim" which uses
#'   the hessian from `stats::optim(.., hessian=TRUE)`
#'
#' @param trace Non-negative integer. If positive, tracing information
#'   on the progress of the optimization is produced. Higher values
#'   may produce more tracing information: for method `"L-BFGS-B"`,
#'   there are six levels of tracing. See `optim()` for more
#'   information
#'
#' @param fnscale An overall scaling to be applied to the value of `fn`
#' and `gr` during optimization. If negative, turns the problem
#' into a maximization problem. Optimization is performed on
#' `fn(par)/fnscale`
#'
#' @param parscale A vector of scaling values for the parameters.
#'   Optimization is performed on `par/parscale` and these should be
#'   comparable in the sense that a unit change in any element
#'   produces about a unit change in the scaled value.  Not used (nor
#'   needed) for `method = "Brent"`
#'
#' @param ndeps A vector of step sizes for the finite-difference
#'   approximation to the gradient, on `par/parscale` scale.  Defaults
#'   to `1e-3`
#'
#' @param maxit The maximum number of iterations. Defaults to `100`
#'   for the derivative-based methods, and `500` for `"Nelder-Mead"`.
#'
#' @param abstol The absolute convergence tolerance: the search ends
#'    once the objective is below it. By default `-Inf`, since the
#'    objective can be negative
#'
#' @param reltol Relative convergence tolerance.  The algorithm stops
#'   if it is unable to reduce the value by a factor of `reltol *
#'   (abs(val) + reltol)` at a step.  By default `10^(-sigdig-2)`
#'
#' @param alpha Reflection factor for the `"Nelder-Mead"` method.
#'
#' @param beta Contraction factor for the `"Nelder-Mead"` method
#'
#' @param gamma Expansion  factor for the `"Nelder-Mead"` method
#'
#' @param REPORT The frequency of reports for the `"BFGS"`,
#'   `"L-BFGS-B"` and `"SANN"` methods if `control$trace` is
#'   positive. Defaults to every 10 iterations for `"BFGS"` and
#'   `"L-BFGS-B"`, or every 100 temperatures for `"SANN"`
#'
#' @param warn.1d.NelderMead a logical indicating if the (default)
#'   `"Nelder-Mead"` method should signal a warning when used for
#'   one-dimensional minimization.  As the warning is sometimes
#'   inappropriate, you can suppress it by setting this option to
#'   `FALSE`
#'
#' @param type for the conjugate-gradients method.  Takes value `1`
#'   for the Fletcher-Reeves update, `2` for Polak-Ribiere and `3` for
#'   Beale-Sorenson.
#'
#' @param lmm is an integer giving the number of BFGS updates retained
#'   in the `"L-BFGS-B"` method, It defaults to `5`
#'
#' @param factr controls the convergence of the `"L-BFGS-B"` method.
#'   Convergence occurs when the reduction in the objective is within
#'   this factor of the machine tolerance. `NULL` (default) uses
#'   `10^(-sigdig-2) / .Machine$double.eps` (at least 1), two orders tighter
#'   than `sigdig`, as `foceiControl(lbfgsFactr=)` does.
#'
#' @param pgtol helps control the convergence of the `"L-BFGS-B"`
#'   method.  It is a tolerance on the projected gradient in the
#'   current search direction. This defaults to zero, when the check
#'   is suppressed
#'
#' @param temp controls the `"SANN"` method. It is the starting
#'   temperature for the cooling schedule. Defaults to `10`.
#'
#' @param tmax is the number of function evaluations at each
#'   temperature for the `"SANN"` method. Defaults to `10`.
#'
#' @return optimControl object for nlmixr2
#' @export
#' @author Matthew L. Fidler
#' @examples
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
#' fit2 <- nlmixr(mod, dsn, est="optim", optimControl(method="BFGS"))
#' fit2
#' }
optimControl <- function(
  method = c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent"),
  trace = 0, #nolint
  fnscale = 1.0,
  parscale = 1.0,
  ndeps = 1e-3,
  maxit = 10000,
  abstol = NULL,
  reltol = NULL,
  alpha = 1.0,
  beta = 0.5,
  gamma = 2.0,
  REPORT = NULL,
  warn.1d.NelderMead = TRUE,
  type = NULL,
  lmm = 5,
  factr = NULL,
  pgtol = 0,
  temp = 10,
  tmax = 10,
  stickyRecalcN = 4,
  maxOdeRecalc = 5,
  odeRecalcFactor = 10^(0.5),
  indTolRelax = TRUE,
  eventType = c("central", "forward"),
  shiErr = (.Machine$double.eps)^(1 / 3),
  shi21maxFD = 20L,
  solveType = c("grad", "fun"),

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
  returnOptim = FALSE,
  stopFile = NULL,
  maxTime = NULL,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  eventSens = c("jump", "fd"),
  sensMethod = c("default", "forward"),
  calcTables = TRUE,
  compress = FALSE,
  covMethod = c("r", "optim", ""),
  adjObf = TRUE,
  aboveStartTol = 0.01,
  ci = 0.95,
  sigdig = 3,
  sigdigTable = NULL,
  boundedTransform = TRUE,
  ...,
  corWarn = 0.95,
  thetaBoundWarn = 1e-4,
  zeroGradWarn = TRUE,
  condWarn = 1000
) {
  checkmate::assertLogical(optExpression, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFix, len = 1, any.missing = FALSE)
  checkmate::assertLogical(literalFixRes, len = 1, any.missing = FALSE)
  checkmate::assertLogical(sumProd, len = 1, any.missing = FALSE)
  checkmate::assertLogical(returnOptim, len = 1, any.missing = FALSE)
  checkmate::assertLogical(calcTables, len = 1, any.missing = FALSE)
  checkmate::assertLogical(compress, len = 1, any.missing = TRUE)
  checkmate::assertLogical(adjObf, len = 1, any.missing = TRUE)
  checkmate::assertNumber(aboveStartTol, lower = 0, na.ok = TRUE)
  checkmate::assertLogical(boundedTransform, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(trace, len = 1, any.missing = FALSE, lower = 0) #nolint
  checkmate::assertNumeric(fnscale, len = 1, any.missing = FALSE)
  checkmate::assertNumeric(parscale, any.missing = FALSE)
  checkmate::assertNumeric(ndeps, lower = 0, any.missing = FALSE)
  .assertPositiveEps(shiErr)
  checkmate::assertIntegerish(maxit, len = 1, any.missing = FALSE, lower = 1)
  # optim tolerances from sigdig, matching optim's closest FOCEi outer optimizer:
  # reltol two orders tighter than sigdig (it stopped Nelder-Mead and BFGS
  # early), factr like foceiControl lbfgsFactr
  # (pgtol stays at FOCEi's 0); a user value wins, sigdig=NULL keeps the defaults
  if (is.null(abstol)) {
    # the search ends below it, and a -LL can be negative
    abstol <- -Inf
  }
  if (is.null(reltol)) {
    reltol <- if (!is.null(sigdig)) .sigdigOptTol(sigdig) / 100 else 1e-8
  }
  checkmate::assertNumeric(abstol, len = 1, any.missing = FALSE)
  checkmate::assertNumeric(reltol, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertNumeric(alpha, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertNumeric(beta, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertNumeric(gamma, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertIntegerish(REPORT, len = 1, lower = 0, any.missing = FALSE, null.ok = TRUE)
  checkmate::assertLogical(warn.1d.NelderMead, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(type, len = 1, lower = 1, upper = 3, any.missing = FALSE, null.ok = TRUE)
  checkmate::assertIntegerish(lmm, len = 1, lower = 1, any.missing = FALSE)
  # two orders tighter than sigdig: 10^-sigdig stopped L-BFGS-B early
  if (is.null(factr)) {
    factr <- if (!is.null(sigdig)) .sigdigFactr(sigdig) else 1e7
  }
  checkmate::assertNumeric(factr, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertNumeric(pgtol, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertNumeric(temp, len = 1, lower = 0, any.missing = FALSE)
  checkmate::assertIntegerish(tmax, len = 1, lower = 0, any.missing = FALSE)

  solveType <- .nlmCtlCode(solveType, c("grad" = 2L, "fun" = 1L), "solveType")
  method <- match.arg(method)
  if (missing(covMethod) && any(solveType == 2:3) && method %in% c("BFGS", "CG", "L-BFGS-B")) {
    covMethod <- "optim"
  } else {
    covMethod <- .nlmCtlCovMethod(covMethod, match.arg(covMethod))
  }

  eventType <- .nlmCtlCode(eventType, c("central" = 2L, "forward" = 1L), "eventType")

  checkmate::assertIntegerish(stickyRecalcN, any.missing = FALSE, lower = 0, len = 1)
  checkmate::assertIntegerish(maxOdeRecalc, any.missing = FALSE, len = 1)
  checkmate::assertNumeric(odeRecalcFactor, len = 1, lower = 1, any.missing = FALSE)
  checkmate::assertLogical(indTolRelax, any.missing = FALSE, len = 1)

  .xtra <- list(...)
  .bad <- names(.xtra)
  .bad <- .bad[!(.bad %in% c("genRxControl", "iterPrintControl"))]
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

  .corWarnCheck(corWarn)

  .thetaBoundWarnCheck(thetaBoundWarn)

  checkmate::assertFlag(zeroGradWarn)
  .condWarnCheck(condWarn)
  checkmate::assertString(stopFile, min.chars = 1, null.ok = TRUE)
  checkmate::assertNumber(maxTime, lower = 0, finite = TRUE, null.ok = TRUE)
  .ret <- list(
    aboveStartTol = as.double(aboveStartTol),
    stopFile = stopFile,
    maxTime = maxTime,
    method = method,
    covMethod = covMethod,
    trace = trace, # nolint
    fnscale = fnscale,
    parscale = parscale,
    ndeps = ndeps,
    maxit = maxit,
    abstol = abstol,
    reltol = reltol,
    alpha = alpha,
    beta = beta,
    gamma = gamma,
    REPORT = REPORT,
    warn.1d.NelderMead = warn.1d.NelderMead,
    type = type,
    lmm = lmm,
    factr = factr,
    pgtol = pgtol,
    temp = temp,
    tmax = tmax,
    optExpression = optExpression,
    literalFix = literalFix,
    literalFixRes = literalFixRes,
    sumProd = sumProd,
    solveType = solveType,
    stickyRecalcN = as.integer(stickyRecalcN),
    maxOdeRecalc = as.integer(maxOdeRecalc),
    odeRecalcFactor = odeRecalcFactor,
    indTolRelax = indTolRelax,
    eventType = eventType,
    shiErr = shiErr,
    shi21maxFD = as.integer(shi21maxFD),
    iterPrintControl = .iterPrintControl,
    scaleType = scaleType,
    normType = normType,
    scaleCmax = scaleCmax,
    scaleCmin = scaleCmin,
    scaleC = scaleC,
    scaleTo = scaleTo,
    gradTo = gradTo,
    rxControl = rxControl,
    returnOptim = returnOptim,
    addProp = match.arg(addProp),
    propZero = match.arg(propZero),
    eventSens = match.arg(eventSens),
    sensMethod = match.arg(sensMethod),
    calcTables = calcTables,
    compress = compress,
    corWarn = corWarn,
    thetaBoundWarn = as.double(thetaBoundWarn),
    zeroGradWarn = zeroGradWarn,
    condWarn = condWarn,
    ci = ci,
    sigdig = sigdig,
    sigdigTable = sigdigTable,
    genRxControl = .genRxControl,
    boundedTransform = boundedTransform
  )
  class(.ret) <- "optimControl"
  .ret
}

#' @export
rxUiDeparse.optimControl <- function(object, var) .deparseControl(object, var, optimControl())

#' A surrogate function for optim to call for ode solving
#'
#' @param pars Parameters that will be estimated
#' @return Predictions
#' @details
#' This is an internal function and should not be called directly.
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
.nlmixrOptimFunC <- function(pars) {
  .Call(`_nlmixr2est_optimFunC`, pars, FALSE)
}
#' @rdname dot-nlmixrOptimFunC
#' @export
.nlmixrOptimGradC <- function(pars) {
  .Call(`_nlmixr2est_optimFunC`, pars, TRUE)
}

#' Get the optim family control
#'
#' @param env optim optimization environment
#' @param ... Other arguments
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.optimFamilyControl <- function(env, ...) {
  .nlmFamilyControlGeneric(env, nlmixr2est::optimControl, "optimControl")
  .optimWarnBounded(env$ui, env$ui$control$method)
}

#' Does this `optim()` method take bounds?
#'
#' `stats::optim()` replaces any other method by "L-BFGS-B" when it is given a finite bound.
#' @param method `optim()` method
#' @return logical
#' @noRd
.optimMethodBounded <- function(method) {
  method %in% c("L-BFGS-B", "Brent")
}

#' Warn about the bounds an unbounded `optim()` method ignores
#'
#' Residual error parameters are kept inside their bounds (`.optimUnbound()`), so they are left out.
#' @param ui rxode2 ui object
#' @param method `optim()` method
#' @return Nothing, called for side effects
#' @noRd
.optimWarnBounded <- function(ui, method) {
  if (.optimMethodBounded(method)) {
    return(invisible())
  }
  .iniDf <- ui$iniDf
  .w <- which(!is.na(.iniDf$ntheta) & is.na(.iniDf$err) & (is.finite(.iniDf$lower) | is.finite(.iniDf$upper)))
  if (length(.w) > 0L) {
    warning(
      "'",
      ui$modelName,
      "' has the following user-defined boundaries: ",
      paste(.iniDf$name[.w], collapse = ", "),
      " which are ignored in 'optim' with method='",
      method,
      "'",
      call. = FALSE
    )
  }
  invisible()
}

#' Map bounded parameters onto the whole line
#'
#' A log (one bound) or logit (two bounds) map, as in the bounded transform hook, so that a method
#' without bounds cannot leave them.  It is scaled to keep the start and, away from a bound, a slope of 1.
#' @param par starting parameters, on the scale of the optimizer
#' @param lower lower bounds, `-Inf` for none
#' @param upper upper bounds, `Inf` for none
#' @return list(par = the start, inside its bounds; natural = function(u) giving the parameters;
#'   deriv = function(u) giving d(natural)/d(u))
#' @noRd
.optimUnbound <- function(par, lower, upper) {
  .lo <- is.finite(lower)
  .hi <- is.finite(upper)
  .both <- .lo & .hi
  .lo <- .lo & !.both
  .hi <- .hi & !.both
  .width <- upper - lower
  # the maps have no value at a bound
  .in <- pmin(0.1, .width / 4)
  .near <- pmin(1, .width) * 1e-6
  .w <- which(par - lower < .near)
  par[.w] <- lower[.w] + .in[.w]
  .w <- which(upper - par < .near)
  par[.w] <- upper[.w] - .in[.w]
  .z <- (par - lower) / .width
  .d <- ifelse(.lo, par - lower, ifelse(.hi, upper - par, .width * .z * (1 - .z)))
  # floored so that a step of the optimizer cannot overflow
  .k <- pmax(.d, 0.1)
  .arg <- function(u) stats::qlogis(.z[.both]) + (u[.both] - par[.both]) / .k[.both]
  list(
    par = par,
    natural = function(u) {
      .p <- u
      .p[.lo] <- lower[.lo] + .d[.lo] * exp((u[.lo] - par[.lo]) / .k[.lo])
      .p[.hi] <- upper[.hi] - .d[.hi] * exp((par[.hi] - u[.hi]) / .k[.hi])
      .p[.both] <- lower[.both] + .width[.both] * stats::plogis(.arg(u))
      .p
    },
    deriv = function(u) {
      .g <- rep(1, length(u))
      .g[.lo] <- .d[.lo] / .k[.lo] * exp((u[.lo] - par[.lo]) / .k[.lo])
      .g[.hi] <- .d[.hi] / .k[.hi] * exp((par[.hi] - u[.hi]) / .k[.hi])
      .g[.both] <- .width[.both] / .k[.both] * stats::dlogis(.arg(u))
      .g
    }
  )
}

#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.optimControl <- function(control, env) assign("optimControl", control, envir = env)

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.optim <- function(x, ...) .nmObjGetControlByClass(x, "optimControl")

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.optim <- function(control) .getValidCtl(control, "optimControl", "optim")

#' @export
rxUiGet.optimParLower <- function(x, ...) {
  .ui <- x[[1]]
  .ui$iniDf$lower[!.ui$iniDf$fix]
}
attr(rxUiGet.optimParLower, "rstudio") <- 0.1

#' @export
rxUiGet.optimParUpper <- function(x, ...) {
  .ui <- x[[1]]
  .ui$iniDf$upper[!.ui$iniDf$fix]
}
attr(rxUiGet.optimParUpper, "rstudio") <- 0.1

#' Run `stats::optim()` with the requested method
#'
#' Only "L-BFGS-B" and "Brent" are given the bounds.  The other methods search without bounds, with
#' residual error parameters mapped by `.optimUnbound()`.
#' @param env environment from `.nlmSetupEnv()`
#' @param ctl optim control
#' @param optimCtl `control` list for `stats::optim()`
#' @param resid logical, which parameters are residual error parameters
#' @return `stats::optim()` list, with the parameters inside the residual bounds
#' @noRd
.optimRun <- function(env, ctl, optimCtl, resid) {
  .fn <- nlmixr2est::.nlmixrOptimFunC
  .gr <- NULL
  if (ctl$method %in% c("BFGS", "CG", "L-BFGS-B") && ctl$solveType == 2L) {
    .gr <- nlmixr2est::.nlmixrOptimGradC
  }
  .hessian <- ctl$covMethod == "optim"
  .args <- list(par = env$par.ini, method = ctl$method, control = optimCtl)
  if (.optimMethodBounded(ctl$method)) {
    .args <- c(.args, list(fn = .fn, gr = .gr, hessian = .hessian, lower = env$lower, upper = env$upper))
    return(.nlmStopOpt(do.call(stats::optim, .args), "par", "value"))
  }
  .lower <- ifelse(resid, env$lower, -Inf)
  .upper <- ifelse(resid, env$upper, Inf)
  .tr <- .optimUnbound(env$par.ini, .lower, .upper)
  .args$par <- .tr$par
  .args$fn <- function(par) .fn(.tr$natural(par))
  if (!is.null(.gr)) {
    .args$gr <- function(par) .gr(.tr$natural(par)) * .tr$deriv(par)
  }
  .nlmStopOpt(
    {
      .ret <- do.call(stats::optim, .args)
      .ret$par <- .tr$natural(.ret$par)
      if (.hessian) {
        # on the scale of the parameters, as L-BFGS-B's is
        .hessCtl <- optimCtl[c("fnscale", "parscale", "ndeps")]
        .ret$hessian <- stats::optimHess(.ret$par, .fn, .gr, control = .hessCtl)
      }
      .ret
    },
    "par",
    "value"
  )
}

.optimFitModel <- function(ui, dataSav) {
  # Use nlmEnv and function for DRY principle
  .ctl <- ui$control
  .keep <- c(
    "trace",
    "fnscale",
    "parscale",
    "ndeps",
    "maxit",
    "abstol",
    "reltol",
    "alpha",
    "beta",
    "gamma",
    "REPORT",
    "warn.1d.NelderMead",
    "type",
    "lmm",
    "factr",
    "pgtol",
    "temp",
    "tmax"
  )
  if (is.null(.ctl$REPORT)) {
    .keep <- .keep[.keep != "REPORT"]
  }
  if (is.null(.ctl$type)) {
    .keep <- .keep[.keep != "type"]
  }
  .oCtl <- setNames(
    lapply(.keep, function(x) {
      .ctl[[x]]
    }),
    .keep
  )
  class(.ctl) <- NULL
  .p <- setNames(ui$nlmParIni, ui$nlmParName)
  if (length(.oCtl$parscale) == 1L) {
    .oCtl$parscale <- rep(.oCtl$parscale, length(.p))
  } else if (!(length(.oCtl$parscale) == length(.p))) {
    stop(
      "'parscale' should match the number of parmeters (currently ",
      length(.oCtl$parscale),
      " should be ",
      length(.p),
      ")",
      call. = FALSE
    )
  }
  if (length(.oCtl$ndeps) == 1L) {
    .oCtl$ndeps <- rep(.oCtl$ndeps, length(.p))
  } else if (!(length(.oCtl$ndeps) == length(.p))) {
    stop(
      "'ndeps' should match the number of parmeters (currently ",
      length(.oCtl$ndeps),
      " should be ",
      length(.p),
      ")",
      call. = FALSE
    )
  }

  if (.ctl$method %in% c("BFGS", "CG", "L-BFGS-B") && .ctl$solveType == 2L) {
    .mi <- ui$nlmSensModel
  } else {
    .mi <- ui$nlmRxModel
    .ctl$solveType <- 1L
    .ctl$gradTo <- 0.0
  }
  .env <- .nlmSetupEnv(.p, ui, dataSav, .mi, .ctl, lower = ui$optimParLower, upper = ui$optimParUpper)
  on.exit({
    .nlmFreeEnv()
  })
  .resid <- !is.na(ui$iniDf$err[match(names(.p), ui$iniDf$name)])
  .ret <- .optimRun(.env, .ctl, .oCtl, .resid)
  .nlmFinalizeList(.env, .ret, par = "par", printLine = TRUE, hessianCov = TRUE)
}

.optimControlToFoceiControl <- function(env, assign = TRUE) {
  .nlmFamilyControlToFoceiControl(env, "optimControl", assign)
}

.optimFamilyFit <- function(env, ...) {
  .nlmFamilyFitGeneric(
    env,
    "optim",
    .optimFitModel,
    "par",
    objective = "value",
    controlToFocei = .optimControlToFoceiControl,
    returnFlag = "returnOptim",
    extra = function(.control) {
      paste0(" with ", crayon::bold$yellow(.control$method), " method")
    }
  )
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.optim <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiPopulationOnly(.ui, " for the estimation routine 'optim', try 'focei'", .var.name = .ui$modelName)
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'optim'", .var.name = .ui$modelName)
  .optimFamilyControl(env, ...)
  on.exit(
    {
      if (exists("control", envir = .ui)) rm("control", envir = .ui)
    },
    add = TRUE
  )
  .optimFamilyFit(env, ...)
}
attr(nlmixr2Est.optim, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.optim, "covPresent") <- TRUE
attr(nlmixr2Est.optim, "unbounded") <- function(control) {
  if (is.null(control) || is.null(control$method)) {
    return(TRUE)
  }
  !.optimMethodBounded(control$method)
}

#' Force `optim()`'s method for a sugar-alias estimation method
#'
#' Lets `est = "brent"` (etc.) stand in for `est = "optim"` with
#' `optimControl(method = ...)`; any other `optimControl()` options the user
#' supplies are kept, only the method is set by the alias.
#' @param env dispatch environment
#' @param .method the `optim()` method the alias selects
#' @noRd
.optimEstSugar <- function(env, .method, ...) {
  .ctl <- if (exists("control", envir = env)) get("control", envir = env) else NULL
  if (is.null(.ctl)) {
    .ctl <- optimControl(method = .method)
  } else if (inherits(.ctl, "optimControl")) {
    .ctl$method <- .method
  } else if (is.list(.ctl)) {
    .ctl$method <- .method
    .ctl <- do.call(optimControl, .ctl)
  }
  assign("control", .ctl, envir = env)
  nlmixr2Est.optim(env, ...)
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.neldermead <- function(env, ...) .optimEstSugar(env, "Nelder-Mead", ...)
attr(nlmixr2Est.neldermead, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.neldermead, "covPresent") <- TRUE
attr(nlmixr2Est.neldermead, "unbounded") <- function(control) TRUE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.bfgs <- function(env, ...) .optimEstSugar(env, "BFGS", ...)
attr(nlmixr2Est.bfgs, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.bfgs, "covPresent") <- TRUE
attr(nlmixr2Est.bfgs, "unbounded") <- function(control) TRUE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.cg <- function(env, ...) .optimEstSugar(env, "CG", ...)
attr(nlmixr2Est.cg, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.cg, "covPresent") <- TRUE
attr(nlmixr2Est.cg, "unbounded") <- function(control) TRUE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.lbfgsb <- function(env, ...) .optimEstSugar(env, "L-BFGS-B", ...)
attr(nlmixr2Est.lbfgsb, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.lbfgsb, "covPresent") <- TRUE
attr(nlmixr2Est.lbfgsb, "unbounded") <- function(control) FALSE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.sann <- function(env, ...) .optimEstSugar(env, "SANN", ...)
attr(nlmixr2Est.sann, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.sann, "covPresent") <- TRUE
attr(nlmixr2Est.sann, "unbounded") <- function(control) TRUE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.brent <- function(env, ...) .optimEstSugar(env, "Brent", ...)
attr(nlmixr2Est.brent, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.brent, "covPresent") <- TRUE
attr(nlmixr2Est.brent, "unbounded") <- function(control) FALSE

# the sugar aliases validate their control exactly like est="optim"
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.neldermead <- getValidNlmixrCtl.optim
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.bfgs <- getValidNlmixrCtl.optim
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.cg <- getValidNlmixrCtl.optim
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.lbfgsb <- getValidNlmixrCtl.optim
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.sann <- getValidNlmixrCtl.optim
#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.brent <- getValidNlmixrCtl.optim
