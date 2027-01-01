#' Evaluate a nested `nlmixr2()` call, keeping the caller's timing
#'
#' The nested `nlmixr2()` resets the timing globals when it ends, which drops
#' the caller's own entry (`"CWRES"`, ...) from the fit's time table.
#'
#' @param expr expression running `nlmixr2()`
#' @return the value of `expr`
#' @noRd
#' @author Matthew L. Fidler
.nlmixr2KeepTiming <- function(expr) {
  .timing <- mget(
    c("nlmixr2Time", "currentTimingEnvironment", "extraTimingTable", "timingStack"),
    envir = nlmixr2global,
    ifnotfound = list(NULL)
  )
  on.exit(list2env(.timing, envir = nlmixr2global), add = TRUE)
  expr
}

.setOfvFo <- function(fit, type = c("focei", "foce", "fo")) {
  .type <- match.arg(type)
  nlmixrWithTiming(
    paste0(.type, "Lik"),
    {
      .foceiControl <- fit$foceiControl
      .foceiControl$etaMat <- fit$etaMat
      # an IOV fit is evaluated on the model it estimated, at its etas
      .model <- fit
      if (!is.null(get0("iovTables", envir = fit$env, inherits = FALSE))) {
        .model <- fit$env$iovTables$ui
        .foceiControl$etaMat <- .iovTablesEtaMat(fit)
      }
      .foceiControl$fo <- FALSE
      .foceiControl$maxOuterIterations <- 0L
      .foceiControl$maxInnerIterations <- 0L
      .foceiControl$calcTables <- FALSE
      .foceiControl <- .covNoneControl(.foceiControl)
      .foceiControl$compress <- FALSE
      .foceiControl$nAGQ <- 0L # focei/foce/fo objectives, not the fit's quadrature
      # fixed values are constants here; substituting them also keeps a fixed
      # covariate term out of the linCmt() sensitivity carry
      .foceiControl$literalFix <- TRUE
      if (.type == "focei") {
        .foceiControl$interaction <- TRUE
        .rn <- "FOCEi"
      } else if (.type == "foce") {
        .foceiControl$interaction <- FALSE
        .rn <- "FOCE"
      } else {
        .foceiControl$interaction <- FALSE
        .foceiControl$fo <- TRUE
        .foceiControl$etaMat <- NULL
        .rn <- "FO"
      }
      if (.ofvHasRow(fit, .rn)) {
        return(fit)
      }
      .foceiControl <- do.call(foceiControl, .foceiControl)
      .newFit <- .likPenaltyOmegaMapWith(
        get0("iovTables", envir = fit$env, inherits = FALSE)$penMap,
        .nlmixr2KeepTiming(.nlmixr2PriorGateBypass(
          .nlmixr2Nested(.model, nlme::getData(fit), "focei", control = .foceiControl),
          fit
        ))
      )
      .env <- fit$env
      .addFoceiInfoToFit(.env, .newFit, .rn)
      .ob1 <- .newFit$objDf
      .etaObf <- .newFit$etaObf
      nlmixrAddObjectiveFunctionDataFrame(fit, .ob1, .rn, .etaObf)
      invisible(fit)
    },
    envir = fit
  )
}

#' Does the fit already report a calculated objective function of this type?
#'
#' @param fit nlmixr2 fit
#' @param type objective function row name
#' @return `TRUE` when the row exists and is not the uncalculated (NA) placeholder
#' @noRd
.ofvHasRow <- function(fit, type) {
  .objDf <- fit$objDf
  .w <- which(rownames(.objDf) == type)
  length(.w) == 1L && !is.na(.objDf$OBJF[.w])
}

#' Add an importance-sampling objective by an E-step-only run at the fit's estimates
#'
#' @param fit nlmixr2 fit
#' @param type "imp" or "impmap"
#' @return fit, invisibly
#' @noRd
.setOfvImp <- function(fit, type = c("imp", "impmap")) {
  .type <- match.arg(type)
  .rn <- toupper(.type)
  if (.ofvHasRow(fit, .rn)) {
    return(invisible(fit))
  }
  nlmixrWithTiming(
    paste0(.type, "Lik"),
    {
      .sigdig <- fit$foceiControl$sigdig
      .fc <- .condDistLikControl(fit)
      .ctl <- impmapControl(
        print = 0L,
        nIter = 0L,
        covMethod = "",
        calcTables = FALSE,
        compress = FALSE,
        addProp = .fc$addProp,
        propZero = .fc$propZero,
        rxControl = .fc$rxControl,
        sigdig = if (is.null(.sigdig)) 3 else .sigdig
      )
      .ctl$etaMat <- fit$etaMat
      .newFit <- .nlmixr2PriorGateBypass(
        .nlmixr2Nested(fit, nlme::getData(fit), .type, control = .ctl),
        fit
      )
      # impObj omits the normal constant, like an adjusted objective
      .objf <- .newFit$env$impObj
      .setOfvRow(fit, .rn, .objf + .ofvNobs2pi(fit) * log(2 * pi), .objf)
    },
    envir = fit
  )
}

#' Number of observations carrying the normal log(2*pi) constant
#'
#' M3/M4-censored rows carry none, as in NONMEM.
#' @param fit nlmixr2 fit
#' @return integer count
#' @noRd
.ofvNobs2pi <- function(fit) {
  .n <- fit$env$nobs2pi
  if (is.null(.n)) {
    .n <- fit$env$nobs
  }
  .n
}

#' Add an objective function row computed from a -2 log-likelihood
#'
#' AIC and BIC use the fit's `df` and `nobs`.  OBJF omits the normal constant
#' unless `adjObf` (on the fit environment, else its control) is `FALSE`.
#' @param fit nlmixr2 fit
#' @param type objective function type (the row name)
#' @param m2ll -2 log-likelihood, with the normal constant
#' @param adjObjf the objective without the normal constant
#' @return fit, invisibly
#' @noRd
.setOfvRow <- function(fit, type, m2ll, adjObjf = m2ll - .ofvNobs2pi(fit) * log(2 * pi)) {
  .env <- fit$env
  .df <- attr(get("logLik", .env), "df")
  .adj <- .env$adjObf
  if (is.null(.adj)) {
    .adj <- fit$control$adjObf
  }
  .tmp <- data.frame(
    OBJF = if (isFALSE(.adj)) m2ll else adjObjf,
    AIC = m2ll + 2 * .df,
    BIC = m2ll + log(.env$nobs) * .df,
    "Log-likelihood" = -m2ll / 2,
    check.names = FALSE
  )
  nlmixrAddObjectiveFunctionDataFrame(fit, .tmp, type)
  invisible(fit)
}

##' Set/get Objective function type for a nlmixr2 object
##'
##' @param x nlmixr2 fit object
##' @param type Type of objective function to use for AIC, BIC, and
##'     $objective.  `"imp"` and `"impmap"` add an importance-sampling
##'     objective from an E-step-only run (`nIter=0`) at the fit's estimates.
##' @return Nothing
##' @author Matthew L. Fidler
##' @export
setOfv <- function(x, type) {
  assertNlmixrFit(x)
  ## event bus: setOfv() modifies the fit in place; emit one fitUpdate on
  ## exit (see rxEvents.R)
  .nlmixr2EventEnter()
  .evName <- .nlmixr2EventObjName(substitute(x))
  on.exit(.nlmixr2EventExitUpdate(returnValue(), x, .evName, "ofv", TRUE, force = TRUE), add = TRUE)
  .objDf <- x$objDf
  .w <- which(tolower(row.names(.objDf)) == tolower(type))
  # an uncalculated (NA) row is a placeholder, so calculate it
  if (length(.w) != 1 || is.na(.objDf$OBJF[.w])) {
    return(.setOfvAdd(x, type))
  }
  .env <- x$env
  # a saem fit names its objective in the fit header; a type it cannot name
  # stops here, before anything is switched
  .extra <- if (!is.null(x$saem)) .saemExtraText(type)
  .objf <- .objDf[.w, "OBJF"]
  .lik <- .objDf[.w, "Log-likelihood"]
  attr(.lik, "df") <- attr(get("logLik", .env), "df")
  attr(.lik, "nobs") <- attr(get("logLik", .env), "nobs")
  class(.lik) <- "logLik"
  .bic <- .objDf[.w, "BIC"]
  .aic <- .objDf[.w, "AIC"]
  assign("OBJF", .objf, .env)
  assign("objf", .objf, .env)
  assign("objective", .objf, .env)
  assign("logLik", .lik, .env)
  assign("AIC", .aic, .env)
  assign("BIC", .bic, .env)
  if (!is.null(.extra)) {
    .env$extra <- .extra
  }
  .env$ofvType <- type
  invisible(x)
}

#' Compute and add an objective function type the fit does not have yet
#' @param x nlmixr2 fit
#' @param type objective function type
#' @return fit, invisibly
#' @noRd
.setOfvAdd <- function(x, type) {
  .type <- tolower(type)
  if (any(.type == c("focei", "foce", "fo"))) {
    return(.setOfvFo(x, .type))
  }
  if (any(.type == c("imp", "impmap"))) {
    return(.setOfvImp(x, .type))
  }
  if (is.null(x$saem)) {
    stop("cannot switch objective function to '", type, "' type", call. = FALSE)
  }
  .setOfvSaemQuad(x, type)
}

#' Add a saem laplace/gauss quadrature objective function
#' @param x saem fit
#' @param type "laplace<nsd>" or "gauss<nnodes>_<nsd>"
#' @return fit, invisibly
#' @noRd
.setOfvSaemQuad <- function(x, type) {
  nlmixrWithTiming(
    paste0(type, "Lik"),
    {
      .q <- .saemParseLikName(type)
      if (is.null(.q)) {
        stop("cannot switch objective function to '", type, "' type", call. = FALSE)
      }
      .setOfvRow(x, type, calc.2LL(x$saem, nnodes.gq = .q[1], nsd.gq = .q[2], x$phiM))
    },
    envir = x
  )
}

##' @rdname setOfv
##' @export
getOfvType <- function(x) {
  return(x$ofvType)
}
