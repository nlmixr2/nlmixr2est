#' Options for the finite-difference covariance in setCov()
#'
#' Used by \code{setCov(fit, "r,s")}, \code{"r"} and \code{"s"}.  Each option
#' left \code{NULL} keeps the value the fit was estimated with, except
#' \code{covFallback}.
#'
#' @inheritParams foceiControl
#' @param covFallback what the requested method may fall back to, as in
#'   \code{foceiControl(covFallback=)}.  \code{NULL} (default) is none:
#'   \code{setCov()} installs the method asked for or stops with an error.  With
#'   a list, a covariance from a method it lists for the request is installed,
#'   with a warning that names it.
#' @param covPrecursor what the covariance may start from, as in
#'   \code{foceiControl(covPrecursor=)}.  Left out, the fit's value is kept;
#'   \code{NULL} uses none.
#' @param covShortcut as in \code{foceiControl(covShortcut=)}; \code{NULL}
#'   (default) keeps the fit's value.
#' @return \code{rsControl} object
#' @author Matt Fidler
#' @seealso \code{\link{setCov}()}
#' @examples
#' rsControl(hessEps = 1e-4)
#' @export
rsControl <- function(
  hessEps = NULL,
  gillKcov = NULL,
  gillStepCov = NULL,
  gillFtolCov = NULL,
  covGillF = NULL,
  covSmall = NULL,
  rmatNorm = NULL,
  smatNorm = NULL,
  covFallback = NULL,
  covPrecursor,
  covShortcut = NULL
) {
  .covFdOptionsAssert(hessEps, gillKcov, gillStepCov, gillFtolCov, covGillF, covSmall, rmatNorm, smatNorm, TRUE)
  if (!is.null(covFallback)) {
    covFallback <- .covFallbackCheck(covFallback)
  }
  # NULL here means none (character(0)), so only a missing value keeps the fit's
  covPrecursor <- if (missing(covPrecursor)) NULL else .covPrecursorCheck(covPrecursor)
  checkmate::assertFlag(covShortcut, null.ok = TRUE)
  .ret <- list(
    hessEps = hessEps,
    gillKcov = gillKcov,
    gillStepCov = gillStepCov,
    gillFtolCov = gillFtolCov,
    covGillF = covGillF,
    covSmall = covSmall,
    rmatNorm = rmatNorm,
    smatNorm = smatNorm,
    covFallback = covFallback,
    covPrecursor = covPrecursor,
    covShortcut = covShortcut
  )
  if (!is.null(.ret$gillKcov)) {
    .ret$gillKcov <- as.integer(.ret$gillKcov)
  }
  .ret <- .ret[!vapply(.ret, is.null, logical(1))]
  class(.ret) <- "rsControl"
  .ret
}

#' @export
rxUiDeparse.rsControl <- function(object, var) {
  # rsControl() drops every option left NULL, so its default has no fields;
  # compare against NULL for each argument instead
  .n <- names(formals(rsControl))
  .deparseControl(object, var, stats::setNames(vector("list", length(.n)), .n), internal = character(0))
}

#' Check the finite-difference covariance options
#'
#' The one check of the options `foceiControl()` sets for the fit and
#' `rsControl()` changes for `setCov()`.
#' @param hessEps,gillKcov,gillStepCov,gillFtolCov,covGillF,covSmall,rmatNorm,smatNorm
#'   the options; see `foceiControl()`
#' @param null.ok `TRUE` accepts `NULL` (an `rsControl()` option that keeps the
#'   fit's value)
#' @return invisibly `TRUE`; an invalid option is an error
#' @noRd
.covFdOptionsAssert <- function(
  hessEps,
  gillKcov,
  gillStepCov,
  gillFtolCov,
  covGillF,
  covSmall,
  rmatNorm,
  smatNorm,
  null.ok = FALSE
) {
  .assertPositiveEps(hessEps, null.ok = null.ok)
  checkmate::assertIntegerish(gillKcov, lower = 0, len = 1, any.missing = FALSE, null.ok = null.ok)
  # the Gill search multiplies its step by gillStepCov to grow it and divides to shrink it
  checkmate::assertNumeric(gillStepCov, lower = 1, len = 1, any.missing = FALSE, finite = TRUE, null.ok = null.ok)
  checkmate::assertNumeric(gillFtolCov, lower = 0, len = 1, any.missing = FALSE, null.ok = null.ok)
  checkmate::assertNumeric(covSmall, lower = 0, len = 1, any.missing = FALSE, finite = TRUE, null.ok = null.ok)
  # the flags are logical or 0/1
  .flags <- list(covGillF = covGillF, rmatNorm = rmatNorm, smatNorm = smatNorm)
  for (.n in names(.flags)) {
    if (
      !checkmate::testIntegerish(.flags[[.n]], lower = 0, upper = 1, any.missing = FALSE, len = 1, null.ok = null.ok)
    ) {
      checkmate::assertLogical(.flags[[.n]], len = 1, any.missing = FALSE, .var.name = .n)
    }
  }
  invisible(TRUE)
}

#' Options for the SAEM stochastic-approximation covariance in setCov()
#'
#' Used by \code{setCov(fit, "sa")}, which runs the SAEM covariance phase at the
#' fit's estimates, after warm-up iterations unless it continues a SAEM fit's
#' own chains.  Every population parameter is held
#' at the fit's estimates throughout (mixture proportions excepted), so the
#' covariance is the one at those estimates.
#'
#' @param nBurn,nEm warm-up iterations that equilibrate the MCMC chains before
#'   the covariance phase, for a fit without SAEM chain history (or with
#'   \code{warmStart = FALSE})
#' @param nSaCov iterations in the covariance phase; more gives a less noisy
#'   covariance
#' @param seed random seed
#' @param warmStart for a SAEM fit, continue the fit's own MCMC chains: the
#'   covariance phase starts from the fit's last iteration with no new warm-up
#'   iterations.  This changes the Monte Carlo path, so the covariance differs
#'   from a cold start by Monte Carlo noise.  Other fits, and SAEM fits that
#'   kept no chain history, always run \code{nBurn}/\code{nEm}.
#' @param saCovAutoStop stop the covariance phase once the Louis information
#'   is stationary, using \code{\link{saemControl}()}'s window test, so
#'   \code{nSaCov} becomes a maximum
#' @return \code{saControl} object
#' @author Matt Fidler
#' @seealso \code{\link{setCov}()}, \code{\link{saemControl}()}
#' @examples
#' saControl(nSaCov = 1000)
#' @export
saControl <- function(
  nBurn = 100L,
  nEm = 100L,
  nSaCov = 500L,
  seed = 99L,
  warmStart = TRUE,
  saCovAutoStop = TRUE
) {
  checkmate::assertIntegerish(nBurn, lower = 0, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(nEm, lower = 0, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(nSaCov, lower = 1, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(seed, len = 1, any.missing = FALSE)
  checkmate::assertLogical(warmStart, len = 1, any.missing = FALSE)
  checkmate::assertLogical(saCovAutoStop, len = 1, any.missing = FALSE)
  .ret <- list(
    nBurn = as.integer(nBurn),
    nEm = as.integer(nEm),
    nSaCov = as.integer(nSaCov),
    seed = as.integer(seed),
    warmStart = warmStart,
    saCovAutoStop = saCovAutoStop
  )
  class(.ret) <- "saControl"
  .ret
}

#' @export
rxUiDeparse.saControl <- function(object, var) .deparseControl(object, var, saControl(), internal = character(0))

#' Options for the importance-sampling covariance in setCov()
#'
#' Used by \code{setCov(fit, "imp")}, which runs frozen importance-sampling EM
#' iterations at the fit's estimates: E-steps only, so the parameters are never
#' updated and the covariance is the one at those estimates.
#'
#' @param nIter frozen EM iterations: E-steps at the fit's estimates, with the
#'   proposal adapting between them (\code{0} and \code{1} are both a single
#'   E-step)
#' @inheritParams impmapControl
#' @return \code{impCovControl} object
#' @author Matt Fidler
#' @seealso \code{\link{setCov}()}, \code{\link{impmapControl}()}
#' @examples
#' impCovControl(isample = 1000)
#' @export
impCovControl <- function(nIter = 1L, isample = 300L, impSeed = 42L, covCrossLegs = 2L) {
  checkmate::assertIntegerish(nIter, lower = 0, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(isample, lower = 1, min.len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(impSeed, len = 1, any.missing = FALSE)
  .ret <- list(
    nIter = as.integer(nIter),
    isample = as.integer(isample),
    impSeed = as.integer(impSeed),
    covCrossLegs = .covCrossLegsArg(covCrossLegs)
  )
  class(.ret) <- "impCovControl"
  .ret
}

# Estimation-control option -> argument of the covariance control it sets,
# for the "sa" and "imp" covariances computed after a fit
.covRecomputeOpt <- list(
  sa = c(
    covSaNBurn = "nBurn",
    covSaNEm = "nEm",
    covSaNCov = "nSaCov",
    covSaSeed = "seed",
    covSaWarmStart = "warmStart",
    covSaAutoStop = "saCovAutoStop"
  ),
  imp = c(
    covImpNIter = "nIter",
    covImpIsample = "isample",
    covImpSeed = "impSeed",
    covImpCrossLegs = "covCrossLegs"
  )
)
.covRecomputeFun <- c(sa = "saControl", imp = "impCovControl")

#' Names of the `covSa*`/`covImp*` estimation-control options
#' @param methods "sa" and/or "imp"
#' @return character vector
#' @noRd
.covRecomputeArgNames <- function(methods = names(.covRecomputeOpt)) {
  unlist(lapply(.covRecomputeOpt[methods], names), use.names = FALSE)
}

#' Check an estimation control's `covSa*`/`covImp*` options
#'
#' Each is checked, and coerced, by the covariance control it sets
#' (`saControl()`/`impCovControl()`); an error names the estimation option.
#' @param args named list of the options a control takes
#' @return `args`, checked and coerced
#' @noRd
.covRecomputeArgs <- function(args) {
  for (.m in names(.covRecomputeOpt)) {
    .o <- .covRecomputeOpt[[.m]]
    .o <- .o[names(.o) %in% names(args)]
    if (length(.o) == 0L) {
      next
    }
    .ctl <- tryCatch(
      do.call(.covRecomputeFun[[.m]], stats::setNames(args[names(.o)], .o)),
      error = function(e) {
        .msg <- conditionMessage(e)
        for (.n in names(.o)) {
          .msg <- gsub(paste0("'", .o[[.n]], "'"), paste0("'", .n, "'"), .msg, fixed = TRUE)
        }
        stop(.msg, call. = FALSE)
      }
    )
    args[names(.o)] <- unclass(.ctl)[.o]
  }
  args
}

#' The `saControl()`/`impCovControl()` an estimation control's options give
#' @param ctl estimation control (or a list of its fields)
#' @param method "sa" or "imp"
#' @return covariance control; an option the control lacks (one saved before
#'   it existed) takes its default
#' @noRd
.covRecomputeControlFrom <- function(ctl, method) {
  .o <- .covRecomputeOpt[[method]]
  .args <- stats::setNames(lapply(names(.o), function(.n) ctl[[.n]]), .o)
  do.call(.covRecomputeFun[[method]], .args[!vapply(.args, is.null, logical(1))])
}

#' @export
rxUiDeparse.impCovControl <- function(object, var) {
  .deparseControl(object, var, impCovControl(), internal = character(0))
}

# storage mode of each rsControl() option, so values from the fit's
# foceiControl (which may round-trip logicals as integers) compare exactly
.rsControlMode <- c(
  hessEps = "double",
  gillKcov = "integer",
  gillStepCov = "double",
  gillFtolCov = "double",
  covGillF = "logical",
  covSmall = "double",
  rmatNorm = "logical",
  smatNorm = "logical",
  covPrecursor = "character",
  covShortcut = "logical"
)

#' The cache key of a covariance method's options
#'
#' \code{setCov()} records the result of this generic for every covariance it
#' computes, and reuses a cached covariance only when the key it asks for is
#' \code{identical()} to the recorded one.  The default key is the control
#' object itself, as a plain list.
#'
#' A package whose covariance depends on more than its control -- a covariance
#' seeded from another covariance on the fit, say -- adds a method for its
#' control class that puts that state in the key, so a change in it recomputes
#' the covariance instead of reinstalling a stale one.  Options that do not
#' change the result (parallel workers, say) can be left out.
#'
#' @param control covariance control object (for example \code{rsControl()})
#' @param fit nlmixr2 fit, or its environment when the key of a built-in
#'   method's defaults is taken
#' @param ... ignored
#' @return named list, compared with \code{identical()}
#' @author Matt Fidler
#' @seealso \code{\link{setCov}()}
#' @examples
#' setCovOptions(saControl(), NULL)
#' @export
setCovOptions <- function(control, fit, ...) {
  UseMethod("setCovOptions")
}

#' @rdname setCovOptions
#' @export
setCovOptions.default <- function(control, fit, ...) {
  if (is.null(control)) {
    return(list())
  }
  unclass(control)
}

#' @rdname setCovOptions
#' @export
setCovOptions.rsControl <- function(control, fit, ...) {
  # entries left NULL are taken from the fit's foceiControl
  .env <- if (is.environment(fit)) fit else .setCovEnv(fit)
  .fc <- if (is.environment(.env)) .env$foceiControl else NULL
  .ret <- lapply(names(.rsControlMode), function(.n) {
    .v <- control[[.n]]
    if (is.null(.v)) {
      .v <- .fc[[.n]]
    }
    if (is.null(.v)) {
      return(NULL)
    }
    switch(
      .rsControlMode[[.n]],
      double = as.double(.v),
      integer = as.integer(.v),
      logical = as.logical(.v),
      character = as.character(.v)
    )
  })
  names(.ret) <- names(.rsControlMode)
  .ret
}

#' Options a covariance method is computed with, as a comparable plain list
#'
#' @param env fit environment
#' @param control covariance control object
#' @param fit nlmixr2 fit (the environment when no fit is at hand)
#' @return named list
#' @noRd
.covOptionsResolve <- function(env, control, fit = env) {
  if (is.null(control)) {
    return(list())
  }
  .ret <- setCovOptions(control, fit)
  if (is.null(.ret)) list() else .ret
}

#' Options `setCov()` is asked to compute `method` with
#'
#' The supplied `control`, else the default of the method's own `control`
#' argument.  A method without a `control` argument has no options, so a
#' supplied `control` is ignored for it (as the method itself ignores it).
#' @param fit nlmixr2 fit
#' @param env fit environment
#' @param method covariance-method name
#' @param args list of the arguments passed through `setCov()`'s `...`
#' @return list(options = named list, explicit = whether a used `control` was
#'   supplied)
#' @noRd
.covOptionsRequested <- function(fit, env, method, args) {
  .m <- utils::getS3method("setCov", .covBaseName(method), optional = TRUE)
  if (is.null(.m) || !("control" %in% names(formals(.m)))) {
    return(list(options = list(), explicit = FALSE))
  }
  # match the arguments the way the method will, so a positional control counts
  .cl <- as.call(c(list(as.name("setCov"), fit = quote(fit), method = quote(method)), args))
  .ctl <- as.list(match.call(.m, .cl))$control
  .explicit <- !is.null(.ctl)
  if (!.explicit) {
    .ctl <- eval(formals(.m)$control, list(fit = fit, method = method), environment(.m))
  }
  list(options = .covOptionsResolve(env, .ctl, fit), explicit = .explicit)
}

#' Default options of a built-in covariance method on a fit
#'
#' The finite-difference methods use the fit's own `foceiControl`, the analytic
#' one has no options, and "sa"/"imp" use their control defaults.
#' @param env fit environment
#' @param name covariance-method name
#' @return named list, or `NULL` when not a built-in method
#' @noRd
.covOptionsDefault <- function(env, name) {
  if (nzchar(.covFdType(name))) {
    .ret <- .covOptionsResolve(env, rsControl())
    # (fo/foi with posthoc = FALSE hold the ETAs in the pass that computes it)
    if (.foceiEtasHeld(env$control) || isFALSE(env$control$posthoc)) {
      # conditional on the ETAs: never the marginal one setCov() computes
      .ret$etasHeld <- TRUE
    }
    return(.ret)
  }
  switch(
    .covBaseName(name),
    analytic = list(),
    sa = .covOptionsResolve(env, saControl()),
    imp = .covOptionsResolve(env, impCovControl()),
    NULL
  )
}

#' Record the options of every covariance a fresh fit holds
#'
#' Only the estimation-time finite-difference and analytic covariances are
#' recorded; any other unrecorded covariance stays unknown.
#' @param env fit environment
#' @return invisibly `TRUE`
#' @noRd
.covOptionsRecordEstimation <- function(env) {
  .names <- names(.covCacheGet(env))
  if (
    exists("cov", envir = env, inherits = FALSE) &&
      .covIsName(env$covMethod)
  ) {
    .names <- c(env$covMethod, .names)
  }
  for (.n in .names) {
    if (!is.null(env$covOptions[[.n]])) {
      next
    }
    if (nzchar(.covFdType(.n)) || identical(.covBaseName(.n), "analytic")) {
      .covOptionsSet(env, .n, .covOptionsDefault(env, .n))
    }
  }
  invisible(TRUE)
}

#' Options a covariance already on the fit was computed with
#'
#' Unrecorded finite-difference and analytic covariances (a fit from before
#' options were recorded) are taken to use the fit's own settings; any other
#' unrecorded covariance is unknown (`NULL`).
#' @param env fit environment
#' @param name covariance-method name
#' @return named list, or `NULL` when unknown
#' @noRd
.covOptionsRecorded <- function(env, name) {
  .rec <- env$covOptions
  if (!is.null(.rec[[name]])) {
    return(.rec[[name]])
  }
  if (nzchar(.covFdType(name)) || identical(.covBaseName(name), "analytic")) {
    return(.covOptionsDefault(env, name))
  }
  NULL
}

#' Does a covariance on the fit match the requested options?
#' @param env fit environment
#' @param name covariance-method name on the fit
#' @param requested requested options
#' @param explicit whether a `control` was supplied
#' @return single logical
#' @noRd
.covOptionsMatch <- function(env, name, requested, explicit) {
  .rec <- .covOptionsRecorded(env, name)
  # an unrecorded estimation-time covariance used the fit's own settings, which
  # is what a call without a control asks for
  if (is.null(.rec)) {
    return(!explicit)
  }
  identical(.rec, requested)
}

#' Record the options a covariance was computed with
#' @param env fit environment
#' @param name covariance-method name
#' @param options options list
#' @return invisibly `TRUE`
#' @noRd
.covOptionsSet <- function(env, name, options) {
  .rec <- env$covOptions
  if (is.null(.rec)) {
    .rec <- list()
  }
  .rec[[name]] <- if (is.null(options)) list() else options
  assign("covOptions", .rec, envir = env)
  invisible(TRUE)
}
