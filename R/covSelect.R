# Choosing a covariance from what the covariance step computed.  The C++ FOCEi step
# computes the R and S matrices a request needs and calls .covSelectFocei() to choose.

# The FOCEi covariance methods that can fall back, and what they can fall back to
.covFallbackMethods <- c("r,s", "r", "s", "analytic")
.covFallbackTargets <- c("r,s", "r", "s")

#' A control's covariance fallbacks
#'
#' A control saved before `covFallback=` existed has none recorded; it gets the default
#' of the control function, the fallbacks it was computed with.
#' @param control a control list
#' @param type control function name, e.g. "foceiControl" or "saemControl"
#' @return named list
#' @noRd
.covFallbackOf <- function(control, type = "foceiControl") {
  .fb <- control[["covFallback"]]
  if (is.list(.fb)) {
    return(.fb)
  }
  eval(formals(get(type, envir = asNamespace("nlmixr2est")))$covFallback)
}

#' Check a control's `covFallback=`
#'
#' @param covFallback named list, one element per covariance method, each the
#'   ordered methods it falls back to
#' @param methods the methods that can have fallbacks
#' @param targets the methods that can be fallbacks
#' @return the list, each element a character vector
#' @noRd
.covFallbackCheck <- function(covFallback, methods = .covFallbackMethods, targets = .covFallbackTargets) {
  if (is.null(covFallback)) {
    return(list())
  }
  if (!is.list(covFallback) || (length(covFallback) > 0L && is.null(names(covFallback)))) {
    stop("'covFallback' must be a named list, e.g. list(\"r,s\" = c(\"r\", \"s\"))", call. = FALSE)
  }
  .n <- names(covFallback)
  if (any(!nzchar(.n)) || anyDuplicated(.n)) {
    stop("'covFallback' needs one uniquely named element per covariance method", call. = FALSE)
  }
  .bad <- setdiff(.n, methods)
  if (length(.bad) > 0L) {
    stop(
      sprintf(
        "'covFallback' names a method without fallbacks: %s (allowed: %s)",
        paste(dQuote(.bad, FALSE), collapse = ", "),
        paste(dQuote(methods, FALSE), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  for (.m in .n) {
    .v <- covFallback[[.m]]
    if (is.null(.v)) {
      .v <- character(0)
    }
    if (!is.character(.v) || anyNA(.v) || anyDuplicated(.v)) {
      stop(sprintf("'covFallback$%s' must be distinct method names", .m), call. = FALSE)
    }
    .bad <- setdiff(.v, setdiff(targets, .m))
    if (length(.bad) > 0L) {
      stop(
        sprintf(
          "'covFallback$%s' cannot fall back to %s (allowed: %s)",
          .m,
          paste(dQuote(.bad, FALSE), collapse = ", "),
          paste(dQuote(setdiff(targets, .m), FALSE), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    covFallback[[.m]] <- .v
  }
  covFallback
}

#' Which of the sandwich, R and S covariances the "r,s" request installs
#'
#' The sandwich, unless an R or S repair, a pseudo-inverse (`checkSandwich`) or a
#' sandwich variance below `covSmall` makes it doubtful; then the one not repaired, or
#' the R, S and sandwich diagonals are compared on the scale the rule was calibrated
#' to (`covR * 2`, `covS * 4`, before issue 666 rescaled them).
#' @param covRS,covR,covS the three covariances
#' @param rstr,sstr labels of R and S ("r", "r+", "|r|", ...)
#' @param checkSandwich whether a repair or pseudo-inverse was needed
#' @param covSmall `foceiControl(covSmall=)`
#' @return "covRS", "covR" or "covS"
#' @noRd
.covSandwichChoice <- function(covRS, covR, covS, rstr, sstr, checkSandwich, covSmall) {
  .rsSmall <- any(abs(diag(covRS)) < covSmall)
  .check2 <- !checkSandwich && .rsSmall
  if (!(checkSandwich || .check2)) {
    return("covRS")
  }
  if (!.check2 && rstr == "r") {
    return("covR")
  }
  if (!.check2 && sstr == "s") {
    return("covS")
  }
  .rsd <- sum(diag(covRS))
  .rSmall <- any(abs(2 * diag(covR)) < covSmall)
  .rd <- sum(2 * diag(covR))
  .sSmall <- any(abs(4 * diag(covS)) < covSmall)
  .sd <- sum(4 * diag(covS))
  if (.rsSmall && .sSmall && .rSmall) {
    "covRS"
  } else if (.rsSmall && .sSmall && !.rSmall) {
    "covR"
  } else if (.rsSmall && !.sSmall && .rSmall) {
    "covS"
  } else if (.rsd > .rd) {
    if (.rd > .sd) "covS" else "covR"
  } else if (.rsd > .sd) {
    "covS"
  } else {
    "covRS"
  }
}

#' What the state of an R or S matrix says about it (see `.covSelectFocei()`)
#' @param st 0 not computed, 1 usable, 2 not positive definite, 3 not computable
#' @return description
#' @noRd
.covMatState <- function(st) {
  c("not computed", "usable", "not PD", "failed")[st + 1L]
}

#' Why an S matrix is singular whatever the data, or `""`
#'
#' S is a sum of one outer product per subject, so it is singular when fewer
#' subjects add a score than it has parameters.  At the optimum the subjects'
#' scores sum to zero, and then as many subjects as parameters are too few as
#' well; with a prior or population penalty they do not (`attr(S, "sumZero")` is
#' `FALSE`).  `foceiSScored()` in src/inner.cpp says which scores count (not a
#' zero or a substituted one) and sends the number with S as `attr(S, "nScore")`;
#' C++ applies this rule to the theta-only S.
#' @param S an S matrix
#' @param nsub the number of subjects, when S carries no count
#' @return the text
#' @noRd
.covSFewSubjects <- function(S, nsub = NA_integer_) {
  .n <- attr(S, "nScore")
  if (is.null(.n)) {
    .n <- nsub
  }
  .zero <- !isFALSE(attr(S, "sumZero"))
  if (!isTRUE(.n - .zero < nrow(S))) {
    return("")
  }
  sprintf("%d subjects %s %d parameters", as.integer(.n), if (.zero) "<=" else "<", nrow(S))
}

#' Why a FOCEi R or S matrix is not positive definite, naming the parameters
#'
#' An S with too few subjects for its parameters is said to be that
#' (`.covSFewSubjects()`).
#' @param env fit environment (`R.0`/`S0`, `thetaNames`, `skipCov`)
#' @param x "R" or "S"
#' @param nsub number of subjects
#' @return the text, or `""` when nothing can be named
#' @noRd
.covFoceiMatWhy <- function(env, x, nsub = NA_integer_) {
  .m <- get0(if (x == "R") "R.0" else "S0", envir = env, inherits = FALSE)
  if (!is.matrix(.m) || nrow(.m) != ncol(.m) || nrow(.m) == 0L) {
    return("")
  }
  if (x == "S") {
    .few <- .covSFewSubjects(.m, nsub)
    if (nzchar(.few)) {
      return(.few)
    }
  }
  .tn <- get0("thetaNames", envir = env, inherits = FALSE)
  .sk <- get0("skipCov", envir = env, inherits = FALSE)
  if (!is.character(.tn) || !is.logical(.sk) || length(.sk) < length(.tn)) {
    return("")
  }
  .nm <- .tn[!.sk[seq_along(.tn)]]
  if (length(.nm) != nrow(.m)) {
    return("")
  }
  dimnames(.m) <- list(.nm, .nm)
  .covSingularWhy(.covSingularAt(0.5 * (.m + t(.m))))
}

#' The warning that a requested covariance was not used
#'
#' The warning stays under 75 characters, the width a `$runInfo` line renders in
#' (CLAUDE.md): `why` is clipped to fit, and a request and tail too long to leave it
#' ten characters clip the whole line.
#' @param request the requested method
#' @param why why it was not used
#' @param tail what was done instead
#' @return the warning text
#' @noRd
.covNotUsableMsg <- function(request, why, tail) {
  checkmate::assertString(request)
  checkmate::assertString(why)
  checkmate::assertString(tail)
  .fixed <- cli::ansi_nchar(sprintf("\"%s\" not usable (); %s", request, tail), type = "width")
  .why <- .covClip(why, max(10L, .covWarnWidth - .fixed))
  .covClip(sprintf("\"%s\" not usable (%s); %s", request, .why, tail))
}

#' The one warning a covariance walk gives when it falls back or gives none
#'
#' @param request the requested method
#' @param tried `covTried`: each method tried and its outcome ("used" or why not)
#' @param installed label of the installed covariance, or `NULL` for none
#' @return the warning text, or `NULL` when the request was used as it is
#' @noRd
.covTriedSummary <- function(request, tried, installed) {
  .why <- tried$outcome[tried$outcome != "used"]
  if (length(.why) == 0L) {
    return(NULL)
  }
  .covNotUsableMsg(
    request,
    paste(unique(.why), collapse = "; "),
    if (is.null(installed)) "no covariance" else sprintf("installed \"%s\"", installed)
  )
}

#' Add a method and its outcome to the record of a covariance choice
#' @param acc environment holding `tried`, the list of rows
#' @param method covariance method
#' @param outcome "used" or why it was not
#' @return invisibly `acc`
#' @noRd
.covTriedAdd <- function(acc, method, outcome) {
  acc$tried[[length(acc$tried) + 1L]] <- .covTriedRow(method, outcome)
  invisible(acc)
}

#' Choose the FOCEi covariance from the R and S matrices the C++ step computed
#'
#' The request first; when its matrices are not usable, the methods `fallback` lists,
#' in order (a request that needs R falls to "s" when R is not usable, "r,s" to "r" when
#' S is not); a doubtful sandwich is checked by `.covSandwichChoice()`, which may only
#' pick a listed method; a covariance whose variances are all below 1e-7 is none.
#' Installs `env$cov`, `env$covMethod` (the label, e.g. "r,s", "r+", "|s|") and
#' `env$covTried` (each method tried and why it was not used) and gives the warnings.
#' A `covType = "analytic"` request the analytic R declined heads `covTried` with
#' its full reason (`env$.analyticReason`) and is the request the warning names,
#' with the short one (`env$.analyticReasonShort`).
#' @param env fit environment (`covR`, `covS`, `covRS` and the S inverse `.covSinv`)
#' @param req requested slot: 1 "r,s", 2 "r", 3 "s"
#' @param rState,sState each matrix: 0 not computed, 1 usable, 2 not positive definite,
#'   3 its computation failed
#' @param rstr,sstr labels of R and S
#' @param checkSandwich whether a repair or pseudo-inverse was needed
#' @param sHasZero whether a subject's S score had to be substituted
#' @param covSmall `foceiControl(covSmall=)`
#' @param fallback methods the request may fall back to (`foceiControl(covFallback=)`)
#' @param nsub number of subjects, for why S is singular
#' @param analyticR whether R is the one the analytic step computed; an R that is not usable
#'   is then named "analytic" (a used one is "r", like any R)
#' @return list(slot = 0 (none), 1, 2 or 3, label)
#' @noRd
.covSelectFocei <- function(
  env,
  req,
  rState,
  sState,
  rstr,
  sstr,
  checkSandwich,
  sHasZero,
  covSmall,
  fallback = c("r", "s"),
  nsub = NA_integer_,
  analyticR = FALSE
) {
  .names <- c("r,s", "r", "s")
  .acc <- new.env(parent = emptyenv())
  .acc$tried <- list()
  .request <- .names[req]
  .short <- NULL
  if (exists(".analyticReason", envir = env, inherits = FALSE)) {
    .covTriedAdd(.acc, "analytic", get(".analyticReason", envir = env))
    .request <- "analytic"
    .short <- get0(".analyticReasonShort", envir = env, inherits = FALSE)
  }
  .cur <- req
  .which <- ""
  .why <- c(
    R = if (rState == 2L) .covFoceiMatWhy(env, "R", nsub) else "",
    S = if (sState == 2L) .covFoceiMatWhy(env, "S", nsub) else ""
  )
  .state <- function(x, st) {
    .s <- paste(x, .covMatState(st))
    if (nzchar(.why[[x]])) paste0(.s, ": ", .why[[x]]) else .s
  }
  if (req %in% c(1L, 2L) && rState != 1L) {
    if (analyticR) {
      .request <- "analytic"
    }
    .covTriedAdd(.acc, if (analyticR) "analytic" else .names[req], .state("R", rState))
    .cur <- if ("s" %in% fallback) 3L else 0L
  }
  if (.cur == 2L) {
    .which <- "covR"
  }
  if (.cur %in% c(1L, 3L)) {
    if (sState == 2L || sState == 3L) {
      .covTriedAdd(.acc, .names[.cur], .state("S", sState))
      if (.cur == 1L && "r" %in% fallback) {
        .which <- "covR"
        .cur <- 2L
      } else {
        .cur <- 0L
      }
    } else if (sState == 1L) {
      if (.cur == 1L) {
        .which <- .covSandwichChoice(env$covRS, env$covR, env$covS, rstr, sstr, checkSandwich, covSmall)
        if (.which != "covRS" && !(c(covR = "r", covS = "s")[[.which]] %in% fallback)) {
          .which <- "covRS"
        }
        if (.which != "covRS") {
          .covTriedAdd(.acc, "r,s", "sandwich doubtful")
        }
        .cur <- c(covRS = 1L, covR = 2L, covS = 3L)[[.which]]
      } else {
        .which <- ".covSinv"
      }
    }
  }
  if (.cur != 0L && nzchar(.which)) {
    .cov <- get(.which, envir = env, inherits = FALSE)
    if (all(diag(.cov) < 1e-7)) {
      .covTriedAdd(.acc, .names[.cur], "all variances < 1e-7")
      .cur <- 0L
      if (exists("cov", envir = env, inherits = FALSE)) rm(list = "cov", envir = env)
    } else {
      assign("cov", .cov, envir = env)
      .covTriedAdd(.acc, .names[.cur], "used")
    }
  }
  .tried <- do.call(rbind, .acc$tried)
  assign("covTried", .tried, envir = env)
  # the warning names the analytic step alone; covTried keeps what it said in full
  .triedW <- .tried
  if (!is.null(.short)) {
    .triedW$outcome[1L] <- .short
  }
  if (.cur == 0L) {
    .w <- .covTriedSummary(.request, .triedW, NULL)
    if (!is.null(.w)) {
      .covWarn(.w)
    }
    .w <- .why[nzchar(.why)]
    .covWarn(if (length(.w) == 0L) "covariance step failed" else paste0("covariance step failed: ", .w[[1L]]))
    return(list(slot = 0L, label = "failed"))
  }
  if (sHasZero) {
    .covWarn("S matrix had problems solving for some subject and parameters")
  }
  .doWarn <- FALSE
  if (.cur != 3L) {
    if (rstr == "|r|") {
      .covWarn("R matrix non-positive definite but corrected by R = sqrtm(R%*%R)")
      .doWarn <- TRUE
    } else if (rstr == "r+") {
      .covWarn("R matrix non-positive definite but corrected (because of cholAccept)")
      .doWarn <- TRUE
    }
  }
  if (.cur == 1L) {
    if (sstr == "|s|") {
      .covWarn("S matrix non-positive definite but corrected by S = sqrtm(S%*%S)")
      .doWarn <- TRUE
    } else if (sstr == "s+") {
      .covWarn("S matrix non-positive definite but corrected (because of cholAccept)")
      .doWarn <- TRUE
    }
    if (.doWarn) {
      .covWarn("sandwich matrix corrected; compare it to $covR or $covS")
    }
    .label <- paste0(rstr, ",", sstr)
  } else if (.cur == 2L) {
    .label <- rstr
  } else {
    .label <- sstr
  }
  .w <- .covTriedSummary(.request, .triedW, .label)
  if (!is.null(.w)) {
    .covWarn(.w)
  }
  assign("covMethod", .label, envir = env)
  list(slot = .cur, label = .label)
}

#' Fall back, after the fit, to a covariance from another computation
#'
#' When a FOCEi-family fit's own covariance step gave none, the methods its
#' `covFallback` lists for the request that the step does not compute ("sa", "imp")
#' are recomputed at the estimates, in order, until one installs; each is added to
#' `env$covTried`.  Each runs with the control's `covSa*`/`covImp*` options.
#' @param fit the finalized fit
#' @return invisibly whether one was installed
#' @noRd
.covFallbackAfterFit <- function(fit) {
  .env <- tryCatch(fit$env, error = function(e) NULL)
  if (!is.environment(.env)) {
    return(invisible(FALSE))
  }
  .ctl <- tryCatch(.env$foceiControl, error = function(e) NULL)
  if (!is.list(.ctl) || !checkmate::testIntegerish(.ctl$covMethod, len = 1L)) {
    return(invisible(FALSE))
  }
  if (is.matrix(.env$cov) && !identical(.env$covMethod, "failed")) {
    return(invisible(FALSE))
  }
  .req <- .covMethodFromSlot(as.integer(.ctl$covMethod), if (is.null(.ctl$covType)) "fd" else .ctl$covType)
  if (!nzchar(.req)) {
    return(invisible(FALSE))
  }
  .fb <- .covFallbackOf(.ctl)[[.req]]
  .acc <- new.env(parent = emptyenv())
  .acc$tried <- if (is.data.frame(.env$covTried)) list(.env$covTried) else list()
  .ok <- FALSE
  for (.m in .fb[!(.fb %in% .covFallbackTargets)]) {
    .cc <- .covRecomputeControlFrom(.ctl, .m)
    .r <- tryCatch(.covRecompute(fit, .m, .cc), error = function(e) NULL)
    .ok <- isTRUE(tryCatch(.covInstallResult(.env, .r, warn = TRUE, what = .m), error = function(e) FALSE))
    # only a covariance that is the one asked for ran with these options
    if (.ok && .covSameName(.m, .env$covMethod)) {
      .covOptionsSet(.env, .m, .covOptionsResolve(.env, .cc))
    }
    .covTriedAdd(.acc, .m, if (.ok) "used" else "could not be computed")
    if (.ok) {
      break
    }
  }
  if (length(.acc$tried) > 0L) {
    assign("covTried", do.call(rbind, .acc$tried), envir = .env)
  }
  invisible(.ok)
}

#' Cache the theta-only covariances the covariance step computed
#'
#' The "r", "s" and "r,s" covariances (`covR`, `covS`, `covRS`) that pass
#' `.covGuard()`, except the installed one, so `setCov()` swaps to them without
#' computing anything.  With `covType = "analytic"` `covR` is the analytic one and
#' is not kept as "r".
#' @param env fit environment
#' @param control the fit's `foceiControl()`
#' @return invisibly `env`
#' @noRd
.foceiCacheThetaCov <- function(env, control) {
  if (!is.environment(env)) {
    return(invisible(env))
  }
  .analytic <- identical(control$covType, "analytic")
  .slots <- c(r = "covR", s = "covS", "r,s" = "covRS")
  for (.n in names(.slots)) {
    if (.analytic && .n != "s") {
      next
    }
    .cov <- get0(.slots[[.n]], envir = env, inherits = FALSE)
    if (!is.matrix(.cov) || .covSameName(.n, env$covMethod) || !.covGuard(.cov)$ok) {
      next
    }
    .covCacheAdd(env, .n, .cov)
  }
  invisible(env)
}
