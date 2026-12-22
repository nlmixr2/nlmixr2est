#' Generic for nlmixr2 estimation methods
#'
#' @param env Environment for the nlmixr2 estimation routines.
#'
#' This needs to have:
#'
#' - rxode2 ui object in `$ui`
#'
#' - data to fit in the estimation routine in `$data`
#'
#' - control for the estimation routine's control options in `$ui`
#'
#' @param ... Other arguments provided to `nlmixr2Est()` provided for
#'   flexibility but not currently used inside nlmixr
#'
#' @return nlmixr2 fit object
#'
#' @author Matthew Fidler
#'
#' @details
#'
#' This is a S3 generic that allows others to use the nlmixr2
#'   environment to do their own estimation routines
#'
#' A prior distribution given in the `ini({})` block is never silently
#' ignored.  Before dispatching, `nlmixr2Est()` refuses any prior the
#' method cannot use, so a method that does not handle priors gets that
#' for free and a model carrying one fails with an explanation instead
#' of being fit to something other than what it says.
#'
#' A method says what it supports with an attribute on itself:
#'
#' ```
#' attr(nlmixr2Est.myMethod, "nlmixr2Priors") <- "general"
#' ```
#'
#' - `"none"`, which is also what an absent attribute means -- the
#'   method cannot use priors at all
#' - `"theta"` -- priors on population parameters only (`dnorm()`,
#'   `dcauchy()`, `stdNormal()` and the `multiNormal()` family among
#'   thetas); anything referencing an omega element is refused.  No
#'   FOCEi-family method uses this level -- they declare `"general"`.
#' - `"general"` -- everything the shared kernel's `"general"` method
#'   covers: the above, plus a normal prior directly on an omega element
#'   and a textbook inverse-Wishart on an omega block.  This is what
#'   `est="focei"` and the rest of its family declare.
#' - `"nwpri"` -- normal priors and degrees of freedom on an omega block
#'   (`invWishart(4)`), evaluated the way a NONMEM NWPRI model works; a
#'   normal prior on the omega values themselves is refused
#' - `"tnpri"` -- normal priors including directly on omega elements
#'   (Monolix's/NONMEM's own-estimation joint-normal assumption);
#'   `dcauchy()` and `invWishart()` are refused
#' - `"all"` -- the method handles everything, so nothing is checked
#'
#' A repeated omega block (`same()`) ties its copies' variances to its
#' master's.  A model with one is refused by any method that has not said it
#' keeps that tie, so a method that would estimate the copies apart fails with
#' an explanation instead of dropping the tie.  A method says so with
#'
#' ```
#' attr(nlmixr2Est.myMethod, "sameBlock") <- TRUE
#' ```
#'
#' when it estimates the copies as one, and the refusal then names it among the
#' methods that keep the tie; or with
#'
#' ```
#' attr(nlmixr2Est.myMethod, "sameBlock") <- "fixed"
#' ```
#'
#' when it does not estimate omega at all (it takes the model's omega as
#' given), so it is accepted but not named.  `attr(nlmixr2Est.myMethod,
#' "iovSame") <- TRUE`, which lets a method use the repeated-block expansion
#' of inter-occasion variability (`iovMethod = "omega"`), says the same as
#' `"sameBlock"` `TRUE`.
#'
#' @md
#' @export
nlmixr2Est <- function(env, ...) {
  .shi21RatioCensor()
  on.exit({
    .nlmixr2clearPipe()
    nlmixr2global$nlmixr2SimInfo <- NULL
  })
  if (is.null(nlmixr2global$etTransMemo)) {
    # as in nlmixr2(), for a direct call
    nlmixr2global$etTransMemo <- list()
    on.exit(nlmixr2global$etTransMemo <- NULL, add = TRUE)
  }
  if (!exists("ui", envir = env)) {
    stop("need 'ui' object", call. = FALSE)
  } else if (!inherits(get("ui", envir = env), "rxUi")) {
    stop("'ui' is not an rxode2 object", call. = FALSE)
  }
  # here, not in nlmixr2Est0(): nlmixr2CreateOutputFromUi() and a direct call skip that
  .modelDoseCheck(get("ui", envir = env), class(env)[1])
  if (!inherits(env, "output")) {
    # this estimation's only: a later output pass must not read it
    .iniDf00 <- nlmixr2global$nlmixr2EstEnv$iniDf0
    on.exit(nlmixr2global$nlmixr2EstEnv$iniDf0 <- .iniDf00, add = TRUE)
    nlmixr2global$nlmixr2EstEnv$iniDf0 <- data.frame(get("ui", envir = env)$iniDf)
    # nlmixr2CreateOutputFromUi() reads iniDf0 above only inside a run
    .depth <- nlmixr2global$nlmixr2EstEnv$estDepth
    if (is.null(.depth)) {
      .depth <- 0L
    }
    nlmixr2global$nlmixr2EstEnv$estDepth <- .depth + 1L
    on.exit(nlmixr2global$nlmixr2EstEnv$estDepth <- .depth, add = TRUE)
  }
  if (!exists("data", envir = env)) {
    stop("need 'data' object", call. = FALSE)
  } else if (!inherits(get("data", envir = env), "data.frame")) {
    stop("'data' is not a data.frame", call. = FALSE)
  }
  assign("data", as.data.frame(get("data", envir = env)), envir = env)
  if (!exists("control", envir = env)) {
    stop("need 'control' object", call. = FALSE)
  } else if (is.null(get("control", envir = env))) {} else {}
  if (!exists("table", envir = env)) {
    stop("need 'table' object", call. = FALSE)
  } else if (is.null(get("table", envir = env))) {}
  ## a prior the dispatched method cannot use is an error rather than
  ## something quietly dropped; checked here so that every method,
  ## including those registered by other packages, is covered
  .nlmixr2AssertPriors(env)
  ## a registered interceptor may claim the estimation (e.g. nlmixr2nn trains an
  ## embedded nn() network transparently under a standard est); if it returns
  ## non-NULL that is the fit.
  .intercepted <- .nlmixr2RunEstInterceptors(env)
  if (!is.null(.intercepted)) {
    return(.intercepted)
  }
  if (.nmStopFileStart(get("control", envir = env))) {
    on.exit(.nmStopFileEnd(), add = TRUE)
  }
  UseMethod("nlmixr2Est")
}

#' Show all the current estimation methods
#'
#' @return List of supported nlmixr2 estimation options (est=...)
#' @examples
#' nlmixr2AllEst()
#' @export
nlmixr2AllEst <- function() {
  .ret <- vapply(
    as.character(utils::methods("nlmixr2Est")),
    function(est) {
      substr(est, 12, nchar(est))
    },
    character(1),
    USE.NAMES = FALSE
  )
  .ret[!(.ret %in% c("default", "output"))]
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.default <- function(env, ...) {
  .curEst <- class(env)[1]
  .lines <- .nlmixr2EstTypeLines(current = .curEst)
  if (length(.lines) == 0L) {
    stop(
      "nlmixr2 estimation '",
      .curEst,
      "' not supported\n can be one of '",
      paste(nlmixr2AllEst(), collapse = "', '"),
      "'",
      call. = FALSE
    )
  }
  stop(
    "nlmixr2 estimation '",
    .curEst,
    "' not supported; available methods:\n",
    paste(.lines, collapse = "\n"),
    call. = FALSE
  )
}

#' Carry the bounds of the mixture proportions over with their estimates
#'
#' A fit drops bounds it did not use (`.nlmixr2FitUpdateParams()`); the original
#' model's would come back under an estimate outside them.
#' @param iniDf the original model's `iniDf`
#' @param fitted the fit's `iniDf`
#' @param mix names of the mixture proportions
#' @return `iniDf`
#' @noRd
.copyMixBounds <- function(iniDf, fitted, mix) {
  .w <- which(iniDf$name %in% intersect(mix, fitted$name))
  .f <- match(iniDf$name[.w], fitted$name)
  iniDf$lower[.w] <- fitted$lower[.f]
  iniDf$upper[.w] <- fitted$upper[.f]
  iniDf
}

#' For models with zero omega values or fixed values, update the
#' original model
#'
#' @param ret input for updating
#' @param env estimation environment holding the per-call restore info
#' @return nothing, called for side effects
#' @noRd
#' @author Matthew L. Fidler
.nlmixrEstUpdatesOrigModel <- function(ret, env = NULL) {
  .ui <- try(ret$ui, silent = TRUE)
  if (inherits(.ui, "try-error")) {
    return(ret)
  }
  # Prefer the per-call copies stashed on the estimation environment by
  # .preProcessHooksRun(); the globals are wiped by any nested nlmixr2() call
  # during estimation (setOfv/addCwres/...), which dropped zero etas from the
  # final model (issue #741).  Fall back to the globals for direct
  # nlmixr2Est() paths that did not run the pre-process hooks.
  if (is.environment(env) && exists("nlmixrPureInputUi", envir = env, inherits = FALSE)) {
    .pureInputUi <- env$nlmixrPureInputUi
  } else {
    .pureInputUi <- nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi
  }
  if (is.environment(env) && exists("uiUnfix", envir = env, inherits = FALSE)) {
    .uiUnfix <- env$uiUnfix
  } else {
    .uiUnfix <- nlmixr2global$nlmixr2EstEnv$uiUnfix
  }
  if (inherits(.ui, "rxUi")) {
    # this needs to be in reverse order of the changes, which means apply zero omegas then fixed
    if (!is.null(.pureInputUi)) {
      .final <- .pureInputUi
      .finalIni <- .final$iniDf
      .iniDf <- .ui$iniDf
      .theta <- .iniDf[is.na(.iniDf$neta1), ]
      for (.i in seq_along(.theta$name)) {
        .w <- which(.finalIni$name == .theta$name[.i])
        if (length(.w) == 1) {
          .finalIni$est[.w] <- .theta$est[.i]
        }
      }
      .etas <- .iniDf[!is.na(.iniDf$neta1), , drop = FALSE]
      if (length(.etas$name) > 0) {
        .etaNames <- .etas[.etas$neta1 == .etas$neta2, "name"]
        ## Only map etas that also exist in the pure input model.  A fit
        ## may re-express etas that are absent from the input model (e.g.
        ## SAEM expands an IOV eta into per-occasion id-level etas plus a
        ## variance theta); those cannot be mapped back by name and their
        ## variance is restored via the theta loop above.
        .etaNames <- .etaNames[.etaNames %in% .finalIni$name]
        .etaFinal <- vapply(
          .etaNames,
          function(n) {
            .finalIni[which(.finalIni$name == n), "neta1"]
          },
          double(1),
          USE.NAMES = TRUE
        )

        .etaCur <- vapply(
          .etaNames,
          function(n) {
            .etas[which(.etas$name == n), "neta1"]
          },
          double(1),
          USE.NAMES = TRUE
        )
        for (.i in seq_along(.etas$name)) {
          .eta1 <- .etaFinal[names(.etaCur)[which(.etas$neta1[.i] == .etaCur)]]
          .eta2 <- .etaFinal[names(.etaCur)[which(.etas$neta2[.i] == .etaCur)]]
          .finalIni$est[which(.finalIni$neta1 == .eta1 & .finalIni$neta2 == .eta2)] <- .etas$est[.i]
        }
      }
      assign("iniDf", .copyMixBounds(.finalIni, .iniDf, .ui$mixProbs), .final)
      assign("ui", .final, envir = ret$env)
      assign("omega", .final$omega, envir = ret$env)
      .minfo("initial model updated with final estimates, some zero etas are excluded from output")
    }
    if (!is.null(.uiUnfix)) {
      # Adjust to original model without literal fix
      .final <- .uiUnfix
      .iniDf0 <- ret$env$ui$iniDf
      .iniDf2 <- .final$iniDf
      .iniDf2$est <- vapply(
        .iniDf2$name,
        function(n) {
          .w <- which(.iniDf0$name == n)
          if (length(.w) == 1L) {
            return(.iniDf0$est[.w])
          }
          .iniDf2[.iniDf2$name == n, "est"]
        },
        double(1),
        USE.NAMES = FALSE
      )
      assign("iniDf", .copyMixBounds(.iniDf2, .iniDf0, ret$env$ui$mixProbs), envir = .final)
      assign("ui", .final, envir = ret$env)
      assign("fixef", .final$theta, envir = ret$env)
    }
  }
  nlmixr2global$nlmixr2EstEnv$uiUnfix <- NULL
  nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi <- NULL
}

.tablePassthrough <- c("addDosing", "subsetNonmem", "cores", "keep", "drop")

#' Set the shi21 step-search treatment of censored ratios
#'
#' Reads `getOption("nlmixr2est.shi21RatioCensor")`, one of `"legacy"`,
#' `"detected"`, `"substitute"` or `"lmomco"` (#1188).
#'
#' @param type treatment name; defaults to the option
#' @return the previous treatment name, invisibly
#' @noRd
.shi21RatioCensor <- function(type = getOption("nlmixr2est.shi21RatioCensor", "detected")) {
  .types <- c("legacy", "detected", "substitute", "lmomco")
  type <- match.arg(type, .types)
  invisible(.types[shi21RatioCensorSet(match(type, .types) - 1L) + 1L])
}

#' Put back the copy of the fit environment taken before a retry
#'
#' The retry bookkeeping env (`.envReset`) carries the saved copy in `$env`; the
#' items of `.envReset` itself are the bookkeeping (`reset`, `ret`, ...) and
#' must never be copied into the fit environment, or the fit loses its `ui`.
#'
#' @param env fit environment to restore
#' @param saved saved copy of the fit environment
#' @return `env`, invisibly
#' @noRd
.restoreEnvCopy <- function(env, saved) {
  rm(list = ls(envir = env, all.names = TRUE), envir = env)
  for (.item in ls(envir = saved, all.names = TRUE)) {
    assign(.item, get(.item, envir = saved), envir = env)
  }
  invisible(env)
}

#' Call nlmixr2Est wrapped to collect the warnings
#'
#'
#' @param env nlmixr2 estimate call
#' @param ... Other parameters
#' @return nlmixr2 object
#' @author Matthew L. Fidler
#' @noRd
nlmixr2Est0 <- function(env, ...) {
  # the zero-start scales are for this estimation only (#1228)
  on.exit(nlmixr2global$nlmixr2EstEnv$zeroThetaScale <- NULL, add = TRUE)
  rxode2::rxUnloadAll()
  .ui <- rxode2::rxUiDecompress(get("ui", env))
  assign("ui", .ui, envir = env)
  # likelihood penalties are on for this (outermost) estimation only
  if (.likPenaltyActivate(env)) {
    on.exit(.likPenaltyDeactivate(), add = TRUE)
  } else if (isTRUE(nlmixr2global$likPenaltyActive)) {
    .omMap <- .likPenaltyOmegaMapNest(env)
    on.exit(.likPenaltyOmegaMapSet(.omMap), add = TRUE)
  }
  # a fit a method runs for its objective is nested; one run after the
  # estimation (.agqRefine(), .odeSettleCheck()) stands on its own
  .penNested <- isTRUE(nlmixr2global$likPenaltyInMethod)
  nlmixr2global$likPenaltyInMethod <- TRUE
  on.exit(nlmixr2global$likPenaltyInMethod <- .penNested, add = TRUE)
  if (!exists("missingTable", envir = env)) {
    assign("missingTable", FALSE, envir = env)
  }
  if (!exists("missingControl", envir = env)) {
    assign("missingControl", FALSE, envir = env)
  }
  if (!exists("missingEst", envir = env)) {
    assign("missingEst", FALSE, envir = env)
  }
  if (inherits(env$ui, "rxUi")) {
    .modelName <- env$ui$modelName
    # rebuilding from ui$fun() drops the bounded-transform specs; the table step of a
    # fit (saem's output call) still needs them to back-transform its parameters
    .boundedTransforms <- env$ui$boundedTransforms
    assign("ui", .rxUiDecompressModelFun(env$ui), envir = env) # re-evaluate so it doesn't overwrite inital ui
    assign("modelName", .modelName, envir = env$ui)
    if (!is.null(.boundedTransforms)) env$ui$boundedTransforms <- .boundedTransforms
  }
  .doIt <- TRUE
  if (is.null(get("missingTable", envir = env))) {} else if (get("missingTable", envir = env)) {} else {
    .doIt <- FALSE
  }
  if (.doIt) {
    .meta <- get("ui", envir = env)$meta
    if (is.null(get("table", envir = env))) {
      assign("table", tableControl(), envir = env)
    }
    if (!is.environment(.meta)) {
      .meta <- new.env(parent = emptyenv())
    }
    .table <- get("table", envir = env)
    for (.elt in .tablePassthrough) {
      if (exists(.elt, envir = .meta)) {
        .table[[.elt]] <- .meta[[.elt]]
      }
    }
    assign("table", .table, envir = env)
  }
  .envReset <- new.env(parent = emptyenv())
  .envReset$reset <- TRUE
  if (!getOption("nlmixr2.resetCache", TRUE)) {
    .envReset$ret <- .collectWarn(nlmixr2Est(env, ...), lst = TRUE)
  } else {
    .envReset$reset <- TRUE
    .envReset$env <- new.env(parent = emptyenv())
    lapply(ls(envir = env, all.names = TRUE), function(item) {
      assign(item, get(item, envir = env), envir = .envReset$env)
    })
    .envReset$cacheReset <- FALSE
    .envReset$unload <- FALSE
    class(.envReset) <- class(env)
    if (length(get("reset", envir = .envReset)) != 1) {
      assign("reset", TRUE, envir = .envReset)
    }
    while (get("reset", envir = .envReset)) {
      assign("reset", FALSE, envir = .envReset)
      ret <- .collectWarn(nlmixr2Est(env, ...), lst = TRUE, collectErr = TRUE)
      if (!is.null(ret[[1]]) || !exists("ret", envir = .envReset, inherits = FALSE)) {
        # Store on first pass unconditionally; later retries only overwrite if
        # they produced a model, so a NULL retry (e.g. monolix create-only, saemix) doesn't clobber an earlier success.
        assign("ret", ret, envir = .envReset)
      }
      if (length(ret$error) > 0) {
        if (any(regexpr(pattern = "not provided by package", text = ret$error) != -1)) {
          if (get("cacheReset", envir = .envReset)) {
            .malert("unsuccessful cache reset; try manual reset with 'rxode2::rxClean()'")
            stop(paste(ret$error, collapse = "\n"), call. = FALSE)
          } else {
            # reset
            .restoreEnvCopy(env, .envReset$env)

            gc()
            .minfo("try resetting cache")
            rxode2::rxClean()
            assign("cacheReset", TRUE, envir = .envReset)
            assign("reset", TRUE, envir = .envReset)
            .msuccess("done")
          }
        } else if (any(regexpr("maximal number of DLLs reached", ret$error) != -1)) {
          if (.envReset$unload) {
            .malert("Could not unload rxode2 models, try restarting R")
            stop(paste(ret$error, collapse = "\n"), call. = FALSE)
          } else {
            # reset
            .restoreEnvCopy(env, .envReset$env)
            gc()
            .minfo("try resetting cache and unloading all rxode2 models")
            rxode2::rxUnloadAll(TRUE) # make sure this is actually unloading models
            try(rxode2::rxUnloadAll())
            rxode2::rxClean()
            assign("unload", TRUE, envir = .envReset)
            assign("reset", TRUE, envir = .envReset)
            .msuccess("done")
          }
        } else {
          stop(paste(ret$error, collapse = "\n"), call. = FALSE)
        }
      }
      if (length(get("reset", envir = .envReset)) != 1) assign("reset", TRUE, .envReset)
    }
  }
  .lst <- get("ret", envir = .envReset)
  .ret <- .lst[[1]]
  # prefer the per-call copy stashed on env (the global is wiped by nested
  # estimation calls, e.g. the vae post-fit covariance recompute)
  .hookWarn <- if (is.environment(env) && exists("preProcessHookWarnings", envir = env, inherits = FALSE)) {
    env$preProcessHookWarnings
  } else {
    nlmixr2global$preProcessHookWarnings
  }
  .warnings <- c(.hookWarn, .lst[[2]])
  .warnings <- .filterSyntheticIovMuWarnings(.warnings, get("ui", envir = env))
  if (
    inherits(.ret, "nlmixr2FitCore") ||
      inherits(.ret, "nlmixr2Fit")
  ) {
    .nlmixr2EstSetRunInfo(.ret, .warnings)
  } else {
    .w <- .lst[[2]]
    lapply(seq_along(.w), function(i) {
      warning(.w[[i]])
    })
  }
  .nlmixrEstUpdatesOrigModel(.ret, env)
  .likPenaltyStoreSpecs(.ret, env)
  # a nested fit's objective keeps every penalty; the fit it serves reports them
  .penWarn <- if (!.penNested) .collectWarn(.likPenaltyFinalize(.ret), lst = TRUE)[[2]]
  # after the finalizer, which can compute a lazy (saem) objective with a nested fit
  nlmixr2global$likPenaltyInMethod <- .penNested
  if (length(.penWarn) > 0L && inherits(.ret, "nlmixr2FitCore")) {
    .warnings <- c(.warnings, .penWarn)
    .nlmixr2EstSetRunInfo(.ret, .warnings)
  }
  if (inherits(.ret, "nlmixr2FitCore")) {
    .nlmixr2KeepFitEnvir(.ret$env, nlmixr2global$nlmixrEvalEnv$envir)
    # the post-fit hooks run after $runInfo is assembled above; collect their
    # warnings into it the same way
    .post <- .collectWarn(.nlmixr2EstPostFit(.ret, env), lst = TRUE)[[2]]
    .post <- .filterSyntheticIovMuWarnings(.post, get("ui", envir = env))
    .post <- .post[!(.post %in% .warnings)]
    if (length(.post) > 0L) {
      .nlmixr2EstSetRunInfo(.ret, c(.warnings, .post))
    }
    # $runInfo alone is easy to miss in a script
    if (.tablesDroppedGet(.ret)) {
      warning("tables step failed, fit has no tables (see $runInfo)", call. = FALSE)
    }
    .ret <- .agqRefine(.ret)
  }
  .ret
}

#' Record whether a fit's tables step was dropped
#' @param ret the fit (environment or data frame)
#' @param dropped logical
#' @return nothing, called for side effects
#' @noRd
.tablesDroppedSet <- function(ret, dropped) {
  .env <- if (is.environment(ret)) ret else attr(class(ret), ".foceiEnv")
  if (is.environment(.env)) {
    assign("tablesDropped", dropped, envir = .env)
  }
  invisible()
}

#' Did a fit's tables step fail and get dropped?
#' @param ret the fit (environment or data frame)
#' @return logical
#' @noRd
.tablesDroppedGet <- function(ret) {
  .env <- if (is.environment(ret)) ret else attr(class(ret), ".foceiEnv")
  is.environment(.env) && isTRUE(get0("tablesDropped", envir = .env, inherits = FALSE))
}

#' Store the warnings of a run as a fit's `$runInfo`
#' @param ret the fit
#' @param warnings character vector of warning messages
#' @return nothing, called for side effects
#' @noRd
.nlmixr2EstSetRunInfo <- function(ret, warnings) {
  if (is.environment(ret)) {
    try(assign("runInfo", warnings, ret), silent = TRUE)
  } else {
    try(assign("runInfo", warnings, ret$env), silent = TRUE)
  }
  invisible()
}

#' The post-fit hooks of `nlmixr2Est0()`
#'
#' Post-fit covariance recompute on the full base model: the mu-referenced
#' (lin/irls) families' C++ covariance step bailed (a mu->phi reduced cov gives
#' wrong SEs), and the imp/np/nlme families never compute one during estimation.
#' Now that the fit is fully finalized, recompute at the converged estimates
#' (see .foceiRecomputeBaseEst for the est -> base-model mapping).
#' @param ret the finalized fit
#' @param env the estimation environment
#' @return nothing, called for side effects
#' @noRd
.nlmixr2EstPostFit <- function(ret, env) {
  .iwresAutocorNote(ret, get0("table", envir = env, inherits = FALSE))
  # not every method assigns env$est (nlme/saem set it on the fit only), so
  # fall back to the finalized fit's est
  .estName <- tryCatch(as.character(get("est", envir = env)), error = function(e) "")
  if (length(.estName) != 1L || !nzchar(.estName)) {
    .estName <- tryCatch(as.character(ret$est), error = function(e) "")
  }
  if (
    length(.estName) == 1L &&
      !is.null(.foceiRecomputeBaseEst(.estName))
  ) {
    try(.foceiInstallMuCov(ret, .estName), silent = TRUE)
  }
  # A foreign covariance ("sa"/"imp") requested via covMethod= on a family
  # whose kernel does not compute it (focei/saem/imp/vae/vi/np): recompute at
  # the converged estimates and install.  Native requests carry no deferred
  # field.  Drive off the deferred request's presence, skipping only when a
  # valid matching cov is already installed (idempotent re-run).
  .def <- .covGetDeferred(ret)
  if (!is.na(.def)) {
    .curCov <- tryCatch(ret$cov, error = function(e) NULL)
    .installed <-
      .covSameName(.def, tryCatch(ret$covMethod, error = function(e) NULL)) &&
      is.matrix(.curCov) &&
      all(is.finite(.curCov))
    if (!.installed) {
      .rEnv <- if (is.environment(ret)) ret else tryCatch(ret$env, error = function(e) NULL)
      if (is.environment(.rEnv)) {
        .cc <- .covRecomputeControlOf(ret, .def)
        .r <- tryCatch(.covRecompute(ret, .def, .cc), error = function(e) NULL)
        # warns when nothing was installed or the nested fit fell back to
        # another covariance
        try(.covInstallResult(.rEnv, .r, warn = TRUE, what = .def), silent = TRUE)
        if (.covSameName(.def, .rEnv$covMethod)) {
          .opt <- .covOptionsResolve(.rEnv, .cc)
          for (.n in unique(c(.def, .rEnv$covMethod))) {
            .covOptionsSet(.rEnv, .n, .opt)
          }
        }
      }
    }
  }
  # a covariance from another computation, when the fit's own step gave none and its
  # covFallback lists one
  try(.covFallbackAfterFit(ret), silent = TRUE)
  # a prior taken as a likelihood penalty (saem) adds its curvature
  tryCatch(.likPenaltyCovPrior(ret, env), error = function(e) {
    .covWarn("prior curvature not added to the covariance")
  })
  # snapshot the options the estimation-time covariances used, so setCov()
  # still sees them if the fit's settings change later
  try(
    .covOptionsRecordEstimation(
      if (is.environment(ret)) ret else ret$env
    ),
    silent = TRUE
  )
  # and what its covariance step computed, for later setCov() requests
  try(
    {
      .sEnv <- if (is.environment(ret)) ret else ret$env
      .sCtl <- .sEnv$foceiControl
      .covStoreRecord(.sEnv, .covStoreKey(.sEnv, .sCtl), .sEnv, fd = !identical(.sCtl$covType, "analytic"))
    },
    silent = TRUE
  )
  .shrinkEtaWarn(ret)
  try(.etaBarWarn(ret), silent = TRUE)
  .odeSettleCheck(ret)
  .agqCheck(ret)
  try(.omegaCollapseWarn(ret, env), silent = TRUE)
  try(.thetaBoundWarn(ret, env), silent = TRUE)
  try(.thetaZeroGradWarn(ret), silent = TRUE)
  # name strongly correlated estimates, from the covariance the fit ends with
  try(.covCorWarn(ret), silent = TRUE)
  # an ill-conditioned final covariance makes the SEs unreliable
  try(.covCondWarn(ret), silent = TRUE)
  try(.covNewtonWarn(ret, .estName), silent = TRUE)
  invisible()
}
