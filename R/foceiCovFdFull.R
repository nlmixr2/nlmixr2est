# covFull=TRUE finite-difference full theta+sigma+Omega covariance: C++
# (foceiCalcRFdFull) stashes the Hessian inverse `.fdFullCov` (Rinv_full) and the OPG
# cross-product `.fdFullS` (Sfull); these helpers enumerate the parameters and install
# the cov per covMethod (the FD counterpart to .foceiInstallAnalyticCov).

#' Parameter enumeration for the C++ FD-full covariance (foceiCalcRFdFull).
#'
#' From the cov-step environment `e`, the free structural+residual theta positions
#' (0-based) and free `Omega` lower-triangle elements (1-based), plus matching
#' `om.<theta>` / `cov.<theta>.<theta>` names.  `same()` copies are not parameters:
#' `cpA`/`cpB`/`cpOf` list them with the element they move with.  `NULL` if there is
#' nothing to do.
#' @param e focei cov-step environment
#' @noRd
.foceiFdFullParams <- function(e) {
  ui <- get("ui", e)
  # bounded-parameter transforms put thetas on an internal scale the theta-sized
  # Jacobian hook cannot correct for a full cov; bow out and keep the native cov.
  if (!is.null(ui$boundedTransforms) && length(ui$boundedTransforms) > 0L) {
    return(NULL)
  }
  ini <- ui$iniDf
  isFix <- if (is.null(ini$fix)) rep(FALSE, nrow(ini)) else ini$fix
  isFix[is.na(isFix)] <- FALSE
  thRows <- which(!is.na(ini$ntheta) & !isFix) # structural + residual thetas
  if (length(thRows) == 0L) {
    return(NULL)
  }
  thPos <- as.integer(ini$ntheta[thRows] - 1L) # 0-based position in fullTheta
  thNames <- ini$name[thRows]
  Om <- get("omega", e)
  pairs <- .omegaDeclaredPairs(Om, ini) # Omega lower-triangle (a>=b)
  if (is.null(pairs)) {
    pairs <- matrix(integer(0), 0L, 2L)
  }
  map <- .foceiEtaThetaMap(ui)
  tie <- .foceiFdFullSameTie(
    pairs,
    .omegaFixed(ini, pairs),
    ui$omegaSameMap,
    map$etaNames,
    ini$name[!is.na(ini$ntheta) & isFix]
  )
  pairs <- pairs[tie$free, , drop = FALSE]
  if (nrow(pairs) == 0L) {
    return(list(thPos = thPos, omA = integer(0), omB = integer(0), names = thNames))
  }
  list(
    thPos = thPos,
    omA = as.integer(pairs[, 1]),
    omB = as.integer(pairs[, 2]),
    cpA = tie$cpA,
    cpB = tie$cpB,
    cpOf = tie$cpOf,
    names = c(thNames, .foceiOmegaCovNames(pairs, tie$onm))
  )
}

#' Tie `same()` Omega copies to the element they repeat
#'
#' A `same()` block (an IOV occasion's copy) shares its master's parameters, so it
#' gets no direction of its own: the FD stage moves each copy with its master.
#' @param pairs declared Omega element pairs (`.omegaDeclaredPairs()`)
#' @param fixed which `pairs` are fixed
#' @param same `omegaSameMap` (each eta's master eta, 0 for none), or `NULL`
#' @param onm eta names
#' @param thetas the model's fixed theta names, to name an IOV group
#' @return list: `free` (rows of `pairs` that are parameters), `cpA`/`cpB` (the
#'   copies of a free element) with `cpOf` (0-based index of their parameter
#'   among the free pairs), and `onm` with each master named by its IOV parameter
#' @noRd
.foceiFdFullSameTie <- function(pairs, fixed, same, onm, thetas = character(0)) {
  .none <- list(free = !fixed, cpA = integer(0), cpB = integer(0), cpOf = integer(0), onm = onm)
  same <- as.integer(same)
  same[is.na(same)] <- 0L
  if (length(same) != length(onm) || !any(same > 0L) || any(same < 0L | same > length(same))) {
    return(.none)
  }
  # follow a chained map to the block every copy repeats
  for (.i in seq_along(same)) {
    .c <- same > 0L & same[pmax(same, 1L)] > 0L
    if (!any(.c)) {
      break
    }
    same[.c] <- same[same[.c]]
  }
  if (any(same > 0L & same[pmax(same, 1L)] > 0L)) {
    return(.none) # a cycle
  }
  .ma <- same[pairs[, 1]]
  .mb <- same[pairs[, 2]]
  .isCp <- .ma > 0L & .mb > 0L
  .key <- function(a, b) paste(pmax(a, b), pmin(a, b))
  .at <- match(.key(.ma, .mb), .key(pairs[, 1], pairs[, 2]))
  # what same() cannot produce: a copy correlated with a non-copy, a copy
  # element its master block does not declare, one spanning two copies, or a
  # copy block missing one of its master's elements
  if (
    any((.ma > 0L) != (.mb > 0L)) ||
      any(.isCp & is.na(.at)) ||
      any(.isCp & (pairs[, 1] - pairs[, 2]) != (.ma - .mb)) ||
      !.foceiSameBlocksComplete(pairs, same)
  ) {
    return(.none)
  }
  .free <- !.isCp & !fixed
  .of <- match(.key(.ma, .mb), .key(pairs[.free, 1], pairs[.free, 2]))
  # a copy moves with a free master; a fixed master's copy stays put
  .mv <- .isCp & !is.na(.of)
  for (.m in unique(same[same > 0L])) {
    onm[.m] <- .foceiSameGroupName(onm[.m], onm[same == .m], thetas)
  }
  list(
    free = .free,
    cpA = as.integer(pairs[.mv, 1]),
    cpB = as.integer(pairs[.mv, 2]),
    cpOf = as.integer(.of[.mv] - 1L),
    onm = onm
  )
}

#' Whether every copy block declares each element of the block it repeats
#' @param pairs declared Omega element pairs
#' @param same resolved `omegaSameMap`
#' @return logical
#' @noRd
.foceiSameBlocksComplete <- function(pairs, same) {
  .key <- paste(pairs[, 1], pairs[, 2])
  for (.a in which(same > 0L)) {
    .d <- .a - same[.a] # this copy block's offset from its master
    .m <- pairs[, 1] == same[.a] | pairs[, 2] == same[.a]
    for (.k in which(.m)) {
      .i <- pairs[.k, 1] + .d
      .j <- pairs[.k, 2] + .d
      .in <- .i >= 1L &&
        .j >= 1L &&
        .i <= length(same) &&
        .j <= length(same) &&
        same[.i] == pairs[.k, 1] &&
        same[.j] == pairs[.k, 2]
      if (!.in || !(paste(.i, .j) %in% .key)) {
        return(FALSE)
      }
    }
  }
  TRUE
}

#' The IOV parameter a `same()` group repeats
#'
#' Occasion copies are named `rx.<iov>.<level>`, and the expanded model keeps
#' `<iov>` as its magnitude theta, fixed at one; the group takes the longest such theta every
#' copy is named after.  Any other `same()` group keeps its master's name.
#' @param master master eta name
#' @param copies its copies' eta names
#' @param thetas the model's fixed theta names
#' @return name
#' @noRd
.foceiSameGroupName <- function(master, copies, thetas) {
  .nm <- c(master, copies)
  .hit <- vapply(thetas, function(v) all(startsWith(.nm, paste0("rx.", v, "."))), logical(1))
  # the expansion's own record, when it is this model's
  .rec <- names(.uiIovEnv$iovMaster)[vapply(.uiIovEnv$iovMaster, identical, logical(1), master)]
  if (length(.rec) == 1L && .rec %in% thetas[.hit]) {
    return(.rec)
  }
  if (!any(.hit)) {
    return(master)
  }
  .v <- thetas[.hit]
  .v[which.max(nchar(.v))]
}

#' The three FD-full covariances, each checked by `.covGuard()`
#'
#' The sandwich is usable only when `Rinv` and `solve(S)` both are: built from
#' an indefinite `Rinv` it is still positive semi-definite, so it can pass the
#' check on its own.  An S with too few subjects (`.covSFewSubjects()`) gives
#' neither.
#' @param Rinv full Hessian inverse (`.fdFullCov`)
#' @param S full score cross-product (`.fdFullS`), or `NULL`
#' @return named list ("r", "s", "r,s") of `.covGuard()` results, the matrices
#'   dimnamed like `Rinv`
#' @noRd
.foceiFdFullShapes <- function(Rinv, S) {
  .dn <- dimnames(Rinv)
  .shapes <- list(
    r = Rinv,
    s = if (is.matrix(S)) tryCatch(solve(S), error = function(e) NULL),
    "r,s" = if (is.matrix(S)) Rinv %*% S %*% Rinv
  )
  for (.n in names(.shapes)) {
    if (is.matrix(.shapes[[.n]])) {
      dimnames(.shapes[[.n]]) <- .dn
    }
    .shapes[[.n]] <- .covGuard(.shapes[[.n]])
  }
  if (!.shapes$r$ok || !.shapes$s$ok) {
    .shapes[["r,s"]] <- list(ok = FALSE, reason = paste0("needs a positive-definite ", if (.shapes$r$ok) "S" else "R"))
  }
  .few <- if (is.matrix(S)) .covSFewSubjects(S) else ""
  if (nzchar(.few)) {
    .shapes$s <- list(ok = FALSE, reason = paste0("is not PD: ", .few))
    if (.shapes$r$ok) {
      .shapes[["r,s"]] <- .shapes$s # an unusable R keeps its own reason
    }
  }
  .shapes
}

#' Install the C++ FD-full covariance as `fit$cov` (and `fit$covR/covS/covRS`) when
#' `covFull = TRUE`, routing on the requested covMethod: "r,s" -> the sandwich
#' `Rinv %*% S %*% Rinv`, "s" -> `solve(S)`, "r" -> `Rinv`; an "r,s" with an
#' indefinite `Rinv` installs `solve(S)` with a warning.  The native cov is
#' kept -- with a warning when the requested shape is not usable, silently when
#' covMethod is not an FD method or the pieces were not computed.  Every usable
#' shape, native or full, is cached for `setCov()`; an unusable one is neither
#' stored nor cached.  FD counterpart to [.foceiInstallAnalyticCov].
#' @param .ret focei fit environment
#' @return invisibly TRUE when the full covariance was installed
#' @noRd
.foceiInstallFdFullCov <- function(.ret) {
  if (!exists(".fdFullCov", envir = .ret, inherits = FALSE)) {
    return(invisible(FALSE))
  }
  # The fit env's covMethod records what the NATIVE theta-only step produced, not what was
  # asked for -- C++ downgrades it to "s" when that step's "r" fails.  The full R/S pieces
  # used below are computed independently of that step, so route on the REQUESTED control;
  # otherwise a requested "r,s" silently installs solve(S) with a usable .Rinv in hand.
  .env <- if (.covIsName(.ret$covMethod)) .ret$covMethod else ""
  .cty <- tryCatch(rxode2::rxGetControl(.ret$ui, "covType", "fd"), error = function(e) "fd")
  .req <- tryCatch(rxode2::rxGetControl(.ret$ui, "covMethod", NA_integer_), error = function(e) NA_integer_)
  .req <- if (identical(.cty, "analytic")) "" else .covMethodFromSlot(.req)
  .type <- .covFdType(if (nzchar(.req)) .req else .env)
  if (!nzchar(.type)) {
    return(invisible(FALSE))
  } # analytic / failed / "" / boundary -> keep native
  .S <- get0(".fdFullS", envir = .ret, inherits = FALSE)
  .full <- .foceiFdFullShapes(get(".fdFullCov", envir = .ret), .S)
  # Where the native step repaired its R ("r+" / "|r|"), take the full R as C++ repaired
  # it by the same rule (foceiFdFullStashRepair()), so a noise-level eigenvalue's sign
  # does not decide the result
  .rep <- if (grepl("^(r\\+|\\|r\\|)", .covBaseName(.env))) get0(".fdFullRepair", envir = .ret, inherits = FALSE)
  if (!is.null(.rep)) {
    .full <- .foceiFdFullShapes(.rep$cov, .S)
    .env <- sub("^(r\\+|\\|r\\|)", .rep$type, .env)
  }
  if (.type != "r" && is.null(.S) && .full$r$ok) {
    return(invisible(FALSE))
  } # no S computed -> keep native
  # an indefinite R is not a minimum; fall back to S like the native step does (#1152)
  if (.type == "r,s" && !.full$r$ok && .full$s$ok) {
    .covWarn(sprintf("\"%s\" needs a positive-definite R; using \"%s\"", .covFullName("r,s"), .covFullName("s")))
    .type <- "s"
  }
  # the native theta-only pieces, cached so setCov() can swap to that shape without
  # recomputing anything (they are already in hand)
  .nat <- stats::setNames(mget(c("covR", "covS", "covRS"), envir = .ret, ifnotfound = list(NULL)), c("r", "s", "r,s"))
  .installed <- .full[[.type]]$ok
  if (.installed) {
    # covMethod="s"/"r" write only e["cov"] -- the chosen covariance is not always
    # mirrored into covR/covS/covRS -- so cache the native about to be replaced too
    .envType <- .covFdType(.env)
    if (nzchar(.envType) && is.null(.nat[[.envType]])) {
      .nat[[.envType]] <- .ret$cov
    }
    # Keep the reported covMethod consistent with what was installed: routing on the
    # requested control can install a sandwich where the env still says "s".  Only
    # rewrite the TYPE when it differs, so the env's "r+"/"|r|" decorations survive when
    # they agree; either way the name carries the " (full)" scope suffix.
    .nm <- if (identical(.type, .envType)) .env else .type
    if (!is.null(.rep)) {
      # an R-based shape built from the repaired R carries the repair in its name
      .nm <- sub("^r(?=,|$)", .rep$type, .nm, perl = TRUE)
    }
    .covInstall(
      .ret,
      .full[[.type]]$cov,
      .covFullName(.nm),
      stash = FALSE,
      refresh = "none"
    )
    for (.n in names(.full)) {
      .slot <- c(r = "covR", s = "covS", "r,s" = "covRS")[[.n]]
      if (.full[[.n]]$ok) {
        assign(.slot, .full[[.n]]$cov, envir = .ret)
      } else if (.n != "s" && !.full$r$ok && exists(.slot, envir = .ret, inherits = FALSE)) {
        # the native theta-only piece is cached below; do not leave it beside a full cov
        rm(list = .slot, envir = .ret)
      }
    }
  } else if (!(grepl("subjects <=? ", .full[[.type]]$reason) && any(grepl("subjects <=? ", .ret$covTried$outcome)))) {
    # the theta-only step already said that there are too few subjects
    .covRejectWarn(.ret, .covFullName(.type), .full[[.type]]$reason)
  }
  for (.n in names(.nat)) {
    if (.covGuard(.nat[[.n]])$ok) .covCacheAdd(.ret, .n, .nat[[.n]])
  }
  for (.n in names(.full)) {
    if (.full[[.n]]$ok) .covCacheAdd(.ret, .covFullName(.n), .full[[.n]]$cov)
  }
  .covCacheDrop(.ret, .ret$covMethod)
  .covCacheDrop(.ret, .covFullName(.type))
  # Report the swap: the SEs the C++ step derived from the native theta-only
  # covariance describe a matrix that is no longer $cov, so the caller must
  # refresh the parameter table.
  invisible(.installed)
}

#' Say once when `covGrad` did not serve
#'
#' The exact-gradient covariance (`fit$env$covRGrad`) covers a `fast = TRUE`
#' FOCEI, FOCE, exact Laplace or AGQ fit with `covFull = TRUE`; any other fit
#' takes the finite-difference covariance.  A mu-referenced family fit is
#' skipped: its covariance is recomputed on the base model afterwards.  A fit
#' the exact gradient does not cover says so once, whether `covGrad = TRUE` was
#' asked for or followed `fast`, and keeps the reason in `fit$env$declines`; a
#' defaulted `covGrad` with `covFull = FALSE` is not a decline (nothing asked
#' for the full covariance), so it only records.
#' @param .ret focei fit environment
#' @param .control the fit's `foceiControl()`
#' @return invisibly TRUE when a message was given
#' @noRd
.foceiCovGradNote <- function(.ret, .control) {
  if (!isTRUE(.control$covGrad) || isTRUE(.ret$covRGrad)) {
    return(invisible(FALSE))
  }
  if (is.character(.control$muModel) && !identical(.control$muModel, "none")) {
    return(invisible(FALSE))
  }
  .cm <- .control$covMethod
  if (is.numeric(.cm) && identical(as.integer(.cm), 0L) && !identical(.control$covType, "analytic")) {
    return(invisible(FALSE))
  }
  .say <- !isTRUE(.control$covGradDefault) || isTRUE(.control$covFull)
  if (identical(.control$covType, "analytic")) {
    .why <- "covMethod = \"analytic\" has its own covariance"
    return(invisible(.foceiDecline(.ret, "covGrad", .why, paste0("covGrad: not used, ", .why), say = .say)))
  }
  .why <- if (!isTRUE(.control$fast)) {
    "this fit has no analytic gradient (fast = FALSE, or dropped for this model)"
  } else if (!isTRUE(.control$covFull)) {
    "it needs the full covariance (covFull = TRUE)"
  } else {
    "this fit is outside the exact gradient's scope"
  }
  .msg <- paste0("covGrad: not used, ", .why, "; using the finite-difference covariance")
  invisible(.foceiDecline(.ret, "covGrad", .why, .msg, say = .say))
}

#' Say once when the covariance's R from the sweep was asked for and did not serve
#'
#' `options(nlmixr2est.outerHessianSweep = TRUE)` takes the covariance's R from the one-sweep exact
#' Hessian (`fit$env$covRSweep` is `TRUE` when it served, and `fit$env$covRSource` names the route);
#' a fit the sweep does not cover, or a run-time refusal, keeps the covariance routes it had.
#' @param .ret focei fit environment
#' @param .control the fit's `foceiControl()`
#' @return invisibly the route name: `"sweep"`, or `"gradient"` / `"finite-difference"` / `"analytic"`
#' @noRd
.foceiCovSweepNote <- function(.ret, .control) {
  .src <- if (identical(.control$covType, "analytic") && exists(".analyticCov", envir = .ret, inherits = FALSE)) {
    "analytic"
  } else if (isTRUE(.ret$covRGrad)) {
    "gradient"
  } else {
    "finite-difference"
  }
  # no R (covMethod = "", a boundary): there is no source to name
  if (!.foceiSweepOn() || (.src != "analytic" && !exists("R", envir = .ret, inherits = FALSE))) {
    return(invisible(.src))
  }
  if (isTRUE(.ret$covRSweep)) {
    .src <- "sweep"
    # the exact information of parameters that are not separately identified is singular: say so (a
    # finite-difference R hides it in its noise).  Condition number of R scaled to a unit diagonal, threshold 1e8
    .R <- get0("R", envir = .ret, inherits = FALSE)
    .d <- if (is.matrix(.R) && all(is.finite(.R)) && all(diag(.R) > 0)) 1 / sqrt(diag(.R))
    .k <- if (!is.null(.d)) {
      tryCatch(kappa(.R * tcrossprod(.d), exact = TRUE), error = function(e) NA_real_)
    } else {
      NA_real_
    }
    if (is.finite(.k) && .k > 1e8) {
      message(sprintf(
        paste0(
          "covariance R from the sweep: numerically singular (condition number %.1e of the scaled matrix, above 1e8); ",
          "a combination of parameters is not identified and its standard errors are not meaningful"
        ),
        .k
      ))
    }
    # an explicit covMethod = "analytic" is replaced on a fit the sweep serves (covSweepTakesR)
    if (identical(.control$covType, "analytic") && isTRUE(.control$covMethodExplicit)) {
      message(sprintf(
        "covMethod = \"analytic\": R is from the exact sweep Hessian instead (\"%s\" shape)",
        sub(" (full)", "", .ret$covMethod, fixed = TRUE)
      ))
    }
  } else if (
    !(is.numeric(.control$covMethod) && identical(as.integer(.control$covMethod), 0L)) &&
      # the default sweep leaves a requested analytic covariance alone
      !(identical(.control$covType, "analytic") && !.foceiSweepExplicit())
  ) {
    .why <- get0("covSweepWhy", envir = .ret, inherits = FALSE)
    if (is.null(.why)) {
      .why <- tryCatch(.foceiHessianSweepPlan(.ret$ui)$why, error = function(e) NULL)
    }
    if (is.null(.why)) {
      .why <- "the fit is outside its scope"
    }
    .foceiDecline(
      .ret,
      "covSweep",
      .why,
      paste0("covariance R from the sweep: not used, ", .why, "; using the ", .src, " covariance"),
      # (the sweep is the default: said only when it was asked for)
      say = .foceiSweepExplicit()
    )
  }
  assign("covRSource", .src, envir = .ret)
  invisible(.src)
}
