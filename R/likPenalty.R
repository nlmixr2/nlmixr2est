#' Likelihood penalty specification
#'
#' Describes one compiled likelihood penalty (see
#' `vignette("likelihood-penalties", package = "nlmixr2est")`) to apply
#' during a single fit.  A model extension attaches specs to a model with
#' [nlmixr2LikPenaltyAdd()]; they can also be passed to `nlmixr2()` as
#' `likPenalty=`.
#'
#' @param ptr the penalty: an external pointer to a C `nlmixrLikPenalty`, a
#'   function returning one (resolved when the fit starts, so the spec
#'   survives `saveRDS()`), or the name of a built-in penalty (`"thetaL2"`,
#'   `"etaL2"`, `"omegaL2"`).
#' @param thetas names of the population parameters the penalty acts on;
#'   handed to the C callbacks as 0-based theta indices (`ctx->sel`).
#' @param par numeric settings handed to the C callbacks (`ctx->par`).
#' @param data optional external pointer handed to the C callbacks
#'   (`ctx->data`); defaults to the bundle's own `data`.
#' @param inObjf should the penalty be counted in the reported objective
#'   function?  `NA` uses the bundle's `NLMIXR_PEN_IN_OBJF` flag.
#' @param name label used in `fit$likPenalty`; defaults to the bundle's name.
#' @return a `nlmixr2LikPenaltySpec` object
#' @author Matthew L. Fidler
#' @export
#' @examples
#' # ridge penalty of 10*tka^2 (on the -2LL scale), shaping the fit only
#' nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = 10)
nlmixr2LikPenaltySpec <- function(ptr, thetas = character(0), par = numeric(0), data = NULL, inObjf = NA, name = NULL) {
  if (!(inherits(ptr, "externalptr") || is.function(ptr) || checkmate::testString(ptr))) {
    stop("'ptr' must be an external pointer, a function or a built-in name", call. = FALSE)
  }
  checkmate::assertCharacter(thetas, any.missing = FALSE)
  checkmate::assertNumeric(par, any.missing = FALSE)
  checkmate::assertLogical(inObjf, len = 1)
  if (!is.null(data) && !inherits(data, "externalptr")) {
    stop("'data' must be NULL or an external pointer", call. = FALSE)
  }
  if (is.null(name)) {
    name <- if (is.character(ptr)) ptr else NA_character_
  }
  checkmate::assertString(name, na.ok = TRUE)
  structure(
    list(
      ptr = ptr,
      thetas = thetas,
      par = as.double(par),
      data = data,
      inObjf = inObjf,
      name = name
    ),
    class = "nlmixr2LikPenaltySpec"
  )
}

#' @export
print.nlmixr2LikPenaltySpec <- function(x, ...) {
  .nm <- if (is.na(x$name)) "<compiled>" else x$name
  cat("likelihood penalty", .nm)
  if (length(x$thetas) > 0) {
    cat(" on", paste(x$thetas, collapse = ", "))
  }
  if (length(x$par) > 0) {
    cat(" par:", paste(x$par, collapse = ", "))
  }
  cat(" inObjf:", x$inObjf, "\n")
  invisible(x)
}

#' Attach likelihood penalties to a model
#'
#' Used by model extensions (for example from an rxode2 user-function UI
#' handler) so the penalty is active only while this model is fit.
#'
#' @param ui rxode2 model (or function)
#' @param ... `nlmixr2LikPenaltySpec()` objects
#' @param replace replace the penalties already attached instead of adding to
#'   them
#' @return the rxode2 ui with the penalties stored in `ui$nlmixr2LikPenalty`
#' @author Matthew L. Fidler
#' @export
#' @examples
#' one.cmt <- function() {
#'   ini({
#'     tka <- 0.45; tcl <- 1; tv <- 3.45
#'     eta.ka ~ 0.6
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka + eta.ka)
#'     cl <- exp(tcl)
#'     v <- exp(tv)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#' ui <- nlmixr2LikPenaltyAdd(one.cmt,
#'   nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = 10))
#' ui$nlmixr2LikPenalty
nlmixr2LikPenaltyAdd <- function(ui, ..., replace = FALSE) {
  .specs <- list(...)
  for (.s in .specs) {
    if (!inherits(.s, "nlmixr2LikPenaltySpec")) {
      stop("'...' must be nlmixr2LikPenaltySpec() objects", call. = FALSE)
    }
  }
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(ui))
  .meta <- get("meta", envir = .ui)
  .old <- if (replace) NULL else .likPenaltyAsList(.ui$nlmixr2LikPenalty)
  assign("nlmixr2LikPenalty", c(.old, .specs), envir = .meta)
  .ui
}

#' Register a likelihood penalty from an rxode2 user-function expansion
#'
#' Called from an `rxUdfUi` method while it expands a model term (for
#' example a smoothing spline) against the data.  The method must return
#' `uiUseData = TRUE` from its data-free stage, so `nlmixr2()` re-parses the
#' model with the estimation data (`rxode2::rxUdfUiData()`); the specs
#' registered during that re-parse are attached to the expanded model with
#' [nlmixr2LikPenaltyAdd()], so the penalty is active only while that model
#' is estimated.  Outside of an nlmixr2 data expansion (for example in
#' `rxSolve()`) the call does nothing.  See the "A model term that brings its
#' own penalty" section of `vignette("likelihood-penalties")` and the
#' 'nlmixr2spline' package for a complete example.
#'
#' @param spec a [nlmixr2LikPenaltySpec()] with a unique `name`; a later
#'   registration with the same name replaces it
#' @return `TRUE` when the penalty was registered, invisibly
#' @author Matthew L. Fidler
#' @export
nlmixr2LikPenaltyUdf <- function(spec) {
  if (!inherits(spec, "nlmixr2LikPenaltySpec")) {
    stop("'spec' must be a nlmixr2LikPenaltySpec() object", call. = FALSE)
  }
  if (is.na(spec$name)) {
    stop("a user-function likelihood penalty needs a 'name'", call. = FALSE)
  }
  .cur <- nlmixr2global$likPenaltyUdf
  if (!is.list(.cur)) {
    return(invisible(FALSE))
  }
  .cur[[spec$name]] <- spec
  nlmixr2global$likPenaltyUdf <- .cur
  invisible(TRUE)
}

#' Attach the penalties registered while expanding a model
#' @param ui expanded ui
#' @param specs named list of specs from nlmixr2LikPenaltyUdf()
#' @return ui with the specs attached (same-named ones replaced)
#' @noRd
.likPenaltyUdfAttach <- function(ui, specs) {
  if (length(specs) == 0L) {
    return(ui)
  }
  .old <- .likPenaltyAsList(ui$nlmixr2LikPenalty)
  .keep <- Filter(function(s) !(s$name %in% names(specs)), .old)
  do.call(nlmixr2LikPenaltyAdd, c(list(ui), .keep, unname(specs), list(replace = TRUE)))
}

.likPenaltyAsList <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  if (inherits(x, "nlmixr2LikPenaltySpec")) {
    return(list(x))
  }
  if (!is.list(x) || !all(vapply(x, inherits, logical(1), "nlmixr2LikPenaltySpec"))) {
    stop("likelihood penalties must be nlmixr2LikPenaltySpec() objects", call. = FALSE)
  }
  x
}

#' Penalty specs requested for this estimation (model + `likPenalty=`)
#' @param env estimation environment
#' @return list of specs
#' @noRd
.likPenaltySpecs <- function(env) {
  .ui <- get("ui", envir = env)
  .fromUi <- tryCatch(.ui$nlmixr2LikPenalty, error = function(e) NULL)
  .dots <- if (exists(".nlmixr2Dots", envir = env, inherits = FALSE)) {
    env$.nlmixr2Dots$likPenalty
  }
  c(.likPenaltyAsList(.fromUi), .likPenaltyAsList(.dots), .likPenaltyPriorSpec(env))
}

#' The `ini({})` prior as a likelihood penalty
#'
#' A method declaring `attr(<method>, "nlmixr2PriorsViaPenalty") <- TRUE`
#' (saem) takes its prior through the penalty table, so every M-step that
#' honors a population penalty honors the prior.
#' @param env estimation environment
#' @return list with the `"prior"` spec, or `NULL`
#' @noRd
.likPenaltyPriorSpec <- function(env) {
  if (!.likPenaltyPriorViaPenalty(env)) {
    return(NULL)
  }
  .ui <- get("ui", envir = env)
  .control <- if (exists("control", envir = env, inherits = FALSE)) get("control", envir = env)
  .method <- .control$priorMethod
  if (is.null(.method)) {
    .method <- "auto"
  }
  .spec <- .nlmixr2BuildPriorSpec(.likPenaltyPriorUi(.ui), .method)
  if (is.null(.spec)) {
    return(NULL)
  }
  list(nlmixr2LikPenaltySpec("prior", data = .spec, inObjf = TRUE, name = "prior"))
}

#' Is an `ini({})` prior active as a likelihood penalty?
#'
#' A nested FOCEi (objective, cwres, the Newton-decrement check) then runs
#' under that penalty and must not build its own prior spec too.
#' @return logical
#' @noRd
.likPenaltyPriorActive <- function() {
  isTRUE(nlmixr2global$likPenaltyActive) &&
    any(vapply(nlmixr2global$likPenaltySpecs, function(s) identical(s$ptr, "prior"), logical(1)))
}

#' The ui whose priors a penalty reads
#'
#' saem's IOV rewrites drop the occasion-variance prior but give the penalty
#' its omega in the original ui's eta order (`.saemLikPenaltyOmegaMap()`) and
#' its thetas in the original order (`.likPenaltyThetaIni()`), so the spec is
#' built on the original ui.
#' @param ui the estimated (possibly rewritten) ui
#' @return the ui to build the prior spec on
#' @noRd
.likPenaltyPriorUi <- function(ui) {
  .orig <- .uiIovEnv$ui
  if (!inherits(.orig, "rxUi") || is.null(.saemLikPenaltyOmegaMap(ui))) {
    return(ui)
  }
  # no prior to carry: a rewrite that changed the thetas is fine
  if (length(rxode2::rxUiPriors(.orig)$name) == 0L) {
    return(ui)
  }
  .w <- !is.na(.orig$iniDf$ntheta)
  .th <- .orig$iniDf$name[.w][order(.orig$iniDf$ntheta[.w])]
  # a bounded theta is renamed after the rewrite (rxBoundedTr.<name>)
  .bare <- function(x) sub("^rxBoundedTr[.]", "", x)
  if (!identical(.bare(.th), .bare(.likPenaltyThetaIni(ui)$name))) {
    stop("prior on an IOV model not supported: occasion rewrite changed the thetas", call. = FALSE)
  }
  .orig
}

#' Does the dispatched method take `ini({})` priors as a likelihood penalty?
#' @param env estimation environment
#' @return logical
#' @noRd
.likPenaltyPriorViaPenalty <- function(env) {
  for (.cls in class(env)) {
    .fn <- utils::getS3method("nlmixr2Est", .cls, optional = TRUE)
    if (!is.null(.fn)) {
      return(isTRUE(attr(.fn, "nlmixr2PriorsViaPenalty")))
    }
  }
  FALSE
}

.likPenaltyResolvePtr <- function(ptr) {
  if (is.character(ptr)) {
    return(.Call(`_nlmixr2est_likPenaltyBuiltin`, ptr))
  }
  if (is.function(ptr)) {
    ptr <- ptr()
  }
  if (!inherits(ptr, "externalptr")) {
    stop("the likelihood penalty function must return an external pointer", call. = FALSE)
  }
  ptr
}

.likPenaltyLevels <- c("none", "ignore", "subject", "full")

#' Which likelihood penalties does the dispatched method support?
#' @param env estimation environment
#' @return `"none"` (refused), `"ignore"` (no estimation, e.g. simulation),
#'   `"subject"` (subject terms only; population terms are added to the
#'   reported objective) or `"full"`
#' @noRd
.likPenaltySupport <- function(env) {
  for (.cls in class(env)) {
    .fn <- utils::getS3method("nlmixr2Est", .cls, optional = TRUE)
    if (is.null(.fn)) {
      next
    }
    .a <- attr(.fn, "nlmixr2LikPenalty")
    if (is.null(.a)) {
      return("none")
    }
    return(match.arg(.a, .likPenaltyLevels))
  }
  "none"
}

#' Activate this fit's likelihood penalties
#'
#' Only the outermost estimation activates; nested estimations (a saem fit's
#' objective, setOfv(), ...) run under the same penalties.
#'
#' @param env estimation environment
#' @return TRUE when this call activated penalties (and must deactivate)
#' @noRd
.likPenaltyActivate <- function(env) {
  if (isTRUE(nlmixr2global$likPenaltyActive)) {
    return(FALSE)
  }
  .specs <- .likPenaltySpecs(env)
  # session-wide penalties (nlmixrRegisterLikPenalty) need the same gate and
  # bounded-theta map as per-fit ones
  if (length(.specs) == 0L && .likPenaltyInfo()[["n"]] == 0L) {
    return(FALSE)
  }
  .level <- .likPenaltySupport(env)
  if (.level == "none") {
    stop("this estimation method does not support likelihood penalties", call. = FALSE)
  }
  if (.level == "ignore") {
    return(FALSE)
  }
  .ui <- get("ui", envir = env)
  .thetaNames <- .likPenaltyThetaIni(.ui)$name
  .tr <- .likPenaltyThetaTr(.ui, .thetaNames)
  .sel <- lapply(.specs, function(s) {
    .w <- match(s$thetas, .thetaNames)
    .w[is.na(.w)] <- match(paste0("rxBoundedTr.", s$thetas[is.na(.w)]), .thetaNames)
    if (anyNA(.w)) {
      stop("likelihood penalty theta not in model: ", paste(s$thetas[is.na(.w)], collapse = ", "), call. = FALSE)
    }
    as.integer(.w - 1L)
  })
  .ptrs <- lapply(.specs, function(s) .likPenaltyResolvePtr(s$ptr))
  .Call(
    `_nlmixr2est_likPenaltyActivate`,
    .ptrs,
    .sel,
    lapply(.specs, function(s) s$par),
    lapply(.specs, function(s) s$data),
    vapply(.specs, function(s) if (is.na(s$inObjf)) NA_integer_ else as.integer(s$inObjf), integer(1))
  )
  .Call(`_nlmixr2est_likPenaltyThetaTr`, .tr$type, .tr$lower, .tr$upper)
  .likPenaltyOmegaMapNest(env)
  nlmixr2global$likPenaltyActive <- TRUE
  nlmixr2global$likPenaltySpecs <- .specs
  nlmixr2global$likPenaltyLevel <- .level
  TRUE
}

#' Map the user's ini() etas onto the shared IOV rewrite's omega
#'
#' The rewrite (`.uiApplyIov()`) estimates an occasion variance as a magnitude
#' theta times unit-variance etas, or as a repeated omega block; a penalty
#' still reads one variance per ini() eta.  saem hands the penalty the user's
#' omega itself (`.saemLikPenaltyOmegaMap()`); the map of its two-level rewrite
#' serves the nested focei fits, and its collapsed one has none.
#' @param ui the estimated (possibly rewritten) ui
#' @param thetaNames theta names in theta order
#' @return `NULL` without the rewrite, or a list of `nEst` (estimated omega
#'   dimension) and, per ini() eta, `slot` and `theta` (0-based, -1 for none),
#'   `xform` (0 sd, 1 var, 2 logsd, 3 logvar) and `fac` (the variance
#'   multiplier used without a theta); `etas` names the estimated etas
#'   and `thetaName` the magnitude thetas
#' @noRd
.likPenaltyOmegaMap <- function(ui, thetaNames) {
  .scale <- .uiIovEnv$iovScale
  if (!is.null(.uiIovEnv$iovTwoLevel)) {
    # pooled occasion etas carry the variance themselves
    .scale <- lapply(.uiIovEnv$iovTwoLevel, function(e) list(eta = e[1], xform = "sd", fac = 1))
  }
  .orig <- .uiIovEnv$ui
  if (length(.scale) == 0L || !inherits(.orig, "rxUi") || !is.null(.uiIovEnv$iovCollapsed)) {
    return(NULL)
  }
  .est <- .likPenaltyEtaNames(ui$iniDf)
  .eta <- vapply(.scale, function(s) s$eta, character(1))
  # the IOV state is process-global; use it only for the ui it rewrote
  if (!all(.uiIovEnv$iovDrop %in% .est)) {
    return(NULL)
  }
  .nm <- .likPenaltyEtaNames(.orig$iniDf)
  .occ <- .nm %in% names(.scale)
  .slot <- match(ifelse(.occ, .eta[.nm], .nm), .est)
  # a fixed magnitude may be a literal in the model, with no theta left
  .theta <- ifelse(.occ, match(.nm, thetaNames), NA_integer_)
  .xform <- .fac <- rep(0, length(.nm))
  .fac[!.occ] <- 1
  .fac[.occ] <- vapply(.scale[.nm[.occ]], function(s) as.double(s$fac), double(1))
  .xform[.occ] <- vapply(
    .scale[.nm[.occ]],
    function(s) match(s$xform, c("sd", "var", "logsd", "logvar")) - 1,
    double(1)
  )
  .zero <- function(x) {
    x <- as.integer(x) - 1L
    x[is.na(x)] <- -1L
    x
  }
  list(
    nEst = length(.est),
    slot = .zero(.slot),
    theta = .zero(.theta),
    xform = as.integer(.xform),
    fac = .fac,
    etas = .est,
    thetaName = ifelse(.occ, .nm, NA_character_)
  )
}

#' Install an omega map, or clear it
#' @param map `.likPenaltyOmegaMap()`, or `NULL` for none
#' @return nothing
#' @noRd
.likPenaltyOmegaMapSet <- function(map) {
  if (is.null(map)) {
    .Call(`_nlmixr2est_likPenaltyOmegaMap`, 0L, integer(0), integer(0), integer(0), double(0))
  } else {
    .Call(`_nlmixr2est_likPenaltyOmegaMap`, map$nEst, map$slot, map$theta, map$xform, map$fac)
  }
  nlmixr2global$likPenaltyOmMap <- map
  invisible()
}

#' Give an estimation the omega map of its own ui
#'
#' A nested fit (an imp fit's objective, a covariance refit) runs its own IOV
#' rewrite, whose magnitude scale and theta order can differ from the outer
#' fit's.  One that starts from an already rewritten ui keeps the outer map,
#' with its thetas matched again by name; so does `setOfv()` on a finished fit
#' (`.likPenaltyOmegaMapWith()`).
#' @param env estimation environment
#' @return the outer map, for `.likPenaltyOmegaMapSet()` on exit
#' @noRd
.likPenaltyOmegaMapNest <- function(env) {
  .outer <- nlmixr2global$likPenaltyOmMap
  .ui <- get("ui", envir = env)
  .thetaNames <- .likPenaltyThetaIni(.ui)$name
  .map <- .likPenaltyOmegaMap(.ui, .thetaNames)
  if (is.null(.map) && !is.null(.outer) && identical(.likPenaltyEtaNames(.ui$iniDf), .outer$etas)) {
    .map <- .outer
    .t <- match(.map$thetaName, .thetaNames)
    .map$theta <- ifelse(is.na(.t), -1L, .t - 1L)
  }
  .likPenaltyOmegaMapSet(.map)
  .outer
}

#' Evaluate a fit of an already rewritten ui under its omega map
#' @param map the map the fit kept (`iovTables$penMap`), or `NULL`
#' @param expr expression running the fit
#' @return the value of `expr`
#' @noRd
.likPenaltyOmegaMapWith <- function(map, expr) {
  if (!is.null(map)) {
    .old <- nlmixr2global$likPenaltyOmMap
    on.exit(nlmixr2global$likPenaltyOmMap <- .old, add = TRUE)
    nlmixr2global$likPenaltyOmMap <- map
  }
  expr
}

#' The user's omega, in ini() eta order, from the shared IOV rewrite's
#'
#' R twin of `penOmUser()` (src/likPenalty.cpp).
#' @param omega the estimated omega
#' @param map `.likPenaltyOmegaMap()`
#' @param theta named natural-scale thetas
#' @return matrix with one row and column per ini() eta
#' @noRd
.likPenaltyOmegaUser <- function(omega, map, theta) {
  .f <- map$fac
  # by name: a fixed theta literal in the estimated ui is back in the fit's
  for (.k in which(map$thetaName %in% names(theta))) {
    .t <- theta[[map$thetaName[.k]]]
    .f[.k] <- switch(map$xform[.k] + 1L, .t^2, abs(.t), exp(2 * .t), exp(.t))
  }
  .n <- length(.f)
  .ret <- matrix(0, .n, .n)
  .w <- which(map$slot >= 0L)
  .s <- map$slot[.w] + 1L
  .ret[.w, .w] <- omega[.s, .s, drop = FALSE]
  .ret * tcrossprod(sqrt(.f))
}

#' Bounded-transform map of the estimated thetas
#'
#' Penalties are written on natural-scale thetas; an unbounded method
#' estimates a bounded theta as `rxBoundedTr.<name>` on an internal scale.
#' @param ui rxode2 ui (after the bounded transform hook)
#' @param thetaNames theta names in theta order
#' @return list of `type` (0 none, 1 logit, 2 lower exp, 3 upper exp, 4 log,
#'   5 nlog, 6 log1p), `lower` and `upper`, one per theta
#' @noRd
.likPenaltyThetaTr <- function(ui, thetaNames) {
  .n <- length(thetaNames)
  .ret <- list(type = integer(.n), lower = double(.n), upper = double(.n))
  .trs <- try(ui$boundedTransforms, silent = TRUE)
  if (inherits(.trs, "try-error") || length(.trs) == 0L) {
    return(.ret)
  }
  for (.t in .trs) {
    .w <- match(.t$internalName, thetaNames)
    if (is.na(.w)) {
      next
    }
    .ret$type[.w] <- switch(.t$type, logit = 1L, lower_exp = 2L, upper_exp = 3L, log = 4L, nlog = 5L, log1p = 6L, 0L)
    .ret$lower[.w] <- .t$lower
    .ret$upper[.w] <- .t$upper
  }
  .ret
}

#' Penalties see the estimates as they are once bounded thetas are back on
#' their natural scale
#' @return nothing
#' @noRd
.likPenaltyThetaTrClear <- function() {
  .Call(`_nlmixr2est_likPenaltyThetaTr`, integer(0), double(0), double(0))
  invisible()
}

.likPenaltyDeactivate <- function() {
  .Call(`_nlmixr2est_likPenaltyDeactivate`)
  nlmixr2global$likPenaltyActive <- NULL
  nlmixr2global$likPenaltySpecs <- NULL
  nlmixr2global$likPenaltyLevel <- NULL
  nlmixr2global$likPenaltyOmMap <- NULL
  invisible()
}

#' Are likelihood penalties active right now?
#' @return integer vector: total, subject, population, subject-changed
#' @noRd
.likPenaltyInfo <- function() {
  .r <- .Call(`_nlmixr2est_likPenaltyInfo`)
  names(.r) <- c("n", "subject", "population", "subjectChanged")
  .r
}

#' Apply per-fit spec names to the C penalty table names
#' @param nm names from the C penalty table
#' @param specs active per-fit specs
#' @return names with the specs' names applied
#' @noRd
.likPenaltyFitNames <- function(nm, specs) {
  # per-fit specs follow the session-global penalties in the C table
  .nSpec <- length(specs)
  if (.nSpec == 0L || .nSpec > length(nm)) {
    return(nm)
  }
  .nm2 <- vapply(specs, function(s) s$name, character(1))
  .w <- which(!is.na(.nm2))
  nm[length(nm) - .nSpec + .w] <- .nm2[.w]
  nm
}

#' Evaluate the active penalties at a fit's estimates
#' @param fit nlmixr2 fit
#' @return data frame with one row per penalty
#' @noRd
.likPenaltyEvalFit <- function(fit) {
  .iniDf <- fit$iniDf
  .th <- .iniDf[!is.na(.iniDf$ntheta), ]
  .th <- .th[order(.th$ntheta), ]
  .theta <- fit$theta
  .thetaV <- setNames(.th$est, .th$name)
  if (!is.null(.theta)) {
    .w <- intersect(names(.theta), names(.thetaV))
    .thetaV[.w] <- .theta[.w]
  }
  .eta <- fit$eta
  .etaDf <- .iniDf[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2, ]
  .etaNames <- .etaDf$name[order(.etaDf$neta1)]
  .etaM <- matrix(numeric(0), 0, 0)
  .nobs <- integer(0)
  if (is.data.frame(.eta) && nrow(.eta) > 0) {
    # every ini() eta in neta1 order; an eta missing from fit$eta is 0
    .etaM <- matrix(0, nrow(.eta), length(.etaNames))
    .w <- which(.etaNames %in% names(.eta))
    .etaM[, .w] <- as.matrix(.eta[, .etaNames[.w], drop = FALSE])
    .ids <- .eta$ID
  } else {
    .ids <- unique(fit$ID)
  }
  .tab <- table(factor(fit$ID, levels = unique(.ids)))
  .nobs <- as.integer(.tab)
  if (nrow(.etaM) == 0L) {
    .etaM <- matrix(numeric(0), length(.nobs), 0)
  }
  # one matrix in ini() eta order (an IOV fit's omega is a per-level list)
  .om <- tryCatch(.omegaMatrix(fit$omega), error = function(e) NULL)
  if (is.matrix(.om) && all(.etaNames %in% colnames(.om))) {
    .om <- .om[.etaNames, .etaNames, drop = FALSE]
  }
  if (!is.matrix(.om)) {
    .om <- matrix(numeric(0), 0, 0)
  }
  # a method that keeps the IOV rewrite on its fit (emvi, fbvi, vae); its
  # nested refits have cleared .uiIovEnv by now, so use the activated map
  .map <- nlmixr2global$likPenaltyOmMap
  if (!is.null(.map) && identical(.etaNames, .map$etas) && nrow(.om) == .map$nEst) {
    .om <- .likPenaltyOmegaUser(.om, .map, .thetaV)
  }
  .r <- .Call(`_nlmixr2est_likPenaltyEval`, as.double(.thetaV), .etaM, .om, .nobs)
  .specs <- nlmixr2global$likPenaltySpecs
  .nm <- .likPenaltyFitNames(.r$name, .specs)
  data.frame(
    name = .nm,
    inObjf = .r$inObjf,
    population = .r$population,
    subjectLL = .r$subjectLL,
    objf = .r$population - 2 * .r$subjectLL
  )
}

#' Keep the `likPenalty=` specs of an estimation on its fit
#'
#' Penalties attached to the model travel with the fit's ui; those given as
#' `nlmixr2(..., likPenalty=)` are kept here so a re-fit (`setCov()`) runs under them.
#' @param fit nlmixr2 fit
#' @param env estimation environment
#' @return nothing, called for side effects
#' @noRd
.likPenaltyStoreSpecs <- function(fit, env) {
  if (!inherits(fit, "nlmixr2FitCore") || !exists(".nlmixr2Dots", envir = env, inherits = FALSE)) {
    return(invisible())
  }
  .specs <- .likPenaltyAsList(env$.nlmixr2Dots$likPenalty)
  if (length(.specs) > 0L) {
    assign("likPenaltySpecs", .specs, envir = fit$env)
  }
  invisible()
}

#' The `likPenalty=` specs a re-fit of `fit` needs
#' @param fit nlmixr2 fit
#' @return list of specs, or `NULL`
#' @noRd
.likPenaltyRefitSpecs <- function(fit) {
  get0("likPenaltySpecs", envir = fit$env, inherits = FALSE)
}

#' Record the penalties on a fit and remove optimization-only ones from its
#' reported objective
#' @param fit nlmixr2 fit
#' @return nothing, called for side effects
#' @noRd
.likPenaltyFinalize <- function(fit) {
  if (!isTRUE(nlmixr2global$likPenaltyActive)) {
    return(invisible())
  }
  if (!inherits(fit, "nlmixr2FitCore")) {
    return(invisible())
  }
  .env <- fit$env
  # a lazily computed objective (saem) must be computed while the penalties
  # are still on
  .objDf0 <- try(get("objDf", envir = .env), silent = TRUE)
  if (is.data.frame(.objDf0) && all(is.na(.objDf0$OBJF))) {
    try(fit$objf, silent = TRUE)
  }
  .df <- try(.likPenaltyEvalFit(fit), silent = TRUE)
  if (inherits(.df, "try-error")) {
    warning("could not evaluate the likelihood penalty at the estimates", call. = FALSE)
    return(invisible())
  }
  assign("likPenalty", .df, envir = .env)
  # the fit's objective holds every subject term, and every population term
  # unless the method only uses subject terms
  .sub <- -2 * .df$subjectLL
  .delta <- sum(.sub[!.df$inObjf])
  if (identical(nlmixr2global$likPenaltyLevel, "subject")) {
    .delta <- .delta - sum(.df$population[.df$inObjf])
    if (any(.df$population != 0)) {
      warning("population likelihood penalty added to objective after fit", call. = FALSE)
    }
  } else {
    .delta <- .delta + sum(.df$population[!.df$inObjf])
  }
  if (.delta == 0 || !is.finite(.delta)) {
    return(invisible())
  }
  .objDf <- get("objDf", envir = .env)
  if (is.data.frame(.objDf) && nrow(.objDf) > 0) {
    for (.c in c("OBJF", "AIC", "BIC")) {
      if (!is.null(.objDf[[.c]])) .objDf[[.c]] <- .objDf[[.c]] - .delta
    }
    if (!is.null(.objDf[["Log-likelihood"]])) {
      .objDf[["Log-likelihood"]] <- .objDf[["Log-likelihood"]] + .delta / 2
    }
    assign("objDf", .objDf, envir = .env)
  }
  for (.v in c("OBJF", "objf", "objective", "AIC", "BIC")) {
    if (exists(.v, envir = .env, inherits = FALSE)) {
      assign(.v, get(.v, envir = .env) - .delta, envir = .env)
    }
  }
  if (exists("logLik", envir = .env, inherits = FALSE)) {
    .ll <- get("logLik", envir = .env)
    .a <- attributes(.ll)
    .ll <- as.numeric(.ll) + .delta / 2
    attributes(.ll) <- .a
    assign("logLik", .ll, envir = .env)
  }
  if (any(!.df$inObjf & .df$objf != 0)) {
    warning("likelihood penalty excluded from objective (see $likPenalty)", call. = FALSE)
  }
  invisible()
}

#' Built-in likelihood penalty pointer
#'
#' @param name `"thetaL2"` (population: `par[1] * sum((theta - par[2])^2)`
#'   on the -2LL scale), `"etaL2"` (subject: `par[2] - par[1]/2 *
#'   sum(eta^2)` added to each subject's log-likelihood) or `"omegaL2"`
#'   (population: `par[1] * sum((diag(omega)[k] - par[2])^2)` over the 1-based
#'   etas `k = par[-(1:2)]`, every eta when none)
#' @return external pointer to the C `nlmixrLikPenalty`
#' @export
#' @keywords internal
.nlmixr2LikPenaltyBuiltin <- function(name) {
  .Call(`_nlmixr2est_likPenaltyBuiltin`, name)
}

#' The thetas a likelihood penalty reads
#'
#' saem's collapsed IOV rewrite splits a mu theta `t` into per-occasion copies
#' `rx.<t>.<level>` that share one mean; a penalty still names `t` and reads
#' that shared mean, so it sees the user's thetas in their ini() order.
#' @param ui the estimated (possibly rewritten) ui
#' @return list of `name` and `est` (penalty theta order, a bounded theta by
#'   its `rxBoundedTr.` name) and `map`, the penalty theta each estimated
#'   theta reads, named by the estimated theta
#' @noRd
.likPenaltyThetaIni <- function(ui) {
  .th <- function(iniDf) {
    .w <- !is.na(iniDf$ntheta)
    .d <- iniDf[.w, , drop = FALSE]
    .d[order(.d$ntheta), , drop = FALSE]
  }
  .cur <- .th(ui$iniDf)
  .ret <- list(name = .cur$name, est = .cur$est, map = setNames(.cur$name, .cur$name))
  .col <- .uiIovEnv$iovCollapsed
  if (is.null(.col)) {
    return(.ret)
  }
  .map <- .cur$name
  for (.t in as.character(.col$pars$theta)) {
    .map[.map %in% paste0("rx.", .t, ".", .col$levels)] <- .t
  }
  .orig <- .th(.col$origIniDf)
  # the bounded transform runs after the rewrite, so the original names lack it
  .bare <- function(x) sub("^rxBoundedTr[.]", "", x)
  .u <- unique(.map)
  # the IOV state is process-global; use it only for the ui it rewrote
  if (identical(.map, .cur$name) || !setequal(.bare(.u), .bare(.orig$name))) {
    return(.ret)
  }
  # the user's order; a bounded theta keeps its estimated (internal) name
  .name <- .u[match(.bare(.orig$name), .bare(.u))]
  .est <- vapply(.name, function(n) mean(.cur$est[.map == n]), double(1), USE.NAMES = FALSE)
  list(name = .name, est = .est, map = setNames(.map, .cur$name))
}

#' Add the likelihood-penalty theta map to a saem configuration
#'
#' @param a saem configuration list
#' @param estNames names of the saem fixed effects (`Plambda` order)
#' @param thetaNames ui theta names (theta order)
#' @param thetaEst ui theta estimates (theta order)
#' @param omegaTrans saem phi1 slot (1-based) of each ini() eta, NA for none
#' @param omegaMap `.saemLikPenaltyOmegaMap()` of an IOV rewrite, or `NULL`
#' @param resNames residual parameter names in `res_offset` order
#' @return the configuration, with `penMap`/`penTheta0`/`penEtaOrd` (and
#'   `penOmOrd`/`penOmOff`/`penOmKind` for an IOV rewrite, `penResMap` for the
#'   residual parameters) when penalties are on
#' @noRd
.saemLikPenaltyCfg <- function(
  a,
  estNames,
  thetaNames,
  thetaEst,
  omegaTrans = NULL,
  omegaMap = NULL,
  resNames = NULL
) {
  if (.likPenaltyInfo()[["n"]] == 0L) {
    return(a)
  }
  if (length(estNames) != a$nlambda1 + a$nlambda0) {
    warning("saem fixed effects not matched to thetas; penalty not in M-step", call. = FALSE)
    return(a)
  }
  .m <- match(estNames, thetaNames) - 1L
  .m[is.na(.m)] <- -1L
  # several fixed effects may share one theta (collapsed IOV): it reads their mean
  a$penMap <- as.integer(.m)
  a$penTheta0 <- as.double(thetaEst)
  if (length(resNames) > 0L) {
    .r <- match(resNames, thetaNames) - 1L
    .r[is.na(.r)] <- -1L
    a$penResMap <- as.integer(.r)
  }
  if (length(omegaTrans) > 0L) {
    .o <- as.integer(omegaTrans) - 1L
    .o[is.na(.o)] <- -1L
    a$penEtaOrd <- .o
  }
  if (!is.null(omegaMap)) {
    a$penOmOrd <- omegaMap$ord
    a$penOmOff <- omegaMap$off
    a$penOmKind <- omegaMap$kind
  }
  a
}

#' Diagonal eta names of an iniDf in neta1 order
#' @param iniDf ui iniDf
#' @return character vector
#' @noRd
.likPenaltyEtaNames <- function(iniDf) {
  .d <- iniDf[!is.na(iniDf$neta1) & iniDf$neta1 == iniDf$neta2, , drop = FALSE]
  .d$name[order(.d$neta1)]
}

#' Map the user's ini() etas onto a saem IOV rewrite's omega
#'
#' The two-level rewrite carries an occasion eta as one pooled column per
#' level; the collapsed one carries `b_i + c_ik` per level, `Omega + Psi` on
#' the diagonal and `Omega` off it.  For each user eta this gives the phi1
#' slot (`ord`), a second slot of its collapsed group (`off`), and how the
#' variance is read: 0 `G[ord, ord]`, 1 (between-subject) `G[ord, off]`, 2
#' (occasion) `G[ord, ord] - G[ord, off]`.
#' @param ui the rewritten ui saem estimates
#' @return list of `ord`, `off`, `kind` (0-based slots, -1 for none), or
#'   `NULL` without an IOV rewrite
#' @noRd
.saemLikPenaltyOmegaMap <- function(ui) {
  .two <- .uiIovEnv$iovTwoLevel
  .col <- .uiIovEnv$iovCollapsed
  if (is.null(.two) && is.null(.col)) {
    return(NULL)
  }
  .exp <- .likPenaltyEtaNames(ui$iniDf)
  .tr <- as.integer(ui$saemOmegaTrans) - 1L
  if (length(.tr) != length(.exp)) {
    return(NULL)
  }
  names(.tr) <- .exp
  # the IOV state is process-global; use it only for the ui it rewrote
  .rw <- c(
    unlist(.two, use.names = FALSE),
    if (!is.null(.col)) paste0("rx.", .col$pars$eta, ".", rep(.col$levels, each = length(.col$pars$eta)))
  )
  if (!all(.rw %in% .exp)) {
    return(NULL)
  }
  .slot <- function(nm) {
    if (length(nm) == 1L && nm %in% .exp && !is.na(.tr[[nm]])) .tr[[nm]] else -1L
  }
  if (!is.null(.col)) {
    .orig <- .likPenaltyEtaNames(.col$origIniDf)
  } else {
    .orig <- .likPenaltyEtaNames(.uiIovEnv$ui$iniDf)
  }
  .ord <- .off <- rep(-1L, length(.orig))
  .kind <- integer(length(.orig))
  for (.k in seq_along(.orig)) {
    .e <- .orig[.k]
    if (!is.null(.two) && .e %in% names(.two)) {
      .ord[.k] <- .slot(.two[[.e]][1])
      next
    }
    if (!is.null(.col)) {
      .w <- which(.col$pars$eta == .e | .col$pars$iov == .e)
      if (length(.w) == 1L) {
        .s <- vapply(paste0("rx.", .col$pars$eta[.w], ".", .col$levels), .slot, integer(1))
        .s <- .s[.s >= 0L]
        if (length(.s) >= 2L) {
          .ord[.k] <- .s[1]
          .off[.k] <- .s[2]
          .kind[.k] <- if (.col$pars$eta[.w] == .e) 1L else 2L
        }
        next
      }
    }
    .ord[.k] <- .slot(.e)
  }
  list(ord = .ord, off = .off, kind = .kind)
}
