#' Where each covariance parameter sits in the prior penalty's inputs
#'
#' @param nm covariance parameter names
#' @param thetaNames theta names in theta order
#' @param etaNames eta names in ini() order
#' @return list of `theta` (index or `NA`) and `i`/`j` (omega cell or `NA`)
#' @noRd
.likPenaltyCovMap <- function(nm, thetaNames, etaNames) {
  .th <- match(nm, thetaNames)
  .i <- .j <- rep(NA_integer_, length(nm))
  .om <- startsWith(nm, "om.")
  .i[.om] <- .j[.om] <- match(substring(nm[.om], 4L), etaNames)
  .cov <- which(startsWith(nm, "cov."))
  for (.k in .cov) {
    # cov.<eta1>.<eta2>, eta names may themselves contain dots
    .rest <- substring(nm[.k], 5L)
    for (.a in etaNames[startsWith(.rest, paste0(etaNames, "."))]) {
      .b <- match(substring(.rest, nchar(.a) + 2L), etaNames)
      if (!is.na(.b)) {
        .i[.k] <- match(.a, etaNames)
        .j[.k] <- .b
      }
    }
  }
  list(theta = .th, i = .i, j = .j)
}

#' Hessian of the `ini({})` prior penalty (-2LL scale) in covariance parameters
#'
#' Central differences of the active `"prior"` likelihood penalty.
#' @param x parameter values
#' @param map `.likPenaltyCovMap()` of the parameters
#' @param theta full natural-scale theta vector
#' @param omega full omega matrix in ini() eta order
#' @param h step per parameter
#' @return the Hessian, or `NULL` when no prior penalty is active
#' @noRd
.likPenaltyCovPriorHess <- function(x, map, theta, omega, h) {
  .eta <- matrix(numeric(0), 1L, 0L)
  .f <- function(v) {
    .t <- theta
    .o <- omega
    .w <- !is.na(map$theta)
    .t[map$theta[.w]] <- v[.w]
    for (.k in which(!is.na(map$i))) {
      .o[map$i[.k], map$j[.k]] <- .o[map$j[.k], map$i[.k]] <- v[.k]
    }
    .r <- .Call(`_nlmixr2est_likPenaltyEval`, as.double(.t), .eta, .o, 1L)
    sum(.r$population[.r$name == "prior"])
  }
  .n <- length(x)
  .hs <- matrix(0, .n, .n)
  .f0 <- .f(x)
  .e <- function(k, s) {
    .v <- x
    .v[k] <- .v[k] + s * h[k]
    .v
  }
  for (.a in seq_len(.n)) {
    .hs[.a, .a] <- (.f(.e(.a, 1)) - 2 * .f0 + .f(.e(.a, -1))) / h[.a]^2
    for (.b in seq_len(.a - 1L)) {
      .pp <- x
      .pp[c(.a, .b)] <- .pp[c(.a, .b)] + h[c(.a, .b)]
      .pm <- x
      .pm[.a] <- .pm[.a] + h[.a]
      .pm[.b] <- .pm[.b] - h[.b]
      .mp <- x
      .mp[.a] <- .mp[.a] - h[.a]
      .mp[.b] <- .mp[.b] + h[.b]
      .mm <- x
      .mm[c(.a, .b)] <- .mm[c(.a, .b)] - h[c(.a, .b)]
      .hs[.a, .b] <- .hs[.b, .a] <- (.f(.pp) - .f(.pm) - .f(.mp) + .f(.mm)) / (4 * h[.a] * h[.b])
    }
  }
  .hs
}

#' The fit's natural-scale thetas and ini()-ordered omega
#' @param fit the finalized fit
#' @return list of `theta` (named, theta order), `omega` and `etaNames`, or
#'   `NULL` when the omega cannot be ordered
#' @noRd
.likPenaltyCovPoint <- function(fit) {
  .iniDf <- fit$iniDf
  .th <- .iniDf[!is.na(.iniDf$ntheta), , drop = FALSE]
  .th <- .th[order(.th$ntheta), , drop = FALSE]
  .theta <- stats::setNames(.th$est, .th$name)
  .fixef <- tryCatch(fit$theta, error = function(e) NULL)
  .w <- intersect(names(.fixef), names(.theta))
  .theta[.w] <- .fixef[.w]
  .etaNames <- .likPenaltyEtaNames(.iniDf)
  .om <- tryCatch(.omegaMatrix(fit$omega), error = function(e) NULL)
  if (!is.matrix(.om) || !all(.etaNames %in% colnames(.om))) {
    return(NULL)
  }
  list(theta = .theta, omega = .om[.etaNames, .etaNames, drop = FALSE], etaNames = .etaNames)
}

#' A covariance with the prior's curvature added to its information
#'
#' Only the finite block is updated; an unidentified (NA) row stays NA.
#' @param cov named covariance
#' @param pt `.likPenaltyCovPoint()` of the fit
#' @return the updated covariance, or `NULL` when the prior does not reach it
#' @noRd
.likPenaltyCovPriorAdd <- function(cov, pt) {
  .ok <- is.finite(diag(cov))
  .ok <- .ok & apply(is.finite(cov[, .ok, drop = FALSE]), 1L, all)
  if (!any(.ok)) {
    return(NULL)
  }
  .c <- cov[.ok, .ok, drop = FALSE]
  .map <- .likPenaltyCovMap(rownames(.c), names(pt$theta), pt$etaNames)
  .x <- ifelse(
    !is.na(.map$theta),
    pt$theta[.map$theta],
    ifelse(!is.na(.map$i), pt$omega[cbind(.map$i, .map$j)], NA_real_)
  )
  .use <- !is.na(.x)
  if (!any(.use)) {
    return(NULL)
  }
  .map <- lapply(.map, function(v) v[.use])
  .h <- pmax(1e-3 * sqrt(diag(.c))[.use], 1e-6 * pmax(1, abs(.x[.use])))
  .hp <- .likPenaltyCovPriorHess(.x[.use], .map, as.double(pt$theta), pt$omega, .h)
  .info <- tryCatch(solve(.c), error = function(e) NULL)
  if (is.null(.info) || !all(is.finite(.hp)) || all(.hp == 0)) {
    return(NULL)
  }
  .info[.use, .use] <- .info[.use, .use] + 0.5 * .hp
  .new <- tryCatch(solve(.info), error = function(e) NULL)
  if (is.null(.new) || !all(is.finite(diag(.new))) || any(diag(.new) <= 0)) {
    warning("prior curvature left the covariance not positive definite", call. = FALSE)
    return(NULL)
  }
  .ret <- cov
  .ret[.ok, .ok] <- (.new + t(.new)) / 2
  .ret
}

#' Fold the `ini({})` prior's curvature into a saem fit's covariance
#'
#' saem's covariance methods (`"linFim"`, `"fim"`, `"sa"`, ...) are the
#' information of the likelihood alone; a prior adds half its `-2 log p`
#' Hessian to the information.  A sandwich (S) covariance is left alone.
#' @param fit the finalized fit
#' @param env the estimation environment
#' @return `TRUE` when the covariance was updated, invisibly
#' @noRd
.likPenaltyCovPrior <- function(fit, env) {
  if (!.likPenaltyPriorActive() || !.likPenaltyPriorViaPenalty(env)) {
    return(invisible(FALSE))
  }
  .fEnv <- if (is.environment(fit)) fit else fit$env
  .cov <- tryCatch(fit$cov, error = function(e) NULL)
  .pt <- .likPenaltyCovPoint(fit)
  if (!is.matrix(.cov) || is.null(rownames(.cov)) || is.null(.pt)) {
    return(invisible(FALSE))
  }
  .lab <- tryCatch(as.character(fit$covMethod), error = function(e) "")
  if (length(.lab) == 1L && grepl("(^|[^a-z])s([^a-z]|$)", .lab)) {
    warning("prior curvature not added to a sandwich covariance", call. = FALSE)
    return(invisible(FALSE))
  }
  .new <- .likPenaltyCovPriorAdd(.cov, .pt)
  if (is.null(.new)) {
    return(invisible(FALSE))
  }
  if (exists("covR", envir = .fEnv, inherits = FALSE)) {
    rm("covR", envir = .fEnv)
  }
  if (all(is.finite(.new))) {
    return(invisible(isTRUE(.covInstall(.fEnv, .new, .lab, warn = FALSE, stash = FALSE))))
  }
  # a partial (NA row) covariance: .covInstall() refuses it, as saem's own does not
  assign("cov", .new, envir = .fEnv)
  .updateParFixedRefreshSeFromCov(.fEnv, .new)
  .nlmixr2CovConditionUpdate(.fEnv)
  invisible(TRUE)
}
