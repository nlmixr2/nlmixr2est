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

#' Place a collapsed IOV fit's covariance parameters
#'
#' The collapsed rewrite estimates per-occasion copies `rx.<theta>.<k>` of a
#' mu theta and a compound-symmetric block over `rx.<eta>.<k>`: `Omega + Psi`
#' on the diagonal, `Omega` off it.  The prior reads the copies' mean, Omega
#' (the user's eta) from the off-diagonal and Psi (the occasion eta) from the
#' diagonal minus the off-diagonal.
#' @param nm covariance parameter names
#' @param pt `.likPenaltyCovPoint()` of the fit
#' @return list of `theta` (index or `NA`), `grp` (block or `NA`), `kind`
#'   (1 diagonal, 2 off-diagonal), `eta`/`iov` (the block's eta indices), `n`
#'   (how many parameters share the row's mean, an unidentified one included)
#'   and `x` (the parameter's value), or `NULL` without a collapsed rewrite
#' @noRd
.likPenaltyCovCollapsed <- function(nm, pt) {
  .col <- .uiIovEnv$iovCollapsed
  if (is.null(.col)) {
    return(NULL)
  }
  .n <- length(nm)
  .ret <- list(
    theta = rep(NA_integer_, .n),
    grp = rep(NA_integer_, .n),
    kind = rep(NA_integer_, .n),
    eta = rep(NA_integer_, .n),
    iov = rep(NA_integer_, .n),
    n = rep(NA_integer_, .n),
    x = rep(NA_real_, .n)
  )
  .nl <- length(.col$levels)
  # `x` serves both kinds of row: the theta for a copy, Omega + Psi (diagonal)
  # or Omega (off-diagonal) for a block cell
  for (.g in seq_len(nrow(.col$pars))) {
    .p <- .col$pars[.g, ]
    .w <- nm %in% paste0("rx.", .p$theta, ".", .col$levels)
    .ret$theta[.w] <- match(.p$theta, names(pt$theta))
    .ret$n[.w] <- .nl
    .ret$x[.w] <- pt$theta[.ret$theta[.w]]
    .e <- match(.p$eta, pt$etaNames)
    .i <- match(.p$iov, pt$etaNames)
    if (is.na(.e) || is.na(.i)) {
      next
    }
    .ce <- paste0("rx.", .p$eta, ".", .col$levels)
    .off <- outer(.ce, .ce, function(a, b) paste0("cov.", a, ".", b))
    .om <- pt$omega[.e, .e]
    for (.k in 1:2) {
      .w <- nm %in% if (.k == 1L) paste0("om.", .ce) else .off[row(.off) != col(.off)]
      .ret$grp[.w] <- .g
      .ret$kind[.w] <- .k
      .ret$eta[.w] <- .e
      .ret$iov[.w] <- .i
      .ret$n[.w] <- if (.k == 1L) .nl else (.nl * (.nl - 1L)) %/% 2L
      .ret$x[.w] <- if (.k == 1L) .om + pt$omega[.i, .i] else .om
    }
  }
  .ret
}

#' The user's theta/omega cells behind the covariance parameters
#'
#' Each cell is linear in the parameters: a per-occasion copy moves its theta
#' by `1/n`, and a collapsed block's Omega is the off-diagonal mean and Psi the
#' diagonal mean minus it.  `n` counts a copy the covariance left out (NA row).
#' @param map `.likPenaltyCovMap()` of the parameters, with the collapsed
#'   block entries (`grp`, `kind`, `eta`, `iov`, `n`) of
#'   `.likPenaltyCovCollapsed()` when there is one
#' @return list of `theta`, `i`, `j` (each cell's place, or `NA`), `block`
#'   (is it a collapsed variance) and `jac` (cells by parameters)
#' @noRd
.likPenaltyCovCells <- function(map) {
  .np <- length(map$theta)
  .ret <- list(theta = integer(0), i = integer(0), j = integer(0), block = logical(0), jac = matrix(0, 0L, .np))
  .add <- function(ret, row, theta = NA_integer_, i = NA_integer_, j = NA_integer_, block = FALSE) {
    list(
      theta = c(ret$theta, theta),
      i = c(ret$i, i),
      j = c(ret$j, j),
      block = c(ret$block, block),
      jac = rbind(ret$jac, row, deparse.level = 0)
    )
  }
  # only a per-occasion copy shares its cell (`n` is NA otherwise)
  .wt <- if (is.null(map$n)) rep(1, .np) else ifelse(is.na(map$n), 1, 1 / map$n)
  for (.k in unique(stats::na.omit(map$theta))) {
    .ret <- .add(.ret, .wt * (map$theta %in% .k), theta = .k)
  }
  for (.k in which(!is.na(map$i))) {
    .ret <- .add(.ret, as.numeric(seq_len(.np) == .k), i = map$i[.k], j = map$j[.k])
  }
  for (.g in unique(stats::na.omit(map$grp))) {
    .w <- map$grp %in% .g
    .e <- map$eta[.w][1]
    .i <- map$iov[.w][1]
    .om <- .wt * (.w & map$kind %in% 2L)
    .tot <- .wt * (.w & map$kind %in% 1L)
    .ret <- .add(.ret, .om, i = .e, j = .e, block = TRUE)
    .ret <- .add(.ret, .tot - .om, i = .i, j = .i, block = TRUE)
  }
  .ret
}

#' Hessian of the `ini({})` prior penalty (-2LL scale) in covariance parameters
#'
#' Central differences of the active `"prior"` likelihood penalty in the user's
#' theta/omega cells, carried to the parameters by the (linear) cell map.
#' Differencing the redundant per-occasion copies themselves would leave an
#' error in the directions the prior does not see.
#' @param map see `.likPenaltyCovCells()`
#' @param theta full natural-scale theta vector
#' @param omega full omega matrix in ini() eta order
#' @param h step per parameter
#' @return the Hessian
#' @noRd
.likPenaltyCovPriorHess <- function(map, theta, omega, h) {
  .eta <- matrix(numeric(0), 1L, 0L)
  .cell <- .likPenaltyCovCells(map)
  .isTh <- !is.na(.cell$theta)
  .ij <- cbind(.cell$i, .cell$j)[!.isTh, , drop = FALSE]
  .x <- numeric(length(.isTh))
  .x[.isTh] <- theta[.cell$theta[.isTh]]
  .x[!.isTh] <- omega[.ij]
  .h <- apply(.cell$jac != 0, 1L, function(w) if (any(w)) min(h[w]) else min(h))
  # a collapsed variance's step must leave it positive, but not be so small
  # that rounding swamps a flat prior's curvature
  .w <- .cell$block & .x > 0
  .h[.w] <- pmin(.h[.w], 0.03 * .x[.w])
  .f <- function(v) {
    .t <- theta
    .o <- omega
    .t[.cell$theta[.isTh]] <- v[.isTh]
    .o[.ij] <- v[!.isTh]
    .o[.ij[, 2:1, drop = FALSE]] <- v[!.isTh]
    .r <- .Call(`_nlmixr2est_likPenaltyEval`, as.double(.t), .eta, .o, 1L)
    sum(.r$population[.r$name == "prior"])
  }
  .n <- length(.x)
  .hs <- matrix(0, .n, .n)
  .f0 <- .f(.x)
  # the penalty with cells `k` moved by `s` steps
  .at <- function(k, s) {
    .v <- .x
    .v[k] <- .v[k] + s * .h[k]
    .f(.v)
  }
  for (.a in seq_len(.n)) {
    .hs[.a, .a] <- (.at(.a, 1) - 2 * .f0 + .at(.a, -1)) / .h[.a]^2
    for (.b in seq_len(.a - 1L)) {
      .k <- c(.a, .b)
      .d <- .at(.k, c(1, 1)) - .at(.k, c(1, -1)) - .at(.k, c(-1, 1)) + .at(.k, c(-1, -1))
      .hs[.a, .b] <- .hs[.b, .a] <- .d / (4 * .h[.a] * .h[.b])
    }
  }
  crossprod(.cell$jac, .hs %*% .cell$jac)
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
  .col <- .likPenaltyCovCollapsed(rownames(.c), pt)
  if (!is.null(.col)) {
    .w <- is.na(.x) & !is.na(.col$x)
    .map$theta[.w] <- .col$theta[.w]
    .x[.w] <- .col$x[.w]
    .map[c("grp", "kind", "eta", "iov", "n")] <- .col[c("grp", "kind", "eta", "iov", "n")]
  }
  .use <- !is.na(.x)
  if (!any(.use)) {
    return(NULL)
  }
  .map <- lapply(.map, function(v) v[.use])
  .h <- pmax(1e-3 * sqrt(diag(.c))[.use], 1e-6 * pmax(1, abs(.x[.use])))
  .hp <- .likPenaltyCovPriorHess(.map, as.double(pt$theta), pt$omega, .h)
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
