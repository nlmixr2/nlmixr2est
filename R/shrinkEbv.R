# row names of the EBV (conditional variance) shrinkage rows added to `$shrink`
.shrinkEbvRows <- c("ebv var shrinkage (%)", "ebv sd shrinkage (%)")

#' EBV shrinkage of each eta from the per-subject conditional covariances
#'
#' The var row is `100 * mean_i(C_i[j, j]) / omega[j, j]` (by the law of total
#' variance this is `1 - Var(E(eta | y)) / omega`); the sd row is
#' `100 * (1 - sqrt(1 - var/100))`, 100 when the var row exceeds 100.
#'
#' @param phiC list of per-subject conditional covariances (`fit$phiC`)
#' @param omega the fit's Omega
#' @param etaNames etas to compute
#' @return 2 x `length(etaNames)` matrix (`NA` for an eta with no positive
#'   omega or no subject with a finite conditional variance)
#' @author Matthew L. Fidler
#' @noRd
.shrinkEbv <- function(phiC, omega, etaNames) {
  .ret <- matrix(NA_real_, 2L, length(etaNames), dimnames = list(.shrinkEbvRows, etaNames))
  if (!is.list(phiC) || length(phiC) == 0L || !is.matrix(omega)) {
    return(.ret)
  }
  for (.e in etaNames) {
    .om <- if (.e %in% rownames(omega)) omega[.e, .e] else NA_real_
    if (!is.finite(.om) || .om <= 0) {
      next
    }
    .v <- vapply(
      phiC,
      function(m) {
        if (is.matrix(m) && .e %in% colnames(m)) m[.e, .e] else NA_real_
      },
      numeric(1)
    )
    .v <- .v[is.finite(.v) & .v >= 0]
    if (length(.v) == 0L) {
      next
    }
    .var <- 100 * mean(.v) / .om
    .ret[, .e] <- c(.var, 100 * (1 - sqrt(max(0, 1 - .var / 100))))
  }
  .ret
}

#' Add the EBV shrinkage rows to a shrinkage table
#'
#' Only the subject-level etas are filled; IWRES, occasion and
#' mixture-model columns, and fits without `phiC`, get `NA`.
#'
#' @param shrink a fit's shrinkage table, or a list of them (IOV fits)
#' @param fit fit environment
#' @return `shrink` with the `.shrinkEbvRows` rows appended
#' @author Matthew L. Fidler
#' @noRd
.shrinkAddEbv <- function(shrink, fit) {
  if (is.list(shrink) && !is.data.frame(shrink)) {
    .ret <- lapply(names(shrink), function(.n) {
      .shrinkAddEbv(shrink[[.n]], if (.n == "id") fit)
    })
    names(.ret) <- names(shrink)
    return(.ret)
  }
  if (!is.data.frame(shrink) || any(.shrinkEbvRows %in% row.names(shrink))) {
    return(shrink)
  }
  .phiC <- NULL
  .omega <- NULL
  if (is.environment(fit) && !.shrinkEbvMixture(fit)) {
    .phiC <- get0("phiC", envir = fit, inherits = FALSE)
    .omega <- get0("omega", envir = fit, inherits = FALSE)
    # an IOV fit's Omega is a list by level
    if (is.list(.omega)) .omega <- .omega$id
  }
  rbind(shrink, as.data.frame(.shrinkEbv(.phiC, .omega, names(shrink))))
}

#' Is a fit a mixture model?
#'
#' Its `phiC` is the first component's, which is not every subject's
#' conditional covariance.
#' @param fit fit environment
#' @return logical
#' @noRd
.shrinkEbvMixture <- function(fit) {
  .ui <- get0("ui", envir = fit, inherits = FALSE)
  if (is.null(.ui)) {
    return(FALSE)
  }
  length(tryCatch(rxode2::rxUiDecompress(.ui)$mixProbs, error = function(e) NULL)) > 0L
}
