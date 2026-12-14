#' Row names of EBV (conditional variance) shrinkage rows
#' @param src source label, or `NULL` for the fit's own conditional variances
#' @return the var and sd row names
#' @noRd
.shrinkEbvRowNames <- function(src = NULL) {
  .p <- paste(c("ebv", src), collapse = " ")
  paste(.p, c("var shrinkage (%)", "sd shrinkage (%)"))
}

# the EBV rows from the fit's own conditional variances
.shrinkEbvRows <- .shrinkEbvRowNames()

#' EBV shrinkage of each eta from per-subject conditional variances
#'
#' The var row is `100 * mean_i(v[i, j]) / omega[j, j]` (by the law of total
#' variance this is `1 - Var(E(eta | y)) / omega`); the sd row is
#' `100 * (1 - sqrt(1 - var/100))`, 100 when the var row exceeds 100.
#'
#' @param v subjects x etas matrix of conditional variances, columns named by
#'   eta; a non-finite entry is left out of the mean
#' @param omega the fit's Omega
#' @param etaNames etas to compute
#' @param rows the two row names
#' @return 2 x `length(etaNames)` matrix (`NA` for an eta with no positive
#'   omega or no subject with a finite conditional variance)
#' @author Matthew L. Fidler
#' @noRd
.shrinkEbv <- function(v, omega, etaNames, rows = .shrinkEbvRows) {
  .ret <- matrix(NA_real_, 2L, length(etaNames), dimnames = list(rows, etaNames))
  if (!is.matrix(v) || !is.matrix(omega)) {
    return(.ret)
  }
  for (.e in intersect(etaNames, intersect(colnames(v), rownames(omega)))) {
    .om <- omega[.e, .e]
    .v <- v[, .e]
    .v <- .v[is.finite(.v) & .v >= 0]
    if (!is.finite(.om) || .om <= 0 || length(.v) == 0L) {
      next
    }
    .var <- 100 * mean(.v) / .om
    .ret[, .e] <- c(.var, 100 * (1 - sqrt(max(0, 1 - .var / 100))))
  }
  .ret
}

#' Per-subject conditional variances from `fit$phiC`
#'
#' @param phiC list of per-subject conditional covariances (`NA` for a
#'   subject whose inner Hessian could not be inverted)
#' @return subjects x etas matrix, or `NULL`
#' @author Matthew L. Fidler
#' @noRd
.shrinkEbvPhiC <- function(phiC) {
  if (!is.list(phiC) || length(phiC) == 0L) {
    return(NULL)
  }
  .ok <- vapply(phiC, is.matrix, logical(1))
  if (!any(.ok)) {
    return(NULL)
  }
  .n <- colnames(phiC[[which(.ok)[1]]])
  .d <- lapply(phiC, function(m) {
    if (is.matrix(m) && identical(colnames(m), .n)) diag(m) else rep(NA_real_, length(.n))
  })
  matrix(unlist(.d), ncol = length(.n), byrow = TRUE, dimnames = list(NULL, .n))
}

#' Add the EBV shrinkage rows to a shrinkage table
#'
#' Only the subject-level etas are filled, from a SAEM fit's chains or else
#' from `phiC`; IWRES, occasion and mixture-model columns, and fits with
#' neither, get `NA`.  A SAEM fit with a `phiC` from `addCwres()` or
#' `setOfv()` also gets `ebv focei ...` (or `foce`) rows from it.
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
  .v <- NULL
  .omega <- NULL
  .extra <- NULL
  if (is.environment(fit) && !.shrinkEbvMixture(fit)) {
    .v <- .shrinkEbvPhiC(get0("phiC", envir = fit, inherits = FALSE))
    .omega <- get0("omega", envir = fit, inherits = FALSE)
    # an IOV fit's Omega is a list by level
    if (is.list(.omega)) {
      .omega <- .omega$id
    }
    # a SAEM fit's own chains are its conditional distribution; phiC (from a
    # later addCwres()) is the FOCEi approximation at its etas, kept as extra rows
    .s <- if (is.matrix(.omega)) .shrinkEbvSaem(fit, .omega)
    if (!is.null(.s)) {
      if (!is.null(.v)) {
        # a fit saved before phiCSource existed took it from addCwres()
        .src <- tolower(get0("phiCSource", envir = fit, inherits = FALSE))
        if (length(.src) != 1L) {
          .src <- "focei"
        }
        .extra <- .shrinkEbv(.v, .omega, names(shrink), .shrinkEbvRowNames(.src))
      }
      .v <- .s
    }
  }
  rbind(shrink, as.data.frame(rbind(.shrinkEbv(.v, .omega, names(shrink)), .extra)))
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

#' Per-subject conditional variances from a SAEM fit's own chains
#'
#' The draws are the chains of the last half of the `nEm` iterations that
#' ran.  An eta SAEM does not sample for a subject (uninformative)
#' keeps its prior variance, so it counts as fully shrunk.  The chain
#' variances are cached in the fit as `shrinkEbvSaem` once the chains exist.
#' @param fit fit environment
#' @param omega the fit's Omega (matrix)
#' @return subjects x etas matrix, or `NULL` when the fit is not SAEM, has
#'   temporary etas, has no `nEm` chains to use, or is an IOV fit (whose
#'   chains are of the rewritten model)
#' @author Matthew L. Fidler
#' @noRd
.shrinkEbvSaem <- function(fit, omega) {
  # temporary etas: the chains also sampled parameters the model holds fixed
  if (
    !identical(get0("est", envir = fit, inherits = FALSE), "saem") ||
      length(get0("saemPseudoEtas", envir = fit, inherits = FALSE)) > 0L
  ) {
    return(NULL)
  }
  .v <- get0("shrinkEbvSaem", envir = fit, inherits = FALSE)
  if (is.null(.v)) {
    .v <- tryCatch(.shrinkEbvSaemChains(fit), error = function(e) NULL)
    if (is.null(.v)) {
      return(NULL)
    }
    assign("shrinkEbvSaem", .v, envir = fit)
  }
  for (.e in intersect(colnames(.v), rownames(omega))) {
    .v[is.na(.v[, .e]), .e] <- omega[.e, .e]
  }
  .v
}

#' Chain variances behind `.shrinkEbvSaem()`
#' @param fit fit environment
#' @return subjects x etas matrix (`NA` where SAEM does not sample the eta),
#'   or `NULL`
#' @noRd
.shrinkEbvSaemChains <- function(fit) {
  .phiM <- get0("phiM", envir = fit, inherits = FALSE)
  if (inherits(.phiM, "raw")) {
    .phiM <- .deserializeRaw(.phiM, rxode2::rxGetSerialType_(.phiM))
  }
  .saem <- get0("saem0", envir = fit, inherits = FALSE)
  .ranef <- get0("ranef", envir = fit, inherits = FALSE)
  if (!is.array(.phiM) || length(dim(.phiM)) != 4L || is.null(.saem) || !is.data.frame(.ranef)) {
    return(NULL)
  }
  # the burn-in actually used (nBurn = "auto"), else the configured one
  .nBurn <- attr(.saem, "saem.cfg")$nPhase1
  if (length(.nBurn) != 1L) {
    .nBurn <- get0("saemControl", envir = fit, inherits = FALSE)$mcmc$niter[1]
  }
  if (length(.nBurn) != 1L || !is.numeric(.nBurn)) {
    return(NULL)
  }
  # an early stop trims phiM, so count the nEm iterations that ran
  .nit <- (dim(.phiM)[3] - as.integer(.nBurn)) %/% 2L
  if (.nit < 1L) {
    return(NULL)
  }
  .keep <- dim(.phiM)[3] - rev(seq_len(.nit)) + 1L
  .etaNames <- setdiff(names(.ranef), "ID")
  .ui <- rxode2::rxUiDecompress(get("ui", envir = fit, inherits = FALSE))
  .d <- .condDistSaemDraws(.saem, .phiM, .keep, .ui$saemOmegaTrans, .etaNames)
  if (is.null(.d) || dim(.d)[3] < 2L) {
    return(NULL)
  }
  matrix(apply(.d, c(1L, 2L), stats::var), ncol = length(.etaNames), dimnames = list(NULL, .etaNames))
}
