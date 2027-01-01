#' The ui an IOV fit estimated
#'
#' @param env fit environment
#' @return list of `ui` (the rewritten model when the fit kept it, otherwise
#'   the fit's own) and `theta`, its estimates by name
#' @noRd
.parEstScaleUi <- function(env) {
  .keep <- get0("iovTables", envir = env, inherits = FALSE)
  .ui <- rxode2::rxUiDecompress(if (is.null(.keep)) env$ui else .keep$ui)
  .df <- .ui$iniDf
  .theta <- setNames(.df$est, .df$name)[!is.na(.df$ntheta)]
  if (!is.null(.keep)) {
    .w <- intersect(names(.theta), names(.keep$fixef))
    .theta[.w] <- .keep$fixef[.w]
  }
  list(ui = .ui, theta = .theta)
}

#' Standard errors by covariance row name
#'
#' @param cov covariance matrix, or `NULL`
#' @param nm row names wanted
#' @return standard errors, `NA` for a row that is absent or not positive
#' @noRd
.parEstScaleSe <- function(cov, nm) {
  if (!is.matrix(cov) || is.null(rownames(cov))) {
    return(rep(NA_real_, length(nm)))
  }
  .v <- unname(diag(cov)[match(nm, rownames(cov))])
  .v[!is.finite(.v) | .v <= 0] <- NA_real_
  sqrt(.v)
}

#' Rows of `$parEstScale`
#'
#' @param name,type,scale,est,se the columns
#' @return data frame
#' @noRd
.parEstScaleDf <- function(
  name = character(0),
  type = character(0),
  scale = character(0),
  est = numeric(0),
  se = numeric(0)
) {
  data.frame(
    name = name,
    type = rep(type, length.out = length(name)),
    scale = rep(scale, length.out = length(name)),
    est = unname(est),
    se = unname(se),
    stringsAsFactors = FALSE
  )
}

#' Inter-occasion variances on the scale they were estimated on
#'
#' A magnitude theta is on the `iovXform` scale its back-transformation names;
#' a variance estimated in omega (`iovMethod = "omega"`, saem) is on the
#' variance scale.
#'
#' @param env fit environment
#' @return data frame, see `.parEstScale()`
#' @noRd
.parEstScaleIov <- function(env) {
  .final <- rxode2::rxUiDecompress(env$ui)
  .df <- .final$iniDf
  .cov <- env$cov
  .cur <- .parEstScaleUi(env)
  .est <- .cur$ui$iniDf
  .kept <- !is.null(get0("iovTables", envir = env, inherits = FALSE))
  .rows <- lapply(.uiIovNames(.final), function(v) {
    .w <- which(.df$name == v)
    if (isTRUE(.df$fix[.w])) {
      return(NULL)
    }
    .m <- which(.est$name == v & !is.na(.est$ntheta) & !.est$fix)
    if (length(.m) == 1L) {
      .tr <- .est$backTransform[.m]
      .scale <- tolower(sub("^nlmixr2iov(.*)(Cv|Sd)$", "\\1", .tr))
      .val <- .cur$theta[[v]]
      if (.scale %in% c("sd", "var")) {
        # the model uses its magnitude only
        .val <- abs(.val)
      }
      return(.parEstScaleDf(v, "iov", .scale, .val, .parEstScaleSe(.cov, v)))
    }
    .om <- paste0("om.", v)
    if (!.kept && !(.om %in% rownames(.cov))) {
      # the estimated model was not kept, so the scale is unknown
      return(.parEstScaleDf(v, "iov", NA_character_, NA_real_, NA_real_))
    }
    .parEstScaleDf(v, "iov", "var", .df$est[.w], .parEstScaleSe(.cov, .om))
  })
  do.call(rbind, c(list(.parEstScaleDf()), .rows))
}

#' Mixture probabilities on the scale they were estimated on
#'
#' `$cov` holds them as probabilities; the mlogit covariance undoes that
#' rotation with the same Jacobian (`.mixProbJacobian()`).  saem estimates the
#' probabilities themselves.
#'
#' @param env fit environment
#' @return data frame, see `.parEstScale()`
#' @noRd
.parEstScaleMix <- function(env) {
  .mix <- .mixEnvPieces(env)
  if (is.null(.mix) || all(.mix$fixed)) {
    return(.parEstScaleDf())
  }
  .free <- !.mix$fixed
  .nm <- .mix$names[.free]
  .cov <- env$cov
  if (isTRUE(env$mixProbNatural)) {
    .se <- .parEstScaleSe(.cov, .nm)
    return(.parEstScaleDf(.nm, "mix", "prob", .mix$p[.free], .se))
  }
  .est <- log(.mix$p) - log(.mix$pi[length(.mix$pi)])
  .se <- rep(NA_real_, length(.nm))
  .in <- which(.nm %in% rownames(.cov))
  if (is.matrix(.cov) && length(.in) > 0L) {
    # a proportion missing from $cov was held fixed, as .mixCovToProbScale() has it
    .jf <- .mixProbJacobian(.mix$p)[.free, .free, drop = FALSE]
    .j <- .jf[.in, .in, drop = FALSE]
    .ji <- tryCatch(solve(.j), error = function(e) NULL)
    if (!is.null(.ji)) {
      .t <- .ji %*% .cov[.nm[.in], .nm[.in], drop = FALSE] %*% t(.ji)
      dimnames(.t) <- list(.nm[.in], .nm[.in])
      .se[.in] <- .parEstScaleSe(.t, .nm[.in])
    }
  }
  .parEstScaleDf(.nm, "mix", "mlogit", .est[.free], .se)
}

#' Estimates and standard errors on the scale they were estimated on
#'
#' Only the parameters a fit reports on another scale: the inter-occasion
#' variances and the mixture probabilities.
#'
#' @param env fit environment
#' @return data frame with `name`, `type` (`"iov"` or `"mix"`), `scale`, `est`
#'   and `se`; `NULL` when the model estimates neither
#' @noRd
.parEstScale <- function(env) {
  if (is.null(env$ui)) {
    return(NULL)
  }
  .ret <- rbind(.parEstScaleIov(env), .parEstScaleMix(env))
  if (nrow(.ret) == 0L) {
    return(NULL)
  }
  .ret
}

#' @rdname nmObjGet
#' @details
#' \code{$parEstScale} gives the estimate and standard error of each estimated
#' inter-occasion variance and mixture probability on the scale it was estimated on,
#' which is not the scale \code{$parFixedDf} and the final model report.  \code{scale}
#' is \code{"sd"}, \code{"var"}, \code{"logsd"} or \code{"logvar"} for an inter-occasion
#' variance and \code{"mlogit"} (see \code{\link[rxode2]{mlogit}}) or \code{"prob"} for
#' a mixture probability.  \code{se} is \code{NA} when \code{$cov} does not have the
#' parameter, and \code{scale} and \code{est} are too for an inter-occasion variance of
#' an older fit that did not keep the model it estimated; \code{$parEstScale} is
#' \code{NULL} when the model has neither kind.
#' @export
nmObjGet.parEstScale <- function(x, ...) {
  .parEstScale(x[[1]]$env)
}
attr(nmObjGet.parEstScale, "desc") <- "IOV variances and mixture probabilities on their estimation scale"
attr(nmObjGet.parEstScale, "rstudio") <- data.frame(
  name = "iov.cl",
  type = "iov",
  scale = "sd",
  est = 0.3,
  se = 0.1
)
