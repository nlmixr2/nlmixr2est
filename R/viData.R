# viData.R -- data preparation for est="emvi"/"fbvi".  Builds, from the rxode2 ui + data:
#  - the eta<->theta (population) map and initial theta / omega from ini()
#  - the subjects: those with an observation, as the FOCEi inner problem keeps them
#  - the latent-parameter classification that drives the gradient path:
#      * mu-referenced structural thetas    -> gradient via d/dtheta = d/deta
#      * non-mu structural thetas           -> theta-sensitivity ODE (impThetaScore)
#      * residual-error (sigma) thetas      -> algebraic d(V)/d(theta) (impThetaScore)
# Both methods dispatch with attr `unbounded=TRUE`, so bounded population parameters are
# already on the unconstrained real scale by the time this runs (the variational
# family lives in that real coordinate space, per Kucukelbir 2017 Sec 2.3).

#' Classify the population parameters for the variational gradient path.
#' @param ui rxode2 ui object
#' @return list(muRefThetaIdx (per eta, 1-based ntheta or NA), struct, sigma, all)
#'   where `struct`/`sigma`/`all` are the non-mu theta-sensitivity indices from
#'   `.impmapEstTheta` and `muRefThetaIdx[k]` is the theta mu-referenced by eta k.
#' @noRd
.adviClassifyPars <- function(ui) {
  .map <- .foceiEtaThetaMap(ui)
  .thRows <- ui$iniDf[!is.na(ui$iniDf$ntheta), , drop = FALSE]
  .thRows <- .thRows[order(.thRows$ntheta), , drop = FALSE]
  # a mu theta also used elsewhere is a sensitivity theta, its eta a free eta
  .thetaForEta <- .map$thetaForEta
  .thetaForEta[.thetaForEta %in% .muRefSharedMu(ui)] <- NA_character_
  .muRefThetaIdx <- match(.thetaForEta, .thRows$name) # 1-based ntheta, NA if free eta
  .sens <- .impmapEstTheta(ui) # $struct, $sigma, $all (1-based ntheta)
  list(
    etaNames = .map$etaNames,
    muRefThetaIdx = .muRefThetaIdx,
    struct = .sens$struct,
    sigma = .sens$sigma,
    thetaSensIdx = .sens$all
  )
}

#' Prepare variational inputs from a ui + data.
#' @param ui rxode2 ui object
#' @param data estimation data (ID/TIME/DV/EVID/... columns)
#' @return list of prepared variational inputs (see field comments below)
#' @noRd
.adviDataPrep <- function(ui, data) {
  .map <- .foceiEtaThetaMap(ui)
  .etaNames <- .map$etaNames
  .neta <- length(.etaNames)
  if (.neta == 0L) {
    stop("variational inference requires at least one random effect", call. = FALSE)
  }
  .idf <- ui$iniDf

  ## full theta vector (THETA_i_ in ntheta order), from ini estimates
  .thRows <- .idf[!is.na(.idf$ntheta), , drop = FALSE]
  .thRows <- .thRows[order(.thRows$ntheta), , drop = FALSE]
  .th <- setNames(as.numeric(.thRows$est), paste0("THETA_", seq_len(nrow(.thRows)), "_"))

  ## population parameter classification for the gradient path
  .cls <- .adviClassifyPars(ui)

  ## omega init (diagonal) + which variances are FIXED
  .omega <- vapply(
    .etaNames,
    function(nm) {
      .r <- .idf[!is.na(.idf$neta1) & .idf$neta1 == .idf$neta2 & .idf$name == nm, , drop = FALSE]
      as.numeric(.r$est[1])
    },
    numeric(1)
  )
  .omegaFix <- vapply(
    .etaNames,
    function(nm) {
      .r <- .idf[!is.na(.idf$neta1) & .idf$neta1 == .idf$neta2 & .idf$name == nm, , drop = FALSE]
      isTRUE(as.logical(.r$fix[1]))
    },
    logical(1)
  )
  ## full ini omega block (declared off-diagonals included) + per-entry fix
  .omBlock <- .omegaBlockFromIniDf(.idf, .etaNames)

  ## constraining-transform Jacobian map (full Bayes only; see adviJacLogDet).
  ## The bounded-transform hook has already rewritten each bounded theta to an
  ## unconstrained `rxBoundedTr.<name>`, so match on that internal name.
  ##   1 = exp   (one-sided bound)   2 = logit (two-sided)
  .jacType <- integer(nrow(.thRows))
  .jacRange <- numeric(nrow(.thRows))
  .bt <- tryCatch(ui$boundedTransforms, error = function(e) NULL)
  for (.t in .bt) {
    .i <- match(.t$internalName, .thRows$name)
    if (is.na(.i)) {
      next
    }
    if (identical(.t$type, "logit")) {
      .jacType[.i] <- 2L
      .jacRange[.i] <- .t$upper - .t$lower
    } else {
      .jacType[.i] <- 1L # lower_exp / upper_exp: log|J| = u
    }
  }

  ## which thetas are FIXED (held at ini, never gradient-updated)
  .thetaFix <- as.logical(.thRows$fix)
  .thetaFix[is.na(.thetaFix)] <- FALSE

  ## residual error params (in theta order): value, theta index, type
  .errRow <- .idf[!is.na(.idf$err) & !is.na(.idf$ntheta), , drop = FALSE]
  .errRow <- .errRow[order(.errRow$ntheta), , drop = FALSE]
  .a <- if (nrow(.errRow) > 0) setNames(as.numeric(.errRow$est), .errRow$name) else numeric(0)
  .errThetaIdx <- as.integer(.errRow$ntheta)
  .errType <- as.character(.errRow$err)

  ## upper-case the names; data without an EVID column gets the EVID FOCEi gives it
  d <- as.data.frame(data)
  names(d) <- toupper(names(d))
  d <- .nmWithEvid(d)
  # the FOCEi inner problem drops these subjects too, so the two agree
  d <- .nmDropNoObsSubjects(d)
  .ids <- unique(d$ID)
  N <- length(.ids)

  list(
    N = N,
    neta = .neta,
    zDim = .neta,
    etaNames = .etaNames,
    ids = .ids,
    nObs = sum(.nmObsRows(d)),
    th = .th,
    theta = as.numeric(.th),
    ntheta = length(.th),
    thetaFix = .thetaFix,
    thetaRealNames = .thRows$name, # actual parameter names in ntheta order
    thetaLower = as.numeric(.thRows$lower),
    thetaUpper = as.numeric(.thRows$upper),
    muRefThetaIdx = .cls$muRefThetaIdx,
    isFree = is.na(.cls$muRefThetaIdx),
    structIdx = .cls$struct,
    sigmaIdx = .cls$sigma,
    thetaSensIdx = .cls$thetaSensIdx,
    omega = .omega,
    omegaFix = .omegaFix,
    omegaMat = .omBlock$mat,
    omegaFixMat = .omBlock$fixMat,
    jacType = .jacType,
    jacRange = .jacRange,
    errThetaIdx = .errThetaIdx,
    errType = .errType,
    a = .a
  )
}
