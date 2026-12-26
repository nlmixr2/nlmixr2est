#' Mu-reference sharing information for saem
#'
#' `ui$muRefUse` (rxode2 #2599) when rxode2 provides it; otherwise the
#' `nEtaOnTheta` and `coefFixed` columns saem reads are derived here.
#'
#' @param ui rxode2 ui
#' @return list with `pairs` (`muRefDataFrame` plus `nEtaOnTheta`) and `cov`
#'   (`muRefCovariateDataFrame` plus `coefFixed`)
#' @noRd
.saemMuRefUse <- function(ui) {
  .use <- tryCatch(ui$muRefUse, error = function(e) NULL)
  if (is.list(.use) && !is.null(.use$pairs$nEtaOnTheta) && !is.null(.use$cov$coefFixed)) {
    return(.use)
  }
  .saemMuRefUseLocal(ui)
}

#' The `nEtaOnTheta` and `coefFixed` columns of `ui$muRefUse`, derived locally
#'
#' @param ui rxode2 ui
#' @return list like `.saemMuRefUse()`
#' @noRd
.saemMuRefUseLocal <- function(ui) {
  .pairs <- ui$muRefDataFrame
  .pairs$nEtaOnTheta <- vapply(.pairs$theta, function(th) sum(.pairs$theta == th), integer(1), USE.NAMES = FALSE)
  .cov <- ui$muRefCovariateDataFrame
  .iniDf <- ui$iniDf
  .cov$coefFixed <- as.logical(.iniDf$fix[match(.cov$covariateParameter, .iniDf$name)])
  list(pairs = .pairs, cov = .cov)
}

#' @export
rxUiGet.saemMuRefCovariateDataFrame <- function(x, ..., all = FALSE) {
  .ui <- x[[1]]
  if (!rxode2::rxGetControl(x[[1]], "muRefCov", getOption("nlmixr2.saemMuRefCov", TRUE))) {
    return(data.frame(theta = character(0), covariate = character(0), covariateParameter = character(0)))
  }
  if (exists("muRefFinal", .ui)) {
    .cov <- .ui$muRefFinal
  } else {
    .cov <- .ui$muRefCovariateDataFrame
  }
  .use <- .saemMuRefUse(.ui)$cov
  .fixed <- .use$coefFixed[match(.cov$covariateParameter, .use$covariateParameter)]
  .fixed <- !is.na(.fixed) & .fixed
  if (any(.fixed)) {
    .cov <- .cov[!.fixed, ]
  }
  .muRef <- .saemMuRef(.ui, all = all)
  .cov <- .cov[!(.cov$covariateParameter %in% .muRef$covDrop), , drop = FALSE]
  if (length(.cov$theta) > 0L && .saemRefinesPhi0(.ui)) {
    # refinePhi0Lik() back-solves a phi0 column's covariate coefficients to 0,
    # so keep such a covariate in the model as a phi0 of its own
    .cov <- .cov[.cov$theta %in% .muRef$mu$theta, , drop = FALSE]
  }
  .cov
}
attr(rxUiGet.saemMuRefCovariateDataFrame, "rstudio") <- NA

#' Does saem refine its phi0 (eta-less) thetas by direct optimization?
#'
#' Mirrors the C++ gate (general likelihood, or `nonMuThetaRegress` without a
#' mixture); another estimator's control (e.g. nlme's) never counts.
#'
#' @param ui rxode2 ui
#' @return logical(1)
#' @noRd
.saemRefinesPhi0 <- function(ui) {
  if (.saemGeneralLik(ui)) {
    return(TRUE)
  }
  .saemOwnsUi(ui) &&
    identical(rxode2::rxGetControl(ui, "nonMuTheta", "regress"), "regress") &&
    length(ui$mixProbs) == 0L
}


#' @export
rxUiGet.saemInParsAndMuRefCovariates <- function(x, ...) {
  .ui <- x[[1]]
  # mu ref final removes time varying covariates
  .muRefFinal <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  .cov <- .ui$covariates
  .muCov <- unique(.muRefFinal$covariate)
  # a covariate whose coefficient stayed in the model is still a solve input
  .all <- .ui$muRefCovariateDataFrame
  .inModel <- .all$covariate[!(.all$covariateParameter %in% .muRefFinal$covariateParameter)]
  .cov <- .cov[!(.cov %in% .muCov) | .cov %in% .inModel]
  if (length(.ui$predDf$cond) > 1) {
    .cov <- unique(c("CMT", .cov))
  }
  # A general-likelihood endpoint's own saem_mod formula references DV
  # directly (rx_pred_=llikNorm(DV, ...) or a literal ll() expression), the
  # same way predNoLhs/innerHess2 do -- but DV is never part of .ui$covariates
  # (rxode2's etTran.cpp deliberately excludes any "dv"-named column from
  # covariate detection, see CLAUDE.md), so it would otherwise never appear
  # here. .configsaem's own DV-append step (R/saem_fit.R) only re-appends DV
  # to the solve data when inPars already lists it -- omitting it here means
  # DV silently never reaches saem_mod's par_ptr for a general-lik fit.
  if (.saemGeneralLik(.ui)) {
    .cov <- unique(c(.cov, "DV"))
  }
  list(inPars = .cov, covars = .muCov)
}
#attr(rxUiGet.saemInParsAndMuRefCovariates, "desc") <- "Get inPars and covars for saem"

#' @export
rxUiGet.saemInPars <- function(x, ...) {
  .ret <- rxUiGet.saemInParsAndMuRefCovariates(x, ...)
  .ret$inPars
}
#attr(rxUiGet.saemInPars, "desc") <- "get inPars"
attr(rxUiGet.saemInPars, "rstudio") <- "char"

#' @export
rxUiGet.saemCovars <- function(x, ...) {
  .ret <- rxUiGet.saemInParsAndMuRefCovariates(x, ...)
  .ret$covars
}
#attr(rxUiGet.saemInPars, "desc") <- "get saemn mu-referenced non-time varying covariates"
attr(rxUiGet.saemCovars, "rstudio") <- "char"

#' Load and lock the general-likelihood phi1 peers that `setupRx` pools
#'
#' `odeSwapRegister()` does not load a peer, and every estimation starts with
#' `rxUnloadAll()`, so a post-fit `dopred()` would otherwise call into an
#' unloaded peer (#1938).
#'
#' @param opt saem `opt` list
#' @param locked environment recording each lock as it is taken, for
#'   `.saemPhi1PeersUnlock()`, so an error or interrupt part way still unlocks
#' @return nothing, called for side effects
#' @noRd
.saemPhi1PeersLoad <- function(opt, locked) {
  if (!is.list(opt)) {
    return(invisible())
  }
  .peers <- list(opt[["saemPhi1Hess2"]], opt[["saemPhi1Pred"]])
  .peers <- .peers[!vapply(.peers, is.null, logical(1))]
  for (.m in .peers) {
    rxode2::rxLoad(.m)
  }
  for (.m in .peers) {
    rxode2::rxLock(.m)
    locked$peers <- c(locked$peers, list(.m))
  }
  invisible()
}

#' Unlock the peers locked by `.saemPhi1PeersLoad()`
#'
#' @param locked environment passed to `.saemPhi1PeersLoad()`
#' @return nothing, called for side effects
#' @noRd
.saemPhi1PeersUnlock <- function(locked) {
  for (.m in locked$peers) {
    rxode2::rxUnlock(.m)
  }
  locked$peers <- NULL
  invisible()
}

#' @export
rxUiGet.saemFunctionModPredQuote <- function(x, ...) {
  .mod <- .nlmixr2estRxode2(rxUiGet.saemModel(x, ...), "rxSaem", ui = x[[1]])
  .fnPred <- bquote(function(a, b, c) {
    # the solved model is opt$.rx: the newton variant when the fit used one
    .m <- if (is.null(c$.rx)) .(.mod) else c$.rx
    rxode2::rxLoad(.m)
    rxode2::rxLock(.m)
    .locked <- new.env(parent = emptyenv())
    rxode2::rxAllowUnload(FALSE)
    # the phi1 pool's peers were unloaded after the fit; their registered C
    # entry points are then stale, and the pool setup calls them
    for (.p in list(c$saemPhi1Hess2, c$saemPhi1Pred)) {
      if (!is.null(.p)) rxode2::rxLoad(.p)
    }
    on.exit({
      .saemPhi1PeersUnlock(.locked)
      rxode2::rxUnlock(.m)
      rxode2::rxAllowUnload(TRUE)
      rxode2::rxSolveFree()
    })
    .saemPhi1PeersLoad(c, .locked)
    .Call(`_nlmixr2est_saem_do_pred`, a, b, c)
  })
  list(.mod, .fnPred)
}


#' @export
rxUiGet.saemFunction <- function(x, ...) {
  # This function depends on the number of time varying covariates in the data
  .ui <- x[[1]]
  .mod <- rxUiGet.saemFunctionModPredQuote(x, ...)
  .fnPred <- .mod[[2]]
  .mod <- .mod[[1]]
  .penIni <- .likPenaltyThetaIni(.ui)
  .penEst <- .ui$saemParamsToEstimate
  .penEst <- ifelse(.penEst %in% names(.penIni$map), .penIni$map[.penEst], .penEst)
  .fn <- bquote(function(a, b, c) {
    # the solved model is opt$.rx: the newton variant when the fit uses one
    .m <- if (missing(b) && !is.null(a$opt$.rx)) a$opt$.rx else .(.mod)
    rxode2::rxLoad(.m)
    rxode2::rxLock(.m)
    .isFit <- missing(b) && missing(c)
    on.exit({
      rxode2::rxUnlock(.m)
      rxode2::rxAllowUnload(TRUE)
      if (.isFit) {
        .odeSwapDadtSnapshot()
      }
      rxode2::rxSolveFree()
    })
    if (.isFit) {
      a <- .saemLikPenaltyCfg(
        a,
        .(unname(.penEst)),
        .(.penIni$name),
        .(.penIni$est),
        .(.ui$saemOmegaTrans),
        .(.saemLikPenaltyOmegaMap(.ui)),
        .(as.character(.ui$saemResNames))
      )
      .locked <- new.env(parent = emptyenv())
      on.exit(.saemPhi1PeersUnlock(.locked), add = TRUE)
      .saemPhi1PeersLoad(a$opt, .locked)
      .ret <- .Call(`_nlmixr2est_saem_fit`, a, PACKAGE = "nlmixr2est")
      attr(.ret, "dopred") <- .(.fnPred)
      return(.ret)
    } else {
      .curFn <- .(.fnPred)
      return(.curFn(a, b, c))
    }
  })
  .inPars <- rxUiGet.saemInPars(x, ...)
  .param <- rxode2::rxParam(.mod)
  .estParam <- rxUiGet.saemParamsToEstimate(x, ...)
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  if (length(.cov$covariateParameter) > 0) {
    .param <- .param[!(.param %in% .cov$covariateParameter)]
    .estParam <- .estParam[!(.estParam %in% .cov$covariateParameter)]
  }
  .parmUpdate <- vapply(
    .param,
    function(x) {
      if (x %in% .estParam) {
        return(1L)
      } else {
        return(0L)
      }
    },
    integer(1),
    USE.NAMES = FALSE
  )
  .nendpnt <- length(.ui$predDf$cond)
  .fn <- eval(.fn)
  attr(.fn, "form") <- "ode" ## Not sure this is necessary any more
  attr(.fn, "neq") <- length(rxode2::rxState(.mod))
  attr(.fn, "nlhs") <- length(rxode2::rxLhs(.mod))
  attr(.fn, "nrhs") <- sum(.parmUpdate)
  attr(.fn, "paramUpdate") <- .parmUpdate
  attr(.fn, "rx") <- .mod
  attr(.fn, "inPars") <- .inPars
  attr(.fn, "nendpnt") <- .nendpnt
  .fn
}
attr(rxUiGet.saemFunction, "rstudio") <- function() {}

#' @export
rxUiGet.saemFixed <- function(x, ..., all = FALSE) {
  .ui <- x[[1]]
  .df <- .ui$iniDf
  .dft <- .df[!is.na(.df$ntheta), ]
  .dft <- .dft[.saemIsEstimableThetaRow(.ui, .dft), ]
  if (length(.ui$mixProbs) > 0) {
    .dft <- .dft[!(.dft$name %in% .ui$mixProbs), ]
  }
  .dft <- setNames(.dft$fix, paste(.dft$name))
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ..., all = all)
  if (length(.cov$theta) > 0) {
    .theta <- .dft
    .theta <- .theta[!(names(.theta) %in% .cov$covariateParameter)]
    .allCovs <- unique(.cov$covariate)
    .lc <- length(.allCovs)
    .m <- matrix(rep(NA_character_, .lc * length(.theta)), ncol = .lc)
    dimnames(.m) <- list(names(.theta), .allCovs)
    for (.c in seq_along(.cov$covariateParameter)) {
      .curTheta <- .cov[.c, "theta"]
      .curCov <- .cov[.c, "covariate"]
      .curPar <- .cov[.c, "covariateParameter"]
      .m[.curTheta, .curCov] <- .curPar
    }
    .m <- cbind(matrix(names(.theta), ncol = 1), .m)
    .m <- as.vector(t(.m))
    .dft <- .dft[.m[!is.na(.m)]]
  }
  .extra <- .saemMuRef(.ui, all = all)$nonMuEtas
  .extra <- setNames(rep(TRUE, length(.extra)), .extra)
  c(.dft, .extra)
}
#attr(rxUiGet.saemFixed, "desc") <- "Get the saem fixed parameters"
attr(rxUiGet.saemFixed, "rstudio") <- function() {}

.saemEtaTrans <- function(x, ..., nonMu = FALSE, all = FALSE) {
  .ui <- x[[1]]
  .etas <- .ui$iniDf[!is.na(.ui$iniDf$neta1), ]
  .etas <- .etas$name[.etas$neta1 == .etas$neta2]
  .thetas <- rxUiGet.saemParamsToEstimateCov(x, ..., all = all)
  .muRef <- .saemMuRef(.ui, all = all)
  if (nonMu) {
    .thetas <- .thetas[!(.thetas %in% .muRef$nonMuEtas)]
  }
  .muRefDataFrame <- .muRef$mu
  vapply(
    .etas,
    function(eta) {
      .w <- which(eta == .muRefDataFrame$eta)
      if (length(.w) == 1L) {
        .muTheta <- .muRefDataFrame$theta[.w]
        .w <- which(.muTheta == .thetas)
        if (length(.w) == 1L) return(.w)
      }
      if (nonMu && eta %in% .muRef$nonMuEtas) {
        .w <- which(eta == .etas)
        if (length(.w) == 1L) return(-.w)
      }
      .w <- which(eta == .thetas)
      if (length(.w) == 1L) {
        return(.w)
      }
      return(NA_integer_)
    },
    integer(1),
    USE.NAMES = FALSE
  )
}

#' @export
rxUiGet.saemEtaTrans <- function(x, ...) {
  .saemEtaTrans(x, ...)
}
attr(rxUiGet.saemEtaTrans, "rstudio") <- c(1L, 3L)

#' @export
rxUiGet.saemEtaTransPred <- function(x, ...) {
  .saemEtaTrans(x, ..., nonMu = TRUE, all = TRUE)
}
#attr(rxUiGet.saemEtaTrans, "desc") <- "Get the saem eta to theta translation"
attr(rxUiGet.saemEtaTransPred, "rstudio") <- c(1L, 3L)

#' @export
rxUiGet.saemOmegaTrans <- function(x, ...) {
  .etaTrans <- rxUiGet.saemEtaTrans(x, ...)
  .o <- order(.etaTrans)
  .etaTrans2 <- .etaTrans
  .c <- 1
  for (i in .o) {
    # An eta with no phi parameter (NA) owns no Gamma2_phi1 column, so it gets
    # no slot either.  Handing it a dense rank is what used to index past the
    # matrix in .getSaemOmega() (#1047).
    if (is.na(.etaTrans[i])) {
      next
    }
    .etaTrans2[i] <- .c
    .c <- .c + 1
  }
  .etaTrans2
}
#attr(rxUiGet.saemOmegaTrans, "desc") <- "Get the saem omega to UI omega translation"
attr(rxUiGet.saemOmegaTrans, "rstudio") <- c(1L, 3L)

#' @export
rxUiGet.saemOmegaShareSubpop <- function(x, ...) {
  .etaNames <- rxUiGet.saemEtaNames(x, ...)
  .own <- .mixEtaOwner(x[[1]])
  .ret <- unname(.own[.etaNames])
  .ret[is.na(.ret)] <- 0L
  as.integer(.ret)
}

#' @export
rxUiGet.saemModelOmega <- function(x, ...) {
  .ui <- x[[1]]
  .thetas <- rxUiGet.saemParamsToEstimateCov(x, ...)
  .etaTrans <- rxUiGet.saemEtaTrans(x, ...)
  .dm <- length(.thetas)
  .mat <- matrix(rep(0, .dm * .dm), .dm)
  .iniDf <- .ui$iniDf
  .etd <- .iniDf[which(!is.na(.iniDf$neta1)), ]
  for (i in seq_along(.etd$neta1)) {
    .mat[.etaTrans[.etd$neta1[i]], .etaTrans[.etd$neta2[i]]] <-
      .mat[.etaTrans[.etd$neta2[i]], .etaTrans[.etd$neta1[i]]] <- 1
  }
  .mat
}
#attr(rxUiGet.saemModelOmega, "desc") <- "Get the saem model omega"
attr(rxUiGet.saemModelOmega, "rstudio") <- lotri::lotri(a + b ~ c(1, 0.1, 1))

#' @export
rxUiGet.saemModelOmegaFixed <- function(x, ...) {
  .ui <- x[[1]]
  .thetas <- rxUiGet.saemParamsToEstimateCov(x, ...)
  .etaTrans <- rxUiGet.saemEtaTrans(x, ...)
  .dm <- length(.thetas)
  .mat <- matrix(rep(0, .dm * .dm), .dm)
  .iniDf <- .ui$iniDf
  .etd <- .iniDf[which(!is.na(.iniDf$neta1)), ]
  for (i in seq_along(.etd$neta1)) {
    .mat[.etaTrans[.etd$neta1[i]], .etaTrans[.etd$neta2[i]]] <-
      .mat[.etaTrans[.etd$neta2[i]], .etaTrans[.etd$neta1[i]]] <- as.integer(.etd$fix[i])
  }
  .mat
}
#attr(rxUiGet.saemModelOmegaFixed, "desc") <- "Get the indicator for saem model omega fixed components"
attr(rxUiGet.saemModelOmegaFixed, "rstudio") <- lotri::lotri(a + b ~ c(1, 0.1, 1))

#' @export
rxUiGet.saemModelOmegaFixedValues <- function(x, ...) {
  .ui <- x[[1]]
  .thetas <- rxUiGet.saemParamsToEstimateCov(x, ...)
  .etaTrans <- rxUiGet.saemEtaTrans(x, ...)
  .dm <- length(.thetas)
  .mat <- matrix(rep(0, .dm * .dm), .dm)
  .iniDf <- .ui$iniDf
  .etd <- .iniDf[which(!is.na(.iniDf$neta1)), ]
  for (i in seq_along(.etd$neta1)) {
    .mat[.etaTrans[.etd$neta1[i]], .etaTrans[.etd$neta2[i]]] <-
      .mat[.etaTrans[.etd$neta2[i]], .etaTrans[.etd$neta1[i]]] <- .etd$est[i]
  }
  .mat
}
#attr(rxUiGet.saemModelOmegaFixedValues, "desc") <- "Get the omega values may be fixed"
attr(rxUiGet.saemModelOmegaFixedValues, "rstudio") <- lotri::lotri(a + b ~ c(1, 0.1, 1))

#' @export
rxUiGet.saemLow <- function(x, ...) {
  .ui <- x[[1]]
  .ui$predDf$trLow
}
#attr(rxUiGet.saemLow, "desc") <- "Get the saem error transformation lower boundary"
attr(rxUiGet.saemLow, "rstudio") <- -Inf

#' @export
rxUiGet.saemHi <- function(x, ...) {
  .ui <- x[[1]]
  .ui$predDf$trHi
}
#attr(rxUiGet.saemHi, "desc") <- "Get the saem error transformation higher boundary"
attr(rxUiGet.saemHi, "rstudio") <- Inf

#' @export
rxUiGet.saemPropT <- function(x, ...) {
  .ui <- x[[1]]
  as.integer((.ui$predDf$errTypeF == "transformed") * 1L)
}
#attr(rxUiGet.saemPropT, "desc") <- "Get the saem transformation type for the function"
attr(rxUiGet.saemPropT, "rstudio") <- 1L

#' @export
rxUiGet.saemYj <- function(x, ...) {
  .ui <- x[[1]]
  as.integer(.ui$predDf$transform) - 1
}
#attr(rxUiGet.saemYj, "desc") <- "Get the saem transformation type"
attr(rxUiGet.saemYj, "rstudio") <- 1L

#' @export
rxUiGet.saemResMod <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  # A "norm" condition mixed with a genuine general-likelihood condition is
  # promoted to "dnorm" at model-generation time (.createSaemLineObject,
  # R/saemRxUiGetModel.R) and compiled with rx_r_ ~ 0 like every other
  # general-likelihood endpoint -- so once the WHOLE fit is general-lik
  # (.saemGeneralLik(.ui)), every condition has no residual error parameter,
  # not just the ones whose own raw distribution already said so.
  .genLik <- .saemGeneralLik(.ui)
  vapply(
    seq_along(.predDf$errType),
    function(i) {
      # general log-likelihood endpoint (ll() ~ expr, or any non-normal
      # distribution() family): no residual error parameter -- the inner
      # supplies the likelihood (distribution=4 path)
      if (.genLik || .predDf$distribution[i] != "norm") {
        return(0L)
      }
      .errType <- as.integer(.predDf$errType[i])
      .hasLambda <- .predDf$transform[i] %in%
        c("boxCox", "yeoJohnson", "logit + yeoJohnson", "probit + yeoJohnson", "logit + boxCox", "probit + boxCox")
      if (.hasLambda) {
        return(.errType + 5L)
      } else {
        return(.errType)
      }
    },
    integer(1),
    USE.NAMES = FALSE
  )
}
#attr(rxUiGet.saemResMod, "desc") <- "saem res.mod component"
attr(rxUiGet.saemResMod, "rstudio") <- c(1L, 2L)

#' @export
rxUiGet.saemArActive <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  .iniDf <- .ui$iniDf
  # Some rxode2 versions omit the predDf `ar` column entirely, expressing AR
  # only through iniDf (err == "ar"); index it only when it is actually present
  # for this condition, otherwise fall back to iniDf.
  .ar <- .predDf$ar
  vapply(
    seq_along(.predDf$cond),
    function(i) {
      if (length(.ar) >= i && !is.na(.ar[i])) {
        return(1L)
      }
      if (isTRUE(any(.iniDf$err == "ar" & .iniDf$condition == .predDf$cond[i]))) {
        return(1L)
      }
      0L
    },
    integer(1),
    USE.NAMES = FALSE
  )
}
attr(rxUiGet.saemArActive, "rstudio") <- 0L

#' @export
rxUiGet.saemArCor <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  .iniDf <- .ui$iniDf
  .ar <- .predDf$ar
  vapply(
    seq_along(.predDf$cond),
    function(i) {
      if (length(.ar) >= i && !is.na(.ar[i])) {
        .v <- suppressWarnings(as.numeric(.ar[i]))
        if (!is.na(.v)) return(.v)
      }
      .w <- which(.iniDf$err == "ar" & .iniDf$condition == .predDf$cond[i])
      if (length(.w) == 1L) {
        return(.iniDf$est[.w])
      }
      0.0
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}
attr(rxUiGet.saemArCor, "rstudio") <- 0.0

#' @export
rxUiGet.saemModNumEst <- function(x, ...) {
  .resMod <- rxUiGet.saemResMod(x, ...)
  vapply(
    .resMod,
    function(i) {
      if (i == 0L) {
        return(0L)
      } # general log-likelihood endpoint: no residual params
      switch(
        i,
        1L, # add = 1
        1L, # prop = 2
        2L, # pow = 3
        2L, # add + prop = 4
        3L, # add + pow = 5
        2L, # add + lambda = 6
        2L, # prop + lambda = 7
        3L, # pow + lambda = 8
        3L, # add + prop + lambda = 9
        4L # add + pow + lambda = 10
      )
    },
    integer(1),
    USE.NAMES = TRUE
  )
}
#attr(rxUiGet.saemModNumEst, "desc") <- "saem number of parameters that can be estimated for each component"
attr(rxUiGet.saemModNumEst, "rstudio") <- c(1L, 2L)

#' @export
rxUiGet.saemModResOffset <- function(x, ...) {
  # res_offset
  cumsum(c(0, rxUiGet.saemModNumEst(x, ...)))
}
#attr(rxUiGet.saemModResOffset, "desc") <- "saem residual parameters offset"
attr(rxUiGet.saemModResOffset, "rstudio") <- c(1, 2)

#' @export
rxUiGet.saemModResTotalResiduals <- function(x, ...) {
  # res_offset
  sum(rxUiGet.saemModNumEst(x, ...))
}
#attr(rxUiGet.saemModResTotalResiduals, "desc") <- "saem total number of residuals"
attr(rxUiGet.saemModResTotalResiduals, "rstudio") <- c(1, 2)

#' Get the ares name based on the condition
#'
#' @param iniDf Ini data frame
#' @param cond Condition of the parameter
#' @param types The types of errors that support this distribution
#' @return Name of the ares for saem
#' @author Matthew L. Fidler
#' @noRd
.saemGetIniDfResNameFromType <- function(iniDf, cond, types, column = "name") {
  .ini <- iniDf[iniDf$condition == cond, ]
  .ini[.ini$err %in% types, column]
}

.saemGetIniDfAResName <- function(iniDf, cond, column = "name") {
  .saemGetIniDfResNameFromType(iniDf, cond, c("add", "lnorm", "probitNorm", "logitNorm"), column = column)
}

.saemGetIniDfBResName <- function(iniDf, cond, column = "name") {
  .saemGetIniDfResNameFromType(iniDf, cond, c("prop", "propT", "propF", "pow", "powT", "powF"), column = column)
}

.saemGetIniDfCResName <- function(iniDf, cond, column = "name") {
  .saemGetIniDfResNameFromType(iniDf, cond, c("pow2", "powF2", "powT2"), column = column)
}

.saemGetIniDfLResName <- function(iniDf, cond, column = "name") {
  .saemGetIniDfResNameFromType(iniDf, cond, c("boxCox", "yeoJohnson"), column = column)
}
#' Message for an endpoint whose residual errors are not ini() parameters
#'
#' rxode2 stores a non-theta error argument by name in the `predDf` argument
#' columns (`NA` for a theta).
#'
#' @param predDf rxode2 `predDf`
#' @param i row of the endpoint
#' @return error message naming the endpoint and the offending argument(s)
#' @noRd
.saemResItemMsg <- function(predDf, i) {
  .cond <- predDf$cond[i]
  .cols <- intersect(c("a", "b", "c", "d", "e", "lambda"), names(predDf))
  .args <- unique(stats::na.omit(unlist(predDf[i, .cols, drop = TRUE])))
  if (length(.args) == 0L) {
    return(sprintf("endpoint '%s': cannot locate residual error parameter(s) in ini()", .cond))
  }
  sprintf(
    "endpoint '%s': error argument(s) %s not in ini(); use a theta name",
    .cond,
    paste0("'", .args, "'", collapse = ", ")
  )
}

#'  Get saem residual item
#' @param ui rxode2 UI
#' @param column column name
#' @return Residual names
#' @author Matthew L. Fidler
#' @noRd
.saemGetResItem <- function(ui, column = "name") {
  .predDf <- ui$predDf
  .iniDf <- ui$iniDf
  .numEst <- ui$saemModNumEst
  .resMod <- ui$saemResMod
  do.call(
    "c",
    lapply(seq_along(.numEst), function(i) {
      .num <- .numEst[i]
      .cond <- .predDf$cond[i]
      .ret <- switch(
        .resMod[i],
        .saemGetIniDfAResName(.iniDf, .cond, column), # add = 1
        .saemGetIniDfBResName(.iniDf, .cond, column), # prop = 2
        c(.saemGetIniDfBResName(.iniDf, .cond, column), .saemGetIniDfCResName(.iniDf, .cond, column)), # pow = 3

        c(.saemGetIniDfAResName(.iniDf, .cond, column), .saemGetIniDfBResName(.iniDf, .cond, column)), # add + prop = 4

        c(
          .saemGetIniDfAResName(.iniDf, .cond, column),
          .saemGetIniDfBResName(.iniDf, .cond, column),
          .saemGetIniDfCResName(.iniDf, .cond, column)
        ), # add + pow = 5

        # add + lambda = 6
        c(.saemGetIniDfAResName(.iniDf, .cond, column), .saemGetIniDfLResName(.iniDf, .cond, column)),

        # prop + lambda = 7
        c(.saemGetIniDfBResName(.iniDf, .cond, column), .saemGetIniDfLResName(.iniDf, .cond, column)),

        c(
          .saemGetIniDfBResName(.iniDf, .cond, column),
          .saemGetIniDfCResName(.iniDf, .cond, column),
          .saemGetIniDfLResName(.iniDf, .cond, column)
        ), # pow + lambda = 8

        c(
          .saemGetIniDfAResName(.iniDf, .cond, column),
          .saemGetIniDfBResName(.iniDf, .cond, column),
          .saemGetIniDfLResName(.iniDf, .cond, column)
        ), # add + prop + lambda = 9

        c(
          .saemGetIniDfAResName(.iniDf, .cond, column),
          .saemGetIniDfBResName(.iniDf, .cond, column),
          .saemGetIniDfCResName(.iniDf, .cond, column),
          .saemGetIniDfLResName(.iniDf, .cond, column)
        ) # add + pow + lambda = 10
      )
      if (.num != length(.ret)) {
        stop(.saemResItemMsg(.predDf, i), call. = FALSE)
      }
      .ret
    })
  )
}

#' @export
rxUiGet.saemResNames <- function(x, ...) {
  .ui <- x[[1]]
  .saemGetResItem(.ui, column = "name")
}
#attr(rxUiGet.saemResNames, "desc") <- "Get error names for SAEM"
attr(rxUiGet.saemResNames, "rstudio") <- "add.err"

#' @export
rxUiGet.saemResFixed <- function(x, ...) {
  .ui <- x[[1]]
  as.integer(.saemGetResItem(.ui, column = "fix"))
}
#attr(rxUiGet.saemResFixed, "desc") <- "Integer vector of residual fixed components"
attr(rxUiGet.saemResFixed, "rstudio") <- c(1L, 2L)

#' @export
rxUiGet.saemParHistResNames <- function(x, ...) {
  .fix <- (rxUiGet.saemResFixed(x, ...) == 0L)
  rxUiGet.saemResNames(x, ...)[.fix]
}
#attr(rxUiGet.saemParHistResNames, "desc") <-"Get the SAEM parameter history residual names"
attr(rxUiGet.saemParHistResNames, "rstudio") <- "add.sd"

#' @export
rxUiGet.saemResValue <- function(x, ...) {
  .ui <- x[[1]]
  .saemGetResItem(.ui, column = "est")
}
attr(rxUiGet.saemResValue, "rstudio") <- 0.7

#' @export
rxUiGet.saemEtaNames <- function(x, ...) {
  .ui <- x[[1]]
  .etaNames <- .ui$iniDf[!is.na(.ui$iniDf$neta1), ]
  .etaNames <- .etaNames[.etaNames$neta1 == .etaNames$neta2, "name"]
  ## .etaTrans <- rxUiGet.saemOmegaTrans(x, ...)
  .etaTrans <- rxUiGet.saemEtaTrans(x, ...)
  .names <- rxUiGet.saemParamsToEstimateCov(x, ...)
  .names <- rep("", length(.names))
  for (.i in seq_along(.etaTrans)) {
    .names[.etaTrans[.i]] <- .etaNames[.i]
  }
  .names <- .names[.names != ""]
  .names
}
#attr(rxUiGet.saemParHistEtaNames, "desc") <- "Get ETA names for SAEM based on theta order"
attr(rxUiGet.saemEtaNames, "rstudio") <- "eta.names"

#' @export
rxUiGet.saemParHistOmegaKeep <- function(x, ...) {
  .ui <- x[[1]]
  .etaNames <- .ui$iniDf[!is.na(.ui$iniDf$neta1), ]
  .etaNames <- .etaNames[.etaNames$neta1 == .etaNames$neta2, ]
  .names <- rxUiGet.saemEtaNames(x, ...)
  vapply(
    .names,
    function(etaName) {
      .w <- which(.etaNames$name == etaName)
      if (length(.w) == 1) {
        return(1L - as.integer(.etaNames$fix[.w]))
      } else {
        stop("cannot figure out saemParHistOmegaKeep", call. = FALSE)
      }
    },
    integer(1)
  )
}
#attr(rxUiGet.saemOmegaKeep, "desc") <- "Get the etas that are kept for SAEM based on theta order"
attr(rxUiGet.saemParHistOmegaKeep, "rstudio") <- c("eta.ka" = 1)

#' @export
rxUiGet.saemParHistEtaNames <- function(x, ...) {
  .names <- rxUiGet.saemParHistOmegaKeep(x, ...)
  .names <- .names[.names == 1L]
  if (length(.names) == 0) {
    return(NULL)
  }
  paste0("V(", names(.names), ")")
}
#attr(rxUiGet.saemParHistEtaNames, "desc") <- "Get the parameter history eta names"
attr(rxUiGet.saemParHistEtaNames, "rstudio") <- "V(ka)"

#' Off-diagonal Omega covariances recorded in the SAEM iteration history
#'
#' Returns the estimated (non-fixed) off-diagonal Omega elements, mapped to the eta
#' order used by `Gamma2_phi1` (0-indexed row/col pairs for the C++ layer), and their
#' `cov.<eta>.<eta>` names (matching the covariance-matrix naming).
#' @return list(pairs = integer matrix (row, col), names = character)
#' @noRd
#' @export
rxUiGet.saemParHistOmegaOffInfo <- function(x, ...) {
  .ui <- x[[1]]
  .idf <- .ui$iniDf
  .etaN <- rxUiGet.saemEtaNames(x, ...) # phi1 / Gamma2_phi1 order
  .diag <- .idf[!is.na(.idf$neta1) & .idf$neta1 == .idf$neta2, , drop = FALSE]
  .num2name <- stats::setNames(.diag$name, .diag$neta1)
  .off <- .idf[!is.na(.idf$neta1) & .idf$neta1 != .idf$neta2 & !.idf$fix, , drop = FALSE]
  if (nrow(.off) == 0L) {
    return(list(pairs = matrix(integer(0), ncol = 2L), names = character(0)))
  }
  .pi <- match(.num2name[as.character(.off$neta1)], .etaN)
  .pj <- match(.num2name[as.character(.off$neta2)], .etaN)
  .hi <- pmax(.pi, .pj)
  .lo <- pmin(.pi, .pj)
  .ord <- order(.hi, .lo)
  .hi <- .hi[.ord]
  .lo <- .lo[.ord]
  list(pairs = cbind(.hi - 1L, .lo - 1L), names = paste0("cov.", .etaN[.hi], ".", .etaN[.lo]))
}
attr(rxUiGet.saemParHistOmegaOffInfo, "rstudio") <- "off-diagonal omega history"

#' @export
rxUiGet.saemParHistNames <- function(x, ...) {
  #join_cols(join_cols(Plambda, Gamma2_phi1.diag()), vcsig2).t();
  .plambda <- rxUiGet.saemParamsToEstimate(x, ...)
  .plambda <- .plambda[!rxUiGet.saemFixed(x, ...)]
  .ui <- x[[1]]
  c(
    .plambda,
    rxUiGet.saemParHistEtaNames(x, ...),
    rxUiGet.saemParHistOmegaOffInfo(x, ...)$names,
    rxUiGet.saemParHistResNames(x, ...),
    .ui$mixProbs
  )
}
attr(rxUiGet.saemParHistNames, "rstudio") <- c("ka", "add.sd")

#' @export
rxUiGet.saemMixProb <- function(x, ...) {
  .ui <- x[[1]]
  if (length(.ui$mixProbs) > 0) {
    .probs <- .ui$theta[.ui$mixProbs]
    # Defense-in-depth: upstream checks (rxode2::mix(), rxUiGet.thetaIniMix)
    # don't catch an individually out-of-range probability whose sum still
    # looks valid, so re-validate before deriving the implicit last component.
    if (any(.probs < 0) || any(.probs > 1) || sum(.probs) > 1) {
      stop(
        "initial mixture probabilities must each be in [0, 1] and sum to no more than 1 (got: ",
        paste(signif(.probs, 3), collapse = ", "),
        ")",
        call. = FALSE
      )
    }
    # To get the full simplex, we append 1 - sum(probs)
    return(c(.probs, 1.0 - sum(.probs)))
  } else {
    return(numeric(0))
  }
}

#' @export
rxUiGet.saemNMix <- function(x, ...) {
  .ui <- x[[1]]
  if (length(.ui$mixProbs) > 0) {
    return(length(.ui$mixProbs) + 1L)
  } else {
    return(1L)
  }
}

#' @export
rxUiGet.saemAres <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  .ini <- .ui$iniDf
  .ini <- .ini[!is.na(.ini$err), ]
  vapply(
    .predDf$cond,
    function(x) {
      .tmp <- .ini[which(.ini$condition == x), ]
      .w <- which(vapply(
        .tmp$err,
        function(x) {
          x %in%
            c(
              "add",
              "norm",
              "dnorm",
              "dpois",
              "pois",
              "dbinom",
              "binom",
              "dbern",
              "bern",
              "lnorm",
              "dlnorm",
              "logn",
              "dlogn",
              "logitNorm",
              "probitNorm"
            )
        },
        logical(1),
        USE.NAMES = FALSE
      ))
      if (length(.w) == 1) {
        return(.tmp$est[.w])
      } else {
        return(10)
      }
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}
#attr(rxUiGet.saemAres, "desc") <- "ares initial estimates for saem"
attr(rxUiGet.saemAres, "rstudio") <- 0.7

#' @export
rxUiGet.saemBres <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  .ini <- .ui$iniDf
  .ini <- .ini[!is.na(.ini$err), ]
  vapply(
    .predDf$cond,
    function(x) {
      .tmp <- .ini[which(.ini$condition == x), ]
      .w <- which(vapply(
        .tmp$err,
        function(x) (any(x == "prop") || any(x == "propT") || any(x == "propF")),
        logical(1),
        USE.NAMES = FALSE
      ))
      if (length(.w) == 1) {
        return(.tmp$est[.w])
      } else {
        .w <- which(vapply(
          .tmp$err,
          function(x) (any(x == "pow") || any(x == "powT") || any(x == "powF")),
          logical(1),
          USE.NAMES = FALSE
        ))
        if (length(.w) == 1) {
          return(.tmp$est[.w])
        } else {
          return(1)
        }
      }
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}
#attr(rxUiGet.saemBres, "desc") <- "bres initial estimates for saem"
attr(rxUiGet.saemBres, "rstudio") <- 0.7

#' @export
rxUiGet.saemCres <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  .ini <- .ui$iniDf
  .ini <- .ini[!is.na(.ini$err), ]
  vapply(
    .predDf$cond,
    function(x) {
      .tmp <- .ini[which(.ini$condition == x), ]
      .w <- which(vapply(
        .tmp$err,
        function(x) (any(x == "pow2") || any(x == "powT2") || any(x == "powF2")),
        logical(1),
        USE.NAMES = FALSE
      ))
      if (length(.w) == 1) {
        return(.tmp$est[.w])
      } else {
        return(1)
      }
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}
#attr(rxUiGet.saemCres, "desc") <- "cres initial estimates for saem"
attr(rxUiGet.saemCres, "rstudio") <- 0.7

#' @export
rxUiGet.saemLres <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  .ini <- .ui$iniDf
  .ini <- .ini[!is.na(.ini$err), ]
  vapply(
    .predDf$cond,
    function(x) {
      .tmp <- .ini[which(.ini$condition == x), ]
      .boxCox <- which(.tmp$err == "boxCox")
      if (length(.boxCox) == 1L) {
        return(.tmp$est[.boxCox])
      }
      .yeoJohnson <- which(.tmp$err == "yeoJohnson")
      if (length(.yeoJohnson) == 1L) {
        return(.tmp$est[.yeoJohnson])
      }
      return(1.0)
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}
#attr(rxUiGet.saemLres, "desc") <- "lres (lambda) initial estimates for saem"
attr(rxUiGet.saemLres, "rstudio") <- 0.7

#' @export
rxUiGet.saemLogEta <- function(x, ...) {
  .ui <- x[[1]]
  .thetas <- rxUiGet.saemParamsToEstimate(x, ...)
  .ce <- .ui$muRefCurEval
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  .thetas <- .thetas[!(.thetas %in% .cov$covariateParameter)]
  vapply(
    .thetas,
    function(x) {
      .w <- which(.ce$parameter == x)
      if (length(.w) == 1L) {
        return(.ce$curEval[.w] == "exp")
      }
      FALSE
    },
    logical(1)
  )
}
#attr(rxUiGet.saemLogEta, "desc") <- "saem's log.eta for saem"
attr(rxUiGet.saemLogEta, "rstudio") <- c(tka = TRUE)

#' @export
rxUiGet.saemModelList <- function(x, ...) {
  .ui <- x[[1]]
  .mod <- list(saem_mod = .ui$saemFunction)
  .covars <- rxUiGet.saemCovars(x, ...)
  if (length(.covars) > 0) {
    .mod$covars <- .covars
  }
  .mod$res.mod <- rxUiGet.saemResMod(x, ...)
  .mod$arActive <- rxUiGet.saemArActive(x, ...)
  .mod$arCor <- rxUiGet.saemArCor(x, ...)
  .mod$log.eta <- rxUiGet.saemLogEta(x, ...)
  .mod$ares <- rxUiGet.saemAres(x, ...)
  .mod$bres <- rxUiGet.saemBres(x, ...)
  .mod$omega <- rxUiGet.saemModelOmega(x, ...)
  .mod
}
#attr(rxUiGet.saemModelList "desc") <- "saem's log.eta for saem"

#' @export
rxUiGet.saemInitTheta <- function(x, ...) {
  .logEta <- rxUiGet.saemLogEta(x, ...)
  .names <- names(.logEta)
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .w <- .saemIsEstimableThetaRow(.ui, .iniDf)
  .est <- setNames(.iniDf[.w, "est"], .iniDf[.w, "name"])
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  .est <- .est[!(names(.est) %in% .cov$covariateParameter)]
  if (length(.ui$mixProbs) > 0) {
    .est <- .est[!(names(.est) %in% .ui$mixProbs)]
  }
  .etaNames <- .iniDf[is.na(.iniDf$ntheta), ]
  .etaNames <- .iniDf[.iniDf$neta1 == .iniDf$neta2, "name"]
  .fixed <- rxUiGet.saemFixed(x, ...)
  .theta <- .fixed
  .theta <- .theta[!(names(.theta) %in% .cov$covariateParameter)]
  .logEta <- .logEta[!(names(.logEta) %in% .cov$covariateParameter)]
  .n <- vapply(.theta, function(x) ifelse(x, "FIXED", ""), character(1), USE.NAMES = FALSE)
  .ret <- vapply(
    seq_along(.logEta),
    function(i) {
      .isEta <- any(.names[i] %in% .etaNames)
      .curName <- .names[i]
      if (.logEta[i]) {
        if (.isEta) {
          return(1)
        } else {
          return(exp(.est[.curName]))
        }
      } else {
        if (.isEta) {
          return(0)
        } else {
          return(.est[.curName])
        }
      }
    },
    numeric(1),
    USE.NAMES = FALSE
  )
  if (length(.cov$theta) > 0) {
    .allCovs <- rxUiGet.saemCovars(x, ...)
    .lc <- length(.allCovs)
    .m <- matrix(rep(NA, .lc * length(.ret)), ncol = .lc)
    dimnames(.m) <- list(names(.theta), .allCovs)
    for (.c in seq_along(.cov$theta)) {
      .curTheta <- .cov[.c, "theta"]
      .curCov <- .cov[.c, "covariate"]
      .curPar <- .cov[.c, "covariateParameter"]
      .w <- which(.iniDf$name == .curPar)
      .est <- .iniDf$est[.w]
      .m[.curTheta, .curCov] <- .est
    }
    .ret <- c(.ret, as.vector(.m))
    .ret <- setNames(.ret, c(.n, rep("", length(.ret) - length(.n))))
    #.ret <- setNames(, c(.n, rep("", .lc + 1)))
  } else {
    .ret <- setNames(.ret, .n)
  }
  .ret
}
#attr(rxUiGet.saemInitTheta, "desc") <- "initialization for saem's theta"
attr(rxUiGet.saemInitTheta, "rstudio") <- c(" " = 1, tcl = 1)

#' @export
rxUiGet.saemInitOmega <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .eta <- .iniDf[is.na(.iniDf$ntheta), ]
  .eta <- .eta[.eta$neta1 == .eta$neta2, ]
  .eta <- setNames(.eta$est, .eta$name)
  .pars <- rxUiGet.saemParamsToEstimateCov(x, ...)
  .ret <- rep(1.0, length(.pars))
  .etaTrans <- rxUiGet.saemEtaTrans(x, ...)
  for (i in seq_along(.etaTrans)) {
    .ret[.etaTrans[i]] <- .eta[i]
  }
  .ret <- setNames(.ret, .pars)
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  if (length(.cov$covariateParameter) > 0) {
    .ret <- .ret[!(names(.ret) %in% .cov$covariateParameter)]
  }
  .ret
}
#attr(rxUiGet.saemInitOmega, "desc") <- "initialization for saem's omega"
attr(rxUiGet.saemInitOmega, "rstudio") <- c(tka = 0.6)

#' @export
rxUiGet.saemInit <- function(x, ...) {
  list(theta = rxUiGet.saemInitTheta(x, ...), omega = rxUiGet.saemInitOmega(x, ...))
}
#attr(rxUiGet.saemInit, "desc") <- "initialization for saem's theta and omega"

#' @export
rxUiGet.saemThetaDataFrame <- function(x, ...) {
  .ui <- x[[1]]
  .theta <- .ui$theta
  .fixed <- .ui$iniDf[!is.na(.ui$iniDf$ntheta), "fix"]
  data.frame(lower = -Inf, theta = .theta, fixed = .fixed, upper = Inf, row.names = names(.theta))
}
#attr(rxUiGet.saemThetaDataFrame, "desc") <- "Get theta data frame"
attr(rxUiGet.saemThetaDataFrame, "rstudio") <- NA

#' @export
rxUiGet.saemParHistThetaKeep <- function(x, ...) {
  1L - as.integer(rxUiGet.saemFixed(x, ...))
}
#attr(rxUiGet.saemParHistThetaKeep, "desc") <- "The thetas that are kept in the parameter history"
attr(rxUiGet.saemParHistThetaKeep, "rstudio") <- c(1L, 2L)

#' @export
rxUiGet.saemAddProp <- function(x, ...) {
  .ui <- x[[1]]
  .parDf <- .ui$predDf
  .addProp <- as.integer(.parDf$addProp)
  .w <- which(.addProp == 3L)
  if (length(.w) > 0) {
    .default <- c(combined1 = 1, combined2 = 2)[rxode2::rxGetControl(.ui, "addProp", "combined2")]
    .addProp[.w] <- .default
  }
  .addProp
}
#attr(rxUiGet.saemParHistThetaKeep, "desc") <- "Get the saem addProp integer vector"
attr(rxUiGet.saemAddProp, "rstudio") <- 2
