#'  Determine if the parameter is a mu-referenced covariate
#'
#' @param expr Expression to check
#' @param muRefCovariateDataFrame Mu Ref data frame
#' @param noCovs Do not look for covariates
#' @return A boolean that tells if the expression is a mu-ref
#'   covariate
#' @author Matthew L. Fidler
#' @noRd
.saemDropParametersIsMuRefCovariate <- function(expr, muRefCovariateDataFrame, noCovs = FALSE) {
  if (noCovs) {
    return(FALSE)
  }
  if (length(expr) == 3) {
    if (identical(expr[[1]], quote(`*`))) {
      if (
        length(expr[[2]]) == 1 &&
          length(expr[[3]]) == 1
      ) {
        .cov1 <- as.character(expr[[2]])
        .cov2 <- as.character(expr[[3]])
        .w <- which(muRefCovariateDataFrame$covariate == .cov1)
        if (length(.w) >= 1) {
          return(any(muRefCovariateDataFrame$covariateParameter[.w] == .cov2))
        }
        .w <- which(muRefCovariateDataFrame$covariate == .cov2)
        if (length(.w) >= 1) {
          return(any(muRefCovariateDataFrame$covariateParameter[.w] == .cov1))
        }
      }
    }
  }
  FALSE
}
#' Drop mu-referenced parameters
#'
#' @param line Line to change
#' @param muRefDataFrame Mu-referenced data frame
#' @param muRefCovariateDataFrame Mu Referenced Covariates
#' @param noCovs Do not look for covariates
#' @return Remove mu-referenced etas and covariates
#' @author Matthew L. Fidler
#' @noRd
.saemDropParameters <- function(line, muRefDataFrame, muRefCovariateDataFrame, noCovs = FALSE, keepEtas = FALSE) {
  # keepEtas=TRUE (f-SAEM inner): absorb the non-time-varying covariates
  # into phi like saem but KEEP the mu-referenced etas so the FOCEi inner
  # can optimize them (saem drops them, collapsing theta+eta -> phi).
  # a term is dropped only next to the theta it is mu-referenced to (`NA`: always)
  .paired <- function(theta, terms) {
    any(is.na(theta) | theta %in% terms)
  }
  .dropped <- function(x, terms) {
    if (is.name(x)) {
      return(
        !keepEtas && .paired(muRefDataFrame$theta[muRefDataFrame$eta == as.character(x)], terms)
      )
    }
    .saemDropParametersIsMuRefCovariate(x, muRefCovariateDataFrame, noCovs = noCovs) &&
      .paired(
        muRefCovariateDataFrame$theta[
          muRefCovariateDataFrame$covariateParameter %in% vapply(as.list(x)[-1L], as.character, character(1))
        ],
        terms
      )
  }
  .isSum <- function(x) {
    is.call(x) && as.character(x[[1]])[1] %in% c("+", "-", "(")
  }
  # a term of a sum; NULL when nothing is left of it
  .term <- function(x, terms) {
    if (.dropped(x, terms)) {
      NULL
    } else if (.isSum(x)) {
      .sum(x, terms)
    } else {
      f(x)
    }
  }
  .sum <- function(x, terms) {
    .minus <- identical(x[[1]], quote(`-`))
    if (length(x) == 2L) {
      if (.minus) {
        return(as.call(list(x[[1]], f(x[[2]]))))
      }
      .r <- .term(x[[2]], terms)
      if (is.null(.r) || identical(x[[1]], quote(`+`))) {
        return(.r)
      }
      return(as.call(list(x[[1]], .r)))
    }
    .l <- .term(x[[2]], terms)
    if (.minus) {
      return(as.call(c(list(x[[1]]), .l, f(x[[3]]))))
    }
    .r <- .term(x[[3]], terms)
    if (is.null(.l)) {
      return(.r)
    }
    if (is.null(.r)) {
      return(.l)
    }
    as.call(list(x[[1]], .l, .r))
  }
  f <- function(x) {
    if (.isSum(x)) {
      .names <- Filter(is.name, .muRefSumTerms(x)$terms)
      .r <- .sum(x, vapply(.names, as.character, character(1)))
      # nothing is left to stand for the sum: leave it as written
      return(if (is.null(.r)) x else .r)
    }
    if (is.call(x)) {
      return(as.call(lapply(x, f)))
    }
    x
  }
  f(line)
}
#' Drop mu referenced etas and covariates
#'
#' @param ui rxode2 ui
#' @param noCovs Do not look for covariates
#' @param keepEtas Keep the mu-referenced etas
#' @param all Keep the lines that only report a value, and count their uses of
#'   a parameter when deciding whether it is mu-referenced
#' @param muRefDataFrame Mu-referenced data frame to use as is; `NULL` uses the
#'   mu-references that hold everywhere in the model
#' @return model line expression with mu referenced information dropped.
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
.saemDropMuRefFromModel <- function(ui, noCovs = FALSE, keepEtas = FALSE, all = FALSE, muRefDataFrame = NULL) {
  .muRefFinal <- rxUiGet.saemMuRefCovariateDataFrame(list(ui), all = all)
  .muRefDataFrame <- muRefDataFrame
  .lines <- ui$lstExpr
  if (is.null(.muRefDataFrame)) {
    .muRef <- .saemMuRef(ui, all = all)
    .muRefDataFrame <- .muRef$mu
    # their uses were not counted, so they may name a parameter saem has no value for
    for (.i in which(.muRef$report)) {
      .lines[[.i]][[3]] <- 0
    }
  }
  lapply(.lines, function(line) {
    .saemDropParameters(line, .muRefDataFrame, .muRefFinal, noCovs = noCovs, keepEtas = keepEtas)
  })
}

#' This is a S3 method for getting the distribution lines for a base
#' rxode2 saem problem
#'
#' @param line Parsed rxode2 model environment
#' @return Lines for the estimation of saem
#' @author Matthew Fidler
#' @keywords internal
#' @export
nmGetDistributionSaemLines <- function(line) {
  UseMethod("nmGetDistributionSaemLines")
}
#' Creates a saem line object from a predDf line
#'
#' @param x rxode2 ui object
#' @param line Line number for saem error line object
#' @param len Number of prediction statements
#' @return nmGetDistributionSaemLines object
#' @author Matthew L. Fidler
#' @noRd
.createSaemLineObject <- function(x, line) {
  .predDf <- get("predDf", x)
  if (line > nrow(.predDf)) {
    return(NULL)
  }
  .predLine <- .predDf[line, ]
  # A "norm" condition MIXED with at least one genuine general-likelihood
  # condition dispatches as "dnorm" instead -- mirrors FOCEi's own
  # rxUiGet.predDfFocei() (R/focei.R) promotion.  llikNorm() is the exact same
  # normal log-density, just expressed as a proper general likelihood, which
  # is what lets do_mcmc's distribution==4 branch (one scalar for the whole
  # fit, not per-observation) score every endpoint uniformly instead of
  # needing per-observation dispatch.  A pure-normal model (every condition
  # "norm") is untouched -- it still takes the closed-form
  # nmGetDistributionSaemLines.norm path under distribution=1.
  .dist <- paste(.predLine$distribution)
  if (.dist == "norm" && !all(.predDf$distribution == "norm")) {
    .dist <- "dnorm"
  }
  .ret <- list(x, .predLine, line)
  class(.ret) <- c(.dist, "nmGetDistributionSaemLines")
  .ret
}

#' @rdname nmGetDistributionSaemLines
#' @export
nmGetDistributionSaemLines.rxUi <- function(line) {
  .predDf <- get("predDf", line)
  lapply(seq_along(.predDf$cond), function(c) {
    .mod <- .createSaemLineObject(line, c)
    nmGetDistributionSaemLines(.mod)
  })
}

#' @rdname nmGetDistributionSaemLines
#' @export
nmGetDistributionSaemLines.norm <- function(line) {
  .pred1 <- line[[2]]
  if (.pred1[["linCmt"]]) {
    .var <- quote(linCmt())
  } else {
    .var <- .enQuote(.pred1[["var"]])
  }
  return(list(bquote(rx_pred_ <- .(.var))))
}
#' @rdname nmGetDistributionSaemLines
#' @export
nmGetDistributionSaemLines.LL <- function(line) {
  # General log-likelihood endpoint (ll(name) ~ expr, or any non-normal
  # distribution() family -- t(), cauchy(), dnorm(), ordinal(), etc.).  Reuse
  # the FOCEi inner's line generator so the saem solve model emits
  # rx_pred_ ~ <ll> (rx_r_ ~ 0) instead of a Gaussian mean.  saem sums the
  # per-observation loglik the saemix way: the standard RWM kernels (do_mcmc,
  # distribution=4) use -ll as the observation loss.  This is also the
  # fallback for every non-"norm" distribution class (see .default below) --
  # rxGetDistributionFoceiLines() re-dispatches on the actual distribution
  # internally, so one forwarding body covers all of them.
  .ui <- line[[1]]
  .errNum <- line[[3]]
  .lines <- .saemAddCensLines(rxGetDistributionFoceiLines(.createFoceiLineObject(.ui, .errNum)))
  .saemAddTbsJacobian(.lines, line[[2]])
}

#' Censoring inputs of a general-likelihood line
#'
#' Puts the arguments of a normal, t or Cauchy log-density in `rx_cx_`
#' (transformed DV), `rx_cmu_` (mean), `rx_csd_` (sd), `rx_cnu_` (degrees of
#' freedom: 0 normal, 1 Cauchy, -1 no closed form) and `rx_clim_` (the
#' transformed `LIMIT`), so saem can score a censored observation as FOCEi does.
#' They are only output when the data are censored (`rxUiGet.saemModel`).
#'
#' @param lines generated error lines of one endpoint
#' @return lines with the capture lines before the log-density line
#' @noRd
.saemAddCensLines <- function(lines) {
  .w <- which(vapply(lines, .saemIsLlikLine, logical(1)))
  .args <- NULL
  if (length(.w) == 1L) {
    .call <- lines[[.w]][[3]]
    .args <- switch(
      as.character(.call[[1]]),
      llikNorm = list(.call[[2]], .call[[3]], .call[[4]], 0),
      llikT = list(.call[[2]], .call[[4]], .call[[5]], .call[[3]]),
      llikCauchy = list(.call[[2]], .call[[3]], .call[[4]], 1),
      NULL
    )
  }
  if (is.null(.args)) {
    .args <- list(0, 0, 1, -1)
    .lim <- 0
  } else {
    .lim <- eval(call("substitute", .args[[1]], list(DV = quote(LIMIT))))
  }
  .cap <- list(
    bquote(rx_cx_ ~ .(.args[[1]])),
    bquote(rx_cmu_ ~ .(.args[[2]])),
    bquote(rx_csd_ ~ .(.args[[3]])),
    bquote(rx_cnu_ ~ .(.args[[4]])),
    bquote(rx_clim_ ~ .(.lim))
  )
  .at <- if (length(.w) == 1L) .w - 1L else length(lines)
  append(lines, .cap, after = .at)
}

#' Is this generated line `rx_pred_ ~ llik*(...)`?
#'
#' @param l a model line
#' @return logical
#' @noRd
.saemIsLlikLine <- function(l) {
  if (!is.call(l) || !identical(l[[1]], as.name("~"))) {
    return(FALSE)
  }
  if (!identical(l[[2]], as.name("rx_pred_")) || !is.call(l[[3]])) {
    return(FALSE)
  }
  is.name(l[[3]][[1]]) && startsWith(as.character(l[[3]][[1]]), "llik")
}

#' Add the transform's log-Jacobian to a generated likelihood line
#'
#' saem uses the `llik*()` line itself as the observation log-likelihood, so it has
#' to carry the transform's log-Jacobian (`.tbsJacobianTerm()`).
#'
#' @param lines generated error lines
#' @param pred1 the endpoint's `predDf` row
#' @return lines with the Jacobian added to the `rx_pred_ ~ llik*()` line
#' @noRd
.saemAddTbsJacobian <- function(lines, pred1) {
  .jac <- .tbsJacobianTerm(pred1)
  if (is.null(.jac)) {
    return(lines)
  }
  for (.i in which(vapply(lines, .saemIsLlikLine, logical(1)))) {
    lines[[.i]][[3]] <- call("+", lines[[.i]][[3]], .jac)
  }
  lines
}

#' @rdname nmGetDistributionSaemLines
#' @export
nmGetDistributionSaemLines.default <- nmGetDistributionSaemLines.LL

#' TRUE when the fit uses a general log-likelihood endpoint (distribution=4 path)
#'
#' Any distribution family other than "norm" reduces, in FOCEi's own line
#' generator, to `rx_pred_` being an explicit log-density with `rx_r_ ~ 0`
#' (ll(), t(), cauchy(), dnorm(), ordinal(), ...) -- see
#' `rxode2::.handleSingleErrTypeNormOrTFoceiBase()`.  SAEM's own quasi-
#' likelihood Poisson/binomial support (dpois()/dbinom()/dbern()) stays on
#' `distribution == "norm"` with a variance-formula err type, so it is
#' unaffected by this check.
#'
#' Any number of endpoints qualifies, as long as AT LEAST ONE of them is a
#' general likelihood -- `do_mcmc`'s `distribution==4` branch (src/saem.cpp)
#' treats each observation row's `rx_pred_` as `-loglik` directly, regardless
#' of which endpoint condition produced it, so a model with several general-
#' likelihood endpoints (e.g. two `ll()` conditions, or a `t()`+`cauchy()`
#' mix) needs no per-endpoint dispatch to score correctly. A genuinely MIXED
#' fit (some endpoints "norm", some not) is ALSO covered: `.createSaemLineObject`
#' (this file) promotes every "norm" condition to "dnorm" whenever it is mixed
#' with a genuine general-likelihood condition, mirroring FOCEi's own
#' `rxUiGet.predDfFocei()` (R/focei.R) -- `llikNorm()` is the exact same normal
#' log-density, just expressed as a proper general likelihood, so the whole
#' fit can go through `do_mcmc`'s single `distribution` scalar uniformly
#' instead of needing a per-observation switch.
#'
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.saemGeneralLik <- function(ui) {
  .pred <- ui$predDf
  !is.null(.pred) && length(.pred$cond) >= 1L && any(.pred$distribution != "norm")
}

#' Which `iniDf` rows are "estimable saem thetas" -- structural thetas, plus
#' (only for a general-likelihood endpoint) its err-tagged residual-family
#' theta(s) (e.g. `add.sd`/`nu` from `add(add.sd) + dt(nu)`).
#'
#' A normal endpoint's err-tagged thetas (add.sd, prop.sd, ...) are handled by
#' the closed-form ares/bres residual M-step instead, so they are excluded
#' there -- but a general-likelihood endpoint has no residual bookkeeping
#' (`res.mod == 0`); its err-tagged theta(s) are referenced directly inside
#' the compiled log-density (e.g. `rx_rll_ ~ sqrt((add.sd)^2)`), so they must
#' be included here or they are silently absent from `params()`, the theta
#' init vector, and the fixed-parameter mask.
#'
#' @param ui rxode2 ui
#' @param iniDf iniDf to filter (usually `ui$iniDf`; passed separately since
#'   some callers already have a filtered copy)
#' @return logical vector, same length as `nrow(iniDf)`
#' @noRd
.saemIsEstimableThetaRow <- function(ui, iniDf) {
  !is.na(iniDf$ntheta) & (is.na(iniDf$err) | .saemGeneralLik(ui))
}

#' @export
rxUiGet.saemParamsLine <- function(x, ...) {
  .x <- x[[1]]
  .names <- .x$iniDf[.saemIsEstimableThetaRow(.x, .x$iniDf), "name"]
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  .names <- .names[!(.names %in% .cov$covariateParameter)]
  str2lang(paste0("param(", paste(.names, collapse = ", "), ")"))
}
attr(rxUiGet.saemParamsLine, "rstudio") <- quote(param(tcl))

#' @export
rxUiGet.saemModel0 <- function(x, ...) {
  .f <- x[[1]]
  # t()/cauchy()/dnorm() endpoints only emit their explicit log-density form
  # (rx_pred_ ~ llikT(...)/llikCauchy(...)/llikNorm(...), rx_r_ ~ 0) when
  # nlmixr2global$rxPredLlik is TRUE (see rxGetDistributionFoceiLines.t/
  # .cauchy/.default -> rxode2::.handleSingleErrTypeNormOrTFoceiBase());
  # otherwise they fall back to the closed-form Gaussian mean/variance shape
  # FOCEi's inner Newton solve uses.  SAEM's do_mcmc general-likelihood path
  # has no such inner-Newton shortcut -- it always needs the true log-density
  # -- so force it on here, mirroring rxUiGet.foceiModel0ll.
  if (.saemGeneralLik(.f)) {
    nlmixr2global$rxPredLlik <- TRUE
    on.exit(nlmixr2global$rxPredLlik <- FALSE, add = TRUE)
  }
  rxode2::rxCombineErrorLines(
    .f,
    errLines = nmGetDistributionSaemLines(.f),
    paramsLine = NA,
    modelVars = TRUE,
    cmtLines = FALSE,
    dvidLine = FALSE,
    lstExpr = .saemDropMuRefFromModel(.f)
  )
}
#attr(rxUiGet.saemModel0, "desc") <- "saem initial model"
attr(rxUiGet.saemModel0, "rstudio") <- quote(rxModelVars({}))

#'@export
rxUiGet.saemModelPred0 <- function(x, ...) {
  .f <- x[[1]]
  # The table predOnly keeps the mean/variance form (as rxUiGet.focei's does);
  # forcing rxPredLlik reported a dnorm()/t()/cauchy() log-density as IPRED (#1084)
  .oldLlik <- nlmixr2global$rxPredLlik
  nlmixr2global$rxPredLlik <- FALSE
  on.exit(nlmixr2global$rxPredLlik <- .oldLlik, add = TRUE)
  rxode2::rxCombineErrorLines(
    .f,
    errLines = rxGetDistributionFoceiLines(.f),
    paramsLine = NA, #.uiGetThetaEtaParams(.f),
    modelVars = TRUE,
    cmtLines = FALSE,
    dvidLine = FALSE,
    lstExpr = .saemDropMuRefFromModel(.f, all = TRUE)
  )
}
# attr(rxUiGet.saemModel0, "desc") <- "saem predOnly for use in calculating residuals with focei engine"
attr(rxUiGet.saemModelPred0, "rstudio") <- quote(rxModelVars({}))


#' Load the saem model into symengine
#'
#' @param x rxode2 UI object
#' @return String for loading into symengine
#' @author Matthew L. Fidler
#' @noRd
.saemPrune <- function(x) {
  .x <- x[[1]]
  .x <- .x$saemModel0[[-1]]
  .env <- new.env(parent = emptyenv())
  .env$.if <- NULL
  .env$.def1 <- NULL
  .malert("pruning branches ({.code if}/{.code else}) of saem model...")
  .ret <- rxode2::.rxPrune(.x, envir = .env, strAssign = rxode2::rxModelVars(x[[1]])$strAssign)
  .mv <- rxode2::rxModelVars(.ret)
  ## Need to convert to a function
  if (rxode2::.rxIsLinCmt() == 1L) {
    .vars <- c(.mv$params, .mv$lhs, .mv$slhs)
    .mv <- rxode2::.rxLinCmtGen(length(.mv$state), .vars)
  }
  .msuccess("done")
  rxode2::rxNorm(.mv)
}

#' Load the saem predOnly model into symengine
#'
#' @param x rxode2 UI object
#' @return String for loading into symengine
#' @author Matthew L. Fidler
#' @noRd
.saemPrunePred <- function(x) {
  .x <- x[[1]]
  .ui0 <- .x
  .x <- .x$saemModelPred0[[-1]]
  .env <- new.env(parent = emptyenv())
  .env$.if <- NULL
  .env$.def1 <- NULL
  .malert("pruning branches ({.code if}/{.code else}) of saem model...")
  .ret <- rxode2::.rxPrune(.x, envir = .env, strAssign = rxode2::rxModelVars(.ui0)$strAssign)
  .mv <- rxode2::rxModelVars(.ret)
  ## Need to convert to a function
  if (rxode2::.rxIsLinCmt() == 1L) {
    .vars <- c(.mv$params, .mv$lhs, .mv$slhs)
    .mv <- rxode2::.rxLinCmtGen(length(.mv$state), .vars)
  }
  .msuccess("done")
  rxode2::rxNorm(.mv)
}


#' @export
rxUiGet.loadPruneSaem <- function(x, ...) {
  .loadSymengine(.saemPrune(x), promoteLinSens = FALSE)
}
#attr(rxUiGet.loadPruneSaem, "desc") <- "load the saem model into symengine"
attr(rxUiGet.loadPruneSaem, "rstudio") <- emptyenv()

#' @export
rxUiGet.loadPruneSaemPred <- function(x, ...) {
  .loadSymengine(.saemPrunePred(x), promoteLinSens = FALSE)
}
#attr(rxUiGet.loadPruneSaem, "desc") <- "load the saem model into symengine"
attr(rxUiGet.loadPruneSaemPred, "rstudio") <- emptyenv()


#' @export
rxUiGet.saemParamsToEstimate <- function(x, ..., all = FALSE) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .ret <- c(.iniDf$name[.saemIsEstimableThetaRow(.ui, .iniDf)])
  if (length(.ui$mixProbs) > 0) {
    .ret <- .ret[!(.ret %in% .ui$mixProbs)]
  }
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ..., all = all)
  if (length(.cov$theta) > 0) {
    .theta <- .ret
    .theta <- .theta[!(.theta %in% .cov$covariateParameter)]
    .allCovs <- unique(.cov$covariate)
    .lc <- length(.allCovs)
    .m <- matrix(rep(NA_character_, .lc * length(.theta)), ncol = .lc)
    dimnames(.m) <- list(.theta, .allCovs)
    for (.c in seq_along(.cov$covariateParameter)) {
      .curTheta <- .cov[.c, "theta"]
      .curCov <- .cov[.c, "covariate"]
      .curPar <- .cov[.c, "covariateParameter"]
      .m[.curTheta, .curCov] <- .curPar
    }
    .m <- cbind(matrix(.theta, ncol = 1), .m)
    .m <- as.vector(t(.m))
    .ret <- .m[!is.na(.m)]
  }
  c(.ret, .saemMuRef(.ui, all = all)$nonMuEtas)
}
#attr(rxUiGet.saemParamsToEstimate, "desc") <- "Get the parameters to estimate"
attr(rxUiGet.saemParamsToEstimate, "rstudio") <- "tcl"

#' @export
rxUiGet.saemParamsToEstimateCov <- function(x, ...) {
  .pars <- rxUiGet.saemParamsToEstimate(x, ...)
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(x, ...)
  .pars[!(.pars %in% .cov$covariateParameter)]
}
attr(rxUiGet.saemParamsToEstimateCov, "rstudio") <- "tcl"

#' @export
rxUiGet.saemThetaName <- rxUiGet.saemParamsToEstimate
#attr(rxUiGet.saemParamsToEstimate, "desc") <- "Get the parameters to estimate"

#' @export
rxUiGet.saemParams <- function(x, ...) {
  .ui <- x[[1]]
  .par <- c(rxUiGet.saemParamsToEstimateCov(x, ...), .ui$covariates)
  paste0("params(", paste(.par, collapse = ","), ")")
}
attr(rxUiGet.saemParams, "desc") <- "Get the params() for a saem model"
attr(rxUiGet.saemParams, "rstudio") <- "params(tka)"

#' @export
rxUiGet.saemModel <- function(x, ...) {
  .saemModelText(x, ...)
}
attr(rxUiGet.saemModel, "rstudio") <- "params(tcl)"

#' Exact d(rx_pred_)/d(phi0) output lines for the saem Newton step
#'
#' @param s symengine environment loaded with `promoteLinSens = TRUE`
#' @param sensPars natural names of the parameters to differentiate by
#' @param stateVars ODE states of the model
#' @return `rx_dpred_<k>_=...` lines (k is the 1-based position in `sensPars`)
#'   preceded by the state-sensitivity ODEs, or `NULL` when unsupported
#' @noRd
.saemNewtonSensLines <- function(s, sensPars, stateVars) {
  .dl <- .foceiDelayLagParams(s)
  if (length(.dl$theta) + length(.dl$eta) > 0L) {
    return(NULL)
  }
  .sens <- character(0)
  if (length(stateVars) > 0L) {
    rxode2::.rxJacobian(s, c(stateVars, sensPars))
    .nmRxSens(s, sensPars, prune = FALSE)
    .sens <- s$..sens
    if (is.null(.sens)) {
      .sens <- character(0)
    }
  }
  c(.sens, .saemNewtonDpredLines(s, sensPars, stateVars))
}

#' Exact d(rx_pred_)/d(phi0) for a native matExp() saem model
#'
#' The state sensitivities become extra compartments of the matExp() block
#' (`rxode2::rxSensMatExp()`), so the fit keeps the matrix-exponential solve.
#'
#' @inheritParams .saemNewtonSensLines
#' @param pruned saem model text the symengine environment was loaded from
#' @return `rx_dpred_<k>_=...` lines; `s$..ddt` becomes the sensitivity block
#' @noRd
.saemNewtonMatExpSensLines <- function(s, sensPars, pruned) {
  .dl <- .foceiDelayLagParams(s)
  if (length(.dl$theta) + length(.dl$eta) > 0L) {
    return(NULL)
  }
  .states <- .rxode2stateOdeNoOutput(s)
  .blk <- .matExpNativeSensBlock(s, rxode2::rxSensMatExp(pruned, sensPars), .states)
  s$..ddt <- paste(.blk$lines, collapse = "\n")
  s$..matExpNative <- TRUE
  s$..matExpNativeDropLhs <- .blk$drop
  for (.nm in outer(.states, sensPars, function(st, p) paste0("rx__sens_", st, "_BY_", p, "__"))) {
    assign(.nm, symengine::Symbol(.nm), envir = s)
  }
  .saemNewtonDpredLines(s, sensPars, .states)
}

#' `rx_dpred_<k>_` lines from the state sensitivities already bound in `s`
#'
#' @inheritParams .saemNewtonSensLines
#' @param v symengine variable to differentiate
#' @param out output name prefix
#' @return `<out><k>_=...` lines (k is the 1-based position in `sensPars`)
#' @noRd
.saemNewtonDpredLines <- function(s, sensPars, stateVars, v = "rx_pred_", out = "rx_dpred_") {
  if (!inherits(get0(v, envir = s), "Basic")) {
    # a plain number (e.g. rx_cnu_ of a normal endpoint) is constant
    return(paste0(out, seq_along(sensPars), "_=0"))
  }
  vapply(
    seq_along(sensPars),
    function(k) {
      .p <- sensPars[k]
      .terms <- paste0("D(", v, ", ", .p, ")")
      if (length(stateVars) > 0L) {
        .terms <- c(.terms, paste0("rx__sens_", stateVars, "_BY_", .p, "__*D(", v, ", ", stateVars, ")"))
      }
      .l <- eval(parse(text = paste0("with(s, ", paste(.terms, collapse = "+"), ")")))
      paste0(out, k, "_=", rxode2::rxFromSE(.l))
    },
    character(1),
    USE.NAMES = FALSE
  )
}

#' Exact d(mean)/d(phi0) and d(sd)/d(phi0) of a censored general likelihood
#'
#' @inheritParams .saemNewtonSensLines
#' @return `rx_dcmu_<k>_`/`rx_dcsd_<k>_` lines, or `NULL` when the censoring
#'   DV, limit or degrees of freedom move with a phi0 (no exact score here)
#' @noRd
.saemNewtonCensLines <- function(s, sensPars, stateVars) {
  for (.v in c("rx_cx_", "rx_cnu_", "rx_clim_")) {
    .d <- sub("^[^=]*=", "", .saemNewtonDpredLines(s, sensPars, stateVars, .v, "rx_d_"))
    if (any(.d != "0")) {
      return(NULL)
    }
  }
  c(
    .saemNewtonDpredLines(s, sensPars, stateVars, "rx_cmu_", "rx_dcmu_"),
    .saemNewtonDpredLines(s, sensPars, stateVars, "rx_csd_", "rx_dcsd_")
  )
}

#' saem model text, optionally with exact phi0 sensitivities
#'
#' @param x list holding the rxode2 ui
#' @param ... passed to the other rxUiGet handlers
#' @param sensPars natural names of the phi0 parameters to output
#'   `rx_dpred_<k>_` for (saemControl(nonMuThetaOpt="newton")); empty for the
#'   ordinary model
#' @return model text, or `NULL` when `sensPars` is given and the model shape
#'   has no exact sensitivity here
#' @noRd
.saemModelText <- function(x, ..., sensPars = character(0)) {
  .newton <- length(sensPars) > 0L
  .pruned <- NULL
  # a linCmt() lag, rate or duration without a derivative would leave its phi0 where it starts
  if (.newton && !is.null(.foceiLinCmtTimingWhy(x[[1]]))) {
    return(NULL)
  }
  .s <- if (.newton) {
    .pruned <- .saemPrune(x)
    .loadSymengine(.pruned, promoteLinSens = TRUE, linCmtLag = .foceiLinCmtLagServed(x[[1]]))
  } else {
    rxUiGet.loadPruneSaem(x, ...)
  }

  # matExp(): unlike focei/nlm/nls a PURE-LINEAR matExp() model solves natively through
  # rxode2's matrix-exponential driver instead of materializing an
  # equivalent d/dt() ODE (#859).  .saemFitModel() forces
  # rxControl(method="indLin") to match.  A model with an indLin() forcing
  # term still flattens (.rxKeepMatExpNative() bails on those; see its doc).
  # The Newton variant puts its state sensitivities inside the matExp() block.
  .matExpNative <- isTRUE(.rxKeepMatExpNative(.s))
  .isMatExp <- .matExpNative || isTRUE(.rxInjectMatExpDdt(.s))
  .lagDefs <- .foceiLagDefs(.s)
  .sensLines <- character(0)
  if (.newton) {
    if (length(.lagDefs) > 0L) {
      return(NULL)
    }
    .sensLines <- if (.matExpNative) {
      .saemNewtonMatExpSensLines(.s, sensPars, .pruned)
    } else {
      .saemNewtonSensLines(.s, sensPars, .rxode2stateOdeNoOutput(.s))
    }
    if (is.null(.sensLines)) {
      return(NULL)
    }
    if (length(.saemCensOutLines(x[[1]], .s)) > 0L) {
      .cens <- .saemNewtonCensLines(.s, sensPars, .rxode2stateOdeNoOutput(.s))
      if (is.null(.cens)) {
        return(NULL)
      }
      .sensLines <- c(.sensLines, .cens)
    }
  }

  .prd <- get("rx_pred_", envir = .s)
  .prd <- paste0("rx_pred_=", rxode2::rxFromSE(.prd))
  .prd <- c(.prd, .saemCensOutLines(x[[1]], .s))
  ## .lhs0 <- .s$..lhs0
  ## if (is.null(.lhs0)) .lhs0 <- ""
  .ddt <- .s$..ddt
  if (is.null(.ddt)) {
    .ddt <- ""
  }
  .preLhs <- character(0)
  if (.isMatExp) {
    .lhs <- .s$..lhs
    if (is.null(.lhs)) {
      .lhs <- character(0)
    }
    .preLhs <- sub("^([^=]+)=", "\\1~", .rxDropMatExpNativeLhs(.lhs, .s))
  }
  # a lag()ged calculated variable needs its definition, which
  # the symengine prune drops (as for nlm, see .foceiLagDefs()); .lagDefs is
  # computed above.  They precede the ODEs, which may read an rxode2
  # `rx_diffv<i>_` snapshot (#2284).
  .ret <- paste(
    c(
      #.s$..stateInfo["state"],
      #.lhs0,
      .preLhs,
      .lagDefs,
      .ddt,
      ## DDE non-constant delay() pre-history: base past(state,tau)<-expr.  SAEM is
      ## gradient-free and builds .s without sensitivities, so re-inject the history
      ## (which the symengine interception dropped) from the stored rx__pastRhs_.
      rxode2::.rxPastBaseLinesFromEnv(.s),
      .prd,
      .sensLines,
      #.s$..stateInfo["statef"],
      #.s$..stateInfo["dvid"],
      ""
    ),
    collapse = "\n"
  )
  .sumProd <- rxode2::rxGetControl(x[[1]], "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(x[[1]], "optExpression", TRUE)
  if (.sumProd && !isTRUE(.s$..matExpNative)) {
    .malert("stabilizing round off errors in saem model...")
    .ret <- rxode2::rxSumProdModel(.ret)
    .msuccess("done")
  }
  # rxOptExpr() does not parse a matExp-native sensitivity block's df()/dy()
  if (.optExpression && !isTRUE(.s$..matExpNative)) {
    .ret <- rxode2::rxOptExpr(.ret, "saem model", parallel = .optExprCores(x[[1]]))
    .msuccess("done")
  }
  .cmt <- rxUiGet.foceiCmtPreModel(x, ...)
  # mtime() lines are re-emitted here (#919); see .mtimeLinesStr()
  .cmt <- .addPreModelLines(.cmt, rxUiGet.interpLinesStr(x, ...), .mtimeLinesStr(.s))
  ## no splitBolus() here -- saem solves the pre-split $dataSav, so declaring it
  ## would split the doses twice (see .foceiPreProcessData())
  paste(c(rxUiGet.saemParams(x, ...), .cmt, .ret, .foceiToCmtLinesAndDvid(x[[1]])), collapse = "\n")
}

#' Does a model read a calculated variable of an earlier record?
#'
#' @param rx compiled rxode2 model, or `NULL`
#' @return `TRUE` when it uses `lag()`, `diff()`, ... of a calculated variable
#' @noRd
.saemReadsLhsHist <- function(rx) {
  if (is.null(rx)) {
    return(FALSE)
  }
  .mv <- rxode2::rxModelVars(rx)
  .foceiLagRefs(rxode2::rxNorm(.mv), c(.mv$lhs, .mv$slhs), hist = TRUE)
}

#' Censoring outputs of a general-likelihood saem model
#'
#' Emitted only when `.saemFitModel()` staged censored data on the ui
#' (`.saemCensOut`: 1 censored, 2 censored with a `LIMIT` column).
#'
#' @param ui rxode2 ui
#' @param s symengine environment of the saem model
#' @return model lines (`rx_cx_=...`, ...), or character(0)
#' @noRd
.saemCensOutLines <- function(ui, s) {
  # a compressed ui (a list) never carries the staged flag
  .out <- if (is.environment(ui)) get0(".saemCensOut", envir = ui, inherits = FALSE)
  if (is.null(.out) || !exists("rx_cnu_", envir = s, inherits = FALSE)) {
    return(character(0))
  }
  .v <- c("rx_cx_", "rx_cmu_", "rx_csd_", "rx_cnu_", if (.out == 2L) "rx_clim_")
  vapply(
    .v,
    function(v) {
      .e <- get(v, envir = s)
      paste0(v, "=", rxode2::rxFromSE(.e))
    },
    character(1),
    USE.NAMES = FALSE
  )
}

#'@export
rxUiGet.saemModelPredReplaceLst <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .nonMuEtas <- .saemMuRef(.ui, all = TRUE)$nonMuEtas
  .thetaNames <- .iniDf[!is.na(.iniDf$ntheta) & is.na(.iniDf$err), ]
  .etas <- .iniDf[which(.iniDf$neta1 == .iniDf$neta2), "name"]
  if (length(.thetaNames$name) == 0L) {
    .thetaValue <- character(0L)
  } else {
    .thetaValue <- setNames(paste0("THETA[", .thetaNames$ntheta, "]"), .thetaNames$name)
  }
  if (length(.nonMuEtas) > 0) {
    .nonMuThetas <- setNames(rep("", length(.nonMuEtas)), .nonMuEtas)
    .thetaValue <- c(.thetaValue, .nonMuThetas)
  }
  .thetaErrNames <- .iniDf[!is.na(.iniDf$ntheta) & !is.na(.iniDf$err), ]
  # a general log-likelihood endpoint has no residual error theta, so guard the
  # empty case (else setNames() injects a spurious NA=THETA[] entry)
  if (nrow(.thetaErrNames) == 0L) {
    .thetaValueErr <- character(0L)
  } else {
    .thetaValueErr <- setNames(paste0("THETA[", .thetaErrNames$ntheta, "]"), .thetaErrNames$name)
  }
  .thetaValue <- c(.thetaValue, .thetaValueErr)
  .etaTrans <- rxUiGet.saemEtaTransPred(x, ..., all = TRUE)
  # .etaTrans indexes the SAEM ESTIMATION parameter vector; .thetaValue is in
  # iniDf order.  The two differ by every theta saem does not estimate as its
  # own parameter -- the mixture probabilities and the mu-referenced covariate
  # parameters -- so the position has to be turned back into a name before it
  # is used here.  Indexing .thetaValue by the raw position pairs each eta with
  # whatever theta happens to sit at that spot, shifting every eta declared
  # after one of those onto the wrong parameter (nlmixr2/nlmixr2est#1041).
  .etaTransNames <- rxUiGet.saemParamsToEstimateCov(x, ..., all = TRUE)
  .etaTransNames <- .etaTransNames[!(.etaTransNames %in% .nonMuEtas)]
  for (.e in seq_along(.etaTrans)) {
    .eta <- paste0("ETA[", .e, "]")
    .tn <- .etaTrans[.e]
    if (is.na(.tn)) {
      .mergedEtaName <- .etas[.e]
      .thetaValue[.mergedEtaName] <- .eta
      if (length(.nonMuEtas) > 0) {
        .roots <- gsub("[0-9]+$", "", .nonMuEtas)
        .matches <- .nonMuEtas[.roots == .mergedEtaName]
        if (length(.matches) > 0) {
          .thetaValue[.matches] <- .mergedEtaName
        }
      }
    } else if (.tn < 0) {
      .thetaValue[.etas[-.tn]] <- .eta
    } else {
      .tnName <- .etaTransNames[.tn]
      # stop() rather than falling back to the position: the position is what
      # was wrong in the first place, so a silent fallback would put the eta
      # back on the wrong parameter in exactly the case this resolves
      if (is.na(.tnName) || !(.tnName %in% names(.thetaValue))) {
        stop(
          "cannot pair '",
          .etas[.e],
          "' with a population parameter ",
          "while building the saem prediction model",
          call. = FALSE
        )
      }
      if (.thetaValue[.tnName] == "") {
        .thetaValue[.tnName] <- .eta
      } else {
        .thetaValue[.tnName] <- paste0(.thetaValue[.tnName], " + ", .eta)
      }
    }
  }
  .muRefFinal <- rxUiGet.saemMuRefCovariateDataFrame(x, ..., all = TRUE)
  for (.c in seq_along(.muRefFinal$theta)) {
    .tv <- .muRefFinal$theta[.c]
    .w <- which(.thetaNames$name == .muRefFinal$covariateParameter[.c])
    if (length(.w) == 1L) {
      .tcov <- paste0("THETA[", .thetaNames$ntheta[.w], "]")
      .tcov <- paste0(.muRefFinal$covariate[.c], " * ", .tcov)
      .cur <- c(.thetaValue[.tv], .tcov)
      .cur <- .cur[.cur != ""]
      .thetaValue[.tv] <- paste(.cur, collapse = " + ")
    }
  }
  if (length(.nonMuEtas) > 0) {
    .roots <- unique(gsub("[0-9]+$", "", .nonMuEtas))
    .rootsInNames <- .roots[.roots %in% names(.thetaValue)]
    .rootsInNames <- setdiff(.rootsInNames, .nonMuEtas)
    if (length(.rootsInNames) > 0) {
      .otherNames <- names(.thetaValue)[!(names(.thetaValue) %in% c(.rootsInNames, .nonMuEtas))]
      .thetaValue <- .thetaValue[c(.otherNames, .rootsInNames, .nonMuEtas)]
    }
  }
  .thetaValue
}
#attr(rxUiGet.saemModelPredReplaceLst, "desc") <- "Replace the mu referenced thetas with these values"
attr(rxUiGet.saemModelPredReplaceLst, "rstudio") <- c(tka = "THETA[1] + ETA[1]")

.saemModelEnv <- new.env(parent = emptyenv())
.saemModelEnv$symengine <- NULL
.saemModelEnv$predSymengine <- NULL

#' @export
rxUiGet.interpLinesStr <- function(x, ...) {
  .interp <- x[[1]]$interpLines
  if (is.null(.interp)) {
    .interp <- ""
  } else {
    .interp <- vapply(.interp, deparse1, character(1), USE.NAMES = FALSE)
  }
  .interp
}
attr(rxUiGet.interpLinesStr, "rstudio") <- ""

#' Normalize `lhs <- rhs` assignment strings for comparison
#'
#' @param lines Character vector of assignment lines
#' @return The lines re-deparsed from their parsed form; a line that does not
#'   parse as a single expression is returned unchanged
#' @author Bill Denney
#' @noRd
.normAssign <- function(lines) {
  vapply(
    lines,
    function(.s) {
      .p <- try(str2lang(.s), silent = TRUE)
      if (inherits(.p, "try-error")) {
        return(.s)
      }
      deparse1(.p)
    },
    character(1),
    USE.NAMES = FALSE
  )
}

#' Which of `names` does this model text assign to?
#'
#' @param modelText Character vector of rxode2 model lines
#' @param names Character vector of variable names to look for
#' @return Logical, one per `names`: TRUE when the text assigns (`=`, `<-` or
#'   `~`) to that plain name.  A non-name target such as `d/dt(x)` or `f(x)`
#'   never counts, and `=(?!=)` keeps a comparison (`x == 1`) from reading as
#'   an assignment to `x`.
#' @author Matthew L. Fidler
#' @noRd
.lhsAssignedIn <- function(modelText, names) {
  .lhs <- trimws(sub("[ \t]*(<-|~|=(?!=)).*$", "", modelText, perl = TRUE))
  names %in% .lhs[grepl("^[A-Za-z._][A-Za-z0-9._]*$", .lhs)]
}

#' @export
rxUiGet.saemModelPred <- function(x, ...) {
  ## No levels() lines are emitted: .foceiPreProcessData() turns the string
  ## covariates into factors with the model's level order, so the solve sees
  ## the numeric codes directly.
  .s <- rxUiGet.loadPruneSaemPred(x, ...)
  .saemModelEnv$symengine <- .s
  .replaceLst <- rxUiGet.saemModelPredReplaceLst(x, ...)

  .saemModelEnv$predSymengine <- .s
  .prd <- get("rx_pred_", envir = .s)
  .prd <- paste0("rx_pred_=", rxode2::rxFromSE(.prd))
  .r <- get("rx_r_", envir = .s)
  .r <- paste("rx_r_=", rxode2::rxFromSE(.r))
  .yj <- paste(get("rx_yj_", envir = .s))
  .yj <- paste0("rx_yj_~", rxode2::rxFromSE(.yj))
  .lambda <- paste(get("rx_lambda_", envir = .s))
  .lambda <- paste0("rx_lambda_~", rxode2::rxFromSE(.lambda))
  .hi <- paste(get("rx_hi_", envir = .s))
  .hi <- paste0("rx_hi_~", rxode2::rxFromSE(.hi))
  .low <- paste(get("rx_low_", envir = .s))
  .low <- paste0("rx_low_~", rxode2::rxFromSE(.low))
  ## if (is.null(.lhs0)) .lhs0 <- ""
  .ddt <- .s$..ddt
  if (is.null(.ddt)) {
    .ddt <- ""
  }

  # lag()ged calculated variables are defined before the ODEs, which may read an
  # rxode2 `rx_diffv<i>_` snapshot (#2284)
  .lhs <- .s$..lhs
  .lagDefs <- character(0)
  if (length(.lhs) > 0L) {
    .lagDefs <- .foceiLagDefs(.s)
    .lhs <- .lhs[!(.lhs %in% .lagDefs)]
  }
  .ret <- paste(
    c(
      .lagDefs,
      .ddt,
      ## DDE non-constant delay() pre-history (base past(state,tau)<-expr)
      rxode2::.rxPastBaseLinesFromEnv(.s),
      #.yj,
      #.lambda,
      #.hi,
      #.low,
      .prd #,
      #.r,
      #.s$..lhs,
      #"tad=tad()",
      #"dosenum=dosenum()"
    ),
    collapse = "\n"
  )
  .sumProd <- rxode2::rxGetControl(x[[1]], "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(x[[1]], "optExpression", TRUE)
  .ret0 <- c(.yj, .lambda, .hi, .low)
  .ret2 <- c(.r, .lhs, "tad=tad()", "dosenum=dosenum()")

  if (.sumProd) {
    .malert("stabilizing round off errors in saem predOnly model...")
    .ret0 <- rxode2::rxSumProdModel(.ret0)
    .ret <- rxode2::rxSumProdModel(.ret)
    .ret2 <- rxode2::rxSumProdModel(.ret2)
    .msuccess("done")
  }
  if (.optExpression) {
    .optCores <- .optExprCores(x[[1]])
    .ret0 <- gsub("rx_expr_", "rx_expr", rxode2::rxOptExpr(.ret0, "saem predOnly model 0", parallel = .optCores))
    .ret <- rxode2::rxOptExpr(.ret, "saem predOnly model 1", parallel = .optCores)
    ## .ret2 is the residual + lhs (+ tad/dosenum) fragment.  When a delay()
    ## appears in an intermediate lhs (e.g. `ceff <- delay(cen, tau)`) that lhs is
    ## in .ret2 but the delayed state's d/dt is in .ret, so optimizing .ret2 alone
    ## builds an rxode2 model with an orphaned delay() and errors.  The final
    ## combined model (.ret0 + .ret + .ret2) is valid, so just skip the (cosmetic)
    ## common-subexpression optimization of this fragment for delay models.
    if (any(grepl("delay(", .ret2, fixed = TRUE))) {
      .msuccess("done")
    } else {
      .ret2 <- gsub("rx_expr_", "rx_expr__", rxode2::rxOptExpr(.ret2, "saem predOnly model 2", parallel = .optCores))
      .msuccess("done")
    }
  }
  .ret <- paste(
    c(
      .ret0,
      .ret,
      .ret2
    ),
    collapse = "\n"
  )
  .interp <- rxUiGet.interpLinesStr(x, ...)
  ## The mu-reference replacement block and the trailing THETA/ETA alias block
  ## can emit the same `lhs <- rhs` twice; codegen then repeats it in dydt and
  ## calc_lhs as a dead store.  Drop an alias line when it is an exact duplicate
  ## (same lhs AND same rhs, after parse/deparse normalization) of a replacement
  ## line AND the model body does not assign that lhs.  A mu-referenced
  ## `lhs <- THETA[k] + ETA[j]` and the split `lhs <- THETA[k]` are not
  ## duplicates, so both survive.  The body check matters because a model may
  ## legally write to a parameter's own name (`tv <- tv + 1`): there the trailing
  ## alias is what puts THETA[k] back into that output column, so it is a live
  ## store, not a dead one.
  .replaceLines <- paste(names(.replaceLst), "<-", .replaceLst)
  .thetaEtaLines <- vapply(.uiGetThetaEta(x[[1]]), deparse1, character(1), USE.NAMES = FALSE)
  .dupAlias <- .normAssign(.thetaEtaLines) %in% .normAssign(.replaceLines)
  .aliasLhs <- sub("[ \t]*(<-|=|~).*$", "", .thetaEtaLines)
  .thetaEtaLines <-
    .thetaEtaLines[!(.dupAlias & !.lhsAssignedIn(strsplit(.ret, "\n")[[1]], .aliasLhs))]
  ## as in rxUiGet.saemModel(), splitBolus() is left out: the events this model
  ## solves have already been split
  .ret <- c(
    rxUiGet.foceiParams(x, ...),
    rxUiGet.foceiCmtPreModel(x, ...),
    .interp,
    "rx_pred_=NA\nrx_r_=NA\n",
    .replaceLines,
    # mtime() lines are re-emitted here (#919); see .mtimeLinesStr().
    # AFTER the mu-reference replacement block, not with the other
    # declarations: this model's body is in the NATURAL names, which
    # only those lines define, so an mtime right hand side naming a
    # theta would otherwise read it before it is assigned.
    .mtimeLinesStr(.s),
    .ret,
    # the model's own doses read the values the model computes with, before the aliases below
    # set the parameters back to their population values
    .modelDoseLines(x[[1]], "rxSaemPred"),
    .thetaEtaLines,
    .foceiToCmtLinesAndDvid(x[[1]])
  )
  .ret <- .ret[.ret != ""]
  .ret <- list(predOnly = .nlmixr2estRxode2(paste(.ret, collapse = "\n"), "rxSaemPred", ui = x[[1]]))
  class(.ret) <- "saemModelList"
  .ret
}
