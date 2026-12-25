#' This is a S3 method for getting the distribution lines for a base rxode2 nlme problem
#'
#' @param line Parsed rxode2 model environment
#' @return Lines for the focei. This is based
#'   on the idea that the focei parameters are defined
#' @author Matthew Fidler
#' @keywords internal
#' @export
rxGetDistributionNlmeLines <- function(line) {
  UseMethod("rxGetDistributionNlmeLines")
}
#' Get the DV transformation
#'
#' @param env Environment for the parsed model
#' @param pred1 The `data.frame` of the current error
#' @param yj The transformation number for the current error
#' @return The transformation expression
#' @author Matthew Fidler
#' @keywords internal
#' @export
.rxGetDVFTransform <- function(env, pred1, yj) {
  if (yj == 2) {
    return(quote(rxDV))
  } else if (yj == 3) {
    return(quote(log(rxDV)))
  } else {
    return(quote(rxTBS(rxDV, rx_lambda_, rx_yj_, rx_low_, rx_hi_)))
  }
}
#' @export
rxGetDistributionNlmeLines.norm <- function(line) {
  env <- line[[1]]
  pred1 <- line[[2]]
  .ret <- vector("list", 6)
  .yj <- as.double(pred1$transform) - 1
  .ret[[1]] <- bquote(rx_yj_ ~ .(.yj))
  .ret[[2]] <- bquote(rx_lambda_ ~ .(rxode2::.rxGetLambdaFromPred1AndIni(env, pred1)))
  .ret[[3]] <- bquote(rx_low_ ~ .(rxode2::.rxGetLowBoundaryPred1AndIni(env, pred1)))
  .ret[[4]] <- bquote(rx_hi_ ~ .(rxode2::.rxGetHiBoundaryPred1AndIni(env, pred1)))
  .ret[[5]] <- bquote(rx_pred_f_ ~ .(rxode2::.rxGetPredictionF(env, pred1)))
  .ret[[6]] <- bquote(rx_pred_ ~ .(rxode2::.rxGetPredictionFTransform(env, pred1, .yj)))
  .ret
}

#' @export
rxGetDistributionNlmeLines.t <- function(line) {
  stop("t isn't supported yet", call. = FALSE)
}

#' @export
rxGetDistributionNlmeLines.default <- function(line) {
  stop("distribution not supported", call. = FALSE)
}

#' @export
rxGetDistributionNlmeLines.rxUi <- function(line) {
  .predDf <- get("predDf", line)
  if (length(.predDf$cond) != 1) {
    stop("nlme does not support multiple endpoint models", call. = FALSE)
  }
  lapply(seq_along(.predDf$cond), function(c) {
    .mod <- .createFoceiLineObject(line, c)
    rxGetDistributionNlmeLines(.mod)
  })
}


#' Load the nlme model into symengine
#'
#' @param x rxode2 UI object
#' @return String for loading into symengine
#' @author Matthew L. Fidler
#' @noRd
.nlmePrune <- function(x) {
  .x <- x[[1]]
  .x <- .x$nlmeModel0[[-1]]
  .env <- new.env(parent = emptyenv())
  .env$.if <- NULL
  .env$.def1 <- NULL
  .malert("pruning branches ({.code if}/{.code else}) of nlme model...")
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

#' @export
rxUiGet.nlmeModel0 <- function(x, ...) {
  .f <- x[[1]]
  rxode2::rxCombineErrorLines(
    .f,
    errLines = rxGetDistributionNlmeLines(.f),
    paramsLine = NA, #.uiGetThetaEtaParams(.f),
    modelVars = TRUE,
    cmtLines = FALSE,
    dvidLine = FALSE,
    lstExpr = .saemDropMuRefFromModel(.f, noCovs = TRUE)
  )
}
attr(rxUiGet.nlmeModel0, "rstudio") <- quote(rxModelVars({}))
#attr(rxUiGet.nlmeModel, "desc") <- "nlmixr nlme model, equivalent to saem rxode2 model"

#' @export
rxUiGet.nlmeFD <- function(x, ...) {
  .loadSymengine(.nlmePrune(x), promoteLinSens = FALSE)
}
#attr(rxUiGet.nlmeFD, "desc") <- "Symengine environment pred-only nlme environment"
attr(rxUiGet.nlmeFD, "rstudio") <- emptyenv()

#' @export
rxUiGet.nlmeFunction <- function(x, ...) {
  .ui <- x[[1]]
  .estPar <- .nlmeParamsToEstimate(x, ...)
  #.par <- c(.estPar, .ui$covariates)
  .par <- .estPar
  eval(parse(
    text = paste0(
      "function(",
      paste(.par, collapse = ","),
      ", ID) {\n",
      "nlmixr2est::.nlmixrNlmeFun(list(",
      paste(paste0(.estPar, "=", .estPar), collapse = ","),
      "), ID)\n",
      "}"
    )
  ))
}
attr(rxUiGet.nlmeFunction, "rstudio") <- function() {}

#' @export
rxUiGet.nlmeRxModelFD <- function(x, ...) {
  .s <- rxUiGet.nlmeFD(x, ...)
  .prd <- get("rx_pred_", envir = .s)
  .prd <- paste0("rx_pred_=", rxode2::rxFromSE(.prd))
  ## .lhs0 <- .s$..lhs0
  ## if (is.null(.lhs0)) .lhs0 <- ""
  .ddt <- .s$..ddt
  .ret <- paste(
    c(
      #.s$..stateInfo["state"],
      #.lhs0,
      # a lag()ged calculated variable needs its definition, ahead of the ODEs
      # as for nlm and saem
      .foceiLagDefs(.s),
      .ddt,
      .prd,
      #.s$..stateInfo["statef"],
      #.s$..stateInfo["dvid"],
      ""
    ),
    collapse = "\n"
  )
  .sumProd <- rxode2::rxGetControl(x[[1]], "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(x[[1]], "optExpression", TRUE)
  if (.sumProd) {
    .malert("stabilizing round off errors in nlme model...")
    .ret <- rxode2::rxSumProdModel(.ret)
    .msuccess("done")
  }
  if (.optExpression) {
    .ret <- rxode2::rxOptExpr(.ret, "nlme model", parallel = .optExprCores(x[[1]]))
    .msuccess("done")
  }
  .cmt <- rxUiGet.foceiCmtPreModel(x, ...)
  # mtime() lines are re-emitted here (#919); see .mtimeLinesStr()
  .cmt <- .addPreModelLines(.cmt, rxUiGet.interpLinesStr(x, ...), .mtimeLinesStr(.s))
  ## no splitBolus() here -- the doses were already split when the data was
  ## translated (see .foceiPreProcessData())
  .par <- c(setdiff(rxUiGet.saemParamsToEstimateCov(x, ...), .nlmeResidExclude(x[[1]])), x[[1]]$covariates)
  .par <- paste0("params(", paste(.par, collapse = ","), ")")
  paste(c(.par, .cmt, .ret, .foceiToCmtLinesAndDvid(x[[1]])), collapse = "\n")
}
attr(rxUiGet.nlmeRxModelFD, "rstudio") <- "params()"

#' @export
rxUiGet.nlmeRxModel <- function(x, ...) {
  rxUiGet.nlmeRxModelFD(x, ...)
}
attr(rxUiGet.nlmeRxModel, "rstudio") <- "params()"


#attr(rxUiGet.nlmeRxModel, "desc") <- "nlme rxode2 text"

#' @export
rxUiGet.nlmeModel <- function(x, ...) {
  .ui <- x[[1]]
  # This includes both fixed effects and non-mu-referenced random effects
  saem.par <- .nlmeParamsToEstimate(x, ...)
  muRef.par <-
    setNames(
      paste(x[[1]]$muRefDataFrame$theta, x[[1]]$muRefDataFrame$eta, sep = "+"),
      x[[1]]$muRefDataFrame$theta
    )
  nonMuRef.par <-
    setNames(nm = setdiff(saem.par, x[[1]]$muRefDataFrame$theta))
  all.par <- c(muRef.par, nonMuRef.par)
  as.formula(
    sprintf(
      "DV~.nlmixrNlmeFun(pars=list(%s), id=ID)",
      paste(names(all.par), all.par, sep = "=", collapse = ", ")
    )
  )
}
#attr(rxUiGet.nlmeModel, "desc") <- "nlme formula for nlmixr model"
attr(rxUiGet.nlmeModel, "rstudio") <- DV ~ nlmixr2est::nlmixrNlmeFun(pars = list(), id = ID)

#' @export
rxUiGet.nlmeGradDimnames <- function(x, ...) {
  .estPar <- .nlmeParamsToEstimate(x, ...)
  eval(parse(text = paste0("list(NULL, list(", paste(paste0(.estPar, "=quote(", .estPar, ")"), collapse = ","), "))")))
}


#' The omega blocks a model declares
#'
#' Two etas share a block when `ini()` declares a covariance between them (an
#' off-diagonal `iniDf` row, also one at 0), directly or through other etas of
#' the block.
#'
#' @param iniDf rxode2 `iniDf`
#' @return list of integer vectors of eta indices (`neta1`), one per block,
#'   ordered by their first eta
#' @noRd
.nlmeOmegaBlocks <- function(iniDf) {
  .eta <- iniDf[!is.na(iniDf$neta1), c("neta1", "neta2")]
  .grp <- seq_len(max(.eta$neta1))
  .off <- .eta[.eta$neta1 != .eta$neta2, , drop = FALSE]
  for (.i in seq_len(nrow(.off))) {
    .grp[.grp == .grp[.off$neta1[.i]]] <- .grp[.off$neta2[.i]]
  }
  unname(split(seq_along(.grp), factor(.grp, levels = unique(.grp))))
}

#' nlme `pdMat` for one omega block
#'
#' @param idx eta indices of the block
#' @param omega named omega matrix (initial values)
#' @return `pdDiag` for a single eta, otherwise `pdSymm`
#' @noRd
.nlmePdBlock <- function(idx, omega) {
  .om <- omega[idx, idx, drop = FALSE]
  .form <- stats::as.formula(paste(paste(colnames(.om), collapse = "+"), "~1"))
  if (length(idx) == 1L) {
    return(nlme::pdDiag(value = .om, form = .form))
  }
  .dn <- dimnames(.om)
  .om <- nmNearPD(.om)
  dimnames(.om) <- .dn
  nlme::pdSymm(value = .om, form = .form)
}

#' @export
rxUiGet.nlmePdOmega <- function(x, ...) {
  .ui <- x[[1]]
  .omega <- .ui$omega
  .name <- .nlmeGetNonMuRefNames(dimnames(.omega)[[1]], .ui)
  dimnames(.omega) <- list(.name, .name)
  .blocks <- .nlmeOmegaBlocks(.ui$iniDf)
  if (length(.blocks) == length(.name)) {
    return(nlme::pdDiag(value = .omega, form = as.formula(paste(paste(.name, collapse = "+"), "~1"))))
  }
  if (length(.blocks) == 1L) {
    return(.nlmePdBlock(.blocks[[1]], .omega))
  }
  # only the covariances ini() declares are estimated
  nlme::pdBlocked(lapply(.blocks, .nlmePdBlock, omega = .omega))
}
#attr(rxUiGet.nlmePdOmega, "desc") <- "nlme omega matrix form"

#' @export
rxUiGet.nlmeStart <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .w <- which(!is.na(.iniDf$ntheta) & is.na(.iniDf$err) & !(.iniDf$name %in% .nlmeResidExclude(.ui)))
  setNames(.iniDf$est[.w], .iniDf$name[.w])
}
#attr(rxUiGet.nlmeStart, "desc") <- "nlme starting estimates for fixed effects"
attr(rxUiGet.nlmeStart, "rstudio") <- c(tka = 0.45)


#' @export
rxUiGet.nlmeFixedFormula <- function(x, ...) {
  .start <- rxUiGet.nlmeStart(x, ...)
  as.formula(paste(paste(names(.start), collapse = "+"), "~1"))
}
#attr(rxUiGet.nlmeStart, "desc") <- "nlme starting estimates for fixed effects"
attr(rxUiGet.nlmeFixedFormula, "rstudio") <- tka + tcl ~ 1

#' Fixed residual-error parameters in the form nlme takes them
#'
#' nlme fixes the residual sd `sigma` with `nlmeControl(sigma=)` and the
#' coefficients of its variance function with `fixed=`.  `sd = sigma * (const
#' + |f|^power)` (combined1) cannot hold `add.sd` alone fixed, because `const`
#' is `add.sd / sigma`; that refuses with an error.
#'
#' @param ui rxode2 ui
#' @return list with `sigma` (0 when estimated) and `fixed`, the named list of
#'   fixed variance function coefficients (`const`, `prop`, `power`)
#' @noRd
.nlmeResidFixed <- function(ui) {
  .iniDf <- ui$iniDf
  .fx <- function(e) {
    .w <- which(.iniDf$err == e & .iniDf$fix)
    if (length(.w) == 1L) .iniDf$est[.w] else NULL
  }
  .errType <- ui$predDf$errType
  .add <- .fx("add")
  .ret <- list(sigma = 0, fixed = list())
  if (.errType == "add") {
    .ret$sigma <- if (is.null(.add)) 0 else .add
    return(.ret)
  }
  .pw <- .fx("pow2")
  if (.errType == "prop") {
    .ret$sigma <- if (is.null(.fx("prop"))) 0 else .fx("prop")
    return(.ret)
  }
  if (.errType == "pow") {
    .ret$sigma <- if (is.null(.fx("pow"))) 0 else .fx("pow")
    .ret$fixed <- c(list(), power = .pw)
    return(.ret)
  }
  .addProp <- ui$predDf$addProp
  if (.addProp == "default") {
    .addProp <- rxode2::rxGetControl(ui, "addProp", "combined2")
  }
  if (.addProp == "combined2") {
    # varConstProp: sigma is 1, const and prop are the sds
    .ret$sigma <- 0
    .ret$fixed <- c(list(), const = .add, prop = .fx("prop"))
    return(.ret)
  }
  .s <- if (.errType == "add + prop") .fx("prop") else .fx("pow")
  if (!is.null(.add) && is.null(.s)) {
    stop(
      "nlme cannot fix '",
      .iniDf$name[which(.iniDf$err == "add")],
      "' unless the scale of the other error term is fixed too (combined1); ",
      "fix both, use addProp = \"combined2\", or use est=\"focei\", \"saem\" or \"imp\"",
      call. = FALSE
    )
  }
  .ret$sigma <- if (is.null(.s)) 0 else .s
  .ret$fixed <- c(list(), const = if (!is.null(.add)) .add / .s, power = .pw)
  .ret
}

#' @export
rxUiGet.nlmeWeights <- function(x, ...) {
  .ui <- x[[1]]
  .predDf <- .ui$predDf
  if (length(.predDf$cond) != 1) {
    stop("cannot apply to multiple endpoint models", call. = FALSE)
  }
  if (.predDf$distribution != "norm") {
    stop("nlme not supported for this unexplained error structure", call. = FALSE)
  }
  if (!is.null(.nlmeResidInfo(.ui))) {
    stop("the nlme weights of this residual error depend on the data", call. = FALSE)
  }
  .errType <- .predDf$errType
  .fx <- .nlmeResidFixed(.ui)$fixed
  if (.errType == "prop") {
    return(nlme::varPower(fixed = list(power = 1)))
  } else if (.errType == "pow") {
    return(nlme::varPower(fixed = if (length(.fx) > 0L) .fx))
  } else if (.errType == "add") {
    return(NULL)
  }
  .addProp <- .predDf$addProp
  if (.addProp == "default") {
    .addProp <- rxode2::rxGetControl(.ui, "addProp", "combined2")
  }
  if (.addProp == "combined1") {
    if (.errType == "add + prop") {
      return(nlme::varConstPower(fixed = c(list(power = 1), .fx[names(.fx) != "power"])))
    } else {
      return(nlme::varConstPower(fixed = if (length(.fx) > 0L) .fx))
    }
  } else {
    if (.errType == "add + prop") {
      # sigma is fixed at 1 (.nlmeFitModel()), so start from the ini() sds
      .iniDf <- .ui$iniDf
      .add <- .iniDf$est[which(.iniDf$err == "add")]
      .prop <- .iniDf$est[which(.iniDf$err == "prop")]
      return(nlme::varConstProp(const = .add, prop = .prop, fixed = if (length(.fx) > 0L) .fx))
    } else {
      stop("add+prop combined2 does not support nlme power currently", call. = FALSE)
    }
  }
}
