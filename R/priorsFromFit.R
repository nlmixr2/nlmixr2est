#' Build normal priors for a model from a previous fit
#'
#' Puts a `dnorm(estimate, SE)` prior on each parameter of `ui` that `fit`
#' estimated, so a model can be updated with new data using an earlier fit as
#' informative prior information.  Thetas, residual-error parameters (sigmas) and
#' Omega variances are matched by name within their own family (a
#' residual-error parameter also by its error model and endpoint, a
#' theta or eta also by how it enters the model); Omega
#' covariances, inter-occasion variances and mixture probabilities get no
#' prior.
#'
#' Every prior lives on the coordinate the parameter is estimated on (e.g. the
#' log scale of a log-transformed theta, or the variance of an Omega element),
#' and so do `inflate`, `rse`, `sd` and `value`.  `rse` is relative to the
#' center on that coordinate, the way `fit$parFixedDf` reports `%RSE`.  A model
#' with degrees of freedom on its Omegas (`invWishart()`) takes no imported
#' Omega prior.  Only the methods
#' that accept priors can use the result; a normal prior on an Omega element
#' also needs a method that takes Omega priors.  Give `est` to check that here.
#'
#' @param ui model (function or rxode2 ui) to put the priors on
#' @param fit nlmixr2 fit whose estimates and standard errors supply the priors
#' @param ... must be empty; the remaining arguments are named
#' @param inflate positive number multiplying every standard deviation taken
#'   from the fit's standard errors (`inflate = 2` doubles each of them); a
#'   spread given by `rse` or `sd` is used as is
#' @param exclude names of parameters left without an imported prior
#' @param rse named relative standard errors (fractions, not percents): the
#'   prior keeps its center and its SD becomes `rse * abs(center)`
#' @param sd named prior standard deviations, used as given (e.g. for a prior
#'   centered at 0, where `rse` gives no spread)
#' @param value named new centers: the prior keeps the fit's (inflated)
#'   standard error as its SD unless `rse` or `sd` gives another
#' @param replace when `TRUE`, a prior already in the model (e.g. from an
#'   earlier `priorsFromFit()` call) is replaced wherever `fit` supplies a new
#'   one, and may be overridden; a parameter that gets no new prior, and an
#'   `invWishart()` on the Omegas, keep theirs.  When `FALSE` all are kept
#' @param est optional estimation method (e.g. `"focei"`); when given, the
#'   priors are checked against what that method accepts, so a model it would
#'   refuse fails here rather than at the refit
#' @param verbose when `TRUE`, print the table of applied priors
#' @return the model with the priors, carrying the table of applied priors (one
#'   row per estimated parameter, with its `mean`, `sd`, `prior` and `source`,
#'   one of `"imported"`, `"overridden"`, `"user-written"`, `"excluded"`,
#'   `"no SE"`, `"not in fit"`, `"out of bounds"` or `"omega df"`) in the
#'   attribute `"priorsFromFit"`; a parameter the fit leaves without a prior is
#'   warned about
#' @md
#' @export
#' @author Matthew L. Fidler
#' @examples
#' \donttest{
#' one.cmt <- function() {
#'   ini({
#'     tka <- 0.45; tcl <- 1; tv <- 3.45
#'     eta.ka ~ 0.6
#'     eta.cl ~ 0.3
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka + eta.ka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#' fit <- nlmixr2(one.cmt, nlmixr2data::theo_sd, "focei",
#'                control = foceiControl(print = 0))
#' ui2 <- priorsFromFit(one.cmt, fit, inflate = 2, exclude = "tv",
#'                      rse = c(tcl = 0.5), value = c(eta.cl = 0.1),
#'                      est = "focei")
#' attr(ui2, "priorsFromFit")
#' }
priorsFromFit <- function(
  ui,
  fit,
  ...,
  inflate = 1,
  exclude = NULL,
  rse = NULL,
  sd = NULL,
  value = NULL,
  replace = FALSE,
  est = NULL,
  verbose = TRUE
) {
  if (...length() > 0L) {
    stop("priorsFromFit() arguments after 'fit' must be named", call. = FALSE)
  }
  checkmate::assertNumber(inflate, lower = 0, finite = TRUE)
  if (inflate <= 0) {
    stop("'inflate' must be positive", call. = FALSE)
  }
  checkmate::assertFlag(verbose)
  checkmate::assertFlag(replace)
  if (!is.null(est)) {
    checkmate::assertString(est)
    if (is.null(utils::getS3method("nlmixr2Est", est, optional = TRUE))) {
      stop("unknown estimation method '", est, "'", call. = FALSE)
    }
  }
  if (!inherits(fit, "nlmixr2FitCore")) {
    stop("'fit' must be an nlmixr2 fit", call. = FALSE)
  }
  .ui <- rxode2::.copyUi(rxode2::assertRxUi(ui))
  .iniDf <- .ui$iniDf
  if (!("prior" %in% names(.iniDf))) {
    stop("this rxode2 does not support priors in ini({})", call. = FALSE)
  }
  .fitPar <- .priorsFromFitPars(fit)
  .uiFam <- .priorsFromFitFamily(.ui)
  .key <- .priorsFromFitKey(.ui)
  .w <- which(!is.na(.uiFam) & !.iniDf$fix)
  .inFit <- .key[.w] %in% .fitPar$key
  ## a block prior sits on its block's first diagonal but covers them all
  .prior0 <- .priorsFromFitBlockPrior(.iniDf)
  .iniChk <- .iniDf
  .iniChk$prior <- .prior0
  .over <- .priorsFromFitOverrides(
    exclude,
    rse,
    sd,
    value,
    .iniChk,
    .w[.inFit],
    .priorsFromFitMixProbs(.ui),
    replace
  )
  ## an invWishart() keeps every Omega to itself, replace= or not
  .omegaDf <- .priorsFromFitOmegaDf(.ui) & .uiFam[.w] == "omega"
  .dfOver <- intersect(.iniDf$name[.w[.omegaDf]], c(names(.over$rse), names(.over$sd), names(.over$value)))
  if (length(.dfOver) > 0L) {
    stop(
      "the model's Omega degrees of freedom rule out a normal prior on ",
      paste0("'", .dfOver, "'", collapse = ", "),
      call. = FALSE
    )
  }
  if (any(.omegaDf & is.na(.prior0[.w]))) {
    warning("the model has degrees of freedom on its Omegas, so no Omega prior is imported", call. = FALSE)
  }
  .fp <- .fitPar[match(.key[.w], .fitPar$key), ]
  .tab <- data.frame(
    name = .iniDf$name[.w],
    family = .uiFam[.w],
    source = NA_character_,
    mean = NA_real_,
    sd = NA_real_,
    prior = .prior0[.w],
    stringsAsFactors = FALSE
  )
  .old <- .prior0[.w]
  for (.i in seq_along(.w)) {
    .tab[.i, ] <- if (.omegaDf[.i]) {
      .priorsFromFitLabel(.tab[.i, ], if (is.na(.old[.i])) "omega df" else "user-written")
    } else if (.inFit[.i]) {
      .priorsFromFitRow(.tab[.i, ], if (replace) NA_character_ else .old[.i], .fp[.i, ], .over, inflate)
    } else {
      .priorsFromFitNotInFit(.tab[.i, ], .old[.i])
    }
  }
  .tab <- .priorsFromFitBounds(.tab, .iniDf[.w, ])
  .new <- .tab$source %in% c("imported", "overridden")
  .newAll <- rep(FALSE, nrow(.iniDf))
  .newAll[.w[.new]] <- TRUE
  .priorsFromFitJoint(.iniDf$name, .prior0, .newAll)
  ## replace= swaps a prior only for a new one; any other keeps its own
  .tab$source[!.new & !is.na(.old)] <- "user-written"
  .noSe <- .tab$name[.tab$source == "no SE"]
  .notIn <- .tab$name[.tab$source == "not in fit"]
  if (length(.noSe) > 0L) {
    warning(
      "the fit has no standard error for ",
      paste0("'", .noSe, "'", collapse = ", "),
      ", so no prior",
      call. = FALSE
    )
  }
  if (length(.notIn) > 0L) {
    warning("the fit does not supply ", paste0("'", .notIn, "'", collapse = ", "), ", so no prior", call. = FALSE)
  }
  if (length(.noSe) + length(.notIn) == 0L && !any(.new)) {
    warning("no prior was taken from the fit", call. = FALSE)
  }
  if (any(.new)) {
    .tab$prior[.new] <- sprintf("dnorm(%.15g, %.15g)", .tab$mean[.new], .tab$sd[.new])
    .iniDf$prior[.w[.new]] <- .tab$prior[.new]
    rxode2::ini(.ui) <- .iniDf
  }
  if (!is.null(est)) {
    .env <- new.env(parent = emptyenv())
    .env$ui <- .ui
    class(.env) <- c(est, "nlmixr2Est")
    .nlmixr2AssertPriors(.env)
  }
  if (verbose) {
    message(paste(utils::capture.output(print(.tab, row.names = FALSE)), collapse = "\n"))
  }
  attr(.ui, "priorsFromFit") <- .tab
  .ui
}

#' Family of each ini row: theta, sigma (residual error) or omega
#'
#' Omega covariances get no family: lotri cannot hold a marginal prior on a
#' covariance cell next to priors on its block's variances.  Neither do
#' inter-occasion variances and mixture probabilities, which a fit reports on
#' another coordinate than the one they are estimated on.
#'
#' @param ui rxode2 ui
#' @return character vector, NA for rows of no family
#' @noRd
.priorsFromFitFamily <- function(ui) {
  .iniDf <- ui$iniDf
  .omega <- !is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2 & !.iovOccRows(.iniDf)
  .theta <- !is.na(.iniDf$ntheta) & !(.iniDf$name %in% .priorsFromFitMixProbs(ui))
  ifelse(
    .theta,
    ifelse(is.na(.iniDf$err), "theta", "sigma"),
    ifelse(.omega, "omega", NA_character_)
  )
}

#' Does the model carry degrees of freedom (`invWishart()`) on its Omegas?
#'
#' lotri refuses a normal Omega prior beside them.
#'
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.priorsFromFitOmegaDf <- function(ui) {
  .f <- .nlmixr2RxAssert("testRxUiOmegaDf")
  !is.null(.f) && isTRUE(tryCatch(.f(ui), error = function(e) FALSE))
}

#' The mixture probabilities of a ui
#'
#' @param ui rxode2 ui
#' @return character vector of theta names
#' @noRd
.priorsFromFitMixProbs <- function(ui) {
  .mp <- tryCatch(ui$mixProbs, error = function(e) NULL)
  as.character(unlist(.mp))
}

#' Matching key of each ini row
#'
#' A residual-error parameter matches only one with the same error model on
#' the same endpoint (error type, transform, `var()` and add/prop combination),
#' and a mu-referenced theta or eta only one entering its parameter the same
#' way (including the bounds of `expit()`/`logit()`) with the same mu-reference
#' partner and covariates; a theta or eta also needs the same model lines
#' using it (so even a harmless extra use drops the match, while a change to
#' how a derived variable is used further down is not seen); a residual-error
#' parameter also needs the same transform bounds and fixed error-model
#' parameters.
#'
#' @param ui rxode2 ui
#' @return character vector
#' @noRd
.priorsFromFitKey <- function(ui) {
  .iniDf <- ui$iniDf
  .fam <- .priorsFromFitFamily(ui)
  .sigma <- !is.na(.fam) & .fam == "sigma"
  .mu <- !is.na(.fam) & .fam %in% c("theta", "omega")
  .err <- if (any(.sigma)) .priorsFromFitErrKey(ui) else ""
  .mk <- paste(.priorsFromFitMuKey(ui), .priorsFromFitLineKey(ui))
  paste(.fam, .iniDf$name, ifelse(.sigma, .err, ""), ifelse(.mu, .mk, ""))
}

#' Error-model part of the matching key
#'
#' The endpoint's error type, transform and its bounds, `var()`, add/prop
#' combination, and every fixed parameter of its error model (e.g. a
#' literal `boxCox()` lambda).
#'
#' @param ui rxode2 ui
#' @return character vector, one per ini row
#' @noRd
.priorsFromFitErrKey <- function(ui) {
  .iniDf <- ui$iniDf
  .err <- paste(.iniDf$err, .iniDf$condition)
  .pd <- ui$predDf
  if (is.data.frame(.pd)) {
    .cols <- c("transform", "errType", "errTypeF", "addProp", "variance", "distribution", "trLow", "trHi")
    .cols <- intersect(.cols, names(.pd))
    .pdKey <- do.call(paste, lapply(.cols, function(c) as.character(.pd[[c]])))
    .err <- paste(.err, .pdKey[match(.iniDf$condition, .pd$cond)])
  }
  .fixErr <- !is.na(.iniDf$err) & .iniDf$fix
  .fixKey <- vapply(
    .iniDf$condition,
    function(cnd) {
      .r <- which(.fixErr & .iniDf$condition %in% cnd)
      paste(paste0(.iniDf$err[.r], "=", .iniDf$est[.r]), collapse = ",")
    },
    character(1),
    USE.NAMES = FALSE
  )
  paste(.err, .fixKey)
}

#' Model lines that use each parameter
#'
#' A theta or eta means the same thing in two models only if the lines using
#' it are the same (e.g. a covariate centered as `log(WT/70)` moves the
#' intercept).
#'
#' @param ui rxode2 ui
#' @return character vector, one per ini row
#' @noRd
.priorsFromFitLineKey <- function(ui) {
  .lines <- tryCatch(ui$lstExpr, error = function(e) list())
  .iov <- ui$iniDf$name[.iovOccRows(ui$iniDf)]
  .lines <- lapply(.lines, .priorsFromFitDropTerms, drop = .iov)
  .txt <- vapply(.lines, function(x) paste(deparse(x), collapse = ""), character(1))
  .vars <- lapply(.lines, all.vars)
  vapply(
    ui$iniDf$name,
    function(n) paste(.txt[vapply(.vars, function(v) n %in% v, logical(1))], collapse = ";"),
    character(1),
    USE.NAMES = FALSE
  )
}

#' Drop inter-occasion terms (`+ iov`, `* exp(iov)`)
#'
#' Inter-occasion etas do not change what the other parameters on a line mean.
#'
#' @param x expression
#' @param drop symbol names to drop where added
#' @return the expression without them
#' @noRd
.priorsFromFitDropTerms <- function(x, drop) {
  if (!is.call(x) || length(drop) == 0L) {
    return(x)
  }
  .args <- lapply(as.list(x)[-1], .priorsFromFitDropTerms, drop = drop)
  .op <- if (identical(x[[1]], quote(`+`))) {
    "+"
  } else if (identical(x[[1]], quote(`*`))) {
    "*"
  } else {
    ""
  }
  if (nzchar(.op) && length(.args) == 2L) {
    .isDrop <- vapply(.args, .priorsFromFitIsDrop, logical(1), drop = drop, op = .op)
    if (.isDrop[2]) {
      return(.args[[1]])
    }
    if (.isDrop[1]) {
      return(.args[[2]])
    }
  }
  as.call(c(x[[1]], .args))
}

#' Is this term an inter-occasion eta (`+ iov`) or its factor (`* exp(iov)`)?
#'
#' @param a term
#' @param drop eta names
#' @param op the operator joining it: `"+"` or `"*"`
#' @return logical
#' @noRd
.priorsFromFitIsDrop <- function(a, drop, op) {
  if (op == "*") {
    return(is.call(a) && identical(a[[1]], quote(exp)) && length(a) == 2L && .priorsFromFitIsDrop(a[[2]], drop, "+"))
  }
  is.name(a) && as.character(a) %in% drop
}

#' Mu-reference part of the matching key
#'
#' How the theta or eta enters its parameter (with `expit()`/`logit()`
#' bounds), its mu-reference partner and the theta's mu-referenced covariates.
#'
#' @param ui rxode2 ui
#' @return character vector, one per ini row
#' @noRd
.priorsFromFitMuKey <- function(ui) {
  .nm <- ui$iniDf$name
  .cur <- tryCatch(ui$muRefCurEval, error = function(e) NULL)
  .ev <- if (is.data.frame(.cur)) {
    .m <- match(.nm, .cur$parameter)
    paste(.cur$curEval[.m], .cur$low[.m], .cur$hi[.m])
  } else {
    NA_character_
  }
  .mrd <- tryCatch(ui$muRefDataFrame, error = function(e) NULL)
  .cov <- tryCatch(ui$muRefCovariateDataFrame, error = function(e) NULL)
  .with <- function(df, a, b, n) {
    if (!is.data.frame(df) || nrow(df) == 0L) {
      return("")
    }
    paste(sort(df[[b]][df[[a]] == n]), collapse = ",")
  }
  .partner <- vapply(
    .nm,
    function(n) {
      paste(
        .with(.mrd, "theta", "eta", n),
        .with(.mrd, "eta", "theta", n),
        .with(.cov, "theta", "covariate", n),
        .with(.cov, "covariateParameter", "covariate", n),
        .with(.cov, "covariateParameter", "theta", n)
      )
    },
    character(1),
    USE.NAMES = FALSE
  )
  paste(.ev, .partner)
}

#' The estimates and standard errors a fit supplies
#'
#' The SE of an Omega variance comes from the full covariance's `om.<eta>`
#' row; a parameter without a finite positive SE gets `NA`.
#'
#' @param fit nlmixr2 fit
#' @return data frame with name, key, est and se
#' @noRd
.priorsFromFitPars <- function(fit) {
  .ui <- fit$finalUi
  .df <- .ui$iniDf
  .fam <- .priorsFromFitFamily(.ui)
  .key <- .priorsFromFitKey(.ui)
  .keep <- !is.na(.fam) & !.df$fix
  .df <- .df[.keep, ]
  .fam <- .fam[.keep]
  .key <- .key[.keep]
  .cov <- fit$cov
  .se <- if (is.matrix(.cov) && !is.null(rownames(.cov))) {
    stats::setNames(sqrt(pmax(diag(.cov), 0)), rownames(.cov))
  } else {
    numeric(0)
  }
  .seOut <- unname(.se[ifelse(.fam == "omega", paste0("om.", .df$name), .df$name)])
  .seOut[!is.finite(.seOut) | .seOut <= 0] <- NA_real_
  .noSe <- is.na(.seOut) & .fam != "omega"
  if (any(.noSe) && is.data.frame(fit$parFixedDf) && "SE" %in% names(fit$parFixedDf)) {
    .pf <- suppressWarnings(as.numeric(fit$parFixedDf[.df$name[.noSe], "SE"]))
    .seOut[.noSe] <- ifelse(is.finite(.pf) & .pf > 0, .pf, NA_real_)
  }
  data.frame(
    name = .df$name,
    key = .key,
    est = .df$est,
    se = .seOut,
    stringsAsFactors = FALSE
  )
}

#' Check the per-parameter overrides
#'
#' @param exclude,rse,sd,value the overrides
#' @param iniDf ui iniDf
#' @param w rows of `iniDf` the fit supplies
#' @param mixProbs names of the mixture probabilities
#' @param replace whether an override may replace a prior in the model
#' @return list of the checked overrides
#' @noRd
.priorsFromFitOverrides <- function(exclude, rse, sd, value, iniDf, w, mixProbs, replace = FALSE) {
  if (!is.null(exclude)) {
    checkmate::assertCharacter(exclude, any.missing = FALSE, unique = TRUE)
  }
  .named <- function(x, what) {
    if (is.null(x)) {
      return(stats::setNames(numeric(0), character(0)))
    }
    checkmate::assertNumeric(x, any.missing = FALSE, finite = TRUE, names = "unique", .var.name = what)
    x
  }
  rse <- .named(rse, "rse")
  sd <- .named(sd, "sd")
  value <- .named(value, "value")
  if (any(rse <= 0)) {
    stop("'rse' must be positive", call. = FALSE)
  }
  if (any(sd <= 0)) {
    stop("'sd' must be positive", call. = FALSE)
  }
  .spread <- intersect(names(rse), names(sd))
  if (length(.spread) > 0L) {
    stop("parameter(s) given both 'rse' and 'sd': ", paste0("'", .spread, "'", collapse = ", "), call. = FALSE)
  }
  .all <- c(exclude, names(rse), names(sd), names(value))
  .unknown <- setdiff(.all, iniDf$name)
  if (length(.unknown) > 0L) {
    stop("unknown parameter(s): ", paste0("'", .unknown, "'", collapse = ", "), call. = FALSE)
  }
  .offDiag <- intersect(.all, iniDf$name[!is.na(iniDf$neta1) & iniDf$neta1 != iniDf$neta2])
  if (length(.offDiag) > 0L) {
    stop("an Omega covariance cannot take a prior here: ", paste0("'", .offDiag, "'", collapse = ", "), call. = FALSE)
  }
  .iov <- intersect(.all, iniDf$name[.iovOccRows(iniDf)])
  if (length(.iov) > 0L) {
    stop(
      "an inter-occasion variance cannot take a prior here: ",
      paste0("'", .iov, "'", collapse = ", "),
      call. = FALSE
    )
  }
  .mix <- intersect(.all, mixProbs)
  if (length(.mix) > 0L) {
    stop("a mixture probability cannot take a prior here: ", paste0("'", .mix, "'", collapse = ", "), call. = FALSE)
  }
  .fixed <- intersect(.all, iniDf$name[iniDf$fix])
  if (length(.fixed) > 0L) {
    stop("fixed parameter(s) cannot take a prior: ", paste0("'", .fixed, "'", collapse = ", "), call. = FALSE)
  }
  .noFit <- setdiff(.all, iniDf$name[w])
  if (length(.noFit) > 0L) {
    stop("the fit does not supply ", paste0("'", .noFit, "'", collapse = ", "), call. = FALSE)
  }
  .both <- intersect(exclude, c(names(rse), names(sd), names(value)))
  if (length(.both) > 0L) {
    stop("parameter(s) both excluded and overridden: ", paste0("'", .both, "'", collapse = ", "), call. = FALSE)
  }
  .user <- intersect(c(names(rse), names(sd), names(value)), iniDf$name[!is.na(iniDf$prior)])
  if (length(.user) > 0L && !replace) {
    stop(
      "parameter(s) already have a prior in the model: ",
      paste0("'", .user, "'", collapse = ", "),
      call. = FALSE
    )
  }
  .i <- match(names(value), iniDf$name)
  .lo <- ifelse(is.na(iniDf$neta1[.i]), iniDf$lower[.i], 0)
  .out <- names(value)[value <= .lo | value >= iniDf$upper[.i]]
  if (length(.out) > 0L) {
    stop("'value' is outside the bounds of ", paste0("'", .out, "'", collapse = ", "), call. = FALSE)
  }
  list(exclude = exclude, rse = rse, sd = sd, value = value)
}

#' Spread each Omega block prior over its block's variances
#'
#' rxode2 keeps a block prior (`multiNormal()` over an Omega block) on the
#' block's first diagonal only.
#'
#' @param iniDf ui iniDf
#' @return the prior column, with each block prior on every diagonal it covers
#' @noRd
.priorsFromFitBlockPrior <- function(iniDf) {
  .prior <- iniDf$prior
  .diag <- which(!is.na(iniDf$neta1) & iniDf$neta1 == iniDf$neta2)
  .off <- which(!is.na(iniDf$neta1) & iniDf$neta1 != iniDf$neta2)
  .grp <- stats::setNames(iniDf$neta1[.diag], iniDf$neta1[.diag])
  for (.r in .off) {
    .a <- .grp[[as.character(iniDf$neta1[.r])]]
    .b <- .grp[[as.character(iniDf$neta2[.r])]]
    .grp[.grp == max(.a, .b)] <- min(.a, .b)
  }
  for (.d in .diag[grepl("^\\s*multi", .prior[.diag])]) {
    .blk <- .diag[.grp[as.character(iniDf$neta1[.diag])] == .grp[[as.character(iniDf$neta1[.d])]]]
    .prior[.blk[is.na(.prior[.blk])]] <- .prior[.d]
  }
  .prior
}

#' Refuse replacing only part of a joint prior
#'
#' rxode2 stores a joint prior (`multiNormal()`) on each row it covers, so it
#' is replaced whole or not at all.
#'
#' @param name parameter names
#' @param old their priors before the call
#' @param new which of them get a new prior
#' @return nothing; called for the error
#' @noRd
.priorsFromFitJoint <- function(name, old, new) {
  .shared <- !is.na(old) & grepl("^\\s*multi", old)
  for (.p in unique(old[.shared])) {
    .in <- which(old == .p)
    if (any(new[.in]) && !all(new[.in])) {
      stop(
        "the joint prior on ",
        paste0("'", name[.in], "'", collapse = ", "),
        " cannot be replaced in part; replace or exclude all of it",
        call. = FALSE
      )
    }
  }
  invisible()
}

#' Label a table row that gets no prior
#'
#' @param row one-row table
#' @param source its source label
#' @return the row
#' @noRd
.priorsFromFitLabel <- function(row, source) {
  row$source <- source
  row
}

#' Drop a prior whose center lies outside its parameter's bounds
#'
#' The fit's own estimate need not lie inside the bounds of the new model.
#'
#' @param tab table of priors
#' @param iniDf ini rows of `tab`, in its order
#' @return the table, out-of-bounds rows relabeled `"out of bounds"`
#' @noRd
.priorsFromFitBounds <- function(tab, iniDf) {
  .lo <- ifelse(is.na(iniDf$neta1), iniDf$lower, 0)
  .out <- tab$source %in% c("imported", "overridden") & (tab$mean <= .lo | tab$mean >= iniDf$upper)
  if (any(.out)) {
    warning(
      "the fit's estimate is outside the bounds of ",
      paste0("'", tab$name[.out], "'", collapse = ", "),
      ", so no prior",
      call. = FALSE
    )
    tab$source[.out] <- "out of bounds"
    tab$mean[.out] <- NA_real_
    tab$sd[.out] <- NA_real_
  }
  tab
}

#' Table row of a parameter the fit does not supply
#'
#' @param row one-row table to fill in
#' @param prior the model's own prior for the parameter (or NA)
#' @return the filled-in row
#' @noRd
.priorsFromFitNotInFit <- function(row, prior) {
  row$source <- if (is.na(prior)) "not in fit" else "user-written"
  row
}

#' Work out the prior of one parameter
#'
#' @param row one-row table to fill in
#' @param prior the model's own prior for the parameter (or NA)
#' @param fp one-row data frame of what the fit supplies
#' @param over checked overrides
#' @param inflate SD multiplier for spreads taken from the fit
#' @return the filled-in row
#' @noRd
.priorsFromFitRow <- function(row, prior, fp, over, inflate) {
  .nm <- row$name
  if (!is.na(prior)) {
    row$source <- "user-written"
    return(row)
  }
  if (.nm %in% over$exclude) {
    row$source <- "excluded"
    return(row)
  }
  .hasRse <- .nm %in% names(over$rse)
  .hasSd <- .nm %in% names(over$sd)
  .hasValue <- .nm %in% names(over$value)
  .mean <- if (.hasValue) over$value[[.nm]] else fp$est
  if (.hasSd) {
    .sd <- over$sd[[.nm]]
  } else if (.hasRse) {
    .sd <- over$rse[[.nm]] * abs(.mean)
  } else if (is.na(fp$se)) {
    if (.hasValue) {
      stop("the fit has no standard error for '", .nm, "'; give it an 'sd'", call. = FALSE)
    }
    row$source <- "no SE"
    return(row)
  } else {
    .sd <- inflate * fp$se
  }
  if (.sd <= 0) {
    stop("'rse' gives '", .nm, "' no spread at a center of 0; give it an 'sd'", call. = FALSE)
  }
  row$source <- if (.hasRse || .hasSd || .hasValue) "overridden" else "imported"
  row$mean <- .mean
  row$sd <- .sd
  row
}
