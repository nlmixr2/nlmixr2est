#' Back-transform a literally-fixed theta value for the $parFixed table
#'
#' Literally-fixed thetas are re-inserted into $popDf after the C++/inner step,
#' so they never pass through its back-transform.  Apply the same default rule
#' here from the mu-ref `curEval` (exp/expit/probitInv).  A user-specified
#' `backTransform`, `muRefExtra` parameters (e.g. `exp(tv + eta + 2)`), and
#' covariate coefficients are left on the natural scale -- the user
#' back-transform is applied later by `.updateParFixedApplyManualBacktransformations`.
#' @noRd
.updateParFixedBackTransformFixed <- function(ui, name, value) {
  .iniDf <- ui$iniDf
  .w <- which(.iniDf$name == name)
  if (length(.w) == 1L && !is.na(.iniDf$backTransform[.w])) {
    return(value)
  }
  if (name %in% ui$muRefExtra$parameter) {
    return(value)
  }
  if (name %in% ui$muRefCovariateDataFrame$covariateParameter) {
    return(value)
  }
  .updateParFixedBackTransformDefault(ui, name, value)
}

#' The back-transform of a theta from its mu-referenced `curEval`
#' (exp/expit/probitInv), the rule the C++ parameter table applies to every
#' estimated theta (`.iterPrintXParFromUi()`)
#'
#' @inheritParams .updateParFixedBackTransformFixed
#' @return `value` back-transformed
#' @noRd
.updateParFixedBackTransformDefault <- function(ui, name, value) {
  .m <- ui$muRefCurEval
  .w <- which(.m$parameter == name)
  if (length(.w) == 1L) {
    .ce <- .m$curEval[.w]
    if (isTRUE(.ce == "exp")) {
      return(exp(value))
    }
    if (isTRUE(.ce == "expit")) {
      return(rxode2::expit(value, .m$low[.w], .m$hi[.w]))
    }
    if (isTRUE(.ce == "probitInv")) return(rxode2::probitInv(value, .m$low[.w], .m$hi[.w]))
  }
  value
}
#' Get the parameter label and apply to parameter dataset
#'
#' @param popDf data.frame of parameter estimates
#' @param iniDf The ini data.frame from the rxUi object
#' @return `popDf` with a "Parameter" column added if labels are present
#' @author Matthew L. Fidler
#' @noRd
.updateParFixedAddParameterLabel <- function(popDf, iniDf) {
  .lab <- paste(iniDf$label[!is.na(iniDf$ntheta)])
  .lab[.lab == "NA"] <- ""
  .lab <- gsub(" *$", "", gsub("^ *", "", .lab))
  if (!all(.lab == "")) {
    popDf <- data.frame(Parameter = .lab, popDf, check.names = FALSE)
  }
  popDf
}
#' Apply the manual translation for only one item
#'
#' @param theta The current parameter name as a character string
#' @inheritParams .updateParFixedApplyManualBacktransformations
#' @returns popDf with back-transform and CIs updated for `theta`
#' @keywords internal
#' @author Matthew L. Fidler
#' @noRd
.updateParFixedApplyManualBacktransformationsI <- function(theta, popDf, btFun, ci, btEnv) {
  .qn <- qnorm(1.0 - (1 - ci) / 2)
  .bfun <- NULL
  if (!is.na(btFun)) {
    .bfun <- try(get(btFun, envir = btEnv, mode = "function"), silent = TRUE)
    if (inherits(.bfun, "try-error")) {
      warning(
        "unknown function '",
        btFun,
        "' for manual backtransform, revert to nlmixr2 back-transformation detection for, '",
        theta,
        "'",
        call. = FALSE
      )
      .bfun <- NULL
    }
  }
  if (!is.null(.bfun)) {
    .est <- popDf[theta, "Estimate"]
    .se <- popDf[theta, "SE"]
    popDf[theta, "Back-transformed"] <- .bfun(.est)
    if (!is.na(.se)) {
      popDf[theta, "CI Lower"] <- .bfun(.est - .se * .qn)
      popDf[theta, "CI Upper"] <- .bfun(.est + .se * .qn)
    }
  }
  popDf
}

#'  This applies the manually specified back-transformations
#'
#' @param popDf data.frame of parameter estimates
#' @param iniDf The ini data.frame from the rxUi object
#' @param ci The confidence-interval level
#' @param env The environment to find back-transform functions
#' @returns `popDf` with back-transform and CIs updated
#' @author Matthew L. Fidler
#' @noRd
.updateParFixedApplyManualBacktransformations <- function(popDf, iniDf, ci, btEnv) {
  if (nrow(popDf) == 0) {
    return(popDf)
  }
  btFun <-
    stats::setNames(
      iniDf$backTransform[!is.na(iniDf$ntheta)],
      iniDf$name[!is.na(iniDf$ntheta)]
    )
  for (currentTheta in rownames(popDf)) {
    if (currentTheta %in% names(btFun)) {
      popDf <-
        .updateParFixedApplyManualBacktransformationsI(
          theta = currentTheta,
          popDf = popDf,
          btFun = btFun[[currentTheta]],
          ci = ci,
          btEnv = btEnv
        )
    }
  }
  popDf
}

#' Format BSV/IOV CV% or SD values for the parameter table
#'
#' Values at or above `bound` (after rounding) switch to scientific notation;
#' `format = "fg"` never does, so a huge log-normal CV% would print every digit.
#'
#' @param x numeric values
#' @param sigdig number of significant digits
#' @param bound absolute value from which scientific notation is used
#' @return character vector
#' @noRd
.formatBsvChar <- function(x, sigdig, bound = 1e6) {
  .x <- signif(x, digits = sigdig)
  .ret <- formatC(.x, digits = sigdig, format = "fg", flag = "#")
  .big <- is.finite(.x) & abs(.x) >= bound
  if (any(.big)) {
    .ret[.big] <- formatC(.x[.big], digits = sigdig, format = "g", flag = "#")
  }
  .ret
}

#' This gets the CV/SD for a single ETA
#'
#' @param .eta Eta Name
#' @param .env Environment where the indicators of `.sdOnly`, `.cvOnly` are stored so the column
#'   name can be changed to match the data
#' @param .ome Omega fixed vector
#' @param .muRefCurEval The current mu ref evaluation.  This determines if the ETA is logit normal
#'   and %CV should be calculated.
#' @param .sigdig is the number of significant digits used in the evaluation
#' @return Data frame row with ch= the character representation and v is the vector representation of the CV or sd
#' @author Matthew L. Fidler and Bill Denney
#' @noRd
.updateParFixedGetEtaRow <- function(.eta, .env, .ome, .omegaFix, .muRefCurEval, .sigdig) {
  # Every return is a one-row data.frame with a character `ch` and a numeric
  # `v`.  .updateParFixedAddBsv() rbinds these rows and takes the `v` column, so
  # a return of a different shape or type there coerces the whole BSV column --
  # a character scalar turns the numeric values into full-precision strings
  # (e.g. "22.6896152419656") and the empty ones into "<NA>".
  if (is.null(.ome)) {
    # This can happen if there are no BSV parameters in a model
    return(data.frame(ch = "", v = NA_real_))
  } else if (!(.eta %in% rownames(.ome))) {
    # This can happen if .eta is a fixed BSV parameter
    return(data.frame(ch = "", v = NA_real_))
  }
  .v <- .ome[.eta, .eta]
  .w <- which(.muRefCurEval$parameter == .eta)
  if (length(.w) == 1L && .muRefCurEval$curEval[.w] == "exp") {
    assign(".sdOnly", FALSE, envir = .env)
    .valNumber <- sqrt(exp(.v) - 1) * 100
    .valCharPrep <- .valNumber
  } else {
    assign(".cvOnly", FALSE, envir = .env)
    .valNumber <- sqrt(.v)
    .valCharPrep <- sqrt(.v)
  }
  if (.eta %in% names(.omegaFix) && .omegaFix[.eta]) {
    .charPrefix <- "fix("
    .charSuffix <- ")"
  } else {
    .charPrefix <- ""
    .charSuffix <- ""
  }
  .valChar <- .formatBsvChar(.valCharPrep, .sigdig)
  data.frame(
    ch = paste0(.charPrefix, .valChar, .charSuffix),
    v = .valNumber
  )
}

#' The name of each eta in a BSV correlation row
#'
#' An eta is named by its theta only when that theta and that eta each have
#' exactly one `muRefDataFrame` row (`.updateParFixedAddBsv()` checks only the
#' theta); otherwise by its own name.  Two etas can then never share a name.
#'
#' @param eta eta names
#' @param muRefDataFrame `ui$muRefDataFrame`
#' @return character vector, one name per eta
#' @noRd
.updateParFixedBsvCorLabel <- function(eta, muRefDataFrame) {
  .theta <- as.character(muRefDataFrame$theta)
  .eta <- as.character(muRefDataFrame$eta)
  .one <- !(.theta %in% .theta[duplicated(.theta)]) & !(.eta %in% .eta[duplicated(.eta)])
  .lab <- .theta[.one][match(eta, .eta[.one])]
  ifelse(is.na(.lab), eta, .lab)
}

#' The `ini` data.frame whose covariances are reported as BSV correlations
#'
#' The model as estimated (`iniDf0`) when the fit carries it: a method whose
#' ui was rebuilt from its estimated omega has lost any covariance estimated
#' at exactly zero, as `lotri` drops zero off-diagonals.
#'
#' @param ret fit environment
#' @param ui the ui `.updateParFixed()` reports
#' @return data.frame
#' @noRd
.updateParFixedBsvCorIni <- function(ret, ui) {
  # `ret$iniDf0` would dispatch to nmObjGet; iniDf0 can also be a compressed ui
  .ini0 <- get0("iniDf0", envir = ret, inherits = FALSE)
  if (is.data.frame(.ini0)) {
    return(.ini0)
  }
  ui$iniDf
}

#' The subject-level correlations of a fit's omega, one per estimated covariance
#'
#' A pair is reported for every off-diagonal subject-level `ini()` row, even
#' when its estimate is zero; the zeros between separate blocks have no row.
#' A fixed covariance is the `ini()` value, so a fixed zero stays zero after
#' the fit's omega is repaired; the variances are always the fit's.
#'
#' @param iniDf the `ini` data.frame whose covariances are reported
#'   (`.updateParFixedBsvCorIni()`)
#' @param omega the fit's omega matrix, or the per-level list of an IOV fit
#' @param muRefDataFrame `ui$muRefDataFrame`, naming the etas
#'   (`.updateParFixedBsvCorLabel()`)
#' @param exclude etas left out (the occasion etas of the IOV rewrite)
#' @return data.frame with the row `name` (`bsvcorr(A,B)`), its `label`
#'   (`BSV correlation between A and B`), the correlation `cor` (`NA` when an
#'   eta is absent from `omega` or has no variance) and whether the covariance
#'   is `fix`ed, ordered by the omega position of the first eta, then of the
#'   second
#' @noRd
.updateParFixedBsvCor <- function(iniDf, omega, muRefDataFrame, exclude = character(0)) {
  .ret <- data.frame(name = character(0), label = character(0), cor = numeric(0), fix = logical(0))
  if (is.null(omega) || is.null(iniDf)) {
    return(.ret)
  }
  .etaDf <- as.data.frame(iniDf)
  .etaDf <- .etaDf[!is.na(.etaDf$neta1), , drop = FALSE]
  .diag <- .etaDf[.etaDf$neta1 == .etaDf$neta2, , drop = FALSE]
  .off <- .etaDf[.etaDf$neta1 != .etaDf$neta2, , drop = FALSE]
  # a repeated (same()) block's condition is "id:same:<master>"
  .off <- .off[lotri::lotriBaseCondition(.off$condition) %in% "id", , drop = FALSE]
  .first <- pmin(.off$neta1, .off$neta2)
  .second <- pmax(.off$neta1, .off$neta2)
  .a <- .diag$name[match(.first, .diag$neta1)]
  .b <- .diag$name[match(.second, .diag$neta1)]
  .keep <- !(.a %in% exclude | .b %in% exclude)
  if (!any(.keep)) {
    return(.ret)
  }
  .ord <- order(.first[.keep], .second[.keep])
  .a <- .a[.keep][.ord]
  .b <- .b[.keep][.ord]
  .fix <- .off$fix[.keep][.ord] %in% TRUE
  .cov <- .off$est[.keep][.ord]
  .om <- .omegaMatrix(omega)
  .dn <- dimnames(.om)[[1]]
  .ia <- match(.a, .dn)
  .ib <- match(.b, .dn)
  .have <- !is.na(.ia) & !is.na(.ib)
  .cov[!.fix & .have] <- .om[cbind(.ia, .ib)[!.fix & .have, , drop = FALSE]]
  .var <- diag(.om)[.ia[.have]] * diag(.om)[.ib[.have]]
  .cor <- rep(NA_real_, length(.a))
  .cor[.have] <- .cov[.have] / sqrt(pmax(.var, 0))
  # an eta without variance has no correlation (x / 0)
  .cor[!is.finite(.cor)] <- NA_real_
  .lab <- .updateParFixedBsvCorLabel(c(.a, .b), muRefDataFrame)
  .n <- length(.a)
  .labA <- .lab[seq_len(.n)]
  .labB <- .lab[.n + seq_len(.n)]
  data.frame(
    name = paste0("bsvcorr(", .labA, ",", .labB, ")"),
    label = paste0("BSV correlation between ", .labA, " and ", .labB),
    cor = .cor,
    fix = .fix
  )
}

#' Add the between-subject variability column to the popDf data.frame (mu-ref and non-mu-ref ETAs)
#'
#' The correlation of each estimated covariance is appended as a final row
#' (`.updateParFixedBsvCor()`), its value in the BSV column.
#'
#' @param popDf data.frame of parameter estimates (numeric)
#' @param iniDf The `ini` data.frame from the rxUi object
#' @param omega The omega matrix
#' @param .sigdig Number of significant digits for the character representation
#' @param .muRefDataFrame `.ui$muRefDataFrame`
#' @param .muRefCurEval `.ui$muRefCurEval`
#' @param exclude etas whose correlations are not reported
#' @param corIniDf the `ini` data.frame whose covariances are reported
#'   (`.updateParFixedBsvCorIni()`)
#' @returns A list with `popDf` (BSV column and non-mu-referenced ETA and
#'   correlation rows appended) and `bsvFixedNames` (row names whose BSV is
#'   fixed)
#' @author Matthew L. Fidler
#' @noRd
.updateParFixedAddBsv <- function(
  popDf,
  iniDf,
  omega,
  .sigdig,
  .muRefDataFrame,
  .muRefCurEval,
  exclude = character(0),
  corIniDf = iniDf
) {
  .omegaFix <- as.data.frame(iniDf)
  .omegaFix <- .omegaFix[is.na(.omegaFix$ntheta), ]
  .omegaFix <- setNames(.omegaFix$fix, paste(.omegaFix$name))

  .env <- new.env(parent = emptyenv())
  .env$.cvOnly <- TRUE
  .env$.sdOnly <- TRUE
  .env$.muRefVars <- NULL
  .env$.bsvFixedNames <- character()
  .cvp <- lapply(row.names(popDf), function(x) {
    .w <- which(.muRefDataFrame$theta == x)
    if (length(.w) != 1) {
      return(data.frame(ch = " ", v = NA_real_))
    }
    .eta <- .muRefDataFrame$eta[.w]
    assign(".muRefVars", c(.env$.muRefVars, .eta), envir = .env)
    # an eta the fit's omega leaves out (a variance fixed at zero is dropped
    # before estimation) has an empty cell, not "fix()"
    if (.eta %in% names(.omegaFix) && isTRUE(.omegaFix[[.eta]]) && .eta %in% rownames(omega)) {
      .env$.bsvFixedNames <- c(.env$.bsvFixedNames, x)
    }
    .updateParFixedGetEtaRow(.eta, .env, omega, .omegaFix, .muRefCurEval, .sigdig)
  })
  .cvp <- do.call("rbind", .cvp)
  .nonMuRef <- setdiff(dimnames(omega)[[1]], .env$.muRefVars)
  popDf2 <- data.frame()
  if (length(.nonMuRef) > 0) {
    popDf2 <- as.data.frame(lapply(names(popDf), function(x) {
      rep(NA_real_, length(.nonMuRef))
    }))
    names(popDf2) <- names(popDf)
    row.names(popDf2) <- .nonMuRef
  }
  popDf <- data.frame(popDf, "BSD" = .cvp$v, check.names = FALSE)
  if (length(.nonMuRef) > 0) {
    .cvp <- lapply(row.names(popDf2), function(x) {
      if (x %in% names(.omegaFix) && isTRUE(.omegaFix[[x]])) {
        .env$.bsvFixedNames <- c(.env$.bsvFixedNames, x)
      }
      .updateParFixedGetEtaRow(x, .env, omega, .omegaFix, .muRefCurEval, .sigdig)
    })
    .cvp <- do.call("rbind", .cvp)
    popDf2 <- data.frame(popDf2, "BSD" = .cvp$v, check.names = FALSE)
    popDf <- rbind(popDf, popDf2)
  }
  .w <- which(names(popDf) == "BSD")
  if (length(.w) == 1) {
    names(popDf)[.w] <- ifelse(.env$.sdOnly, "BSV(SD)", ifelse(.env$.cvOnly, "BSV(CV%)", "BSV(CV% or SD)"))
  }
  .cor <- .updateParFixedBsvCor(corIniDf, omega, .muRefDataFrame, exclude)
  if (nrow(.cor) > 0L) {
    # NA rows of popDf's own column types, so a character label column stays
    # one; unnamed, as a named column would give these rows NA names
    .corDf <- popDf[rep(NA_integer_, nrow(.cor)), , drop = FALSE]
    .corDf[] <- lapply(.corDf, unname)
    row.names(.corDf) <- .cor$name
    .corDf[[.w]] <- .cor$cor
    # a model with labels describes the row; without them the name shows alone
    if ("Parameter" %in% names(.corDf)) {
      .corDf$Parameter <- .cor$label
    }
    popDf <- rbind(popDf, .corDf)
    # an absent eta's empty cell is not wrapped as "fix()"
    .env$.bsvFixedNames <- c(.env$.bsvFixedNames, .cor$name[.cor$fix & !is.na(.cor$cor)])
  }
  list(popDf = popDf, bsvFixedNames = .env$.bsvFixedNames)
}

#' Add the Shrink(SD)% column to the popDf data.frame
#'
#' @param popDf data.frame of parameter estimates
#' @param shrink Shrinkage matrix (`.ret$shrink`)
#' @param ui The rxode2 ui environment
#' @returns `popDf` with a `Shrink(SD)%` column appended
#' @author Matthew L. Fidler
#' @noRd
.updateParFixedAddShrinkage <- function(popDf, shrink, ui) {
  .errs <- as.data.frame(ui$ini)
  .errs <- paste(.errs[which(!is.na(.errs$err)), "name"])
  .muRefDataFrame <- ui$muRefDataFrame
  .sh <- lapply(row.names(popDf), function(x) {
    .w <- which(.muRefDataFrame$theta == x)
    if (length(.w) != 1) {
      .w <- which(names(shrink) == x)
      if (length(.w) != 1) {
        if (any(x == .errs)) {
          x <- "IWRES"
        } else {
          return(data.frame(v = NA_real_))
        }
      }
      .eta <- x
    } else {
      .eta <- .muRefDataFrame$eta[.w]
    }
    .v <- shrink[7, .eta]
    if (length(.v) != 1) {
      return(data.frame(v = NA_real_))
    }
    data.frame(v = .v)
  })
  .sh <- do.call("rbind", .sh)
  data.frame(popDf, "Shrink(SD)%" = .sh$v, check.names = FALSE)
}

#' Create the formatted $parFixed data.frame from the numeric $popDf
#'
#' @param df The $popDf data.frame (numeric values)
#' @param digits The number of significant digits
#' @param ci The confidence interval (for the column name of the back-transformed column)
#' @param fixedNames Character vector of theta parameters that are fixed
#' @param bsvFixedNames Character vector of row names whose BSV is
#'   fixed (wrap the BSV column with `fix(...)` for these rows)
#' @returns `df` with formatting applied
#' @noRd
.updateParFixedApplySig <- function(df, digits, ci, fixedNames, bsvFixedNames = character()) {
  ret <- df
  colNumEst <- which(names(ret) %in% "Estimate")
  names(ret)[colNumEst] <- "Est."
  for (nm in names(ret)) {
    if (!is.character(ret[[nm]])) {
      ret[[nm]] <- formatMinWidth(ret[[nm]], digits = digits, naValue = "")
    } else {
      # the label column: a row without a label (an eta's) prints empty
      ret[[nm]][is.na(ret[[nm]])] <- ""
    }
  }
  if ("CI Lower" %in% names(ret)) {
    colNumBt <- which(startsWith(names(ret), "Back"))
    ret[[colNumBt]] <-
      ifelse(
        ret$`CI Lower` == "",
        ret[[colNumBt]],
        sprintf("%s (%s, %s)", ret[[colNumBt]], ret$`CI Lower`, ret$`CI Upper`)
      )
    names(ret)[colNumBt] <- sprintf("Back-transformed(%g%%CI)", 100 * ci)
    ret$`CI Lower` <- NULL
    ret$`CI Upper` <- NULL
  }
  if ("Shrink(SD)%" %in% names(df)) {
    shrinkMask <- !is.na(df$`Shrink(SD)%`)
    if (any(shrinkMask)) {
      shrinkSuffix <-
        as.character(cut(
          df$`Shrink(SD)%`,
          breaks = c(-Inf, 0, 20, 30, Inf),
          labels = c(">", "<", "=", ">")
        ))
      ret$`Shrink(SD)%`[shrinkMask] <- paste0(ret$`Shrink(SD)%`[shrinkMask], shrinkSuffix[shrinkMask])
    }
  }
  if (length(fixedNames) > 0) {
    ret[fixedNames, "SE"] <- "FIXED"
    ret[fixedNames, "%RSE"] <- "FIXED"
  }
  # wrap fixed BSV cells with fix(...) to preserve fixed-omega info in the printed table
  if (length(bsvFixedNames) > 0) {
    .bsvCol <- which(startsWith(names(ret), "BSV("))
    if (length(.bsvCol) == 1L) {
      .have <- intersect(bsvFixedNames, rownames(ret))
      ret[.have, .bsvCol] <- paste0("fix(", ret[.have, .bsvCol], ")")
    }
  }
  ret
}

#' The back-transform a parameter-table row was reported with, applied to `x`
#'
#' Tries the function a `backTransform()` in `ini()` names (looked up where
#' `.updateParFixed()` looks it up), then the rule for a literally-fixed theta,
#' then the `curEval` rule of the C++ table, then the identity; the first that
#' maps the estimate to the row's back-transformed value is the row's.
#'
#' @param ui the fit's ui
#' @param name row (theta) name
#' @param x values to back-transform, the estimate first
#' @param bt the row's back-transformed estimate
#' @return `x` back-transformed, or `NULL` when no rule reproduces `bt`
#' @noRd
.updateParFixedBackTransformRow <- function(ui, name, x, bt) {
  # the table's columns carry the row names, which all.equal() would compare
  x <- unname(x)
  .bt <- unname(bt)
  .fun <- ui$iniDf$backTransform[ui$iniDf$name == name]
  if (length(.fun) == 1L && !is.na(.fun)) {
    .env <- nlmixr2global$nlmixrEvalEnv$envir
    if (!is.environment(.env)) {
      .env <- globalenv()
    }
    .fun <- tryCatch(get(.fun, envir = .env, mode = "function"), error = function(e) NULL)
    # one value per call, as the fit's table applies it: the function need not
    # be vectorized
    .y <- if (is.function(.fun)) tryCatch(vapply(x, .fun, numeric(1), USE.NAMES = FALSE), error = function(e) NULL)
    if (length(.y) == length(x) && isTRUE(all.equal(.y[1], .bt))) {
      return(.y)
    }
  }
  .y <- tryCatch(.updateParFixedBackTransformFixed(ui, name, x), error = function(e) x)
  if (isTRUE(all.equal(.y[1], .bt))) {
    return(.y)
  }
  .y <- tryCatch(.updateParFixedBackTransformDefault(ui, name, x), error = function(e) x)
  if (isTRUE(all.equal(.y[1], .bt))) {
    return(.y)
  }
  if (isTRUE(all.equal(x[1], .bt))) {
    return(x)
  }
  NULL
}

#' Significant digits of a fit's formatted parameter table
#'
#' @param env fit environment
#' @return `sigdigTable` from the fit's control, else the ui's, else 3
#' @noRd
.parFixedSigdigTable <- function(env) {
  tryCatch(
    {
      .v <- env$control[["sigdigTable"]]
      if (length(.v) == 1L && is.finite(.v)) {
        .v
      } else {
        rxode2::rxGetControl(env$ui, "sigdigTable", 3L)
      }
    },
    error = function(e) 3L
  )
}

#' Refresh a fit's parameter-table SEs from an installed covariance
#'
#' Updates the numeric `$parFixedDf` and regenerates the formatted `$parFixed`
#' so both carry `sqrt(diag(cov))` for every theta row named in `cov`
#' (issue #816: a post-fit covariance install updated only `$parFixedDf`,
#' leaving the displayed table stale).
#'
#' @param env fit environment carrying `$parFixedDf`, `$parFixed`, `$ui`
#' @param cov named covariance matrix
#' @param onlyMissing when `TRUE` update only rows whose SE is missing or
#'   non-finite (used when `cov` adds rows -- e.g. residual thetas -- to a
#'   table whose structural SEs are already correct)
#' @param ciIdentity when `TRUE` the CI is `Estimate +/- z SE`, set only on rows
#'   whose back-transformed value is the estimate (the variational covariance's
#'   rule); otherwise it is back-transformed like the estimate
#' @return invisibly, called for side effects on `env`
#' @noRd
.updateParFixedRefreshSeFromCov <- function(env, cov, onlyMissing = FALSE, ciIdentity = FALSE) {
  if (!exists("parFixedDf", envir = env, inherits = FALSE)) {
    return(invisible())
  }
  .pf <- env$parFixedDf
  if (!is.matrix(cov) || is.null(rownames(cov)) || !is.data.frame(.pf) || !("SE" %in% names(.pf))) {
    return(invisible())
  }
  # a two-level IOV row's SE is not a diagonal of `cov`; refresh it last
  on.exit(.iovTwoLevelSe(env), add = TRUE)
  .se <- sqrt(diag(cov))
  # a collapsed-IOV theta's SE comes from its copies' rows of `cov`
  .copies <- get0("iovCollapsedCopies", envir = env, inherits = FALSE)
  if (length(.copies) > 0L) {
    .se <- c(.se, .saemIovCollapsedSe(.copies, cov))
  }
  # Resolve ci the way .updateParFixed does -- the fit's control first, then the
  # ui.  The ui's control slot can still hold the default when the fit ran with
  # e.g. saemControl(ci=0.8), and reading only the ui both relabels the column
  # 95% and recomputes the CIs below at the wrong level.
  .ci <- .parFixedCiLevel(env)
  .qn <- stats::qnorm(1 - (1 - .ci) / 2)
  .changed <- FALSE
  for (.n in intersect(rownames(.pf), names(.se))) {
    if (onlyMissing) {
      .cur <- .pf[.n, "SE"]
      # denormal garbage from a pre-fix finalization also counts as missing
      if (!(is.na(.cur) || !is.finite(.cur) || .cur < 1e-100)) next
    }
    .s <- .se[[.n]]
    .e <- .pf[.n, "Estimate"]
    .pf[.n, "SE"] <- .s
    if ("%RSE" %in% names(.pf)) {
      .pf[.n, "%RSE"] <- if (is.finite(.e) && .e != 0) abs(.s / .e) * 100 else NA_real_
    }
    if (all(c("CI Lower", "CI Upper", "Back-transformed") %in% names(.pf))) {
      .x <- c(.e, .e - .qn * .s, .e + .qn * .s)
      .bt <- .pf[.n, "Back-transformed"]
      if (ciIdentity) {
        # only rows reported untransformed get the identity interval; the
        # others keep theirs
        .y <- if (isTRUE(all.equal(unname(.bt), unname(.e)))) .x
      } else {
        .y <- .nlmixr2WithFitEnvir(.updateParFixedBackTransformRow(env$ui, .n, .x, .bt), env)
        if (is.null(.y)) {
          # an interval of the previous covariance is not kept beside the new SE
          if (!is.na(.pf[.n, "CI Lower"])) {
            warning(
              "the confidence interval of '",
              .n,
              "' was dropped: its back-transform could not be reproduced",
              call. = FALSE
            )
          }
          .y <- rep(NA_real_, 3L)
        }
      }
      if (!is.null(.y)) {
        .pf[.n, "CI Lower"] <- .y[2]
        .pf[.n, "CI Upper"] <- .y[3]
      }
    }
    .changed <- TRUE
  }
  if (!.changed) {
    return(invisible())
  }
  .pf <- .mixParFixedCi(env$ui, .pf, .ci)
  env$parFixedDf <- .pf
  .updateParFixedRegenChr(env, .ci)
  invisible()
}

#' Confidence level of a fit's parameter table
#'
#' @param env fit environment
#' @return `ci` from the fit's control, else the ui's, else 0.95
#' @noRd
.parFixedCiLevel <- function(env) {
  tryCatch(
    {
      .v <- env$control[["ci"]]
      if (!(length(.v) == 1L && is.numeric(.v) && is.finite(.v))) {
        .v <- suppressWarnings(as.numeric(rxode2::rxGetControl(env$ui, "ci", 0.95)))
      }
      if (length(.v) == 1L && is.numeric(.v) && is.finite(.v)) .v else 0.95
    },
    error = function(e) 0.95
  )
}

#' Regenerate a fit's formatted `$parFixed` from its numeric `$parFixedDf`
#'
#' The FIXED / fix(...) decorations are re-derived from the existing formatted
#' table, since the numeric one lacks them.
#'
#' @param env fit environment carrying `$parFixedDf` and `$parFixed`
#' @param ci confidence level the table's CI column is labeled with
#' @return invisibly, called for side effects on `env`
#' @noRd
.updateParFixedRegenChr <- function(env, ci) {
  if (
    !exists("parFixed", envir = env, inherits = FALSE) ||
      !is.data.frame(env$parFixed)
  ) {
    return(invisible())
  }
  .old <- env$parFixed
  .fixedNames <- intersect(rownames(.old)[which(.old[["SE"]] == "FIXED")], rownames(env$parFixedDf))
  .bsvCol <- which(startsWith(names(.old), "BSV("))
  .bsvFixedNames <- if (length(.bsvCol) == 1L) {
    rownames(.old)[startsWith(as.character(.old[[.bsvCol]]), "fix(")]
  } else {
    character()
  }
  .new <- .updateParFixedApplySig(
    env$parFixedDf,
    digits = .parFixedSigdigTable(env),
    ci = ci,
    fixedNames = .fixedNames,
    bsvFixedNames = .bsvFixedNames
  )
  class(.new) <- class(.old)
  env$parFixed <- .new
  invisible()
}

#' Create the parFixed dataset
#'
#' @param .ret focei style environment
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.updateParFixed <- function(.ret) {
  .ui <- .ret$ui
  .fixedNames <- character()
  if (!is.null(nlmixr2global$nlmixr2EstEnv$uiUnfix)) {
    .ui <- nlmixr2global$nlmixr2EstEnv$uiUnfix
    .theta <- .ui$theta
    .tn <- names(.theta)

    .popDfEst <- .ret$popDf
    .popDfEst$Estimate <- unname(.popDfEst$Estimate)
    .popDfEst$SE <- unname(.popDfEst$SE)
    .fixedNames <- setdiff(names(.theta), rownames(.popDfEst))
    .popDfFixed <-
      data.frame(
        Estimate = unname(.theta[.fixedNames]),
        SE = NA_real_,
        `%RSE` = NA_real_,
        `Back-transformed` = vapply(
          .fixedNames,
          function(.n) {
            .updateParFixedBackTransformFixed(.ui, .n, unname(.theta[.n]))
          },
          numeric(1),
          USE.NAMES = FALSE
        ),
        `CI Lower` = NA_real_,
        `CI Upper` = NA_real_,
        row.names = .fixedNames,
        check.names = FALSE,
        check.rows = FALSE
      )
    # Keep estimated thetas absent from the (pre-literal-fix) model -- e.g. the
    # covariate-coefficient thetas (beta.<par>.<cov>) est="vae" injects after
    # covariate selection.  They live in $theta/$cov but not in uiUnfix, so the
    # reindex below would silently drop them (leaving a covariate-free table).
    # Append them after the original theta order.
    .tn <- c(.tn, setdiff(rownames(.popDfEst), .tn))
    # combine estimated and fixed parameters, ordered by theta name
    .popDf <- rbind(.popDfEst, .popDfFixed)[.tn, ]
    .ret$popDf <- .popDf
  } else {
    # literalFix=FALSE: fixed thetas remain in $popDf with NA SE; mark SE/%RSE FIXED
    .iniDf <- as.data.frame(.ui$iniDf)
    .fixedNames <- .iniDf$name[!is.na(.iniDf$ntheta) & .iniDf$fix]
    .fixedNames <- intersect(.fixedNames, rownames(.ret$popDf))
  }
  # .ret$control first, since .ui may be the pre-fix uiUnfix model (no control)
  .parFixedNum <- function(.nm, .default) {
    .v <- .ret$control[[.nm]]
    if (length(.v) == 1L && is.finite(.v)) {
      return(.v)
    }
    .v <- rxode2::rxGetControl(.ret$ui, .nm, .default)
    if (length(.v) == 1L && is.finite(.v)) {
      return(.v)
    }
    .default
  }
  .parFixedCi <- .parFixedNum("ci", 0.95)
  .parFixedDigits <- .parFixedNum("sigdigTable", 3L)
  popDf <- .ret$popDf
  popDf <-
    .updateParFixedApplyManualBacktransformations(
      popDf = popDf,
      iniDf = .ui$iniDf,
      ci = .parFixedCi,
      btEnv = nlmixr2global$nlmixrEvalEnv$envir
    )
  popDf <- .updateParFixedAddParameterLabel(popDf, iniDf = .ui$iniDf)
  # without etas both columns would be entirely blank, so drop them (#355)
  .bsv <- list(popDf = popDf, bsvFixedNames = character())
  if (!is.null(.ret$omega)) {
    .bsv <- .updateParFixedAddBsv(
      popDf,
      iniDf = .ui$iniDf,
      omega = .ret$omega,
      .sigdig = .parFixedDigits,
      .muRefDataFrame = .ui$muRefDataFrame,
      .muRefCurEval = .ui$muRefCurEval,
      # the IOV rewrite estimates the occasion etas as subject-level ones
      exclude = if (is.null(.uiIovEnv$ui)) character(0) else .uiIovEnv$iovDrop,
      corIniDf = .updateParFixedBsvCorIni(.ret, .ui)
    )
    popDf <- .bsv$popDf
    popDf <- .updateParFixedAddShrinkage(popDf, shrink = get0("shrink", envir = .ret, inherits = FALSE), ui = .ui)
  }
  # a mixture proportion's CI belongs on the logit scale: the generic
  # symmetric interval leaves (0, 1) and is built from the pre-rotation SE
  popDf <- .mixParFixedCi(.ui, popDf, .parFixedCi)
  .ret$popDf <- popDf
  # $popDfSig may still exist from the C++ side but is no longer used
  .ret$parFixed <-
    .updateParFixedApplySig(
      popDf,
      digits = .parFixedDigits,
      ci = .parFixedCi,
      fixedNames = .fixedNames,
      bsvFixedNames = .bsv$bsvFixedNames
    )
  .ret$parFixedDf <- popDf
  if (exists("popDfSig", envir = .ret, inherits = FALSE)) {
    rm("popDfSig", envir = .ret)
  }
  if (exists("popDf", envir = .ret, inherits = FALSE)) {
    rm("popDf", envir = .ret)
  }
  class(.ret$parFixed) <- c("nlmixr2ParFixed", "data.frame")
}

.nmObjEnsureObjective <- function(obj) {
  .env <- obj
  if (!is.null(obj$saem)) {
    .tmp <- obj$saem
    .curObj <- get("objective", .env, inherits = FALSE)
    if (is.na(.curObj)) {
      # the quadrature settings live on the fit's saemControl; the fit
      # environment itself never held them, so both lookups always missed and
      # this deferred path silently ran at the defaults (#903)
      .nnodes <- 3
      .nsd <- 1.6
      .ctl <- .env$control
      if (inherits(.ctl, "saemControl")) {
        # a control restored from an older fit can be missing either field; a
        # non-finite value would reach `if (.nnodes == 1)` as NA
        .keep <- function(x) length(x) == 1L && is.numeric(x) && is.finite(x)
        if (.keep(.ctl$nnodesGq)) {
          .nnodes <- .ctl$nnodesGq
        }
        if (.keep(.ctl$nsdGq)) .nsd <- .ctl$nsdGq
      }
      if (.nnodes == 1) {
        .tmp <- try(setOfv(obj, paste0("laplace", .nsd)), silent = TRUE)
      } else {
        .tmp <- try(setOfv(obj, paste0("gauss", .nnodes, "_", .nsd)), silent = TRUE)
      }
      if (inherits(.tmp, "try-error")) {
        message("gaussian quadrature failed, changed to focei")
        setOfv(obj, "focei")
      }
    }
  }
}

.nmObjBackward <- c(
  "value" = "objf",
  "obf" = "objf",
  "ofv" = "objf",
  "par.hist" = "parHist",
  "par.hist.stacked" = "parHistStacked",
  "omega.R" = "omegaR",
  "par.fixed" = "parFixed",
  "eta" = "ranef",
  "theta" = "fixef",
  "varFix" = "cov",
  "thetaMat" = "cov",
  "model.name" = "modelName",
  "dataName" = "data.name",
  "saem.cfg" = "saemCfg",
  "objf" = "objective",
  "OBJF" = "objective",
  "theta" = "fixef",
  "etaR" = "phiR",
  "etaH" = "phiH",
  "etaC" = "phiC",
  "etaSE" = "phiSE",
  "etaRSE" = "phiRSE",
  "etaCI" = "phiCI",
  "uiIni" = "iniUi"
)

#' @export
`$.nlmixr2FitCore` <- function(obj, arg, exact = FALSE) {
  rxode2::.udfEnvSet(parent.frame(1))
  .env <- obj
  .arg <- .nmObjBackward[arg]
  if (is.na(.arg)) {
    .arg <- arg
  }
  .lst <- list(obj, exact)
  class(.lst) <- c(.arg, "nmObjGet")
  nmObjGet(.lst)
}

#' @export
`$.nlmixr2FitCoreSilent` <- `$.nlmixr2FitCore`

#' @export
`$.nlmixr2FitData` <- function(obj, arg, exact = FALSE) {
  rxode2::.udfEnvSet(parent.frame(1))
  if (arg %in% .nmObjObjectiveArgs) {
    ## reading the objective of a deferred-objective fit (e.g. saem) computes
    ## it in place; tell the event bus once (see rxEvents.R)
    .evEnv <- attr(class(obj), ".foceiEnv")
    .evOfv0 <- if (is.environment(.evEnv)) get0("objective", envir = .evEnv, inherits = FALSE) else NULL
    .nlmixr2EventEnter()
    on.exit(.nlmixr2EventExitObjective(obj, .evEnv, .evOfv0), add = TRUE)
  }
  .ret <- obj[[arg]]
  if (arg == "md5") {
    return(.nlmixr2Md5(obj))
  } else if (is.null(.ret)) {
    .lst <- list(obj, exact)
    class(.lst) <- c(arg, "nmObjGetData")
    .ret <- nmObjGetData(.lst)
    if (is.null(.ret)) {
      .cls <- class(obj)
      .env <- attr(.cls, ".foceiEnv")
      .ret <- `$.nlmixr2FitCore`(.env, arg, exact)
    }
  }
  .ret
}


#' A fit's omega as one matrix
#'
#' @param omega omega matrix, or the per-level list of an IOV fit
#' @return the matrix; the levels of a list are its diagonal blocks
#' @noRd
.omegaMatrix <- function(omega) {
  if (is.list(omega)) {
    return(lotri::lotriMat(omega))
  }
  omega
}

#' Variances, standard deviations and correlations of a fit's omega
#'
#' @param omega omega matrix, or the per-level list of an IOV fit
#' @return data.frame with `Variance` and `StdDev` per eta.  When the omega has
#'   a covariance it also has one column per eta (but the last), named by the
#'   eta, holding its correlation with the eta of each later row (the lower
#'   triangle, as `nlme::VarCorr()` prints it); the other cells are `NA`.
#' @noRd
.varCorrOmega <- function(omega) {
  omega <- .omegaMatrix(omega)
  .var <- diag(omega)
  .ret <- data.frame(
    Variance = .var,
    StdDev = sqrt(.var),
    row.names = dimnames(omega)[[1]]
  )
  .off <- omega
  diag(.off) <- 0
  if (any(.off != 0, na.rm = TRUE)) {
    .cor <- suppressWarnings(stats::cov2cor(omega))
    .cor[upper.tri(.cor, diag = TRUE)] <- NA_real_
    .ret <- cbind(.ret, as.data.frame(.cor[, -ncol(.cor), drop = FALSE]))
  }
  .ret[!is.na(.ret[, 1]), , drop = FALSE]
}

#' @importFrom nlme VarCorr
#' @export
VarCorr.nlmixr2FitCore <- function(x, sigma = NULL, ...) {
  .ret <- x$nlme
  if (is.null(.ret)) {
    .varCorrOmega(x$omega)
  } else {
    VarCorr(.ret, ...)
  }
}

#' @export
VarCorr.nlmixr2FitCoreSilent <- VarCorr.nlmixr2FitCore

.sigma <- function(x) {
  .ret <- x$nlme
  if (is.null(.ret)) {
    if (exists("ui", envir = x$env, inherits = FALSE)) {
      .df <- as.data.frame(x$uif$ini)
      .errs <- paste(.df[which(!is.na(.df$err)), "name"])
      return(fixef(x)[.errs])
    }
  }
  .ret$sigma
}

#' @export
str.nlmixr2FitData <- function(object, ...) {
  NextMethod(object)
  .s <- .nmObjGetSupportedDollars()
  cat(paste(
    strtrim(
      paste(
        vapply(
          names(.s),
          function(x) {
            .nchar <- nchar(x)
            if (.nchar >= 10) {
              paste0(" $ ", x, ": ")
            } else {
              paste0(" $ ", x, paste(rep(" ", 10 - .nchar), collapse = ""), ": ")
            }
          },
          character(1),
          USE.NAMES = FALSE
        ),
        .s
      ),
      128
    ),
    collapse = "\n"
  ))
  cat("\n")
  invisible()
}


#' Extract residuals from the FOCEI fit
#'
#' @param object focei.fit object
#' @param ... Additional arguments
#' @param type Residuals type fitted.
#' @return residuals
#' @author Matthew L. Fidler
#' @export
residuals.nlmixr2FitData <- function(object, ..., type = c("ires", "res", "iwres", "wres", "cwres", "cpred", "cres")) {
  object[, toupper(match.arg(type))]
}

#' Return the objective function
#'
#' @param x object to return objective function value
#' @param type Objective function type value to retrieve or add.
#'
#' \itemize{
#'
#' \item{focei} For most models you can specify "focei" and it will
#' add the focei objective function.
#'
#' \item{nlme} This switches/chooses the nlme objective function if
#'    applicable.  This objective function cannot be added if it
#'    isn't present.
#'
#' \item{fo} FO objective function value. Cannot be generated
#'
#' \item{foce} FOCE object function value. Cannot be generated
#'
#' \item{laplace#} This adds/retrieves  the Laplace objective function value.
#' The \code{#} represents the number of standard deviations
#' requested when expanding the Gaussian Quadrature.  This can
#' currently only be used with saem fits.
#'
#' \item{gauss#.#} This adds/retrieves the Gaussian Quadrature
#' approximation of the objective function.  The first number is the
#' number of nodes to use in the approximation. The second number is
#' the number of standard deviations to expand upon.
#'
#' }
#'
#' @param ... Other arguments sent to ofv for other methods.
#'
#' @return Objective function value
#'
#' @author Matthew Fidler
#'
#' @export
ofv <- function(x, type, ...) {
  UseMethod("ofv")
}

#' @export
ofv.nlmixr2FitData <- function(x, type, ...) {
  if (!missing(type)) {
    setOfv(x, type)
  }
  x$ofv
}

#' @export
logLik.nlmixr2FitData <- function(object, ...) {
  .objName <- substitute(object)
  .lst <- list(...)
  if (!is.null(.lst$type)) {
    .new <- setOfv(object, .lst$type)
    .parent <- globalenv()
    .bound <- do.call(
      "c",
      lapply(ls(.parent, all.names = TRUE), function(.cur) {
        if (.cur == .objName && identical(.parent[[.cur]]$env, object$env)) {
          return(.cur)
        }
        NULL
      })
    )
    if (length(.bound) == 1) {
      if (exists(.bound, envir = .parent)) {
        assign(.bound, .new, envir = .parent)
      }
    }
    get("logLik", .new$env)
  } else {
    object$logLik
  }
}

#' @export
logLik.nlmixr2FitCore <- function(object, ...) {
  object$logLik
}

#' @export
nobs.nlmixr2FitCore <- function(object, ...) {
  object$nobs
}

#' @export
vcov.nlmixr2FitCore <- function(object, ...) {
  object$cov
}

#' @export
getData.nlmixr2FitCore <- function(object) {
  object$origData
}

#' @export
ranef.nlmixr2FitCore <- function(object, ...) {
  object$ranef
}

#' @export
fixef.nlmixr2FitCore <- function(object, ...) {
  object$fixef
}
#' @export
fixef.nlmixr2FitCoreSilent <- fixef.nlmixr2FitCore

#' @export
ranef.nlmixr2FitCoreSilent <- ranef.nlmixr2FitCore

#' @export
getData.nlmixr2FitCoreSilent <- getData.nlmixr2FitCore

#' @export
logLik.nlmixr2FitCoreSilent <- logLik.nlmixr2FitCore

#' @export
nobs.nlmixr2FitCoreSilent <- nobs.nlmixr2FitCore

#' @export
vcov.nlmixr2FitCoreSilent <- vcov.nlmixr2FitCore

#' Update model to have final parameter estimates for piping and save orig data
#'
#' @param x Data to fix
#' @return Nothing, called for side effects
#' @keywords internal
#' @export
.nlmixr2FitUpdateParams <- function(x) {
  # Update initial estimates to match current initial estimates
  .ui <- x$ui
  .iniDf <- .ui$iniDf
  assign("iniDf0", nlmixr2global$nlmixr2EstEnv$iniDf0, envir = x)
  # `fullTheta` is on the ESTIMATION scale; a mixture probability is therefore
  # still mlogit there and has to be brought back below.  `fixef` and `theta`
  # were already back-transformed by .aaaPostEstimationMixBacktransform().
  .fromFullTheta <- exists("fullTheta", x)
  if (.fromFullTheta) {
    .thetas <- x$fullTheta
  } else if (exists("fixef", x)) {
    .thetas <- get("fixef", x)
  } else {
    .thetas <- x$theta
  }
  if (is.null(names(.thetas))) {
    .thetaNames <- .iniDf$name[which(!is.na(.iniDf$ntheta))]
    if (length(.thetaNames) > length(.thetas)) {
      stop("corrupted rxode2 ui", call. = FALSE)
    }
    .thetas <- .thetas[seq_along(.thetaNames)]
    names(.thetas) <- .thetaNames
  }
  # Without this the ui carries e.g. p1 = -0.847 = mlogit(0.3) while fixef()
  # reports 0.3, and re-fitting the fit fails its own ini() validation.
  #
  # saem is the exception: it reports the proportions ALREADY on the natural
  # scale (env$mixProbNatural, set by .getSaemTheta()), so mexpit()-ing them
  # again writes expit(p) into the ui -- 0.4 came back as 0.599 -- the same
  # double back-transform #1058 fixed in .aaaPostEstimationMixBacktransform().
  if (.fromFullTheta && !isTRUE(x$mixProbNatural)) {
    .mixNames <- tryCatch(.ui$mixProbs, error = function(e) character(0))
    .mixNames <- intersect(.mixNames, names(.thetas))
    if (length(.mixNames) > 0L) {
      .thetas[.mixNames] <- rxode2::mexpit(unname(.thetas[.mixNames]))
    }
  }
  for (.n in names(.thetas)) {
    .iniDf$est[.iniDf$name == .n] <- .thetas[.n]
  }
  # A method that does not use the bounds of a mixture proportion can end
  # outside them.  Such bounds were never applied, so the fit keeps the range
  # of a probability; widening them to the estimate would report it at a bound.
  # An applied bound stays, also when the optimizer steps over it by its margin.
  .mix <- tryCatch(.ui$mixProbs, error = function(e) character(0))
  .est <- get0("est", envir = x, inherits = FALSE)
  if (.mixBoundsUnused(.mix, .est, get0("control", envir = x, inherits = FALSE))) {
    .w <- which(.iniDf$name %in% .mix & (.iniDf$est < .iniDf$lower | .iniDf$est > .iniDf$upper))
    .iniDf$lower[.w] <- 0
    .iniDf$upper[.w] <- 1
  }
  # the omega rows are rebuilt from the estimated matrix
  .omega <- x$omega
  if (is.null(.omega)) {
    .ui <- rxode2::rxUiDecompress(.ui)
    assign("iniDf", .iniDf, envir = .ui)
    .ui <- rxode2::rxUiCompress(.ui)
    assign("ui", .ui, envir = x)
  } else {
    .fixComps <- .iniDf[is.na(.iniDf$ntheta), ]
    .fixComps <- setNames(.fixComps$fix, .fixComps$name)
    .lotri <- lotri::as.lotri(.iniDf)
    attr(.omega, "lotriEst") <- attr(.lotri, "lotriEst")
    class(.omega) <- class(.lotri)
    .iniDf1 <- .iniDf[is.na(.iniDf$neta1), ]
    .iniDf2 <- as.data.frame(.omega)
    .iniDf2 <- .iniDf2[!is.na(.iniDf2$neta1), ]
    .iniDf2$err <- NA_character_
    # as.data.frame(.omega) rebuilds the omega rows from the raw matrix,
    # which has no way to carry the `prior` column lotri itself does not
    # know about (nlmixr2/nlmixr2est#929/#931) -- restore it from the
    # pre-rebuild iniDf, matched by name, so a prior on an omega element
    # does not silently vanish the first time a fit is piped/re-entered
    # (eg .setOfvFo()'s re-dispatch through nlmixr2(fit, ...)).
    if ("prior" %in% names(.iniDf) && "prior" %in% names(.iniDf2)) {
      .w <- match(.iniDf2$name, .iniDf$name)
      .iniDf2$prior[!is.na(.w)] <- .iniDf$prior[.w[!is.na(.w)]]
    }
    # nor a repeated block's tie: the matrix gives every row the condition
    # "id", so a same() copy ("id:same:<master>") would come back estimated
    # on its own by a refit
    .w <- match(.iniDf2$name, .iniDf$name)
    .iniDf2$condition[!is.na(.w)] <- .iniDf$condition[.w[!is.na(.w)]]
    .names <- names(.iniDf)
    .iniDf <- rbind(.iniDf1, .iniDf2)
    .iniDf <- .iniDf[, .names]
    for (.n in names(.fixComps)) {
      .w <- which(.iniDf$name == .n)
      if (length(.w) == 1L) .iniDf[.w, "fix"] <- .fixComps[.n]
    }
    .ui <- rxode2::rxUiDecompress(.ui)
    assign("iniDf", .iniDf, envir = .ui)
    .ui <- rxode2::rxUiCompress(.ui)
    assign("ui", .ui, envir = x)
  }
}

#' Format numeric values to minimize the printing width
#'
#' Special values (`NaN`, `Inf`, `-Inf`, `0`) are shown as-is; `NA` uses `naValue`.
#'
#' @param x The numeric vector to convert
#' @param digits The number of significant digits to show
#' @param naValue The value to return if `is.na(x)`
#' @returns A character vector converting the numbers with minimum width
#' @export
formatMinWidth <- function(x, digits = 3, naValue = "NA") {
  checkmate::assert_numeric(x)
  maskSpecialValue <- x %in% c(NA, NaN, Inf, -Inf, 0)
  signifX <- signif(x[!maskSpecialValue], digits = digits)
  # Generate scientific notation values
  formatSN <- paste0("%1.", digits - 1, "e")
  valueSN <- sprintf(formatSN, signifX)
  # Drop the + and leading zeros for positive exponent SN values
  valueSN <- gsub(x = valueSN, pattern = "e\\+0*", replacement = "e")
  # Drop the leading zeros for negative exponent SN values
  valueSN <- gsub(x = valueSN, pattern = "e\\-0*", replacement = "e-")

  firstDigit <- floor(log10(abs(signifX)))
  lastDigit <- firstDigit - digits + 1
  formatNormal <-
    paste0(
      "%",
      ifelse(
        firstDigit < 0,
        "0",
        firstDigit
      ),
      ifelse(
        lastDigit < 0,
        paste0(".", abs(lastDigit)),
        ".0"
      ),
      "f"
    )
  valueNormal <- sprintf(formatNormal, signifX)

  # Prepare the return value with special values
  ret <- rep(NA_character_, length(x))
  if (any(maskSpecialValue)) {
    ret[maskSpecialValue] <- as.character(x[maskSpecialValue])
    maskNA <- !is.nan(x) & is.na(x)
    if (any(maskNA)) {
      ret[maskNA] <- naValue
    }
  }

  # Place in the normal values
  ret[!maskSpecialValue] <-
    ifelse(
      nchar(valueSN) < nchar(valueNormal),
      valueSN,
      valueNormal
    )
  ret
}

# IWRES sd shrinkage (%) below which the fit notes a mis-sized residual model
.iwresShrinkWarnThreshold <- -5

#' Note a strongly negative IWRES shrinkage in the fit's `$runInfo`
#'
#' The raw value stays in `$shrink`; this only adds a `warning()`.
#'
#' @param shrink the shrinkage data frame (or the IOV list holding it as `id`)
#' @return `TRUE` when the warning was raised, otherwise `FALSE` (invisibly)
#' @noRd
.iwresShrinkWarn <- function(shrink) {
  if (is.list(shrink) && !is.data.frame(shrink)) {
    shrink <- shrink$id
  }
  if (!is.data.frame(shrink) || !any(names(shrink) == "IWRES") || !any(row.names(shrink) == "sd shrinkage (%)")) {
    return(invisible(FALSE))
  }
  .v <- shrink["sd shrinkage (%)", "IWRES"]
  if (length(.v) != 1L || is.na(.v) || .v >= .iwresShrinkWarnThreshold) {
    return(invisible(FALSE))
  }
  warning("IWRES shrinkage is strongly negative; check the residual model", call. = FALSE)
  invisible(TRUE)
}
