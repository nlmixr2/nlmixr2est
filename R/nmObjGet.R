#' Get an item from a nlmixr core object
#'
#' @param x A specialized list with:
#' - First argument is a nlmixrFitCore environment
#' - Second argument is if the exact argument is requested
#' - The class would be the requested argument name followed by the class "nmObjGet"
#' @param ... Other arguments
#' @return Value of argument or NULL
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
nmObjGet <- function(x, ...) {
  if (!inherits(x, "nmObjGet")) {
    stop("'", as.character(substitute(x)), "' is wrong type for 'nmObjGet'", call. = FALSE)
  }
  .arg <- class(x)[1]
  if (
    any(
      .arg ==
        c(
          "logLik",
          "value",
          "obf",
          "ofv",
          "objf",
          "OBJF",
          "objective",
          "AIC",
          "BIC"
        )
    )
  ) {
    .nmObjEnsureObjective(x[[1]])
  }
  if (.rstudioComplete()) {
    # During Rstudio completion, return a dummy/rstudio value instead of computing the real one.
    .v <- as.character(utils::methods("nmObjGet"))
    .cls <- .arg
    .method <- paste0("nmObjGet.", .cls)
    if (.method %in% .v) {
      # Use the rstudio attr as the auto-completion return value, if present
      .rstudio <- attr(utils::getS3method("nmObjGet", .cls), "rstudio")
      if (length(.rstudio) == 0) {
        return(list("calculated value"))
      } else if (is.na(.rstudio)) {
        # NA rstudio value means passthrough to the next method's return value
      } else {
        return(.rstudio)
      }
    }
  }
  UseMethod("nmObjGet")
}

#' @export
nmObjGet.iniUi <- function(x, ...) {
  .env <- x[[1]]
  .iniDf0 <- get("iniDf0", envir = .env, inherits = FALSE)
  if (is.null(.iniDf0)) {
    return(NULL)
  }
  ## When the estimation method changes the model STRUCTURE (e.g. est="vae"
  ## covariate selection), the original model is stashed as a full ui in iniDf0;
  ## return it directly. Otherwise iniDf0 is the original iniDf data.frame -- swap
  ## it into the (structurally identical) final ui.
  if (!is.data.frame(.iniDf0)) {
    .ui <- rxode2::rxUiDecompress(.iniDf0)
    return(if (nlmixr2global$finalUiCompressed) rxode2::rxUiCompress(.ui) else .ui)
  }
  .ui <- .cloneEnv(rxode2::rxUiDecompress(get("ui", .env, inherits = FALSE)))
  assign("iniDf", .iniDf0, envir = .ui)
  rxode2::rxUiCompress(.ui)
}
attr(nmObjGet.iniUi, "desc") <- "The initial ui used to run the model"
attr(nmObjGet.iniUi, "rstudio") <- emptyenv()

#' @export
nmObjGet.uiIni <- nmObjGet.iniUi

#' @export
nmObjGet.iniDf0 <- function(x, ...) {
  .env <- x[[1]]
  .iniDf0 <- get("iniDf0", envir = .env, inherits = FALSE)
  if (is.null(.iniDf0)) {
    return(NULL)
  }
  ## a ui (structure changed) -> the original model's iniDf; else the data.frame
  if (!is.data.frame(.iniDf0)) {
    return(rxode2::rxUiDecompress(.iniDf0)$iniDf)
  }
  .iniDf0
}
attr(nmObjGet.iniDf0, "desc") <- "The initial estimate data frame of the original model"
attr(nmObjGet.iniDf0, "rstudio") <- emptyenv()

#' Set if the nlmixr2 object will return a compressed ui
#'
#'
#' @param type is a boolean indicating if the compressed ui will be
#'   returned (`TRUE`) or not be returned (`FALSE`)
#' @return invisible logical type
#' @author Matthew L. Fidler
#' @export
#' @examples
#'
#' nmObjUiSetCompressed(FALSE) # now the $ui will return an environment
#' nmObjUiSetCompressed(TRUE) # now the $ui will return a compressed value
#'
nmObjUiSetCompressed <- function(type) {
  checkmate::assertLogical(type, len = 1, any.missing = FALSE)
  nlmixr2global$finalUiCompressed <- type
  invisible(type)
}

#' @export
nmObjGet.finalUi <- function(x, ...) {
  .env <- x[[1]]
  .ui <- .cloneEnv(rxode2::rxUiDecompress(get("ui", .env, inherits = FALSE)))
  if (nlmixr2global$finalUiCompressed) {
    rxode2::rxUiCompress(.ui)
  } else {
    rxode2::rxUiDecompress(.ui)
  }
}
attr(nmObjGet.finalUi, "desc") <- "The final ui used to run the model"
attr(nmObjGet.finalUi, "rstudio") <- NA # passthrough for completion of $ui

#' @export
nmObjGet.finalUiEnv <- function(x, ...) {
  .env <- x[[1]]
  .cloneEnv(rxode2::rxUiDecompress(get("ui", .env, inherits = FALSE)))
}
attr(nmObjGet.finalUiEnv, "rstudio") <- NA

#' @export
nmObjGet.ui <- nmObjGet.finalUi

#' Get an item from a nlmixr2FitData object
#'
#' @param x A specialized list with:
#' - First argument is a nlmixr2FitData object
#' - Second argument is if the exact argument is requested
#' - The class would be the requested argument name followed by the class "nmObjGet"
#' @param ... Other arguments
#' @return Value of argument or NULL
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
nmObjGetData <- function(x, ...) {
  # need to assign environment correctly for UDF
  if (!inherits(x, "nmObjGetData")) {
    stop("'x' is wrong type for 'nmObjGetData'", call. = FALSE)
  }
  if (.rstudioComplete()) {
    # During Rstudio completion, return a dummy/rstudio value instead of computing the real one.
    .v <- as.character(utils::methods("nmObjGetData"))
    .cls <- class(x)[1]
    .method <- paste0("nmObjGetData.", .cls)
    if (.method %in% .v) {
      # Use the rstudio attr as the auto-completion return value, if present
      .rstudio <- attr(utils::getS3method("nmObjGetData", .cls), "rstudio")
      if (length(.rstudio) == 0) {
        return(list("calculated value"))
      } else if (is.na(.rstudio)) {
        # NA rstudio value means passthrough to the next method's return value
      } else {
        return(.rstudio)
      }
    }
  }
  UseMethod("nmObjGetData")
}

#' @export
nmObjGetData.dataLloq <- function(x, ...) {
  .fit <- x[[1]]
  .df <- as.data.frame(.fit)
  if (!any(names(.df) == "CENS")) {
    return(NULL)
  }
  if (!any(names(.df) == "upperLim")) {
    return(NULL)
  }
  .w <- which(.df$CENS == 1)
  if (length(.w) == 0) {
    return(NULL)
  }
  mean(.df$upperLim[.w])
}

#' @export
nmObjGetData.dataUloq <- function(x, ...) {
  .fit <- x[[1]]
  .df <- as.data.frame(.fit)
  if (!any(names(.df) == "CENS")) {
    return(NULL)
  }
  if (!any(names(.df) == "lowerLim")) {
    return(NULL)
  }
  .w <- which(.df$CENS == -1)
  if (length(.w) == 0) {
    return(NULL)
  }
  mean(.df$lowerLim[.w])
}

#' @export
nmObjGet.dataNormInfo <- function(x, ...) {
  .fit <- x[[1]]
  .ui <- .fit$ui
  .datSav <- .fit$dataSav
  .predDf <- .ui$predDf
  if (all(.predDf$dist %in% c("norm", "dnorm", "t", "cauchy"))) {
    return(list(
      filter = rep(TRUE, length(.datSav[, 1])),
      nnorm = length(.datSav[, 1]),
      nlik = 0,
      nother = 0,
      nlmixrRowNums = .datSav$nlmixrRowNums
    ))
  }
  .ret <- .Call(
    `_nlmixr2est_filterNormalLikeAndDoses`,
    .datSav$CMT,
    .predDf$distribution,
    .predDf$cmt
  )
  .ret$nlmixrRowNums <- .datSav[.ret$filter, "nlmixrRowNums"]
  .ret
}

#' @export
nmObjGet.warnings <- function(x, ...) {
  get("runInfo", x[[1]])
}
attr(nmObjGet.warnings, "desc") <- "Warnings from the nlmixr2 run"
attr(nmObjGet.warnings, "rstudio") <- c("warn1", "warn2")

#' @export
nmObjGet.tablesDropped <- function(x, ...) {
  .tablesDroppedGet(x[[1]])
}
attr(nmObjGet.tablesDropped, "desc") <- "TRUE when the tables step failed and the fit has no tables"

##' @export
nmObjGetData.default <- function(x, ...) {
  NULL
}

#' @rdname nmObjGet
#' @export
nmObjGet.default <- function(x, ...) {
  .arg <- class(x)[1]
  .env <- x[[1]]
  # inherits=FALSE: a deserialized fit environment can be parented on
  # globalenv(), where a name like "cov" resolves to stats::cov (#1038)
  if (exists(.arg, envir = .env, inherits = FALSE)) {
    .ret <- get(.arg, envir = .env, inherits = FALSE)
    if (inherits(.ret, "raw")) {
      .type <- rxode2::rxGetSerialType_(.ret)
      .ret <- try(.deserializeRaw(.ret, .type), silent = TRUE)
      if (inherits(.ret, "try-error")) {
        warning("cannot deserialize object '", .arg, "' (", .type, ")", call. = FALSE)
        .ret <- NULL
      }
    }
    return(.ret)
  }
  # Now get the ui, install the control object temporarily and use `rxUiGet`
  .ui <- get("ui", envir = .env, inherits = FALSE)
  .ui <- rxode2::rxUiDecompress(.ui)
  on.exit({
    assign("ui", rxode2::rxUiCompress(.ui), envir = .env)
  })
  .ctl <- nmObjGetControl(.createEstObject(x[[1]]), ...)
  if (!is.null(.ctl)) {
    assign("control", .ctl, envir = .ui)
  }
  on.exit(suppressWarnings(try(rm(list = "control", envir = .ui), silent = TRUE)))
  .lst <- list(.ui, x[[2]])
  class(.lst) <- c(.arg, "rxUiGet")
  .ret <- rxUiGet(.lst)
  .ret
}

#' @rdname nmObjGet
#' @export
nmObjGet.modelName <- function(x, ...) {
  .obj <- x[[1]]
  .ui <- get("ui", .obj, inherits = FALSE)
  .ui$modelName
}
attr(nmObjGet.modelName, "desc") <- "name of the model used for nlmixr2 model fit"
attr(nmObjGet.modelName, "rstudio") <- "modelName"

#' @rdname nmObjGet
#' @export
nmObjGet.cor <- function(x, ...) {
  .obj <- x[[1]]
  .cov <- .obj$cov
  # no covariance (covMethod="") gives no correlation; match what $cov returns
  if (!is.matrix(.cov) || !is.numeric(.cov) || nrow(.cov) != ncol(.cov)) {
    return(NULL)
  }
  # same construction as $omegaR: off-diagonal correlations, SDs on the
  # diagonal, and NA for a row whose variance is zero (cov2cor errors there)
  .corFromCov(.cov)
}
attr(nmObjGet.cor, "desc") <- "correlation matrix of theta, calculated from covariance of theta"
attr(nmObjGet.cor, "rstudio") <- lotri::lotri(a + b ~ c(1, 0.1, 1))

.corFromCov <- function(.cov) {
  .sd2 <- sqrt(diag(.cov))
  if (all(dim(.cov) == c(1, 1))) {
    .cor <- .cov
  } else {
    .w <- which(diag(.cov) != 0)
    .cor2 <- stats::cov2cor(.cov[.w, .w, drop = FALSE])
    .d <- dim(.cov)[1]
    .cor <- matrix(rep(NA, .d^2), .d, .d)
    .cor[.w, .w] <- .cor2
  }
  dimnames(.cor) <- dimnames(.cov)
  diag(.cor) <- .sd2
  .cor
}

#' @rdname nmObjGet
#' @export
nmObjGet.omegaR <- function(x, ...) {
  .obj <- x[[1]]
  .cov <- .obj$omega
  if (is.null(.cov)) {
    return(NULL)
  }
  if (is.list(.cov)) {
    .n <- names(.cov)
    .ret <- lapply(seq_along(.cov), function(i) {
      .covi <- .cov[[i]]
      if (is.null(.covi)) {
        return(NULL)
      }
      .corFromCov(.covi)
    })
    names(.ret) <- .n
    .ret
  } else {
    .corFromCov(.cov)
  }
}
attr(nmObjGet.omegaR, "desc") <- "correlation matrix of omega"
attr(nmObjGet.omegaR, "rstudio") <- lotri::lotri(a + b ~ c(1, 0.1, 1))

#' @rdname nmObjGet
#' @export
nmObjGet.phiR <- function(x, ...) {
  .obj <- x[[1]]
  .phi <- .obj$phiC
  if (is.null(.phi)) {
    if (any(names(x[[1]]) != "CWRES")) {
      warning("this requires 'CWRES' in fit (use `addCwres()`)", call. = FALSE)
    }
    return(NULL)
  }
  .ret <- lapply(seq_along(.phi), function(i) {
    .cov <- .phi[[i]]
    .d <- diag(.cov)
    if (any(.d == 0) || any(!is.finite(.d))) {
      .d1 <- length(.d)
      return(matrix(rep(NA, .d1 * .d1), .d1, .d1))
    }
    .sd2 <- sqrt(diag(.cov))
    .cor <- stats::cov2cor(.cov)
    dimnames(.cor) <- dimnames(.cov)
    diag(.cor) <- .sd2
    .cor
  })
  names(.ret) <- names(.phi)
  .ret
}
attr(nmObjGet.phiR, "desc") <- "correlation matrix of each individual's eta (if present)"

#' @rdname nmObjGet
#' @export
nmObjGet.phiSE <- function(x, ...) {
  .obj <- x[[1]]
  .phi <- .obj$phiC
  if (is.null(.phi)) {
    if (any(names(x[[1]]) != "CWRES")) {
      warning("this requires 'CWRES' in fit (use `addCwres()`)", call. = FALSE)
    }
    return(NULL)
  }
  .d1 <- dim(.phi[[1]])[1]
  .ret <- vapply(
    seq_along(.phi),
    function(i) {
      .cov <- .phi[[i]]
      suppressWarnings(sqrt(diag(.cov)))
    },
    double(.d1),
    USE.NAMES = FALSE
  )
  dim(.ret) <- c(.d1, length(.phi))
  dimnames(.ret) <- list(paste0("se(", colnames(.phi[[1]]), ")"), names(.phi))
  .ret <- as.data.frame(t(.ret))
  .id <- seq_along(.phi)
  if (!is.null(names(.phi))) {
    .id <- names(.phi)
  }
  cbind(data.frame(ID = .id), .ret)
}
attr(nmObjGet.phiSE, "desc") <- "standard error of each individual's eta (if present)"

#' @rdname nmObjGet
#' @export
nmObjGet.phiRSE <- function(x, ...) {
  .obj <- x[[1]]
  .phi <- .obj$phiC
  .eta <- .obj$eta[, -1, drop = FALSE]
  if (is.null(.phi)) {
    if (any(names(x[[1]]) != "CWRES")) {
      warning("this requires 'CWRES' in fit (use `addCwres()`)", call. = FALSE)
    }
    return(NULL)
  }
  .d1 <- dim(.phi[[1]])[1]
  .ret <- vapply(
    seq_along(.phi),
    function(i) {
      .cov <- .phi[[i]]
      suppressWarnings(sqrt(diag(.cov)) / unlist(.eta[i, , drop = FALSE]) * 100)
    },
    double(.d1),
    USE.NAMES = FALSE
  )
  dim(.ret) <- c(.d1, length(.phi))
  dimnames(.ret) <- list(paste0("rse(", colnames(.phi[[1]]), ")%"), names(.phi))
  .ret <- as.data.frame(t(.ret))
  .id <- seq_along(.phi)
  if (!is.null(names(.phi))) {
    .id <- names(.phi)
  }
  cbind(data.frame(ID = .id), .ret)
}
attr(nmObjGet.phiRSE, "desc") <- "relative standard error of each individual's eta (if present)"

#' @rdname nmObjGet
#' @export
nmObjGet.phiCI <- function(x, ...) {
  .obj <- x[[1]]
  .phi <- .obj$phiC
  if (is.null(.phi)) {
    if (any(names(x[[1]]) != "CWRES")) {
      warning("this requires 'CWRES' in fit (use `addCwres()`)", call. = FALSE)
    }
    return(NULL)
  }
  .ci <- rxode2::rxGetControl(.obj$ui, "ci", 0.95)
  .qn <- stats::qnorm(1 - (1 - .ci) / 2)
  .etaNames <- colnames(.phi[[1]])
  .eta <- .obj$eta[, .etaNames, drop = FALSE]
  .low <- (1 - .ci) / 2
  .hi <- 1 - .low
  .lowLab <- paste0(format(100 * .low, trim = TRUE, digits = 3), "%")
  .hiLab <- paste0(format(100 * .hi, trim = TRUE, digits = 3), "%")
  .ret <- lapply(seq_along(.phi), function(i) {
    .cov <- .phi[[i]]
    .se <- suppressWarnings(sqrt(diag(.cov)))
    .est <- unlist(.eta[i, , drop = FALSE])
    .row <- data.frame(t(as.vector(rbind(.est - .qn * .se, .est + .qn * .se))))
    names(.row) <- as.vector(rbind(
      paste0(.etaNames, " (", .lowLab, ")"),
      paste0(.etaNames, " (", .hiLab, ")")
    ))
    .row
  })
  .ret <- do.call(rbind, .ret)
  .id <- seq_along(.phi)
  if (!is.null(names(.phi))) {
    .id <- names(.phi)
  }
  cbind(data.frame(ID = .id), .ret)
}
attr(nmObjGet.phiCI, "desc") <- "confidence interval of each individual's eta (if present)"


#' @rdname nmObjGet
#' @export
nmObjGet.dataSav <- function(x, ...) {
  .obj <- x[[1]]
  .objEnv <- .obj$env
  if (exists("dataSav", .objEnv, inherits = FALSE)) {
    return(get("dataSav", envir = .objEnv, inherits = FALSE))
  }
  .data <- .obj$origData
  .env <- new.env(emptyenv())
  .foceiPreProcessData(.data, .env, .obj$ui, .obj$control$rxControl)
  .env$dataSav
}
# attr(nmObjGet.dataSav, "desc") <- "data that focei sees for optimization"

#' @export
nmObjGet.foceiControl <- function(x, ...) {
  nmObjGetFoceiControl(.createEstObject(x[[1]]), ...)
}
attr(nmObjGet.foceiControl, "desc") <- "Get the focei control required for creating the nlmixr object"

#' @rdname nmObjGet
#' @export
nmObjGet.idLvl <- function(x, ...) {
  .obj <- x[[1]]
  .objEnv <- .obj$env
  if (exists("idLvl", .objEnv, inherits = FALSE)) {
    return(get("idLvl", envir = .objEnv, inherits = FALSE))
  }
  .data <- .obj$origData
  .env <- new.env(emptyenv())
  .foceiPreProcessData(.data, .env, .obj$ui, .obj$control$rxControl)
  .env$idLvl
}

#' @rdname nmObjGet
#' @export
nmObjGet.covLvl <- function(x, ...) {
  .obj <- x[[1]]
  .objEnv <- .obj$env
  if (exists("covLvl", .objEnv, inherits = FALSE)) {
    return(get("covLvl", envir = .objEnv, inherits = FALSE))
  }
  .data <- .obj$origData
  .env <- new.env(emptyenv())
  .foceiPreProcessData(.data, .env, .obj$ui, .obj$control$rxControl)
  .env$covLvl
}
# attr(nmObjGet.dataSav, "desc") <- "data that focei sees for optimization"

.dataMergeStub <- function(obj, preferFit = TRUE) {
  .env <- obj$env
  .origData <- obj$origData
  .origData$nlmixrRowNums <- seq_len(nrow(.origData))
  # add llikObs
  .llikObs <- FALSE
  if (exists("llikObs", obj$env, inherits = FALSE)) {
    if (length(obj$env$llikObs) == length(.origData$nlmixrRowNums)) {
      .origData$nlmixrLlikObs <- obj$env$llikObs
      .llikObs <- TRUE
    } else {
      .dataSav <- obj$dataSav
      if (length(.dataSav$nlmixrRowNums) == length(obj$env$llikObs)) {
        .llik0 <- data.frame(nlmixrRowNums = .dataSav$nlmixrRowNums, nlmixrLlikObs = obj$env$llikObs)
        .llik0 <- .llik0[.llik0$nlmixrRowNums != 0, ]
        .origData <- merge(.origData, .llik0, by = "nlmixrRowNums", all.x = TRUE)
        .origData <- .origData[order(.origData$nlmixrRowNums), ]
      } else {
        .nlmixrRowNums <- .dataSav[
          .dataSav$EVID == 0 | .dataSav$EVID == 2 | (.dataSav$EVID >= 9 & .dataSav$EVID <= 99),
          "nlmixrRowNums"
        ]
        .llikObs <- obj$env$llikObs[!is.na(obj$env$llikObs)]
        if (length(.nlmixrRowNums) == length(.llikObs)) {
          .llik0 <- data.frame(nlmixrRowNums = .nlmixrRowNums, nlmixrLlikObs = .llikObs)
          .llik0 <- .llik0[.llik0$nlmixrRowNums != 0, ]
          .origData <- merge(.origData, .llik0, by = "nlmixrRowNums", all.x = TRUE)
          .origData <- .origData[order(.origData$nlmixrRowNums), ]
        } else {
          warning("'nlmixrLlikObs' not added to dataset", call. = FALSE)
        }
      }
    }
  }
  .fitData <- as.data.frame(obj)
  if (is.null(.fitData$EVID)) {
    .fitData$EVID <- 0
  }
  if (is.null(.fitData$AMT)) {
    .fitData$AMT <- 0
  }
  .names <- tolower(names(.origData))
  .wid <- which(.names == "id")
  names(.origData)[.wid] <- "ID"
  .fitData$nlmixrRowNums <- .env$.rownum
  .share <- setdiff(intersect(names(.origData), names(.fitData)), c("ID", "nlmixrRowNums"))
  .record <- NULL
  if (preferFit) {
    .mv <- rxode2::rxModelVars(obj$ui)
    .isRecord <- (toupper(.share) %in% .dataMergeRecordCols | .share %in% c(obj$ui$allCovs, obj$table$keep)) &
      !(.share %in% c(.mv$lhs, .mv$state))
    .record <- .origData[, c("nlmixrRowNums", .share[.isRecord]), drop = FALSE]
    .origData <- .origData[, !(names(.origData) %in% .share)]
  } else {
    .fitData <- .fitData[, !(names(.fitData) %in% .share)]
  }
  if (inherits(.fitData$ID, "factor")) {
    # a subject that is not in the fit keeps its ID
    .lvl <- union(levels(.fitData$ID), paste(.origData$ID))
    .origData$ID <- factor(paste(.origData$ID), levels = .lvl)
    .fitData$ID <- factor(paste(.fitData$ID), levels = .lvl)
  }
  list(.origData, .fitData, .record)
}

# Shared columns that describe a data record, not something the model calculates
.dataMergeRecordCols <- c(
  "TIME",
  "DV",
  "AMT",
  "EVID",
  "CMT",
  "RATE",
  "DUR",
  "II",
  "ADDL",
  "SS",
  "MDV",
  "CENS",
  "LIMIT",
  "DVID"
)

#' Merge the original data and the fit
#'
#' With `preferFit`, a record without a row in the fit (like a dose) has no
#' values from the fit.  The columns that describe the record (like the time)
#' then come from the original data; columns the model calculates are `NA`.
#' @param obj nlmixr2 fit
#' @param preferFit for a column in both, keep the fit's instead of the data's
#' @param all.x keep the original records without a row in the fit
#' @param all.y keep the rows of the fit without an original record
#' @return merged data frame, in the order of the subjects and their records
#' @noRd
.dataMergeFit <- function(obj, preferFit, all.x = FALSE, all.y = FALSE) {
  .lst <- .dataMergeStub(obj, preferFit = preferFit)
  .ret <- merge(.lst[[1]], .lst[[2]], by = c("ID", "nlmixrRowNums"), all.x = all.x, all.y = all.y)
  # merge() can sort the row numbers as text (10 before 2)
  .ret <- .ret[order(.ret$ID, .ret$nlmixrRowNums), ]
  rownames(.ret) <- NULL
  if (preferFit) {
    .ret <- .dataMergeFillRecord(.ret, .lst[[3]])
  }
  .ret[, names(.ret) != "nlmixrRowNums"]
}

#' Fill the record columns where the fit has no value
#' @param ret merged data, with `nlmixrRowNums`
#' @param record record columns of the original data, with `nlmixrRowNums`
#' @return `ret` with the record columns filled
#' @noRd
.dataMergeFillRecord <- function(ret, record) {
  .m <- match(ret$nlmixrRowNums, record$nlmixrRowNums)
  for (.col in setdiff(names(record), "nlmixrRowNums")) {
    .val <- record[[.col]][.m]
    .cur <- ret[[.col]]
    if (is.numeric(.cur) && !is.numeric(.val)) {
      # the fit has text as numbers, which do not mix with the text
      ret[[.col]] <- .val
      next
    }
    .w <- which(is.na(.cur))
    if (is.factor(.cur)) {
      # a compartment number is the position in the compartment names
      .val <- if (is.numeric(.val)) {
        levels(.cur)[replace(.val, .val < 1, NA)]
      } else {
        as.character(.val)
      }
      levels(.cur) <- union(levels(.cur), .val[.w][!is.na(.val[.w])])
    } else if (is.factor(.val)) {
      .val <- as.character(.val)
    }
    .cur[.w] <- .val[.w]
    ret[[.col]] <- .cur
  }
  ret
}

#' @rdname nmObjGetData
#' @export
nmObjGetData.dataMergeLeft <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = FALSE, all.x = TRUE)
}
attr(
  nmObjGetData.dataMergeLeft,
  "desc"
) <- "left join between original and fit dataset (prefer columns in original dataset)"
attr(nmObjGetData.dataMergeLeft, "rstudio") <- data.frame(
  data = "prefer original",
  left = "original",
  right = "fit"
)

#' @rdname nmObjGetData
#' @export
nmObjGetData.dataMergeRight <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = FALSE, all.y = TRUE)
}
attr(
  nmObjGetData.dataMergeRight,
  "desc"
) <- "right join between original and fit dataset (prefer columns in original dataset)"
attr(nmObjGetData.dataMergeRight, "rstudio") <- data.frame(
  data = "prefer original",
  left = "original",
  right = "fit"
)

#' @rdname nmObjGetData
#' @export
nmObjGetData.dataMergeInner <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = FALSE)
}
attr(
  nmObjGetData.dataMergeInner,
  "desc"
) <- "inner join between original and fit dataset (prefer columns in original dataset)"
attr(nmObjGetData.dataMergeInner, "rstudio") <- data.frame(
  data = "prefer original",
  left = "original",
  right = "fit"
)


#' @rdname nmObjGetData
#' @export
nmObjGetData.dataMergeFull <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = FALSE, all.x = TRUE, all.y = TRUE)
}
attr(nmObjGetData.dataMergeFull, "desc") <-
  "full join between original and fit dataset (prefer columns in original dataset)"
attr(nmObjGetData.dataMergeFull, "rstudio") <- data.frame(
  data = "prefer original",
  left = "original",
  right = "fit"
)


#' @rdname nmObjGetData
#' @export
nmObjGetData.fitMergeLeft <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = TRUE, all.x = TRUE)
}
attr(nmObjGetData.fitMergeLeft, "desc") <- "left join between original and fit dataset (prefer columns in fit dataset)"
attr(nmObjGetData.fitMergeLeft, "rstudio") <- data.frame(
  data = "prefer fit",
  left = "original",
  right = "fit"
)


#' @rdname nmObjGetData
#' @export
nmObjGetData.fitMergeRight <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = TRUE, all.y = TRUE)
}
attr(
  nmObjGetData.fitMergeRight,
  "desc"
) <- "right join between original and fit dataset (prefer columns in fit dataset)"
attr(nmObjGetData.fitMergeRight, "rstudio") <- data.frame(
  data = "prefer fit",
  left = "original",
  right = "fit"
)


#' @rdname nmObjGetData
#' @export
nmObjGetData.fitMergeInner <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = TRUE)
}
attr(
  nmObjGetData.fitMergeInner,
  "desc"
) <- "inner join between original and fit dataset (prefer columns in fit dataset)"
attr(nmObjGetData.fitMergeInner, "rstudio") <- data.frame(
  data = "prefer fit",
  left = "original",
  right = "fit"
)


#' @rdname nmObjGetData
#' @export
nmObjGetData.fitMergeFull <- function(x, ...) {
  .dataMergeFit(x[[1]], preferFit = TRUE, all.x = TRUE, all.y = TRUE)
}
attr(nmObjGetData.fitMergeFull, "desc") <- "full join between original and fit dataset (prefer columns in fit dataset)"
attr(nmObjGetData.fitMergeFull, "rstudio") <- data.frame(
  data = "prefer fit",
  left = "original",
  right = "fit"
)


#' @rdname nmObjGet
#' @export
nmObjGet.parHist <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  if (exists("parHistData", envir = .env, inherits = FALSE)) {
    return(.parHistCalc(.env))
  }
  NULL
}
attr(nmObjGet.parHist, "desc") <- "Parameter History"

#' @rdname nmObjGet
#' @export
nmObjGet.parHistStacked <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  if (exists("parHistData", envir = .env, inherits = FALSE)) {
    .parHist <- .parHistCalc(.env)
    .iter <- .parHist$iter
    .ret <- data.frame(iter = .iter, stack(.parHist[, -1]))
    names(.ret) <- sub(
      "values",
      "val",
      sub("ind", "par", names(.ret))
    )
    return(.ret)
  }
  NULL
}
attr(nmObjGet.parHistStacked, "desc") <- "stacked parameter history"

#' @rdname nmObjGet
#' @export
nmObjGet.md5 <- function(x, ...) {
  .nlmixr2Md5(x[[1]])
}
attr(nmObjGet.md5, "rstudio") <- "md5"

#' @rdname nmObjGet
#' @export
nmObjGet.notes <- function(x, ...) {
  .notesFit(x[[1]])
}
attr(nmObjGet.notes, "rstudio") <- c("a", "b")

#' @rdname nmObjGet
#' @export
nmObjGet.sigma <- function(x, ...) {
  .sigma(x[[1]])
}
attr(nmObjGet.sigma, "rstudio") <- numeric(0)

#' @rdname nmObjGet
#' @export
nmObjGet.coefficients <- function(x, ...) {
  list(
    fixed = fixef(x[[1]]),
    random = ranef(x[[1]])
  )
}

#' @rdname nmObjGet
#' @export
nmObjGet.env <- function(x, ...) {
  x[[1]]
}
attr(nmObjGet.env, "rstudio") <- emptyenv()

#' @rdname nmObjGet
#' @export
nmObjGet.condition <- function(x, ...) {
  .env <- x[[1]]
  .objDf <- .env$objDf
  if (any(names(.objDf) == "Condition#(Cor)")) {
    .cn <- .objDf[, "Condition#(Cor)"]
    .cn <- .cn[!is.na(.cn)]
    return(.cn)
  }
  return(NULL)
}
attr(nmObjGet.condition, "rstudio") <- 1

#' @rdname nmObjGet
#' @export
nmObjGet.simInfo <- function(x, ...) {
  .simInfo(x[[1]])
}

#' @rdname nmObjGet
#' @export
nmObjGet.seed <- function(x, ...) {
  .env <- x[[1]]
  if (exists("saem", .env, inherits = FALSE)) {
    attr(get("saem", .env, inherits = FALSE), "saem.cfg")$seed
  }
  NULL
}
attr(nmObjGet.seed, "rstudio") <- 123456

#' @rdname nmObjGet
#' @export
nmObjGet.saemCfg <- function(x, ...) {
  .env <- x[[1]]
  if (!exists("saem", .env, inherits = FALSE)) {
    return(NULL)
  }
  attr(get("saem", .env, inherits = FALSE), "saem.cfg")
}

#' @rdname nmObjGet
#' @export
nmObjGet.saemMstep <- function(x, ...) {
  attr(nmObjGet.saem(x, ...), "saem.cfg")$saemMstep
}
attr(nmObjGet.saemMstep, "desc") <- "how saem's M-step updates each theta"

#' @export
nmObjGet.saemNmc <- function(x, ...) {
  # the chain count the fit ran, which resolves saemControl(nmc = "auto")
  .nmc <- attr(nmObjGet.saem(x, ...), "saem.cfg")$nmc
  if (is.null(.nmc)) {
    return(NA_integer_)
  }
  .nmc
}

#' @export
nmObjGet.saemEvtDf <- function(x, ...) {
  .obj <- x[[1]]
  .evt <- nmObjGet.dataSav(x, ...)
  .evt$ID <- .evt$ID - 1
  .evt
}
# attr(nmObjGet.saemEvtDf, "desc") <- "event data frame as seen by saem"

#' @export
nmObjGet.saemEvt <- function(x, ...) {
  as.matrix(nmObjGet.saemEvtDf(x, ...))
}
# attr(nmObjGet.saemEvtDf, "desc") <- "event matrix as seen by saem; stored in saem.cfg"

#' @export
nmObjGet.saemEvtMDf <- function(x, ...) {
  .nmc <- nmObjGet.saemNmc(x, ...)
  if (is.na(.nmc)) {
    stop("cannot figure out the number of mcmc simulations", call. = FALSE)
  }
  .evt <- nmObjGet.saemEvtDf(x, ...)
  .evtM <- .evt[rep(seq_len(dim(.evt)[1]), .nmc), ]
  .evtM$ID <- cumsum(c(FALSE, diff(.evtM$ID) != 0))
  .evtM
}
# attr(nmObjGet.saemEvtDf, "desc") <- "saem event data frame evtM for mcmc"

#' @export
nmObjGet.saemEvtM <- function(x, ...) {
  as.matrix(nmObjGet.saemEvtMDf(x, ...))
}
# attr(nmObjGet.saemEvtM, "desc") <- "saem event matrix evtM for mcmc; stored in saem.cfg"
attr(nmObjGet.saemEvtM, "rstudio") <- lotri::lotri(a + b ~ c(1, 0.1, 1))

#' @export
nmObjGet.saem <- function(x, ...) {
  .obj <- x[[1]]
  if (!exists("saem0", .obj, inherits = FALSE)) {
    return(NULL)
  }
  .saem <- .obj$saem0
  .saemCfg <- attr(.saem, "saem.cfg")
  # a fit saved before the kernel's event matrix was kept rebuilds it from the
  # data, which for an IOV fit lacks the occasion column
  if (is.null(.saemCfg$evt)) {
    .saemCfg$evt <- .obj$saemEvt
  }
  attr(.saem, "saem.cfg") <- .saemCfg
  .saem
}

#' @export
nmObjGet.innerModel <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  .mu2FitModels(.env)
  if (exists("foceiModel", envir = .env, inherits = FALSE)) {
    .model <- get("foceiModel", envir = .env, inherits = FALSE)
  } else if (exists("model", envir = .env, inherits = FALSE)) {
    .model <- get("model", envir = .env, inherits = FALSE)
  } else {
    return(NULL)
  }
  .model$inner
}

#' @export
nmObjGet.innerModelForce <- function(x, ...) {
  .inner <- nmObjGet.innerModel(x, ...)
  if (is.null(.inner)) {
    .obj <- x[[1]]
    .env <- .obj$env
    .env$model <- .linCmtDoseTableUi(.obj)$focei
    .inner <- .env$model$inner
    nmObjHandleModelObject(.env$model, .env)
  }
  .inner
}


#' @export
nmObjGet.ipredModel <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  .est <- .env$est
  .env <- list(.env)
  class(.env) <- .est
  nmObjGetIpredModel(.env)
}
attr(nmObjGet.ipredModel, "desc") <- "rxode2 ipred model for fit"

#' @export
nmObjGet.predOnlyModel <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  .est <- .env$est
  .env <- list(.env)
  class(.env) <- .est
  nmObjGetPredOnly(.env)
}
attr(nmObjGet.ipredModel, "desc") <- "rxode2 pred only model for fit"


#' Get the pred-only model for a fit depending on the object type
#'
#' By default it gets the focei models if available
#'
#' @param x nlmixr fit object
#'
#' @return rxode2 pred-only model
#'
#' @export
nmObjGetPredOnly <- function(x) {
  UseMethod("nmObjGetPredOnly")
}

#' @rdname nmObjGetPredOnly
#' @export
nmObjGetPredOnly.saem <- function(x) {
  .env <- x[[1]]
  .mu2FitModels(.env)
  .model <- NULL
  if (exists("saemModel", envir = .env, inherits = FALSE)) {
    .model <- get("saemModel", envir = .env, inherits = FALSE)
  } else if (exists("model", envir = .env, inherits = FALSE)) {
    .model <- get("model", envir = .env, inherits = FALSE)
  } else {
    stop("cannot find saem model components", call. = FALSE)
  }
  .model$predOnly
}

#' @rdname nmObjGetPredOnly
#' @export
nmObjGetPredOnly.default <- function(x) {
  .env <- x[[1]]
  .mu2FitModels(.env)
  .model <- NULL
  if (exists("foceiModel", envir = .env, inherits = FALSE)) {
    .model <- get("foceiModel", envir = .env, inherits = FALSE)
  } else if (exists("model", envir = .env, inherits = FALSE)) {
    .model <- get("model", envir = .env, inherits = FALSE)
  }
  .model$predOnly
}


#' Get the ipred model for a fit object depending on the object type
#'
#' By default it gets the focei models if available.
#'
#' @param x nlmixr fit object
#'
#' @return ipred `rxode2` model
#'
#' @export
nmObjGetIpredModel <- function(x) {
  UseMethod("nmObjGetIpredModel")
}

#' @rdname nmObjGetIpredModel
#' @export
nmObjGetIpredModel.saem <- function(x) {
  .env <- x[[1]]
  .mu2FitModels(.env)
  .model <- NULL
  if (exists("saemModel", envir = .env, inherits = FALSE)) {
    .model <- get("saemModel", envir = .env, inherits = FALSE)
  } else if (exists("model", envir = .env, inherits = FALSE)) {
    .model <- get("model", envir = .env, inherits = FALSE)
  } else {
    stop("cannot find saem model components", call. = FALSE)
  }
  .model$predOnly
}

#' @rdname nmObjGetIpredModel
#' @export
nmObjGetIpredModel.default <- function(x) {
  .env <- x[[1]]
  .mu2FitModels(.env)
  .model <- NULL
  if (exists("foceiModel", envir = .env, inherits = FALSE)) {
    .model <- get("foceiModel", envir = .env, inherits = FALSE)
  } else if (exists("model", envir = .env, inherits = FALSE)) {
    .model <- get("model", envir = .env, inherits = FALSE)
  }
  .inner <- .model$inner
  if (is.null(.inner)) {
    return(.model$predOnly)
  }
  .inner
}


#' @rdname nmObjGet
#' @export
nmObjGet.estimationModel <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  .est <- .env$est
  .env <- list(.env)
  class(.env) <- .est
  nmObjGetEstimationModel(.env)
}
attr(nmObjGet.ipredModel, "desc") <- "rxode2 estimation model for fit"

#' Get the estimation model for a fit object depending on the object type
#'
#' By default it gets the focei models if available.
#'
#' @param x nlmixr fit object
#'
#' @return returns the estimation `$model` for the estimation type
#'
#' @export
nmObjGetEstimationModel <- function(x) {
  UseMethod("nmObjGetEstimationModel")
}

#' @rdname nmObjGetIpredModel
#' @export
nmObjGetEstimationModel.saem <- function(x) {
  .env <- x[[1]]
  attr(.env$saem, "saem.cfg")$opt$.rx
}

#' @rdname nmObjGetIpredModel
#' @export
nmObjGetEstimationModel.default <- function(x) {
  .env <- x[[1]]
  .mu2FitModels(.env)
  .model <- NULL
  if (exists("foceiModel", envir = .env, inherits = FALSE)) {
    .model <- get("foceiModel", envir = .env, inherits = FALSE)
  } else if (exists("model", envir = .env, inherits = FALSE)) {
    .model <- get("model", envir = .env, inherits = FALSE)
  }
  .inner <- .model$inner
  if (is.null(.inner)) {
    return(.model$predOnly)
  }
  .inner
}
#' Create an estimation object
#'
#' @param x nlmixr2 object
#' @return  list(nlmixr2 environment) with class of the estimation procedure ran.
#' @author Matthew L. Fidler
#' @noRd
.createEstObject <- function(x) {
  if (inherits(x, "nlmixr2FitData")) {
    .env <- x$env
  } else {
    .env <- x
  }
  if (exists("est", envir = .env, inherits = FALSE)) {
    .est <- get("est", envir = .env, inherits = FALSE)
    .ret <- list(.env)
    class(.ret) <- .est
    return(.ret)
  } else {
    stop("Cannot figure out the estimation method", call. = FALSE)
  }
}

#' @rdname nmObjGet
#' @export
nmObjGet.atol <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "atol")
}

#' @rdname nmObjGet
#' @export
nmObjGet.rtol <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "rtol")
}

#' @rdname nmObjGet
#' @export
nmObjGet.maxstepsOde <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "maxsteps")
}

#' @rdname nmObjGet
#' @export
nmObjGet.hmin <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "hmin")
}

#' @rdname nmObjGet
#' @export
nmObjGet.hmax <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "hmax")
}

#' @rdname nmObjGet
#' @export
nmObjGet.hini <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "hini")
}

#' @rdname nmObjGet
#' @export
nmObjGet.maxordn <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "maxordn")
}

#' @rdname nmObjGet
#' @export
nmObjGet.maxords <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "maxords")
}

#' @rdname nmObjGet
#' @export
nmObjGet.methodOde <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "method")
}

#' @rdname nmObjGet
#' @export
nmObjGet.covsInterpolation <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), "covsInterpolation")
}

#' @rdname nmObjGet
#' @export
nmObjGet.control <- function(x, ...) {
  nmObjGetControl(.createEstObject(x[[1]]), ...)
}

#' Get an option for the estimation method
#'
#' By default it gets the focei models if available.
#'
#' @param x nlmixr fit object in a list.  The class is the
#'   estimation method used.
#' @param what What part of the rx solve are you attempting to get?
#' @return The estimation option based on `what`, for example
#'   `nlmixrObjGetRxSolve(x, "atol")` will get a double vector of
#'   absolute tolerances
#' @keywords internal
#' @export
nmObjGetRxSolve <- function(x, what) {
  UseMethod("nmObjGetRxSolve")
}

#' @rdname nmObjGetRxSolve
#' @export
nmObjGetRxSolve.default <- function(x, what) {
  .env <- x[[1]]
  .control <- nmObjGetControl(x)
  if (!any(names(.control) == "rxControl")) {
    return(NULL)
  }
  .lst <- .control$rxControl
  if (is.null(what)) {
    return(.lst)
  }
  .lst[[what]]
}

#' @rdname nmObjGet
#' @export
nmObjGet.simulationModel <- function(x, ...) {
  .env <- x[[1]]
  ## lowering the fit is a pure function of its model, but it is not cheap,
  ## and `rxode2::rxSolve()` on a fit asks for it on every single call
  ## (nlmixr2/rxode2#1289) -- see R/simModelCache.R
  .key <- .simModelCacheKey(.env)
  if (!is.null(.key)) {
    .cached <- .simModelCacheGet(.key)
    if (!is.null(.cached)) {
      return(.cached)
    }
  }
  .ret <- eval(rxode2::getBaseSimModel(.env))
  if (!is.null(.key)) {
    .simModelCacheSet(.key, .ret)
  }
  .ret
}

#' @rdname nmObjGet
#' @export
nmObjGet.rxControl <- function(x, ...) {
  nmObjGetRxSolve(.createEstObject(x[[1]]), NULL)
}

#' @rdname nmObjGet
#' @export
nmObjGet.mixList <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  if (exists("mixList", envir = .env, inherits = FALSE)) {
    return(get("mixList", envir = .env, inherits = FALSE))
  }
  NULL
}
attr(nmObjGet.mixList, "desc") <- "List of ETAs and posterior probabilities for each mixture component"
attr(nmObjGet.mixList, "rstudio") <- list(mix1 = data.frame(ID = 1L, prob = 0.8))

#' @rdname nmObjGet
#' @export
nmObjGet.mixNum <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  if (exists("mixNum", envir = .env, inherits = FALSE)) {
    return(get("mixNum", envir = .env, inherits = FALSE))
  }
  NULL
}
attr(nmObjGet.mixNum, "desc") <- "Data frame with ID and most likely mixture number per subject"
attr(nmObjGet.mixNum, "rstudio") <- data.frame(ID = 1L, mixnum = 1L)

#' @rdname nmObjGet
#' @export
nmObjGet.ranef <- function(x, ...) {
  .env <- x[[1]]
  if (!exists("ranef", envir = .env, inherits = FALSE)) {
    return(NULL)
  }
  .ret <- get("ranef", envir = .env, inherits = FALSE)
  if (is.null(.ret)) {
    return(NULL)
  }
  if (exists("mixNum", envir = .env, inherits = FALSE)) {
    .mn <- get("mixNum", envir = .env, inherits = FALSE)
    if (!is.null(.mn) && "mixnum" %in% names(.mn)) {
      # an IOV fit stores a ranef that already carries it
      .ret <- .ret[, names(.ret) != "mixnum", drop = FALSE]
      .ret <- merge(.ret, .mn[, c("ID", "mixnum"), drop = FALSE], by = "ID", all.x = TRUE, sort = FALSE)
    }
  }
  .ret
}
attr(nmObjGet.ranef, "desc") <- "Individual random effects (ETAs); includes mixnum column for mixture models"

#' @rdname nmObjGet
#' @export
nmObjGet.eta <- nmObjGet.ranef
attr(nmObjGet.eta, "desc") <- attr(nmObjGet.ranef, "desc")

attr(nmObjGet.rxControl, "desc") <- "rxode2 solving options"
