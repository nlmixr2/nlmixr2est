#' Average individual predictions across several candidate models
#'
#' Combines aligned prediction tables (fits or `rxSolve()` output) from
#' several models into one table of weighted-average predictions.
#'
#' Numeric columns that differ between models are averaged with the
#' per-subject weights; columns identical in every table (such as `DV`) are
#' kept unchanged.  A non-numeric column is kept when it is identical in
#' every table and dropped (with a message) otherwise, as is a column
#' missing from some tables.  The tables must have the same rows in the same
#' order, with matching `ID`, `TIME`, `EVID` and `CMT` (and `sim.id`)
#' columns, matched case-insensitively; tables without an `ID` column are
#' treated as a single subject.
#'
#' @param models list of two or more prediction tables (data frames,
#'   `nlmixr2` fits or `rxSolve()` results), one per model.  Names, when
#'   present, label the models in the returned weights.
#' @param weights `"aic"` or `"bic"` for Akaike-style weights
#'   `exp(-0.5 * (IC - min(IC)))` from fits' `AIC()`/`BIC()`, `"obji"` for
#'   per-subject weights from each fit's individual objective contributions
#'   (`fit$etaObf$OBJI`, FOCEi-family fits), a numeric vector with one
#'   weight per model, or a matrix
#'   with one row per subject and one column per model (rows matched to the
#'   subject IDs through the row names when present, otherwise in order of
#'   first appearance).  Weights are normalised to sum to 1 per subject.
#' @return a data frame of the averaged predictions, with the normalised
#'   subject-by-model weight matrix in its `"weights"` attribute.
#' @author Matthew L. Fidler
#' @export
#' @examples
#' d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), DV = 1:4)
#' m1 <- cbind(d, IPRED = c(1, 2, 3, 4))
#' m2 <- cbind(d, IPRED = c(3, 4, 5, 6))
#' nlmixr2ModelAverage(list(m1 = m1, m2 = m2), weights = c(1, 3))
nlmixr2ModelAverage <- function(models, weights) {
  if (!is.list(models) || is.data.frame(models) || length(models) < 2L) {
    stop("'models' must be a list of two or more prediction tables", call. = FALSE)
  }
  .names <- .modelAverageNames(models)
  if (is.character(weights)) {
    weights <- .modelAverageFitWeights(models, weights)
  }
  .tabs <- lapply(seq_along(models), function(i) {
    .t <- models[[i]]
    if (!is.data.frame(.t)) {
      stop(sprintf("model %d is not a data frame or fit", i), call. = FALSE)
    }
    .t <- as.data.frame(.t)
    class(.t) <- "data.frame"
    .t
  })
  .keys <- .modelAverageCheckKeys(.tabs)
  .idCol <- .keys[tolower(.keys) == "id"]
  .id <- if (length(.idCol) == 0L) {
    rep("1", nrow(.tabs[[1]]))
  } else {
    as.character(.tabs[[1]][[.idCol]])
  }
  .w <- .modelAverageWeightMatrix(weights, unique(.id), .names)
  .wRow <- .w[match(.id, rownames(.w)), , drop = FALSE]
  .ret <- .modelAverageColumns(.tabs, .keys, .wRow, .names)
  attr(.ret, "weights") <- .w
  .ret
}

#' Unique labels for the candidate models
#'
#' @param models list of models
#' @return the list names, with `model<k>` for a missing or empty name, made
#'   unique
#' @noRd
#' @author Matthew L. Fidler
.modelAverageNames <- function(models) {
  .names <- names(models)
  if (is.null(.names)) {
    .names <- rep("", length(models))
  }
  .blank <- is.na(.names) | .names == ""
  .names[.blank] <- paste0("model", which(.blank))
  make.unique(.names)
}

#' Model-averaging weights from the fits' objective functions
#'
#' @param models list of fits
#' @param type "aic", "bic" or "obji"
#' @return unnormalised weight vector, or an ID-by-model matrix for "obji"
#' @noRd
#' @author Matthew L. Fidler
.modelAverageFitWeights <- function(models, type) {
  type <- match.arg(type, c("aic", "bic", "obji"))
  .isFit <- vapply(models, inherits, logical(1), "nlmixr2FitCore")
  if (!all(.isFit)) {
    stop(
      sprintf(
        "weights = \"%s\" needs nlmixr2 fits; model %d is not one",
        type,
        which(!.isFit)[1]
      ),
      call. = FALSE
    )
  }
  .akaike <- function(ic) exp(-0.5 * (ic - min(ic)))
  if (type != "obji") {
    .f <- switch(type, aic = stats::AIC, bic = stats::BIC)
    return(.akaike(vapply(models, function(m) as.numeric(.f(m)), numeric(1))))
  }
  .obji <- lapply(seq_along(models), function(i) {
    .eo <- models[[i]]$etaObf
    if (is.null(.eo) || !("OBJI" %in% names(.eo)) || anyNA(.eo$OBJI)) {
      stop(
        sprintf(
          "model %d has no individual objective contributions (OBJI)",
          i
        ),
        call. = FALSE
      )
    }
    stats::setNames(.eo$OBJI, as.character(.eo$ID))
  })
  .ids <- names(.obji[[1]])
  .m <- vapply(
    seq_along(.obji),
    function(i) {
      .v <- .obji[[i]][.ids]
      if (anyNA(.v) || length(.obji[[i]]) != length(.ids)) {
        stop(sprintf("model %d does not have the same IDs as model 1", i), call. = FALSE)
      }
      .v
    },
    numeric(length(.ids))
  )
  .m <- matrix(.m, nrow = length(.ids), dimnames = list(.ids, NULL))
  t(apply(.m, 1, .akaike))
}

#' Check that prediction tables share the same key rows
#'
#' @param tabs list of data frames
#' @return the key column names, as spelled in the first table
#' @noRd
#' @author Matthew L. Fidler
.modelAverageCheckKeys <- function(tabs) {
  .ref <- tabs[[1]]
  .all <- tolower(unlist(lapply(tabs, names)))
  .lkeys <- intersect(c("sim.id", "id", "time", "evid", "cmt"), .all)
  .col <- function(t, k) names(t)[tolower(names(t)) == k]
  for (i in seq_along(tabs)) {
    .t <- tabs[[i]]
    if (nrow(.t) != nrow(.ref)) {
      stop(
        sprintf(
          "prediction table %d has %d rows; table 1 has %d",
          i,
          nrow(.t),
          nrow(.ref)
        ),
        call. = FALSE
      )
    }
    for (.k in .lkeys) {
      .c <- .col(.t, .k)
      if (length(.c) != 1L) {
        stop(sprintf("prediction table %d lacks the '%s' column", i, .k), call. = FALSE)
      }
      if (i == 1L) {
        next
      }
      .a <- .ref[[.col(.ref, .k)]]
      .b <- .t[[.c]]
      if (is.numeric(.a) && is.numeric(.b)) {
        .a <- as.double(.a)
        .b <- as.double(.b)
      } else {
        .a <- as.character(.a)
        .b <- as.character(.b)
      }
      .diff <- !mapply(identical, .a, .b, USE.NAMES = FALSE)
      if (any(.diff)) {
        stop(
          sprintf(
            "prediction table %d does not match table 1 in '%s' (first at row %d)",
            i,
            .c,
            which(.diff)[1]
          ),
          call. = FALSE
        )
      }
    }
  }
  vapply(.lkeys, function(k) .col(.ref, k), character(1), USE.NAMES = FALSE)
}

#' Normalise model-averaging weights to a subject-by-model matrix
#'
#' @param weights numeric vector (one per model) or subject-by-model matrix
#' @param ids unique subject IDs (character) in order of appearance
#' @param modelNames model labels
#' @return matrix with one row per ID (row names = IDs) summing to 1
#' @noRd
#' @author Matthew L. Fidler
.modelAverageWeightMatrix <- function(weights, ids, modelNames) {
  .nm <- length(modelNames)
  if (is.matrix(weights)) {
    if (ncol(weights) != .nm) {
      stop(
        sprintf(
          "'weights' matrix has %d columns; expected one per model (%d)",
          ncol(weights),
          .nm
        ),
        call. = FALSE
      )
    }
    if (!is.null(rownames(weights))) {
      .i <- match(ids, rownames(weights))
      if (anyNA(.i)) {
        stop(
          sprintf(
            "'weights' has no row for ID: %s",
            paste(ids[is.na(.i)], collapse = ", ")
          ),
          call. = FALSE
        )
      }
      weights <- weights[.i, , drop = FALSE]
    } else if (nrow(weights) != length(ids)) {
      stop(
        sprintf(
          "'weights' matrix has %d rows; expected one per ID (%d)",
          nrow(weights),
          length(ids)
        ),
        call. = FALSE
      )
    }
  } else if (is.numeric(weights) && length(weights) == .nm) {
    weights <- matrix(weights, nrow = length(ids), ncol = .nm, byrow = TRUE)
  } else {
    stop(
      sprintf(
        "'weights' must be a numeric vector of length %d or an ID-by-model matrix",
        .nm
      ),
      call. = FALSE
    )
  }
  if (!is.numeric(weights) || anyNA(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    stop("'weights' must be finite and non-negative", call. = FALSE)
  }
  .s <- rowSums(weights)
  if (any(.s <= 0)) {
    stop("'weights' must have a positive sum for every ID", call. = FALSE)
  }
  .w <- weights / .s
  dimnames(.w) <- list(ids, modelNames)
  .w
}

#' Combine the columns of aligned prediction tables
#'
#' @param tabs list of aligned data frames
#' @param keys key column names
#' @param wRow row-by-model weight matrix
#' @param modelNames model labels
#' @return averaged data frame
#' @noRd
#' @author Matthew L. Fidler
.modelAverageColumns <- function(tabs, keys, wRow, modelNames) {
  .ref <- tabs[[1]]
  .ret <- .ref[, keys, drop = FALSE]
  .dropped <- character(0)
  .cols <- unique(unlist(lapply(tabs, names)))
  for (.c in .cols[!(tolower(.cols) %in% tolower(keys))]) {
    if (!all(vapply(tabs, function(t) .c %in% names(t), logical(1)))) {
      .dropped <- c(.dropped, .c)
      next
    }
    .vals <- lapply(tabs, function(t) t[[.c]])
    if (all(vapply(.vals[-1], identical, logical(1), .vals[[1]]))) {
      .ret[[.c]] <- .vals[[1]]
    } else if (all(vapply(.vals, is.numeric, logical(1)))) {
      .ret[[.c]] <- Reduce(
        `+`,
        lapply(seq_along(.vals), function(m) {
          wRow[, m] * as.double(.vals[[m]])
        })
      )
    } else {
      .dropped <- c(.dropped, .c)
    }
  }
  if (length(.dropped) > 0L) {
    message(
      "model averaging dropped columns that are non-numeric and differ ",
      "between models, or are missing from some: ",
      paste(.dropped, collapse = ", ")
    )
  }
  .ret[, intersect(.cols, names(.ret)), drop = FALSE]
}
