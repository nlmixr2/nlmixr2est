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
#' columns, matched case-insensitively.
#'
#' @param models list of two or more prediction tables (data frames,
#'   `nlmixr2` fits or `rxSolve()` results), one per model.  Names, when
#'   present, label the models in the returned weights.
#' @param weights a numeric vector with one weight per model, or a matrix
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
  .names <- names(models)
  if (is.null(.names) || any(.names == "")) {
    .names <- paste0("model", seq_along(models))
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
  if (length(.idCol) == 0L) {
    stop("the prediction tables need an 'ID' column", call. = FALSE)
  }
  .id <- as.character(.tabs[[1]][[.idCol]])
  .w <- .modelAverageWeightMatrix(weights, unique(.id), .names)
  .wRow <- .w[match(.id, rownames(.w)), , drop = FALSE]
  .ret <- .modelAverageColumns(.tabs, .keys, .wRow, .names)
  attr(.ret, "weights") <- .w
  .ret
}

#' Check that prediction tables share the same key rows
#'
#' @param tabs list of data frames
#' @return the key column names (as spelled in the first table)
#' @noRd
#' @author Matthew L. Fidler
.modelAverageCheckKeys <- function(tabs) {
  .ref <- tabs[[1]]
  .keys <- names(.ref)[tolower(names(.ref)) %in% c("sim.id", "id", "time", "evid", "cmt")]
  for (i in seq_along(tabs)[-1]) {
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
    for (.k in .keys) {
      .c <- names(.t)[tolower(names(.t)) == tolower(.k)]
      if (length(.c) != 1L) {
        stop(sprintf("prediction table %d lacks the '%s' column", i, .k), call. = FALSE)
      }
      .a <- .ref[[.k]]
      .b <- .t[[.c]]
      .same <- if (is.numeric(.a) && is.numeric(.b)) {
        identical(as.double(.a), as.double(.b))
      } else {
        identical(as.character(.a), as.character(.b))
      }
      if (!.same) {
        .row <- which(!mapply(identical, as.character(.a), as.character(.b)))[1]
        stop(
          sprintf(
            "prediction table %d does not match table 1 in '%s' (first at row %d)",
            i,
            .k,
            .row
          ),
          call. = FALSE
        )
      }
    }
  }
  .keys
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
  for (.c in setdiff(.cols, keys)) {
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
