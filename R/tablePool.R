#' Load the compiled models that C++ is about to bind by name
#'
#' The C++ setups take a model's entry points with `R_GetCCallable()`, which
#' still answers for a dll that was unloaded (every estimation starts with
#' `rxode2::rxUnloadAll()`), with the addresses it had then.  A model object
#' kept in the session (the augmented outer model) is not loaded by being
#' returned again, so solving through it crashed R.
#'
#' @param models list of models; elements that are not rxode2 models are skipped
#' @return nothing; an error when a model cannot be loaded, since binding it would crash R
#' @noRd
.nlmixr2estLoadModels <- function(models) {
  for (.m in models) {
    if (inherits(.m, "rxode2") && !isTRUE(rxode2::rxLoad(.m))) {
      stop("a compiled model of the fit could not be loaded", call. = FALSE)
    }
  }
  invisible()
}

#' Set up the post-fit table models in the ODE-swap pool
#'
#' Builds one solve pool over the fit's translated events, sized for the larger
#' of `inner` and `predOnly`, and registers both as pool slots (#1356).
#'
#' @param fit focei style fit
#' @param inner the table's ipred/pred model (`fit$innerModel`), or `NULL`
#' @param predOnly the display-column model (`fit$predOnlyModel`), or `NULL`
#' @param pars parameters the pool is built with (one row per subject)
#' @param method rxode2 ODE method name
#' @param atol,rtol ODE tolerances
#' @param keep data columns rxode2 keeps for the rows (rxode2's walk only),
#'   or `NULL`
#' @param iCov each subject's mixture assignment (`.residMixIcov()`), or `NULL`
#' @return named logical: whether each model can be solved in the pool
#' @author Matthew L. Fidler
#' @noRd
.tablePoolSetup <- function(fit, inner, predOnly, pars, method, atol, rtol, keep = NULL, iCov = NULL) {
  # Loaded BEFORE the pool is built, since a load rebinds rxode2's model
  # globals to that model.
  .nlmixr2estLoadModels(list(predOnly, inner))
  .nlmixr2estSetModelBand(list(predOnly, inner), tryCatch(fit$control$rxControl, error = function(e) NULL))
  .pool <- tablePoolDeclare_(inner, predOnly)
  if (is.null(.pool)) {
    return(c(inner = FALSE, predOnly = FALSE))
  }
  .covsi <- .residCovsInterpolation(fit)
  .rxSolveNonmem(
    .pool,
    .foceiParsForModel(.pool, pars),
    fit$dataSav,
    atol = atol,
    rtol = rtol,
    maxsteps = fit$maxstepsOde,
    hmin = fit$hmin,
    hmax = fit$hmax,
    hini = fit$hini,
    maxordn = fit$maxordn,
    maxords = fit$maxords,
    method = rxode2::odeMethodToInt(method),
    tolFactor = fit$env$tolFactor,
    covsInterpolation = .covsi$covsInterpolation,
    naInterpolation = .covsi$naInterpolation,
    nonmem = .covsi$nonmem,
    keep = keep,
    # addCov = TRUE would drop a kept covariate (DV of a count endpoint) from
    # the keep columns, as the rxSolve() route's ipred solve does not
    addCov = FALSE,
    iCov = iCov,
    warnIdSort = FALSE,
    .setupOnly = 1L
  )
  tablePoolRegister_(inner, predOnly)
}

#' Solve one table model in the pool
#'
#' @param model the model, which must be the one registered for `slot`
#' @param slot `"inner"` or `"predOnly"`
#' @param pars named parameter vector (all subjects) or matrix (one row per
#'   subject)
#' @param lhs,state lhs/state names to output as columns
#' @param sens lhs names to return as sparse triplets instead
#' @param cov model parameters (covariates) to output, as interpolated
#' @param tbs output `rxLambda`/`rxYj`/`rxLow`/`rxHi`
#' @param doDose `NA` to walk the observation rows in nlmixr2est, otherwise
#'   rxSolve()'s addDosing code for rxode2's own walk (`.tablePoolDoDose()`)
#' @param keep read rxode2's keep columns (rxode2's walk only)
#' @return list: `id` (subject index), `rec` (0-based record within the
#'   subject), `evid`, `time`, `vals` (data frame of the requested columns),
#'   `sens` (triplets) and `rowsOk`; with rxode2's walk also `resetno`,
#'   `dose` (cmt, ss, amt, rate, dur, ii), `dull` and `keep`
#' @author Matthew L. Fidler
#' @noRd
.tablePoolSolve <- function(
  model,
  slot,
  pars,
  lhs = character(0),
  state = character(0),
  sens = character(0),
  cov = character(0),
  tbs = FALSE,
  doDose = NA_integer_,
  keep = FALSE
) {
  .mv <- rxode2::rxModelVars(model)
  if (is.null(dim(pars))) {
    pars <- matrix(pars, nrow = 1L, dimnames = list(NULL, names(pars)))
  } else {
    pars <- as.matrix(pars)
  }
  pars <- .foceiParsForModel(model, pars)
  .idx <- function(x, from) {
    .i <- match(x, from)
    if (anyNA(.i)) {
      # the rxSolve() route then gives its own answer (or error)
      .tablePoolStop("model")
    }
    as.integer(.i - 1L)
  }
  .ret <- tablePoolSolve_(
    switch(slot, inner = 0L, predOnly = 1L),
    pars,
    .idx(colnames(pars), .mv$params),
    .idx(lhs, .mv$lhs),
    .idx(sens, .mv$lhs),
    .idx(state, .mv$state),
    .idx(cov, .mv$params),
    tbs,
    as.integer(doDose),
    keep
  )
  .vals <- as.data.frame(.ret$vals)
  names(.vals) <- c(lhs, state, cov, if (tbs) c("rxLambda", "rxYj", "rxLow", "rxHi"))
  if (!is.na(doDose)) {
    # a string lhs or a covariate with levels is a factor, as rxSolve() makes it
    .str <- c(intersect(lhs, names(.mv$lhsStr)[as.logical(.mv$lhsStr)]), cov)
    .lv <- tablePoolLevels_(as.character(.str))
    for (.n in names(.lv)[!vapply(.lv, is.null, logical(1))]) {
      .vals[[.n]] <- .tablePoolFactor(.vals[[.n]], .lv[[.n]])
    }
  }
  .ret$vals <- .vals
  if (!is.null(.ret$dose) && ncol(.ret$dose) == 6L) {
    colnames(.ret$dose) <- c("cmt", "ss", "amt", "rate", "dur", "ii")
  }
  .ret
}

#' A level-index column as a factor, as rxSolve() writes one
#'
#' @param x level indices (1-based)
#' @param levels the levels
#' @return factor; an index outside the levels is `NA`
#' @noRd
.tablePoolFactor <- function(x, levels) {
  .i <- as.integer(x)
  .i[is.na(.i) | .i < 1L | .i > length(levels)] <- NA_integer_
  structure(.i, levels = as.character(levels), class = "factor")
}

#' Whether rxode2 gives the pool its own output-record walk and keep columns
#'
#' rxode2's pointer-table slots 105-112; without them the pool walks the
#' observation rows itself and cannot lay out dosing rows.
#' @noRd
.tablePoolRxWalk <- function() {
  isTRUE(tablePoolHasRxWalk_())
}

#' rxSolve()'s output code for the table's `addDosing`/`subsetNonmem`
#'
#' @noRd
.tablePoolDoDose <- function(addDosing, subsetNonmem) {
  if (!isTRUE(addDosing)) {
    return(0L)
  }
  if (isTRUE(subsetNonmem)) 3L else 2L
}

#' The sparse sensitivities of the rows kept
#'
#' @param sens `rxSens` triplets (1-based rows)
#' @param keep logical, the rows kept
#' @return the triplets of the kept rows, renumbered
#' @noRd
.tablePoolSensRows <- function(sens, keep) {
  .new <- cumsum(keep)
  .w <- keep[sens$i]
  sens$x <- sens$x[.w]
  sens$k <- sens$k[.w]
  sens$i <- as.integer(.new[sens$i[.w]])
  sens$nrow <- as.integer(sum(keep))
  sens
}

#' Add rxSolve()'s dose columns, in its order, to a table frame
#'
#' `addDosing = TRUE` gives evid, cmt, ss, amt, rate, dur and ii, without the
#' ones no row uses (rxode2's dull flags); `addDosing = NA` gives evid and amt.
#'
#' @param df frame holding the id column
#' @param r `.tablePoolSolve()` result through rxode2's walk
#' @param doDose rxSolve()'s addDosing code
#' @noRd
.tablePoolDoseCols <- function(df, r, doDose) {
  df$evid <- r$evid
  if (doDose >= 2L) {
    .d <- r$dose
    df$cmt <- as.integer(.d[, "cmt"])
    if (!r$dull[["ss"]]) {
      df$ss <- as.integer(.d[, "ss"])
    }
    df$amt <- .d[, "amt"]
    for (.c in c("rate", "dur", "ii")) {
      if (!r$dull[[.c]]) df[[.c]] <- .d[, .c]
    }
  } else {
    df$amt <- r$dose[, "amt"]
  }
  df
}

# ODE methods the pool solves when rxode2 cannot say which solves rxSolve()
# refuses (rxDfSolveRefused(), slot 113); with it, every method pools
.tablePoolMethods <- c("liblsoda", "lsoda", "dop853")

#' Whether the pool may solve with ODE method `method`
#'
#' @noRd
.tablePoolMethodOk <- function(method) {
  isTRUE(.rxode2Optional()[["dfSolveRefused"]]) || method %in% .tablePoolMethods
}

.tablePoolEnv <- new.env(parent = emptyenv())
.tablePoolEnv$declineN <- 0L
.tablePoolEnv$rebuildN <- 0L
.tablePoolEnv$pooledN <- 0L
.tablePoolEnv$lastDecline <- NA_character_

#' Counters of the pooled table route
#'
#' @return list: `pooledN` (pooled table predictions), `declineN` and
#'   `lastDecline` (fell back to rxSolve()), `rebuildN` (pool rebuilt for an
#'   ODE method or tolerance change)
#' @noRd
.tablePoolInfo <- function() {
  as.list(.tablePoolEnv)
}

.tablePoolDecline <- function(why) {
  .tablePoolEnv$declineN <- .tablePoolEnv$declineN + 1L
  .tablePoolEnv$lastDecline <- why
  NULL
}

.tablePoolStop <- function(why) {
  stop(structure(class = c("tablePoolDecline", "error", "condition"), list(message = why, call = NULL)))
}

#' Why the pooled route cannot make this fit's table, or `NULL`
#'
#' @noRd
.tablePoolWhyNot <- function(fit, models, keep, addDosing) {
  if (!isFALSE(addDosing) && !.tablePoolRxWalk()) {
    return("rxode2")
  }
  if (!.tablePoolMethodOk(.residOdeMethodName(fit$methodOde))) {
    return("method")
  }
  if (!is.null(fit$foceiControl$rxControl$scale)) {
    return("scale")
  }
  .data <- fit$dataSav
  # rxode2's walk takes the keep columns from rxode2, which leaves out (and
  # warns about) one the data lacks, as the rxSolve() route does
  if (!all(keep %in% names(.data)) && !.tablePoolRxWalk()) {
    return("rxode2")
  }
  # rxode2 solves a smaller model in the pool through its ODE route, which a
  # linCmt() model does not have (a mixture's EBE model is linCmt() without
  # the sensitivities the inner model has)
  .neq <- vapply(models, function(m) length(rxode2::rxModelVars(m)$state), integer(1))
  .lin <- vapply(models, function(m) isTRUE(rxode2::rxModelVars(m)$flags[["linCmt"]] > 0L), logical(1))
  if (any(.lin & .neq < max(.neq))) {
    return("linCmt")
  }
  .evid <- .data[[which(toupper(names(.data)) == "EVID")[1]]]
  if (is.null(.evid)) {
    return("evid")
  }
  # resets, mtime() records and string lhs need rxode2's own record walk
  if (.tablePoolRxWalk()) {
    return(NULL)
  }
  if (any(.evid == 3L | (.evid >= 10L & .evid <= 99L))) {
    return("rxode2")
  }
  for (.m in models) {
    .mv <- rxode2::rxModelVars(.m)
    if (isTRUE(.mv$nMtime > 0L) || any(.mv$lhsStr != 0L) || length(.mv$strAssign) > 0L) {
      return("rxode2")
    }
  }
  NULL
}

#' The ipred/pred list of `.foceiPredIpredList()`, solved in the ODE-swap pool
#'
#' Returns `NULL` (and counts it) when the pooled route does not cover the fit,
#' and the caller solves with rxSolve() instead.  The eta sensitivities are not
#' columns of the frames but their sparse `rxSens` attribute, read by
#' `cwresCalc`.
#'
#' @inheritParams .foceiPredIpredList
#' @param keep columns to carry from the data
#' @return list as `.foceiPredIpredList()`, or `NULL`
#' @author Matthew L. Fidler
#' @noRd
.tablePoolPredIpredList <- function(fit, thetaEtaParameters, keep, predOnly, addDosing, subsetNonmem = TRUE) {
  if (!isTRUE(getOption("nlmixr2.tablePool", TRUE))) {
    return(NULL)
  }
  .po <- fit$predOnlyModel
  .inner <- if (predOnly) NULL else fit$innerModel
  if (is.null(.po)) {
    return(.tablePoolDecline("model"))
  }
  .why <- .tablePoolWhyNot(fit, c(list(.po), if (!is.null(.inner)) list(.inner)), keep, addDosing)
  if (!is.null(.why)) {
    return(.tablePoolDecline(.why))
  }
  .ret <- tryCatch(
    .tablePoolPredIpredList0(fit, thetaEtaParameters, keep, .inner, .po, addDosing, subsetNonmem),
    tablePoolDecline = function(e) {
      .tablePoolDecline(conditionMessage(e))
    }
  )
  if (!is.null(.ret)) {
    .tablePoolEnv$pooledN <- .tablePoolEnv$pooledN + 1L
  }
  .ret
}

#' Seed state of rxode2 and of R, to put back after the pooled solves
#'
#' @noRd
.tablePoolSeedSave <- function() {
  list(rx = rxode2::rxGetSeed(), r = get0(".Random.seed", envir = globalenv(), inherits = FALSE))
}

#' Leave the seed where the rxSolve() route would have
#'
#' Each rxSolve() advances rxode2's running seed by its subjects and cores (or,
#' unseeded, seeds threefry from R's RNG a few times), and the pooled solves take
#' none.  Later draws (the censored-DV imputation, a following simulation) must
#' not depend on which route made the table, so restore the state and take what
#' the rxSolve() calls of the other route take, through rxode2's own seed
#' function.
#'
#' @param st `.tablePoolSeedSave()` from before the pooled solves
#' @param step rxode2 seed advance of those calls, summed (seeded)
#' @param draws seeds those calls take from R's RNG, summed (unseeded)
#' @noRd
.tablePoolSeedAdvance <- function(st, step, draws) {
  if (st$rx != -1) {
    rxode2::rxSetSeed(st$rx)
    tablePoolSeedAdvance_(1L, as.integer(step))
    return(invisible())
  }
  if (is.null(st$r)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", st$r, envir = globalenv())
  }
  tablePoolSeedAdvance_(as.integer(draws), 1L)
  invisible()
}

#' Number of seeds rxode2 took from R's RNG between two of its states
#'
#' An unseeded rxSolve() takes one seed from R's RNG for each seed it hands
#' out.  How many that is belongs to rxode2, so the seeds of the set-up-only
#' solve (its engine seeds) are counted, replaying rxode2's own seed function,
#' rather than assumed.  Only for an unseeded rxode2.
#'
#' @param r0 `.Random.seed` before the solve, or `NULL`
#' @param default value when the seeds cannot be counted
#' @param max most seeds looked for
#' @noRd
.tablePoolRDraws <- function(r0, default = 1L, max = 32L) {
  .now <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (is.null(r0) || is.null(.now)) {
    return(default)
  }
  on.exit(assign(".Random.seed", .now, envir = globalenv()))
  assign(".Random.seed", r0, envir = globalenv())
  for (.k in seq_len(max + 1L) - 1L) {
    if (identical(get(".Random.seed", envir = globalenv()), .now)) {
      return(.k)
    }
    tablePoolSeedAdvance_(1L, 1L)
  }
  default
}

.tablePoolPredIpredList0 <- function(fit, thetaEtaParameters, keep, inner, po, addDosing = FALSE, subsetNonmem = TRUE) {
  on.exit(tablePoolFree_(), add = TRUE)
  .seed <- .tablePoolSeedSave()
  # per-solve seed step and R draws of the current pool, and their sums over
  # the solves made, updated by the closures below; summed per solve since a
  # rebuild (another method) can change them
  .acc <- new.env(parent = emptyenv())
  .acc$step <- 0L
  .acc$draws <- 1L
  .acc$stepSum <- 0
  .acc$drawsSum <- 0L
  .done <- FALSE
  on.exit(
    if (.done) {
      .tablePoolSeedAdvance(.seed, .acc$stepSum, .acc$drawsSum)
    } else {
      .tablePoolSeedAdvance(.seed, 0, 0L)
    },
    add = TRUE
  )
  .data <- fit$dataSav
  .ipar <- thetaEtaParameters$ipred
  .ppar <- thetaEtaParameters$pred
  # rxode2's own walk lays out the rows (and their keep columns) when this
  # rxode2 has it; otherwise only observation rows, walked here
  .rxWalk <- .tablePoolRxWalk()
  .doDose <- if (.rxWalk) .tablePoolDoDose(addDosing, subsetNonmem) else NA_integer_
  # each subject's mixture assignment, as the rxSolve() route passes it
  .mix <- .residMixIcovState(fit, c(list(po), if (!is.null(inner)) list(inner)))
  .need <- c(inner = !is.null(inner), predOnly = TRUE)
  on.exit(
    {
      rxode2::rxEventSensDeactivate()
      odeSwapEsNoteInstalled_(-1L)
    },
    add = TRUE
  )
  .st <- new.env(parent = emptyenv())
  .st$key <- NULL
  .ensure <- function(method, atol, rtol) {
    .key <- list(method, atol, rtol)
    if (identical(.st$key, .key)) {
      return(invisible())
    }
    if (!.tablePoolMethodOk(method)) {
      .tablePoolStop("method")
    }
    if (!is.null(.st$key)) {
      .tablePoolEnv$rebuildN <- .tablePoolEnv$rebuildN + 1L
    }
    .st$key <- NULL
    # a set-up-only rxSolve() advances the seed by the cores a full solve
    # takes on top of its subjects; the state before it is taken inside the
    # callback, so a refused iCov attempt is not counted
    .ok <- .residMixIcovSolve(.mix, function(iCov) {
      .st$s0 <- rxode2::rxGetSeed()
      .st$r0 <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
      .tablePoolSetup(fit, inner, po, .ipar, method, atol, rtol, keep = if (.rxWalk) keep, iCov = iCov)
    })
    if (.st$s0 != -1) {
      .acc$step <- length(.start) + (rxode2::rxGetSeed() - .st$s0)
    } else {
      # a full solve takes one more seed than the set-up-only one: the
      # solver's own
      .acc$draws <- .tablePoolRDraws(.st$r0, default = 0L) + 1L
    }
    if (!all(.ok[.need])) {
      .tablePoolStop("register")
    }
    # the inner model's event ("jump") sensitivity shape, installed after the
    # loads above (loading a model rebinds it), as .foceiFitInternal() does
    if (
      !is.null(inner) &&
        isTRUE(tryCatch(rxode2::rxEventSensLoadModel(inner), error = function(e) FALSE))
    ) {
      odeSwapEsNoteInstalled_(1L)
    } else {
      odeSwapEsNoteInstalled_(-1L)
    }
    .st$key <- .key
    invisible()
  }
  .solve <- function(what, model, slot, pars, ...) {
    .residSolveWithFallback(
      fit,
      what,
      function(method, atol, rtol) {
        .ensure(method, atol, rtol)
        .acc$stepSum <- .acc$stepSum + .acc$step
        .acc$drawsSum <- .acc$drawsSum + .acc$draws
        .r <- .tablePoolSolve(model, slot, pars, ..., doDose = .doDose, keep = .rxWalk)
        if (!isTRUE(.r$rowsOk)) {
          .tablePoolStop("rows")
        }
        # rxSolve() would stop here rather than return NA rows: let it, with
        # its own error
        if (isTRUE(.r$refused > 0L)) {
          .tablePoolStop("refused")
        }
        .r
      },
      predOf = function(x) x$vals$rx_pred_
    )
  }
  # each subject's first row in the data: a solve's records map back onto it
  .start <- match(unique(.data$ID), .data$ID) - 1L
  .nsub <- length(.start)
  .hasEvid2 <- any(.data[[which(toupper(names(.data)) == "EVID")[1]]] == 2L)
  .frame <- function(r, model, keep = character(0), tbs = FALSE) {
    .df <- data.frame(id = factor(r$id, levels = seq_len(.nsub)))
    if (isTRUE(.doDose > 0L)) {
      .df <- .tablePoolDoseCols(.df, r, .doDose)
    } else if (.hasEvid2) {
      .df$evid <- r$evid
    }
    .df$time <- r$time
    .v <- r$vals
    .tbs <- c("rxLambda", "rxYj", "rxLow", "rxHi")
    .df <- cbind(.df, .v[, setdiff(names(.v), .tbs), drop = FALSE])
    # as in rxSolve(), a kept column that is already output is not repeated
    keep <- setdiff(keep, names(.df))
    if (!is.null(r$keep)) {
      # rxode2's keep columns, in rxode2's order; one rxode2 left out (an lhs
      # or state of the pool's model) goes to the rxSolve() route
      if (!all(intersect(keep, names(.data)) %in% names(r$keep))) {
        .tablePoolStop("keep")
      }
      .k <- names(r$keep)[names(r$keep) %in% keep]
      if (length(.k) > 0L) {
        .df <- cbind(.df, as.data.frame(r$keep[.k], stringsAsFactors = FALSE))
      }
    } else if (length(keep) > 0L) {
      .rows <- .start[r$id] + r$rec + 1L
      .df <- cbind(.df, .data[.rows, keep, drop = FALSE])
    }
    if (tbs) {
      .df <- cbind(.df, .v[, .tbs, drop = FALSE])
    }
    rownames(.df) <- NULL
    if (.nsub == 1L) {
      # as rxSolve() lays out a single subject
      .df$id <- NULL
    }
    .df <- .residIdDv(.df)
    .sens <- r$sens
    .drop <- .residMtimeRows(.df, model)
    if (!is.null(.drop)) {
      .df <- .df[!.drop, , drop = FALSE]
      rownames(.df) <- NULL
      .sens <- .tablePoolSensRows(.sens, !.drop)
    }
    if (length(.sens$x) > 0L || .sens$ncol > 0L) {
      attr(.df, "rxSens") <- .sens
    }
    .df
  }
  .mvP <- rxode2::rxModelVars(po)
  .covP <- setdiff(intersect(.mvP$params, names(.data)), c(.mvP$state, .mvP$lhs))
  if (is.null(inner)) {
    .ipred <- .solve(
      "ipred",
      po,
      "predOnly",
      .ipar,
      lhs = .mvP$lhs,
      state = .mvP$state,
      cov = .covP,
      tbs = TRUE
    )
    .pred <- .solve("pred", po, "predOnly", .ppar, lhs = c("rx_pred_", "rx_r_"))
    .done <- TRUE
    return(list(
      ipred = .residAdjustIpredNames(.frame(.ipred, po, keep, tbs = TRUE)),
      pred = .frame(.pred, po, "nlmixrRowNums"),
      etaLst = thetaEtaParameters$eta.lst
    ))
  }
  .mvI <- rxode2::rxModelVars(inner)
  .neta <- ncol(fit$omega)
  .sens <- paste0("rx__sens_rx_pred__BY_ETA_", seq_len(.neta), "___")
  if (!all(c("rx_pred_", "rx_r_", .sens) %in% .mvI$lhs)) {
    .tablePoolStop("model")
  }
  .stI <- intersect(.mvI$state, c(.mvP$state, .mvP$stateExtra))
  .ipred <- .solve(
    "ipred",
    inner,
    "inner",
    .ipar,
    lhs = c("rx_pred_", "rx_r_"),
    state = .stI,
    sens = .sens,
    tbs = TRUE
  )
  .pred <- .solve("pred", inner, "inner", .ppar, lhs = c("rx_pred_", "rx_r_"), sens = .sens)
  .ebe <- .solve("ebe", po, "predOnly", .ipar, lhs = .mvP$lhs, state = .mvP$state, cov = .covP)
  .done <- TRUE
  list(
    ipred = .residAdjustIpredNames(.frame(.ipred, inner, keep, tbs = TRUE)),
    pred = .frame(.pred, inner, "nlmixrRowNums"),
    etaLst = thetaEtaParameters$eta.lst,
    predOnly = .frame(.ebe, po, keep)
  )
}
