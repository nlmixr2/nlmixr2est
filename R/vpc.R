# Named vector of zeros for every random effect in an omega/sigma.  Accepts a
# single matrix or, for IOV, a list of matrices (id + per-occasion levels).
.vpcZeroRanef <- function(mat) {
  if (is.null(mat)) {
    return(NULL)
  }
  if (is.list(mat) && !is.matrix(mat)) {
    # unname() so the list names (id, occ) are not prefixed onto eta names
    return(do.call(c, unname(lapply(mat, .vpcZeroRanef))))
  }
  .n <- dimnames(mat)[[2]]
  setNames(rep(0, length(.n)), .n)
}

#' VPC simulation
#'
#' @param object This is the nlmixr2 fit object
#' @param ... Other arguments sent to `rxSolve()`
#' @param keep Column names to keep in the output simulated dataset
#' @param n Number of simulations
#' @param pred Should predictions be added to the simulation
#' @param seed Seed to set for the VPC simulation
#' @param nretry Number of times to retry the simulation if there is
#'   NA values in the simulation
#' @param normRelated should the VPC style simulation be for normal
#'   related variables only
#' @param minN With retries, the minimum number of studies to
#'   restimulate (by default 10)
#' @param tteHazard With `normRelated = FALSE`, also output each `tte()`
#'   endpoint's cumulative hazard (`rx_tteH_<endpoint>`) and hazard
#'   (`rx_tteHz_<endpoint>`) at the endpoint's own records, as extra rows whose
#'   `nlmixrRowNums` is the negated row number
#' @return data frame of the VPC simulation
#' @author Matthew L. Fidler
#' @export
#' @examples
#'
#' \donttest{
#'
#' one.cmt <- function() {
#'  ini({
#'    ## You may label each parameter with a comment
#'    tka <- 0.45 # Log Ka
#'    tcl <- log(c(0, 2.7, 100)) # Log Cl
#'    ## This works with interactive models
#'    ## You may also label the preceding line with label("label text")
#'    tv <- 3.45; label("log V")
#'    ## the label("Label name") works with all models
#'    eta.ka ~ 0.6
#'    eta.cl ~ 0.3
#'    eta.v ~ 0.1
#'    add.sd <- 0.7
#'  })
#'  model({
#'    ka <- exp(tka + eta.ka)
#'    cl <- exp(tcl + eta.cl)
#'    v <- exp(tv + eta.v)
#'    linCmt() ~ add(add.sd)
#'  })
#' }
#'
#' fit <- nlmixr(one.cmt, theo_sd, est="focei")
#'
#' head(vpcSim(fit, pred=TRUE))
#'
#' }
vpcSim <- function(
  object,
  ...,
  keep = NULL,
  n = 300,
  pred = FALSE,
  seed = 1009,
  nretry = 50,
  minN = 10,
  normRelated = TRUE,
  tteHazard = FALSE
) {
  checkmate::assertIntegerish(minN, len = 1, any.missing = FALSE, lower = 2)
  checkmate::assertLogical(pred, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(nretry, len = 1, any.missing = FALSE, lower = 0)
  checkmate::assertLogical(normRelated, len = 1, any.missing = FALSE)
  checkmate::assertLogical(tteHazard, len = 1, any.missing = FALSE)
  checkmate::assertCharacter(keep, null.ok = TRUE, pattern = "^[.]*[a-zA-Z]+[a-zA-Z0-9._]*$")
  checkmate::assertIntegerish(seed)
  ## event bus: the simulations inside are silent; emit one solveComplete
  ## linked to the fit on exit (see rxEvents.R)
  force(object)
  .nlmixr2EventEnter()
  .evCall <- sys.call()
  on.exit(.nlmixr2EventExitSolve(returnValue(), object, .evCall, "vpcSim"), add = TRUE)
  # seed R's RNG and switch rxode2's own seed sequence off for the simulation: a
  # sequence left in force by an earlier rxSetSeed() advances by the thread
  # count per solve, which would make the simulations thread dependent
  rxode2::rxWithSeed(
    seed,
    rxseed = -1,
    .vpcSimSeeded(
      object,
      ...,
      keep = keep,
      n = n,
      pred = pred,
      nretry = nretry,
      minN = minN,
      normRelated = normRelated,
      tteHazard = tteHazard
    )
  )
}

#' Run the vpcSim() simulation once its seeds are in force
#'
#' @inheritParams vpcSim
#' @return data frame of the VPC simulation
#' @noRd
.vpcSimSeeded <- function(object, ..., keep, n, pred, nretry, minN, normRelated, tteHazard = FALSE) {
  nlmixr2global$finalUiCompressed <- FALSE
  on.exit(nlmixr2global$finalUiCompressed <- TRUE)
  .si <- object$simInfo
  .env <- new.env(parent = emptyenv())
  .env$ui <- object$ui
  .env$data <- object$origData
  suppressMessages(.preProcessHooksRun(.env, "rxSolve"))
  # tte() endpoints are simulated only with all the endpoints' records
  .tte <- !normRelated && .nlmixr2estUiHasTte(.env$ui) && .nlmixr2estRxode2HasTteSim()
  if (.tte && pred) {
    stop("'pred=TRUE' is not supported for tte() endpoints", call. = FALSE)
  }
  .simModel <- .getSimModel(.env$ui, hideIpred = FALSE, tteH = .tte && tteHazard)
  .si$object <- eval(.simModel)
  .w <- which(names(.si) == "rx")
  .si <- .si[-.w]
  .si$nsim <- n
  # the fit's covariate interpolation (#1137), then `...` replaces any
  # setting by name instead of passing it twice
  .covsi <- .residCovsInterpolation(object)
  .si <- c(.si, .covsi[!vapply(.covsi, is.null, logical(1))])
  .dots <- list(...)
  .named <- if (is.null(names(.dots))) logical(length(.dots)) else nzchar(names(.dots))
  .si[names(.dots)[.named]] <- .dots[.named]
  .si <- c(.si, .dots[!.named])
  .pt <- proc.time()
  .si$keep <- unique(c(keep, "nlmixrRowNums"))
  .drop <- setdiff(attr(.simModel, "lagged"), .si$keep)
  if (length(.drop) > 0L) {
    .si$drop <- unique(c(.si$drop, .drop))
  }
  .data <- .si$events
  .data$nlmixrRowNums <- seq_along(.data[, 1])
  if (normRelated) {
    .ui <- .env$ui
    .predDf <- .ui$predDf
    if (all(.predDf$dist %in% c("norm", "dnorm", "t", "cauchy"))) {} else {
      if (is.null(.data$CMT)) {
        .ds <- object$dataSav
        .data$nlmixrRowNums <- seq_along(.data[, 1])
        .ds <- .ds[, c("CMT", "nlmixrRowNums")]
        .data <- merge(.data, .ds, by = "nlmixrRowNums")
        .data <- .data[order(.data$nlmixrRowNums), ]
      }
      .lst <- .Call(`_nlmixr2est_filterNormalLikeAndDoses`, .data$CMT, .predDf$distribution, .predDf$cmt)
      .lst$nlmixrRowNums <- .data[.lst$filter, "nlmixrRowNums"]
      if (.lst$nnorm == 0L) {
        stop("need normal data for vpcSim (or use normRelated=FALSE)")
      }
      .data <- .data[.lst$filter, ]
    }
  }
  if (.tte) {
    .data <- .vpcSimTteEvents(object, .data, .env$ui, .si$object, tteHazard)
    .si$keep <- unique(c(.si$keep, names(.data)[tolower(names(.data)) == "cmt"]))
  }
  .si$events <- .data
  # an empty sigma drops the kept columns from the solve (rxode2)
  if (length(.si$sigma) == 0L) {
    .si$sigma <- NULL
  }
  .si$thetaMat <- NULL
  .si$dfSub <- NULL
  .si$dfObs <- NULL
  .si$returnType <- "data.frame.TBS"
  .sim <- .vpcSimSolve(.si, .env$ui, .tte)
  if (!("sim.id" %in% names(.sim))) {
    .sim$sim.id <- 1
  }
  # now look for how many have missing values
  .w <- which(.vpcSimNaIpred(.sim))
  .nretry <- 0
  while (length(.w) > 0 && .nretry < nretry) {
    .w <- which(.vpcSimNaIpred(.sim))
    .simIds <- unique(.sim$sim.id[.w])
    .sim <- .sim[!(.sim$sim.id %in% .simIds), , drop = FALSE]
    if (length(.sim$sim.id) == 0) {
      warning(
        "when filtering for simulations, could not find any though some were flagged, be cautious with results",
        call. = FALSE
      )
      break
    }
    .sim$sim.id <- as.integer(factor(.sim$sim.id))
    .mx <- max(.sim$sim.id)
    .si$nsim <- n - .mx
    .adjust <- FALSE
    if (.si$nsim < minN) {
      .si$nsim <- minN
      .adjust <- TRUE
    }
    .sim2 <- .vpcSimSolve(.si, .env$ui, .tte)
    if (!("sim.id" %in% names(.sim2))) {
      .sim2$sim.id <- .simIds[1]
    }
    if (.adjust) {
      # Select simulations without NA ipreds in them
      .w <- which(.vpcSimNaIpred(.sim2))
      .simIds <- unique(.sim2$sim.id[.w])
      .allSimIds <- unique(.sim2$sim.id)
      .simIds <- .allSimIds[!(.allSimIds %in% .simIds)]
      .simIds <- .simIds[seq_len(min(n - .mx, length(.simIds)))]
      .sim2 <- .sim2[.sim2$sim.id %in% .simIds, ]
    }
    .sim2$sim.id <- .sim2$sim.id + .mx
    .sim <- rbind(.sim, .sim2)
    .w <- which(.vpcSimNaIpred(.sim))
    .nretry <- .nretry + 1
  }
  if (.nretry != 0) {
    if (length(.w) == 0) {
      warning(
        "'NA' values in vpc or npde simulation, re-simulated until all simulations were successful",
        call. = FALSE
      )
    } else {
      warning("'NA' values in vpc or npde simulation", call. = FALSE)
    }
  }
  if (pred) {
    .si$nsim <- n # restore for pred
    .si2 <- .si
    # For pred, zero out every random effect.  With IOV the omega is a
    # list of matrices (e.g. id + occ), so collect names across all of them.
    .si2$params <- c(
      .si$params,
      .vpcZeroRanef(.si$omega),
      .vpcZeroRanef(.si$sigma)
    )
    .si2$omega <- NULL
    .si2$sigma <- NULL
    .si2$returnType <- "data.frame"
    .si2$nStud <- 1
    .si2$nsim <- NULL
    nlmixr2global$lastPredSimulationInfo <- .si2
    .sim2 <- do.call(rxode2::rxSolve, .si2)
    .sim$pred <- .sim2$sim
  }
  .sim <- vpcNameDataCmts(object, .sim)
  .cls <- c("nlmixr2vpcSim", class(.sim))
  .fit <- object
  .cls0 <- c("rxHidden", class(.fit))
  attr(.cls0, ".foceiEnv") <- attr(class(.fit), ".foceiEnv")
  class(.fit) <- .cls0
  attr(.cls, "fit") <- .fit
  class(.sim) <- .cls
  return(.sim)
}
#' Simulated rows whose ipred failed
#'
#' The tte() hazard rows (negative `nlmixrRowNums`) are not observations, so
#' their ipred does not count.
#'
#' @param sim a VPC simulation
#' @return logical
#' @noRd
.vpcSimNaIpred <- function(sim) {
  .na <- is.na(sim$ipred)
  if (!is.null(sim$nlmixrRowNums)) {
    .na <- .na & !(!is.na(sim$nlmixrRowNums) & sim$nlmixrRowNums < 0)
  }
  .na
}

#' Solve a VPC simulation, with its tte() endpoints when asked
#'
#' @param si `rxSolve()` arguments, the compiled simulation model in `object`
#' @param ui the fit's ui
#' @param tte simulate the tte() endpoints
#' @return the solve
#' @noRd
.vpcSimSolve <- function(si, ui, tte) {
  if (!tte) {
    return(do.call(rxode2::rxSolve, si))
  }
  .obj <- si$object
  si$object <- NULL
  .tteSolve <- utils::getFromNamespace(".rxTteSimSolve", "rxode2")
  .tteSolve(ui, c(list(.obj), si))
}

#' Mark the tte() records of a VPC simulation's events
#'
#' rxode2 finds a tte() endpoint's records by the endpoint's compartment, so
#' they take the compartment the fit gave them.  With `tteHazard`, each record
#' also gets an `evid = 2` copy in the cumulative hazard's compartment, whose
#' output carries the hazard at the record time.
#'
#' @param object fit
#' @param data the simulation's events (with `nlmixrRowNums`)
#' @param ui the fit's ui
#' @param model compiled simulation model
#' @param tteHazard add the cumulative hazard records
#' @return events
#' @noRd
.vpcSimTteEvents <- function(object, data, ui, model, tteHazard) {
  .ds <- object$dataSav
  .cmtSav <- .ds$CMT[match(data$nlmixrRowNums, .ds$nlmixrRowNums)]
  .nm <- names(data)
  .col <- function(name, default = NULL) {
    .w <- which(tolower(.nm) == name)
    if (length(.w) == 0L) default else .nm[.w[1]]
  }
  .cmt <- .col("cmt", "CMT")
  .evid <- .col("evid")
  if (is.null(data[[.cmt]])) {
    data[[.cmt]] <- .cmtSav
  } else if (is.factor(data[[.cmt]])) {
    data[[.cmt]] <- as.character(data[[.cmt]])
  }
  .predDf <- ui$predDf
  .ev <- if (is.null(.evid)) rep(0L, nrow(data)) else data[[.evid]]
  .isTte <- .npdeTteRecords(.cmtSav, .ev, .predDf)
  # the endpoint of each record (a single endpoint owns every observation)
  .ep <- if (nrow(.predDf) == 1L) rep(1L, nrow(data)) else match(.cmtSav, .predDf$cmt)
  .cmtVal <- if (is.character(data[[.cmt]])) as.character(.predDf$cond[.ep]) else .predDf$cmt[.ep]
  data[[.cmt]][.isTte] <- .cmtVal[.isTte]
  if (!tteHazard || !any(.isTte)) {
    return(data)
  }
  .p <- data[.isTte, , drop = FALSE]
  .var <- as.character(.predDf$var[.ep[.isTte]])
  .state <- paste0("rx_tteH_", .var)
  .p[[.cmt]] <- if (is.character(data[[.cmt]])) .state else match(.state, rxode2::rxModelVars(model)$state)
  if (is.null(.evid)) {
    .evid <- "EVID"
    data[[.evid]] <- 0L
  }
  .p[[.evid]] <- 2L
  .dv <- .col("dv")
  if (!is.null(.dv)) {
    .p[[.dv]] <- NA_real_
  }
  .p$nlmixrRowNums <- -.p$nlmixrRowNums
  .d <- rbind(data, .p)
  .id <- .col("id")
  .time <- .col("time")
  # keep the data's subject order: the other endpoints' NPDE read it
  .d[order(match(.d[[.id]], unique(data[[.id]])), .d[[.time]], seq_len(nrow(.d))), , drop = FALSE]
}

#' Name the data and compartments
#'
#' @param object nlmixr2 fit object
#' @param data dataset to name `dvid` and `cmt` columns to correspond with the model
#' @return Updated object/data
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
vpcNameDataCmts <- function(object, data) {
  nlmixr2global$finalUiCompressed <- FALSE
  on.exit(nlmixr2global$finalUiCompressed <- TRUE)
  .wdvid <- which(tolower(names(data)) == "dvid")
  .wcmt <- which(tolower(names(data)) == "cmt")
  .env <- new.env(parent = emptyenv())
  .env$ui <- object$ui
  .env$data <- object$origData
  suppressMessages(.preProcessHooksRun(.env, "rxSolve"))
  .env$ui <- rxode2::rxUiDecompress(.env$ui)
  .info <- get("predDf", .env$ui)
  if (is.null(.info)) {
    return(invisible(data))
  }
  if (length(.info$cond) == 1L) {
    return(invisible(data))
  }
  .state0 <- rxode2::rxModelVars(.env$ui)$state
  .maxCmt <- max(.info$cmt)
  .cmtF <- character(max(length(.state0), .maxCmt))
  .dvidF <- character(length(.info$cmt))
  for (.i in seq_along(.state0)) {
    .cmtF[.i] <- .state0[.i]
  }
  for (.i in seq_along(.info$cmt)) {
    .cmtF[.info$cmt[.i]] <- paste(.info$cond[.i])
    .dvidF[.i] <- paste(.info$cond[.i])
  }
  if (length(.wdvid) == 1) {
    if (inherits(data[[.wdvid]], "numeric")) {
      data[[.wdvid]] <- as.integer(data[[.wdvid]])
    }
    if (
      !inherits(data[[.wdvid]], "factor") &&
        inherits(data[[.wdvid]], "integer")
    ) {
      .tmp <- data[[.wdvid]]
      attr(.tmp, "levels") <- .dvidF
      attr(.tmp, "class") <- "factor"
      data[[.wdvid]] <- .tmp
    } else if (inherits(data[[.wdvid]], "character")) {
      data[[.wdvid]] <- factor(data[[.wdvid]], .dvidF)
    }
  }
  if (length(.wcmt) == 1) {
    if (inherits(data[[.wcmt]], "numeric")) {
      data[[.wcmt]] <- as.integer(data[[.wcmt]])
    }
    if (
      !inherits(data[[.wcmt]], "factor") &&
        inherits(data[[.wcmt]], "integer")
    ) {
      .tmp <- data[[.wcmt]]
      attr(.tmp, "levels") <- .cmtF
      attr(.tmp, "class") <- "factor"
      data[[.wcmt]] <- .tmp
    } else if (inherits(data[[.wcmt]], "character")) {
      data[[.wcmt]] <- factor(data[[.wcmt]], .cmtF)
    }
  }
  data
}

#' Expand a VPC simulation
#'
#'
#' @param object nlmixr fit object
#' @param sim vpc simulation object
#' @param extra extra data from original fit to add
#' @param fullData is the full data (possibly modified); This is used
#'   for the vpc tad calculation
#' @return Expanded data frame with extra pieces added
#' @author Matthew L. Fidler
#' @export
#' @keywords internal
vpcSimExpand <- function(object, sim, extra, fullData = NULL) {
  if (is.null(extra)) {
    return(sim)
  }
  if (is.null(fullData)) {
    .fullData <- object$origData
  } else {
    .fullData <- fullData
  }
  .fullData$nlmixrRowNums <- seq_len(nrow(.fullData))
  .bad <- extra[!(extra %in% c(names(.fullData), names(sim)))]
  if (length(.bad) > 0) {
    warning("column(s) not in simulation or data: ", paste(.bad, collapse = ", "), call. = FALSE)
  }
  .extra <- extra[extra %in% names(.fullData)]
  .extra <- .extra[!(.extra %in% names(sim))]
  if (length(.extra) == 0) {
    return(sim)
  }
  .wid <- which(tolower(names(.fullData)) == "id")
  # merge in only the requested columns; other observed columns can
  # collide with the simulation's own (e.g. time.x/time.y); subset by the
  # id column's actual name before renaming so an id request cannot
  # reference a renamed column or duplicate it
  .keep <- unique(c(names(.fullData)[.wid], "nlmixrRowNums", .extra))
  .fullData <- .fullData[, .keep, drop = FALSE]
  .wid <- which(tolower(names(.fullData)) == "id")
  names(.fullData)[.wid] <- "ID"
  .sim <- sim
  .wid <- which(tolower(names(.sim)) == "id")
  names(.sim)[.wid] <- "ID"
  .ret <- merge(.fullData, .sim, by = c("ID", "nlmixrRowNums"))
  .w <- which(names(.ret) == "nlmixrRowNums")
  vpcNameDataCmts(object, .ret[, -.w])
}

#' Get the least prediction simulation information for VPC
#'
#' @return The last prediction simulation from the `vpcSim` function (data.frame)
#'
#' @export
#' @keywords internal
.nlmixr2estLastPredSimulationInfo <- function() {
  nlmixr2global$lastPredSimulationInfo
}
