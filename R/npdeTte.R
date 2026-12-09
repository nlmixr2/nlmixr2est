# NPDE of tte() endpoints (Cerou et al. 2018, Pharm Res 35:30), extended to
# repeated events by scoring each event conditionally on the subject's earlier
# ones (a Rosenblatt transform): every score is U(0, 1) under the model, so
# the scores need no further decorrelation.

#' The tte() endpoints of a ui, for their NPDE
#'
#' @param ui rxode2 ui
#' @return list of endpoints (`NULL` without tte() endpoints): the
#'   compartment, the tte() options, whether the hazard depends on the event
#'   history and whether another endpoint's dropout censors this one
#' @noRd
.npdeTteEndpoints <- function(ui) {
  if (!.nlmixr2estUiHasTte(ui)) {
    return(NULL)
  }
  .predDf <- ui$predDf
  .opt <- utils::getFromNamespace(".rxTteOptions", "rxode2")
  # tteTime()/tteCount() anywhere in the model can reach the hazard
  .txt <- deparse(ui$lstExpr)
  .history <- any(grepl("tteTime(", .txt, fixed = TRUE)) || any(grepl("tteCount(", .txt, fixed = TRUE))
  .w <- which(.predDf$distribution == "tte")
  .ret <- lapply(.w, function(.i) {
    .o <- .opt(ui, .predDf[.i, ])
    list(
      var = as.character(.predDf$var[.i]),
      cmt = .predDf$cmt[.i],
      interval = identical(.o$eventType, "intervalCensored"),
      maxEvent = .o$maxEventNumber,
      origin = isTRUE(.o$origin),
      dropout = isTRUE(.o$dropout),
      history = .history
    )
  })
  .drop <- vapply(.ret, function(.e) .e$dropout, logical(1))
  lapply(seq_along(.ret), function(.i) {
    .e <- .ret[[.i]]
    .e$competing <- any(.drop[-.i])
    .e
  })
}

#' Which records are observations of a tte() endpoint
#'
#' With one endpoint every observation is its record (as rxode2 has it);
#' otherwise the record's compartment names the endpoint.
#'
#' @param cmt,evid the records' compartments (as the fit numbers them) and evids
#' @param predDf the ui's `predDf`
#' @param cmtEp the endpoint compartments to match (default all tte() ones)
#' @return logical, one per record
#' @noRd
.npdeTteRecords <- function(cmt, evid, predDf, cmtEp = predDf$cmt[predDf$distribution == "tte"]) {
  .obs <- evid %in% c(0L, 2L)
  if (nrow(predDf) == 1L) {
    return(.obs & predDf$distribution[1] == "tte" & predDf$cmt[1] %in% cmtEp)
  }
  .obs & !is.na(cmt) & cmt %in% cmtEp
}

#' The compartment number of simulated records
#'
#' @param x the simulation's `cmt` column: numbers, names, or the factor
#'   `vpcNameDataCmts()` makes (its codes are the compartment numbers)
#' @param predDf the ui's `predDf`
#' @return compartment numbers
#' @noRd
.npdeTteSimCmt <- function(x, predDf) {
  if (is.factor(x)) {
    return(as.integer(x))
  }
  if (is.character(x)) {
    return(predDf$cmt[match(x, as.character(predDf$cond))])
  }
  x
}

#' The scored event times of one subject's tte() records
#'
#' Score `j` is the time of the subject's next event after its `(j-1)`-th
#' (or after the window opens), given the events before: an exact event in
#' `[time, time]`, an interval-censored one in `[previous record, time]`, and
#' a last record without an event censors it in `[time, Inf)`.  The first
#' record opens the window and is not scored (unless `origin = TRUE`).
#'
#' @param time,dv,row the subject's records of the endpoint, in time order
#' @param ep the endpoint (`.npdeTteEndpoints()`)
#' @return data frame of scores: the record holding it (`row`), its rank
#'   `j`, `tl`/`tr` and their records `rowL`/`rowR` (`NA` at `Inf`), and the
#'   record `rowTau` at time `tau` the score is conditioned on
#' @noRd
.npdeTteSubject <- function(time, dv, row, ep) {
  # index 1 opens the window: the first record, or (origin = TRUE) the
  # subject's start, where the cumulative hazard is 0 (row NA)
  if (ep$origin) {
    time <- c(-Inf, time)
    dv <- c(0, dv)
    row <- c(NA_real_, row)
  }
  .n <- length(time)
  if (.n < 2L) {
    return(NULL)
  }
  .ev <- dv == 1 & seq_len(.n) > 1L
  .j <- which(.ev)
  .prev <- .j - 1L
  # the conditioning record: the previous event (or the window start)
  .tauIdx <- c(1L, .j)
  .ret <- data.frame(
    row = row[.j],
    tl = if (ep$interval) time[.prev] else time[.j],
    tr = time[.j],
    rowL = if (ep$interval) row[.prev] else row[.j],
    rowR = row[.j],
    rowTau = row[.tauIdx[seq_along(.j)]],
    tau = time[.tauIdx[seq_along(.j)]]
  )
  if (!.ev[.n]) {
    .t <- .tauIdx[length(.j) + 1L]
    .ret <- rbind(
      .ret,
      data.frame(
        row = row[.n],
        tl = time[.n],
        tr = Inf,
        rowL = row[.n],
        rowR = NA_real_,
        rowTau = row[.t],
        tau = time[.t]
      )
    )
  }
  .ret$j <- seq_len(nrow(.ret))
  .max <- if (ep$history) 1L else ep$maxEvent
  .ret <- .ret[.ret$j <= .max, , drop = FALSE]
  if (nrow(.ret) == 0L) {
    return(NULL)
  }
  .ret
}

#' The scored tte() observations and records of a fit
#'
#' @param ds the fit's `dataSav`
#' @param ep the endpoint (`.npdeTteEndpoints()`)
#' @param idLvl the fit's id levels
#' @param predDf the ui's `predDf`
#' @return list: `obs`, the scores (`.npdeTteSubject()`) with their subject
#'   `id` (as the simulation labels it); `rec`, the endpoint's records (`id`,
#'   `row`, `prev` the previous record's row, `dv`)
#' @noRd
.npdeTteObs <- function(ds, ep, idLvl, predDf) {
  .w <- .npdeTteRecords(ds$CMT, ds$EVID, predDf, ep$cmt) & ds$EVID == 0L
  .d <- ds[.w, c("ID", "TIME", "DV", "nlmixrRowNums"), drop = FALSE]
  if (nrow(.d) == 0L) {
    return(NULL)
  }
  .d <- .d[order(.d$ID, .d$TIME, .d$nlmixrRowNums), , drop = FALSE]
  .lab <- if (is.null(idLvl)) as.character(.d$ID) else as.character(idLvl[.d$ID])
  .s <- split(seq_len(nrow(.d)), .d$ID)
  .obs <- do.call(
    rbind,
    lapply(.s, function(.i) {
      .r <- .npdeTteSubject(.d$TIME[.i], .d$DV[.i], .d$nlmixrRowNums[.i], ep)
      if (!is.null(.r)) {
        .r$id <- .lab[.i[1]]
      }
      .r
    })
  )
  if (is.null(.obs)) {
    return(NULL)
  }
  .first <- !duplicated(.d$ID)
  .rec <- data.frame(
    id = .lab,
    row = .d$nlmixrRowNums,
    prev = ifelse(.first, NA_real_, c(NA_real_, .d$nlmixrRowNums[-nrow(.d)])),
    dv = .d$DV
  )
  list(obs = .obs, rec = .rec)
}

#' A simulation value at the endpoint's records, study by study
#'
#' @param hs the simulation's hazard rows (negative `nlmixrRowNums`)
#' @param col the column
#' @param rows record row numbers
#' @param nsim studies
#' @return `nsim` x `length(rows)` matrix
#' @noRd
.npdeTteAt <- function(hs, col, rows, nsim) {
  .m <- matrix(NA_real_, nsim, length(rows))
  .c <- match(-hs$nlmixrRowNums, rows)
  .w <- which(!is.na(.c))
  .m[cbind(hs$sim.id[.w], .c[.w])] <- hs[[col]][.w]
  .m
}

#' Log-likelihood of each subject's history up to each record, study by study
#'
#' Exact events: the hazard at each event times the survival; interval
#' censored: the probability of an event (or none) in each interval.
#'
#' @param rec the endpoint's records (`.npdeTteObs()`)
#' @param h,hz cumulative hazard and hazard at the records (`nsim` x records)
#' @param interval interval-censored endpoint
#' @param origin observed from the subject's start (`tte(origin = TRUE)`):
#'   the first record has a likelihood of its own
#' @return `nsim` x records matrix of the cumulative log-likelihood
#' @noRd
.npdeTteHistory <- function(rec, h, hz, interval, origin = FALSE) {
  .p <- match(rec$prev, rec$row)
  .base <- h[, ifelse(is.na(.p), seq_along(.p), .p), drop = FALSE]
  if (origin) {
    # observed from the subject's start, where the cumulative hazard is 0
    .base[, is.na(.p)] <- 0
  }
  .dh <- h - .base
  .dv <- matrix(rec$dv == 1, nrow(h), ncol(h), byrow = TRUE)
  .c <- if (interval) {
    ifelse(.dv, log1p(-exp(-.dh)), -.dh)
  } else {
    ifelse(.dv, log(hz), 0) - .dh
  }
  if (!origin) {
    .c[, is.na(.p)] <- 0
  }
  # cumulative within each subject (records are in subject and time order)
  for (.i in which(!is.na(.p))) {
    .c[, .i] <- .c[, .i] + .c[, .p[.i]]
  }
  .c
}

#' Each study's first simulated event after `tau`
#'
#' @param e `nsim` x m matrix of a subject's simulated event times (`Inf`
#'   padded)
#' @param tau time
#' @return list: `g` the next event time (`Inf` when none in the window) and
#'   `n` the study's events up to `tau`
#' @noRd
.npdeTteNext <- function(e, tau) {
  if (ncol(e) == 0L) {
    return(list(g = rep(Inf, nrow(e)), n = integer(nrow(e))))
  }
  .after <- e
  .after[e <= tau] <- Inf
  .g <- .after[, 1]
  for (.c in seq_len(ncol(e))[-1]) {
    .g <- pmin(.g, .after[, .c])
  }
  list(g = .g, n = rowSums(e <= tau))
}

#' The simulated event times of each subject
#'
#' @param sim the endpoint's simulated event rows (`sim.id`, `id`, `time`)
#' @param nsim studies
#' @return list by subject label of `nsim` x m matrices (`Inf` padded)
#' @noRd
.npdeTteSimEvents <- function(sim, nsim) {
  sim <- sim[order(sim$id, sim$sim.id, sim$time), , drop = FALSE]
  lapply(split(sim, sim$id), function(.s) {
    .k <- stats::ave(seq_len(nrow(.s)), .s$sim.id, FUN = seq_along)
    .m <- matrix(Inf, nsim, max(c(0L, .k)))
    .m[cbind(.s$sim.id, .k)] <- .s$time
    .m
  })
}

#' Weighted CDF of the next event at t, and the steps around it
#'
#' @param g each study's next event time (empirical)
#' @param gs each study's smooth CDF at t (used where `useS`)
#' @param useS studies scored by their smooth CDF
#' @param w study weights (sum 1)
#' @param t time
#' @return list: `f`, `up` the weight of the step above t, `down` the weight
#'   of the step at or below t
#' @noRd
.npdeTteCdf <- function(g, gs, useS, w, t) {
  .v <- ifelse(useS, gs, g <= t)
  .f <- sum(w[w > 0] * .v[w > 0])
  # zero-weight studies do not make a step
  .e <- !useS & w > 0
  .above <- .e & g > t
  .below <- .e & g <= t
  # a study past the subject's window has no visible next step: one study's
  # share of the mass above t (1/K with equal weights)
  .up <- if (any(.above & is.finite(g))) {
    sum(w[.above & g == min(g[.above])])
  } else if (any(.above)) {
    sum(w[.above]) / sum(.above)
  } else {
    0
  }
  .down <- if (any(.below)) sum(w[.below & g == max(g[.below])]) else 0
  list(f = .f, up = .up, down = .down)
}

#' Weighted median
#'
#' @param x values
#' @param w weights
#' @return the median (`NA` when it is not finite)
#' @noRd
.npdeTteMedian <- function(x, w) {
  .o <- order(x)
  .c <- cumsum(w[.o])
  .m <- x[.o][which(.c >= 0.5 * .c[length(.c)])[1]]
  if (is.finite(.m)) .m else NA_real_
}

#' The pd of one endpoint's scores
#'
#' @param ep the endpoint
#' @param o the scored observations and records (`.npdeTteObs()`)
#' @param ev the simulated event times by subject (`.npdeTteSimEvents()`)
#' @param hs the simulation's hazard rows
#' @param nsim studies
#' @param method 1 empirical, 2 smooth
#' @param self for a dropout endpoint scored smooth, its own name: its
#'   simulated dropout ends a study's records, so the studies still observed
#'   are weighed by the inverse of their chance to be
#' @param cross log-weights by subject (`nsim` columns of a matrix named by
#'   subject) from the other endpoints' dropout records (`.npdeTteDropWeight()`)
#' @return data frame of the scores' `fl`, `fu`, `up`, `down` and `EPRED`
#' @noRd
.npdeTteScores <- function(ep, o, ev, hs, nsim, method, self = NULL, cross = NULL) {
  .obs <- o$obs
  .rec <- o$rec
  .h <- .npdeTteAt(hs, paste0("rx_tteH_", ep$var), .rec$row, nsim)
  .hz <- .npdeTteAt(hs, paste0("rx_tteHz_", ep$var), .rec$row, nsim)
  .ll <- .npdeTteHistory(.rec, .h, .hz, ep$interval, ep$origin)
  .col <- function(r) match(r, .rec$row)
  .hd <- NULL
  if (method == 2L && !is.null(self)) {
    .hd <- if (ep$origin) .h else .h - .h[, match(.rec$id, .rec$id), drop = FALSE]
  }
  .ret <- lapply(seq_len(nrow(.obs)), function(.i) {
    .o <- .obs[.i, ]
    .e <- ev[[.o$id]]
    if (is.null(.e)) {
      .e <- matrix(Inf, nsim, 0L)
    }
    .nx <- .npdeTteNext(.e, .o$tau)
    # a missing rowTau is the subject's start under origin = TRUE (H = 0)
    .ct <- .col(.o$rowTau)
    .l <- if (is.na(.ct)) numeric(nsim) else .ll[, .ct]
    if (!is.null(cross)) {
      .l <- .l + cross[, .o$id]
    }
    .w <- exp(.l - max(.l[is.finite(.l)]))
    .w[!is.finite(.w)] <- 0
    if (!is.null(.hd)) {
      .a <- .hd[, .col(if (is.na(.o$rowR)) .o$rowL else .o$rowR)]
      .w <- .w * exp(.a)
      .w[!is.finite(.w)] <- 0
    }
    if (sum(.w) <= 0) {
      return(data.frame(fl = NA_real_, fu = NA_real_, up = 0, down = 0, EPRED = NA_real_))
    }
    .w <- .w / sum(.w)
    # smooth: each study's own conditional CDF; empirical studies that already
    # ran out of events (maxEventNumber) have no next event of their own
    .useS <- if (method == 2L) rep(TRUE, nsim) else .nx$n >= ep$maxEvent
    .hTau <- if (is.na(.ct)) numeric(nsim) else .h[, .ct]
    # a missing bound is the window start (lower) or Inf (upper)
    .gs <- function(r, lower) {
      if (is.na(r)) {
        return(rep(if (lower) 0 else 1, nsim))
      }
      1 - exp(-(.h[, .col(r)] - .hTau))
    }
    .lo <- .npdeTteCdf(.nx$g, .gs(.o$rowL, TRUE), .useS, .w, .o$tl)
    .hi <- .npdeTteCdf(.nx$g, .gs(.o$rowR, FALSE), .useS, .w, .o$tr)
    data.frame(
      fl = .lo$f,
      fu = .hi$f,
      up = .hi$up,
      down = .lo$down,
      EPRED = .npdeTteMedian(.nx$g, .w)
    )
  })
  do.call(rbind, .ret)
}

#' Log-weight of each study from a dropout endpoint's records, by subject
#'
#' The likelihood of the subject's dropout records over the chance the study
#' is still observed at the last one (`-Inf` when it is not), so the other
#' endpoints are scored given the dropout outcome.
#'
#' @param ep the dropout endpoint
#' @param o its scored observations and records (`.npdeTteObs()`)
#' @param hs the simulation's hazard rows
#' @param nsim studies
#' @return `nsim` x subjects matrix, columns named by subject
#' @noRd
.npdeTteDropWeight <- function(ep, o, hs, nsim) {
  .rec <- o$rec
  .h <- .npdeTteAt(hs, paste0("rx_tteH_", ep$var), .rec$row, nsim)
  .hz <- .npdeTteAt(hs, paste0("rx_tteHz_", ep$var), .rec$row, nsim)
  .ll <- .npdeTteHistory(.rec, .h, .hz, ep$interval, ep$origin)
  .last <- which(!duplicated(.rec$id, fromLast = TRUE))
  .first <- match(.rec$id[.last], .rec$id)
  .h0 <- if (ep$origin) 0 else .h[, .first, drop = FALSE]
  .w <- .ll[, .last, drop = FALSE] + .h[, .last, drop = FALSE] - .h0
  .w[is.na(.w)] <- -Inf
  colnames(.w) <- .rec$id[.last]
  .w
}

#' Sum the dropout log-weights of other endpoints, for some subjects
#'
#' @param dw list of `.npdeTteDropWeight()` matrices (or `NULL`)
#' @param id subject labels
#' @param nsim studies
#' @return `nsim` x subjects matrix (`NULL` without dropout endpoints)
#' @noRd
.npdeTteCross <- function(dw, id, nsim) {
  dw <- dw[!vapply(dw, is.null, logical(1))]
  if (length(dw) == 0L) {
    return(NULL)
  }
  .id <- unique(id)
  .ret <- matrix(0, nsim, length(.id), dimnames = list(NULL, .id))
  for (.w in dw) {
    .c <- intersect(.id, colnames(.w))
    .ret[, .c] <- .ret[, .c] + .w[, .c]
  }
  .ret
}

#' NPDE of the tte() endpoints of a fit
#'
#' @param fit nlmixr2 fit
#' @param sim the shared VPC simulation (`vpcSim(normRelated = FALSE,
#'   tteHazard = TRUE)`)
#' @param table `tableControl()`
#' @param nOther observations of the other endpoints scored from `sim`
#' @return data frame with `nlmixrRowNums`, `EPRED`, `NPDE`, `NPD`, `PDE`
#'   and `PD` of the scored tte() records, or `NULL`
#' @noRd
.calcNpdeTte <- function(fit, sim, table, nOther = 0L) {
  .eps <- .npdeTteEndpoints(fit$ui)
  if (is.null(.eps)) {
    return(NULL)
  }
  .method <- table$npdeTte
  if (is.null(.method)) {
    .method <- 1L
  }
  .nsim <- length(unique(sim$sim.id))
  sim$sim.id <- as.integer(factor(sim$sim.id))
  .predDf <- fit$ui$predDf
  .wc <- which(tolower(names(sim)) == "cmt")
  # a single endpoint owns every simulated record
  .cmt <- if (nrow(.predDf) == 1L || length(.wc) == 0L) NULL else .npdeTteSimCmt(sim[[.wc[1]]], .predDf)
  .hr <- !is.na(sim$nlmixrRowNums) & sim$nlmixrRowNums < 0
  .hs <- sim[.hr, , drop = FALSE]
  .obs <- lapply(.eps, function(.ep) .npdeTteObs(fit$dataSav, .ep, fit$idLvl, .predDf))
  .dw <- lapply(seq_along(.eps), function(.i) {
    if (.eps[[.i]]$dropout && !is.null(.obs[[.i]])) .npdeTteDropWeight(.eps[[.i]], .obs[[.i]], .hs, .nsim)
  })
  .ret <- lapply(seq_along(.eps), function(.i) {
    .ep <- .eps[[.i]]
    .o <- .obs[[.i]]
    if (is.null(.o)) {
      return(NULL)
    }
    .ok <- !.hr & sim$sim == 1
    if (!is.null(.cmt)) {
      .ok <- .ok & !is.na(.cmt) & .cmt == .ep$cmt
    }
    .s <- sim[.ok, c("sim.id", "id", "time"), drop = FALSE]
    .s$id <- as.character(.s$id)
    .m <- .method
    if (.ep$history && .m == 2L) {
      warning("tte() hazard uses the event history; NPDE are empirical", call. = FALSE)
      .m <- 1L
    }
    if (.ep$competing) {
      # the observed time of an endpoint censored by another's dropout is
      # scored against its own hazard, not the simulated competing outcome
      .m <- 2L
    }
    .cross <- .npdeTteCross(.dw[-.i], .o$obs$id, .nsim)
    .self <- if (.ep$dropout) .ep$var
    .sc <- .npdeTteScores(.ep, .o, .npdeTteSimEvents(.s, .nsim), .hs, .nsim, .m, .self, .cross)
    .sc$nlmixrRowNums <- .o$obs$row
    .sc$exact <- as.integer(.o$obs$tl == .o$obs$tr)
    if (.m == 2L) {
      .sc$up <- .sc$down <- 0
    }
    .sc
  })
  .ret <- do.call(rbind, .ret)
  if (is.null(.ret)) {
    return(NULL)
  }
  .pd <- .Call(
    `_nlmixr2est_npdeTteCalc`,
    .ret$fl,
    .ret$fu,
    .ret$exact,
    .ret$up,
    .ret$down,
    as.integer(table$seed),
    as.integer(nOther)
  )
  data.frame(
    nlmixrRowNums = .ret$nlmixrRowNums,
    EPRED = .ret$EPRED,
    NPDE = .pd$npde,
    NPD = .pd$npde,
    PDE = .pd$pd,
    PD = .pd$pd
  )
}
