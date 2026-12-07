#!/usr/bin/env Rscript
# SAEM chain count in the EM phase (#1762): saemControl(nmcEm=) against a
# fixed nmc, on simulated rich and sparse one-compartment data.
#
# Usage (run from the package root; pkgload loads this checkout):
#   Rscript inst/benchmarks/benchmark-saem-nmc-em.R run    <outDir> <design> <reps> [threads]
#   Rscript inst/benchmarks/benchmark-saem-nmc-em.R report <outDir>
#
# run fits every arm (see .arms) to the replicates <reps> (a range, e.g. 1:5)
# of one design ("rich" or "sparse") and writes <outDir>/<design>-<a>-<b>.csv;
# designs and replicate ranges can run concurrently, each to its own csv.
# report summarizes bias, RMSE and time.

.args <- commandArgs(trailingOnly = TRUE)
.mode <- .args[1]
.outDir <- .args[2]
dir.create(.outDir, showWarnings = FALSE, recursive = TRUE)

.truth <- c(
  tka = 0.45,
  tcl = 1,
  tv = 3.45,
  prop.sd = 0.2,
  eta.ka = 0.6,
  eta.cl = 0.3,
  eta.v = 0.1
)

# arm -> saemControl() arguments
.arms <- list(
  nmc3 = list(nmc = 3),
  nmc1 = list(nmc = 1),
  nmc3em1 = list(nmc = 3, nmcEm = 1)
)

.nSub <- 120L
.times <- c(0.25, 0.5, 1, 2, 3, 4, 6, 8, 12, 24)

.model <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
    prop.sd <- 0.2
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    d / dt(depot) <- -ka * depot
    d / dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    cp ~ prop(prop.sd)
  })
}

# rich: every subject at all 10 times; sparse: 2 random times per subject
.simData <- function(design, rep) {
  set.seed(1000L * rep + (design == "sparse"))
  .obs <- lapply(seq_len(.nSub), function(id) {
    .t <- if (design == "rich") .times else sort(sample(.times, 2L))
    data.frame(id = id, time = .t, amt = 0, evid = 0L)
  })
  .dose <- data.frame(id = seq_len(.nSub), time = 0, amt = 320, evid = 1L)
  .ev <- rbind(.dose, do.call(rbind, .obs))
  .ev <- .ev[order(.ev$id, .ev$time, -.ev$evid), ]
  .ui <- rxode2::rxode2(.model)
  .sim <- rxode2::rxSolve(.ui, .ev, seed = 1000L * rep + 7L, addDosing = TRUE, returnType = "data.frame")
  .sim <- .sim[, c("id", "time", "amt", "evid", "sim")]
  .sim$dv <- ifelse(.sim$evid == 0L, .sim$sim, NA_real_)
  .sim$sim <- NULL
  names(.sim) <- toupper(names(.sim))
  .sim
}

.fitArm <- function(dat, arm, rep) {
  .ctl <- do.call(
    nlmixr2est::saemControl,
    c(
      .arms[[arm]],
      list(print = 0, seed = rep, calcTables = FALSE, covMethod = "")
    )
  )
  .t0 <- proc.time()[["elapsed"]]
  .fit <- suppressMessages(suppressWarnings(nlmixr2est::nlmixr2(.model, dat, "saem", .ctl)))
  .time <- proc.time()[["elapsed"]] - .t0
  .est <- c(nlmixr2est::fixef(.fit), diag(.fit$omega))
  data.frame(arm = arm, rep = rep, par = names(.est), est = unname(.est), time = .time)
}

if (identical(.mode, "run")) {
  pkgload::load_all(quiet = TRUE, helpers = FALSE)
  .design <- match.arg(.args[3], c("rich", "sparse"))
  .reps <- eval(parse(text = .args[4]))
  if (length(.args) >= 5) {
    rxode2::setRxThreads(as.integer(.args[5]))
  }
  if (any(.reps != round(.reps)) || !identical(as.integer(.reps), seq.int(min(.reps), max(.reps)))) {
    stop("<reps> must be a range such as 1:5", call. = FALSE)
  }
  .csv <- file.path(.outDir, paste0(.design, "-", min(.reps), "-", max(.reps), ".csv"))
  unlink(.csv)
  # compile the models once so no arm's time includes it
  suppressMessages(suppressWarnings(nlmixr2est::nlmixr2(
    .model,
    .simData(.design, 0L),
    "saem",
    nlmixr2est::saemControl(nBurn = 1, nEm = 1, print = 0, calcTables = FALSE, covMethod = "")
  )))
  for (.rep in .reps) {
    .dat <- .simData(.design, .rep)
    for (.arm in names(.arms)) {
      .r <- .fitArm(.dat, .arm, .rep)
      .r$design <- .design
      .r$threads <- rxode2::getRxThreads()
      utils::write.table(
        .r,
        .csv,
        sep = ",",
        row.names = FALSE,
        col.names = !file.exists(.csv),
        append = file.exists(.csv)
      )
      message(.design, " rep ", .rep, " ", .arm, ": ", round(.r$time[1], 1), " s")
    }
  }
} else if (identical(.mode, "report")) {
  .d <- do.call(
    rbind,
    lapply(
      list.files(.outDir, "^(rich|sparse)-.*\\.csv$", full.names = TRUE),
      utils::read.csv
    )
  )
  if (is.null(.d)) {
    stop("no benchmark csv files in ", .outDir, call. = FALSE)
  }
  # a replicate fitted by two overlapping runs counts once (the last)
  .d <- .d[!duplicated(.d[, c("design", "arm", "rep", "par")], fromLast = TRUE), ]
  # compare the arms on the same data sets: drop replicates some arm did not finish
  .done <- stats::aggregate(arm ~ design + rep, unique(.d[, c("design", "arm", "rep")]), length)
  .done <- .done[.done$arm == length(.arms), c("design", "rep")]
  .d <- merge(.d, .done)
  if (length(unique(.d$threads)) > 1L) {
    stop("the csv files mix thread counts; report each separately", call. = FALSE)
  }
  .d$truth <- .truth[.d$par]
  .d$relErr <- (.d$est - .d$truth) / .d$truth
  .acc <- stats::aggregate(relErr ~ design + arm + par, .d, function(x) {
    c(bias = 100 * mean(x), rmse = 100 * sqrt(mean(x^2)), mcse = 100 * stats::sd(x) / sqrt(length(x)))
  })
  .acc <- do.call(data.frame, .acc)
  names(.acc) <- c("design", "arm", "par", "biasPct", "rmsePct", "mcsePct")
  .time <- unique(.d[, c("design", "arm", "rep", "time")])
  # concurrent runs change the machine load, so compare arms within a replicate:
  # each fit's time over the first arm's time on the same data set
  .ref <- .time[.time$arm == names(.arms)[1], c("design", "rep", "time")]
  names(.ref)[3] <- "refTime"
  .time <- merge(.time, .ref)
  .time$ratio <- .time$time / .time$refTime
  .time <- stats::aggregate(cbind(time, ratio) ~ design + arm, .time, stats::median)
  .time$n <- as.vector(table(.d$design, .d$arm)[cbind(.time$design, .time$arm)]) / length(.truth)
  names(.time) <- c("design", "arm", "medianTime", paste0("medianRatioTo.", names(.arms)[1]), "n")
  print(.time, digits = 3, row.names = FALSE)
  .wide <- stats::reshape(
    .acc[, c("design", "arm", "par", "biasPct")],
    idvar = c("design", "par"),
    timevar = "arm",
    direction = "wide"
  )
  cat("\nRelative bias (%) of each parameter\n")
  print(.wide, digits = 2, row.names = FALSE)
  .wide <- stats::reshape(
    .acc[, c("design", "arm", "par", "rmsePct")],
    idvar = c("design", "par"),
    timevar = "arm",
    direction = "wide"
  )
  cat("\nRelative RMSE (%) of each parameter\n")
  print(.wide, digits = 2, row.names = FALSE)
  .wide <- stats::reshape(
    .acc[, c("design", "arm", "par", "mcsePct")],
    idvar = c("design", "par"),
    timevar = "arm",
    direction = "wide"
  )
  cat("\nMonte-Carlo SE (%) of the relative bias\n")
  print(.wide, digits = 2, row.names = FALSE)
  # the arms share their data sets, so compare their errors pairwise
  .ref <- .d[.d$arm == names(.arms)[1], c("design", "rep", "par", "relErr")]
  names(.ref)[4] <- "refErr"
  .pair <- merge(.d[.d$arm != names(.arms)[1], ], .ref)
  .pair$diff <- 100 * (.pair$relErr - .pair$refErr)
  .pair <- stats::aggregate(diff ~ design + par + arm, .pair, function(x) {
    c(mean = mean(x), mcse = stats::sd(x) / sqrt(length(x)))
  })
  .pair <- do.call(data.frame, .pair)
  names(.pair) <- c("design", "par", "arm", "diffPct", "mcsePct")
  cat("\nPaired bias difference (%) from ", names(.arms)[1], ", with its Monte-Carlo SE\n", sep = "")
  print(.pair[order(.pair$design, .pair$arm, .pair$par), ], digits = 2, row.names = FALSE)
} else {
  stop("usage: run <outDir> <design> <reps> [threads] | report <outDir>", call. = FALSE)
}
