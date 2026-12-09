## SAEM chain-count benchmark (issue #1761): nmc = 1, 2 and 3 on replicate
## simulations of the nlme-benchmark designs (bolus/infusion/oral, 1-/2-cmt,
## linear closed form and Michaelis-Menten ODE, single/multiple/all dosing),
## each also subsampled to N = 24 and 48, plus the 120 x 4 sparse corpus.
##
## Replicates follow nlme-benchmark's harness/simulate.R recipe: the design's
## own records, etas redrawn (omega 0.09, diagonal), proportional error SD 0.2.
##
## Usage (from any directory):
##   Rscript benchmark-saem-nmc.R jobs                 # write the job list
##   Rscript benchmark-saem-nmc.R run                  # one worker; start several
##   Rscript benchmark-saem-nmc.R report [dir]          # tables -> dir
##
## Environment:
##   NMC_BENCH_ROOT   nlme-benchmark checkout (data/, models/)
##   NMC_SPARSE_DIR   sparse corpus (bs_pr1_<rep>.dta)
##   NMC_OUT          working directory for replicates and fit parts
##   NMC_N            subject counts (default "120,48,24")
##
## Arms (replicates per cell): linear closed form, single and multiple dosing
## (20); Michaelis-Menten ODE, single dosing (5, each fit costs minutes);
## sparse corpus (100).  The richest "all" subset is left out.  Jobs run in
## replicate order, so a run stopped early still has balanced cells.

.env <- function(name, default) {
  v <- Sys.getenv(name, "")
  if (v == "") default else v
}
.splitEnv <- function(name, default) strsplit(.env(name, default), ",", fixed = TRUE)[[1]]

benchRoot <- .env("NMC_BENCH_ROOT", "~/src/nlme-benchmark")
sparseDir <- .env("NMC_SPARSE_DIR", "~/src/nlmixr2test/cpt/sparse")
outDir <- .env("NMC_OUT", "saem-nmc-work")
nSubs <- as.integer(.splitEnv("NMC_N", "120,48,24"))
nmcs <- 1:3

truth <- c(cl = 4, v = 70, vp = 50, q = 4, ka = 1, vm = 1000, km = 250)
omegaTrue <- 0.09
propTrue <- 0.2

designs <- c(
  "bolus-1cpt-linear",
  "bolus-1cpt-mm",
  "bolus-2cpt-linear",
  "bolus-2cpt-mm",
  "infusion-1cpt-linear",
  "infusion-1cpt-mm",
  "infusion-2cpt-linear",
  "infusion-2cpt-mm",
  "oral-1cpt-linear",
  "oral-1cpt-mm",
  "oral-2cpt-linear",
  "oral-2cpt-mm"
)
.arm <- function(design) if (grepl("-mm$", design)) "ode" else "cf"
.modelFile <- function(design, dosing) {
  file.path(benchRoot, "models", paste0(design, "-", dosing, "-", .arm(design)), "nlmixr2.R")
}
.loadCase <- function(design, dosing) {
  env <- new.env(parent = globalenv())
  sys.source(.modelFile(design, dosing), env)
  env
}

sparseModel <- function() {
  ini({
    lcl <- 1.6
    lv <- 4.5
    lka <- 0.2
    propSd <- c(0, 0.3, 1)
    eta.cl ~ 0.15
    eta.v ~ 0.15
    eta.ka ~ 0.15
  })
  model({
    cl <- exp(lcl + eta.cl)
    v <- exp(lv + eta.v)
    ka <- exp(lka + eta.ka)
    linCmt() ~ prop(propSd)
  })
}

## One replicate of a design, all dosing records; cached in outDir/data.
simulateDesign <- function(design, rep) {
  path <- file.path(outDir, "data", design, sprintf("r%03d.rds", rep))
  if (file.exists(path)) {
    return(readRDS(path))
  }
  src <- file.path(benchRoot, "data", paste0(design, "-", .arm(design), ".csv"))
  orig <- utils::read.csv(src)
  env <- .loadCase(design, "all")
  ev <- env$caseData(src)
  ev$rowId <- seq_len(nrow(ev))
  names(ev)[names(ev) == "ID"] <- "id"
  ui <- suppressMessages(rxode2::rxode2(env$model))
  th <- names(ui$theta)
  th <- th[th != "propSd"]
  etaNames <- paste0("eta.", sub("^l", "", th))
  ids <- unique(orig$ID)
  set.seed(20261761L + 1000L * match(design, designs) + rep, kind = "L'Ecuyer-CMRG")
  p <- data.frame(id = ids)
  for (k in seq_along(th)) {
    p[[th[k]]] <- log(truth[[sub("^l", "", th[k])]])
    p[[etaNames[k]]] <- stats::rnorm(length(ids), 0, sqrt(omegaTrue))
  }
  p$propSd <- 0
  s <- suppressWarnings(suppressMessages(rxode2::rxSolve(
    ui,
    params = p,
    events = ev,
    keep = "rowId",
    returnType = "data.frame",
    addDosing = FALSE,
    atol = 1e-10,
    rtol = 1e-10,
    cores = 1L
  )))
  obs <- which(orig$EVID == 0 & orig$MDV == 0)
  ipred <- s$ipredSim[match(obs, s$rowId)]
  e <- stats::rnorm(length(obs))
  while (any(low <- e <= -5)) {
    e[low] <- stats::rnorm(sum(low))
  }
  orig$DV[obs] <- ipred * (1 + propTrue * e)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = dirname(path))
  saveRDS(orig, tmp)
  file.rename(tmp, path)
  orig
}

## Stratified (by DOSE) subsample of n subjects, fixed per (design, rep, n).
subsample <- function(d, n, seed) {
  ids <- unique(d$ID)
  if (n >= length(ids)) {
    return(d)
  }
  dose <- d$DOSE[match(ids, d$ID)]
  set.seed(seed, kind = "L'Ecuyer-CMRG")
  groups <- split(ids, dose)
  ## spread the remainder over the first groups so exactly n are kept
  per <- n %/% length(groups) + (seq_along(groups) <= n %% length(groups))
  keep <- unlist(Map(function(x, m) x[sample.int(length(x), m)], groups, per))
  d[d$ID %in% keep, ]
}

caseData <- function(job) {
  if (job$design == "sparse") {
    d <- utils::read.csv(file.path(sparseDir, sprintf("bs_pr1_%d.dta", job$rep)))
  } else {
    full <- simulateDesign(job$design, job$rep)
    tmp <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp))
    utils::write.csv(full, tmp, row.names = FALSE)
    d <- .loadCase(job$design, job$dosing)$caseData(tmp)
  }
  subsample(d, job$n, 1761L * 1000L + job$rep * 10L + job$n)
}

.grid <- function(design, dosing, reps) {
  expand.grid(
    nmc = nmcs,
    n = nSubs,
    dosing = dosing,
    design = design,
    rep = reps,
    stringsAsFactors = FALSE
  )
}

makeJobs <- function() {
  linear <- grep("-linear$", designs, value = TRUE)
  mm <- grep("-mm$", designs, value = TRUE)
  j <- rbind(
    .grid(linear, c("single", "multiple"), 1:20),
    .grid(mm, "single", 1:5),
    .grid("sparse", "sparse", 100:199)
  )
  j <- j[order(j$rep - ifelse(j$design == "sparse", 99L, 0L)), ]
  j$id <- sprintf("%s_%s_n%d_r%03d_nmc%d", j$design, j$dosing, j$n, j$rep, j$nmc)
  j
}

paramTruth <- function(name) {
  if (name == "propSd") {
    return(propTrue)
  }
  if (grepl("^eta[.]", name)) {
    return(omegaTrue)
  }
  log(truth[[sub("^l", "", name)]])
}

fitJob <- function(job) {
  model <- if (job$design == "sparse") sparseModel else .loadCase(job$design, job$dosing)$model
  d <- caseData(job)
  mdv <- if (is.null(d$MDV)) 0 else d$MDV
  obsPerId <- table(d$ID[d$EVID == 0 & mdv == 0])
  t0 <- proc.time()[["elapsed"]]
  fit <- try(
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      model,
      d,
      est = "saem",
      control = nlmixr2est::saemControl(nmc = job$nmc, print = 0, calcTables = FALSE)
    ))),
    silent = TRUE
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  base <- data.frame(
    id = job$id,
    design = job$design,
    dosing = job$dosing,
    n = length(obsPerId),
    medianObs = stats::median(as.numeric(obsPerId)),
    rep = job$rep,
    nmc = job$nmc,
    elapsed = elapsed,
    ok = !inherits(fit, "try-error"),
    stringsAsFactors = FALSE
  )
  if (!base$ok) {
    base$error <- as.character(fit)
    return(list(run = base, par = NULL))
  }
  base$error <- NA_character_
  fe <- fit$parFixedDf
  th <- rownames(fe)
  se <- if ("SE" %in% names(fe)) fe$SE else rep(NA_real_, length(th))
  om <- diag(fit$omega)
  par <- data.frame(
    id = job$id,
    param = c(th, names(om)),
    type = c(ifelse(th == "propSd", "resid", "theta"), rep("omega", length(om))),
    estimate = c(fe$Estimate, unname(om)),
    se = c(se, rep(NA_real_, length(om))),
    stringsAsFactors = FALSE
  )
  par$truth <- vapply(par$param, paramTruth, numeric(1))
  list(run = base, par = par)
}

## Workers share one queue: a job is claimed by creating its directory (after
## a crash, remove the claims without a part to resume).
runWorker <- function() {
  jobs <- readRDS(file.path(outDir, "jobs.rds"))
  partDir <- file.path(outDir, "parts")
  claimDir <- file.path(outDir, "claims")
  dir.create(partDir, recursive = TRUE, showWarnings = FALSE)
  dir.create(claimDir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i, ]
    f <- file.path(partDir, paste0(job$id, ".rds"))
    if (file.exists(f) || !dir.create(file.path(claimDir, job$id), showWarnings = FALSE)) {
      next
    }
    res <- fitJob(job)
    tmp <- paste0(f, ".tmp")
    saveRDS(res, tmp)
    file.rename(tmp, f)
    message(job$id, " ", round(res$run$elapsed, 1), "s ok=", res$run$ok)
  }
}

.armOf <- function(design, dosing) {
  ifelse(design == "sparse", "sparse", ifelse(grepl("-mm$", design), paste0("mm-", dosing), paste0("linear-", dosing)))
}

## Fit parts joined with their job; only replicates where every nmc of the
## cell succeeded, so the nmc comparison is paired.
readParts <- function() {
  parts <- lapply(list.files(file.path(outDir, "parts"), "[.]rds$", full.names = TRUE), readRDS)
  run <- do.call(rbind, lapply(parts, `[[`, "run"))
  run$nJob <- as.integer(sub(".*_n([0-9]+)_r.*", "\\1", run$id))
  run$cell <- paste(run$design, run$dosing, run$nJob, run$rep)
  nOk <- tapply(run$ok, run$cell, sum)
  run$paired <- nOk[run$cell] == length(nmcs)
  par <- do.call(rbind, lapply(parts, `[[`, "par"))
  par <- merge(par, run[run$paired, c("id", "design", "dosing", "nJob", "rep", "nmc")], by = "id")
  ## thetas are log-scale, so their error is already relative
  par$err <- ifelse(par$type == "theta", par$estimate - par$truth, par$estimate / par$truth - 1)
  par$cover <- ifelse(is.na(par$se), NA, abs(par$estimate - par$truth) <= stats::qnorm(0.975) * par$se)
  par$arm <- .armOf(par$design, par$dosing)
  run$arm <- .armOf(run$design, run$dosing)
  list(run = run, par = par)
}

## Per parameter: bias, RMSE and Wald coverage for each (design, N, nmc).
cellTable <- function(par) {
  agg <- stats::aggregate(
    cbind(bias = err, mse = err^2, coverage = cover) ~ arm + design + dosing + nJob + nmc + param + type,
    data = par,
    FUN = mean,
    na.action = stats::na.pass
  )
  agg$rmse <- sqrt(agg$mse)
  agg$mse <- NULL
  agg$reps <- stats::aggregate(err ~ arm + design + dosing + nJob + nmc + param + type, data = par, FUN = length)$err
  agg[order(agg$arm, agg$design, agg$param, agg$nJob, agg$nmc), ]
}

## Headline: per (arm, N, nmc, parameter type), averaged over designs and
## parameters, with each cell's RMSE relative to nmc = 3 on the same replicates.
headline <- function(cells, run) {
  ref <- cells[cells$nmc == 3, c("design", "dosing", "nJob", "param", "rmse")]
  names(ref)[5] <- "rmse3"
  cells <- merge(cells, ref)
  cells$ratio <- cells$rmse / cells$rmse3
  h <- stats::aggregate(
    cbind(absBias = abs(bias), rmse = rmse, rmseRatio = ratio, worstRatio = ratio, coverage = coverage) ~
      arm + nJob + nmc + type,
    data = cells,
    na.action = stats::na.pass,
    FUN = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  )
  worst <- stats::aggregate(ratio ~ arm + nJob + nmc + type, data = cells, FUN = max)
  h$worstRatio <- worst$ratio[match(
    paste(h$arm, h$nJob, h$nmc, h$type),
    paste(worst$arm, worst$nJob, worst$nmc, worst$type)
  )]
  tm <- stats::aggregate(cbind(elapsed, ok) ~ arm + nJob + nmc, data = run, FUN = mean)
  tm$medianElapsed <- stats::aggregate(elapsed ~ arm + nJob + nmc, data = run, FUN = stats::median)$elapsed
  h <- merge(h, tm[, c("arm", "nJob", "nmc", "medianElapsed", "ok")])
  h[order(h$arm, -h$nJob, h$type, h$nmc), ]
}

## Thetas, paired by replicate against nmc = 3: geometric-mean SE ratio,
## mean |error| ratio and Wald coverage.  The sign test counts fits, not
## parameters (a fit's thetas share one data set): `lost`/`gained` are the
## fits whose number of covered thetas fell/rose against nmc = 3.
pairedTheta <- function(par) {
  par <- par[par$type == "theta", c("arm", "design", "nJob", "rep", "param", "nmc", "se", "err", "cover")]
  w <- stats::reshape(par, idvar = c("arm", "design", "nJob", "rep", "param"), timevar = "nmc", direction = "wide")
  out <- list()
  for (k in setdiff(nmcs, 3L)) {
    for (d in split(w, paste(w$arm, w$nJob))) {
      ## pairs without an SE on either side cannot be scored
      d <- d[!is.na(d[[paste0("cover.", k)]]) & !is.na(d$cover.3), ]
      ck <- d[[paste0("cover.", k)]]
      delta <- tapply(ck - d$cover.3, paste(d$design, d$rep), sum)
      lost <- sum(delta < 0)
      gained <- sum(delta > 0)
      out[[length(out) + 1L]] <- data.frame(
        arm = d$arm[1],
        nJob = d$nJob[1],
        nmc = k,
        fits = length(delta),
        seRatio = exp(mean(log(d[[paste0("se.", k)]] / d$se.3))),
        absErrRatio = mean(abs(d[[paste0("err.", k)]])) / mean(abs(d$err.3)),
        coverage = mean(ck),
        coverage3 = mean(d$cover.3),
        lost = lost,
        gained = gained,
        p = if (lost + gained > 0) stats::binom.test(lost, lost + gained)$p.value else 1
      )
    }
  }
  out <- do.call(rbind, out)
  out[order(out$arm, -out$nJob, out$nmc), ]
}

.fmt <- function(d) {
  num <- vapply(d, is.numeric, logical(1))
  d[num] <- lapply(d[num], function(x) formatC(x, digits = 3, format = "g"))
  c(
    paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  )
}

## Writes the committed tables: per-cell CSV and the headline markdown.
report <- function(resDir) {
  p <- readParts()
  cells <- cellTable(p$par)
  h <- headline(cells, p$run)
  pt <- pairedTheta(p$par)
  dir.create(resDir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(pt, file.path(resDir, "saem-nmc-benchmark-paired.csv"), row.names = FALSE)
  utils::write.csv(cells, file.path(resDir, "saem-nmc-benchmark-cells.csv"), row.names = FALSE)
  utils::write.csv(h, file.path(resDir, "saem-nmc-benchmark-headline.csv"), row.names = FALSE)
  writeLines(
    c(
      "# SAEM nmc benchmark (#1761): headline",
      "",
      paste0("Fits: ", nrow(p$run), " (", sum(!p$run$ok), " failed); paired replicates only."),
      "",
      .fmt(h),
      "",
      "## Thetas paired against nmc = 3",
      "",
      .fmt(pt)
    ),
    file.path(resDir, "saem-nmc-benchmark-headline.md")
  )
  invisible(h)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) args[1] else "jobs"
  dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
  if (cmd == "jobs") {
    jobs <- makeJobs()
    saveRDS(jobs, file.path(outDir, "jobs.rds"))
    message(nrow(jobs), " jobs")
  } else if (cmd == "run") {
    rxode2::setRxThreads(1L)
    runWorker()
  } else if (cmd == "report") {
    report(if (length(args) > 1) args[2] else "results")
  }
  invisible()
}

if (!interactive() && sys.nframe() == 0L) {
  main()
}
