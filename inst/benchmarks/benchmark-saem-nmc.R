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
##   Rscript benchmark-saem-nmc.R run <worker> <nWorkers>
##   Rscript benchmark-saem-nmc.R summary               # score -> results/
##
## Environment:
##   NMC_BENCH_ROOT   nlme-benchmark checkout (data/, models/)
##   NMC_SPARSE_DIR   sparse corpus (bs_pr1_<rep>.dta)
##   NMC_OUT          working directory for replicates and fit parts
##   NMC_REPS         replicates per cell (default 20)
##   NMC_DOSING       dosing subsets (default "single,multiple,all")
##   NMC_N            subject counts (default "120,48,24")

.env <- function(name, default) {
  v <- Sys.getenv(name, "")
  if (v == "") default else v
}
.splitEnv <- function(name, default) strsplit(.env(name, default), ",", fixed = TRUE)[[1]]

benchRoot <- .env("NMC_BENCH_ROOT", "~/src/nlme-benchmark")
sparseDir <- .env("NMC_SPARSE_DIR", "~/src/nlmixr2test/cpt/sparse")
outDir <- .env("NMC_OUT", "saem-nmc-work")
reps <- seq_len(as.integer(.env("NMC_REPS", "20")))
dosings <- .splitEnv("NMC_DOSING", "single,multiple,all")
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
  keep <- unlist(lapply(split(ids, dose), function(x) x[sample.int(length(x), n %/% length(unique(dose)))]))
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

makeJobs <- function() {
  j <- expand.grid(
    nmc = nmcs,
    rep = reps,
    n = nSubs,
    dosing = dosings,
    design = designs,
    stringsAsFactors = FALSE
  )
  sp <- expand.grid(
    nmc = nmcs,
    rep = reps + 99L,
    n = nSubs,
    dosing = "sparse",
    design = "sparse",
    stringsAsFactors = FALSE
  )
  j <- rbind(j, sp)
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

runWorker <- function(worker, nWorkers) {
  jobs <- readRDS(file.path(outDir, "jobs.rds"))
  ## longest first within each worker's share: MM/2-cmt/all, large N
  mine <- jobs[seq_len(nrow(jobs)) %% nWorkers == (worker - 1L), ]
  partDir <- file.path(outDir, "parts")
  dir.create(partDir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(mine))) {
    job <- mine[i, ]
    f <- file.path(partDir, paste0(job$id, ".rds"))
    if (file.exists(f)) {
      next
    }
    res <- fitJob(job)
    tmp <- paste0(f, ".tmp")
    saveRDS(res, tmp)
    file.rename(tmp, f)
    message(job$id, " ", round(res$run$elapsed, 1), "s ok=", res$run$ok)
  }
}

## Wald coverage, relative bias (log-scale bias for log thetas) and RMSE.
summarizeParts <- function() {
  parts <- lapply(list.files(file.path(outDir, "parts"), "[.]rds$", full.names = TRUE), readRDS)
  run <- do.call(rbind, lapply(parts, `[[`, "run"))
  par <- do.call(rbind, lapply(parts, `[[`, "par"))
  par <- merge(par, run[, c("id", "design", "dosing", "n", "rep", "nmc")], by = "id")
  par$err <- ifelse(par$type == "theta", par$estimate - par$truth, par$estimate / par$truth - 1)
  par$cover <- ifelse(is.na(par$se), NA, abs(par$estimate - par$truth) <= stats::qnorm(0.975) * par$se)
  key <- c("design", "dosing", "n", "nmc", "param", "type")
  agg <- stats::aggregate(
    cbind(bias = par$err, rmse = par$err^2, coverage = par$cover) ~
      design + dosing + n + nmc + param + type,
    data = par,
    FUN = mean,
    na.action = stats::na.pass
  )
  agg$rmse <- sqrt(agg$rmse)
  agg <- agg[do.call(order, agg[key]), ]
  tm <- stats::aggregate(cbind(elapsed, ok) ~ design + dosing + n + nmc, data = run, FUN = function(x) {
    c(median = stats::median(x), mean = mean(x))
  })
  list(run = run, par = par, agg = agg, time = tm)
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
    runWorker(as.integer(args[2]), as.integer(args[3]))
  } else if (cmd == "summary") {
    s <- summarizeParts()
    saveRDS(s, file.path(outDir, "summary.rds"))
  }
  invisible()
}

if (!interactive()) {
  main()
}
