#!/usr/bin/env Rscript
# Benchmark foceiControl(fast="auto") on linCmt() models (#2096) against
# fast=FALSE (bobyqa, the previous default for linCmt()) and fast=TRUE with
# the BFGS curvature (outerTrustHessian="bfgs", what trust used before #2096).
#
# The cases are rxode2lincmt's bench/lincmt_focei.R ones, also used for the
# ferx comparison of #1223: 100 subjects, three doses 24 h apart, a bolus,
# 1-h infusion or oral dose, 1 or 2 compartments, log-normal etas on every
# PK parameter but the peripheral ones and a proportional error, fit from
# 1.2 x the true values.
#
# Usage, on an optimized INSTALLED build (load_all() compiles at -O0):
#   R CMD INSTALL -l <lib> .
#   R_LIBS=<lib> Rscript inst/benchmarks/benchmark-fast-auto-lincmt.R [outDir] [reps]
# Writes fast-auto-lincmt-benchmark.{csv,md} to outDir (default
# inst/benchmarks/results).  Each arm is warmed up once (compiles), then the
# minimum of `reps` (default 3) timed fits is kept.  One thread throughout.
# Needs an rxode2 / rxode2lincmt with second-order linCmt() (including the
# rxode2 fix that keeps a Subs() product grouped); it stops otherwise.
suppressPackageStartupMessages({
  library(nlmixr2est)
  library(rxode2)
})
setRxThreads(1L)
.bargs <- commandArgs(trailingOnly = TRUE)
.outDir <- if (length(.bargs) >= 1) .bargs[1] else "inst/benchmarks/results"
.reps <- if (length(.bargs) >= 2) as.integer(.bargs[2]) else 3L
dir.create(.outDir, showWarnings = FALSE, recursive = TRUE)

.simCase <- function(route, nCmt, nSub = 100L) {
  oral <- route == "oral"
  trueTheta <- if (oral) c(ka = 1.2, cl = 4, v = 30) else c(cl = 4, v = 30)
  etaNm <- names(trueTheta)
  if (nCmt == 2) {
    trueTheta <- c(trueTheta, q = 8, vp = 60)
  }
  doseTimes <- c(0, 24, 48)
  obsTimes <- sort(unique(c(outer(c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 16, 24), doseTimes, "+"))))
  eta <- rxWithSeed(42, matrix(rxnorm(0, 0.3, nSub * length(etaNm)), nSub, dimnames = list(NULL, etaNm)))
  pars <- as.data.frame(sweep(exp(eta), 2, trueTheta[etaNm], "*"))
  for (p in setdiff(names(trueTheta), etaNm)) {
    pars[[p]] <- trueTheta[[p]]
  }
  doseCmt <- if (oral) "depot" else "central"
  odeLines <- paste0(
    if (oral) "d/dt(depot) = -ka*depot\nd/dt(central) = ka*depot" else "d/dt(central) =",
    " - cl/v*central",
    if (nCmt == 2) " - q/v*central + q/vp*periph\nd/dt(periph) = q/v*central - q/vp*periph" else ""
  )
  simMod <- rxode2(paste0(odeLines, "\ncp = central/v"))
  ev <- et(amt = 100, cmt = doseCmt, time = doseTimes, dur = if (route == "infusion") 1 else 0) |>
    et(obsTimes)
  sim <- rxSolve(simMod, pars, ev, cores = 1L, addDosing = FALSE)
  eps <- rxWithSeed(43, rxnorm(0, 0.15, nrow(sim)))
  obs <- data.frame(
    ID = sim$sim.id,
    TIME = sim$time,
    DV = sim$cp * (1 + eps),
    AMT = 0,
    RATE = 0,
    EVID = 0,
    CMT = "central"
  )
  dose <- expand.grid(TIME = doseTimes, ID = seq_len(nSub))
  dose <- data.frame(
    ID = dose$ID,
    TIME = dose$TIME,
    DV = NA_real_,
    AMT = 100,
    RATE = if (route == "infusion") 100 else 0,
    EVID = 1,
    CMT = doseCmt
  )
  dat <- rbind(dose, obs)
  dat <- dat[order(dat$ID, dat$TIME, -dat$EVID), ]
  fixed <- setdiff(names(trueTheta), etaNm)
  txt <- sprintf(
    "function() {\nini({\n%s\n})\nmodel({\n%s\ncp <- linCmt()\ncp ~ prop(prop.sd)\n})\n}",
    paste(
      c(
        sprintf("l%s <- log(%.6g)", names(trueTheta), trueTheta * 1.2),
        sprintf("eta.%s ~ 0.1", etaNm),
        "prop.sd <- 0.2"
      ),
      collapse = "\n"
    ),
    paste(
      c(
        sprintf("%s <- exp(l%s + eta.%s)", etaNm, etaNm, etaNm),
        if (length(fixed)) sprintf("%s <- exp(l%s)", fixed, fixed)
      ),
      collapse = "\n"
    )
  )
  list(ui = eval(parse(text = txt)), data = dat)
}

.arms <- list(
  bobyqa = list(fast = FALSE),
  trustBfgs = list(fast = TRUE, outerTrustHessian = "bfgs"),
  auto = list()
)

.fitArm <- function(case, arm) {
  ctl <- do.call(
    foceiControl,
    c(list(calcTables = FALSE, print = 0L, covMethod = "", rxControl = rxControl(cores = 1L)), arm)
  )
  one <- function() {
    t0 <- proc.time()[["elapsed"]]
    fit <- suppressWarnings(suppressMessages(nlmixr2(case$ui, case$data, "focei", ctl)))
    list(
      time = proc.time()[["elapsed"]] - t0,
      objf = fit$objective,
      nObjf = sum(fit$parHistData$type == "Unscaled"),
      fast = isTRUE(fit$control$fast),
      outerOpt = fit$control$outerOptTxt
    )
  }
  invisible(one())
  z <- lapply(seq_len(.reps), function(i) one())
  z[[which.min(vapply(z, function(r) r$time, numeric(1)))]]
}

.rows <- list()
for (route in c("bolus", "infusion", "oral")) {
  for (nCmt in 1:2) {
    case <- .simCase(route, nCmt)
    name <- sprintf("%s-%dcmt", route, nCmt)
    for (a in names(.arms)) {
      r <- .fitArm(case, .arms[[a]])
      if (a != "bobyqa" && !r$fast) {
        stop("the '", a, "' arm fell back to fast=FALSE: rxode2/rxode2lincmt lack second-order linCmt()", call. = FALSE)
      }
      cat(sprintf(
        "%s %s: %.2f s, %d outer, objf %.4f (fast=%s, %s)\n",
        name,
        a,
        r$time,
        r$nObjf,
        r$objf,
        r$fast,
        r$outerOpt
      ))
      .rows[[length(.rows) + 1L]] <- data.frame(
        case = name,
        arm = a,
        time = r$time,
        nObjf = r$nObjf,
        objf = r$objf,
        fast = r$fast,
        outerOpt = r$outerOpt
      )
    }
  }
}
res <- do.call(rbind, .rows)
utils::write.csv(res, file.path(.outDir, "fast-auto-lincmt-benchmark.csv"), row.names = FALSE)

.w <- function(a, col) res[res$arm == a, col]
.cases <- unique(res$case)
.speed <- .w("bobyqa", "time") / .w("auto", "time")
md <- c(
  "# fast=\"auto\" on linCmt() FOCEi fits (#2096)",
  "",
  sprintf(
    "%d cases, %d thread, best of %d warm fits.  auto vs bobyqa: median speedup %.2fx (range %.2f-%.2fx); auto objf - bobyqa objf ranges %.4f to %.4f.",
    length(.cases),
    1L,
    .reps,
    stats::median(.speed),
    min(.speed),
    max(.speed),
    min(.w("auto", "objf") - .w("bobyqa", "objf")),
    max(.w("auto", "objf") - .w("bobyqa", "objf"))
  ),
  "",
  "| case | bobyqa (s) | objf evals | trust, BFGS (s) | objf evals | auto (s) | objf evals | auto - bobyqa objf |",
  "|---|---|---|---|---|---|---|---|",
  sprintf(
    "| %s | %.2f | %d | %.2f | %d | %.2f | %d | %.4f |",
    .cases,
    .w("bobyqa", "time"),
    .w("bobyqa", "nObjf"),
    .w("trustBfgs", "time"),
    .w("trustBfgs", "nObjf"),
    .w("auto", "time"),
    .w("auto", "nObjf"),
    .w("auto", "objf") - .w("bobyqa", "objf")
  )
)
writeLines(md, file.path(.outDir, "fast-auto-lincmt-benchmark.md"))
cat(md, sep = "\n")
