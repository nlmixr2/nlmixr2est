#!/usr/bin/env Rscript
# Benchmark foceiControl(fast="auto") (#1223) against fast=FALSE ("bobyqa",
# the previous default) on every closed-form (no ODE, no linCmt()) FOCEi-family
# fit in this package's tests and the nlmixr2 vignettes, plus a few simulated
# 100-subject cases.
#
# The test/vignette source is executed with nlmixr2()/nlmixr() intercepted: a
# focei/foce/focep (or m*/i*) fit of a closed-form model is run once with
# fast=FALSE and once with fast="auto" (same ui/data/other control); every other
# call errors at once so sourcing stays cheap.
#
# Usage, on an optimized INSTALLED build (load_all() compiles at -O0):
#   R CMD INSTALL -l <lib> .
#   R_LIBS=<lib> Rscript inst/benchmarks/benchmark-fast-auto.R [outDir] [vignetteDir]
# Writes fast-auto-benchmark.{csv,log,md} to outDir (default
# inst/benchmarks/results).  A failed or skipped entry is logged, not dropped.
suppressPackageStartupMessages(library(nlmixr2est))
rxode2::setRxThreads(1L)
.bargs <- commandArgs(trailingOnly = TRUE)
.outDir <- if (length(.bargs) >= 1) .bargs[1] else "inst/benchmarks/results"
.vigDir <- if (length(.bargs) >= 2) .bargs[2] else path.expand("~/src/nlmixr2/vignettes")
dir.create(.outDir, showWarnings = FALSE, recursive = TRUE)
.csvPath <- file.path(.outDir, "fast-auto-benchmark.csv")
.mdPath <- file.path(.outDir, "fast-auto-benchmark.md")
.logCon <- file(file.path(.outDir, "fast-auto-benchmark.log"), open = "w")
.blog <- function(fmt, ...) {
  msg <- sprintf(fmt, ...)
  cat(msg, "\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg, "\n", file = .logCon)
  flush(.logCon)
}

.autoEst <- c("focei", "foce", "focep", "mfocei", "mfoce", "mfocep", "ifocei", "ifoce", "ifocep")

.isClosedForm <- function(object) {
  ui <- tryCatch(suppressMessages(rxode2::assertRxUi(object)), error = function(e) NULL)
  if (is.null(ui)) {
    return(FALSE)
  }
  mv <- rxode2::rxModelVars(ui)
  length(mv$state) == 0L && isTRUE(mv$flags[["linCmtFlg"]] == 0L)
}

.results <- list()
.record <- function(source, model, est, old, auto) {
  row <- data.frame(
    source = source,
    model = model,
    est = est,
    old_ok = old$ok,
    old_time = old$time,
    old_objf = old$objf,
    old_nOuter = old$nOuter,
    auto_ok = auto$ok,
    auto_time = auto$time,
    auto_objf = auto$objf,
    auto_nOuter = auto$nOuter,
    auto_fast = auto$fast,
    auto_outerOpt = auto$outerOpt,
    dObjf = auto$objf - old$objf,
    speedup = old$time / auto$time,
    error = paste(stats::na.omit(c(old$error, auto$error)), collapse = "; "),
    stringsAsFactors = FALSE
  )
  .results[[length(.results) + 1L]] <<- row
  utils::write.csv(do.call(rbind, .results), .csvPath, row.names = FALSE)
  .blog(
    "[%s] %s %s: bobyqa %.2fs objf=%s n=%s | auto(%s %s) %.2fs objf=%s n=%s | dObjf=%s",
    source,
    model,
    est,
    old$time,
    format(old$objf),
    old$nOuter,
    auto$fast,
    auto$outerOpt,
    auto$time,
    format(auto$objf),
    auto$nOuter,
    format(row$dObjf)
  )
}

.fitOnce <- function(object, data, est, ctlList, fast, dots) {
  ctlList$fast <- fast
  ctlList$calcTables <- FALSE
  ctlList$covMethod <- ""
  ctlList$print <- 0L
  ctlList$outerOpt <- NULL
  ctlList$outerOptTxt <- NULL
  ctlList$outerOptFun <- NULL
  ctlList$outerOptDefault <- NULL
  ctlList$rel.tol <- NULL
  ctlList$relTolDefault <- NULL
  fit <- tryCatch(
    suppressWarnings(suppressMessages(do.call(
      nlmixr2est::nlmixr2,
      c(list(object = object, data = data, est = est, control = ctlList), dots)
    ))),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(list(
      ok = FALSE,
      time = NA_real_,
      objf = NA_real_,
      nOuter = NA_integer_,
      fast = NA,
      outerOpt = NA_character_,
      error = conditionMessage(fit),
      fit = NULL
    ))
  }
  list(
    ok = TRUE,
    time = as.numeric(fit$time$optimize),
    objf = as.numeric(fit$objective),
    nOuter = tryCatch(nrow(fit$parHist), error = function(e) NA_integer_),
    fast = isTRUE(fit$control$fast),
    outerOpt = as.character(fit$control$outerOptTxt),
    error = NA_character_,
    fit = fit
  )
}

.bench <- function(source, model, object, data, est, ctlList = list(), dots = list()) {
  old <- .fitOnce(object, data, est, ctlList, FALSE, dots)
  auto <- .fitOnce(object, data, est, ctlList, "auto", dots)
  .record(source, model, est, old, auto)
  auto$fit
}

.tag <- "unknown"
.counter <- 0L
.wrap <- function(
  object,
  data,
  est = NULL,
  control = list(),
  table = list(),
  ...,
  save = NULL,
  envir = parent.frame()
) {
  if (is.null(est) || !(est %in% .autoEst) || missing(data) || !.isClosedForm(object)) {
    stop("benchmark: not a closed-form FOCEi-family fit", call. = FALSE)
  }
  .counter <<- .counter + 1L
  ctlList <- tryCatch(as.list(unclass(control)), error = function(e) list())
  fit <- .bench(.tag, sprintf("%s#%d", .tag, .counter), object, data, est, ctlList, list(...))
  if (is.null(fit)) {
    stop("benchmark: fit failed", call. = FALSE)
  }
  fit
}

.sourceCorpusFile <- function(path, tag) {
  .tag <<- tag
  .counter <<- 0L
  env <- new.env(parent = globalenv())
  assign("nlmixr2", .wrap, envir = env)
  assign("nlmixr", .wrap, envir = env)
  .run <- function(desc, code) tryCatch(force(code), error = function(e) NULL)
  assign("test_that", .run, envir = env)
  assign("nmTest", function(code) tryCatch(force(code), error = function(e) NULL), envir = env)
  for (.s in c("skip_on_cran", "skip_if_not_installed", "skip_on_ci", "skip", "skip_if", "skip_if_not")) {
    assign(.s, function(...) invisible(NULL), envir = env)
  }
  ok <- tryCatch(
    {
      source(path, local = env, echo = FALSE)
      TRUE
    },
    error = function(e) {
      .blog("[%s] source() failed: %s", tag, conditionMessage(e))
      FALSE
    }
  )
  invisible(ok)
}

# (a) simulated 100-subject cases
.runSimulated <- function() {
  ini1 <- quote(ini({
    tka <- log(1.2)
    tcl <- log(3)
    tv <- log(30)
    eta.ka ~ 0.3
    eta.cl ~ 0.1
    eta.v ~ 0.1
    prop.sd <- 0.1
  }))
  mk <- function(body) {
    f <- function() {}
    body(f) <- as.call(list(quote(`{`), ini1, as.call(list(quote(model), body))))
    f
  }
  pkAlg <- mk(quote({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    cp <- 100 * ka / (v * (ka - cl / v)) * (exp(-cl / v * TIME) - exp(-ka * TIME))
    cp ~ prop(prop.sd)
  }))
  pkLin <- mk(quote({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    cp <- linCmt()
    cp ~ prop(prop.sd)
  }))
  ev <- rxode2::et(amt = 100) |>
    rxode2::et(c(0.5, 1, 2, 4, 8, 12, 23.9)) |>
    rxode2::et(id = 1:100)
  sim <- as.data.frame(rxode2::rxSolve(pkLin, ev, addDosing = TRUE, seed = 1))
  pkData <- data.frame(
    ID = sim$id,
    TIME = sim$time,
    AMT = sim$amt,
    EVID = sim$evid,
    DV = ifelse(sim$evid == 0, sim$sim, 0)
  )
  emax <- function() {
    ini({
      te0 <- log(10)
      temax <- log(50)
      tec50 <- log(5)
      eta.e0 ~ 0.1
      eta.emax ~ 0.1
      eta.ec50 ~ 0.2
      add.sd <- 2
    })
    model({
      e0 <- exp(te0 + eta.e0)
      emax <- exp(temax + eta.emax)
      ec50 <- exp(tec50 + eta.ec50)
      eff <- e0 + emax * C / (ec50 + C)
      eff ~ add(add.sd)
    })
  }
  emaxData <- expand.grid(C = c(0, 1, 2.5, 5, 10, 20, 40), ID = 1:60)
  emaxData$TIME <- stats::ave(emaxData$C, emaxData$ID, FUN = seq_along)
  emaxData$DV <- rxode2::rxSolve(emax, emaxData, seed = 3)$sim
  for (est in c("focei", "foce")) {
    .bench("simulated", "pk-1cmt-oral-closed-form", pkAlg, pkData, est)
    .bench("simulated", "emax", emax, emaxData, est)
  }
}

.runCorpus <- function() {
  .tests <- sort(list.files("tests/testthat", "^test-.*[.][Rr]$", full.names = TRUE))
  .tests <- .tests[vapply(
    .tests,
    function(f) {
      any(grepl("\"(m|i)?foce(i|p)?\"", readLines(f, warn = FALSE)))
    },
    logical(1)
  )]
  .blog("sourcing %d test files", length(.tests))
  for (f in .tests) {
    .sourceCorpusFile(f, paste0("test:", sub("^test-(.*)[.][Rr]$", "\\1", basename(f))))
  }
  if (dir.exists(.vigDir) && requireNamespace("knitr", quietly = TRUE)) {
    for (rmd in sort(list.files(.vigDir, "\\.Rmd$", recursive = TRUE, full.names = TRUE))) {
      rFile <- tempfile(fileext = ".R")
      if (
        isTRUE(
          tryCatch(knitr::purl(rmd, output = rFile, documentation = 0L, quiet = TRUE), error = function(e) FALSE) !=
            FALSE
        )
      ) {
        .sourceCorpusFile(rFile, paste0("vignette:", sub("\\.Rmd$", "", basename(rmd))))
      }
      unlink(rFile)
    }
  } else {
    .blog("vignettes not found at %s -- skipped", .vigDir)
  }
}

.runSimulated()
.runCorpus()

res <- do.call(rbind, .results)
ok <- res$old_ok & res$auto_ok
.fmt <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, digits = d, format = "f"))
md <- c(
  "# fast=\"auto\" vs fast=FALSE on closed-form FOCEi-family fits",
  "",
  sprintf(
    "%d fits; %d resolved to fast=TRUE; both settings fit %d.  Median speedup (bobyqa time / auto time) %.2fx; median |dObjf| %.4f; auto worse by > 0.1 on %d.",
    nrow(res),
    sum(res$auto_fast %in% TRUE),
    sum(ok),
    stats::median(res$speedup[ok]),
    stats::median(abs(res$dObjf[ok])),
    sum(res$dObjf[ok] > 0.1)
  ),
  "",
  "| source | est | bobyqa (s) | outer | auto (s) | outer | auto fast/outerOpt | dObjf |",
  "|---|---|---|---|---|---|---|---|",
  sprintf(
    "| %s | %s | %s | %s | %s | %s | %s/%s | %s |",
    res$model,
    res$est,
    .fmt(res$old_time),
    res$old_nOuter,
    .fmt(res$auto_time),
    res$auto_nOuter,
    res$auto_fast,
    res$auto_outerOpt,
    .fmt(res$dObjf, 4)
  )
)
writeLines(md, .mdPath)
.blog("done: %d rows", nrow(res))
close(.logCon)
