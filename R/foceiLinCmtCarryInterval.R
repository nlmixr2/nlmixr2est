# Whether the loaded rxode2 advances a linCmt() interval with that interval's
# covariates (rxode2 PR 1517: locf the start record's, midpoint their mean).
# Without it every interpolation advances with the end record's, and the
# carry reads each covariate at the record that ends the interval
# (end-record mode).  Remove with test-dependency-workarounds.R's
# interval-covariate block.

.carryIntervalEnv <- new.env(parent = emptyenv())

#' A probe's yes/no, without moving a random number stream, so a session's
#' later draws do not depend on whether the probe already ran
#'
#' Every rxSolve() seeds rxode2's engines, from R's stream unless an
#' rxSetSeed() stream is active: the probe solves on one of its own, and R's
#' generator is never touched.
#' @noRd
.rxFoceiLinCmtProbe <- function(probe) {
  # an unsigned 32 bit seed read as a signed integer
  .seed <- rxode2::rxGetSeed()
  if (identical(.seed, -1L)) {
    # no stream, or the one at 2^32 - 1, which reads the same: the solve draws
    # from R's generator or moves that stream, and the one it did is put back
    .r <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(
      if (rxode2::rxGetSeed() != -1L) {
        rxode2::rxSetSeed(2^32 - 1)
      } else if (is.null(.r)) {
        suppressWarnings(rm(".Random.seed", envir = globalenv()))
      } else {
        assign(".Random.seed", .r, envir = globalenv())
      }
    )
  } else {
    # (the seed 2^31 reads as NA, R's smallest integer)
    on.exit(rxode2::rxSetSeed(if (is.na(.seed)) 2^31 else .seed %% 2^32))
    rxode2::rxSetSeed(1)
  }
  isTRUE(try(probe(), silent = TRUE))
}

#' Does the loaded rxode2 advance a linCmt() interval with that interval's
#' covariates?  Probed once per session.
#' @noRd
.rxFoceiLinCmtIntervalCovs <- function() {
  if (is.null(.carryIntervalEnv$covs)) {
    .carryIntervalEnv$covs <- .rxFoceiLinCmtProbe(.rxFoceiLinCmtIntervalProbe)
  }
  .carryIntervalEnv$covs
}

#' One linCmt() solve: the interval (0, 1] runs at k = 1 when it is advanced
#' with the start record's covariate under locf, at the end record's k = 2
#' when it is not
#' @noRd
.rxFoceiLinCmtIntervalProbe <- function() {
  .m <- suppressMessages(rxode2::rxode2("cl <- rxLcProbeCov\nv <- 1\ncp <- linCmt()"))
  .ev <- data.frame(
    id = 1L,
    time = c(0, 1),
    amt = c(1, 0),
    evid = c(1L, 0L),
    cmt = 1L,
    rxLcProbeCov = c(1, 2)
  )
  .r <- rxode2::rxSolve(.m, events = .ev, covsInterpolation = "locf", returnType = "data.frame")
  abs(.r$cp[1] - exp(-1)) < 1e-8
}

#' Does the loaded rxode2 keep the calculated variables through a steady-state
#' dose?  The interval's covariate is the lag of one, and an rxode2 that clears
#' them reads 0 at the dose's record during the solve.  Probed once per session.
#' @noRd
.rxFoceiLinCmtSsLag <- function() {
  if (is.null(.carryIntervalEnv$ssLag)) {
    .carryIntervalEnv$ssLag <- .rxFoceiLinCmtProbe(.rxFoceiLinCmtSsLagProbe)
  }
  .carryIntervalEnv$ssLag
}

#' A state that gains the covariate of two records back: 1 in the interval
#' after the ss = 2 dose at the second record, 0 when the lag was cleared there
#' @noRd
.rxFoceiLinCmtSsLagProbe <- function() {
  .m <- suppressMessages(rxode2::rxode2(
    "w <- rxLcProbeCov\nl <- lag0(w)\nl2 <- lag0(l)\nd/dt(a) <- -a\nd/dt(b) <- l2"
  ))
  .ev <- data.frame(
    id = 1L,
    time = c(0, 1, 2),
    amt = c(0, 1, 0),
    evid = c(0L, 1L, 0L),
    cmt = 1L,
    ii = c(0, 12, 0),
    ss = c(0, 2, 0),
    rxLcProbeCov = c(1, 2, 3)
  )
  .r <- rxode2::rxSolve(.m, events = .ev, covsInterpolation = "locf", returnType = "data.frame")
  abs(.r$b[2] - 1) < 1e-4
}

#' Does the data have a steady-state record: an `ss` in `ss`, or a classic EVID ending in `flag`?
#' @noRd
.rxFoceiLinCmtHasSs <- function(data, ss = c(1, 2, 3), flag = c(9:13, 19, 20, 40)) {
  .d <- as.data.frame(data)
  .n <- tolower(names(.d))
  .num <- function(col) suppressWarnings(as.numeric(.d[[match(col, .n)]]))
  ("ss" %in% .n && any(.num("ss") %in% ss)) ||
    ("evid" %in% .n && any(.num("evid") >= 100 & .num("evid") %% 100 %in% flag, na.rm = TRUE))
}

#' Does the data have an added steady-state dose (ss = 2, or its classic EVID)?
#' @noRd
.rxFoceiLinCmtHasSs2 <- function(data) {
  .rxFoceiLinCmtHasSs(data, 2, c(19, 20))
}

#' Why linCmt() has no eta derivative for this model and data, or NULL
#'
#' rxode2lincmt's older f() read is NA for a regimen with an added steady
#' state (ss = 2), so a fit with an eta in f() cannot start.  The dose
#' sensitivities (`.rxFoceiLinCmtDoseLanes()`) are exact there.  This is
#' reached only when the model could not be solved as ODEs.
#' @noRd
.rxFoceiLinCmtNoFSs2 <- function(ui, data) {
  .lanes <- get0(".rxFoceiLinCmtDoseLanes", mode = "function")
  # without etas there is no eta derivative to miss (nor a ui$foceiEtaS)
  if (
    !.foceiUsesLinCmt(ui) ||
      all(is.na(ui$iniDf$neta1)) ||
      !.rxFoceiLinCmtHasSs2(data) ||
      (!is.null(.lanes) && .lanes())
  ) {
    return(NULL)
  }
  .s <- ui$foceiEtaS
  .f <- ls(envir = .s, pattern = "^rx_f_.+_$", all.names = TRUE)
  .eta <- vapply(.f, function(n) any(startsWith(.rxFoceiCarryFreeSyms(get(n, envir = .s)), "ETA_")), logical(1))
  if (any(.eta)) {
    "linCmt() has no sensitivity to f() with an ss=2 dose"
  }
}

#' Can the carry follow the data's steady-state records with the loaded
#' rxode2 and rxode2lincmt?
#' @noRd
.rxFoceiLinCmtCarrySsServed <- function(data) {
  .rxFoceiLinCmtCarrySsPartCapable() &&
    (!.rxFoceiLinCmtHasSs2(data) || !.rxFoceiLinCmtIntervalCovs() || .rxFoceiLinCmtSsLag())
}
