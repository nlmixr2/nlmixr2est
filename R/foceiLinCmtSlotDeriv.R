#' The `linCmt()` slot derivatives the costate driver needs, as lines of the forward outer model
#'
#' rxode2lincmt's costate sweep (`linCmtAdjObs`) works in the space of the kernel's slots; what turns its result into
#' the etas' derivatives are the slots' values and their first and second eta derivatives, and `R`'s derivatives in
#' the prediction.  They are extra lhs columns of the forward outer model, whose own first-order columns are 0
#' ([.foceiLinCmtZeroFirst()]).  Only a model whose swept thetas are all mu-referenced (`cs = etas`) is served: the
#' slot's theta derivative then is its eta derivative.
#'
#' Slot k is the kernel's order (p1, v1, p2, p3, p4, p5, ka); a slot that is the constant 0 is left out.
#' Columns: `rx_lcSl<k>_` (value), `rx_lcD<k>_<i>_` (d/deta_i), `rx_lcDD<k>_<i>_<j>_` (i <= j), `rx_lcRf_`, `rx_lcRff_`
#' (dR/df, d2R/df2) and `rx_lcRfs<n>_` (d2R/df dsigma_n).
#' @param ui rxode2 ui
#' @param s pruned symengine env of the build
#' @param eta eta symbol names (`ETA_<i>_`) of the directions
#' @param sigTh theta numbers of the residual parameters
#' @return a reason (character) when the model is out of scope, else list(lines, cols) with `cols` the column
#'   names (`slot`, `d`, `d2`: for the used slots k in `used`; `rf`, `rff`, `rfs`; `d` is slot-major then eta, `d2` slot-major
#'   then the pair (i <= j) in column order), `used`, `nEta`
#' @noRd
.foceiLinCmtSlotScope <- function(ui, s, eta) {
  if (!.foceiUsesLinCmt(ui) || !.foceiLinCmtHasSecondOrder()) {
    return("the installed rxode2lincmt has no second-order linCmt() reads")
  }
  .a <- .rxFoceiCarryPredArgs(ui, s)
  if (is.null(.a)) {
    return("not a pure linCmt() model with one structural call")
  }
  .txt <- vapply(seq_along(.a), function(i) .foceiEcSe(.a[[i]]), character(1))
  .const <- tryCatch(rxode2::rxGetControl(ui, "foceiConstCovs", NULL), error = function(e) NULL)
  # (rxS(pkTime = TRUE) loads a PK-type `t` as rx_time_pk; the time and dose-time functions are calls)
  .tvSyms <- c(setdiff(ui$allCovs, .const), "t", "time", .rxFoceiCarryTimeSyms, "newind", "NEWIND", "rxFlag")
  # the dose-history functions rxode2 itself treats as time-varying (tad(), tafd0(), tlast0(), dose0(), ...)
  .tvFns <- c(
    get0(".rxToSEDualVarFunction", envir = asNamespace("rxode2"), inherits = FALSE),
    c("tad", "tafd", "tlast", "tfirst", "dosenum", "podo", "dose", "tad0", "tad1", "mtime")
  )
  .vars <- lapply(9:15, function(k) all.names(str2lang(.txt[k])))
  if (any(vapply(.vars, function(.v) any(.v %in% c(.tvSyms, .tvFns)), logical(1)))) {
    return("a time-varying linCmt() parameter")
  }
  if (any(grepl("^rx_(f|lag|alag|rate|dur)_.+_$", ls(envir = s, all.names = TRUE)))) {
    return("a modeled dose with the linCmt() costate sweep")
  }
  # a time switch (`if (t >= g)`, mtime()) moves the slots at an event time
  if (
    any(grepl("^mtime\\(", get0("..mtime", envir = s, inherits = FALSE))) ||
      any(vapply(
        c("..mtimeOrd", "..mtimeVars", "..eventVars"),
        function(.n) length(get0(.n, envir = s, inherits = FALSE)) > 0L,
        logical(1)
      ))
  ) {
    return("a time-varying linCmt() parameter (an mtime() or time switch)")
  }
  # only the clearance/volume parameterization (trans = 1) has v1 as the central volume; the driver builds its kernel
  # with trans = 1
  if (!identical(as.integer(suppressWarnings(as.numeric(.txt[8L]))), 1L)) {
    return("only the clearance/volume linCmt() parameterization (trans = 1) is covered")
  }
  # initial amounts of the linCmt() compartments (cmt(0)): their eta derivatives are not in the request
  if (any(grepl("^rx_.+_ini_0__$", ls(envir = s, all.names = TRUE)))) {
    return("an initial amount of a linCmt() compartment is not covered")
  }
  .used <- which(!vapply(9:15, function(k) .rxFoceiCarryIsZero(.a[[k]]), logical(1)))
  if (length(.used) == 0L || length(eta) == 0L) {
    return("no eta on a linCmt() parameter")
  }
  # R = R(f) only: its eta dependence runs through the concentration (dR/df, d2R/df2 are written out; an explicit eta
  # term of R is not part of the sweep)
  .pc <- .rxFoceiCarryPredCall(s)
  if (is.null(.pc) || !isTRUE(.pc$bare)) {
    return("a transformed or composite linCmt() prediction")
  }
  .rvar <- tryCatch(get("rx_r_", envir = s), error = function(e) NULL)
  if (is.null(.rvar)) {
    return("no residual variance expression")
  }
  .F <- symengine::S("rx_lcF_")
  .rF <- symengine::subs(symengine::S(.rvar), .pc$call, .F)
  if (any(vapply(eta, function(.v) !.rxFoceiCarryIsZero(symengine::D(.rF, symengine::S(.v))), logical(1)))) {
    return("an eta in the residual variance besides the prediction")
  }
  list(a = .a, txt = .txt, used = .used, F = .F, rF = .rF)
}

#' The slot lines of the costate sweep
#' @inheritParams .foceiLinCmtSlotScope
#' @param sigTh the residual thetas' numbers
#' @return list(lines, cols, used, nEta, ncmt, oral), or the reason (character)
#' @noRd
.foceiLinCmtSlotLines <- function(ui, s, eta, sigTh = integer(0)) {
  .sc <- .foceiLinCmtSlotScope(ui, s, eta)
  if (is.character(.sc)) {
    return(.sc)
  }
  .a <- .sc$a
  .txt <- .sc$txt
  .used <- .sc$used
  .why <- .foceiLinCmtSlotMuRef(ui, .a, 8L + .used, eta)
  if (!is.null(.why)) {
    return(.why)
  }
  .rf <- symengine::D(.sc$rF, .sc$F)
  .rff <- symengine::D(.rf, .sc$F)
  .ncmt <- as.integer(.txt[4])
  .nm <- function(...) paste0(..., "_")
  .lines <- character(0)
  .cols <- list(slot = character(0), d = character(0), d2 = character(0), rfs = character(0))
  .pairs <- do.call(rbind, lapply(seq_along(eta), function(j) cbind(i = seq_len(j), j = j)))
  for (.k in .used) {
    .e <- .a[[8L + .k]]
    .nmS <- .nm("rx_lcSl", .k)
    .lines <- c(.lines, paste0(.nmS, "=", .txt[8L + .k]))
    .cols$slot <- c(.cols$slot, .nmS)
    .d <- lapply(eta, function(.v) symengine::D(.e, symengine::S(.v)))
    for (.i in seq_along(eta)) {
      .nmD <- .nm("rx_lcD", .k, "_", .i)
      .lines <- c(.lines, paste0(.nmD, "=", .foceiEcSe(.d[[.i]])))
      .cols$d <- c(.cols$d, .nmD)
    }
    for (.p in seq_len(nrow(.pairs))) {
      .nmDD <- .nm("rx_lcDD", .k, "_", .pairs[.p, 1L], "_", .pairs[.p, 2L])
      .lines <- c(
        .lines,
        paste0(.nmDD, "=", .foceiEcSe(symengine::D(.d[[.pairs[.p, 1L]]], symengine::S(eta[.pairs[.p, 2L]]))))
      )
      .cols$d2 <- c(.cols$d2, .nmDD)
    }
  }
  .conc <- .foceiEcCall(.txt, "-1", -1L)
  .sub <- function(.x) gsub("rx_lcF_", .conc, .foceiEcSe(.x), fixed = TRUE)
  .lines <- c(.lines, paste0("rx_lcRf_=", .sub(.rf)), paste0("rx_lcRff_=", .sub(.rff)))
  for (.k in seq_along(sigTh)) {
    .nmR <- .nm("rx_lcRfs", .k)
    .lines <- c(.lines, paste0(.nmR, "=", .sub(symengine::D(.rf, symengine::S(paste0("THETA_", sigTh[.k], "_"))))))
    .cols$rfs <- c(.cols$rfs, .nmR)
  }
  .cols$rf <- "rx_lcRf_"
  .cols$rff <- "rx_lcRff_"
  c(
    list(lines = .lines, cols = .cols),
    list(used = .used, nEta = length(eta), ncmt = .ncmt, oral = as.integer(.txt[5]))
  )
}

#' Is every theta the `linCmt()` slots read mu-referenced to an eta they move with?
#'
#' The costate sweep's cs are the etas, so for each theta in a slot `d slot/d theta = d slot/d eta` must hold.
#' @param ui rxode2 ui
#' @param a the structural call's symengine arguments
#' @param ix their indices of the used slots
#' @param eta eta symbol names (`ETA_<i>_`)
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtSlotMuRef <- function(ui, a, ix, eta) {
  .th <- unique(unlist(lapply(ix, function(.k) {
    .v <- all.vars(str2lang(paste(a[[.k]])))
    .v[grepl("^THETA_[0-9]+_$", .v)]
  })))
  if (length(.th) == 0L) {
    return(NULL)
  }
  .mr <- tryCatch(ui$muRefDataFrame, error = function(e) NULL)
  .df <- ui$iniDf
  for (.t in .th) {
    .nt <- as.integer(gsub("\\D", "", .t))
    .tn <- .df$name[which(.df$ntheta == .nt)]
    .en <- if (is.null(.mr)) character(0) else .mr$eta[.mr$theta %in% .tn]
    .ne <- .df$neta1[which(.df$name %in% .en & .df$neta1 == .df$neta2)]
    .ev <- paste0("ETA_", .ne, "_", recycle0 = TRUE)
    .ev <- .ev[.ev %in% eta]
    if (length(.ev) != 1L) {
      return(paste0("theta ", .tn, " of a linCmt() parameter is not mu-referenced"))
    }
    for (.k in ix) {
      .e <- a[[.k]]
      .dd <- symengine::expand(symengine::D(.e, symengine::S(.t)) - symengine::D(.e, symengine::S(.ev)))
      if (!.rxFoceiCarryIsZero(.dd)) {
        return(paste0("theta ", .tn, " does not move a linCmt() parameter like its eta"))
      }
    }
  }
  NULL
}

#' The outer model lines of a model served by the costate sweep, without the `linCmt()` derivative reads
#'
#' `df/deta`, `dR/deta` and `d2R/dsigma deta` come from the sweep's own forward run over the tape, so their columns
#' are written as 0 (the column layout stays) and the solve evaluates `linCmt()` for its value only.
#' @param lines model lines `name=expression`
#' @return the lines, with the first-order columns set to 0
#' @noRd
.foceiLinCmtZeroFirst <- function(lines) {
  sub("^(rx_(f1|rvar1|rsig1)_[A-Za-z0-9_]+)=.*$", "\\1=0", lines)
}
