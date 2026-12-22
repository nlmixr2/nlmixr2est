#' The `linCmt()` slot derivatives the costate driver needs, as lines of the forward outer model
#'
#' rxode2's driver of rxode2lincmt's costate sweep (`rxode2LinCmtAdjGrad()`) takes, per subject, the kernel
#' slot values, their first and second derivatives along the eta directions (`dslot`, `d2slot`) and the
#' first-order lane value `g = dA_c/dslot` of every observation (A-level: the central amount, so
#' `C = A / v1` stays with the caller).  The forward outer model only holds these inside symbolic `linCmtB()`
#' reads, so they are written out as extra lhs columns.  Only a model whose swept thetas are all
#' mu-referenced (`cs = etas`) is served: the slot's theta derivative then is its eta derivative.
#'
#' Slot k is the kernel's order (p1, v1, p2, p3, p4, p5, ka); a slot that is the constant 0 is left out.
#' Columns: `rx_lcSl<k>_` (value), `rx_lcD<k>_<i>_` (d/deta_i), `rx_lcDD<k>_<i>_<j>_` (i <= j) and
#' `rx_lcG<k>_` (g).  g comes from the direction carry with one unit lane per slot (`which1 = -30`, read
#' back with `-33`) and is turned from the concentration to the amount by `A = v1 C`.
#' @param ui rxode2 ui
#' @param s pruned symengine env of the build
#' @param eta eta symbol names (`ETA_<i>_`) of the directions
#' @return a reason (character) when the model is out of scope, else list(lines, cols) with `cols` the column
#'   names (`slot`, `d`, `d2`, `g`: for the used slots k in `used`; `d` is slot-major then eta, `d2` slot-major
#'   then the pair (i <= j) in column order), `used`, `nEta`
#' @noRd
.foceiLinCmtSlotLines <- function(ui, s, eta) {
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
  .tvSyms <- c(setdiff(ui$allCovs, .const), "t", "time", .rxFoceiCarryTimeSyms, "newind", "NEWIND")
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
  if (length(.used) > .foceiEcDirMax()) {
    return("more slots than the linCmt() carry takes lanes")
  }
  .why <- .foceiLinCmtSlotMuRef(ui, .a, 8L + .used, eta)
  if (!is.null(.why)) {
    return(.why)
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
  .rf <- symengine::D(.rF, .F)
  .rff <- symengine::D(.rf, .F)
  .E <- .foceiEcStride(length(.used))
  .ncmt <- as.integer(.txt[4])
  .nm <- function(...) paste0(..., "_")
  .lines <- character(0)
  .cols <- list(slot = character(0), d = character(0), d2 = character(0), g = character(0))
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
  # g: a unit lane per used slot through the direction carry (concentration level), then A = v1 C
  .lines <- c(
    .lines,
    if (.foceiEcStrideCapable()) paste0("rx_ecStr_~", .foceiEcCall(.txt, "-39", .E)),
    # the model reads only -33 and the unit lanes, never a second-order carry value: first-order carry
    if (.foceiEcStrideCapable()) paste0("rx_ecOrd_~", .foceiEcCall(.txt, "-29", 1L)),
    vapply(
      seq_along(.used),
      function(.l) {
        .k <- .used[.l]
        .kcol <- if (.k == 7L) 2L * .ncmt else .k - 1L
        sprintf("rx_ecG%d_%d_~%s", .k, .l, .foceiEcCall(.txt, "-30", .kcol * .E + (.l - 1L), "1"))
      },
      character(1)
    ),
    paste0("rx_ecAdv_=", .foceiEcCall(.txt, "-32", 0L)),
    paste0("rx_lcConc_~", .foceiEcCall(.txt, "-1", -1L))
  )
  .sub <- function(.e) .foceiEcSe(symengine::subs(.e, .F, symengine::S("rx_lcConc_")))
  .lines <- c(.lines, paste0("rx_lcRf_=", .sub(.rf)), paste0("rx_lcRff_=", .sub(.rff)))
  for (.l in seq_along(.used)) {
    .k <- .used[.l]
    .nmG <- .nm("rx_lcG", .k)
    .gc <- .foceiEcCall(.txt, "-33", .l - 1L)
    .lines <- c(.lines, paste0(.nmG, "=(", .txt[10L], ")*", .gc, if (.k == 2L) "+rx_lcConc_"))
    .cols$g <- c(.cols$g, .nmG)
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
