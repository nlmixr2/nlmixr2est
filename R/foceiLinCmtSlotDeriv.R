#' The `linCmt()` slot derivatives the costate driver needs, as lines of the forward outer model
#'
#' rxode2lincmt's costate sweep (`linCmtAdjObs`) works in the space of the kernel's slots; what turns its result into
#' the etas' derivatives are the slots' values and their first and second eta derivatives, and `R`'s derivatives in
#' the prediction.  They are extra lhs columns of the forward outer model, whose own first-order columns are 0
#' ([.foceiLinCmtZeroFirst()]).  Only a model whose swept thetas are all mu-referenced (`cs = etas`) is served: the
#' slot's theta derivative then is its eta derivative.
#'
#' Slot k is the kernel's order (p1, v1, p2, p3, p4, p5, ka); a slot that is the constant 0 is left out.
#' An `f()`, `alag()`, `rate()` or `dur()` is a slot like these, with k = 8 + 4 * compartment (depot first) + 0, 1, 2
#' or 3 ([.foceiLinCmtDoseSlots()]).
#' Columns: `rx_lcSl<k>_` (value), `rx_lcD<k>_<i>_` (d/deta_i), `rx_lcDD<k>_<i>_<j>_` (i <= j), `rx_lcRf_`, `rx_lcRff_`
#' (dR/df, d2R/df2) and `rx_lcRfs<n>_` (d2R/df dsigma_n); with etas in `R` besides the prediction also their columns
#' ([.foceiLinCmtREtaLines()]).
#' @param ui rxode2 ui
#' @param s pruned symengine env of the build
#' @param eta eta symbol names (`ETA_<i>_`) of the directions
#' @param sigTh theta numbers of the residual parameters
#' @param rOnly named character `THETA_n_ -> ETA_k_`: residual slots that hold `dR/dtheta - dR/deta`
#'   ([.foceiMuRefROnly()])
#' @return a reason (character) when the model is out of scope, else list(lines, cols) with `cols` the column
#'   names (`slot`, `d`, `d2`: for the used slots k in `used`; `rf`, `rff`, `rfs`; `d` is slot-major then eta,
#'   `d2` slot-major then the pair (i <= j) in column order; `re`, `rfe`, `ree`, `res`), `used`, `nEta`, `rEta` (the
#'   positions in `eta` of the etas in `R`)
#' @noRd
.foceiLinCmtSlotLines <- function(ui, s, eta, sigTh = integer(0), rOnly = character(0)) {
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
  .dose <- .foceiLinCmtDoseSlots(s, eta, as.integer(.txt[4]), as.integer(.txt[5]), c(.tvSyms, .tvFns))
  if (is.character(.dose)) {
    return(.dose)
  }
  # a time switch (`if (t >= g)`, mtime()) moves the slots at an event time
  if (
    any(grepl("^mtime\\(", get0("..mtime", envir = s, inherits = FALSE))) ||
      any(vapply(
        c("..mtimeOrd", "..mtimeVars", "..eventVars"),
        # (..eventVars also lists the dose parameters, which are served)
        function(.n) length(setdiff(get0(.n, envir = s, inherits = FALSE), .foceiAnalyticDoseVars(s))) > 0L,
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
  # the slots' expressions, then the dose parameters'
  .sl <- c(lapply(.used, function(k) .a[[8L + k]]), .dose$expr)
  .slTxt <- c(.txt[8L + .used], vapply(.dose$expr, .foceiEcSe, character(1)))
  .used <- c(.used, .dose$used)
  .why <- .foceiLinCmtSlotMuRef(ui, .sl, seq_along(.sl), eta)
  if (!is.null(.why)) {
    return(.why)
  }
  # R = R(f, eta): the sweep follows f, the derivatives of R at a fixed f are written out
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
  if (.foceiLinCmtReadsAmount(str2lang(.foceiEcSe(.rF)), c(.tvSyms, .tvFns))) {
    return("a residual variance that reads a linCmt() amount besides the prediction")
  }
  .rf <- symengine::D(.rF, .F)
  .rff <- symengine::D(.rf, .F)
  .ncmt <- as.integer(.txt[4])
  .nm <- function(...) paste0(..., "_")
  .lines <- character(0)
  .cols <- list(slot = character(0), d = character(0), d2 = character(0), rfs = character(0))
  .pairs <- do.call(rbind, lapply(seq_along(eta), function(j) cbind(i = seq_len(j), j = j)))
  for (.n in seq_along(.used)) {
    .k <- .used[.n]
    .e <- .sl[[.n]]
    .nmS <- .nm("rx_lcSl", .k)
    .lines <- c(.lines, paste0(.nmS, "=", .slTxt[.n]))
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
  .rs <- lapply(paste0("THETA_", sigTh, "_", recycle0 = TRUE), function(.v) {
    .d <- symengine::D(.rF, symengine::S(.v))
    if (.v %in% names(rOnly)) .d - symengine::D(.rF, symengine::S(rOnly[[.v]])) else .d
  })
  for (.k in seq_along(sigTh)) {
    .nmR <- .nm("rx_lcRfs", .k)
    .lines <- c(.lines, paste0(.nmR, "=", .sub(symengine::D(.rs[[.k]], .F))))
    .cols$rfs <- c(.cols$rfs, .nmR)
  }
  .cols$rf <- "rx_lcRf_"
  .cols$rff <- "rx_lcRff_"
  .re <- .foceiLinCmtREtaLines(.rF, .F, .rs, eta, .sub)
  c(
    list(lines = c(.lines, .re$lines), cols = c(.cols, .re$cols)),
    list(used = .used, nEta = length(eta), ncmt = .ncmt, oral = as.integer(.txt[5]), rEta = .re$rEta)
  )
}

#' The derivatives of a `linCmt()` model's residual variance in the etas it reads besides the prediction
#'
#' All at a fixed prediction: `rx_lcRe<i>_` (dR/deta_i), `rx_lcRfe<i>_` (d2R/df deta_i), `rx_lcRee<i>_<j>_`
#' (d2R/deta_i deta_j, i <= j) and `rx_lcRes<n>_<i>_` (d2R/dsigma_n deta_i), with i and j positions in `eta`.
#' @param r `R` with the prediction replaced by the symbol `f`
#' @param f symengine symbol of the prediction
#' @param rs list of the residual slots' `dR/dsigma`
#' @param eta eta symbol names (`ETA_<i>_`)
#' @param toRx function turning an expression in `f` into model text
#' @return list(lines, cols, rEta); no lines and an empty `rEta` when `R` reads no eta of its own
#' @noRd
.foceiLinCmtREtaLines <- function(r, f, rs, eta, toRx) {
  .d1 <- lapply(eta, function(.v) symengine::D(r, symengine::S(.v)))
  .on <- which(!vapply(.d1, .rxFoceiCarryIsZero, logical(1)))
  .put <- function(name, e) stats::setNames(paste0(name, "=", toRx(e)), name)
  .chr <- function(x) as.character(unlist(x))
  .l <- list(
    re = lapply(.on, function(.i) .put(paste0("rx_lcRe", .i, "_"), .d1[[.i]])),
    rfe = lapply(.on, function(.i) .put(paste0("rx_lcRfe", .i, "_"), symengine::D(.d1[[.i]], f))),
    ree = lapply(.on, function(.j) {
      lapply(.on[.on <= .j], function(.i) {
        .put(paste0("rx_lcRee", .i, "_", .j, "_"), symengine::D(.d1[[.i]], symengine::S(eta[.j])))
      })
    }),
    res = lapply(seq_along(rs), function(.n) {
      lapply(.on, function(.i) {
        .put(paste0("rx_lcRes", .n, "_", .i, "_"), symengine::D(rs[[.n]], symengine::S(eta[.i])))
      })
    })
  )
  list(
    lines = .chr(.l),
    cols = lapply(.l, function(.x) sub("=.*$", "", .chr(.x))),
    rEta = .on
  )
}

#' The dose parameters of a `linCmt()` model as slots of the costate sweep
#'
#' All of them when one moves with an eta or a theta (the sweep then follows the dosing records one by one and needs
#' their values), none when all are fixed: the solve's amounts then hold them.
#' @param s pruned symengine env of the build
#' @param eta eta symbol names (`ETA_<i>_`)
#' @param ncmt,oral the `linCmt()` call's compartments and depot (0/1)
#' @param tv symbols and functions that change with time
#' @return a reason (character) or list(used, expr): the slot numbers and expressions
#' @noRd
.foceiLinCmtDoseSlots <- function(s, eta, ncmt, oral, tv) {
  .v <- .foceiAnalyticDoseVars(s)
  .e <- lapply(.v, function(.n) symengine::S(get(.n, envir = s)))
  .vars <- .foceiLinCmtDoseReads(s)
  # the amounts move with the etas, fixed or estimated: a dose parameter that reads one has a derivative of its own
  .amt <- vapply(.e, function(.x) .foceiLinCmtReadsAmount(str2lang(.foceiEcSe(.x)), tv), logical(1))
  if (any(.amt)) {
    .n <- sub("^rx_(.+?)_(.+)_$", "\\1(\\2)", .v[.amt][1L], perl = TRUE)
    return(paste0(sub("^lag", "alag", .n), " reads a linCmt() amount"))
  }
  if (!any(grepl("^(THETA|ETA)($|_|\\[)", unlist(.vars)))) {
    return(list(used = integer(0), expr = list()))
  }
  if (any(unlist(.vars) %in% tv)) {
    return("a time-varying f(), alag(), rate() or dur()")
  }
  .m <- do.call(rbind, regmatches(.v, regexec("^rx_(f|lag|alag|rate|dur)_(.+)_$", .v)))
  .cmt <- match(.m[, 3L], c(if (oral == 1L) "depot", "central", "peripheral1", "peripheral2")[seq_len(ncmt + oral)])
  if (anyNA(.cmt)) {
    return("a modeled dose into a compartment that is not linCmt()'s")
  }
  .kind <- c(f = 0L, lag = 1L, alag = 1L, rate = 2L, dur = 3L)[.m[, 2L]]
  list(used = unname(8L + 4L * (.cmt - 1L) + .kind), expr = .e)
}

#' The names each dose parameter of a `linCmt()` model reads
#' @param s pruned symengine env of the build
#' @return named list (`rx_f_central_`, ...) of character vectors
#' @noRd
.foceiLinCmtDoseReads <- function(s) {
  .v <- .foceiAnalyticDoseVars(s)
  stats::setNames(lapply(.v, function(.n) all.names(str2lang(.foceiEcSe(symengine::S(get(.n, envir = s)))))), .v)
}

#' Does an expression read an amount of the `linCmt()` compartments?
#' @param e language object
#' @param fns functions whose argument is the name of a compartment, not its amount (`podo0(central)`, `tad(depot)`)
#' @return logical
#' @noRd
.foceiLinCmtReadsAmount <- function(e, fns) {
  if (is.symbol(e)) {
    return(as.character(e) %in% c("depot", "central", "peripheral1", "peripheral2"))
  }
  if (!is.call(e)) {
    return(FALSE)
  }
  .fn <- paste(deparse(e[[1L]]), collapse = "")
  startsWith(.fn, "linCmt") ||
    (!(.fn %in% fns) && any(vapply(as.list(e)[-1L], .foceiLinCmtReadsAmount, logical(1), fns = fns)))
}

#' Why steady-state doses keep a `linCmt()` model with dose parameters from the costate sweep
#'
#' The sweep refuses a steady-state record with a lag, or next to an estimated dose parameter, subject by subject.
#' Declined from the data instead, so that FOCE, whose eta = 0 solve would fail first, says why too.
#' @param ui rxode2 ui
#' @param facts `.foceiAdjointFacts()`
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtSsDoseWhy <- function(ui, facts) {
  if (!isTRUE(facts$anySs) || !.foceiLinCmtDoseModeled(ui, c("f", "alag", "lag", "rate", "dur"))) {
    return(NULL)
  }
  .v <- .foceiLinCmtDoseReads(ui$loadPruneSens)
  if (any(grepl("^rx_a?lag_", names(.v))) || any(grepl("^(THETA|ETA)($|_|\\[)", unlist(.v)))) {
    return("steady-state doses with alag() or an estimated f(), rate() or dur() of a linCmt() model are not covered")
  }
  NULL
}

#' Does the inner problem differentiate every dose parameter of a `linCmt()` model?
#'
#' Not yet: see [.foceiLinCmtInnerDoseWhy()], which goes away with it.
#' @return logical
#' @noRd
.foceiLinCmtInnerDoses <- function() FALSE

#' Why the inner problem cannot find the etas of a `linCmt()` model with an eta in a dose parameter
#'
#' The forward `linCmt()` sensitivities of the inner problem read 0 for `rate()` and `dur()`, and are wrong for the
#' `f()` of an infusion with a given or modeled rate (its length moves, not its height).  The etas then are not the
#' mode, which the adjoint gradient assumes, so such a fit is declined although the sweep itself is exact.
#' @param ui rxode2 ui
#' @param facts `.foceiAdjointFacts()`
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtInnerDoseWhy <- function(ui, facts) {
  if (.foceiLinCmtInnerDoses() || !.foceiLinCmtDoseModeled(ui, c("f", "rate", "dur"))) {
    return(NULL)
  }
  .v <- .foceiLinCmtDoseReads(ui$loadPruneSens)
  .v <- names(.v)[vapply(.v, function(.n) any(grepl("^ETA($|_)", .n)), logical(1))]
  # the dose kinds each parameter is wrong for
  .bad <- list(f = c("infFixed", "infModelRate"), rate = "infModelRate", dur = "infModelDur")
  for (.n in names(.bad)) {
    .re <- paste0("^rx_", .n, "_(.+)_$")
    for (.cmt in sub(.re, "\\1", grep(.re, .v, value = TRUE))) {
      .k <- facts$doseCmt[intersect(c(.cmt, ".unknown"), names(facts$doseCmt))]
      if (is.null(facts$doseCmt) || any(unlist(lapply(.k, `[`, .bad[[.n]])))) {
        return(paste0("the inner problem has no correct linCmt() sensitivity to the eta in ", .n, "(", .cmt, ")"))
      }
    }
  }
  NULL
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
