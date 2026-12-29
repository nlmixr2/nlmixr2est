#' The `linCmt()` slot derivatives the costate driver needs, as lines of the forward outer model
#'
#' rxode2lincmt's costate sweep (`linCmtAdjObs`) works in the space of the kernel's slots; what turns its result into
#' the etas' derivatives are the slots' values and their first and second eta derivatives, and `R`'s derivatives in
#' the prediction.  They are extra lhs columns of the forward outer model, whose own first-order columns are 0
#' ([.foceiLinCmtZeroFirst()]).  Only a model whose swept thetas are all mu-referenced (`cs = etas`) is served: the
#' slot's theta derivative then is its eta derivative.
#'
#' Slot k is the kernel's order (cl, v, q, vp, q2, vp2, ka); a slot that is the constant 0 is left out.  Any other
#' parameterization is written as these ([.foceiLinCmtClV()]).
#' An `f()`, `alag()`, `rate()` or `dur()` is a slot like these, with k = 8 + 4 * compartment (depot first) + 0, 1, 2
#' or 3 ([.foceiLinCmtDoseSlots()]).
#' Columns: `rx_lcSl<k>_` (value), `rx_lcD<k>_<i>_` (d/deta_i), `rx_lcDD<k>_<i>_<j>_` (i <= j), `rx_lcRf_`, `rx_lcRff_`
#' (dR/dC, d2R/dC2 in the concentration C) and `rx_lcRfs<n>_` (d2R/dC dsigma_n); for a prediction f = h(C) other than
#' `linCmt()` itself also `rx_lcC_` (C), `rx_lcH1_` and `rx_lcH2_` (dh/dC, d2h/dC2), and per estimated lambda n
#' `rx_lcLh<n>_`, `rx_lcLh1<n>_`, `rx_lcLr<n>_` and `rx_lcLrf<n>_` (d/dlambda of h, dh/dC, R and dR/dC).
#' @param ui rxode2 ui
#' @param s pruned symengine env of the build
#' @param eta eta symbol names (`ETA_<i>_`) of the directions
#' @param sigTh theta numbers of the residual parameters
#' @return a reason (character) when the model is out of scope, else list(lines, cols) with `cols` the column
#'   names (`slot`, `d`, `d2`: for the used slots k in `used`; `rf`, `rff`, `rfs`; `c`, `h1`, `h2`: none when the
#'   prediction is `linCmt()` itself; `lam`: four per estimated lambda; `d` is slot-major then eta,
#'   `d2` slot-major then the pair (i <= j) in column order), `used`, `nEta`
#' @noRd
.foceiLinCmtSlotLines <- function(ui, s, eta, sigTh = integer(0)) {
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
  # the driver builds its kernel with clearances and volumes (trans = 1)
  .trans <- as.integer(suppressWarnings(as.numeric(.txt[8L])))
  .raw <- lapply(9:15, function(k) .a[[k]])
  if (!.foceiLinCmtTransOk(as.integer(.txt[4]), .trans)) {
    return("an unknown linCmt() parameterization")
  }
  # (a rate constant or coefficient that is 0 leaves a volume of 0: the kernel in clearances has no such model)
  if (.trans != 1L && any(vapply(.raw[seq_len(2L * as.integer(.txt[4]))], .rxFoceiCarryIsZero, logical(1)))) {
    return("a linCmt() parameter that is always 0")
  }
  # initial amounts of the linCmt() compartments (cmt(0)): their eta derivatives are not in the request
  if (any(grepl("^rx_.+_ini_0__$", ls(envir = s, all.names = TRUE)))) {
    return("an initial amount of a linCmt() compartment is not covered")
  }
  .used <- which(!vapply(.raw, .rxFoceiCarryIsZero, logical(1)))
  if (length(.used) == 0L || length(eta) == 0L) {
    return("no eta on a linCmt() parameter")
  }
  # the slots' expressions, then the dose parameters'
  # (asked of the model's own parameters: the clearances and volumes are functions of these)
  .why <- .foceiLinCmtSlotMuRef(ui, c(.raw[.used], .dose$expr), eta)
  if (!is.null(.why)) {
    return(.why)
  }
  # R = R(C) only: its eta dependence runs through the concentration (dR/dC, d2R/dC2 are written out; an explicit eta
  # term of R is not part of the sweep)
  .pc <- .rxFoceiCarryPredCall(s)
  .F <- symengine::S("rx_lcF_")
  .lam <- .foceiAnalyticLamThetas(ui)
  .h <- .foceiLinCmtPredOf(ui, .pc, s, .F, eta, c(.tvSyms, .tvFns), .lam)
  if (is.character(.h)) {
    return(.h)
  }
  .rvar <- tryCatch(get("rx_r_", envir = s), error = function(e) NULL)
  if (is.null(.rvar)) {
    return("no residual variance expression")
  }
  .rF <- symengine::subs(symengine::S(.rvar), .pc$call, .F)
  if (any(vapply(eta, function(.v) !.rxFoceiCarryIsZero(symengine::D(.rF, symengine::S(.v))), logical(1)))) {
    return("an eta in the residual variance besides the prediction")
  }
  .rf <- symengine::D(.rF, .F)
  .rff <- symengine::D(.rf, .F)
  .ncmt <- as.integer(.txt[4])
  .cols <- list(slot = character(0), d = character(0), d2 = character(0))
  .pairs <- do.call(rbind, lapply(seq_along(eta), function(j) cbind(i = seq_len(j), j = j)))
  .par <- .foceiLinCmtParJets(.raw, .used, as.integer(.txt[4]), .trans, eta, .pairs)
  .lines <- .par$lines
  .jets <- c(.par$jets, lapply(.dose$expr, .foceiLinCmtJet, eta = eta, pairs = .pairs))
  .used <- c(.used, .dose$used)
  for (.n in seq_along(.used)) {
    .k <- .used[.n]
    .new <- list(
      slot = paste0("rx_lcSl", .k, "_"),
      d = paste0("rx_lcD", .k, "_", seq_along(eta), "_"),
      d2 = paste0("rx_lcDD", .k, "_", .pairs[, 1L], "_", .pairs[, 2L], "_")
    )
    .cols <- Map(c, .cols, .new)
    .lines <- c(.lines, paste0(unlist(.new), "=", vapply(unlist(.jets[[.n]]), .foceiEcSe, character(1))))
  }
  .conc <- .foceiEcCall(.txt, "-1", -1L)
  .sub <- function(.x) gsub("rx_lcF_", .conc, .foceiEcSe(.x), fixed = TRUE)
  .rfs <- vapply(sigTh, function(.t) .sub(symengine::D(.rf, symengine::S(paste0("THETA_", .t, "_")))), character(1))
  .cols$rfs <- paste0("rx_lcRfs", seq_along(sigTh), "_", recycle0 = TRUE)
  .lines <- c(
    .lines,
    paste0("rx_lcRf_=", .sub(.rf)),
    paste0("rx_lcRff_=", .sub(.rff)),
    paste0(.cols$rfs, "=", .rfs, recycle0 = TRUE)
  )
  .cols$c <- .cols$h1 <- .cols$h2 <- character(0)
  if (!isTRUE(.pc$bare)) {
    .h1 <- symengine::D(.h, .F)
    .lines <- c(
      .lines,
      paste0("rx_lcC_=", .conc),
      paste0("rx_lcH1_=", .sub(.h1)),
      paste0("rx_lcH2_=", .sub(symengine::D(.h1, .F)))
    )
    .cols[c("c", "h1", "h2")] <- c("rx_lcC_", "rx_lcH1_", "rx_lcH2_")
  }
  # d/dlambda of h, dh/dC, R and dR/dC
  .cols$lam <- character(0)
  for (.t in if (isTRUE(.pc$bare)) integer(0) else .lam) {
    .l <- symengine::S(paste0("THETA_", .t, "_"))
    .e <- vapply(list(.h, .h1, .rF, .rf), function(.x) .sub(symengine::D(.x, .l)), character(1))
    .n <- paste0("rx_lcL", c("h", "h1", "r", "rf"), .t, "_")
    .lines <- c(.lines, paste0(.n, "=", .e))
    .cols$lam <- c(.cols$lam, .n)
  }
  .cols$rf <- "rx_lcRf_"
  .cols$rff <- "rx_lcRff_"
  c(
    list(lines = .lines, cols = .cols),
    list(used = .used, nEta = length(eta), ncmt = .ncmt, oral = as.integer(.txt[5]))
  )
}

#' Value, first and second eta derivatives of an expression
#' @param e symengine expression
#' @param eta eta symbol names (`ETA_<i>_`)
#' @param pairs matrix of the pairs (i <= j) of the second derivatives
#' @return list(v, d, d2) of symengine expressions, `d` over the etas and `d2` over the pairs
#' @noRd
.foceiLinCmtJet <- function(e, eta, pairs) {
  .d <- lapply(eta, function(.v) symengine::D(e, symengine::S(.v)))
  .d2 <- lapply(seq_len(nrow(pairs)), function(.p) symengine::D(.d[[pairs[.p, 1L]]], symengine::S(eta[pairs[.p, 2L]])))
  list(v = e, d = .d, d2 = .d2)
}

#' [.foceiLinCmtJet()] of an expression in named intermediates
#' @param e symengine expression
#' @param nodes named list of the intermediates' jets, whose entries are symbols or constants
#' @param pairs matrix of the pairs (i <= j) of the second derivatives
#' @return list(v, d, d2)
#' @noRd
.foceiLinCmtJetChain <- function(e, nodes, pairs) {
  .sum <- function(x) Reduce(`+`, x, symengine::S("0"))
  .nodes <- nodes[intersect(all.vars(str2lang(paste(e))), names(nodes))]
  .g <- lapply(names(.nodes), function(.u) symengine::D(e, symengine::S(.u)))
  .gg <- lapply(.g, function(.x) lapply(names(.nodes), function(.u) symengine::D(.x, symengine::S(.u))))
  .ix <- seq_along(.nodes)
  .d <- lapply(seq_len(max(pairs)), function(.i) .sum(lapply(.ix, function(.u) .g[[.u]] * .nodes[[.u]]$d[[.i]])))
  .d2 <- lapply(seq_len(nrow(pairs)), function(.p) {
    .i <- pairs[.p, 1L]
    .j <- pairs[.p, 2L]
    .sum(lapply(.ix, function(.u) {
      .g[[.u]] *
        .nodes[[.u]]$d2[[.p]] +
        .nodes[[.u]]$d[[.i]] * .sum(lapply(.ix, function(.w) .gg[[.u]][[.w]] * .nodes[[.w]]$d[[.j]]))
    }))
  })
  list(v = e, d = .d, d2 = .d2)
}

#' The jets of the clearances, volumes and `ka` of a `linCmt()` call
#'
#' In another parameterization the derivatives go through named intermediates (suppressed `rx_lcN<n>_` lines): written
#' out, the second derivatives of the three-compartment `alpha`/`beta`/`gamma` form are megabytes of text.
#' @param raw list of the call's symengine arguments p1, v1, p2, p3, p4, p5, ka
#' @param used the kernel slots in use
#' @param ncmt,trans the call's compartments and parameterization
#' @param eta eta symbol names (`ETA_<i>_`)
#' @param pairs matrix of the pairs (i <= j) of the second derivatives
#' @return list(lines, jets): the intermediates' model lines and one jet per used slot
#' @noRd
.foceiLinCmtParJets <- function(raw, used, ncmt, trans, eta, pairs) {
  if (identical(trans, 1L)) {
    return(list(lines = character(0), jets = lapply(raw[used], .foceiLinCmtJet, eta = eta, pairs = pairs)))
  }
  .st <- new.env(parent = emptyenv())
  .st$lines <- character(0)
  .st$nodes <- list()
  # an intermediate's lines; its jet then holds the names, a constant stays itself
  .name <- function(jet) {
    .n <- length(.st$nodes) + 1L
    .put <- function(e, nm) {
      if (length(all.vars(str2lang(paste(e)))) == 0L) {
        return(e)
      }
      .st$lines <- c(.st$lines, paste0(nm, "~", .foceiEcSe(e)))
      symengine::S(nm)
    }
    .v <- paste0("rx_lcN", .n, "_")
    .st$lines <- c(.st$lines, paste0(.v, "~", .foceiEcSe(jet$v)))
    .st$nodes[[.v]] <- list(
      d = Map(.put, jet$d, paste0("rx_lcN", .n, "d", seq_along(jet$d), "_")),
      d2 = Map(.put, jet$d2, paste0("rx_lcN", .n, "dd", pairs[, 1L], "_", pairs[, 2L], "_"))
    )
    symengine::S(.v)
  }
  .p <- raw
  .own <- seq_len(2L * ncmt)
  .p[.own] <- lapply(raw[.own], function(.e) .name(.foceiLinCmtJet(.e, eta, pairs)))
  .chain <- function(.e) .foceiLinCmtJetChain(.e, .st$nodes, pairs)
  # (an intermediate that is one already keeps its name)
  .let <- function(.e) if (paste(.e) %in% names(.st$nodes)) .e else .name(.chain(.e))
  .clv <- .foceiLinCmtClV(.p, ncmt, trans, .let)
  list(
    jets = lapply(used, function(.k) if (.k %in% .own) .chain(.clv[[.k]]) else .foceiLinCmtJet(raw[[.k]], eta, pairs)),
    lines = .st$lines
  )
}

#' Is it a parameterization [.foceiLinCmtClV()] knows?
#' @param ncmt number of compartments
#' @param trans the call's parameterization
#' @return logical
#' @noRd
.foceiLinCmtTransOk <- function(ncmt, trans) {
  trans %in% c(1L, 2L, 10L, 11L) || (ncmt == 2L && trans %in% 3:5)
}

#' The prediction of a `linCmt()` model as a function of the concentration
#'
#' A transformed endpoint (`lnorm()`, `boxCox()`, ...) or an expression in `linCmt()`.  The sweep differentiates the
#' concentration only, so nothing else in the prediction may move with a parameter.
#' @param ui rxode2 ui
#' @param pc `.rxFoceiCarryPredCall()`
#' @param s pruned symengine env of the build
#' @param conc symengine symbol of the concentration
#' @param eta eta symbol names (`ETA_<i>_`)
#' @param tv symbols and functions that change with time
#' @param lam theta numbers of the estimated boxCox/yeoJohnson lambdas, which may move the prediction
#' @return the symengine expression, or a reason (character)
#' @noRd
.foceiLinCmtPredOf <- function(ui, pc, s, conc, eta, tv, lam = integer(0)) {
  if (is.null(pc)) {
    return("a prediction with more than one linCmt() call")
  }
  if (isTRUE(pc$bare)) {
    return(conc)
  }
  .h <- symengine::subs(symengine::S(get("rx_pred_", envir = s)), pc$call, conc)
  .e <- str2lang(.foceiEcSe(.h))
  if (.foceiLinCmtReadsAmount(.e, tv)) {
    return("a prediction that reads a linCmt() amount besides the concentration")
  }
  .v <- all.vars(str2lang(paste(.h)))
  if (any(.v %in% eta)) {
    return("an eta in the prediction besides linCmt()")
  }
  .df <- ui$iniDf
  .est <- setdiff(.df$ntheta[!is.na(.df$ntheta) & !.df$fix], lam)
  if (any(.v %in% paste0("THETA_", .est, "_"))) {
    return("an estimated theta in the prediction besides linCmt()")
  }
  .h
}

#' The clearances and volumes of a `linCmt()` call in another parameterization
#'
#' The algebra of rxode2lincmt's `macros2micros()`, then `cl = k v`, `q = k12 v`, `vp = q / k21` (and the same for the
#' second peripheral compartment).
#' @param p list of the call's symengine arguments p1, v1, p2, p3, p4, p5, ka
#' @param ncmt number of compartments
#' @param trans the call's parameterization
#' @param let function an intermediate expression is passed through (a name for it keeps its derivatives short)
#' @return `p` for clearances and volumes, else the list with `trans = 1` meaning
#' @noRd
.foceiLinCmtClV <- function(p, ncmt, trans, let = identity) {
  if (identical(trans, 1L)) {
    return(p)
  }
  .m <- lapply(switch(ncmt, .foceiLinCmtMicro1, .foceiLinCmtMicro2, .foceiLinCmtMicro3)(p, trans, let), let)
  p[[1L]] <- .m$k * .m$v
  p[[2L]] <- .m$v
  if (ncmt >= 2L) {
    p[[3L]] <- .m$k12 * .m$v
    p[[4L]] <- p[[3L]] / .m$k21
  }
  if (ncmt == 3L) {
    p[[5L]] <- .m$k13 * .m$v
    p[[6L]] <- p[[5L]] / .m$k31
  }
  p
}

#' Micro constants of a one-, two- or three-compartment `linCmt()` call
#' @inheritParams .foceiLinCmtClV
#' @return named list of symengine expressions (`k`, `v`, `k12`, `k21`, `k13`, `k31`)
#' @noRd
.foceiLinCmtMicro1 <- function(p, trans, let) {
  list(k = p[[1L]], v = if (trans == 10L) 1 / p[[2L]] else p[[2L]])
}

#' @inherit .foceiLinCmtMicro1
#' @noRd
.foceiLinCmtMicro2 <- function(p, trans, let) {
  .p1 <- p[[1L]]
  .v <- p[[2L]]
  .p2 <- p[[3L]]
  .p3 <- p[[4L]]
  if (trans == 2L) {
    return(list(k = .p1, v = .v, k12 = .p2, k21 = .p3))
  }
  if (trans == 3L) {
    # cl, v, q, vss
    return(list(k = .p1 / .v, v = .v, k12 = .p2 / .v, k21 = .p2 / (.p3 - .v)))
  }
  # alpha and beta with k21 (4), A/B (5) or the coefficients A, B (10; 11 has 1/A)
  if (trans == 4L) {
    .k21 <- .p3
  } else if (trans == 5L) {
    .k21 <- (.p3 * .p2 + .p1) / (.p3 + 1)
  } else {
    .A <- if (trans == 10L) .v else 1 / .v
    .v <- let(1 / (.A + .p3))
    .k21 <- (.A * .p2 + .p3 * .p1) * .v
  }
  .k21 <- let(.k21)
  .k <- let(.p1 * .p2 / .k21)
  list(k = .k, v = .v, k12 = .p1 + .p2 - .k21 - .k, k21 = .k21)
}

#' @inherit .foceiLinCmtMicro1
#' @noRd
.foceiLinCmtMicro3 <- function(p, trans, let) {
  if (trans == 2L) {
    return(list(k = p[[1L]], v = p[[2L]], k12 = p[[3L]], k21 = p[[4L]], k13 = p[[5L]], k31 = p[[6L]]))
  }
  .al <- p[[1L]]
  .be <- p[[3L]]
  .ga <- p[[5L]]
  .A <- if (trans == 10L) p[[2L]] else let(1 / p[[2L]])
  .B <- p[[4L]]
  .C <- p[[6L]]
  .v <- let(1 / (.A + .B + .C))
  .b <- let((.al * (.B + .C) + .be * (.A + .C) + .ga * (.A + .B)) * .v)
  .c <- let((.al * .be * .C + .al * .ga * .B + .be * .ga * .A) * .v)
  .d <- let(sqrt(.b * .b - 4 * .c))
  .k21 <- let((.b + .d) / 2)
  .k31 <- let((.b - .d) / 2)
  .k <- let(.al * .be * .ga / (.k21 * .k31))
  .s <- let(.al + .be + .ga)
  .k12 <- let((.be * .ga + .al * .be + .al * .ga - .k21 * .s - .k * .k31 + .k21 * .k21) / (.k31 - .k21))
  list(k = .k, v = .v, k12 = .k12, k21 = .k21, k13 = .s - (.k + .k12 + .k21 + .k31), k31 = .k31)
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
#' @param a the used slots' symengine expressions
#' @param eta eta symbol names (`ETA_<i>_`)
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtSlotMuRef <- function(ui, a, eta) {
  .th <- unique(unlist(lapply(a, function(.e) {
    .v <- all.vars(str2lang(paste(.e)))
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
    for (.e in a) {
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
