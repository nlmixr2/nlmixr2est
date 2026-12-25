#' What a `linCmt()` model has to be for its derivatives to come from the tape of a solve
#'
#' rxode2lincmt's costate sweep (`linCmtAdjObs`) and third order (`linCmtThird`) work in the space of the kernel's
#' slots; the slots' values and derivatives in the directions, and those of `R` in the prediction, turn their results
#' into the model's ([.foceiLinCmtSlotLines()]).
#'
#' Slot k is the kernel's order (p1, v1, p2, p3, p4, p5, ka); a slot that is the constant 0 is left out.
#' An `f()`, `alag()`, `rate()` or `dur()` is a slot like these, with k = 8 + 4 * compartment (depot first) + 0, 1, 2
#' or 3 ([.foceiLinCmtDoseSlots()]).
#' @param ui rxode2 ui
#' @param s pruned symengine env of the build
#' @param eta direction symbols (`ETA_<i>_`, `THETA_<j>_`)
#' @return a reason (character) when the model is out of scope, else list(txt = the call's arguments, used = the
#'   slots k, sl = their expressions, F, rF = `R` in the prediction `F`)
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
  .tv <- setdiff(ui$allCovs, .const)
  if (any(vapply(9:15, function(k) .foceiVaries(str2lang(.txt[k]), .tv), logical(1)))) {
    return("a time-varying linCmt() parameter")
  }
  .dose <- .foceiLinCmtDoseSlots(s, eta, as.integer(.txt[4]), as.integer(.txt[5]), .tv)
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
  .used <- c(.used, .dose$used)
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
  list(txt = .txt, used = .used, sl = .sl, F = .F, rF = .rF)
}

#' The nonzero derivatives of one expression in the directions
#' @param e symengine expression
#' @param dirs direction symbols
#' @param order highest order; the third has an eta among its directions
#' @return list of list(at = the directions in ascending order, e = the derivative)
#' @noRd
.foceiLinCmtSlotDerivs <- function(e, dirs, order) {
  .l <- list(list(at = integer(0), e = e))
  .all <- list()
  for (.o in seq_len(order)) {
    .l <- unlist(
      lapply(.l, function(.x) {
        lapply(seq.int(max(1L, .x$at), length(dirs)), function(.i) {
          list(at = c(.x$at, .i), e = symengine::D(.x$e, symengine::S(dirs[.i])))
        })
      }),
      recursive = FALSE
    )
    .l <- Filter(function(.x) !.rxFoceiCarryIsZero(.x$e), .l)
    .all <- c(.all, if (.o < 3L) .l else Filter(function(.x) any(startsWith(dirs[.x$at], "ETA_")), .l))
  }
  .all
}

#' The model lines that turn what rxode2lincmt reads from a solve's tape into the derivatives of the model
#'
#' Extra lhs columns: `rx_lcS<k>_` (the slot's value), `rx_lcD<k>_<i>..._` (its derivatives in the directions i <= j
#' <= l that are not 0) and those of `R` in the prediction and the residual thetas.  The columns the tape replaces are
#' written as 0 ([.foceiLinCmtZeroFirst()]).
#' @inheritParams .foceiLinCmtSlotScope
#' @param dirs direction symbols (`ETA_<i>_`, `THETA_<j>_`)
#' @param sigTh the residual thetas' numbers
#' @param order 2 for the costate sweep (gradient, inner Hessian), 3 for the outer Hessian
#' @param muRef the thetas of the slots must be mu-referenced (the adjoint gradient: a slot's theta derivative then is
#'   its eta derivative)
#' @return list(lines, cols), or the reason (character).  `cols`: the names `slot`, `d` and `r` (`LcCols` in
#'   src/linCmtDirs.h has their order), `at` (per `d` its slot and up to three directions, 0 none), `used` (the slots k,
#'   the `nLane` ones the kernel differentiates first), `nDir`, `ncmt`, `oral`, `order`,
#'   `nSig`
#' @noRd
.foceiLinCmtSlotLines <- function(ui, s, dirs, sigTh = integer(0), order = 2L, muRef = TRUE) {
  .sc <- .foceiLinCmtSlotScope(ui, s, dirs)
  if (is.character(.sc)) {
    return(.sc)
  }
  .why <- if (muRef) .foceiLinCmtSlotMuRef(ui, .sc$sl, dirs)
  if (!is.null(.why)) {
    return(.why)
  }
  .d <- lapply(.sc$sl, .foceiLinCmtSlotDerivs, dirs = dirs, order = order)
  # the volume (C = A / v) and the dose parameters are lanes also when nothing moves them
  .lane <- lengths(.d) > 0L | .sc$used == 2L | .sc$used > 7L
  .o <- c(which(.lane), which(!.lane))
  .used <- .sc$used[.o]
  .conc <- .foceiEcCall(.sc$txt, "-1", -1L)
  .lines <- character(0)
  .add <- function(.nm, .e) {
    .lines <<- c(.lines, paste0(.nm, "=", gsub("rx_lcF_", .conc, .foceiEcSe(.e), fixed = TRUE)))
    .nm
  }
  .slot <- .nm <- .r <- character(0)
  .at <- integer(0)
  for (.p in seq_along(.o)) {
    .slot <- c(.slot, .add(paste0("rx_lcS", .used[.p], "_"), .sc$sl[[.o[.p]]]))
    for (.x in .d[[.o[.p]]]) {
      .nm <- c(.nm, .add(paste0("rx_lcD", .used[.p], "_", paste(.x$at, collapse = "_"), "_"), .x$e))
      .at <- c(.at, c(.p, .x$at, 0L, 0L)[1:4])
    }
  }
  .R <- Reduce(function(.e, .i) symengine::D(.e, .sc$F), seq_len(order), .sc$rF, accumulate = TRUE)
  .sg <- lapply(sigTh, function(.t) symengine::S(paste0("THETA_", .t, "_")))
  for (.k in seq_len(order)) {
    .r <- c(.r, .add(paste0("rx_lcR", .k, "_"), .R[[.k + 1L]]))
  }
  for (.i in seq_along(.sg)) {
    .r1 <- symengine::D(.R[[2L]], .sg[[.i]])
    .r <- c(.r, .add(paste0("rx_lcRs", .i, "_"), .r1))
    if (order > 2L) {
      .r <- c(.r, .add(paste0("rx_lcRfs", .i, "_"), symengine::D(.R[[3L]], .sg[[.i]])))
      for (.j in seq_along(.sg)) {
        .r <- c(.r, .add(paste0("rx_lcRss", .i, "_", .j, "_"), symengine::D(.r1, .sg[[.j]])))
      }
    }
  }
  list(
    lines = .lines,
    cols = list(
      slot = .slot,
      d = .nm,
      r = .r,
      at = as.integer(.at),
      used = as.integer(.used),
      nLane = sum(.lane),
      nDir = length(dirs),
      ncmt = as.integer(.sc$txt[4L]),
      oral = as.integer(.sc$txt[5L]),
      order = as.integer(order),
      nSig = length(sigTh)
    )
  )
}

#' The dose parameters of a `linCmt()` model as slots of the costate sweep
#'
#' All of them when one moves with an eta or a theta (the sweep then follows the dosing records one by one and needs
#' their values), none when all are fixed: the solve's amounts then hold them.
#' @param s pruned symengine env of the build
#' @param eta eta symbol names (`ETA_<i>_`)
#' @param ncmt,oral the `linCmt()` call's compartments and depot (0/1)
#' @param tv covariates that vary within a subject
#' @return a reason (character) or list(used, expr): the slot numbers and expressions
#' @noRd
.foceiLinCmtDoseSlots <- function(s, eta, ncmt, oral, tv) {
  .v <- .foceiAnalyticDoseVars(s)
  .e <- lapply(.v, function(.n) symengine::S(get(.n, envir = s)))
  .vars <- .foceiLinCmtDoseReads(s)
  # the amounts move with the etas, fixed or estimated: a dose parameter that reads one has a derivative of its own
  .fns <- sub("()", "", .foceiVaryNames(), fixed = TRUE)
  .amt <- vapply(.e, function(.x) .foceiLinCmtReadsAmount(str2lang(.foceiEcSe(.x)), .fns), logical(1))
  if (any(.amt)) {
    .n <- sub("^rx_(.+?)_(.+)_$", "\\1(\\2)", .v[.amt][1L], perl = TRUE)
    return(paste0(sub("^lag", "alag", .n), " reads a linCmt() amount"))
  }
  if (!any(grepl("^(THETA|ETA)($|_|\\[)", unlist(.vars)))) {
    return(list(used = integer(0), expr = list()))
  }
  if (any(unlist(.vars) %in% .foceiVaryNames(tv))) {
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
  stats::setNames(lapply(.v, function(.n) .foceiExprNames(str2lang(.foceiEcSe(symengine::S(get(.n, envir = s)))))), .v)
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
#' A kernel without `"adjSteadyStateDose"` refuses a steady-state record with a lag, or next to an estimated dose
#' parameter, subject by subject.  Declined from the data instead, so that FOCE, whose eta = 0 solve would fail first,
#' says why too.
#' @param ui rxode2 ui
#' @param facts `.foceiAdjointFacts()`
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtSsDoseWhy <- function(ui, facts) {
  if (
    !isTRUE(facts$anySs) ||
      .linCmtCan("adjSteadyStateDose") ||
      !.foceiLinCmtDoseModeled(ui, c("f", "alag", "lag", "rate", "dur"))
  ) {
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
#' With the forward sensitivities of [.rxFoceiLinCmtDoseDirs()]; see [.foceiLinCmtInnerDoseWhy()].
#' @return logical
#' @noRd
.foceiLinCmtInnerDoses <- function() .rxFoceiLinCmtDoseDirs()

#' Why these data keep a `linCmt()` model with dose parameters from the costate sweep
#' @inheritParams .foceiLinCmtSsDoseWhy
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtDoseDataWhy <- function(ui, facts) {
  .why <- .foceiLinCmtSsDoseWhy(ui, facts)
  if (is.null(.why)) .foceiLinCmtInnerDoseWhy(ui, facts) else .why
}

#' Why the installed packages or the event sensitivities keep a fit from the tape of a solve inside a subject loop
#' @param control the fit's control
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtTapeSolveWhy <- function(control) {
  .ok <- .foceiLinCmtAdjOk()
  if (!isTRUE(.ok)) {
    attr(.ok, "reason")
  } else if (!isTRUE(unname(.rxode2Optional()["linCmtAdjSetThread"]))) {
    "the installed rxode2 cannot sweep one solve of a subject loop"
  } else if (identical(control$eventSens, "fd")) {
    "eventSens = \"fd\""
  }
}

#' The inner Hessian of a `linCmt()` model from the costate sweep: its model lines, or why not
#'
#' `log|H|` of a Laplace fit needs the second eta derivatives of the prediction in weighted sums over the observations
#' only.  One solve for the value of `linCmt()` and one backward sweep over its tape give them, estimated `f()`,
#' `alag()`, `rate()` and `dur()` included, for which the forward second-order reads have no value.
#' @param ui rxode2 ui
#' @param s pruned symengine env
#' @return [.foceiLinCmtSlotLines()]'s list, or a reason (character)
#' @noRd
.foceiLinCmtInnerHessLines <- function(ui, s = ui$loadPruneSens) {
  .why <- .foceiLinCmtTapeSolveWhy(ui$control)
  if (!is.null(.why)) {
    return(.why)
  }
  .r <- tryCatch(
    .foceiLinCmtSlotLines(ui, s, .foceiLinCmtEtaSyms(ui), muRef = FALSE),
    error = function(e) conditionMessage(e)
  )
  if (is.list(.r) && .foceiHasFixedStep(.r$lines)) {
    return("a second derivative is a finite difference with a fixed step")
  }
  .r
}

#' Can a default Laplace fit of a `linCmt()` model take its inner Hessian from the costate sweep?
#' @param ui rxode2 ui, with the constant covariates noted ([.foceiNoteConstCovs()])
#' @param data the fit's data
#' @return `NULL` or a reason (character)
#' @noRd
.foceiLinCmtInnerHessWhy <- function(ui, data) {
  .r <- .foceiLinCmtInnerHessLines(ui)
  if (is.character(.r)) .r else .foceiLinCmtDoseDataWhy(ui, .foceiAdjointFacts(ui, data))
}

#' The names of the etas in the pruned model, `ETA_<i>_`
#' @param ui rxode2 ui
#' @return character
#' @noRd
.foceiLinCmtEtaSyms <- function(ui) {
  paste0("ETA_", seq_len(max(0L, as.integer(ui$iniDf$neta1), na.rm = TRUE)), "_", recycle0 = TRUE)
}

#' The second-order inner model of the costate sweep: the slots' lines instead of the forward second derivatives
#' @param ui rxode2 ui
#' @param .s symengine env of the inner model
#' @return `.s` with `..HdEta2` and `..hess2Lc`, or a reason (character)
#' @noRd
.foceiAddHdEta2Lc <- function(ui, .s) {
  .r <- .foceiLinCmtInnerHessLines(ui, .s)
  if (is.character(.r)) {
    return(.r)
  }
  .s$..HdEta2 <- .r$lines
  .s$..hess2Lc <- .r$cols
  .s
}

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

#' The model lines of a model served by the costate sweep or the tape, without the `linCmt()` derivative reads
#'
#' `df/deta`, `dR/deta` and `d2R/dsigma deta` come from the sweep's own forward run over the tape, so their columns
#' are written as 0 (the column layout stays) and the solve evaluates `linCmt()` for its value only.
#' @param lines model lines `name=expression`
#' @return the lines, with the first-order columns set to 0
#' @noRd
.foceiLinCmtZeroFirst <- function(lines) {
  sub("^(rx_(f1|f2|rvar1|rvar2|rsig1)_[A-Za-z0-9_]+|rx__sens_rx_(pred|r)__BY_ETA_[0-9]+___)=.*$", "\\1=0", lines)
}
