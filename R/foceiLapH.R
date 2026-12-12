#' The objective's inner Hessian from one adjoint sweep (`options(nlmixr2est.laplaceAdjointH = TRUE)`)
#'
#' An ll() / `est = "laplace"` fit takes log|H_i| at the mode from the manuscript's construction: ONE forward solve of
#' the first-order inner system z = (x, S = dx/deta) and ONE backward sweep with a single x-sized seed set (1 on the
#' log-density output) and the pair quadratures sum_o d2L_o/deta_k deta_l, k <= l, of rxode2's seeded engine; no
#' second-order sensitivity states.  This file builds the model (z with the log-density as output), solved in its
#' own pool slot (`rxLapH`) and, when no second-order model is built (an adjoint fit), sizing the solve pool, and
#' the companion tables the engine needs; `inner.cpp` (`lapObjH*`) runs it.
#' @noRd
NULL

#' Is the Laplace objective Hessian from one sweep asked for?
#' @return logical
#' @noRd
.foceiLapHOn <- function() {
  isTRUE(getOption("nlmixr2est.laplaceAdjointH", FALSE))
}

#' The sweep model of the objective's inner Hessian and its companion tables
#'
#' @param ui model UI
#' @param padTo state count of the largest other model of the fit: the pool is sized by the model with the most
#'   states, and the Laplace adjoint's contracted model (private trailing weights) must not be it, so the sweep model is
#'   padded with states of zero derivative to that count (a tie goes by the width of the outputs) when it has
#'   fewer (they follow the first-order system)
#' @param padLhs output count of the largest other model: the pool's output width is its widest model's, and the
#'   contracted model must fit in it (`odeSwapCanPool`), so the sweep model carries that many (constant) outputs too
#' @return list(augMod = the compiled z model (solved in its own slot), meta = tables for the C++ loader),
#'   or `NULL` with the reason in `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapHBuild <- function(ui, padTo = 0L, padLhs = 0L) {
  .foceiAnalyticNote(NULL)
  .engine <- .foceiAdjointRxOk()
  if (!isTRUE(.engine)) {
    return(.foceiAnalyticNote("the installed rxode2 does not provide the discrete adjoint"))
  }
  .solver <- .foceiAdjointSolver(ui)
  if (!identical(.solver, "liblsoda")) {
    return(.foceiAnalyticNote(paste0("the '", .solver, "' solver is not covered (liblsoda only)")))
  }
  .dir <- tryCatch(.foceiOuterDirsLL(ui), error = function(e) NULL)
  if (is.null(.dir)) {
    return(.foceiAnalyticNote("the ll() direction set did not build"))
  }
  .eta <- .dir$dirs[grepl("^ETA_[0-9]+_$", .dir$dirs)]
  .q <- length(.eta)
  .s <- .foceiWithLlik(rxUiGet.loadPruneSens(list(ui)))
  .st <- rxode2::rxStateOde(.s)
  if (.q < 1L || length(.st) < 1L) {
    return(.foceiAnalyticNote("a model without states or etas is not covered"))
  }
  .dose <- vapply(
    .foceiAnalyticDoseVars(.s),
    function(.v) {
      .m <- regmatches(.v, regexec("^rx_(f|lag|alag|rate|dur)_(.+)_$", .v))[[1]]
      .e <- get(.v, envir = .s)
      paste0(if (.m[2L] == "lag") "alag" else .m[2L], "(", .m[3L], ")=", rxode2::rxFromSE(.e))
    },
    character(1)
  )
  .pastLines <- .s$..pastLines
  if (is.null(.pastLines)) {
    .pastLines <- character(0)
  }
  .why <- .foceiLapAdjDeclines(
    "text",
    list(lines = character(0), dose = .dose, pastLines = .pastLines),
    skip = "doseMod"
  )
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  rxode2::.rxJacobian(.s, c(.st, .eta))
  .s1 <- unlist(strsplit(as.character(.nmRxSens(.s, .eta)), "\n", fixed = TRUE))
  .toRx <- function(.l) rxode2::rxFromSE(.l)
  .sens <- function(.x, .p) paste0("rx__sens_", .x, "_BY_", .p, "__")
  .sens2 <- function(.x, .p, .r) paste0("rx__sens_", .x, "_BY_", .p, "_BY_", .r, "__")
  # the z states in the order the companion and the solved model must share: x, then the tangent of every x along
  # eta 1, eta 2, ... (a pruned tangent has no equation)
  .ode1 <- function(.nm) grep(paste0("^\\s*d/dt\\(", .nm, "\\)\\s*="), .s1, value = TRUE)
  .baseOde <- vapply(
    .st,
    function(.x) paste0("d/dt(", .x, ")=", .toRx(get(paste0("rx__d_dt_", .x, "__"), .s))),
    ""
  )
  .zn <- c(.st, unlist(lapply(.eta, function(.e) .sens(.st, .e))))
  .tanOde <- lapply(.zn[-seq_along(.st)], .ode1)
  .keep <- lengths(.tanOde) == 1L
  .zn <- c(.st, .zn[-seq_along(.st)][.keep])
  .tanLines <- unlist(.tanOde[.keep])
  .icDone <- trimws(sub("\\(0\\)\\s*=.*$", "", grep("\\(0\\)\\s*=", .s1, value = TRUE)))
  .icL <- unlist(lapply(.st, function(.x) {
    .ic <- tryCatch(get(paste0("rx_", .x, "_ini_0__"), .s), error = function(e) NULL)
    if (is.null(.ic)) {
      return(character(0))
    }
    c(
      if (!(.x %in% .icDone)) paste0(.x, "(0)=", .toRx(.ic)),
      unlist(lapply(.eta, function(.p) {
        .t <- .sens(.x, .p)
        .e <- .toRx(symengine::D(symengine::S(.ic), symengine::S(.p)))
        if (.t %in% .s$..sensZero || .t %in% .icDone || identical(.e, "0")) character(0) else paste0(.t, "(0)=", .e)
      }))
    )
  }))
  # (the sensitivity initial conditions the equations already carry are in .s1: take them with the equations)
  .icS1 <- grep("\\(0\\)\\s*=", .s1, value = TRUE)
  # an eta in a dosing modifier: the engine's rows of a lag time, rate or duration read the tangent of every state of
  # z along that eta, so the solve carries the second-order states d2x/deta_l deta_d for the etas d the modifiers read
  # (and no others)
  .dEta <- .eta[vapply(
    .eta,
    function(.t) any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), .foceiUnbracket(.dose))),
    logical(1)
  )]
  .s2 <- character(0)
  if (length(.dEta)) {
    if (!("symmetric" %in% names(formals(rxode2::.rxSens)))) {
      return(.foceiAnalyticNote(
        "the installed rxode2 does not give the second-order sensitivities of an eta in a dose"
      ))
    }
    .s2 <- unlist(strsplit(as.character(.nmRxSens(.s, .eta, .dEta, symmetric = TRUE)), "\n", fixed = TRUE))
  }
  .pred <- get("rx_pred_", envir = .s, inherits = FALSE)
  .outL <- .toRx(.pred)
  .piK <- function(.t) gsub("(?<![A-Za-z0-9_.])pi(?![A-Za-z0-9_.(])", "M_PI", .t, perl = TRUE)
  .s2ode <- grep("^\\s*d/dt\\(", .s2, value = TRUE)
  .body <- c(
    .baseOde,
    .dose,
    .tanLines,
    grep("^\\s*d/dt\\(", .s2, value = TRUE),
    .icL,
    .icS1,
    grep("\\(0\\)\\s*=", .s2, value = TRUE)
  )
  # the companion: the tangents are base states of the engine (rx_as_*); the solved model keeps rx__sens_*
  .ren <- function(.t) {
    for (.z in .zn[-seq_along(.st)]) {
      .m <- regmatches(.z, regexec("^rx__sens_(.+)_BY_(ETA_[0-9]+_)__$", .z))[[1]]
      .t <- gsub(.z, paste0("rx_as_", .m[2L], "_", .m[3L]), .t, fixed = TRUE)
    }
    .t
  }
  .rev <- .foceiUnbracket(.ren(c(.baseOde, .dose, .tanLines, .icL, .icS1)))
  .outE <- stats::setNames(.foceiUnbracket(.ren(.piK(.outL))), "rx_predf_")
  if (any(grepl("rx__sens_", c(.rev, .outE), fixed = TRUE)) || any(grepl("rx_time_pk|delay\\(", .rev))) {
    return(.foceiAnalyticNote("the first-order system is not closed over its states"))
  }
  .in <- vapply(
    .eta,
    function(.t) any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), c(.rev, .outE))),
    logical(1)
  )
  if (any(!.in)) {
    .rev <- c(sprintf("param(%s)", paste(.eta[!.in], collapse = ", ")), .rev)
  }
  .x <- rxode2::.rxAdjointExpand(
    rxode2::rxModelVars(paste(.rev, collapse = "\n")),
    character(0),
    slots = FALSE,
    jac = FALSE,
    hvp = .eta,
    outputs = .outE,
    hess = TRUE
  )
  .j <- .x$jacComp
  .zr <- vapply(.zn, function(.z) if (.z %in% .st) .z else .ren(.z), "")
  .zr[-seq_along(.st)] <- vapply(
    .zn[-seq_along(.st)],
    function(.z) {
      .m <- regmatches(.z, regexec("^rx__sens_(.+)_BY_(ETA_[0-9]+_)__$", .z))[[1]]
      paste0("rx_as_", .m[2L], "_", .m[3L])
    },
    ""
  )
  # an eta in a bioavailability, lag, rate or duration: the doses the engine forms pair rows for, as the one-sweep outer
  # Hessian's table says (`.foceiHessianSweepBio()`); a subject whose rows come back NA takes the earlier route
  .bio <- .foceiHessianSweepBio(.j$h2, .foceiHessianSweepDoses(ui))
  if (any(.j$h2$dep) && !.bio) {
    return(.foceiAnalyticNote("an eta in a bioavailability, lag, rate or duration is not covered for these doses"))
  }
  if (is.null(.j$h2$nb) || !identical(.x$st, unname(.zr))) {
    return(.foceiAnalyticNote("the sweep's companion does not match the first-order system"))
  }
  # the solved model: z with the log-density as an output, the pool's parameter order
  .param <- .uiGetThetaEtaParams(ui, TRUE)
  .param <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .param))
  .cmtPre <- ui$foceiCmtPreModel
  .mtime <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .mtimeLinesStr(.s)))
  .cmtPre <- .addPreModelLines(.cmtPre, ui$interpLinesStr, .mtime)
  .modTxt <- paste(
    c(
      .param,
      .cmtPre,
      .foceiUnbracket(.piK(c(
        .body,
        if (padTo > length(.zn) + length(.s2ode)) {
          sprintf("d/dt(rx_pad_%d_)=0", seq_len(padTo - length(.zn) - length(.s2ode)))
        },
        paste0("rx_predf_=", .outL),
        if (padLhs > 0L) sprintf("rx_padl_%d_=0", seq_len(padLhs))
      ))),
      .foceiToCmtLinesAndDvid(ui)
    ),
    collapse = "\n"
  )
  .modTxt <- .foceiPoolParamLine(.modTxt, character(0))
  .augMod <- local({
    .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
    on.exit(options(.oO))
    .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxLapH", eventSens = "jump", ui = ui))
  })
  .fst <- rxode2::rxModelVars(.augMod)$state
  .nz <- length(.zn)
  if (!identical(.fst[seq_len(.nz)], .zn)) {
    return(.foceiAnalyticNote("the states of the sweep model do not follow its first-order system"))
  }
  # tan[d, c]: the solve's state that holds the tangent of x state c along eta d
  # (the tangent states themselves carry none)
  .tan <- matrix(-1L, .q, .nz)
  for (.d in seq_len(.q)) {
    for (.c in seq_along(.st)) {
      .t <- match(.sens(.st[.c], .eta[.d]), .fst)
      if (!is.na(.t)) .tan[.d, .c] <- .t - 1L
    }
    # (the tangent of a tangent state: the second-order state of the pair, in either order)
    for (.c in seq_len(.nz)[-seq_along(.st)]) {
      .m <- regmatches(.zn[.c], regexec("^rx__sens_(.+)_BY_(ETA_[0-9]+_)__$", .zn[.c]))[[1]]
      .t <- match(c(.sens2(.m[2L], .m[3L], .eta[.d]), .sens2(.m[2L], .eta[.d], .m[3L])), .fst)
      .t <- .t[!is.na(.t)][1L]
      if (!is.na(.t)) .tan[.d, .c] <- .t - 1L
    }
  }
  list(
    augMod = .augMod,
    meta = list(
      text = .foceiUnbracket(.j$text),
      row = as.integer(.j$row),
      col = as.integer(.j$col),
      val = as.integer(.j$val),
      h2 = as.integer(rbind(.j$h2$row, .j$h2$u, .j$h2$r, .j$h2$val)),
      dim = as.integer(c(
        .j$h2$nb,
        .j$h2$nh,
        .j$h2$nOut,
        if (!.bio) {
          0L
        } else if (isTRUE(.j$h2$depMove)) {
          3L
        } else {
          2L
        }
      )),
      tan = as.integer(t(.tan)),
      nz = .nz,
      neq = length(.fst),
      neta = .q
    )
  )
}

#' The sweep's compiled companion, for the C++ loader
#' @param meta `$meta` of `.foceiLapHBuild()`
#' @param augMod the solved model
#' @return list for `foceiLapHLoad_()`, or `NULL`
#' @noRd
.foceiLapHSetup <- function(meta, augMod) {
  if (is.null(meta) || is.null(augMod)) {
    return(NULL)
  }
  .comp <- .foceiHessianSweepCompanion(list(augMod = augMod), meta$text)
  if (is.null(.comp)) {
    return(NULL)
  }
  list(
    trans = .comp$trans,
    n = .comp$n,
    row = meta$row,
    col = meta$col,
    val = meta$val,
    h2 = meta$h2,
    dim = meta$dim,
    tan = meta$tan,
    nz = meta$nz,
    neq = meta$neq,
    neta = meta$neta,
    method = as.integer(rxode2::odeMethodToInt(NULL)[["liblsodaadj"]])
  )
}

#' Say once per session why the objective keeps its own Hessian
#' @param why the reason
#' @noRd
.foceiLapHSay <- function(why) {
  if (is.null(why)) {
    why <- "the sweep model did not build"
  }
  .m <- paste0("laplaceAdjointH: ", why, "; the objective keeps its own inner Hessian")
  if (!identical(nlmixr2global$lapHSaid, .m)) {
    nlmixr2global$lapHSaid <- .m
    .minfo(.m)
  }
  invisible(.m)
}
