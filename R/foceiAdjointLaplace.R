#' The Laplace adjoint gradient (`adjointGrad = TRUE` on an ll() / est = "laplace" fit)
#'
#' The exact Laplace objective needs the gradient of log det of the inner Hessian.  The route is the FOCEI
#' adjoint route (`adjSolve` in `inner.cpp`) with the manuscript's contracted model: the log-density of an
#' observation is the model output L (the seeds are the numbers c = 1, c' = c'' = 0), and the adjoint model is the
#' FOCEI one (x, S = dx/deta) plus one contracted second-order state per state,
#' sigma = sum_kl W_kl d2x/deta_k deta_l, with the weights W = H^-1 / 2 as per-subject parameters: H is the exact
#' inner Hessian the objective evaluation at the same parameters computed.  The outputs are (L, a_k = dL/deta_k,
#' kappa = tr(W d2L/deta2)).  One forward solve and one backward sweep per subject.  This file builds the model and
#' its decline table; the seeds and the assembly are in `inner.cpp` (`lap*`).
#' @noRd
NULL

#' Reasons the Laplace adjoint gradient keeps the forward gradient, beyond the FOCEI adjoint's own table
#'
#' One named list of `function(x)` checks, each returning the reason or `NULL`.  `control` runs on the UI
#' and the data facts before anything is built, `text` on the model while E is built.
#' @noRd
.foceiLapAdjTable <- list(
  control = list(
    rxode2 = function(x) if (!.foceiAdjointRxOk()) "the installed rxode2 does not provide the discrete adjoint",
    fast = function(x) {
      if (!isTRUE(rxode2::rxGetControl(x$ui, "fast", FALSE))) "the adjoint gradient needs fast = TRUE"
    },
    trustHessian = function(x) {
      if (identical(rxode2::rxGetControl(x$ui, "outerTrustHessian", "auto")[1L], "analytic")) {
        "outerTrustHessian = \"analytic\" is not covered"
      }
    },
    solver = function(x) {
      .n <- .foceiAdjointSolver(x$ui)
      if (!identical(.n, "liblsoda")) paste0("the '", .n, "' solver is not covered (liblsoda only)")
    },
    etaPolish = function(x) {
      if (!identical(as.character(rxode2::rxGetControl(x$ui, "etaPolish", "none")), "none")) {
        "etaPolish is not covered (etaPolish = \"none\")"
      }
    },
    agq = function(x) {
      if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) > 1L) "adaptive quadrature (nAGQ > 1) is not covered"
    },
    linCmt = function(x) if (.foceiUsesLinCmt(x$ui)) "a linCmt() model is not covered",
    lambda = function(x) if (length(x$dir$lamNames)) "an estimated boxCox/yeoJohnson lambda is not covered",
    events = function(x) {
      if (isTRUE(x$facts$evBad)) {
        "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
      }
    },
    steady = function(x) if (isTRUE(x$facts$ss)) "steady-state doses are not covered",
    # (with an rxode2 that crosses steady-state records `ss` is FALSE, and SS = 1 is covered; SS = 2 is wrong in
    # the engine)
    ss2 = function(x) {
      if (isTRUE(x$facts$anySs2) && !.foceiAdjointDoseCaps()[["ss2"]]) "steady-state doses with SS = 2 are not covered"
    },
    censoring = function(x) {
      # censored observations of a Gaussian endpoint are scored by the censored normal density of (f, r)
      if (isTRUE(x$facts$cens)) {
        .pd <- x$ui$predDfFocei
        if (!all(.pd$distribution %in% c("norm", "dnorm")) || !all(.pd$transform == "untransformed")) {
          "censored observations (CENS / LIMIT) of a non-Gaussian or transformed endpoint are not covered"
        }
      }
    }
  ),
  text = list(
    delay = function(x) if (length(x$pastLines)) "delay() is not covered",
    doseMod = function(x) {
      # a dosing modifier that reads an eta moves the second-order state at the dose: not formed
      if (any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", x$dose))) {
        "an eta in a bioavailability, lag, rate or duration is not covered"
      }
    },
    pkTime = function(x) {
      if (any(grepl("(?<![A-Za-z0-9_.])rx_time_pk(?![A-Za-z0-9_.])", x$lines, perl = TRUE))) {
        "time in a statement that reads no state is not covered"
      }
    }
  )
)

#' First reason of one stage of the Laplace decline table
#' @param stage `"control"` or `"text"`
#' @param skip names of checks left out (the objective's Hessian sweep forms an eta in a dosing modifier itself)
#' @param x the stage's input
#' @param skip names of checks left out (the sweep Hessian's plan: `"trustHessian"`, and `"etaPolish"`: the matrix
#'   is evaluated at the objective's modes, polished or not)
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjDeclines <- function(stage, x, skip = character(0)) {
  .tab <- .foceiLapAdjTable[[stage]]
  for (.chk in .tab[setdiff(names(.tab), skip)]) {
    .why <- .chk(x)
    if (!is.null(.why)) {
      return(.why)
    }
  }
  NULL
}

#' Is this an ll() / est = "laplace" fit the Laplace adjoint may take (before the decline table)?
#' @param ui model UI
#' @return logical
#' @noRd
.foceiLapAdjScope <- function(ui) {
  isTRUE(tryCatch(.foceiLLGradInScope(ui), error = function(e) FALSE))
}

#' Why the Laplace adjoint declines this fit at set-up, or `NULL`
#' @param x list(ui, dir, facts)
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjDecline <- function(x, skip = character(0)) .foceiLapAdjDeclines("control", x, skip)


#' The second-order eta model of the log-density and its adjoint expansion
#'
#' @param ui model UI
#' @param dir direction set of the ll() route (`.foceiOuterDirsLL()`)
#' @param split `.foceiAdjointSplit()` of that direction set
#' @param sweep `TRUE`: the sweep Hessian's model (`.foceiLapSweepModel()`): the same E with its tangent states
#'   along every direction and the second-derivative companion, in place of the gradient's adjoint expansion
#' @return the outer-model list `rxUiGet.foceiOuter()` returns, or `NULL` with the reason in
#'   `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapAugModel <- function(ui, dir, split, sweep = FALSE) {
  .key <- tryCatch(
    paste0(
      if (sweep) "lapSweep|" else "lap|",
      rxUiGet.foceiModelDigest(list(ui)),
      "|",
      paste(c(split$dirs, split$adjTheta, split$type, split$scale), collapse = ","),
      "|",
      paste(unlist(split$facts), collapse = ",")
    ),
    error = function(e) NULL
  )
  if (!is.null(.key)) {
    .hit <- get0(.key, envir = .foceiAnalyticAugCache, inherits = FALSE)
    if (!is.null(.hit)) {
      return(.hit)
    }
  }
  .foceiAnalyticNote(NULL)
  .res <- tryCatch(.foceiLapAugBuild(ui, dir, split, .key, sweep), error = function(e) {
    .foceiAnalyticNote(conditionMessage(e))
  })
  if (!is.null(.key) && !is.null(.res)) {
    assign(.key, .res, envir = .foceiAnalyticAugCache)
  }
  .res
}

#' Names of the weight parameters W_kl (k <= l, l outer) of the contracted model
#' @param q number of etas
#' @noRd
.foceiLapWNames <- function(q) {
  unlist(lapply(seq_len(q), function(.l) paste0("rx_lw_", seq_len(.l), "_", .l, "_")))
}

# one build of the model; see .foceiLapAugModel
.foceiLapAugBuild <- function(ui, dir, split, .key, sweep = FALSE) {
  # (rxUiGet.loadPruneSens() directly, not `ui$loadPruneSens`: the closed-form llik() build must not be left in the
  # ui's cache, where the objective's own model would pick it up and drop the densities' constants)
  # (a censored fit: with the real variance in rx_r_, as the inner model of such a fit has it)
  .oCens <- nlmixr2global$rxCensNuFix
  if (isTRUE(split$facts$cens)) {
    nlmixr2global$rxCensNuFix <- TRUE
  }
  on.exit(nlmixr2global$rxCensNuFix <- .oCens, add = TRUE)
  .s <- .foceiWithLlik(rxUiGet.loadPruneSens(list(ui)))
  .st <- rxode2::rxStateOde(.s)
  .eta <- split$dirs
  .q <- length(.eta)
  if (.q < 1L || length(.st) < 1L) {
    return(.foceiAnalyticNote("a model without states or etas is not covered"))
  }
  # the dosing modifiers, as the FOCEI adjoint model carries them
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
  .why <- .foceiLapAdjDeclines("text", list(lines = character(0), dose = .dose, pastLines = .pastLines))
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  rxode2::.rxJacobian(.s, c(.st, .eta, if (sweep) split$adjTheta))
  # the states, in the order of the inner Hessian model (its pool peers read this model's states by position)
  .s1 <- as.character(.nmRxSens(.s, .eta))
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  .Dn <- function(.e, .v) symengine::D(symengine::S(.e), symengine::S(.v))
  # the tangent states by their sensitivity names (`.foceiAdjointBody()` renames them to base states)
  .ren1 <- function(.x, .p) paste0("rx__sens_", .x, "_BY_", .p, "__")
  .sym1 <- function(.x, .p) {
    if (.ren1(.x, .p) %in% .s$..sensZero) symengine::S(0) else symengine::Symbol(.ren1(.x, .p))
  }
  .g1 <- function(.ex, .p) {
    .e <- .Dn(.ex, .p)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sym1(.j, .p)
    }
    .e
  }
  # sigma_x = sum_kl W_kl d2x / deta_k deta_l is a state, W_kl (k <= l) are parameters; .g2n is the second
  # derivative of an expression along the tangents of two etas (without the second-order state term), .con the
  # W-contraction of an expression: its gradient times sigma plus sum_kl W_kl f2(k, l)
  .g2n <- function(.ex, .p, .r) {
    .gq <- .g1(.ex, .r)
    .e <- .Dn(.gq, .p)
    for (.k in .st) {
      .e <- .e + .Dn(.gq, .k) * .sym1(.k, .p)
    }
    .e
  }
  .wNames <- .foceiLapWNames(.q)
  .wK <- sequence(seq_len(.q))
  .wL <- rep(seq_len(.q), seq_len(.q))
  .sg <- function(.x) paste0("rx_sg_", .x)
  .con <- function(.ex, .f2) {
    .e <- symengine::S(0)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * symengine::Symbol(.sg(.j))
    }
    for (.i in seq_along(.wNames)) {
      .t <- .f2(.eta[.wK[.i]], .eta[.wL[.i]])
      .e <- .e + (if (.wK[.i] == .wL[.i]) 1L else 2L) * symengine::Symbol(.wNames[.i]) * .t
    }
    .e
  }
  .pred <- symengine::S(get("rx_pred_", envir = .s, inherits = FALSE))
  # initial conditions: x(0) and its first and second sensitivities
  .icDone <- trimws(sub("\\(0\\)=.*$", "", grep("\\(0\\)=", unlist(strsplit(.s1, "\n")), value = TRUE)))
  .emitIc <- function(.cmt, .expr) {
    if (.cmt %in% .s$..sensZero && !identical(.toRx(.expr), "0")) {
      stop("pruned sensitivity with a nonzero initial value", call. = FALSE)
    }
    if (identical(.toRx(.expr), "0") || .cmt %in% .icDone) character(0) else paste0(.cmt, "(0)=", .toRx(.expr))
  }
  .icL <- character(0)
  .icSe <- list()
  for (.x in .st) {
    .ic <- tryCatch(get(paste0("rx_", .x, "_ini_0__"), .s), error = function(e) NULL)
    if (is.null(.ic)) {
      next
    }
    if (!(.x %in% .icDone)) {
      .icL <- c(.icL, paste0(.x, "(0)=", .toRx(.ic)))
    }
    for (.p in .eta) {
      .icL <- c(.icL, .emitIc(.ren1(.x, .p), .Dn(.ic, .p)))
    }
    .icSe[[.x]] <- .con(symengine::S(0), function(.p, .r) .Dn(.Dn(.ic, .p), .r))
    .e <- .toRx(.icSe[[.x]])
    if (!identical(.e, "0")) {
      .icL <- c(.icL, paste0(.sg(.x), "(0)=", .e))
    }
  }
  .cens <- isTRUE(split$facts$cens)
  if (.cens) {
    .pf <- get0("rx_pred_f_", envir = .s, inherits = FALSE)
    .rr <- get0("rx_r_", envir = .s, inherits = FALSE)
    if (is.null(.pf) || is.null(.rr)) {
      return(.foceiAnalyticNote("censored observations of this endpoint are not covered"))
    }
    .pf <- symengine::S(.pf)
    .rr <- symengine::S(.rr)
  }
  # the companion as a list of first derivatives evaluated on jets; NULL (a construct the list does not cover):
  # expanded and compiled
  .jet <- function(base, params, dirs = NULL) {
    .ini <- lapply(stats::setNames(.st, .st), function(.x) get0(paste0("rx_", .x, "_ini_0__"), .s))
    .mod <- lapply(c(f = "f", lag = "lag", rate = "rate", dur = "dur"), function(.k) {
      lapply(stats::setNames(.st, .st), function(.x) get0(paste0("rx_", .k, "_", .x, "_"), .s))
    })
    .o <- list(list(ex = .pred, v = 1L, d = 1L + seq_len(.q), l = .q + 2L))
    if (.cens) {
      .c <- .q + 4L
      .o <- c(
        .o,
        list(list(ex = .pf, v = .c - 1L, d = .c + seq_len(.q), l = .c + 2L * .q + 1L)),
        list(list(ex = .rr, v = .c, d = .c + .q + seq_len(.q), l = .c + 2L * .q + 2L))
      )
    }
    .f <- lapply(stats::setNames(.st, .st), function(.x) get(paste0("rx__d_dt_", .x, "__"), .s))
    .cs <- if (is.null(dirs)) c(split$adjTheta, .eta)
    .r <- .foceiLapJetComp(
      .f,
      .ini,
      .mod,
      .o,
      base,
      .st,
      .eta,
      .cs,
      params,
      .wNames,
      dirs,
      vals = if (!.cens && is.null(dirs)) list(.pred)
    )
    if (is.null(.r)) {
      .foceiAnalyticNote(NULL)
    }
    .r
  }
  if (sweep && .foceiLapJetOn()) {
    .ode <- lapply(stats::setNames(.st, .st), function(.x) symengine::S(get(paste0("rx__d_dt_", .x, "__"), .s)))
    .eq <- c(paste0("d/dt(", .st, ")=", vapply(.ode, .toRx, "")), .dose, .s1, paste0("d/dt(", .sg(.st), ")=0"))
    .ex <- c(list(.pred), if (.cens) list(.pf, .rr))
    .r <- .foceiLapSweepModel(ui, .s, split, .key, .eq, .icL, .ex, .wNames, .ode, .icSe, jet = .jet)
    if (!is.null(.r)) {
      return(.r)
    }
    .foceiAnalyticNote(NULL)
  }
  .sgSe <- lapply(stats::setNames(.st, .st), function(.x) {
    .f <- symengine::S(get(paste0("rx__d_dt_", .x, "__"), .s))
    .con(.f, function(.p, .r) .g2n(.f, .p, .r))
  })
  .sgOde <- paste0("d/dt(", .sg(.st), ")=", vapply(.sgSe, .toRx, ""))
  .baseOde <- vapply(
    .st,
    function(.x) paste0("d/dt(", .x, ")=", .toRx(get(paste0("rx__d_dt_", .x, "__"), .s))),
    ""
  )
  # outputs: L, a_k, kappa; the expansion, the reversal check's map and the companion as the FOCEI route has them
  .P2 <- expand.grid(i = .eta, j = .eta, stringsAsFactors = FALSE)[0L, , drop = FALSE]
  .outNames <- c(
    "rx_predf_",
    paste0("rx_f1_", .eta),
    "rx_lkap_",
    if (.cens) c("rx_cf_", "rx_cr_", paste0("rx_cf1_", .eta), paste0("rx_cr1_", .eta), "rx_ckf_", "rx_ckr_")
  )
  # the output lines in symbolic form (the censored ones as symengine expressions in `.cSe`)
  .acc <- new.env(parent = emptyenv()) # what the helpers below collect
  .acc$.cSe <- NULL
  .outsSym <- function() {
    .o <- c(
      rx_predf_ = .toRx(.pred),
      setNames(vapply(.eta, function(.p) .toRx(.g1(.pred, .p)), ""), paste0("rx_f1_", .eta)),
      rx_lkap_ = .toRx(.con(.pred, function(.p, .r) .g2n(.pred, .p, .r)))
    )
    if (.cens) {
      .acc$.cSe <- c(
        list(rx_cf_ = .pf, rx_cr_ = .rr),
        setNames(lapply(.eta, function(.p) .g1(.pf, .p)), paste0("rx_cf1_", .eta)),
        setNames(lapply(.eta, function(.p) .g1(.rr, .p)), paste0("rx_cr1_", .eta)),
        list(
          rx_ckf_ = .con(.pf, function(.p, .r) .g2n(.pf, .p, .r)),
          rx_ckr_ = .con(.rr, function(.p, .r) .g2n(.rr, .p, .r))
        )
      )
      .o <- c(.o, vapply(.acc$.cSe, .toRx, ""))
    }
    .o
  }
  if (sweep) {
    .outs <- .outsSym()
    return(.foceiLapSweepModel(
      ui,
      .s,
      split,
      .key,
      c(.baseOde, .dose, .s1, .sgOde),
      .icL,
      .outs,
      .wNames,
      .sgSe,
      .icSe,
      .acc$.cSe
    ))
  }
  # the outputs the jets compute themselves (the callback fills them at the observations, from the solved states)
  # stay in the model as zeros; a model the jets do not cover has them written out
  .zero <- setNames(rep("0", length(.outNames)), .outNames)
  # (the parameters the jets read at the observations are declared, as the written-out outputs would use them)
  .vv <- unique(all.vars(str2lang(.foceiUnbracket(.toRx(.pred)))))
  .vv <- setdiff(.vv, c(.st, .foceiUnbracket(.eta), "t", "time", names(.foceiJetConst)))
  .adjOf <- function(.outs, .jetFun) {
    .foceiAdjointBody(
      paste(
        c(
          .baseOde,
          .dose,
          .s1,
          .sgOde,
          .icL,
          paste0(names(.outs), "=", .outs),
          if (!is.null(.jetFun) && length(.vv)) sprintf("param(%s)", paste(.vv, collapse = ", "))
        ),
        collapse = "\n"
      ),
      .st,
      .eta,
      .dose,
      .pastLines,
      split,
      outs = names(.outs),
      jet = .jetFun
    )
  }
  # (censored observations: their outputs stay written out, the engine scores them by the censored density)
  .zeroOuts <- .foceiLapJetOn() && !.cens
  .adj <- .adjOf(if (.zeroOuts) .zero else .outsSym(), if (.foceiLapJetOn()) .jet)
  if (is.list(.adj) && .zeroOuts && is.null(.adj$jacComp$jet)) {
    .adj <- .adjOf(.outsSym(), NULL)
  }
  .outs <- .outNames
  # (a closed-form density reads `pi` as a parameter the second-order inner model does not have: the constant)
  .piK <- function(.t) gsub("(?<![A-Za-z0-9_.])pi(?![A-Za-z0-9_.(])", "M_PI", .t, perl = TRUE)
  if (!is.null(.adj$jacComp$text)) {
    .adj$jacComp$text <- .piK(.adj$jacComp$text)
  }
  .txt <- .piK(.adj$text)
  .cores <- .optExprCores(ui)
  .modTxt <- .txt
  if (isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE))) {
    .modTxt <- tryCatch(
      rxode2::rxOptExpr(.modTxt, "Laplace adjoint model", parallel = .cores),
      error = function(e) .modTxt
    )
  }
  .param <- .uiGetThetaEtaParams(ui, TRUE)
  .param <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .param))
  .cmtPre <- ui$foceiCmtPreModel
  .mtime <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .mtimeLinesStr(.s)))
  .cmtPre <- .addPreModelLines(.cmtPre, ui$interpLinesStr, .mtime)
  .modTxt <- paste(c(.param, .cmtPre, .modTxt, .foceiToCmtLinesAndDvid(ui)), collapse = "\n")
  # the shared parameters in the solve pool's order, the weights LAST: they are set per subject in a private copy
  # of the subject's parameter vector (OdeSwapParScope)
  .modTxt <- .foceiPoolParamLine(.modTxt, .wNames)
  .augMod <- local({
    .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
    on.exit(options(.oO))
    .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
  })
  if (!identical(utils::tail(rxode2::rxModelVars(.augMod)$params, length(.wNames)), .wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .lhs <- rxode2::rxModelVars(.augMod)$lhs
  .adj$lap <- list(kap = match("rx_lkap_", .lhs) - 1L, hand = any(ui$predDfFocei$distribution == "LL"))
  if (isTRUE(split$facts$cens)) {
    .ic <- match(.outNames[-seq_len(.q + 2L)], .lhs)
    if (anyNA(.ic) || !identical(.ic, .ic[1L] + seq_along(.ic) - 1L)) {
      return(.foceiAnalyticNote("the censoring outputs of the adjoint model are not in order"))
    }
    .adj$lap$cens <- .ic[1L] - 1L
  }
  .P0 <- .P2[0L, , drop = FALSE]
  list(
    augMod = .augMod,
    dirs = .eta,
    ndir = length(.eta),
    fDirs = .eta,
    st = .st,
    P2 = .P2,
    P2r = .P0,
    hasRvar = FALSE,
    sigTh = integer(0),
    hasTrans = FALSE,
    cols = .foceiAnalyticCols(.eta, .eta, .P2, .P0, integer(0)),
    cores = .cores,
    key = .key,
    minimal = FALSE,
    adj = .adj,
    hs = NULL,
    text = .modTxt
  )
}

#' The equations of the sweep Hessian's tangent states as sums of products (the chain rule), for the model's text
#'
#' Only the derivatives F_v, F_vw, F_vwu of the model's own expressions (v a state or a direction) are differentiated
#' and written; each, and each sum several equations read, is one intermediate line.  With V_vd = dv/dd:
#'
#'     D_d F  = sum_v F_v V_vd                      (d1)
#'     D_kd F = sum_v (D_k F_v V_vd + F_v V_v,kd)   (d2)
#'     L F    = sum_v F_v sigma_v + sum_vw F_vw M_vw,  M_vw = sum_kl W_kl V_vk V_wl          (con)
#'     D_d LF = sum_v (L F_v V_vd + F_v D_d sigma_v + 2 sum_k D_k F_v sum_l W_kl V_v,ld)     (d3)
#' @param st,eta,dirs,wNames as in `.foceiLapSweepModel()`
#' @param state `function(x, d[, k])`: the name of the tangent of state x (or sigma's `rx_sg_x`) along d (and eta k;
#'   `d = NULL`: of sigma itself), `"0"` when it is no state
#' @return the four functions, `val` (the expression itself), and `lines()`: the intermediate lines they need, `ex` the
#'   model's expressions and their derivatives (their common subexpressions are still to be shared) and then `sum`
#' @noRd
.foceiLapChain <- function(st, eta, dirs, wNames, state) {
  .vars <- c(st, dirs)
  .acc <- new.env(parent = emptyenv()) # what the helpers below collect
  .acc$.raw <- .acc$.txt <- character(0)
  .kids <- new.env(parent = emptyenv())
  .let <- function(.t) {
    if (grepl("^([A-Za-z_][A-Za-z0-9_.]*|[0-9.]+)$", .t)) {
      return(.t)
    }
    if (!.t %in% .acc$.txt) {
      .acc$.txt <- c(.acc$.txt, .t)
    }
    sprintf("rx_tc_%d_", match(.t, .acc$.txt))
  }
  .ofModel <- function(.t) {
    .t <- .foceiUnbracket(.t)
    if (!.t %in% .acc$.raw) {
      .acc$.raw <- c(.acc$.raw, .t)
    }
    sprintf("rx_td_%d_", match(.t, .acc$.raw))
  }
  .sum <- function(.t) {
    .t <- unlist(.t)
    .t <- .t[.t != "0"]
    if (length(.t)) paste(.t, collapse = "+") else "0"
  }
  # the factors are read last to first and the first zero ends it: a derivative that meets a zero factor is no line
  .mul <- function(...) {
    .a <- character(0)
    for (.i in rev(seq_len(...length()))) {
      .f <- ...elt(.i)
      if (.f == "0") {
        return("0")
      }
      .a <- c(.f, .a)
    }
    .a <- .a[.a != "1"]
    if (length(.a)) paste0("(", .a, ")", collapse = "*") else "1"
  }
  # the nonzero derivatives of an expression: list(v, ex, t)
  .kid <- function(.ex, .v = .vars) {
    .key <- paste(as.character(.ex), collapse = "")
    .r <- .kids[[.key]]
    if (is.null(.r)) {
      .r <- list()
      for (.u in .vars) {
        .d <- symengine::D(.ex, symengine::S(.u)) # (rxFromSE() evaluates no call)
        .t <- rxode2::rxFromSE(.d)
        if (!.t %in% c("0", "0.0", "")) {
          .r[[.u]] <- list(v = .u, ex = .d, t = .t)
        }
      }
      .kids[[.key]] <- .r
    }
    .r[names(.r) %in% .v]
  }
  # the derivative's text, a line of the model unless a number
  .T <- function(.x) if (grepl("^[0-9.]+$", .x$t)) .x$t else .ofModel(.x$t)
  .V <- function(.v, .d) {
    if (.v %in% st) {
      state(.v, .d)
    } else if (.v == .d) {
      "1"
    } else {
      "0"
    }
  }
  .V2 <- function(.v, .k, .d) if (.v %in% st) state(.v, .d, .k) else "0"
  .VL <- function(.v, .d = NULL) {
    if (.v %in% st) state(paste0("rx_sg_", .v), .d) else "0"
  }
  .W <- function(.k, .l) {
    .a <- max(.k, .l)
    wNames[(.a * (.a - 1L)) %/% 2L + min(.k, .l)]
  }
  .q <- seq_along(eta)
  .WV <- function(.k, .g) .let(.sum(lapply(.q, function(.l) .mul(.W(.k, .l), .g(eta[.l])))))
  .M <- function(.v, .w) .let(.sum(lapply(.q, function(.k) .mul(.V(.v, eta[.k]), .WV(.k, function(.e) .V(.w, .e))))))
  .d1 <- function(.ex, .d) .sum(lapply(.kid(.ex), function(.x) .mul(.T(.x), .V(.x$v, .d))))
  .con <- function(.ex) {
    .sum(lapply(.kid(.ex), function(.x) {
      .i <- match(.x$v, .vars)
      c(
        .mul(.T(.x), .VL(.x$v)),
        vapply(
          .kid(.x$ex, .vars[.i:length(.vars)]),
          function(.y) {
            .mul(if (.y$v == .x$v) "1" else "2", .T(.y), .M(.x$v, .y$v))
          },
          ""
        )
      )
    }))
  }
  .d2 <- function(.ex, .k, .d) {
    .sum(lapply(.kid(.ex), function(.x) {
      .a <- .V(.x$v, .d)
      c(if (.a != "0") .mul(.let(.d1(.x$ex, .k)), .a), .mul(.T(.x), .V2(.x$v, .k, .d)))
    }))
  }
  .d3 <- function(.ex, .d) {
    .sum(lapply(.kid(.ex), function(.x) {
      .a <- .V(.x$v, .d)
      c(
        if (.a != "0") .mul(.let(.con(.x$ex)), .a),
        .mul(.T(.x), .VL(.x$v, .d)),
        if (.x$v %in% st) {
          vapply(
            .q,
            function(.k) {
              .mul("2", .let(.d1(.x$ex, eta[.k])), .WV(.k, function(.e) .V2(.x$v, .e, .d)))
            },
            ""
          )
        }
      )
    }))
  }
  list(
    d1 = .d1,
    d2 = .d2,
    con = .con,
    d3 = .d3,
    val = function(.ex) .ofModel(rxode2::rxFromSE(.ex)),
    lines = function() {
      .ln <- function(.p, .t) if (length(.t)) sprintf("rx_%s_%d_~%s", .p, seq_along(.t), .t) else character(0)
      list(ex = .ln("td", .acc$.raw), sum = .ln("tc", .acc$.txt))
    }
  )
}

#' The sweep Hessian's model of an ll() / est = "laplace" fit (`options(nlmixr2est.outerHessianSweep = TRUE)`)
#'
#' The contracted model E = (x, S, sigma) of the Laplace adjoint gradient with, as further states of the same
#' solve, the tangents of E along every direction (the etas and the thetas without a random effect): those of x
#' and S are the first- and second-order sensitivity states of the minimal FOCEI grid, those of sigma are
#' `rx__sens_rx_sg_<x>_BY_<dir>__`.  A direction neither the ODEs nor the initial values read (a residual parameter,
#' as a rule) has no tangent states, like the residual thetas of the FOCEI sweep: the outputs' direct derivatives carry
#' it.  The companion is the FOCEI sweep's (`.foceiHessianSweepBody()`) over E with
#' the outputs (L, a_k, kappa).  It is a model of its own (bundle entry `outerSweep`), whatever computes the gradient.
#' @param ui model UI
#' @param s the symengine model environment of `.foceiLapAugBuild()`
#' @param split `.foceiAdjointSplit(ui, dir, sweep = TRUE)`
#' @param key cache key
#' @param eLines the lines of E (base equations, dosing modifiers, eta sensitivities, sigma)
#' @param icL initial-condition lines of E
#' @param outs named outputs (L, a_k, kappa)
#' @param wNames the weight parameters
#' @param sgSe,icSe sigma's equations and initial values by state (symengine)
#' @param cSe the censored density's arguments (symengine), or `NULL`
#' @param jet `function(base, params, dirs)` building the companion as a list evaluated on jets, or `NULL`.  With it
#'   `outs` is the list of the expressions (L and, censored, the prediction and the variance), `sgSe` the model's own
#'   equations, and the text of the tangents and outputs is the chain rule's (`.foceiLapChain()`)
#' @return the model list, or `NULL` with the reason in `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapSweepModel <- function(ui, s, split, key, eLines, icL, outs, wNames, sgSe, icSe, cSe = NULL, jet = NULL) {
  .st <- rxode2::rxStateOde(s)
  .eta <- split$dirs
  .dirs <- c(.eta, split$adjTheta)
  .dose <- grep("^\\s*(f|alag|lag|rate|dur)\\(", eLines, value = TRUE)
  .reads <- function(.t, .d) any(grepl(paste0("(^|[^A-Za-z0-9_.])", .d, "($|[^A-Za-z0-9_.])"), .foceiUnbracket(.t)))
  if (any(vapply(.dirs, function(.d) .reads(.dose, .d), logical(1)))) {
    return(.foceiAnalyticNote(
      "a bioavailability, lag, rate or duration that reads an estimated direction is not covered"
    ))
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .sg <- paste0("rx_sg_", .st)
  # tangents of x and S: the thetas' first-order states and the eta x direction second-order states
  .sDirs <- .dirs[vapply(.dirs, function(.d) .reads(c(eLines, icL), .d), logical(1))]
  .sTh <- setdiff(.sDirs, .eta)
  .sEta <- intersect(.eta, .sDirs)
  .t1 <- if (length(.sTh)) as.character(.nmRxSens(s, .sTh)) else character(0)
  .t2 <- if (length(.sEta)) as.character(.nmRxSens(s, .sDirs, .sEta, symmetric = TRUE)) else character(0)
  .has <- sub(
    "^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$",
    "\\1",
    grep("^\\s*d/dt\\(", unlist(strsplit(c(.t1, .t2), "\n")), value = TRUE)
  )
  .first <- function(.x, .d) as.vector(outer(.x, .d, function(.a, .b) sprintf("rx__sens_%s_BY_%s__", .a, .b)))
  .has <- c(.has, .first(.st, .eta))
  .sgT <- expand.grid(x = .st, d = .sDirs, stringsAsFactors = FALSE)
  if (!is.null(jet)) {
    # sigma_x = sum_kl W_kl d2x/deta_k deta_l is zero, and no state, where no eta pair moves x; so is its tangent along
    # a direction that does not move x
    .moves <- function(...) any(setdiff(.sens(...), s$..sensZero) %in% .has)
    .on <- .st[vapply(.st, function(.x) any(outer(.eta, .eta, Vectorize(function(.k, .l) .moves(.x, .k, .l)))), NA)]
    .sgT <- .sgT[
      .sgT$x %in% .on & vapply(seq_len(nrow(.sgT)), function(.i) .moves(.sgT$x[.i], .sgT$d[.i]), NA),
      ,
      drop = FALSE
    ]
    .off <- sprintf("^\\s*(d/dt\\()?%s(\\(0)?\\)\\s*=", setdiff(.sg, paste0("rx_sg_", .on)))
    for (.o in .off) {
      eLines <- grep(.o, eLines, value = TRUE, invert = TRUE)
      icL <- grep(.o, icL, value = TRUE, invert = TRUE)
    }
    .sg <- paste0("rx_sg_", .on)
  }
  .sgT$n <- sprintf("rx__sens_rx_sg_%s_BY_%s__", .sgT$x, .sgT$d)
  .has <- c(.has, .sg, .sgT$n)
  .sym <- function(.n) {
    .n <- .n[.n %in% .has][1L]
    if (is.na(.n) || .n %in% s$..sensZero) symengine::S(0) else symengine::Symbol(.n)
  }
  .Dn <- function(.e, .v) symengine::D(.e, symengine::S(.v))
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  .icT <- function(.d) {
    .ic <- vapply(icSe[names(icSe) %in% .sgT$x[.sgT$d == .d]], function(.x) .toRx(.Dn(.x, .d)), "")
    sprintf("%s(0)=%s", .sens(paste0("rx_sg_", names(.ic)), .d), .ic)[.ic != "0"]
  }
  .ct <- character(0)
  .tmp <- character(0)
  if (is.null(jet)) {
    # the tangent of sigma along d: its equation differentiated along the tangents of (x, S, sigma) and d itself
    .tan <- function(.ex, .d) {
      .e <- .Dn(.ex, .d)
      for (.j in .st) {
        .e <- .e +
          .Dn(.ex, .j) * .sym(.sens(.j, .d)) +
          .Dn(.ex, paste0("rx_sg_", .j)) * .sym(.sens(paste0("rx_sg_", .j), .d))
        for (.k in .eta) {
          if (!(.sens(.j, .k) %in% s$..sensZero)) {
            .e <- .e + .Dn(.ex, .sens(.j, .k)) * .sym(c(.sens(.j, .d, .k), .sens(.j, .k, .d)))
          }
        }
      }
      .toRx(.e)
    }
    .t3 <- unlist(lapply(.sDirs, function(.d) {
      c(
        sprintf("d/dt(%s)=%s", .sens(.sg, .d), vapply(sgSe, .tan, "", .d)),
        .icT(.d)
      )
    }))
    .ct <- unlist(lapply(cSe, function(.g) vapply(.dirs, function(.d) .tan(.g, .d), "")))
  } else {
    .w <- .foceiLapChain(.st, .eta, .dirs, wNames, function(.x, .d, .k = NULL) {
      .toRx(.sym(if (is.null(.d)) .x else c(.sens(.x, .d, .k), .sens(.x, .k, .d))))
    })
    .acc <- new.env(parent = emptyenv()) # what the helpers below collect
    .acc$.all <- unlist(strsplit(c(eLines, .t1, .t2), "\n"))
    .set <- function(.n, .rhs) {
      .i <- which(startsWith(gsub(" ", "", .acc$.all, fixed = TRUE), paste0("d/dt(", .n, ")=")))
      if (length(.i) == 1L) .acc$.all[.i] <- paste0("d/dt(", .n, ")=", .rhs())
    }
    .t3 <- character(0)
    for (.x in .st) {
      .f <- sgSe[[.x]]
      .set(.x, function() .w$val(.f))
      .set(paste0("rx_sg_", .x), function() .w$con(.f))
      for (.d in .dirs) {
        .set(.sens(.x, .d), function() .w$d1(.f, .d))
        for (.k in .eta) {
          .set(.sens(.x, .d, .k), function() .w$d2(.f, .k, .d))
        }
      }
    }
    for (.d in .sDirs) {
      .x <- .sgT[.sgT$d == .d, , drop = FALSE]
      .t3 <- c(.t3, sprintf("d/dt(%s)=%s", .x$n, vapply(sgSe[.x$x], .w$d3, "", .d)), .icT(.d))
    }
    # outputs: per expression its value, eta derivatives and W-contraction (the censored density's two arguments
    # side by side)
    .of <- function(.ex, .nm) {
      .o <- c(
        lapply(.ex, .w$val),
        lapply(.ex, function(.e) vapply(.eta, function(.k) .w$d1(.e, .k), "")),
        lapply(.ex, .w$con)
      )
      stats::setNames(unlist(.o), .nm)
    }
    .ex <- outs
    outs <- .of(.ex[1L], c("rx_predf_", paste0("rx_f1_", .eta), "rx_lkap_"))
    if (length(.ex) > 1L) {
      .cx <- .ex[-1L]
      cSe <- .of(.cx, c("rx_cf_", "rx_cr_", paste0("rx_cf1_", .eta), paste0("rx_cr1_", .eta), "rx_ckf_", "rx_ckr_"))
      outs <- c(outs, cSe)
      .ct <- c(
        unlist(lapply(.cx, function(.e) vapply(.dirs, function(.d) .w$d1(.e, .d), ""))),
        unlist(lapply(.cx, function(.e) {
          lapply(.eta, function(.k) vapply(.dirs, function(.d) .w$d2(.e, .k, .d), ""))
        })),
        unlist(lapply(.cx, function(.e) vapply(.dirs, function(.d) .w$d3(.e, .d), "")))
      )
    }
    eLines <- .acc$.all
    .t1 <- .t2 <- character(0)
    .tmp <- .w$lines()
    if (isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE))) {
      .tmp$ex <- tryCatch(
        rxode2::rxOptExpr(paste(.tmp$ex, collapse = "\n"), "Laplace sweep model", parallel = .optExprCores(ui)),
        error = function(e) .tmp$ex
      )
    }
    .tmp <- unlist(.tmp)
  }
  .csL <- if (any(split$type == 2L)) sprintf("rx_cs_%d_=%s", which(split$type == 2L), split$scale[split$type == 2L])
  # a censored fit: the tangents of the censored density's arguments (their second derivatives in those arguments
  # are numbers of the observation, not of the model)
  .ctN <- as.vector(t(outer(seq_along(cSe), seq_along(.dirs), function(.j, .d) sprintf("rx_ct_%d_%d_", .j, .d))))
  .csL <- c(
    .csL,
    sprintf("%s=%s", .ctN, .ct)
  )
  # this model sizes the solve pool when it has the most states: the pool's output row must hold the widest model's
  .pad <- max(0L, nlmixr2global$foceiPoolNlhs - length(outs) - length(.csL))
  .csL <- c(.csL, sprintf("rx_pad_%d_=0", seq_len(.pad)))
  .body <- c(.tmp, eLines, .t1, .t2, .t3, icL, paste0(names(outs), "=", outs), .csL)
  .body <- .foceiUnbracket(paste(.body, collapse = "\n"))
  .hs <- tryCatch(
    .foceiHessianSweepBody(
      .body,
      .st,
      .dirs,
      .dirs,
      list(),
      integer(0),
      .foceiHessianSweepDoses(ui),
      extra = .sg,
      outs = names(outs),
      jet = if (!is.null(jet)) function(.b) jet(.b, rxode2::rxModelVars(.body)$params, .dirs)
    ),
    error = function(e) NULL
  )
  if (is.null(.hs)) {
    return(.foceiAnalyticNote("the sweep model's companion did not build"))
  }
  .modTxt <- .body
  if (is.null(jet) && isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE))) {
    .modTxt <- tryCatch(
      rxode2::rxOptExpr(.modTxt, "Laplace sweep model", parallel = .optExprCores(ui)),
      error = function(e) .modTxt
    )
  }
  .param <- .foceiUnbracket(.uiGetThetaEtaParams(ui, TRUE))
  .cmtPre <- .addPreModelLines(ui$foceiCmtPreModel, ui$interpLinesStr, .foceiUnbracket(.mtimeLinesStr(s)))
  .modTxt <- .foceiPoolParamLine(
    paste(c(.param, .cmtPre, .modTxt, .foceiToCmtLinesAndDvid(ui)), collapse = "\n"),
    wNames
  )
  .augMod <- local({
    .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
    on.exit(options(.oO))
    .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuterSweep", eventSens = "jump", ui = ui))
  })
  .mv <- rxode2::rxModelVars(.augMod)
  if (!identical(utils::tail(.mv$params, length(wNames)), wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .at <- function(.n) .mv$lhs[match(.n[1L], .mv$lhs) - 1L + seq_along(.n)]
  if (length(cSe) && !(identical(.at(names(cSe)), names(cSe)) && identical(.at(.ctN), .ctN))) {
    return(.foceiAnalyticNote("the censoring outputs of the sweep model are not in order"))
  }
  .P0 <- expand.grid(i = .eta, j = .eta, stringsAsFactors = FALSE)[0L, , drop = FALSE]
  list(
    augMod = .augMod,
    dirs = .eta,
    ndir = length(.eta),
    fDirs = .eta,
    st = .st,
    P2 = .P0,
    P2r = .P0,
    hasRvar = FALSE,
    sigTh = integer(0),
    hasTrans = FALSE,
    cols = .foceiAnalyticCols(.eta, .eta, .P0, .P0, integer(0)),
    key = key,
    hs = .hs,
    lap = list(
      kap = match("rx_lkap_", .mv$lhs) - 1L,
      cens = if (length(cSe)) match("rx_cf_", .mv$lhs) - 1L else -1L,
      ct = if (length(cSe)) match(.ctN[1L], .mv$lhs) - 1L else -1L,
      type = split$type,
      src = split$src,
      scale = ifelse(split$type == 2L, match(sprintf("rx_cs_%d_", seq_along(split$type)), .mv$lhs), 0L) - 1L
    ),
    text = .modTxt
  )
}

#' The sweep Hessian's model of an ll() / est = "laplace" fit, or `NULL` (FOCEI fits sweep their outer model)
#'
#' Built once with the fit's models (bundle entry `outerSweep`) when `.foceiHessianSweepPlan()` asks for it and
#' names no reason against it; a model-dependent refusal is said once.
#' @export
rxUiGet.foceiOuterSweep <- function(x, ...) {
  .ui <- x[[1]]
  .caller <- .analyticGradCaller(.ui)
  if (is.na(.caller)) {
    return(NULL)
  }
  if (!.foceiLLGradInScope(.ui, .caller)) {
    return(.foceiAdjointSweepModel(.ui, .caller))
  }
  .dir <- .foceiOuterDirsLL(.ui)
  .plan <- .foceiHessianSweepPlan(.ui, .caller, .dir)
  if (!.plan$ask) {
    return(NULL)
  }
  .am <- NULL
  if (is.null(.plan$why)) {
    .split <- .foceiAdjointSplit(.ui, .dir, sweep = TRUE)
    .am <- if (!is.null(.split)) .foceiLapAugModel(.ui, .dir, .split, sweep = TRUE)
    .plan$why <- if (is.null(.split)) {
      .foceiAdjointWhy$split
    } else if (is.null(.am)) {
      .foceiAnalyticWhy$detail
    } else if (is.null(.foceiHessianSweepSetup(.am))) {
      "the sweep model's companion did not load"
    }
    if (!is.null(.plan$why)) .am <- NULL
  }
  if (!is.null(.plan$why)) {
    .foceiHessianSweepSay(.ui, .plan$why, "the quasi-Newton approximation")
  }
  .am
}
attr(rxUiGet.foceiOuterSweep, "rstudio") <- emptyenv()

#' The sweep Hessian's model of an adjointGrad FOCE/FOCEI fit
#'
#' The adjoint gradient's model carries the eta directions only, so the sweep runs on the forward model of the
#' minimal second-order grid, in a slot of its own.  Built only when the fit asks for the Hessian
#' (`.foceiHessianSweepPlan()`) and the adjoint gradient is in use.
#' @param ui model UI
#' @param caller `.analyticGradCaller(ui)`
#' @return the model list, or `NULL` (the reason is said once)
#' @noRd
.foceiAdjointSweepModel <- function(ui, caller) {
  .dir <- .foceiOuterDirSet(ui, caller)
  .plan <- .foceiHessianSweepPlan(ui, caller)
  if (!.plan$ask || is.null(.dir) || is.null(.foceiAdjointSplit(ui, .dir))) {
    return(NULL)
  }
  .covScaled <- length(.dir$covScaled) > 0L
  .why <- .plan$why
  if (is.null(.why) && (.covScaled || as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L)) {
    .why <- "a covariate coefficient in closed form or adaptive quadrature is not covered with adjointGrad"
  }
  .am <- NULL
  if (is.null(.why)) {
    .am <- .foceiAnalyticAugModelDirs(ui, .dir$dirs, minimal = TRUE)
    .why <- if (is.null(.am) || is.null(.am$hs)) {
      "the sweep model did not build"
    } else if (is.null(.foceiHessianSweepSetup(.am))) {
      "the sweep model's companion did not load"
    }
  }
  if (!is.null(.why)) {
    .foceiHessianSweepSay(ui, .why, "the quasi-Newton approximation")
    return(NULL)
  }
  .am
}

#' The Laplace sweep model's part of the pooled gradient setup
#' @param fm the fit's model bundle, as loaded (reading `ui$foceiModel` here would load every model of the bundle
#'   again, and the last one loaded owns rxode2's event-sensitivity shape: with steady-state doses the inner
#'   solves then run under the sweep model's)
#' @return list for the C++ loader, or NULL
#' @noRd
.foceiLapSweepSetup <- function(fm) {
  if (!inherits(fm$outerSweep, "rxode2") || is.null(fm$outerSweepMeta)) {
    return(NULL)
  }
  .am <- c(list(augMod = fm$outerSweep, comp = fm$outerSweepComp), fm$outerSweepMeta)
  .hs <- .foceiHessianSweepSetup(.am)
  if (is.null(.hs)) {
    return(NULL)
  }
  c(
    .hs,
    list(
      lsCols = .vaeOuterCols(.am),
      lsKap = .am$lap$kap,
      lsCens = .am$lap$cens,
      lsCt = .am$lap$ct,
      lsType = .am$lap$type,
      lsSrc = .am$lap$src,
      lsScale = .am$lap$scale
    )
  )
}

#' The adjointGrad FOCE/FOCEI sweep model's part of the pooled gradient setup
#' @param fm the fit's model bundle, as loaded
#' @param ui model UI
#' @param sgK the kernel's sigma names
#' @return list for the C++ loader (`hsCols`, `hsSigCol` and the sweep tables), or NULL
#' @noRd
.foceiAdjointSweepSetup <- function(fm, ui, sgK) {
  if (!inherits(fm$outerSweep, "rxode2") || is.null(fm$outerSweepMeta)) {
    return(NULL)
  }
  .am <- c(list(augMod = fm$outerSweep, comp = fm$outerSweepComp), fm$outerSweepMeta)
  .hs <- .foceiHessianSweepSetup(.am)
  .sig <- match(ui$iniDf$ntheta[match(sgK, ui$iniDf$name)], .am$sigTh)
  .cols <- tryCatch(.vaeOuterCols(.am), error = function(e) NULL)
  if (is.null(.hs) || is.null(.cols) || anyNA(.sig)) {
    return(NULL)
  }
  c(.hs, list(hsCols = .cols, hsSigCol = as.integer(.sig)))
}
