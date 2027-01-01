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
    # the weights come from the exact inner Hessian: a conditional log-determinant is another objective
    det = function(x) .foceiAdjointTable$control$det(x),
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
    censoring = function(x) if (isTRUE(x$facts$cens)) .foceiLapAdjCensWhy(x$ui)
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

#' The checks that are the adjoint gradient's own: the sweep Hessian is formed at the objective's modes, polished or
#' not, and rxode2 has the rows of every dosing record and modifier (`.foceiHessianSweepJump()`)
#' @noRd
.foceiLapSweepSkip <- c("trustHessian", "etaPolish", "solver", "events", "steady", "ss2", "doseMod")

#' Why censored observations keep the Laplace adjoint off, or `NULL`
#'
#' A censored row of a Gaussian, t or cauchy endpoint (any transform) is scored by the censored normal or t density
#' on the transformed scale; the objective scores censored rows of the other ll() endpoints by their own density.
#' The censored t density is seeded for a constant nu only (`dt(5)` fixes it; `nu <- 5` estimates it).
#' @param ui model UI
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjCensWhy <- function(ui) {
  .ini <- ui$iniDf
  if (any(ui$predDfFocei$distribution == "t") && any(.ini$err %in% "t" & !.ini$fix)) {
    return("censored observations (CENS / LIMIT) of a t endpoint with an estimated nu are not covered")
  }
  NULL
}

#' First reason of one stage of the Laplace decline table
#' @param stage `"control"` or `"text"`
#' @param x the stage's input
#' @param skip names of checks left out (the sweep Hessian: `.foceiLapSweepSkip`)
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

#' The first control reason the Laplace sweep Hessian declines, or `NULL`
#'
#' The adjoint gradient's table without the rows about that gradient alone; the solver rule is the sweep's own
#' (`.foceiHessianSweepSolverWhy()`): the sweep solves its model itself, the adjoint reverses the fit's solve.  The
#' matrix is evaluated at the objective's modes, polished or not.
#' @param x list(ui, dir, facts)
#' @noRd
.foceiLapSweepDecline <- function(x) {
  .why <- .foceiHessianSweepSolverWhy(rxode2::rxGetControl(x$ui, "rxControl", rxode2::rxControl()))
  if (is.null(.why)) .foceiLapAdjDecline(x, skip = .foceiLapSweepSkip) else .why
}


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
  if (.modelDoseDependence(ui)$depends) {
    return(.foceiAnalyticNote("a dose the model gives whose amount or time depends on a parameter"))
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

#' The model text without its first-order layout's fingerprint lines
#'
#' They are not the augmented model's: rxode2() would refuse the adjoint states and contracted states as
#' "other d/dt()" and the fit would fall back to the forward route.
#' @param txt model text
#' @return its other lines
#' @noRd
.foceiDropSensFp <- function(txt) {
  grep("^rx__sensEvFp__", unlist(strsplit(as.character(txt), "\n")), value = TRUE, invert = TRUE)
}

#' The prediction of a censored row on the transformed scale (`NULL` without one)
#'
#' `rx_pred_f_` is the untransformed prediction; the endpoint's transform (rxTBS(), as `rx_pred_` writes it) puts
#' it on the scale of the transformed DV and LIMIT the censored density reads.
#' @param s symengine environment of the model
#' @return symengine expression or `NULL`
#' @noRd
.foceiLapCensPred <- function(s) {
  .pf <- get0("rx_pred_f_", envir = s, inherits = FALSE)
  if (is.null(.pf)) {
    return(NULL)
  }
  .pf <- symengine::S(.pf)
  .yj <- get0("rx_yj_", envir = s, inherits = FALSE)
  if (is.null(.yj) || isTRUE(tryCatch(as.numeric(.yj) %% 10 == 2, error = function(e) FALSE))) {
    # untransformed
    return(.pf)
  }
  .arg <- lapply(c("rx_lambda_", "rx_yj_", "rx_low_", "rx_hi_"), function(.v) symengine::S(get(.v, envir = s)))
  do.call(symengine::Function("rxTBS"), c(list(.pf), .arg))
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
  .s <- .foceiWithLlik(.foceiLoadPruneSens(list(ui), linCmtLag = TRUE))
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
  .why <- .foceiLapAdjDeclines(
    "text",
    list(lines = character(0), dose = .dose, pastLines = .pastLines),
    if (sweep) .foceiLapSweepSkip else character(0)
  )
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  rxode2::.rxJacobian(.s, c(.st, .eta, if (sweep) split$adjTheta))
  # the states, in the order of the inner Hessian model (its pool peers read this model's states by position)
  .s1 <- paste(.foceiDropSensFp(.nmRxSens(.s, .eta)), collapse = "\n")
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
  # .con(.ex, .g2n) on shared factors V = S W and Q = S V' (one node each, so the shared text holds them once):
  #   e_x sigma + sum_kl W_kl e_(eta_k eta_l) + 2 sum_jk e_(eta_k x_j) V_jk + sum_ij e_(x_i x_j) Q_ij (W symmetric)
  .wSym <- function(.k, .l) symengine::Symbol(sprintf("rx_lw_%d_%d_", min(.k, .l), max(.k, .l)))
  .vMat <- lapply(.st, function(.j) {
    lapply(seq_len(.q), function(.k) {
      .e <- symengine::S(0)
      for (.l in seq_len(.q)) {
        .e <- .e + .wSym(.k, .l) * .sym1(.j, .eta[.l])
      }
      .e
    })
  })
  .conG <- function(.ex) {
    .e <- symengine::S(0)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * symengine::Symbol(.sg(.j))
    }
    .d1 <- lapply(.eta, function(.p) .Dn(.ex, .p))
    for (.i in seq_along(.wNames)) {
      .t <- .Dn(.d1[[.wK[.i]]], .eta[.wL[.i]])
      .e <- .e + (if (.wK[.i] == .wL[.i]) 1L else 2L) * symengine::Symbol(.wNames[.i]) * .t
    }
    for (.a in seq_along(.st)) {
      .dx <- .Dn(.ex, .st[.a])
      for (.k in seq_len(.q)) {
        .e <- .e + 2L * .Dn(.d1[[.k]], .st[.a]) * .vMat[[.a]][[.k]]
      }
      for (.b in .a:length(.st)) {
        .h <- .Dn(.dx, .st[.b])
        .qab <- symengine::S(0)
        for (.k in seq_len(.q)) {
          .qab <- .qab + .sym1(.st[.a], .eta[.k]) * .vMat[[.b]][[.k]]
        }
        .e <- .e + (if (.a == .b) 1L else 2L) * .h * .qab
      }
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
    .e <- .toRx(.con(symengine::S(0), function(.p, .r) .Dn(.Dn(.ic, .p), .r)))
    if (!identical(.e, "0")) {
      .icL <- c(.icL, paste0(.sg(.x), "(0)=", .e))
    }
  }
  .sgOde <- vapply(
    .st,
    function(.x) {
      .f <- symengine::S(get(paste0("rx__d_dt_", .x, "__"), .s))
      paste0("d/dt(", .sg(.x), ")=", .toRx(.conG(.f)))
    },
    ""
  )
  .baseOde <- vapply(
    .st,
    function(.x) paste0("d/dt(", .x, ")=", .toRx(get(paste0("rx__d_dt_", .x, "__"), .s))),
    ""
  )
  # outputs: L, a_k, kappa; the expansion, the reversal check's map and the companion as the FOCEI route has them
  .P2 <- expand.grid(i = .eta, j = .eta, stringsAsFactors = FALSE)[0L, , drop = FALSE]
  .outs <- c(
    rx_predf_ = .toRx(.pred),
    setNames(vapply(.eta, function(.p) .toRx(.g1(.pred, .p)), ""), paste0("rx_f1_", .eta)),
    rx_lkap_ = .toRx(.conG(.pred))
  )
  .cSe <- NULL
  if (isTRUE(split$facts$cens)) {
    # censored observations: the transformed prediction, the variance, their eta derivatives and their
    # W-contractions (the censored density's arguments) are outputs too, then the row's transform, which the
    # censored density applies to DV and LIMIT, and the t degrees of freedom.  A row with no positive variance (an
    # endpoint without one, as ll()) is scored by its own density, as the objective scores it.
    .pf <- .foceiLapCensPred(.s)
    .rr <- get0("rx_r_", envir = .s, inherits = FALSE)
    if (is.null(.pf) || is.null(.rr)) {
      .pf <- .rr <- symengine::S(0)
    }
    .rr <- symengine::S(.rr)
    .nu <- get0("rx_nu_", envir = .s, inherits = FALSE)
    if (!is.null(.nu) && any(.rxFoceiCarryFreeSyms(symengine::S(.nu)) %in% c(.eta, split$adjTheta))) {
      return(.foceiAnalyticNote("censored observations of a t endpoint with an estimated nu are not covered"))
    }
    if (sweep) {
      # the sweep model's censoring outputs (the layout its C++ reads: lsCens, lsCt)
      .cSe <- c(
        list(rx_cf_ = .pf, rx_cr_ = .rr),
        setNames(lapply(.eta, function(.p) .g1(.pf, .p)), paste0("rx_cf1_", .eta)),
        setNames(lapply(.eta, function(.p) .g1(.rr, .p)), paste0("rx_cr1_", .eta)),
        list(
          rx_ckf_ = .conG(.pf),
          rx_ckr_ = .conG(.rr)
        )
      )
      .outs <- c(.outs, vapply(.cSe, .toRx, ""))
    } else {
      .tbs <- vapply(
        c("rx_yj_", "rx_lambda_", "rx_low_", "rx_hi_", "rx_nu_"),
        function(.v) {
          .e <- get0(.v, envir = .s, inherits = FALSE)
          if (is.null(.e)) "0" else .toRx(symengine::S(.e))
        },
        ""
      )
      .outs <- c(
        .outs,
        rx_cf_ = .toRx(.pf),
        rx_cr_ = .toRx(.rr),
        setNames(vapply(.eta, function(.p) .toRx(.g1(.pf, .p)), ""), paste0("rx_cf1_", .eta)),
        setNames(vapply(.eta, function(.p) .toRx(.g1(.rr, .p)), ""), paste0("rx_cr1_", .eta)),
        rx_ckf_ = .toRx(.conG(.pf)),
        rx_ckr_ = .toRx(.conG(.rr)),
        setNames(.tbs, c("rx_cyj_", "rx_clam_", "rx_clo_", "rx_chi_", "rx_cnu_"))
      )
    }
  }
  if (sweep) {
    return(.foceiLapSweepModel(
      ui,
      .s,
      split,
      .key,
      c(.baseOde, .dose, .s1),
      .sgOde,
      .icL,
      .outs,
      .wNames,
      .pred,
      .cSe
    ))
  }
  .adj <- .foceiAdjointBody(
    paste(c(.baseOde, .dose, .s1, .sgOde, .icL, paste0(names(.outs), "=", .outs)), collapse = "\n"),
    mtime = as.character(.s$..mtime),
    .st,
    .eta,
    .dose,
    .pastLines,
    split,
    outs = names(.outs)
  )
  if (is.character(.adj)) {
    return(.foceiAnalyticNote(.adj))
  }
  # (a closed-form density reads `pi` as a parameter the second-order inner model does not have: the constant)
  .piK <- function(.t) gsub("(?<![A-Za-z0-9_.])pi(?![A-Za-z0-9_.(])", "M_PI", .t, perl = TRUE)
  .adj$jacComp$text <- .piK(.adj$jacComp$text)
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
  .augMod <- .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
  if (!identical(utils::tail(rxode2::rxModelVars(.augMod)$params, length(.wNames)), .wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .lhs <- rxode2::rxModelVars(.augMod)$lhs
  .adj$lap <- list(kap = match("rx_lkap_", .lhs) - 1L)
  if (isTRUE(split$facts$cens)) {
    .ic <- match(names(.outs)[-seq_len(.q + 2L)], .lhs)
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

#' The contracted states sigma = sum_kl W_kl x_kl of the sweep model from the second-order states of its solve
#'
#' The solve moves those at every dosing record, so what reads sigma reads their sum, `rx_sv_<state>_`.  The state
#' `rx_sg_<state>` stays: the engine takes sigma's rate from the solve where a direction moves a dose, and its value in
#' the intervals of a steady state that no eta moves.  It is the sum of the states' rates and what its own distance
#' from the sum adds (no dose moves it): the equation of sigma, with no other derivative than the Jacobian.
#' @param t2 the lines of the second-order tangent states
#' @param st,eta the model states and the eta directions
#' @param wNames the weights W_kl (k <= l, l outer)
#' @param jac function(x, j): the derivative of the rate of state x by state j, as text
#' @return the lines (the rates as variables, the sums, sigma, then `t2` with those rates)
#' @noRd
.foceiLapSweepSigma <- function(t2, st, eta, wNames, jac) {
  .re <- "^\\s*d/dt\\(\\s*([^) ]+)\\s*\\)\\s*=(.*)$"
  .i <- grep(.re, t2)
  .nm <- sub(.re, "\\1", t2[.i])
  .v <- sprintf("rx_d2_%d_", seq_along(.i))
  # (no second-order state at all, when every one of them is structurally zero)
  .def <- paste0(.v, rep("~", length(.i)), sub(.re, "\\2", t2[.i]))
  t2[.i] <- sprintf("d/dt(%s)=%s", .nm, .v)
  .q <- length(eta)
  .k <- eta[sequence(seq_len(.q))]
  .l <- eta[rep(seq_len(.q), seq_len(.q))]
  # the weighted sum of `what` over the second-order states of x
  .sum <- function(.x, what) {
    .n <- function(.a, .b) paste0("rx__sens_", .x, "_BY_", .a, "_BY_", .b, "__")
    .at <- match(.n(.k, .l), .nm)
    .at <- ifelse(is.na(.at), match(.n(.l, .k), .nm), .at)
    .t <- sprintf("%s%s*%s", ifelse(.k == .l, "", "2*"), wNames, what[.at])[!is.na(.at)]
    if (length(.t)) paste(.t, collapse = "+") else "0"
  }
  .sv <- vapply(st, function(.x) sprintf("rx_sv_%s_~%s", .x, .sum(.x, .nm)), "")
  .sg <- vapply(
    st,
    function(.x) {
      .j <- vapply(st, function(.y) jac(.x, .y), "")
      .d <- sprintf("+(%s)*(rx_sg_%s-rx_sv_%s_)", .j, st, st)[.j != "0"]
      paste0("d/dt(rx_sg_", .x, ")=", .sum(.x, .v), paste(.d, collapse = ""))
    },
    ""
  )
  c(.def, unname(.sv), unname(.sg), t2)
}

#' Why a lag time that moves with a direction keeps the model off the Laplace sweep, or `NULL`
#'
#' The pair rows do not carry the move of `tad()`, `tlast()`, ... in the outputs.  A covariate in an equation makes
#' rxode2 write that model's `dLagJac` covariate block, whose buffer it sizes by the pool model's parameters: this
#' model has more (the weights), so the write runs past the buffer.
#' @param eLines the base equations, dosing modifiers and eta sensitivities
#' @param outs the outputs, as text
#' @param dirs the directions
#' @param covs the model's covariates
#' @return character(1) or `NULL`
#' @noRd
.foceiLapSweepLagWhy <- function(eLines, outs, dirs, covs) {
  .l <- .foceiUnbracket(unlist(strsplit(eLines, "\n", fixed = TRUE)))
  .lag <- grep("^\\s*(alag|lag)\\(", .l, value = TRUE)
  .reads <- function(.txt, .syms) any(vapply(.syms, function(.v) any(.foceiReads(.txt, .v)), logical(1)))
  if (!.reads(.lag, dirs)) {
    return(NULL)
  }
  if (.reads(outs, "(tad|tafd|tlast|tfirst)0?")) {
    return("a prediction that reads the time since a dose whose lag time moves with a parameter is not covered")
  }
  if (.reads(grep("^\\s*d/dt\\(", .l, value = TRUE), gsub(".", "\\.", covs, fixed = TRUE))) {
    return("an equation that reads a covariate beside a lag time that moves with a parameter is not covered")
  }
  NULL
}

#' The sweep Hessian's model of an ll() / est = "laplace" fit (`options(nlmixr2est.outerHessianSweep = TRUE)`)
#'
#' The forward model of the FOCEI sweep: the model states x, their tangents S along every direction (the etas and the
#' thetas without a random effect) and the second-order states of the minimal grid; the outputs read
#' sigma = sum_kl W_kl x_kl from those (`.foceiLapSweepSigma()`).  The companion is the FOCEI sweep's
#' (`.foceiHessianSweepBody()`) over (x, S, sigma) with the outputs (L, a_k, kappa) and, without pair rows, dL/dtheta
#' for the thetas: the costates of these sets stand for the tangents of sigma, which no solve carries.  It is a model
#' of its own (bundle entry `outerSweep`), whatever computes the gradient.
#' @param ui model UI
#' @param s the symengine model environment of `.foceiLapAugBuild()`
#' @param split `.foceiAdjointSplit(ui, dir, sweep = TRUE)`
#' @param key cache key
#' @param eLines the base equations, dosing modifiers and eta sensitivities
#' @param sgOde sigma's equations over (x, S, sigma) (the companion's)
#' @param icL initial-condition lines
#' @param outs named outputs (L, a_k, kappa)
#' @param wNames the weight parameters
#' @param pred L (symengine)
#' @param cSe a censored fit's further outputs (symengine)
#' @return the model list, or `NULL` with the reason in `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapSweepModel <- function(ui, s, split, key, eLines, sgOde, icL, outs, wNames, pred, cSe = NULL) {
  .st <- rxode2::rxStateOde(s)
  .eta <- split$dirs
  .dirs <- c(.eta, split$adjTheta)
  .dose <- .foceiUnbracket(grep("^\\s*(f|alag|lag|rate|dur)\\(", eLines, value = TRUE))
  .doseDir <- any(vapply(.dirs, function(.d) any(.foceiReads(.dose, .d)), logical(1)))
  .mt <- as.character(s$..mtime)
  # (the outputs may read the time with nonmem = TRUE: they are read at observation records, where the record time is t)
  .why <- .foceiHessianSweepTimeWhy(ui, .foceiUnbracket(paste(eLines, collapse = "\n")), .mt)
  if (is.null(.why)) {
    .why <- .foceiLapSweepLagWhy(eLines, outs, .dirs, ui$allCovs)
  }
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .sg <- paste0("rx_sg_", .st)
  # tangents of x and S: the thetas' first-order states and the eta x direction second-order states
  .t1 <- if (length(split$adjTheta)) .foceiDropSensFp(.nmRxSens(s, split$adjTheta)) else character(0)
  .t2 <- .foceiDropSensFp(.nmRxSens(s, .dirs, .eta, symmetric = TRUE))
  .has <- sub(
    "^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$",
    "\\1",
    grep("^\\s*d/dt\\(", c(.t1, .t2), value = TRUE)
  )
  .has <- c(.has, as.vector(outer(.st, .eta, function(.a, .b) paste0("rx__sens_", .a, "_BY_", .b, "__"))))
  .sym <- function(.n) {
    .n <- .n[.n %in% .has][1L]
    if (is.na(.n) || .n %in% s$..sensZero) symengine::S(0) else symengine::Symbol(.n)
  }
  .Dn <- function(.e, .v) symengine::D(.e, symengine::S(.v))
  # an output of (x, S, sigma) differentiated along the tangents of (x, S) and d itself (sigma's tangent is not in the
  # solve: its part comes from the sets of the directions)
  .tan <- function(.ex, .d) {
    .e <- .Dn(.ex, .d)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sym(.sens(.j, .d))
      for (.k in .eta) {
        if (!(.sens(.j, .k) %in% s$..sensZero)) {
          .e <- .e + .Dn(.ex, .sens(.j, .k)) * .sym(c(.sens(.j, .d, .k), .sens(.j, .k, .d)))
        }
      }
    }
    rxode2::rxFromSE(.e)
  }
  .csL <- if (any(split$type == 2L)) sprintf("rx_cs_%d_=%s", which(split$type == 2L), split$scale[split$type == 2L])
  # a censored fit: the tangents of the censored density's arguments (their second derivatives in those arguments
  # are numbers of the observation, not of the model)
  .ctN <- as.vector(t(outer(seq_along(cSe), seq_along(.dirs), function(.j, .d) sprintf("rx_ct_%d_%d_", .j, .d))))
  .csL <- c(
    .csL,
    sprintf("%s=%s", .ctN, unlist(lapply(cSe, function(.g) vapply(.dirs, function(.d) .tan(.g, .d), ""))))[
      seq_along(.ctN)
    ]
  )
  # this model sizes the solve pool when it has the most states: the pool's output row must hold the widest model's
  .pad <- max(0L, nlmixr2global$foceiPoolNlhs - length(outs) - length(.csL))
  .csL <- c(.csL, sprintf("rx_pad_%d_=0", seq_len(.pad)))
  .read <- c(paste0(names(outs), "=", outs), .csL)
  .tail <- c(icL, .read)
  .text <- function(...) .foceiUnbracket(paste(unlist(strsplit(c(...), "\n", fixed = TRUE)), collapse = "\n"))
  for (.x in .st) {
    .re <- paste0("(?<![A-Za-z0-9_.])rx_sg_", .x, "(?![A-Za-z0-9_.])")
    .read <- gsub(.re, paste0("rx_sv_", .x, "_"), .read, perl = TRUE)
  }
  .f <- lapply(stats::setNames(nm = .st), function(.x) symengine::S(get(paste0("rx__d_dt_", .x, "__"), s)))
  .jac <- function(.x, .y) {
    .e <- .Dn(.f[[.x]], .y)
    rxode2::rxFromSE(.e)
  }
  .body <- .text(eLines, .t1, .foceiLapSweepSigma(.t2, .st, .eta, wNames, .jac), icL, .read)
  .hs <- tryCatch(
    .foceiHessianSweepBody(
      .text(eLines, .t1, sgOde, .tail),
      .st,
      .dirs,
      .dirs,
      list(),
      integer(0),
      .foceiHessianSweepDoses(ui),
      tans = .dirs,
      extra = .sg,
      outs = names(outs),
      # dL/dtheta; a censored fit: also df/dtheta, then dr/dtheta
      outs1 = as.character(unlist(lapply(
        c(list(pred), cSe[c("rx_cf_", "rx_cr_")[seq_len(2L * (length(cSe) > 0L))]]),
        function(.g) {
          vapply(split$adjTheta, function(.d) .tan(.g, .d), "")
        }
      ))),
      mtime = .mt
    ),
    error = function(e) NULL
  )
  if (is.null(.hs)) {
    return(.foceiAnalyticNote(.foceiHessianSweepOpen))
  }
  .modTxt <- .body
  if (isTRUE(rxode2::rxGetControl(ui, "optExpression", TRUE))) {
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
  .augMod <- .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuterSweep", eventSens = "jump", ui = ui))
  .mv <- rxode2::rxModelVars(.augMod)
  if (!identical(utils::tail(.mv$params, length(wNames)), wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .at <- function(.n) .mv$lhs[match(.n[1L], .mv$lhs) - 1L + seq_along(.n)]
  if (length(cSe) && !(identical(.at(names(cSe)), names(cSe)) && identical(.at(.ctN), .ctN))) {
    return(.foceiAnalyticNote("the censoring outputs of the sweep model are not in order"))
  }
  # (rxode2's event jumps address the tangents of x)
  if (.doseDir && !identical(as.integer(.augMod$eventSensInfo$map$nState), length(.st))) {
    return(.foceiAnalyticNote("the sweep model of a modeled dose quantity has an unexpected event layout"))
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
      lsKap = match("rx_lkap_", .mv$lhs) - 1L,
      lsCens = if (length(cSe)) match("rx_cf_", .mv$lhs) - 1L else -1L,
      lsCt = if (length(cSe)) match(.ctN[1L], .mv$lhs) - 1L else -1L,
      lsType = split$type,
      lsSrc = split$src,
      lsScale = ifelse(split$type == 2L, match(sprintf("rx_cs_%d_", seq_along(split$type)), .mv$lhs), 0L) - 1L
    ),
    text = .modTxt
  )
}

#' The sweep Hessian's own model, or `NULL` (the sweep runs on the gradient's model, or not at all)
#'
#' An ll() / est = "laplace" fit sweeps the contracted model of its own.  The adjoint gradient's model of a FOCE /
#' FOCEI fit carries the eta directions only, so its sweep runs on the forward model of the minimal second-order grid.
#' Built once with the fit's models (bundle entry `outerSweep`) when `.foceiHessianSweepPlan()` asks for it and
#' names no reason against it; a refusal is said once.
#' @export
rxUiGet.foceiOuterSweep <- function(x, ..., noGradient = NULL) {
  .ui <- x[[1]]
  .caller <- .analyticGradCaller(.ui)
  if (is.na(.caller)) {
    return(NULL)
  }
  .ll <- .foceiLLGradInScope(.ui, .caller)
  .dir <- if (.ll) .foceiOuterDirsLL(.ui) else .foceiOuterDirSet(.ui, .caller)
  .plan <- .foceiHessianSweepPlan(.ui, .caller, if (.ll) .dir)
  if (!.plan$ask || (!.ll && (is.null(.dir) || is.null(.foceiAdjointSplit(.ui, .dir))))) {
    return(NULL)
  }
  .why <- .plan$why
  .am <- .split <- NULL
  if (is.null(.why) && .ll) {
    .split <- .foceiAdjointSplit(.ui, .dir, sweep = TRUE)
    .why <- if (is.null(.split)) .foceiAdjointWhy$split
  } else if (is.null(.why) && (length(.dir$covScaled) > 0L || as.integer(rxode2::rxGetControl(.ui, "nAGQ", 1L)) > 1L)) {
    .why <- "a covariate coefficient in closed form or adaptive quadrature is not covered with adjointGrad"
  }
  if (is.null(.why) && (!.ll || !is.null(.split))) {
    .am <- if (.ll) {
      .foceiLapAugModel(.ui, .dir, .split, sweep = TRUE)
    } else {
      .foceiAnalyticAugModelDirs(.ui, .dir$dirs, minimal = TRUE)
    }
    .why <- if (is.null(.am$hs)) {
      if (.ll) {
        .foceiAnalyticWhy$detail
      } else if (is.null(.am)) {
        "the sweep model did not build"
      } else {
        .foceiHessianSweepNoHs(.am)
      }
    } else if (is.null(.foceiHessianSweepSetup(.am))) {
      "the sweep model's companion did not load"
    }
  }
  # the sweep is taken with the analytic gradient: a model it covers has no matrix without one
  if (is.null(.why) && !is.null(noGradient)) {
    .why <- paste("the analytic outer gradient's model did not build:", .foceiAnalyticOneLine(noGradient))
  }
  if (!is.null(.why)) {
    .foceiHessianSweepSay(.ui, .why, "the quasi-Newton approximation")
    return(NULL)
  }
  .am
}
attr(rxUiGet.foceiOuterSweep, "rstudio") <- emptyenv()

#' The part of the pooled gradient setup of a sweep model of its own (`rxUiGet.foceiOuterSweep()`)
#' @param fm the fit's model bundle, as loaded (reading `ui$foceiModel` here would load every model of the bundle
#'   again, and the last one loaded owns rxode2's event-sensitivity shape: with steady-state doses the inner
#'   solves then run under the sweep model's)
#' @param ui model UI
#' @param sgK the kernel's sigma names
#' @return list for the C++ loader (the sweep tables, `hsCols`, and `hsSigCol` or the ll() fit's columns), or NULL
#' @noRd
.foceiSweepOwnSetup <- function(fm, ui, sgK) {
  if (!inherits(fm$outerSweep, "rxode2") || is.null(fm$outerSweepMeta)) {
    return(NULL)
  }
  .am <- c(list(augMod = fm$outerSweep, comp = fm$outerSweepComp), fm$outerSweepMeta)
  .hs <- .foceiHessianSweepSetup(.am)
  .sig <- match(ui$iniDf$ntheta[match(sgK, ui$iniDf$name)], .am$sigTh)
  if (is.null(.hs) || (is.null(.am$lap) && anyNA(.sig))) {
    return(NULL)
  }
  c(.hs, list(hsCols = .vaeOuterCols(.am)), if (is.null(.am$lap)) list(hsSigCol = as.integer(.sig)) else .am$lap)
}
