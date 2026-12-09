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
    censoring = function(x) {
      if (isTRUE(x$facts$cens)) {
        # the plain AGQ node model carries no censoring outputs
        if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) > 1L) {
          return("censored observations are not covered with nAGQ > 1")
        }
        .foceiLapAdjCensWhy(x$ui)
      }
    }
  ),
  text = list(
    delay = function(x) if (length(x$pastLines)) "delay() is not covered",
    doseMod = function(x) {
      # an eta in a dosing modifier moves the second-order state at the dose: rxode2 forms that jump
      # (.foceiAdjointDoseJumps(), which declines what the installed rxode2 does not form)
      .eta <- function(.fn) {
        any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", x$dose[grepl(paste0("^\\s*(", .fn, ")\\("), x$dose)]))
      }
      # the inner models must ignore the copies' records: they do with the jump event sensitivities only
      if (
        .eta("f|alag|lag|rate|dur") &&
          !is.null(x$ui) &&
          identical(as.character(rxode2::rxGetControl(x$ui, "eventSens", "jump")), "fd")
      ) {
        return("an eta in a dosing modifier with eventSens = \"fd\" is not covered")
      }
      # (the copies of the second-order jump are not built for steady-state records)
      if (.eta("f|alag|lag|rate|dur") && (isTRUE(x$facts$anySs) || isTRUE(x$facts$ss))) {
        return("an eta in a dosing modifier with steady-state doses is not covered")
      }
      # the bolus copies of the contracted states land in the inner Hessian model's second-order states unless rxode2
      # ignores them there
      if (.eta("f|alag|lag") && !.foceiAdjointDoseCaps()[["sens2DoseCopy"]]) {
        "an eta in a bioavailability or lag needs a newer rxode2"
      }
    },
    pkTime = function(x) {
      if (any(grepl("(?<![A-Za-z0-9_.])rx_time_pk(?![A-Za-z0-9_.])", x$lines, perl = TRUE))) {
        "time in a statement that reads no state is not covered"
      }
    }
  )
)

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
#' @return character(1) or `NULL`
#' @noRd
.foceiLapAdjDeclines <- function(stage, x) {
  for (.chk in .foceiLapAdjTable[[stage]]) {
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
.foceiLapAdjDecline <- function(x) .foceiLapAdjDeclines("control", x)


#' The second-order eta model of the log-density and its adjoint expansion
#'
#' @param ui model UI
#' @param dir direction set of the ll() route (`.foceiOuterDirsLL()`)
#' @param split `.foceiAdjointSplit()` of that direction set
#' @return the outer-model list `rxUiGet.foceiOuter()` returns, or `NULL` with the reason in
#'   `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapAugModel <- function(ui, dir, split, plain = FALSE) {
  .key <- tryCatch(
    paste0(
      if (plain) "lapplain|" else "lap|",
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
  .res <- tryCatch(.foceiLapAugBuild(ui, dir, split, .key, plain), error = function(e) {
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
.foceiLapAugBuild <- function(ui, dir, split, .key, plain = FALSE) {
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
    list(lines = character(0), dose = .dose, pastLines = .pastLines, facts = split$facts, ui = ui)
  )
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  rxode2::.rxJacobian(.s, c(.st, .eta))
  # the states, in the order of the inner Hessian model (its pool peers read this model's states by position)
  .s1 <- as.character(.nmRxSens(.s, .eta))
  # (the first-order layout's fingerprint line is not the augmented model's: rxode2() would refuse the adjoint states
  # and contracted states as "other d/dt()" and the fit would fall back to the forward route)
  .s1 <- paste(grep("^rx__sensEvFp__", unlist(strsplit(.s1, "\n")), value = TRUE, invert = TRUE), collapse = "\n")
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  .Dn <- function(.e, .v) symengine::D(symengine::S(.e), .foceiSEsym(.v))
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
  .adj <- if (plain) {
    # the states-only node model of an AGQ gradient: the base states, no tangents, no sigma, the output L alone
    .outsP <- c(rx_predf_ = .toRx(.pred))
    .foceiAdjointBody(
      paste(
        c(.baseOde, .dose, .s1, .icL[!grepl("rx__sens_|rx_sg_", .icL)], paste0(names(.outsP), "=", .outsP)),
        collapse = "\n"
      ),
      .st,
      .eta,
      .dose,
      .pastLines,
      split,
      outs = names(.outsP),
      plain = TRUE,
      mtime = as.character(.s$..mtime)
    )
  } else {
    .foceiAdjointBody(
      paste(c(.baseOde, .dose, .s1, .sgOde, .icL, paste0(names(.outs), "=", .outs)), collapse = "\n"),
      .st,
      .eta,
      .dose,
      .pastLines,
      split,
      outs = names(.outs),
      mtime = as.character(.s$..mtime),
      lap = list(weight = function(.k, .l) sprintf("rx_lw_%d_%d_", match(.k, .eta), match(.l, .eta)))
    )
  }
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
  .modTxt <- if (plain) {
    .foceiPoolParamLine(.modTxt, drop = .wNames)
  } else {
    .foceiPoolParamLine(.modTxt, .wNames)
  }
  .augMod <- .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
  if (!plain && !identical(utils::tail(rxode2::rxModelVars(.augMod)$params, length(.wNames)), .wNames)) {
    return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
  }
  .lhs <- rxode2::rxModelVars(.augMod)$lhs
  if (!plain) {
    .adj$lap <- list(kap = match("rx_lkap_", .lhs) - 1L)
  }
  if (!plain && isTRUE(split$facts$cens)) {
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
