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
    clamp = function(x) if (.llikClampLaplace(x$ui)) "a finite llikLow / llikHi with nAGQ = 1 is not covered",
    center = function(x) {
      .c <- rxode2::rxGetControl(x$ui, "agqCenter", "mode")[1L]
      if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) == 1L && !identical(.c, "mode")) {
        paste0("agqCenter = \"", .c, "\" with nAGQ = 1 is not covered")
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
    },
    # the sweep Hessian takes the mode-centred Laplace only
    agqSweep = function(x) {
      if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) > 1L) "adaptive quadrature (nAGQ > 1) is not covered"
    },
    # the sweep Hessian (in place of `censoring`): the censored normal or t density of the transformed (f, r), as the
    # forward gradient's kernel scores it; a row of an endpoint with no censored form stays uncensored
    censSweep = function(x) {
      if (isTRUE(x$facts$cens) && !.foceiLapCensOk(x$ui)) {
        "censored observations (CENS / LIMIT) need a Gaussian or t endpoint (one df)"
      }
    }
  ),
  text = list(
    delay = function(x) if (length(x$pastLines)) "delay() is not covered",
    doseMod = function(x) {
      # an eta in a dosing modifier moves the second-order state at the dose: rxode2 forms that jump for a modeled
      # duration or rate (.foceiAdjointDoseJumps(), which declines what the installed rxode2 does not form)
      .eta <- function(.fn) {
        any(grepl("(^|[^A-Za-z0-9_.])ETA(\\[|_)[0-9]+", x$dose[grepl(paste0("^\\s*(", .fn, ")\\("), x$dose)]))
      }
      if (.eta("f|alag|lag")) {
        return("an eta in a bioavailability or lag is not covered")
      }
      # (the window copies of the second-order jump are not built for steady-state records)
      if (.eta("rate|dur") && (isTRUE(x$facts$anySs) || isTRUE(x$facts$ss))) {
        "an eta in a modeled rate or duration with steady-state doses is not covered"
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

#' The checks of the Laplace decline table the sweep Hessian's model leaves out: it is evaluated at the objective's
#' modes (polished or not), serves trust's analytic Hessian itself, and covers censoring by `censSweep`
#' @noRd
.foceiLapSweepSkip <- c("trustHessian", "etaPolish", "censoring")

#' First reason of one stage of the Laplace decline table
#' @param stage `"control"` or `"text"`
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
.foceiLapAugModel <- function(ui, dir, split, plain = FALSE, sweep = FALSE) {
  .key <- tryCatch(
    paste0(
      if (plain) {
        "lapplain|"
      } else if (sweep) {
        "lapSweep|"
      } else {
        "lap|"
      },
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
  .res <- tryCatch(.foceiLapAugBuild(ui, dir, split, .key, plain, sweep), error = function(e) {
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
.foceiLapAugBuild <- function(ui, dir, split, .key, plain = FALSE, sweep = FALSE) {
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
    list(lines = character(0), dose = .dose, pastLines = .pastLines, facts = split$facts)
  )
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  rxode2::.rxJacobian(.s, c(.st, .eta, if (sweep) split$adjTheta))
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
  # the sweep differentiates its expressions (tangents), so it keeps the full second derivatives
  .conK <- function(.ex) {
    if (sweep) {
      .con(.ex, function(.p, .r) .g2n(.ex, .p, .r))
    } else {
      .conG(.ex)
    }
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
  .sgSe <- lapply(stats::setNames(.st, .st), function(.x) {
    .conK(symengine::S(get(paste0("rx__d_dt_", .x, "__"), .s)))
  })
  .sgOde <- paste0("d/dt(", .sg(.st), ")=", vapply(.sgSe, .toRx, ""))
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
    rx_lkap_ = .toRx(.conK(.pred))
  )
  .cSe <- NULL
  .cAux <- NULL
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
    # the transform and df columns are plain outputs: the sweep's tangent layout (.cSe) does not carry them
    .tbs <- vapply(
      c("rx_yj_", "rx_lambda_", "rx_low_", "rx_hi_", "rx_nu_"),
      function(.v) {
        .e <- get0(.v, envir = .s, inherits = FALSE)
        if (is.null(.e)) "0" else .toRx(symengine::S(.e))
      },
      ""
    )
    .cSe <- c(
      list(rx_cf_ = .pf, rx_cr_ = .rr),
      setNames(lapply(.eta, function(.p) .g1(.pf, .p)), paste0("rx_cf1_", .eta)),
      setNames(lapply(.eta, function(.p) .g1(.rr, .p)), paste0("rx_cr1_", .eta)),
      list(rx_ckf_ = .conK(.pf), rx_ckr_ = .conK(.rr))
    )
    .outs <- c(.outs, vapply(.cSe, .toRx, ""))
    # the adjoint's transform and df columns are plain outputs; the sweep carries them as `.cAux`
    if (!sweep) {
      .outs <- c(.outs, setNames(.tbs, c("rx_cyj_", "rx_clam_", "rx_clo_", "rx_chi_", "rx_cnu_")))
    }
    # the sweep of a transformed or t endpoint: each row's transform and df (values, not moving with a direction)
    if (sweep && .foceiLapCensAux(ui)) {
      .ex <- .foceiLapCensAuxExprs(ui, .s, c(.st, .eta, split$adjTheta, .foceiLapEstThetas(ui)))
      if (is.null(.ex)) {
        return(.foceiAnalyticNote("a censored endpoint's transform or t df that moves with a parameter is not covered"))
      }
      .cAux <- vapply(.ex, .toRx, "")
    }
  }
  if (sweep) {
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
      .cSe,
      .cAux
    ))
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

#' The sweep Hessian's model of an ll() / est = "laplace" fit (`options(nlmixr2est.outerHessianSweep = TRUE)`)
#'
#' The contracted model E = (x, S, sigma) of the Laplace adjoint gradient with, as further states of the same
#' solve, the tangents of E along every direction (the etas and the thetas without a random effect): those of x
#' and S are the first- and second-order sensitivity states of the minimal FOCEI grid, those of sigma are
#' `rx__sens_rx_sg_<x>_BY_<dir>__`.  The companion is the FOCEI sweep's (`.foceiHessianSweepBody()`) over E with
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
#' @param cAux the rows' endpoint code, transform and t df (`.foceiLapCensAuxExprs()`, as rxode2 text), or `NULL`
#'   when every endpoint is an untransformed Gaussian
#' @return the model list, or `NULL` with the reason in `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapSweepModel <- function(ui, s, split, key, eLines, icL, outs, wNames, sgSe, icSe, cSe = NULL, cAux = NULL) {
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
  # what the engine's pair rows get wrong (an event time that moves with a parameter, a lag or a modeled rate or
  # duration with additional or steady-state doses) is declined here as it is for the adjoint expansion
  for (.row in c("mtime", "lagSs", "lagAddl", "rateDur")) {
    .why <- .foceiAdjointTable$text[[.row]](
      list(dose = .foceiUnbracket(.dose), facts = split$facts, mtime = as.character(s$..mtime))
    )
    if (!is.null(.why)) {
      return(.foceiAnalyticNote(.why))
    }
  }
  .sens <- function(.x, ...) paste0("rx__sens_", .x, "_BY_", paste(c(...), collapse = "_BY_"), "__")
  .sg <- paste0("rx_sg_", .st)
  # tangents of x and S: the thetas' first-order states and the eta x direction second-order states
  .t1 <- if (length(split$adjTheta)) as.character(.nmRxSens(s, split$adjTheta)) else character(0)
  .t2 <- as.character(.nmRxSens(s, .dirs, .eta, symmetric = TRUE))
  # (their layouts' fingerprint lines are not this model's: see `.foceiLapAugBuild()`)
  .t1 <- grep("^rx__sensEvFp__", unlist(strsplit(.t1, "\n")), value = TRUE, invert = TRUE)
  .t2 <- grep("^rx__sensEvFp__", unlist(strsplit(.t2, "\n")), value = TRUE, invert = TRUE)
  .has <- sub(
    "^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$",
    "\\1",
    grep("^\\s*d/dt\\(", unlist(strsplit(c(.t1, .t2), "\n")), value = TRUE)
  )
  .has <- c(.has, as.vector(outer(.st, .eta, function(.a, .b) paste0("rx__sens_", .a, "_BY_", .b, "__"))))
  .sym <- function(.n) {
    .n <- .n[.n %in% .has][1L]
    if (is.na(.n) || .n %in% s$..sensZero) symengine::S(0) else symengine::Symbol(.n)
  }
  .Dn <- function(.e, .v) symengine::D(.e, symengine::S(.v))
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  # the tangent of sigma along d: its equation differentiated along the tangents of (x, S, sigma) and d itself
  .tan <- function(.ex, .d) {
    .e <- .Dn(.ex, .d)
    for (.j in .st) {
      .e <- .e +
        .Dn(.ex, .j) * .sym(.sens(.j, .d)) +
        .Dn(.ex, paste0("rx_sg_", .j)) * symengine::Symbol(.sens(paste0("rx_sg_", .j), .d))
      for (.k in .eta) {
        if (!(.sens(.j, .k) %in% s$..sensZero)) {
          .e <- .e + .Dn(.ex, .sens(.j, .k)) * .sym(c(.sens(.j, .d, .k), .sens(.j, .k, .d)))
        }
      }
    }
    .toRx(.e)
  }
  .t3 <- unlist(lapply(.dirs, function(.d) {
    .ic <- vapply(icSe, function(.x) .toRx(.Dn(.x, .d)), "")
    c(
      sprintf("d/dt(%s)=%s", .sens(.sg, .d), vapply(sgSe, .tan, "", .d)),
      sprintf("%s(0)=%s", .sens(paste0("rx_sg_", names(icSe)), .d), .ic)[.ic != "0"]
    )
  }))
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
  if (length(cAux)) {
    .csL <- c(.csL, paste0(names(cAux), "=", cAux))
  }
  # this model sizes the solve pool when it has the most states: the pool's output row must hold the widest model's
  .pad <- max(0L, nlmixr2global$foceiPoolNlhs - length(outs) - length(.csL))
  .csL <- c(.csL, sprintf("rx_pad_%d_=0", seq_len(.pad)))
  .body <- .foceiUnbracket(paste(c(eLines, .t1, .t2, .t3, icL, paste0(names(outs), "=", outs), .csL), collapse = "\n"))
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
      outs = names(outs)
    ),
    error = function(e) NULL
  )
  if (is.null(.hs)) {
    return(.foceiAnalyticNote("the sweep model's companion did not build"))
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
  if (
    length(cSe) &&
      !(identical(.at(names(cSe)), names(cSe)) &&
        identical(.at(.ctN), .ctN) &&
        (!length(cAux) || identical(.at(names(cAux)), names(cAux))))
  ) {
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
      aux = if (length(cAux)) match(names(cAux)[1L], .mv$lhs) - 1L else -1L,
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
      lsAux = if (is.null(.am$lap$aux)) -1L else .am$lap$aux,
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

#' The symbols of the estimated thetas (`THETA_<n>_`): a censored endpoint's transform or df that reads one moves
#' @param ui model UI
#' @return character
#' @noRd
.foceiLapEstThetas <- function(ui) {
  .ie <- ui$iniDf
  .n <- .ie$ntheta[!is.na(.ie$ntheta) & !.ie$fix]
  sprintf("THETA_%d_", .n)
}
