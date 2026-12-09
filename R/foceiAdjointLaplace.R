#' The Laplace adjoint gradient (`adjointGrad = TRUE` on an ll() / est = "laplace" fit)
#'
#' The exact Laplace objective needs the gradient of log det of the inner Hessian.  The log-density of an
#' observation is the model output L (the seeds of the manuscript's construction are the numbers
#' c = 1, c' = c'' = 0), the adjoint model is the second-order eta model of the inner Hessian
#' (x, S = dx/deta, d2x/deta2: the states of `innerHess2`, which is why it can share the solve pool with it)
#' with the outputs (L, a_k = dL/deta_k, A_kl = d2L/deta_k deta_l).  One solve per subject gives H; the first
#' sweep callback forms W = -H^-1 / 2 and seeds the contracted log-determinant (W on A), the score (1 on L) and
#' the rows of H (1 on a_l); one backward sweep gives every quadrature.  This file builds the model and its
#' decline table; the assembly is in `inner.cpp` (`lapAdj*`).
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
    censoring = function(x) {
      if (isTRUE(x$facts$cens)) "censored observations (CENS / LIMIT) are not covered"
    }
  ),
  text = list(
    delay = function(x) if (length(x$pastLines)) "delay() is not covered",
    doseMod = function(x) {
      if (length(x$doseVars)) "a modeled bioavailability, lag, rate or duration is not covered"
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
.foceiLapAugModel <- function(ui, dir, split) {
  .key <- tryCatch(
    paste0(
      if (.foceiLapAdjFull()) "lap|" else "lapE|",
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
  .res <- tryCatch(.foceiLapAugBuild(ui, dir, split, .key), error = function(e) {
    .foceiAnalyticNote(conditionMessage(e))
  })
  if (!is.null(.key) && !is.null(.res)) {
    assign(.key, .res, envir = .foceiAnalyticAugCache)
  }
  .res
}

#' Internal switch: `options(nlmixr2est.lapAdjFull = TRUE)` keeps the full second-order eta block
#' (x, S, d2x/deta2) as the adjoint model instead of the contracted one (x, S, sigma)
#' @noRd
.foceiLapAdjFull <- function() isTRUE(getOption("nlmixr2est.lapAdjFull", FALSE))

#' Names of the weight parameters W_kl (k <= l, l outer) of the contracted model
#' @param q number of etas
#' @noRd
.foceiLapWNames <- function(q) {
  unlist(lapply(seq_len(q), function(.l) paste0("rx_lw_", seq_len(.l), "_", .l, "_")))
}

# one build of the model; see .foceiLapAugModel
.foceiLapAugBuild <- function(ui, dir, split, .key) {
  .full <- .foceiLapAdjFull()
  .s <- .foceiWithLlik(ui$loadPruneSens)
  .st <- rxode2::rxStateOde(.s)
  .eta <- split$dirs
  .q <- length(.eta)
  if (.q < 1L || length(.st) < 1L) {
    return(.foceiAnalyticNote("a model without states or etas is not covered"))
  }
  .dosVars <- .foceiAnalyticDoseVars(.s)
  .pastLines <- .s$..pastLines
  if (is.null(.pastLines)) {
    .pastLines <- character(0)
  }
  .why <- .foceiLapAdjDeclines("text", list(lines = character(0), doseVars = .dosVars, pastLines = .pastLines))
  if (!is.null(.why)) {
    return(.foceiAnalyticNote(.why))
  }
  rxode2::.rxJacobian(.s, c(.st, .eta))
  # the states, in the order of the inner Hessian model (its pool peers read this model's states by position)
  .s1 <- as.character(.nmRxSens(.s, .eta))
  .s2 <- if (.full) as.character(.nmRxSens(.s, .eta, .eta)) else character(0)
  .toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  .Dn <- function(.e, .v) symengine::D(symengine::S(.e), symengine::S(.v))
  # the adjoint expansion reads rx__sens_* as slots: the tangent states are base states of the model
  .ren1 <- function(.x, .p) paste0("rx__sens_", .x, "_BY_", .p, "__")
  .ren2 <- function(.x, .p, .r) paste0("rx__sens_", .x, "_BY_", .p, "_BY_", .r, "__")
  .from <- character(0)
  .to <- character(0)
  for (.x in if (.full) .st) {
    for (.p in .eta) {
      for (.r in .eta) {
        .from <- c(.from, .ren2(.x, .p, .r))
        .to <- c(.to, paste0("rx_as_", .x, "_", .p, "_", .r))
      }
    }
  }
  for (.x in .st) {
    for (.p in .eta) {
      .from <- c(.from, .ren1(.x, .p))
      .to <- c(.to, paste0("rx_as_", .x, "_", .p))
    }
  }
  .rename <- function(.t) {
    for (.i in seq_along(.from)) {
      .t <- gsub(.from[.i], .to[.i], .t, fixed = TRUE)
    }
    .t
  }
  .sym1 <- function(.x, ...) {
    .ps <- c(...)
    .o <- if (length(.ps) == 1L) {
      .ren1(.x, .ps)
    } else {
      paste0("rx__sens_", .x, "_BY_", paste(.ps, collapse = "_BY_"), "__")
    }
    if (.o %in% .s$..sensZero) {
      symengine::S(0)
    } else {
      symengine::Symbol(.to[match(.o, .from)])
    }
  }
  .g1 <- function(.ex, .p) {
    .e <- .Dn(.ex, .p)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sym1(.j, .p)
    }
    .e
  }
  .g2 <- function(.ex, .p, .r) {
    .gq <- .g1(.ex, .r)
    .e <- .Dn(.gq, .p)
    for (.k in .st) {
      .e <- .e + .Dn(.gq, .k) * .sym1(.k, .p)
    }
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sym1(.j, .p, .r)
    }
    .e
  }
  # the contracted model: sigma_x = sum_kl W_kl d2x / deta_k deta_l is a state, W_kl (k <= l) are parameters;
  # .g2n is .g2 without its second-order state term, .con the W-contraction of an expression (its trace term)
  .g2n <- function(.ex, .p, .r) {
    .gq <- .g1(.ex, .r)
    .e <- .Dn(.gq, .p)
    for (.k in .st) {
      .e <- .e + .Dn(.gq, .k) * .sym1(.k, .p)
    }
    .e
  }
  .wNames <- .foceiLapWNames(.q)
  .wK <- unlist(lapply(seq_len(.q), seq_len))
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
  .icDone <- trimws(sub("\\(0\\)=.*$", "", grep("\\(0\\)=", unlist(strsplit(c(.s1, .s2), "\n")), value = TRUE)))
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
    for (.p in if (.full) .eta) {
      for (.r in .eta) {
        .icL <- c(.icL, .emitIc(.ren2(.x, .p, .r), .Dn(.Dn(.ic, .p), .r)))
      }
    }
    if (!.full) {
      .e <- .toRx(.con(symengine::S(0), function(.p, .r) .Dn(.Dn(.ic, .p), .r)))
      if (!identical(.e, "0")) {
        .icL <- c(.icL, paste0(.sg(.x), "(0)=", .e))
      }
    }
  }
  .sgOde <- if (!.full) {
    vapply(
      .st,
      function(.x) {
        .f <- symengine::S(get(paste0("rx__d_dt_", .x, "__"), .s))
        paste0("d/dt(", .sg(.x), ")=", .toRx(.con(.f, function(.p, .r) .g2n(.f, .p, .r))))
      },
      ""
    )
  }
  .baseOde <- vapply(
    .st,
    function(.x) paste0("d/dt(", .x, ")=", .toRx(get(paste0("rx__d_dt_", .x, "__"), .s))),
    ""
  )
  # outputs: L, a_k, A_kl (k <= l; l outer)
  .P2 <- expand.grid(i = .eta, j = .eta, stringsAsFactors = FALSE)
  .P2 <- .P2[match(.P2$i, .eta) <= match(.P2$j, .eta), , drop = FALSE]
  .outs <- c(
    rx_predf_ = .toRx(.pred),
    setNames(vapply(.eta, function(.p) .toRx(.g1(.pred, .p)), ""), paste0("rx_f1_", .eta)),
    if (.full) {
      setNames(
        vapply(seq_len(nrow(.P2)), function(.r) .toRx(.g2(.pred, .P2$i[.r], .P2$j[.r])), ""),
        paste0("rx_f2_", .P2$i, "_", .P2$j)
      )
    } else {
      c(rx_lkap_ = .toRx(.con(.pred, function(.p, .r) .g2n(.pred, .p, .r))))
    }
  )
  if (!.full) {
    .P2 <- .P2[0L, , drop = FALSE]
  }
  .rev <- .foceiUnbracket(.rename(c(.baseOde, .s1, .s2, .sgOde, .icL)))
  .outs <- .foceiUnbracket(.outs)
  .cs <- c(split$adjTheta, .eta)
  .thIn <- vapply(
    .cs,
    function(.t) any(grepl(paste0("(^|[^A-Za-z0-9_.])", .t, "($|[^A-Za-z0-9_.])"), .rev)),
    logical(1)
  )
  .rev2 <- if (any(!.thIn)) c(sprintf("param(%s)", paste(.cs[!.thIn], collapse = ", ")), .rev) else .rev
  .x <- rxode2::.rxAdjointExpand(
    rxode2::rxModelVars(paste(.rev2, collapse = "\n")),
    .cs,
    slots = FALSE,
    vjp = FALSE,
    jac = FALSE,
    stiff = isTRUE(.nmRxFun(".rxAdjointMethodStiff")("liblsodaadj")),
    outputs1 = .outs
  )
  .base <- sub("^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$", "\\1", .rev[grepl("^\\s*d/dt\\(", .rev)])
  if (!setequal(.x$st, .base)) {
    return(.foceiAnalyticNote("adjoint base-state layout mismatch"))
  }
  .h <- .x$jacComp$h2
  if (is.null(.x$jacComp) || is.null(.h) || !length(.h$nb) || !identical(.h$nOutAll, length(.outs))) {
    return(.foceiAnalyticNote("the adjoint expansion has no output gradients"))
  }
  .csL <- if (any(split$type == 2L)) sprintf("rx_cs_%d_=%s", which(split$type == 2L), split$scale[split$type == 2L])
  .outL <- paste0(names(.outs), "=", .outs)
  .txt <- .foceiUnbracket(paste(c(.x$text, .outL, .csL), collapse = "\n"))
  .adj <- list(
    nBase = length(.x$st),
    nOut = length(.outs),
    nPar = length(.cs),
    cs = if (length(.csL)) sprintf("rx_cs_%d_", which(split$type == 2L)),
    jacComp = list(
      text = .foceiUnbracket(.x$jacComp$text),
      row = .x$jacComp$row,
      col = .x$jacComp$col,
      val = .x$jacComp$val,
      h2 = as.integer(rbind(.h$row, .h$u, .h$r, .h$val)),
      h2dim = as.integer(c(.h$nb, .h$nh, .h$nOut))
    ),
    type = split$type,
    src = split$src,
    adjTheta = split$adjTheta,
    lap = list(q = .q, full = .full)
  )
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
  if (!.full) {
    # the weights are the model's LAST parameters: the parameters before them keep the layout of the solve pool
    # (they are set per subject in a private copy of the subject's parameter vector, see lapSolve)
    .p0 <- setdiff(rxode2::rxModelVars(.modTxt)$params, .wNames)
    .modTxt <- paste0("param(", paste(c(.p0, .wNames), collapse = ", "), ")\n", .modTxt)
  }
  .augMod <- local({
    .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
    on.exit(options(.oO))
    .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
  })
  if (!.full) {
    .pm <- rxode2::rxModelVars(.augMod)$params
    .adj$lap$wPar <- match(.wNames, .pm) - 1L
    if (anyNA(.adj$lap$wPar) || !identical(.adj$lap$wPar, length(.pm) - length(.wNames) + seq_along(.wNames) - 1L)) {
      return(.foceiAnalyticNote("the weight parameters of the contracted model are not its last parameters"))
    }
    .adj$lap$kap <- match("rx_lkap_", rxode2::rxModelVars(.augMod)$lhs) - 1L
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
