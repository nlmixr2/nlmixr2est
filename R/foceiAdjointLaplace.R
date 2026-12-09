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

#' Why the adjoint declines an adaptive-quadrature option it does not differentiate, or `NULL`
#'
#' The nodes are placed at the mode by the exact Cholesky factor of the inner Hessian and are not clamped, so a
#' fixed grid (`agqCenter`), a clamp (`agqLow` / `agqHi`) and `cholSEOpt` stay on the forward route.  Shared by the
#' Gaussian-form and the ll() decline tables.
#' @param ui model UI
#' @return character(1) or `NULL`
#' @noRd
.foceiAdjointAgqOptions <- function(ui) {
  if (!identical(rxode2::rxGetControl(ui, "agqCenter", "mode"), "mode")) {
    "adaptive quadrature with agqCenter other than \"mode\" is not covered"
  } else if (
    is.finite(as.numeric(rxode2::rxGetControl(ui, "agqLow", -Inf))) ||
      is.finite(as.numeric(rxode2::rxGetControl(ui, "agqHi", Inf)))
  ) {
    "adaptive quadrature with a finite agqLow / agqHi is not covered"
  } else if (isTRUE(as.logical(rxode2::rxGetControl(ui, "cholSEOpt", FALSE)))) {
    "adaptive quadrature with cholSEOpt is not covered"
  }
}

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
      if (as.integer(rxode2::rxGetControl(x$ui, "nAGQ", 1L)) > 1L) .foceiAdjointAgqOptions(x$ui)
    },
    linCmt = function(x) if (.foceiUsesLinCmt(x$ui)) "a linCmt() model is not covered",
    lambda = function(x) if (length(x$dir$lamNames)) "an estimated boxCox/yeoJohnson lambda is not covered",
    # with the adjoint model built for them the objective of a t or cauchy endpoint changes (objf 181.77 -> -419.97
    # on the theophylline t(5) fit: the closed-form llik build the model is made from is not the density the
    # objective uses)
    tCauchy = function(x) {
      if (any(as.character(x$ui$predDfFocei$distribution) %in% c("t", "cauchy"))) {
        "a t or cauchy endpoint is not covered"
      }
    },
    events = function(x) {
      if (isTRUE(x$facts$evBad)) {
        "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered"
      }
    },
    steady = function(x) if (isTRUE(x$facts$ss)) "steady-state doses are not covered",
    # (with an rxode2 that crosses steady-state records `ss` is FALSE, and SS = 1 is covered;
    # SS = 2 is wrong in the engine)
    ss2 = function(x) {
      if (isTRUE(x$facts$anySs2) && !.foceiAdjointDoseCaps()[["ss2"]]) "steady-state doses with SS = 2 are not covered"
    },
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
      "lap|",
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

# one build of the model; see .foceiLapAugModel
.foceiLapAugBuild <- function(ui, dir, split, .key) {
  # (rxUiGet.loadPruneSens() directly, not `ui$loadPruneSens`: the closed-form llik() build must not be left in the
  # ui's cache, where the objective's own model would pick it up and drop the densities' constants)
  .s <- .foceiWithLlik(rxUiGet.loadPruneSens(list(ui)))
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
  .s2 <- as.character(.nmRxSens(.s, .eta, .eta))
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
  for (.x in .st) {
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
    for (.p in .eta) {
      for (.r in .eta) {
        .icL <- c(.icL, .emitIc(.ren2(.x, .p, .r), .Dn(.Dn(.ic, .p), .r)))
      }
    }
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
    setNames(
      vapply(seq_len(nrow(.P2)), function(.r) .toRx(.g2(.pred, .P2$i[.r], .P2$j[.r])), ""),
      paste0("rx_f2_", .P2$i, "_", .P2$j)
    )
  )
  .rev <- .foceiUnbracket(.rename(c(.baseOde, .s1, .s2, .icL)))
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
  # the a-posteriori check of rxode2's liblsodaadj reversal (as for the FOCEI route): the recorded state holding
  # d x_c / d eta_l (0-based, -1 when there is none) at [l + nE * c], and the index of eta_l among the
  # quadrature parameters
  .nE <- length(.eta)
  .chkTan <- rep(-1L, .nE * length(.x$st))
  for (.c in which(.x$st %in% .st)) {
    .t <- match(paste0("rx_as_", .x$st[.c], "_", .eta), .x$st) - 1L
    .chkTan[seq_len(.nE) + .nE * (.c - 1L)] <- ifelse(is.na(.t), -1L, .t)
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
    chkTan = as.integer(.chkTan),
    chkPar = length(split$adjTheta) + seq_len(.nE) - 1L,
    type = split$type,
    src = split$src,
    adjTheta = split$adjTheta,
    lap = list(q = .q)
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
  .augMod <- local({
    .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
    on.exit(options(.oO))
    .nlmixr2estCompileAsyncJoin(.nlmixr2estRxode2(.modTxt, "rxOuter", eventSens = "jump", ui = ui))
  })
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
