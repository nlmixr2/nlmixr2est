# vaeGrad.R -- analytic outer-gradient M-step for the VAE non-mu thetas
# (vaeControl(nonMuTheta="grad")).
#
# Replaces the bounded bobyqa regression (gVaeThetaObjR) with the exact FOCEi
# outer gradient: ONE complete augmented sensitivity solve per M-step, the same
# machinery foceiControl(fast=TRUE) drives.  bobyqa needs a full N-subject inner
# likelihood sweep per function evaluation; this needs one solve.
#
# The two differ in target as well as cost: bobyqa minimizes the JOINT likelihood
# at frozen encoder etas, whose optimum is displaced from the marginal one, while
# this differentiates the marginal (Laplace) objective.
#
# Solve plumbing: the augmented model is solved IN THE SHARED FOCEi pool by
# vaeOuterSolve_ (function-pointer swap + ind->neqOverride), which frees nothing
# and leaves rxode2's global solve in place -- so there is NO rxSolveFree() and
# the C++ caller must NOT restoreFitSolve_(); the inner problem is still live for
# the next vaeInnerLikCore.  (An earlier revision did call rxSolveFree() and
# required a restore; that is no longer how this works.)

.vaeGradEnv <- new.env(parent = emptyenv())

#' 0-based lhs offsets of every column `vaeOuterSolve_` reads, resolved from the
#' augmented model's OWN lhs names.
#'
#' Resolving here (rather than re-deriving the naming scheme in C++) means a
#' renamed generated column fails loudly in R instead of silently reading the
#' wrong offset out of the lhs buffer.
#' @param am augmented model (`ui$foceiOuter`)
#' @return list of index vectors, or `NULL` when any expected column is missing
#' @noRd
.vaeOuterCols <- function(am) {
  .lhs <- as.character(rxode2::rxModelVars(am$augMod)$lhs)
  .dirs <- am$dirs
  .fDirs <- if (is.null(am$fDirs)) .dirs else am$fDirs
  .cm <- if (is.null(am$cols)) {
    .foceiAnalyticCols(.dirs, .fDirs, am$P2, if (is.null(am$P2r)) am$P2 else am$P2r, am$sigTh)
  } else {
    am$cols
  }
  .ix <- function(nm) {
    .i <- match(nm, .lhs)
    if (anyNA(.i)) NULL else as.integer(.i - 1L)
  }
  .hasR <- isTRUE(am$hasRvar)
  .hasT <- isTRUE(am$hasTrans)
  .predf <- .ix("rx_predf_")
  .f1 <- .ix(.cm$f1)
  .f2 <- .ix(.cm$f2)
  if (is.null(.predf) || is.null(.f1) || is.null(.f2)) {
    return(NULL)
  }
  .o <- list(
    predf = .predf,
    f1 = .f1,
    f2 = .f2,
    iiF = as.integer(.cm$iiF - 1L),
    jjF = as.integer(.cm$jjF - 1L),
    fDirIdx = as.integer(.cm$fDirIdx - 1L),
    nd = length(.dirs),
    hasR = .hasR,
    hasT = .hasT
  )
  # the 3rd-order eta block of an ll() outer model (absent: dH/dX is differenced)
  if (!is.null(.cm$f3)) {
    .f3 <- .ix(.cm$f3)
    if (!is.null(.f3)) {
      .o$f3 <- .f3
      .o$i3 <- as.integer(.cm$i3 - 1L)
      .o$j3 <- as.integer(.cm$j3 - 1L)
      .o$k3 <- as.integer(.cm$k3 - 1L)
    }
  }
  # the chain-rule tables of an ll() outer model: lhs positions, -1 for a derivative that is zero
  if (!is.null(.cm$lap)) {
    .lp <- function(nm) {
      .i <- match(nm, .lhs)
      if (any(is.na(.i) & nzchar(nm))) NULL else as.integer(ifelse(nzchar(nm), .i - 1L, -1L))
    }
    .tb <- lapply(.cm$lap[c("L1", "L2", "L3", "U1", "U2", "U3")], .lp)
    if (any(vapply(.tb, is.null, logical(1)))) {
      return(NULL)
    }
    .o$lap <- c(.tb, list(nA = as.integer(.cm$lap$nA), neta = as.integer(.cm$lap$neta)))
    # the censored rows' arguments (transformed prediction, variance): their value columns
    if (length(.cm$lap$cens)) {
      .o$lap$cens <- .lp(.cm$lap$cens)
      if (is.null(.o$lap$cens) || any(.o$lap$cens < 0L)) {
        return(NULL)
      }
    }
    .o$i3 <- as.integer(.cm$i3 - 1L)
    .o$j3 <- as.integer(.cm$j3 - 1L)
    .o$k3 <- as.integer(.cm$k3 - 1L)
  }
  if (.hasR) {
    .rvarf <- .ix("rx_rvarf_")
    .rvar1 <- .ix(.cm$rvar1)
    .rvar2 <- .ix(.cm$rvar2)
    if (is.null(.rvarf) || is.null(.rvar1) || is.null(.rvar2)) {
      return(NULL)
    }
    .o$rvarf <- .rvarf
    .o$rvar1 <- .rvar1
    .o$rvar2 <- .rvar2
    .o$ii <- as.integer(.cm$ii - 1L)
    .o$jj <- as.integer(.cm$jj - 1L)
    .o$rsig <- .ix(.cm$rsig)
    .o$rsig2 <- .ix(.cm$rsig2)
    if (is.null(.o$rsig) || is.null(.o$rsig2)) {
      return(NULL)
    }
    .o$rsig1 <- lapply(.cm$rsig1, .ix)
    if (any(vapply(.o$rsig1, is.null, logical(1)))) {
      return(NULL)
    }
    .o$sigA <- if (is.null(.cm$sigP2)) integer(0) else as.integer(.cm$sigP2$a - 1L)
    .o$sigB <- if (is.null(.cm$sigP2)) integer(0) else as.integer(.cm$sigP2$b - 1L)
  }
  # the linCmt() costate sweep's slot columns (lcSlots = TRUE builds)
  if (!is.null(.cm$lc)) {
    .lc <- lapply(.cm$lc[c("slot", "d", "d2", "rf", "rff", "rfs")], .ix)
    if (any(vapply(.lc, is.null, logical(1)))) {
      return(NULL)
    }
    .o$lc <- c(
      .lc,
      list(
        used = as.integer(.cm$lc$used),
        nEta = as.integer(.cm$lc$nEta),
        ncmt = as.integer(.cm$lc$ncmt),
        oral = as.integer(.cm$lc$oral)
      )
    )
  }
  # the linCmt() outer Hessian's columns
  if (!is.null(.cm$thirdLc)) {
    .lch <- lapply(.cm$thirdLc[c("slot", "d", "r")], .ix)
    if (any(vapply(.lch, is.null, logical(1)))) {
      return(NULL)
    }
    .o$thirdLc <- c(.lch, .cm$thirdLc[c("at", "used", "ncmt", "oral")])
  }
  .o$cs <- .ix(.cm$cs)
  if (length(.cm$cs) && is.null(.o$cs)) {
    return(NULL)
  }
  if (.hasT) {
    .t <- .ix(c("rx_tyj_", "rx_tlambda_", "rx_tlow_", "rx_thi_", am$lamD))
    if (is.null(.t)) {
      return(NULL)
    }
    .o$trans <- .t
  }
  .o
}

#' Stash the per-fit context the M-step gradient needs.
#'
#' Called once from `.vaeTrain` before the C++ loop starts; `.vaeGradEval` then
#' takes only the values that move between M-steps.
#' @param ui rxode2 ui (post pre-processing hooks)
#' @param data estimation data (`dataSav`)
#' @param regNames names of the thetas the M-step regresses, in `regIdx` order
#' @return invisible NULL
#' @noRd
## Clear EVERY per-fit field.  .vaeGradEnv has session lifetime, so anything left
## here (notably `data` and `ids`) is retained until the next grad fit -- the
## dataset can be large.  .vaeGradInit does overwrite all of these, so this is
## memory hygiene rather than stale-state correctness, but a completed fit should
## not hold its data hostage for the rest of the session.
.vaeGradReset <- function() {
  .vaeGradEnv$outerCols <- NULL
  .vaeGradEnv$am <- NULL
  .vaeGradEnv$ui <- NULL
  .vaeGradEnv$data <- NULL
  .vaeGradEnv$ids <- NULL
  .vaeGradEnv$regNames <- NULL
  .vaeGradEnv$cores <- NULL
  .vaeGradEnv$failed <- NULL
  ## The C++ pooled setup is per-fit (it holds this model's lhs column maps); clearing
  ## the flag makes the next fit install its own rather than inherit this one's shape.
  .vaeGradEnv$pooledOk <- NULL
  invisible(NULL)
}

.vaeGradInit <- function(ui, data, regNames) {
  ## .vaeInnerSetup replaced the ui's control with the DERIVED focei control, so
  ## .analyticGradCaller (which rxUiGet.foceiOuter consults) would resolve to NA.
  ## Re-mark it so the augmented model builds for this caller.
  .ctl <- tryCatch(ui$control, error = function(e) NULL)
  if (!is.null(.ctl)) {
    .ctl$nonMuTheta <- "grad"
    assign("control", .ctl, envir = ui)
  }
  .vaeGradEnv$ui <- ui
  .vaeGradEnv$data <- data
  .vaeGradEnv$ids <- unique(data$ID)
  .vaeGradEnv$regNames <- regNames
  .vaeGradEnv$am <- NULL # augmented model, built lazily on the first M-step
  .vaeGradEnv$failed <- FALSE # sticky: a declined build never re-attempts
  ## Pooled-solve wiring: resolve the lhs offsets once.  NULL leaves
  ## .foceiAnalyticSolveAll on the rxSolve path (correct, just slower).
  .vaeGradEnv$outerCols <- NULL
  .vaeGradEnv$cores <- 1L
  .am <- tryCatch(ui$foceiOuter, error = function(e) NULL)
  if (!is.null(.am) && inherits(.am$augMod, "rxode2")) {
    .vaeGradEnv$am <- .am
    ## Enables the pooled vaeOuterSolve_ path.  Valid ONLY because the augmented
    ## model also SIZED the pool (.vaeInnerSetup sets poolModel) -- against an
    ## inner-sized pool this writes 26 states / 29 lhs into 6 / 6 buffers and dies
    ## with "double free or corruption".  The two switches move together.
    .vaeGradEnv$outerCols <- tryCatch(.vaeOuterCols(.am), error = function(e) NULL)
    .vaeGradEnv$cores <- tryCatch(
      {
        .c <- .am$cores
        if (is.null(.c) || is.na(.c) || .c < 1L) 1L else as.integer(.c)
      },
      error = function(e) 1L
    )
  }
  invisible(NULL)
}

#' One outer-gradient evaluation for the VAE M-step.
#'
#' @param thVals full natural-scale theta vector, ntheta order
#' @param ebes current encoder etas, `N x neta` (already centered on the baseline)
#' @param omega current M-step omega: full matrix, or a vector taken as diagonal
#' @return numeric gradient over `regNames` (same order), or `NULL` to make the
#'   caller fall back to the bobyqa regression for this M-step
#' @noRd
.vaeGradEval <- function(thVals, ebes, omega) {
  if (isTRUE(.vaeGradEnv$failed)) {
    return(NULL)
  }
  .ui <- .vaeGradEnv$ui
  .reg <- .vaeGradEnv$regNames
  tryCatch(
    {
      .Om <- if (is.matrix(omega)) omega else diag(as.numeric(omega), nrow = length(omega))
      .st <- .foceiAnalyticGradSetup(.ui, thVals, .Om, caller = "vae")
      if (is.null(.st)) {
        .vaeGradEnv$failed <- TRUE
        return(NULL)
      }
      if (ncol(ebes) != .st$neta) {
        .vaeGradEnv$failed <- TRUE
        return(NULL)
      }
      ## The augmented model depends only on the model + direction set, never on
      ## theta/eta/omega, so it is built once and reused for every M-step (the
      ## symbolic .rxSens pass dominates otherwise).
      if (is.null(.vaeGradEnv$am)) {
        .am <- tryCatch(.ui$foceiOuter, error = function(e) NULL)
        if (is.null(.am) || !inherits(.am$augMod, "rxode2")) {
          .vaeGradEnv$failed <- TRUE
          return(NULL)
        }
        .vaeGradEnv$am <- .am
      }
      ## The pooled setup describes the SHAPE (lhs column maps, direction indices, which
      ## kernel) and depends only on the model, so install it once and reuse it for every
      ## M-step; the point itself -- theta, the encoder etas, omega -- is passed per call.
      ## This is the same C++ core a focei fit's own gradient runs, which is the point:
      ## the R implementation this replaced was a second, drifting copy of it.
      if (!isTRUE(.vaeGradEnv$pooledOk)) {
        .ps <- .foceiGradPooledSetup(.ui)
        if (is.null(.ps) || !isTRUE(foceiGradPooledSetupLoad_(.ps))) {
          .vaeGradEnv$failed <- TRUE
          return(NULL)
        }
        .vaeGradEnv$pooledOk <- TRUE
      }
      .g <- foceiGradPooledDirect_(
        as.numeric(thVals),
        as.matrix(ebes),
        solve(.Om),
        .st$dOiEst,
        as.numeric(.st$tr28),
        .vaeGradEnv$cores
      )
      if (is.null(.g)) {
        return(NULL)
      }
      names(.g) <- c(.st$dir$thStruct, .st$ef$sgName, .st$dir$rOnly, .st$omNames)
      .g <- .g[.reg]
      ## a regressed theta the gradient does not carry (not in thStruct) means the
      ## direction set and the M-step disagree -- decline rather than step on NA
      if (anyNA(.g) || !all(is.finite(.g))) {
        return(NULL)
      }
      as.numeric(.g)
    },
    error = function(e) NULL
  )
}
