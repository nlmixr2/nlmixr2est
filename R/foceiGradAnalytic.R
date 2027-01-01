# Analytic FOCE/FOCEI outer (population) gradient from Almquist (2015) sensitivity
# equations -- the first-derivative precursor of the analytic observed-information
# R-matrix in foceiCovAnalytic.R.  Enabled by foceiControl(fast=TRUE).  The gradient
# is computed in C++ (analyticOuterGrad -> gradPooledCore); this file holds the R
# side: scope checks, the direction set, the augmented sensitivity model and the
# per-fit setup the C++ loads once.
#
# The outer gradient needs at most SECOND-order state sensitivities (Almquist Eqs
# 38-40) -- one order less than the covariance R-matrix -- so it reuses the
# direction set and error machinery from foceiCovAnalytic.R without the 3rd-order
# (Ath) tier.

#' Per-FIT constants for the all-C++ analytic outer gradient.
#'
#' Everything the gradient needs that does NOT change between outer iterations: the
#' augmented model's lhs column map, the direction bookkeeping and the problem
#' dimensions.  Computed ONCE per fit and cached in C++, so `analyticOuterGrad` can run
#' with no R interaction at all -- the omega derivatives it also needs come from the
#' fit's own `rxInv` handle, which C++ already holds for the inner problem.
#'
#' Deliberately returns plain atomic vectors: C++ copies them into a POD struct and keeps
#' no R objects alive across the fit.
#' @param ui model UI
#' @param e fit environment (for the live omega/rxInv reuse)
#' @return a plain list, or NULL when the pooled gradient is out of scope
#' @noRd
.foceiGradPooledSetup <- function(ui, e = NULL) {
  tryCatch(
    {
      if (.foceiAnalyticIsMixture(ui)) {
        return(NULL)
      }
      .thv <- tryCatch(
        {
          .ini <- ui$iniDf
          .r <- .ini[!is.na(.ini$ntheta), , drop = FALSE]
          .r <- .r[order(.r$ntheta), , drop = FALSE]
          setNames(as.numeric(.r$est), .r$name)
        },
        error = function(.) NULL
      )
      if (is.null(.thv)) {
        return(NULL)
      }
      ## Omega is only used here for the SHAPE of the estimation-scale derivative block
      ## (how many free omega parameters there are); the values themselves are recomputed
      ## in C++ from the fit's rxInv on every call.  So the initial Omega is fine, and it
      ## is what is available before the fit starts.
      .Om <- tryCatch(get("omega", e), error = function(.) NULL)
      if (is.null(.Om)) {
        .Om <- tryCatch(ui$omega, error = function(.) NULL)
      }
      if (is.null(.Om)) {
        return(NULL)
      }
      st <- .foceiAnalyticGradSetup(ui, .thv, .Om, e)
      if (is.null(st)) {
        return(NULL)
      }
      ## Shape.  `.foceiAnalyticGradSetup` reports interaction = 0 for an ll() model as well
      ## as for FOCE, so isLL has to be carried separately and tested first.
      .isLL <- isTRUE(st$ef$isLL)
      .interaction <- as.integer(st$interaction)
      .nAGQ <- as.integer(st$nAGQ)
      am <- tryCatch(
        {
          .fm <- e$model
          if (is.null(.fm)) {
            .fm <- ui$foceiModel
          }
          if (inherits(.fm$outer, "rxode2") && !is.null(.fm$outerMeta)) {
            .foceiAugControl(c(list(augMod = .fm$outer), .fm$outerMeta), ui)
          } else {
            NULL
          }
        },
        error = function(.) NULL
      )
      if (is.null(am) || (is.null(am[["adj"]]) && !identical(am$dirs, st$dir$dirs))) {
        am <- .foceiAnalyticAugModelDirs(ui, st$dir$dirs, third = .isLL)
      }
      if (is.null(am)) {
        return(NULL)
      }
      # an AGQ option only the adjoint route covers, and no adjoint model: the forward route is
      # not this objective's gradient
      if (isTRUE(st$agqOpt) && is.null(am$adj)) {
        return(NULL)
      }
      # adjointGrad whose model declined at build time: the forward model runs, said once
      if (
        isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE)) &&
          is.null(am[["adj"]]) &&
          is.environment(e) &&
          !isTRUE(am$adjSweepServes)
      ) {
        .foceiAdjointSay(if (is.null(am$adjWhy)) "the adjoint model did not build" else am$adjWhy, ui)
        .foceiAdjointUndo(ui)
        # adaptive quadrature of an ll() endpoint has no forward analytic gradient: the decline leaves main's
        # finite differences, not the Laplace-type ll() gradient on an AGQ objective
        if (.isLL && .nAGQ > 1L) {
          return(NULL)
        }
      }
      .cols <- tryCatch(.vaeOuterCols(am), error = function(.) NULL)
      if (is.null(.cols)) {
        return(NULL)
      }
      ## The (f,R) kernels contract a variance model.  An ll() endpoint has none -- its
      ## rx_pred_ IS the per-observation log density -- so hasR is required for every shape
      ## except that one.
      if (!.isLL && !isTRUE(.cols$hasR)) {
        return(NULL)
      }
      ## AGQ solves its quadrature nodes through a 1st-order sibling model (26 ODE states
      ## down to 8 on a one-compartment model).  Prefer the one built and disk-cached at
      ## model setup; fall back to building it, and then to the order-2 model, which is
      ## what the nodes used before that optimization existed.
      .colsNode <- NULL
      .nodeAdj <- NULL
      if (.nAGQ > 1L && !is.null(am$adj)) {
        # the plain adjoint node model, when it built: its own companion and the columns it carries
        .amA <- tryCatch(
          {
            .fmA <- if (is.null(e$model)) ui$foceiModel else e$model
            if (
              inherits(.fmA$outerNode, "rxode2") && !is.null(.fmA$outerNodeMeta) && isTRUE(.fmA$outerNodeMeta$adj$plain)
            ) {
              c(list(augMod = .fmA$outerNode), .fmA$outerNodeMeta)
            }
          },
          error = function(.) NULL
        )
        if (!is.null(.amA)) {
          .nodeAdj <- .foceiAdjointSetup(.amA)
          .colsNode <- if (!is.null(.nodeAdj)) .foceiAdjNodeCols(.amA)
          if (is.null(.colsNode)) {
            .nodeAdj <- NULL
          }
          # a censored fit: the node model's columns of f and r
          if (!is.null(.nodeAdj) && !is.null(.amA$adj$nodeCens)) .nodeAdj$lapCens <- .amA$adj$nodeCens
        }
      }
      if (.nAGQ > 1L && is.null(am$adj)) {
        .amN <- tryCatch(
          {
            .fmN <- ui$foceiModel
            if (inherits(.fmN$outerNode, "rxode2") && !is.null(.fmN$outerNodeMeta)) {
              .foceiAugControl(c(list(augMod = .fmN$outerNode), .fmN$outerNodeMeta), ui)
            } else {
              .foceiAnalyticAugModelDirs(ui, st$dir$dirs, order = 1L)
            }
          },
          error = function(.) NULL
        )
        if (!is.null(.amN) && identical(.amN$ndir, am$ndir)) {
          .colsNode <- tryCatch(.vaeOuterCols(.amN), error = function(.) NULL)
        }
        if (is.null(.colsNode)) .colsNode <- .cols
      }
      ## Map each OUTER-OPTIMIZER parameter to its slot in the kernel's output vector.
      ##
      ## The kernel emits nth theta directions, then nsg sigma, then nom omega.  That is NOT
      ## the optimizer's parameter vector, for two independent reasons:
      ##   * an estimated boxCox/yeoJohnson lambda appears in BOTH dir$thStruct (it is a
      ##     direction) and ef$sgName (it is a sigma theta of the augmented model), so the
      ##     kernel emits it twice;
      ##   * the mu-referenced (lin/irls) families profile some structural thetas out of the
      ##     outer problem entirely, so the optimizer has FEWER parameters than the kernel.
      ## The deleted R route hid both: it named the vector c(thStruct, sgName, omNames) and
      ## the caller subset it by name, which takes the first match and drops the rest.  C++
      ## is positional and cannot, so carry the map explicitly.  Getting this wrong is
      ## silent -- the arity guard in analyticOuterGradDirect() just declines to finite
      ## differences -- which is how both cases went unnoticed.
      ## a theta in dir$rOnly also takes a residual slot after the sigmas (its explicit
      ## variance term), which C++ adds to its row (gFold)
      .sgK <- c(st$ef$sgName, st$dir$rOnly)
      .kernelNames <- c(st$dir$thStruct, .sgK, st$omNames)
      .thAll <- ui$iniDf$name[!is.na(ui$iniDf$ntheta)]
      .thRows <- ui$iniDf[!is.na(ui$iniDf$ntheta), , drop = FALSE]
      .thRows <- .thRows[order(.thRows$ntheta), , drop = FALSE]
      .thEst <- .thRows$name[!.thRows$fix]
      ## C++ leaves fixed omega elements out of npars (the IOV rewrite's unit-variance
      ## occasion etas), so the map must too; foceiFixed's tail is the omega theta layout.
      .omFix <- utils::tail(as.logical(ui$foceiFixed), length(st$omNames))
      if (length(.omFix) != length(st$omNames)) {
        return(NULL)
      }
      .thMap <- setdiff(.thEst, .foceiMuSkipThetaNames(ui, .thAll))
      .parNames <- c(.thMap, st$omNames[!.omFix])
      .gMap <- match(.parNames, .kernelNames)
      if (anyNA(.gMap)) {
        return(NULL)
      }
      .gMap <- as.integer(.gMap - 1L) # 0-based for C++
      ## The augmented model emits its rx_rsig_ columns in sorted theta-number order
      ## (am$sigTh, i.e. ini() order); the kernel's sigma slots follow ef$sgName (additive
      ## first).  sigCol is the rsig column of each kernel sigma slot.
      .sigCol <- match(ui$iniDf$ntheta[match(.sgK, ui$iniDf$name)], am$sigTh)
      ## a covariate coefficient in closed form: its kernel row (its eta's) times the subject's
      ## rx_cs_ column (gScale pairs: kernel slot, cs column); the adjoint engine scales them itself
      .covScaled <- if (is.null(am[["adj"]])) st$dir$covScaled else character(0)
      .csCol <- match(ui$iniDf$ntheta[match(.covScaled, ui$iniDf$name)], am$csTh)
      if (anyNA(.sigCol) || anyNA(.csCol)) {
        return(NULL)
      }
      ## ntheta position of each structural theta -- the ll() perturbation of a non-mu
      ## theta moves th[thPos[p]], which is not the direction index.
      .thPos <- tryCatch(as.integer(ui$iniDf$ntheta[match(st$dir$thStruct, ui$iniDf$name)]), error = function(.) {
        integer(0)
      })
      # adjointGrad: the engine's columns and companion
      .adjList <- if (!is.null(am[["adj"]])) {
        .a <- .foceiAdjointSetup(am, ui, sweepOnly = .foceiAdjointSweepOnly(ui))
        if (!is.null(.a) && !is.null(am[["adj"]]$lap)) {
          c(.a, list(lapKap = am[["adj"]]$lap$kap, lapCens = am[["adj"]]$lap$cens))
        } else {
          .a
        }
      }
      # the sweep Hessian: the model's own, or an adjointGrad fit's forward model of the minimal grid
      .sw <- tryCatch(
        if (!is.null(am[["adj"]])) {
          .foceiAdjointSweepSetup(.fm, ui, .sgK)
        } else {
          .foceiHessianSweepSetup(am)
        },
        error = function(e) NULL
      )
      c(
        list(
          cols = .cols,
          colsNode = .colsNode,
          nodeAdj = .nodeAdj,
          neta = as.integer(st$neta),
          nth = as.integer(st$dir$nth),
          nsg = as.integer(length(.sgK)),
          gFold = as.integer(rbind(
            length(st$dir$thStruct) + length(st$ef$sgName) + seq_along(st$dir$rOnly) - 1L,
            match(st$dir$rOnly, st$dir$thStruct) - 1L
          )),
          gScale = as.integer(rbind(match(.covScaled, st$dir$thStruct) - 1L, .csCol - 1L)),
          nom = as.integer(length(st$dOiEst)),
          dirTh = as.integer(st$dir$dirTh),
          sigCol = as.integer(.sigCol),
          lamDir = as.integer(st$dir$lamDir),
          nLam = as.integer(length(st$dir$lamNames)),
          censOpt = as.integer(rxode2::rxGetControl(ui, "censOption", 0L)),
          isLL = .isLL,
          interaction = .interaction,
          foceType = as.integer(st$foceType),
          nAGQ = .nAGQ,
          ebeTol = {
            ## FOCE frozen-R0 Newton score tolerance -- a fixed 1e-9, NOT derived from
            ## sigdig.  foceiControl(foceEbeTol=) overrides it.
            .t <- suppressWarnings(as.numeric(rxode2::rxGetControl(ui, "foceEbeTol", NA_real_)))
            if (!is.finite(.t) || .t <= 0) {
              .t <- 1e-9
            }
            .t
          },
          ebeSkipTol = 1e-3, ## looser first-iteration "already stationary?" test
          dependsF0 = isTRUE(st$ef$dependsF0),
          canVanish = isTRUE(st$ef$canVanish),
          thPos = .thPos,
          gMap = .gMap,
          ## 0-based theta number of gMap's leading entries
          gTh = as.integer(.thRows$ntheta[match(.thMap, .thRows$name)] - 1L),
          ## the gradient's names, in optimizer order, read off the ui the fit ran on
          parNames = .kernelNames[.gMap + 1L]
        ),
        .adjList,
        # the sweep's solve serves the gradients and no adjoint model was derived: the setup says so
        if (is.null(am[["adj"]]) && isTRUE(am$adjSweepServes)) list(adjSweepOnly = TRUE),
        list(hsMinimal = isTRUE(am$minimal) || !is.null(.sw$hsCols)),
        .sw
      )
    },
    error = function(e) NULL
  )
}

#' Subjects whose augmented solve failed, for the Phase 8D2 per-individual FD.
#'
#' Recorded here rather than acted on in the solve loop: that loop runs inside
#' OdeSwapEsBatch(odeSlotOuter), and the finite difference needs the INNER problem's
#' event sensitivities, which can only be installed at a batch boundary.
#'
#' `n` counts pooled solves abandoned because of a flag, and only ever grows.  A test
#' that wants to prove the POOLED result was used, rather than merely attempted, has to
#' check this too: `pooledSolveN` counts the attempt and rises either way.
#' @noRd
.foceiOuterFlagged <- new.env(parent = emptyenv())
.foceiOuterFlagged$ids <- integer(0)
.foceiOuterFlagged$n <- 0L

#' Threads for the pooled augmented solve, from the fit's `rxControl(cores=)`.
#'
#' `0` (rxControl's default) and `NA` mean "use rxode2's thread setting", the same
#' reading `rxSolve` gives them; anything >= 1 is taken literally.  Resolving 0 to a
#' literal 1 is what left the pooled route serial.  C++ still caps the result with
#' min2(cores, getOpCores(op)).
#' @noRd
.foceiPoolCores <- function(cores) {
  tryCatch(
    {
      .c <- suppressWarnings(as.integer(cores)[1L]) # a NULL/character cores -> NA
      if (is.na(.c)) {
        return(as.integer(rxode2::getRxThreads()))
      }
      if (.c < 1L) as.integer(rxode2::getRxThreads()) else .c
    },
    error = function(e) 1L
  )
}

.foceiAnalyticSolveAll <- function(am, thv, ebes, ids, data, obsTimes, tol, labels = ids) {
  ## Solve the augmented model IN THE SHARED FOCEi pool (which it sized) and take
  ## the per-subject E structures straight from C++, instead of routing through
  ## rxode2::rxSolve, which frees and rebuilds the global solve on every call.
  ##
  ## `tol` is the tolerance to solve at and applies to BOTH routes; pass NA to solve at
  ## the fit's instead.  A covariance caller wants its own (covSolveTol, else tightened
  ## from sigdig) because it differences these solves; a gradient caller wants the fit's,
  ## so that it differentiates the objective being minimized.  It has NO DEFAULT on
  ## purpose -- the two answers are different numbers and there is no value that is right
  ## for both, so the choice is the caller's to state.
  ##
  ## No session flag guards this any more.  vaeOuterSolve_ refuses unless the
  ## augmented model is registered AND the pool is at least its size
  ## (odeSwapCanPool -> odeDenyPoolNotSized otherwise), which is the structural
  ## form of what `.vaeGradEnv$active` was patching: a focei fast fit after a vae
  ## grad fit, running against a pool sized for its own inner model.  A NULL
  ## falls through to the rxSolve path below.
  ##
  ## DDE is IN scope for the pooled route.  The old exclusion assumed a delay model
  ## pins method="dop853"/dense per solve, which a shared pool cannot do -- but focei
  ## already forces that configuration at the FIT level (R/focei.R, the hasDelay block:
  ## method 0, stiff2 13, dense TRUE), so a DDE fit's pool is built that way to begin
  ## with and there is nothing to change per solve.
  ## (This used to be gated by .odeSwapNoPool, a verification-only opt-out that let a
  ## test evaluate the same fit through rxSolve instead of the pool.  Its only setter was
  ## the R gradient route, which is gone, so the gate could never fire.)
  ## `ids` are the subjects' codes in the data; `labels` name them in a reason.
  .foceiAnalyticNote(NULL)
  .cols <- tryCatch(.vaeOuterCols(am), error = function(e) NULL)
  if (!is.null(.cols)) {
    .nc <- .foceiPoolCores(am$cores) # 0 means rxode2's threads, not one
    ## The pooled solve takes one tolerance for atol and rtol both, while the rxSolve
    ## fallback below reads a 2-vector as (atol, rtol).  Every caller passes a scalar;
    ## take the tighter of a pair rather than half the request.
    .tolP <- suppressWarnings(min(as.numeric(tol)))
    .Ec <- tryCatch(
      vaeOuterSolve_(
        as.numeric(thv),
        as.matrix(ebes),
        .cols,
        .nc,
        if (length(.tolP) != 1L || !is.finite(.tolP)) NA_real_ else .tolP
      ),
      error = function(e) NULL
    )
    ## vaeOuterSolve_ flags failed subjects per individual (attr "ok") rather than
    ## discarding the whole population.  Nothing here consumes the flags yet, so a
    ## flagged subject falls THROUGH to the rxSolve route below -- all or nothing.
    ##
    ## This branch used to zero-fill a flagged subject's E and return it, on the
    ## grounds that its column is replaced wholesale by the per-individual finite
    ## difference.  That was the R gradient route, which is gone; every
    ## caller now reads the E structures as they stand, so the zeros went straight
    ## into the covariance as a subject with no prediction and no sensitivity -- and
    ## a zero E is FINITE, so it did not even trip the callers' is.finite guards.
    ##
    ## The per-individual finite difference lives on the all-C++ route, which owns the
    ## per-subject gradient columns; this assembly has none to substitute into.
    if (!is.null(.Ec) && length(.Ec) > 0L) {
      .ok <- attr(.Ec, "ok")
      .foceiOuterFlagged$ids <- if (is.null(.ok)) integer(0) else which(.ok == 0L)
      if (length(.foceiOuterFlagged$ids) == 0L) {
        # the pooled route counts its observation records as well; a disagreement is
        # a decline, as it is on the rxSolve route below
        .no <- vapply(.Ec, function(.E) NROW(.E$a), integer(1))
        .bad <- which(.no != lengths(obsTimes))
        if (length(.bad) > 0L) {
          return(.foceiAnalyticNote(sprintf(
            "subject %s: %d observation rows solved for %d observations",
            labels[.bad[1L]],
            .no[.bad[1L]],
            length(obsTimes[[.bad[1L]]])
          )))
        }
        return(.Ec)
      }
      .foceiOuterFlagged$n <- .foceiOuterFlagged$n + 1L
    }
  }
  dirs <- am$dirs
  nd <- length(dirs)
  neta <- ncol(ebes)
  etav <- paste0("ETA_", seq_len(neta), "_")
  pars <- data.frame(ID = ids)
  for (k in seq_len(neta)) {
    pars[[etav[k]]] <- ebes[, k]
  }
  for (.nm in names(thv)) {
    pars[[.nm]] <- thv[[.nm]]
  }
  .sol <- .foceiAnalyticRxSolve(am, pars, data, tol)
  if (is.null(.sol)) {
    return(NULL)
  }
  if (!all(c("rx_predf_", paste0("rx_f1_", if (is.null(am$fDirs)) dirs else am$fDirs)) %in% names(.sol))) {
    return(.foceiAnalyticNote("the augmented solve lacks sensitivity columns"))
  }
  # Extract every sensitivity column from the WHOLE solve as a matrix ONCE (the per-subject
  # data.frame [[ + paste0 dominated the gradient -- the ODE solve itself is ~4%); slice by row
  # per subject.  Column names + index maps are precomputed on `am$cols` at build time.
  .cm <- if (is.null(am$cols)) {
    .foceiAnalyticCols(
      dirs,
      if (is.null(am$fDirs)) dirs else am$fDirs,
      am$P2,
      if (is.null(am$P2r)) am$P2 else am$P2r,
      am$sigTh
    )
  } else {
    am$cols
  }
  np2 <- nrow(am$P2)
  np2r <- if (is.null(am$P2r)) np2 else nrow(am$P2r)
  .hasR <- isTRUE(am$hasRvar)
  .hasT <- isTRUE(am$hasTrans)
  # Every column subset below must be present, or `.sol[, cols]` throws "undefined columns
  # selected" (e.g. an rxode2 version/feature that did not emit an rvar/rsig/transform column).
  # Verify up front and cleanly return NULL so the caller falls back to finite differences.
  .need <- c("rx_predf_", "time", .cm$f1, .cm$f2)
  if (.hasR) {
    .need <- c(.need, "rx_rvarf_", .cm$rvar1, .cm$rvar2)
    if (length(am$sigTh) > 0L) .need <- c(.need, .cm$rsig, unlist(.cm$rsig1), .cm$rsig2)
  }
  if (.hasT) {
    .need <- c(.need, "rx_tyj_", "rx_tlambda_", "rx_tlow_", "rx_thi_", am$lamD)
  }
  if (!all(.need %in% names(.sol))) {
    return(.foceiAnalyticNote("the augmented solve lacks sensitivity columns"))
  }
  .M1 <- as.matrix(.sol[, .cm$f1, drop = FALSE])
  .M2 <- as.matrix(.sol[, .cm$f2, drop = FALSE])
  # an ll() outer model carries log-density arguments: the order-2 block of the log-density by the chain rule
  .AL <- NULL
  if (!is.null(.cm$lap)) {
    .oc <- tryCatch(.vaeOuterCols(am), error = function(e) NULL)
    if (is.null(.oc) || is.null(.oc$lap)) {
      return(.foceiAnalyticNote("the augmented solve lacks the chain-rule columns"))
    }
    .AL <- foceiLapChain(
      as.matrix(.sol[, as.character(rxode2::rxModelVars(am$augMod)$lhs), drop = FALSE]),
      .oc$lap,
      .oc$iiF,
      .oc$jjF,
      length(dirs),
      .oc$i3,
      .oc$j3,
      .oc$k3
    )$A
  }
  .fp <- .sol$rx_predf_
  .tm <- .sol$time
  if (.hasR) {
    .MR1 <- as.matrix(.sol[, .cm$rvar1, drop = FALSE])
    .MR2 <- as.matrix(.sol[, .cm$rvar2, drop = FALSE])
    .Rf <- .sol$rx_rvarf_
    .nsig <- length(am$sigTh)
    if (.nsig > 0L) {
      .MRs <- as.matrix(.sol[, .cm$rsig, drop = FALSE])
      .MRs1 <- lapply(.cm$rsig1, function(cc) as.matrix(.sol[, cc, drop = FALSE]))
      .MRs2 <- as.matrix(.sol[, .cm$rsig2, drop = FALSE])
    }
  }
  if (.hasT) {
    .tr <- list(yj = .sol$rx_tyj_, lambda = .sol$rx_tlambda_, low = .sol$rx_tlow_, hi = .sol$rx_thi_)
    .trLamD <- lapply(am$lamD, function(n) .sol[[n]])
  }
  .idcol <- if ("id" %in% names(.sol)) .sol$id else .sol$ID
  # rxSolve() returns no id column when it solved one subject
  if (is.null(.idcol)) {
    .idcol <- rep(1L, nrow(.sol))
  }
  .byIdSol <- split(seq_len(nrow(.sol)), as.character(.idcol))
  Es <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    .ri <- .byIdSol[[as.character(ids[i])]]
    if (is.null(.ri)) {
      .ri <- .byIdSol[[as.character(i)]]
    }
    if (is.null(.ri)) {
      return(.foceiAnalyticNote(paste0("no solved rows for subject ", labels[i])))
    }
    # the solve kept only observation records, so these are the subject's observations
    if (!.foceiAnalyticObsAligned(.tm[.ri], obsTimes[[i]])) {
      return(.foceiAnalyticNote(paste0("subject ", labels[i], ": ", .foceiAnalyticWhy$detail)))
    }
    .keep <- .ri
    # An NA read (e.g. a second-order linCmt() read the kernel cannot supply) must decline the
    # analytic gradient, never reach the assembly where it would count as a 0.
    if (anyNA(.M1[.keep, ]) || anyNA(.M2[.keep, ])) {
      return(.foceiAnalyticNote(paste0("subject ", labels[i], ": NA sensitivity reads")))
    }
    no <- length(.keep)
    a <- matrix(0, no, nd)
    a[, .cm$fDirIdx] <- .M1[.keep, , drop = FALSE]
    A <- array(0, c(no, nd, nd))
    for (r in seq_len(if (is.null(.AL)) np2 else 0L)) {
      .v <- .M2[.keep, r]
      A[, .cm$iiF[r], .cm$jjF[r]] <- .v
      A[, .cm$jjF[r], .cm$iiF[r]] <- .v
    }
    if (!is.null(.AL)) {
      A <- .AL[.keep, , , drop = FALSE]
    }
    .E <- list(f = .fp[.keep], a = a, A = A)
    if (.hasR) {
      aR <- .MR1[.keep, , drop = FALSE]
      AR <- array(0, c(no, nd, nd))
      for (r in seq_len(np2r)) {
        .v <- .MR2[.keep, r]
        AR[, .cm$ii[r], .cm$jj[r]] <- .v
        AR[, .cm$jj[r], .cm$ii[r]] <- .v
      }
      .E$R <- .Rf[.keep]
      .E$aR <- aR
      .E$AR <- AR
      if (.nsig > 0L) {
        .E$Rsig <- .MRs[.keep, , drop = FALSE]
        .E$RsigDir <- array(vapply(.MRs1, function(M) M[.keep, , drop = FALSE], matrix(0, no, nd)), c(no, nd, .nsig))
        .Rs2 <- array(0, c(no, .nsig, .nsig))
        for (r in seq_len(nrow(.cm$sigP2))) {
          .v <- .MRs2[.keep, r]
          .Rs2[, .cm$sigP2$a[r], .cm$sigP2$b[r]] <- .v
          .Rs2[, .cm$sigP2$b[r], .cm$sigP2$a[r]] <- .v
        }
        .E$Rsig2 <- .Rs2
      }
    }
    if (.hasT) {
      .E$trans <- lapply(.tr, `[`, .keep)
      .E$trans$lamD <- lapply(.trLamD, `[`, .keep)
    } # both-sides transform: DV -> tbs(DV) scale
    Es[[i]] <- .foceiFloorRvar(.E)
  }
  Es
}

# FOCEi residual-variance floor; mirrors `foceiRFloor` in src/inner.cpp (#1285)
.foceiRFloor <- .Machine$double.xmin^0.125

#' Floor a tiny residual variance the way the FOCEi objective does (#1132): a floored
#' (or zero -> 1) R is constant, so its sensitivities are zero too.
#' @noRd
.foceiFloorRvar <- function(E) {
  .fl <- .foceiRFloor
  .w <- which(E$R < .fl)
  if (length(.w) == 0L) {
    return(E)
  }
  E$R[.w] <- ifelse(E$R[.w] <= 0, 1, .fl)
  E$aR[.w, ] <- 0
  E$AR[.w, , ] <- 0
  if (!is.null(E$Rsig)) {
    E$Rsig[.w, ] <- 0
    E$RsigDir[.w, , ] <- 0
    E$Rsig2[.w, , ] <- 0
  }
  E
}

.foceiAnalyticIsMixture <- function(ui) {
  isTRUE(tryCatch(length(ui$thetaMixIndex) > 0L, error = function(e) FALSE))
}

.foceiAnalyticGradSetup <- function(ui, thVals, Om, e = NULL, caller = .analyticGradCaller(ui)) {
  if (is.na(caller)) {
    return(NULL)
  }
  if (!.hasRxSens()) {
    return(NULL)
  }
  if (.foceiAnalyticIsMixture(ui)) {
    return(NULL)
  } # mixtures: weighted sum, no treatment yet
  if (.foceiLinCmtNoSecondOrder(ui)) {
    return(NULL)
  } # linCmt() without its second-order reads (nlmixr2/rxode2lincmt#17)
  if (.foceiUsesLagVar(ui)) {
    return(NULL)
  } # lag() of a variable: the augmented model does not chain through it
  if (.foceiUsesAr(ui)) {
    return(NULL)
  } # ar(): the augmented model carries no AR(1) lines
  if (!.analyticGradAllowsBoundedTr(ui, caller)) {
    return(NULL)
  }
  if (!.analyticGradAllowsIov(ui, caller)) {
    return(NULL)
  }
  # tad/podo/tafd/tlast/tfirst/dosenum are functions of time and the dose record
  # only (no eta/theta dependence), so rxode2 treats them as zero-derivative
  # constants in the sensitivity expansion (.rxToSEDualVarFunction) -- they no
  # longer need to force the finite-difference fallback.
  if (isTRUE(as.logical(rxode2::rxGetControl(ui, "fo", FALSE)))) {
    return(NULL)
  }
  if (.llikClampLaplace(ui)) {
    return(NULL)
  } # only the AGQ kernel applies llikLow/llikHi
  # ll()/generalized likelihood (needOptimHess -> interaction=0, EXACT inner
  # Hessian): rx_pred_ is the log-density, so skip the Gaussian ErrFull and set up
  # the direct-log-density core (gradPooledCoreLL in C++).
  if (.foceiLLGradInScope(ui, caller)) {
    .map <- .foceiEtaThetaMap(ui)
    neta <- length(.map$etaNames)
    .dir <- .foceiOuterDirsLL(ui)
    if (is.null(.dir)) {
      return(NULL)
    }
    .oe <- .foceiEstOmegaDeriv(ui, Om)
    if (is.null(.oe)) {
      return(NULL)
    }
    return(list(
      ef = list(isLL = TRUE),
      dir = .dir,
      dOiEst = .oe$dOi,
      tr28 = .oe$tr28,
      omNames = .oe$names,
      neta = neta,
      etaNames = .map$etaNames,
      interaction = 0L,
      foceType = 0L,
      nAGQ = as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L))
    ))
  }
  interaction <- as.integer(rxode2::rxGetControl(ui, "interaction", 1L)) # 1 FOCEI / 0 FOCE
  foceType <- if (interaction == 0L) as.integer(rxode2::rxGetControl(ui, "foceType", 0L)) else 0L
  ## FOCE (interaction = 0) was declined here up front: its frozen-R0 EBE Newton could
  ## not reach the 1e-9 score target at the default solve, |S| flooring near 5e-3 at
  ## rtol = 1e-3 (nlmixr2/nlmixr2est#836).  That was measured BEFORE the shared ODE solve
  ## pool was fixed (#839), where a peer solve run under another slot's event-sensitivity
  ## shape corrupted the scratch the score is assembled from.  The gate is lifted so FOCE
  ## goes through gradPooledCore's isFoce/foceEbeNewton path like any other shape; a
  ## Newton that still cannot converge declines per fit at its own site rather than
  ## being refused for the whole method.
  nAGQ <- as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L))
  # agqControl() forces interaction=TRUE, so only the FOCEI (f,R) kernel has a quadrature
  # form -- a FOCE-AGQ combination cannot arise.
  if (nAGQ > 1L && interaction != 1L) {
    return(NULL)
  }
  # a centre other than the mode, or the generalized Cholesky (cholSEOpt), moves the grid off
  # etahat + chol(Ht)^-1 x; only the adjoint route (adjointGrad = TRUE, Gaussian endpoints)
  # differentiates those.  The llikLow/llikHi clamp is handled by the forward node terms.
  .agqOpt <- nAGQ > 1L &&
    (!identical(rxode2::rxGetControl(ui, "agqCenter", "mode"), "mode") ||
      isTRUE(as.logical(rxode2::rxGetControl(ui, "cholSEOpt", FALSE))))
  if (.agqOpt && !isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(NULL)
  }
  ef <- .foceiAnalyticErrFull(ui)
  if (is.null(ef)) {
    return(NULL)
  }
  ini <- ui$iniDf
  .map <- .foceiEtaThetaMap(ui)
  etaNames <- .map$etaNames
  neta <- length(etaNames)
  if (neta == 0L) {
    return(NULL)
  }
  thetaForEta <- .map$thetaForEta
  .valc <- setNames(as.numeric(thVals[ef$sgName]), ef$sgVar)
  ef$ev <- local({
    v <- .valc
    function(expr, f, y, f0 = f) eval(expr, c(list(f = f, y = y, f0 = f0), as.list(v)))
  })
  if (any(.iniIsFixed(ini, thetaForEta))) {
    return(NULL)
  }
  keep <- !.iniIsFixed(ini, ef$sgName)
  ef$sgVar <- ef$sgVar[keep]
  ef$sgName <- ef$sgName[keep]
  .dir <- .foceiAnalyticDirections(
    ini,
    thetaForEta,
    ef$sgName,
    neta,
    sharedEta = unname(.foceiEtaOccurrence(ui) > 1L),
    sharedTheta = .foceiSharedThetas(ui),
    rOnly = names(.foceiMuRefROnly(ui)),
    covScale = .foceiMuRefCovScale(ui)
  )
  if (is.null(.dir)) {
    return(NULL)
  }
  .oe <- .foceiEstOmegaDeriv(ui, Om)
  if (is.null(.oe)) {
    return(NULL)
  }
  list(
    ef = ef,
    dir = .dir,
    dOiEst = .oe$dOi,
    tr28 = .oe$tr28,
    omNames = .oe$names,
    neta = neta,
    etaNames = etaNames,
    interaction = interaction,
    foceType = foceType,
    nAGQ = nAGQ,
    agqOpt = .agqOpt
  )
}

#' Post-fit analytic natural-scale gradient, computed by the fit's OWN C++ path.
#'
#' Re-enters the estimation machinery at the fit's converged estimates and EBEs --
#' `est="none"` with zero inner/outer iterations and the fit's `etaMat`, the same
#' post-fit re-entry `setCov()` uses -- and reads back the gradient
#' `analyticOuterGrad()` stashed.  So this is the SHIPPING gradient, not a parallel
#' implementation of it: that distinction is the whole point, because a test that
#' validates a second implementation proves nothing about the code the fit runs.
#'
#' `NULL` when the fit is out of analytic scope -- the same signal
#' `foceiControl(fast=TRUE)` acts on when it falls back to finite differences -- and
#' also when the fit was not run with `fast=TRUE` at all.
#' @param fit nlmixr2 fit object
#' @return named natural-scale gradient (structural thetas, sigmas, om.chol), or `NULL`
#' @noRd
.foceiGradDirect <- function(fit) {
  # `fast` is deliberately NOT forced on: this reports what the analytic gradient does
  # for THIS fit as configured, so a fast=FALSE fit correctly yields NULL rather than a
  # gradient it never used.
  .r <- .foceiObjGradRefit(fit, .uiPinTheta(fit$ui, fit))
  if (is.null(.r)) NULL else .r$gradient
}

#' Name a stashed analytic gradient by parameter
#'
#' Kernel order is structural thetas, then sigmas, then the estimation-scale omega
#' (Cholesky) elements; `.g` is in the outer optimizer's order and is named through
#' `gMap`.  Returns `.g` unnamed when the names cannot be built.
#' @param .g gradient as stashed in `.gradDirectFirst`
#' @param ui pinned ui the gradient was evaluated under
#' @param fit completed fit
#' @param src environment of the re-entered fit, holding its own gradient setup
#' @return named (or unnamed) numeric gradient
#' @noRd
.foceiGradNames <- function(.g, ui, fit, src = NULL) {
  tryCatch(
    {
      # the fit's own setup was built from the ui it ran on (after the IOV rewrite)
      .gs <- if (is.environment(src)) get0(".foceiGradPooledSetup", envir = src, inherits = FALSE)
      if (length(.gs$parNames) == length(.g)) {
        return(stats::setNames(.g, .gs$parNames))
      }
      .ini <- ui$iniDf
      .thRows <- .ini[!is.na(.ini$ntheta), , drop = FALSE]
      .thRows <- .thRows[order(.thRows$ntheta), , drop = FALSE]
      .om <- tryCatch(ui$omega, error = function(e) NULL)
      if (is.null(.om)) {
        .om <- fit$omega
      }
      .st <- .foceiAnalyticGradSetup(ui, stats::setNames(as.numeric(.thRows$est), .thRows$name), .om)
      # A naming failure must not discard a computed gradient (a fix()ed theta makes
      # .foceiAnalyticGradSetup decline), so hand back the unnamed values.
      if (is.null(.st)) {
        return(.g)
      }
      # Kernel names can be longer than the gradient (an estimated boxCox lambda is both
      # a theta direction and a sigma slot), so gather through gMap, as the C++ does.
      .nmKer <- c(.st$dir$thStruct, .st$ef$sgName, .st$dir$rOnly, .st$omNames)
      .gp <- tryCatch(.foceiGradPooledSetup(ui), error = function(e) NULL)
      .map <- if (is.null(.gp)) NULL else .gp$gMap
      if (is.null(.map) || length(.map) != length(.g) || any(.map < 0L) || any(.map >= length(.nmKer))) {
        return(.g)
      }
      stats::setNames(.g, .nmKer[.map + 1L])
    },
    error = function(e) .g
  )
}

.analyticGradCaller <- function(ui) {
  # set by rxUiGet.saemPhi1Inner on the foceiControl(fast=TRUE) it builds under
  if (isTRUE(as.logical(rxode2::rxGetControl(ui, "saemPhi1Hessian", FALSE)))) {
    return("saem")
  }
  if (isTRUE(as.logical(rxode2::rxGetControl(ui, "fast", FALSE)))) {
    return("focei")
  }
  if (identical(as.character(rxode2::rxGetControl(ui, "nonMuTheta", "")), "grad")) {
    return("vae")
  }
  NA_character_
}

#' IOV scope gate.
#'
#' focei differentiates the IOV rewrite, whose per-occasion etas are ordinary
#' subject-level etas; a ui still carrying occasion-level rows has not been
#' rewritten.  The VAE's own M-step does not handle the rewrite's fixed and
#' `same()` blocks, so it keeps refusing IOV.
#' @noRd
.analyticGradAllowsIov <- function(ui, caller) {
  if (identical(caller, "vae")) {
    return(!.uiHasIov(ui))
  }
  !any(.iovOccRows(ui$iniDf))
}

#' Bounded-transform scope gate.
#'
#' `preProcessBoundedTransform` records the transforms on the ALREADY-REWRITTEN
#' ui, so by the time the gradient sees them the model is on the unconstrained
#' `rxBoundedTr.*` scale.  focei must still bail: it REPORTS a natural-scale
#' gradient to the outer optimizer, which would need a Jacobian correction that is
#' not applied.  The VAE consumes the gradient internally, on the same
#' unconstrained scale it takes its M-step on, so no correction arises; SAEM's
#' phi1 step reads only the eta-Hessian, which no theta transform touches.
#' @noRd
.analyticGradAllowsBoundedTr <- function(ui, caller) {
  if (caller %in% c("vae", "saem")) {
    return(TRUE)
  }
  is.null(ui$boundedTransforms) || length(ui$boundedTransforms) == 0L
}

#' Is the analytic outer gradient in scope for a VAE fit?
#'
#' Cheap direction-set probe -- no symengine/gcc pass -- covering every static
#' gate: `linCmt()`, `fo`, the distribution/error-model scope, IOV, and a model
#' with no eta.  A later build or solve failure still falls back at runtime.
#'
#' Two admissible shapes, the same pair `.foceiAnalyticGradSetup` dispatches on:
#' a conditionally Gaussian endpoint (the `(f,R)` direction set) or a single
#' non-Gaussian `ll()`/generalized endpoint (the direct-log-density set).  The
#' VAE consumes either through the SAME C++ gradient core, which
#' routes on `ef$isLL`.
#' @noRd
.vaeGradInScope <- function(ui) {
  if (!is.null(tryCatch(.foceiOuterDirs(ui, "vae"), error = function(e) NULL))) {
    return(TRUE)
  }
  isTRUE(.foceiLLGradInScope(ui, "vae")) &&
    !is.null(tryCatch(.foceiOuterDirsLL(ui), error = function(e) NULL))
}

#' Direction set for the augmented outer-gradient model, computed from the UI
#' alone (does not depend on theta/eta values): one direction per eta plus one per
#' non-mu-referenced structural theta.  `NULL` if out of analytic scope.
#' @noRd
.foceiOuterDirs <- function(ui, caller = .analyticGradCaller(ui)) {
  # one answer per fit: the adjoint set-up, the model digest (twice), the outer model and the sweep ask for it
  # again with the same ui and caller (the key holds everything it reads: the model, the initial values, the
  # controls and the global switches the build functions read)
  .id <- .nmUiId(ui)
  .key <- if (!is.null(.id)) {
    tryCatch(
      digest::digest(list(
        .id,
        caller,
        ui$lstExpr,
        ui$iniDf,
        .foceiOuterDirsControl(ui),
        ui$boundedTransforms,
        ui$predDfFocei$distribution,
        nlmixr2global$rxPredLlik,
        isTRUE(nlmixr2global$rxLlikExplicit),
        isTRUE(nlmixr2global$rxCensNuFix),
        isTRUE(nlmixr2global$rxSafeLogDomain),
        .hasRxSens()
      )),
      error = function(e) NULL
    )
  }
  .nmSessionMemo("outerDirsCache", .key, 16L, function() .foceiOuterDirsBuild(ui, caller))
}

#' The controls the direction set reads, for the cache key of `.foceiOuterDirs()`
#'
#' The set-up writes bookkeeping into the control between the calls (the adjoint facts and flags, the
#' mu-reference groups, the data counts, the `linCmt()` carry, `etaPolish`, and the solver settings other than
#' the ones read below).  None of them reaches the direction set, which reads `fo`, `addProp`, the outer
#' optimizer and Hessian options, `nAGQ`, and the `rxControl` method and covariate interpolation: keying on them
#' rebuilt the set once per set-up step.  The `rxArNorm` switch is left out of the key too: it only shapes the
#' `ar()` lines of the inner model, and an `ar()` model declines on `rxHasAr()` of the ui.
#' @noRd
.foceiOuterDirsControl <- function(ui) {
  .c <- ui$control
  if (!is.list(.c) && !is.environment(.c)) {
    return(.c)
  }
  .c <- as.list(.c)
  .rx <- .c$rxControl
  .drop <- c(
    "adjointGrad",
    "adjointPassed",
    "adjointDataFacts",
    "etaPolish",
    "foceiLinCmtCarryN",
    "predNeq",
    "nfixed",
    "nomega",
    "neta",
    "ntheta",
    "rxControl"
  )
  .c <- .c[!(names(.c) %in% .drop | startsWith(names(.c), "foceiMu"))]
  c(.c, list(rxMethod = .rx$method, rxCovsInterpolation = .rx$covsInterpolation))
}

#' The direction set of `.foceiOuterDirs()`, computed
#' @noRd
.foceiOuterDirsBuild <- function(ui, caller) {
  if (!.hasRxSens()) {
    return(NULL)
  }
  if (.foceiAnalyticIsMixture(ui)) {
    return(NULL)
  } # mixtures: weighted sum, no treatment yet
  if (.foceiLinCmtNoSecondOrder(ui)) {
    return(NULL)
  } # linCmt() without its second-order reads (nlmixr2/rxode2lincmt#17)
  if (.foceiUsesLagVar(ui)) {
    return(NULL)
  } # lag() of a variable: the augmented model does not chain through it
  if (.foceiUsesAr(ui)) {
    return(NULL)
  } # ar(): the augmented model carries no AR(1) lines
  if (!.analyticGradAllowsBoundedTr(ui, caller)) {
    return(NULL)
  }
  if (isTRUE(as.logical(rxode2::rxGetControl(ui, "fo", FALSE)))) {
    return(NULL)
  }
  ef <- .foceiAnalyticErrFull(ui)
  if (is.null(ef)) {
    return(NULL)
  }
  .map <- .foceiEtaThetaMap(ui)
  neta <- length(.map$etaNames)
  if (neta == 0L) {
    return(NULL)
  }
  if (!.analyticGradAllowsIov(ui, caller)) {
    return(NULL)
  }
  .foceiAnalyticDirections(
    ui$iniDf,
    .map$thetaForEta,
    ef$sgName,
    neta,
    sharedEta = unname(.foceiEtaOccurrence(ui) > 1L),
    sharedTheta = .foceiSharedThetas(ui),
    rOnly = names(.foceiMuRefROnly(ui)),
    covScale = .foceiMuRefCovScale(ui)
  )
}

#' Is a fit in scope for the ll()/generalized-likelihood analytic outer gradient?
#' The ll() objective uses the EXACT inner Hessian (needOptimHess), so `rx_pred_`
#' is the per-observation log-density and the gradient is assembled by
#' the log-density core (differentiating it directly) rather than
#' the Gaussian (f,R) path.  Scope: at least one non-Gaussian endpoint, no
#' linCmt/bounded transform/FO/un-rewritten IOV, at least one eta.  (Censoring and nAGQ are
#' handled by falling back to the finite-difference gradient.)
#'
#' `caller` reaches the bounded-transform gate, which focei must fail and the VAE
#' need not (see `.analyticGradAllowsBoundedTr`), and the IOV gate
#' (`.analyticGradAllowsIov`).  Defaulted, so the focei callers keep their exact behavior.
#' @noRd
.foceiLLGradInScope <- function(ui, caller = .analyticGradCaller(ui)) {
  tryCatch(
    {
      if (!.hasRxSens()) {
        return(FALSE)
      }
      .pd <- ui$predDfFocei
      if (is.null(.pd) || nrow(.pd) < 1L) {
        return(FALSE)
      }
      ## Multiple endpoints ARE in scope.  They were gated off on the reading that the
      ## multi-endpoint gradient did not verify -- against central differences, add.pd was
      ## ~373x off and tka/tv/add.pk 4.2x/1.9x/2.5x off, while tcl (the only theta carrying
      ## an eta) was right.  The gradient was right and the OBJECTIVE it was differenced
      ## against was wrong: the endpoint's distribution was read one row early, so one
      ## observation per subject was scored as normal (nlmixr2/nlmixr2est#838, fixed in
      ## likInner0).  It looked like direction bookkeeping because the corrupted row is the
      ## subject's FIRST, which biases whichever endpoint that row belongs to.  With the
      ## objective fixed the analytic gradient matches central differences to 8e-3 relative
      ## on the 2-endpoint warfarin ll() model, the residual being the reference's own
      ## step noise.
      .dist <- as.character(.pd$distribution)
      # est = "laplace" turns a Gaussian endpoint into dnorm: it takes the ll() route (its
      # log-density is the exact Laplace objective) unless a conditional Hessian is asked for
      .cond <- identical(rxode2::rxGetControl(ui, "innerHessian", "focei"), "conditional") ||
        identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional")
      if (all(.dist == "norm") || (.cond && all(.dist %in% c("norm", "dnorm")))) {
        return(FALSE)
      } # Gaussian -> (f,R) path
      # dnorm/t/cauchy (est = "laplace" too): the outer model carries the closed-form
      # log-density (.foceiOuterLlik); an estimated lambda or t df is not differentiated
      if (any(.dist %in% c("dnorm", "t", "cauchy"))) {
        .ie <- ui$iniDf
        if (any(!.ie$fix & .ie$err %in% c("boxCox", "yeoJohnson", "t"), na.rm = TRUE)) {
          return(FALSE)
        }
      }
      # linCmt() anywhere (not only as the endpoint): no 2nd-order sensitivities, and
      # rxode2 >= 5.1.8 drops those terms silently instead of failing the build (#1103).
      if (.foceiLinCmtNoSecondOrder(ui) || .foceiUsesLagVar(ui) || .foceiUsesAr(ui)) {
        return(FALSE)
      }
      if (!.analyticGradAllowsBoundedTr(ui, caller)) {
        return(FALSE)
      }
      if (isTRUE(as.logical(rxode2::rxGetControl(ui, "fo", FALSE)))) {
        return(FALSE)
      }
      # adaptive quadrature has no forward analytic gradient for an ll() endpoint; only the adjoint route (which
      # says at set-up when it declines, and then clears adjointGrad) forms one
      if (
        as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L &&
          !isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))
      ) {
        return(FALSE)
      }
      if (!.analyticGradAllowsIov(ui, caller)) {
        return(FALSE)
      }
      length(.foceiEtaThetaMap(ui)$etaNames) > 0L
    },
    error = function(e) FALSE
  )
}

#' Direction set for the ll() analytic outer gradient: one direction per eta plus
#' one per non-mu-referenced structural theta.  For an ll() endpoint there is no
#' Gaussian residual-sigma set (add.sd et al. appear directly in the log-density),
#' so every non-mu structural theta gets its own direction (`sgName = character(0)`).
#' @noRd
.foceiOuterDirsLL <- function(ui) {
  .map <- .foceiEtaThetaMap(ui)
  neta <- length(.map$etaNames)
  if (neta == 0L) {
    return(NULL)
  }
  .d <- .foceiAnalyticDirections(
    ui$iniDf,
    .map$thetaForEta,
    character(0),
    neta,
    sharedEta = unname(.foceiEtaOccurrence(ui) > 1L),
    sharedTheta = .foceiSharedThetas(ui)
  )
  if (is.null(.d) || is.null(.d$dirs)) {
    return(NULL)
  }
  .d
}

# Does the outer optimizer ask for the analytic outer Hessian (theta-theta second-order rows)?
.foceiOuterWantsHessian <- function(ui) {
  .opt <- rxode2::rxGetControl(ui, "outerOptTxt", "")
  .cur <- rxode2::rxGetControl(ui, "outerTrustHessian", "auto")
  # "auto" is BFGS (for trust unless .foceiOuterAutoExact()), "bfgs" and "fd" read no exact Hessian, the
  # hybrid reseeds from it; a custom optimizer (or one registered with hessian = TRUE) is handed
  # control$hessian whatever outerTrustHessian says
  # (a NULL setting is the Hessian for .nlminb() and "auto" for .trustOuterMethod())
  if (is.null(.cur)) {
    .cur <- if (.opt == "nlminb") "analytic" else "auto"
  }
  isTRUE(rxode2::rxGetControl(ui, "fast", FALSE)) &&
    (.opt == "custom" ||
      .foceiOuterOptUserHessian(ui) ||
      (.opt == "nlminb" && .cur == "analytic") ||
      (.opt == "trust" && (.cur %in% c("analytic", "hybrid") || (.cur == "auto" && .foceiOuterAutoExact()))))
}

#' The columns the plain adjoint node model carries: f, R and the explicit sigma terms of R (no eta derivatives)
#' @param am the plain node model (`augMod`, `dirs`, `sigTh`, `adj`)
#' @return list for `colsFromList` in inner.cpp, or NULL when a column is missing
#' @noRd
.foceiAdjNodeCols <- function(am) {
  .lhs <- as.character(rxode2::rxModelVars(am$augMod)$lhs)
  .ix <- function(nm) {
    .i <- match(nm, .lhs)
    if (anyNA(.i)) NULL else as.integer(.i - 1L)
  }
  .cm <- am$cols
  .predf <- .ix("rx_predf_")
  .e <- integer(0)
  if (!isTRUE(am$hasRvar)) {
    # an ll() endpoint: the log-density alone
    if (is.null(.predf)) {
      return(NULL)
    }
    return(list(
      predf = .predf,
      f1 = .e,
      f2 = .e,
      iiF = .e,
      jjF = .e,
      fDirIdx = .e,
      nd = length(am$dirs),
      hasR = FALSE,
      hasT = FALSE
    ))
  }
  .rvarf <- .ix("rx_rvarf_")
  .rsig <- .ix(.cm$rsig)
  if (is.null(.predf) || is.null(.rvarf) || (length(.cm$rsig) && is.null(.rsig))) {
    return(NULL)
  }
  if (isTRUE(am$hasTrans)) {
    return(NULL)
  }
  list(
    predf = .predf,
    f1 = .e,
    f2 = .e,
    iiF = .e,
    jjF = .e,
    fDirIdx = .e,
    nd = length(am$dirs),
    hasR = TRUE,
    hasT = FALSE,
    rvarf = .rvarf,
    rvar1 = .e,
    rvar2 = .e,
    ii = .e,
    jj = .e,
    rsig = if (is.null(.rsig)) .e else .rsig,
    rsig2 = .e,
    rsig1 = lapply(seq_along(.cm$rsig), function(.i) .e),
    sigA = .e,
    sigB = .e
  )
}

# Build the augmented outer-gradient sensitivity model (compiled model + `dirs` +
# `P2`) for a UI.  This is the persistent `..outer` sibling of the inner model:
# it depends only on the model + direction set (NOT theta/eta/omega), so it is
# built once during model setup (via `rxUiGet.foceiModel`/`foceModel`, which
# disk-cache the whole model list) and reused across every outer-gradient call.
# Callable independently as `ui$foceiOuter`.  `NULL` when out of analytic scope
# (the gradient then falls back to finite differences).
#' @export
rxUiGet.foceiOuter <- function(x, ...) {
  .ui <- x[[1]]
  .caller <- .analyticGradCaller(.ui)
  if (is.na(.caller)) {
    return(NULL)
  }
  interaction <- as.integer(rxode2::rxGetControl(.ui, "interaction", 1L))
  foceType <- if (interaction == 0L) as.integer(rxode2::rxGetControl(.ui, "foceType", 0L)) else 0L
  # nAGQ > 1 (adaptive Gaussian quadrature) uses the SAME augmented model at eta-hat: the
  # quadrature nodes are extra eta points on the same sensitivity solve, so the
  # direction set and the symbolic expansion are unchanged.  (The nodes themselves solve
  # a cheaper 1st-order model -- see rxUiGet.foceiOuterNode.)
  .dir <- .foceiOuterDirSet(.ui, .caller)
  if (is.null(.dir)) {
    return(NULL)
  }
  # an ll() endpoint's direction set: its outer model also carries the 3rd-order eta block
  .dirLL <- if (.foceiLLGradInScope(.ui, .caller)) .dir
  .third <- !is.null(.dirLL)
  # adjointGrad: eta directions only, the rest by the adjoint; a decline keeps the forward model, said once
  # (trust with the sweep Hessian: the sweep's own solve serves every gradient, the adjoint model is not derived)
  .swServes <- is.null(.dirLL) && .foceiAdjointSweepOnly(.ui)
  .adj <- if (!.swServes) .foceiAdjointSplit(.ui, .dir)
  .why <- if (!.swServes) .foceiAdjointWhy$split
  if (!is.null(.adj)) {
    .am <- if (is.null(.dirLL)) {
      .foceiAnalyticAugModelDirs(.ui, .adj$dirs, order = 1L, adj = .adj, unify = nlmixr2global$foceiUnifyInner)
    } else {
      .foceiLapAugModel(.ui, .dir, .adj)
    }
    if (!is.null(.am) && !is.null(.foceiAdjointSetup(.am, sweepOnly = .swServes))) {
      return(.am)
    }
    .why <- if (is.null(.am)) .foceiAnalyticWhy$detail else "the adjoint companion did not build"
    if (is.null(.why)) .why <- "the adjoint model build declined"
  }
  # the gradient reads only S_eta,dir: build the minimal second-order grid unless a consumer reads
  # theta-theta curvature (conditional Hessians, the VAE, or the analytic outer Hessian of outerOpt =
  # "trust"/"nlminb"/a custom function; ll() has no analytic outer Hessian).  A Hessian consumer may
  # keep the minimal grid only when the sweep Hessian serves it (.foceiHessianSweepPlan).
  .plan <- .foceiHessianSweepPlan(.ui, .caller, .dirLL)
  .sweepOk <- .plan$ask && is.null(.plan$why)
  .min <- identical(.caller, "focei") &&
    !.third &&
    !identical(rxode2::rxGetControl(.ui, "detHessian", "focei"), "conditional") &&
    (!identical(rxode2::rxGetControl(.ui, "innerHessian", "focei"), "conditional") || .sweepOk) &&
    (!.foceiOuterWantsHessian(.ui) || .sweepOk)
  .am <- .foceiAnalyticAugModelDirs(.ui, .dir$dirs, third = .third, minimal = .min)
  # trust on a model the sweep does not cover: the full grid and main's exact Hessian, said once
  if (.min && .plan$ask && !is.null(.am) && is.null(.am$hs)) {
    .plan$why <- if (!is.null(.am$hsWhy)) {
      .am$hsWhy
    } else {
      paste0(
        "its model did not build (a dosing modifier that reads a direction together with steady-state doses, ",
        "ss = 2 doses, multiply records on a compartment whose F or lag reads one, or equations that read time; ",
        "or the model's tangent states are not closed)"
      )
    }
    .am <- .foceiAnalyticAugModelDirs(.ui, .dir$dirs, third = .third, minimal = FALSE)
  }
  if (.plan$ask && !is.null(.plan$why)) {
    .foceiHessianSweepSay(.ui, .plan$why)
  }
  if (!is.null(.am) && !is.null(.why)) {
    .am$adjWhy <- .why
  }
  if (!is.null(.am) && .swServes) {
    # the sweep serves the gradients only when its companion loads: otherwise the build-time guards decline the adjoint
    if (!is.null(.am$hs) && !is.null(.foceiHessianSweepSetup(.am))) {
      .am$adjSweepServes <- TRUE
    } else if (is.null(.am$adjWhy)) {
      .am$adjWhy <- "the sweep model's companion did not load"
    }
  }
  .am
}
attr(rxUiGet.foceiOuter, "rstudio") <- emptyenv()

#' The direction set `foceiOuter` builds over, or `NULL` when out of analytic scope
#'
#' An ll()/generalized endpoint (needOptimHess, interaction=0; est = "laplace" too) takes the
#' ll() direction set: its rx_pred_ is the log-density and the same augmented model supplies
#' its 1st/2nd-order eta/theta derivatives.
#' @param ui rxode2 ui
#' @param caller `.analyticGradCaller(ui)`
#' @return `.foceiAnalyticDirections()` list or `NULL`
#' @noRd
.foceiOuterDirSet <- function(ui, caller = .analyticGradCaller(ui)) {
  if (is.na(caller)) {
    return(NULL)
  }
  if (.foceiLLGradInScope(ui, caller)) .foceiOuterDirsLL(ui) else .foceiOuterDirs(ui, caller)
}

#' Augmented model for the AGQ quadrature NODES: the same direction set as `foceiOuter`
#' but 1st order only.
#'
#' The nodes read only `f`/`R`/`a`/`aR`/`Rsig` -- they never touch `A`/`AR`/`RsigDir`,
#' because the 2nd-order block is used solely at eta-hat (the exact inner Hessian -> etaP,
#' and dHtD).  Dropping that tier takes the node solve from 26 ODE states to 8 on a
#' one-compartment model, and the nodes are `nAGQ^neta` solves per gradient -- 45-54% of
#' the gradient at neta=3/nAGQ=3 and 77-86% at neta=5.  Measured: 1.07x (neta=3, nAGQ=2)
#' to 1.91x (neta=5, nAGQ=3) on the whole gradient.
#'
#' Only built for nAGQ > 1; every other fast fit gets NULL and pays no extra build.  Like
#' `foceiOuter` this rides in the disk-cached `foceiModel` list, so the extra symengine+gcc
#' pass is paid once per model, not once per session.
#' @noRd
#' @export
rxUiGet.foceiOuterNode <- function(x, ...) {
  .ui <- x[[1]]
  if (!isTRUE(rxode2::rxGetControl(.ui, "fast", FALSE))) {
    return(NULL)
  }
  if (as.integer(rxode2::rxGetControl(.ui, "nAGQ", 1L)) <= 1L) {
    return(NULL)
  }
  # adjointGrad: the nodes are solved and swept on a plain adjoint model, the states alone (an AGQ node's sweep needs
  # no eta tangents: its seeds sit on f and R, or on L for an ll() endpoint)
  if (isTRUE(rxode2::rxGetControl(.ui, "adjointGrad", FALSE))) {
    .am <- rxUiGet.foceiOuter(list(.ui))
    if (is.null(.am) || is.null(.am$adj)) {
      return(NULL)
    }
    if (isTRUE(.am$adj$plain) || !isTRUE(getOption("nlmixr2est.agqPlainNodes", TRUE))) {
      return(NULL)
    }
    if (!is.null(.am$adj$lap)) {
      .dirLL <- .foceiOuterDirsLL(.ui)
      .split <- if (!is.null(.dirLL)) .foceiAdjointSplit(.ui, .dirLL)
      if (is.null(.split)) {
        return(NULL)
      }
      .amN <- .foceiLapAugModel(.ui, .dirLL, .split, plain = TRUE)
    } else {
      .split <- .foceiAdjointSplit(.ui, .foceiOuterDirs(.ui, .analyticGradCaller(.ui)))
      if (is.null(.split)) {
        return(NULL)
      }
      .amN <- .foceiAnalyticAugModelDirs(.ui, .split$dirs, order = 1L, adj = .split, adjPlain = TRUE)
    }
    if (is.null(.amN) || is.null(.foceiAdjointSetup(.amN))) {
      return(NULL)
    }
    return(.amN)
  }
  .dir <- .foceiOuterDirs(.ui)
  if (is.null(.dir)) {
    return(NULL)
  }
  .foceiAnalyticAugModelDirs(.ui, .dir$dirs, order = 1L)
}
attr(rxUiGet.foceiOuterNode, "rstudio") <- emptyenv()

#' Estimation-scale (Cholesky) Omega-inverse derivatives for the outer gradient's
#' Omega block, from the closed-form map (`omegaMapDerivs_()`, src/omegaMap.cpp) at `Om`.
#' Returns `list(dOi = list(dOmega^{-1}/d theta_omega_k), tr28 = 0.5 *
#' tr(dOmega^{-1}_k Omega), names = <omega parameter names>)`, or `NULL`.
#' A zero inside a block is a free cell of the dense block; repeated (`same()`)
#' blocks share their master's parameters.
#' @noRd
.foceiEstOmegaDeriv <- function(ui, Om) {
  tryCatch(
    {
      .xf <- match(rxode2::rxGetControl(ui, "diagXform", "sqrt"), c("sqrt", "log", "identity"))
      .Om <- as.matrix(Om)
      .same <- ui$omegaSameMap
      .same <- if (length(.same) == nrow(.Om)) as.integer(.same) else integer(0)
      .map <- omegaMapDerivs_(.Om, .same, .xf, numeric(0), 0L)$map
      # Omega^-1 is block diagonal, so chol(Omega^-1) holds each block's own factor
      .u <- chol(solve(.Om))
      .first <- !duplicated(.map$k)
      .th <- numeric(max(.map$k) + 1L)
      .th[.map$k[.first] + 1L] <- .u[cbind(.map$i[.first] + 1L, .map$j[.first] + 1L)]
      .d <- .map$xf[.first]
      .th[.map$k[.first][.d == 1L] + 1L] <- sqrt(.th[.map$k[.first][.d == 1L] + 1L])
      .th[.map$k[.first][.d == 2L] + 1L] <- log(.th[.map$k[.first][.d == 2L] + 1L])
      .r <- omegaMapDerivs_(.Om, .same, .xf, .th, 1L)
      list(dOi = .r$dOi, tr28 = as.numeric(.r$tr28), names = paste0("om.chol.", seq_along(.r$dOi)))
    },
    error = function(e) NULL
  )
}

#' Theta names excluded from the outer optimizer's free-parameter set by the
#' mu-referenced (lin/irls) regression -- mirrors inner.cpp isMuGroupSkip: the
#' mu-group thetas plus every mu-group covariate coefficient (bounded ones are
#' regression-updated with clamping too).  Index arrays are 0-based (see
#' `.muRefCppGroupSetup`).
#' @noRd
.foceiMuSkipThetaNames <- function(ui, thNames) {
  if (identical(rxode2::rxGetControl(ui, "muModel", "none"), "none")) {
    return(character(0))
  }
  .g <- as.integer(rxode2::rxGetControl(ui, "foceiMuGroupTheta", integer(0)))
  .ct <- as.integer(rxode2::rxGetControl(ui, "foceiMuGroupCovTheta", integer(0)))
  thNames[c(.g, .ct) + 1L]
}
