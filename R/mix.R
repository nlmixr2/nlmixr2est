#' Get the mixture probabilities from the estimated log-scale parameters
#'
#' @param val numeric vector of the full parameter set in focei
#'
#' @param idx integer vector of the indices of the mixture log-scale
#'   parameters
#'
#' @return A numeric vector of the mixture probabilities
#'
#' @noRd
#'
#' @author Matthew L. Fidler
.getMixFromLog <- function(val, idx) {
  v <- rxode2::mexpit(val[idx])
  c(v, 1 - sum(v))
}
#' Get the mixture gradients of the estimated log-scale parameters
#'
#'
#' @param val numeric vector of the full parameter set in focei
#'
#' @param idx vector of the indices of the mixture log-scale
#'  parameters
#'
#' @return A numeric vector of the mixture probabilities
#'
#' @noRd
#'
#' @author Matthew L. Fidler
.getMixJacFromLog <- function(val, idx) {
  rxode2::dmexpit(val[idx])
}

#' Find all mix() calls in a parsed model expression list
#'
#' @param expr A single parsed expression (or sub-expression) from `ui$lstExpr`
#' @return A list of `mix()` call expressions found anywhere in `expr`
#' @noRd
#' @author Matthew L. Fidler
.findMixCalls <- function(expr) {
  if (is.call(expr)) {
    if (identical(expr[[1]], quote(mix))) {
      return(list(expr))
    }
    return(do.call(c, lapply(expr, .findMixCalls)))
  }
  return(NULL)
}

#' Extract ETA names referenced inside a mix() call's component expressions
#'
#' @param expr A parsed expression (or sub-expression) from inside a `mix()` call
#' @param etas Character vector of all known ETA names to match against
#' @return Character vector of ETA names found in `expr` (deduplicated)
#' @noRd
#' @author Matthew L. Fidler
.extractEtas <- function(expr, etas) {
  if (is.name(expr)) {
    .n <- as.character(expr)
    if (.n %in% etas) return(.n)
  } else if (is.call(expr)) {
    return(unique(unlist(lapply(expr[-1], .extractEtas, etas = etas))))
  }
  return(NULL)
}

#' Extract ETA names referenced outside any mix() component expression
#'
#' The component expressions of a `mix()` call are skipped (they are scanned
#' per-component elsewhere); everything else, including a `mix()` call's
#' probability arguments, counts as outside.  An ETA found here applies to every
#' mixture component, so it is shared no matter which component also uses it.
#'
#' @param expr A parsed expression (or sub-expression) from `ui$lstExpr`
#' @param etas Character vector of all known ETA names to match against
#' @return Character vector of ETA names found outside a component (deduplicated)
#' @noRd
#' @author Matthew L. Fidler
.extractEtasOutsideMix <- function(expr, etas) {
  if (is.name(expr)) {
    .n <- as.character(expr)
    if (.n %in% etas) return(.n)
  } else if (is.call(expr)) {
    if (identical(expr[[1]], quote(mix))) {
      .args <- as.list(expr)[-1]
      .probs <- .args[seq_along(.args) %% 2L == 0L]
      return(unique(unlist(lapply(.probs, .extractEtasOutsideMix, etas = etas))))
    }
    return(unique(unlist(lapply(as.list(expr)[-1], .extractEtasOutsideMix, etas = etas))))
  }
  NULL
}

#' The mixture component that owns each eta
#'
#' An eta used by exactly one component of the model's `mix()` calls, and
#' nowhere outside them, applies only to subjects in that component.  An eta
#' seen from several components, or outside a component, applies to every
#' component and is shared.
#'
#' @param ui rxode2 ui
#' @return named integer over the ui's etas: the owning component, 0 if shared
#' @noRd
#' @author Matthew L. Fidler
.mixEtaOwner <- function(ui) {
  .allEtas <- ui$iniDf[!is.na(ui$iniDf$neta1), ]
  .allEtas <- .allEtas[.allEtas$neta1 == .allEtas$neta2, "name"]
  .ret <- setNames(rep(0L, length(.allEtas)), .allEtas)
  if (length(ui$mixProbs) == 0L) {
    return(.ret)
  }
  .mixCalls <- do.call(c, lapply(ui$lstExpr, .findMixCalls))
  if (length(.mixCalls) == 0L) {
    return(.ret)
  }
  .outside <- unique(unlist(lapply(ui$lstExpr, .extractEtasOutsideMix, etas = .allEtas)))
  .compsOf <- list()
  for (.mc in .mixCalls) {
    .args <- as.list(.mc)[-1]
    .comps <- .args[seq(1, length(.args), by = 2)]
    for (.j in seq_along(.comps)) {
      for (.eta in .extractEtas(.comps[[.j]], etas = .allEtas)) {
        .compsOf[[.eta]] <- unique(c(.compsOf[[.eta]], .j))
      }
    }
  }
  for (.eta in names(.compsOf)) {
    if (length(.compsOf[[.eta]]) == 1L && !(.eta %in% .outside)) {
      .ret[[.eta]] <- as.integer(.compsOf[[.eta]])
    }
  }
  .ret
}

#' Summands of the outermost `+` chains in an expression
#'
#' @param expr parsed expression
#' @return list of character vectors, the symbol summands of each `+` chain
#' @noRd
#' @author Matthew L. Fidler
.mixSumChains <- function(expr) {
  if (!is.call(expr)) {
    return(NULL)
  }
  if (identical(expr[[1]], quote(`+`)) && length(expr) == 3L) {
    .flat <- function(e) {
      if (is.call(e) && identical(e[[1]], quote(`+`)) && length(e) == 3L) {
        c(.flat(e[[2]]), .flat(e[[3]]))
      } else {
        list(e)
      }
    }
    .terms <- .flat(expr)
    .syms <- vapply(.terms, function(e) if (is.name(e)) as.character(e) else "", character(1))
    return(c(list(.syms[.syms != ""]), do.call(c, lapply(.terms, .mixSumChains))))
  }
  do.call(c, lapply(as.list(expr)[-1], .mixSumChains))
}

#' Component thetas that sum with a shared eta (#1296)
#'
#' A theta used once in the model, inside one `mix()` component, as
#' `theta + eta` with an eta shared by several components, is that
#' component's mean of the eta.  SAEM estimates it by recentering the eta
#' per component instead of as a fixed-effect-only parameter.
#'
#' @param ui rxode2 ui
#' @param pars SAEM parameter (phi) names, in phi order
#' @return list with integer `comp` (owning component, 0 if none) and `eta`
#'   (1-based phi index of the partner eta, 0 if none), both along `pars`
#' @noRd
#' @author Matthew L. Fidler
.mixSharedEtaShift <- function(ui, pars) {
  .comp <- integer(length(pars))
  .eta <- integer(length(pars))
  .ret <- list(comp = .comp, eta = .eta)
  if (length(ui$mixProbs) == 0L) {
    return(.ret)
  }
  .own <- .mixEtaOwner(ui)
  .shared <- names(.own)[.own == 0L]
  .mixCalls <- do.call(c, lapply(ui$lstExpr, .findMixCalls))
  if (length(.shared) == 0L || length(.mixCalls) == 0L) {
    return(.ret)
  }
  .iniDf <- ui$iniDf
  .thetas <- .iniDf$name[!is.na(.iniDf$ntheta) & !.iniDf$fix]
  .count <- table(unlist(lapply(ui$lstExpr, function(e) {
    .walk <- function(x) {
      if (is.name(x)) {
        as.character(x)
      } else if (is.call(x)) {
        unlist(lapply(as.list(x)[-1], .walk))
      }
    }
    .walk(e)
  })))
  .pairs <- integer(0)
  for (.mc in .mixCalls) {
    .args <- as.list(.mc)[-1]
    .comps <- .args[seq(1, length(.args), by = 2)]
    for (.j in seq_along(.comps)) {
      for (.sum in .mixSumChains(.comps[[.j]])) {
        .e <- intersect(.sum, .shared)
        .t <- intersect(.sum, .thetas)
        if (length(.e) != 1L || length(.t) != 1L) {
          next
        }
        if (!identical(as.integer(.count[[.t]]), 1L)) {
          next
        }
        .p <- match(.t, pars)
        .pe <- match(.e, pars)
        if (is.na(.p) || is.na(.pe)) {
          next
        }
        .comp[.p] <- .j
        .eta[.p] <- .pe
        .pairs[.e] <- sum(.pairs[.e], 1L, na.rm = TRUE)
      }
    }
  }
  # recentering shifts the eta, so every use of it must be a paired sum, and
  # one theta per component takes the shift
  for (.e in names(.pairs)) {
    .pe <- match(.e, pars)
    if (
      !identical(as.integer(.count[[.e]]), .pairs[[.e]]) ||
        anyDuplicated(.comp[.eta == .pe]) > 0L
    ) {
      .w <- .eta == .pe
      .comp[.w] <- 0L
      .eta[.w] <- 0L
    }
  }
  list(comp = .comp, eta = .eta)
}

#' Shrinkage of component-owned etas over their own component's subjects
#'
#' A component-owned eta is 0 for subjects of the other components, so its
#' shrinkage over every subject would count them as fully shrunk.
#'
#' @param shrink shrinkage data frame (columns named by eta)
#' @param fit fit environment with `ui`, `ranef`, `fixef`, `omega`, `mixNum`
#' @return `shrink`, with the owned etas' columns taken over their component
#' @noRd
#' @author Matthew L. Fidler
.mixOwnedEtaShrink <- function(shrink, fit) {
  .ui <- fit$ui
  .mixNum <- fit$mixNum
  if (!is.data.frame(shrink) || is.null(.ui) || !is.data.frame(.mixNum)) {
    return(shrink)
  }
  .owner <- .mixEtaOwner(.ui)
  .owner <- .owner[.owner > 0L & names(.owner) %in% names(shrink)]
  if (length(.owner) == 0L) {
    return(shrink)
  }
  .etas <- as.data.frame(fit$ranef)
  .etas <- .etas[, !(names(.etas) %in% c("mixnum", "MIXEST")), drop = FALSE]
  .omega <- fit$omega
  if (!identical(names(.etas)[-1], colnames(.omega))) {
    return(shrink)
  }
  .mn <- .mixNum$mixnum[match(.etas$ID, .mixNum$ID)]
  for (.k in unique(.owner)) {
    .cols <- names(.owner)[.owner == .k]
    .sub <- which(.mn == .k)
    if (length(.sub) < 2L) {
      shrink[, .cols] <- NA_real_
      next
    }
    .pars <- .Call(`_nlmixr2est_nlmixr2Parameters`, fit$fixef, .etas[.sub, , drop = FALSE])
    .s <- .Call(`_nlmixr2est_calcShrinkOnly`, .omega, .pars$eta.lst, length(.sub))
    shrink[, .cols] <- .s[, .cols]
  }
  shrink
}

#' Warn when two classes of a mixture fit are too close for usable SEs
#'
#' The classes of a pair carry label information in proportion to how far the
#' subjects' posteriors spread from their mean: 0 when every subject has the
#' same posterior (merged classes), 1 when every subject is classified with
#' certainty.  Near 0 the observed information of the class parameters is close
#' to singular or indefinite, so no covariance method has a correct SE.
#'
#' @param post subjects x classes matrix of posterior class probabilities
#' @param chk what \code{.mixCollapseCheck()} returned for \code{post}: classes
#'   and pairs it already reported are skipped
#' @param infoTol label information (0 to 1) below which a pair is reported
#' @param fewTol share of the pair's subjects below which the smaller class is
#'   reported as having few subjects rather than as merged
#' @return invisibly, a two-column matrix of the reported class pairs; called
#'   for its warnings
#' @noRd
#' @author Matthew L. Fidler
.mixMergeCheck <- function(post, chk, infoTol = 0.1, fewTol = 0.05) {
  .ret <- matrix(integer(0), ncol = 2L)
  .cls <- setdiff(seq_len(ncol(post)), chk$empty)
  if (length(.cls) < 2L) {
    return(invisible(.ret))
  }
  .pairs <- t(utils::combn(.cls, 2L))
  for (.i in seq_len(nrow(.pairs))) {
    .p <- .pairs[.i, ]
    if (any(chk$same[, 1L] == .p[1] & chk$same[, 2L] == .p[2])) {
      next
    }
    # the pair's own membership, each subject counted by its share of the pair
    .n <- post[, .p[1]] + post[, .p[2]]
    .ok <- is.finite(.n) & .n > 0
    .n <- .n[.ok]
    .v <- post[.ok, .p[1]] / .n
    .m <- sum(.n * .v) / sum(.n)
    .info <- sum(.n * (.v - .m)^2) / (sum(.n) * .m * (1 - .m))
    if (is.finite(.info) && .info < infoTol) {
      .ret <- rbind(.ret, .p, deparse.level = 0)
      # a nearly empty class says nothing about how alike the components are
      .msg <- if (min(.m, 1 - .m) < fewTol) {
        sprintf("mixture class %d has few subjects; its SEs are unreliable", .p[1 + (.m > 0.5)])
      } else {
        sprintf("mixture classes %d and %d nearly merged; their SEs are unreliable", .p[1], .p[2])
      }
      warning(.msg, call. = FALSE)
    }
  }
  invisible(.ret)
}

#' Warn when a mixture fit ends with an empty class or two merged classes
#'
#' A class is empty when no subject's posterior probability for it reaches
#' \code{emptyTol}.  Two classes are indistinguishable when no subject's log
#' Bayes factor between them (difference of the per-subject class
#' log-likelihoods) exceeds \code{sameTol}.
#'
#' @param post subjects x classes matrix of posterior class probabilities
#' @param ll subjects x classes matrix of per-subject class log-likelihoods, or
#'   \code{NULL} to skip the indistinguishable-pair check
#' @param emptyTol posterior below which a class counts as having no subjects
#' @param sameTol largest absolute log Bayes factor still taken as no evidence
#' @return invisibly, a list with \code{empty} (class numbers) and \code{same}
#'   (two-column matrix of class pairs); called for its warnings
#' @noRd
#' @author Matthew L. Fidler
.mixCollapseCheck <- function(post, ll = NULL, emptyTol = 0.01, sameTol = 0.05) {
  .ret <- list(empty = integer(0), same = matrix(integer(0), ncol = 2L))
  if (!is.matrix(post) || ncol(post) < 2L || nrow(post) == 0L) {
    return(invisible(.ret))
  }
  .maxPost <- apply(post, 2L, function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else max(x)
  })
  .empty <- which(is.finite(.maxPost) & .maxPost < emptyTol)
  for (.k in .empty) {
    warning(
      sprintf(
        "mixture class %d has no subjects (max posterior < %s); try new starts",
        .k,
        format(emptyTol)
      ),
      call. = FALSE
    )
  }
  .ret$empty <- .empty
  if (is.matrix(ll) && identical(dim(ll), dim(post))) {
    .nMix <- ncol(ll)
    for (.j in seq_len(.nMix - 1L)) {
      for (.k in seq.int(.j + 1L, .nMix)) {
        # an empty class is already reported; a pair needs subjects in both
        if (.j %in% .empty || .k %in% .empty) {
          next
        }
        .bf <- abs(ll[, .j] - ll[, .k])
        # both -Inf (the subject belongs to a third class) says nothing here
        .bf <- .bf[!is.nan(.bf) & !is.na(.bf)]
        if (length(.bf) > 0L && max(.bf) < sameTol) {
          warning(
            sprintf(
              "mixture classes %d and %d are indistinguishable at the estimates",
              .j,
              .k
            ),
            call. = FALSE
          )
          .ret$same <- rbind(.ret$same, c(.j, .k))
        }
      }
    }
  }
  invisible(.ret)
}

#' Process mixture model information after a focei fit
#'
#' After the C++ focei fit, strips the MIXEST column from ranef, computes
#' posterior mixture probabilities from etaObfFull and theta priors, and
#' builds mixList (per-mixture ID/ETA/probability) and mixNum (best MIXNUM
#' per subject).
#'
#' @param env Fit environment (the C++ output environment)
#' @param ui rxode2 UI object
#' @return Nothing; modifies env in place for side effects
#' @noRd
#' @author Matthew L. Fidler
.mixFix <- function(env, ui) {
  .mixIdx <- try(get("mixIdx", envir = env), silent = TRUE)
  if (inherits(.mixIdx, "try-error")) {
    return(invisible(NULL))
  }
  if (length(.mixIdx) == 0L) {
    return(invisible(NULL))
  }
  if (!exists("etaObfFull", envir = env)) {
    return(invisible(NULL))
  }

  .etaFull <- get("etaObfFull", envir = env)
  .etaBest <- get("etaObf", envir = env)

  # Fix ranef: remove MIXEST column so nlmixr2Parameters() gets ID + ETAs only
  .ranef <- as.data.frame(get("ranef", envir = env))
  .wMix <- which(names(.ranef) == "MIXEST")
  if (length(.wMix) > 0L) {
    .ranef <- .ranef[, -.wMix, drop = FALSE]
    assign("ranef", .ranef, envir = env)
  }

  # Prefer env$mixProbabilities (back-transformed by preFinalParTableHook,
  # includes implicit last component); else compute from fixef (mlogit scale).
  if (exists("mixProbabilities", envir = env)) {
    .priorProbs <- get("mixProbabilities", envir = env)
  } else {
    .finalTheta <- get("fixef", envir = env)
    .priorProbs <- .getMixFromLog(.finalTheta, .mixIdx)
  }
  .nMix <- length(.priorProbs)
  .nSub <- nrow(.ranef)

  # etaObfFull: columns are "ID", "MIXEST"(1-indexed), "ETA[1]",...,"ETA[neta]", "OBJI"
  # Rows ordered by mixture then subject; sort to ensure consistency
  .etaFull <- .etaFull[order(.etaFull$MIXEST, as.integer(.etaFull$ID)), ]

  .etaCols <- grep("^ETA\\[", names(.etaFull), value = TRUE)
  .etaNames <- names(.ranef)[-1] # eta names from fixed ranef (no ID, no MIXEST)

  # Build unnormalised posterior: exp(-OBJI/2) * prior_prob for each subject x mixture
  .llikMat <- .llMat <- matrix(NA_real_, nrow = .nSub, ncol = .nMix)
  for (k in seq_len(.nMix)) {
    .wk <- which(.etaFull$MIXEST == k)
    # Sort by subject ID to align rows correctly
    .wk <- .wk[order(as.integer(.etaFull$ID[.wk]))]
    .llMat[, k] <- -0.5 * .etaFull$OBJI[.wk]
    .llikMat[, k] <- exp(.llMat[, k]) * .priorProbs[k]
  }
  .rowTotals <- rowSums(.llikMat)
  .zeroRows <- which(.rowTotals <= 0 | !is.finite(.rowTotals))
  if (length(.zeroRows) > 0L) {
    warning(
      sprintf(
        "%d subject(s) had zero/underflowed mixture likelihood in all components; falling back to prior probabilities for those subjects", # nolint: line_length_linter.
        length(.zeroRows)
      ),
      call. = FALSE
    )
    .rowTotals[.zeroRows] <- 1
    .llikMat[.zeroRows, ] <- matrix(.priorProbs, nrow = length(.zeroRows), ncol = .nMix, byrow = TRUE)
  }

  # Create mixList: one data frame per mixture component
  .mixList <- lapply(seq_len(.nMix), function(k) {
    .wk <- which(.etaFull$MIXEST == k)
    .wk <- .wk[order(as.integer(.etaFull$ID[.wk]))]
    .df <- .etaFull[.wk, .etaCols, drop = FALSE]
    .prob <- .llikMat[, k] / .rowTotals
    .ret <- cbind(data.frame(ID = .etaFull$ID[.wk]), .df, data.frame(prob = .prob))
    names(.ret) <- c("ID", .etaNames, "prob")
    row.names(.ret) <- NULL
    .ret
  })
  names(.mixList) <- paste0("mix", seq_len(.nMix))
  .mixCollapseCheck(.llikMat / .rowTotals, .llMat)

  # Create mixNum: best mixture assignment per subject (1-indexed)
  # etaObf has columns: "ID", "MIXEST"(1-indexed best mix), eta names..., "OBJI"
  .wMix2 <- which(names(.etaBest) == "MIXEST")
  .mixNum <- data.frame(
    ID = .etaBest$ID,
    mixnum = if (length(.wMix2) > 0L) as.integer(.etaBest[[.wMix2]]) else NA_integer_
  )
  row.names(.mixNum) <- NULL

  assign("mixList", .mixList, envir = env)
  assign("mixNum", .mixNum, envir = env)

  # Calculate Expected ETAs for shrinkage
  .etaExpected <- .etaFull[.etaFull$MIXEST == 1, .etaCols, drop = FALSE]
  names(.etaExpected) <- .etaNames
  for (.n in names(.etaExpected)) {
    .etaExpected[[.n]] <- 0
  }
  for (.m in .mixList) {
    for (.n in names(.etaExpected)) {
      if (.n %in% names(.m)) {
        .etaExpected[[.n]] <- .etaExpected[[.n]] + .m[[.n]] * .m$prob
      }
    }
  }
  .etaExpected <- cbind(data.frame(ID = .etaFull$ID[.etaFull$MIXEST == 1]), .etaExpected)
  assign("etaExpected", .etaExpected, envir = env)

  # iCov drives rxode2's per-subject mixture fixing during solve/table calc;
  # ID must be integer to match the data's ID column type.
  .iCov <- data.frame(ID = as.integer(.mixNum$ID), mixest = .mixNum$mixnum)
  assign("mixIcov", .iCov, envir = env)

  invisible(NULL)
}

#' Each component's posterior etas from a saem fit
#'
#' @param saem saem fit (its `etaMix`)
#' @param ui rxode2 ui of the fit
#' @param etaNames eta names to return, in order
#' @param nMix number of components
#' @return list of `nMix` subject-by-eta matrices, or `NULL` when the fit has none
#' @noRd
#' @author Matthew L. Fidler
.saemMixCompEtas <- function(saem, ui, etaNames, nMix) {
  .etaMix <- saem$etaMix
  if (length(.etaMix) != nMix) {
    return(NULL)
  }
  .df <- ui$iniDf
  .eta <- .df[!is.na(.df$neta1), ]
  .all <- .eta[.eta$neta1 == .eta$neta2, "name"]
  .trans <- ui$saemOmegaTrans
  if (!all(etaNames %in% .all)) {
    return(NULL)
  }
  lapply(.etaMix, function(m) {
    .m <- as.matrix(m)[, .trans, drop = FALSE]
    colnames(.m) <- .all
    .m[, etaNames, drop = FALSE]
  })
}

#' Process mixture model information after a SAEM fit
#'
#' SAEM analogue of `.mixFix()`: builds `mixList` (per-mixture ID/ETA/
#' probability), `mixNum` (best mixture assignment), `mixIcov` (for rxode2's
#' mixture fixing during solve/table calc), and `mixProbabilities` (the full
#' nMix-length vector), all from the `mixWeights` matrix
#' already computed by the SAEM C++ engine (`env$saem$mixWeights`) -- unlike
#' `.mixFix()`, no `etaObfFull` is needed.
#'
#' @param env Fit environment (the SAEM output environment, before
#'   `nlmixr2CreateOutputFromUi`)
#' @param ui rxode2 UI object
#' @return Nothing; modifies `env` in place for side effects
#' @noRd
#' @author Matthew L. Fidler
.saemMixFix <- function(env, ui) {
  if (length(ui$mixProbs) == 0L) {
    return(invisible(NULL))
  }
  .saem <- env$saem
  if (is.null(.saem)) {
    return(invisible(NULL))
  }
  .mixWeights <- .saem$mixWeights # N x nMix matrix of posterior weights
  if (is.null(.mixWeights) || nrow(.mixWeights) == 0L) {
    return(invisible(NULL))
  }
  .nMix <- ncol(.mixWeights)
  if (.nMix < 2L) {
    return(invisible(NULL))
  }

  # etaObf was populated by .getSaemOmega; columns: ID, eta names, OBJI
  .etaObf <- env$etaObf
  if (is.null(.etaObf) || nrow(.etaObf) == 0L) {
    return(invisible(NULL))
  }
  .nSub <- nrow(.etaObf)

  # eta column names (exclude ID and OBJI)
  .etaNames <- names(.etaObf)[!(names(.etaObf) %in% c("ID", "OBJI"))]

  # mixWeights rows correspond to subject order in etaObf
  # Ensure the matrix has a row for every subject
  if (nrow(.mixWeights) != .nSub) {
    warning("mixWeights row count doesn't match number of subjects; skipping SAEM mixFix", call. = FALSE)
    return(invisible(NULL))
  }

  .bestMix <- apply(.mixWeights, 1L, which.max)

  # Final mixture probabilities (full simplex, nMix elements)
  # .saem$mixProb comes back from armadillo as an n x 1 matrix; keep
  # env$mixProbabilities a plain vector, as the focei side already is.
  .mixProb <- as.vector(.saem$mixProb)
  if (length(.mixProb) == .nMix - 1L) {
    .mixProbabilities <- c(.mixProb, 1.0 - sum(.mixProb))
  } else if (length(.mixProb) == .nMix) {
    .mixProbabilities <- .mixProb
  } else {
    .mixProbabilities <- rep(1.0 / .nMix, .nMix)
  }
  env$mixProbabilities <- .mixProbabilities

  # a component-owned eta is reported conditional on its own component, and is
  # 0 for subjects of the other components, which never apply it
  .owner <- .mixEtaOwner(ui)[.etaNames]
  .owner[is.na(.owner)] <- 0L
  .etaMix <- .saemMixCompEtas(.saem, ui, .etaNames, .nMix)
  .compEtas <- lapply(seq_len(.nMix), function(k) {
    .m <- as.matrix(.etaObf[, .etaNames, drop = FALSE])
    .own <- which(.owner == k)
    if (!is.null(.etaMix) && length(.own) > 0L) {
      .m[, .own] <- .etaMix[[k]][, .own]
    }
    .m[, .owner > 0L & .owner != k] <- 0
    .m
  })
  if (any(.owner > 0L)) {
    .best <- as.matrix(.etaObf[, .etaNames, drop = FALSE])
    for (.k in seq_len(.nMix)) {
      .w <- which(.bestMix == .k)
      .best[.w, ] <- .compEtas[[.k]][.w, , drop = FALSE]
    }
    .etaObf[, .etaNames] <- .best
    env$etaObf <- .etaObf
    if (!is.null(env$.etaMatBase)) {
      .c <- intersect(colnames(env$.etaMatBase), .etaNames)
      env$.etaMatBase[, .c] <- .best[, .c]
    }
    # .etaMat repeats the subjects once per component; each block takes that
    # component's etas
    if (!is.null(env$.etaMat) && nrow(env$.etaMat) == .nSub * .nMix) {
      .c <- intersect(colnames(env$.etaMat), .etaNames)
      for (.k in seq_len(.nMix)) {
        env$.etaMat[(.k - 1L) * .nSub + seq_len(.nSub), .c] <- .compEtas[[.k]][, .c]
      }
    }
  }

  # Create mixList: one data frame per mixture component
  .mixList <- lapply(seq_len(.nMix), function(k) {
    .df <- as.data.frame(.compEtas[[k]])
    .prob <- .mixWeights[, k]
    .ret <- cbind(data.frame(ID = .etaObf$ID), .df, data.frame(prob = .prob))
    names(.ret) <- c("ID", .etaNames, "prob")
    row.names(.ret) <- NULL
    .ret
  })
  names(.mixList) <- paste0("mix", seq_len(.nMix))

  # a hard (0/1) membership carries no per-class likelihood to compare, and
  # soft weights can come from one iteration's draws, which overstates the evidence: this
  # pair check can miss a merge but not invent one
  .w <- as.matrix(.mixWeights)
  .ll <- NULL
  if (!all(.w == 0 | .w == 1)) {
    .ll <- suppressWarnings(log(.w) - rep(log(.mixProbabilities), each = .nSub))
  }
  .chk <- .mixCollapseCheck(.w, .ll)
  # one iteration's draws can spread merged classes; prefer the averaged weights
  .avg <- .saem$mixWeightsAvg
  .mixMergeCheck(if (is.matrix(.avg) && identical(dim(.avg), dim(.w))) .avg else .w, .chk)

  # Create mixNum: best mixture assignment per subject (1-indexed)
  .mixNum <- data.frame(ID = .etaObf$ID, mixnum = as.integer(.bestMix))
  row.names(.mixNum) <- NULL

  # Assign ranef:
  .ranef <- as.data.frame(.etaObf[, .etaNames, drop = FALSE])
  .ranef <- cbind(data.frame(ID = .etaObf$ID), .ranef)
  .ranef$mixnum <- as.integer(.bestMix)
  assign("ranef", .ranef, envir = env)

  assign("mixList", .mixList, envir = env)
  assign("mixNum", .mixNum, envir = env)

  # Calculate Expected ETAs for shrinkage
  .etaExpected <- as.data.frame(.etaObf[, .etaNames, drop = FALSE])
  for (.n in names(.etaExpected)) {
    .etaExpected[[.n]] <- 0
  }
  for (.m in .mixList) {
    for (.n in names(.etaExpected)) {
      if (.n %in% names(.m)) {
        .etaExpected[[.n]] <- .etaExpected[[.n]] + .m[[.n]] * .m$prob
      }
    }
  }
  .etaExpected <- cbind(data.frame(ID = .etaObf$ID), .etaExpected)
  assign("etaExpected", .etaExpected, envir = env)

  # Store iCov for the table/solve step: rxode2 reads 'mixest' from iCov to
  # fix each individual's mixture component during ODE solving.
  .iCov <- data.frame(ID = as.integer(.mixNum$ID), mixest = .mixNum$mixnum)
  assign("mixIcov", .iCov, envir = env)

  invisible(NULL)
}

#' Back-transform mixture probability columns in the "Back-Transformed" rows of parHistData
#'
#' C++ applies exp/expit for known transforms in "Back-Transformed" rows but
#' leaves mixture (mlogit-scale) parameters raw; this corrects just those
#' columns via \code{rxode2::mexpit()}. "Scaled"/"Unscaled" rows are left
#' untouched at their mlogit values.
#'
#' @param parHist data frame returned by C++ \code{parHistData()}
#' @param mixColNames character vector of column names to back-transform
#' @return \code{parHist} with mixture columns corrected in "Back-Transformed" rows
#' @noRd
#' @author Matthew L. Fidler
.backTransformParHistMix <- function(parHist, mixColNames) {
  .mixCols <- match(mixColNames, names(parHist))
  .mixCols <- .mixCols[!is.na(.mixCols)]
  if (length(.mixCols) == 0L) {
    return(parHist)
  }
  .btRows <- as.character(parHist$type) == "Back-Transformed"
  if (!any(.btRows)) {
    return(parHist)
  }
  .mlogitMat <- as.matrix(parHist[.btRows, .mixCols, drop = FALSE])
  .nBt <- sum(.btRows)
  .nMix <- length(.mixCols)
  # matrix() with explicit dims handles single-row/single-column edge cases
  # that apply()+t() alone mishandle.
  parHist[.btRows, .mixCols] <- matrix(
    t(apply(.mlogitMat, 1L, function(.row) rxode2::mexpit(.row)[seq_len(.nMix)])),
    nrow = .nBt,
    ncol = .nMix
  )
  parHist
}

#' Jacobian of the mexpit (softmax) map, d(p_j)/d(t_l)
#'
#' `p = mexpit(t)` is a softmax over the `K-1` free coordinates, so
#' `d(p_j)/d(t_l) = p_j*(delta_jl - p_l)`, i.e. `diag(p) - p p'`.  It is the
#' same matrix wherever a mixture quantity moves between the mlogit scale the
#' proportions are estimated on and the probability scale they are reported on,
#' so it is defined once here.
#'
#' @param p the free mixture probabilities
#' @return the `(K-1) x (K-1)` Jacobian
#' @noRd
#' @author Matthew L. Fidler
.mixProbJacobian <- function(p) {
  diag(p, nrow = length(p)) - outer(p, p)
}

#' Rotate a covariance's mixture-proportion block onto the probability scale
#'
#' The proportions are estimated as a multinomial logit, so the covariance a
#' covariance method produces is on that scale while the reported estimate is a
#' probability.  \code{p = mexpit(t)} is a softmax over the \code{K-1} free
#' coordinates, whose Jacobian is \code{dp_j/dt_l = p_j*(delta_jl - p_l)}, i.e.
#' \code{J = diag(p) - p \%*\% t(p)}.  The FULL Jacobian is used, not its
#' diagonal: the off-diagonal terms are what carry the proportions'
#' cross-covariances -- with each other and with the structural thetas -- onto
#' the reported scale.
#'
#' Same principle as \code{covFull}, which reports Omega on the natural
#' variance scale rather than the \code{chol(solve(omega))} estimation scale.
#'
#' @param cov covariance matrix with dimnames
#' @param mixNames mixture-proportion parameter names, in THETA-slot order
#' @param p free mixture probabilities, in \code{mixNames} order
#' @return \code{cov} with the mixture rows/columns on the probability scale;
#'   unchanged when there is no mixture block to rotate
#' @noRd
#' @author Matthew L. Fidler
.mixCovToProbScale <- function(cov, mixNames, p) {
  if (!is.matrix(cov) || length(mixNames) == 0L) {
    return(cov)
  }
  if (is.null(rownames(cov))) {
    return(cov)
  }
  .i <- match(mixNames, rownames(cov))
  if (length(p) != length(.i) || !all(is.finite(p))) {
    return(cov)
  }
  # A proportion can be absent from THIS matrix while others are present -- a
  # fix()ed proportion is dropped by skipCov, and covR/covS can drop a singular
  # direction.  Rotate the subset that IS here rather than bailing on the whole
  # matrix: aborting left the remaining proportions reported on the mlogit
  # scale (measured 0.265 where the probability scale is 0.063).  Holding the
  # absent coordinates fixed makes the correct Jacobian exactly the submatrix.
  .keep <- !is.na(.i)
  if (!any(.keep)) {
    return(cov)
  }
  .J <- .mixProbJacobian(p)[.keep, .keep, drop = FALSE]
  .A <- diag(1, nrow(cov))
  .A[.i[.keep], .i[.keep]] <- .J
  .out <- .A %*% cov %*% t(.A)
  dimnames(.out) <- dimnames(cov)
  .out
}

#' Rotate a fit's installed covariance onto the probability scale
#'
#' The pre-final table hook rotates \code{env$cov}, but the \code{covFull} and
#' analytic installers (\code{.foceiInstallFdFullCov} /
#' \code{.foceiInstallAnalyticCov}) then REPLACE it wholesale with a matrix
#' still on the mlogit estimation scale, so the hook's rotation is gone by the
#' time \code{.updateParFixed()} reads it.  This runs between the two and covers
#' whichever matrix ended up installed, plus the \code{covR}/\code{covS}/
#' \code{covRS} diagnostics so they stay on one scale.
#'
#' This is the ONLY fit-time rotation, so no matrix is rotated twice: the native
#' C++ covariance and both installers' output all arrive here on the mlogit
#' scale.  Post-fit \code{setCov()} installs rotate separately, in
#' \code{.covInstallResult()}, on a matrix the recompute engine produced.
#'
#' @param env fit environment
#' @return invisible \code{NULL}; called for its side effects on \code{env}
#' @noRd
#' @author Matthew L. Fidler
.mixInstallProbScaleCov <- function(env) {
  # a covariance handed in by the caller is already on the reported scale
  if (isTRUE(tryCatch(get(".mixCovPreRotated", envir = env, inherits = FALSE), error = function(e) FALSE))) {
    return(invisible(NULL))
  }
  .mix <- .mixEnvPieces(env)
  if (is.null(.mix)) {
    return(invisible(NULL))
  }
  .mp <- .mix$names
  .p <- .mix$p
  for (.n in c("cov", "covR", "covS", "covRS")) {
    if (!exists(.n, envir = env, inherits = FALSE)) {
      next
    }
    .cur <- get(.n, envir = env)
    if (!is.matrix(.cur)) {
      next
    }
    assign(.n, .mixCovToProbScale(.cur, .mp, .p), envir = env)
  }
  # the covFull/analytic installers cache the shape they did not install; those
  # entries were taken before this rotation, and setCov() reinstalls them as-is
  if (exists("covList", envir = env, inherits = FALSE)) {
    .cl <- get("covList", envir = env)
    for (.n in names(.cl)) {
      if (is.matrix(.cl[[.n]])) .cl[[.n]] <- .mixCovToProbScale(.cl[[.n]], .mp, .p)
    }
    assign("covList", .cl, envir = env)
  }
  # the condition numbers were taken from the mlogit-scale matrix
  .nlmixr2CovConditionUpdate(env)
  .mixRefreshSeFromCov(env, .mp, .mix$idx)
  .mixWarnBoundary(.mix$pi)
  invisible(NULL)
}

#' Refresh the mixture rows of se/popDf from the rotated covariance
#'
#' \code{foceiFinalizeTables} fills \code{se}/\code{popDf} from the covariance
#' as it stood BEFORE the probability-scale rotation, and
#' \code{.updateParFixed()} reads \code{popDf} -- so without this the reported
#' SE stays on the mlogit estimation scale while the estimate beside it is a
#' probability.
#'
#' @param env fit environment
#' @param mixNames mixture-proportion parameter names, in THETA-slot order
#' @param mixIdx their positions in the theta vector, same order as
#'   \code{mixNames}
#' @return invisible \code{NULL}; called for its side effects on \code{env}
#' @noRd
#' @author Matthew L. Fidler
.mixRefreshSeFromCov <- function(env, mixNames, mixIdx) {
  .cov <- tryCatch(get("cov", envir = env, inherits = FALSE), error = function(e) NULL)
  .mixIdx <- mixIdx
  if (!is.matrix(.cov) || is.null(rownames(.cov)) || is.null(.mixIdx) || length(.mixIdx) != length(mixNames)) {
    return(invisible(NULL))
  }
  .w <- match(mixNames, rownames(.cov))
  # refresh the proportions that ARE in this covariance; one can be absent (a
  # fix()ed proportion is dropped by skipCov) without invalidating the rest
  .keep <- !is.na(.w)
  if (!any(.keep)) {
    return(invisible(NULL))
  }
  .w <- .w[.keep]
  .mixIdx <- .mixIdx[.keep]
  .newSe <- sqrt(diag(.cov))[.w]
  if (exists("se", envir = env, inherits = FALSE)) {
    .se <- get("se", envir = env)
    if (length(.se) >= max(.mixIdx)) {
      .se[.mixIdx] <- .newSe
      assign("se", .se, envir = env)
    }
  }
  if (!exists("popDf", envir = env, inherits = FALSE)) {
    return(invisible(NULL))
  }
  .pd <- get("popDf", envir = env)
  if (!is.data.frame(.pd) || nrow(.pd) < max(.mixIdx) || !("SE" %in% names(.pd))) {
    return(invisible(NULL))
  }
  .pd[["SE"]][.mixIdx] <- .newSe
  if ("%RSE" %in% names(.pd)) {
    .e <- .pd[["Estimate"]][.mixIdx]
    .pd[["%RSE"]][.mixIdx] <-
      ifelse(is.finite(.e) & .e != 0, abs(.newSe / .e) * 100, NA_real_)
  }
  assign("popDf", .pd, envir = env)
  invisible(NULL)
}

#' Put a mixture proportion's confidence interval on the logit scale
#'
#' A proportion's reported estimate IS a probability, so the generic
#' \code{backTransform(est +/- z*SE)} interval is symmetric on (0, 1) and walks
#' straight out of it -- a fit reported \code{p1 = 0.648 (-0.045, 1.34)}.  It is
#' also built from the covariance as it stood BEFORE the probability-scale
#' rotation, so it does not even agree with the SE printed beside it.
#'
#' Both are fixed by taking the interval where the parameter is actually
#' estimated: \code{expit(logit(p) +/- z*SE_p/(p(1-p)))}, using the REPORTED SE
#' so the two columns are consistent.  The result is inside (0, 1) by
#' construction and asymmetric, which is the honest shape near a boundary.
#'
#' @param ui the fit's rxode2 ui
#' @param popDf parameter table carrying Estimate/SE/CI columns
#' @param ci confidence level
#' @return \code{popDf} with the mixture rows' CI columns replaced
#' @noRd
#' @author Matthew L. Fidler
.mixParFixedCi <- function(ui, popDf, ci = 0.95) {
  .mp <- tryCatch(ui$mixProbs, error = function(e) NULL)
  if (is.null(.mp) || length(.mp) == 0L) {
    return(popDf)
  }
  if (!is.data.frame(popDf) || is.null(rownames(popDf))) {
    return(popDf)
  }
  if (!all(c("Estimate", "SE", "CI Lower", "CI Upper") %in% names(popDf))) {
    return(popDf)
  }
  if (!(length(ci) == 1L && is.numeric(ci) && is.finite(ci))) {
    ci <- 0.95
  }
  .qn <- stats::qnorm(1 - (1 - ci) / 2)
  for (.n in intersect(.mp, rownames(popDf))) {
    .p <- popDf[.n, "Estimate"]
    .s <- popDf[.n, "SE"]
    if (!is.finite(.p) || !is.finite(.s) || .p <= 0 || .p >= 1) {
      next
    }
    .j <- .p * (1 - .p) # dp/d(logit p)
    if (!is.finite(.j) || .j <= 0) {
      next
    }
    .sl <- .s / .j # SE on the logit scale
    popDf[.n, "CI Lower"] <- rxode2::expit(rxode2::logit(.p) - .qn * .sl)
    popDf[.n, "CI Upper"] <- rxode2::expit(rxode2::logit(.p) + .qn * .sl)
  }
  popDf
}

#' Note when a mixture proportion sits near 0 or 1
#'
#' The probability-scale SE is \code{J Sigma J'} with \code{J = diag(p) - p p'},
#' so it is scaled by \code{p(1-p)} and goes to ZERO as a proportion approaches
#' a boundary.  That is the correct delta-method answer but it reads as
#' certainty, when in truth the Wald approximation has simply stopped being
#' meaningful there (the real interval is strongly asymmetric).  Say so rather
#' than let a vanishing SE be taken for precision.
#'
#' @param p the mixture probabilities to check
#' @return invisible \code{NULL}; called for the warning
#' @noRd
#' @author Matthew L. Fidler
.mixWarnBoundary <- function(p) {
  .p <- p[is.finite(p)]
  if (length(.p) == 0L || !any(.p < 0.01 | .p > 0.99)) {
    return(invisible(NULL))
  }
  .covWarn("mixture proportion near 0/1; its SE is shrunk by the p(1-p) scale")
  invisible(NULL)
}

#' Read a fit environment's mixture pieces, or NULL if it has none usable
#'
#' Both covariance consumers need the same three things off a fit env -- the
#' proportion parameter names, the free probabilities, and the per-subject
#' responsibility matrix -- with the same consistency checks between them.
#'
#' @param env fit environment
#' @param needResp when \code{TRUE} also require \code{$mixList} and return the
#'   responsibility matrix
#' @return list with \code{names}, \code{p} (free probabilities) and, when
#'   requested, \code{r} (subjects x components); \code{NULL} if unavailable
#' @noRd
#' @author Matthew L. Fidler
.mixEnvPieces <- function(env, needResp = FALSE) {
  .ui <- tryCatch(env$ui, error = function(e) NULL)
  if (is.null(.ui)) {
    return(NULL)
  }
  .idx <- tryCatch(.ui$thetaMixIndex, error = function(e) NULL)
  if (is.null(.idx) || length(.idx) == 0L) {
    return(NULL)
  }
  # Name the proportions by their THETA slot, not by ui$mixProbs.  The two are
  # the same set but NOT the same order: mixProbs follows the mix() call while
  # thetaMixIndex follows ini(), and everything downstream -- the covariance's
  # rows, op_focei.mixProb, $mixProbabilities, and the se/popDf rows -- is keyed
  # on the theta slot.  Using mixProbs to index a theta-ordered covariance puts
  # the Jacobian on the wrong rows whenever ini() lists them in a different
  # order than mix() uses them.
  .mp <- tryCatch(names(.ui$theta)[.idx], error = function(e) NULL)
  if (is.null(.mp) || length(.mp) != length(.idx) || anyNA(.mp)) {
    return(NULL)
  }
  .pi <- tryCatch(env$mixProbabilities, error = function(e) NULL)
  if (is.null(.pi) || length(.pi) != length(.mp) + 1L || !all(is.finite(.pi))) {
    return(NULL)
  }
  # which of them were actually ESTIMATED: a fix()ed proportion is still in
  # thetaMixIndex, but it has no covariance row and must not be given one
  .fx <- tryCatch(
    {
      .idf <- .ui$iniDf
      .w <- match(.mp, .idf$name)
      .v <- if (is.null(.idf$fix)) rep(FALSE, length(.w)) else .idf$fix[.w]
      .v[is.na(.v)] <- FALSE
      .v
    },
    error = function(e) rep(FALSE, length(.mp))
  )
  .ret <- list(names = .mp, idx = .idx, p = .pi[seq_along(.mp)], pi = .pi, fixed = .fx)
  if (!needResp) {
    return(.ret)
  }
  .ml <- tryCatch(env$mixList, error = function(e) NULL)
  if (is.null(.ml) || length(.ml) != length(.pi)) {
    return(NULL)
  }
  .r <- try(do.call(cbind, lapply(.ml, function(.z) .z$prob)), silent = TRUE)
  if (inherits(.r, "try-error") || !is.matrix(.r) || ncol(.r) != length(.pi)) {
    return(NULL)
  }
  .ret$r <- .r
  .ret
}

#' Probability-scale covariance of the mixture proportions from responsibilities
#'
#' NONMEM 7 Technical Guide eq. (7.51): the mixture parameters' information is
#' the outer product of the per-subject scores, \code{sum_i (r_i - p)(r_i - p)'}
#' on the mlogit scale.  Its inverse is rotated onto the probability scale with
#' the same full Jacobian every other method uses.
#'
#' @param r matrix of per-subject responsibilities, one column per FREE component
#' @param p free mixture probabilities
#' @return the probability-scale covariance block, or \code{NULL} if it is not
#'   invertible / not a usable covariance
#' @noRd
#' @author Matthew L. Fidler
.mixProbCovBlock <- function(r, p) {
  .d <- sweep(r, 2, p, "-")
  .blk <- try(solve(t(.d) %*% .d), silent = TRUE)
  if (inherits(.blk, "try-error") || !all(is.finite(.blk))) {
    return(NULL)
  }
  .j <- .mixProbJacobian(p)
  .blk <- .j %*% .blk %*% t(.j)
  if (!all(is.finite(.blk)) || any(diag(.blk) <= 0)) {
    return(NULL)
  }
  .blk
}

#' Append a mixture-proportion block to a covariance that has none
#'
#' \code{saem} excludes the mixture proportions from its kernel parameter vector
#' (they are updated by a separate EM step), so its Louis/linFim covariance has
#' no mixture rows at all and \code{p1} reports \code{SE = NA}.
#'
#' The block is NONMEM 7 Technical Guide eq. (7.51): the mixture parameters'
#' information is the outer product of the per-subject scores,
#' \code{sum_i (r_i - p)(r_i - p)'} on the mlogit scale, with \code{r_i} the
#' subject's posterior responsibilities -- which the fit already carries in
#' \code{$mixList}.  Its inverse is rotated onto the probability scale with the
#' same full Jacobian every other method uses.
#'
#' The cross terms (7.52)-(7.54) are NOT formed: they need per-subject scores for
#' the other parameters on the same footing, which the SAEM covariance does not
#' expose.  The appended block is therefore uncorrelated with the structural
#' parameters, so these SEs ignore that correlation and are mildly optimistic.
#' Measured against a focei fit of the same data, where the cross terms ARE
#' available, the difference is a couple of percent.
#'
#' @param env fit environment
#' @return invisible \code{NULL}; called for its side effects on \code{env}
#' @noRd
#' @author Matthew L. Fidler
.mixCovAppendBlock <- function(env) {
  .mix <- .mixEnvPieces(env, needResp = TRUE)
  if (is.null(.mix)) {
    return(invisible(NULL))
  }
  .pi <- .mix$pi
  .r <- .mix$r
  .cov <- tryCatch(get("cov", envir = env, inherits = FALSE), error = function(e) NULL)
  if (!is.matrix(.cov) || is.null(rownames(.cov))) {
    return(invisible(NULL))
  }
  if (any(.mix$names %in% rownames(.cov))) {
    return(invisible(NULL))
  } # already covered
  # only the ESTIMATED proportions get a row: a fix()ed one has no uncertainty
  # to report, and appending one would give a parameter that was never estimated
  # a non-zero SE
  .free <- which(!.mix$fixed)
  if (length(.free) == 0L) {
    return(invisible(NULL))
  }
  .mp <- .mix$names[.free]
  # An information matrix reports the precision of a MAXIMUM-likelihood estimate.
  # The mixture score is s_l = sum_i (r_il - p_l), so the fixed point is s == 0;
  # away from it the block is a confident-looking number attached to an estimate
  # that is not an MLE.  Refuse rather than report it, and say why -- saem can
  # land far off this (its proportions are updated by a separate EM step,
  # outside the kernel that converged everything else).
  #
  # Judge it by the SCORE STATISTIC s' solve(I) s, not by |mean(r) - p|: the
  # score is N*(mean(r) - p), so any absolute tolerance on the mean silently
  # loosens with the number of subjects (0.01 is a score of 1 at N=100 and 100
  # at N=10000).  s' I^-1 s is on a chi-square scale and does not drift with N.
  .d <- sweep(.r[, .free, drop = FALSE], 2, .pi[.free], "-")
  .s <- colSums(.d)
  .stat <- tryCatch(as.numeric(crossprod(.s, solve(crossprod(.d), .s))), error = function(e) NA_real_)
  if (!is.finite(.stat) || .stat > 1e-3) {
    # warning() IS how a note reaches the fit's $runInfo -- every warning raised
    # during a run is collected there.  Assigning env$runInfo directly instead
    # does NOT work: the later table assembly overwrites it.  Kept under 75
    # characters so it renders on one line, and unprefixed (the fit already
    # reports which method was run).
    .covWarn("mixture proportion SE skipped; not at the score-zero point")
    return(invisible(NULL))
  }
  .blk <- .mixProbCovBlock(.r[, .free, drop = FALSE], .pi[.free])
  if (is.null(.blk)) {
    return(invisible(NULL))
  }
  .n <- nrow(.cov)
  .out <- matrix(0, .n + length(.mp), .n + length(.mp))
  .out[seq_len(.n), seq_len(.n)] <- .cov
  # .free indexes the FULL mixture set; the appended block is only the estimated
  # subset, so place it by its own position
  .out[.n + seq_along(.mp), .n + seq_along(.mp)] <- .blk
  .nm <- c(rownames(.cov), .mp)
  dimnames(.out) <- list(.nm, .nm)
  assign("cov", .out, envir = env)
  .nlmixr2CovConditionUpdate(env)
  .updateParFixedRefreshSeFromCov(env, .out, onlyMissing = TRUE)
  .mixWarnBoundary(.pi)
  invisible(NULL)
}

#' Pre-final parameter table hook: back-transform mixture probability parameters
#'
#' Registered via \code{preFinalParTableHooksAdd()}; converts mixture
#' probability parameters from mlogit scale to natural probability scale in
#' \code{env$theta$theta}. The full probability vector (including the implicit
#' last component) is stored in \code{env$mixProbabilities}, which
#' \code{.mixFix()} and \code{.mixInstallProbScaleCov()} both read.  The
#' covariance is rotated onto the probability scale later, by
#' \code{.mixInstallProbScaleCov()} -- not here, because the covFull/analytic
#' installers replace \code{env$cov} after this hook runs.
#'
#' @param env Fit environment containing \code{mixIdx} and \code{theta}
#' @return invisible \code{NULL}; called for its side effects on \code{env}
#' @noRd
#' @author Matthew L. Fidler
.aaaPostEstimationMixBacktransform <- function(env) {
  .mixIdx <- try(get("mixIdx", envir = env), silent = TRUE)
  if (inherits(.mixIdx, "try-error")) {
    return(invisible(NULL))
  }
  if (length(.mixIdx) == 0L) {
    return(invisible(NULL))
  }
  # saem reports the proportions already on the natural scale (env$mixProbNatural,
  # set by .getSaemTheta()); mexpit()-ing them again silently reports
  # expit(p) instead of p and breaks the p == mean_i r_i identity (#1058).
  if (isTRUE(env$mixProbNatural)) {
    return(invisible(NULL))
  }

  .thetaDf <- env$theta
  if (is.null(.thetaDf) || !is.data.frame(.thetaDf)) {
    return(invisible(NULL))
  }

  .mlogitVals <- .thetaDf$theta[.mixIdx]
  .probs <- rxode2::mexpit(.mlogitVals)

  .thetaDf$theta[.mixIdx] <- .probs[seq_along(.mixIdx)]
  env$theta <- .thetaDf
  # append implicit last component: mexpit only returns the n explicit
  # probabilities, and .mixFix uses length() as nMix.
  env$mixProbabilities <- c(.probs, 1 - sum(.probs))

  if (exists("parHistData", envir = env) && exists("thetaNames", envir = env)) {
    .phd <- env$parHistData
    if (is.data.frame(.phd) && nrow(.phd) > 0L) {
      env$parHistData <- .backTransformParHistMix(.phd, env$thetaNames[.mixIdx])
    }
  }

  invisible(NULL)
}
preFinalParTableHooksAdd(".aaaPostEstimationMixBacktransform", .aaaPostEstimationMixBacktransform)


#' @export
rxUiGet.thetaIniMix <- function(x, ...) {
  .ui <- x[[1]]
  .theta <- .ui$theta
  if (length(.ui$mixProbs) > 0) {
    .p <- .theta[.ui$mixProbs]
    if (all(.p >= 0 & .p <= 1) && sum(.p) <= 1.0) {
      .theta[.ui$mixProbs] <- rxode2::mlogit(.p)
    } else {
      # stop() (not warning()): an invalid value would silently reach
      # focei's initial parameter vector on the wrong scale with a
      # confusing downstream error, and warnings are dropped by
      # .collectWarn() when the fit ultimately errors out.
      stop(
        "initial mixture probabilities are invalid (must each be in [0, 1] ",
        "and sum to no more than 1): ",
        paste(signif(.p, 3), collapse = ", "),
        call. = FALSE
      )
    }
  }
  .theta
}
attr(rxUiGet.thetaIniMix, "rstudio") <- stats::setNames(1, "a")

#' @export
rxUiGet.thetaMixIndex <- function(x, ...) {
  .ui <- x[[1]]
  if (length(.ui$mixProbs) == 0) {
    return(integer(0))
  }
  # COMPONENT order (the order the proportions appear in the mix() call), not
  # ini() order.  Every consumer reads mixIdx[m] as "component m's theta slot":
  # op_focei.mixProb[m] is component m's proportion, .getMixFromLog() maps the
  # slots through mexpit() positionally, and .aaaPostEstimationMixBacktransform
  # writes probs[m] back to slot mixIdx[m].
  #
  # which(names %in% mixProbs) returns ASCENDING theta positions, i.e. ini()
  # order, so declaring the proportions in a different order than mix() uses
  # them silently attached each component's proportion to the other's name --
  # mix(a, p1, b, p2, c) with ini({p2; p1}) reported fixef()["p1"] as
  # component 2's proportion.  match() keeps mixProbs' own (component) order.
  match(.ui$mixProbs, names(.ui$theta))
}
attr(rxUiGet.thetaMixIndex, "rstudio") <- 1L
