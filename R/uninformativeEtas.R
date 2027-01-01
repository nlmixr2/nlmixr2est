#' @export
rxUiGet.transUE <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .w <- which(.iniDf$neta1 == .iniDf$neta2)
  if (length(.w) == 0L) {
    return(NULL)
  }
  .n <- .iniDf$name[.w]
  .muRef <- .saemMuRef(.ui)$mu
  vapply(
    .n,
    function(cur) {
      .w <- which(.muRef$eta == cur)
      if (length(.w) == 0L) {
        return(cur)
      }
      .muRef$theta[.w]
    },
    character(1),
    USE.NAMES = TRUE
  )
}
attr(rxUiGet.transUE, "rstudio") <- c(eta.ka = "tka")

#' Get the parameter values for uninformative eta calculation
#'
#' @param name name of the eta parameter
#' @param ui rxode2 user interface object
#' @param pm plus or minus values
#' @param plus High estimate if `TRUE`, low if `FALSE`, middle if `NA`
#'
#' @param saem is this a saem-style mu-referenced model?
#'
#' @return the named parameter value for plus/minus/mid calculation
#'
#' @noRd
#'
#' @author Matthew L. Fidler
.getMuValForUE <- function(name, trans, ui, pm, plus = TRUE, saem = TRUE, retName = FALSE) {
  if (!saem || name %in% .saemMuRef(ui)$nonMuEtas) {
    if (retName) {
      return(name)
    }
    if (is.na(plus)) {
      return(setNames(0, name))
    } else if (plus) {
      return(pm[name])
    } else {
      return(-pm[name])
    }
  }
  .n2 <- trans[name]
  .v0 <- ui$theta[.n2]
  if (retName) {
    return(.n2)
  }
  if (is.na(plus)) {
    setNames(.v0, .n2)
  } else if (plus) {
    setNames(.v0 + pm[name], .n2)
  } else {
    setNames(.v0 - pm[name], .n2)
  }
}
#' Get the low, middle, and hi subject values based on etas
#'
#' @param ui user interface function
#' @param data data.frame that will be used for fitting, or its `rxEtTran` table
#' @param alpha The alpha value to scale the interval from -1 to 1
#'   when choosing the quadrature points
#' @param saem boolean indicating if the model is a mu-referenced.
#' @param q plus or minus quadrature
#' @return a list with `trans` (eta-to-model-par translation, used in
#'   mu-referenced algorithms like `saem`), `dat` (rxode2-translated
#'   dataset via `etTrans`), and `param` (full parameter list to solve)
#'
#' @noRd
#' @author Matthew L. Fidler
.uninformativeEtasExpand <- function(ui, data, trans, alpha = 0.05, saem = TRUE, q = sqrt(3 / 5)) {
  .trans <- if (inherits(data, "rxEtTran")) data else rxode2::etTrans(data, ui)
  .lst <- attr(class(.trans), ".rxode2.lst")
  .n <- .lst$nid
  .iniDf <- ui$iniDf
  .eta <- .iniDf[which(.iniDf$neta1 == .iniDf$neta2), ]

  .pm <- setNames(qnorm(1 - alpha / 2) * sqrt(.eta$est) * q, .eta$name)

  .neta <- length(.eta$name)

  .nn <- trans

  .p <- do.call(
    "rbind",
    lapply(seq_len(.n), function(i) {
      as.data.frame(t(vapply(
        names(.pm),
        .getMuValForUE,
        ui = ui,
        pm = .pm,
        plus = TRUE,
        saem = saem,
        trans = trans,
        double(1),
        USE.NAMES = FALSE
      )))
    })
  )
  names(.p) <- .nn

  .m <- do.call(
    "rbind",
    lapply(seq_len(.n), function(i) {
      as.data.frame(t(vapply(
        names(.pm),
        .getMuValForUE,
        ui = ui,
        pm = .pm,
        plus = FALSE,
        saem = saem,
        trans = trans,
        double(1),
        USE.NAMES = FALSE
      )))
    })
  )
  names(.m) <- .nn

  .z <- do.call(
    "rbind",
    lapply(seq_len(.n), function(i) {
      as.data.frame(t(vapply(
        names(.pm),
        .getMuValForUE,
        ui = ui,
        pm = .pm,
        plus = NA,
        saem = saem,
        trans = trans,
        double(1),
        USE.NAMES = FALSE
      )))
    })
  )
  names(.z) <- .nn
  .env <- new.env(parent = emptyenv())
  .env$sim.id <- 1L
  .etas <- do.call(
    "rbind",
    lapply(.nn, function(nm) {
      .df <- rbind(.m, .z, .p)
      for (cur in .nn) {
        if (cur == nm) {
          next
        }
        .df[[cur]] <- c(.z[[cur]], .z[[cur]], .z[[cur]])
      }
      .df$rxW <- which(nm == .nn)
      .df$rxPmz <- c(rep(-1L, .n), rep(0L, .n), rep(1L, .n))
      .df$id <- c(seq_len(.n), seq_len(.n), seq_len(.n))
      .df$sim.id <- .env$sim.id
      .tmp <- rep(.env$sim.id, .n)
      .env$sim.id <- .env$sim.id + 1L
      .tmp <- c(.tmp, rep(.env$sim.id, .n))
      .env$sim.id <- .env$sim.id + 1L
      .tmp <- c(.tmp, rep(.env$sim.id, .n))
      .env$sim.id <- .env$sim.id + 1L
      .df$sim.id <- .tmp
      .df
    })
  )

  .fullN <- unique(c(names(.etas), names(ui$theta)))
  .full <- .etas
  for (n in .fullN) {
    if (n %in% names(.full)) {
      next
    }
    .full[[n]] <- ui$theta[n]
  }

  list(trans = setNames(names(.pm), .nn), dat = .trans, param = .full, n = .n, neta = .neta)
}

.uninformativeEtas <- function(
  ui,
  handleUninformativeEtas = TRUE,
  data,
  model,
  alpha = 0.05,
  saem = TRUE,
  q = sqrt(3 / 5),
  rxControl = NULL,
  tol = 1e-7
) {
  .rxControl <- rxControl
  if (is.null(rxControl)) {
    .rxControl <- rxode2::rxControl()
  }
  if (saem) {
    ui <- rxode2::assertRxUi(ui)
    if (length(ui$mixProbs) > 0) {
      .nMix <- length(ui$mixProbs) + 1L
      # a plain covariate for the pruned solve, set per component below; a
      # `mixest` column is not needed, and older rxode2 rejects one next to
      # any other covariate
      data$mymixest <- 1L
    }
    if (length(ui$mixProbs) == 0) {
      # one translation, for the model that is solved
      data <- .nmEtTransSolve(data, model, .rxControl, dropUnits = TRUE, allTimeVar = TRUE)
    }
    .trans <- rxUiGet.transUE(list(ui))
    .pars <- .uninformativeEtasExpand(ui, data, trans = .trans, alpha = alpha, saem = TRUE, q = q)
    if (!handleUninformativeEtas) {
      .lst <- attr(class(.pars$dat), ".rxode2.lst")
      .n <- .lst$nid
      .mat <- matrix(
        rep(1L, .n * length(.pars$trans)),
        nrow = .n,
        ncol = length(.pars$trans),
        dimnames = list(NULL, .pars$trans)
      )
      return(.mat)
    }
    .minfo("calculate uninformed etas")
    .rxControl$returnType <- setNames(2L, "data.frame")
    # Get the predictions at +- etas
    .lst <- attr(class(.trans), ".rxode2.lst")

    if (length(ui$mixProbs) > 0) {
      # Build pruned model and replace mix() with mymixest expression; a
      # general likelihood probes its loglik (as saem's own model does), or an
      # eta on a residual parameter looks uninformative and is never sampled
      if (.saemGeneralLik(ui)) {
        .oldLlik <- nlmixr2global$rxPredLlik
        nlmixr2global$rxPredLlik <- TRUE
        on.exit(nlmixr2global$rxPredLlik <- .oldLlik, add = TRUE)
      }
      .prunedStr <- paste(c(.foceiPrune(list(ui)), "tad=tad()", "dosenum=dosenum()", ""), collapse = "\n")
      parsed <- as.list(parse(text = .prunedStr))

      .replaceMix <- function(expr) {
        if (is.call(expr)) {
          if (expr[[1]] == quote(mix)) {
            .nargs <- length(expr) - 1L
            .nops <- (.nargs + 1L) / 2L
            .sumExpr <- NULL
            for (i in seq_len(.nops)) {
              .val <- .replaceMix(expr[[2 * i]])
              .mixestTerm <- bquote(.(.val) * (mymixest == .(as.double(i))))
              if (is.null(.sumExpr)) {
                .sumExpr <- .mixestTerm
              } else {
                .sumExpr <- bquote(.(.sumExpr) + .(.mixestTerm))
              }
            }
            return(.sumExpr)
          } else {
            for (i in seq_along(expr)) {
              if (i == 1) {
                next
              }
              expr[[i]] <- .replaceMix(expr[[i]])
            }
            return(expr)
          }
        } else if (identical(expr, quote(mixest))) {
          # the pruned model is not a mixture, so read the assignment directly
          quote(mymixest)
        } else if (identical(expr, quote(mixnum))) {
          as.double(.nMix)
        } else {
          return(expr)
        }
      }

      replaced <- lapply(parsed, .replaceMix)
      modelCode <- paste(vapply(replaced, deparse1, character(1)), collapse = "\n")
      modelCode <- gsub("~", "=", modelCode)

      modelPruned <- .nlmixr2estRxode2(modelCode, "rxPruned", ui = ui)

      # Rename .pars$param columns to THETA/ETA
      pRenamed <- .pars$param
      .iniDf <- ui$iniDf
      .thetaNames <- .iniDf$name[is.na(.iniDf$neta1)]
      .etaNames <- .iniDf$name[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2]

      for (i in seq_along(.thetaNames)) {
        names(pRenamed)[names(pRenamed) == .thetaNames[i]] <- paste0("THETA[", i, "]")
      }
      for (i in seq_along(.etaNames)) {
        names(pRenamed)[names(pRenamed) == .etaNames[i]] <- paste0("ETA[", i, "]")
      }
      for (i in seq_along(.etaNames)) {
        .etaCol <- paste0("ETA[", i, "]")
        if (!(.etaCol %in% names(pRenamed))) {
          pRenamed[[.etaCol]] <- 0
        }
      }

      # a component's own eta (a split eta) moves only that component, so
      # probe every subject under every component and keep any eta that
      # informs one of them
      .mat <- NULL
      for (.k in seq_len(.nMix)) {
        data$mymixest <- .k
        .val <- do.call(rxode2::rxSolve, c(list(modelPruned, pRenamed, data), .rxControl))
        .m <- .uninformativeEtasMask(.uninformativeEtasVal(.val, .pars), .pars, tol)
        .mat <- if (is.null(.mat)) .m else pmax(.mat, .m)
      }
    } else {
      .val <- do.call(rxode2::rxSolve, c(list(model, .pars$param, data), .rxControl))
      .mat <- .uninformativeEtasMask(.uninformativeEtasVal(.val, .pars), .pars, tol)
    }
    dimnames(.mat) <- list(NULL, names(.pars$trans))
    .minfo("done")
    .mat
  }
}

#' Attach the probe layout to a probe solve
#'
#' @param val probe solve
#' @param pars `.uninformativeEtasExpand()` result
#' @return `val` with `rxObs`, each subject's observation number, which
#'   pairs the eta-, eta0 and eta+ predictions of one observation
#' @noRd
.uninformativeEtasVal <- function(val, pars) {
  val <- as.data.frame(val)
  val$id <- as.integer(val$id)
  val$rxObs <- stats::ave(seq_along(val$id), val$sim.id, val$id, FUN = seq_along)
  merge(val[, c("id", "sim.id", "rxObs", "rx_pred_")], pars$param[, c("id", "sim.id", "rxW", "rxPmz")])
}

#' Per-subject uninformative-eta mask from one probe solve
#'
#' @param val probe solve merged with the probe layout (`id`, `sim.id`,
#'   `rxObs`, `rx_pred_`, `rxW`, `rxPmz`)
#' @param pars `.uninformativeEtasExpand()` result
#' @param tol tolerance of the informativeness statistic
#' @return subject by eta matrix, 1 when the eta is informative
#' @noRd
.uninformativeEtasMask <- function(val, pars, tol) {
  .env <- new.env(parent = emptyenv())
  .env$nid <- pars$n
  .env$neta <- pars$neta
  .env$simId <- val[["sim.id"]]
  .env$id <- val[["id"]]
  .env$val <- val[["rx_pred_"]]
  .env$w <- val[["rxW"]]
  .env$pm <- val[["rxPmz"]]
  .env$obs <- val[["rxObs"]]
  .env$tol <- tol
  .Call(`_nlmixr2est_uninformativeEta`, .env)
}
