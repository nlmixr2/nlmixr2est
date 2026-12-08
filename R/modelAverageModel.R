#' Combine candidate fits into one switched rxode2 simulation model
#'
#' Builds one rxode2 model holding the simulation model of every fit, each
#' in its own `if (nlmixr2Model == k)` branch, so a single solve simulates
#' each subject under the model selected by its `nlmixr2Model` value.
#'
#' Each fit's population and between-subject variability parameters are
#' renamed with a `_m<k>` suffix so models with the same parameter names keep
#' their own estimates; covariates and compartments are shared by name
#' (`linCmt()` fits are converted to ODEs with [rxode2::linToOde()]).  Every
#' branch defines `ipredSim` (the individual prediction) and `sim` (with
#' residual error); the `rx_model_` output reports the selected model.  Dose by compartment name: compartment numbers follow the
#' combined state order, which can differ from a single model's.  Each
#' candidate's `dvid()` numbering refers to its own compartments, so it is
#' dropped: name a multi-endpoint observation's endpoint in `CMT` instead.
#'
#' @param models list of two or more nlmixr2 fits.  Names, when present,
#'   label the models.
#' @return a list of class `"nlmixr2ModelAverageModel"` with the compiled
#'   `model`, its population parameters `theta`, the block-diagonal `omega`,
#'   the residual `sigma`, and the model labels `modelNames` (`nlmixr2Model`
#'   value `k` selects `modelNames[k]`).
#' @author Matthew L. Fidler
#' @export
#' @examples
#' \donttest{
#' one.cmt <- function() {
#'   ini({
#'     tka <- 0.45
#'     tcl <- 1
#'     tv <- 3.45
#'     eta.cl ~ 0.3
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#' f1 <- nlmixr2(one.cmt, theo_sd, est = "focei", control = foceiControl(print = 0))
#' f2 <- nlmixr2(one.cmt |> model(linCmt() ~ prop(prop.sd)) |> ini(prop.sd = 0.1),
#'   theo_sd,
#'   est = "focei", control = foceiControl(print = 0)
#' )
#' m <- nlmixr2ModelAverageModel(list(add = f1, prop = f2))
#' m$model
#' }
nlmixr2ModelAverageModel <- function(models) {
  if (!is.list(models) || length(models) < 2L) {
    stop("'models' must be a list of two or more nlmixr2 fits", call. = FALSE)
  }
  .isFit <- vapply(models, inherits, logical(1), "nlmixr2FitCore")
  if (!all(.isFit)) {
    stop(sprintf("model %d is not an nlmixr2 fit", which(!.isFit)[1]), call. = FALSE)
  }
  .names <- names(models)
  if (is.null(.names) || any(.names == "")) {
    .names <- paste0("model", seq_along(models))
  }
  .names <- make.unique(.names)
  .used <- unique(unlist(lapply(models, function(f) {
    .mv <- rxode2::rxModelVars(f$finalUi$simulationModel)
    c(.mv$params, .mv$lhs, .mv$state)
  })))
  if ("nlmixr2Model" %in% .used) {
    stop("a candidate model already uses the name 'nlmixr2Model'", call. = FALSE)
  }
  .parts <- vector("list", length(models))
  for (k in seq_along(models)) {
    .parts[[k]] <- .modelAverageModelPart(models[[k]], k, .used)
    .used <- c(.used, names(.parts[[k]]$theta), rownames(.parts[[k]]$omega))
  }
  .states <- unique(unlist(lapply(.parts, `[[`, "states")))
  if (!all(vapply(.parts, function(p) identical(p$states, .states[seq_along(p$states)]), logical(1)))) {
    message("compartment numbers differ between the combined model and a candidate; dose by compartment name")
  }
  .params <- unique(c("nlmixr2Model", unlist(lapply(.parts, `[[`, "params"))))
  .branch <- NULL
  for (k in rev(seq_along(.parts))) {
    .body <- as.call(c(list(as.name("{")), .parts[[k]]$lines))
    .branch <- if (is.null(.branch)) {
      call("if", call("==", as.name("nlmixr2Model"), as.double(k)), .body)
    } else {
      call("if", call("==", as.name("nlmixr2Model"), as.double(k)), .body, .branch)
    }
  }
  .cmt <- unique(unlist(lapply(.parts, `[[`, "cmt")))
  .txt <- c(
    paste0("params(", paste(.params, collapse = ", "), ")"),
    "rx_model_ = nlmixr2Model",
    deparse(.branch, width.cutoff = 500L),
    vapply(.cmt, function(x) paste0("cmt(", x, ")"), character(1), USE.NAMES = FALSE)
  )
  .ret <- list(
    model = .nlmixr2estRxode2(paste(.txt, collapse = "\n"), "modelAverage"),
    theta = unlist(lapply(.parts, `[[`, "theta")),
    omega = .modelAverageBlockDiag(lapply(.parts, `[[`, "omega")),
    sigma = .modelAverageBlockDiag(lapply(.parts, `[[`, "sigma"), unique = TRUE),
    modelNames = .names
  )
  class(.ret) <- "nlmixr2ModelAverageModel"
  .ret
}

#' Simulation lines and parameters of one candidate fit
#'
#' @param fit nlmixr2 fit
#' @param k model index, used as the `_m<k>` parameter suffix
#' @param used names already taken; a renamed parameter that would collide
#'   gets trailing underscores
#' @return list of branch `lines`, `params`, `states`, `cmt` names, renamed
#'   `theta`, `omega` and `sigma`
#' @noRd
#' @author Matthew L. Fidler
.modelAverageModelPart <- function(fit, k, used = character(0)) {
  .ui <- fit$finalUi
  if (!is.null(.ui$predDf) && any(.ui$predDf$linCmt)) {
    .ui <- rxode2::linToOde(.ui)
  }
  .ini <- .ui$iniDf
  .old <- .ini$name[!is.na(.ini$ntheta) | (!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2)]
  .new <- paste0(.old, "_m", k)
  while (any(.hit <- .new %in% used)) {
    .new[.hit] <- paste0(.new[.hit], "_")
  }
  .ren <- stats::setNames(lapply(.old, as.name), .new)
  .ui <- do.call(rxode2::rxRename, c(list(.ui), .ren))
  .sim <- rxode2::getBaseSimModel(.ui)
  .lines <- as.list(.sim[[2]])[-1]
  .head <- vapply(
    .lines,
    function(l) {
      if (is.call(l)) as.character(l[[1]]) else ""
    },
    character(1)
  )
  .params <- unlist(lapply(.lines[.head %in% c("param", "params")], function(l) {
    vapply(as.list(l)[-1], as.character, character(1))
  }))
  .cmt <- vapply(.lines[.head == "cmt"], function(l) as.character(l[[2]]), character(1))
  .sigma <- .ui$simulationSigma
  list(
    lines = .lines[!(.head %in% c("param", "params", "cmt", "dvid"))],
    params = c(.params, rownames(.sigma)),
    states = .ui$state,
    cmt = .cmt,
    theta = .ui$theta,
    omega = .ui$omega,
    sigma = .sigma
  )
}

#' Block-diagonal matrix of named square matrices
#'
#' @param mats list of named square matrices (`NULL` entries skipped)
#' @param unique keep only the first block of a repeated name (the
#'   standardized residual draws, shared by models with the same endpoint)
#' @return named block-diagonal matrix, or `NULL` when all are empty
#' @noRd
#' @author Matthew L. Fidler
.modelAverageBlockDiag <- function(mats, unique = FALSE) {
  if (unique) {
    .seen <- character(0)
    mats <- lapply(mats, function(m) {
      if (is.null(m)) {
        return(NULL)
      }
      .keep <- !(rownames(m) %in% .seen)
      .seen <<- c(.seen, rownames(m))
      m[.keep, .keep, drop = FALSE]
    })
  }
  mats <- mats[!vapply(mats, function(m) is.null(m) || length(m) == 0L, logical(1))]
  if (length(mats) == 0L) {
    return(NULL)
  }
  .n <- unlist(lapply(mats, rownames))
  .ret <- matrix(0, length(.n), length(.n), dimnames = list(.n, .n))
  .i <- 0L
  for (.m in mats) {
    .j <- .i + seq_len(nrow(.m))
    .ret[.j, .j] <- .m
    .i <- .i + nrow(.m)
  }
  .ret
}

#' @export
print.nlmixr2ModelAverageModel <- function(x, ...) {
  cat(sprintf(
    "combined simulation model of %d candidates (nlmixr2Model = 1..%d): %s\n",
    length(x$modelNames),
    length(x$modelNames),
    paste(x$modelNames, collapse = ", ")
  ))
  print(x$model, ...)
  invisible(x)
}
