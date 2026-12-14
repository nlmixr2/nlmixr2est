#' Simulate a new scenario from a model average
#'
#' Draws a model for each simulated subject with probability equal to its
#' model-averaging weight and simulates every subject in one solve of the
#' combined model from [nlmixr2ModelAverageModel()].
#'
#' `ipred` and `sim` (with residual error) come from the selected model with
#' simulated between-subject variability; `pred` is the same model solved
#' with every ETA at zero.  The selected model is returned in the `model`
#' column.
#'
#' @param models list of two or more nlmixr2 fits, or the result of
#'   [nlmixr2ModelAverageModel()]
#' @param events event table (an [rxode2::et()] or data frame) of the
#'   scenario; it must supply the models' covariates.  Dose by compartment
#'   name and name a multi-endpoint observation's endpoint in `CMT` (a
#'   `DVID` column is refused, see [nlmixr2ModelAverageModel()]).
#' @param weights `"aic"` or `"bic"` (Akaike-style weights from the fits, see
#'   [nlmixr2ModelAverage()]), or a numeric vector with one weight per model.
#' @param nSub number of subjects to simulate when `events` holds a single
#'   subject; otherwise one subject is simulated per ID in `events`.
#' @param seed optional random seed, for a reproducible model selection and
#'   simulation.
#' @param ... passed to [rxode2::rxSolve()], except the arguments this
#'   function sets (`params`, `omega`, `sigma`, `nSub`, `nStud`, `thetaMat`,
#'   `returnType`)
#' @return a data frame of the simulation with columns `model` (the selected
#'   model, a factor), `pred`, `ipred` and `sim`, with the normalised model
#'   weights in its `"weights"` attribute.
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
#' ev <- rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(seq(0.5, 24, by = 0.5))
#' s <- nlmixr2ModelAverageSim(list(add = f1, prop = f2), ev, nSub = 20, seed = 42)
#' table(s$model[!duplicated(s$sim.id)])
#' }
nlmixr2ModelAverageSim <- function(models, events, weights = "aic", nSub = NULL, seed = NULL, ...) {
  .reserved <- intersect(names(list(...)), c("params", "omega", "sigma", "nSub", "nStud", "thetaMat", "returnType"))
  if (length(.reserved) > 0L) {
    stop(sprintf("'%s' is set by nlmixr2ModelAverageSim()", .reserved[1]), call. = FALSE)
  }
  .w <- .modelAverageSimWeights(models, weights)
  .m <- if (inherits(models, "nlmixr2ModelAverageModel")) models else nlmixr2ModelAverageModel(models)
  names(.w) <- .m$modelNames
  .nId <- .modelAverageSimNid(events)
  if (.nId > 1L) {
    if (!is.null(nSub) && nSub != .nId) {
      stop(sprintf("'events' has %d IDs; 'nSub' must be NULL or %d", .nId, .nId), call. = FALSE)
    }
    nSub <- .nId
  } else if (is.null(nSub)) {
    nSub <- 1L
  }
  checkmate::assertIntegerish(nSub, lower = 1, len = 1, any.missing = FALSE)
  .run <- function() {
    # threefry uniforms (not R's RNG) mapped through the weights' CDF
    .u <- rxode2::rxunif(0, 1, nSub)
    .sel <- pmin(1L + findInterval(.u, cumsum(.w) / sum(.w)), length(.w))
    .modelAverageSimSolve(.m, events, .sel, nSub, .nId, ...)
  }
  .ret <- if (is.null(seed)) .run() else rxode2::rxWithSeed(seed, .run(), rxseed = seed)
  attr(.ret, "weights") <- .w
  .ret
}

#' Normalised per-model weights for a model-average simulation
#'
#' @param models list of fits or combined model
#' @param weights "aic", "bic" or a numeric vector
#' @return weights summing to 1
#' @noRd
#' @author Matthew L. Fidler
.modelAverageSimWeights <- function(models, weights) {
  .n <- if (inherits(models, "nlmixr2ModelAverageModel")) {
    length(models$modelNames)
  } else {
    length(models)
  }
  if (is.character(weights)) {
    if (inherits(models, "nlmixr2ModelAverageModel")) {
      stop("'weights' must be numeric for a combined model; use the fits for \"aic\"/\"bic\"", call. = FALSE)
    }
    weights <- match.arg(weights, c("aic", "bic"))
    weights <- .modelAverageFitWeights(models, weights)
  }
  if (!is.numeric(weights) || is.matrix(weights) || length(weights) != .n) {
    stop(sprintf("'weights' must be \"aic\", \"bic\" or a numeric vector of length %d", .n), call. = FALSE)
  }
  if (anyNA(weights) || any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0) {
    stop("'weights' must be finite, non-negative and not all zero", call. = FALSE)
  }
  weights / sum(weights)
}

#' Number of subjects in an event table
#'
#' @param events rxode2 event table or data frame
#' @return number of unique IDs (1 without an ID column)
#' @noRd
#' @author Matthew L. Fidler
.modelAverageSimNid <- function(events) {
  .d <- as.data.frame(events)
  if (any(tolower(names(.d)) == "dvid")) {
    stop("'events' has a DVID column; name each observation's endpoint in CMT", call. = FALSE)
  }
  .id <- names(.d)[tolower(names(.d)) == "id"]
  if (length(.id) == 0L) {
    return(1L)
  }
  length(unique(.d[[.id[1]]]))
}

#' Solve the combined model for the selected models
#'
#' Solves once with simulated variability (`ipred`, `sim`) and once with
#' every ETA and residual draw at zero (`pred`).
#'
#' @param m combined model from `nlmixr2ModelAverageModel()`
#' @param events event table
#' @param sel selected model index per subject
#' @param nSub number of subjects
#' @param nId number of IDs in `events`
#' @param ... passed to `rxode2::rxSolve()`
#' @return simulation data frame
#' @noRd
#' @author Matthew L. Fidler
.modelAverageSimSolve <- function(m, events, sel, nSub, nId, ...) {
  .p <- as.data.frame(as.list(m$theta))[rep(1L, nSub), , drop = FALSE]
  .p$nlmixr2Model <- as.double(sel)
  rownames(.p) <- NULL
  .solve <- function(params, omega, sigma) {
    .args <- list(m$model, events, params = params, omega = omega, sigma = sigma, returnType = "data.frame", ...)
    if (nId == 1L) {
      .args$nSub <- nSub
    }
    do.call(rxode2::rxSolve, .args)
  }
  .s <- .solve(.p, m$omega, m$sigma)
  .zero <- c(rownames(m$omega), rownames(m$sigma))
  .p0 <- .p
  .p0[.zero] <- 0
  .s0 <- .solve(.p0, NULL, NULL)
  if (nrow(.s0) != nrow(.s)) {
    stop("population and individual simulations have different rows", call. = FALSE)
  }
  # a candidate's own model/pred/ipred output would duplicate the summary columns
  .drop <- c("ipredSim", "sim", "rx_model_", "nlmixr2Model", "model", "pred", "ipred", names(m$theta), .zero)
  .keep <- setdiff(names(.s), .drop)
  .first <- intersect(c("sim.id", "id", "time"), .keep)
  data.frame(
    .s[, .first, drop = FALSE],
    model = factor(m$modelNames[.s$rx_model_], levels = m$modelNames),
    pred = .s0$ipredSim,
    ipred = .s$ipredSim,
    sim = .s$sim,
    .s[, setdiff(.keep, .first), drop = FALSE],
    check.names = FALSE
  )
}
