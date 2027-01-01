#' Get Control Settings for nlmixr
#'
#' Retrieves and validates `rxControl` settings from the given fit
#' environment (falling back to `rxode2::rxControl()` defaults),
#' updating it for simulation info and `table` overrides if present.
#'
#' @param env Environment from which to retrieve control settings.
#' @return A list of control settings for `rxSolve`.
#' @noRd
.rxSolveGetControlForNlmixr <- function(env) {
  .ui <- get("ui", envir = env)
  if (exists("control", envir = env)) {
    .rxControl <- get("control", envir = env)
  }
  if (!inherits(.rxControl, "rxControl")) {
    .rxControl <- try(.rxControl$rxControl)
    if (!inherits(.rxControl, "rxControl")) {
      .minfo("using default solving options `rxode2::rxControl()`")
      .rxControl <- rxode2::rxControl()
    }
  }
  .isPred <- FALSE
  if (length(.rxControl$omega) == 1 && length(.rxControl$sigma) == 1) {
    .isPred <- is.na(.rxControl$omega) & (is.na(.rxControl$sigma))
  }
  if (!.isPred) {
    if (is.na(.rxControl$simVariability)) {
      if (.rxControl$nStud == 1) {
        .isPred <- TRUE
      }
    } else if (!.rxControl$simVariability) {
      .isPred <- TRUE
    }
  }
  ## every use below is conditional on `!.isPred`, so ask for the simulation
  ## information only when it can actually be used -- on the `rxSolve()` path
  ## it is a promise, and forcing it re-derives the model from the fit
  ## (nlmixr2/rxode2#1289)
  if (!.isPred && !is.null(nlmixr2global$nlmixr2SimInfo)) {
    if (is.null(.rxControl$thetaMat) && !.isPred) {
      .thetaMat <- .simThetaMat(nlmixr2global$nlmixr2SimInfo$thetaMat)
      if (is.null(.thetaMat)) {
        if (is.null(nlmixr2global$nlmixr2SimInfo$thetaMat)) {
          warning("fit has no covariance matrix, so thetas are fixed across studies", call. = FALSE)
        }
      } else {
        .minfo("using population uncertainty from fitted model (`thetaMat`)")
        .rxControl$thetaMat <- .thetaMat
      }
    }
    if (.rxControl$dfObs == 0L && !.isPred) {
      .minfo(paste0(
        "using `dfObs=",
        nlmixr2global$nlmixr2SimInfo$dfObs,
        "` from the number of observations in fitted model"
      ))
      .rxControl$dfObs <- nlmixr2global$nlmixr2SimInfo$dfObs
    }
    if (.rxControl$dfSub == 0L && !.isPred) {
      .minfo(paste0(
        "using `dfSub=",
        nlmixr2global$nlmixr2SimInfo$dfSub,
        "` from the number of subjects in fitted model"
      ))
      .rxControl$dfSub <- nlmixr2global$nlmixr2SimInfo$dfSub
    }
    ## `sigma` is not filled in here: rxode2 already filled it from the model,
    ## so NULL means `sigma = NA` or a `sigma` given in `params` (#2583)
  }
  if (
    exists("table", envir = env) &&
      !is.null(env$table)
  ) {
    .table <- env$table
    if (
      checkmate::testLogical(.table$covariates, any.missing = FALSE, len = 1) &&
        !.table$covariates &&
        .rxControl$addCov
    ) {
      .rxControl$addCov <- FALSE
    }
    if (
      checkmate::testLogical(.table$addDosing, any.missing = FALSE, len = 1) &&
        .table$addDosing &&
        !.rxControl$addDosing
    ) {
      .rxControl$addDosing <- TRUE
    }
    if (
      checkmate::testLogical(.table$subsetNonmem, any.missing = FALSE, len = 1) &&
        !.table$subsetNonmem &&
        .rxControl$subsetNonmem
    ) {
      .rxControl$subsetNonmem <- FALSE
    }
    if (checkmate::testIntegerish(.table$cores, len = 1, lower = 1, any.missing = FALSE)) {
      .rxControl$cores <- .table$cores
    }
    if (checkmate::testCharacter(.table$keep, any.missing = FALSE)) {
      .keep <- unique(c(.table$keep, .rxControl$keep))
      .rxControl$keep <- .keep
    }
    if (checkmate::testCharacter(.table$drop, any.missing = FALSE)) {
      .drop <- unique(c(.table$drop, .rxControl$drop))
      .rxControl$drop <- .drop
    }
  }
  .rxControl
}

##' @rdname nmObjGet
##' @export
nmObjGet.rxControlWithVar <- function(x, ...) {
  .tmp <- x[[1]]
  ## `$simInfo` re-runs the pre-process hooks and re-derives the simulation
  ## model from the fit, which is the bulk of the cost of solving a fit and
  ## grows process memory that is never returned (nlmixr2/rxode2#1289).  Only
  ## simulations that use the model's uncertainty read it, so hand
  ## `.rxSolveGetControlForNlmixr()` a promise and let it decide.
  delayedAssign("nlmixr2SimInfo", .tmp$simInfo, assign.env = nlmixr2global)
  .env <- .tmp$env
  if (exists("control", .env)) {
    .oldControl <- get("control", .env)
    on.exit({
      nlmixr2global$nlmixr2SimInfo <- NULL
      assign("control", .oldControl, envir = .env)
    })
    if (!inherits(.oldControl, "rxControl")) {
      .rxControl <- nmObjGet.rxControl(x, ...)
    } else {
      .rxControl <- .oldControl
    }
    assign("control", .rxControl, envir = .env)
  } else {
    .rxControl <- nmObjGet.rxControl(x, ...)
    assign("control", .rxControl, envir = .env)
    on.exit({
      nlmixr2global$nlmixr2SimInfo <- NULL
      if (exists("control", envir = .env)) {
        rm(list = "control", envir = .env)
      }
    })
  }
  .rxSolveGetControlForNlmixr(.env)
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.rxSolve <- function(env, ...) {
  .events <- get("data", envir = env)
  do.call(
    rxode2::rxSolve,
    c(
      list(
        object = get("ui", envir = env),
        params = NULL,
        events = .events,
        inits = NULL
      ),
      .rxSolveGetControlForNlmixr(env),
      list(theta = NULL, eta = NULL)
    )
  )
}
attr(nlmixr2Est.rxSolve, "nlmixr2LikPenalty") <- "ignore"
attr(nlmixr2Est.rxSolve, "covPresent") <- TRUE
attr(nlmixr2Est.rxSolve, "unbounded") <- FALSE
attr(nlmixr2Est.rxSolve, "random") <- TRUE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.simulate <- function(env, ...) {
  .rxControl <- .rxSolveGetControlForNlmixr(env)
  .events <- get("data", envir = env)
  do.call(
    rxode2::rxSolve,
    c(
      list(
        object = get("ui", envir = env),
        params = NULL,
        events = .events,
        inits = NULL
      ),
      .rxSolveGetControlForNlmixr(env),
      list(theta = NULL, eta = NULL)
    )
  )
}
attr(nlmixr2Est.simulate, "nlmixr2LikPenalty") <- "ignore"
attr(nlmixr2Est.simulate, "covPresent") <- TRUE
attr(nlmixr2Est.simulate, "unbounded") <- FALSE
attr(nlmixr2Est.simulate, "random") <- TRUE

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.simulation <- function(env, ...) {
  .nlmixr2clearPipe()
  nlmixr2global$nlmixr2SimInfo <- NULL
  on.exit({
    .nlmixr2clearPipe()
    nlmixr2global$nlmixr2SimInfo <- NULL
  })
  .rxControl <- .rxSolveGetControlForNlmixr(env)
  env$control <- .rxControl
  .events <- get("data", envir = env)
  do.call(
    rxode2::rxSolve,
    c(
      list(
        object = get("ui", envir = env),
        params = NULL,
        events = .events,
        inits = NULL
      ),
      .rxControl,
      list(theta = NULL, eta = NULL)
    )
  )
}
attr(nlmixr2Est.simulation, "nlmixr2LikPenalty") <- "ignore"
attr(nlmixr2Est.simulation, "covPresent") <- TRUE
attr(nlmixr2Est.simulation, "unbounded") <- FALSE
attr(nlmixr2Est.simulation, "random") <- TRUE


#' @rdname nlmixr2Est
#' @export
nlmixr2Est.predict <- function(env, ...) {
  .nlmixr2clearPipe()
  nlmixr2global$nlmixr2SimInfo <- NULL
  on.exit({
    .nlmixr2clearPipe()
    nlmixr2global$nlmixr2SimInfo <- NULL
  })
  .rxControl <- .rxSolveGetControlForNlmixr(env)
  .rxControl$omega <- NA
  .rxControl$sigma <- NA
  .events <- .predictZeroNestedEtas(get("ui", envir = env), get("data", envir = env))
  if (is.na(.rxControl$simVariability)) {
    .rxControl$simVariability <- FALSE
  }
  .nlmixr2Nested(
    object = get("ui", envir = env),
    data = .events,
    est = "rxSolve",
    control = .rxControl
  )
}
attr(nlmixr2Est.predict, "nlmixr2LikPenalty") <- "ignore"
attr(nlmixr2Est.predict, "covPresent") <- TRUE
attr(nlmixr2Est.predict, "unbounded") <- FALSE
attr(nlmixr2Est.predict, "random") <- TRUE

#' Population-prediction data with a nested omega's etas set to zero
#'
#' rxode2 sets the etas of a matrix omega to zero for a solve with
#' `omega = NA`; with a nested (per-level) omega, as a fit with IOV has,
#' it may not, so each eta is given as a zero column.
#'
#' @param ui rxode2 ui of the fit
#' @param data data to predict
#' @return `data`, with a zero column per eta when the omega is nested
#' @noRd
#' @author Matthew L. Fidler
.predictZeroNestedEtas <- function(ui, data) {
  .omega <- ui$omega
  if (!is.list(.omega)) {
    return(data)
  }
  .d <- as.data.frame(data)
  for (.eta in dimnames(lotri::lotriMat(.omega))[[2]]) {
    .d[[.eta]] <- 0
  }
  .d
}

#' Get new data
#'
#'
#' @param both the adjusted control
#' @return both adjusted for single data frame to be newdata
#' @noRd
#' @author Matthew L. Fidler
.getNewData <- function(both) {
  .both <- both
  if (!any(names(.both$rest) == "newdata")) {
    .w <- which(vapply(
      seq_along(.both$rest),
      function(i) {
        inherits(.both$rest[[i]], "data.frame")
      },
      logical(1),
      USE.NAMES = FALSE
    ))
    if (length(.w) == 1L) {
      names(.both$rest)[1] <- "newdata"
    }
  }
  .both
}
#' Predict method for nlmixr2 fit core objects
#'
#' Generates population- or individual-level predictions from an
#' `nlmixr2FitCore` object.
#'
#' @param object nlmixr2 fit core object to predict
#'
#' @param ... additional arguments passed to rxode2::rxSolve or
#'   nlmixr2; matching other `predict` methods, these can include
#'   `newdata` and `rxControl` settings
#'
#' @param level the prediction level; one of `"population"` (default) or
#'  `"individual"`; numeric values `0` and `1` are also accepted
#'
#' @details
#'
#' Individual predictions take each subject's etas from the fit's
#' estimates, joined on its ID, so `newdata` may hold the subjects in any
#' order, or only some of them.  A subject the fit did not estimate gets
#' etas of 0, its population prediction, with a warning.  A subject with no
#' observation record is not predicted, so it gives no warning; a fit has no
#' etas for such a subject in its own data.  A numeric ID matches the fit's
#' by value.  `newdata` without an ID column, such as an event table of one
#' subject, is predicted once for each fitted subject, with that subject's
#' etas.
#'
#' For a fit with inter-occasion variability, individual predictions take
#' each record's occasion etas from the fit's estimates, by subject and
#' occasion, so `newdata` needs the occasion columns.  A subject or occasion
#' the fit did not estimate gets occasion etas of 0, with a warning.  A
#' record whose occasion is missing (`NA`) takes a missing occasion eta,
#' which rxode2 fills as it fills a missing covariate.  The occasion etas
#' step at each occasion's first record, as the fit's occasion does,
#' whatever the covariate interpolation.
#'
#' @return A data frame with predictions
#'
#' @export
#'
#' @examples
#' \donttest{
#'
#' one.compartment <- function() {
#'   ini({
#'     tka <- log(1)
#'     tcl <- log(10)
#'     tv <- log(35)
#'     eta.ka ~ 0.1
#'     eta.cl ~ 0.1
#'     eta.v ~ 0.1
#'     add.sd <- 0.1
#'   })
#'   model({
#'     ka <- exp(tka + eta.ka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv + eta.v)
#'     d/dt(depot) <- -ka * depot
#'     d/dt(center) <- ka * depot - cl / v * center
#'     cp <- center / v
#'     cp ~ add(add.sd)
#'   })
#' }
#'
#' # The fit is performed by the function nlmixr/nlmix2 specifying
#' # the model, data and estimate
#' fit <- nlmixr2(one.compartment, theo_sd,
#'   est = "focei",
#'   foceiControl(maxOuterIterations = 0L)
#' )
#'
#' # Population predictions
#' ppred <- predict(fit, theo_sd, level = "population")
#'
#' # Individual predictions
#' ipred <- predict(fit, theo_sd, level = "individual")
#' }
#'
predict.nlmixr2FitCore <- function(object, ..., level = c("population", "individual")) {
  if (checkmate::testNumeric(level, len = 1)) {
    level <- switch(as.character(level), "0" = "population", "1" = "individual", "bad")
    if (identical(level, "bad")) {
      stop("level numeric must be 0 (population) or 1 (individual)", call. = FALSE)
    }
  }
  if (identical(level, "ipred")) {
    level <- "individual"
  } else if (identical(level, "pred") || identical(level, "ppred")) {
    level <- "population"
  } else {
    level <- match.arg(level)
  }
  .nlmixr2clearPipe()
  nlmixr2global$nlmixr2SimInfo <- NULL
  on.exit({
    .nlmixr2clearPipe()
    nlmixr2global$nlmixr2SimInfo <- NULL
  })
  .env <- nlmixr2global$nlmixrEvalEnv$envir
  if (!is.environment(.env)) {
    .env <- parent.frame(1)
  }
  .est <- if (identical(level, "population")) "predict" else "ipred"
  if (.est == "ipred") {
    .minfo("individual predictions requested (`level=\"individual\"`)")
  } else {
    .minfo("population predictions requested (`level=\"population\"`)")
  }

  .both <- .getNewData(.getControlFromDots(rxode2::rxControl(envir = .env), ...))
  if (.est != "ipred") {
    .both$ctl$omega <- NA
    .both$ctl$sigma <- NA
  }
  .env <- nlmixr2global$nlmixrEvalEnv$envir
  if (!is.environment(.env)) {
    .env <- parent.frame(1)
  }
  # start from the fit's own solving options -- what nlmixr2(fit, data,
  # "predict") solves with -- and put the options passed to predict() on top
  .ctl <- .both$ctl
  .base <- object$rxControl
  if (inherits(.base, "rxControl")) {
    .base[names(.ctl)] <- .ctl
    .ctl <- .base
  }
  .rxControl <- do.call(rxode2::rxControl, .ctl)
  .rxControl$envir <- .env
  .data <- getData(object)

  if (inherits(.both$rest$newdata, "data.frame")) {
    .minfo("using new data for predictions")
    .data <- .both$rest$newdata
  }
  if (.est == "ipred") {
    # each record takes its own subject's etas (and occasion etas), joined
    # on the subject, as data columns; the parameters are the thetas, so no
    # eta is simulated and the data may hold the subjects in any order.
    # Data without an ID column is solved once per fitted subject, each row
    # of the parameters with that subject's etas.
    .byId <- !is.null(object$omega) &&
      (length(object$env$iov) > 0L || .ipredHasId(.data))
    .params <- .nlmixrGetIpredParams(object, etas = !.byId)
    .solve <- object
    if (.byId) {
      .data <- .nlmixrIpredEtaData(object, .data)
      .rxControl$omega <- NA
    }
    if (length(object$env$iov) > 0L) {
      # the bare simulation model has no omega to simulate from (rxode2 refuses
      # omega = NA for one); its occasion etas step, as the fit's occasion does
      .rxControl$omega <- NULL
      .solve <- .iovLocfSimModel(object)
    }
    do.call(
      rxode2::rxSolve,
      c(list(.solve, .params, .data), .rxControl)
    )
  } else {
    .nlmixr2Nested(
      object = object,
      data = .data,
      est = .est,
      control = .rxControl
    )
  }
}

#' @export
simulate.nlmixr2FitCore <- function(object, ...) {
  .nlmixr2clearPipe()
  nlmixr2global$nlmixr2SimInfo <- NULL
  on.exit({
    .nlmixr2clearPipe()
    nlmixr2global$nlmixr2SimInfo <- NULL
  })
  .env <- nlmixr2global$nlmixrEvalEnv$envir
  if (!is.environment(.env)) {
    .env <- parent.frame(1)
  }
  .both <- .getNewData(.getControlFromDots(rxode2::rxControl(envir = .env), ...))
  .rxControl <- do.call(rxode2::rxControl, .both$ctl)
  .rxControl$envir <- .env
  if (inherits(.both$rest$newdata, "data.frame")) {
    .nlmixr2Nested(
      object = object,
      data = .both$rest$newdata,
      est = "rxSolve",
      control = .rxControl
    )
  } else {
    .nlmixr2Nested(object = object, est = "rxSolve", control = .rxControl)
  }
}
