.regFloat1 <- rex::rex(
  or(
    group(some_of("0":"9"), ".", any_of("0":"9")),
    group(any_of("0":"9"), ".", some_of("0":"9"))
  ),
  maybe(group(one_of("E", "e"), maybe(one_of("+", "-")), some_of("0":"9")))
)
.regFloat2 <- rex::rex(some_of("0":"9"), one_of("E", "e"), maybe(one_of("-", "+")), some_of("0":"9"))
.regDecimalint <- rex::rex(or("0", group("1":"9", any_of("0":"9"))))
.regNum <- rex::rex(maybe("-"), or(.regDecimalint, .regFloat1, .regFloat2))


use.utf <- function() {
  opt <- getOption("cli.unicode", NULL)
  if (!is.null(opt)) {
    isTRUE(opt)
  } else {
    l10n_info()$`UTF-8` && !is.latex()
  }
}

is.latex <- function() {
  if (!("knitr" %in% loadedNamespaces())) {
    return(FALSE)
  }
  get("is_latex_output", asNamespace("knitr"))()
}

#' Get the maxfun control for bobyqa-family optimizers
#'
#' @param control control to update based on foceiControl()
#' @return control with maxfun updated based on maxOuterIterations
#' @noRd
#' @author Matthew L. Fidler
.controlMaxfun <- function(control) {
  if (!is.null(control$maxOuterIterations)) {
    control$maxfun <- control$maxOuterIterations
  }
  control
}

.uobyqa <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  rxode2::rxReq("minqa")
  .ctl <- .controlMaxfun(control)
  if (is.null(.ctl$npt)) {
    .ctl$npt <- length(par) * 2 + 1
  }
  .ctl$iprint <- 0L
  .ctl <- .ctl[names(.ctl) %in% c("npt", "rhobeg", "rhoend", "iprint", "maxfun")]
  .ret <- minqa::uobyqa(par, fn, control = .ctl, lower = lower, upper = upper)
  .ret$x <- .ret$par
  .ret$message <- .ret$msg
  .ret$convergence <- .ret$ierr
  .ret$value <- .ret$fval
  .ret
}

#' Retry a stuck BOBYQA search with a wider initial trust region
#'
#' Powell's BOBYQA (2009, DAMTP 2009/NA06) builds its initial quadratic model
#' from `npt=2n+1` points stepped `rhobeg` from the start along each
#' coordinate direction. On at least one real PK model (a 2-compartment IV
#' infusion steady-state fit, investigated 2026-08-23), the default
#' `rhobeg=0.2` made this initial model collapse: bobyqa reported normal
#' convergence, but 4 of 5 population parameters (in the shared
#' `rescale2`-scaled space, where the whole starting theta vector is linearly
#' mapped to `[-1, 1]`) never moved from their starting values at all.
#' `rhobeg=0.25` or larger escaped it and matched a SAEM reference fit
#' closely; `rhobeg` as small as `0.001` ALSO escaped it -- this is not
#' simply "small rhobeg is bad", `0.2` specifically is, for reasons not yet
#' root-caused (`n1qn1`, FOCEi's other inner optimizer, was never stuck at
#' the same `rhobeg` on the same model, so it is specific to how `trust`'s
#' inner responses interact with bobyqa's model-building at that radius).
#'
#' This is a pragmatic detect-and-retry safeguard, not a fix for whatever
#' makes bobyqa's model collapse at that particular radius: rather than
#' silently return a fit that never actually searched, widen `rhobeg` and
#' retry. Detection: the final point never left the SAME initial exploration
#' radius the search started with (the Euclidean distance bobyqa's answer
#' moved from the start is smaller than the `rhobeg` it was given). This can
#' also occur for a genuinely-already-optimal starting guess -- a false
#' positive there costs an extra retry, not a wrong answer, since the retry
#' should land on the same point again.
#'
#' Only engages when the caller passed an explicit `rhobeg` (as
#' `.foceiFitInternal()`'s outer optimizer always does, via
#' `foceiControl()$rhobeg`'s own non-NULL default) -- a caller that leaves
#' `rhobeg` for `RcppTrust::bobyqa()` to default internally (e.g.
#' `.boundedResidOpt()`) has no known starting radius to compare against or
#' widen, so is left alone.
#'
#' @param par the starting (scaled) parameter vector bobyqa was given
#' @param fn the objective function
#' @param lower,upper bobyqa's bounds
#' @param ctl the (already-filtered) bobyqa control list the first attempt used
#' @param ret the first attempt's `RcppTrust::bobyqa()` result
#' @return a `RcppTrust::bobyqa()`-shaped list, from whichever attempt is returned
#' @noRd
#' @author Matthew L. Fidler
.bobyqaRetryIfStuck <- function(par, fn, lower, upper, ctl, ret) {
  .rhobeg <- ctl$rhobeg
  if (is.null(.rhobeg)) {
    return(ret)
  }
  .escalate <- Filter(function(x) x > .rhobeg, c(0.25, 0.3))
  for (.rb in .escalate) {
    .dist <- sqrt(sum((ret$par - par)^2))
    if (.dist >= .rhobeg) {
      break
    } # search actually moved -- stop escalating
    warning("outer bobyqa search stalled; retrying with a wider rhobeg", call. = FALSE)
    .ctl2 <- ctl
    .ctl2$rhobeg <- .rb
    if (!is.null(.ctl2$rhoend) && .ctl2$rhoend >= .rb) {
      .ctl2$rhoend <- .rb / 100
    }
    ret <- RcppTrust::bobyqa(par, fn, control = .ctl2, lower = lower, upper = upper)
    .rhobeg <- .rb
  }
  ret
}

#' Restart bobyqa once from where it stopped
#'
#' The inner ETA solve leaves noise in the outer objective, and bobyqa can
#' shrink its trust region on that noise and exit normally while the
#' objective is still falling (#1152).  A restart rebuilds the interpolation
#' model at the full `rhobeg` from the stopping point.  The restart keeps to
#' what is left of the evaluation budget, and its result is kept only when it
#' is lower.
#' @param fn objective
#' @param lower,upper bounds
#' @param ctl `RcppTrust::bobyqa()` control
#' @param ret the first search's `RcppTrust::bobyqa()` result
#' @return a `RcppTrust::bobyqa()`-shaped list
#' @noRd
.bobyqaRestart <- function(fn, lower, upper, ctl, ret) {
  if (!identical(as.integer(ret$ierr), 0L)) {
    return(ret)
  }
  if (!is.null(ctl$maxfun)) {
    ctl$maxfun <- ctl$maxfun - ret$feval
    if (ctl$maxfun <= ctl$npt + 1) {
      return(ret)
    }
  }
  .ret2 <- RcppTrust::bobyqa(ret$par, fn, control = ctl, lower = lower, upper = upper)
  if (is.finite(.ret2$fval) && .ret2$fval < ret$fval) {
    .ret2$feval <- .ret2$feval + ret$feval
    return(.ret2)
  }
  ret$feval <- ret$feval + .ret2$feval
  ret
}

#' Restart bobyqa when its normal exit is not a stationary point
#'
#' In a narrow curved valley bobyqa can shrink its trust region to `rhoend`
#' while the objective still falls along the valley floor (#1196).  After a
#' normal exit this takes a central-difference gradient and probes downhill;
#' if a probe lowers the objective by more than `tol`, bobyqa restarts from
#' it.  The lower of the restart and the probe is kept, and the check repeats
#' up to `maxRestart` times within the evaluation budget.
#' @param fn objective
#' @param lower,upper bounds
#' @param ctl `RcppTrust::bobyqa()` control
#' @param ret the search's `RcppTrust::bobyqa()` result
#' @param tol objective decrease that triggers a restart
#' @param maxRestart maximum number of restarts
#' @param record,hold `.foceiOuterRecord()` and `.foceiOuterHold()`, or `NULL`;
#'   the probe stays out of the history and leaves the fit's inner state alone
#' @return a `RcppTrust::bobyqa()`-shaped list with `nStationaryRestart` added
#' @noRd
.bobyqaStationary <- function(fn, lower, upper, ctl, ret, tol, maxRestart = 3L, record = NULL, hold = NULL) {
  .n <- 0L
  .np <- length(ret$par)
  .lower <- rep_len(lower, .np)
  .upper <- rep_len(upper, .np)
  .steps <- ctl$rhobeg * 10^-(1:4)
  .cost <- 2L * .np + length(.steps)
  # the recording state to put back, cleared once restored so the release on exit is a no-op
  .held <- new.env(parent = emptyenv())
  .held$was <- NULL
  .release <- function() {
    if (is.function(hold)) {
      hold(FALSE)
    }
    if (!is.null(.held$was)) {
      record(.held$was)
      .held$was <- NULL
    }
  }
  on.exit(.release(), add = TRUE)
  while (.n < maxRestart && identical(as.integer(ret$ierr), 0L)) {
    .left <- if (is.null(ctl$maxfun)) Inf else ctl$maxfun - ret$feval
    if (.left <= .cost + ctl$npt + 2L) {
      break
    }
    if (!is.finite(ret$fval)) {
      break
    }
    if (is.function(hold)) {
      hold(TRUE)
    }
    if (is.function(record)) {
      .held$was <- record(FALSE)
    }
    .x <- ret$par
    .h <- ctl$rhobeg / 100
    .nEval <- 0L
    .g <- numeric(.np)
    for (i in seq_len(.np)) {
      # central difference, shortened on a side that reaches a bound
      .up <- max(min(.h, .upper[i] - .x[i]), 0)
      .dn <- max(min(.h, .x[i] - .lower[i]), 0)
      if (.up + .dn == 0) {
        next
      }
      .fu <- ret$fval
      .fd <- ret$fval
      if (.up > 0) {
        .fu <- fn(replace(.x, i, .x[i] + .up))
        .nEval <- .nEval + 1L
      }
      if (.dn > 0) {
        .fd <- fn(replace(.x, i, .x[i] - .dn))
        .nEval <- .nEval + 1L
      }
      .g[i] <- (.fu - .fd) / (.up + .dn)
    }
    ret$feval <- ret$feval + .nEval
    # project out components whose descent leaves the box
    .g[(.x <= .lower & .g > 0) | (.x >= .upper & .g < 0)] <- 0
    .gn <- sqrt(sum(.g^2))
    if (!is.finite(.gn) || .gn == 0) {
      break
    }
    .best <- ret$fval
    .bx <- NULL
    for (.st in .steps) {
      .y <- pmin(pmax(.x - .st * .g / .gn, .lower), .upper)
      .fy <- fn(.y)
      if (is.finite(.fy) && .fy < .best) {
        .best <- .fy
        .bx <- .y
      }
    }
    ret$feval <- ret$feval + length(.steps)
    # released before any restart, which then warm-starts from the search's own state
    .release()
    # a decrease within tol is noise; moving there only perturbs a converged fit
    if (is.null(.bx) || ret$fval - .best <= tol) {
      break
    }
    .ctl2 <- ctl
    if (!is.null(.ctl2$maxfun)) {
      .ctl2$maxfun <- .left - .nEval - length(.steps)
    }
    .r2 <- RcppTrust::bobyqa(.bx, fn, control = .ctl2, lower = lower, upper = upper)
    .n <- .n + 1L
    .r2$feval <- .r2$feval + ret$feval
    if (!(is.finite(.r2$fval) && .r2$fval < .best)) {
      ret$par <- .bx
      ret$fval <- .best
      ret$feval <- .r2$feval
      break
    }
    ret <- .r2
  }
  ret$nStationaryRestart <- .n
  ret
}

#' Probe each optimizer coordinate's curvature
#'
#' Fits a quadratic through `x` and two probes per coordinate, `h` either side
#' or, when a bound is closer than `h/10`, two on the open side.
#' @param fn objective
#' @param x point
#' @param fx objective at `x`
#' @param h probe step, per coordinate or one for all
#' @param lower,upper bounds
#' @return list: `scale`, one marginal standard error per coordinate
#'   (`sqrt(2/H_ii)` for a -2LL objective, `NA` without positive curvature),
#'   `dec`, the decrease predicted by a Newton step kept inside the bounds (or,
#'   without positive curvature, the decrease a probe found), `nEval`, and the
#'   lowest probe `bestX` (`NULL` when none beat `fx`) with its `bestF`
#' @noRd
.bobyqaCurvature <- function(fn, x, fx, h, lower, upper) {
  .np <- length(x)
  h <- rep_len(h, .np)
  lower <- rep_len(lower, .np)
  upper <- rep_len(upper, .np)
  .scale <- rep(NA_real_, .np)
  .dec <- 0
  .nEval <- 0L
  .bestF <- fx
  .bestX <- NULL
  for (i in seq_len(.np)) {
    .short <- h[i] / 10
    .up <- min(h[i], upper[i] - x[i])
    .dn <- min(h[i], x[i] - lower[i])
    if (.up >= .short && .dn >= .short) {
      .off <- c(.up, -.dn)
    } else if (.up >= .short) {
      .off <- min(h[i], (upper[i] - x[i]) / 2) * c(1, 2)
    } else if (.dn >= .short) {
      .off <- -min(h[i], (x[i] - lower[i]) / 2) * c(1, 2)
    } else {
      next
    }
    .f <- vapply(.off, function(o) fn(replace(x, i, x[i] + o)), double(1))
    .nEval <- .nEval + 2L
    # foceiOfv0() reports a failed evaluation as 5e100
    .f[.f >= 1e100] <- NA_real_
    .j <- which.min(.f)
    if (length(.j) == 1L && .f[.j] < .bestF) {
      .bestF <- .f[.j]
      .bestX <- replace(x, i, x[i] + .off[.j])
    }
    .d <- .f - fx
    .a <- .off[1]
    .b <- .off[2]
    .h <- 2 * (.d[1] * .b - .d[2] * .a) / (.a * .b * (.a - .b))
    .g <- (.d[1] - .h * .a^2 / 2) / .a
    .ok <- is.finite(.d)
    .seen <- if (any(.ok)) max(0, -min(.d[.ok])) else 0
    if (is.finite(.h) && .h > 0 && is.finite(.g)) {
      .scale[i] <- sqrt(2 / .h)
      .st <- min(max(-.g / .h, lower[i] - x[i]), upper[i] - x[i])
      .dec <- .dec + max(-(.g * .st + .h * .st^2 / 2), .seen)
    } else {
      .dec <- .dec + .seen
    }
  }
  list(scale = .scale, dec = .dec, nEval = .nEval, bestX = .bestX, bestF = .bestF)
}

#' Restart bobyqa on a scale adapted to the curvature where it stopped
#'
#' The starting scale comes from each parameter's initial estimate, and a
#' poorly scaled parameter can leave bobyqa stopping far from the minimum
#' (#1320).  After the search stops this measures each coordinate's
#' curvature, rescales so one unit is one marginal standard error, and
#' restarts bobyqa from the stopping point.  Restarts repeat until one gains
#' less than `tol`, the predicted decrease is below `tol`, `maxLeg` is
#' reached or the budget runs out.
#' @inheritParams .bobyqaStationary
#' @param maxLeg maximum number of rescaled restarts
#' @return a `RcppTrust::bobyqa()`-shaped list with `nScaleAdapt` added
#' @noRd
.bobyqaAdapt <- function(fn, lower, upper, ctl, ret, tol, maxLeg, record = NULL, hold = NULL) {
  .np <- length(ret$par)
  .lower <- rep_len(lower, .np)
  .upper <- rep_len(upper, .np)
  .n <- 0L
  .sLast <- rep(1, .np)
  # (the recording state to put back, kept in an environment so the release can clear it: the
  # release runs after every probe and again on exit, and must put the state back only once)
  .st <- new.env(parent = emptyenv())
  .st$was <- NULL
  .release <- function() {
    if (is.function(hold)) {
      hold(FALSE)
    }
    if (!is.null(.st$was)) {
      record(.st$was)
      .st$was <- NULL
    }
  }
  on.exit(.release(), add = TRUE)
  while (.n < maxLeg && is.finite(ret$fval)) {
    .left <- if (is.null(ctl$maxfun)) Inf else ctl$maxfun - ret$feval
    if (.left <= 2L * .np + ctl$npt + 3L) {
      break
    }
    if (is.function(record)) {
      .st$was <- record(FALSE)
    }
    # the probes' centre, evaluated before the hold so the hold puts the
    # inner state back at the point kept
    .fx <- fn(ret$par)
    if (is.function(hold)) {
      hold(TRUE)
    }
    # probe half a trust radius in the scale of the last search
    .c <- .bobyqaCurvature(fn, ret$par, .fx, .sLast * ctl$rhobeg / 2, .lower, .upper)
    .release()
    .c$nEval <- .c$nEval + 1L
    ret$feval <- ret$feval + .c$nEval
    if (.c$dec <= tol) {
      break
    }
    .s <- .c$scale
    .s[!is.finite(.s)] <- .sLast[!is.finite(.s)]
    .s <- pmin(pmax(.s, 1e-3), 1e3)
    # keep the box at least bobyqa's 2*rhobeg wide
    .s <- pmin(.s, (.upper - .lower) / (2 * ctl$rhobeg))
    .sLast <- .s
    .x0 <- ret$par
    .ctl2 <- ctl
    if (!is.null(.ctl2$maxfun)) {
      .ctl2$maxfun <- .left - .c$nEval
    }
    # what is left of the budget is often below bobyqa's advised 10*np^2
    .r2 <- withCallingHandlers(
      RcppTrust::bobyqa(
        rep(0, .np),
        function(z) fn(.x0 + .s * z),
        control = .ctl2,
        lower = (.lower - .x0) / .s,
        upper = (.upper - .x0) / .s
      ),
      warning = function(w) {
        if (grepl("maxfun < 10", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
    .n <- .n + 1L
    ret$feval <- ret$feval + .r2$feval
    .gain <- ret$fval - .r2$fval
    if (!is.null(.c$bestX) && .c$bestF < min(ret$fval, .r2$fval, na.rm = TRUE)) {
      # a probe beat the restart
      .gain <- ret$fval - .c$bestF
      ret$par <- .c$bestX
      ret$fval <- .c$bestF
    } else if (is.finite(.r2$fval) && .gain > 0) {
      ret$par <- pmin(pmax(.x0 + .s * .r2$par, .lower), .upper)
      ret$fval <- .r2$fval
      ret$ierr <- .r2$ierr
      ret$msg <- .r2$msg
    }
    if (!isTRUE(.gain > tol)) {
      break
    }
  }
  ret$nScaleAdapt <- .n
  ret
}

.bobyqa <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  .ctl <- .controlMaxfun(control)
  if (is.null(.ctl$npt)) {
    .ctl$npt <- length(par) * 2 + 1
  }
  .ctl$iprint <- 0L
  .ctl <- .ctl[names(.ctl) %in% c("npt", "rhobeg", "rhoend", "iprint", "maxfun")]
  .ret <- RcppTrust::bobyqa(par, fn, control = .ctl, lower = lower, upper = upper)
  .ret <- .bobyqaRetryIfStuck(par, fn, lower, upper, .ctl, .ret)
  if (isTRUE(control$trustPolish)) {
    .ret <- .bobyqaRestart(fn, lower, upper, .ctl, .ret)
  }
  if (isTRUE(control$bobyqaStationary) && !is.null(.ctl$rhobeg)) {
    .tol <- if (is.null(control$sigdig)) 0.01 else 10^(1 - .sigdigTol(control$sigdig))
    .ret <- .bobyqaStationary(
      fn,
      lower,
      upper,
      .ctl,
      .ret,
      tol = .tol,
      record = control$outerRecord,
      hold = control$outerHold
    )
  }
  if (isTRUE(control$scaleAdapt > 0L) && !is.null(.ctl$rhobeg)) {
    .tol <- if (is.null(control$sigdig)) 0.01 else 10^(1 - .sigdigTol(control$sigdig))
    .ret <- .bobyqaAdapt(
      fn,
      lower,
      upper,
      .ctl,
      .ret,
      tol = .tol,
      maxLeg = control$scaleAdapt,
      record = control$outerRecord,
      hold = control$outerHold
    )
  }
  .ret$x <- .ret$par
  .ret$message <- .ret$msg
  .ret$convergence <- .ret$ierr
  .ret$value <- .ret$fval
  .ret
}

.optimize <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  # focei assumes par is the initial estimate (ignored in Brent's method)
  # fn  is the function to calculate the objective function
  # gr  is the function to calculate the gradient (ignored)
  # lower is the lower bound, in this case it must be length 1
  # upper is the upper bound, in this case it must be length 1
  .lower <- rxode2::expit(lower)
  if (is.na(.lower)) {
    .lower <- 0.0
  }
  .upper <- rxode2::expit(upper)
  if (is.na(.upper)) {
    .upper <- 1.0
  }
  f <- function(x) {
    fn(rxode2::logit(x))
  }
  .ret <- stats::optimize(f, c(.lower, .upper), tol = control$abstol)
  f <- fn
  .range <- rxode2::logit(.ret$minimum) + c(-4, 4) * control$abstol
  .range[1] <- max(lower, .range[1])
  .range[2] <- min(upper, .range[2])
  .ret <- stats::optimize(f, .range, tol = control$abstol)
  .ret$x <- .ret$minimum
  .ret$message <- "stats::optimize for 1 dimensional optimization"
  .ret$convergence <- 0L
  .ret$value <- .ret$objective
  .ret
}


#' Get the maxit control
#'
#' @param control control to update based on foceiControl()
#' @return control with iter.max updated based on maxOuterIterations
#' @noRd
#' @author Matthew L. Fidler
.controlIterMax <- function(control) {
  if (!is.null(control$maxOuterIterations)) {
    control$iter.max <- control$maxOuterIterations
  }
  control
}

.nlminb <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  .ctl <- .controlIterMax(control)
  .ctl <- .ctl[
    names(.ctl) %in%
      c(
        "eval.max",
        "iter.max",
        "trace",
        "abs.tol",
        "rel.tol",
        "x.tol",
        "xf.tol",
        "step.min",
        "step.max",
        "sing.tol",
        "scale.inti",
        "diff.g"
      )
  ]
  .ctl$trace <- 0
  # the outer Hessian's calls, and whether one failed
  .state <- new.env(parent = emptyenv())
  .state$calls <- 0L
  .state$failed <- FALSE
  hessian <- NULL
  .curvature <- control$outerTrustHessian
  .useHessian <- is.null(.curvature) || identical(.curvature, "analytic") || identical(.curvature, "fd")
  .source <- control$hessian
  .useFd <- identical(.curvature, "fd")
  if (.useFd) {
    .step <- control$outerTrustRelStep
    if (is.null(.step)) {
      .step <- 1e-3
    }
    .fd <- .trustOuterFd(fn, gr, .step, rep_len(lower, length(par)), rep_len(upper, length(par)), control$outerRecord)
    .source <- function(x) {
      .h <- .fd(x, gr(x))
      if (is.null(.h)) {
        stop("finite-difference outer Hessian unavailable", call. = FALSE)
      }
      .h
    }
  }
  if ((isTRUE(control$fast) || .useFd) && .useHessian && is.function(.source)) {
    hessian <- function(x) {
      .state$calls <- .state$calls + 1L
      tryCatch(.source(x), error = function(e) {
        .state$failed <- TRUE
        stop(e)
      })
    }
  }
  run <- function(hessian, start = par, ctl = .ctl) {
    stats::nlminb(
      start = start,
      objective = fn,
      gradient = gr,
      hessian = hessian,
      control = ctl,
      lower = lower,
      upper = upper
    )
  }
  .ret <- tryCatch(run(hessian), error = function(e) {
    if (!.state$failed) {
      stop(e)
    }
    warning("Outer Hessian unavailable; restarting gradient-only nlminb", call. = FALSE)
    run(NULL)
  })
  if (isTRUE(control$fast) && (is.null(hessian) || .state$failed)) {
    .ret <- .nlminbStallCheck(.ret, .ctl, function(start, ctl) run(NULL, start, ctl))
  }
  .ret$hessianEvaluations <- .state$calls
  .ret$hessianFallback <- .state$failed
  .ret$x <- .ret$par
  ## .ret$message   already there.
  ## .ret$convergence already there.
  .ret
}

#' Re-enter a gradient-only `nlminb` that stopped on relative convergence
#'
#' That test trusts the BFGS model's predicted decrease, which an ill-conditioned
#' fit makes tiny well short of the minimum (#2099).  A re-entry at a 1000 times
#' tighter `rel.tol` that lowers the objective by more than `rel.tol` (relative)
#' replaces the result and is reported; otherwise the first result stands.  The
#' re-entry shares the `iter.max` and `eval.max` budgets.
#' @param ret `stats::nlminb()` result
#' @param ctl the `stats::nlminb()` control it ran with
#' @param rerun `function(start, ctl)` re-running the same gradient-only `nlminb`
#' @return `ret`, or the re-entry's result with the iterations and evaluations of both
#' @noRd
.nlminbStallCheck <- function(ret, ctl, rerun) {
  if (!grepl("relative convergence", ret$message, fixed = TRUE)) {
    return(ret)
  }
  # the re-entry shares the iteration and objective-evaluation budgets (stats::nlminb defaults)
  .iterMax <- if (is.null(ctl$iter.max)) 150L else ctl$iter.max
  .evalMax <- if (is.null(ctl$eval.max)) 200L else ctl$eval.max
  .left <- .iterMax - ret$iterations
  .evalLeft <- .evalMax - ret$evaluations[[1]]
  if (.left < 1L || .evalLeft < 1L) {
    return(ret)
  }
  .relTol <- if (is.null(ctl$rel.tol)) 1e-10 else ctl$rel.tol
  ctl$rel.tol <- .relTol * 1e-3
  ctl$iter.max <- .left
  ctl$eval.max <- .evalLeft
  .r2 <- rerun(ret$par, ctl)
  .drop <- ret$objective - .r2$objective
  if (!is.finite(.drop) || .drop <= .relTol * max(abs(ret$objective), 1)) {
    return(ret)
  }
  warning(
    sprintf("nlminb stalled: a tighter rel.tol lowered the objective by %s", format(signif(.drop, 3))),
    call. = FALSE
  )
  if (.r2$convergence != 0L) {
    # a stop the tighter tolerance alone caused (e.g. ODE noise) does not undo the convergence asked for
    .r2$convergence <- ret$convergence
    .r2$message <- ret$message
  }
  .r2$iterations <- ret$iterations + .r2$iterations
  .r2$evaluations <- ret$evaluations + .r2$evaluations
  .r2
}

#' Damped-BFGS update of the outer trust region's curvature
#'
#' `trust_solve_c()` calls the objective at every TRIAL point, accepted or not,
#' so the secant pair is consecutive CALLS -- the same convention
#' `nlmTrustObjfun()` uses for the analogous outer problem (`src/nlm.cpp`).
#' Lazy curvature asks for curvature only on improving trials and proposed
#' bound holds, so the pair is consecutive calls that supply curvature.
#' The update is `trustHessianUpdate()`'s (`src/trustHessianUpdate.h`).
#' @param state environment holding the estimate `b` and the previous call's
#'   `xPrev` and `gPrev`, which this updates
#' @param x,g the point and its gradient
#' @return the current Hessian estimate
#' @noRd
.trustOuterBfgs <- function(state, x, g) {
  if (!is.null(state$xPrev)) {
    state$b <- .Call(
      `_nlmixr2est_trustBfgsUpdate`,
      state$b,
      as.double(x - state$xPrev),
      as.double(g - state$gPrev)
    )
  }
  state$xPrev <- x
  state$gPrev <- g
  state$b
}

#' Finite-difference curvature for the outer trust region
#'
#' Differences the outer gradient, costing `length(lower)` extra population
#' objective+gradient evaluations per call -- which is why it is not the default
#' when the analytic Hessian is available.  A direction is reflected at an upper
#' bound and the whole Hessian declined (`NULL`) when neither side fits in the
#' box; the point is re-settled on the way out, so the supplier leaves the
#' engine where it found it just as the analytic entry does.
#'
#' `fn` before every `gr` is load bearing, not defensive: the gradient callback
#' warm-starts the inner problem from whatever etas the last evaluation left, so
#' reading it at a point the objective has not settled returns a gradient at a
#' stale conditional mode.  Measured on `theo_sd`, the two differ by ~9e-4 on
#' gradient components of order 200 -- which a 1e-3 difference step turns into
#' an O(1) error in the Hessian entries.
#'
#' The probes are not points the optimizer asked for, so `record(FALSE)` keeps
#' them (and the re-settle) out of the parameter history and the iteration
#' print while they run.
#' @param fn,gr outer objective and gradient
#' @param relStep relative difference step
#' @param lower,upper box the outer problem optimizes in
#' @param record `.foceiOuterRecord()`, or `NULL` when nothing records `fn` and
#'   `gr` calls
#' @return function(x, gradient, skip) returning a symmetric Hessian, or `NULL`; the
#'   coordinates `skip` marks are not probed and their rows and columns are zero
#' @noRd
.trustOuterFd <- function(fn, gr, relStep, lower, upper, record = NULL) {
  .n <- length(lower)
  function(x, g0, skip = NULL) {
    if (is.function(record)) {
      .was <- record(FALSE)
      on.exit(record(.was), add = TRUE)
    }
    # best-effort re-settle: a failing restore must not mask the probe's own error
    on.exit(tryCatch(fn(x), error = function(e) NULL), add = TRUE, after = FALSE)
    force(g0)
    .h <- matrix(0.0, .n, .n)
    for (.j in seq_len(.n)) {
      if (isTRUE(skip[.j])) {
        next
      }
      .step <- relStep * max(abs(x[.j]), 1.0)
      if (x[.j] + .step > upper[.j]) {
        .step <- -.step
      }
      if (x[.j] + .step < lower[.j]) {
        return(NULL)
      }
      .xp <- x
      .xp[.j] <- x[.j] + .step
      fn(.xp)
      .h[, .j] <- (gr(.xp) - g0) / .step
    }
    if (any(skip)) {
      .h[skip, ] <- 0
    }
    if (!all(is.finite(.h))) {
      return(NULL)
    }
    0.5 * (.h + t(.h))
  }
}

#' Resolve the trust region's radii and tolerances
#'
#' `rinit` mirrors `RcppTrust::bobyqa()`'s own default-rhobeg formula so swapping
#' `outerOpt="bobyqa"` for `"trust"` starts from a comparable region; `rmax`
#' reuses the 8x growth ceiling of the other `RcppTrust` solves in this package.
#' A scaled start of all zeros would give a zero (never-stepping) radius.
#' @param par scaled starting vector
#' @param control the foceiControl list
#' @return list of `rinit`, `rmax`, `fterm`, `mterm`
#' @noRd
.trustOuterRegion <- function(par, control) {
  .rinit <- control$outerTrustRinit
  if (is.null(.rinit)) {
    .rinit <- min(0.95, 0.2 * max(abs(par)))
  }
  if (!is.finite(.rinit) || .rinit <= 0) {
    .rinit <- 0.2
  }
  .rmax <- control$outerTrustRmax
  if (is.null(.rmax)) {
    .rmax <- 8 * .rinit
  }
  .fterm <- control$outerTrustFterm
  if (is.null(.fterm)) {
    .sigdig <- control$sigdig
    if (length(.sigdig) != 1L || !is.finite(.sigdig)) {
      .sigdig <- 3
    }
    .fterm <- 10^(-.sigdigTol(.sigdig) - 2)
  }
  .mterm <- control$outerTrustMterm
  if (is.null(.mterm)) {
    .mterm <- .fterm
  }
  list(rinit = .rinit, rmax = .rmax, fterm = .fterm, mterm = .mterm)
}

#' Newton decrement of an `RcppTrust::trust()` result
#'
#' `0.5 * g' H^-1 g` -- the objective decrease a full Newton step from the
#' reported point would predict, directly comparable to `fterm`.  `NA` when the
#' Hessian is not positive definite, which at a reported minimum is itself a
#' failure to converge.
#' @param result the list `RcppTrust::trust()` returned
#' @return the decrement, or `NA_real_`
#' @noRd
.trustOuterDecrement <- function(result) {
  .h <- result$hessian
  .g <- result$gradient
  if (is.null(.h) || is.null(.g) || !all(is.finite(.h)) || !all(is.finite(.g))) {
    return(NA_real_)
  }
  .ch <- try(chol(.h), silent = TRUE)
  if (inherits(.ch, "try-error")) {
    return(NA_real_)
  }
  0.5 * sum(backsolve(.ch, .g, transpose = TRUE)^2)
}

#' Run the outer trust region, re-entering it while it stops short
#'
#' `trust_solve_c()` reports `converged=TRUE` off its own step/model tolerance,
#' which a collapsing trust region satisfies at a point that is not stationary
#' at all (measured: a fit exited at 133.34 whose full Newton step still
#' predicted a 530 decrease).  Re-entering from that point restores the initial
#' radius, which is what lets it move again.
#' @param objfun the value/gradient/hessian function
#' @param par starting vector
#' @param region `.trustOuterRegion()` output
#' @param iterlim TOTAL iteration budget, across restarts
#' @param restarts maximum number of re-entries
#' @param state `.trustOuterState()` output, shared with `objfun`
#' @return the `RcppTrust::trust()` result, with `iterations` totalled and
#'   `restarts`, `newtonDecrement`, `underConverged`, `activeBounds` and
#'   `activeChanges` added
#' @noRd
.trustOuterRun <- function(objfun, par, region, iterlim, restarts, state) {
  .x <- par
  .left <- iterlim
  .used <- 0L
  .nRestart <- 0L
  .maxActive <- 2L * length(par) + 2L
  repeat {
    .ret <- withCallingHandlers(
      RcppTrust::trust(
        objfun,
        parinit = .x,
        rinit = region$rinit,
        rmax = region$rmax,
        iterlim = .left,
        fterm = region$fterm,
        mterm = region$mterm,
        minimize = TRUE,
        blather = FALSE
      ),
      # a hold is signalled by a condition raised from objfun, which trust
      # reports as an error in the call; that is control flow, not a run note
      # (an error kept by `.trustOuterGuard()` is reported by `.trustOuterRaise()` instead)
      warning = function(w) {
        if (
          (state$snapPending || !is.null(state$error)) &&
            grepl("call to objfun", conditionMessage(w), fixed = TRUE)
        ) {
          invokeRestart("muffleWarning")
        }
      }
    )
    .trustOuterRaise(state)
    .used <- .used + .ret$iterations
    .left <- .left - .ret$iterations
    if (state$snapPending) {
      # re-enter from the incumbent with the marked coordinates on their bounds
      state$snapPending <- FALSE
      state$activeChanges <- state$activeChanges + 1L
      if (state$activeChanges > .maxActive || .left < 1L) {
        # the hold is not applied, and trust's argument here is the trial that
        # left the box -- give back the incumbent, the best feasible point
        state$held[state$snapNew] <- FALSE
        state$heldAt[state$snapNew] <- NA_real_
        if (!is.null(state$inc)) {
          .ret$argument <- state$inc$x
          .ret$value <- state$inc$value
          .ret$gradient <- state$inc$gradient
          .ret$hessian <- state$inc$hessian
        }
        .ret$converged <- FALSE
        .decr <- NA_real_
        .under <- TRUE
        break
      }
      .x <- state$inc$x
      .x[state$held] <- state$heldAt[state$held]
      state$inc <- NULL
      next
    }
    .inc <- state$inc
    .arg <- .ret$argument
    .arg[state$held] <- state$heldAt[state$held]
    .atInc <- !is.null(.inc) && isTRUE(all(.arg == .inc$x))
    .end <- if (.atInc) .inc$value else .ret$value
    if (!state$noSnap && .left >= 1L && isTRUE(state$best$value < .end)) {
      # a hold ended above a point already accepted: return to it and finish
      # as plain trust, without holds (checked before any release, which
      # could otherwise alternate holds between worse points)
      state$noSnap <- TRUE
      state$held[] <- FALSE
      state$heldAt[] <- NA_real_
      state$inc <- NULL
      .x <- state$best$x
      next
    }
    if (.atInc && isTRUE(.ret$converged)) {
      # an equal-bound coordinate has no inside to return to
      .inward <- state$held &
        state$lower < state$upper &
        ifelse(state$heldAt == state$lower, .inc$gradient < 0, .inc$gradient > 0)
      if (any(.inward)) {
        # a held coordinate wants back in: same point, wider model
        state$held[.inward] <- FALSE
        .m <- .trustOuterMask(.inc$gradient, .inc$hessian, state$held)
        state$inc$gm <- .m$gradient
        state$inc$hm <- .m$hessian
        .inc <- state$inc
        state$activeChanges <- state$activeChanges + 1L
        if (state$activeChanges <= .maxActive && .left >= 1L) {
          .x <- .inc$x
          next
        }
        .ret$converged <- FALSE
      }
    }
    .tol <- region$fterm
    .checked <- FALSE
    if (.atInc) {
      .ret$argument <- .arg
      # `value` is rescued alongside the curvature because trust's error return
      # carries neither: focei recomputes the objective itself, but `optReturn`
      # should not report a gradient for a point whose value it dropped
      .ret$value <- .inc$value
      .ret$gradient <- .inc$gradient
      .ret$hessian <- .inc$hessian
      .decr <- .trustOuterDecrement(list(gradient = .inc$gm, hessian = .inc$hm))
      if ((is.na(.decr) || .decr > .tol) && isTRUE(.ret$converged) && is.function(state$verify)) {
        # a BFGS matrix says little about the curvature at the end: a finite-difference Hessian decides.
        # Trust itself stops on a step that gains less than fterm, and the full Newton step's decrement
        # over-states what a step inside the region gains, so with the exact curvature ten fterm is stationary.
        .chk <- state$verify(.inc$x, .inc$gradient, state$held)
        if (!is.null(.chk)) {
          .m <- .trustOuterMask(.inc$gradient, .chk, state$held)
          .decr <- .trustOuterDecrement(list(gradient = .m$gradient, hessian = .m$hessian))
          .ret$hessian <- .chk
          # a restart re-enters at the incumbent, which answers from its cached model
          state$inc$hessian <- .chk
          state$inc$hm <- .m$hessian
          .tol <- 10 * region$fterm
          .checked <- TRUE
        }
      }
    } else {
      # trust ended at a point this incumbent does not name, so the two are out
      # of step and the value-only shortcut may have answered a trial from a
      # point trust never accepted: the curvature it reports cannot be vouched
      # for.  Drop the incumbent so a re-entry rebuilds it from trust's own
      # point, and refuse to read a Newton decrement out of it.
      state$inc <- NULL
      .decr <- NA_real_
    }
    .under <- is.na(.decr) || .decr > .tol
    .again <- .under &&
      isTRUE(.ret$converged) &&
      .nRestart < restarts &&
      .left >= 1L &&
      # the same point again only helps with the checked curvature
      (.checked || max(abs(.ret$argument - .x)) > 0)
    if (!.again) {
      break
    }
    .x <- .ret$argument
    .nRestart <- .nRestart + 1L
  }
  if (!state$noSnap && isTRUE(state$best$value < .ret$value)) {
    # out of budget before a return to the best point: report it, unconverged
    .ret$argument <- state$best$x
    .ret$value <- state$best$value
    .ret$gradient <- state$best$gradient
    .ret$hessian <- state$best$hessian
    .ret$converged <- FALSE
    .decr <- NA_real_
    .under <- TRUE
  }
  .ret$iterations <- .used
  .ret$restarts <- .nRestart
  .ret$newtonDecrement <- .decr
  .ret$underConverged <- .under
  .ret$activeBounds <- which(state$held)
  .ret$activeChanges <- state$activeChanges
  .ret
}

#' Does `outerTrustHessian = "auto"` read the exact outer Hessian?
#'
#' Only when `options(nlmixr2est.outerHessianSweep = TRUE)` makes the exact Hessian cheap (one reverse sweep).
#' @return logical(1)
#' @noRd
.foceiOuterAutoExact <- function() {
  isTRUE(getOption("nlmixr2est.outerHessianSweep", FALSE))
}

#' Which curvature source `outerOpt="trust"` starts from
#'
#' `"auto"` is the damped-BFGS update; the exact Hessian is `"analytic"`.
#'
#' `fast=` is not settled when `foceiControl()` validates it -- a `linCmt()`
#' model has it downgraded later -- so an explicit `"analytic"` that the fit
#' cannot serve is reported here and demoted, rather than aborting the fit.
#' @param control the foceiControl list
#' @return one of `"analytic"`, `"hybrid"`, `"bfgs"`, `"fd"`
#' @noRd
.trustOuterMethod <- function(control) {
  .method <- control$outerTrustHessian
  if (is.null(.method)) {
    .method <- "auto"
  }
  .analytic <- isTRUE(control$fast) && is.function(control$hessian)
  if (!.analytic) {
    if (.method %in% c("analytic", "hybrid")) {
      warning("analytic outer Hessian needs fast=TRUE; trust uses BFGS", call. = FALSE)
    }
    if (.method %in% c("analytic", "hybrid", "auto")) .method <- "bfgs"
  } else if (.method == "auto") {
    # BFGS reached the exact-Hessian optimum in less time than the hybrid (but not for linCmt(),
    # `outerTrustAutoHybrid`); the one-sweep exact Hessian (an opt-in option) is cheap, so it serves every iteration
    .method <- if (.foceiOuterAutoExact()) {
      "analytic"
    } else if (isTRUE(control$outerTrustAutoHybrid)) {
      "hybrid"
    } else {
      "bfgs"
    }
  }
  .method
}

#' Curvature supplier for `outerOpt="trust"`
#'
#' Serves the requested source and falls back to the damped-BFGS update when it
#' cannot answer.  Support for the analytic Hessian is a property of the model,
#' not of the point, so one refusal switches the run for good rather than paying
#' the failed probe again every iteration.
#' The BFGS update runs on every call that reaches here whatever source serves
#' it, so the fallback starts from a matrix that already knows the problem
#' rather than the identity.  `"hybrid"` is that update, reseeded from the exact
#' Hessian on its first call and every `outerTrustHybridEvery` calls after.
#' @param control the foceiControl list, with the `hessian` and `outerRecord`
#'   entries the C++ driver adds
#' @param fn,gr outer objective and gradient
#' @param relStep relative step, for both the analytic entry and the difference
#' @param lower,upper box the outer problem optimizes in
#' @return environment with `hessian(x, gradient)`, `exact(x)`, `calls`,
#'   `fallback`, the current `method` and the BFGS state
#' @noRd
.trustOuterCurvature <- function(control, fn, gr, relStep, lower, upper) {
  .fd <- .trustOuterFd(fn, gr, relStep, lower, upper, control$outerRecord)
  .state <- new.env(parent = emptyenv())
  .state$method <- .trustOuterMethod(control)
  .state$b <- diag(length(lower))
  .state$calls <- 0L
  .state$curvatureCalls <- 0L
  .every <- control$outerTrustHybridEvery
  if (is.null(.every)) {
    .every <- 5L
  }
  .state$fallback <- FALSE
  # only a Hessian that was asked for by name says it was refused
  .quiet <- is.null(control$outerTrustHessian) || identical(control$outerTrustHessian, "auto")
  .state$exact <- function(x) {
    .state$calls <- .state$calls + 1L
    tryCatch(control$hessian(x, relStep = relStep), error = function(e) {
      .state$fallback <- TRUE
      .state$method <- "bfgs"
      # (an adjointGrad fit is told whatever "auto" chose: it loses the exact Hessian for the rest of the fit)
      if (!.quiet || isTRUE(control$adjointGrad)) {
        warning(sprintf("%s; trust continues with BFGS for the rest of the fit", conditionMessage(e)), call. = FALSE)
      }
      NULL
    })
  }
  .state$hessian <- function(x, g) {
    .qn <- .trustOuterBfgs(.state, x, g)
    .h <- NULL
    if (.state$method == "analytic") {
      .h <- .state$exact(x)
    } else if (.state$method == "hybrid") {
      if (.state$curvatureCalls %% .every == 0L) {
        .h <- .state$exact(x)
        # an indefinite exact Hessian serves this step but cannot seed the damped update
        if (!is.null(.h) && !inherits(try(chol(.h), silent = TRUE), "try-error")) {
          .state$b <- .h
        }
      }
      .state$curvatureCalls <- .state$curvatureCalls + 1L
    } else if (.state$method == "fd") {
      .h <- .fd(x, g)
    }
    if (is.null(.h)) {
      .h <- .qn
    }
    .h
  }
  .state
}

#' Mask the gradient and Hessian for the coordinates held on a bound
#'
#' A zero gradient and a decoupled unit diagonal make the model's step in a
#' held coordinate exactly zero, so trust never moves it.
#' @param g,h the gradient and Hessian at a point
#' @param held logical, which coordinates are held
#' @return list of `gradient`, `hessian`
#' @noRd
.trustOuterMask <- function(g, h, held) {
  if (any(held)) {
    g[held] <- 0
    h[held, ] <- 0
    h[, held] <- 0
    .w <- which(held)
    h[cbind(.w, .w)] <- 1
  }
  list(gradient = g, hessian = h)
}

#' The shared state of one `outerOpt="trust"` run
#'
#' `inc` is the incumbent (`x`, `value`, unmasked `gradient`/`hessian` and the
#' masked `gm`/`hm` trust was given); `held`/`heldAt` the coordinates on a
#' bound; `snapPending` asks the run loop to re-enter with a new hold, and
#' `snapNew` marks the coordinates that hold covers.  `best` is the lowest
#' accepted incumbent; `noSnap` turns holds off once a run has to return to it;
#' `snapSeen` the points already held at.
#' @param lower,upper box the outer problem optimizes in
#' @return an environment
#' @noRd
.trustOuterState <- function(lower, upper) {
  .s <- new.env(parent = emptyenv())
  .s$lower <- lower
  .s$upper <- upper
  .s$inc <- NULL
  .s$held <- rep(FALSE, length(lower))
  .s$heldAt <- rep(NA_real_, length(lower))
  .s$infeasibleRun <- 0L
  .s$best <- NULL
  .s$noSnap <- FALSE
  .s$snapSeen <- list()
  .s$snapPending <- FALSE
  .s$snapNew <- rep(FALSE, length(lower))
  .s$activeChanges <- 0L
  .s$error <- NULL
  .s
}

#' Keep an error raised by the outer objective, gradient or Hessian
#'
#' `RcppTrust::trust()` catches an error raised inside its objective function and returns as if the
#' iterations had run out, so the fit looked like it had stopped after one evaluation and nothing said why.
#' The error is stopped here again (trust still ends) after it is stored, and `.trustOuterRun()` reports it.
#' @param expr the call of the objective, gradient or curvature
#' @param state `.trustOuterState()` output
#' @return the value of `expr`
#' @noRd
.trustOuterGuard <- function(expr, state) {
  tryCatch(
    expr,
    error = function(e) {
      if (is.null(state$error)) {
        state$error <- e
      }
      stop(e)
    }
  )
}

#' Say that the outer trust run ended on an error of the objective, gradient or Hessian
#'
#' The error is raised again as it is, as `nlminb`, `bobyqa` and `lbfgsb3c` do when their objective fails, so the
#' fit stops and says why instead of ending at its current point as if the iterations had run out.  A refusal of the
#' adjoint gradient is one of them: the fit then starts again on the forward gradient (the restart that follows
#' `.foceiFitInternal()`).
#' @param state `.trustOuterState()` output
#' @return `NULL`, invisibly
#' @noRd
.trustOuterRaise <- function(state) {
  .e <- state$error
  if (is.null(.e)) {
    return(invisible(NULL))
  }
  stop(.e)
}

#' The value/gradient/Hessian function `RcppTrust::trust()` calls
#'
#' `trust` is unbounded, so a point outside the box -- or one the inner problem
#' could not evaluate -- is reported as an infinite objective and the region
#' shrinks.  On an active bound that alone converges only linearly (every step
#' points outside, so every iteration is region-limited) and can satisfy
#' `fterm` on the bound with a large gradient.  So once the model's step has
#' left the box through a coordinate twice from the same incumbent, that
#' coordinate is held on its bound (its model masked so the step in it is
#' zero) and the run re-enters on the free ones; `.trustOuterRun()` releases
#' it when the gradient at a converged point pulls it back inside.
#' @param fn,gr outer objective and gradient
#' @param curvature `.trustOuterCurvature()` output
#' @param lower,upper box the outer problem optimizes in
#' @param region `.trustOuterRegion()` output
#' @param state `.trustOuterState()` output
#' @return function(x) returning `list(value=, gradient=, hessian=)`
#' @noRd
.trustOuterObjfun <- function(fn, gr, curvature, lower, upper, region, state) {
  .n <- length(lower)
  .reject <- list(value = Inf, gradient = rep(0.0, .n), hessian = diag(.n))
  # RcppTrust reads the gradient and Hessian only at points it accepts, and it can
  # only accept a trial whose value is below the incumbent's (rho >= 1/4, or the
  # termination branch with ftry < f).  A trial that is no improvement therefore gets
  # its value only -- the analytic Hessian is the expensive part of an iteration and
  # would be discarded.  One below the incumbent is still evaluated in full: it is
  # the ones trust CAN accept that are cheap to get wrong.  The incumbent is tracked
  # by replaying trust's own acceptance test (same preddiff, fterm/mterm; no
  # parscale, minimize = TRUE).  If floating-point differences separate the two
  # incumbents, the run loop refuses to vouch for the resulting curvature.
  .fterm <- if (is.null(region$fterm)) 0 else region$fterm
  .mterm <- if (is.null(region$mterm)) 0 else region$mterm
  function(x) {
    if (state$snapPending) {
      # trust catches this and returns; the run loop re-enters from the incumbent
      stop(structure(
        class = c("trustOuterSnap", "error", "condition"),
        list(message = "trust outer: coordinate held on a bound", call = NULL)
      ))
    }
    .out <- !state$held & (x < lower | x > upper)
    .snap <- FALSE
    if (any(.out)) {
      if (!is.null(state$inc)) {
        state$infeasibleRun <- state$infeasibleRun + 1L
        if (state$infeasibleRun >= 2L && !state$noSnap) {
          .bound <- ifelse(x[.out] < lower[.out], lower[.out], upper[.out])
          .to <- state$inc$x
          .to[.out] <- .bound
          # never hold at a point already held at: that only cycles
          if (!any(vapply(state$snapSeen, identical, NA, .to))) {
            x <- .to
            .snap <- TRUE
          }
        }
      }
      if (!.snap) {
        return(.reject)
      }
    }
    x[state$held] <- state$heldAt[state$held]
    .inc <- state$inc
    if (!.snap && !is.null(.inc) && isTRUE(all(x == .inc$x))) {
      # a (re)start at the incumbent: already known
      return(list(value = .inc$value, gradient = .inc$gm, hessian = .inc$hm))
    }
    .v <- .trustOuterGuard(fn(x), state)
    if (!is.finite(.v)) {
      return(.reject)
    }
    if (!.snap && !is.null(.inc) && .v >= .inc$value) {
      # cannot be accepted: value only
      return(list(value = .v, gradient = .inc$gm, hessian = .inc$hm))
    }
    if (identical(curvature$method, "analytic")) {
      # the gradient and the sweep Hessian of this point share one forward solve
      foceiGradShareSweep(TRUE)
      on.exit(foceiGradShareSweep(FALSE), add = TRUE)
    }
    .g <- .trustOuterGuard(gr(x), state)
    if (length(.g) != .n || !all(is.finite(.g))) {
      return(.reject)
    }
    .h <- .trustOuterGuard(curvature$hessian(x, .g), state)
    if (is.null(.h) || !all(is.finite(.h))) {
      return(.reject)
    }
    if (.snap) {
      # A legal box bound can still be outside the objective's domain.
      state$held[.out] <- TRUE
      state$heldAt[.out] <- .bound
      state$snapNew <- .out
      state$snapSeen <- c(state$snapSeen, list(x))
      state$snapPending <- TRUE
      return(.reject)
    }
    .m <- .trustOuterMask(.g, .h, state$held)
    .accepted <- is.null(.inc)
    if (!.accepted) {
      .p <- x - .inc$x
      .pred <- sum(.p * (.inc$gm + drop(.inc$hm %*% .p) / 2))
      .term <- abs(.v - .inc$value) < .fterm || abs(.pred) < .mterm
      .accepted <- if (.term) {
        .v < .inc$value
      } else {
        # `>=`, not `>`: trust rejects on `rho < 0.25`, so at exactly 1/4 it
        # accepts.  Replaying that as `>` disagrees there by construction, and
        # a disagreement is what puts this incumbent out of step with trust's.
        is.finite(.pred) && .pred != 0 && (.v - .inc$value) / .pred >= 0.25
      }
    }
    if (.accepted) {
      state$inc <- list(
        x = x,
        value = .v,
        gradient = .g,
        hessian = .h,
        gm = .m$gradient,
        hm = .m$hessian
      )
      state$infeasibleRun <- 0L
      if (is.null(state$best) || .v < state$best$value) {
        state$best <- state$inc
      }
    }
    list(value = .v, gradient = .m$gradient, hessian = .m$hessian)
  }
}

#' The end-point check of a BFGS trust run
#'
#' The Newton decrement `0.5 g' B^-1 g` needs the curvature at the end point, and the BFGS matrix `B` is only an
#' approximation: it can call a stationary point unconverged.  When the decrement is in doubt this gives one
#' finite-difference Hessian of the gradient there in the free coordinates (one gradient each), which replaces
#' them in `B` so that a restart begins from it.  A coordinate held on a bound, or with no room for a difference
#' step, keeps its BFGS curvature.  A hybrid run asks for the exact Hessian instead, and differences only when it
#' is refused.  Not used when the curvature is exact.
#' @param curvature `.trustOuterCurvature()` output
#' @param fn,gr outer objective and gradient
#' @param relStep relative difference step
#' @param lower,upper box the outer problem optimizes in
#' @param record,hold `.foceiOuterRecord()` and `.foceiOuterHold()`, or `NULL`;
#'   the probes stay out of the history and leave the fit's inner state alone
#' @return function(x, gradient, held) giving a Hessian, or `NULL` (nothing to check with)
#' @noRd
.trustOuterVerify <- function(curvature, fn, gr, relStep, lower, upper, record = NULL, hold = NULL) {
  .fd <- .trustOuterFd(fn, gr, relStep, lower, upper, record)
  function(x, g, held = rep(FALSE, length(x))) {
    if (identical(curvature$method, "hybrid")) {
      .h <- curvature$exact(x)
      if (!is.null(.h)) {
        if (!inherits(try(chol(.h), silent = TRUE), "try-error")) {
          curvature$b <- .h
        }
        curvature$xPrev <- x
        curvature$gPrev <- g
        return(.h)
      }
    }
    if (!identical(curvature$method, "bfgs")) {
      return(NULL)
    }
    if (is.function(hold)) {
      hold(TRUE)
      on.exit(hold(FALSE), add = TRUE)
    }
    # nor is a coordinate with no room for a difference step on either side
    .s <- relStep * pmax(abs(x), 1.0)
    .skip <- held | (x + .s > upper & x - .s < lower)
    .h <- tryCatch(.fd(x, g, .skip), error = function(e) {
      # a stop request or a declined gradient ends the fit (.foceiOuterOpt()); any other failed probe
      # only leaves the check undecided
      if (isTRUE(.nmStopFileRequested()) || isTRUE(.foceiOuterDeclined())) {
        stop(e)
      }
      NULL
    })
    if (is.null(.h)) {
      return(NULL)
    }
    # coordinates not probed keep the BFGS curvature, uncoupled
    .free <- !.skip
    .b <- curvature$b
    .b[.free, ] <- 0
    .b[, .free] <- 0
    .b[.free, .free] <- .h[.free, .free]
    if (!inherits(try(chol(.b), silent = TRUE), "try-error")) {
      curvature$b <- .b
    }
    # the next secant pair starts here, not at a trial the run left behind
    curvature$xPrev <- x
    curvature$gPrev <- g
    .b
  }
}

#' Trust-region Newton outer optimizer (`outerOpt="trust"`)
#'
#' Drives the outer (population theta) problem with `RcppTrust`'s port of
#' Geyer's trust-region algorithm, with the curvature `outerTrustHessian` asks
#' for: the hybrid (BFGS reseeded from the exact Hessian), BFGS, the analytic or
#' the finite-difference Hessian.
#' @noRd
.trustOuter <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  rxode2::rxReq("RcppTrust")
  .n <- length(par)
  .lower <- rep_len(lower, .n)
  .upper <- rep_len(upper, .n)
  .relStep <- control$outerTrustRelStep
  if (is.null(.relStep)) {
    .relStep <- 1e-3
  }
  .curvature <- .trustOuterCurvature(control, fn, gr, .relStep, .lower, .upper)
  .region <- .trustOuterRegion(par, control)
  .state <- .trustOuterState(.lower, .upper)
  .state$verify <- .trustOuterVerify(
    .curvature,
    fn,
    gr,
    .relStep,
    .lower,
    .upper,
    control$outerRecord,
    control$outerHold
  )
  .ret <- .trustOuterRun(
    .trustOuterObjfun(fn, gr, .curvature, .lower, .upper, .region, .state),
    par,
    .region,
    .trustOuterCount(control$maxOuterIterations, 1L),
    .trustOuterCount(control$outerTrustRestarts, 0L),
    .state
  )
  if (isTRUE(.ret$converged) && .ret$underConverged) {
    warning("outer trust stopped short of a stationary point", call. = FALSE)
  }
  .ret$x <- .ret$argument
  .ret$par <- .ret$argument
  # trust reports convergence as a logical; focei expects optim()'s 0/1.
  .ret$convergence <- if (isTRUE(.ret$converged)) 0L else 1L
  .ret$message <- .trustOuterMessage(.ret)
  .ret$hessianEvaluations <- .curvature$calls
  .ret$hessianFallback <- .curvature$fallback
  .ret
}

#' A non-negative integer control value, or its floor
#' @param value the control value
#' @param floor the smallest value the caller can use
#' @return an integer, at least `floor`
#' @noRd
.trustOuterCount <- function(value, floor) {
  .v <- suppressWarnings(as.integer(value))
  if (length(.v) != 1L || is.na(.v) || .v < floor) floor else .v
}

#' Translate a trust result into focei's minimization message
#' @param ret `.trustOuterRun()` output
#' @return the message string
#' @noRd
.trustOuterMessage <- function(ret) {
  if (!isTRUE(ret$converged)) {
    "iteration limit reached without convergence (RcppTrust::trust)"
  } else if (isTRUE(ret$underConverged)) {
    "converged without a stationary point (RcppTrust::trust)"
  } else {
    "relative convergence (RcppTrust::trust)"
  }
}

.nloptr <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ..., nloptrAlgoritm = "NLOPT_LD_MMA") {
  rxode2::rxReq("nloptr")
  .ctl <- list(
    algorithm = nloptrAlgoritm,
    xtol_rel = control$reltol,
    xtol_abs = rep_len(control$abstol, length(par)),
    ftol_abs = control$abstol,
    ftol_rel = control$reltol,
    print_level = 0,
    check_derivatives = FALSE,
    check_derivatives_print = FALSE,
    maxeval = control$maxOuterIterations
  )
  .ret <- nloptr::nloptr(
    x0 = par,
    eval_f = fn,
    eval_grad_f = gr,
    lb = lower,
    ub = upper,
    opts = .ctl
  )
  .ret$par <- .ret$solution
  .ret$x <- .ret$solution
  .ret$convergence <- .ret$status
  .ret$value <- .ret$objective
  .ret
}

.slsqp <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  .nloptr(par, fn, gr, lower, upper, control, ..., nloptrAlgoritm = "NLOPT_LD_SLSQP")
}

.lbfgsbLG <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  .ctlLocal <- list(
    algorithm = "NLOPT_LD_LBFGS",
    xtol_rel = control$reltol,
    xtol_abs = rep_len(control$abstol, length(par)),
    ftol_abs = control$abstol,
    ftol_rel = control$reltol,
    print_level = 0,
    check_derivatives = FALSE,
    check_derivatives_print = FALSE,
    maxeval = control$maxOuterIterations
  )
  .ctl <- opts <- list(
    "algorithm" = "NLOPT_LD_AUGLAG",
    xtol_rel = control$reltol,
    xtol_abs = rep_len(control$abstol, length(par)),
    ftol_abs = control$abstol,
    ftol_rel = control$reltol,
    maxeval = control$maxOuterIterations,
    "local_opts" = .ctlLocal,
    "print_level" = 0
  )
  .ret <- nloptr::nloptr(
    x0 = par,
    eval_f = fn,
    eval_grad_f = gr,
    lb = lower,
    ub = upper,
    opts = .ctl
  )
  .ret$par <- .ret$solution
  .ret$x <- .ret$solution
  .ret$convergence <- .ret$status
  .ret$value <- .ret$objective
  .ret
}

.rxode2stateOdeNoOutput <- function(x) {
  setdiff(rxode2stateOde(x), "output")
}

#' Order matExp() compartments source-first from the k_from_to graph
#'
#' With `indLin()` the forcing state parses as compartment 1, misplacing
#' default dosing; a topological sort of the `k_<from>_<to>` graph restores
#' the ODE-equivalent order.
#'
#' @param states character vector of compartment names (no "output")
#' @param kNames character vector of model lhs names (the k_from_to constants)
#' @return `states` reordered source-first; unchanged when no graph is available
#' @noRd
.rxMatExpStateOrder <- function(states, kNames) {
  if (length(states) < 2L) {
    return(states)
  }
  .from <- character(0)
  .to <- character(0)
  for (.k in kNames) {
    .m <- regmatches(.k, regexec("^k[_.]([^_.]+)[_.]([^_.]+)$", .k))[[1L]]
    if (length(.m) == 3L && .m[2L] %in% states && .m[3L] %in% states) {
      .from <- c(.from, .m[2L])
      .to <- c(.to, .m[3L])
    }
  }
  if (length(.from) == 0L) {
    return(states)
  }
  .indeg <- stats::setNames(integer(length(states)), states)
  for (.t in .to) {
    .indeg[.t] <- .indeg[.t] + 1L
  }
  .ord <- character(0)
  .rem <- states
  while (length(.rem) > 0L) {
    .ready <- .rem[.indeg[.rem] == 0L]
    .pick <- if (length(.ready) > 0L) .ready[1L] else .rem[1L]
    .ord <- c(.ord, .pick)
    .rem <- setdiff(.rem, .pick)
    for (.t in .to[.from == .pick]) {
      .indeg[.t] <- .indeg[.t] - 1L
    }
  }
  .ord
}

.rxInjectMatExpDdt <- function(s) {
  .mv <- rxode2::rxModelVars(s)
  if (!is.list(.mv$indLin) || length(.mv$indLin) != 4L) {
    return(invisible(FALSE))
  }
  .states <- .rxode2stateOdeNoOutput(s)
  if (length(.states) == 0L) {
    return(invisible(FALSE))
  }
  .states <- .rxMatExpStateOrder(.states, ls(envir = s, all.names = TRUE))
  rxode2::.rxInjectMatExpOdes(s)
  .ddt <- stats::setNames(rep("0", length(.states)), .states)
  for (.p in ls(envir = s, all.names = TRUE)) {
    .m <- regexec("^k[_.]([^_.]+)[_.]([^_.]+)$", .p)[[1L]]
    if (length(.m) == 1L) {
      next
    }
    .from <- substring(.p, .m[2L], .m[2L] + attr(.m, "match.length")[2L] - 1L)
    .to <- substring(.p, .m[3L], .m[3L] + attr(.m, "match.length")[3L] - 1L)
    if (.from %in% .states) {
      .ddt[[.from]] <- base::paste0(.ddt[[.from]], "-(", .p, ")*", .from)
    }
    if (.to %in% .states) {
      .ddt[[.to]] <- base::paste0(.ddt[[.to]], "+(", .p, ")*", .from)
    }
  }
  # Append any indLin() forcing functions (e.g. Michaelis-Menten elimination)
  # captured by rxode2::rxS() (stored as per-state rx__indLinForce_<state>__
  # symengine variables) so the emitted d/dt() includes the nonlinear term.
  for (.st in .states) {
    .forceName <- base::paste0("rx__indLinForce_", .st, "__")
    if (base::exists(.forceName, envir = s, inherits = FALSE)) {
      .force <- base::get(.forceName, envir = s, inherits = FALSE)
      .ddt[[.st]] <- base::paste0(
        .ddt[[.st]],
        "+(",
        rxode2::rxFromSE(.force),
        ")"
      )
    }
  }
  s$..ddt <- base::paste0("d/dt(", .states, ")=", .ddt)
  invisible(TRUE)
}

#' Keep a PURE-LINEAR matExp() model in native (unflattened) form
#'
#' Unlike [.rxInjectMatExpDdt()], this does not materialize `d/dt()` -- it
#' emits the literal `matExp()` keyword so the model solves through rxode2's
#' matrix-exponential driver (`rxControl(method="indLin")`) instead of an ODE
#' solver.  SAEM has no analytic-sensitivity consumer of the state
#' derivatives, so it is the only estimation method that uses this path
#' (#859); focei/nlm/nls still need `.rxInjectMatExpDdt()`'s explicit
#' `d/dt()` for their sensitivity machinery.
#'
#' Deliberately bails (returns `FALSE`, leaving `s$..ddt` untouched) on a
#' model with an `indLin()` forcing term, state-dependent (Michaelis-Menten
#' etc, flagged by a non-empty `wIndLin`) OR state-free (a forcing that
#' does not reference any state, flagged by a non-NULL `indLin$f` with an
#' empty `wIndLin` -- e.g. `indLin(central) <- 5`): even the state-free case
#' needs rxode2's `IndF()` forcing evaluation (`doIndLin` 2), which this
#' path does not emit, and state-dependent forcing needs the true
#' inductive-linearization iteration (`doIndLin` 3/4), which does not yet
#' converge reliably under SAEM's per-iteration parameter draws (diverges
#' from the ODE reference fit rather than merely differing in precision;
#' see #977 for the investigation and suspected contributing factors).
#' Those models keep flattening via `.rxInjectMatExpDdt()`, which appends
#' the forcing term to the materialized `d/dt()`.
#'
#' Also bails when the model has a `delay()` (`flags[["hasDelay"]]`):
#' `.saemFitModel()` (R/saem.R) forces the dense `dop853` solver for a delay
#' model, which would take precedence over this function's `method="indLin"`
#' request and try to integrate the emitted `"matExp()"` text -- which has
#' no `d/dt()` for it to integrate -- as a plain ODE.  Flattening keeps the
#' `d/dt()` that `dop853` needs.
#'
#' @param s symengine-pruned model environment
#' @return `TRUE`/invisibly `FALSE`; sets `s$..ddt` to `"matExp()"` on success
#' @noRd
.rxKeepMatExpNative <- function(s) {
  .mv <- rxode2::rxModelVars(s)
  if (!is.list(.mv$indLin) || length(.mv$indLin) != 4L) {
    return(invisible(FALSE))
  }
  if (!is.null(.mv$indLin$f)) {
    return(invisible(FALSE))
  }
  if (isTRUE(.mv$flags[["hasDelay"]] == 1L)) {
    return(invisible(FALSE))
  }
  .states <- .rxode2stateOdeNoOutput(s)
  if (length(.states) == 0L) {
    return(invisible(FALSE))
  }
  s$..ddt <- "matExp()"
  invisible(TRUE)
}

#' Get the THETA/ETA lines from rxode2 UI
#'
#' @param rxui This is the rxode2 ui object
#' @return The theta/eta lines
#' @author Matthew L. Fidler
#' @noRd
.uiGetThetaEta <- function(rxui) {
  .iniDf <- rxui$iniDf
  .w <- which(!is.na(.iniDf$ntheta))
  .etas <- NULL
  if (length(.w) > 0) {
    .thetas <- lapply(.w, function(i) {
      eval(parse(text = paste0("quote(", .iniDf$name[i], " <- THETA[", .iniDf$ntheta[i], "])")))
    })
    .i2 <- .iniDf[-.w, ]
  } else {
    .i2 <- .iniDf
    .thetas <- NULL
  }
  if (length(.i2$name) > 0) {
    .i2 <- .i2[.i2$neta1 == .i2$neta2, ]
    .etas <- lapply(seq_along(.i2$name), function(i) {
      eval(parse(text = paste0("quote(", .i2$name[i], " <- ETA[", .i2$neta1[i], "])")))
    })
  }
  c(.thetas, .etas)
}

#' Get the THETA/ETA params from the rxode2 UI
#'
#' @param rxui This is the rxode2 ui object
#' @return The params eirxode2 UI
#' @author Matthew L. Fidler
#' @noRd
.uiGetThetaEtaParams <- function(rxui, str = FALSE) {
  .iniDf <- rxui$iniDf
  .w <- which(!is.na(.iniDf$ntheta))
  .etas <- NULL
  if (length(.w) > 0) {
    .thetas <- vapply(
      .w,
      function(i) {
        paste0("THETA[", .iniDf$ntheta[i], "]")
      },
      character(1),
      USE.NAMES = FALSE
    )
    .i2 <- .iniDf[-.w, ]
  } else {
    .etas <- NULL
    .i2 <- .iniDf
    .thetas <- character(0)
  }
  if (length(.i2$name) > 0) {
    .i2 <- .i2[.i2$neta1 == .i2$neta2, ]
    .etas <- vapply(
      seq_along(.i2$name),
      function(i) {
        paste0("ETA[", .i2$neta1[i], "]")
      },
      character(1),
      USE.NAMES = FALSE
    )
  }
  .str <- paste(c(.thetas, .etas, rxui$covariates), collapse = ", ")
  if (str) {
    paste0("params(", .str, ")")
  } else {
    eval(parse(text = paste0("quote(params(", .str, "))")))
  }
}

#' @export
rxUiGet.foceiParams <- function(x, ...) {
  .ui <- x[[1]]
  .uiGetThetaEtaParams(.ui, str = TRUE)
}
attr(rxUiGet.foceiParams, "rstudio") <- "params(THETA[1], ETA[1])"

#' @export
rxUiGet.foceiCmtPreModel <- function(x, ...) {
  .ui <- x[[1]]
  .state <- .rxode2stateOdeNoOutput(.ui$mv0)
  if (length(.state) == 0) {
    return("")
  }
  .mv <- .ui$mv0
  if (is.list(.mv$indLin) && length(.mv$indLin) == 4L) {
    .state <- .rxMatExpStateOrder(.state, .mv$lhs)
  }
  paste(paste0("cmt(", .state, ")"), collapse = "\n")
}
attr(rxUiGet.foceiCmtPreModel, "rstudio") <- ""

# This handles the errors for focei
.createFoceiLineObject <- function(x, line) {
  .predDf <- rxUiGet.predDfFocei(list(x, TRUE))
  if (line > nrow(.predDf)) {
    return(NULL)
  }
  .predLine <- .predDf[line, ]
  .ret <- list(x, .predLine, line)
  class(.ret) <- c(paste(.predLine$distribution), "rxGetDistributionFoceiLines")
  .ret
}

#' This is a S3 method for getting the distribution lines for a base rxode2 focei problem
#'
#' @param line Parsed rxode2 model environment
#' @return Lines for the focei. This is based
#'   on the idea that the focei parameters are defined
#' @author Matthew Fidler
#' @keywords internal
#' @export
rxGetDistributionFoceiLines <- function(line) {
  UseMethod("rxGetDistributionFoceiLines")
}

#' Get pred only options
#'
#' @param env  rxode2 environment option
#'
#' @return  If the current method is requesting loglik instead of pred/r
#'  (required for cwres)
#'
#' @author Matthew L. Fidler
#'
#' @noRd
.getRxPredLlikOption <- function() {
  nlmixr2global$rxPredLlik
}

#' Get the AR(1) norm-form inner-model option
#'
#' TRUE only during the focei/foce/ebe norm inner-model build, so ar() endpoints
#' emit the Gaussian mean/variance (exact-Hessian) form.  Never set for
#' simulation or nlm.
#'
#' @return logical
#' @author Matthew L. Fidler
#' @noRd
.getRxArNormOption <- function() {
  isTRUE(nlmixr2global$rxArNorm)
}

#' Restore a real `rx_r_` variance, and expose `rx_nu_`, for llik-forced
#' norm/dnorm/t/cauchy endpoints
#'
#' `.handleSingleErrTypeNormOrTFoceiBase(rxPredLlik=TRUE)` (rxode2) forces
#' every `norm`/`dnorm`/`t`/`cauchy` endpoint through its log-likelihood
#' form so a single scalar can be emitted as `rx_pred_`.  That path always
#' sets `rx_r_ ~ 0` (a full log-density has no separate variance to
#' report) and never exposes the Student-t degrees of freedom -- but
#' `censEst.h`'s `doCensNormal1()`/`doCensT1()` M2/M3/M4 correction needs
#' both as real values (nlmixr2est/nlmixr2est#979, following the same
#' `rx_r_` fix originally made in nlm.R's `.nlmFixCensRLine()` for the
#' population model, #976).  `rx_rll_` (the standard deviation actually fed into
#' `llikNorm()`/`llikT()`/`llikCauchy()`) is emitted immediately before
#' `rx_r_` in the same branch, so square it back into `rx_r_` instead of
#' leaving the hardcoded 0.  `llikT()`/`llikXT()`'s own `nu` argument is
#' captured into a new `rx_nu_` line; cauchy is Student-t with `nu=1`
#' (nlmixr2est/nlmixr2est#979), so `llikCauchy()`/`llikXCauchy()` get
#' `rx_nu_ ~ 1`.  `dnorm` (no `nu` argument at all) and any other
#' distribution with no `rx_rll_` line are left alone -- `rx_nu_` is only
#' added when a Student-t/Cauchy call is found.
#'
#' @param lines A single endpoint's list of quoted model lines, as
#'   returned by `rxGetDistributionFoceiLines()` for one `predDf` row.
#' @return The same list, with `rx_r_ ~ 0` replaced by
#'   `rx_r_ ~ rx_rll_^2` when `rx_rll_` was emitted (otherwise unchanged),
#'   plus an appended `rx_nu_ ~ <nu>` line for a t()/cauchy() endpoint.
#' @author Matthew L. Fidler
#' @noRd
.fixCensRNuLine <- function(lines) {
  # Set by `rxUiGet.nlmModel0` (nlm-family) and by the FOCEi/FOCE/EBE llik
  # bundle builders (`rxUiGet.focei`/`.foce`/`.ebe`); off everywhere else, so
  # simulation and the saem/nls llik lines keep the plain `rx_r_ ~ 0`.
  if (!isTRUE(nlmixr2global$rxCensNuFix)) {
    return(lines)
  }
  if (!is.list(lines)) {
    return(lines)
  }
  # AR(1) (`ar()`) endpoint: `rx_rll_` is the MARGINAL sd -- the conditional
  # scale actually handed to llikT()/llikCauchy() is `rx_rll_*sqrt(1-phi^2)`
  # (.rxArEstLlikLines, rxode2) -- so squaring rx_rll_ back into rx_r_ would
  # hand the censoring correction the wrong scale (and rx_pred_f_ the marginal,
  # not conditional, location).  Leave the AR lines alone; censoring stays
  # uncorrected (and warned, .preProcessCensDistWarn) for those endpoints.
  if (
    any(vapply(
      lines,
      function(.l) {
        is.call(.l) && length(.l) == 3L && is.name(.l[[2]]) && grepl("^rx_arPhi_", as.character(.l[[2]]))
      },
      logical(1)
    ))
  ) {
    return(lines)
  }
  .hasRll <- any(vapply(
    lines,
    function(.l) {
      is.call(.l) && identical(.l[[1]], quote(`~`)) && identical(.l[[2]], quote(rx_rll_))
    },
    logical(1)
  ))
  if (!.hasRll) {
    return(lines)
  }
  .nu <- NULL
  for (.l in lines) {
    if (is.call(.l) && identical(.l[[1]], quote(`~`)) && identical(.l[[2]], quote(rx_pred_)) && is.call(.l[[3]])) {
      .fn <- as.character(.l[[3]][[1]])
      if (.fn == "llikT") {
        .nu <- .l[[3]][[3]]
      } else if (.fn == "llikXT") {
        .nu <- .l[[3]][[4]]
      } else if (.fn %in% c("llikCauchy", "llikXCauchy")) {
        .nu <- 1
      }
    }
  }
  .out <- vector("list", 0)
  for (.l in lines) {
    if (is.call(.l) && identical(.l[[1]], quote(`~`)) && identical(.l[[2]], quote(rx_r_)) && identical(.l[[3]], 0)) {
      # Reference the rx_rll_ VARIABLE, not its defining expression: for a
      # transformed prop()/pow() error model (propT()/powT()), that
      # expression contains the symbol rx_pred_, which is overwritten with
      # the scalar log-likelihood between the rx_rll_ and rx_r_ lines --
      # re-inlining it here would silently read the log-likelihood value
      # back in as the mean (nlmixr2est/nlmixr2est#976 follow-up).
      .out[[length(.out) + 1]] <- quote(rx_r_ ~ rx_rll_^2)
    } else {
      .out[[length(.out) + 1]] <- .l
      if (!is.null(.nu) && is.call(.l) && identical(.l[[1]], quote(`~`)) && identical(.l[[2]], quote(rx_rll_))) {
        .out[[length(.out) + 1]] <- bquote(rx_nu_ ~ .(.nu))
      }
    }
  }
  .out
}

# closed-form log-densities matching rxode2ll's llik*(); x is the observation and
# a, b, c the remaining arguments in order
.foceiLlikForms <- list(
  llikNorm = quote(-0.5 * log(2 * pi) - log(b) - 0.5 * ((x - a) / b)^2),
  llikT = quote(lgamma((a + 1) / 2) - lgamma(a / 2) - 0.5 * log(a * pi) - log(c) -
    (a + 1) / 2 * log(1 + ((x - b) / c)^2 / a)),
  llikCauchy = quote(-log(pi) - log(b) - log(1 + ((x - a) / b)^2)),
  llikPois = quote(x * log(a) - a - lgamma(x + 1)),
  llikBinom = quote(lgamma(a + 1) - lgamma(x + 1) - lgamma(a - x + 1) + x * log(b) + (a - x) * log(1 - b)),
  llikNbinom = quote(lgamma(x + a) - lgamma(a) - lgamma(x + 1) + a * log(b) + x * log(1 - b)),
  llikNbinomMu = quote(lgamma(x + a) - lgamma(a) - lgamma(x + 1) + a * log(a / (a + b)) + x * log(b / (a + b))),
  llikGeom = quote(log(a) + x * log(1 - a)),
  llikBeta = quote((a - 1) * log(x) + (b - 1) * log(1 - x) + lgamma(a + b) - lgamma(a) - lgamma(b)),
  llikChisq = quote((a / 2 - 1) * log(x) - x / 2 - a / 2 * log(2) - lgamma(a / 2)),
  llikExp = quote(log(a) - a * x),
  llikF = quote(lgamma((a + b) / 2) - lgamma(a / 2) - lgamma(b / 2) + a / 2 * log(a / b) +
    (a / 2 - 1) * log(x) - (a + b) / 2 * log(1 + a * x / b)),
  llikGamma = quote(a * log(b) - lgamma(a) + (a - 1) * log(x) - b * x),
  llikWeibull = quote(log(a / b) + (a - 1) * log(x / b) - (x / b)^a)
)

# ll() endpoint distributions whose llik*() call has a closed form above (dunif has none:
# its -Inf outside the support cannot be written in closed form)
.foceiLlikClosedDists <- c(
  "pois",
  "binom",
  "nbinom",
  "nbinomMu",
  "geom",
  "beta",
  "chisq",
  "dexp",
  "f",
  "dgamma",
  "weibull"
)

#' FOCEi's zero rule (src/inner.cpp) on a generated residual SD or variance
#'
#' A residual variance `<= 0` is taken as 1 and a tiny one floored at
#' `.foceiRFloor`, as FOCEi does with `rx_r_` (#1625).  Inserted after each
#' `rx_rll_ ~ <sd>` line (and, for `var = "rx_r_"`, after `rx_r_ ~ <variance>`),
#' unless the control asks for `propZero = "legacy"`.  The Gaussian endpoints a
#' Laplace fit itself rewrites to their log-density keep it even then: before
#' that rewrite they took FOCEi's rule in C (#2589).
#' @param lines one endpoint's quoted lines
#' @param env the model's UI (for its control)
#' @param var the variable to guard, `"rx_rll_"` (an SD) or `"rx_r_"` (a variance)
#' @return the lines with the guard added
#' @noRd
.foceiZeroGuard <- function(lines, env, var = "rx_rll_") {
  if (!is.list(lines)) {
    return(lines)
  }
  if (identical(rxode2::rxGetControl(env, "propZero", "focei"), "legacy") && !.laplaceGaussLlik(env)) {
    return(lines)
  }
  .v <- as.name(var)
  .floor <- if (var == "rx_rll_") sqrt(.foceiRFloor) else .foceiRFloor
  # The rule, in a form that is linear in the residual value:
  #   v_g = (1 - lt) * v + lt * c, with lt = 1 if v < floor (else 0) and
  #   c = 1 if v <= 0, otherwise the floor.
  # lt and c are comparisons whose argument is scaled by 1e30 (a hard switch: the scaling narrows
  # rxode2's tanh step to the threshold itself); rxode2 differentiates such a comparison as a
  # constant, so every derivative of v_g is (1 - lt) * dv and the guard adds no derivative text.
  # The values equal those of `if (v <= 0) 1 else if (v < floor) floor else v`.
  .lt <- as.name(paste0(var, "zg_lt_"))
  .c <- as.name(paste0(var, "zg_c_"))
  .guard <- list(
    bquote(.(.lt) ~ (.(.v) * 1e30 < .(.floor * 1e30))),
    bquote(.(.c) ~ .(.floor) + (1 - .(.floor)) * (.(.v) * 1e30 <= 0)),
    bquote(.(.v) ~ (1 - .(.lt)) * .(.v) + .(.lt) * .(.c))
  )
  .out <- vector("list", 0)
  for (.l in lines) {
    .out[[length(.out) + 1L]] <- .l
    if (is.call(.l) && identical(.l[[1]], quote(`~`)) && identical(.l[[2]], .v) && !is.numeric(.l[[3]])) {
      .out <- c(.out, .guard)
    }
  }
  .out
}

#' Did a Laplace fit rewrite this model's Gaussian endpoints to their log-density?
#'
#' Marked by `.foceiFamilyControl()`; not so for an endpoint with `dnorm()` in the
#' model, or one next to a non-Gaussian endpoint (`rxUiGet.predDfFocei()`).
#' @param ui model UI
#' @return logical
#' @noRd
.laplaceGaussLlik <- function(ui) {
  isTRUE(attr(get0(".predDfFocei", envir = ui, inherits = FALSE), "laplaceGauss"))
}

#' Closed-form log-density for an llik*() endpoint (#1496)
#'
#' Active in the llik builds (and under `.foceiWithLlik()`): `rx_pred_ ~ llikT(...)`
#' (also llikNorm, llikCauchy and the llikX* forms) becomes its closed form, which symengine
#' differentiates to any order (llikNormDmean et al. have no derivative rules).
#' @param lines one endpoint's quoted lines
#' @return the lines, rewritten
#' @noRd
.foceiLlikExplicit <- function(lines) {
  if (!isTRUE(nlmixr2global$rxLlikExplicit) || !is.list(lines)) {
    return(lines)
  }
  lapply(lines, function(.l) {
    if (!(is.call(.l) && identical(.l[[1]], quote(`~`)) && identical(.l[[2]], quote(rx_pred_)) && is.call(.l[[3]]))) {
      return(.l)
    }
    .fn <- sub("^llikX", "llik", as.character(.l[[3]][[1]]))
    .form <- .foceiLlikForms[[.fn]]
    if (is.null(.form)) {
      return(.l)
    }
    .a <- as.list(.l[[3]])[-1]
    if (.fn != as.character(.l[[3]][[1]])) {
      .a <- .a[-1] # llikX*(i, ...)
    }
    # parenthesize compound arguments: the model text is parsed again, and `x - (f + e)`
    # or `y / (s1 * s2)` must not lose its grouping
    .a <- lapply(.a, function(.x) {
      if (is.call(.x) && !identical(.x[[1]], quote(`(`))) {
        call("(", .x)
      } else {
        .x
      }
    })
    names(.a) <- c("x", "a", "b", "c")[seq_along(.a)]
    bquote(rx_pred_ ~ .(do.call(substitute, list(.form, .a))))
  })
}

#' Evaluate `expr` with dnorm/t/cauchy endpoints emitted as closed-form log-densities
#' @param expr expression (lazily evaluated)
#' @return value of `expr`
#' @noRd
.foceiWithLlik <- function(expr) {
  .o <- list(nlmixr2global$rxPredLlik, nlmixr2global$rxLlikExplicit, nlmixr2global$rxArNorm)
  nlmixr2global$rxPredLlik <- TRUE
  nlmixr2global$rxLlikExplicit <- TRUE
  nlmixr2global$rxArNorm <- FALSE
  on.exit({
    nlmixr2global$rxPredLlik <- .o[[1]]
    nlmixr2global$rxLlikExplicit <- .o[[2]]
    nlmixr2global$rxArNorm <- .o[[3]]
  })
  expr
}

#' Does the ll() analytic route need the closed-form log-density? (#1496)
#'
#' A dnorm (est = "laplace", mixed models), t or cauchy endpoint gets `rx_pred_ = f` in
#' the plain build (its density is evaluated in C), and the other ll() endpoints in
#' `.foceiLlikClosedDists` carry an llik*() call, so the outer model and innerHess2 are
#' built under `.foceiWithLlik()`.
#' @param ui model UI
#' @return logical
#' @noRd
.foceiOuterLlik <- function(ui) {
  isTRUE(tryCatch(
    any(as.character(ui$predDfFocei$distribution) %in% c("dnorm", "t", "cauchy", .foceiLlikClosedDists)) &&
      .foceiLLGradInScope(ui),
    error = function(e) FALSE
  ))
}

#' @export
rxGetDistributionFoceiLines.norm <- function(line) {
  env <- line[[1]]
  pred1 <- line[[2]]
  .errNum <- line[[3]]
  if (rxode2hasLlik()) {
    .foceiZeroGuard(
      rxode2::.handleSingleErrTypeNormOrTFoceiBase(
        env,
        pred1,
        .errNum,
        rxPredLlik = .getRxPredLlikOption(),
        arNorm = .getRxArNormOption()
      ),
      env
    )
  } else {
    rxode2::.handleSingleErrTypeNormOrTFoceiBase(env, pred1)
  }
}

#' @export
rxGetDistributionFoceiLines.t <- function(line) {
  if (rxode2hasLlik()) {
    env <- line[[1]]
    pred1 <- line[[2]]
    .errNum <- line[[3]]
    .foceiLlikExplicit(.fixCensRNuLine(.foceiZeroGuard(
      rxode2::.handleSingleErrTypeNormOrTFoceiBase(env, pred1, .errNum, rxPredLlik = .getRxPredLlikOption()),
      env
    )))
  } else {
    stop("t is not supported", call. = FALSE)
  }
}

#' @export
rxGetDistributionFoceiLines.cauchy <- function(line) {
  if (rxode2hasLlik()) {
    env <- line[[1]]
    pred1 <- line[[2]]
    .errNum <- line[[3]]
    .foceiLlikExplicit(.fixCensRNuLine(.foceiZeroGuard(
      rxode2::.handleSingleErrTypeNormOrTFoceiBase(env, pred1, .errNum, rxPredLlik = .getRxPredLlikOption()),
      env
    )))
  } else {
    stop("t is not supported", call. = FALSE)
  }
}

#' @export
rxGetDistributionFoceiLines.default <- function(line) {
  if (rxode2hasLlik()) {
    env <- line[[1]]
    pred1 <- line[[2]]
    .errNum <- line[[3]]
    .foceiLlikExplicit(.fixCensRNuLine(.foceiZeroGuard(
      rxode2::.handleSingleErrTypeNormOrTFoceiBase(env, pred1, .errNum, rxPredLlik = .getRxPredLlikOption()),
      env
    )))
  } else {
    stop("unknown distribution", call. = FALSE)
  }
}

#' @export
rxGetDistributionFoceiLines.rxUi <- function(line) {
  .predDf <- rxUiGet.predDfFocei(list(line, TRUE))
  lapply(seq_along(.predDf$cond), function(c) {
    .mod <- .createFoceiLineObject(line, c)
    rxGetDistributionFoceiLines(.mod)
  })
}

#' @export
rxUiGet.foceiModel0 <- function(x, ...) {
  .f <- x[[1]]
  rxode2::rxCombineErrorLines(
    .f,
    errLines = rxGetDistributionFoceiLines(.f),
    # closed-form log-density: pruning the endpoint if/else leaves another endpoint's
    # rx_rll_ at 0 on this row, and 0 * log(0) is NaN; start it at 1 instead
    prefixLines = c(.uiGetThetaEta(.f), if (isTRUE(nlmixr2global$rxLlikExplicit)) list(quote(rx_rll_ ~ 1))),
    paramsLine = NA, # .uiGetThetaEtaParams(.f),
    modelVars = TRUE,
    cmtLines = FALSE,
    dvidLine = FALSE
  )
}
# attr(rxUiGet.foceiModel0, "desc") <- "FOCEi model base"
attr(rxUiGet.foceiModel0, "rstudio") <- quote(rxModelVars({}))

#' @export
rxUiGet.foceiModel0ll <- function(x, ...) {
  nlmixr2global$rxPredLlik <- TRUE
  on.exit(nlmixr2global$rxPredLlik <- FALSE)
  .f <- x[[1]]
  rxode2::rxCombineErrorLines(
    .f,
    errLines = rxGetDistributionFoceiLines(.f),
    prefixLines = .uiGetThetaEta(.f),
    paramsLine = NA, # .uiGetThetaEtaParams(.f),
    modelVars = TRUE,
    cmtLines = FALSE,
    dvidLine = FALSE
  )
}

attr(rxUiGet.foceiModel0ll, "rstudio") <- quote(rxModelVars({}))


.foceiPrune <- function(x, fullModel = TRUE) {
  .x <- x[[1]]
  .x <- .x$foceiModel0[[-1]]
  .env <- new.env(parent = emptyenv())
  .env$.if <- NULL
  .env$.def1 <- NULL
  if (.getRxPredLlikOption()) {
    if (fullModel) {
      .malert(("pruning branches ({.code if}/{.code else}) of llik full model..."))
    } else {
      .malert("pruning branches ({.code if}/{.code else}) of llik model...")
    }
  } else {
    if (fullModel) {
      .malert(("pruning branches ({.code if}/{.code else}) of full model..."))
    } else {
      .malert("pruning branches ({.code if}/{.code else}) of model...")
    }
  }
  .ret <- rxode2::.rxPrune(.x, envir = .env, strAssign = rxode2::rxModelVars(x[[1]])$strAssign)
  .mv <- rxode2::rxModelVars(.ret)
  ## Need to convert to a function
  if (rxode2::.rxIsLinCmt() == 1L) {
    .vars <- c(.mv$params, .mv$lhs, .mv$slhs)
    .mv <- rxode2::.rxLinCmtGen(length(.mv$state), .vars)
  }
  .msuccess("done")
  rxode2::rxNorm(.mv)
}

#' Pull the `mtime()` declarations out of normalized rxode2 model text
#'
#' `rxode2::rxS()` records only the mtime VARIABLE and discards the assignment,
#' so every model generated from a symengine environment silently loses its
#' modeled times.  They are recovered from the text that was loaded.
#'
#' @param newmod normalized rxode2 model text
#' @return named character vector, names the mtime variables and values their
#'   right hand side model text; `character(0)` when the model has no mtime
#' @author Matthew L. Fidler
#' @noRd
.rxMtimeRe <-
  "^\\s*mtime\\s*\\(\\s*([A-Za-z._][A-Za-z0-9._]*)\\s*\\)\\s*(=|<-|~)\\s*(.*?);?\\s*$"

.rxMtimeRhs <- function(newmod) {
  .lines <- unlist(strsplit(paste(newmod, collapse = "\n"), "\n", fixed = TRUE))
  .w <- grep(.rxMtimeRe, .lines)
  if (length(.w) == 0L) {
    return(character(0))
  }
  stats::setNames(sub(.rxMtimeRe, "\\3", .lines[.w]), sub(.rxMtimeRe, "\\1", .lines[.w]))
}

#' Plain-name assignment target of each normalized model line
#'
#' @param lines character vector of normalized rxode2 model lines
#' @return character vector the same length, the assigned name or `NA` for a
#'   line that does not assign to a plain name (`d/dt(x)=`, `mtime(x)=`, ...)
#' @author Matthew L. Fidler
#' @noRd
.rxLineLhs <- function(lines) {
  .t <- trimws(sub("[ \t]*(<-|~|=(?!=)).*$", "", lines, perl = TRUE))
  ifelse(grepl("^[A-Za-z._][A-Za-z0-9._]*$", .t), .t, NA_character_)
}

#' Names an `mtime()` right hand side depends on, through the model text
#'
#' Walks the assignments that PRECEDE the declaration, so the answer is the set
#' of names whose value at that point the expansion relies on.
#'
#' @param lines normalized model lines
#' @param lhs `.rxLineLhs(lines)`
#' @param idx line index of the mtime declaration
#' @param rhs its right hand side model text
#' @return character vector of names
#' @author Matthew L. Fidler
#' @noRd
.rxMtimeDeps <- function(lines, lhs, idx, rhs) {
  .vars <- function(.txt) {
    .p <- try(str2lang(.txt), silent = TRUE)
    if (inherits(.p, "try-error")) character(0) else all.vars(.p)
  }
  .seen <- character(0)
  .todo <- .vars(rhs)
  while (length(.todo) > 0L) {
    .v <- .todo[1L]
    .todo <- .todo[-1L]
    if (.v %in% .seen) {
      next
    }
    .seen <- c(.seen, .v)
    .w <- which(!is.na(lhs) & lhs == .v & seq_along(lhs) < idx)
    if (length(.w) > 0L) {
      .todo <- c(.todo, .vars(sub(";[ \t]*$", "", sub("^[^=~]*(=|~)", "", lines[max(.w)]))))
    }
  }
  .seen
}

#' Rewrite `mtime()` declarations as plain assignments for the symengine load
#'
#' `rxode2::rxS()` keeps only the mtime VARIABLE, never its right hand side, so
#' the modeled time is a free symbol and every derivative taken through it is
#' zero.  A boundary that moves with an estimated parameter
#' (`mtime(tsw5) <- exp(tsw)`, used as `ifelse(t < tsw5, ...)`) then contributes
#' nothing to the sensitivities, while the same branch written out in place
#' (`ifelse(t < exp(tsw), ...)`) is differentiated normally.  Loading the
#' declaration as a suppressed assignment lets the chain rule reach the
#' parameter; `.rxMtimeAssign()` re-emits the declaration itself, so the solver
#' still stops at the modeled time.
#'
#' `~` not `=`: the variable is an intermediate of the loaded model, and an `=`
#' would add an output column to every model generated from it.
#'
#' @param newmod normalized rxode2 model text
#' @return the same text with each `mtime(v) = rhs` replaced by `v ~ rhs`
#' @author Matthew L. Fidler
#' @noRd
.rxMtimeToAssign <- function(newmod) {
  .lines <- unlist(strsplit(paste(newmod, collapse = "\n"), "\n", fixed = TRUE))
  .w <- grep(.rxMtimeRe, .lines)
  if (length(.w) == 0L) {
    return(newmod)
  }
  .lines[.w] <- paste0(sub(.rxMtimeRe, "\\1", .lines[.w]), "~", sub(.rxMtimeRe, "\\3", .lines[.w]), ";")
  paste(.lines, collapse = "\n")
}

#' Move each `mtime()` declaration above the first line that reads its variable
#'
#' `rxode2::rxS()` binds an mtime variable only from its declaration on, so a
#' switch `t >= t1` read before `mtime(t1)` is declared becomes a separate
#' switch at a fixed `t1` instead of the moving modeled time (#2290).  The
#' declaration goes right after the last top-level line that assigns a name
#' its right hand side reads; it stays put when that is not above the use.
#'
#' @param newmod normalized rxode2 model text
#' @return the same text with the declarations moved
#' @author Matthew L. Fidler
#' @noRd
.rxMtimeHoist <- function(newmod) {
  .lines <- unlist(strsplit(paste(newmod, collapse = "\n"), "\n", fixed = TRUE))
  .vars <- sub(.rxMtimeRe, "\\1", grep(.rxMtimeRe, .lines, value = TRUE))
  .moved <- FALSE
  for (.v in .vars) {
    .i <- grep(paste0("^\\s*mtime\\s*\\(\\s*", gsub(".", "\\.", .v, fixed = TRUE), "\\s*\\)"), .lines)[1L]
    .use <- grep(paste0("(^|[^A-Za-z0-9_.])", gsub(".", "\\.", .v, fixed = TRUE), "($|[^A-Za-z0-9_.])"), .lines)
    .use <- .use[.use < .i]
    if (length(.use) == 0L) {
      next
    }
    .lhs <- .rxLineLhs(.lines)
    .mt <- grepl(.rxMtimeRe, .lines)
    .lhs[.mt] <- sub(.rxMtimeRe, "\\1", .lines[.mt])
    .rhs <- sub(.rxMtimeRe, "\\3", .lines[.i])
    if (inherits(try(str2lang(.rhs), silent = TRUE), "try-error")) {
      next
    }
    # every name the value relies on, through the assignments before it, so none is reassigned below
    .dep <- .rxMtimeDeps(.lines, .lhs, .i, .rhs)
    .def <- which(!is.na(.lhs) & .lhs %in% .dep & seq_along(.lhs) < .i)
    # nesting depth before each line: never land inside an if/else block
    .open <- cumsum(
      lengths(regmatches(.lines, gregexpr("\\{", .lines))) -
        lengths(regmatches(.lines, gregexpr("\\}", .lines)))
    )
    .depth <- c(0L, .open[-length(.open)])
    .to <- if (length(.def) == 0L) 1L else max(.def) + 1L
    while (.to < .i && .depth[.to] != 0L) {
      .to <- .to + 1L
    }
    if (.to > min(.use)) {
      next
    }
    .lines <- c(.lines[seq_len(.to - 1L)], .lines[.i], .lines[-c(seq_len(.to - 1L), .i)])
    .moved <- TRUE
  }
  if (!.moved) {
    return(newmod)
  }
  paste(.lines, collapse = "\n")
}

#' Store the model's `mtime()` declarations on its symengine environment
#'
#' The right hand side is expanded THROUGH the symengine environment so it
#' comes back in the same parameter namespace as the rest of the generated
#' model (`THETA[#]`/`ETA[#]` for the focei family, natural names for saem).
#'
#' @param newmod normalized rxode2 model text that was loaded
#' @param env symengine environment from `rxode2::rxS()`
#' @return Nothing, called for the `..mtime` side effect
#' @author Matthew L. Fidler
#' @noRd
.rxMtimeAssign <- function(newmod, env) {
  .rhs <- .rxMtimeRhs(newmod)
  if (length(.rhs) == 0L) {
    assign("..mtime", character(0), envir = env)
    return(invisible(NULL))
  }
  # Expand in a CHILD of the symengine environment, never in it: one mtime may
  # reference an earlier one, and that reference has to stay a reference to the
  # DECLARATION being re-emitted above it, so bind every mtime variable to
  # itself here -- shadowing the value .rxMtimeToAssign() gave it -- rather than
  # re-expanding it inline or adding names to the environment every other
  # generated model reads.
  # rxS() keeps only each variable's FINAL value, so expanding against it is the
  # value at the END of the model.  That is the value at the declaration only
  # while nothing the right hand side depends on is assigned again afterwards --
  # rxode2 itself evaluates the declaration in place, so refuse rather than
  # silently emit the later value.
  .lines <- unlist(strsplit(paste(newmod, collapse = "\n"), "\n", fixed = TRUE))
  .lhs <- .rxLineLhs(.lines)
  .mtIdx <- grep(.rxMtimeRe, .lines)
  # An mtime VARIABLE that the model also assigns as an ordinary variable has
  # two values, and only the declaration's reaches the top of the generated
  # model -- a later `mtime()` reading it would silently get the declared value
  # where rxode2 gives it the reassigned one.  Refuse, same as above.
  .reAssigned <- names(.rhs)[names(.rhs) %in% .lhs[!is.na(.lhs)]]
  if (length(.reAssigned) > 0L) {
    stop("mtime(", .reAssigned[1L], ") is also assigned as an ordinary ", "variable; rename one", call. = FALSE)
  }
  for (.i in seq_along(.rhs)) {
    .dep <- .rxMtimeDeps(.lines, .lhs, .mtIdx[.i], .rhs[[.i]])
    .bad <- unique(.lhs[!is.na(.lhs) & .lhs %in% .dep & seq_along(.lhs) >= .mtIdx[.i]])
    if (length(.bad) > 0L) {
      stop(
        "mtime(",
        names(.rhs)[.i],
        ") uses '",
        .bad[1L],
        "', which the model assigns again after it; rename or move it",
        call. = FALSE
      )
    }
  }
  .e <- new.env(parent = env)
  for (.v in names(.rhs)) {
    assign(.foceiSEname(.v), .foceiSEsym(.v), envir = .e)
  }
  .expand <- function(.i) {
    .se <- rxode2::.rxToSE(str2lang(.rhs[[.i]]))
    .val <- eval(parse(text = paste0("with(.e, ", .se, ")")))
    .txt <- paste(.val)
    rxode2::rxFromSE(.txt)
  }
  .lines <- vapply(
    seq_along(.rhs),
    function(.i) {
      # Refuse an expression symengine cannot take rather than emitting the text
      # it was parsed from: the declaration is re-emitted at the TOP of the
      # generated model, so unexpanded text naming a model lhs would read that
      # variable before the model assigns it.
      .one <- tryCatch(.expand(.i), error = function(e) {
        stop("mtime(", names(.rhs)[.i], ") right hand side cannot be expanded: ", conditionMessage(e), call. = FALSE)
      })
      # `~` not `=`: the modeled time is not read back, and an extra output
      # column would shift the positional lhs layout inner.cpp reads
      paste0("mtime(", names(.rhs)[.i], ")~", .one)
    },
    character(1),
    USE.NAMES = FALSE
  )
  assign("..mtime", .lines, envir = env)
  invisible(NULL)
}

#' `mtime()` declaration line(s) for a generated model
#'
#' @param .s symengine environment loaded by `.loadSymengine()`
#' @return single string of the model's mtime lines, `""` when there are none
#' @author Matthew L. Fidler
#' @noRd
.mtimeLinesStr <- function(.s) {
  .m <- .s$..mtime
  if (is.null(.m) || length(.m) == 0L) {
    return("")
  }
  paste(.m, collapse = "\n")
}

#' Splice a model's `mtime()` lines into already-assembled model text
#'
#' `rxode2::rxOptExpr()` does not know the `mtime()` lhs form and stops with
#' "stopped optimizing duplicate expressions", so a model whose text is
#' optimized in place has to get its mtime lines afterwards.  They are put
#' after the leading declaration block (`param()`/`cmt()`/interpolation), since
#' a trailing endpoint `cmt()` must stay last.
#'
#' @param txt assembled (and optimized) rxode2 model text
#' @param .s symengine environment loaded by `.loadSymengine()`
#' @return `txt` with the mtime lines spliced in, unchanged when there are none
#' @author Matthew L. Fidler
#' @noRd
.addMtimeLines <- function(txt, .s) {
  .m <- .s$..mtime
  if (is.null(.m) || length(.m) == 0L) {
    return(txt)
  }
  .lines <- unlist(strsplit(paste(txt, collapse = "\n"), "\n", fixed = TRUE))
  .isDecl <- function(.l) {
    !nzchar(trimws(.l)) ||
      grepl("^[ \t]*(params?|cmt|linear|locf|nocb|midpoint)[ \t]*\\(", .l)
  }
  .i <- 0L
  while (.i < length(.lines) && .isDecl(.lines[.i + 1L])) {
    .i <- .i + 1L
  }
  if (.i == 0L) {
    return(paste(c(.m, .lines), collapse = "\n"))
  }
  paste(c(.lines[seq_len(.i)], .m, .lines[-seq_len(.i)]), collapse = "\n")
}

#' Model text without its interpolation declarations
#'
#' A generated model's prologue (`nlmixr2global$toRxParam`) carries the ui's
#' interpolation lines (`ui$interpLinesStr`).  Model text compiled after it
#' that keeps its own, such as a mixture's pruned model, would declare them
#' twice, which rxode2 refuses ("cannot have more than one interpolation
#' method").
#'
#' @param txt model text, one statement per line
#' @return `txt` without its `linear()`, `locf()`, `nocb()` and `midpoint()`
#'   lines
#' @noRd
.dropInterpLines <- function(txt) {
  .lines <- unlist(strsplit(paste(txt, collapse = "\n"), "\n", fixed = TRUE))
  paste(.lines[!grepl("^[ \t]*(linear|locf|nocb|midpoint)[ \t]*\\(", .lines)], collapse = "\n")
}

#' Append the model prologue lines that are not always present
#'
#' @param cmt compartment/parameter prologue built so far
#' @param ... additional line blocks; empty ones are skipped
#' @return `cmt` with every non-empty block appended on its own line
#' @author Matthew L. Fidler
#' @noRd
.addPreModelLines <- function(cmt, ...) {
  for (.l in list(...)) {
    if (!is.null(.l) && length(.l) > 0L && any(.l != "")) {
      cmt <- paste0(cmt, "\n", paste(.l, collapse = "\n"))
    }
  }
  cmt
}

#' Load a model into a symengine environment
#'
#' @param newmod model text (normalized rxode2 model, e.g. from a prune)
#' @param promoteLinSens when `TRUE`, promote `linCmt()` to the
#'   sensitivity-based solved system
#' @param fullModel when `TRUE`, change the printed message to indicate the
#'   full model is being loaded
#' @param timeSwitch when `TRUE` (a sensitivity load), a comparison of time
#'   with an expression of the parameters is declared a moving `mtime()` in
#'   the generated models (needs an rxode2 whose `rxS()` takes `timeSwitch`)
#' @param linCmtLag when `TRUE`, the lag of the `linCmt()` doses is an argument
#'   of `linCmtB()`, so its derivatives exist (needs an rxode2 whose `rxS()`
#'   takes `linCmtLag`).  Not for the inner eta gradient, which adds the lag
#'   itself and would count it twice.
#' @return symengine environment from `rxode2::rxS()` with `rx_r_` coerced to
#'   a symengine object when needed
#' @author Matthew L. Fidler
#' @export
#' @keywords internal
.loadSymengine <- function(
  newmod,
  promoteLinSens = TRUE,
  fullModel = FALSE,
  timeSwitch = promoteLinSens,
  linCmtLag = FALSE
) {
  if (.getRxPredLlikOption()) {
    if (fullModel) {
      .malert("loading full llik model into {.pkg symengine} environment...")
    } else {
      .malert("loading llik model into {.pkg symengine} environment...")
    }
  } else {
    if (fullModel) {
      .malert("loading full model into {.pkg symengine} environment...")
    } else {
      .malert("loading into {.pkg symengine} environment...")
    }
  }
  # An rxode2 whose rxS() loads mtime() itself and takes timeSwitch binds the
  # variable to its value and keeps `t >= tsw` a switch at the modeled time,
  # whose moving-time jump its event sensitivities add; otherwise mtime() is
  # loaded as an ordinary assignment (see .rxMtimeToAssign).  Either way the
  # declaration itself is restored by .rxMtimeAssign() below.
  .loadsMtime <- .rxSLoadsMtime() && .rxSHasTimeSwitch()
  newmod <- .rxMtimeHoist(newmod)
  .mod <- if (.loadsMtime) newmod else .rxMtimeToAssign(newmod)
  # A sensitivity load (timeSwitch) has rxS() write any other comparison of
  # time with an expression of the parameters (`t >= tsw + 1`,
  # `t >= exp(ltsw)`) as one with an internal variable that the generated
  # models declare mtime() (.rxTimeSwitchAssign()), so it is a switch of its
  # own with the exact moving-time jump.
  .tsw <- .loadsMtime && isTRUE(timeSwitch)
  .args <- list(.mod, TRUE, promoteLinSens = promoteLinSens)
  if (.rxSHasPkTime()) {
    .args$pkTime <- TRUE
  }
  if (.tsw) {
    .args$timeSwitch <- TRUE
  }
  if (isTRUE(linCmtLag)) {
    .args$linCmtLag <- TRUE
  }
  .ret <- do.call(rxode2::rxS, .args)
  if (inherits(.ret$rx_r_, "numeric")) {
    assign("rx_r_", symengine::S(as.character(.ret$rx_r_)), envir = .ret)
  }
  # rxS() drops mtime() entirely (issue #919); keep it so the generated models
  # still stop the solver at the modeled times and still define the variable.
  .rxMtimeAssign(newmod, .ret)
  if (.tsw) {
    .rxTimeSwitchAssign(.ret)
  }
  .rxPkTimeToPrologue(.ret)
  .ret
}

#' Declare the time switches of a sensitivity load
#'
#' `rxS(timeSwitch = TRUE)` writes `t >= g` (g an expression of the parameters)
#' as `t >= rx_tsw_<k>_`.  A switch that moves with a THETA or ETA is declared
#' `mtime()` in every model generated from this environment, so the exact
#' moving-time jump applies; one that does not is a plain assignment.  A
#' switch rxode2 has no exact jump for (time in another shape than `t >= g`,
#' a state-dependent switch time) is left as it is; rxode2 warns once.
#'
#' @param env symengine environment from `rxode2::rxS()`
#' @return `NULL` invisibly; adds the lines to `env$..mtime`
#' @noRd
.rxTimeSwitchAssign <- function(env) {
  .p <- grep("^(THETA|ETA)_[0-9]+_$", ls(env, all.names = TRUE), value = TRUE)
  # looked up: an older rxode2 does not export them
  getExportedValue("rxode2", ".rxTimeSwitchCheck")(env, .p)
  .l <- getExportedValue("rxode2", ".rxTimeSwitchLines")(env, .p)
  if (length(.l) > 0L) {
    assign("..mtime", c(env$..mtime, .l), envir = env)
  }
  invisible(NULL)
}

#' Does the installed rxode2's `rxS()` take `timeSwitch=`?
#'
#' @return `TRUE` when it does
#' @noRd
.rxSHasTimeSwitch <- function() {
  "timeSwitch" %in% names(formals(rxode2::rxS))
}

#' Does the installed rxode2's `rxS()` load `mtime()` declarations?
#'
#' @return `TRUE` when rxode2 has the moving-mtime() event sensitivities
#' @noRd
.rxSLoadsMtime <- function() {
  exists(".rxEventSensMtime", envir = asNamespace("rxode2"), inherits = FALSE)
}

#' Does the installed rxode2's `rxS()` support `pkTime=`?
#'
#' @return `TRUE` when `rxode2::rxS()` takes `pkTime` (rxode2#1429)
#' @noRd
.rxSHasPkTime <- function() {
  "pkTime" %in% names(formals(rxode2::rxS))
}

#' Move `rx_time_pk~t` from `..lhs0` to the generated-model prologue
#'
#' With `pkTime=TRUE`, `rxS()` loads `time` in PK-type statements as
#' `rx_time_pk` so `rxSolve(nonmem=TRUE)` reads the record time there
#' (#1167).  Every generated model must define it, but most do not emit
#' `..lhs0`; the `mtime()` lines are already re-emitted ahead of every
#' generated model, so the definition rides with them.
#'
#' @param env symengine environment from `rxode2::rxS()`
#' @return Nothing, called for the `..lhs0`/`..mtime` side effect
#' @noRd
.rxPkTimeToPrologue <- function(env) {
  .lhs0 <- env$..lhs0
  .w <- names(.lhs0) == "rx_time_pk"
  if (!any(.w)) {
    return(invisible(NULL))
  }
  assign("..lhs0", .lhs0[!.w], envir = env)
  assign("..mtime", c(unname(.lhs0[.w]), env$..mtime), envir = env)
  invisible(NULL)
}

#' @export
rxUiGet.loadPruneSens <- function(x, ...) {
  .foceiLoadPruneSens(x)
}

#' The loaded sensitivity model of a fit
#' @param x list of (ui, exact)
#' @param linCmtLag carry an estimated `linCmt()` lag that has a derivative
#'   as a `linCmtB()` argument (see `.loadSymengine()`)
#' @return a new symengine environment
#' @noRd
.foceiLoadPruneSens <- function(x, linCmtLag = FALSE) {
  .s <- .foceiPruneLoadCached(x, linCmtLag && .foceiLinCmtLagServed(x[[1]]))
  # one pruning decision per fit: every inner/outer build starts from this env
  .s$..nmSensPrune <- .foceiSensPrune(x[[1]])
  .s
}

#' The pruned symengine environment of a fit, derived once per (ui, build flags)
#'
#' Every model of a fit (inner, outer, adjoint, sweep, Hessian...) starts from the same pruned and loaded model.
#' It is memoised for the session (not on the ui, which is saved with the fit) and every caller gets its own
#' shallow copy: the callers assign into the environment, and the symengine values in it are immutable.
#' @param x list of (ui, exact)
#' @param linCmtLag see `.loadSymengine()`
#' @return a new symengine environment
#' @noRd
.foceiPruneLoadCached <- function(x, linCmtLag = FALSE) {
  .ui <- x[[1]]
  .id <- .nmUiId(.ui)
  .key <- if (!is.null(.id)) {
    tryCatch(
      digest::digest(list(
        .id,
        linCmtLag,
        .ui$lstExpr,
        .ui$iniDf,
        # the residual zero guard of foceiModel0 (.foceiZeroGuard)
        rxode2::rxGetControl(.ui, "propZero", "focei"),
        # norm or dnorm() error lines in foceiModel0 (Laplace and nlm reassign it)
        .ui$predDfFocei$distribution,
        .laplaceGaussLlik(.ui),
        nlmixr2global$rxPredLlik,
        nlmixr2global$rxLlikExplicit,
        nlmixr2global$rxArNorm,
        nlmixr2global$rxCensNuFix,
        nlmixr2global$rxSafeLogDomain,
        nlmixr2global$toRxParam
      )),
      error = function(e) NULL
    )
  }
  .hit <- .nmSessionMemo("pruneCache", .key, 4L, function() {
    .loadSymengine(.foceiPrune(x), promoteLinSens = TRUE, linCmtLag = linCmtLag)
  })
  .ret <- list2env(as.list.environment(.hit, all.names = TRUE), parent = parent.env(.hit))
  attributes(.ret) <- attributes(.hit)
  .ret
}

#' Why this fit's builds cannot prune structurally zero sensitivity states
#' @param ui rxode2 ui
#' @return the reason, or `NULL` when the model can be pruned
#' @noRd
.foceiSensPruneWhy <- function(ui) {
  if (!("prune" %in% names(formals(rxode2::.rxSens)))) {
    return("this rxode2 cannot prune sensitivities")
  }
  .mv <- tryCatch(rxode2::rxModelVars(ui), error = function(e) NULL)
  # gated: matExp/indLin (native sens), linCmt, lag-var models and an nlmixr2nn
  # interceptor (its hook reads states by position)
  if (is.null(.mv)) {
    "the model variables could not be read"
  } else if (is.list(.mv$indLin) && length(.mv$indLin) == 4L) {
    "a matExp()/indLin model is not covered"
  } else if (.foceiUsesLinCmt(ui)) {
    "a linCmt() model is not covered"
  } else if (.foceiUsesLagVar(ui)) {
    "a model with a lag variable is not covered"
  } else if (length(ls(.nlmixr2EstInterceptors)) > 0L) {
    "an nlmixr2nn interceptor reads the states by position"
  }
}

#' Prune structurally zero sensitivity states in this fit's builds?
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiSensPrune <- function(ui) {
  isTRUE(rxode2::rxGetControl(ui, "dropZeroSens", FALSE)) && is.null(.foceiSensPruneWhy(ui))
}

#' Drop `dropZeroSens` for data the pruned builds cannot take, and keep the reason of a model or data decline
#'
#' Said once when `dropZeroSens` was asked for; a defaulted one only records the reason, and only for `fast = TRUE`.
#' @param ui rxode2 ui
#' @param data fit data
#' @return invisibly NULL
#' @noRd
.foceiSensPruneDeclines <- function(ui, data) {
  .why <- .foceiSensPruneWhy(ui)
  if (is.null(.why) && !.foceiSensPruneData(.foceiDoseData(ui, data))) {
    .why <- "replace/multiply records, compartment turn-offs or negative CMT need the full grid"
    rxode2::rxAssignControlValue(ui, "dropZeroSens", FALSE)
  }
  if (!is.null(.why)) {
    .say <- !isTRUE(rxode2::rxGetControl(ui, "dropZeroSensDefault", FALSE))
    # the default is kept as a decline only for a fast fit: a plain fit asked for no speed route
    if (.say || isTRUE(rxode2::rxGetControl(ui, "fast", FALSE))) {
      .foceiDecline(ui, "dropZeroSens", .why, paste0("dropZeroSens: ", .why, "; fitting unpruned"), say = .say)
    }
  }
  invisible(NULL)
}

#' Evaluate `expr`, a model build ahead of `.foceiFamilyReturn()`, as that will build it for the data
#'
#' A method that reads a model before the fit (its compartment numbers) must read the unpruned one when
#' `.foceiSensPruneDeclines()` is going to drop `dropZeroSens`; the control is put back for that step to see.
#' @param ui rxode2 ui
#' @param data fit data
#' @param expr expression to evaluate
#' @return the value of `expr`
#' @noRd
.foceiAsDataBuilds <- function(ui, data, expr) {
  if (isTRUE(rxode2::rxGetControl(ui, "dropZeroSens", FALSE)) && !.foceiSensPruneData(data)) {
    rxode2::rxAssignControlValue(ui, "dropZeroSens", FALSE)
    on.exit(rxode2::rxAssignControlValue(ui, "dropZeroSens", TRUE))
  }
  force(expr)
}

#' Can this data be fit pruned?  Replace/multiply events and compartment
#' turn-offs need rxode2's event jumps, whose runtime assumes the full grid.
#' @param data fit data
#' @return logical
#' @noRd
.foceiSensPruneData <- function(data) {
  .d <- .rxFoceiCarryPlainEvid(data)
  if (is.null(.d)) {
    return(TRUE)
  }
  # (the one reader: replace is EVID 5, multiply 6, a turn-off or anything else 7)
  all(.d$EVID %in% c(0:4, NA)) && !any(startsWith(trimws(as.character(.d[["CMT"]])), "-"), na.rm = TRUE)
}

#' `rxode2::.rxSens()` with this fit's pruning decision passed explicitly
#' @param s symengine env from `rxUiGet.loadPruneSens()`
#' @param ... passed to `rxode2::.rxSens()`
#' @param prune pruning (default: the env's decision)
#' @param symmetric store each unordered second-order pair once (only when this rxode2 can)
#' @param share write the sensitivity text shared (only when this rxode2 can)
#' @noRd
.nmRxSens <- function(s, ..., prune = isTRUE(s$..nmSensPrune), symmetric = FALSE, share = FALSE) {
  .f <- names(formals(rxode2::.rxSens))
  .a <- list(s, ...)
  if ("prune" %in% .f) {
    .a$prune <- prune
  }
  if (isTRUE(symmetric) && "symmetric" %in% .f) {
    .a$symmetric <- TRUE
  }
  if (isTRUE(share) && "share" %in% .f) {
    .a$share <- TRUE
  }
  do.call(rxode2::.rxSens, .a)
}

#' Symbol of a sensitivity state, `S(0)` when pruned
#' @param s symengine env
#' @param name sensitivity state name
#' @noRd
.nmSensSym <- function(s, name) {
  if (name %in% s$..sensZero) symengine::S(0) else symengine::Symbol(name)
}
# attr(rxUiGet.loadPruneSens, "desc") <- "load sensitivity with linCmt() promoted"
attr(rxUiGet.loadPruneSens, "rstudio") <- emptyenv()

#' @export
rxUiGet.loadPrune <- function(x, ...) {
  .loadSymengine(.foceiPrune(x), promoteLinSens = FALSE)
}
# attr(rxUiGet.loadPrune, "desc") <- "load sensitivity without linCmt() promoted"
attr(rxUiGet.loadPrune, "rstudio") <- emptyenv()

#' Map every model theta/eta to its canonical `THETA_#_`/`ETA_#_` sensitivity token
#'
#' `rxode2::rxSensMatExp()` differentiates a model written with the ORIGINAL
#' (natural) parameter names (`tka`, `eta.ka`, ...) -- calling it on a model
#' already substituted to `THETA[#]`/`ETA[#]` form corrupts its internal
#' text round-trip (`rxIndLin_()` renders those as bracket-indexed display
#' text, which is not something `eval(parse(text=...))` can resolve inside a
#' symengine environment; with an `indLin()` forcing term present it segfaults
#' rather than erroring).  This builds the natural-name <-> canonical-token
#' map (keyed by canonical token) so callers can invoke `rxSensMatExp()` on
#' the untouched natural-name model text and rename the result afterward.
#'
#' @param rxui rxode2 UI object
#' @return named character vector: names are `THETA_#_`/`ETA_#_` tokens,
#'   values are the corresponding natural model parameter names
#' @author Matthew L. Fidler
#' @noRd
.rxNaturalThetaEtaMap <- function(rxui) {
  .iniDf <- rxui$iniDf
  .thetaW <- which(!is.na(.iniDf$ntheta))
  .etaW <- which(!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2)
  # paste0() recycles a zero-length index to "" (R >= 4.0), which would
  # fabricate a malformed "THETA__"/"ETA__" entry (length-mismatched
  # against .nat, so setNames() below errors) for an eta-only (no-theta) or
  # theta-only (no-eta) model -- same trap documented at rxUiGet.foceiEtaS's
  # combSens .extra build.  Guard BOTH branches, not just one.
  .canon <- character(0)
  .nat <- character(0)
  if (length(.thetaW) > 0L) {
    .canon <- c(.canon, paste0("THETA_", .iniDf$ntheta[.thetaW], "_"))
    .nat <- c(.nat, .iniDf$name[.thetaW])
  }
  if (length(.etaW) > 0L) {
    .canon <- c(.canon, paste0("ETA_", .iniDf$neta1[.etaW], "_"))
    .nat <- c(.nat, .iniDf$name[.etaW])
  }
  stats::setNames(.nat, .canon)
}

#' Rename whole-token occurrences of `natural` names to `canonical` names in model text
#'
#' Longest names are substituted first so one natural name that is a prefix
#' of another (`eta.k`/`eta.ka`) cannot corrupt the longer one.  Two passes
#' per name, since rxode2's `rx__sens_<state>_BY_<name>__` (and chained
#' `_BY_<name>_BY_<name2>__` for higher order) compartment-naming convention
#' needs the name to match wrapped in underscores, but a PLAIN arithmetic/
#' declaration use must not: `_` is a legal identifier character in
#' rxode2/R, so treating it as a token boundary corrupts an unrelated
#' identifier that merely shares a natural name as an underscore-delimited
#' prefix/suffix (`CL` boundary-matching inside `CL_int` or `eta_CL`).
#'
#'   1. `_BY_<name>__`/`_BY_<name>_BY_` -- rxSensMatExp()'s own naming
#'      convention specifically, matched only in that exact context.
#'   2. Everywhere else: a real word boundary (`_` included as an
#'      identifier character, so excluded from what may border the match).
#'
#' @param text character vector of model text lines
#' @param natural character vector of natural names to replace
#' @param canonical character vector of replacement tokens, same length/order as `natural`
#' @return `text` with every whole-token `natural[i]` replaced by `canonical[i]`
#' @author Matthew L. Fidler
#' @noRd
.rxRenameTokens <- function(text, natural, canonical) {
  .ord <- order(nchar(natural), decreasing = TRUE)
  for (.i in .ord) {
    .esc <- gsub(".", "\\.", natural[.i], fixed = TRUE)
    text <- gsub(paste0("(?<=_BY_)", .esc, "(?=__|_BY_)"), canonical[.i], text, perl = TRUE)
    .pat <- paste0("(?<![A-Za-z0-9_.])", .esc, "(?![A-Za-z0-9_.])")
    text <- gsub(.pat, canonical[.i], text, perl = TRUE)
  }
  text
}

#' Build matExp()-native sensitivities (#860) via `rxode2::rxSensMatExp()`
#'
#' Populates `s$..ddt` with the matrix-exponential sensitivity block (states +
#' `rx__sens_<state>_BY_<param>__` compartments + `k_*`/`indLin()`/`df()/dy()`
#' lines) instead of the ordinary variational-ODE `d/dt()` form, so a matExp()
#' model keeps solving through rxode2's matrix-exponential driver end to end.
#'
#' `rxSensMatExp()` must be called on the RAW natural-name model text (see
#' `.rxNaturalThetaEtaMap()`) -- calling it against `s` (already `THETA[#]`/
#' `ETA[#]`-substituted) is unsafe.  The result is then: (1) renamed from
#' natural names to `THETA_#_`/`ETA_#_` tokens so the sensitivity-compartment
#' names match the `.rxSens()` ODE-path convention downstream code
#' (`rxExpandFEta_` and friends) expects, and (2) filtered to drop anything
#' already supplied elsewhere in the assembled inner model: the original
#' states' `cmt()` declarations (`rxUiGet.foceiCmtPreModel`, emitted outside
#' `s$..inner`) and any line whose name already exists in `s$..lhs` (emitted
#' suppressed via `.preLhs` in `.rxFinalizeInner`/`.rxFinalizePred` --
#' re-emitting it here too would be a duplicate variable definition).
#'
#' @param s symengine environment (from `.loadSymengine()`), already
#'   THETA[#]/ETA[#]-substituted
#' @param rxui rxode2 UI object backing `s`, for the raw natural-name model
#'   text and the natural<->canonical parameter name map
#' @param etaVars character vector of canonical `THETA_#_`/`ETA_#_` tokens to
#'   differentiate by
#' @param stateVars character vector of the model's ORIGINAL ODE state names
#' @return `s`, with `..ddt` set to the matExp-native sensitivity block,
#'   `..sens` cleared (the sensitivity dynamics live in `..ddt` now, not as
#'   separate `d/dt()` lines), `rx__sens_<state>_BY_<param>__` bound as bare
#'   symengine symbols, and `..matExpNative` set so `.rxFinalizeInner`/
#'   `.rxFinalizePred`/`.rxFinalizeNlm` do not re-flatten over it
#' @author Matthew L. Fidler
#' @noRd
.sensMatExpNative <- function(s, rxui, etaVars, stateVars) {
  .map <- .rxNaturalThetaEtaMap(rxui)
  .nat <- .map[etaVars]
  if (any(is.na(.nat))) {
    stop("cannot map matExp() sensitivity parameter(s) to a model theta/eta", call. = FALSE)
  }
  .rawTxt <- rxode2::rxModelVars(rxui)$model["normModel"]
  .code0 <- rxode2::rxSensMatExp(model = .rawTxt, calcSens = unname(.nat))
  .code1 <- .rxRenameTokens(.code0, unname(.nat), etaVars)
  .blk <- .matExpNativeSensBlock(s, .code1, stateVars)
  .lines <- .blk$lines
  .dropFromPreLhs <- .blk$drop
  # The renamed ETA_#_/THETA_#_ tokens are free symbols until mapped back to
  # the real indexed input -- .preLhs already binds the NATURAL name (e.g.
  # "eta.ka~ETA[1]"), but nothing binds the bare "ETA_1_" token substituted
  # in above, so it would otherwise reach the solver as an undefined free
  # parameter ("required for solving: ETA_1_").
  .bracketDefs <- vapply(
    etaVars,
    function(.tok) {
      .m <- regmatches(.tok, regexec("^(THETA|ETA)_([0-9]+)_$", .tok))[[1]]
      paste0(.tok, "~", .m[2], "[", .m[3], "]")
    },
    character(1),
    USE.NAMES = FALSE
  )
  s$..ddt <- paste(c(.bracketDefs, .lines), collapse = "\n")
  s$..sens <- character(0)
  for (.st in stateVars) {
    for (.p in etaVars) {
      .nm <- paste0("rx__sens_", .st, "_BY_", .p, "__")
      if (!exists(.nm, envir = s, inherits = FALSE)) {
        assign(.nm, symengine::Symbol(.nm), envir = s)
      }
    }
  }
  s$..matExpNative <- TRUE
  s$..matExpNativeDropLhs <- .dropFromPreLhs
  s
}

#' Filter rxode2::rxSensMatExp() output into a matExp-native sensitivity block
#'
#' @param s symengine environment of the model
#' @param code `rxode2::rxSensMatExp()` text
#' @param stateVars character vector of the model's ORIGINAL ODE state names
#' @return list(lines = block lines, drop = rate-constant names the caller
#'   must drop from its suppressed lhs lines)
#' @noRd
.matExpNativeSensBlock <- function(s, code, stateVars) {
  .lines <- strsplit(code, "\n")[[1]]
  .knownLhs <- character(0)
  if (!is.null(s$..lhs)) {
    .knownLhs <- sub("^([^=~]+)[=~].*", "\\1", s$..lhs)
  }
  # The k_from_to/k_from_output rate constants for the ORIGINAL states gate
  # which compartments matExp() recognizes as active states in THIS block --
  # rxSensMatExp() re-derives them itself, and they must stay INSIDE the
  # matExp() block (not as a suppressed pre-line from .preLhs/.lhs, outside
  # it) or the df()/dy() lines below error with "needs to be defined before
  # using a Jacobian for this state".  So, unlike every other already-known
  # name (tka, cp, ...), do NOT drop them here -- instead mark them for the
  # CALLER to drop from .preLhs/.lhs, so each name is defined exactly once.
  .kRe <- "^k[_.]([^_.]+)[_.]([^_.]+)$"
  .isOrigRateConst <- function(.nm) {
    .m <- regmatches(.nm, regexec(.kRe, .nm))[[1]]
    length(.m) == 3L && .m[2] %in% stateVars && (.m[3] %in% stateVars || .m[3] == "output")
  }
  .dropFromPreLhs <- .knownLhs[vapply(.knownLhs, .isOrigRateConst, logical(1))]
  .dedupNames <- setdiff(.knownLhs, .dropFromPreLhs)
  .specialNames <- c(
    "rx_pred_",
    "rx_pred_f_",
    "rx_r_",
    "rx_yj_",
    "rx_lambda_",
    "rx_hi_",
    "rx_low_"
  )
  .keep <- vapply(
    .lines,
    function(.ln) {
      # cmt() declarations are kept for ALL states, including the original ones
      # (also declared via toRxParam/rxUiGet.foceiCmtPreModel): a state's
      # df()/dy() Jacobian entry only resolves against a cmt() declared inside
      # the SAME matExp() block, not one declared earlier in the model text.
      .m <- regmatches(.ln, regexec("^([A-Za-z_.][A-Za-z0-9_.]*)\\s*[=~]", .ln))[[1]]
      if (length(.m) < 2L) {
        return(TRUE)
      } # matExp()/cmt()/df()/dy()/indLin() declarations
      !(.m[2] %in% c(.dedupNames, .specialNames))
    },
    logical(1)
  )
  .lines <- .lines[.keep]
  # rxSensMatExp() copies mtime() declarations into the block; the generated
  # model re-emits them from s$..mtime, and a second copy breaks the mtime count
  if (length(s$..mtime) > 0L) {
    .lines <- .lines[!grepl("^\\s*mtime\\s*\\(", .lines)]
  }
  # Suppress every kept "name=expr" line ('~' not '=') -- an extra REAL output
  # column here (k_*, the new sens-compartment rate constants, ...) shifts the
  # LHS layout src/inner.cpp reads at fixed offsets from rx_pred_/rx_r_
  # (predOffset+i+1 etc), the same hazard .preLhs already guards against.
  # df()/dy()/indLin()/cmt()/matExp() are declarations, not assignments -- the
  # regex below only matches (and only needs to convert) plain "name=expr".
  .lines <- sub("^([A-Za-z_.][A-Za-z0-9_.]*)\\s*=", "\\1~", .lines)
  # rxSensMatExp() orders its own cmt() declarations for the ORIGINAL states
  # however its internal state matrix happens to enumerate them (e.g. by
  # which one carries the indLin() forcing) -- and .rxode2stateOdeNoOutput()
  # (stateVars' own source) is NOT source-first either for such a model.
  # matExp()'s dosing default (undeclared cmt -> compartment 1) and event
  # rebasing key off the FIRST cmt() declaration seen for each state, so
  # re-emit them source-first via the same k_from_to topological sort
  # rxUiGet.foceiCmtPreModel's toRxParam declarations already use, right
  # after the matExp() keyword -- a mismatch here is exactly the "indLin()
  # forcing state parses as compartment 1" hazard the analytic-gradient MM
  # test's comment documents.
  # .rxMatExpStateOrder() matches k_from_to entries by NAME (regex anchored
  # end-to-end) -- it needs the bare names .knownLhs already extracted, not
  # s$..lhs's "name=expr" text (which never matches, silently leaving the
  # order unchanged).
  .origCmt <- paste0("cmt(", .rxMatExpStateOrder(stateVars, .knownLhs), ")")
  .lines <- .lines[!(.lines %in% .origCmt)]
  .matExpAt <- which(.lines == "matExp()")
  if (length(.matExpAt) == 1L) {
    .lines <- append(.lines, .origCmt, after = .matExpAt)
  }
  list(lines = .lines, drop = .dropFromPreLhs)
}

#' Drop names from a `.lhs`-style vector that a matExp-native `..ddt` (#860)
#' already supplies inside its own `matExp()` block
#'
#' @param lhs character vector of `"name=expr"`/`"name~expr"` lines
#' @param s symengine environment; a no-op unless `s$..matExpNative` is set
#' @return `lhs` with any name in `s$..matExpNativeDropLhs` removed
#' @author Matthew L. Fidler
#' @noRd
.rxDropMatExpNativeLhs <- function(lhs, s) {
  if (!isTRUE(s$..matExpNative) || length(s$..matExpNativeDropLhs) == 0L || length(lhs) == 0L) {
    return(lhs)
  }
  .nm <- sub("^([^=~]+)[=~].*", "\\1", lhs)
  lhs[!(.nm %in% s$..matExpNativeDropLhs)]
}

#' Calculate d(state)/d(eta) or d(state)/d(theta) sensitivities
#'
#' @param s symengine environment (from `.loadSymengine()`)
#' @param theta when `TRUE` calculate the sensitivities with respect to
#'   `THETA[#]`; otherwise with respect to `ETA[#]`
#' @param rxui rxode2 UI object backing `s`; only needed for a matExp() model
#'   (`.sensMatExpNative()` needs the raw natural-name model text), `NULL`
#'   otherwise
#' @param matExpForcing when `FALSE`, a matExp() model with an `indLin()`
#'   forcing term (Michaelis-Menten) falls back to the ordinary
#'   variational-ODE flatten instead of `.sensMatExpNative()`, even when
#'   `rxui` is supplied.  nlm's population log-likelihood gradient
#'   (`rxUiGet.nlmHdTheta`) does not yet agree with a finite-difference
#'   reference for a forcing model's explicit (non-state-mediated) theta
#'   sensitivity -- FOCEi's EBE gradient is unaffected and keeps the native
#'   path (issue #860; the nlm gap is tracked separately, matching how
#'   `.rxKeepMatExpNative()` already excludes SAEM from forcing models for
#'   its own reason).
#' @return the symengine environment `s` augmented with the sensitivity
#'   equations (`..sens`, `..ddt`, `..stateInfo`, ...)
#' @author Matthew L. Fidler
#' @export
#' @keywords internal
.sensEtaOrTheta <- function(s, theta = FALSE, extraThetaVars = NULL, rxui = NULL, matExpForcing = TRUE) {
  .etaVars <- NULL
  if (theta && exists("..maxTheta", s)) {
    .etaVars <- paste0("THETA_", seq_len(s$..maxTheta), "_")
  } else if (exists("..maxEta", s)) {
    .etaVars <- paste0("ETA_", seq_len(s$..maxEta), "_")
  }
  if (length(.etaVars) == 0L) {
    stop(
      "cannot identify parameters for sensitivity analysis\n   with nlmixr2 an 'eta' initial estimate must use '~'",
      call. = FALSE
    )
  }
  # combined eta+theta build (#958): the UNION goes through the same single
  # .rxJacobian/.rxSens pair (proven to accept a mixed ETA_/THETA_ list by
  # the augmented-outer builder); eta-sens states keep their positions, the
  # theta-sens states append after them
  .etaVars <- c(.etaVars, extraThetaVars)
  .stateVars <- .rxode2stateOdeNoOutput(s)
  # matExp() models: native matrix-exponential sensitivities (#860), instead of
  # flattening to an ordinary variational ODE via .rxInjectMatExpDdt().
  .mv <- rxode2::rxModelVars(s)
  if (is.list(.mv$indLin) && length(.mv$indLin) == 4L && !is.null(rxui) && (matExpForcing || is.null(.mv$indLin$f))) {
    return(.sensMatExpNative(s, rxui, .etaVars, .stateVars))
  }
  rxode2::.rxJacobian(s, c(.stateVars, .etaVars))
  .nmRxSens(s, .etaVars)
  s
}

#' Is this build the mu-referenced-FOCEI-family regression/IRLS path?
#'
#' @param rxui rxode2 UI object
#' @return `TRUE` when `muModel` is active (`mfocei`/`ifocei`/`mfoce`/`ifoce`
#'   and friends), matching the same `muModel`/`muRefCovAlg` gate the
#'   `nlmixr2Est.mfocei`/`nlmixr2Est.ifocei` "mu" attribute uses
#' @author Matthew L. Fidler
#' @noRd
.foceiIsMuModel <- function(rxui) {
  isTRUE(!identical(rxode2::rxGetControl(rxui, "muModel", "none"), "none")) &&
    isTRUE(rxode2::rxGetControl(rxui, "muRefCovAlg", TRUE))
}

#' Should a matExp() + indLin() forcing (Michaelis-Menten) model use the
#' native matrix-exponential sensitivity path (#860), or fall back to the
#' ODE flatten?
#'
#' `TRUE` (native) everywhere except: (1) the mu-referenced/IRLS family
#' (`mfocei`/`ifocei`/`mfoce`/`ifoce`), whose covariance-recompute machinery
#' is not yet compatible with a forcing model's native sensitivities, and
#' (2) a non-interaction (`interaction=FALSE`, i.e. `foce`) fit, whose
#' truncated Sheiner-Beal gradient construction is not yet either -- both
#' tracked separately (#861/#862, the same analytic gradient/cov scope the
#' `foceiControl(fast=TRUE)` downgrade in `.foceiFamilyControl()` covers).
#' A pure-linear matExp() model (no forcing) is unaffected either way -- it
#' always takes the native path (see `.sensEtaOrTheta()`'s `matExpForcing`).
#'
#' @param rxui rxode2 UI object
#' @return logical
#' @author Matthew L. Fidler
#' @noRd
.foceiMatExpForcingOk <- function(rxui) {
  !.foceiIsMuModel(rxui) &&
    isTRUE(rxode2::rxGetControl(rxui, "interaction", TRUE))
}

#' @export
rxUiGet.foceiEtaS <- function(x, ..., theta = FALSE) {
  .s <- rxUiGet.loadPruneSens(x, ...)
  .extra <- NULL
  if (isTRUE(rxode2::rxGetControl(x[[1]], "combSens", FALSE)) && !.foceiFdParams(.s, x[[1]])$any) {
    # combined eta+theta sensitivity build (#958): the inner model also
    # carries d/d(theta) forward sensitivities for the estimated non-mu
    # thetas, so one solve serves value + d/d(eta) + d/d(theta)
    .idx <- .impmapEstTheta(x[[1]])
    if (length(.idx$all) > 0L) {
      # paste0 recycles a zero-length index to "" (R >= 4.0), which would
      # fabricate a malformed "THETA__" sensitivity variable
      if (length(.idx$struct) > 0L) {
        .extra <- paste0("THETA_", .idx$struct, "_")
      }
      assign("..combThetaStruct", .idx$struct, envir = .s)
      assign("..combThetaIdx", .idx$all, envir = .s)
    }
  }
  .foceiLagIntoOde(.s)
  # see .foceiMatExpForcingOk(): mu-referenced/IRLS and non-interaction
  # (foce) fits fall back to the ODE flatten for a forcing (indLin()) matExp
  # model, same pattern as nlm's matExpForcing=FALSE.
  .sensEtaOrTheta(.s, extraThetaVars = .extra, rxui = x[[1]], matExpForcing = .foceiMatExpForcingOk(x[[1]]))
}
# attr(rxUiGet.foceiEtaS, "desc") <- "Get symengine environment with eta sensitivities"
attr(rxUiGet.foceiEtaS, "rstudio") <- emptyenv()


#' @export
rxUiGet.foceiThetaS <- function(x, ..., theta = FALSE) {
  .s <- rxUiGet.loadPruneSens(x, ...)
  # see rxUiGet.foceiEtaS()
  .sensEtaOrTheta(.s, theta = TRUE, rxui = x[[1]], matExpForcing = .foceiMatExpForcingOk(x[[1]]))
}
# attr(rxUiGet.foceiEtaS, "desc") <- "Get symengine environment with eta sensitivities"
attr(rxUiGet.foceiThetaS, "rstudio") <- emptyenv()

#' Add the exact AR(1) lagged-residual term to the inner d(pred)/d(eta)
#'
#' `rx_pred_` of an `ar()` endpoint, the conditional mean or its log-density, reads the previous residual as
#' `rx_arEp_<var>` (`lag0(rx_arE_<var>)`), whose eta-dependence symengine drops.  The missing term is
#'   D(rx_pred_, rx_arEp_<var>) * lag0(d(rx_arE_<var>)/d(eta_n), 1)
#' with the derivative of rxode2's own residual line: it is on the residual's (transformed) scale and on the
#' observations of its endpoint, whatever `rx_pred_` is.  Like the residual it is carried through the other records.
#' One term per `ar()` endpoint; a no-op without `ar()`.
#' @param extraPred `.rxFoceiLinCmtEventPredExtra()`, the `linCmt()` terms symengine does not see
#' @noRd
#' @author Matthew L. Fidler
.rxFoceiArEtaCorrect <- function(.s, .grd, extraPred = NULL) {
  .vars <- ls(envir = .s)
  .arEp <- .vars[grepl("^rx_arEp_", .vars)]
  # an older rxode2 (only reached after a saem fit) has no state of each endpoint to differentiate
  if (length(.arEp) == 0L || (length(.arEp) > 1L && !.nlmixr2estRxode2HasArEndpoints())) {
    return(NULL)
  }
  # assign() returns its value; eval() of the "assign(..envir=.s)" string yields
  # the Basic (get() is masked here).  Keep the temp name neutral (no trailing
  # "_", no "Dmean" substring).
  .phiBasic <- lapply(.arEp, function(.ep) {
    eval(parse(text = paste0("assign(\"rxArDmpVar\", with(.s, D(rx_pred_, ", .ep, ")), envir=.s)")))
  })
  .call <- attr(extraPred, "call")
  .callTxt <- paste(.call)
  if (length(.callTxt) == 1L) {
    .callTxt <- rxode2::rxFromSE(.callTxt)
  }
  .sn <- lapply(seq_along(.arEp), function(.i) paste0("rx_arSn_", .i, "_", seq_len(nrow(.grd)), "_"))
  .lines <- lapply(seq_along(.arEp), function(.i) {
    # (read from the model line: an older rxode2 keeps only the symbol of a variable that lag0() reads)
    .e <- paste0("^", sub("^rx_arEp_", "rx_arE_", .arEp[.i]), "=")
    .txt <- sub(.e, "", grep(.e, .s$..lhs, value = TRUE)[1])
    if (length(.callTxt) == 1L) {
      .txt <- gsub(.callTxt, "rx_arCall_", .txt, fixed = TRUE)
    }
    .resid <- .foceiLagToSE(.txt, .s)
    if (length(.callTxt) == 1L) {
      # the call as the linCmt() terms find it
      .resid <- symengine::subs(.resid, symengine::S("rx_arCall_"), .call)
    }
    .obs <- .s[[sub("^rx_arEp_", "rx_arO_", .arEp[.i])]]
    .obs <- rxode2::rxFromSE(.obs)
    paste0(.sn[[.i]], "=", .foceiEtaText(.s, .grd, .resid, extraPred), "+(1-", .obs, ")*lag0(", .sn[[.i]], ",1)")
  })
  assign("..arEtaSens", unlist(.lines), envir = .s)
  # phi contains lag0()/lag(), so its rxFromSE poisons later get()/[[ -- do it
  # LAST; only vectorized base ops (paste0) follow.
  .phi <- lapply(.phiBasic, function(.p) rxode2::rxFromSE(.p))
  do.call(paste0, Map(function(.p, .c) paste0("+(", .p, ")*lag0(", .c, ",1)"), .phi, .sn))
}

#' Structural-prediction eta sensitivities for the censored llik endpoint
#'
#' A llik-forced `t()`/`cauchy()`/`dnorm()` endpoint replaces `rx_pred_` with
#' the scalar log-density, so `rx__sens_rx_pred__BY_ETA_n___` is
#' d(logLik)/d(eta), not d(f)/d(eta).  `censEst.h`'s `dCensT1()`/
#' `dCensNormal1()` M2/M3/M4 gradient correction needs the STRUCTURAL
#' d(f)/d(eta), so emit it separately as `rx__sens_rx_pred_f__BY_ETA_n___`
#' (located by name).  Stored on `..predFEtaSens`; appended after
#' the FOCEi eta block by `.rxFinalizeInner()` and located by name in C++
#' (#992).
#'
#' @param .s symengine environment
#' @param .grd `rxExpandFEta_()` grid (one row per eta)
#' @return character vector of `rx__sens_rx_pred_f__BY_ETA_n___=` lines, or
#'   `character(0)` when the model has no `rx_pred_f_`
#' @noRd
#' @author Matthew L. Fidler
.foceiPredFEtaSens <- function(.s, .grd, extraPred = NULL) {
  if (!.foceiCensLlikOn(.s)) {
    return(character(0))
  }
  .nms <- gsub("rx_pred_", "rx_pred_f_", .grd[, "dfe"], fixed = TRUE)
  paste0(.nms, "=", .foceiEtaText(.s, .grd, get("rx_pred_f_", envir = .s), extraPred))
}

#' Model text of the eta derivatives of an expression of the prediction
#' @param .s symengine environment
#' @param .grd `rxExpandFEta_()` grid (one row per eta)
#' @param expr symengine expression
#' @param extraPred `.rxFoceiLinCmtEventPredExtra()`, the `linCmt()` terms symengine does not see
#' @return character, one per row of `.grd`
#' @noRd
.foceiEtaText <- function(.s, .grd, expr, extraPred = NULL) {
  .lag <- .s$..lagEta
  .extra <- .rxFoceiLinCmtEventChain(expr, attr(extraPred, "call"), attr(extraPred, "callExtra"))
  assign("rx_etaExpr_", expr, envir = .s)
  vapply(
    seq_len(nrow(.grd)),
    function(.n) {
      .eta <- sub("^.*_BY_(ETA_[0-9]+_)__$", "\\1", .grd[.n, "dfe"])
      .d <- if (is.null(.lag)) {
        eval(parse(text = gsub("rx_pred_", "rx_etaExpr_", .grd[.n, "calc"], fixed = TRUE)))
      } else {
        # chained through lagged calculated variables (#1176)
        .lag$dfe(expr, .eta)
      }
      .foceiLagTxt(.lag, if (is.null(.extra[[.eta]])) .d else .d + .extra[[.eta]], .grd[.n, "dfe"])
    },
    character(1)
  )
}

#' @export
rxUiGet.foceiHdEta <- function(x, ...) {
  .s <- rxUiGet.foceiEtaS(x)
  .stateVars <- .rxode2stateOdeNoOutput(.s)
  # FIXME: take out pred.minus.dv
  .predMinusDv <- rxode2::rxGetControl(x[[1]], "predMinusDv", TRUE)
  .grd <- rxode2::rxExpandFEta_(
    .stateVars,
    .s$..maxEta,
    ifelse(.predMinusDv, 1L, 2L)
  )
  if (rxode2::.useUtf()) {
    .malert("calculate \u2202(f)/\u2202(\u03B7)")
  } else {
    .malert("calculate d(f)/d(eta)")
  }
  # history functions of a variable (#1176): chain the derivatives through them
  .lag <- .foceiLagEtaSens(x, .s, .stateVars)
  # AR(1) exact eta-gradient: all symbolic work BEFORE the main apply (which
  # poisons later get()/[[ for AR endpoints).  Returns the per-eta correction
  # text (a plain vector) and stores ..arEtaSens on .s.
  # linCmt() alag()/f() moving-boundary correction (#920), also chained into
  # the structural d(rx_pred_f_)/d(eta) rows the AR(1) and censored-llik
  # corrections emit; pure symengine, so before anything renders.
  .linCmtEtaVars <- paste0("ETA_", seq_len(.s$..maxEta), "_")
  .linCmtExtraPred <- .rxFoceiLinCmtEventPredExtra(x, .s, .linCmtEtaVars)
  .arCorr <- NULL
  if (isTRUE(rxode2::rxHasAr(x[[1]]))) {
    .arCorr <- .rxFoceiArEtaCorrect(.s, .grd, .linCmtExtraPred)
  }
  # M2/M3/M4 censoring for a llik-forced endpoint (#992) needs the STRUCTURAL
  # d(f)/d(eta) as well; same pre-apply ordering as the AR(1) correction.
  .s$..predFEtaSens <- .foceiPredFEtaSens(.s, .grd, .linCmtExtraPred)
  rxode2::rxProgress(dim(.grd)[1])
  # The bar is closed on any exit that did not stop it, without the abort's
  # own error, so the caller gets the error that ended the loop or the one
  # raised below (issue #515).
  .progressStopped <- FALSE
  on.exit({
    if (!.progressStopped) .nmProgressClose()
  })
  # whether any / every d(prediction)/d(ETA) is identically zero, set row by row
  .zero <- new.env(parent = emptyenv())
  .zero$any <- FALSE
  .zero$all <- TRUE
  # linCmt() alag()/f() moving-boundary correction (#920): computed once, then
  # folded into each row's assigned value BELOW the zero-check so a model
  # whose ETA drives ONLY the lag/F (no structural p1/v1/ka/... dependency)
  # is not misreported as "does not depend on ETA" (computed above).
  # linCmt() sensitivity carry (time-varying covariate on a linCmt()
  # parameter, phase 3b.3): for a carry-eligible (slot, eta) pair the naive
  # symengine line below is replaced wholesale by the carry block; all other
  # rows (and every model with no eligible pair) are byte-identical to
  # before.  See foceiLinCmtCarry.R.  (nolint: lintr resolves cross-file
  # helpers against the installed package, not this source tree)
  .carryPairs <- .rxFoceiLinCmtCarryPairsForBuild(
    x,
    .s,
    .linCmtEtaVars,
    .linCmtExtraPred
  )
  # a carried row replaces the naive line, so add back its lag() terms
  .lagCarry <- NULL
  if (!is.null(.lag) && !is.null(.carryPairs)) {
    .lagCarry <- vapply(
      .linCmtEtaVars,
      function(p) .lag$txt(.lag$dfe(get("rx_pred_", envir = .s), p, lagOnly = TRUE), p),
      character(1)
    )
  }
  # (the closed-form llik route: the text of all the derivatives on one shared graph, see .foceiShareNew())
  .shr <- if (is.null(.lag)) .foceiShareNew("rx_expr_e")
  .beside <- attr(.linCmtExtraPred, "beside")
  .ret <- apply(.grd, 1, function(x) {
    .l <- x["calc"]
    if (is.null(.lag)) {
      .l <- eval(parse(text = .l))
    } else {
      .l <- .lag$dfe(get("rx_pred_", envir = .s), sub("^.*_BY_(ETA_[0-9]+_)__$", "\\1", x["dfe"]))
      assign(x["dfe"], .l, envir = .s)
    }
    if (!is.null(.linCmtExtraPred)) {
      .p <- sub("^.*_BY_(ETA_[0-9]+)___$", "\\1_", x["dfe"])
      if (!is.null(.linCmtExtraPred[[.p]])) {
        .l <- .l + .linCmtExtraPred[[.p]]
        assign(x["dfe"], .l, envir = .s)
      }
    }
    .ret <- paste0(x["dfe"], "=", .foceiShareTok(.shr, .l, .lag, x["dfe"]))
    if (!is.null(.carryPairs)) {
      .p <- sub("^.*_BY_(ETA_[0-9]+)___$", "\\1_", x["dfe"])
      .w <- which(.carryPairs$eta == .p)
      if (length(.w) == 1L) {
        .ret <- .rxFoceiLinCmtCarryEmit(.carryPairs, .w, .s, x["dfe"])
        if (!is.null(.lagCarry) && !(.lagCarry[[.p]] %in% c("0", "0.0"))) {
          .ret <- paste0(.ret, "+(", .lagCarry[[.p]], ")")
        }
        if (!is.null(.beside[[.p]])) {
          .term <- .beside[[.p]]
          .ret <- paste0(.ret, "+(", rxode2::rxFromSE(.term), ")")
        }
      }
    }
    .zErr <- suppressWarnings(try(as.numeric(get(x["dfe"], .s)), silent = TRUE))
    if (identical(.zErr, 0)) {
      .zero$any <- TRUE
    } else if (.zero$all) {
      .zero$all <- FALSE
    }
    rxode2::rxTick()
    .ret
  })
  if (.zero$all) {
    rxode2::rxProgressStop()
    .progressStopped <- TRUE
    stop(
      "none of the model predictions depend on a random effect ('ETA'); ",
      "check that each endpoint's distribution parameter is linked to an ",
      "eta-varying model quantity (for example 'y ~ dpois(rate)' needs ",
      "'rate' to be a model-predicted value, not a fixed population parameter)",
      call. = FALSE
    )
  }
  if (.zero$any) {
    warning("some of the predictions do not depend on 'ETA'", call. = FALSE)
  }
  if (!is.null(.arCorr)) {
    # .arCorr is a plain vector computed before the apply; appending it needs no
    # poisoned $/[[ read.
    .ret <- paste0(.ret, .arCorr)
  }
  .s$..HdEta <- .foceiShareDone(.shr, .ret)
  .s$..linCmtEtaVars <- .linCmtEtaVars
  .s$..linCmtExtraPred <- .linCmtExtraPred
  .s$..linCmtCarryPairs <- .carryPairs
  .s$..pred.minus.dv <- .predMinusDv
  rxode2::rxProgressStop()
  .progressStopped <- TRUE
  .s
}
attr(rxUiGet.foceiHdEta, "desc") <- "Generate the d(err)/d(eta) values for FO related methods"
attr(rxUiGet.foceiHdEta, "rstudio") <- emptyenv()

#' Second-order eta sensitivities of the prediction for the exact log-likelihood
#' (`ll()`/generalized) inner Hessian under `fast=TRUE`.
#'
#' For a generalized endpoint `rx_pred_` is the per-observation log-density, so its
#' second eta-derivatives `d2(rx_pred_)/deta_i deta_j` let `calcEtaHessian` assemble
#' the exact inner Hessian `H = Omega^-1 - sum_obs d2(logLik)/deta2` analytically --
#' mirroring the Gaussian Gauss-Newton `sum(cHff*a*a)+Omega^-1` assembly -- instead of
#' the Shi21 finite difference of the inner gradient.  Reuses the augmented-model
#' second-order chain (`.g2`, see [.foceiAnalyticAugModelDirs]).  Stores on the
#' symengine env `..HdEta2` (the `rx__d2pred_i_j__` lhs lines, upper triangle i<=j) and
#' `..sens2` (the second-order state-sensitivity ODEs).  Only built for a fast
#' generalized fit; the ordinary inner model is unchanged.
#'
#' @param x list of rxode2 UI
#' @param ... ignored
#'
#' @keywords internal
#'
#' @return symengine env with `..HdEta2` and `..sens2` added
#'
#' @export
rxUiGet.foceiHdEta2 <- function(x, ...) .foceiAddHdEta2(rxUiGet.foceiEtaS(x))
attr(rxUiGet.foceiHdEta2, "rstudio") <- emptyenv()

#' Does generated model text carry rxode2's finite difference for a derivative it does not know?
#'
#' `rxFromSE()` writes such a derivative as a difference with one fixed absolute step.  Asked of the text, not of
#' the rxode2 version: an rxode2 without the second derivatives of `llik*()` writes it even with
#' `unknownDerivatives = "error"`, and the sensitivity equations are always written with the default.
#' @param txt character lines
#' @return logical
#' @noRd
.foceiHasFixedStep <- function(txt) {
  # sprintf(): not changed by options(OutDec =, scipen =); the point is not there when scipen writes 0.00000605...
  .step <- sub("^(.)[.](.*)e.*$", "\\1[.]?\\2", sprintf("%.9e", .Machine$double.eps^(1 / 3))) # 6[.]?055454452
  any(grepl(.step, txt))
}

#' Second eta derivatives of the dosing modifiers and modeled times, as rxode2 text
#'
#' rxode2 differentiates f(), alag(), rate(), dur() and mtime() itself and writes the result into the C code of the
#' second-order model, not into the model text; this is the text [.foceiHasFixedStep()] reads for them.
#' @param s symengine env
#' @param eta eta symbol names
#' @param g2 function(expression, p, q): the total second derivative
#' @return character
#' @noRd
.foceiDoseHdEta2 <- function(s, eta, g2) {
  .v <- c(.foceiAnalyticDoseVars(s), paste0("rx__mtimeRhs_", s$..mtimeOrd, "__"))
  .ret <- character(0)
  for (.n in .v[vapply(.v, exists, logical(1), envir = s, inherits = FALSE)]) {
    for (.j in seq_along(eta)) {
      for (.i in seq_len(.j)) {
        .d <- g2(symengine::S(get(.n, envir = s)), eta[.i], eta[.j])
        .ret <- c(.ret, rxode2::rxFromSE(.d))
      }
    }
  }
  .ret
}

#' Add `..HdEta2`/`..sens2` to a symengine env that already carries the first-order
#' eta sensitivities (i.e. the output of [rxUiGet.foceiHdEta]/[rxUiGet.foceiEtaS]).
#' @param .s symengine env
#' @param conditional also the variance's second derivatives (the conditional Hessian of a Gaussian endpoint)
#' @param pred expression to differentiate instead of `rx_pred_`
#' @param fallback the caller can keep the finite-difference Hessian: stop at a derivative rxode2 does not know
#' @noRd
.foceiAddHdEta2 <- function(.s, conditional = FALSE, pred = NULL, fallback = !conditional) {
  .neta <- .s$..maxEta
  .etaVars <- paste0("ETA_", seq_len(.neta), "_")
  .st <- rxode2::rxStateOde(.s)
  # 2nd-order state-sensitivity ODEs (rx__sens_<st>_BY_ETA_i__BY_ETA_j__, i <= j): the lines below read
  # each unordered pair once, so its mirror is not solved (.foceiAnalyticSymOk() says when)
  .s2 <- .nmRxSens(.s, .etaVars, .etaVars, symmetric = .foceiAnalyticSymOk(.s))
  .pred <- if (is.null(pred)) get("rx_pred_", .s) else pred
  .Dn <- function(.e, .v) symengine::D(.e, .foceiSEsym(.v))
  .sn1 <- function(.j, ...) .nmSensSym(.s, paste0("rx__sens_", .j, "_BY_", paste(c(...), collapse = "_BY_"), "__"))
  # a derivative rxode2 does not know stops here (the caller keeps the finite-difference Hessian) instead of
  # turning into a difference with a fixed step inside the exact Hessian; a conditional Hessian the user asked
  # for has no such fallback
  .unknown <- if (fallback) "error" else "forward"
  # symengine folds an overflowing coefficient to infinity, which rxFromSE() writes as
  # `inf.0`, a parameter name to the model parser.  Written as `Inf` the value reaches the
  # solve, where a Hessian that is not finite is judged (calcEtaHessianModel()).
  .toRx <- function(.l) gsub("\\binf\\.0\\b", "Inf", rxode2::rxFromSE(.l, unknownDerivatives = .unknown))
  # eta directions are always model directions, so the aug-model .g1/.g2 direction guards
  # are unconditionally true here.
  .g1 <- function(.ex, .p) {
    .e <- .Dn(.ex, .p)
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sn1(.j, .p)
    }
    .e
  }
  .g2 <- function(.ex, .p, .q) {
    .gq <- .g1(.ex, .q)
    .e <- .Dn(.gq, .p)
    for (.k in .st) {
      .e <- .e + .Dn(.gq, .k) * .sn1(.k, .p)
    }
    for (.j in .st) {
      .e <- .e + .Dn(.ex, .j) * .sn1(.j, .p, .q)
    }
    .e
  }
  # upper triangle i<=j (C++ mirrors H(j,i)=H(i,j)); the chain rule over the arguments of the
  # log-density when it splits, else the expanded second derivative
  .lines <- tryCatch(.foceiHdEta2Chain(.pred, .st, .etaVars, .g1, .g2, .toRx), error = function(e) NULL)
  if (is.null(.lines)) {
    for (.j in seq_len(.neta)) {
      for (.i in seq_len(.j)) {
        .lines <- c(.lines, paste0("rx__d2pred_", .i, "_", .j, "__=", .toRx(.g2(.pred, .etaVars[.i], .etaVars[.j]))))
      }
    }
  }
  .rLines <- NULL
  if (conditional) {
    .variance <- get("rx_r_", .s)
    for (.j in seq_len(.neta)) {
      for (.i in seq_len(.j)) {
        .rLines <- c(.rLines, paste0("rx__d2r_", .i, "_", .j, "__=", .toRx(.g2(.variance, .etaVars[.i], .etaVars[.j]))))
      }
    }
  }
  if (fallback && .foceiHasFixedStep(c(.lines, .rLines, .s2, .foceiDoseHdEta2(.s, .etaVars, .g2)))) {
    stop("a second derivative is a finite difference with a fixed step", call. = FALSE)
  }
  # a constant that overflowed is printed as `inf`, which a model reads as a parameter
  if (any(grepl("(^|[^A-Za-z0-9_.])(inf|nan)([.]0)?([^A-Za-z0-9_.]|$)", c(.lines, .rLines)))) {
    stop("a second derivative of the log-density has a constant that is not finite", call. = FALSE)
  }
  .s$..HdEta2 <- .lines
  .s$..RdEta2 <- .rLines
  .s$..sens2 <- .s2
  .s
}

#' Exact `ll()` inner Hessian of a `linCmt()` model with the sensitivity carry
#'
#' A model whose parameters change between records (time-varying covariates)
#' carries its first-order `linCmt()` sensitivities in eta (the carry,
#' `..linCmtCarryPairs`); the parameter-space second-order reads expand around
#' one parameter vector and read `NA` there.  rxode2lincmt's eta-space carry
#' (`linCmtB()` which1 = -30 .. -34, nlmixr2/rxode2lincmt#17) follows them: per
#' row the model hands it each slot's eta derivatives (-30, second order -31),
#' advances it (-32), and reads the concentration's eta derivatives back
#' (-33, second order -34).  The `ll()` expression around the concentration
#' (`rx_lcConc_`) supplies the outer chain rule:
#' d2 P/deta_a deta_b = P_CC C_a C_b + P_C C_ab + P_Ceta_a C_b + P_Ceta_b C_a +
#' P_eta_a eta_b.
#'
#' The advance (`rx_ecAdv_`) must run on every record, doses included, which
#' calcEtaHessian() does for a Hessian model that has it.
#' @param .s symengine env with `rx_pred_` an `ll()` expression of one
#'   `linCmtB()` value call
#' @param conditional also the variance's second derivatives (the conditional Hessian of a Gaussian endpoint)
#' @param fallback the caller can keep the finite-difference Hessian, so a fixed-step difference declines
#' @return `.s` with `..HdEta2`, or NULL when out of scope (the finite
#'   difference stays)
#' @noRd
.foceiAddHdEta2Carry <- function(.s, conditional = FALSE, fallback = !conditional) {
  .pc <- .rxFoceiCarryPredCall(.s)
  # a bare `linCmtB()` prediction is a Gaussian endpoint: only the conditional
  # Hessian (Gauss-Newton plus the second-order terms) reads its second order
  if (is.null(.pc) || (.pc$bare && !conditional)) {
    return(NULL)
  }
  .neta <- .s$..maxEta
  if (.neta < 1L || .neta > .foceiEcDirMax()) {
    return(NULL)
  }
  .E <- .foceiEcStride(.neta)
  .eta <- paste0("ETA_", seq_len(.neta), "_")
  .a <- .pc$args
  .txt <- vapply(seq_along(.a), function(i) .foceiEcSe(.a[[i]]), character(1))
  # the eta-space carry's advance comes first among this block's outputs so
  # the rx__d2pred_ columns stay contiguous (calcEtaHessian reads them by
  # offset); its row-local parameter model is set by the ~ lines before it
  .g <- .foceiEcGradLines(.a, .txt, .eta, .E)
  if (length(.g) == 0L) {
    return(NULL)
  }
  .lines <- .foceiEcCarryLines(.g, .txt, .neta, .E)
  .lines <- c(.lines, .foceiEcD2PredLines(.pc$predSym, .eta))
  .rLines <- NULL
  if (conditional) {
    .rLines <- .foceiEcD2PredLines(
      symengine::subs(get("rx_r_", envir = .s), .pc$call, symengine::S("rx_lcConc_")),
      .eta,
      "rx__d2r_"
    )
  }
  if (fallback && .foceiHasFixedStep(c(.lines, .rLines))) {
    return(NULL)
  }
  .s$..HdEta2 <- .lines
  .s$..RdEta2 <- .rLines
  .s
}

#' Direction stride of the eta-space carry
#'
#' The kernel's buffers and the `which2` encoding scale with the stride; its
#' default (16) zeroes thousands of doubles per record for the two or three
#' directions a model usually has.  Power of two so the inner and the outer
#' model of one fit (their direction counts differ) usually share it and do
#' not make the kernel drop its carry between solves.
#' @param n number of directions (at most [.foceiEcDirMax()])
#' @return integer stride, `n` rounded up to a power of two (at least 2, at
#'   most [.foceiEcDirMax()]); 16 when the kernel has no stride sentinel
#' @noRd
.foceiEcStride <- function(n) {
  if (!.foceiEcStrideCapable()) {
    return(16L)
  }
  as.integer(min(2^ceiling(log2(max(2L, n))), .foceiEcDirMax()))
}

#' Most directions the eta-space carry takes
#'
#' rxode2lincmt's `.linCmtEtaDirMax()` (the largest stride `which1 = -39`
#' accepts); 16, the fixed stride, for a kernel without the sentinel.  Runs
#' inside the model digest, so it never errors.
#' @return integer
#' @noRd
.foceiEcDirMax <- function() {
  if (!.foceiEcStrideCapable()) {
    return(16L)
  }
  .m <- tryCatch(
    as.integer(get(".linCmtEtaDirMax", envir = asNamespace("rxode2lincmt"))()),
    error = function(e) NA_integer_
  )
  if (length(.m) != 1L || is.na(.m) || .m < 16L) 16L else .m
}

#' Does the loaded rxode2lincmt take the stride sentinel (`which1 = -39`)?
#'
#' Detected via `.linCmtEtaDirMax()`, added with it; an older kernel decodes
#' every `which2` with stride 16 and does not know `-39`.
#' @noRd
.foceiEcStrideCapable <- function() {
  .ns <- tryCatch(asNamespace("rxode2lincmt"), error = function(e) NULL)
  !is.null(.ns) && exists(".linCmtEtaDirMax", envir = .ns, inherits = FALSE)
}

#' Advance the eta/direction carry and read the concentration and its derivatives
#' @param g slot derivative lines from [.foceiEcGradLines()]
#' @param txt rxode2 text of the structural call's arguments
#' @param n number of directions
#' @param E direction stride of the carry (see [.foceiEcStride()])
#' @param order 1 leaves out the second-order reads
#' @return character lines: `rx_ecAdv_`, `rx_lcConc_`, `rx_ecC<i>_`, `rx_ecC<i>_<j>_`
#' @noRd
.foceiEcCarryLines <- function(g, txt, n, E, order = 2L) {
  .lines <- c(
    if (.foceiEcStrideCapable()) paste0("rx_ecStr_~", .foceiEcCall(txt, "-39", E)),
    g,
    paste0("rx_ecAdv_=", .foceiEcCall(txt, "-32", 0L)),
    paste0("rx_lcConc_~", .foceiEcCall(txt, "-1", -1L)),
    vapply(
      seq_len(n),
      function(.i) {
        sprintf("rx_ecC%d_~%s", .i, .foceiEcCall(txt, "-33", .i - 1L))
      },
      character(1)
    )
  )
  for (.j in seq_len(if (order >= 2L) n else 0L)) {
    for (.i in seq_len(.j)) {
      .lines <- c(.lines, sprintf("rx_ecC%d_%d_~%s", .i, .j, .foceiEcCall(txt, "-34", (.i - 1L) * E + (.j - 1L))))
    }
  }
  .lines
}

#' rxode2 text of a symengine expression
#' @param e symengine expression
#' @return character
#' @noRd
.foceiEcSe <- function(e) {
  .r <- paste(e)
  rxode2::rxFromSE(.r)
}

#' A `linCmtB()` call of the eta-space carry
#' @param txt rxode2 text of the structural call's arguments
#' @param w1 which1 (carry operation)
#' @param w2 which2 (slot index)
#' @param p2 optional replacement of the 11th argument
#' @return character
#' @noRd
.foceiEcCall <- function(txt, w1, w2, p2 = NULL) {
  txt[6] <- w1
  txt[7] <- as.character(w2)
  if (!is.null(p2)) {
    txt[11] <- p2
  }
  paste0("linCmtB(", paste(txt, collapse = ","), ")")
}

#' Hand each `linCmt()` parameter slot's eta derivatives to the carry
#' @param a structural call's symengine arguments
#' @param txt their rxode2 text
#' @param eta eta symbol names
#' @param E direction stride of the carry (see [.foceiEcStride()])
#' @param order 1 leaves out the second-order slot derivatives
#' @return character lines (`~` assignments)
#' @noRd
.foceiEcGradLines <- function(a, txt, eta, E, order = 2L) {
  .neta <- length(eta)
  .g <- character(0)
  # the kernel's slot order is (p1, v1, p2, p3, p4, p5) with ka at 2 * ncmt
  .ncmt <- as.integer(txt[4])
  for (.k in 1:7) {
    .kcol <- if (.k == 7L) 2L * .ncmt else .k - 1L
    for (.i in seq_len(.neta)) {
      .d <- symengine::D(a[[.k + 8L]], symengine::S(eta[.i]))
      if (.rxFoceiCarryIsZero(.d)) {
        next
      }
      .g <- c(
        .g,
        sprintf("rx_ecG%d_%d_~%s", .k, .i, .foceiEcCall(txt, "-30", .kcol * E + (.i - 1L), .foceiEcSe(.d)))
      )
      if (order >= 2L) .g <- c(.g, .foceiEcGrad2Lines(.d, txt, eta, E, .k, .i, .kcol))
    }
  }
  .g
}

#' Second-order slot derivatives handed to the carry for one slot/eta
#' @param d first eta derivative of the slot
#' @inheritParams .foceiEcGradLines
#' @param k slot
#' @param i first eta index
#' @param kcol the slot's kernel row (ka at 2 * ncmt)
#' @return character lines
#' @noRd
.foceiEcGrad2Lines <- function(d, txt, eta, E, k, i, kcol = k - 1L) {
  .g <- character(0)
  for (.j in i:length(eta)) {
    .d2 <- symengine::D(d, symengine::S(eta[.j]))
    if (.rxFoceiCarryIsZero(.d2)) {
      next
    }
    .g <- c(
      .g,
      sprintf(
        "rx_ecGG%d_%d_%d_~%s",
        k,
        i,
        .j,
        .foceiEcCall(txt, "-31", (kcol * E + (i - 1L)) * E + (.j - 1L), .foceiEcSe(.d2))
      )
    )
  }
  .g
}

#' Outer chain rule of the `ll()` expression around the carried concentration
#' @param P symengine `ll()` expression in `rx_lcConc_`
#' @param eta eta symbol names
#' @param prefix name prefix of the lines (`rx__d2r_` for the variance)
#' @return character `rx__d2pred_i_j__` lines
#' @noRd
.foceiEcD2PredLines <- function(P, eta, prefix = "rx__d2pred_") {
  .neta <- length(eta)
  .C <- symengine::S("rx_lcConc_")
  .PC <- symengine::D(P, .C)
  .PCC <- symengine::D(.PC, .C)
  .Ca <- lapply(seq_len(.neta), function(.i) symengine::S(sprintf("rx_ecC%d_", .i)))
  .lines <- character(0)
  for (.j in seq_len(.neta)) {
    for (.i in seq_len(.j)) {
      .Cij <- symengine::S(sprintf("rx_ecC%d_%d_", .i, .j))
      .e <- .PCC *
        .Ca[[.i]] *
        .Ca[[.j]] +
        .PC * .Cij +
        symengine::D(.PC, symengine::S(eta[.i])) * .Ca[[.j]] +
        symengine::D(.PC, symengine::S(eta[.j])) * .Ca[[.i]] +
        symengine::D(symengine::D(P, symengine::S(eta[.i])), symengine::S(eta[.j]))
      .lines <- c(.lines, paste0(prefix, .i, "_", .j, "__=", .foceiEcSe(.e)))
    }
  }
  .lines
}

#' Turn off `fast` after the control was built
#'
#' Restore the ordinary default after disabling an automatically selected fast
#' optimizer, matching `foceiControl(fast=FALSE)`.  An explicit `outerOpt` is kept.
#' @param control focei control list
#' @return control with `fast = FALSE`
#' @noRd
.foceiDowngradeFast <- function(control) {
  if (.foceiFastWasAuto(control$fast, control$fastAuto)) {
    control$fastAuto <- FALSE
  }
  control$fast <- FALSE
  if (isTRUE(control$covGradDefault)) {
    control$covGrad <- FALSE
  }
  if (isTRUE(control$relTolDefault) && is.numeric(control$sigdig)) {
    control$rel.tol <- 10^(-.sigdigTol(control$sigdig))
  }
  if (isTRUE(control$dropZeroSensDefault)) {
    control$dropZeroSens <- isTRUE(.foceiDropZeroSensOption())
  }
  if (isTRUE(control$outerOptDefault)) {
    control <- .foceiOuterOptSet(control, "bobyqa")
  }
  control
}

#' Methods whose `fast="auto"` can resolve to `fast=TRUE` (by control class)
#' @noRd
.foceiFastAutoEst <- c("focei", "foce", "focep", "mfocei", "mfoce", "mfocep", "ifocei", "ifoce", "ifocep")

#' Outer optimizers that use the analytic gradient
#' @noRd
.foceiGradOuterOpt <- c("nlminb", "lbfgsb3c", "L-BFGS-B", "mma", "lbfgsbLG", "slsqp", "trust")

#' Is the model closed form (no ODEs)?
#'
#' A `linCmt()` model counts only when the installed rxode2 / rxode2lincmt can
#' differentiate it twice, which the analytic outer gradient needs (#2096).
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiIsClosedForm <- function(ui) {
  .state <- rxode2::rxModelVars(ui)$state
  if (.foceiUsesLinCmt(ui)) {
    if (.foceiLinCmtNoSecondOrder(ui)) {
      return(FALSE)
    }
    # linCmt() lists its own compartments as states
    .state <- setdiff(.state, tryCatch(rxode2::.rxLinCmt(ui), error = function(e) character(0)))
  }
  length(.state) == 0L
}

#' Is the analytic outer gradient in static scope for a FOCEi fit?
#' @param ui rxode2 ui
#' @param data estimation data
#' @return logical
#' @noRd
.foceiFastInScope <- function(ui, data) {
  if (.nlmixrDataHasCens(data)) {
    return(FALSE)
  }
  # mixtures have no analytic outer gradient yet
  if (isTRUE(tryCatch(length(ui$thetaMixIndex) > 0L, error = function(e) FALSE))) {
    return(FALSE)
  }
  # a fixed mu-referenced theta declines the analytic setup
  if (isTRUE(tryCatch(any(.iniIsFixed(ui$iniDf, .foceiEtaThetaMap(ui)$thetaForEta)), error = function(e) TRUE))) {
    return(FALSE)
  }
  # quietly: a decline here reports an analytic-covariance fallback nobody asked for
  .dir <- tryCatch(suppressMessages(.foceiOuterDirs(ui, "focei")), error = function(e) NULL)
  if (!is.null(.dir)) {
    # more than one estimated lambda stays on finite differences
    return(length(.dir$lamNames) <= 1L)
  }
  isTRUE(.foceiLLGradInScope(ui, "focei")) &&
    !is.null(tryCatch(suppressMessages(.foceiOuterDirsLL(ui)), error = function(e) NULL))
}

#' Resolve `fast="auto"` from the method and the model
#'
#' Closed-form models (`linCmt()` included, #2096) in analytic scope fit by a
#' FOCEi/FOCE method get the analytic outer gradient with the `fast=TRUE` outer
#' optimizer (#1223); all other fits keep the derivative-free default, as do fits that ask for a
#' quasi-Newton inner Hessian (`hessianMethod`), which only that path consults.
#' @param control focei control list
#' @param ui rxode2 ui
#' @param env estimation environment (`data`)
#' @param type control class of the calling method; `""` never resolves to `TRUE`
#' @return control with a logical `fast`
#' @noRd
.foceiResolveFastAuto <- function(control, ui, env, type) {
  if (!identical(control$fast, "auto")) {
    return(control)
  }
  control$fast <- FALSE
  control$fastAuto <- FALSE
  # a defaulted outerOpt is bobyqa here; stats::optimize (one parameter) is not defaulted
  .optOk <- (isTRUE(control$outerOptDefault) && identical(control$outerOptTxt, "bobyqa")) ||
    isTRUE(control$outerOptTxt %in% .foceiGradOuterOpt)
  if (
    !.optOk ||
      !(type %in% paste0(.foceiFastAutoEst, "Control")) ||
      isTRUE(control$maxOuterIterations == 0L) ||
      # quadrature (as est="agq") and fo=TRUE are left to fast=FALSE; the scope
      # probe reads them from the ui, which does not carry this control yet
      isTRUE(control$nAGQ > 0) ||
      isTRUE(as.logical(control$fo)) ||
      # a quasi-Newton inner Hessian is only consulted without the analytic gradient
      isTRUE(control$hessianMethod > 1L) ||
      # a mu-referenced family can profile a prior's theta out of the analytic gradient
      (grepl("^[mi]foce", type) && isTRUE(any(!is.na(ui$iniDf$prior) & is.na(ui$iniDf$neta1)))) ||
      !.foceiIsClosedForm(ui) ||
      # the second-order linCmt() reads do not follow a modeled lag, rate or
      # duration (rxode2lincmt#19), which makes each fast gradient far slower
      .foceiLinCmtModeledDoseTiming(ui) ||
      !.foceiFastInScope(ui, env$data)
  ) {
    return(control)
  }
  control$fast <- TRUE
  control$fastAuto <- TRUE
  if (isTRUE(control$covGradDefault)) {
    control$covGrad <- TRUE
  }
  if (isTRUE(control$relTolDefault) && is.numeric(control$sigdig)) {
    control$rel.tol <- 10^(-control$sigdig - 2)
  }
  if (isTRUE(control$outerOptDefault)) {
    # the fast=TRUE default: trust (analytic outer Hessian) for FOCEi, nlminb otherwise
    .trust <- isTRUE(control$interaction == 1L) && isTRUE(control$nAGQ == 0)
    # through the registry, so the gradient/bounded flags follow the optimizer
    control <- .foceiOuterOptSet(control, if (.trust) "trust" else "nlminb")
  }
  control
}

#' Does the model use `linCmt()` anywhere?
#'
#' `predDf$linCmt` is only `TRUE` when the endpoint itself is `linCmt()`; a
#' `cp <- linCmt()` feeding another endpoint (e.g. `ll()`) needs rxode2's flag.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiUsesLinCmt <- function(ui) {
  if (isTRUE(any(ui$predDf$linCmt))) {
    return(TRUE)
  }
  .flg <- tryCatch(rxode2::rxModelVars(ui)$flags[["linCmtFlg"]], error = function(e) 0L)
  isTRUE(.flg != 0L)
}

#' Can the installed rxode2 / rxode2lincmt differentiate `linCmt()` twice?
#'
#' True when rxode2 turns the second derivative of a `linCmt()` sensitivity into
#' the second-order `linCmtB()` reads and rxode2lincmt evaluates them
#' (nlmixr2/rxode2lincmt#17); checked by feature, not by version, so an older
#' install keeps the Shi21 finite-difference inner Hessian.
#' @return logical
#' @noRd
.foceiLinCmtHasSecondOrder <- function() {
  .foceiLinCmtHasRxBd2() && .foceiLinCmtHasModelHess()
}

#' Can the installed rxode2 / rxode2lincmt differentiate this `linCmt()` model twice?
#'
#' An rxode2 that misgroups `Subs()` gets the cross derivatives wrong only when the
#' central volume is an operator expression (`v <- tv * exp(eta.v)`).
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtSecondOrderOk <- function(ui) {
  .foceiLinCmtHasSecondOrder() && (isTRUE(.foceiLinCmtSubsGroupOk()) || .foceiLinCmtVolumeSimple(ui))
}

#' Is the `linCmt()` central volume neither a sum nor a product to symengine?
#'
#' The `Subs()` misgrouping only reaches the central volume (`linCmtB()` slot 10,
#' the divisor of the cross derivatives).  Its definition is inlined through the
#' model's assignments and classified after `rxToSE()`, which turns some powers
#' and functions (`log10()`, `probitInv()`) into products.
#' @param ui rxode2 ui
#' @return logical; `FALSE` when the volume has more than one definition
#' @noRd
.foceiLinCmtVolumeSimple <- function(ui) {
  .mv <- tryCatch(rxode2::rxModelVars(ui), error = function(e) NULL)
  .str <- tryCatch(
    get(".linCmtParse", asNamespace("rxode2"))(c(.mv$lhs, .mv$params), "linCmt()", FALSE)$str,
    error = function(e) NULL
  )
  .e <- tryCatch(str2lang(paste0("{\n", .mv$model[["normModel"]], "\n}")), error = function(e) NULL)
  if (is.null(.str) || is.null(.e)) {
    return(FALSE)
  }
  .vol <- trimws(strsplit(sub("[)]$", "", .str), ",", fixed = TRUE)[[1]])[7L]
  if (is.na(.vol) || !grepl("^[A-Za-z.]", .vol)) {
    return(!is.na(.vol))
  }
  .rhs <- new.env(parent = emptyenv())
  .walk <- function(e) {
    if (!is.call(e)) {
      return(invisible())
    }
    .f <- e[[1]]
    if (identical(.f, quote(`{`)) || identical(.f, quote(`if`))) {
      for (.a in as.list(e)[-1]) {
        .walk(.a)
      }
    } else if (
      (identical(.f, quote(`=`)) || identical(.f, quote(`<-`)) || identical(.f, quote(`~`))) &&
        length(e) == 3L &&
        is.name(e[[2]])
    ) {
      .n <- as.character(e[[2]])
      .rhs[[.n]] <- c(.rhs[[.n]], list(e[[3]]))
    }
    invisible()
  }
  .walk(.e)
  # inline every intermediate; NULL when a name has several definitions or a cycle
  .inline <- function(x, seen) {
    if (is.name(x)) {
      .n <- as.character(x)
      .d <- .rhs[[.n]]
      if (length(.d) == 0L) {
        return(x)
      }
      if (length(.d) > 1L || .n %in% seen) {
        return(NULL)
      }
      return(.inline(.d[[1]], c(seen, .n)))
    }
    if (is.call(x)) {
      for (.i in seq_along(x)[-1]) {
        .a <- .inline(x[[.i]], seen)
        if (is.null(.a)) {
          return(NULL)
        }
        x[[.i]] <- .a
      }
    }
    x
  }
  .x <- .inline(as.name(.vol), character(0))
  if (is.null(.x)) {
    return(FALSE)
  }
  # symengine cannot parse dotted names
  .v <- all.vars(.x)
  .x <- do.call(substitute, list(.x, setNames(lapply(paste0("rxV", seq_along(.v)), as.name), .v)))
  .type <- tryCatch(symengine::get_type(symengine::S(rxode2::.rxToSE(.x))), error = function(e) "Add")
  !(.type %in% c("Add", "Mul"))
}

#' Does the installed rxode2 keep a product argument grouped in a `linCmt()` cross derivative?
#'
#' An affected `rxFromSE()` spells d2/dV dka of `linCmt()` with `V = tv*exp(eta)` as
#' `B/exp(eta)*tv` (rxode2 `Subs()` splice), so every such second derivative is wrong.
#' Probed once per session.
#' @return logical
#' @noRd
.foceiLinCmtSubsGroupOk <- function() {
  if (is.null(.foceiLinCmtWarned$subsOk)) {
    .foceiLinCmtWarned$subsOk <- tryCatch(
      {
        .e <- symengine::S("linCmtB(rx__PTR__,t,2,1,1,-1,-1,1,rxCl,rxTv*rxEv,0,0,0,0,rxKa)")
        .d <- symengine::D(symengine::D(.e, symengine::S("rxEv")), symengine::S("rxKa"))
        .txt <- rxode2::rxFromSE(.d)
        !grepl("/rx(Tv\\*rxEv|Ev\\*rxTv)", .txt)
      },
      error = function(e) FALSE
    )
  }
  .foceiLinCmtWarned$subsOk
}

#' Does the installed rxode2 emit the second-order `linCmtB()` reads?
#' @return logical
#' @noRd
.foceiLinCmtHasRxBd2 <- function() {
  exists(".rxLinCmtBd2", envir = asNamespace("rxode2"), inherits = FALSE)
}

#' Does the installed rxode2lincmt carry `linCmtModelHess()`?
#' @return logical
#' @noRd
.foceiLinCmtHasModelHess <- function() {
  requireNamespace("rxode2lincmt", quietly = TRUE) &&
    exists("linCmtModelHess", envir = asNamespace("rxode2lincmt"), inherits = FALSE)
}

#' Warn once per session that an old rxode2 / rxode2lincmt costs `linCmt()` fits the analytic gradient
#'
#' Neither package has a release with the second-order `linCmt()` support yet, so
#' the requirement cannot be stated as a version in DESCRIPTION: the fit says so,
#' naming the package that lacks it.  Silent when the model's own `f()` or
#' `cmt(0)` keeps it from the analytic gradient, which no update fixes.
#' @param ui rxode2 ui
#' @return invisible `TRUE` when it warned
#' @noRd
.foceiLinCmtWarnOldLincmt <- function(ui) {
  if (
    isTRUE(.foceiLinCmtWarned$old) ||
      .foceiLinCmtDoseModeled(ui, "f") ||
      .foceiLinCmtIniModeled(ui)
  ) {
    return(invisible(FALSE))
  }
  .ver <- function(pkg) {
    tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) "absent")
  }
  .msg <- if (!.foceiLinCmtHasModelHess()) {
    paste0("rxode2lincmt ", .ver("rxode2lincmt"), " lacks linCmtModelHess(); update for 'fast'")
  } else if (!.foceiLinCmtHasRxBd2()) {
    paste0("rxode2 ", .ver("rxode2"), " lacks .rxLinCmtBd2(); update for linCmt() 'fast'")
  } else if (.foceiLinCmtVolumeSimple(ui)) {
    return(invisible(FALSE))
  } else if (is.na(.foceiLinCmtSubsGroupOk())) {
    "the linCmt() second derivative probe failed; 'fast' is off"
  } else if (!.foceiLinCmtSubsGroupOk()) {
    paste0("rxode2 ", .ver("rxode2"), " misgroups linCmt() Hessians; update for 'fast'")
  } else {
    return(invisible(FALSE))
  }
  .foceiLinCmtWarned$old <- TRUE
  warning(.msg, call. = FALSE)
  invisible(TRUE)
}

.foceiLinCmtWarned <- new.env(parent = emptyenv())

#' A `linCmt()` model the installed rxode2 cannot differentiate twice
#'
#' A modeled bioavailability or initial amount counts too: neither `f()` nor
#' `cmt(0)` is a `linCmtB()` argument, so their second derivatives would read a
#' finite 0 instead of falling back.
#' The same holds for an estimated rate or duration of a dose, and for an
#' estimated lag outside `.foceiLinCmtLagServed()`.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtNoSecondOrder <- function(ui) {
  .foceiUsesLinCmt(ui) &&
    (!.foceiLinCmtSecondOrderOk(ui) ||
      .foceiLinCmtDoseModeled(ui, "f") ||
      .foceiLinCmtIniModeled(ui) ||
      !is.null(.foceiLinCmtTimingWhy(ui)))
}

#' Does the installed rxode2 differentiate the lag of a `linCmt()` dose?
#'
#' The lag is a trailing, solve-ignored argument of `linCmtB()` there
#' (`rxS(linCmtLag=)`), and its derivative maps to rxode2lincmt's lag reads.
#' @return logical
#' @noRd
.foceiLinCmtHasLagChain <- function() {
  "linCmtLag" %in% names(formals(rxode2::rxS))
}

#' What the dose modifiers of the `linCmt()` compartments depend on
#' @param ui rxode2 ui
#' @return `.linCmtDoseDepends()` of those compartments; empty without `linCmt()`
#' @noRd
.foceiLinCmtDoseSyms <- function(ui) {
  if (!.foceiUsesLinCmt(ui)) {
    return(list())
  }
  .linCmtDoseDepends(ui, tryCatch(rxode2::.rxLinCmt(ui), error = function(e) c("depot", "central")))
}

#' Names whose value changes between the records of a subject
#'
#' The one list for every rule that asks whether a dose parameter or a `linCmt()` parameter is constant within a
#' subject: the time, the functions of the time and of the dose history, and the covariates that vary.
#' @param tv covariates that vary within a subject
#' @return character, as [.foceiExprNames()] writes them
#' @noRd
.foceiVaryNames <- function(tv = character(0)) {
  .fn <- c(
    # the functions rxode2 itself treats as time-varying
    get0(".rxToSEDualVarFunction", envir = asNamespace("rxode2"), inherits = FALSE),
    c("tad", "tad0", "tafd", "tafd0", "tlast", "tlast0", "tfirst", "tfirst0", "dosenum", "podo", "podo0"),
    c("dose", "dose0", "lag", "lag0", "lead", "diff", "first", "last", "mtime")
  )
  # rxS(pkTime = TRUE) loads a PK-type `t` as rx_time_pk
  # (tlast is the one that rxode2 reads without parentheses too)
  unique(c("t", "time", "tlast", .rxFoceiCarryTimeSyms, "newind", "NEWIND", "rxFlag", paste0(.fn, "()"), tv))
}

#' Does an expression change between the records of a subject?
#' @param e expression
#' @inheritParams .foceiVaryNames
#' @return logical
#' @noRd
.foceiVaries <- function(e, tv = character(0)) any(.foceiExprNames(e) %in% .foceiVaryNames(tv))

#' The variables, and the functions as `"fun()"`, of an expression
#' @param e expression
#' @return character
#' @noRd
.foceiExprNames <- function(e) {
  .all <- table(all.names(e))
  .var <- table(all.names(e, functions = FALSE))
  .n <- .var[match(names(.all), names(.var))]
  .n[is.na(.n)] <- 0L
  .v <- names(.var)
  # rxode2 reads `time` in any case, and the expressions of a ui keep it as written
  .v[tolower(.v) == "time"] <- "time"
  c(unique(.v), if (any(.all > .n)) paste0(names(.all)[.all > .n], "()"))
}

#' The parameters a fit moves: every eta, and the thetas that are not fixed
#'
#' An eta with a fixed variance still has its individual values estimated.
#' @param ui rxode2 ui
#' @return character
#' @noRd
.foceiMovingPars <- function(ui) {
  .ini <- ui$iniDf
  .ini$name[!is.na(.ini$neta1) | !(.ini$fix %in% TRUE)]
}

#' Can the lag of the `linCmt()` doses be differentiated?
#'
#' The lag argument of `linCmtB()` stands for one lag per subject: its chain
#' rule takes the derivative of the lag at the observation for every dose.
#' @param ui rxode2 ui; without `foceiConstCovs` in its control every covariate
#'   counts as one that changes within a subject
#' @return `list(est, why)`: does an estimated parameter drive the lag, and if
#'   so the reason it has no derivative (`NULL` when it has one)
#' @noRd
.foceiLinCmtLag <- function(ui) {
  .dep <- .foceiLinCmtDoseSyms(ui)
  if (!any(.foceiMovingPars(ui) %in% .dep$lag)) {
    return(list(est = FALSE))
  }
  .const <- tryCatch(rxode2::rxGetControl(ui, "foceiConstCovs", NULL), error = function(e) NULL)
  .vary <- intersect(.dep$lag, .foceiVaryNames(setdiff(ui$allCovs, .const)))
  .why <- if (!.foceiLinCmtHasLagChain()) {
    "an estimated lag needs an rxode2 with rxS(linCmtLag=)"
  } else if (length(attr(.dep, "cmt")$lag) > 1L) {
    "both the depot and the central compartment have a lag"
  } else if (length(.vary) > 0L) {
    paste0("an estimated lag depends on '", paste(.vary, collapse = "', '"), "', which may change within a subject")
  }
  list(est = TRUE, why = .why)
}

#' Does `linCmt()` have every derivative of the estimated lag?
#'
#' The one place that decides between `linCmt()` and another route for an
#' estimated lag: `TRUE` when the lag is constant within a subject, one
#' compartment is lagged and no estimated parameter is in `rate()` or `dur()`.
#' The constant covariates must be known (`.foceiNoteConstCovs()`).
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtLagServed <- function(ui) {
  .foceiLinCmtLag(ui)$est && is.null(.foceiLinCmtTimingWhy(ui))
}

#' Why an estimated dose timing parameter of a `linCmt()` model has no analytic gradient
#'
#' The augmented outer model has no derivative of `linCmtB()` with respect to a
#' dose rate or duration, so the analytic gradient column of such a parameter would
#' be a silent 0 (and its mixed second-order terms are not emitted either).  The
#' lag has one in the cases of `.foceiLinCmtLag()`.  Fixed thetas are constants
#' and stay analytic.
#' @param ui rxode2 ui
#' @return the reason, or `NULL`
#' @noRd
.foceiLinCmtTimingWhy <- function(ui) {
  .dep <- .foceiLinCmtDoseSyms(ui)
  if (any(.foceiMovingPars(ui) %in% c(.dep$rate, .dep$dur))) {
    return("an estimated rate or duration")
  }
  .foceiLinCmtLag(ui)$why
}

#' Does a `linCmt()` model set an initial amount, `cmt(0)`, on a `linCmt()`
#' compartment?
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtIniModeled <- function(ui) {
  .lin <- tryCatch(rxode2::.rxLinCmt(ui), error = function(e) character(0))
  .lin <- grep("^rx__sens_", .lin, value = TRUE, invert = TRUE)
  if (length(.lin) == 0L) {
    return(FALSE)
  }
  .txt <- tryCatch(rxode2::rxModelVars(ui)$model[["normModel"]], error = function(e) "")
  .re <- paste0("^(", paste(.lin, collapse = "|"), ")[(]0[)]")
  any(grepl(.re, strsplit(.txt, "\n", fixed = TRUE)[[1]]))
}

#' Can the installed rxode2lincmt switch its second-order steps per thread?
#'
#' rxode2lincmt's `linCmtSetHessThread()` C callable lets odeSwapSolveInd()
#' run the second-order steps only for the models that read them (the
#' shared `rx->ndiff` bit would otherwise make every concurrently solved
#' model pay for them).
#' @return logical
#' @noRd
.foceiLinCmtHessThread <- function() {
  .foceiLinCmtHasSecondOrder() &&
    exists(".linCmtHessThread", envir = asNamespace("rxode2lincmt"), inherits = FALSE)
}

#' Does a `linCmt()` model put a modeled lag, rate or duration on its doses?
#'
#' The eta-space second-order carry does not follow those doses
#' (nlmixr2/rxode2lincmt#19), so the full conditional Hessian, which has no
#' finite-difference fallback, refuses them.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtModeledDoseTiming <- function(ui) {
  .foceiLinCmtDoseModeled(ui, c("alag", "lag", "rate", "dur"))
}

#' Does a `linCmt()` model assign one of these dosing modifiers?
#' @param ui rxode2 ui
#' @param fns modifier names as the normalized model writes them (`F()` is `f()`)
#' @return logical
#' @noRd
.foceiLinCmtDoseModeled <- function(ui, fns) {
  if (!.foceiUsesLinCmt(ui)) {
    return(FALSE)
  }
  .txt <- tryCatch(rxode2::rxModelVars(ui)$model[["normModel"]], error = function(e) "")
  .re <- paste0("^(", paste(fns, collapse = "|"), ")[(]")
  any(grepl(.re, strsplit(.txt, "\n", fixed = TRUE)[[1]]))
}

#' Does the model have an `ar()` residual?
#'
#' The augmented outer-gradient model does not carry the AR(1) lines, whose
#' lagged residual would also need its own sensitivity chain.
#' `rxode2::rxHasAr()` also finds an `ar()` whose correlation is not an
#' `ar` row of `$iniDf`: a modeled correlation, or a fixed one by the time
#' FOCEi sees the ui.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiUsesAr <- function(ui) {
  isTRUE(rxode2::rxHasAr(ui))
}

#' Does a `linCmt()` model keep the finite-difference inner Hessian?
#'
#' Errors for the full conditional Hessian when the second-order `linCmt()`
#' reads are unavailable or cannot follow the doses.
#' @param ui rxode2 ui
#' @param conditional logical, full conditional Hessian requested
#' @return logical
#' @noRd
.foceiLinCmtKeepsFdHessian <- function(ui, conditional) {
  if (conditional && .foceiLinCmtModeledDoseTiming(ui)) {
    stop(
      "full conditional Hessian does not support linCmt() with a modeled lag, rate or duration; use laplace or agq",
      call. = FALSE
    )
  }
  if (!.foceiLinCmtNoSecondOrder(ui)) {
    return(FALSE)
  }
  if (conditional) {
    stop("full conditional Hessian does not support linCmt(); use laplace or agq", call. = FALSE)
  }
  TRUE
}

#' Say and record that a fit keeps the finite-difference inner Hessian
#' @param ui rxode2 ui (or the fit's environment)
#' @param why the reason
#' @return invisibly, see [.foceiDecline()]
#' @noRd
.foceiLlHess2Decline <- function(ui, why) {
  .foceiDecline(ui, "innerHessian", why, paste0("inner Hessian by finite differences (", why, ")"), fun = .minfo)
}

#' Does this build carry the second-order model of an `ll()` endpoint's exact inner Hessian?
#' @param ui rxode2 ui
#' @return logical: `fast = TRUE`, or `llHess2` of a `fast = FALSE` fit ([.foceiHess2Prepare])
#' @noRd
.foceiWantsLlHess2 <- function(ui) {
  isTRUE(as.logical(rxode2::rxGetControl(ui, "fast", FALSE))) ||
    isTRUE(rxode2::rxGetControl(ui, "llHess2", FALSE))
}

#' Why no second-order model gives the eta Hessian of a fit, whatever its endpoint
#' @param ui rxode2 ui
#' @param control the method's control
#' @return the reason, or `NULL`
#' @noRd
.foceiHess2Why <- function(ui, control) {
  .fd <- .foceiFdHessOptionWhy(control)
  if (!is.null(.fd)) {
    .fd
  } else if (as.integer(control$nAGQ) > 1L) {
    "nAGQ > 1"
  } else if (length(ui$thetaMixIndex) > 0L) {
    "a mixture model"
  } else if (any(grepl("(^|[^A-Za-z0-9_.])(delay|matExp|indLin)\\(", vapply(ui$lstExpr, deparse1, character(1))))) {
    "a delay(), matExp() or indLin() model"
  } else if (.foceiUsesLagVar(ui)) {
    "lag() of a calculated variable"
  }
}

#' `.foceiHess2Why()` for an `ll()` endpoint
#' @param ui rxode2 ui
#' @param control the method's control
#' @param data fit data
#' @return the reason, or `NULL` when the second-order model can give the Hessian
#' @noRd
.foceiLlHess2Why <- function(ui, control, data) {
  if (.nlmixrDataHasCens(data)) {
    return("censored data")
  }
  # (before the shared reasons: a tte() endpoint is written with lag() of a calculated variable)
  if (.nlmixr2estUiHasTte(ui)) {
    return("a tte() endpoint")
  }
  .why <- .foceiHess2Why(ui, control)
  if (is.null(.why) && !.foceiLLGradInScope(ui)) "no second-order model for this model" else .why
}

#' Decide the eta Hessian of a fit from its options and data, and say why it is not the exact one
#'
#' The second-order `linCmt()` reads of the installed packages first: a fit they cannot serve keeps the finite
#' differences (`.foceiFamilyControl()` took its `fast` away for the same reason), and a conditional Hessian that
#' the user asks for has no other route: an error.  Then an `ll()` endpoint under `fast = FALSE`.
#' @param ui rxode2 ui, with the fit's control
#' @param data fit data
#' @return invisibly NULL; sets the internal control `llHess2` when an `ll()` endpoint's second-order model is to
#'   be built
#' @noRd
.foceiHess2Prepare <- function(ui, data) {
  .ctl <- ui$control
  .conditional <- .foceiWantsConditional(.ctl) && !isTRUE(.ctl$detHessFd)
  .ll <- isTRUE(.ctl$needOptimHess)
  if (!(.ll || .conditional) || isTRUE(as.logical(.ctl$fo)) || inherits(.ctl, "impmapControl")) {
    return(invisible(NULL))
  }
  .why <- .foceiLinCmtReadsWhy(ui, data)
  if (!is.null(.why) && .conditional) {
    stop("full conditional Hessian cannot be used: ", .why, "; use laplace or agq", call. = FALSE)
  }
  if (!.ll || isTRUE(as.logical(.ctl$fast))) {
    return(invisible(NULL))
  }
  if (is.null(.why)) {
    .why <- .foceiLlHess2Why(ui, .ctl, data)
  }
  if (!is.null(.why)) {
    .foceiLlHess2Decline(ui, .why)
    return(invisible(NULL))
  }
  rxode2::rxAssignControlValue(ui, "llHess2", TRUE)
  invisible(NULL)
}

#' Is the full conditional Hessian used, in the inner search or in the determinant?
#' @param control the fit's control
#' @return logical
#' @noRd
.foceiWantsConditional <- function(control) {
  identical(control$innerHessian, "conditional") || identical(control$detHessian, "conditional")
}

#' Can the eta-space second-order carry (#1498 phase 2) follow these carry pairs?
#'
#' Not a modeled F or lag on a dose (the carry's jump channels), and the -32 advance steps covariates by locf / nocb
#' only (midpoint reads NA).
#' @param ui rxode2 ui
#' @param pairs `..linCmtCarryPairs`
#' @return logical
#' @noRd
.foceiCarryHasHdEta2 <- function(ui, pairs) {
  all(is.na(pairs$fD) & is.na(pairs$lagD)) &&
    all(.rxFoceiLinCmtCarryInterp(ui, ui$allCovs) %in% c("locf", "nocb"))
}

#' The prediction the exact log-likelihood inner Hessian differentiates twice
#'
#' A lag of the `linCmt()` doses is in `rx_pred_` only when the model is loaded
#' with it: the inner model's own gradient adds the lag term separately, which
#' the second derivatives would miss.
#' @param x list of (ui, exact)
#' @param ll `TRUE` for the log-density of a dnorm/t/cauchy endpoint, `FALSE` for the prediction
#'   itself (a conditional Hessian)
#' @return the symengine prediction, or `NULL` for the `rx_pred_` of the inner model
#' @noRd
.foceiHdEta2Pred <- function(x, ll) {
  .llik <- ll && !.getRxPredLlikOption() && .foceiOuterLlik(x[[1]])
  if (!.llik && !.foceiLinCmtLagServed(x[[1]])) {
    return(NULL)
  }
  .load <- function() get("rx_pred_", .foceiLoadPruneSens(x, linCmtLag = TRUE))
  if (.llik) .foceiWithLlik(.load()) else .load()
}

#' Add the second-order eta expansion ([.foceiAddHdEta2]) to an inner-model symengine env
#' when the fit is a `fast=TRUE` (or `llHess2`) log-likelihood / generalized endpoint, so the inner model
#' carries `d2(logLik)/deta2` (`rx__d2pred_i_j__`) and `calcEtaHessian` assembles the exact
#' inner Hessian analytically instead of a Shi21 finite difference.  No-op otherwise (the
#' ordinary Gaussian / non-fast inner model is unchanged).  Used by both the FOCEi
#' (interaction=1) and FOCE (interaction=0 -- the `ll()`/generalized path) inner builders.
#' @noRd
.foceiMaybeAddHdEta2 <- function(x, .s) {
  .ui <- x[[1]]
  .conditional <- .foceiWantsConditional(.ui$control)
  # linCmt() second-order sensitivities need rxode2's second-order linCmtB()
  # reads and rxode2lincmt's kernel for them (nlmixr2/rxode2lincmt#17); without
  # them rxode2 silently drops those terms (#1103), so the inner Hessian stays
  # the Shi21 finite difference.
  if (.foceiLinCmtKeepsFdHessian(.ui, .conditional)) {
    return(.s)
  }
  .carry <- !is.null(.s$..linCmtCarryPairs)
  # no 2nd-order sensitivities through a lagged variable (#1176)
  if (!.carry && !is.null(.s$..lagEta)) {
    if (.conditional) {
      stop("Conditional inner Hessian does not support lag() of a variable", call. = FALSE)
    }
    return(.s)
  }
  .ll <- (.conditional || .foceiWantsLlHess2(.ui)) && .foceiLLGradInScope(.ui)
  if (.conditional && .ll) {
    stop("Conditional inner Hessian requires Gaussian endpoints", call. = FALSE)
  }
  if (!.conditional && !.ll) {
    return(.s)
  }
  # a conditional Hessian the user asked for has no fallback; default Laplace, which asks for it itself, and an ll()
  # endpoint keep the finite-difference Hessian when the expansion is not supported
  .fallback <- !.conditional || isTRUE(rxode2::rxGetControl(.ui, "detHessFd", FALSE))
  if (.ll) {
    .malert("calculate d2(f)/d(eta) for the analytic log-likelihood inner Hessian")
  }
  .r <- tryCatch(
    if (!.carry) {
      .foceiAddHdEta2(
        .s,
        .conditional,
        pred = .foceiHdEta2Pred(x, .ll),
        fallback = .fallback
      )
    } else if (.foceiCarryHasHdEta2(.ui, .s$..linCmtCarryPairs)) {
      .foceiAddHdEta2Carry(.s, .conditional, .fallback)
    },
    error = function(e) if (.fallback || .carry) NULL else stop(e)
  )
  if (!is.null(.r)) {
    return(.r)
  }
  if (!.fallback) {
    stop("Conditional inner Hessian does not support this sensitivity carry", call. = FALSE)
  }
  .foceiLlHess2Decline(
    .ui,
    paste("no second derivatives", if (.carry) "through the linCmt() sensitivity carry" else "for this model")
  )
  .s
}


#' Is this build emitting the llik-forced endpoint's censoring inputs?
#'
#' True only while `.fixCensRNuLine()` is active for the build in progress:
#' `rxUiGet.nlmModel0` (nlm-family) and `rxUiGet.focei`/`.foce`/`.ebe` set the
#' flag, everything else leaves it off (#992).
#'
#' @param .s symengine environment
#' @return logical
#' @noRd
#' @author Matthew L. Fidler
.foceiCensLlikOn <- function(.s) {
  isTRUE(nlmixr2global$rxCensNuFix) && .getRxPredLlikOption() && exists("rx_pred_f_", envir = .s)
}

#' `rx_pred_f_`/`rx_nu_` output lines for a llik-forced censored endpoint
#'
#' A llik-forced `t()`/`cauchy()`/`dnorm()` endpoint collapses to a scalar
#' log-density in `rx_pred_`, hiding the location and degrees of freedom
#' `censEst.h`'s M2/M3/M4 correction needs (`rx_r_` is already an output
#' column).  Both are suppressed (`~`) intermediates in the generated error
#' lines, so they have to be pulled out of the symengine environment and
#' re-emitted as real lhs -- the same thing `.nlmGetFRLines()` does for
#' nlm-family (#979, #992).
#'
#' @param .s symengine environment
#' @return character vector of `=` assignment lines (possibly empty)
#' @noRd
#' @author Matthew L. Fidler
.foceiCensLlikCols <- function(.s) {
  if (!.foceiCensLlikOn(.s)) {
    return(character(0))
  }
  # `.fixCensRNuLine()` declines some endpoints -- an `ar()` one, whose
  # `rx_rll_` is the marginal rather than the conditional scale -- and leaves
  # rxode2's hardcoded `rx_r_ ~ 0` in place.  Emitting rx_pred_f_ anyway would
  # ARM the C++ side (predFOffset/predROffset both resolve) and hand
  # doCensNormal1() a zero variance for a `dnorm()` endpoint, which has no
  # rx_nu_ to disarm it.  A zero rx_r_ IS the "declined" signal, so honor it.
  .rSym <- get("rx_r_", envir = .s)
  if (paste(.rSym) %in% c("0", "0.0", "-0")) {
    return(character(0))
  }
  .predF <- get("rx_pred_f_", envir = .s)
  .ret <- paste0("rx_pred_f_=", rxode2::rxFromSE(.predF))
  if (exists("rx_nu_", envir = .s)) {
    .nuSym <- get("rx_nu_", envir = .s)
    .ret <- c(.ret, paste0("rx_nu_=", rxode2::rxFromSE(.nuSym)))
  }
  .ret
}

#' Finalize inner rxode2 based on symengine saved info
#'
#' @param .s Symengine/rxode2 object
#' @return Nothing
#' @author Matthew L Fidler
#' @noRd
.rxFinalizeInner <- function(.s, sum.prod = FALSE, optExpression = TRUE, cores = 0L) {
  # .sensEtaOrTheta() already built the matExp-native sensitivity block
  # (#860, ..matExpNative) -- .rxInjectMatExpDdt() would flatten it to an
  # ordinary d/dt() over just the ORIGINAL states, silently dropping the
  # sensitivity compartments already in .s$..ddt.
  .isMatExp <- isTRUE(.s$..matExpNative) || isTRUE(.rxInjectMatExpDdt(.s))
  if (isTRUE(.s$..matExpNative)) {
    # rxSumProdModel()/rxOptExpr() do not know the "indLin(state) <- expr"
    # syntax (a Michaelis-Menten-style matExp() forcing term); both error
    # with "unsupported lhs in optimize expression: indLin(...)".  Neither
    # is needed for correctness (round-off stabilization / CSE are
    # performance optimizations only), so skip them for a matExp-native
    # sensitivity block regardless of the caller's request.
    sum.prod <- FALSE
    optExpression <- FALSE
  }
  .prd <- get("rx_pred_", envir = .s)
  .prd <- paste0("rx_pred_=", rxode2::rxFromSE(.prd))
  .r <- get("rx_r_", envir = .s)
  .r <- paste0("rx_r_=", rxode2::rxFromSE(.r))
  .yj <- paste(get("rx_yj_", envir = .s))
  .yj <- paste0("rx_yj_~", rxode2::rxFromSE(.yj))
  .lambda <- paste(get("rx_lambda_", envir = .s))
  .lambda <- paste0("rx_lambda_~", rxode2::rxFromSE(.lambda))
  .hi <- paste(get("rx_hi_", envir = .s))
  .hi <- paste0("rx_hi_~", rxode2::rxFromSE(.hi))
  .low <- paste(get("rx_low_", envir = .s))
  .low <- paste0("rx_low_~", rxode2::rxFromSE(.low))
  .ddt <- .s$..ddt
  if (is.null(.ddt)) {
    .ddt <- character(0)
  }
  .lhs <- .s$..lhs
  if (is.null(.lhs)) {
    .lhs <- character(0)
  }
  # matExp-native sensitivities (#860): the original k_from_to/k_from_output
  # rate constants now live INSIDE ..ddt's matExp() block instead; keeping
  # them here too would define them twice.
  .lhs <- .rxDropMatExpNativeLhs(.lhs, .s)
  .sens <- .s$..sens
  if (is.null(.sens)) {
    .sens <- character(0)
  }
  .adjLhs <- character(0)
  # Only matExp() models need the model LHS here: it defines the k_from_to rate
  # constants that the materialized d/dt() lines reference.  For ordinary models
  # the d/dt()/sensitivity equations are self-contained, so the LHS is omitted.
  # The LHS is emitted as suppressed assignments ('~' not '=') so it does not add
  # output columns -- extra output columns shift the column layout the FOCEi C++
  # reads and corrupt the inner objective.
  .preLhs <- if (.isMatExp) sub("^([^=]+)=", "\\1~", .lhs) else character(0)
  # Variables referenced by lag()/history functions (eg the AR(1) residual and
  # its time) cannot be inlined -- lag() needs them as real lhs so the previous
  # record's value is stored.  Emit their definitions ahead of rx_pred_ (they
  # reference the structural prediction, which precedes them).  These add output
  # columns, so rx_pred_ is no longer lhs[0]; the FOCEi C++ locates rx_pred_ by
  # name (op_focei.predOffset) and offsets its reads.
  .lagDefs <- character(0)
  if (!is.null(.s$..laggedVars) && length(.s$..laggedVars) > 0L && !is.null(.s$..lhs)) {
    .lagDefs <- .s$..lhs[.foceiIsLagDef(.s$..lhs, .s$..laggedVars)]
  }
  # AR(1) exact eta-gradient: structural-prediction eta-sensitivities lag()-
  # referenced by the corrected HdEta lines; emit them (real lhs) ahead of
  # rx_pred_ so the FOCEi column block stays contiguous.
  .arEtaSens <- .s$..arEtaSens
  if (is.null(.arEtaSens)) {
    .arEtaSens <- character(0)
  }
  # Combined eta+theta sensitivity columns (#958): computed against THIS
  # env (whose union .rxSens defined the rx__sens_<state>_BY_THETA_j___
  # symbols) with the impmap chain rule, and APPENDED after the FOCEi
  # eta block -- likInner0 reads predOffset+k arithmetically, so the
  # block through rx__sens_rx_r__BY_ETA_<neta>___ must stay untouched;
  # the theta consumers resolve their offsets by name.
  .combTheta <- character(0)
  if (!is.null(.s$..combThetaIdx)) {
    .stV <- .rxode2stateOdeNoOutput(.s)
    .idxAll <- .s$..combThetaIdx
    .idxStruct <- .s$..combThetaStruct
    .combDf <- vapply(
      .idxAll,
      function(j) {
        paste0(
          "rx__sens_rx_pred__BY_THETA_",
          j,
          "___=",
          .impmapChainRule(.s, "rx_pred_", j, .stV, .idxStruct)
        )
      },
      character(1)
    )
    .combDv <- vapply(
      .idxAll,
      function(j) {
        paste0(
          "rx__sens_rx_r__BY_THETA_",
          j,
          "___=",
          .impmapChainRule(.s, "rx_r_", j, .stV, .idxStruct)
        )
      },
      character(1)
    )
    .combDl <- character(0)
    .lambdaSym <- get("rx_lambda_", envir = .s)
    if (inherits(.lambdaSym, "Basic")) {
      .dl <- vapply(
        .idxAll,
        function(j) {
          .impmapChainRule(
            .s,
            "rx_lambda_",
            j,
            .stV,
            .idxStruct
          )
        },
        character(1)
      )
      if (any(!(.dl %in% c("0", "0.0", "-0")))) {
        .combDl <- paste0(
          "rx__sens_rx_lambda__BY_THETA_",
          .idxAll,
          "___=",
          .dl
        )
      }
    }
    .combTheta <- c(.combDf, .combDv, .combDl)
  }
  # M2/M3/M4 censoring inputs for a llik-forced t()/cauchy()/dnorm() endpoint
  # (#992).  rx_pred_ is the scalar log-density, so the location/scale/degrees
  # of freedom censEst.h needs are invisible; expose them as real lhs.  rx_r_
  # (and its eta sensitivities) are already part of the FOCEi block, so only
  # rx_pred_f_, rx_nu_ and d(rx_pred_f_)/d(eta) are added -- APPENDED AFTER the
  # block (like .combTheta) because likInner0 reads predOffset+k arithmetically
  # through rx__sens_rx_r__BY_ETA_<neta>___; inner.cpp resolves these by name.
  .censCols <- c(.foceiCensLlikCols(.s), .s$..predFEtaSens, .s$..censREta)
  .s$..inner <- paste(
    c(
      .preLhs,
      .ddt,
      .sens,
      ## DDE non-constant delay() pre-history: base past(state,tau)<-expr + the
      ## per-sensitivity-compartment histories (after every d/dt so the referenced
      ## states/sens compartments are defined).
      .s$..pastLines,
      .yj,
      .lambda,
      .hi,
      .low,
      .s$..linCmtDoseW,
      .lagDefs,
      .s$..lagSens,
      .arEtaSens,
      attr(.s$..linCmtCarryPairs, "carryCovInterval")$copies,
      .prd,
      .s$..HdEta,
      .r,
      .s$..REta,
      .combTheta,
      .censCols,
      .adjLhs,
      .s$..stateInfo["statef"],
      .s$..stateInfo["dvid"],
      ""
    ),
    collapse = "\n"
  )
  # Exact log-likelihood inner Hessian (fast=TRUE generalized endpoint): a SEPARATE
  # compiled model `..innerHess2` = the inner model plus the 2nd-order eta state-
  # sensitivity ODEs (`..sens2`, riding with the 1st-order `.sens`) and the 2nd-order
  # prediction lhs (`..HdEta2`, rx__d2pred_i_j__, APPENDED LAST so its columns follow the
  # FOCEi block).  The cheap 1st-order `..inner` above drives the n1qn1 Newton; calcEtaHessian
  # re-solves `..innerHess2` per subject at eta* for the exact Hessian.  NULL (no 2nd-order
  # model) unless `.foceiMaybeAddHdEta2` populated `..sens2`/`..HdEta2`.
  if (!is.null(.s$..HdEta2)) {
    .s$..innerHess2 <- paste(
      c(
        .preLhs,
        .ddt,
        .sens,
        .s$..sens2,
        .s$..pastLines,
        .yj,
        .lambda,
        .hi,
        .low,
        .s$..linCmtDoseW,
        .lagDefs,
        .s$..lagSens,
        .arEtaSens,
        attr(.s$..linCmtCarryPairs, "carryCovInterval")$copies,
        .prd,
        .s$..HdEta,
        .r,
        .s$..REta,
        .adjLhs,
        .s$..HdEta2,
        .s$..RdEta2,
        .s$..stateInfo["statef"],
        .s$..stateInfo["dvid"],
        ""
      ),
      collapse = "\n"
    )
  }
  .s$..innerOeta <- paste(c(
    .preLhs,
    .ddt,
    .sens,
    ## DDE non-constant delay() pre-history: base past(state,tau)<-expr + the
    ## per-sensitivity-compartment histories (after every d/dt so the referenced
    ## states/sens compartments are defined).
    .s$..pastLines,
    .yj,
    .lambda,
    .hi,
    .low,
    .s$..linCmtDoseW,
    .lagDefs,
    .s$..lagSens,
    .arEtaSens,
    attr(.s$..linCmtCarryPairs, "carryCovInterval")$copies,
    .prd,
    .s$..HdEta,
    .r,
    .s$..REta,
    .adjLhs,
    paste0("rx__ETA", seq_len(.s$..maxEta), "=ETA[", seq_len(.s$..maxEta), "]"),
    .s$..stateInfo["statef"],
    .s$..stateInfo["dvid"],
    ""
  ))
  # Only nlmixr2extra's linearize() reads innerOeta, so it is optimized on
  # demand by rxUiGet.foceiInnerOeta() rather than on every build (#1321).
  attr(.s$..innerOeta, "nlmixr2estOptimize") <- c(sumProd = sum.prod, optExpression = optExpression)
  if (sum.prod) {
    .malert("stabilizing round off errors in inner problem...")
    .s$..inner <- rxode2::rxSumProdModel(.s$..inner)
    if (!is.null(.s$..innerHess2)) {
      .s$..innerHess2 <- rxode2::rxSumProdModel(.s$..innerHess2)
    }
    .msuccess("done")
  }
  if (optExpression) {
    .s$..inner <- rxode2::rxOptExpr(
      .s$..inner,
      ifelse(.getRxPredLlikOption(), "inner llik model", "inner model"),
      parallel = cores
    )
    if (!is.null(.s$..innerHess2)) {
      suppressMessages(.s$..innerHess2 <- rxode2::rxOptExpr(.s$..innerHess2, "inner Hessian model", parallel = cores))
    }
  }
}

#' Start the shared text of a set of eta-derivative expressions (the closed-form llik route only)
#'
#' The derivatives of a closed-form log-density repeat the same large sub-expressions in every line; written one by
#' one (`rxode2::rxFromSE()`) the text is many times the size it needs, and every later pass over it (`rxOptExpr()`,
#' the parser, the C compile) pays for that.  A line holds a token, replaced by `.foceiShareDone()` once all the
#' expressions are known, written on one graph with their common sub-expressions as temporaries.
#' @param prefix prefix of the temporaries
#' @return an environment, or `NULL` outside the llik route or when rxode2 lacks `.rxSeShare()`
#' @noRd
.foceiShareNew <- function(prefix) {
  if (!.getRxPredLlikOption() || !.rxHasSeShare()) {
    return(NULL)
  }
  .st <- new.env(parent = emptyenv())
  .st$ex <- list()
  .st$prefix <- prefix
  .st
}

#' Does the installed rxode2 write expressions on one shared graph (`.rxSeShare()`)?
#' @noRd
.rxHasSeShare <- function() {
  exists(".rxSeShare", envir = asNamespace("rxode2"), inherits = FALSE)
}

#' The text of one derivative: its token on the shared route, else `.foceiLagTxt()`
#' @noRd
.foceiShareTok <- function(st, d, lag, dfe) {
  if (is.null(st)) {
    return(.foceiLagTxt(lag, d, dfe))
  }
  st$ex[[length(st$ex) + 1L]] <- d
  sprintf("@@ES%d@@", length(st$ex))
}

#' Replace the tokens of `.foceiShareTok()` by the shared text; the temporaries' lines come first
#' @noRd
.foceiShareDone <- function(st, lines) {
  if (is.null(st) || !length(st$ex)) {
    return(lines)
  }
  .m <- regmatches(lines, regexec("@@ES([0-9]+)@@", lines))
  .id <- suppressWarnings(as.integer(vapply(.m, function(.x) if (length(.x)) .x[2L] else NA_character_, "")))
  .has <- !is.na(.id)
  if (!any(.has)) {
    return(lines)
  }
  .sh <- get(".rxSeShare", envir = asNamespace("rxode2"))(st$ex[.id[.has]], st$prefix)
  lines[.has] <- vapply(
    seq_along(.sh$text),
    function(.i) sub(sprintf("@@ES%d@@", .id[.has][.i]), .sh$text[.i], lines[.has][.i], fixed = TRUE),
    ""
  )
  c(.sh$defs, lines)
}

#' Generate the `rx__sens_rx_r__BY_ETA_n___` (d(R)/d(eta)) model lines
#'
#' The FOCEi eta-epsilon interaction term needs these; FOCE does not (it does
#' not differentiate R), but a censored llik-forced endpoint does either way --
#' `dCensT1()`/`dCensNormal1()` take both d(f)/d(eta) and d(R)/d(eta), and for a
#' `prop()`/`pow()` error R moves with eta.  Shared so the FOCE build can emit
#' them (appended after its block, located by name) without duplicating the
#' linCmt() moving-boundary correction below.
#'
#' @param .s symengine environment carrying the eta sensitivities
#' @return character vector of `rx__sens_rx_r__BY_ETA_n___=` lines
#' @noRd
#' @author Matthew L. Fidler
.foceiREtaLines <- function(.s) {
  .stateVars <- .rxode2stateOdeNoOutput(.s)
  .grd <- rxode2::rxExpandFEta_(.stateVars, .s$..maxEta, FALSE)
  if (rxode2::.useUtf()) {
    .malert("calculate \u2202(R\u00B2)/\u2202(\u03B7)")
  } else {
    .malert("calculate d(R^2)/d(eta)")
  }
  # linCmt() alag()/f() moving-boundary correction (#920): rx_r_ embeds
  # rx_pred_'s linCmtB() call directly (fully substituted, not a reference to
  # the rx_pred_ symbol), so its own d(rx_r_)/d(eta) misses the same term;
  # chain it through via .rxFoceiLinCmtEventChain() -- computed BEFORE the
  # apply loop below and folded into each affected row's expression so it
  # goes through the SAME single rxFromSE() call as the base term.  rxFromSE()
  # of a Basic holding a linCmtB() call poisons the env's next get()/[[ read
  # (same hazard documented on .rxPastFromEnv() in rxode2's R/dde.R), so a
  # SEPARATE rxFromSE() call after the loop (once its rxFromSE() calls have
  # already run) errors on the poisoned env with "user function '[[' requires
  # 0 arguments" when rendering the cached extra terms.
  # Chained through the linCmt() call itself (which rx_r_ embeds), not
  # through rx_pred_: for an ll()/generalized endpoint rx_pred_ is a
  # log-density around that call, which rx_r_ does not contain.
  .linCmtExtraPredR <- .s$..linCmtExtraPred
  .linCmtExtraR <- .rxFoceiLinCmtEventChain(
    get("rx_r_", envir = .s),
    if (is.null(attr(.linCmtExtraPredR, "call"))) get("rx_pred_", envir = .s) else attr(.linCmtExtraPredR, "call"),
    if (is.null(attr(.linCmtExtraPredR, "callExtra"))) .linCmtExtraPredR else attr(.linCmtExtraPredR, "callExtra")
  )
  # linCmt() sensitivity carry (3b.3): rx_r_ embeds rx_pred_'s linCmtB()
  # call by value, so its naive d(rx_r_)/d(eta) rows inherit the same
  # uncarried terms.  For a carry-eligible eta whose ONLY path into rx_r_
  # is through the prediction, the row is rebuilt as
  # d(rx_r_)/d(pred) * rx__sens_rx_pred__BY_<eta>___ (the already-corrected
  # pred sensitivity emitted above -- ..HdEta lines precede ..REta lines in
  # the assembled model).  Basic-level work here; rendering happens inside
  # the loop (same rxFromSE poisoning hazard documented above).
  .carryR <- NULL
  .carrySubR <- NULL
  if (!is.null(.s$..linCmtCarryPairs)) {
    .carryPh <- symengine::S("rx__linCmtCarryPh__")
    .carrySubR <- symengine::subs(
      get("rx_r_", envir = .s),
      get("rx_pred_", envir = .s),
      .carryPh
    )
    .carryR <- symengine::D(.carrySubR, .carryPh)
    if (paste(.carryR) %in% c("0", "0.0")) {
      .carryR <- NULL
    } else {
      .carryR <- symengine::subs(
        .carryR,
        .carryPh,
        get("rx_pred_", envir = .s)
      )
    }
  }
  rxode2::rxProgress(dim(.grd)[1])
  .stopped <- FALSE
  on.exit({
    if (!.stopped) .nmProgressClose()
  })
  .lag <- .s$..lagEta
  .shr <- if (is.null(.lag)) .foceiShareNew("rx_expr_r")
  .ret <- apply(.grd, 1, function(x) {
    .l <- x["calc"]
    if (is.null(.lag)) {
      .l <- eval(parse(text = .l))
    } else {
      .l <- .lag$dfe(get("rx_r_", envir = .s), sub("^.*_BY_(ETA_[0-9]+_)__$", "\\1", x["dfe"]))
    }
    if (!is.null(.linCmtExtraR)) {
      .p <- sub("^.*_BY_(ETA_[0-9]+)___$", "\\1_", x["dfe"])
      if (!is.null(.linCmtExtraR[[.p]])) .l <- .l + .linCmtExtraR[[.p]]
    }
    .ret <- paste0(x["dfe"], "=", .foceiShareTok(.shr, .l, .lag, x["dfe"]))
    if (!is.null(.carryR)) {
      .p <- sub("^.*_BY_(ETA_[0-9]+)___$", "\\1_", x["dfe"])
      .w <- which(.s$..linCmtCarryPairs$eta == .p)
      .carried <- paste0(rxode2::rxFromSE(.carryR), ")*rx__sens_rx_pred__BY_", .p, "__")
      if (length(.w) == 1L && !is.null(.lag)) {
        # d(R)/d(pred) * the carried d(pred)/d(eta), plus the rest with pred
        # held fixed, which a lagged variable can reach (#1176)
        .rest <- symengine::subs(
          .lag$dfe(.carrySubR, .p),
          .carryPh,
          get("rx_pred_", envir = .s)
        )
        .ret <- paste0(x["dfe"], "=(", .carried, "+(", .lag$txt(.rest, .p), ")")
      } else if (
        # substitute only when the eta's ONLY route into rx_r_ is through the
        # prediction (a direct eta dependence, pred held fixed, keeps the
        # status quo row -- bias to false)
        length(.w) == 1L &&
          paste(symengine::D(.carrySubR, symengine::S(.p))) %in% c("0", "0.0")
      ) {
        .ret <- paste0(x["dfe"], "=(", .carried)
      }
    }
    rxode2::rxTick()
    .ret
  })
  rxode2::rxProgressStop()
  .stopped <- TRUE
  .foceiShareDone(.shr, .ret)
}

#' @export
rxUiGet.foceiEnv <- function(x, ...) {
  .s <- rxUiGet.foceiHdEta(x, ...)
  .s$..REta <- .foceiREtaLines(.s)
  # fast=TRUE generalized (ll()) endpoint: add the second-order eta expansion.  The exact
  # d2(logLik)/deta2 (rx__d2pred_i_j__) is compiled into a SEPARATE model (..innerHess2),
  # which calcEtaHessian re-solves per subject at eta* to assemble the EXACT inner Hessian
  # analytically (H = Omega^-1 - sum d2), instead of the Shi21 finite difference.  Gated so
  # the ordinary inner model is untouched; the model cache keys on `fast`
  # (rxUiGet.foceiModelDigest) so a fast and a non-fast fit get distinct model bundles.
  .s <- .foceiMaybeAddHdEta2(x, .s)
  .sumProd <- rxode2::rxGetControl(x[[1]], "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(x[[1]], "optExpression", TRUE)
  .cores <- .optExprCores(x[[1]])
  .rxFinalizeInner(.s, .sumProd, .optExpression, .cores)
  .rxFinalizePred(.s, .sumProd, .optExpression, .cores)
  .s$..outer <- NULL
  .s
}
# attr(rxUiGet.foceiEnv, "desc") <- "Get the focei environment"
attr(rxUiGet.foceiEnv, "rstudio") <- emptyenv()

#' @export
rxUiGet.foceEnv <- function(x, ...) {
  .s <- rxUiGet.foceiHdEta(x, ...)
  .s$..REta <- NULL
  # A censored llik-forced endpoint still needs d(R)/d(eta) -- for a
  # prop()/pow() error R moves with eta, and dCensT1()/dCensNormal1() take it
  # (#992).  Emitted at the END of the inner model (.rxFinalizeInner) and read
  # by name, so FOCE's own column layout is untouched.
  .s$..censREta <- if (.foceiCensLlikOn(.s)) {
    .foceiREtaLines(.s)
  } else {
    character(0)
  }
  .s <- .foceiMaybeAddHdEta2(x, .s) # ll()/generalized (interaction=0) fast fits route through foce
  ## FOCE leaves rx_r_ untouched (a clean single-linCmt inner model with correct
  ## d(f)/d(eta)) for both `foce` modes; the choice of R happens at runtime in C++
  ## (likInner0), not by rewriting the model here.  `foce = "nonmem"` freezes R at
  ## the eta=0 population value (getPopR); `foce = "foce+"` keeps the live rx_r_ at
  ## the current eta.  This replaces the old `rxRepR0_` symbolic freeze, which only
  ## zeroed EXPLICIT etas -- it left ODE model states live in R and injected a
  ## second linCmt call that corrupted the gradients.
  .sumProd <- rxode2::rxGetControl(x[[1]], "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(x[[1]], "optExpression", TRUE)
  .cores <- .optExprCores(x[[1]])
  .rxFinalizeInner(.s, .sumProd, .optExpression, .cores)
  .rxFinalizePred(.s, .sumProd, .optExpression, .cores)
  .s$..outer <- NULL
  .s
}
# attr(rxUiGet.foceEnv, "desc") <- "Get the foce environment"
attr(rxUiGet.foceEnv, "rstudio") <- emptyenv()


#' @export
rxUiGet.getEBEEnv <- function(x, ...) {
  .s <- rxUiGet.loadPrune(x, ...)
  .s$..inner <- NULL
  .s$..innerOeta <- NULL
  .s$..outer <- NULL
  .sumProd <- rxode2::rxGetControl(x[[1]], "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(x[[1]], "optExpression", TRUE)
  .rxFinalizePred(.s, .sumProd, .optExpression, .optExprCores(x[[1]]))
  .s
}
# attr(rxUiGet.getEBEEnv, "desc") <- "Get the EBE environment"
attr(rxUiGet.getEBEEnv, "rstudio") <- emptyenv()

#' May the inner model and the adjoint gradient's model be ONE compiled model?
#'
#' An `adjointGrad` FOCE/FOCEi fit solves the same first-order system (the states and their eta tangents) twice: the
#' inner model for the objective, and the adjoint model for the gradient's recorded forward solve.  With this on the
#' inner model is not compiled alone: the adjoint model carries the inner model's statements
#' (`.foceiUnifyBody()`) and is registered in both slots.
#' @param ui model UI
#' @param eventSens event-sensitivity mode the inner model is built with
#' @return `TRUE` when the inner model is built after the adjoint model
#' @noRd
.foceiUnifyInnerOn <- function(ui, eventSens) {
  isTRUE(getOption("nlmixr2est.adjointUnifyInner", TRUE)) &&
    identical(eventSens, "jump") &&
    isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE)) &&
    isTRUE(rxode2::rxGetControl(ui, "fast", FALSE))
}

#' Is the bundle's inner model the adjoint model itself?
#'
#' @param model the focei model bundle
#' @return logical(1)
#' @noRd
.foceiInnerIsAdjoint <- function(model) {
  .lib <- function(m) rxode2::rxModelVars(m)$trans[["lib.name"]]
  isTRUE(model$outerMeta$innerUnified) && identical(.lib(model$inner), .lib(model$outer))
}

#' Does the unified model keep the inner model's output layout?
#'
#' The inner solves read the eta derivatives of `rx_pred_` and `rx_r_` at fixed offsets, so the inner outputs must
#' be one run in the inner model's order.
#' @param unified the compiled unified model
#' @param innerMv `rxModelVars()` of the inner model
#' @return logical(1)
#' @noRd
.foceiUnifyLhsOk <- function(unified, innerMv) {
  .w <- match(innerMv$lhs, rxode2::rxModelVars(unified)$lhs)
  !anyNA(.w) && all(diff(.w) == 1L)
}

.toRx <- function(x, msg, eventSens = "fd", role = NULL, ui = NULL) {
  if (is.null(x)) {
    return(NULL)
  }
  .malert(msg)
  ## eventSens="jump" attaches rxode2's analytic event ("jump") sensitivity
  ## information to the model so the dosing-parameter (alag/F/rate/dur/...)
  ## sensitivities are computed analytically rather than by finite differences.
  ## Passed only for models that carry the sensitivity equations (the inner
  ## model); "fd" everywhere else preserves the legacy behavior.
  ## rxode2 USED to name the .c/.so from the parsed model text alone, so two builds
  ## of one text whose event-sensitivity code differed shared one .so and the later
  ## build silently won for both; it now folds that code into its own cache key
  ## (nlmixr2/rxode2#1171, rxode2 >= 5.1.6 -- see .nlmixr2estRxode2()), so the
  ## variants separate upstream.  What still has to be carried by hand is the mode
  ## itself: it is not recoverable from a compiled model, and the focei bundle is
  ## cached as model TEXT, so .nlmixr2estRxode2() tags the model and
  ## .foceiModelCacheInflate() replays the tag.
  .txt <- paste(nlmixr2global$toRxParam, x, nlmixr2global$toRxDvidCmt)
  # an adjointGrad fit's models are long straight-line code: -O1 compiles faster and the fit runs as fast as at the
  # default -O3 (as the outer models do; debug info stays)
  if (!is.null(ui) && !identical(role, "rxInner") && isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    .oO <- options(rxode2.compile.O = getOption("rxode2.compile.O", "1"))
    on.exit(options(.oO), add = TRUE)
  }
  .ret <- .nlmixr2estRxode2(.txt, role, eventSens = eventSens, ui = ui)
  .msuccess("done")
  .ret
}

.nullInt <- function(x) {
  if (rxode2::rxIs(x, "integer") || rxode2::rxIs(x, "numeric")) {
    as.integer(x)
  } else {
    integer(0)
  }
}

#' @export
rxUiGet.predDfFocei <- function(x, ...) {
  .ui <- x[[1]]
  if (exists(".predDfFocei", envir = .ui)) {
    get(".predDfFocei", envir = .ui)
  } else {
    .predDf <- .ui$predDf
    if (all(.predDf$distribution == "norm")) {
      assign(".predDfFocei", .predDf, envir = .ui)
      .predDf
    } else {
      .w <- which(.predDf$distribution == "norm")
      if (length(.w) > 0) {
        .predDf$distribution[.w] <- "dnorm"
      }
      assign(".predDfFocei", .predDf, envir = .ui)
      .predDf
    }
  }
}
attr(rxUiGet.predDfFocei, "rstudio") <- NA


.rxFinalizePred <- function(.s, sum.prod = FALSE, optExpression = TRUE, cores = 0L) {
  # see .rxFinalizeInner(): do not re-flatten a matExp-native ..ddt (#860)
  .isMatExp <- isTRUE(.s$..matExpNative) || isTRUE(.rxInjectMatExpDdt(.s))
  if (isTRUE(.s$..matExpNative)) {
    # see .rxFinalizeInner(): rxSumProdModel()/rxOptExpr() do not support
    # "indLin(state) <- expr" (Michaelis-Menten forcing)
    sum.prod <- FALSE
    optExpression <- FALSE
  }
  .prd <- get("rx_pred_", envir = .s)
  .prd <- paste0("rx_pred_=", rxode2::rxFromSE(.prd))
  .r <- get("rx_r_", envir = .s)
  .r <- paste0("rx_r_=", rxode2::rxFromSE(.r))
  .yj <- paste(get("rx_yj_", envir = .s))
  .yj <- paste0("rx_yj_~", rxode2::rxFromSE(.yj))
  .lambda <- paste(get("rx_lambda_", envir = .s))
  .lambda <- paste0("rx_lambda_~", rxode2::rxFromSE(.lambda))
  .hi <- paste(get("rx_hi_", envir = .s))
  .hi <- paste0("rx_hi_~", rxode2::rxFromSE(.hi))
  .low <- paste(get("rx_low_", envir = .s))
  .low <- paste0("rx_low_~", rxode2::rxFromSE(.low))
  .lhs0 <- .s$..lhs0
  if (is.null(.lhs0)) {
    .lhs0 <- ""
  }
  .lhs <- .s$..lhs
  if (is.null(.lhs)) {
    .lhs <- ""
  }
  # matExp-native sensitivities (#860): see .rxFinalizeInner()
  .lhs <- .rxDropMatExpNativeLhs(.lhs, .s)
  .ddt <- .s$..ddt
  if (is.null(.ddt)) {
    .ddt <- ""
  }
  # For matExp() models the model LHS defines the k_from_to rate constants that
  # the materialized d/dt() lines reference, so the LHS must precede the d/dt().
  # It is emitted suppressed ('~' not '=') so it does not add output columns.
  # Other models keep the LHS after the prediction (some error-model LHS depend
  # on rx_pred_).
  # variables referenced inside lag()/history functions must be defined BEFORE
  # rx_pred_ (which references them), unlike the other error-model lhs which may
  # depend on rx_pred_ and stay after it
  .lagDefs <- character(0)
  .restLhs <- .lhs
  if (!.isMatExp && !is.null(.s$..laggedVars) && length(.s$..laggedVars) > 0L) {
    .isLag <- .foceiIsLagDef(.lhs, .s$..laggedVars)
    .lagDefs <- .lhs[.isLag]
    .restLhs <- .lhs[!.isLag]
  }
  .preLhs <- if (.isMatExp) sub("^([^=]+)=", "\\1~", .lhs) else .lagDefs
  .postLhs <- if (.isMatExp) character(0) else .restLhs
  # M2/M3/M4 censoring inputs for a llik-forced endpoint (#992), same as
  # .rxFinalizeInner()'s.  This is the model a POPULATION-ONLY (neta == 0)
  # FOCEi fit registers as its inner model (predOnlyLlik), so without them a
  # no-random-effect t()/cauchy() fit would silently skip the correction.
  # Only the Llik variant is touched -- the plain predOnly model backs the
  # output tables and must keep its column set.
  .censCols <- .foceiCensLlikCols(.s)
  .s$..pred <- paste(
    c(
      .s$..stateInfo["state"],
      .lhs0,
      .preLhs,
      .ddt,
      ## DDE non-constant delay() pre-history (base past(state,tau)<-expr)
      rxode2::.rxPastBaseLinesFromEnv(.s),
      .yj,
      .lambda,
      .hi,
      .low,
      .prd,
      .r,
      .censCols,
      .postLhs,
      .s$..stateInfo["statef"],
      .s$..stateInfo["dvid"],
      "tad=tad()",
      "dosenum=dosenum()",
      ""
    ),
    collapse = "\n"
  )
  .s$..pred.nolhs <- paste(
    c(
      .s$..stateInfo["state"],
      .lhs0,
      .preLhs,
      .ddt,
      ## DDE non-constant delay() pre-history (base past(state,tau)<-expr)
      rxode2::.rxPastBaseLinesFromEnv(.s),
      .yj,
      .lambda,
      .hi,
      .low,
      .prd,
      .r,
      .s$..stateInfo["statef"],
      .s$..stateInfo["dvid"],
      ""
    ),
    collapse = "\n"
  )
  if (sum.prod) {
    .malert("stabilizing round off errors in predictions or EBE model...")
    .s$..pred <- rxode2::rxSumProdModel(.s$..pred)
    .msuccess("done")
  }
  if (optExpression) {
    .s$..pred <- rxode2::rxOptExpr(
      .s$..pred,
      ifelse(.getRxPredLlikOption(), "Llik EBE model", "EBE model"),
      parallel = cores
    )
  }
}

#' Set the prologue (param(), cmt(), mtime(), dvid()) the generated models are written with
#'
#' DV joins the param() of a closed-form log-density build (`nlmixr2global$rxPredLlik`).
#' @param ui rxode2 ui
#' @param s focei environment
#' @return nothing: sets `nlmixr2global$toRxParam` and `nlmixr2global$toRxDvidCmt`
#' @noRd
.foceiRxPrologue <- function(ui, s) {
  .cmt <- ui$foceiCmtPreModel
  # mtime() declarations are re-emitted into every generated model (#919); rxS()
  # keeps only the variable name, so without this the modeled times silently
  # disappear from the inner/pred/outer models and the variable is undefined.
  .cmt <- .addPreModelLines(.cmt, ui$interpLinesStr, .mtimeLinesStr(s))
  .paramStr <- .uiGetThetaEtaParams(ui, TRUE)
  if (.getRxPredLlikOption()) {
    # DV is not an ordinary covariate (rxode2's etTran.cpp excludes any
    # "dv"-named column from covariate matching -- see CLAUDE.md), and a
    # general-likelihood pred expression references it directly (e.g.
    # llikNorm(DV, ...)).  It must be part of THIS param() statement: rxode2
    # only honors the first param() statement in a model
    # (nlmixr2/rxode2#1279) -- a second, later param(...,DV) statement
    # emitted for the pred expression's own DV reference is silently
    # ignored, leaving DV unset (reads as 0) for the entire life of the
    # compiled model.
    .paramStr <- if (grepl("\\(\\s*\\)$", .paramStr)) {
      sub("\\(\\s*\\)$", "(DV)", .paramStr)
    } else {
      sub("\\)$", ", DV)", .paramStr)
    }
  }
  nlmixr2global$toRxParam <-
    paste0(
      .paramStr,
      "\n",
      .cmt,
      "\n"
    )
  nlmixr2global$toRxDvidCmt <- .foceiToCmtLinesAndDvid(ui)
}

#' Build the models of a focei bundle
#'
#' @param ui rxode2 ui
#' @param s focei environment (see `rxUiGet.foceiEnv()`)
#' @param skip models to leave out: any of `"predNoLhs"`, `"predOnly"`,
#'   `"innerHess2"`, `"outer"`.  `"predOnly"` is only left out when the
#'   bundle has an inner model (without one it is the model the fit solves).
#' @param plainOuter `NULL`, or a function that switches the build's settings to the plain (not closed-form) ones and
#'   returns the function that undoes it: the outer-gradient models are built under them (see `.foceiLlikSet()`)
#' @return `foceiModelList`
#' @noRd
.innerInternal <- function(ui, s, skip = character(), plainOuter = NULL) {
  ## Interpolation is carried into the generated models, splitBolus() is not:
  ## these models solve the pre-split $dataSav (see .foceiPreProcessData()).
  .foceiRxPrologue(ui, s)
  if (exists("..maxTheta", s)) {
    .eventTheta <- rep(0L, s$..maxTheta)
  } else {
    .eventTheta <- integer()
  }
  if (exists("..maxEta", s)) {
    .eventEta <- rep(0L, s$..maxEta)
  } else {
    .eventEta <- integer()
  }
  ## Event-sensitivity method.  "jump" enables rxode2's analytic dosing-parameter
  ## (alag/F/rate/dur) sensitivities.
  .eventSens <- rxode2::rxGetControl(ui, "eventSens", "jump")
  .compileEventSens <- .eventSens
  ## `eventEta`/`eventTheta` flag the parameters that enter a dosing expression
  ## (alag/F/rate/dur).  In the legacy "fd" path inner.cpp computes their
  ## sensitivity by finite differences (predOde) because the analytic `rx__sens`
  ## states miss the event jump.  Under "jump" rxode2 fills those `rx__sens`
  ## states analytically, so the analytic gradient is
  ## correct and the finite-difference fallback must be turned OFF -- otherwise
  ## the jump-corrected sensitivity is computed but never used.  Leaving the
  ## flags at zero routes every parameter through the analytic innerOde sensitivity.
  ##
  ## The flags are computed in BOTH modes.  `eventEtaAll` records which etas enter
  ## a dosing expression at all, independent of the mode, so the fit can tell
  ## "this model needs the jump sensitivities" from "this model has no dosing
  ## etas" and refuse to run a jump fit silently without them (#1016).  Only
  ## `eventEta`/`eventTheta` -- the finite-difference switches C++ reads -- are
  ## zeroed under "jump".
  ##
  ## Under "jump" this scan is new work that used to be skipped, so it must not
  ## be able to turn a building model into a failing one: a scan error there
  ## leaves the C++ flags at zero, which is exactly what the guarded code did,
  ## and records eventEtaAll as unknown rather than as "none" (below).  In "fd"
  ## the flags ARE the fallback switches, so an error still propagates.
  .scanErr <- tryCatch(
    {
      for (.v in s$..eventVars) {
        .vars <- as.character(get(.v, envir = s))
        .vars <- rxode2::rxGetModel(paste0("rx_lhs=", rxode2::rxFromSE(.vars)))$params
        for (.v2 in .vars) {
          .reg <- rex::rex(start, "ETA[", capture(any_numbers), "]", end)
          if (regexpr(.reg, .v2) != -1) {
            .num <- as.numeric(sub(.reg, "\\1", .v2))
            .eventEta[.num] <- 1L
          }
          .reg <- rex::rex(start, "THETA[", capture(any_numbers), "]", end)
          if (regexpr(.reg, .v2) != -1) {
            .num <- as.numeric(sub(.reg, "\\1", .v2))
            .eventTheta[.num] <- 1L
          }
        }
      }
      NULL
    },
    error = function(e) e
  )
  .eventEtaAll <- .eventEta
  if (!is.null(.scanErr)) {
    ## The loop only runs when the model HAS dosing modifiers, so an error here
    ## means "this model doses through f()/alag()/rate()/dur() and which etas
    ## reach them could not be resolved" -- NOT "no dosing etas".  Recording it
    ## as zeros would let the fit-time tripwire conclude the jumps do not matter
    ## and stay silent, which is the very thing it exists to prevent, so it is
    ## recorded as unknown instead.
    if (!identical(.eventSens, "jump")) {
      stop(.scanErr)
    }
    .eventEta[] <- 0L
    .eventTheta[] <- 0L
    .eventEtaAll[] <- NA_integer_
  }
  .eventThetaAll <- .eventTheta
  .fd <- .foceiFdParams(s, ui)
  if (identical(.eventSens, "jump")) {
    .eventEta[] <- 0L
    .eventTheta[] <- 0L
    if (.fd$modified) {
      .eventEta[which(.eventEtaAll == 1L)] <- 1L
      .eventTheta[which(.eventThetaAll == 1L)] <- 1L
    }
  }
  ## the parameters of a delay() duration (#1300) or of a dose the model gives: differenced in every mode
  .eventEta[.fd$eta[.fd$eta <= length(.eventEta)]] <- 1L
  .eventTheta[.fd$theta[.fd$theta <= length(.eventTheta)]] <- 1L
  pred.opt <- NULL
  ## Build the inner (sensitivity) model with the requested event-sensitivity
  ## method.  "jump" enables rxode2's analytic dosing-parameter sensitivities.
  .compileInner <- function() {
    .toRx(s$..inner, "compiling inner model...", eventSens = .compileEventSens, role = "rxInner", ui = ui)
  }
  # an adjoint fit compiles ONE model for the objective's inner solves and the gradient's recorded forward solve: the
  # inner model stays text until the adjoint model is built (it then carries the inner model's statements)
  .unifyInner <- is.null(plainOuter) &&
    !("outer" %in% skip) &&
    !is.null(s$..inner) &&
    .foceiUnifyInnerOn(ui, .compileEventSens)
  inner <- if (.unifyInner) {
    .nlmixr2estParamDv(paste(nlmixr2global$toRxParam, s$..inner, nlmixr2global$toRxDvidCmt))
  } else {
    .compileInner()
  }
  ## rxode2 has no jump for an alag() that reads a state, and every eta and theta moves that state: all of them are
  ## finite-differenced.  Only with an rxode2 that sorts again (.foceiRxSortsAgain()): a difference step moves the
  ## dose past other records, so without it the models stay as for any other lag (said by .foceiFamilyReturn())
  .stateLag <- .foceiStateLag(inner)
  .fdWhy <- if (.stateLag && .foceiRxSortsAgain()) {
    .eventEta[] <- 1L
    .eventTheta[] <- 1L
    "an alag() reads a state, so the sensitivities are finite differences"
  } else if (.fd$dose) {
    "the model's own doses depend on parameters or lag, so the sensitivities are finite differences"
  } else if (.modelDoseStateWindow(ui)) {
    "a rate() or dur() reads a state, which the outer and second-order models do not follow"
  }
  ## neither has second-order or outer sensitivities: those models are not built
  if (!is.null(.fdWhy)) {
    skip <- c(skip, "innerHess2", "outer")
    if (.unifyInner) {
      .unifyInner <- FALSE
      inner <- .compileInner()
    }
  }
  .foceiNoteLinCmtCarryN(ui, inner)
  # fast=TRUE ll(): the separate 2nd-order inner model (exact-Hessian re-solve at eta*).
  innerHess2 <- if (!is.null(s$..innerHess2) && !("innerHess2" %in% skip)) {
    .toRx(s$..innerHess2, "compiling inner Hessian model...", eventSens = .compileEventSens, role = "rxHess2", ui = ui)
  } else {
    NULL
  }
  # a symmetric layout the dose jumps cannot address would give a wrong Hessian without a message
  if (!is.null(innerHess2) && .foceiAnalyticDosed(s) && .foceiAnalyticSymOk(s) && !.foceiSymGuardOk(innerHess2)) {
    stop("rxode2 cannot address the dose jumps of the inner Hessian model's symmetric layout", call. = FALSE)
  }
  innerOeta <- s$..innerOeta
  if (!is.null(innerOeta)) {
    # the inner model's own prologue (param(), cmt(), mtime()) and endpoint
    # lines, added after rxOptExpr() by rxUiGet.foceiInnerOeta()
    attr(innerOeta, "nlmixr2estWrap") <- c(nlmixr2global$toRxParam, nlmixr2global$toRxDvidCmt)
  }
  .sumProd <- rxode2::rxGetControl(ui, "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(ui, "optExpression", TRUE)
  if (isTRUE(s$..matExpNative)) {
    # see .rxFinalizeInner(): rxSumProdModel()/rxOptExpr() do not support
    # "indLin(state) <- expr" (Michaelis-Menten forcing), and s$..pred.nolhs
    # carries the same matExp-native ..ddt block
    .sumProd <- FALSE
    .optExpression <- FALSE
  }
  .predMinusDv <- rxode2::rxGetControl(ui, "predMinusDv", TRUE)
  .skipPredNoLhs <- "predNoLhs" %in% skip
  if (!is.null(inner) && !.skipPredNoLhs) {
    if (.sumProd) {
      .malert("stabilizing round off errors in FD model...")
      s$..pred.nolhs <- rxode2::rxSumProdModel(s$..pred.nolhs)
      .msuccess("done")
    }
    if (.optExpression) {
      s$..pred.nolhs <- rxode2::rxOptExpr(
        s$..pred.nolhs,
        ifelse(.getRxPredLlikOption(), "Llik FD model", "FD model"),
        parallel = .optExprCores(ui)
      )
    }
    s$..pred.nolhs <- paste(
      c(
        paste0("params(", paste(rxode2::rxModelVars(inner)$params, collapse = ","), ")"),
        s$..pred.nolhs
      ),
      collapse = "\n"
    )
    pred.opt <- s$..pred.nolhs
  }
  # For mixture models build predOnly from the pruned model (which preserves the
  # mix() call and therefore gives nMix > 0 in the compiled model).  This lets
  # rxode2 accept per-individual mixest from iCov so that me/mn/mu are correct
  # and IPRED uses the right mixture branch for each subject.
  # NOTE: the *inner* model intentionally keeps the mixest==k symengine form
  # (nMix == 0) because inner.cpp manages mixture selection itself; using mix()
  # there would trigger a double-optimisation conflict.
  .mixProbs <- try(ui$mixProbs, silent = TRUE)
  .hasMix <- !inherits(.mixProbs, "try-error") && length(.mixProbs) > 0L
  .predOnly <- if ("predOnly" %in% skip && !is.null(inner)) {
    NULL
  } else if (.hasMix) {
    # the prologue declares the interpolation, so the pruned text's own
    # declarations go
    .prunedStr <- .dropInterpLines(
      paste(c(.foceiPrune(list(ui)), "tad=tad()", "dosenum=dosenum()", ""), collapse = "\n")
    )
    .toRx(
      .prunedStr,
      role = "rxPredPruned",
      ui = ui,
      ifelse(.getRxPredLlikOption(), "compiling Llik EBE model (mixture)...", "compiling EBE model (mixture)...")
    )
  } else {
    .toRx(
      s$..pred,
      role = "rxPredOnly",
      ui = ui,
      ifelse(.getRxPredLlikOption(), "compiling Llik EBE model...", "compiling EBE model...")
    )
  }
  # The events FD model needs no outer-model result: it is handed to the background compile (rxode2.compile.async)
  # before the outer model's long symbolic build, so its C compile overlaps that work instead of trailing it.
  .predNoLhs <- .toRx(
    pred.opt,
    role = "rxPredNoLhs",
    ui = ui,
    ifelse(.getRxPredLlikOption(), "compiling events Llik FD model...", "compiling events FD model...")
  )
  # Augmented outer-gradient model (fast=TRUE): built here, once, with the compiled
  # rxode2 model at top level (`outer`) so rxUiGet.foceiModel's rxLoad reloads
  # it; the direction metadata travels separately in `outerMeta`.
  # (the parameter order of the model that sizes the solve pool: a model with private trailing parameters, the
  # Laplace adjoint model, declares its shared ones in this order)
  # (a model without etas has no inner model: its table build has nothing to hand over)
  # (every peer model reads its parameters by position from the pool's vector: the pool model declares each one a peer's
  # text reads, so a peer's DV, CMT or covariate is not read past the subject's slice)
  # (cleared on exit too: an interrupted build must not hand this model's order to a later fit)
  on.exit(nlmixr2global$foceiPoolParams <- NULL, add = TRUE)
  nlmixr2global$foceiPoolParams <- .foceiPoolParams(
    if (is.null(innerHess2)) inner else innerHess2,
    inner,
    .predOnly,
    # (a t / cauchy / dnorm endpoint also has the closed-form peers, built after this model: they read DV)
    extra = if (any(ui$predDfFocei$distribution %in% c("t", "cauchy", "dnorm"))) "DV"
  )
  .undoOuter <- if (!is.null(plainOuter)) plainOuter()
  # SAEM's phi1 step reads no outer gradient
  .skipOuter <- "outer" %in% skip || identical(.analyticGradCaller(ui), "saem")
  .innerMv <- if (.unifyInner) rxode2::rxModelVars(inner)
  # (on exit too: an interrupt is not an error, and a later build must not read this model)
  on.exit(nlmixr2global$foceiUnifyInner <- NULL, add = TRUE)
  nlmixr2global$foceiUnifyInner <- .innerMv
  .outerAm <- if (.skipOuter) NULL else tryCatch(rxUiGet.foceiOuter(list(ui)), error = function(e) NULL)
  nlmixr2global$foceiUnifyInner <- NULL
  nlmixr2global$foceiPoolParams <- NULL
  if (.unifyInner) {
    inner <- if (isTRUE(.outerAm$innerUnified) && .foceiUnifyLhsOk(.outerAm$augMod, .innerMv)) {
      .outerAm$augMod
    } else {
      .compileInner()
    }
  }
  # AGQ (nAGQ>1) only: the 1st-order model the nodes solve on, built here so it rides in the
  # disk cache next to `outer` rather than re-paying the symengine+gcc pass each session.
  .nodeAm <- if (.skipOuter) NULL else tryCatch(rxUiGet.foceiOuterNode(list(ui)), error = function(e) NULL)
  # adjointGrad fit that asks for the sweep Hessian: the sweep runs on the forward minimal model of its own
  # (a model that already carries the sweep, the adjoint not derived, serves it)
  .sweepAm <- if (.skipOuter || isTRUE(.outerAm$adjSweepServes)) {
    NULL
  } else {
    tryCatch(.foceiAdjointSweepModel(ui), error = function(e) NULL)
  }
  nlmixr2global$foceiPoolParams <- NULL
  # a fit that reads the exact Hessian (a custom optimizer) and asked for the sweep, whose own model declined: the
  # adjoint model has no full second-order grid, so the fit starts again as the forward fit (main's exact Hessian)
  if (
    !.skipOuter &&
      is.null(.sweepAm) &&
      !is.null(.outerAm[["adj"]]) &&
      !isTRUE(.outerAm$adjSweepServes) &&
      .foceiOuterWantsHessian(ui) &&
      # only a fit that set the option asked for the sweep (a sweep that is on by default is not asked for)
      isTRUE(getOption("nlmixr2est.outerHessianSweep", NULL)) &&
      isTRUE(.foceiHessianSweepPlan(ui)$ask)
  ) {
    .outerAm$adj <- NULL
    .outerAm$adjWhy <- "the sweep Hessian declined, and the adjoint model carries no second-order grid"
  }
  if (!is.null(.undoOuter)) {
    .undoOuter()
  }
  .ret <- list(
    inner = inner,
    innerHess2 = innerHess2,
    innerOeta = innerOeta,
    predOnly = .predOnly,
    extra.pars = s$..extraPars,
    # eventSens MUST be "jump" here, matching rxUiGet.foceiOuter's own build
    # (foceiCovAnalytic.R).  rxode2 keys the generated .c/.so on the model TEXT and
    # name only (rxCompile.character: prefix <- .rxPre(model, modName)) -- NOT on
    # eventSensCode -- so compiling the same sensitivity model once with "jump" and
    # once with "fd" writes BOTH builds to one .so path.  The second overwrites the
    # first, and a model object bound earlier keeps resolving its entry points by
    # name, so it silently executes the other variant: measured as an augmented
    # model that declares 29 lhs whose calc_lhs computes only 4, which drops the
    # analytic gradient for a whole fit.  Event sensitivities stay ON for every
    # sensitivity (inner/outer) model so only one variant per text is ever built.
    outer = if (.skipOuter) {
      NULL
    } else if (is.null(.outerAm)) {
      .toRx(s$..outer, "compiling outer model...", eventSens = "jump", role = "rxOuterFb", ui = ui)
    } else {
      .outerAm$augMod
    },
    # ALL the aug-model metadata except the compiled model itself: the batched
    # solve/assembly needs fDirs/P2r/hasRvar/sigTh/hasTrans/cols/cores too -- a
    # subset breaks the live gradient (E$R/E$aR never filled)
    outerMeta = if (is.null(.outerAm)) NULL else .outerAm[setdiff(names(.outerAm), "augMod")],
    # May the augmented outer model be POOLED (size the shared solve and run
    # through vaeOuterSolve_)?  Data flag only -- consumed by foceiFitCpp_.
    #
    # Multiple endpoints are excluded for MEMORY SAFETY, not for accuracy.
    #
    # Accuracy is fine: evaluating the analytic gradient twice on the SAME fit --
    # once pooled, once through rxode2::rxSolve, so identical thetas and identical
    # best etas with no inner re-optimisation -- gives bit-identical gradients for
    # a two-endpoint model (all 8 components, relative error 0).  So the earlier
    # justification for this exclusion was wrong, and so was the FD comparison it
    # rested on: test-focei-fast-grad.R's ofvAt() refits WITHOUT fast=TRUE, so it
    # references unpooled fits with re-optimised etas against a pooled analytic
    # value, and its flat h=1e-3 divides by 2e-3, amplifying inner-optimisation
    # noise ~500x on a component whose per-subject terms cancel to ~63.
    #
    # Multi-endpoint models DO pool, but only because OdeSwapCmtScope re-bases the
    # CMT covariate per solving model (src/odeSwap.cpp).  Do not lift that and leave
    # this enabled.
    #
    # rxode2 compiles a multi-endpoint model's endpoint switch in USER compartment
    # numbering and emits, per model,
    #     #define _CMT ((fabs(CMT)<=nPhys) ? CMT : CMT - nSens)
    # with nSens the sensitivity count of the model BEING COMPILED (codegen.c).  That
    # is correct for any standalone solve -- npde, cwres, tables -- but a pooled fit
    # translates the event table once, against whichever model sized the pool, and the
    # peers have different nSens (here inner 2, outer 60).  Unre-based, the inner model
    # computed 63 - 2 = 61, matching no endpoint: rx_pred_, rx_r_, d(f)/d(eta) and
    # rx_yj_ all evaluated to 0, the EBEs collapsed to ~0 and yj = 0 silently
    # log-transformed DV.  Measured then: objf -633.7157 / etas 3.1e-08 against
    # fast=FALSE's 262.3697 / 1.548, 2.470.  With the re-base the two agree to 11
    # digits and the multi-endpoint fit gets the analytic gradient.
    # delay() models ARE in scope: focei forces the DDE configuration at the FIT level
    # (the hasDelay block below -- method 0, stiff2 13, dense TRUE), so a delay fit's
    # pool is built that way from the start and nothing needs changing per solve.  The
    # delay-history column map is then built from a pool model that already carries the
    # delays.  test-dde-focei.R covers it.
    outerPoolOk = tryCatch(!is.null(ui$predDf) && nrow(ui$predDf) >= 1L, error = function(e) FALSE),
    # AGQ node model (1st order), NULL for nAGQ<=1.  Same split as outer/outerMeta: model at
    # top level so the rxLoad reloads it, metadata separately.
    outerNode = if (is.null(.nodeAm)) NULL else .nodeAm$augMod,
    outerNodeMeta = if (is.null(.nodeAm)) NULL else .nodeAm[setdiff(names(.nodeAm), "augMod")],
    outerSweep = if (is.null(.sweepAm)) NULL else .sweepAm$augMod,
    outerSweepMeta = if (is.null(.sweepAm)) NULL else .sweepAm[setdiff(names(.sweepAm), "augMod")],
    predNoLhs = .predNoLhs,
    theta = NULL,
    ## warn=.zeroSens,
    pred.minus.dv = .predMinusDv,
    log.thetas = .nullInt(s$..extraTheta[["exp"]]),
    log.etas = .nullInt(s$..extraEta[["exp"]]),
    extraProps = s$..extraTheta,
    eventTheta = .eventTheta,
    eventEta = .eventEta,
    ## which etas enter a dosing expression, regardless of eventSens mode (#1016)
    eventEtaAll = .eventEtaAll,
    ## an alag() reads a state (.foceiStateLag())
    stateLag = .stateLag,
    ## why the model has no second-order and outer models (finite differences, a rate() reading a state), else NULL
    fdWhy = .fdWhy,
    ## an estimated parameter reaches a delay() duration (#1300)
    delayLag = .fd$delay
    ## ,
    ## cache.file=cache.file
  )
  class(.ret) <- "foceiModelList"
  .ret
}

#' Models of the Llik set that a fit never solves
#'
#' The closed-form log-density (Llik) set is built next to the plain one for
#' dnorm / t / cauchy endpoints.  The core solves `innerLlik` and
#' `predNoLhsLlik`; these three are read by no one in a fit, so they are built
#' when asked for (`bundle$predOnlyLlik`, `bundle$innerHess2Llik`,
#' `bundle$outerLlik`) and not before.  `predOnlyLlik` is still built with the
#' bundle when there is no inner model (a population-only fit solves it).
#' @noRd
.foceiLazyLlikNames <- c("predOnlyLlik", "innerHess2Llik", "outerLlik", "outerNodeLlik")

#' Models of the plain set that a fit of a dnorm / t / cauchy endpoint never solves
#'
#' Such a fit solves the closed-form set (`innerLlik`, `predNoLhsLlik`, the second-order and outer models), so
#' the plain `inner`, `predOnly` and `innerOeta` are built when asked for (a table, a fallback), and
#' the bundle carries them as `NULL` until then.
#' @noRd
.foceiLazyPlainNames <- c("inner", "predOnly", "innerOeta")

#' The inner model a bundle's fit takes its facts from (state count, delay, matrix exponential)
#'
#' The plain one, or the closed-form one when the bundle leaves the plain one to be built on request.
#' @param model `foceiModelList`
#' @return rxode2 model or `NULL`
#' @noRd
.foceiModelInner <- function(model) {
  .ret <- .subset2(model, "inner")
  if (is.null(.ret)) .subset2(model, "innerLlik") else .ret
}

#' Does the model list carry a way to build its lazy Llik models?
#' @param kind `"focei"`, `"foce"` or `"ebe"`
#' @param x rxode2 ui wrapped as `rxUiGet` receives it
#' @param plain does the bundle leave the plain models (`.foceiLazyPlainNames`) to be built on request?
#' @return the build recipe, attached as attribute `nlmixr2estLazy`
#' @noRd
.foceiLazySpec <- function(kind, x, plain = FALSE) {
  # a copy of the ui as the build sees it: the fit takes its control (fast, ...) off the ui when it ends
  .ui <- x[[1]]
  if (is.environment(.ui)) {
    .e <- list2env(as.list.environment(.ui, all.names = TRUE), parent = parent.env(.ui))
    attributes(.e) <- attributes(.ui)
    x[[1]] <- .e
  }
  list(kind = kind, x = x, env = new.env(parent = emptyenv()), plain = plain)
}

#' The plain models of a bundle, built on request
#' @param x rxode2 ui wrapped as `rxUiGet` receives it
#' @param envFun function that builds the focei environment
#' @return named list: `inner`, `predOnly`, `innerOeta`
#' @noRd
.foceiPlainSet <- function(x, envFun) {
  .ui <- x[[1]]
  .n <- c("rxPredLlik", "rxArNorm", "rxLlikExplicit", "rxCensNuFix")
  .o <- mget(.n, envir = nlmixr2global, ifnotfound = list(NULL))
  on.exit(list2env(.o, envir = nlmixr2global))
  nlmixr2global$rxPredLlik <- FALSE
  nlmixr2global$rxArNorm <- TRUE
  nlmixr2global$rxCensNuFix <- FALSE
  if (any(.ui$predDfFocei$distribution %in% .foceiLlikClosedDists)) {
    nlmixr2global$rxLlikExplicit <- TRUE
  }
  .s <- envFun(x)
  .ret <- .innerInternal(.ui, .s, skip = c("predNoLhs", "outer", "innerHess2"))
  unclass(.ret)[.foceiLazyPlainNames]
}

#' The lazy sets built last, kept across fits of the same model
#'
#' A repeated fit (its tables ask for the plain set) rebuilds the ui and so the
#' lazy set, and the set is the same for the same model: it is keyed on the bundle's
#' digest (`rxUiGet.foceiModelDigest()`, which carries the model text, the
#' codegen controls and the data facts), the kind and which set it is.  One
#' entry per set; a different key replaces it.
#' @noRd
.foceiLazySetCache <- new.env(parent = emptyenv())

# (the caller is not in the digest: a SAEM phi1 build leaves the outer models out)
.foceiLazySetKey <- function(spec) {
  paste(rxUiGet.foceiModelDigest(spec$x), spec$kind, .analyticGradCaller(spec$x[[1]]), sep = "|")
}

#' Did the build give every model a fit solves?  A set missing one (a build that failed, or one that leaves the
#' outer models out) is not kept, so the next request builds it again
#' @noRd
.foceiLazySetComplete <- function(set, ui, plain) {
  .names <- if (plain) {
    c("inner", "predOnly")
  } else {
    c("predOnlyLlik", "outerLlik", if (as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) > 1L) "outerNodeLlik")
  }
  all(vapply(set[.names], inherits, logical(1), what = "rxode2"))
}

#' Can a kept lazy set still be solved?  `FALSE` when a dll is gone and cannot be rebuilt
#' @noRd
.foceiLazySetLoads <- function(set) {
  all(vapply(
    set,
    function(m) {
      !inherits(m, "rxode2") || isTRUE(tryCatch(rxode2::rxLoad(m), error = function(e) FALSE))
    },
    logical(1)
  ))
}

.foceiLazyBuild <- function(spec, name) {
  if (exists(name, envir = spec$env, inherits = FALSE)) {
    return(get(name, envir = spec$env, inherits = FALSE))
  }
  .envFun <- switch(spec$kind, focei = rxUiGet.foceiEnv, foce = rxUiGet.foceEnv, ebe = rxUiGet.getEBEEnv)
  # the bundle already holds predNoLhsLlik; keep only the lazy models, so one build serves every name
  .plain <- name %in% .foceiLazyPlainNames
  .names <- if (.plain) .foceiLazyPlainNames else .foceiLazyLlikNames
  # the set another fit of the same model (a refit at a new theta) already built
  .key <- .foceiLazySetKey(spec)
  .grp <- if (.plain) "plain" else "llik"
  .hit <- .foceiLazySetCache[[.grp]]
  .set <- if (identical(.hit$key, .key) && .foceiLazySetLoads(.hit$set)) .hit$set
  if (is.null(.set)) {
    .set <- if (.plain) {
      .foceiPlainSet(spec$x, .envFun)
    } else {
      .foceiLlikSet(spec$x, .envFun, skip = "predNoLhs")
    }
    if (.foceiLazySetComplete(.set, spec$x[[1]], .plain)) {
      .foceiLazySetCache[[.grp]] <- list(key = .key, set = .set)
    }
  }
  for (.n in .names) {
    assign(.n, .set[[.n]], envir = spec$env)
  }
  get(name, envir = spec$env, inherits = FALSE)
}

#' @export
`$.foceiModelList` <- function(x, name) {
  .ret <- .subset2(x, name, exact = FALSE)
  if (is.null(.ret) && name %in% c(.foceiLazyLlikNames, .foceiLazyPlainNames)) {
    .spec <- attr(x, "nlmixr2estLazy", exact = TRUE)
    if (!is.null(.spec) && (name %in% .foceiLazyLlikNames || isTRUE(.spec$plain))) {
      return(.foceiLazyBuild(.spec, name))
    }
  }
  .ret
}

#' @export
`[[.foceiModelList` <- function(x, i, ..., exact = TRUE) {
  .ret <- .subset2(x, i, exact = exact)
  if (is.null(.ret) && is.character(i) && length(i) == 1L && i %in% c(.foceiLazyLlikNames, .foceiLazyPlainNames)) {
    .spec <- attr(x, "nlmixr2estLazy", exact = TRUE)
    if (!is.null(.spec) && (i %in% .foceiLazyLlikNames || isTRUE(.spec$plain))) {
      return(.foceiLazyBuild(.spec, i))
    }
  }
  .ret
}

#' The closed-form log-density (Llik) set of a focei bundle
#'
#' @param x rxode2 ui wrapped as `rxUiGet` receives it
#' @param envFun function that builds the focei environment
#' @param ... passed to `envFun`
#' @param skip see `.innerInternal()`
#' @param plainOuter build the outer-gradient models (not skipped by `skip`) under the settings of the plain build
#'   rather than the closed-form ones, and give back the whole bundle `.innerInternal()` made (the closed-form models
#'   under the plain names) instead of the models renamed with `Llik`
#' @return named list of compiled models, names suffixed with `Llik`
#' @noRd
.foceiLlikSet <- function(x, envFun, ..., skip = c("predOnly", "innerHess2", "outer"), plainOuter = FALSE) {
  .ui <- x[[1]]
  .o <- list(
    nlmixr2global$rxPredLlik,
    nlmixr2global$rxLlikExplicit,
    nlmixr2global$rxArNorm,
    nlmixr2global$rxCensNuFix
  )
  on.exit({
    nlmixr2global$rxPredLlik <- .o[[1]]
    nlmixr2global$rxLlikExplicit <- .o[[2]]
    nlmixr2global$rxArNorm <- .o[[3]]
    nlmixr2global$rxCensNuFix <- .o[[4]]
  })
  nlmixr2global$rxPredLlik <- TRUE
  # closed-form log-density, as fast = TRUE uses; cheaper than the llik*() C calls
  nlmixr2global$rxLlikExplicit <- TRUE
  nlmixr2global$rxArNorm <- FALSE
  # expose the censoring inputs (a real rx_r_, plus rx_nu_) that the
  # llik-forced endpoint otherwise hides inside its scalar log-density
  # (.fixCensRNuLine, #992)
  nlmixr2global$rxCensNuFix <- TRUE
  .s <- envFun(x, ...)
  .plain <- if (plainOuter) {
    function() {
      .n <- c("rxPredLlik", "rxLlikExplicit", "rxArNorm", "rxCensNuFix", "toRxParam", "toRxDvidCmt")
      .cur <- mget(.n, envir = nlmixr2global, ifnotfound = list(NULL))
      nlmixr2global$rxPredLlik <- .o[[1]]
      nlmixr2global$rxLlikExplicit <- .o[[2]]
      nlmixr2global$rxArNorm <- .o[[3]]
      nlmixr2global$rxCensNuFix <- .o[[4]]
      .foceiRxPrologue(.ui, .s)
      function() list2env(.cur, envir = nlmixr2global)
    }
  }
  .s2 <- .innerInternal(.ui, .s, skip = skip, plainOuter = .plain)
  if (plainOuter) {
    return(.s2)
  }
  .w <- vapply(
    seq_along(.s2),
    function(i) {
      inherits(.s2[[i]], "rxode2")
    },
    logical(1),
    USE.NAMES = FALSE
  )
  .s2 <- .s2[.w]
  names(.s2) <- paste0(names(.s2), "Llik")
  unclass(.s2)
}

#' Shared body of `rxUiGet.focei()`, `rxUiGet.foce()` and `rxUiGet.ebe()`
#'
#' A dnorm, t or cauchy endpoint also gets the closed-form log-density (Llik)
#' set; the core solves its `innerLlik` and `predNoLhsLlik` in place of the plain
#' ones.  The plain `predNoLhs` is never solved when `predNoLhsLlik` exists (only
#' its state count is read, which is the same), so it is not compiled twice: the
#' slot holds the Llik model.
#' @noRd
.foceiModelListBuild <- function(x, envFun, kind, ...) {
  .ui <- x[[1]]
  # For t/cauchy/dnorm, predOnly model
  nlmixr2global$rxPredLlik <- FALSE
  # ar() endpoints emit the whitened residual in Gaussian norm (mean/variance)
  # form so the exact eta-Hessian is used (not the llik path).
  nlmixr2global$rxArNorm <- TRUE
  on.exit({
    nlmixr2global$rxPredLlik <- FALSE
    nlmixr2global$rxArNorm <- FALSE
    nlmixr2global$rxCensNuFix <- FALSE
  })
  .predDf <- .ui$predDfFocei
  if (any(.predDf$distribution %in% .foceiLlikClosedDists)) {
    nlmixr2global$rxLlikExplicit <- TRUE
    on.exit(nlmixr2global$rxLlikExplicit <- FALSE, add = TRUE)
  }
  .llik <- any(.predDf$distribution %in% c("t", "cauchy", "dnorm"))
  # a fit solves the closed-form set alone: the plain models wait until asked for (`.foceiLazyPlainNames`)
  if (.llik && kind != "ebe") {
    .f <- .foceiLlikSet(x, envFun, ..., skip = "predOnly", plainOuter = TRUE)
    if (!is.null(.f$inner) && !is.null(.f$predNoLhs)) {
      .cls <- class(.f)
      .ret <- unclass(.f)
      .l <- c(inner = "innerLlik", predNoLhs = "predNoLhsLlik")
      .ret <- c(.ret, setNames(.ret[names(.l)], .l)[!vapply(.ret[names(.l)], is.null, NA)])
      .ret[.foceiLazyPlainNames] <- list(NULL)
      class(.ret) <- .cls
      attr(.ret, "nlmixr2estLazy") <- .foceiLazySpec(kind, x, plain = TRUE)
      attr(.ret, "nlmixr2estLazyPlain") <- TRUE
      return(.ret)
    }
  }
  .s <- envFun(x, ...)
  .ret <- .innerInternal(.ui, .s, skip = if (.llik) "predNoLhs" else character())
  if (.llik) {
    .s2 <- .foceiLlikSet(x, envFun, ...)
    .cls <- class(.ret)
    if (is.null(.ret$predNoLhs)) {
      if (!is.null(.s2$predNoLhsLlik)) {
        .ret["predNoLhs"] <- list(.s2$predNoLhsLlik)
      } else if (!is.null(.ret$inner)) {
        # no Llik inner model to pair with: build the plain one after all
        .s <- envFun(x, ...)
        .ret <- .innerInternal(.ui, .s)
      }
    }
    .ret <- c(unclass(.ret), .s2)
    class(.ret) <- .cls
    attr(.ret, "nlmixr2estLazy") <- .foceiLazySpec(kind, x)
  }
  .ret
}

#' @export
rxUiGet.focei <- function(x, ...) {
  .foceiModelListBuild(x, rxUiGet.foceiEnv, "focei", ...)
}
# attr(rxUiGet.focei, "desc") <- "Get the FOCEi foceiModelList object"

#' @export
rxUiGet.foce <- function(x, ...) {
  .foceiModelListBuild(x, rxUiGet.foceEnv, "foce", ...)
}
# attr(rxUiGet.foce, "desc") <- "Get the FOCE foceiModelList object"

#' @export
rxUiGet.ebe <- function(x, ...) {
  .foceiModelListBuild(x, rxUiGet.getEBEEnv, "ebe", ...)
}
# attr(rxUiGet.ebe, "desc") <- "Get the EBE foceiModelList object"

#' @export
rxUiGet.foceiModelDigest <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- get("iniDf", .ui)
  .sumProd <- rxode2::rxGetControl(.ui, "sumProd", FALSE)
  .optExpression <- rxode2::rxGetControl(.ui, "optExpression", TRUE)
  .predMinusDv <- rxode2::rxGetControl(.ui, "predMinusDv", TRUE)
  ## eventSens changes the inner model codegen (analytic jump sensitivities) and
  ## the eventEta/eventTheta finite-difference flags, so it must be part of the
  ## cache key -- otherwise a "jump" build would reuse a cached "fd" model.
  .eventSens <- rxode2::rxGetControl(.ui, "eventSens", "jump")
  ## The base ODE method can change the inner model text (stiff df/dy), so it is
  ## part of the cache key; sensMethod is kept in the key as well since it is a
  ## control the build reads.
  .sensMethod <- rxode2::rxGetControl(.ui, "sensMethod", "default")
  .rxMethod <- rxode2::rxGetControl(.ui, "rxControl", rxode2::rxControl())$method
  ## fast=TRUE adds the augmented outer-gradient model (foceiModelList$outer), so it
  ## must key the cache -- else a non-fast build (outer=NULL) would be reused for a
  ## fast fit (foceType too, since foce+ has no outer model).
  ## nAGQ likewise: only nAGQ>1 builds outerNode, so without it a FOCEI fit would cache
  ## outerNode=NULL and a later AGQ fit of the SAME model would silently solve the nodes on
  ## the eta-hat model instead.  Keyed as the boolean -- the node model depends on whether
  ## there are nodes, not how many -- so nAGQ=2 and nAGQ=3 share one build.
  .agqNodes <- as.integer(rxode2::rxGetControl(.ui, "nAGQ", 1L)) > 1L
  .fast <- isTRUE(rxode2::rxGetControl(.ui, "fast", FALSE))
  .foceType <- rxode2::rxGetControl(.ui, "foceType", 0L)
  ## The augmented outer model (foceiModelList$outer) also depends on which covariates
  ## are subject-constant (analytic covariate-coefficient reuse scales those out of the
  ## symbolic sensitivity build) and on the sigma-skip toggle -- both change the outer model
  ## text, so they must key the persisted cache too, else two fits of the same model
  ## whose datasets differ only in covariate-constancy would collide.
  .constCovs <- paste(sort(rxode2::rxGetControl(.ui, "foceiConstCovs", NULL)), collapse = ",")
  ## combined eta+theta sensitivity build (#958) changes the inner model text
  .combSens <- isTRUE(rxode2::rxGetControl(.ui, "combSens", FALSE))
  ## linCmt() sensitivity-carry substitution (3b.3) changes the inner model
  ## text; it depends on the control, on whether the loaded rxode2 has the
  ## carry sentinels and on how many carry columns it has (the pairs past
  ## them keep the standard gradient), so all three key the cache, as do
  ## whether rxode2lincmt takes the eta-carry stride sentinel and how many
  ## directions that carry takes.
  ## covsInterpolation gates the substitution ("linear" skips it), so it must
  ## key the cache too, else a locf build would be reused for a linear fit
  .linCmtCarry <- paste0(
    rxode2::rxGetControl(.ui, "linCmtSensCarry", "auto"),
    ",",
    .rxFoceiLinCmtCarryCapable(),
    ",",
    .rxFoceiLinCmtCarryMaxPairs(),
    ",",
    .foceiEcStrideCapable(),
    ",",
    .foceiEcDirMax(),
    ",",
    paste(rxode2::rxGetControl(.ui, "rxControl", NULL)$covsInterpolation, collapse = ",")
  )
  ## The persisted cache lives in rxode2's user cache directory, so it OUTLIVES
  ## the session (and the installed package) whenever `rxCreateCache()` has been
  ## run.  Any release that changes the generated model text -- #992 gave the
  ## llik-forced t()/cauchy()/dnorm() inner model its rx_pred_f_/rx_nu_
  ## censoring columns, for one -- would otherwise be silently ignored for a
  ## model already in that cache, with no error to show for it.  Key on the
  ## package version so an upgrade rebuilds instead.
  .pkgVersion <- as.character(utils::packageVersion("nlmixr2est"))
  ## Cache FORMAT marker.  Bump whenever a stored bundle gains a field that
  ## changes how it rehydrates, so entries written by an older format are not
  ## reused: the cache can outlive the session (see above), and an entry from
  ## before the event-sensitivity mode was recorded rehydrates every
  ## sensitivity model in "fd" mode -- silently zeroing the dosing-parameter
  ## sensitivities.  Version 2: .foceiModelCacheDeflate() stores eventSens.
  ## Version 3: the bundle gained eventEtaAll (#1016), which a v2 entry lacks.
  ## Version 4: the bundle carries its carry-cap warnings
  ## (attr "carryCapWarnings"), which a v3 entry would never give again.
  ## Version 9: the bundle keeps the compiled model, and the augmented model is
  ## optimized in a single rxOptExpr() pass (unreleased dev bundles used 4-8).
  ## Version 10: innerOeta is stored unoptimized (#1321).
  ## Version 11: delay() duration parameters are finite-differenced (#1300).
  ## Version 12: extended mu-referencing changes the augmented outer model.
  ## Version 13: the ll() outer model carries the 3rd-order eta block (exact dH/dX).
  ## Version 14: a mu-ref theta also occurring elsewhere (e.g. in the residual
  ## model) gets its own sensitivity direction, so the augmented outer model changes.
  ## Version 15: the augmented models declare the inner linCmt() carry states (#1583).
  ## Version 16: the fast gradient's augmented model integrates only the eta x direction second-order rows.
  ## Version 17: the ll() outer model integrates the third-order eta x eta x dir states once per unordered triple.
  ## Version 18: the ll() outer model carries the log-density arguments u instead of the expanded rx_f2_/rx_f3_ lines,
  ## in the symmetric layout; the minimal grid is left to FOCEI / FOCE.
  ## Version 19: dropZeroSens defaults to fast (the pruned inner and outer models are the default).
  ## Version 20: the ll() outer model writes the log-density as a sum over the endpoints, with the endpoints'
  ## predictions as its arguments u, where every endpoint is a state times a state-free factor.
  ## Version 21: the full-grid outer model stores each second-order pair once (symmetric layout).
  ## Version 22: a modeled f()/alag()/rate()/dur() uses the minimal grid (symmetric dose jumps).
  ## Version 23: the adjoint set-up carries the tangent states' dosing modifiers for the translation of the event table.
  ## Version 24: the key carries propZero (zero-variance guard) and the mu-model gate.
  ## Version 25: a log-density with more than five arguments goes through the chain rule too.
  ## Version 26: an mtime() declared after its use is hoisted above it, so the switch moves with it (#2290).
  ## Version 27: the models of a fit with a shared outer model write the constant pi as M_PI (no pi parameter).
  ## Version 28: a linCmt() ll() outer model leaves out the third-order block (dH/dX is differenced).
  ## Version 29: a Laplace fit's Gaussian endpoints keep the zero-variance guard under propZero = "legacy".
  ## Version 31: a bundle without the second-order model says why, and its reason covers the dosing modifiers.
  ## Version 35: the outer model and the exact ll() inner Hessian of a linCmt() model carry the estimated lag.
  ## Version 41: the dose terms beside the linCmt() eta carry; ar() from the residual's own line.
  ## Version 42: the default Laplace finite-difference Hessian and the linCmt() dose directions key the bundle.
  ## Version 43: an adjoint model is kept only for checked dosing modifiers, and the bundle gained stateLag and fdWhy.
  ## Version 45 (44: another open pull request): extended mu-referencing expands inside exponents, so more
  ## thetas reuse an eta's sensitivity states.
  ## Version 48 (46, 47: other open pull requests): dropZeroSens defaults to TRUE for every route.
  .cacheFormat <- 48L
  ## The augmented outer model's sensitivity direction map (which theta reuses an eta's
  ## direction) is decided by code, not by the model text, so it keys the bundle too: a
  ## bundle compiled for another map would serve wrong gradient columns.
  ## Every fast digest carries a marker (none/error too), so none can match a bundle keyed
  ## before the map was.
  .dirMap <- if (.fast) {
    tryCatch(
      {
        .d <- .foceiOuterDirSet(.ui)
        if (is.null(.d)) {
          "dirs:none"
        } else {
          paste0("dirs:", paste(.d$dirs, collapse = ","), ";dirTh:", paste(.d$dirTh, collapse = ","))
        }
      },
      error = function(e) "dirs:error"
    )
  }
  .conditional <- .foceiWantsConditional(.ui$control)
  digest::digest(c(
    if (.conditional) "conditionalInner1",
    # (the default Laplace route may leave the second-order model out, a requested conditional Hessian not)
    if (isTRUE(rxode2::rxGetControl(.ui, "detHessFd", FALSE))) "detHessFd",
    if (.rxFoceiLinCmtDoseDirs()) "linCmtDoseDirs2",
    .ui$predDfFocei$distribution,
    all(is.na(.iniDf$neta1)),
    .combSens,
    .linCmtCarry,
    # rxode2lincmt is versioned apart from rxode2 and gates the 2nd-order build
    .foceiLinCmtSecondOrderOk(.ui),
    .pkgVersion,
    # Compiled bundles must not collide across rxode2 runtimes sharing a cache.
    rxode2::rxVersion(),
    .cacheFormat,
    rxode2::rxGetControl(.ui, "interaction", 1L),
    .iniDf$name,
    .sumProd,
    .optExpression,
    .predMinusDv,
    .eventSens,
    # an alag() that reads a state is differenced only with such an rxode2 (.foceiRxSortsAgain())
    if (.foceiRxSortsAgain()) "rxSortsAgain",
    .sensMethod,
    .rxMethod,
    .fast,
    if (isTRUE(rxode2::rxGetControl(.ui, "llHess2", FALSE))) "llHess2",
    "llikClosedForm3",
    if (.foceiSensPrune(.ui)) "dropZeroSens",
    # the forward outer model text is written shared, and every model's pi as M_PI (different compiled models)
    if (.foceiOuterShare(.ui)) "outerShare",
    # a fit that reads the analytic outer Hessian needs the full second-order grid, a
    # gradient-only fit the minimal one: the two must not share a cached model
    if (.foceiOuterWantsHessian(.ui)) "outerHessianFullGrid",
    .foceType,
    .agqNodes,
    .constCovs,
    # censored data adds the censoring arguments to the ll() outer model
    if (.fast && .foceiLapCensOn(.ui)) "lapCens",
    .foceiSigmaSkip(.ui),
    # extended mu-referencing: the toggle and which thetas are fixed decide the reuse
    .foceiMuRefExt(.ui),
    # the sweep Hessian's decision (whether it was asked for, and why it cannot serve the fit): it
    # decides the outer model's grid and companion (rxUiGet.foceiOuter)
    {
      .plan <- .foceiHessianSweepPlan(.ui)
      # the dose kinds decide whether the companion accepts a parameter-dependent dosing modifier
      c(.plan$ask, .plan$why, if (.plan$ask) .foceiHessianSweepDoses(.ui))
    },
    # the adjoint route builds another outer model, from the data facts
    if (isTRUE(rxode2::rxGetControl(.ui, "adjointGrad", FALSE))) {
      c(
        "adjointGrad",
        unlist(rxode2::rxGetControl(.ui, "adjointDataFacts", NULL)),
        .foceiAdjointDoseCaps(),
        # (one compiled model for the inner solves and the gradient's recorded solve)
        if (.foceiUnifyInnerOn(.ui, .eventSens)) "unifyInner",
        # trust with the sweep Hessian derives no adjoint model (a custom optimizer with the same plan does)
        if (.foceiAdjointSweepOnly(.ui)) "adjSweepOnly"
      )
    },
    .iniDf$ntheta[!is.na(.iniDf$ntheta) & .iniDf$fix],
    rxode2::rxGetControl(.ui, "addProp", getOption("rxode2.addProp", "combined2")),
    # the zero-variance guard (.foceiZeroGuard) is added to the model text unless "legacy"
    # (kept then for the Gaussian endpoints a Laplace fit rewrites)
    paste0("propZero:", rxode2::rxGetControl(.ui, "propZero", "focei")),
    paste0("laplaceGauss:", .laplaceGaussLlik(.ui)),
    # the mu-model family switches the matExp()/indLin() forcing path off
    paste0("muModel:", .foceiIsMuModel(.ui)),
    .dirMap,
    .ui$lstExpr
  ))
}
# attr(rxUiGet.foceiModelDigest, "desc") <- "Get the md5 digest for the focei model"
attr(rxUiGet.foceiModelDigest, "rstudio") <- "hash"

#' @export
rxUiGet.foceiModelCache <- function(x, ...) {
  file.path(
    rxode2::rxTempDir(),
    paste0("focei-", rxUiGet.foceiModelDigest(x, ...), ".rds")
  )
}
# attr(rxUiGet.foceiModelCache, "desc") <- "Get the focei cache file for a model"
attr(rxUiGet.foceiModelCache, "rstudio") <- "file"

#' Cached-model bundle element -> storable form.  Keep the compiled object for
#' fast restoration with rxLoad(); normalized text remains as a backwards-
#' compatible fallback.  Reparsing a large augmented sensitivity model can take
#' minutes even when its shared library is already cached.
#'
#' The event-sensitivity mode is stored alongside both forms.  It is not part of
#' rxNorm()'s output and cannot be read back off normalized text alone -- see
#' .foceiModelCacheInflate().
#' @noRd
.foceiModelCacheDeflate <- function(el) {
  if (inherits(el, "rxode2")) {
    return(structure(
      list(norm = rxode2::rxNorm(el), eventSens = attr(el, "nlmixr2estEventSens"), model = el),
      class = "nlmixr2estFoceiNorm"
    ))
  }
  el
}

#' Storable form -> live model (old-format entries hold rxode2 objects;
#' keep loading those so an existing cache file still works)
#'
#' Rebuilt in the SAME event-sensitivity mode that built it.  Rebuilding a
#' sensitivity model without eventSens="jump" drops rxode2's analytic
#' dosing-parameter (f/alag/rate/dur) sensitivities, and nothing errors: the
#' fit just gets a zero sensitivity for every eta that enters a dosing
#' expression, so those etas never leave their initial value.  Because the
#' cache is written by the FIRST fit of a model in a session and read by every
#' later one, that turned the second and subsequent fits of an f(eta)/alag(eta)
#' model into silently wrong answers (a different objective, and etaF pinned at
#' 0).  An entry cached before the mode was recorded has eventSens NULL, which
#' replays as "not passed" -- the same call the old code made.
#' @noRd
.foceiModelCacheInflate <- function(el) {
  if (inherits(el, "nlmixr2estFoceiNorm")) {
    .es <- el$eventSens
    # a dll that cannot be loaded (or rebuilt) falls through to the text
    if (
      inherits(el$model, "rxode2") &&
        identical(.es, attr(el$model, "nlmixr2estEventSens")) &&
        isTRUE(tryCatch(rxode2::rxLoad(el$model), error = function(e) FALSE))
    ) {
      return(el$model)
    }
    # rxode2() latches suppressMessages() into its C print flag, which would
    # silence the rest of the fit's progress output; restore it for the caller
    on.exit(rxode2::rxSuppressMsg(), add = TRUE)
    .mod <- suppressMessages(suppressWarnings(
      if (is.null(.es)) {
        rxode2::rxode2(el$norm)
      } else {
        rxode2::rxode2(el$norm, eventSens = .es)
      }
    ))
    ## Replay the tag too, so an inflated bundle deflates back to the same
    ## thing; without it a re-deflate would store eventSens = NULL and the
    ## next inflate would drop the mode again (#1016).
    if (!is.null(.es)) {
      attr(.mod, "nlmixr2estEventSens") <- .es
    }
    return(.mod)
  }
  if (inherits(el, "rxode2")) {
    rxode2::rxLoad(el)
    return(el)
  }
  el
}

#' Which bundle builder a ui uses
#' @param ui rxode2 ui
#' @return `"ebe"`, `"focei"` or `"foce"`
#' @noRd
.foceiModelKind <- function(ui) {
  .iniDf <- get("iniDf", ui)
  if (all(is.na(.iniDf$neta1))) {
    "ebe"
  } else if (rxode2::rxGetControl(ui, "interaction", 1L)) {
    "focei"
  } else {
    "foce"
  }
}

#' @export
rxUiGet.foceiModel <- function(x, ...) {
  .cacheFile <- rxUiGet.foceiModelCache(x, ...)
  if (file.exists(.cacheFile)) {
    .ret <- readRDS(.cacheFile)
    # models rebuilt from text compile in the background (rxode2.compile.async)
    .ret[] <- .nlmixr2estWithCompileAsync(
      lapply(.ret, .foceiModelCacheInflate),
      cores = .nlmixr2estCompileCores(x[[1]])
    )
    .foceiNoteLinCmtCarryN(x[[1]], .foceiModelInner(.ret))
    # the Llik models that are built on request
    if (!is.null(.ret$innerLlik)) {
      attr(.ret, "nlmixr2estLazy") <- .foceiLazySpec(
        .foceiModelKind(x[[1]]),
        x,
        plain = isTRUE(attr(.ret, "nlmixr2estLazyPlain", exact = TRUE))
      )
    }
    # the build's carry-cap warnings, which a cached bundle skips
    for (.w in attr(.ret, "carryCapWarnings")) {
      warning(.w, call. = FALSE)
    }
    # and why it has no second-order model
    .why <- attr(.ret, "hess2Why")
    if (!is.null(.why)) {
      .foceiLlHess2Decline(x[[1]], .why)
    }
    # and why the sweep Hessian is not used
    .hs <- attr(.ret, "hsDecline")
    if (!is.null(.hs)) {
      do.call(.foceiHessianSweepSay, c(list(x[[1]]), .hs))
    }
    return(.ret)
  }
  nlmixr2global$carryCapWarnings <- NULL
  nlmixr2global$hsDecline <- NULL
  on.exit(
    {
      nlmixr2global$carryCapWarnings <- NULL
      nlmixr2global$hsDecline <- NULL
    },
    add = TRUE
  )
  .ui <- x[[1]]
  .why <- function() rxode2::rxGetControl(.ui, "declines", list())$innerHessian
  .why0 <- .why()
  # the pred, inner and sensitivity models compile in the background
  # (rxode2.compile.async); all are joined before the bundle is cached
  .ret <- .nlmixr2estWithCompileAsync(
    switch(.foceiModelKind(.ui), ebe = rxUiGet.ebe(x, ...), focei = rxUiGet.focei(x, ...), foce = rxUiGet.foce(x, ...)),
    cores = .nlmixr2estCompileCores(.ui)
  )
  attr(.ret, "carryCapWarnings") <- nlmixr2global$carryCapWarnings
  if (is.null(.why0)) {
    # (a reason given before the build comes from the data or an option, not from the model)
    attr(.ret, "hess2Why") <- .why()
  }
  attr(.ret, "hsDecline") <- nlmixr2global$hsDecline
  .store <- .ret
  attr(.store, "nlmixr2estLazy") <- NULL
  .store[] <- lapply(.store, .foceiModelCacheDeflate)
  saveRDS(.store, .cacheFile)
  .ret
}
# attr(rxUiGet.foceiModel, "desc") <- "Get focei model object"

#' @export
rxUiGet.foceiInnerOeta <- function(x, ...) {
  .m <- rxUiGet.foceiModel(x, ...)
  if (!is.null(.m$innerOetaOpt)) {
    return(.m$innerOetaOpt)
  }
  .oeta <- .m$innerOeta
  if (is.null(.oeta)) {
    return(NULL)
  }
  .opt <- attr(.oeta, "nlmixr2estOptimize")
  .wrap <- attr(.oeta, "nlmixr2estWrap")
  if (.opt[["sumProd"]]) {
    .oeta <- rxode2::rxSumProdModel(.oeta)
  }
  if (.opt[["optExpression"]]) {
    .oeta <- suppressMessages(rxode2::rxOptExpr(
      .oeta,
      ifelse(.getRxPredLlikOption(), "inner llik model", "inner model"),
      parallel = .optExprCores(x[[1]])
    ))
  }
  .oeta <- paste(c(.wrap[1], .oeta, .wrap[2]), collapse = "\n")
  # stored in its own slot (innerOeta keeps the raw text) so later calls
  # and sessions skip the pass
  .cacheFile <- rxUiGet.foceiModelCache(x, ...)
  if (file.exists(.cacheFile)) {
    .store <- readRDS(.cacheFile)
    .store$innerOetaOpt <- .oeta
    saveRDS(.store, .cacheFile)
  }
  .oeta
}
# attr(rxUiGet.foceiInnerOeta, "desc") <- "FOCEi inner model with ETA outputs (for linearize())"
attr(rxUiGet.foceiInnerOeta, "rstudio") <- "innerOeta"

#' @export
rxUiGet.foceiFixed <- function(x, ...) {
  .x <- x[[1]]
  .df <- get("iniDf", .x)
  .dft <- .df[!is.na(.df$ntheta), ]
  .fix <- .dft$fix
  .dft <- .df[is.na(.df$ntheta), ]
  # This vector is consumed POSITIONALLY, aligned with the optimizer's
  # `[theta | omegaTheta]` layout (`foceiSetupTheta_()`, src/inner.cpp).
  # An omega block repeated with `same()` contributes no omega theta of its
  # own -- it reuses its master's -- so its rows must not appear here or
  # every flag after them is off by one.
  .dft <- .dft[.dft$condition == lotri::lotriBaseCondition(.dft$condition), , drop = FALSE]
  c(.fix, .dft$fix)
}
# attr(rxUiGet.foFixed, "desc") <- "focei theta fixed vector"
attr(rxUiGet.foceiFixed, "rstudio") <- c(FALSE, TRUE)

#' @export
rxUiGet.foceiEtaNames <- function(x, ...) {
  .x <- x[[1]]
  .df <- get("iniDf", .x)
  .dft <- .df[is.na(.df$ntheta), ]
  .dft[.dft$neta1 == .dft$neta2, "name"]
}
# attr(rxUiGet.foceiEtaNames, "desc") <- "focei eta names"
attr(rxUiGet.foceiEtaNames, "rstudio") <- c("eta.ka", "eta.cl", "eta.vc")

#' Solve an adjoint (`s`) method with its forward method
#'
#' The adjoint methods (`rk4s`, `dop853s`, `ros43s`, ..., code = forward code
#' + 200) refuse a model with forward sensitivities and no adjoint expansion,
#' such as a fit's inner model.
#'
#' @param rxControl rxControl list
#' @return rxControl, with the (named) forward method when `method` was an
#'   adjoint one
#' @noRd
.rxControlAdjointForward <- function(rxControl) {
  .m <- unname(rxControl$method)
  if (length(.m) != 1L || !is.numeric(.m) || is.na(.m) || .m < 200L) {
    return(rxControl)
  }
  .idx <- rxode2::odeMethodToInt(NULL)
  .w <- match(c(.m, .m - 200L), .idx)
  if (anyNA(.w)) {
    return(rxControl)
  }
  rxControl$method <- .idx[.w[2]]
  rxControl
}

#' Say which method replaced an adjoint method
#'
#' @param from method code requested
#' @param to method code solved with
#' @return nothing, called for the message
#' @noRd
.rxControlAdjointNote <- function(from, to) {
  from <- unname(from)
  to <- unname(to)
  if (length(from) != 1L || length(to) != 1L || !isTRUE(from >= 200L) || isTRUE(from == to)) {
    return(invisible())
  }
  .idx <- rxode2::odeMethodToInt(NULL)
  .nm <- function(x) {
    .n <- names(.idx)[match(x, .idx)]
    if (length(.n) != 1L || is.na(.n)) as.character(x) else .n
  }
  .minfo(sprintf(
    "method='%s' is an adjoint method; this fit solves with method='%s'",
    .nm(from),
    .nm(to)
  ))
  invisible()
}

#' This assigns the tolerances based on a different tolerance for the
#' sensitivity equations
#'
#' It will update and modify the control inside of the UI.
#'
#' It also updates the predNeq that is needed for numeric derivatives
#'
#' @param ui rxode2 UI object
#' @param env focei environment for solving
#' @return Called for side effects
#' @author Matthew L. Fidler
#' @noRd
.foceiOptEnvAssignTol <- function(ui, env) {
  # only the inner (sensitivity) model refuses an adjoint method
  .inner <- .foceiModelInner(env$model)
  .adjFrom <- NULL
  if (!is.null(.inner)) {
    .rxControl0 <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
    .rxControl1 <- .rxControlAdjointForward(.rxControl0)
    if (!identical(.rxControl1$method, .rxControl0$method)) {
      .adjFrom <- .rxControl0$method
      rxode2::rxAssignControlValue(ui, "rxControl", .rxControl1)
    }
  }
  .len <- length(env$model$predNoLhs$state)
  rxode2::rxAssignControlValue(ui, "predNeq", .len)
  if (!is.null(.inner)) {
    .len0 <- length(.inner$state)
    .len2 <- .len0 - .len
    if (.len2 > 0) {
      .env <- nlmixr2global$nlmixrEvalEnv$envir
      if (!is.environment(.env)) {
        .env <- parent.frame(1)
      }
      .rxControl <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
      .rxControl <- rxode2::rxControlUpdateSens(.rxControl, .len2, .len0)
      rxode2::rxAssignControlValue(ui, "rxControl", .rxControl)
    }
  }
  if (
    !is.null(.inner) &&
      isTRUE(rxode2::rxModelVars(.inner)$flags[["hasDelay"]] == 1L)
  ) {
    .rxControl2 <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
    # foceiFitCpp_ bypasses rxSolve()'s hasDelay enforcement; only dense dop853
    # records the delay history
    if (!isTRUE(unname(.rxControl2$method) == 0L) || !isTRUE(.rxControl2$dense)) {
      if (!isTRUE(unname(.rxControl2$method) == 0L)) {
        .rxControl2$method <- 0L
        .rxControl2$stiff2 <- 13L
      }
      .rxControl2$dense <- TRUE
      rxode2::rxAssignControlValue(ui, "rxControl", .rxControl2)
    }
    if (isTRUE(env$model$delayLag)) {
      .rxControl2 <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
      .rxControl2 <- .rxControlDelayLagTol(.rxControl2, rxode2::rxGetControl(ui, "sigdig", NULL))
      rxode2::rxAssignControlValue(ui, "rxControl", .rxControl2)
    }
  }
  if (!is.null(.adjFrom)) {
    .rxControlAdjointNote(.adjFrom, rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())$method)
  }
  # matExp-native sensitivities (#860): foceiFitCpp_ solves through
  # rxode2::rxSolve_() directly, which -- unlike rxSolve.default()'s S3
  # dispatch -- does NOT auto-detect a matExp()/indLin() model and switch
  # method="indLin" for it.  Left at the ordinary-ODE default, a matExp
  # inner model's dydt() is a no-op stub (the primal system is solved by
  # matrix-exponential propagation, not RHS integration): every pooled
  # solve silently free-runs a zero derivative, states never advance past
  # their post-dose values, and the EBE inner Newton optimizer reads a
  # frozen (zero) gradient and never moves eta.
  if (
    !is.null(.inner) &&
      is.list(rxode2::rxModelVars(.inner)$indLin) &&
      length(rxode2::rxModelVars(.inner)$indLin) == 4L
  ) {
    .rxControl3 <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
    if (!isTRUE(unname(.rxControl3$method) == 3L)) {
      .rxControl3$method <- 3L
      rxode2::rxAssignControlValue(ui, "rxControl", .rxControl3)
    }
  } else if (!is.null(.inner)) {
    .indLinOdeCheck(
      rxode2::rxModelVars(.inner),
      rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())$method
    )
  }
}

#' Refuse method="indLin" for an ordinary ODE model
#'
#' rxSolve_() (used directly by the estimation routines) does not convert an
#' ODE model to matExp() form as rxSolve() does, so with method="indLin" every
#' solve fails and the fit returns the failed-solve penalty as its objective.
#'
#' @param mv model variables of the model the estimation solves
#' @param method rxControl method (integer code)
#' @return nothing; errors for an ODE model without matExp()/indLin()
#' @noRd
.indLinOdeCheck <- function(mv, method) {
  if (
    isTRUE(unname(method) == 3L) &&
      !(is.list(mv$indLin) && length(mv$indLin) == 4L) &&
      length(.rxode2stateOdeNoOutput(mv)) > 0L
  ) {
    stop(
      "method='indLin' needs a model written with matExp()/indLin(); ",
      "for an ordinary ODE model use an ODE method (e.g. 'liblsoda')",
      call. = FALSE
    )
  }
}
#' Assign the number of log likelihood items that need to be allocated
#'
#' @param ui rxode2 ui
#' @param env optimization environment
#' @return Nothing called for side effects.  Will update env$rxControl
#'   to have the maximum number of llik items in the model set.
#' @author Matthew L. Fidler
#' @noRd
.foceiOptEnvAssignNllik <- function(ui, env) {
  if (rxode2hasLlik()) {
    .maxLl <- max(vapply(
      seq_along(env$model),
      function(i) {
        .model <- env$model[[i]]
        if (inherits(.model, "rxode2")) {
          rxode2::rxModelVars(.model)$flags["nLlik"]
        } else {
          0L
        }
      },
      integer(1),
      USE.NAMES = FALSE
    ))
    if (.maxLl > 0) {
      .env <- nlmixr2global$nlmixrEvalEnv$envir
      if (!is.environment(.env)) {
        .env <- parent.frame(1)
      }
      .rxControl <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
      .rxControl$nLlikAlloc <- .maxLl
      rxode2::rxAssignControlValue(ui, "rxControl", .rxControl)
    }
  }
}

#' The floored diagonal of `om`: the one omega shape that is always both
#' positive definite and block-decomposable, so every repair can end here.
#'
#' @param om omega matrix
#' @param dn dimnames to carry onto the result
#' @return diagonal matrix
#' @noRd
.foceiFlooredDiagOmega <- function(om, dn = dimnames(om)) {
  .d <- diag(om)
  .pos <- .d[is.finite(.d) & .d > 0]
  .floor <- if (length(.pos) > 0L) max(1e-8, 1e-6 * max(.pos)) else 1e-6
  .d[!is.finite(.d) | .d < .floor] <- .floor
  .ret <- diag(.d, nrow = length(.d))
  dimnames(.ret) <- dn
  .ret
}

#' A nearly singular omega, corrected when the correction is small
#'
#' The "+" rung of FOCEi's covariance step (`covAccept_()`): Schnabel-Eskow's
#' modified Cholesky factorization adds `E` to the diagonal, accepted when every
#' `E` is within `cholAccept`.
#'
#' @param om omega matrix that is not positive definite
#' @param cholAccept largest diagonal correction accepted
#' @return `om + diag(E)`, or `NULL` when it needs a larger correction
#' @noRd
.foceiOmegaNearPd <- function(om, cholAccept) {
  .a <- covAccept_(om, (.Machine$double.eps)^(1 / 3), cholAccept)
  if (!identical(.a$type, "+")) {
    return(NULL)
  }
  .ret <- om
  diag(.ret) <- diag(om) + pmax(.a$E, 0)
  if (inherits(try(chol(.ret), silent = TRUE), "try-error")) {
    return(NULL)
  }
  .ret
}

#' Repair a non-positive-definite omega so post-fit processing can continue
#'
#' `nmNearPD()` itself fails (and errors) on the fully degenerate cases -- an
#' all-zero omega, one holding NaN/Inf, or a negative-definite one -- which is
#' exactly what an over-parameterized fit produces (#923).  Fall back to a
#' floored diagonal there so the fit degrades instead of aborting.
#'
#' @param om omega matrix
#' @return positive-definite matrix with the dimnames of `om`
#' @author Matthew L. Fidler
#' @noRd
.foceiRepairOmega <- function(om) {
  .om <- om
  .bad <- !is.finite(.om)
  .om[.bad] <- 0
  .r <- try(nmNearPD(.om), silent = TRUE)
  if (
    !inherits(.r, "try-error") &&
      !inherits(try(chol(.r), silent = TRUE), "try-error")
  ) {
    dimnames(.r) <- dimnames(om)
    if (any(.bad)) {
      warning("non-finite omega values zeroed for tables", call. = FALSE)
    } else if (inherits(try(chol(.om), silent = TRUE), "try-error")) {
      warning("omega not positive definite; tables use its nearest PD matrix", call. = FALSE)
    }
    return(.r)
  }
  warning("singular omega; used a floored diagonal for tables", call. = FALSE)
  .foceiFlooredDiagOmega(.om, dimnames(om))
}

#' The omegas `.foceiSymInvCholCreate()` tries, in order, each with the note it
#' owes the user.
#'
#' A covariance of exactly 0 INSIDE a correlated block cannot be held at 0 by
#' this parameterization, so it becomes a free parameter starting at ~0 -- the
#' same semantics as a 0 element of a NONMEM $OMEGA BLOCK.  Then `same()`
#' sharing, which can itself be what the call refuses.  Then the floored
#' diagonal, which is always acceptable.
#'
#' @inheritParams .foceiSymInvCholCreate
#' @return list of `list(mat, same, msg)`; a NULL `mat` is a rung that does not
#'   apply
#' @noRd
.foceiSymInvCholRungs <- function(om, same, fallback) {
  .fill <- .omegaFillBlockZeros(om)
  .msg <- paste0("omega block zero cov is estimated: ", .omegaBlockZeroNames(om, .omegaBlockZeros(om)))
  # dropping the sharing changes what is ESTIMATED (the repeated blocks stop
  # mirroring their master), so it is always said out loud
  .dropped <- if (isTRUE(any(same > 0L))) {
    "omega same() sharing dropped to build the inverse"
  }
  .asIs <- list(mat = om, same = same, msg = NULL)
  .filled <- list(mat = .fill, same = same, msg = .msg)
  # rxode2 >= #1365 accepts the unfilled omega but still makes the zero a free
  # cell, so fill first or the returned mat disagrees with the inverse's theta.
  # With same(), only the master blocks are parameterized: a zero confined to a
  # repeat block needs no fill.
  .z <- .omegaBlockZeros(om)
  if (isTRUE(any(same > 0L))) {
    .rep <- which(same > 0L)
    .z <- .z[!(.z[, 1L] %in% .rep & .z[, 2L] %in% .rep), , drop = FALSE]
  }
  .ret <- if (nrow(.z) > 0L) list(.filled, .asIs) else list(.asIs, .filled)
  if (!fallback) {
    return(.ret)
  }
  c(
    .ret,
    list(
      list(mat = .fill, same = NULL, msg = c(.msg, .dropped)),
      list(mat = om, same = NULL, msg = .dropped),
      list(
        mat = .foceiFlooredDiagOmega(om),
        same = NULL,
        msg = c("omega refused; used a floored diagonal instead", .dropped)
      )
    )
  )
}

#' Build the sym-inv-chol env, repairing the omega when the call refuses it
#'
#' `rxSymInvCholCreate()` needs more than positive-definiteness: every
#' correlated block of the omega's zero pattern has to be dense, or its
#' parameter count disagrees with the (dense) cholesky factor it fills from and
#' the theta setter aborts with "theta has to have N elements" (rxode2#1365).
#' That is not something `chol()` can predict, so try the call and fall back
#' through the repairs rather than guessing which one is needed.
#'
#' @param om omega matrix
#' @param diagXform `diagXform` control value
#' @param same `omegaSameMap`, or `NULL`
#' @param warn note a repair; `FALSE` for a repeat build that has already been
#'   reported once
#' @param fallback also try the repairs that CHANGE the omega (dropping
#'   `same()`, the floored diagonal).  `FALSE` keeps only the block-zero fill,
#'   which reproduces the omega to a 1e-10 correlation, and errors otherwise --
#'   for a repeat build that must not silently swap the matrix out.
#' @return list with `rxInv`, the `mat` it was built from, and the `same` map
#'   that survived
#' @noRd
.foceiSymInvCholCreate <- function(om, diagXform, same, warn = TRUE, fallback = TRUE) {
  .try <- function(mat, sameMap) {
    tryCatch(rxode2::rxSymInvCholCreate(mat = mat, diag.xform = diagXform, same = sameMap), error = function(e) NULL)
  }
  for (.rung in .foceiSymInvCholRungs(om, same, fallback)) {
    if (is.null(.rung$mat)) {
      next
    }
    .r <- .try(.rung$mat, .rung$same)
    if (is.null(.r)) {
      next
    }
    if (warn) {
      for (.m in .rung$msg) {
        warning(.m, call. = FALSE)
      }
    }
    return(list(rxInv = .r, mat = .rung$mat, same = .rung$same))
  }
  .nm <- colnames(om)
  if (is.null(.nm)) {
    .nm <- paste0("eta", seq_len(nrow(om)))
  }
  stop("could not build the omega inverse for: ", paste(.nm, collapse = ", "), call. = FALSE)
}

#' The bounds of mixture proportions on the scale they are estimated on
#'
#' A proportion is estimated as `mlogit(p)` but its `ini()` bounds are on the
#' probability.  With two components that is `logit(p)`, so the bounds carry
#' over.  With more, a box on the proportions is not a box on the estimated
#' scale: bounds inside (0, 1) are not applied (`.preProcessBoundedTransform()`
#' warns).
#'
#' @param ui rxode2 UI object
#' @param name theta names
#' @param lower,upper the `ini()` bounds of those thetas
#' @param unused the method or optimizer does not apply them either
#' @return list(lower, upper) on the estimation scale
#' @noRd
.foceiMixBounds <- function(ui, name, lower, upper, unused = FALSE) {
  .mix <- ui$mixProbs
  .w <- which(name %in% .mix)
  .lo <- pmax(lower[.w], 0)
  .up <- pmin(upper[.w], 1)
  if (unused || length(.mix) > 1L) {
    .lo[] <- 0
    .up[] <- 1
  }
  lower[.w] <- stats::qlogis(.lo)
  upper[.w] <- stats::qlogis(.up)
  list(lower = lower, upper = upper)
}

#'  This sets up the initial omega/eta estimates and the boundaries for the whole system
#'
#' @param ui rxode2 UI object
#' @param env focei solving environment
#' @return NoHing, called for side effecs
#' @author Matthew L. Fidler
#' @noRd
.foceiOptEnvSetupBounds <- function(ui, env) {
  .iniDf <- ui$iniDf
  .w <- which(!is.na(.iniDf$ntheta))
  if (length(.w) > 0) {
    .lower <- vapply(
      .w,
      function(i) {
        .low <- .iniDf$lower[i]
        .zeroRep <- rxode2::rxGetControl(ui, "sdLowerFact", 0.001)
        if (.zeroRep <= 0) {
          return(.low)
        }
        if (
          .low <= 0 &&
            .iniDf$err[i] %in%
              c(
                "add",
                "lnorm",
                "logitNorm",
                "probitNorm",
                "prop",
                "propT",
                "propF",
                "pow",
                "powF",
                "powT",
                "ar"
              )
        ) {
          .low <- .iniDf$est[i] * 0.001
        }
        .low
      },
      numeric(1),
      USE.NAMES = FALSE
    )
    .upper <- vapply(
      .w,
      function(i) {
        .up <- .iniDf$upper[i]
        # ar() correlation is [0, 1): keep the optimizer strictly
        # below 1 so the whitened variance R*(1-cor^(2dt)) never
        # hits 0 (cor==1 floors the log term -> spurious spike,
        # collapsing the residual sd).
        if (identical(.iniDf$err[i], "ar") && (is.na(.up) || .up >= 1)) {
          .up <- 1 - 1e-4
        }
        .up
      },
      numeric(1),
      USE.NAMES = FALSE
    )
    # a theta reset and the covariance's boundary check read these bounds too
    .control <- get0("control", envir = ui, inherits = FALSE)
    .est <- get0("est", envir = env, inherits = FALSE)
    .b <- .foceiMixBounds(
      ui,
      .iniDf$name[.w],
      .lower,
      .upper,
      unused = .foUnbounded(.control) || any(c(.est, .control$est) %in% .mixBoundsUnusedEst)
    )
    .lower <- .b$lower
    .upper <- .b$upper
    env$thetaIni <- ui$thetaIniMix
    env$mixIdx <- ui$thetaMixIndex
    env$thetaIni <- setNames(env$thetaIni, paste0("THETA[", seq_along(env$thetaIni), "]"))
  } else {
    .lower <- numeric(0)
    .upper <- numeric(0)
    env$mixIdx <- integer(0)
    env$thetaIni <- setNames(numeric(0), character(0))
  }
  rxode2::rxAssignControlValue(ui, "nfixed", sum(ui$iniDf$fix))
  .mixed <- !is.null(env$etaNames)
  if (.mixed && length(env$etaNames) == 0L) {
    .mixed <- FALSE
  }
  if (!.mixed) {
    rxode2::rxAssignControlValue(ui, "nomega", 0)
    rxode2::rxAssignControlValue(ui, "neta", 0)
    env$xType <- -1
    rxode2::rxAssignControlValue(ui, "ntheta", length(ui$iniDf$lower))
  } else {
    .om0 <- ui$omega
    .diagXform <- rxode2::rxGetControl(ui, "diagXform", "sqrt")
    # A degenerate fit can collapse an uninformative random-effect variance to
    # exactly 0 (e.g. SAEM with very few subjects), leaving a singular omega
    # whose inverse/chol fails when building the sym-inv-chol env and aborts the
    # whole fit at the residual/table step.  Repair the omega in that case so
    # post-fit diagnostics still run; the reported fit omega is left unchanged.
    .repaired <- inherits(try(chol(.om0), silent = TRUE), "try-error")
    if (.repaired) {
      .posthoc <- rxode2::rxGetControl(ui, "maxOuterIterations", 1L) == 0L
      # a nearly singular ini() omega (a rounded NONMEM import) is corrected and
      # the correction reported; another method's estimate is reported as is
      .near <- if (.posthoc && !isTRUE(env$.outputPass)) {
        .foceiOmegaNearPd(.om0, rxode2::rxGetControl(ui, "cholAccept", 1e-3))
      }
      if (!is.null(.near)) {
        warning("omega nearly singular; corrected within cholAccept", call. = FALSE)
        .om0 <- .near
      } else {
        if (.posthoc) {
          # no outer step moves omega, so the fit reports this estimate, not the
          # repair the C++ side would read back (.foceiFamilyReturn())
          env$omegaUnrepaired <- .om0
        }
        .om0 <- .foceiRepairOmega(.om0)
      }
    }
    # `same()` blocks share one set of cholesky parameters with the block
    # they repeat.  A repaired omega is no longer guaranteed to hold
    # identical blocks, so the sharing is dropped along with it; that path
    # only feeds post-fit diagnostics.
    .sameMap <- ui$omegaSameMap
    if (.repaired || length(.sameMap) != dim(.om0)[1]) {
      # a map that does not span the matrix cannot be trusted to name the
      # right rows; estimate the blocks independently rather than mirror
      # the wrong ones
      .sameMap <- NULL
    }
    .symInv <- .foceiSymInvCholCreate(.om0, .diagXform, .sameMap)
    # the repair (if any) has to carry into the bound matrices below, or their
    # theta vectors no longer line up with `env$rxInv`'s row for row
    .om0 <- .symInv$mat
    .sameMap <- .symInv$same
    env$rxInv <- .symInv$rxInv
    env$xType <- env$rxInv$xType
    .om0a <- .om0
    .om0a <- .om0a / rxode2::rxGetControl(ui, "diagOmegaBoundLower", 100)
    .om0b <- .om0
    .om0b <- .om0b * rxode2::rxGetControl(ui, "diagOmegaBoundUpper", 5)
    # both bound matrices are `.om0` times a constant, so repeated blocks
    # stay identical and the same map still applies -- and it must, or the
    # `.omdf` columns below no longer line up row for row
    .om0a <- rxode2::rxSymInvCholCreate(mat = .om0a, diag.xform = .diagXform, same = .sameMap)
    .om0b <- rxode2::rxSymInvCholCreate(mat = .om0b, diag.xform = .diagXform, same = .sameMap)
    .omdf <- data.frame(a = .om0a$theta, m = env$rxInv$theta, b = .om0b$theta, diag = .om0a$theta.diag)
    .omdf$lower <- with(.omdf, ifelse(a > b, b, a))
    .omdf$lower <- with(.omdf, ifelse(lower == m, -Inf, lower))
    .omdf$lower <- with(.omdf, ifelse(!diag, -Inf, lower))
    .omdf$upper <- with(.omdf, ifelse(a < b, b, a))
    .omdf$upper <- with(.omdf, ifelse(upper == m, Inf, upper))
    .omdf$upper <- with(.omdf, ifelse(!diag, Inf, upper))
    rxode2::rxAssignControlValue(ui, "nomega", length(.omdf$lower))
    # the pattern and repeated-block map of the closed-form omega map (src/omegaMap.cpp)
    rxode2::rxAssignControlValue(ui, "omegaPattern", .om0)
    rxode2::rxAssignControlValue(ui, "omegaSame", as.integer(.sameMap))
    # `sum(.omdf$diag)` counts diagonal omega PARAMETERS, which is no longer
    # the number of etas once a `same()` block shares its master's.
    # `op_focei.neta` is checked against the model's eta count, so take it
    # from the matrix instead (identical without `same()`).
    rxode2::rxAssignControlValue(ui, "neta", dim(.om0)[1])
    rxode2::rxAssignControlValue(ui, "ntheta", length(.lower))
    .lower <- c(.lower, .omdf$lower)
    .upper <- c(.upper, .omdf$upper)
  }
  env$lower <- .lower
  env$upper <- .upper
  .etaMat <- rxode2::rxGetControl(ui, "etaMat", NULL)
  if (length(.etaMat) == 1L && is.na(.etaMat)) {
    .etaMat <- NULL
  }
  env$etaMat <- .etaMat
  env
}

#' Guard a derivative-based scaleC to the stable band (foceiControl(scaleCband))
#'
#' A transform-specific scaleC formula (including the linear `1/|init|`) can go
#' singular at ordinary initial estimates -- `1/|init|` blows up for a small
#' covariate coefficient, `log()` is 0 at init 1, `logit` is 0 at the interval
#' midpoint, `factorial`/`gamma` diverge at a digamma zero.  When the value falls
#' outside `[lo, hi]` (or is non-finite / non-positive) it is replaced by the
#' parameter's native magnitude `|init|` (NONMEM7 Appendix K), 1 when init is 0.
#' In-band values are returned unchanged so existing results are preserved.
#' @noRd
.guardScaleC <- function(sc, init, lo = 0.1, hi = 10, mid = FALSE) {
  .inband <- function(v) length(v) == 1L && !is.na(v) && is.finite(v) && v > 0 && v >= lo && v <= hi
  if (.inband(sc)) {
    return(sc)
  } # preferred: the derivative-based formula, in band
  .v <- abs(init)
  if (.inband(.v)) {
    return(.v)
  } # second: the parameter's native magnitude |init|, in band
  # Neither in band.  Bounded transforms (mid=TRUE) have a bounded safe range, so
  # the geometric middle of the band is the safe choice.  Linear / additive and the
  # other structural transforms (mid=FALSE) keep native |init| at any magnitude --
  # |init| is the correct scale for a large-init additive theta (issue #641).
  if (mid) {
    sqrt(lo * hi)
  } else if (.v == 0) {
    1
  } else {
    .v
  }
}
#' Setup the scaleC
#'
#' @param ui rxode2 UI
#' @param env Focei setup environment
#' @return NoHing called for side effects
#' @author Matthew L. Fidler
#' @noRd
.foceiOptEnvSetupScaleC <- function(ui, env) {
  .controlScaleC <- rxode2::rxGetControl(ui, "scaleC", NULL)
  .scBand <- rxode2::rxGetControl(ui, "scaleCband", c(0.1, 10))
  .scLo <- .scBand[1]
  .scHi <- .scBand[2]
  .scLinear <- rxode2::rxGetControl(ui, "scaleLinear", "inverse")
  .len <- length(env$lower)
  if (is.null(.controlScaleC)) {
    .scaleC <- rep(NA_real_, .len)
  } else {
    .scaleC <- as.double(.controlScaleC)
  }
  .lenC <- length(.scaleC)
  if (.len > .lenC) {
    .scaleC <- c(.scaleC, rep(NA_real_, .len - .lenC))
  } else if (.len < .lenC) {
    .scaleC <- .scaleC[seq_len(.len)]
    warning(
      "'scaleC' control option has more options than estimated population parameters, please check",
      call. = FALSE
    )
  }

  .ini <- ui$iniDf
  .ini <- .ini[!is.na(.ini$err), c("est", "err", "ntheta")]
  for (.i in seq_along(.ini$err)) {
    if (is.na(.scaleC[.ini$ntheta[.i]])) {
      if (any(.ini$err[.i] == c("boxCox", "yeoJohnson", "pow2", "tbs", "tbsYj"))) {
        .scaleC[.ini$ntheta[.i]] <- 1
      } else if (identical(.ini$err[.i], "ar")) {
        # ar() correlation gets its own (tuned) scaleC factor of the initial
        # estimate -- finer than the 0.5 used for sd-like residual parameters
        # (0.4 gave the closest cor recovery / best objf on the AR(1) test).
        .scaleC[.ini$ntheta[.i]] <- getOption("rxode2.arScaleCFact", 0.4) * abs(.ini$est[.i])
      } else if (any(.ini$err[.i] == c("prop", "add", "norm", "dnorm", "logn", "dlogn", "lnorm", "dlnorm"))) {
        .scaleC[.ini$ntheta[.i]] <- 0.5 * abs(.ini$est[.i])
      }
    }
  }
  .muRefCurEval <- ui$muRefCurEval
  .ini <- ui$iniDf
  for (.i in seq_along(.muRefCurEval$parameter)) {
    .curEval <- .muRefCurEval$curEval[.i]
    .par <- .muRefCurEval$parameter[.i]
    .w <- which(.ini$name == .par)
    if (length(.w) == 1) {
      if (!is.na(.ini$ntheta[.w])) {
        .j <- .ini$ntheta[.w]
        if (is.na(.scaleC[.j])) {
          # These have similar deriavtes on a log scale.
          if (.curEval == "exp") {
            # Hence D(S("log(exp(x))"}, "x")
            .scaleC[.j] <- 1 # log scaled
          } else if (.curEval == "factorial") {
            # 1/D(log(factorial(x)), x) = 1/digamma(x+1).  NOT abs(): digamma(x+1) is
            # negative for x < ~0.462, giving a wrong-signed (unstable) scaling that
            # must fall back to |init| -- the guard's v > 0 check catches it.
            .scaleC[.j] <- 1 / digamma(.ini$est[.j] + 1)
          } else if (.curEval == "gamma" || .curEval == "lgammafn") {
            # 1/D(log(gamma(x)), x) = 1/digamma(x).  NOT abs(): digamma(x) is negative
            # for x < ~1.462, a wrong-signed scaling that must fall back to |init|.
            # rxode2 reports gamma() as curEval "lgammafn".
            .scaleC[.j] <- 1 / digamma(.ini$est[.j])
          } else if (.curEval == "log") {
            # 1/D(log(log(x)), x)
            .scaleC[.j] <- log(abs(.ini$est[.j])) * abs(.ini$est[.j])
          } else if (.curEval == "logit") {
            # 1/D(log(logit(x, a, b)))
            .a <- .muRefCurEval$low[.i]
            .b <- .muRefCurEval$hi[.i]
            .x <- .ini$est[.j]
            .scaleC[.j] <- -1.0 *
              (-.a + .x)^2 *
              (-1.0 + 1.0 * (-.a + .b) / (-.a + .x)) *
              log(abs(-1.0 + 1.0 * (-.a + .b) / (-.a + .x))) /
              (-.a + .b)
          } else if (.curEval == "expit") {
            # 1/D(log(expit(x, a, b)))
            .a <- .muRefCurEval$low[.i]
            .b <- .muRefCurEval$hi[.i]
            .x <- .ini$est[.j]
            .scaleC[.j] <- 1.0 * exp(.x) * (1.0 + exp(-.x))^2 * (.a + 1.0 * (-.a + .b) / (1.0 + exp(-.x))) / (-.a + .b)
          } else if (.curEval == "probitInv") {
            .a <- .muRefCurEval$low[.i]
            .b <- .muRefCurEval$hi[.i]
            .x <- .ini$est[.j]
            .scaleC[.j] <- 1.4142135623731 *
              exp(0.5 * .x^2) *
              sqrt(pi) *
              (.a + 0.5 * (-.a + .b) * (1.0 + rxode2::erf(0.707106781186547 * .x))) /
              (-.a + .b)
          } else if (.curEval == "probit") {
            .a <- .muRefCurEval$low[.i]
            .b <- .muRefCurEval$hi[.i]
            .x <- .ini$est[.j]
            erfinvF <- function(y) {
              if (abs(y) > 1) {
                return(NA_real_)
              }
              sqrt(qchisq(abs(y), 1) / 2) * sign(y)
            }
            .scaleC[.j] <- sqrt(2) *
              (-.a + .b) *
              erfinvF(-1 + 2 * (-.a + .x) / (-.a + .b)) /
              sqrt(pi) /
              2 *
              exp(((erfinvF(-1 + 2 * (-.a + .x) / (-.a + .b)))^2))
          }
          # Per-transform guard: each transform's derivative-based scaleC is valid
          # over its OWN range, so it is guarded to a band tailored to that
          # transform and only its singular / bad region falls back to |init|.  A
          # single global band would wrongly clip transforms whose healthy range
          # differs (e.g. logit is legitimately small, expit legitimately large).
          if (!is.na(.scaleC[.j])) {
            # A bounded transform's derivative-based scaleC factors as N * M, where
            # N is a PER-PARAMETER natural scale built from this parameter's OWN
            # distance to the low AND high bound (not the composite width hi-low),
            # and M is a bounds-INVARIANT factor that goes singular in the
            # transform's bad region.  Guarding scaleC to N * [lo, hi] therefore
            # applies the SAME dimensionless M-band at every bound: logit(x,0,1) and
            # logit(x,1,100) are guarded identically at equal fractional position,
            # and a wide interval keeps its healthy (large) scaleC instead of being
            # clipped by a fixed band.
            #  * logit()/probit(): the parameter LIVES in (low, hi); its local scale
            #    is the harmonic distance to the two bounds N=(x-low)(hi-x)/(hi-low)
            #    (small near EITHER bound), and M is the log-odds, singular (-> 0) at
            #    the midpoint.
            #  * expit()/probitInv(): an UNBOUNDED parameter maps into (low, hi);
            #    N = E/(hi-low) with E the transformed value, and M = 1/(s(1-s)),
            #    singular (-> large) at saturation.
            .lo <- .muRefCurEval$low[.i]
            .hi <- .muRefCurEval$hi[.i]
            .x <- .ini$est[.j]
            .wd <- .hi - .lo
            .N <- NA_real_
            .frac <- NULL
            if (.curEval %in% c("logit", "probit")) {
              .N <- (.x - .lo) * (.hi - .x) / .wd
              .frac <- c(4e-4, 40) # excludes the midpoint (M -> 0)
            } else if (.curEval %in% c("expit", "probitInv")) {
              .E <- if (.curEval == "expit") {
                .lo + .wd / (1 + exp(-.x))
              } else {
                .lo + 0.5 * .wd * (1 + rxode2::erf(.x / sqrt(2)))
              }
              .N <- .E / .wd
              .frac <- c(1, 100) # excludes saturation (M -> large)
            }
            if (!is.null(.frac) && isTRUE(.N > 0)) {
              .band <- .N * .frac
            } else {
              # non-bounded transforms keep their own fixed bands (M is already
              # dimensionless for them); a degenerate N (<= 0) falls through here too
              .band <- switch(
                .curEval,
                "exp" = c(0, Inf), # always 1; never guarded
                "log" = c(0.1, 10), # excludes init <= 1 (scaleC <= 0) and the large tail
                "factorial" = c(0.1, 10), # excludes the digamma-zero pole (-> Inf)
                "gamma" = c(0.1, 10),
                "lgammafn" = c(0.1, 10), # rxode2 reports gamma() as "lgammafn"
                c(.scLo, .scHi)
              ) # fallback: the linear scaleCband
            }
            # midpoint / saturation fallback only for bounded transforms
            .mid <- .curEval %in% c("logit", "probit", "expit", "probitInv")
            .scaleC[.j] <- .guardScaleC(.scaleC[.j], .x, .band[1], .band[2], mid = .mid)
          }
          # Additive / linear thetas are set below to the derivative-based
          # 1/|init|, guarded to the linear scaleCband.
        }
      }
    }
  }
  # Any estimated theta still without a scaleC is a linear (additive / unbounded)
  # parameter: derivative-based 1/|init|, guarded to scaleCband so an extreme init
  # falls back to native |init|.  A theta that started at 0 has no |init| to scale
  # by (its zeroTheta nudge is not a magnitude), so it takes the typical magnitude
  # .preProcessZeroTheta recorded (#1228).  This is the only guard: FOCEi's C++
  # side uses every value given here as it is.  foceiControl(scaleLinear="abs")
  # uses |init| instead (#1320).
  .thetaIni <- ui$iniDf[!is.na(ui$iniDf$ntheta), , drop = FALSE]
  .zero <- nlmixr2global$nlmixr2EstEnv$zeroThetaScale
  .zeroIdx <- integer(0)
  .nLinear <- 0L
  .mixProbs <- tryCatch(ui$mixProbs, error = function(e) character(0))
  for (.k in seq_len(nrow(.thetaIni))) {
    .nt <- .thetaIni$ntheta[.k]
    if (.nt <= length(.scaleC) && is.na(.scaleC[.nt]) && !.thetaIni$fix[.k]) {
      .init <- .thetaIni$est[.k]
      .z <- which(.zero$name == .thetaIni$name[.k] & .zero$est == .init)
      if (length(.z) == 1L) {
        .scaleC[.nt] <- .zero$scale[.z]
        .zeroIdx <- c(.zeroIdx, as.integer(.nt))
        next
      }
      # a mixture proportion is estimated as a log-odds, not linearly
      .isMix <- .thetaIni$name[.k] %in% .mixProbs
      if (identical(.scLinear, "abs")) {
        # log-odds take the exp() thetas' 1
        .scaleC[.nt] <- if (.isMix || .init == 0) 1 else abs(.init)
        .nLinear <- .nLinear + !.isMix
        next
      }
      .raw <- if (.init == 0) Inf else 1 / abs(.init)
      .scaleC[.nt] <- .guardScaleC(.raw, .init, .scLo, .scHi)
      .nLinear <- .nLinear + !.isMix
    }
  }
  env$scaleC <- .scaleC
  # estimated thetas scaled by the linear rule (not the zero-theta one)
  env$nLinearTheta <- .nLinear
  # thetas (1-based) whose start the C++ outer setup may move by one Newton step
  env$zeroThetaIdx <- .zeroIdx
}

#' The FOCEi scaleC of the estimated thetas, in theta order
#'
#' @param ui rxode2 UI
#' @param nls when `TRUE`, leave out the residual-error parameters, which are
#'   not nls parameters
#' @return one scaleC per estimated theta that is kept
#' @noRd
.uiScaleCtheta <- function(ui, nls = FALSE) {
  .th <- ui$iniDf[!is.na(ui$iniDf$ntheta), , drop = FALSE]
  .th <- .th[order(.th$ntheta), , drop = FALSE]
  .env <- new.env(parent = emptyenv())
  .env$lower <- .th$lower
  .foceiOptEnvSetupScaleC(ui, .env)
  .keep <- !.th$fix
  if (nls) {
    .keep <- .keep & !(.th$err %in% c("add", "prop", "pow", "ar"))
  }
  .env$scaleC[.th$ntheta[.keep]]
}

#' @export
rxUiGet.scaleCtheta <- function(x, ...) {
  .uiScaleCtheta(x[[1]])
}
attr(rxUiGet.scaleCtheta, "rstudio") <- c(1.0, NA_real_)

#' @export
rxUiGet.scaleCnls <- function(x, ...) {
  .uiScaleCtheta(x[[1]], nls = TRUE)
}
attr(rxUiGet.scaleCnls, "rstudio") <- c(1.0, NA_real_)

# focei.mu.ref
# eta# and the corresponding theta number

#' @export
rxUiGet.foceiMuRefVector <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .muRefDataFrame <- .ui$muRefDataFrame
  # a theta or eta also used elsewhere cannot take the theta-reset mean shift
  if (is.data.frame(.muRefDataFrame)) {
    .muRefDataFrame <- .muRefDataFrame[!(.muRefDataFrame$theta %in% .muRefSharedMu(.ui)), , drop = FALSE]
  }
  .w <- which(!is.na(.iniDf$ntheta))
  .i2 <- .iniDf[-.w, ]
  if (length(.i2$name) > 0) {
    .i2 <- .i2[.i2$neta1 == .i2$neta2, ]
    .i2 <- .i2[order(.i2$neta1), ]
    vapply(
      seq_along(.i2$neta1),
      function(i) {
        if (.i2$fix[i]) {
          return(-1L)
        }
        .name <- .i2$name[i]
        .w <- which(.muRefDataFrame$eta == .name)
        if (length(.w) != 1) {
          return(-1L)
        }
        .name <- .muRefDataFrame$theta[.w]
        .w <- which(.iniDf$name == .name)
        if (length(.w) != 1) {
          return(-1L)
        }
        if (.iniDf$fix[.w]) {
          return(-1L)
        }
        # `ntheta` is normally an integer column, but a programmatically rebuilt model
        # (e.g. the VAE injecting covariate-coefficient thetas via ini()) can leave it a
        # double; coerce so the vapply(..., integer(1)) contract holds.
        as.integer(.iniDf$ntheta[.w]) - 1L
      },
      integer(1)
    )
  } else {
    integer(0)
  }
}
# attr(rxUiGet.foceiMuRefVector, "desc") <- "focei mu ref vector"
attr(rxUiGet.foceiMuRefVector, "rstudio") <- c(0L, -1L)

# focei.mu.cov.eta
# For the mu-referenced FOCEI family (mfocei/ifocei/...): a 0/1 flag per
# eta, same length/ordering as foceiMuRefVector, marking which etas are
# mu-ref-covariate-eligible (see .muRefClassify()) and therefore must be
# protected from FOCEI's internal eta-drift reset mechanisms in src/inner.cpp
# (they are only ever updated by the restart-loop's linear-model step).
# rxUiGet.foceiOptEnv unions the plain (covariate-free) mu-group etas into
# this vector before wiring it as foceiMuCovEta.

#' @export
rxUiGet.foceiMuCovEtaVector <- function(x, ...) {
  .ui <- x[[1]]
  .iniDf <- .ui$iniDf
  .w <- which(!is.na(.iniDf$ntheta))
  .i2 <- .iniDf[-.w, ]
  # Only mu-referenced-FOCEI-family methods (muModel != "none") protect
  # mu-ref-covariate etas from the drift-reset mechanisms; every other
  # method (focei/foce/fo/foi/agq/laplace/etc, muModel="none" default) must
  # see the same all-zero vector it always has, so behavior is unchanged.
  .muModel <- rxode2::rxGetControl(.ui, "muModel", "none")
  if (length(.i2$name) > 0 && !identical(.muModel, "none")) {
    .i2 <- .i2[.i2$neta1 == .i2$neta2, ]
    .i2 <- .i2[order(.i2$neta1), ]
    .muCovEtas <- .muRefClassify(.ui)$muCovEtas
    vapply(
      seq_along(.i2$neta1),
      function(i) {
        if (.i2$name[i] %in% .muCovEtas) 1L else 0L
      },
      integer(1)
    )
  } else {
    integer(0)
  }
}
attr(rxUiGet.foceiMuCovEtaVector, "rstudio") <- c(0L, 1L)

#' @export
rxUiGet.foceiSkipCov <- function(x, ...) {
  .ui <- x[[1]]
  .maxTheta <- max(.ui$iniDf$ntheta, na.rm = TRUE)
  if (!is.finite(.maxTheta)) {
    logical(0)
  } else {
    .theta <- .ui$iniDf[!is.na(.ui$iniDf$ntheta), ]
    .skipCov <- rep(FALSE, .maxTheta)
    # residual (error-model) thetas are now part of the covariance -- their standard
    # errors are estimated alongside the structural thetas (all theta parameters are
    # included).  Only fixed, IOV, and (mlogit-scale) mixture-probability thetas skip.
    .skipCov[.theta$fix] <- TRUE
    # the IOV magnitude thetas of this ui (after the rewrite), not the last fit's
    .iov <- .uiIovNames(.ui)
    if (length(.iov) > 0) {
      .skipCov[which(.theta$name %in% .iov)] <- TRUE
    }
    # Mixture probability parameters ARE part of the covariance.  They are
    # estimated on the mlogit scale, but the installed covariance is rotated to
    # the probability scale with the full mexpit Jacobian (.mixCovToProbScale),
    # so the reported SE sits on the same scale as the reported estimate.
    .skipCov
  }
}
# attr(rxUiGet.foceiSkipCov, "desc") <- "what covariance elements to skip"
attr(rxUiGet.foceiSkipCov, "rstudio") <- c(FALSE, TRUE)

#'  Setup the skip covariate function
#'
#'
#' @param ui rxode2 parsed function
#' @param env environment
#' @return Nothing called for side effects.
#' @author Matthew L. Fidler
#' @noRd
.foceiSetupSkipCov <- function(ui, env) {
  env$skipCov <- rxode2::rxGetControl(ui, "skipCov", NULL)
  if (is.null(env$skipCov)) {
    env$skipCov <- ui$foceiSkipCov
  }
  .maxTheta <- max(ui$iniDf$ntheta, na.rm = TRUE)
  if (!is.finite(.maxTheta)) {
    .maxTheta <- 0
  }
  if (length(env$skipCov) > .maxTheta) {
    if (all(env$skipCov[-seq_len(.maxTheta)])) {
      assign("skipCov", env$skipCov[seq_len(.maxTheta)], env)
    }
  }
  assign(
    # master rows only: a `same()` copy is not separately estimated
    "nEstOmega",
    length(which(
      !is.na(ui$iniDf$neta1) & !ui$iniDf$fix & ui$iniDf$condition == lotri::lotriBaseCondition(ui$iniDf$condition)
    )),
    env
  )
  if (length(env$skipCov) != .maxTheta) {
    .iniTheta <- ui$iniDf[!is.na(ui$iniDf$ntheta), ]
    env$skipCov <- is.na(.iniTheta$err)
    warning("'skipCov' improperly specified, reset", call. = FALSE)
  }
}

.foceiOptEnvLik <- function(ui, env) {
  # if (!exists("noLik", envir = env)){
  if (!exists("model", envir = env)) {
    env$model <- rxUiGet.foceiModel(list(ui))
  }
  # impmap: add the dedicated theta-sensitivity model (d(f)/d(theta)) used by the
  # importance-sampling EM to update the non-mu structural thetas.  Built here,
  # after the inner model, in the symengine pipeline context.
  # "advi" here is the INNER engine marker set by .adviInnerSetup, not a user
  # `est=` value (est="emvi"/"fbvi" both set it); do not "modernize" it.
  # thetaSensLoad is foceiLikLoad(thetaSens=TRUE) (#939): an external caller
  # wants the same model without being an imp/advi estimation.
  .wantThetaSens <- rxode2::rxGetControl(ui, "est", "") %in%
    c("impmap", "imp", "qrpem", "its", "advi") ||
    isTRUE(rxode2::rxGetControl(ui, "thetaSensLoad", FALSE))
  # npag / npb take the columns from their inner model (combSens), unless it cannot have them
  .npSens <- isTRUE(rxode2::rxGetControl(ui, "npRegressNewton", FALSE))
  .fdTheta <- if (.wantThetaSens || .npSens) .impmapFdTheta(ui)
  if (!is.null(.fdTheta)) {
    .wantThetaSens <- .wantThetaSens || length(.fdTheta) > 0L
    if (isTRUE(rxode2::rxGetControl(ui, "combSens", FALSE))) {
      # the combined build is not made for such a model: the columns come from the separate one, also without a theta
      # to difference (the dose's theta may be mu-referenced)
      rxode2::rxAssignControlValue(ui, "combSens", FALSE)
      .wantThetaSens <- TRUE
    }
  }
  if (.wantThetaSens && !isTRUE(rxode2::rxGetControl(ui, "combSens", FALSE)) && is.null(env$model$thetaSens)) {
    # (combSens (#958): the INNER model carries the theta columns, so the
    # separate theta-sensitivity model is neither built nor compiled)
    # eventSens follows the control (same source as the inner model): with
    # "jump" a theta entering dose handling (alag/f/dur/rate) gets its jump
    # condition at the event, so its d(f)/d(theta) column is real rather
    # than silently zero (#946)
    env$model$thetaSens <- tryCatch(
      .impmapThetaSensModel(
        ui,
        eventSens = rxode2::rxGetControl(
          ui,
          "eventSens",
          "jump"
        )
      ),
      error = function(e) NULL
    )
  }
  # } else {
  # env$model <- rxUiGet.ebe(list(ui))
  # }
  .foceiOptEnvAssignTol(ui, env)
  .foceiOptEnvAssignNllik(ui, env)
  .foceiOptEnvSetupBounds(ui, env)
  .foceiOptEnvSetupScaleC(ui, env)
  # Theta-side transform codes (log/logit/probit) from the shared
  # .iterPrintXParFromUi inspector, ntheta-ordered; consumed by focei's
  # C-side iteration printer and final-fit back-transform, same as
  # saem's .cfg$xform / nlm's .ctl$iterPrintXform.
  env$xform <- .iterPrintXParFromUi(ui)
  .foceiSetupSkipCov(ui, env)
  env$control <- get("control", envir = ui)
  if (length(.fdTheta) > 0L) {
    env$control$impThetaSensFd <- .fdTheta
  }
  if (length(env$control$scaleAdapt) == 1L && is.na(env$control$scaleAdapt)) {
    # automatic: rescaled restarts only when a theta is linear (#1320)
    env$control$scaleAdapt <- if (isTRUE(env$nLinearTheta > 0L)) 3L else 0L
  }
  env$control$nF <- 0
  env$control$printTop <- TRUE
  env
}

#' @export
rxUiGet.foceiOptEnv <- function(x, ...) {
  .x <- x[[1]]
  if (exists("foceiEnv", envir = .x)) {
    .env <- get("foceiEnv", envir = .x)
    rm("foceiEnv", envir = .x)
  } else {
    .env <- new.env(parent = emptyenv())
  }
  .covStoreFitStart(.env)
  .env$etaNames <- rxUiGet.foceiEtaNames(x, ...)
  .env$thetaFixed <- rxUiGet.foceiFixed(x, ...)
  rxode2::rxAssignControlValue(.x, "foceiMuRef", .x$foceiMuRefVector)
  # Mu-referenced-FOCEI-family (mfocei/ifocei/...): the theta/eta index
  # arrays are purely UI-derived (no dataset needed) and wired here exactly
  # like foceiMuRef/foceiMuCovEta below; the covariate *values* matrix
  # needs the dataset and is wired separately in .foceiFamilyReturn() once
  # env$dataSav exists.
  .muModelStr <- rxode2::rxGetControl(.x, "muModel", "none")
  rxode2::rxAssignControlValue(
    .x,
    "foceiMuModel",
    c(none = 0L, lin = 1L, irls = 2L)[[.muModelStr]]
  )
  if (!identical(.muModelStr, "none")) {
    # The imp-family EM methods run with muModel="lin" but do their own
    # plain-mu M-step (.impmapFamilyFit, R/impmap.R) built as muRefDataFrame
    # minus foceiMuGroupTheta, so plain pairs must stay out of their groups.
    # The control class is checked too: at .impmapFamilyFit's foceiOptEnv
    # build the ui control (impmapControl/emviControl) does not carry est yet
    # (env$est is set after .foceiFamilyControl in the est methods).
    .ctlClass <- ""
    if (exists("control", envir = .x, inherits = FALSE)) {
      .ctlClass <- class(get("control", envir = .x))[1]
    }
    .muPlain <- !(rxode2::rxGetControl(.x, "est", "") %in%
      c(
        "impmap",
        "imp",
        "qrpem",
        "its",
        "advi",
        "npag",
        "npb",
        "mnpag",
        "inpag",
        "mnpb",
        "inpb"
      )) &&
      !(.ctlClass %in% c("impmapControl", "impControl", "qrpemControl", "emviControl"))
    # muModel != "none" is the clamped family: bounded mu parameters stay
    # grouped and updateMuGroups() clamps their regression update
    .muGroupSetup <- .muRefCppGroupSetup(.x, plain = .muPlain, clamp = TRUE)
  } else {
    .muGroupSetup <- list(
      muGroupTheta = integer(0),
      muGroupEta = integer(0),
      muGroupCovStart = integer(0),
      muGroupCovCount = integer(0),
      muGroupCovTheta = integer(0),
      muGroupCovUserFixed = integer(0),
      muGroupThetaLower = numeric(0),
      muGroupThetaUpper = numeric(0),
      muGroupCovLower = numeric(0),
      muGroupCovUpper = numeric(0),
      muGroupCovNames = character(0)
    )
  }
  # Every group eta (covariate or plain) is managed by updateMuGroups() and
  # must be protected from the eta drift-reset mechanisms; union the plain
  # groups' etas into the covariate vector (same neta1 diagonal ordering).
  .muCovEta <- .x$foceiMuCovEtaVector
  if (length(.muCovEta) > 0L && length(.muGroupSetup$muGroupEta) > 0L) {
    .muCovEta[.muGroupSetup$muGroupEta + 1L] <- 1L
  }
  rxode2::rxAssignControlValue(.x, "foceiMuCovEta", .muCovEta)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupTheta", .muGroupSetup$muGroupTheta)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupEta", .muGroupSetup$muGroupEta)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupCovStart", .muGroupSetup$muGroupCovStart)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupCovCount", .muGroupSetup$muGroupCovCount)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupCovTheta", .muGroupSetup$muGroupCovTheta)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupCovUserFixed", .muGroupSetup$muGroupCovUserFixed)
  # Bounds for the clamped (box-constrained) regression update: the
  # regression solves unconstrained, then pins violators at their bound and
  # re-solves (updateMuGroups(), src/inner.cpp). Infinite when unbounded.
  rxode2::rxAssignControlValue(.x, "foceiMuGroupThetaLower", .muGroupSetup$muGroupThetaLower)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupThetaUpper", .muGroupSetup$muGroupThetaUpper)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupCovLower", .muGroupSetup$muGroupCovLower)
  rxode2::rxAssignControlValue(.x, "foceiMuGroupCovUpper", .muGroupSetup$muGroupCovUpper)
  # Reuse the existing, documented muModelTol/muModelMaxCycles foceiControl()
  # fields (originally written for the superseded R-level restart loop) to
  # bound the in-C++ inner regress/re-optimize cycle (updateMuGroups(),
  # src/inner.cpp) that now runs once per real outer iteration.
  rxode2::rxAssignControlValue(
    .x,
    "foceiMuGroupTol",
    rxode2::rxGetControl(.x, "muModelTol", 1e-3)
  )
  rxode2::rxAssignControlValue(
    .x,
    "foceiMuGroupMaxCycles",
    rxode2::rxGetControl(.x, "muModelMaxCycles", 10L)
  )
  rxode2::rxAssignControlValue(
    .x,
    "foceiMuGroupClampRetries",
    rxode2::rxGetControl(.x, "muModelClampRetries", 10L)
  )
  # Stash the covariate names on the ui so .foceiFamilyReturn() can build
  # the values matrix once the dataset is available, without recomputing
  # .muRefCppGroupSetup() a second time.
  assign(".muGroupCovNames", .muGroupSetup$muGroupCovNames, envir = .x)
  .env$adjLik <- rxode2::rxGetControl(.x, "adjLik", TRUE)
  .env$diagXformInv <- c("sqrt" = ".square", "log" = "exp", "identity" = "identity")[rxode2::rxGetControl(
    .x,
    "diagXform",
    "sqrt"
  )]
  .env$thetaNames <- .x$iniDf[!is.na(.x$iniDf$ntheta), "name"]
  # FIXME is ODEmodel needed?
  .env$ODEmodel <- TRUE
  .foceiOptEnvLik(.x, .env)
  .env
}
attr(rxUiGet.foceiOptEnv, "desc") <- "Get focei optimization environment"
attr(rxUiGet.foceiOptEnv, "rstudio") <- emptyenv()

#' Translate the event data against `ui$mvL` instead of `ui$mv0`?
#'
#' `ui$mv0` lists no `linCmt()` peripheral compartment.  With other states (ODEs, a
#' `tte()` hazard) rxode2 may number the endpoints after every `linCmt()` compartment
#' (nlmixr2/rxode2#2555); the data must then be translated against `ui$mvL`.  This reads
#' the numbering rxode2 chose from `ui$predDf$cmt`, so it holds with or without that change.
#'
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiDataUsesMvL <- function(ui) {
  if (is.null(ui$mvL)) {
    return(FALSE)
  }
  .n0 <- length(ui$mv0$state)
  .cmt <- ui$predDf$cmt
  .cmt <- .cmt[.cmt > .n0]
  if (length(.cmt) == 0L) {
    return(FALSE)
  }
  .stL <- grep("^rx__sens_", ui$mvL$state, value = TRUE, invert = TRUE)
  min(.cmt) > length(union(ui$mv0$state, .stL))
}


#' This function process the data for use in focei
#'
#' The $origData is the data that is fed into the focei before modification
#' The $dataSav is the data saved for focei
#'
#' @param data Input dataset
#' @param env focei environment where focei family is run
#' @param ui rxode2 ui
#' @param rxControl is the rxode2 control that is used to translate to the modeling dataset
#' @return Called for side effects; invisibly the time-varying covariate columns, or `NULL` when subjects without
#'   observations were dropped
#' @author Matthew L. Fidler
#' @keywords internal
#' @export
.foceiPreProcessData <- function(data, env, ui, rxControl = NULL) {
  if (is.null(rxControl)) {
    .env <- nlmixr2global$nlmixrEvalEnv$envir
    if (!is.environment(.env)) {
      .env <- parent.frame(1)
    }
    rxControl <- rxControl()
  }
  if (inherits(data, "data.frame")) {
    env$origData <- as.data.frame(data[, names(data), drop = FALSE])
    # numbered as the ODE form of a linCmt() model (.linCmtAsOde()); NULL otherwise
    attr(env$origData, "linCmtOde") <- attr(data, "linCmtOde")
  } else {
    env$origData <- as.data.frame(data)
  }
  data <- env$origData
  .covNames <- ui$covariates
  colnames(data) <- .nmUpcaseNonCov(names(data), .covNames)
  if (is.null(data$ID)) {
    data$ID <- 1L
  }
  if (is.null(data$EVID) && is.null(data$AMT)) {
    data$EVID <- 0
  }
  if (is.null(data$AMT)) {
    data$AMT <- 0
  }
  checkmate::assert_names(names(data), must.include = c("DV", "TIME"))
  ## Make sure they are all double amounts.
  for (.v in c("DV", "TIME")) {
    data[[.v]] <- as.double(data[[.v]])
  }
  ## The normModel carries splitBolus(), so the etTrans() below splits the doses
  ## once here and $dataSav holds the split events for every estimation method.
  ## That is why no generated model re-emits splitBolus() -- a generated model
  ## that declares it splits the already-split doses a second time.
  .norm <- if (.foceiDataUsesMvL(ui)) ui$mvL$model["normModel"] else ui$mv0$model["normModel"]
  .mod <- rxode2::rxModelVars(.foceiAdjointDoseSplit(.norm, .foceiToCmtLinesAndDvid(ui), env))
  .strCmpP <- .mod$strCmpParams
  .strCmpPNames <- tolower(names(.strCmpP))
  .lvls <- NULL
  for (.v in .covNames) {
    .d <- data[[.v]]
    .strCmpIdx <- match(tolower(.v), .strCmpPNames)
    if (!is.na(.strCmpIdx)) {
      .modelLvls <- levels(.strCmpP[[.strCmpIdx]])
      .extraLvls <- sort(setdiff(unique(as.character(.d)), .modelLvls))
      .fullLvls <- c(.modelLvls, .extraLvls)
      if (inherits(.d, "character") || inherits(.d, "factor")) {
        .l <- factor(as.character(.d), levels = .fullLvls)
        data[[.v]] <- .l
        .lvls <- c(.lvls, setNames(list(.fullLvls), .v))
      }
    } else if (inherits(.d, "character")) {
      .l <- factor(.d)
      data[[.v]] <- .l
      .lvls <- c(.lvls, setNames(list(levels(.l)), .v))
    } else if (inherits(.d, "factor")) {
      .lvls <- c(.lvls, setNames(list(levels(.d)), .v))
    }
  }
  data$nlmixrRowNums <- seq_len(nrow(data))
  .keep <- unique(c("nlmixrRowNums", env$table$keep))
  .et <- .nmEtTransOnce(
    inData = data,
    obj = .mod,
    addCmt = TRUE,
    dropUnits = TRUE,
    keep = unique(c("nlmixrRowNums", env$table$keep)),
    allTimeVar = TRUE,
    keepDosingOnly = FALSE,
    addlKeepsCov = rxControl$addlKeepsCov,
    addlDropSs = rxControl$addlDropSs,
    ssAtDoseTime = rxControl$ssAtDoseTime
  )
  .lst <- attr(class(.et), ".rxode2.lst")
  .keepL <- .lst$keepL[[1]]
  .idLvl <- .lst$idLvl
  .dat <- cbind(as.data.frame(.et), .keepL)
  # the linCmt() carry's hidden copies of its midpoint covariates
  .dat <- .rxFoceiLinCmtCarryAliasData(.dat, .rxFoceiLinCmtCarryMidCovs(ui))
  # Drop subjects without an EVID==0 observation; re-inserted later in
  # addTable().  Two ways a subject loses all observations: (1) DV=NA rows
  # become EVID==2 in etTrans (rows still present, just no EVID==0), and (2)
  # every row is removed outright (e.g. all-NA TIME), so the subject is absent
  # from .dat but still listed in .idLvl.  Comparing the kept observation IDs
  # against the full .idLvl index catches both -- comparing only against IDs
  # present in .dat misses case (2) and leaves .idLvl longer than the solved
  # subject count (issue #606).
  .tv <- .nmEtTimeVarying(.et, .mod)
  .obsId <- sort(unique(.dat$ID[.dat$EVID == 0]))
  .dropId <- setdiff(seq_along(.idLvl), .obsId)
  # Only drop no-observation subjects when at least one subject *does* have an
  # observation.  A dataset with no EVID==0 rows at all (e.g. an aggregate-data
  # output eval, as in admixr2, whose subjects are all placeholders) must keep
  # its rows -- dropping every subject leaves an empty solve and matches the
  # pre-issue-#606 behavior these callers rely on.
  if (length(.dropId) > 0L && length(.obsId) > 0L) {
    warning("IDs without observations dropped: ", paste(.idLvl[.dropId], collapse = " "), call. = FALSE)
    .dat <- .dat[.dat$ID %in% .obsId, , drop = FALSE]
    .keepLvl <- .idLvl[.obsId]
    .dat$ID <- match(.idLvl[.dat$ID], .keepLvl)
    .idLvl <- .keepLvl
    .tv <- NULL
  }
  env$dataSav <- .dat
  env$idLvl <- .idLvl
  env$covLvl <- .lvls
  invisible(.tv)
}

.thetaReset <- new.env(parent = emptyenv())
#' Warn when a "jump" fit could not install the event-sensitivity shape
#'
#' A model whose `f()`/`alag()`/`rate()`/`dur()` depends on an eta gets that
#' eta's sensitivity ONLY from rxode2's jump injection.  When the shape does
#' not install the sensitivity is exactly zero and nothing errors: the eta
#' never leaves its initial value while its omega stays finite, which is the
#' nlmixr2est#1016 symptom.  That came from a rehydrated inner model built in
#' "fd" mode; the mode now rides with the cached bundle, so this is a tripwire
#' -- say it rather than return a silently wrong fit.
#'
#' Silent when the model has no dosing etas (nothing depends on the jumps) or
#' when the shape did install.
#'
#' @param esLoaded What `rxEventSensLoadModel()` returned.
#' @param model The focei model bundle (for `eventEtaAll`).
#' @param eventSens The fit's resolved `eventSens`.  Only `"jump"` asks for the
#'   analytic sensitivities, so only `"jump"` can be missing them -- an `"fd"`
#'   fit never installs a shape and its dosing etas go through the C++
#'   finite-difference fallback instead.  The mode is checked here rather than
#'   only at the call site so the helper cannot be reused into a false alarm.
#' @return invisibly `TRUE` when it warned, `FALSE` otherwise
#' @noRd
.foceiEventSensWarn <- function(esLoaded, model, eventSens = "jump") {
  if (!identical(eventSens, "jump")) {
    return(invisible(FALSE))
  }
  if (isTRUE(esLoaded)) {
    return(invisible(FALSE))
  }
  # the adjoint model serving as the inner model has no shape to load: its own tangent states carry the dose jumps
  if (.foceiInnerIsAdjoint(model)) {
    return(invisible(FALSE))
  }
  .eta <- model$eventEtaAll
  ## NULL: a bundle from before the field existed, so nothing is established --
  ## stay silent rather than warn about every model without dosing etas.  NA:
  ## the scan that builds it failed on a model that DOES dose through
  ## f()/alag()/rate()/dur(), so a dosing eta cannot be ruled out -- warn.
  ##
  ## ETAS ONLY, deliberately.  A dosing expression built from THETAs alone is
  ## NOT affected by a missing inner shape: the inner model carries eta
  ## sensitivities only, a theta gradient comes from the outer re-solve (or from
  ## the separately built augmented model, whose shape C++ installs itself), and
  ## the bundle's eventTheta is read nowhere in src/.  Measured: poisoning the
  ## stored mode for a model with f()/alag() on thetas alone reproduces the fit
  ## exactly -- same objective, every theta to the last digit.  Warning on it
  ## would be a false alarm.
  if (is.null(.eta)) {
    return(invisible(FALSE))
  }
  if (!anyNA(.eta) && !any(.eta == 1L)) {
    return(invisible(FALSE))
  }
  warning("dosing-parameter (f/alag) event sensitivities not loaded", call. = FALSE)
  invisible(TRUE)
}

#' Does this rxode2 sort a subject's records again after a lag moved them (`.rxSortsAfterNaAlag`)?
#'
#' The record order is then restored with the saved states (`nmKeepRecordOrder` in `src/inner.cpp`).
#' @return `TRUE` or `FALSE`
#' @noRd
.foceiRxSortsAgain <- function() {
  exists(".rxSortsAfterNaAlag", envir = asNamespace("rxode2"), inherits = FALSE)
}

#' Take back what a fit with differenced etas cannot do, for an `alag()` that reads a state
#'
#' There is no analytic outer gradient (`fast`), and the conditional inner and determinant Hessians need
#' analytic eta sensitivities.  The requests are changed in the `ui` control; the caller then fits again.
#' @param ui rxode2 ui with the control
#' @param why the reason said with each change
#' @return `TRUE` when the control changed
#' @noRd
.foceiNoSensRestart <- function(ui, why) {
  .old <- get("control", envir = ui)
  .new <- .old
  if (isTRUE(.new$fast)) {
    .minfo(paste0(why, ": the analytic 'fast' gradient does not apply -- using fast = FALSE"))
    .new <- .foceiDowngradeFast(.new)
  }
  .hess <- c(
    if (identical(.new$innerHessian, "conditional")) "innerHessian",
    # (detHessFd takes that curvature from differences where the second-order model cannot give it)
    if (identical(.new$detHessian, "conditional") && !isTRUE(.new$detHessFd)) "detHessian"
  )
  for (.n in .hess) {
    .minfo(paste0(why, ": the conditional Hessian does not apply -- using ", .n, ' = "focei"'))
    .new[[.n]] <- "focei"
  }
  .changed <- names(.new)[!vapply(names(.new), function(.n) identical(.new[[.n]], .old[[.n]]), logical(1))]
  for (.n in .changed) {
    rxode2::rxAssignControlValue(ui, .n, .new[[.n]])
  }
  length(.changed) > 0L
}

#' Did rxode2 give up the jump sensitivities of this model because an `alag()` reads a state?
#'
#' The dose's time then moves with the state at the time the lag is read, which the jump does not have, so rxode2
#' builds the model with `eventSens = "fd"` whatever was asked for.
#' @param model a compiled sensitivity model, or the text of one that is asked for with `eventSens = "jump"`
#' @return `TRUE` or `FALSE`
#' @noRd
.foceiStateLag <- function(model) {
  if (
    is.null(model) ||
      (!is.character(model) && !identical(tryCatch(model$eventSens, error = function(e) NULL), "fd"))
  ) {
    return(FALSE)
  }
  .ns <- asNamespace("rxode2")
  if (!exists(".rxEventSensStateLag", envir = .ns, inherits = FALSE)) {
    return(FALSE)
  }
  .map <- get(".rxEventSensMap", .ns)(model)
  if (length(.map$lagCmt) == 0L) {
    return(FALSE)
  }
  # without the linCmt() carry's own lines and the reads of a derivative (another `which1` than -1, as the dose
  # directions): symengine cannot load them beside the value, and no alag() uses them
  .lines <- strsplit(rxode2::rxNorm(model), "\n", fixed = TRUE)[[1]]
  .lines <- .lines[
    !startsWith(.lines, "rx_lcCarry") & !grepl("linCmtB\\((?:[^,]*,){5} *(?!-1 *,)", .lines, perl = TRUE)
  ]
  isTRUE(as.logical(get(".rxEventSensStateLag", .ns)(paste(.lines, collapse = "\n"), .map)))
}

#' Background model compiles during a fit's setup (rxode2's `.rxCompileAsyncBegin()`)
#'
#' One scope per fit; a nested begin is a no-op.  rxode2 compiles in the background
#' unless `options(rxode2.compile.async = FALSE)`; an rxode2 without the functions
#' compiles in the foreground as before.
#' @param cores the fit's compile cores (`.nlmixr2estCompileCores()`)
#' @return `TRUE` when this call opened the scope (and so must close it)
#' @noRd
.foceiCompileAsyncBegin <- function(cores = NULL) {
  if (!is.null(nlmixr2global$compileAsync)) {
    return(invisible(FALSE))
  }
  .t <- .nlmixr2estCompileAsyncBegin(cores)
  if (is.null(.t)) {
    return(invisible(FALSE))
  }
  nlmixr2global$compileAsync <- .t
  invisible(TRUE)
}

#' End the fit's background-compile scope: every pending model library is joined
#' @noRd
.foceiCompileAsyncEnd <- function() {
  .t <- nlmixr2global$compileAsync
  if (!is.null(.t)) {
    on.exit(nlmixr2global$compileAsync <- NULL, add = TRUE)
    .nlmixr2estCompileAsyncEnd(.t)
  }
  invisible()
}

#' Internal focei fit function in R
#'
#' @param .ret Internal focei environment
#' @return Modified focei environment with fit information (from C++)
#' @author Matthew L. Fidler
#' @noRd
.foceiFitInternal <- function(.ret) {
  if (exists("objective", .ret)) {
    checkmate::assertNumeric(.ret$objective, len = 1, .var.name = "fitEnv$objective")
  }
  if (exists("etaObf", .ret)) {
    checkmate::assertDataFrame(.ret$etaObf, .var.name = "fitEnv$etaObf")
    if (!(names(.ret$etaObf)[1] == "ID")) {
      stop("the first column of fitEnv$etaObj needs to be an integer and named ID", call. = FALSE)
    }
    # On a theta-reset restart .ret carries the previous fit's etaObf, whose ID
    # column foceiEtas() built as a factor of the original subject IDs; coerce it
    # back to the integer the assertion (and the C++ setup) expect (issue #470).
    if (is.factor(.ret$etaObf$ID)) {
      .ret$etaObf$ID <- as.integer(.ret$etaObf$ID)
    }
    checkmate::assertInteger(.ret$etaObf$ID, any.missing = FALSE, min = 1, .var.name = "fitEnv$etaObj$ID")
  }
  this.env <- new.env(parent = emptyenv())
  assign("err", "theta reset", this.env)
  ## Event ("jump") sensitivities: when requested, point rxode2's event-
  ## sensitivity globals at the inner (sensitivity) model right before the C++
  ## fit, which solves the inner model through a direct ind_solve() loop (so it
  ## never goes through rxSolve()/.rxSetEventSensDims()).  The handle_evid jump
  ## injection is compartment-count guarded, so the smaller pred model solved in
  ## the same loop skips it safely.  Reset on exit.
  .eventSens <- tryCatch(.ret$control$eventSens, error = function(e) "jump")
  ## adjointGrad: the second-order inner model of the SAME family as the inner model the core registers (the
  ## closed-form one of a t / cauchy / dnorm endpoint).  The core takes `innerLlik` but the plain `innerHess2`, which
  ## lacks a parameter the closed-form inner model reads (`pi`); it sizes the solve pool as soon as the outer model
  ## is the small adjoint model, and the inner model then reads `pi` past the subject's parameter slice: the
  ## objective of a t / cauchy endpoint changed with the flag (181.77 -> -419.97 on the theophylline t(5) fit).
  if (
    exists("model", .ret) &&
      isTRUE(.ret$control$adjointGrad) &&
      !is.null(.ret$model$innerLlik) &&
      # (a bundle built with the closed-form set alone has that model as its `innerHess2`; asking for `innerHess2Llik`
      # would build the whole set a second time)
      !isTRUE(attr(.ret$model, "nlmixr2estLazyPlain", exact = TRUE)) &&
      !is.null(.ret$model$innerHess2Llik)
  ) {
    .ret$model$innerHess2 <- .ret$model$innerHess2Llik
  }
  ## the model the C++ core registers as the inner slot: innerLlik when present
  ## (an ll() fit), else inner.  Installing another model's shape under the inner
  ## role lets the inner solves compact to a width its dydt overruns.
  .esInner <- if (exists("model", .ret)) {
    if (!is.null(.ret$model$innerLlik)) .ret$model$innerLlik else .ret$model$inner
  }
  ## before the shape install below: registering a band, or a model, loads it
  if (exists("model", .ret) && is.list(.ret$model)) {
    .nlmixr2estLoadModels(.ret$model)
    .nlmixr2estSetModelBand(.ret$model, .ret$control$rxControl)
    .foceiPeersLocked <- .foceiOuterPeersLoad(.ret$model)
    on.exit(.foceiOuterPeersUnlock(.foceiPeersLocked), add = TRUE)
  }
  ## (also under "fd": rxode2 then installs only the resets of replace / multiply / turn-off records)
  if (!is.null(.esInner)) {
    .esLoaded <- tryCatch(
      rxode2::rxEventSensLoadModel(.esInner),
      error = function(e) FALSE
    )
    # a pure linCmt() model has no jump shape: linCmtB() gives its dose sensitivities
    if (!isTRUE(.ret$model$stateLag) && (!.foceiUsesLinCmt(.ret$ui) || .uiIsMixedLinCmtOde(.ret$ui))) {
      # (an inner model built under "fd" loads only the record resets, not the jumps)
      .foceiEventSensWarn(isTRUE(.esLoaded) && !identical(.esInner$eventSens, "fd"), .ret$model, .eventSens)
    }
    if (isTRUE(.esLoaded)) {
      ## Tell the C++ core which model the event path is now bound to.  handle_evid
      ## sizes its scratch from the effective neq but calls the INSTALLED model's
      ## dydt, so a solve may only be compacted when the two agree -- and the core
      ## cannot see this R-side install on its own.  Roles: 0 pred, 1 inner,
      ## 2 outer, 3 hess2 -- a focei problem sets up 1, 2 and 3.
      odeSwapEsNoteInstalled_(1L)
      on.exit(
        {
          rxode2::rxEventSensDeactivate()
          odeSwapEsNoteInstalled_(-1L)
        },
        add = TRUE
      )
    }
  }
  .thetaReset$thetaNames <- .ret$thetaNames
  .thetaReset$clampedAt <- NULL
  nResets <- 0L
  ## Per-fit constants for the all-C++ analytic outer gradient.  Computed ONCE here and
  ## read by C++ when the outer optimizer starts; after that every gradient evaluation
  ## runs without touching R.  A NULL simply leaves the previous R-mediated route in
  ## place, so this cannot break a fit.
  if (isTRUE(tryCatch(.ret$control$fast, error = function(e) FALSE))) {
    .gpSetup <- tryCatch(.foceiGradPooledSetup(.ret$ui, .ret), error = function(e) NULL)
    if (!is.null(.gpSetup)) assign(".foceiGradPooledSetup", .gpSetup, envir = .ret)
  }
  # only the fit that opened the scope closes it; a nested fit leaves it open
  if (isTRUE(.ret$compileAsyncOwn)) {
    rm("compileAsyncOwn", envir = .ret)
    .foceiCompileAsyncEnd()
  }
  if (getOption("nlmixr2.retryFocei", TRUE)) {
    while (this.env$err %in% c("theta reset", "theta freeze")) {
      nResets <- nResets + 1L
      if (nResets > 10L) {
        stop("Maximum number of theta resets (10) exceeded; fit is unstable.", call. = FALSE)
      }
      assign("err", "", this.env)
      .ret0 <- tryCatch(
        {
          .Call(`_nlmixr2est_lcHessThreadInit`, .foceiLinCmtHessThread())
          foceiFitCpp_(.ret)
        },
        error = function(e) {
          if (.foceiIsFreeze(e, .ret)) {
            assign("err", "theta freeze", this.env)
          } else if (regexpr("theta reset", e$message) != -1) {
            assign("zeroOuter", FALSE, this.env)
            assign("zeroGrad", FALSE, this.env)
            if (regexpr("theta reset0", e$message) != -1) {
              assign("zeroGrad", TRUE, this.env)
            } else if (regexpr("theta resetZ", e$message) != -1) {
              assign("zeroOuter", TRUE, this.env)
            }
            assign("err", "theta reset", this.env)
          } else {
            assign("err", e$message, this.env)
          }
        }
      )
      if (this.env$err == "theta freeze") {
        .foceiFreezeFlatTheta(.ret)
      } else if (this.env$err == "theta reset") {
        # A restart must recompute its OWN objective.  nlmixr2EnvSetup() (inner.cpp)
        # computes one only when the environment does not already carry it -- otherwise
        # it adopts the existing value verbatim -- and this loop deliberately reuses
        # `.ret` across calls (see the etaObf fixup in .foceiFitInternal).  A stale
        # objective left by the aborted run therefore gets reported against the
        # restarted fit's parameters, and every statistic derived from it (OBJF, AIC,
        # BIC, logLik) inherits the error.
        for (.stale in c("objective", "OBJF", "objf", "AIC", "BIC", "logLik", "adj")) {
          if (exists(.stale, envir = .ret, inherits = FALSE)) {
            rm(list = .stale, envir = .ret)
          }
        }
        .nm <- names(.ret$thetaIni)
        .ret$thetaIni <- setNames(.thetaReset$thetaIni + 0.0, .nm)
        .ret$rxInv$theta <- .thetaReset$omegaTheta
        .ret$control$printTop <- FALSE
        .ret$etaMat <- .thetaReset$etaMat
        .ret$control$etaMat <- .thetaReset$etaMat
        .ret$control$maxInnerIterations <- .thetaReset$maxInnerIterations
        .ret$control$nF <- .thetaReset$nF
        # .ret$control$gillRetC <- .thetaReset$gillRetC
        # .ret$control$gillRet <- .thetaReset$gillRet
        # .ret$control$gillRet <- .thetaReset$gillRet
        # .ret$control$gillDf <- .thetaReset$gillDf
        # .ret$control$gillDf2 <- .thetaReset$gillDf2
        # .ret$control$gillErr <- .thetaReset$gillErr
        # .ret$control$rEps <- .thetaReset$rEps
        # .ret$control$aEps <- .thetaReset$aEps
        # .ret$control$rEpsC <- .thetaReset$rEpsC
        # .ret$control$aEpsC <- .thetaReset$aEpsC
        .ret$control$c1 <- .thetaReset$c1
        .ret$control$c2 <- .thetaReset$c2
        if (this.env$zeroOuter) {
          message("Posthoc reset")
          warning("Posthoc reset")
          .ret$control$maxOuterIterations <- 0L
        } else if (this.env$zeroGrad && isTRUE(.ret$control$zeroGradBobyqa)) {
          message("Theta reset (zero/bad gradient values); Switch to bobyqa")
          warning("Theta reset (zero/bad gradient values); Switch to bobyqa")
          .ret$control <- .foceiOuterOptSet(.ret$control, "bobyqa")
        } else {
          message("Theta reset (ETA drift)")
          warning("Theta reset (ETA drift)")
        }
      } else if (this.env$err != "") {
        stop(this.env$err)
      } else {
        return(.ret0)
      }
    }
  } else {
    .Call(`_nlmixr2est_lcHessThreadInit`, .foceiLinCmtHessThread())
    .ret0 <- tryCatch(foceiFitCpp_(.ret), error = function(e) {
      if (!.foceiIsFreeze(e, .ret)) {
        stop(e)
      }
      NULL
    })
    if (!is.null(.ret0)) {
      return(.ret0)
    }
    .foceiFreezeFlatTheta(.ret)
    .Call(`_nlmixr2est_lcHessThreadInit`, .foceiLinCmtHessThread())
    foceiFitCpp_(.ret)
  }
}

#' Load and lock the pooled outer-gradient peers for the C++ fit
#'
#' `odeSwapRegister()` does not load a peer and every estimation starts with
#' `rxUnloadAll()`, so an unlocked `outer`/`outerNode` dll can be unloaded
#' while its stale entry points are still registered (cf. #1938).
#'
#' @param model focei model bundle
#' @return list of the locked models, for `.foceiOuterPeersUnlock()`
#' @noRd
.foceiOuterPeersLoad <- function(model) {
  .peers <- list(model[["outer"]], model[["outerNode"]])
  .peers <- .peers[vapply(.peers, inherits, logical(1), what = "rxode2")]
  .locked <- list()
  for (.m in .peers) {
    if (isTRUE(tryCatch(rxode2::rxLoad(.m), error = function(e) FALSE))) {
      rxode2::rxLock(.m)
      .locked <- c(.locked, list(.m))
    }
  }
  .locked
}

#' Unlock the peers locked by `.foceiOuterPeersLoad()`
#'
#' @param locked list returned by `.foceiOuterPeersLoad()`
#' @return nothing, called for side effects
#' @noRd
.foceiOuterPeersUnlock <- function(locked) {
  for (.m in locked) {
    rxode2::rxUnlock(.m)
  }
  invisible()
}

#' Is this error the freezeFlatTheta restart signal?
#'
#' @param e condition
#' @param .ret focei environment
#' @return logical
#' @noRd
.foceiIsFreeze <- function(e, .ret) {
  identical(conditionMessage(e), "theta freeze") && exists("flatTheta", envir = .ret, inherits = FALSE)
}

#' Fix the thetas the first outer gradient found flat before a restart
#'
#' @param .ret focei environment; `flatTheta` holds the 1-based theta numbers
#' @return nothing; `.ret` is updated in place
#' @noRd
.foceiFreezeFlatTheta <- function(.ret) {
  .flat <- .ret$flatTheta
  rm(list = "flatTheta", envir = .ret)
  for (.stale in c("objective", "OBJF", "objf", "AIC", "BIC", "logLik", "adj")) {
    if (exists(.stale, envir = .ret, inherits = FALSE)) {
      rm(list = .stale, envir = .ret)
    }
  }
  .fixed <- .ret$thetaFixed
  if (length(.fixed) < length(.ret$thetaIni)) {
    .fixed <- c(.fixed, rep(FALSE, length(.ret$thetaIni) - length(.fixed)))
  }
  .fixed[.flat] <- TRUE
  .ret$thetaFixed <- .fixed
  if (length(.ret$skipCov) > 0L) {
    .ret$skipCov[.flat] <- TRUE
  }
  .ret$control$freezeFlatTheta <- FALSE
  # reported as fixed in the fit's own model
  if (exists("ui", envir = .ret, inherits = FALSE)) {
    .ui <- rxode2::rxUiDecompress(.ret$ui)
    .iniDf <- .ui$iniDf
    .iniDf$fix[which(.iniDf$ntheta %in% .flat)] <- TRUE
    .ui$iniDf <- .iniDf
    .ret$ui <- .ui
  }
  .nm <- .ret$thetaNames[.flat]
  .ret$frozenTheta <- c(.ret$frozenTheta, .nm)
  for (.n in .nm) {
    warning(paste0("'", .n, "' has a flat gradient; fixed at its initial value"), call. = FALSE)
  }
  invisible()
}

# Control classes of the FOCEi family.  Every one is built by foceiControl()
# and then reclassed (see foceiControl(), and the mu-referenced / method
# variants in muRefControl.R, fo.R, foce.R, ...), so it carries all of
# foceiControl()'s fields and .foceiFitInternal() accepts it -- but its class
# vector does NOT include "foceiControl".  Enumerated here so the restart-path
# validation below recognises them; add a new family control's class when one
# is introduced.
.nlmixrFoceiFamilyControlClasses <- c(
  "foceiControl",
  "foceControl",
  "focepControl",
  "foControl",
  "foiControl",
  "mfoceiControl",
  "ifoceiControl",
  "mfoceControl",
  "ifoceControl",
  "mfocepControl",
  "ifocepControl",
  "agqControl",
  "stieltjesControl",
  "magqControl",
  "iagqControl",
  "laplaceControl",
  "mlaplaceControl",
  "ilaplaceControl",
  "impmapControl"
)

# TRUE for foceiControl and every control built from it (see
# .nlmixrFoceiFamilyControlClasses).
.nlmixrIsFoceiFamilyControl <- function(x) {
  inherits(x, "foceiControl") || any(class(x) %in% .nlmixrFoceiFamilyControlClasses)
}

.nlmixrCheckFoceiEnvironment <- function(ret) {
  checkmate::assertDataFrame(ret$dataSav, .var.name = "focei$dataSav")
  checkmate::assertNumeric(ret$thetaIni, any.missing = FALSE, null.ok = TRUE, .var.name = "focei$thetaIni")
  checkmate::assertLogical(ret$skipCov, null.ok = TRUE, any.missing = FALSE, .var.name = "focei$skipCov")
  if (!inherits(ret$rxInv, "rxSymInvCholEnv")) {
    stop("focei$rxInv needs to be of class'rxSymInvCholEnv'", call. = FALSE)
  }
  checkmate::assertNumeric(ret$lower, null.ok = TRUE, any.missing = FALSE, .var.name = "focei$lower")
  checkmate::assertNumeric(ret$upper, null.ok = TRUE, any.missing = FALSE, .var.name = "focei$upper")
  if (length(ret$etaMat) == 1L && is.na(ret$etaMat)) {
    ret$etaMat <- NULL
  }
  checkmate::assertMatrix(ret$etaMat, mode = "double", null.ok = TRUE, any.missing = FALSE, .var.name = "focei$etaMat")
  if (!.nlmixrIsFoceiFamilyControl(ret$control)) {
    stop("focei$control must be a focei control object", call. = FALSE)
  }
}

#'  Restart the estimation if it wasn't successful by moving the parameters (randomly)
#'
#' @param .ret0 Fit
#' @param .ret Input focei environment
#' @param control Control represents the foceiControl to restart the fit
#' @return final focei fit, may still not work
#' @author Matthew L. Fidler
#' @noRd
.nlmixrFoceiRestartIfNeeded <- function(.ret0, .ret, control) {
  .n <- 1
  .est0 <- .ret$thetaIni
  lower <- .ret$lower
  upper <- .ret$upper
  # (a subject rxode2 declined in the adjoint solve is not retried: the fit reruns on the forward gradient)
  while (
    inherits(.ret0, "try-error") &&
      !.foceiAdjointRefused(.ret0) &&
      control$maxOuterIterations != 0 &&
      .n <= control$nRetries
  ) {
    .draw <- TRUE
    if (isFALSE(control$zeroGradFirstReset) && grepl("bobyqa", attr(.ret0, "condition")$message)) {
      message("Changing to \"bobyqa\"")
      .ret$control <- .foceiOuterOptSet(.ret$control, "bobyqa")
      .draw <- FALSE
    }
    ## Maybe change scale?
    message(sprintf("Restart %s/%s", .n, control$nRetries))
    if (is.na(control$zeroGradFirstReset) && .n == control$nRetries) {
      .ret$control$zeroGradFirstReset <- TRUE
    }
    .ret$control$nF <- 0
    .estNew <- .est0 + 0.2 * .n * abs(.est0) * rxode2::rxunif(n = length(.est0)) - 0.1 * .n
    .estNew <- vapply(
      seq_along(.est0),
      function(.i) {
        if (!.draw || .ret$thetaFixed[.i]) {
          .est0[.i]
        } else if (.estNew[.i] < lower[.i]) {
          lower[.i] + (.Machine$double.eps)^(1 / 7)
        } else if (.estNew[.i] > upper[.i]) {
          upper[.i] - (.Machine$double.eps)^(1 / 7)
        } else {
          .estNew[.i]
        }
      },
      numeric(1),
      USE.NAMES = FALSE
    )
    .ret$thetaIni <- setNames(.estNew, names(.est0))
    .nlmixrCheckFoceiEnvironment(.ret)
    if (getOption("nlmixr2.retryFocei", TRUE)) {
      .ret0 <- try(.foceiFitInternal(.ret))
    } else {
      .ret0 <- .foceiFitInternal(.ret)
    }

    .n <- .n + 1
  }
  .ret0
}
#' Whether a saved agqCenter="start" grid has the layout the solver reads
#' @param grid the saved grid
#' @param neta number of etas
#' @param nsub number of subjects
#' @return `TRUE` or `FALSE`
#' @noRd
.agqStartGridShape <- function(grid, neta, nsub) {
  .dimIs <- function(x, d) is.numeric(x) && identical(as.integer(dim(x)), as.integer(d))
  .dimIs(grid$center, c(neta, nsub)) &&
    .dimIs(grid$scale, c(neta, neta, nsub)) &&
    is.numeric(grid$logDet) &&
    length(grid$logDet) == nsub
}

#' The saved agqCenter="start" grid a fit reuses, if it matches the data
#'
#' @param grid `agqStartGrid` of the control: `center`, `scale`, `logDet`
#'   and the subject `id`s and `eta` names it was placed for
#' @param qcenter the fit's grid placement (1 is "start")
#' @param idLvl subject ids of the fit's data
#' @param eta eta names of the model, in order
#' @return the grid in the data's subject order, or `NULL` to place a new one
#' @noRd
.agqStartGridFor <- function(grid, qcenter, idLvl, eta) {
  if (is.null(grid) || qcenter != 1L) {
    return(NULL)
  }
  .id <- as.character(grid$id)
  .idLvl <- as.character(idLvl)
  if (
    length(.id) != length(.idLvl) ||
      anyDuplicated(.id) ||
      !setequal(.id, .idLvl) ||
      !identical(as.character(grid$eta), as.character(eta)) ||
      !.agqStartGridShape(grid, length(eta), length(.idLvl))
  ) {
    warning("saved quadrature grid does not match the data; placed anew", call. = FALSE)
    return(NULL)
  }
  .o <- match(.idLvl, .id)
  grid$center <- grid$center[, .o, drop = FALSE]
  grid$scale <- grid$scale[,, .o, drop = FALSE]
  grid$logDet <- grid$logDet[.o]
  grid$id <- grid$id[.o]
  grid
}

#' Can a `linCmt()` model take the second-order route of a default Laplace fit?
#'
#' Models without `linCmt()` always can.  A `linCmt()` model needs the
#' second-order reads (`.foceiLinCmtNoSecondOrder()`), no modeled lag, rate or
#' duration (`.foceiLinCmtModeledDoseTiming()`), no ODE state beside the
#' `linCmt()` ones (the mixed models stay on the log-density form), no
#' covariate that changes within a subject (the second-order sensitivity carry
#' does not give the Hessian of the ODE form there), and no records that the
#' installed packages' reads cannot follow (`.foceiLinCmtReadsWhy()`).
#' @param ui rxode2 ui
#' @param data the fit's data
#' @return logical
#' @noRd
.laplaceLinCmtInScope <- function(ui, data = NULL) {
  if (!.foceiUsesLinCmt(ui)) {
    return(TRUE)
  }
  .nLin <- tryCatch(unname(rxode2::.rxLinNcmt(ui)["numLin"]), error = function(e) NA_integer_)
  !.foceiLinCmtNoSecondOrder(ui) &&
    !.foceiLinCmtModeledDoseTiming(ui) &&
    !is.na(.nLin) &&
    length(rxode2::rxModelVars(ui)$state) <= .nLin &&
    !.laplaceCovVaries(ui, data) &&
    is.null(.foceiLinCmtReadsWhy(ui, data))
}

#' Does a model covariate change within a subject of the data (or can the data not tell)?
#' @param ui rxode2 ui
#' @param data the fit's data
#' @return logical
#' @noRd
.laplaceCovVaries <- function(ui, data) {
  any(vapply(ui$allCovs, .linCmtCarryMayVary, logical(1), data = data))
}

#' Is an option set that only the finite-difference inner Hessian reads?
#'
#' A fit that asks for one keeps that route: neither the second-order model of
#' an `ll()` endpoint (`.foceiLlHess2Why()`) nor the (f, R) form of a default
#' Laplace fit (`.laplaceGaussInScope()`) replaces it.
#' @param control the method's control
#' @return the reason, or `NULL`
#' @noRd
.foceiFdHessOptionWhy <- function(control) {
  # not shi21hMax: it also bounds the steps of the gradient differences
  .def <- c(list(hessianMethod = 1L, optimHessType = 1L), formals(foceiControl)[c("hessEtaStepMin", "shi21maxInner")])
  for (.n in names(.def)) {
    if (isTRUE(as.double(control[[.n]]) != as.double(eval(.def[[.n]])))) {
      return(paste(.n, "was set"))
    }
  }
}

#' Can a default Laplace fit keep its Gaussian endpoints in (f, R) form?
#'
#' The fit is then FOCEi's own inner problem with the full conditional Hessian
#' in the log-determinant (`detHessian = "conditional"`), which is the same
#' objective as the log-density (`dnorm()`) form.  The log-density form stays
#' for the analytic gradient (`fast`), quadrature, and the models whose
#' second-order ETA sensitivities are not available.
#' @param ui rxode2 ui
#' @param control the method's control
#' @param data the fit's data, to look for a covariate that changes within a subject
#' @return logical
#' @noRd
.laplaceGaussInScope <- function(ui, control, data = NULL) {
  !isTRUE(as.logical(control$fast)) &&
    all(ui$predDf$distribution == "norm") &&
    identical(as.integer(control$nAGQ), 1L) &&
    !.foceiWantsConditional(control) &&
    is.null(.foceiHess2Why(ui, control)) &&
    any(!is.na(ui$iniDf$neta1)) &&
    .laplaceLinCmtInScope(ui, data) &&
    !.foceiUsesAr(ui)
}

#'  Assign the control to the ui
#'
#' @param env Estimation/output environment
#' @param ... Other arguments
#' @param type control class to build
#' @param fastAuto may `fast="auto"` resolve to `TRUE` (not for the output pass)
#' @param noOuter the caller runs no outer iterations whatever the control says
#' @return nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.foceiFamilyControl <- function(env, ..., type = "foceiControl", fastAuto = TRUE, noOuter = FALSE) {
  .ui <- get("ui", envir = env)
  .control <- env$control
  if (is.null(.control)) {
    .control <- do.call(type)
  }
  if (!inherits(.control, type)) {
    # a defaulted outer optimizer is re-chosen by the target method's control
    .control <- do.call(type, .foceiDropDefaultOuterOpt(.control))
  }
  if (exists("est", envir = env)) {
    .control$est <- env$est
  }
  # est="laplace": evaluate Gaussian endpoints by their log-density (as
  # `+ dnorm()` does) for the exact Laplace Hessian, like rxUiGet.nlmModel0
  # or, when the fit is in scope, by the closed (f, R) form with the Hessian of
  # the second-order model: one solve per subject instead of two per ETA
  if (identical(type, "laplaceControl") && .laplaceGaussInScope(.ui, .control, env$data)) {
    .control$interaction <- 1L
    .control$detHessian <- "conditional"
    .control$detHessFd <- TRUE
  } else if (
    (type %in% .laplaceControlClasses || isTRUE(.control$laplace)) &&
      .control$innerHessian != "conditional" &&
      .control$detHessian != "conditional"
  ) {
    .predDf <- .ui$predDf
    # these took FOCEi's zero-variance rule before the rewrite, and keep it (.foceiZeroGuard)
    attr(.predDf, "laplaceGauss") <- all(.predDf$distribution == "norm")
    .predDf$distribution[.predDf$distribution == "norm"] <- "dnorm"
    assign(".predDfFocei", .predDf, envir = .ui)
  }
  if (
    inherits(nlmixr2global$etaMat, "nlmixr2FitCore") &&
      is.null(.control[["etaMat"]])
  ) {
    warning("Passed the initial etas from the last fit", call. = FALSE)
    .control[["etaMat"]] <- nlmixr2global$etaMat$etaMat
  }
  # Change control when there is only 1 item being optimized
  .iniDf <- get("iniDf", envir = .ui)
  .est <- .iniDf[!.iniDf$fix, , drop = FALSE]
  if (length(.est$name) == 0L) {
    .etas <- .iniDf[!is.na(.iniDf$neta1), , drop = FALSE]
    if (length(.etas$name) == 0L) {
      stop("no parameters to estimate", call. = FALSE)
    } else {
      .minfo("no population parameters to estimate; changing to a EBE estimation")
      .control$maxOuterIterations <- 0L # no outer optimization
      .control$normType <- 6L # "constant"
      if (!isTRUE(.control$detHessFd)) {
        # the default Laplace route needs the live variance its conditional Hessian differentiates
        .control$interaction <- 0L # focei
      }
      .control$covMethod <- 0L # ""
      warning("no population parameters to estimate; changing to a EBE estimation", call. = FALSE)
    }
  } else if (length(.est$name) == 1L) {
    .minfo("only one parameter to estimate, using stats::optimize")
    .control$outerOpt <- -1L
    .control$outerOptFun <- .optimize
    .control$normType <- 6L # "constant"
    .control$outerOptTxt <- "stats::optimize"
    # internal and one-dimensional: never downgrades fast on a round trip
    .control$outerOptGradient <- NA
    .control$outerOptBounded <- TRUE
    .control$outerOptHessian <- NA
  }
  .foceiAssertInnerLbfgsb3c(.control$innerOpt)
  # before the downgrades below, which then apply to an auto-picked fast=TRUE too
  .control <- .foceiResolveFastAuto(.control, .ui, env, if (fastAuto) type else "")
  .optimHess <- any(.ui$predDfFocei$distribution != "norm")
  if (length(.optimHess) != 1) {
    .optimHess <- FALSE
  }
  .control$needOptimHess <- .optimHess
  # a linCmt() lag with a covariate stays analytic only when the data keeps it constant (.foceiLinCmtLag())
  if (isTRUE(.control$fast) && .foceiUsesLinCmt(.ui)) {
    .foceiNoteConstCovs(.ui, env$data)
  }
  if (.control$needOptimHess) {
    .control$interaction <- 0L
    # innerOpt="auto" resolves to n1qn1 here, which cannot honor a quasi-Newton
    # hessianMethod.  foceiSetup_ refuses this too, but catching it before the
    # fit starts keeps the reason from being reported as "Could not fit data".
    if (.control$innerOpt == 4L) {
      .foceiAssertHessianMethod(.control$hessianMethod, 1L, note = " (\"auto\" picks \"n1qn1\" here)")
    }
    # A log-likelihood / generalized endpoint has no Gaussian add/prop a/B/c error
    # machinery.  But rx_pred_ IS the per-observation log-density, so the analytic outer
    # gradient differentiates it directly (gradPooledCoreLL, exact inner Hessian +
    # fd2 dH/dtheta) -- keep fast=TRUE for models in that scope.  Only downgrade the
    # out-of-scope cases (censoring, nAGQ>1, IOV), where the augmented `..outer` model
    # cannot supply the gradient and the fit uses finite
    # differences.  (linCmt() models are downgraded below.)
    # Censored data only stays fast when the outer model can carry the prediction and
    # variance of a censored row (.foceiLapCensOk: Gaussian or t/Cauchy endpoints,
    # #1902/#1911), and adjointGrad seeds the censored density itself.
    # `.foceiLLGradInScope()` only sees the model, so the data is checked here.
    # (adjointGrad keeps `fast` where the Laplace adjoint seeds the censored density itself; the core takes the
    # finite-difference inner Hessian for such data either way)
    .censAdj <- isTRUE(.control$adjointGrad) && is.null(.foceiLapAdjCensWhy(.ui))
    if (
      isTRUE(.control$fast) &&
        (!.foceiLLGradInScope(.ui) ||
          (.nlmixrDataHasCens(env$data) && !.foceiLapCensOk(.ui) && !.censAdj))
    ) {
      .minfo("log-likelihood endpoint: the analytic 'fast' gradient does not apply -- using fast = FALSE")
      # an old rxode2 / rxode2lincmt is one way out of scope; say so here, the linCmt() branch below is not reached
      if (.foceiLinCmtNoSecondOrder(.ui)) {
        .foceiLinCmtWarnOldLincmt(.ui)
      }
      .control <- .foceiDowngradeFast(.control)
    }
  }
  # Mixture models are out of the fast path until the outer gradient has a proper
  # treatment for them.  The mixture objective is a sum of component likelihoods
  # WEIGHTED by each component's probability, so the outer gradient needs the
  # weighted per-component contributions -- it is not "the eta of the winning
  # component".  Both simple readings are wrong: indexing inds_focei[_id] takes
  # component 0 regardless of which won, and picking the winner still drops the
  # probability weighting and the derivative of the weights themselves.
  if (
    isTRUE(.control$fast) &&
      isTRUE(tryCatch(length(.ui$thetaMixIndex) > 0L, error = function(e) FALSE))
  ) {
    .minfo("mixture model: the analytic 'fast' gradient does not apply yet -- using fast = FALSE")
    .control <- .foceiDowngradeFast(.control)
  }
  # linCmt() has no symbolic state sensitivities, so the augmented `..outer` model
  # cannot be built -- downgrade fast once here (plain focei gradient) instead of
  # re-attempting the symengine build on every outer-gradient call.
  if (isTRUE(.control$fast) && .foceiLinCmtNoSecondOrder(.ui)) {
    .why <- .foceiLinCmtTimingWhy(.ui)
    .minfo(
      paste0(
        "linCmt() model: the analytic 'fast' gradient does not apply",
        if (is.null(.why)) "" else paste0(" (", .why, ")"),
        " -- using fast = FALSE"
      )
    )
    .foceiLinCmtWarnOldLincmt(.ui)
    .control <- .foceiDowngradeFast(.control)
  }
  # the analytic gradient reads the same second-order linCmt() sensitivities as the exact inner Hessian
  if (isTRUE(.control$fast)) {
    .why <- .foceiLinCmtReadsWhy(.ui, env$data)
    if (!is.null(.why)) {
      .minfo(paste0("linCmt(): the analytic 'fast' gradient does not apply -- using fast = FALSE (", .why, ")"))
      .control <- .foceiDowngradeFast(.control)
    }
  }
  if (isTRUE(.control$fast) && .foceiUsesLagVar(.ui)) {
    .minfo("lag() of a calculated variable: the analytic 'fast' gradient does not apply -- using fast = FALSE")
    .control <- .foceiDowngradeFast(.control)
  }
  if (isTRUE(.control$fast) && .foceiUsesAr(.ui)) {
    .minfo("ar() residual: the analytic 'fast' gradient does not apply -- using fast = FALSE")
    .control <- .foceiDowngradeFast(.control)
  }
  # matExp() models: the inner model now solves natively via rxode2's
  # matrix-exponential driver (#860, .sensMatExpNative()), which forces the
  # whole fit's shared pooled-solve method to method="indLin" (see
  # .foceiOptEnvAssignTol()).  foceiCovAnalytic.R's augmented `..outer`
  # gradient model is a SEPARATE, still ODE-flattened build (out of #860's
  # scope, tracked in #861/#862) that shares the same pool -- solving it
  # under method="indLin" reads it as matExp() text it is not, giving a
  # zero/garbage analytic gradient.  Downgrade fast once here, same pattern
  # as the linCmt()/mixture/log-likelihood cases above.
  #
  # EXCEPT a mu-referenced/IRLS or non-interaction (foce) fit with an
  # indLin() forcing term (matMM-style Michaelis-Menten): .sensEtaOrTheta()
  # itself falls back to the ODE flatten for those combinations (see
  # rxUiGet.foceiEtaS()/.foceiMatExpForcingOk()), so the inner model there
  # is NOT matExp-native and needs no downgrade -- matching this check to
  # that decision exactly, rather than to "matExp() appears in the model
  # text", avoids downgrading fast=TRUE for a case that never needed it.
  if (isTRUE(.control$fast)) {
    .mv0 <- rxode2::rxModelVars(.ui)
    if (is.list(.mv0$indLin) && length(.mv0$indLin) == 4L) {
      .isForcingFlattened <- !is.null(.mv0$indLin$f) &&
        (isTRUE(!identical(.control$muModel, "none") && isTRUE(.control$muRefCovAlg)) ||
          !isTRUE(if (is.null(.control$interaction)) TRUE else .control$interaction))
      if (!.isForcingFlattened) {
        .minfo("matExp() model: the analytic 'fast' gradient does not apply -- using fast = FALSE")
        .control <- .foceiDowngradeFast(.control)
      }
    }
  }
  if (isTRUE(.control$fastAuto) && isTRUE(.control$fast)) {
    .minfo(paste0(
      "closed-form model: analytic outer gradient (fast=TRUE) with outerOpt='",
      .control$outerOptTxt,
      "'"
    ))
  }
  # BFGS curvature crawls on linCmt(): trust's "auto" reseeds it from the exact outer Hessian (#2096)
  .control$outerTrustAutoHybrid <- isTRUE(.control$fast) && .foceiUsesLinCmt(.ui)
  # Prior spec (nlmixr2/nlmixr2est#929): built once here, from whatever this ui
  # declares in ini({}); a thin no-op (NULL) for a model with none.  Assigned
  # with `[<-`, not `$<-`/`[[<-`, so a NULL spec still occupies the "priorSpec"
  # slot instead of being dropped -- the C++ setup reads the element by name and
  # must not see a missing key.  The gate (.nlmixr2AssertPriors(), R/priors.R)
  # has already refused anything the dispatched est= method cannot use before
  # .foceiFamilyControl() runs, so every term reaching this build is one the
  # calling family accepted.
  #
  # foceiControl(priorMethod=) defaults to "auto" (.nlmixr2PriorMethod()'s
  # read of the ini({}) syntax); every family control constructor forwards
  # it to foceiControl() through its own "..." (agqControl(), focepControl(),
  # ...), so this is the one place that needs to read it.  An explicit,
  # non-"auto" choice that the model's priors cannot express under it (e.g.
  # priorMethod="tnpri" on an invWishart() prior) errors out of
  # rxPriorBuildSpec() itself, here, before any estimation starts.
  .priorMethod <- .control$priorMethod
  if (is.null(.priorMethod)) {
    .priorMethod <- "auto"
  }
  # under an outer saem fit the prior already rides the likelihood penalty
  if (.likPenaltyPriorActive()) {
    .priorMethod <- "none"
  }
  # (an output pass runs on a fresh env; its caller recorded the model as written)
  .written <- if (inherits(env, "output")) nlmixr2global$nlmixr2EstEnv else env
  .control["priorSpec"] <- list(.nlmixr2BuildPriorSpec(.ui, method = .priorMethod, fit = .written))
  if (!is.null(.control$priorSpec)) {
    # FOCEi's shared C++ kernel evaluates a prior on a population parameter
    # AND on an omega element (any of the "general"/"nwpri"/"tnpri"
    # conventions -- foceiPriorEval()/foceiCurrentOmega(), src/inner.cpp;
    # the latter recovers a live Omega from op_focei.omegaInv for every
    # method, not just est="fo", where op_focei.omega itself is populated).
    #
    # fast=TRUE's analytic outer gradient has both a d/dtheta log p(theta)
    # term (foceiPriorGradAdd()) and a d/d(omega theta_k) log p(omega) term
    # (foceiPriorOmegaGradAdd(), reusing the SAME estimation-scale
    # derivatives -- d.omegaInv/tr.28 from the model's _rxInv handle --
    # FOCEi's own (non-prior) omega gradient already relies on) -- so it
    # needs no downgrade here, consistent with the rest of this package's
    # FOCEi family using symbolic/analytic derivatives throughout, not
    # finite differences, wherever one is available. (A prior referencing a
    # theta a mu-referenced family profiles out of the outer problem is the
    # one case the theta term cannot attribute; src/inner.cpp's
    # priorSpecThetaReachable() detects that at setup and declines to FD
    # for just that fit, so it is never silently wrong -- but it is not
    # something to special-case here. Omega elements are never profiled out
    # this way.)
    #
    .control <- .foceiPriorCovControl(.control)
  } else if (.covMethodPriorMoved(.control)) {
    # a control a prior fit moved to "r", reused on a model without priors
    .control$covMethod <- 1L
  }
  .control <- .foceiEtaPriorWeightControl(.ui, .control, noOuter = noOuter)
  assign("control", .control, envir = .ui)
}

#' Did a prior move this control's default covMethod to "r"?
#'
#' @param control FOCEi-family control
#' @return single logical
#' @noRd
.covMethodPriorMoved <- function(control) {
  identical(control$covMethodExplicit, FALSE) &&
    identical(as.integer(control$covMethod), 2L) &&
    !identical(control$covType, "analytic")
}

#' Covariance method of a fit whose model carries priors
#'
#' The objective includes the prior but the per-subject scores in S do not, so
#' the sandwich understates the posterior variance; R^-1 (the Laplace
#' approximation of the posterior) is used instead (#1989).  The analytic
#' R-matrix has no prior term, so it falls back to the finite-difference R.
#'
#' @param control FOCEi-family control
#' @return control with `covMethod`/`covType` adjusted
#' @noRd
.foceiPriorCovControl <- function(control) {
  if (identical(control$covType, "analytic")) {
    .minfo("prior distribution(s): analytic covariance does not apply yet -- using covMethod = \"r\"")
    control$covType <- "fd"
    control$covMethod <- 2L
    return(control)
  }
  .slot <- as.integer(control$covMethod)
  if (identical(.slot, 1L) && !isTRUE(control$covMethodExplicit)) {
    .minfo("prior distribution(s): S omits the prior -- using covMethod = \"r\"")
    control$covMethod <- 2L
  } else if (identical(.slot, 1L) || identical(.slot, 3L)) {
    .covWarn(paste0("covMethod \"", .covMethodFromSlot(.slot), "\" omits the prior from S; \"r\" includes it"))
  }
  control
}

#' Get the cmt() and dvid() lines
#'
#' @param ui rxode UI
#' @return cmt() and dvid() string
#' @author Matthew L. Fidler
#' @noRd
.foceiToCmtLinesAndDvid <- function(ui) {
  .cmtLines <- ui$cmtLines
  paste(
    c(
      "",
      vapply(
        seq_along(.cmtLines),
        function(i) {
          deparse1(.cmtLines[[i]])
        },
        character(1),
        USE.NAMES = FALSE
      ),
      deparse1(ui$dvidLine)
    ),
    collapse = "\n"
  )
}
#' Calculate the parameter history
#'
#' @param .ret return data
#' @return parameter history data frame
#' @noRd
#' @author Matthew L. Fidler
.parHistCalc <- function(.ret) {
  .tmp <- .ret$parHistData
  # an unscaled estimator (scaleTypeNone, e.g. vae) emits no "Unscaled" rows --
  # its "Scaled" rows already hold the natural-scale values
  .type <- if (any(.tmp$type == "Unscaled")) "Unscaled" else "Scaled"
  .tmp <- .tmp[.tmp$type == .type, names(.tmp) != "type"]
  .iter <- .tmp$iter
  .tmp <- .tmp[, names(.tmp) != "iter"]
  data.frame(iter = .iter, .tmp, check.names = FALSE)
}

#' Setup the par history information
#'
#' @param .ret Return data
#' @return Nothing called for side effects
#' @author Matthew L. Fidler
#' @noRd
.foceiSetupParHistData <- function(.ret) {
  if (exists("parHistData", envir = .ret)) {
    .ret$parHistData$type <- factor(
      .ret$parHistData$type,
      levels = c(
        "Gill83 Gradient",
        "Mixed Gradient",
        "Forward Difference",
        "Central Difference",
        "Scaled",
        "Unscaled",
        "Back-Transformed",
        "Forward Sensitivity",
        "Analytic Gradient",
        "Analytic Gradient (relaxed)",
        "Analytic Gradient (finite difference)",
        "Analytic Gradient (Chartrand)"
      )
    )
    .ret$parHistData$iter <- as.integer(.ret$parHistData$iter)
    .ret$parHist <- .parHistCalc(.ret)
  }
}
#' Strip fastmatch properties out of matrix dimensions
#'
#' @param mat matrix, data.frame list or other object to process
#' @return matrix with fastmatch attributes removed from dimnames, if
#'   the object is a list of matrices, it also strips the fastmatch
#'   attributes from each matrix
#' @noRd
#' @author Matthew L. Fidler
.stripFastmatchItem <- function(mat) {
  if (inherits(mat, "data.frame")) {
    for (.n in names(mat)) {
      attr(mat[[.n]], ".match.hash") <- NULL
    }
    return(mat)
  }
  if (is.list(mat)) {
    # the list keeps its own attributes: a nested omega is a "lotri" list,
    # which rxode2 reads by its class
    .a <- attributes(mat)
    .ret <- lapply(unclass(mat), .stripFastmatchItem)
    attributes(.ret) <- .a
    return(.ret)
  }
  if (is.character(mat)) {
    .ret <- mat
    attr(.ret, ".match.hash") <- NULL
    return(.ret)
  }
  if (!is.matrix(mat)) {
    return(mat)
  }
  .dn <- dimnames(mat)
  attr(.dn[[1]], ".match.hash") <- NULL
  attr(.dn[[2]], ".match.hash") <- NULL
  dimnames(mat) <- .dn
  mat
}

#' Strips fastmatch hash from dimnames
#'
#'
#' @param ret fit environment to modify
#' @return modified fit environment (though since it is in an environment, it is modified in place)
#' @noRd
#' @author Matthew L. Fidler
.stripFastmatchHash <- function(ret) {
  for (v in c("omega", "phiC", "phiH")) {
    if (exists(v, ret)) {
      ret[[v]] <- .stripFastmatchItem(ret[[v]])
    }
  }
  .ui <- ret$ui
  for (v in c("predDf", "muRefDataFrame", "level")) {
    .ui[[v]] <- .stripFastmatchItem(.ui[[v]])
  }
  .ui$control <- NULL
  ret$ui <- .ui
  ret
}

#' Drop a covariance that is not a matrix of the proper form
#'
#' NA is accepted only for whole ill-identified parameter rows and columns (see
#' `.nlmixr2RobustCov()`, R/cov.R); any other missingness is malformed.  The
#' dropped matrix stays in `env$covDebug`.
#' @param env fit environment
#' @return invisibly `NULL`
#' @noRd
.foceiDropMalformedCov <- function(env) {
  if (is.null(env$cov)) {
    return(invisible())
  }
  .validCov <- checkmate::testMatrix(
    env$cov,
    min.rows = 1,
    row.names = "strict",
    col.names = "strict"
  )
  if (.validCov && anyNA(env$cov)) {
    .bad <- which(is.na(diag(env$cov)))
    .good <- setdiff(seq_len(nrow(env$cov)), .bad)
    .validCov <- length(.bad) > 0 &&
      all(is.na(env$cov[.bad, , drop = FALSE])) &&
      all(is.na(env$cov[, .bad, drop = FALSE])) &&
      !anyNA(env$cov[.good, .good, drop = FALSE])
  }
  if (!.validCov) {
    env$covDebug <- env$cov
    .minfo(paste0("covariance not in proper form, can access value in ", crayon::bold$blue("$covDebug")))
    .covWarn("covariance not in proper form, can access value in $covDebug")
    env$cov <- NULL
  }
  invisible()
}

#' Record the covariates that are constant within every subject
#' @param ui rxode2 ui
#' @param data the fit's data
#' @return invisibly NULL; sets the internal control `foceiConstCovs`
#' @noRd
.foceiNoteConstCovs <- function(ui, data) {
  .cv <- tryCatch(ui$allCovs, error = function(e) character(0))
  # without readable data every covariate may vary: no note of an earlier fit stays
  .rd <- tryCatch(as.data.frame(data), error = function(e) NULL)
  .const <- .cv[!vapply(.cv, .linCmtCarryMayVary, logical(1), data = .rd)]
  rxode2::rxAssignControlValue(ui, "foceiConstCovs", if (length(.const) > 0L) .const)
  invisible(NULL)
}

.foceiFamilyReturn <- function(env, ui, ..., method = NULL, est = "none", addFoceiObjf = NA, restart = FALSE) {
  .control <- ui$control
  .control$est <- est
  ui$control <- .control
  # Analytic covariate-coefficient reuse (fast=TRUE): the eta-scaling of a mu-ref
  # covariate coefficient is exact only for a covariate constant within each subject.
  # The augmented outer model is built inside `ui$foceiOptEnv` (below) BEFORE
  # .foceiPreProcessData() creates .env$dataSav, so the constant-covariate set must be
  # on ui$control *now* to be seen by rxGetControl(ui, "foceiConstCovs") at build time
  # (same stash-before-build pattern the mu-ref groups use in rxUiGet.foceiOptEnv).
  # Computed from the raw dataset: etTrans only drops whole no-observation subjects and
  # carries covariates forward, so raw-constant => dataSav-constant (safe/conservative:
  # being wrong can only *drop* reuse, never wrongly enable it on a time-varying covariate).
  .foceiNoteConstCovs(ui, env$data)
  # censored rows get their own arguments in the ll() outer model, built before the data is processed
  rxode2::rxAssignControlValue(ui, "foceiOuterCens", .nlmixrDataHasCens(env$data))
  # every fit says its declines once: a ui from an earlier fit (a refit) starts again; a restart of this
  # fit without adjointGrad keeps that reason and does not repeat the ones already said
  .foceiDeclinesReset(ui, restart)
  # (nor does what an earlier fit's solve or build noted name this fit's decline)
  if (!isTRUE(restart)) {
    .foceiAnalyticNote(NULL)
  }
  .foceiHess2Prepare(ui, env$data)
  # the adjoint first: a declined adjointGrad gives back the outer optimizer the sweep reads
  .foceiAdjointPrepare(ui, env$data)
  .foceiHessianSweepPrepare(ui, env$data)
  # data whose events need rxode2's full-grid event jumps stays unpruned
  if (isTRUE(rxode2::rxGetControl(ui, "dropZeroSens", FALSE))) {
    .foceiSensPruneDeclines(ui, env$data)
  }
  # linCmt() sensitivity carry (3b): the carry recurrence steps once per
  # dose/observation row and does not model the steady-state fixed-point
  # reset, and likInner0's lhs walk skips evid=2 rows (unlike the solve),
  # so ss or evid=2 data would silently desync the carry.  Data-aware
  # fallback to the standard gradient, stashed before the model build.
  local({
    if (!identical(rxode2::rxGetControl(ui, "linCmtSensCarry", "auto"), "auto")) {
      return(invisible(NULL))
    }
    if (!.rxFoceiLinCmtCarryCapable()) {
      return(invisible(NULL))
    }
    .rd <- tryCatch(as.data.frame(env$data), error = function(e) NULL)
    if (is.null(.rd)) {
      return(invisible(NULL))
    }
    # "linear" covariate interpolation cannot be represented by linCmt()'s
    # one-sample-per-row evaluation: with a data-confirmed time-varying
    # covariate on an eligible pair this is an error, not a silent skip
    .interp <- rxode2::rxGetControl(ui, "rxControl", NULL)$covsInterpolation
    if (identical(as.integer(.interp), 0L) || identical(.interp, "linear")) {
      .s <- ui$foceiEtaS
      .rxFoceiLinCmtCarryEligible(
        list(ui),
        .s,
        paste0("ETA_", seq_len(.s$..maxEta), "_"),
        data = .rd,
        interpolation = "linear",
        render = FALSE
      )
      return(invisible(NULL))
    }
    # only warn when the model would actually have used the carry
    .pairs <- tryCatch(.foceiLinCmtCarryPairs(ui), error = function(e) NULL)
    if (is.null(.pairs) || nrow(.pairs) == 0L) {
      return(invisible(NULL))
    }
    .why <- .linCmtCarryDataWhy(.pairs, .foceiDoseData(ui, .rd))
    if (!is.null(.why)) {
      rxode2::rxAssignControlValue(ui, "linCmtSensCarry", "none")
      warning(.why, ": linCmt() carry gradient off for this fit", call. = FALSE)
    }
  })
  # Building the optimization environment (`ui$foceiOptEnv`) is where the
  # symengine translation, sensitivity generation, and rxode2 compilation
  # happen -- the bulk of setup cost.  It is timed as "setup" (matching the
  # historical setupTime, which was measured around rxSymPySetupPred) so it is
  # not silently absorbed into the "other" bucket.
  # The models' C compiles run in the background while the setup goes on
  # (unless options(rxode2.compile.async = FALSE)); all are joined before the
  # fit (.foceiFitInternal).
  .asyncOwn <- FALSE
  on.exit(if (.asyncOwn) try(.foceiCompileAsyncEnd(), silent = TRUE), add = TRUE)
  .asyncOwn <- .foceiCompileAsyncBegin(.nlmixr2estCompileCores(ui))
  if (!identical(rxode2::rxGetControl(ui, "muModel", "none"), "none")) {
    # the mu-referenced regression uses baseline covariates, so time-varying
    # ones stay with the outer optimizer
    .nlmixrSetMuRefTimeVarying(ui, .muRefTimeVarying(env$data, ui))
    on.exit(.nlmixrRmMuRefTimeVarying(ui), add = TRUE)
  }
  .env <- nlmixrWithTiming("setup", {
    ui$foceiOptEnv
  })
  .env$table <- env$table
  .data <- env$data
  .env$ui <- ui
  .env$est <- est
  if (.asyncOwn) {
    .env$compileAsyncOwn <- TRUE
  }
  if (!is.null(.env$control)) {
    .env$control$est <- est
  }
  nlmixrWithTiming("setup", {
    .foceiPreProcessData(.data, .env, ui, .control$rxControl)
  })
  # Mu-referenced-FOCEI-family (mfocei/ifocei/...): the covariate
  # *values* matrix needs the dataset, which only exists after
  # .foceiPreProcessData() populates .env$dataSav -- the index arrays
  # (foceiMuGroupTheta/Eta/CovTheta/...) were already wired in
  # rxUiGet.foceiOptEnv() (UI-only, no dataset needed).
  if (exists(".muGroupCovNames", envir = ui)) {
    .muGroupCovNames <- get(".muGroupCovNames", envir = ui)
    if (length(.muGroupCovNames) > 0L) {
      .ctl <- .env[["control"]]
      .ctl$foceiMuGroupCovData <- .muRefCppCovData(.muGroupCovNames, .env[["dataSav"]])
      .env[["control"]] <- .ctl
    }
  }
  .foceiDropMalformedCov(.env)
  if (.control$nAGQ > 0) {
    .ag <- .agqRuleGrid(length(ui$eta), .control)
    .env$agqLabel <- .agqRuleLabel(.control)
    .env$aqn <- as.integer(.ag$n)
    .env$qx <- .ag$x
    .env$qw <- .ag$w
    .env$qcenter <- match(.control$agqCenter, c("mode", "start", "prior"), 1L) - 1L
    .env$qstart <- .agqStartGridFor(.control$agqStartGrid, .env$qcenter, .env$idLvl, ui$eta)
    # the cached first node is the current mode, which only a "mode" grid holds
    .env$qfirst <- .ag$first && .env$qcenter == 0L
    .env$nAGQ <- .control$nAGQ
    .env$aqLow <- .control$agqLow
    .env$aqHi <- .control$agqHi
  } else {
    .env$aqn <- 0L
    .env$agqLabel <- ""
    .env$qx <- double(0)
    .env$qw <- double(0)
    .env$qfirst <- FALSE
    .env$qcenter <- 0L
    .env$qstart <- NULL
    .env$nAGQ <- 0L
    .env$aqLow <- -Inf
    .env$aqHi <- Inf
  }
  # Mu-referenced-FOCEI-family (mfocei/ifocei/...): the regression
  # update now runs natively in C++ (updateMuGroups(), src/inner.cpp),
  # driven entirely by the muModel/foceiMuGroup* control values wired in
  # rxUiGet.foceiOptEnv above -- .foceiFitInternal() is called exactly the
  # same way as every other FOCEI-family method, no separate engine.
  # Run the fit (including the mceta Monte-Carlo initial-ETA draws, which pull
  # from rxode2's threefry engine) inside rxWithSeed: the fit is seeded from
  # foceiControl(seed=) and the ambient rxode2/R seed is restored afterward, so
  # a fit is reproducible and never advances/leaks the global seed onto a
  # following fit or estimation method.
  .foceiSeed <- rxode2::rxGetControl(ui, "seed", 42L)
  # the model of an adjointGrad fit declined at build time: the fit starts again as the same call without the flag
  # (the fit of the forward model is not the plain fit: its control was defaulted by the flag)
  .fdWhy <- .env$model$fdWhy
  if (isTRUE(.env$model$stateLag) && !.foceiRxSortsAgain() && !restart) {
    # under "jump" rxode2 has no sensitivity for the lag; under "fd" the differences move the record order
    warning(
      "the derivative of an alag() that reads a state is not available with this rxode2",
      if (identical(rxode2::rxGetControl(ui, "eventSens", "jump"), "fd")) {
        ": the differences of the etas on it may be wrong"
      } else {
        ", so the etas on it stay at 0"
      },
      call. = FALSE
    )
  }
  if (
    isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE)) &&
      is.null(.env$model$outerMeta[["adj"]]) &&
      !isTRUE(.env$model$outerMeta$adjSweepServes)
  ) {
    .foceiAdjointSay(c(.fdWhy, .env$model$outerMeta$adjWhy, "the adjoint model did not build")[1L], ui)
    .foceiAdjointUndo(ui)
    return(.foceiFamilyReturn(env, ui, ..., method = method, est = est, addFoceiObjf = addFoceiObjf, restart = TRUE))
  }
  # (the changes of the request say why themselves)
  if (!is.null(.fdWhy) && .foceiNoSensRestart(ui, .fdWhy)) {
    return(.foceiFamilyReturn(env, ui, ..., method = method, est = est, addFoceiObjf = addFoceiObjf, restart = TRUE))
  } else if (!is.null(.fdWhy) && !restart) {
    .minfo(.fdWhy)
  }
  if (isTRUE(.env$model$outerMeta$adjSweepServes)) {
    .foceiAdjointSweepPolish(ui, .env)
  }
  .probeSnap <- .foceiCollapseProbeSnapshot(.env, .control)
  .ret0 <- rxode2::rxWithSeed(.foceiSeed, rxseed = .foceiSeed, {
    .fit0 <- if (getOption("nlmixr2.retryFocei", TRUE)) {
      # (silent: a refused adjoint solve is said once below, and any other error is re-raised with its message)
      try(.foceiFitInternal(.env), silent = TRUE)
    } else {
      # (an adjoint refusal is a restart whatever nlmixr2.retryFocei says; every other error stays an error)
      tryCatch(
        .foceiFitInternal(.env),
        error = function(e) {
          .x <- structure(conditionMessage(e), class = "try-error", condition = e)
          if (.foceiAdjointRefused(.x)) .x else stop(e)
        }
      )
    }
    .fit0 <- .nlmixrFoceiRestartIfNeeded(.fit0, .env, .control)
    .foceiCollapseProbe(.fit0, .probeSnap, ui, .control)
  })
  if (inherits(.ret0, "try-error") && .foceiAdjointRefused(.ret0)) {
    # rxode2 declined a subject of the adjoint solve at run time: the whole fit runs on the forward gradient
    .foceiAdjointSay(paste0(sub("^adjointGrad: ", "", attr(.ret0, "condition")$message), ", the fit starts again"), ui)
    .foceiAdjointUndo(ui)
    return(.foceiFamilyReturn(env, ui, ..., method = method, est = est, addFoceiObjf = addFoceiObjf, restart = TRUE))
  }
  if (inherits(.ret0, "try-error")) {
    stop("Could not fit data\n  ", attr(.ret0, "condition")$message, call. = FALSE)
  }
  # the probe's re-fit fills its own environment; finish that one
  .env <- .ret0
  .ret <- nlmixrWithTiming("postprocess", {
    .ret <- .ret0
    if (!is.null(method)) {
      .ret$method <- method
    }
    .priorEnvTolFactor <- NULL
    if (is.environment(ui) && exists("foceiEnv", envir = ui, inherits = FALSE)) {
      .priorEnv <- ui$foceiEnv
      if (is.environment(.priorEnv) && exists("tolFactor", envir = .priorEnv, inherits = FALSE)) {
        .priorEnvTolFactor <- .priorEnv$tolFactor
      }
    }
    if (exists("ui", envir = .ret)) {
      ui <- rxode2::rxUiDecompress(get("ui", envir = .ret))
    } else {
      ui <- rxode2::rxUiDecompress(ui)
    }
    if (exists(".predDfFocei", envir = ui)) {
      rm(".predDfFocei", envir = ui)
    }
    ui <- rxode2::rxUiCompress(ui)
    .ret$ui <- ui
    # the C++ side reported the repaired omega the evaluation needed; the fit
    # reports the estimate (.foceiOptEnvSetupBounds())
    if (exists("omegaUnrepaired", envir = .ret, inherits = FALSE)) {
      .om <- .ret$omegaUnrepaired
      dimnames(.om) <- dimnames(.ret$omega)
      .ret$omega <- .om
      rm("omegaUnrepaired", envir = .ret)
    }
    .foceiSetupParHistData(.ret)
    # For mixture models: fix ranef (remove MIXEST), build mixList and mixNum
    .mixFix(.ret, ui)
    if (!all(is.na(ui$iniDf$neta1))) {
      if (exists("etaExpected", envir = .ret)) {
        .etas <- .ret$etaExpected
      } else {
        .etas <- .ret$ranef
      }
      .w <- which(names(.etas) %in% c("mixnum", "MIXEST"))
      if (length(.w) > 0L) {
        .etas <- .etas[, -.w, drop = FALSE]
      }
      .thetas <- .ret$fixef
      .pars <- .Call(`_nlmixr2est_nlmixr2Parameters`, .thetas, .etas)
      .ret$shrink <- .mixOwnedEtaShrink(
        .Call(`_nlmixr2est_calcShrinkOnly`, .ret$omega, .pars$eta.lst, length(.etas$ID)),
        .ret
      )
    }
    assign("est", est, envir = .ret)
    # The FO/FOI estimation path (fo=TRUE, maxOuterIterations>0) returns the fit
    # env with an empty `control` binding, so downstream consumers such as
    # .updateParFixed() would see a NULL control and fall back to defaults
    # (issue #517).  Populate the raw binding from the fit's control so the
    # object carries its control (nmObjGetControl.default then surfaces it).
    if (is.environment(.ret) && !is.null(.control) && is.null(get0("control", envir = .ret, inherits = FALSE))) {
      assign("control", .control, envir = .ret)
    }
    .anRepaired <- .foceiInstallAnalyticCov(.ret)
    # before the full shapes replace covR/covS/covRS
    .foceiCacheThetaCov(.ret, .control)
    # Installing the FD-full covariance replaces $cov with a matrix spanning
    # theta AND omega, but the C++ step has already derived popDf$SE from the
    # native theta-only covariance it discards.  Left alone the fit reports SEs
    # that are not sqrt(diag(fit$cov)), and a setCov() round trip then silently
    # changes them (nlmixr2extra#125).
    .foceiDeclinesFinish(ui, .ret, .control)
    .foceiCovGradNote(.ret, .control)
    .foceiCovSweepNote(.ret, .control)
    .fdFullInstalled <- .foceiInstallFdFullCov(.ret)
    .foceiWarnConditionalCov(.ret, .control)
    # both installers replace $cov with a matrix on the mlogit estimation scale;
    # rotate the mixture block before .updateParFixed() derives SEs from it
    .mixInstallProbScaleCov(.ret)
    .updateParFixed(.ret)
    # an analytic covariance that replaced a repaired R: the native SEs were the repaired R's
    if (isTRUE(.fdFullInstalled) || isTRUE(.anRepaired)) {
      .updateParFixedRefreshSeFromCov(.ret, .ret$cov)
    }
    if (!exists("table", .ret)) {
      .ret$table <- tableControl()
    }
    .nlmixr2FitUpdateParams(.ret)
    .ret$IDlabel <- rxode2::.getLastIdLvl()
    .idLvl <- if (exists("idLvl", envir = .ret)) .ret$idLvl else character(0)
    if (exists("tolFactor", envir = .ret)) {
      .tf <- .ret$tolFactor
      if (length(.tf) == length(.idLvl)) {
        .tf <- setNames(.tf, .idLvl)
      }
      .ret$tolFactor <- .tf
    }
    if (!is.null(.priorEnvTolFactor) && length(.priorEnvTolFactor) == length(.idLvl)) {
      .foceiTf <- if (exists("tolFactor", envir = .ret)) {
        unname(.ret$tolFactor)
      } else {
        rep(1.0, length(.priorEnvTolFactor))
      }
      .ret$tolFactor <- setNames(pmax(.foceiTf, .priorEnvTolFactor), .idLvl)
    }
    if (exists("skipTable", envir = .ret)) {
      if (is.na(.ret$skipTable)) {} else if (.ret$skipTable) {
        .control$calcTables <- FALSE
      }
    }
    assign("skipCov", .env$skipCov, envir = .ret)
    nmObjHandleModelObject(.ret$model, .ret)
    if (isTRUE(.ret$control$detHessFd)) {
      # chosen by .foceiFamilyControl(), not by the user: the fit keeps the control it was given
      .ret$control$detHessian <- "focei"
      .ret$control$detHessFd <- NULL
    }
    # (`.ret$control` of another method, e.g. nlm, is that method's control, not the one stored here)
    .ctl <- get("control", envir = .ret)
    if (isTRUE(.ctl$llHess2)) {
      # set by .foceiHess2Prepare()
      .ctl$llHess2 <- NULL
    }
    assign("control", .ctl, envir = .ret)
    nmObjHandleControlObject(.ctl, .ret)
    .ret
  })
  nlmixr2global$currentTimingEnvironment <- .ret # add environment for updating timing info
  if (.control$calcTables) {
    .tmp <- try(
      addTable(.ret, updateObject = "no", keep = .ret$table$keep, drop = .ret$table$drop, table = .ret$table),
      silent = TRUE
    )
    if (inherits(.tmp, "try-error")) {
      .tablesDroppedSet(.ret, TRUE)
      warning("error calculating tables, returning without table step", call. = FALSE)
    } else {
      .ret <- .tmp
      .iwresShrinkWarn(.ret$shrink)
    }
  }
  assign("sessioninfo", .sessionInfo(), envir = .env)
  nlmixrWithTiming("compress", {
    if (exists("saem", .env)) {
      .saem <- get("saem", envir = .env)
      .saemCfg <- attr(.saem, "saem.cfg")
      # Delete unneeded variables
      .saemCfg2 <- list()
      # res.mod is kept because calc.2LL()/calc.COV() need it to tell an ll()
      # observation from a normally-distributed one; omegaShareSubpop tells
      # calc.2LL() which etas a mixture component owns; evt is the event matrix
      # the kernel solved with, which the fit's own model cannot rebuild for an
      # IOV fit (the occasion column is a covariate of the rewritten model only);
      # addProp/propT give calc.2LL() the kernel's residual SD form
      for (.v in c(
        "i1",
        "i0",
        "nphi1",
        "nphi0",
        "N",
        "ntotal",
        "ix_endpnt",
        "y",
        "nmc",
        "niter",
        "nPhase1",
        "opt",
        "inits",
        "Mcovariables",
        "res.mod",
        "omegaShareSubpop",
        "evt",
        "penMap",
        "penTheta0",
        "penEtaOrd",
        "saemMstep",
        "residLogW",
        "resW",
        "propZero",
        "addProp",
        "propT"
      )) {
        .saemCfg2[[.v]] <- .saemCfg[[.v]]
      }
      attr(.saem, "saem.cfg") <- .saemCfg2
      rm(list = "saem", envir = .env)
      .env$saem0 <- .saem
    }
    if (.control$compress) {
      for (.item in c("origData", "parHistData", "phiM")) {
        if (exists(.item, .env)) {
          .obj <- get(.item, envir = .env)
          .size <- utils::object.size(.obj)
          .type <- rxode2::rxGetDefaultSerialize()
          # older rxode2 could return qs2/qdata here; those formats are no
          # longer written (stringfish/qs2 dependency dropped)
          if (!(.type %in% c("base", "bzip2", "xz"))) {
            .type <- "bzip2"
          }
          .objC <- switch(
            .type,
            bzip2 = {
              memCompress(serialize(.obj, NULL), type = "bzip2")
            },
            xz = {
              memCompress(serialize(.obj, NULL), type = "xz")
            },
            base = {
              serialize(.obj, NULL)
            }
          )
          .size2 <- utils::object.size(.objC)
          if (.size2 < .size) {
            .size0 <- (.size - .size2)
            .malert("compress {  .item } in nlmixr2 object, save { .size0 }")
            assign(.item, .objC, envir = .env)
          }
        }
      }
    }
    for (.item in c(
      "adj",
      "adjLik",
      "diagXformInv",
      "etaMat",
      "etaNames",
      "fullTheta",
      "scaleC",
      "gillRet",
      "gillRetC",
      "xform",
      "lower",
      "noLik",
      "objf",
      "OBJF",
      "rxInv",
      "scaleC",
      "se",
      "skipCov",
      "thetaFixed",
      "thetaIni",
      "thetaNames",
      "upper",
      "xType",
      "IDlabel",
      "ODEmodel",
      "model",
      # times
      "optimTime",
      "setupTime",
      "covTime",
      "parHist",
      "dataSav",
      "idLvl",
      "theta",
      "missingTable",
      "missingControl",
      "missingEst"
    )) {
      if (exists(.item, .env)) {
        rm(list = .item, envir = .env)
      }
    }
    assign("ui", rxode2::rxUiCompress(.env$ui), envir = .env)
  })
  .nAGQ <- tryCatch(.ret$foceiControl$nAGQ, error = function(e) 0L)
  if (is.na(addFoceiObjf)) {
    # a FOCE fit (interaction = 0: posthoc, ifoce, mfoce, ...) keeps its own
    # objective; the output pass forces interaction = 0 and asks explicitly
    .interaction <- tryCatch(.ret$foceiControl$interaction, error = function(e) 1L)
    addFoceiObjf <- !identical(as.integer(.interaction), 0L)
  }
  if (any(names(.ret) == "CWRES") && regexpr("^fo", est) == -1 && !isTRUE(.nAGQ > 0) && addFoceiObjf) {
    # focei is available; add objective function.  Quadrature fits (laplace/agq,
    # nAGQ > 0) keep their own objective row active; use setOfv(fit, "focei") to
    # add the focei objective explicitly.
    .setOfvFo(.ret, "focei")
  }
  .postFinalObjectHooksRun(.ret)
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.focei <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiIovNoCor(.ui, " for the estimation routine 'focei'", .var.name = .ui$modelName)
  if (!rxode2hasLlik()) {
    rxode2::assertRxUiTransformNormal(.ui, " for the estimation routine 'focei'", .var.name = .ui$modelName)
  }
  .foceiFamilyControl(env, ...)
  on.exit({
    if (is.environment(.ui) && exists("control", envir = .ui, inherits = FALSE)) {
      rm("control", envir = .ui)
    }
  })
  .ui <- env$ui
  .ret <- .foceiFamilyReturn(env, .ui, ..., est = "focei")
  .ret
}
attr(nlmixr2Est.focei, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.focei, "nlmixr2Priors") <- "general"
attr(nlmixr2Est.focei, "covPresent") <- TRUE
attr(nlmixr2Est.focei, "unbounded") <- .foUnbounded
attr(nlmixr2Est.focei, "iov") <- TRUE

#' Does a fit hold the ETAs it was given?
#'
#' TRUE for `maxInnerIterations = 0`: the objective is evaluated at those ETAs,
#' which are not its conditional modes.  The refits that only report a fit's
#' modes say so with `covMaxInnerIterations` (`.setCovRefit()`,
#' `.foceiObjGradRefit()`) and are not held.  Neither is FO (`fo = TRUE`),
#' which takes no inner search by design.  The C++ gradient uses the same
#' rule (`foceiEtasHeld`).
#' @param control a `foceiControl()`
#' @return logical
#' @noRd
.foceiEtasHeld <- function(control) {
  !isTRUE(as.logical(control$fo)) &&
    identical(as.integer(control$maxInnerIterations), 0L) &&
    is.null(control$covMaxInnerIterations)
}

#' Warn that a fit's finite-difference covariance held its ETAs fixed
#'
#' With `maxInnerIterations = 0` a fit evaluates the ETAs it is given instead of
#' optimizing them, and so do the legs of its finite-difference covariance:
#' they differentiate the objective at those ETAs, a covariance conditional on
#' them, where the covariance of the marginal likelihood re-optimizes the ETAs
#' at every leg.  The refits that hold the ETAs only to report them ask for
#' marginal legs (`covMaxInnerIterations`, `.setCovRefit()`) and are not warned
#' about.
#' @param env fit environment, after the covariance is installed
#' @param control the control the fit ran with
#' @return invisibly `NULL`
#' @noRd
.foceiWarnConditionalCov <- function(env, control) {
  if (
    !.foceiEtasHeld(control) ||
      is.null(env$etaObf) ||
      !is.matrix(env$cov) ||
      !nzchar(.covFdType(env$covMethod))
  ) {
    return(invisible())
  }
  .covWarn(sprintf("\"%s\" is conditional on the ETAs; setCov() gives the marginal", env$covMethod))
  invisible()
}

#' Add objective function line to the return object
#'
#' @param ret Return object
#' @param objDf Objective function data frame to add
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.addObjDfToReturn <- function(ret, objDf) {
  if (inherits(ret, "nlmixr2FitData")) {
    ret <- attr(class(ret), ".foceiEnv")
  }
  .objDf1 <- get("objDf", ret)
  if (any(names(.objDf1) == "Condition#(Cov)")) {
    if (!any(names(objDf) == "Condition#(Cov)")) {
      objDf[["Condition#(Cov)"]] <- NA_real_
    }
  } else if (any(names(objDf) == "Condition#(Cov)")) {
    if (!any(names(.objDf1) == "Condition#(Cov)")) {
      .objDf1[["Condition#(Cov)"]] <- NA_real_
    }
  }
  if (any(names(.objDf1) == "Condition#(Cor)")) {
    if (!any(names(objDf) == "Condition#(Cor)")) {
      objDf[["Condition#(Cor)"]] <- NA_real_
    }
  } else if (any(names(objDf) == "Condition#(Cor)")) {
    if (!any(names(.objDf1) == "Condition#(Cor)")) {
      .objDf1[["Condition#(Cor)"]] <- NA_real_
    }
  }
  assign("objDf", rbind(.objDf1, objDf), envir = ret)
}


#' @rdname nlmixr2Est
#' @export
nlmixr2Est.output <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'output'", .var.name = .ui$modelName)
  if (!rxode2hasLlik()) {
    rxode2::assertRxUiTransformNormal(.ui, " for the estimation routine 'output'", .var.name = .ui$modelName)
  }

  .foceiFamilyControl(env, ..., fastAuto = FALSE, noOuter = TRUE)
  # The pass evaluates the FOCE objective at the ETAs it is given.  A covariance
  # refit (setCov(), getVarCov()) differentiates the fit's own likelihood
  # instead, so it keeps the control's interaction; it is the caller that asks
  # for marginal covariance legs (covMaxInnerIterations, see .setCovRefit()).
  if (is.null(rxode2::rxGetControl(.ui, "covMaxInnerIterations", NULL))) {
    rxode2::rxAssignControlValue(.ui, "interaction", 0L)
  }
  rxode2::rxAssignControlValue(.ui, "maxOuterIterations", 0L)
  rxode2::rxAssignControlValue(.ui, "maxInnerIterations", 0L)
  on.exit({
    if (is.environment(.ui) && exists("control", envir = .ui, inherits = FALSE)) {
      rm("control", envir = .ui)
    }
  })
  if (!exists("est", envir = env)) {
    env$est <- "posthoc"
  }
  .foceiFamilyReturn(env, .ui, ..., est = env$est, addFoceiObjf = TRUE)
}
attr(nlmixr2Est.output, "nlmixr2LikPenalty") <- "full"
# "output" is not an estimation method: it takes a completed environment and
# builds the tables/objDf for it (nlmixr2CreateOutputFromUi).  The priors were
# already used (or refused) by whichever method actually ran, so there is
# nothing here that could silently ignore them -- refusing at this point would
# only break assembling a finished fit from a prior-carrying model (#938).
attr(nlmixr2Est.output, "nlmixr2Priors") <- "all"

#' `interaction` and `foce` settings for an inner likelihood name
#'
#' `"focei"` (and `"laplace"`) keep the eta-epsilon interaction; `"foce"` is
#' NONMEM FOCE (R frozen at eta = 0); `"focep"` is FOCE+ (R at the live eta).
#' @param likelihood `"focei"`, `"foce"`, `"focep"` or `"laplace"`
#' @return list(interaction, foce) of `foceiControl()` settings
#' @noRd
.foceiLikelihoodArgs <- function(likelihood) {
  list(
    interaction = if (likelihood %in% c("foce", "focep")) 0L else 1L,
    foce = if (identical(likelihood, "focep")) "foce+" else "nonmem"
  )
}

#' `foceiControl()` that finalizes a fit at the method's own ETAs
#'
#' saem, nlme, vae, emvi and fbvi estimate the ETAs themselves; the output pass
#' (`nlmixr2CreateOutputFromUi()`) then evaluates them as `etaMat` with no outer
#' or inner optimization.
#' @param control the method's control, source of the solving and table options
#' @param etaMat the method's ETAs, one row per subject
#' @param ... other `foceiControl()` settings of the method
#' @param covMethod covariance the output pass computes (`0L`: none)
#' @param likelihood inner likelihood (see `.foceiLikelihoodArgs()`)
#' @return `foceiControl()` object
#' @noRd
.foceiOwnEtaControl <- function(control, etaMat, ..., covMethod = 0L, likelihood = "focei") {
  .lik <- .foceiLikelihoodArgs(likelihood)
  foceiControl(
    rxControl = control$rxControl,
    maxOuterIterations = 0L,
    maxInnerIterations = 0L,
    covMethod = covMethod,
    etaMat = etaMat,
    interaction = .lik$interaction,
    foce = .lik$foce,
    sumProd = control$sumProd,
    optExpression = control$optExpression,
    addProp = control$addProp,
    propZero = control$propZero,
    calcTables = control$calcTables,
    compress = control$compress,
    ci = control$ci,
    sigdigTable = control$sigdigTable,
    eventSens = control$eventSens,
    ...
  )
}

#' Hold `nlmixr2CreateOutputFromUi()` to its contract
#'
#' The fit's `$omega`/`$theta` and its ui carry the method's final estimates
#' (`env$omega`, `env$fullTheta`), and `$iniDf0` the original model.  A method
#' that already put its estimates into the ui (`.nlmixr2FitUpdateParams()`)
#' has set `env$iniDf0`; otherwise the ui passed in is the original model,
#' unless an `nlmixr2()` run recorded one.  Sets the `iniDf0` the output pass
#' reads.
#'
#' @param ui decompressed ui passed to the builder
#' @param env the method's environment
#' @return ui holding the final estimates
#' @noRd
.nlmixr2OutputContract <- function(ui, env) {
  .inRun <- isTRUE(nlmixr2global$nlmixr2EstEnv$estDepth > 0L) &&
    is.data.frame(nlmixr2global$nlmixr2EstEnv$iniDf0)
  if (exists("iniDf0", envir = env, inherits = FALSE)) {
    if (is.data.frame(env$iniDf0)) {
      nlmixr2global$nlmixr2EstEnv$iniDf0 <- env$iniDf0
    }
    return(ui)
  }
  if (!.inRun) {
    nlmixr2global$nlmixr2EstEnv$iniDf0 <- data.frame(ui$iniDf)
  }
  if (!exists("omega", envir = env, inherits = FALSE) && !exists("fullTheta", envir = env, inherits = FALSE)) {
    return(ui)
  }
  env$ui <- ui
  .nlmixr2FitUpdateParams(env)
  rxode2::rxUiDecompress(env$ui)
}

#' Create nlmixr output from the UI
#'
#'
#' @param ui This is the UI that will be used for the translation
#' @param data This has the data
#' @param control focei control for data creation
#' @param table Table options
#' @param env Environment setup which needs the following:
#' - `$table` for table options
#' - `$origData` -- Original Data
#' - `$dataSav` -- Processed data from .foceiPreProcessData
#' - `$idLvl` -- Level information for ID factor added
#' - `$covLvl` -- Level information for items to convert to factor
#' - `$ui` for ui object
#' - `$fullTheta` Full theta information
#' - `$etaObf` data frame with ID, etas and OBJI
#' - `$cov` For covariance
#' - `$covMethod` for the method of calculating the covariance
#' - `$adjObf` Should the objective function value be adjusted
#' - `$objective` objective function value
#' - `$extra` Extra print information
#' - `$method` Estimation method (for printing)
#' - `$omega` Omega matrix (final estimate); with `$fullTheta` it is written
#'   into the reported ui, and the ui passed in is kept as `$iniDf0` unless an
#'   `nlmixr2()` run supplies the original model
#' - `$theta` Is a theta data frame
#' - `$model` a list of model information for table generation.  Needs a `predOnly` model
#' - `$message` Message for display
#' - `$est` estimation method
#' - `$ofvType` (optional) tells the type of ofv is currently being use
#'
#' There are some more details that need to be described here
#'
#' @param est Estimation method
#' @return nlmixr fit object
#' @author Matthew L. Fidler
#' @export
nlmixr2CreateOutputFromUi <- function(ui, data = NULL, control = NULL, table = NULL, env = NULL, est = "none") {
  nlmixr2global$finalUiCompressed <- FALSE
  on.exit(nlmixr2global$finalUiCompressed <- TRUE)
  if (inherits(ui, "function")) {
    ui <- rxode2::rxode2(ui)
  }
  if (!inherits(ui, "rxUi")) {
    stop("the first argument needs to be from rxode2 ui", call. = FALSE)
  }
  ui <- rxode2::rxUiDecompress(ui)
  if (inherits(env, "environment")) {
    .iniDf00 <- nlmixr2global$nlmixr2EstEnv$iniDf0
    on.exit(nlmixr2global$nlmixr2EstEnv$iniDf0 <- .iniDf00, add = TRUE)
    ui <- .nlmixr2OutputContract(ui, env)
    # the omega it carries is the method's estimate (.foceiOptEnvSetupBounds())
    env$.outputPass <- TRUE
    on.exit(if (exists(".outputPass", envir = env, inherits = FALSE)) rm(".outputPass", envir = env), add = TRUE)
    assign("foceiEnv", env, envir = ui)
  }
  if (!inherits(data, "data.frame")) {
    stop("the 'data' argument must be a data.frame", call. = FALSE)
  }
  .env <- new.env(parent = emptyenv())
  assign("ui", ui, envir = .env)
  .env$data <- data
  .env$control <- control
  .env$table <- table
  .env$est <- est
  class(.env) <- c("output", "nlmixr2Est")
  nlmixr2Est(.env)
}
