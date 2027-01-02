# The Laplace sweep Hessian's probe (test-laplace-hessian-sweep*.R): an outer optimizer that, at the start values,
# reads control$hessian() and a reference -- Richardson central differences of the fit's exact gradient
# (`ref = "gradient"`) or of the objective (`ref = "objective"`), the modes re-converged at every point.
.lapSweepProbe <- function(
  mod,
  dat,
  opt = list(nlmixr2est.outerHessianSweep = TRUE),
  adj = FALSE,
  tol = 1e-10,
  step = 1e-3,
  ref = "gradient",
  ctl = list(),
  contrib = NULL
) {
  .st <- new.env()
  .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    if (is.null(.st$h)) {
      .st$f <- fn(par)
      .st$h <- tryCatch(control$hessian(par), error = function(e) conditionMessage(e))
      .n <- length(par)
      if (ref == "objective") {
        # Richardson second differences of the objective (modes re-converged)
        .h2 <- function(.h0) {
          .hh <- .h0 * pmax(1, abs(par))
          .m <- matrix(0, .n, .n)
          for (.i in seq_len(.n)) {
            for (.j in .i:.n) {
              .ei <- .ej <- numeric(.n)
              .ei[.i] <- .hh[.i]
              .ej[.j] <- .hh[.j]
              .m[.i, .j] <- .m[.j, .i] <- if (.i == .j) {
                (fn(par + .ei) - 2 * .st$f + fn(par - .ei)) / .hh[.i]^2
              } else {
                (fn(par + .ei + .ej) - fn(par + .ei - .ej) - fn(par - .ei + .ej) + fn(par - .ei - .ej)) /
                  (4 * .hh[.i] * .hh[.j])
              }
            }
          }
          .m
        }
        .st$fd <- (4 * .h2(1e-2) - .h2(2e-2)) / 3
      } else if (ref == "gradient") {
        .g <- function(p) {
          fn(p)
          as.numeric(gr(p))
        }
        .j1 <- .j2 <- matrix(0, .n, .n)
        for (.k in seq_len(.n)) {
          .h <- step * max(1, abs(par[.k]))
          .e <- numeric(.n)
          .e[.k] <- 1
          .j1[, .k] <- (.g(par + .h * .e) - .g(par - .h * .e)) / (2 * .h)
          .j2[, .k] <- (.g(par + .h / 2 * .e) - .g(par - .h / 2 * .e)) / .h
        }
        .j <- (4 * .j2 - .j1) / 3
        .st$fd <- (.j + t(.j)) / 2
      }
    }
    list(x = par, convergence = 0L, message = "probe")
  }
  .msg <- character(0)
  if (!is.null(contrib)) {
    # a registered likelihood contributor that adds `contrib` to every subject's log-likelihood
    .Call("_nlmixr2est_registerTestContrib", PACKAGE = "nlmixr2est")
    on.exit(.Call("_nlmixr2est_removeTestContrib", PACKAGE = "nlmixr2est"), add = TRUE)
    .Call("_nlmixr2est_setTestContribAddLLf", contrib, PACKAGE = "nlmixr2est")
  }
  .args <- utils::modifyList(
    list(
      print = 0L,
      calcTables = FALSE,
      covMethod = "",
      sigdig = 10,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = if (adj) "none" else "newton",
      maxInnerIterations = 1000L,
      outerOpt = .probe,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = tol, rtol = tol, atolSens = tol, rtolSens = tol)
    ),
    ctl
  )
  .fit <- withr::with_options(opt, {
    withCallingHandlers(
      suppressWarnings(nlmixr2(
        mod,
        dat,
        "laplace",
        do.call(laplaceControl, .args)
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
  })
  list(h = .st$h, fd = .st$fd, f = .st$f, n = .fit$env$nLapInfoSweep, pen = .fit$env$nLapInfoPenal, msg = .msg)
}
.lapSweepRel <- function(x, ref) max(abs(x - ref)) / max(abs(ref))
