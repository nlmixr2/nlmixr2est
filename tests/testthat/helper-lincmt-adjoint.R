# Shared by the tests of adjointGrad = TRUE on linCmt() models (test-focei-adjoint-lincmt*.R)

# a linCmt() model (or the same model as ODEs) with an eta on every parameter; pars: the estimated dose parameters,
# c(<f, alag, rate or dur> = <compartment>)
.dpModel <- function(ncmt, oral, pars, ode = FALSE, err = "add(add.sd)") {
  .val <- c(f = -0.3, alag = -0.9, rate = 3, dur = 0.6)
  .ini <- c("tcl <- 1", "tv <- 3.45", "eta.cl ~ 0.09", "eta.v ~ 0.05", "add.sd <- 0.7")
  if (grepl("prop.sd", err, fixed = TRUE)) {
    .ini <- c(.ini, "prop.sd <- 0.2")
  }
  .mod <- c("cl <- exp(tcl + eta.cl)", "v <- exp(tv + eta.v)")
  .par <- c(if (oral) c(ka = 0.1), if (ncmt >= 2) c(q = 0.5, vp = 3.9), if (ncmt >= 3) c(q2 = 0.1, vp2 = 3.2))
  for (.n in names(.par)) {
    .ini <- c(.ini, paste0("t", .n, " <- ", .par[[.n]]), paste0("eta.", .n, " ~ 0.05"))
    .mod <- c(.mod, paste0(.n, " <- exp(t", .n, " + eta.", .n, ")"))
  }
  .dose <- character(0)
  for (.i in seq_along(pars)) {
    .n <- paste0(names(pars)[.i], pars[[.i]])
    .ini <- c(.ini, paste0("t", .n, " <- ", .val[[names(pars)[.i]]]), paste0("eta.", .n, " ~ 0.05"))
    .dose <- c(.dose, paste0(names(pars)[.i], "(", pars[[.i]], ") <- exp(t", .n, " + eta.", .n, ")"))
  }
  .cp <- if (ode) {
    c(
      if (oral) "d/dt(depot) <- -ka * depot",
      paste0(
        "d/dt(central) <- ",
        if (oral) "ka * depot",
        " - cl / v * central",
        if (ncmt >= 2) " - q / v * central + q / vp * peripheral1",
        if (ncmt >= 3) " - q2 / v * central + q2 / vp2 * peripheral2"
      ),
      if (ncmt >= 2) "d/dt(peripheral1) <- q / v * central - q / vp * peripheral1",
      if (ncmt >= 3) "d/dt(peripheral2) <- q2 / v * central - q2 / vp2 * peripheral2",
      .dose,
      "cp <- central / v"
    )
  } else {
    c(.dose, "cp <- linCmt()")
  }
  eval(str2lang(paste0(
    "function() {\n ini({\n",
    paste(.ini, collapse = "\n"),
    "\n })\n model({\n",
    paste(c(.mod, .cp, paste("cp ~", err)), collapse = "\n"),
    "\n })\n }"
  )))
}

# The gradient `g` at the start values moved by `shift` (up, down, ...), from the adjoint route or not.  eta: etas to
# hold fixed (no inner iterations); fd: also Richardson differences of the objective
.lcAdjFit <- function(f, dat, adj, cores = 1L, eta = NULL, est = "focei", shift = 0, fd = FALSE) {
  .st <- new.env()
  .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    .x <- par + shift * rep_len(c(1, -1), length(par))
    fn(.x)
    .st$g <- gr(.x)
    if (fd) {
      .d <- function(i, h) {
        .e <- replace(numeric(length(.x)), i, h)
        (fn(.x + .e) - fn(.x - .e)) / (2 * h)
      }
      .st$fd <- vapply(seq_along(.x), function(i) (4 * .d(i, 5e-4) - .d(i, 1e-3)) / 3, numeric(1))
    }
    list(x = par, convergence = 0L, message = "hook")
  }
  .r <- .nlmixrMsg(
    f,
    dat,
    est,
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      etaMat = eta,
      maxInnerIterations = if (is.null(eta)) 1000L else 0L,
      resetEtaP = if (is.null(eta)) 0.15 else 0,
      etaPolish = "none",
      rxControl = rxode2::rxControl(
        method = "liblsoda",
        atol = 1e-12,
        rtol = 1e-12,
        cores = cores,
        ssAtol = 1e-14,
        ssRtol = 1e-14,
        maxSS = 1000L
      ),
      outerOpt = .hook,
      sigdig = 8
    )
  )
  .env <- .r$fit$env
  list(
    g = .st$g,
    fd = .st$fd,
    eta = as.matrix(.r$fit$eta[, -1]),
    n = if (is.null(.env$nAdjSeeded)) 0L else .env$nAdjSeeded,
    newton = .env$nNewtonFail[["maxit"]],
    msg = .r$msg,
    declined = any(grepl("declin|does not apply|not covered|fitting as with adjointGrad", .r$msg))
  )
}

# the largest difference of the gradients of two such fits
.lcAdjRel <- function(a, b) max(abs(a$g - b$g) / (abs(b$g) + 1))
