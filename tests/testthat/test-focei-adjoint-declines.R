nmTest({
  # adjointGrad = TRUE: every row of the decline table (.foceiAdjointTable) says what it declines, and the fit is then the
  # fit of the same call without adjointGrad (identical: the flag leaves no trace).  A case another change makes covered passes too: then its gradient must equal the forward one.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .mk <- function(ini, model) {
    eval(parse(text = paste0("function() {\nini({\n", ini, "\n})\nmodel({\n", model, "\n})\n}")))
  }
  .ini <- "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7; prop.sd <- 0.1"
  .pars <- "ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)"
  .ode <- "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)"
  .base <- .mk(.ini, paste(.pars, .ode, sep = "\n"))
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  .ctl <- function(adj, iter = 3L, ...) {
    .a <- list(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = 3,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-8, rtol = 1e-8)
    )
    .dots <- list(...)
    .a[names(.dots)] <- .dots
    do.call(foceiControl, .a)
  }
  .fit <- function(mod, dat, adj, ...) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, ...))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  # `why`: the row's own text.  The adjoint fit says it once and equals the forward fit; a case that has become covered
  # (the route served it) must instead have the forward gradient
  .decline <- function(mod, dat, why, ...) {
    .a <- .fit(mod, dat, TRUE, ...)
    .f <- .fit(mod, dat, FALSE, ...)
    .served <- !is.null(.a$fit$env$nAdjSeeded) && .a$fit$env$nAdjSeeded > 0L
    if (.served) {
      # both gradients at ONE theta (the model's start, no outer iteration) with the modes of that theta: after 3 iterations
      # each fit stands at its own end point, with its own modes, and the two differ by more than the gradients do
      .a0 <- .fit(mod, dat, TRUE, iter = 0L, ...)
      .f0 <- .fit(mod, dat, FALSE, iter = 0L, ...)
      .g1 <- .foceiGradDirect(.a0$fit)
      .g0 <- .foceiGradDirect(.f0$fit)
      expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-5)
      expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-6)
    } else {
      expect_equal(sum(grepl(paste0("adjointGrad: ", why), .a$msg, fixed = TRUE)), 1L)
      # the flag leaves no trace: the same fit as the call without it
      expect_identical(.a$fit$objf, .f$fit$objf)
      expect_identical(.a$fit$theta, .f$fit$theta)
      expect_identical(.a$fit$env$nAnalyticGrad, .f$fit$env$nAnalyticGrad)
      expect_identical(.a$fit$control$etaPolish, .f$fit$control$etaPolish)
      expect_identical(.a$fit$control$outerOptTxt, .f$fit$control$outerOptTxt)
    }
    expect_false(any(grepl("adjointGrad", .f$msg)))
    invisible(.served)
  }

  test_that("fast = FALSE, outerTrustHessian = 'analytic', nAGQ and detHessian = 'conditional' are declined and named", {
    .skipDisc()
    .d <- .theo()
    .decline(.base, .d, "the adjoint gradient needs fast = TRUE", fast = FALSE)
    .decline(.base, .d, "outerTrustHessian = \"analytic\" is not covered", outerTrustHessian = "analytic")
    .decline(.base, .d, "AGQ or Laplace (nAGQ > 0) is not covered", nAGQ = 3L)
    .decline(.base, .d, "detHessian = \"conditional\" is not covered", detHessian = "conditional")
  })
  test_that("trust with outerTrustHessian = 'analytic' is not declined when the sweep Hessian serves the fit", {
    .skipDisc()
    withr::local_options(list(nlmixr2est.outerHessianSweep = TRUE))
    .d <- .theo()
    .a <- .fit(.base, .d, TRUE, outerOpt = "trust", outerTrustHessian = "analytic")
    .f <- .fit(.base, .d, FALSE, outerOpt = "trust", outerTrustHessian = "analytic")
    # no decline is said: the sweep's own forward solve serves the gradient (so nAdjSeeded stays 0), and the fit is the forward fit
    expect_false(any(grepl("adjointGrad", .a$msg)))
    expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-6)
    expect_equal(.a$fit$theta, .f$fit$theta, tolerance = 1e-4)
    # one derivative stack: the sweep model's. The adjoint solve is never entered and its companion is never built
    expect_identical(.a$fit$env$nAdjSolve, 0L)
    expect_identical(.a$fit$env$nAdjSeeded, 0L)
    expect_gt(.a$fit$env$nShareGrad, 0L)
  })
  test_that("trust with the sweep Hessian serves a dop853 fit too ('auto' and 'analytic'), without a decline", {
    .skipDisc()
    skip_if_not("dop853s" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no dop853 adjoint engine")
    .rx <- rxode2::rxControl(method = "dop853", atol = 1e-8, rtol = 1e-8)
    for (.h in c("auto", "analytic")) {
      .a <- .fit(.base, .theo(), TRUE, outerOpt = "trust", outerTrustHessian = .h, rxControl = .rx)
      .f <- .fit(.base, .theo(), FALSE, outerOpt = "trust", outerTrustHessian = .h, rxControl = .rx)
      expect_false(any(grepl("adjointGrad|not covered", .a$msg)), info = .h)
      # the gradient is the sweep's own solve (nShareGrad), as for liblsoda; the fit is the forward fit
      expect_gt(.a$fit$env$nShareGrad, 0L)
      expect_gt(.a$fit$env$nShareHess, 0L)
      expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-6)
      expect_equal(.a$fit$theta, .f$fit$theta, tolerance = 1e-4)
    }
  })
  test_that("trust FOCE with the sweep Hessian runs on the sweep model's solve alone", {
    .skipDisc()
    withr::local_options(list(nlmixr2est.outerHessianSweep = TRUE))
    .decline(
      .base,
      .theo(),
      "FOCE (interaction = FALSE) on the trust route with the sweep Hessian is not covered",
      outerOpt = "trust",
      outerTrustHessian = "analytic",
      interaction = FALSE
    )
  })
  test_that("a linCmt() model, an estimated boxCox lambda and a model with ll() are declined and named", {
    .skipDisc()
    .d <- .theo()
    .lin <- .mk(
      "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7",
      "cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka); cp <- linCmt(); cp ~ add(add.sd)"
    )
    .dl <- .d
    .dl$CMT <- ifelse(.dl$CMT == 1, "depot", "central")
    .decline(.lin, .dl, "a linCmt() model is not covered")
    .lam <- .mk(
      "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7; lambda <- c(-2, 0.3, 2)",
      paste(
        .pars,
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v; cp ~ add(add.sd) + boxCox(lambda)",
        sep = "\n"
      )
    )
    .decline(.lam, .d, "an estimated boxCox/yeoJohnson lambda is not covered")
    .ll <- .mk(
      "tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7",
      paste(
        "ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v",
        "ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2",
        sep = "\n"
      )
    )
    .decline(.ll, .d, "an ll() endpoint (the exact Laplace) is not covered")
  })

  test_that("replace, multiply, EVID = 2 and MDV = 1 records are declined and named", {
    .skipDisc()
    .d <- .theo()
    .dd <- .d[.d$EVID == 0 & .d$ID <= 3, ][c(1, 5, 9), ]
    .dd$EVID <- 2L
    .dd$DV <- NA_real_
    .dd$TIME <- .dd$TIME + 0.01
    .e2 <- rbind(.d, .dd)
    .e2 <- .e2[order(.e2$ID, .e2$TIME, -.e2$EVID), ]
    .decline(.base, .e2, "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered")
    .mdv <- .d
    .mdv$MDV <- 0L
    .mdv$MDV[.mdv$EVID == 1] <- 1L
    .mdv$MDV[.mdv$EVID == 0 & .mdv$TIME > 20 & .mdv$ID < 4] <- 1L
    .decline(.base, .mdv, "replace, multiply, compartment-off, EVID = 2, missing-DV or MDV = 1 records are not covered")
  })

  test_that("time in a statement that reads no state and a dosing modifier reading time are declined and named", {
    .skipDisc()
    .pk <- .mk(
      .ini,
      paste(
        "ka <- exp(tka); cl <- exp(tcl + eta.cl) * (1 + 0.01 * t); v <- exp(tv + eta.v)",
        .ode,
        sep = "\n"
      )
    )
    .decline(.pk, .theo(), "time in a statement that reads no state is not covered")
    .td <- .mk(
      paste(.ini, "tf <- 0.4", sep = "; "),
      paste(
        "ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); f(depot) <- exp(tf) * (1 + 0.02 * t)",
        .ode,
        sep = "\n"
      )
    )
    .d <- .theo()
    .dd <- .d[.d$EVID == 1, ]
    .dd$TIME <- 12
    .d <- rbind(.d, .dd)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .decline(.td, .d, "a dosing modifier reading time or a time-varying covariate is not covered")
  })

  test_that("delay() and mtime() are named by what they are, not by a symbolic failure", {
    .skipDisc()
    .del <- .mk(
      .ini,
      paste(
        .pars,
        "d/dt(depot) <- -ka * depot; d/dt(center) <- delay(depot, 0.5) * ka - cl / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)",
        sep = "\n"
      )
    )
    .decline(.del, .theo(), "delay() is not covered")
    .mt <- .mk(
      paste(.ini, "tmt <- log(10)", sep = "; "),
      paste(
        .pars,
        "mtime(t1) <- exp(tmt)",
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl * (1 + (t > t1)) / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)",
        sep = "\n"
      )
    )
    .decline(.mt, .theo(), "an mtime() or time switch moving with a parameter is not covered")
    # the same switch without mtime(): rxode2 declares it one (#1877)
    .ts <- .mk(
      paste(.ini, "tmt <- log(10)", sep = "; "),
      paste(
        .pars,
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl * (1 + (t > exp(tmt))) / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)",
        sep = "\n"
      )
    )
    .decline(.ts, .theo(), "an mtime() or time switch moving with a parameter is not covered")
    # a fixed mtime() from a covariate that varies within a subject
    .mc <- .mk(
      .ini,
      paste(
        .pars,
        "mtime(t1) <- tsw",
        "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl * (1 + (t > t1)) / v * center; cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)",
        sep = "\n"
      )
    )
    .d <- .theo()
    .d$tsw <- ifelse(.d$TIME < 5, 6, 9)
    .decline(.mc, .d, "an mtime() reading time or a time-varying covariate is not covered")
  })
})
