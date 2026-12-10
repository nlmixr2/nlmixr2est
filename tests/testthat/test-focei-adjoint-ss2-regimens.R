nmTest({
  # Two ss = 2 (superposition) doses of different regimens in one subject (another interval and amount), served by the
  # adjoint engine: the adjoint gradient equals the forward analytic one (solver 1e-10, sigdig 12), the forward gradient
  # equals Richardson differences of the re-converged objective, and 1 and 4 threads are identical.  The engine used to
  # take the first regimen's steady-state record for every ss = 2 dose, a wrong gradient with no message.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(!is.null(.nmRxFun(".rxAdjointDoseTangents")), "this rxode2 does not jump the tangents at a dose")
    .h <- system.file("include", "rxode2ptr.h", package = "rxode2")
    skip_if_not(
      nzchar(.h) && any(grepl("ind_solve_peer", readLines(.h, warn = FALSE), fixed = TRUE)),
      "this rxode2 has no peer solve (ind_solve_peer)"
    )
  }
  .mod <- function(dose, th, eta) {
    .v <- c(tcl = -1, tv = 1.5, th)
    .src <- c(
      sprintf(
        "ini({ %s })",
        paste(c(sprintf("%s <- %.15g", names(.v), .v), eta, "add.sd <- 0.2", "prop.sd <- 0.1"), collapse = "; ")
      ),
      "model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      sprintf("  %s", dose),
      "  d/dt(center) <- -cl / v * center",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  # (seed 5 puts the converged stop of one subject's modeled-rate infusion exactly at the observation time 2: the objective has a
  # kink there, the adjoint and forward gradients take one side of it and Richardson differences straddle it, 1.4 % .. 9 % off; the
  # modeled rate or duration cases of a steady-state infusion use seed 1)
  .sim <- function(mod, ev, n = 8L, tobs = c(0.25, 0.5, 1, 2, 4, 8, 11, 13, 20, 26, 30), seed = 5L) {
    set.seed(seed)
    .ev2 <- rxode2::et(ev, tobs, cmt = "center")
    .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
      mod,
      .ev2,
      nSub = n,
      returnType = "data.frame"
    ))))
    .idc <- if ("sim.id" %in% names(.s)) "sim.id" else "id"
    .e <- as.data.frame(ev)
    .e <- .e[.e$evid != 0, , drop = FALSE]
    .d <- do.call(
      rbind,
      lapply(seq_len(n), function(.i) {
        .si <- .s[.s[[.idc]] == .i, , drop = FALSE]
        .r <- data.frame(ID = .i, TIME = .e$time, EVID = 1L, AMT = .e$amt, CMT = "center", DV = NA_real_)
        for (.n in c("rate", "dur", "ii", "ss", "addl")) {
          if (.n %in% names(.e)) .r[[toupper(.n)]] <- .e[[.n]]
        }
        .o <- data.frame(
          ID = .i,
          TIME = .si$time,
          EVID = 0L,
          AMT = 0,
          CMT = "center",
          DV = pmax(.si$cp + stats::rnorm(nrow(.si), 0, 0.2), 1e-3)
        )
        for (.n in setdiff(names(.r), names(.o))) {
          .o[[.n]] <- 0
        }
        rbind(.r[, names(.o)], .o)
      })
    )
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .fit <- function(mod, dat, adj, hess = "focei", cores = 1L) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        mod,
        dat,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adj,
          innerHessian = hess,
          outerOpt = "nlminb",
          sigdig = 12,
          maxOuterIterations = 0L,
          maxInnerIterations = 500L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = cores)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(f = .f, msg = .msg)
  }
  # Richardson differences of the re-converged objective in one theta
  .richardson <- function(fit, th) {
    .t0 <- fit$theta
    .cd <- function(hs) {
      .hh <- hs * max(abs(.t0[[th]]), 1)
      .up <- .dn <- .t0[th]
      .up[] <- .t0[[th]] + .hh
      .dn[] <- .t0[[th]] - .hh
      (nlmixr2ObjGrad(fit, theta = .up)$objective - nlmixr2ObjGrad(fit, theta = .dn)$objective) / (2 * .hh)
    }
    (4 * .cd(5e-4) - .cd(1e-3)) / 3
  }
  .e0 <- "eta.cl ~ 0.1; eta.v ~ 0.08"
  .ev <- function(...) rxode2::et(amt = 100, cmt = "center", ...)
  .served <- function(mod, dat, hess, rich = NULL) {
    .f0 <- .fit(mod, dat, FALSE, hess)$f
    .r1 <- .fit(mod, dat, TRUE, hess)
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.r1$f)
    expect_gt(.r1$f$env$nAdjSeeded, 0L)
    expect_false(any(grepl("not covered", .r1$msg)))
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    if (!is.null(rich)) {
      expect_lt(abs(.richardson(.f0, rich) - .g0[[rich]]) / abs(.g0[[rich]]), 1e-6)
    }
    expect_identical(.foceiGradDirect(.fit(mod, dat, TRUE, hess, 4L)$f), .g1)
    invisible(.r1)
  }

  test_that("two ss = 2 regimens of one subject: adjoint gradient, forward gradient and Richardson differences", {
    .skipDisc()
    .m <- .mod("", c(), .e0)
    .ev1 <- rxode2::et(amt = 100, cmt = "center") |>
      rxode2::et(amt = 100, time = 6, cmt = "center", ii = 12, ss = 2) |>
      rxode2::et(amt = 60, time = 19, cmt = "center", ii = 8, ss = 2)
    .d <- .sim(.m, .ev1, tobs = c(0.25, 0.5, 1, 2, 4, 8, 11, 13, 16, 22, 26, 30))
    .served(.m, .d, "focei", "tcl")
    .served(.m, .d, "conditional", "tv")
  })
})
