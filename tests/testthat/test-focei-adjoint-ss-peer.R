nmTest({
  # A steady-state bolus with an eta in the bioavailability or the lag (adjointGrad = TRUE): the tangent states' own doses
  # of the steady-state record are found through the splitBolus() targets of the model that is solved.  With the adjoint model
  # a PEER of the pool (innerHessian = "conditional": the exact-Hessian model sizes the pool; "focei": a tie in the number of
  # states goes to the inner model) those targets were the pool model's (none), the tangent states got no steady-state dose
  # and the gradient was wrong (1e-2 relative); it is the forward one to 1e-7 as the pool and as a peer.
  .skipDisc <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(!is.null(.nmRxFun(".rxAdjointDoseTangents")), "this rxode2 does not jump the tangents at a dose")
    skip_if_not(.foceiAdjointDoseCaps()[["etaDoseSs"]], "this rxode2 has no steady-state dose tangents")
    .h <- system.file("include", "rxode2ptr.h", package = "rxode2")
    skip_if_not(
      nzchar(.h) && any(grepl("ind_solve_peer", readLines(.h, warn = FALSE), fixed = TRUE)),
      "this rxode2 has no peer solve (ind_solve_peer)"
    )
  }
  .pk <- function(dose, ini, eta) {
    .src <- c(
      sprintf("ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; %s; %s; add.sd <- 0.2; prop.sd <- 0.1 })", ini, eta),
      "model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      sprintf("  %s", dose),
      "  d/dt(depot) <- -ka * depot",
      "  d/dt(center) <- ka * depot - cl / v * center",
      "  cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })"
    )
    eval(parse(text = paste0("function() {\n", paste(.src, collapse = "\n"), "\n}")))
  }
  .sim <- function(mod, n = 8L, tobs = c(0.25, 0.5, 1, 2, 4, 8, 12, 24)) {
    set.seed(5)
    .ev <- rxode2::et(rxode2::et(amt = 100, cmt = "depot", ii = 24, ss = 1), tobs, cmt = "center")
    .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
      mod,
      .ev,
      nSub = n,
      returnType = "data.frame"
    ))))
    .idc <- if ("sim.id" %in% names(.s)) "sim.id" else "id"
    .d <- do.call(
      rbind,
      lapply(seq_len(n), function(.i) {
        .si <- .s[.s[[.idc]] == .i, , drop = FALSE]
        rbind(
          data.frame(ID = .i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_, SS = 1L, II = 24),
          data.frame(
            ID = .i,
            TIME = .si$time,
            EVID = 0L,
            AMT = 0,
            CMT = "center",
            DV = pmax(.si$cp + stats::rnorm(nrow(.si), 0, 0.2), 1e-3),
            SS = 0L,
            II = 0
          )
        )
      })
    )
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  .ctl <- function(adj, hess) {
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
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
    )
  }
  .fit <- function(mod, dat, adj, hess) suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, hess))))
  .check <- function(mod, dat, hess) {
    .f0 <- .fit(mod, dat, FALSE, hess)
    .f1 <- .fit(mod, dat, TRUE, hess)
    .i <- .odeSwapInfo()
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.f1)
    expect_false(is.null(.g1))
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    invisible(.i)
  }

  test_that("a steady-state bolus with an eta in f() or alag(): the adjoint gradient is the forward one, the adjoint model a peer", {
    .skipDisc()
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1")
    .mL <- .pk("alag(depot) <- exp(tlag + eta.lag)", "tlag <- -1", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.lag ~ 0.1")
    for (.m in list(.mF, .mL)) {
      .d <- .sim(.m)
      for (.h in c("focei", "conditional")) {
        .i <- .check(.m, .d, .h)
        # "conditional": the exact-Hessian model is the widest, the adjoint model (slot 4) is a peer of it
        if (identical(.h, "conditional")) expect_false(.i$poolSlot == 4L)
      }
    }
  })
})
