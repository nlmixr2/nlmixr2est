nmTest({
  # adjointGrad = TRUE with the adjoint model solved as a PEER of a larger model in the solve pool
  # (innerHessian = "conditional": the exact-Hessian model sizes the pool): the model's own dosing modifiers
  # (an eta in f(), in alag()), initial conditions, endpoints and record covariates reach the solve, so the
  # gradient equals the forward analytic one as it does when the adjoint model sizes the pool.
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
  .pk <- function(dose, ini, eta = "eta.cl ~ 0.1; eta.v ~ 0.08") {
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
    .ev <- rxode2::et(rxode2::et(amt = 100, cmt = "depot"), tobs, cmt = "center")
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
          data.frame(ID = .i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_),
          data.frame(
            ID = .i,
            TIME = .si$time,
            EVID = 0L,
            AMT = 0,
            CMT = "center",
            DV = pmax(.si$cp + stats::rnorm(nrow(.si), 0, 0.2), 1e-3)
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
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
    )
  }
  .fit <- function(mod, dat, adj, hess) suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, hess))))
  # the adjoint gradient of the fit whose pool is sized by the exact-Hessian model equals the forward one
  .check <- function(mod, dat, hess = "conditional") {
    .f0 <- .fit(mod, dat, FALSE, hess)
    .f1 <- .fit(mod, dat, TRUE, hess)
    .g0 <- .foceiGradDirect(.f0)
    .g1 <- .foceiGradDirect(.f1)
    expect_false(is.null(.g1))
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-7)
    invisible(.odeSwapInfo())
  }

  test_that("an eta in f() or alag(), the adjoint model a peer of the exact-Hessian pool", {
    .skipDisc()
    .mF <- .pk("f(depot) <- 1 / (1 + exp(-(tf + eta.f)))", "tf <- 0.4", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1")
    .mL <- .pk("alag(depot) <- exp(tlag + eta.lag)", "tlag <- -1", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.lag ~ 0.1")
    .i <- .check(.mF, .sim(.mF))
    # the adjoint model (slot 4) is not the model that sized the pool, and is read through the private lhs buffer
    expect_false(.i$poolSlot == 4L)
    expect_gt(.i$scratchNlhs, 0L)
    .check(.mL, .sim(.mL))
    # and the same with the adjoint model sizing the pool
    .check(.mF, .sim(.mF), "focei")
  })

  test_that("an eta in f() with a lag that has only a theta, the adjoint model the pool and a peer", {
    .skipDisc()
    .mFL <- .pk(
      "f(depot) <- 1 / (1 + exp(-(tf + eta.f))); alag(depot) <- exp(tlag)",
      "tf <- 0.4; tlag <- -1",
      "eta.cl ~ 0.1; eta.v ~ 0.08; eta.f ~ 0.1"
    )
    .d <- .sim(.mFL)
    .check(.mFL, .d, "focei")
    .i <- .check(.mFL, .d)
    expect_false(.i$poolSlot == 4L)
  })

  test_that("an eta in a modeled duration with the exact-Hessian model sizing the pool is declined and named", {
    .skipDisc()
    .mD <- .pk("dur(depot) <- exp(tdur + eta.d)", "tdur <- log(1.3)", "eta.cl ~ 0.1; eta.v ~ 0.08; eta.d ~ 0.05")
    .d <- .sim(.mD)
    .d$RATE <- ifelse(.d$EVID == 1L, -2, 0)
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.mD, .d, "focei", .ctl(TRUE, "conditional"))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(
      sum(grepl("with innerHessian = \"conditional\" \\(another model sizes the solve pool\\) is not covered", .msg)),
      1L
    )
    expect_equal(.f$env$nAdjSeeded, 0L)
  })

  test_that("an eta in an initial condition, two endpoints and a record covariate, adjoint model a peer", {
    .skipDisc()
    .mI <- function() {
      ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; tkin <- 0.5; tkout <- -0.5; tic <- 2; tr <- 1; tw <- 0.3
        eta.cl ~ 0.1; eta.r ~ 0.1; add.sd <- 0.2; add.e <- 0.3 })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv); kin <- exp(tkin); kout <- exp(tkout); ic <- exp(tic)
        cc <- center / v
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(resp) <- kin * (1 - cc / (ic + cc)) - kout * resp
        resp(0) <- exp(tr + eta.r)
        cp <- cc * exp(tw * WTT)
        cp ~ add(add.sd) | cpc
        e <- resp
        e ~ add(add.e) | resp
      })
    }
    set.seed(5)
    .sm <- rxode2::rxode2("d/dt(depot) = -ka*depot; d/dt(center) = ka*depot - cl/v*center; cc = center/v; d/dt(resp) = kin*(1 - cc/(ic + cc)) - kout*resp; resp(0) = r0")
    .tt <- c(0.5, 1, 2, 4, 8, 12, 24)
    .dat <- do.call(
      rbind,
      lapply(1:6, function(i) {
        .p <- c(
          ka = exp(0.3),
          cl = exp(-1 + rnorm(1, 0, 0.3)),
          v = exp(1.5),
          kin = exp(0.5),
          kout = exp(-0.5),
          ic = exp(2),
          r0 = exp(1 + rnorm(1, 0, 0.3))
        )
        .s <- as.data.frame(rxode2::rxSolve(.sm, .p, rxode2::et(amt = 100, cmt = "depot") |> rxode2::et(.tt)))
        .w <- round(runif(15, -1, 1), 2)
        rbind(
          data.frame(ID = i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_, WTT = .w[1]),
          data.frame(
            ID = i,
            TIME = .tt,
            EVID = 0L,
            AMT = 0,
            CMT = "cpc",
            DV = pmax(.s$cc * exp(0.3 * .w[2:8]) + rnorm(7, 0, 0.2), 1e-3),
            WTT = .w[2:8]
          ),
          data.frame(
            ID = i,
            TIME = .tt,
            EVID = 0L,
            AMT = 0,
            CMT = "resp",
            DV = pmax(.s$resp + rnorm(7, 0, 0.3), 1e-3),
            WTT = .w[9:15]
          )
        )
      })
    )
    .dat <- .dat[order(.dat$ID, .dat$TIME, -.dat$EVID), ]
    .check(.mI, .dat)
  })
})
