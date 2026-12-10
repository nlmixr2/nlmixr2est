nmTest({
  # A solve that runs out of steps (rxControl(maxsteps = <near the step count>)) on the one-step solvers, which have no
  # reversal check: a subject whose solve dies is counted, named in the one message and differenced at the fit's own
  # tolerance; a subject that cannot be differenced either (or too many refused subjects) restarts the fit on the forward
  # gradient, loudly, once.  So at every maxsteps the gradient is the right one (the forward gradient at ample steps) or the
  # fit said so: never a wrong gradient without the message.  The range is taken from the step count of the plain solve of
  # this data with that solver, so nothing here fixes a maxsteps at which something must happen.
  .skipM <- function(method) {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if(is.na(.foceiAdjointEngine(method)), paste0("this rxode2 has no adjoint engine for ", method))
  }
  .mod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .d <- nlmixr2data::theo_sd
  # the gradient and the counters at the starting estimates
  .one <- function(method, adj, maxsteps, tol = 1e-9) {
    .st <- new.env()
    .msg <- character(0)
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$f <- fn(par)
      .st$g <- as.numeric(gr(par))
      list(x = par, convergence = 0L, message = "probe")
    }
    .ctl <- foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = .hook,
      sigdig = 3,
      etaPolish = "none",
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = method, atol = tol, rtol = tol, cores = 1L, maxsteps = maxsteps)
    )
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.mod, .d, "focei", .ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(g = .st$g, env = .f$env, msg = .msg)
  }
  # the smallest maxsteps at which the plain solve of this data at the starting estimates completes
  .stepsNeeded <- function(method, tol = 1e-9) {
    .m <- rxode2::rxode2("
      ka <- 1.5; cl <- 2.7; v <- 31.5
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
    ")
    .ok <- function(ms) {
      .s <- try(
        suppressWarnings(suppressMessages(
          rxode2::rxSolve(
            .m,
            .d[, c("ID", "TIME", "AMT", "EVID", "CMT")],
            atol = tol,
            rtol = tol,
            maxsteps = ms,
            method = method,
            cores = 1L,
            returnType = "data.frame"
          )
        )),
        silent = TRUE
      )
      !inherits(.s, "try-error") && all(is.finite(.s$cp))
    }
    .lo <- 1L
    .hi <- 20000L
    while (.hi - .lo > 1L) {
      .mid <- (.lo + .hi) %/% 2L
      if (.ok(.mid)) .hi <- .mid else .lo <- .mid
    }
    .hi
  }
  # one maxsteps: the properties; returns what happened
  .check <- function(method, ms, ref) {
    .a <- .one(method, TRUE, ms)
    .again <- sum(grepl("the fit starts again", .a$msg))
    .fin <- all(is.finite(.a$g))
    .err <- if (.fin) max(abs(.a$g - ref$g)) / max(abs(ref$g)) else Inf
    .n <- .a$env$nAdjCheck
    .chk <- .a$msg[grepl("reversal check ran on", .a$msg)]
    .named <- if (length(.chk)) {
      .x <- regmatches(.chk, regexec("\\(subject\\(s\\) no\\. ([0-9, ]+)\\)", .chk))[[1]]
      if (length(.x) > 1L) as.integer(strsplit(.x[2], ", ")[[1]]) else integer(0)
    } else {
      integer(0)
    }
    .failed <- if (is.null(.n)) 0L else .n[["failed"]]
    .info <- paste0(
      method, ", maxsteps ", ms, ": error ", signif(.err, 3), ", restart messages ", .again, ", failed subjects ",
      .failed, ", named ", length(.named)
    )
    expect_lte(.again, 1L, label = .info)
    expect_true(.fin, info = .info)
    if (.again == 0L) {
      # never a wrong gradient without the message: right, or the dead subjects were counted and named
      if (.failed == 0L) {
        expect_lt(.err, 2e-2, label = .info)
      } else {
        expect_length(.chk, 1L)
        expect_gt(length(.named), 0L, label = .info)
        expect_gte(.failed, length(.named), label = .info)
        expect_gt(.a$env$nOuterFdInd, 0L, label = .info)
        # (the differenced subjects solve at the fit's own tolerance: the gradient is still the right one)
        expect_lt(.err, 2e-2, label = .info)
      }
    } else {
      # the restart is on the forward gradient of the same maxsteps, exactly
      .fwd <- .one(method, FALSE, ms)
      expect_equal(.a$g, .fwd$g, tolerance = 1e-8, info = .info)
    }
    list(again = .again, failed = .failed, err = .err, info = .info)
  }

  for (.method in c("dop853", "ros4")) {
    local({
      .method <- .method
      test_that(paste0(
        .method,
        ": a solve that runs out of steps gives the right gradient or an announced one; every dead subject is counted and named"
      ), {
        .skipM(.method)
        .ref <- .one(.method, FALSE, 50000L)
        .m0 <- .stepsNeeded(.method)
        expect_gt(.m0, 1L)
        expect_lt(.m0, 20000L)
        # from well below to a little above the step count of the plain solve (every value visited is checked)
        .ms <- unique(as.integer(ceiling(.m0 * c(0.3, 0.6, 0.8, 0.9, 0.95, 0.98, 1, 1.02, 1.05, 1.3))))
        .got <- lapply(.ms, function(.k) .check(.method, .k, .ref))
        .res <- do.call(rbind, lapply(.got, function(.x) data.frame(again = .x$again, failed = .x$failed)))
        # the range reaches fits that keep the adjoint gradient
        expect_true(any(.res$again == 0L), info = "some maxsteps keeps the adjoint gradient")
        # (a build whose step counts jump from the restart to all solved has no maxsteps that kills a few subjects)
        skip_if_not(any(.res$failed > 0L), paste0("no maxsteps near the step count kills a subject with ", .method))
      })
    })
  }
})
