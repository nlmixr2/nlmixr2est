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
  # two subjects get a last observation far out (500): their solve needs many more steps than the other ten
  .d0 <- nlmixr2data::theo_sd
  .d <- rbind(
    .d0,
    data.frame(
      ID = c(1L, 2L),
      TIME = 500,
      DV = 0,
      AMT = 0,
      EVID = 0L,
      CMT = 2L,
      WT = unlist(lapply(c(1L, 2L), function(.i) .d0$WT[.d0$ID == .i][1])),
      stringsAsFactors = FALSE
    )[, names(.d0)]
  )
  .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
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
    .f <- try(
      withCallingHandlers(
        suppressWarnings(nlmixr2(.mod, .d, "focei", .ctl)),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      ),
      silent = TRUE
    )
    # a fit that stops with an error is announced (too few steps for any subject at the starting estimates)
    if (inherits(.f, "try-error")) {
      return(list(error = as.character(.f), msg = .msg))
    }
    list(g = .st$g, env = .f$env, msg = .msg)
  }
  # the smallest maxsteps at which the plain solve of this data at the starting estimates completes
  .stepsNeeded <- function(method, dat, tol = 1e-9) {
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
            dat[, c("ID", "TIME", "AMT", "EVID", "CMT")],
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
    if (!is.null(.a$error)) {
      expect_match(.a$error, "ODE solve failed for every subject", info = paste0(method, ", maxsteps ", ms))
      return(list(again = 0L, failed = 0L, err = NA_real_, stopped = TRUE, info = ""))
    }
    .again <- sum(grepl("the fit starts again", .a$msg))
    .fin <- all(is.finite(.a$g))
    # a subject whose inner solve dies too is penalized: it gives no gradient on either route (and no difference), so
    # the right gradient is then the forward one at the same maxsteps, not the one at ample steps
    .pen <- as.integer(sum(.a$env$nPenalSubjGrad))
    if (.pen > 0L) {
      .fwd <- .one(method, FALSE, ms)
      expect_equal(as.integer(sum(.fwd$env$nPenalSubjGrad)), .pen, info = paste0(method, ", maxsteps ", ms))
      ref <- .fwd
    }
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
      method,
      ", maxsteps ",
      ms,
      ": error ",
      signif(.err, 3),
      ", restart messages ",
      .again,
      ", failed subjects ",
      .failed,
      ", named ",
      length(.named)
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
        expect_gt(.a$env$nOuterFdInd + .pen, 0L, label = .info)
        # (the differenced subjects solve at the fit's own tolerance: the gradient is still the right one)
        expect_lt(.err, 2e-2, label = .info)
      }
    } else {
      # the restart is announced once and gives a gradient (the forward gradient at a maxsteps this small is itself rough)
      expect_equal(.again, 1L, info = .info)
    }
    list(again = .again, failed = .failed, err = .err, info = .info)
  }

  for (.method in c("dop853", "ros4")) {
    local({
      .method <- .method
      test_that(
        paste0(
          .method,
          ": a solve that runs out of steps gives the right gradient or an announced one; every dead subject is counted and named"
        ),
        {
          .skipM(.method)
          .ref <- .one(.method, FALSE, 50000L)
          # the step counts of the plain solve: the ten short subjects, then all twelve
          .m0 <- .stepsNeeded(.method, .d[.d$ID > 2L, ])
          .m1 <- .stepsNeeded(.method, .d)
          expect_gt(.m1, 2L * .m0)
          expect_lt(.m1, 20000L)
          # from a little below the short subjects' count to the long subjects' (the two long subjects die first), every
          # value visited is checked
          .ms <- unique(as.integer(c(
            .m0 - 1L,
            .m0,
            round(.m0 + (.m1 - .m0) * c(0.05, 0.3, 0.6, 0.9)),
            .m1 - 1L,
            .m1,
            .m1 + 8L
          )))
          .got <- lapply(.ms, function(.k) .check(.method, .k, .ref))
          .res <- do.call(
            rbind,
            lapply(.got, function(.x) data.frame(again = .x$again, failed = .x$failed, stopped = isTRUE(.x$stopped)))
          )
          # the range reaches fits that keep the adjoint gradient
          expect_true(any(.res$again == 0L & !.res$stopped), info = "some maxsteps keeps the adjoint gradient")
          # the long subjects die before the short ones: some maxsteps has dead subjects, counted and named, or a restart said so
          expect_true(
            any(.res$failed > 0L | .res$again > 0L),
            info = paste0("some maxsteps kills a subject with ", .method)
          )
          # ros4: the two long subjects die in the recorded adjoint solve alone (the objective's solve passes): each is counted,
          # named and differenced, the other ten keep the adjoint gradient
          if (.method == "ros4") {
            expect_true(any(.res$failed > 0L & .res$again == 0L), info = "ros4: dead subjects differenced")
          }
        }
      )
    })
  }
})
