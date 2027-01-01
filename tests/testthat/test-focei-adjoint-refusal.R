nmTest({
  # A REAL refusal of the adjoint solve, with no test hook: a stiff effect compartment (ke0 = 2000) solved with
  # rxControl(atol = rtol = 1e-5, maxsteps = <few>) runs out of steps in some subjects.  rxode2's reversal check flags them,
  # the tolerance ladder re-solves them tighter, and a subject whose re-solve dies (too few steps for the tighter tolerance)
  # is refused, counted as failed, named in the one message, and takes the per-subject finite difference at the objective's
  # own tolerance; a subject that cannot be differenced either (or too many refused subjects) restarts the fit on the forward
  # gradient, loudly, once.  Which maxsteps refuse how many subjects depends on the rxode2 build (its step control and its
  # ladder), so nothing here fixes a maxsteps at which something must happen: the range is taken from the step count of the
  # plain solve of this data, and every value in it must satisfy the properties
  #   - the gradient is within 2e-2 of the forward gradient at ample steps, or the fit said once that it starts again and the
  #     gradient is exactly the forward gradient of the same maxsteps (never a wrong gradient without the message);
  #   - every refused subject is counted: the counter of failed subjects is the number of subjects the message names, and
  #     those subjects were differenced.
  # The forward gradient at the same small maxsteps is itself wrong; the reference is the forward gradient at ample steps
  # (at the same maxsteps when the objective's own solves run out of steps there: the objective is then another one).
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
  }
  .stiff <- function() {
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
      ke0 <- 2000
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      d/dt(ce) <- ke0 * (center / v - ce)
      ce ~ add(add.sd) + prop(prop.sd)
    })
  }
  .ts <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12.5, 14, 16, 20, 24)
  .d <- do.call(
    rbind,
    lapply(1:8, function(i) {
      rbind(
        data.frame(ID = i, TIME = c(0, 12), AMT = 320 * (1 + 0.02 * i), EVID = 1L, CMT = "depot", DV = 0),
        data.frame(ID = i, TIME = .ts, AMT = 0, EVID = 0L, CMT = "depot", DV = 4 * exp(-0.1 * .ts) * (1 + 0.05 * i))
      )
    })
  )
  .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  # the gradient and the counters at the starting estimates
  .one <- function(adj, maxsteps, atol = 1e-5, rtol = 1e-5) {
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
      rxControl = rxode2::rxControl(method = "liblsoda", atol = atol, rtol = rtol, cores = 1L, maxsteps = maxsteps)
    )
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.stiff, .d, "focei", .ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(g = .st$g, env = .f$env, msg = .msg)
  }

  # the smallest maxsteps at which the plain solve of this data at the starting estimates completes
  .stepsNeeded <- function() {
    .m <- rxode2::rxode2("
      ka <- 1.5; cl <- 2.7; v <- 31.5; ke0 <- 2000
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      d/dt(ce) <- ke0 * (center / v - ce)
    ")
    .ok <- function(ms) {
      .s <- try(
        suppressWarnings(suppressMessages(
          rxode2::rxSolve(
            .m,
            .d[, c("ID", "TIME", "AMT", "EVID", "CMT")],
            atol = 1e-5,
            rtol = 1e-5,
            maxsteps = ms,
            method = "liblsoda",
            cores = 1L,
            returnType = "data.frame"
          )
        )),
        silent = TRUE
      )
      !inherits(.s, "try-error") && all(is.finite(.s$ce))
    }
    .lo <- 1L
    .hi <- 5000L
    while (.hi - .lo > 1L) {
      .mid <- (.lo + .hi) %/% 2L
      if (.ok(.mid)) .hi <- .mid else .lo <- .mid
    }
    .hi
  }
  # one maxsteps: the properties; returns what happened
  .check <- function(ms, ref) {
    .stopMsg <- "failed for every subject at the initial estimates"
    # NULL when the fit stops with that error; any other error stays an error
    .run <- function(adj) {
      tryCatch(.one(adj, ms), error = function(e) {
        if (!grepl(.stopMsg, conditionMessage(e), fixed = TRUE)) {
          stop(e)
        }
        NULL
      })
    }
    .a <- .run(TRUE)
    if (is.null(.a)) {
      # too few steps for every subject: the fit stops with that error and gives no gradient.  Only the solver can do
      # that, so the forward fit has to stop in the same way
      expect_true(is.null(.run(FALSE)), label = paste0("maxsteps ", ms, ": the forward fit stops too"))
      return(list(again = 1L, refused = 0L, err = Inf, info = paste0("maxsteps ", ms, ": the fit stopped")))
    }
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
    .fwd <- NULL
    info <- paste0(
      "maxsteps ",
      ms,
      ": error ",
      signif(.err, 3),
      ", restart messages ",
      .again,
      ", failed subjects ",
      if (is.null(.n)) NA else .n[["failed"]],
      ", named ",
      length(.named)
    )
    # the fit starts again at most once, and says so when the gradient is not the adjoint one
    expect_lte(.again, 1L, label = info)
    expect_true(.fin, info = info)
    if (.again == 0L) {
      # never a wrong gradient without the message.  (When the objective's own solves of some subjects run out of steps, the
      # objective is another function: the reference is then its forward gradient, at the same maxsteps.)
      .same <- .one(FALSE, ms)
      if (isTRUE(all.equal(.same$env$objective, ref$env$objective, tolerance = 1e-2))) {
        expect_lt(.err, 2e-2, label = info)
      } else {
        expect_equal(.a$env$objective, .same$env$objective, tolerance = 1e-8, info = info)
        expect_lt(max(abs(.a$g - .same$g)) / max(abs(.same$g)), 2e-2, label = info)
      }
    } else {
      # the restart is on the forward gradient of the same maxsteps, exactly
      .fwd <- .one(FALSE, ms)
      expect_equal(.a$g, .fwd$g, tolerance = 1e-8, info = info)
      # the restart keeps the reason
      expect_false(is.null(.a$env$declines$adjointGrad), info = info)
    }
    .refused <- 0L
    .nmsg <- NA_integer_
    if (.again == 0L && !is.null(.n)) {
      expect_equal(.n[["need"]], .n[["verified"]] + .n[["retight"]] + .n[["failed"]], info = info)
      expect_length(.chk, as.integer(.n[["need"]] > 0L))
      # every refused subject is counted and named: the counter runs over the solves of the evaluation (a subject refused in
      # two of them is counted twice), the message names each subject once
      expect_equal(.n[["failed"]] > 0L, length(.named) > 0L, info = info)
      expect_gte(.n[["failed"]], length(.named), label = info)
      # the run-time message says once how many subjects were refused, the same subjects the check message names
      .rm <- .a$msg[grepl("refused by rxode2's adjoint solve at run time", .a$msg)]
      expect_length(.rm, as.integer(length(.named) > 0L))
      if (length(.rm)) {
        .nmsg <- as.integer(sub("^([0-9]+) subject.*", "\\1", .rm))
        expect_equal(.nmsg, length(.named), info = info)
        # they were differenced one by one; the others kept the adjoint gradient
        expect_gt(.a$env$nOuterFdInd, 0L, label = info)
      }
      .refused <- length(.named)
    }
    list(again = .again, refused = .refused, err = .err, info = info)
  }

  test_that("maxsteps around the point where the fit stops starting again: the gradient is the forward one at ample steps, or the fit says once that it starts again; every refused subject is counted and named", {
    .skipAdj()
    .ref <- .one(FALSE, 5000L)
    .m0 <- .stepsNeeded()
    expect_gt(.m0, 1L)
    expect_lt(.m0, 5000L)
    .got <- list()
    .visit <- function(ms) {
      .k <- as.character(ms)
      if (is.null(.got[[.k]])) {
        .got[[.k]] <<- .check(ms, .ref)
      }
      .got[[.k]]
    }
    # the edge: the smallest maxsteps (to within 6) at which the adjoint gradient is not given up for the forward one, found
    # by bisection from a little below to well above the step count of the plain solve (every value visited is checked)
    .lo <- as.integer(ceiling(0.65 * .m0))
    .hi <- as.integer(ceiling(1.4 * .m0))
    while (.hi - .lo > 6L) {
      .mid <- (.lo + .hi) %/% 2L
      if (.visit(.mid)$again == 0L) .hi <- .mid else .lo <- .mid
    }
    # and around the edge, where the step limit bites the tighter re-solves: refusals of single subjects
    for (.ms in as.integer(.hi + c(-5L, -3L, -1L, 2L, 5L, 9L))) {
      .visit(.ms)
    }
    .res <- do.call(rbind, lapply(.got, function(.x) data.frame(again = .x$again, refused = .x$refused)))
    expect_gt(nrow(.res), 5L)
    # the range reaches fits that keep the adjoint gradient
    expect_true(any(.res$again == 0L), info = "some maxsteps keeps the adjoint gradient")
    # (some build has no maxsteps that refuses a few subjects: it jumps from the restart to all verified)
    skip_if_not(any(.res$refused > 0L), "no maxsteps near the edge refuses a subject on this rxode2 build")
    expect_true(any(.res$refused > 0L & .res$again == 0L))
  })

  test_that("FOCE: a subject whose eta = 0 solve fails is differenced, and does not send the fit to the forward gradient", {
    .skipAdj()
    skip_if_not_installed("nlmixr2data")
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.3
        eta.cl ~ 0.1
        prop.sd <- 0.2
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    # one of three subjects is more than the share that restarts a fit
    .d <- .d[.d$ID <= 3 & !(.d$EVID == 0 & .d$TIME == 0), ]
    .fit <- function(adj) {
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(
          .mod,
          .d,
          "foce",
          foceControl(
            print = 0L,
            covMethod = "",
            calcTables = FALSE,
            fast = TRUE,
            adjointGrad = adj,
            etaPolish = "none",
            outerOpt = "nlminb",
            maxOuterIterations = 0L,
            sigdig = 6,
            rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
          )
        )),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      list(fit = .f, g = .foceiGradDirect(.f), msg = .msg)
    }
    .ref <- .fit(FALSE)
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "0")
    .a <- tryCatch(.fit(TRUE), finally = Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"))
    expect_false(any(grepl("the fit starts again", .a$msg)))
    expect_gt(.a$fit$env$nAdjSeeded, 0L)
    expect_gt(.a$fit$env$nOuterFdInd, 0L)
    expect_lt(max(abs(.a$g - .ref$g)) / max(abs(.ref$g)), 1e-2)
  })
})
