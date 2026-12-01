# Thread-count independence of the adjoint fit's objective and gradient (#1496).  The
# inner's running eta statistics (op_focei.n / etaM / etaS, which set the standardized-eta
# reset bound eta1SD for the next inner problem) were accumulated inside innerOpt1() and
# innerNewtonEval() whenever the subject loop ran serially, and recomputed from the
# subjects' etas after the loop when it ran in parallel.  The adjoint gradient's own
# subject loops (the eta polish's warm start, its re-evaluations) call innerOpt1() too, so
# at 1 thread they folded extra etas into the statistics of the NEXT objective call, at 4
# threads they did not: the first objective agreed, the second differed (q6: 2.5e-9 on the
# objective, 9e-8 on the gradient).  The fixed points below are the
# outer optimizer's hook (fn then gr at three points), so the state carried between calls
# is exercised without a full fit.
nmTest({
  .thrQ6 <- function() {
    ini({
      tka <- 0.4; tcl <- -2; tv <- 2; tq <- -1.5; tvp <- 2.5
      wtcl <- 0.75; wtv <- 1; agecl <- -0.05; agev <- 0.05; sexcl <- 0.1
      eta.cl ~ 0.1; eta.v ~ 0.05; eta.ka ~ 0.3; eta.q ~ 0.1; eta.vp ~ 0.1; eta.wtcl ~ 0.02
      add.sd <- 0.3; prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + (wtcl + eta.wtcl) * log(WT / 70) + agecl * (AGE - 40) / 10 + sexcl * SEXM)
      v <- exp(tv + eta.v + wtv * log(WT / 70) + agev * (AGE - 40) / 10)
      q <- exp(tq + eta.q); vp <- exp(tvp + eta.vp)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
      d/dt(periph) <- q / v * center - q / vp * periph
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .thrQ6Data <- function() {
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp", ]
    d$SEXM <- as.numeric(d$sex == "male")
    d <- d[, c("id", "time", "amt", "dv", "evid", "wt", "age", "SEXM")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT", "AGE", "SEXM")
    d
  }
  # fn then gr at x0, x0 + 1e-2 s, x0 + 2e-2 s (s = +-1 alternating), one fit's hook
  .thrHook <- function(mod, d, est, meth, cores, extra = list()) {
    out <- NULL
    hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      s <- rep_len(c(1, -1), length(par))
      for (i in 0:2) {
        x <- par + 1e-2 * i * s
        out <<- c(out, fn(x), gr(x))
      }
      list(x = par, convergence = 0L, message = "hook")
    }
    rxode2::setRxThreads(cores)
    args <- list(print = 0L, covMethod = "", calcTables = FALSE, outerOpt = hook,
                 adjointGrad = TRUE, adjointOrder = 1L,
                 rxControl = rxode2::rxControl(method = meth, cores = cores))
    args <- modifyList(args, extra)
    ctl <- do.call(foceiControl, args)
    suppressMessages(suppressWarnings(nlmixr2(mod, d, est, ctl)))
    out
  }

  test_that("adjoint objective + gradient at 1 and 4 threads are bitwise equal (q6)", {
    skip_on_cran()
    .old <- rxode2::getRxThreads()
    on.exit(rxode2::setRxThreads(.old), add = TRUE)
    rxode2::setRxThreads(4L)
    skip_if(rxode2::getRxThreads() < 4L, "needs 4 threads")
    d <- .thrQ6Data()
    cases <- list(c("focei", "dop853"), c("focei", "liblsoda"))
    for (cs in cases) {
      r1 <- .thrHook(.thrQ6, d, cs[1], cs[2], 1L)
      expect_true(length(r1) > 3L && all(is.finite(r1)), label = paste(cs, collapse = " "))
      expect_identical(.thrHook(.thrQ6, d, cs[1], cs[2], 4L), r1,
                       label = paste(paste(cs, collapse = " "), "4 threads"))
    }
  })
})
