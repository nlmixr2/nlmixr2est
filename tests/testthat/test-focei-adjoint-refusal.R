nmTest({
  # A REAL refusal of the adjoint solve, with no test hook: a stiff effect compartment solved with rxControl(maxsteps = 100) runs
  # out of steps in the reversal of most subjects.  rxode2's reversal check flags them, the tolerance ladder re-solves them
  # tighter (and they verify), and a subject that still fails is refused and takes the per-subject finite difference.  The
  # forward gradient at the same maxsteps is itself wrong there; the adjoint total equals the forward gradient at ample steps.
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
  .one <- function(adj, maxsteps) {
    .st <- new.env()
    .msg <- character(0)
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$f <- fn(par)
      gr(par)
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
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-5, rtol = 1e-5, cores = 1L, maxsteps = maxsteps)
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

  test_that("a real refusal: the ladder re-solves the subjects, the refused ones take the finite difference, the gradient is the forward one", {
    .skipAdj()
    .a <- .one(TRUE, 100L)
    .ref <- .one(FALSE, 5000L)
    .n <- .a$env$nAdjCheck
    # the fit completed on the adjoint route (no restart on the forward one) ...
    expect_gt(.a$env$nAdjSeeded, 0L)
    expect_false(any(grepl("the fit starts again", .a$msg)))
    # ... through the ladder: subjects needed rxode2's check, most verified only after a tighter re-solve, and at least one
    # still failed it and is refused
    expect_gt(.n[["need"]], 0L)
    expect_gt(.n[["retight"]], 0L)
    expect_gt(.n[["failed"]], 0L)
    expect_equal(sum(grepl("refused by rxode2's adjoint solve at run time", .a$msg)), 1L)
    # the total gradient equals the forward gradient at ample steps
    expect_true(all(is.finite(.a$g)))
    expect_lt(max(abs(.a$g - .ref$g)) / max(abs(.ref$g)), 1e-4)
  })
})
