nmTest({
  # rxode2's reversal check sweeps unit seeds; it must not add the output seeds of the pass it runs in.  A fast
  # absorption (liblsoda's Adams steps leave the depot mode unresolved after each dose) makes every subject need the
  # check: with the check's own seeds alone its statistic is 4e-9 .. 1e-7 (threshold 3e-7) and every subject is
  # verified at once; with the pass's seeds added it was 55 .. 99 and every subject was re-solved and then declined.
  test_that("the reversal check verifies a fast-absorption model at once (its sweeps carry only their unit seeds)", {
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
    .mod <- function() {
      ini({
        tka <- 5
        tcl <- -1
        tv <- 2.5
        eta.ka ~ 0.2
        add.sd <- 0.2
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    set.seed(3)
    .tt <- c(0.5, 1, 2, 4, 8, 13, 16, 25, 30, 37, 40, 49, 52, 60, 72)
    .d <- do.call(
      rbind,
      lapply(seq_len(8L), function(i) {
        rbind(
          data.frame(ID = i, TIME = c(0, 12, 24, 36, 48), DV = NA, AMT = 100 * (1 + i / 10), EVID = 1, CMT = "depot"),
          data.frame(
            ID = i,
            TIME = .tt,
            DV = 8 * exp(-0.03 * .tt) * exp(rnorm(length(.tt), 0, 0.1)) + rnorm(length(.tt), 0, 0.2),
            AMT = 0,
            EVID = 0,
            CMT = "center"
          )
        )
      })
    )
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      gr(par)
      list(x = par, convergence = 0L, message = "probe")
    }
    .msg <- character(0)
    withCallingHandlers(
      suppressWarnings(nlmixr2(
        .mod,
        .d,
        est = "focei",
        control = foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L),
          outerOpt = .hook,
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          sigdig = 3L,
          maxInnerIterations = 1000L
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    .chk <- .msg[grepl("reversal check ran on", .msg)]
    # rxode2 asks for the check when a solve steps past its stability limit; with functional iteration after a dose
    # (nlmixr2/rxode2#2918) this model needs none, so there is no sweep of the check to look at
    skip_if(length(.chk) == 0L, "this rxode2 needs no reversal check on this model (nlmixr2/rxode2#2918)")
    expect_length(.chk, 1L)
    # The statistic is a reversal-versus-forward gap of the same solver, of the order of the solver tolerance: the
    # threshold is max(0.3 rtol, 1e-7) = 3e-7 and the correct seeds give 4e-9 .. 1e-7 here, so a subject can land above
    # it by rounding on another platform (CI: one of 8).  That subject is re-solved 10x tighter and verified, which is
    # the check working.  The wrong seeds gave 55 .. 99 (eight orders above), so no subject was verified at once and
    # every one was re-solved and then declined: that is what this test must tell apart.
    expect_match(.chk, "ran on 8 subject gradients: ", fixed = TRUE)
    .num <- function(pat) as.integer(regmatches(.chk, regexpr(pat, .chk, perl = TRUE)))
    .ver <- .num("[0-9]+(?= verified)")
    .ret <- .num("[0-9]+(?= re-solved)")
    # by design: no subject falls back to the finite difference, and each of the 8 ends verified, at once or after
    # one 10x tighter re-solve (the re-solved count is reported, not asserted)
    expect_match(.chk, ", 0 by the per-subject finite difference", fixed = TRUE)
    expect_lte(.ver, 8L)
    expect_gte(.ver + .ret, 8L)
  })
})
