# The analytic outer gradient (foceiControl(fast = TRUE)) of a subject whose sensitivity
# solve runs out of steps: the tolerance it is retried at has to carry over from one
# gradient call to the next.
#
# Before, the retries of every call were added up in one per-subject counter and each call
# started again from the fit's tolerance, so the second gradient call at the same theta ran
# out of retries in the middle of the ladder, the subject fell to its finite difference and
# the gradient came back 60 to 170 percent off with no message (the objective stayed right).
#
# A stiff drug model with a fast oscillating state, eight subjects, rxControl(maxsteps) just
# below what the sensitivity solve needs.  Two gradient calls at one theta are compared with
# the analytic gradient of the same model at maxsteps 5000, where nothing is retried (itself
# checked against a central difference of the objective): each is either close to it or the
# whole gradient was declined to an ordinary finite difference (which is as close), and the
# second call is as good as the first.
#
# The objective is the same function however often it is called and whatever was evaluated
# in between: a gradient call or a call at another theta must not change the tolerance the
# objective's own solves run at (the last test).

nmTest({
  .rsModel <- function() {
    ini({
      tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
      eta.cl ~ 0.3; eta.v ~ 0.1
      add.sd <- 0.7; prop.sd <- 0.1
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      d/dt(ce) <- 2000 * (center / v - ce)
      w <- 0.5 * WT
      d/dt(o1) <- w * o2
      d/dt(o2) <- -w * o1
      o1(0) <- 1
      cc <- ce + 1e-9 * o1
      cc ~ add(add.sd) + prop(prop.sd)
    })
  }

  .rsData <- function() {
    ts <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12.5, 14, 16, 20, 24)
    d <- do.call(
      rbind,
      lapply(1:8, function(i) {
        rbind(
          data.frame(ID = i, TIME = c(0, 12), AMT = 320 * (1 + 0.02 * i), EVID = 1L, CMT = "depot", DV = 0),
          data.frame(ID = i, TIME = ts, AMT = 0, EVID = 0L, CMT = "depot", DV = 4 * exp(-0.1 * ts) * (1 + 0.05 * i))
        )
      })
    )
    d$WT <- 1 + 0.1 * (d$ID - 1)
    d[order(d$ID, d$TIME, -d$EVID), ]
  }

  # Two gradient calls at the starting theta, one right after the other.
  .rsGrads <- function(maxsteps, central = FALSE) {
    out <- new.env()
    hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      out$f <- fn(par)
      out$g1 <- as.numeric(gr(par))
      out$g2 <- as.numeric(gr(par))
      if (central) {
        h <- 1e-4
        out$cd <- vapply(
          seq_along(par),
          function(i) {
            e <- replace(numeric(length(par)), i, h)
            (fn(par + e) - fn(par - e)) / (2 * h)
          },
          numeric(1)
        )
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    suppressMessages(suppressWarnings(nlmixr2(
      .rsModel,
      .rsData(),
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        outerOpt = hook,
        sigdig = 3,
        etaPolish = "none",
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-5, rtol = 1e-5, cores = 1L, maxsteps = maxsteps)
      )
    )))
    out
  }

  test_that("the second analytic gradient call at one theta is as good as the first", {
    skip_on_cran()
    ref <- .rsGrads(5000L, central = TRUE)
    expect_true(all(is.finite(ref$g1)))
    scl <- max(abs(ref$g1))
    # the reference itself is right, not only stable
    expect_lt(max(abs(ref$g1 - ref$cd)) / scl, 5e-2)
    # at maxsteps 5000 nothing is retried, so the two calls agree
    expect_lt(max(abs(ref$g2 - ref$g1)) / scl, 1e-6)
    for (ms in c(74L, 77L, 80L)) {
      o <- .rsGrads(ms)
      e1 <- max(abs(o$g1 - ref$g1)) / scl
      e2 <- max(abs(o$g2 - ref$g1)) / scl
      info <- paste("maxsteps", ms, "errors", signif(e1, 3), signif(e2, 3))
      expect_true(is.finite(e1) && e1 < 5e-2, info = info)
      expect_true(is.finite(e2) && e2 < 5e-2, info = info)
      expect_lt(e2, e1 + 1e-2)
      # the objective is the same function in both calls
      expect_equal(o$f, ref$f, tolerance = 1e-3)
    }
  })

  # The step count of the model itself: the smallest maxsteps at which a plain solve of the
  # model at the starting values (no etas) fails for no subject.
  .rsStepCount <- function() {
    m <- rxode2::rxode2("
      ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      d/dt(ce) <- 2000 * (center / v - ce)
      w <- 0.5 * WT
      d/dt(o1) <- w * o2
      d/dt(o2) <- -w * o1
      o1(0) <- 1
      cc <- ce + 1e-9 * o1")
    d <- .rsData()
    th <- c(tka = log(1.5), tcl = log(2.7), tv = log(31.5))
    bad <- function(ms) {
      r <- suppressWarnings(rxode2::rxSolve(
        m,
        th,
        d,
        method = "liblsoda",
        atol = 1e-5,
        rtol = 1e-5,
        maxsteps = ms,
        cores = 1L,
        returnType = "data.frame"
      ))
      anyNA(r$cc)
    }
    lo <- 10L
    hi <- 2000L
    while (hi - lo > 1L) {
      mid <- (lo + hi) %/% 2L
      if (bad(mid)) lo <- mid else hi <- mid
    }
    hi
  }

  # The objective at the starting theta, called again and again with gradient calls and calls
  # at another theta in between.
  .rsObjSeq <- function(maxsteps, seq = c("f", "g", "f", "g", "f", "o", "f", "g", "f", "o", "f")) {
    out <- new.env()
    hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      p2 <- par
      p2[1] <- p2[1] + 0.05
      out$f <- numeric(0)
      out$o <- numeric(0)
      for (k in seq) {
        if (k == "f") {
          out$f <- c(out$f, fn(par))
        }
        if (k == "o") {
          out$o <- c(out$o, fn(p2))
        }
        if (k == "g") gr(par)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    suppressMessages(suppressWarnings(nlmixr2(
      .rsModel,
      .rsData(),
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        outerOpt = hook,
        sigdig = 3,
        etaPolish = "none",
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-5, rtol = 1e-5, cores = 1L, maxsteps = maxsteps)
      )
    )))
    out
  }

  test_that("the objective at one theta does not depend on the calls made before", {
    skip_on_cran()
    n <- .rsStepCount()
    expect_true(n > 20L && n < 2000L)
    # a step limit at about half of what the plain model needs: the solves of some subjects
    # fail and are retried at a looser tolerance
    for (frac in c(0.49, 0.52, 0.55)) {
      ms <- as.integer(round(frac * n))
      o <- .rsObjSeq(ms)
      info <- paste("maxsteps", ms, "objective", paste(signif(o$f, 8), collapse = " "))
      expect_length(o$f, 6L)
      expect_true(all(is.finite(o$f)), info = info)
      # the same value, to the inner tolerance, however often it was called
      expect_equal(o$f, rep(o$f[1], 6L), tolerance = 2e-3, info = info)
      expect_equal(o$o, rep(o$o[1], 2L), tolerance = 2e-3, info = info)
    }
  })
})
