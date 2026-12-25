test_that("outerOpt='trust' validates its own control", {
  expect_error(foceiControl(outerOpt = "trust", outerTrustHessian = "analytic"), "requires fast")
  expect_no_error(foceiControl(outerOpt = "trust", fast = TRUE, outerTrustHessian = "analytic"))
  expect_error(foceiControl(outerOpt = "nlminb", outerTrustHessian = "analytic"), "requires fast")
  expect_error(foceiControl(outerTrustRinit = 0), "must be > 0")
  expect_error(foceiControl(outerTrustRmax = 0), "must be > 0")
  expect_error(foceiControl(outerTrustRinit = 2, outerTrustRmax = 1), "cannot be larger")
  expect_error(foceiControl(outerTrustRelStep = 0), "must be > 0")
  expect_error(foceiControl(outerTrustRestarts = -1L))
  expect_error(foceiControl(outerTrustHybridEvery = 0L))
  expect_error(foceiControl(outerTrustHybridEvery = 2.5))
  # a derivative-based outer optimizer must NOT trip the derivative-free
  # fast= downgrade that bobyqa/uobyqa/newuoa do
  expect_true(foceiControl(outerOpt = "trust", fast = TRUE)$fast)
  expect_equal(foceiControl(outerOpt = "trust")$outerOptTxt, "trust")
})

test_that("the trust outer controls survive a control round trip", {
  # A built control is rebuilt from itself (posthoc re-validation, the *f
  # wrappers, rxUiDeparse), so every new argument has to come back as the type
  # and value it went in as -- outerOpt in particular, which is stored as -1L
  # with the function in outerOptFun and recovered by name from outerOptTxt.
  .c <- foceiControl(
    outerOpt = "trust",
    fast = TRUE,
    outerTrustHessian = "fd",
    outerTrustRinit = 0.3,
    outerTrustRmax = 2,
    outerTrustFterm = 1e-7,
    outerTrustMterm = 1e-8,
    outerTrustRelStep = 5e-4,
    outerTrustRestarts = 5L,
    outerTrustHybridEvery = 3L
  )
  .r <- do.call(foceiControl, unclass(.c))
  for (.n in c(
    "outerTrustHessian",
    "outerTrustRinit",
    "outerTrustRmax",
    "outerTrustFterm",
    "outerTrustMterm",
    "outerTrustRelStep",
    "outerTrustRestarts",
    "outerTrustHybridEvery",
    "outerOptTxt"
  )) {
    expect_identical(.r[[.n]], .c[[.n]], info = .n)
  }
  expect_true(is.function(.r$outerOptFun))
  expect_match(paste(deparse(rxode2::rxUiDeparse(.c, "ctl")), collapse = " "), "outerOpt = \"trust\"")
})

test_that("the Newton decrement gate reads a trust result", {
  # positive definite Hessian: 0.5 * g' H^-1 g
  expect_equal(.trustOuterDecrement(list(gradient = c(1, 2), hessian = diag(c(2, 8)))), 0.5 * (1 / 2 + 4 / 8))
  # an indefinite Hessian at a reported minimum is not a minimum
  expect_true(is.na(.trustOuterDecrement(list(gradient = c(1, 0), hessian = diag(c(-1, 1))))))
  expect_true(is.na(.trustOuterDecrement(list(gradient = c(NA_real_, 0), hessian = diag(2)))))
  expect_true(is.na(.trustOuterDecrement(list(gradient = c(1, 0), hessian = NULL))))
})

test_that("the curvature supplier falls back when the analytic Hessian declines", {
  .fn <- function(x) sum(x^2)
  .gr <- function(x) c(2 * x[1], 2 * x[2])
  .box <- c(-Inf, -Inf)
  .hi <- c(Inf, Inf)
  # fast=FALSE: the analytic Hessian is not available at all.  foceiControl()
  # refuses the pinned request, but `fast` can still be downgraded after that, so
  # the runtime demotes with a warning rather than aborting the fit.
  expect_warning(
    .c <- .trustOuterCurvature(
      list(outerTrustHessian = "analytic", fast = FALSE, hessian = function(x, relStep) diag(2)),
      .fn,
      .gr,
      1e-3,
      .box,
      .hi
    ),
    "needs fast"
  )
  expect_equal(.c$hessian(c(1, 1), .gr(c(1, 1))), diag(2))
  expect_equal(.c$calls, 0L)
  expect_false(.c$fallback)

  # available, then refused mid-run: one warning, and every later call goes to
  # BFGS rather than paying the failed probe again
  .n <- 0L
  .ctl <- list(outerTrustHessian = "analytic", fast = TRUE, hessian = function(x, relStep) {
    .n <<- .n + 1L
    stop("analytical outer Hessian unavailable (status -4)")
  })
  .c <- .trustOuterCurvature(.ctl, .fn, .gr, 1e-3, .box, .hi)
  expect_warning(.c$hessian(c(1, 1), .gr(c(1, 1))), "continues with BFGS")
  expect_true(.c$fallback)
  expect_equal(.c$calls, 1L)
  expect_silent(.c$hessian(c(1.1, 1), .gr(c(1.1, 1))))
  expect_equal(.n, 1L)
  expect_equal(.c$calls, 1L)

  # "fd" declines when neither difference direction fits in the box; the
  # supplier answers from BFGS instead of returning NULL to the optimizer
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "fd", fast = FALSE),
    .fn,
    .gr,
    1e-3,
    c(1, 1),
    c(1, 1)
  )
  expect_equal(.c$hessian(c(1, 1), .gr(c(1, 1))), diag(2))

  # outerTrustRelStep must actually reach the analytic entry -- foceiOuterH()
  # takes it as `relStep` and silently keeps its own default otherwise
  .seen <- NULL
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "analytic", fast = TRUE, hessian = function(x, relStep) {
      .seen <<- relStep
      diag(2)
    }),
    .fn,
    .gr,
    5e-4,
    .box,
    .hi
  )
  .c$hessian(c(1, 1), .gr(c(1, 1)))
  expect_equal(.seen, 5e-4)
})

test_that("the BFGS curvature is the C++ update of the former R one", {
  # the damped-BFGS update .trustOuterBfgs() computed in R before it moved to C
  .ref <- function(b, s, y) {
    .bs <- drop(b %*% s)
    .sBs <- sum(s * .bs)
    .sy <- sum(s * y)
    if (is.finite(.sBs) && .sBs > 0 && all(is.finite(y))) {
      .r <- if (.sy >= 0.2 * .sBs) {
        y
      } else {
        .th <- 0.8 * .sBs / (.sBs - .sy)
        .th * y + (1 - .th) * .bs
      }
      .sr <- sum(s * .r)
      if (is.finite(.sr) && .sr > 1e-10 * sqrt(sum(s^2)) * sqrt(sum(.r^2))) {
        b <- b - outer(.bs, .bs) / .sBs + outer(.r, .r) / .sr
      }
    }
    b
  }
  set.seed(1140)
  .nDamp <- 0L
  for (n in c(1L, 2L, 3L, 5L, 8L)) {
    .state <- new.env(parent = emptyenv())
    .state$b <- diag(n)
    .b <- diag(n)
    .x <- rnorm(n)
    .g <- rnorm(n)
    .trustOuterBfgs(.state, .x, .g)
    for (it in 1:40) {
      .s <- rnorm(n) * 10^runif(1, -6, 1)
      .y <- if (it %% 3 == 0) {
        -.s * runif(1) + rnorm(n) * 0.1
      } else {
        drop(crossprod(matrix(rnorm(n * n), n)) %*% .s)
      }
      if (sum(.s * .y) < 0.2 * sum(.s * drop(.b %*% .s))) {
        .nDamp <- .nDamp + 1L
      }
      .x1 <- .x + .s
      .g1 <- .g + .y
      .b <- .ref(.b, .x1 - .x, .g1 - .g)
      .x <- .x1
      .g <- .g1
      # not bitwise: C++ and R may round differently (FMA, no long double)
      expect_equal(.trustOuterBfgs(.state, .x, .g), .b, tolerance = 1e-10)
    }
  }
  expect_gt(.nDamp, 0L)
  # an unreliable secant pair leaves the estimate alone
  .state <- new.env(parent = emptyenv())
  .state$b <- diag(2)
  .trustOuterBfgs(.state, c(0, 0), c(0, 0))
  expect_identical(.trustOuterBfgs(.state, c(1, 0), c(NaN, 0)), diag(2))
  expect_identical(.trustOuterBfgs(.state, c(1, 0), c(NaN, 0)), diag(2))
})

test_that("the finite-difference curvature settles every point it reads", {
  # the gradient callback warm-starts from the last evaluation, so a probe read
  # without settling it first returns the gradient at a stale conditional mode
  .seen <- character()
  .fn <- function(x) {
    .seen <<- c(.seen, paste0("fn:", paste(signif(x, 8), collapse = ",")))
    sum(x^2)
  }
  .gr <- function(x) {
    .seen <<- c(.seen, paste0("gr:", paste(signif(x, 8), collapse = ",")))
    c(2 * x[1], 2 * x[2])
  }
  .fd <- .trustOuterFd(.fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  .g0 <- .gr(c(1, 1))
  .seen <- character()
  .h <- .fd(c(1, 1), .g0)
  expect_equal(.h, diag(c(2, 2)), tolerance = 1e-6)
  # every gr the difference took was preceded by an fn at the SAME point
  .at <- which(startsWith(.seen, "gr:"))
  expect_length(.at, 2L)
  for (.i in .at) {
    expect_gt(.i, 1L)
    expect_identical(sub("^fn:", "", .seen[.i - 1L]), sub("^gr:", "", .seen[.i]))
  }
  # ... and the point is settled again on the way out
  expect_identical(.seen[length(.seen)], "fn:1,1")
})

test_that("the finite-difference curvature keeps its probes out of the history", {
  # .trustOuterFd evaluates the objective and gradient at n probe points and
  # re-settles the point after them; none of those is a point the optimizer
  # asked for.  record(FALSE) is in force for exactly those calls.
  .rec <- new.env(parent = emptyenv())
  .rec$on <- TRUE
  .rec$calls <- character()
  .record <- function(record) {
    .was <- .rec$on
    .rec$on <- record
    .was
  }
  .fn <- function(x) {
    .rec$calls <- c(.rec$calls, paste0("fn:", .rec$on))
    sum(x^2)
  }
  .gr <- function(x) {
    .rec$calls <- c(.rec$calls, paste0("gr:", .rec$on))
    2 * x
  }
  .fd <- .trustOuterFd(.fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf), record = .record)
  expect_equal(.fd(c(1, 1), c(2, 2)), diag(c(2, 2)), tolerance = 1e-6)
  expect_identical(.rec$calls, c("fn:FALSE", "gr:FALSE", "fn:FALSE", "gr:FALSE", "fn:FALSE"))
  expect_true(.rec$on)
})

test_that('FD failures restore the objective before restoring history recording', {
  x <- c(1, 1)
  for (failure in c('base', 'error', 'nonfinite')) {
    point <- x
    recording <- TRUE
    recorded <- logical()
    record <- function(on) {
      was <- recording
      recording <<- on
      was
    }
    fn <- function(z) {
      point <<- z
      recorded <<- c(recorded, recording)
      sum(z^2)
    }
    gr <- function(z) {
      if (failure == 'error') {
        stop('probe failure')
      }
      c(NA_real_, NA_real_)
    }
    g0 <- function() {
      if (failure == 'base') {
        fn(x + 1e-3)
        stop('base failure')
      }
      2 * x
    }
    fd <- .trustOuterFd(fn, gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf), record)
    if (failure != 'nonfinite') {
      expect_error(fd(x, g0()), 'failure')
    } else {
      expect_null(fd(x, g0()))
    }
    expect_identical(point, x)
    expect_true(recording)
    expect_false(any(recorded))
  }
})

test_that("outerTrustHessian = \"fd\" records the points the optimizer asked for", {
  skip_on_cran()
  model <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45
          eta.cl ~ 0.3; add.sd <- 0.7 })
    model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
            d/dt(depot) <- -ka * depot
            d/dt(center) <- ka * depot - cl / v * center
            cp <- center / v
            cp ~ add(add.sd) })
  }
  .fit <- .nlmixr(
    model,
    nlmixr2data::theo_sd,
    "focei",
    foceiControl(
      print = 0L,
      calcTables = FALSE,
      covMethod = "",
      outerOpt = "trust",
      outerTrustHessian = "fd",
      maxOuterIterations = 5L
    )
  )
  .ph <- .fit$parHistData
  .nObj <- sum(.ph$type == "Unscaled")
  .nGrad <- sum(.ph$type %in% c("Gill83 Gradient", "Forward Difference", "Central Difference", "Mixed Gradient"))
  # every recorded objective is the optimizer's own; the probes (n per Hessian,
  # plus the re-settle) were recorded too.  Lazy curvature evaluates value-only
  # at a trial that cannot be accepted, so such a point has no gradient record;
  # every point trust can accept still gets one.
  expect_gt(.nObj, 1L)
  expect_gte(.nObj, .nGrad)
  expect_gt(.nGrad, 1L)
})

test_that("the trust driver hands its control through to the region and curvature", {
  # The unit tests above exercise the helpers directly, so they cannot see the
  # driver reading the wrong control field.  Drive .trustOuter() itself over a
  # quadratic whose answer is known and watch what reaches each seam.
  .seen <- list()
  .control <- list(
    fast = TRUE,
    sigdig = 3,
    maxOuterIterations = 50L,
    outerTrustHessian = "analytic",
    outerTrustRelStep = 5e-4,
    outerTrustRinit = 0.4,
    outerTrustRmax = 3.2,
    outerTrustRestarts = 2L,
    outerTrustFterm = 1e-11,
    outerTrustMterm = 1e-11,
    hessian = function(x, relStep) {
      .seen$relStep <<- relStep
      diag(c(2, 8))
    }
  )
  .ret <- .trustOuter(
    c(3, -2),
    fn = function(x) x[1]^2 + 4 * x[2]^2,
    gr = function(x) c(2 * x[1], 8 * x[2]),
    lower = c(-Inf, -Inf),
    upper = c(Inf, Inf),
    control = .control
  )
  expect_equal(.ret$x, c(0, 0), tolerance = 1e-6)
  expect_equal(.ret$convergence, 0L)
  expect_equal(.seen$relStep, 5e-4)
  expect_gt(.ret$hessianEvaluations, 0L)
  expect_false(.ret$hessianFallback)
  # a true Newton step from a quadratic lands in one iteration, so the restart
  # budget is untouched and the decrement gate is satisfied
  expect_equal(.ret$restarts, 0L)
  expect_lt(.ret$newtonDecrement, .control$outerTrustFterm)

  # An active bound: the unconstrained minimum (0, 0) is outside the box, so
  # every Newton step leaves it.  Rejecting those trials alone converges only
  # linearly onto the bound; the coordinates are held on it instead and the
  # bounded minimum (1, 1) is reached exactly, with the gradient still pointing
  # out (a KKT point, not a stationary one).
  .n <- 0L
  .ret <- .trustOuter(
    c(3, 2),
    fn = function(x) {
      .n <<- .n + 1L
      x[1]^2 + 4 * x[2]^2
    },
    gr = function(x) c(2 * x[1], 8 * x[2]),
    lower = c(1, 1),
    upper = c(Inf, Inf),
    control = .control
  )
  expect_equal(.ret$x, c(1, 1))
  expect_equal(.ret$convergence, 0L)
  expect_identical(.ret$activeBounds, 1:2)
  expect_equal(.ret$gradient, c(2, 8))
  expect_lt(.n, 15L)
  # only x2's bound is active here: the Newton direction is toward (2, 0), so
  # x1 walks 3 -> 2 and never reaches its own bound.  `activeChanges` counts the
  # hold, and nothing is released -- the release itself is covered below.
  .ret <- .trustOuter(
    c(3, 2),
    fn = function(x) (x[1] - 2)^2 + 4 * x[2]^2,
    gr = function(x) c(2 * (x[1] - 2), 8 * x[2]),
    lower = c(1, 1),
    upper = c(Inf, Inf),
    control = .control
  )
  expect_equal(.ret$x, c(2, 1), tolerance = 1e-6)
  expect_identical(.ret$activeBounds, 2L)
  expect_identical(.ret$activeChanges, 1L)
})

test_that("a bound the minimum does not sit on is held and then released", {
  # Rosenbrock from (-1.2, 1) with x2 >= 0: the first steps run down the valley
  # and leave the box through x2, which is held on 0.  With x1 free the gradient
  # at the converged point points back up, so the hold is released and the true
  # interior minimum (1, 1) is reached.  Asserting the mechanism, not just the
  # answer: `activeChanges` is 2 (one hold, one release) and nothing stays held.
  # Without the release this stalls on the bound with x2 == 0.
  .control <- list(
    fast = TRUE,
    sigdig = 3,
    maxOuterIterations = 200L,
    outerTrustHessian = "analytic",
    outerTrustRinit = 0.4,
    outerTrustRmax = 3.2,
    outerTrustRestarts = 2L,
    outerTrustFterm = 1e-11,
    outerTrustMterm = 1e-11,
    hessian = function(x, relStep) {
      matrix(c(1200 * x[1]^2 - 400 * x[2] + 2, -400 * x[1], -400 * x[1], 200), 2, 2)
    }
  )
  .ret <- .trustOuter(
    c(-1.2, 1),
    fn = function(x) 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2,
    gr = function(x) {
      c(-400 * x[1] * (x[2] - x[1]^2) - 2 * (1 - x[1]), 200 * (x[2] - x[1]^2))
    },
    lower = c(-Inf, 0),
    upper = c(Inf, Inf),
    control = .control
  )
  expect_equal(.ret$x, c(1, 1), tolerance = 1e-5)
  expect_equal(.ret$convergence, 0L)
  expect_identical(.ret$activeBounds, integer(0))
  expect_identical(.ret$activeChanges, 2L)
})

test_that("a coordinate held on equal bounds is not released", {
  # x2 in [0, 0]: the gradient there points toward the upper bound, which is
  # the same point, so a release could only re-hold it until the budget ran out
  .ret <- .trustOuter(
    c(0, 0),
    fn = function(x) sum((x - 1)^2),
    gr = function(x) 2 * (x - 1),
    lower = c(-Inf, 0),
    upper = c(Inf, 0),
    control = list(
      fast = TRUE,
      sigdig = 3,
      maxOuterIterations = 100L,
      outerTrustHessian = "analytic",
      outerTrustRestarts = 2L,
      outerTrustFterm = 1e-11,
      outerTrustMterm = 1e-11,
      hessian = function(x, relStep) diag(2, 2)
    )
  )
  expect_equal(.ret$x, c(1, 0), tolerance = 1e-6)
  expect_equal(.ret$convergence, 0L)
  expect_identical(.ret$activeBounds, 2L)
  expect_identical(.ret$activeChanges, 1L)
})

test_that("a bound worse than the incumbent is not held", {
  # From x = 1 (f = -2) the steps leave the box below 0, where f = 0.  Held on
  # 0 the run ends worse than its start, so it returns to x = 1 without holds.
  .ret <- .trustOuter(
    1,
    fn = function(x) 2 * x - 77 * x^2 + 120 * x^3 - 47 * x^4,
    gr = function(x) 2 - 154 * x + 360 * x^2 - 188 * x^3,
    lower = 0,
    upper = 1,
    control = list(
      fast = TRUE,
      sigdig = 3,
      maxOuterIterations = 100L,
      outerTrustHessian = "analytic",
      outerTrustRinit = 8,
      outerTrustRmax = 8,
      outerTrustRestarts = 2L,
      outerTrustFterm = 1e-11,
      outerTrustMterm = 1e-11,
      hessian = function(x, relStep) matrix(-154 + 720 * x - 564 * x^2, 1, 1)
    )
  )
  expect_equal(.ret$x, 0.6186842, tolerance = 1e-4)
  expect_lt(.ret$value, -6.7)
  expect_identical(.ret$activeBounds, integer(0))
})

test_that("a worsening hold cut short by the budget returns the best point", {
  .fn <- function(x) 2 * x - 77 * x^2 + 120 * x^3 - 47 * x^4
  .ret <- .trustOuter(
    1,
    fn = .fn,
    gr = function(x) 2 - 154 * x + 360 * x^2 - 188 * x^3,
    lower = 0,
    upper = 1,
    control = list(
      fast = TRUE,
      sigdig = 3,
      maxOuterIterations = 4L,
      outerTrustHessian = "analytic",
      outerTrustRinit = 8,
      outerTrustRmax = 8,
      outerTrustRestarts = 2L,
      outerTrustFterm = 1e-11,
      outerTrustMterm = 1e-11,
      hessian = function(x, relStep) matrix(-154 + 720 * x - 564 * x^2, 1, 1)
    )
  )
  expect_lte(.ret$value, -2)
  expect_equal(.ret$value, .fn(.ret$x))
})

test_that("holds released from a worse point do not alternate across the box", {
  # From 2 a long first step snaps x to -1, then to 2 (worse), and so on
  .ret <- .trustOuter(
    2,
    fn = function(x) sqrt(1 + 100 * x^2),
    gr = function(x) 100 * x / sqrt(1 + 100 * x^2),
    lower = -1,
    upper = 2,
    control = list(
      fast = TRUE,
      sigdig = 3,
      maxOuterIterations = 200L,
      outerTrustHessian = "analytic",
      outerTrustRinit = 16,
      outerTrustRmax = 16,
      outerTrustRestarts = 2L,
      outerTrustFterm = 1e-11,
      outerTrustMterm = 1e-11,
      hessian = function(x, relStep) matrix(100 / (1 + 100 * x^2)^1.5, 1, 1)
    )
  )
  expect_equal(.ret$x, 0, tolerance = 1e-5)
  expect_equal(.ret$convergence, 0L)
})

test_that("holds do not cycle between equal-valued bounds", {
  .ret <- .trustOuter(
    1,
    fn = function(x) sqrt(1 + 100 * x^2),
    gr = function(x) 100 * x / sqrt(1 + 100 * x^2),
    lower = -1,
    upper = 1,
    control = list(
      fast = TRUE,
      sigdig = 3,
      maxOuterIterations = 200L,
      outerTrustHessian = "analytic",
      outerTrustRinit = 16,
      outerTrustRmax = 16,
      outerTrustRestarts = 2L,
      outerTrustFterm = 1e-11,
      outerTrustMterm = 1e-11,
      hessian = function(x, relStep) matrix(100 / (1 + 100 * x^2)^1.5, 1, 1)
    )
  )
  expect_equal(.ret$x, 0, tolerance = 1e-5)
  expect_equal(.ret$convergence, 0L)
})

test_that("the outer gradient and Hessian are skipped on a trial that cannot be accepted", {
  # The saving is the whole point of the lazy path, and no assertion on the
  # answer can see it: a build that evaluated gr() and the Hessian at every
  # trial would return exactly the same optimum.  So count the callbacks --
  # a trial worse than the incumbent must cost one fn() and nothing else.
  .fn <- 0L
  .gr <- 0L
  .hess <- 0L
  .control <- list(
    fast = TRUE,
    sigdig = 3,
    maxOuterIterations = 100L,
    outerTrustHessian = "analytic",
    outerTrustRinit = 0.4,
    outerTrustRmax = 3.2,
    outerTrustRestarts = 0L,
    outerTrustFterm = 1e-11,
    outerTrustMterm = 1e-11,
    hessian = function(x, relStep) {
      .hess <<- .hess + 1L
      matrix(c(1200 * x[1]^2 - 400 * x[2] + 2, -400 * x[1], -400 * x[1], 200), 2, 2)
    }
  )
  .ret <- .trustOuter(
    c(-1.2, 1),
    fn = function(x) {
      .fn <<- .fn + 1L
      100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
    },
    gr = function(x) {
      .gr <<- .gr + 1L
      c(-400 * x[1] * (x[2] - x[1]^2) - 2 * (1 - x[1]), 200 * (x[2] - x[1]^2))
    },
    lower = c(-Inf, -Inf),
    upper = c(Inf, Inf),
    control = .control
  )
  expect_equal(.ret$x, c(1, 1), tolerance = 1e-5)
  # Rosenbrock from this start is rejection-heavy, so the skip has to bite
  expect_lt(.gr, .fn)
  expect_identical(.hess, .gr)
  expect_identical(.hess, .ret$hessianEvaluations)
  # The skip hands trust the INCUMBENT's curvature for a point that is not the
  # incumbent, which is only sound while the incumbent tracked here is the one
  # trust accepted.  If it ever drifted, the curvature reported at the end would
  # belong to some other point -- so check the reported triple is self
  # consistent, which is the symptom that would reach a fit.
  expect_equal(
    .ret$gradient,
    c(
      -400 * .ret$x[1] * (.ret$x[2] - .ret$x[1]^2) - 2 * (1 - .ret$x[1]),
      200 * (.ret$x[2] - .ret$x[1]^2)
    ),
    tolerance = 1e-8
  )
  expect_equal(
    .ret$hessian,
    matrix(
      c(1200 * .ret$x[1]^2 - 400 * .ret$x[2] + 2, -400 * .ret$x[1], -400 * .ret$x[1], 200),
      2,
      2
    ),
    tolerance = 1e-8
  )
})

test_that("a bound outside the objective's domain is not used to restart trust", {
  .control <- list(
    fast = TRUE,
    maxOuterIterations = 100L,
    outerTrustRinit = 10,
    outerTrustRmax = 100,
    outerTrustFterm = 1e-10,
    outerTrustMterm = 1e-10,
    outerTrustHessian = "analytic",
    hessian = function(x, relStep) matrix(2 * (1 - log(x)) / x^2, 1, 1)
  )
  .ret <- .trustOuter(
    2,
    fn = function(x) if (x <= 0) Inf else log(x)^2,
    gr = function(x) 2 * log(x) / x,
    lower = 0,
    upper = Inf,
    control = .control
  )
  expect_equal(.ret$x, 1, tolerance = 1e-5)
  expect_identical(.ret$convergence, 0L)
  expect_identical(.ret$activeBounds, integer(0))

  # A finite value at the bound is insufficient when its gradient is infinite.
  .control$hessian <- function(x, relStep) matrix(0.5 / x^1.5, 1, 1)
  .ret <- .trustOuter(
    4,
    fn = function(x) if (x < 0) Inf else (sqrt(x) - 1)^2,
    gr = function(x) 1 - 1 / sqrt(x),
    lower = 0,
    upper = Inf,
    control = .control
  )
  expect_equal(.ret$x, 1, tolerance = 1e-5)
  expect_identical(.ret$convergence, 0L)
  expect_identical(.ret$activeBounds, integer(0))
})

test_that("a release cut short by the iteration budget is not convergence", {
  .region <- .trustOuterRegion(c(0, 0), list(outerTrustFterm = 1e-11, outerTrustMterm = 1e-11))
  .lower <- c(-Inf, 0)
  .upper <- c(Inf, Inf)
  .state <- .trustOuterState(.lower, .upper)
  # Re-enter with x2 held at zero: x1 is optimal, but x2 wants back inside.
  .state$held[2] <- TRUE
  .state$heldAt[2] <- 0
  .objfun <- .trustOuterObjfun(
    function(x) x[1]^2 + (x[2] - 1)^2,
    function(x) c(2 * x[1], 2 * (x[2] - 1)),
    list(hessian = function(x, g) diag(c(2, 2))),
    .lower,
    .upper,
    .region,
    .state
  )
  .ret <- .trustOuterRun(.objfun, c(0, 0), .region, 1L, 0L, .state)
  expect_identical(.ret$activeBounds, integer(0))
  expect_false(.ret$converged)
  expect_true(.ret$underConverged)
  expect_equal(.ret$newtonDecrement, 1)
})

test_that("a run that ends away from the incumbent refuses to vouch for its curvature", {
  # The value-only shortcut answers a trial with the INCUMBENT's gradient and
  # Hessian, which is only sound while that incumbent is the point trust
  # accepted.  Both accept at rho >= 1/4 and no randomized run has separated
  # them -- but if floating-point differences ever separated them, the curvature
  # reported at the end would belong to another point.  Poison the incumbent to
  # stand in for that: a value below
  # anything reachable makes the shortcut fire on every trial, so trust ends
  # somewhere the incumbent does not name.
  .region <- .trustOuterRegion(c(1, 1), list(outerTrustFterm = 1e-11, outerTrustMterm = 1e-11))
  .state <- .trustOuterState(c(-Inf, -Inf), c(Inf, Inf))
  .curvature <- list(calls = 0L, fallback = FALSE, hessian = function(x, g) diag(c(2, 8)))
  .objfun <- .trustOuterObjfun(
    function(x) x[1]^2 + 4 * x[2]^2,
    function(x) c(2 * x[1], 8 * x[2]),
    .curvature,
    c(-Inf, -Inf),
    c(Inf, Inf),
    .region,
    .state
  )
  .state$inc <- list(
    x = c(99, 99),
    value = -1e300,
    gradient = c(0, 0),
    hessian = diag(2),
    gm = c(0, 0),
    hm = diag(2)
  )
  .ret <- .trustOuterRun(.objfun, c(3, 2), .region, 50L, 0L, .state)
  # no decrement is read out of curvature that cannot be vouched for, and the
  # incumbent is dropped so a re-entry would rebuild it from trust's own point
  expect_true(is.na(.ret$newtonDecrement))
  expect_true(.ret$underConverged)
  expect_null(.state$inc)
  expect_match(.trustOuterMessage(.ret), "stationary")
})

test_that("a hold cut short by the iteration budget still returns a point in the box", {
  # The hold is signalled by a condition raised from objfun, so trust returns
  # through its error path, where `argument` is the trial that left the box and
  # not a point it ever accepted.  Taking that as the answer put a parameter
  # outside its bound; the incumbent is given back instead.  Every budget is
  # swept because which one stops mid-hold is not obvious from the outside.
  .control <- list(
    fast = TRUE,
    sigdig = 3,
    outerTrustRestarts = 0L,
    outerTrustFterm = 1e-11,
    outerTrustMterm = 1e-11,
    outerTrustHessian = "analytic",
    hessian = function(x, relStep) diag(c(2, 8))
  )
  .lower <- c(1, 1)
  .warn <- character()
  for (.it in seq_len(20)) {
    .control$maxOuterIterations <- .it
    .ret <- withCallingHandlers(
      .trustOuter(
        c(3, 2),
        fn = function(x) x[1]^2 + 4 * x[2]^2,
        gr = function(x) c(2 * x[1], 8 * x[2]),
        lower = .lower,
        upper = c(Inf, Inf),
        control = .control
      ),
      warning = function(w) {
        .warn <<- c(.warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_true(all(.ret$x >= .lower), info = paste("maxOuterIterations =", .it))
  }
  # RcppTrust reports the condition as "error in first/last call to objfun";
  # that is this driver's own control flow and must not reach the fit's runInfo
  expect_false(any(grepl("call to objfun", .warn, fixed = TRUE)))
})

test_that("outerOpt='trust' fits and consumes the analytic outer Hessian", {
  skip_on_cran()
  model <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45
          eta.cl ~ 0.3; add.sd <- 0.7 })
    model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
            d/dt(depot) <- -ka * depot
            d/dt(center) <- ka * depot - cl / v * center
            cp <- center / v
            cp ~ add(add.sd) })
  }
  d <- nlmixr2data::theo_sd
  ctl <- function(...) {
    foceiControl(print = 0L, calcTables = FALSE, covMethod = "", outerOpt = "trust", ...)
  }
  fitA <- .nlmixr(model, d, "focei", ctl(fast = TRUE, outerTrustHessian = "analytic"))
  # The counter is what proves the analytic Hessian ran; equal objectives alone
  # cannot tell it from the quasi-Newton fallback.
  expect_gt(fitA$env$optReturn$hessianEvaluations, 0L)
  expect_false(fitA$env$optReturn$hessianFallback)
  expect_true(is.finite(fitA$objf))

  fitB <- .nlmixr(model, d, "focei", ctl(fast = TRUE, outerTrustHessian = "bfgs"))
  expect_equal(fitB$env$optReturn$hessianEvaluations, 0L)
  expect_equal(fitB$objf, fitA$objf, tolerance = 1e-3)

  # "auto" is the BFGS update by default: no Hessian is asked for, the same optimum
  fitD <- withr::with_options(list(nlmixr2est.outerHessianSweep = NULL), .nlmixr(model, d, "focei", ctl(fast = TRUE)))
  expect_equal(fitD$env$optReturn$hessianEvaluations, 0L)
  expect_equal(fitD$objf, fitA$objf, tolerance = 1e-3)

  # the hybrid asks for the exact Hessian only now and then, the same optimum
  fitH <- .nlmixr(model, d, "focei", ctl(fast = TRUE, outerTrustHessian = "hybrid"))
  expect_gt(fitH$env$optReturn$hessianEvaluations, 0L)
  expect_lt(fitH$env$optReturn$hessianEvaluations, fitA$env$optReturn$hessianEvaluations)
  expect_false(fitH$env$optReturn$hessianFallback)
  expect_equal(fitH$objf, fitA$objf, tolerance = 1e-3)

  # ... and it reaches the same optimum as the shipping outer optimizer
  fitN <- .nlmixr(
    model,
    d,
    "focei",
    foceiControl(print = 0L, calcTables = FALSE, covMethod = "", outerOpt = "nlminb", fast = TRUE)
  )
  expect_equal(fitA$objf, fitN$objf, tolerance = 1e-3)
  expect_equal(unname(fixef(fitA)), unname(fixef(fitN)), tolerance = 1e-2)
})

test_that("outerOpt='trust' holds a coordinate on an active bound and converges", {
  skip_on_cran()
  # An upper bound below the unconstrained optimum: every Newton step from
  # inside the box points out through it.  Rejecting those trials only shrinks
  # the region, which converges linearly onto the bound and can stop there
  # with a large gradient.  The driver holds the coordinate on the bound
  # instead and finishes the others; the bounded optimum is the one L-BFGS-B
  # finds.
  model <- function() {
    ini({ tka <- c(-Inf, 0.1, 0.3); tcl <- 1; tv <- 3.45
          eta.cl ~ 0.3; add.sd <- 0.7 })
    model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
            d/dt(depot) <- -ka * depot
            d/dt(center) <- ka * depot - cl / v * center
            cp <- center / v
            cp ~ add(add.sd) })
  }
  d <- nlmixr2data::theo_sd
  ctl <- function(...) {
    foceiControl(print = 0L, calcTables = FALSE, covMethod = "", fast = TRUE, ...)
  }
  fitT <- .nlmixr(model, d, "focei", ctl(outerOpt = "trust"))
  fitL <- .nlmixr(model, d, "focei", ctl(outerOpt = "lbfgsb3c"))
  expect_equal(unname(fixef(fitT)["tka"]), 0.3, tolerance = 1e-4)
  expect_identical(fitT$env$optReturn$activeBounds, 1L)
  expect_true(fitT$env$optReturn$converged)
  expect_equal(fitT$objf, fitL$objf, tolerance = 1e-3)
  expect_equal(unname(fixef(fitT)), unname(fixef(fitL)), tolerance = 1e-2)
})

test_that("outerOpt='trust' reaches the optimum from a start that floors an omega", {
  skip_on_cran()
  # The bound that actually bit in practice is not a theta ceiling but the
  # omega floor: `diagOmegaBoundLower` puts a diagonal omega's lower bound at
  # its own initial estimate over 100, so a start 100x above the optimum makes
  # that bound active.  Starting `eta.cl` at 60 floors it at 0.6, where the
  # unconstrained optimum (about 0.11) is well outside -- every Newton step
  # leaves the box through it.  Before the hold this stopped 155 objective
  # units above where `outerOpt="lbfgsb3c"` and `"nlminb"` land.
  model <- function() {
    ini({ tka <- -1.5; tcl <- 1.8; tv <- 4.2
          eta.cl ~ 60; add.sd <- 2.5 })
    model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
            d/dt(depot) <- -ka * depot
            d/dt(center) <- ka * depot - cl / v * center
            cp <- center / v
            cp ~ add(add.sd) })
  }
  d <- nlmixr2data::theo_sd
  ctl <- function(...) {
    foceiControl(print = 0L, calcTables = FALSE, covMethod = "", fast = TRUE, ...)
  }
  fitT <- .nlmixr(model, d, "focei", ctl(outerOpt = "trust"))
  fitL <- .nlmixr(model, d, "focei", ctl(outerOpt = "lbfgsb3c"))
  expect_equal(fitT$objf, fitL$objf, tolerance = 1e-3)
  expect_equal(unname(fixef(fitT)), unname(fixef(fitL)), tolerance = 1e-2)
  # the omega really is the parameter sitting on its floor, and the driver
  # says so: parameter 5 is the omega, after the four thetas
  expect_equal(unname(fitT$omega[1, 1]), 0.6, tolerance = 1e-5)
  expect_identical(fitT$env$optReturn$activeBounds, 5L)
  expect_true(fitT$env$optReturn$converged)
})

test_that("outerTrustHessian = \"auto\" is the BFGS update, \"hybrid\" reseeds from the exact Hessian", {
  # by default "auto" is the BFGS update, also for a control that records nothing (a direct nlmixr2Est() call)
  withr::local_options(nlmixr2est.outerHessianSweep = NULL)
  expect_identical(.trustOuterMethod(list(outerTrustHessian = "auto", fast = TRUE, hessian = identity)), "bfgs")
  .fn <- function(x) sum(x^2)
  .gr <- function(x) 2 * x
  .box <- c(-Inf, -Inf)
  .hi <- c(Inf, Inf)
  .seen <- new.env(parent = emptyenv())
  .seen$calls <- 0L
  .hess <- function(x, relStep) {
    .seen$calls <- .seen$calls + 1L
    diag(2) * 2
  }
  for (.m in c("auto", "bfgs")) {
    .c <- .trustOuterCurvature(list(outerTrustHessian = .m, fast = TRUE, hessian = .hess), .fn, .gr, 1e-3, .box, .hi)
    expect_identical(.c$method, "bfgs", info = .m)
    .c$hessian(c(1, 1), .gr(c(1, 1)))
    expect_identical(.c$calls, 0L, info = .m)
  }
  expect_identical(.seen$calls, 0L)
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, hessian = .hess),
    .fn,
    .gr,
    1e-3,
    .box,
    .hi
  )
  expect_identical(.c$method, "hybrid")
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "analytic", fast = TRUE, hessian = .hess),
    .fn,
    .gr,
    1e-3,
    .box,
    .hi
  )
  expect_identical(.c$method, "analytic")
  expect_equal(.c$hessian(c(1, 1), .gr(c(1, 1))), diag(2) * 2)
  expect_identical(.seen$calls, 1L)
  # without fast = TRUE there is no exact Hessian: BFGS, said only when asked for by name
  expect_identical(.trustOuterMethod(list(outerTrustHessian = "auto", fast = FALSE)), "bfgs")
  expect_warning(
    expect_identical(.trustOuterMethod(list(outerTrustHessian = "hybrid", fast = FALSE)), "bfgs"),
    "needs fast=TRUE"
  )
  expect_error(foceiControl(outerOpt = "trust", outerTrustHessian = "hybrid"), "requires fast")
  # the one-sweep exact Hessian (opt-in) is cheap: "auto" asks for it every iteration
  withr::local_options(nlmixr2est.outerHessianSweep = TRUE)
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "auto", fast = TRUE, hessian = .hess),
    .fn,
    .gr,
    1e-3,
    .box,
    .hi
  )
  expect_identical(.c$method, "analytic")
})

test_that("the hybrid reseeds BFGS from the exact Hessian on its first call and every fifth after", {
  .fn <- function(x) x[1]^2 + 4 * x[2]^2
  .gr <- function(x) c(2 * x[1], 8 * x[2])
  .k <- 0L
  .hess <- function(x, relStep) {
    .k <<- .k + 1L
    diag(c(2, 8))
  }
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, hessian = .hess),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  .x <- c(1, 1)
  .exact <- logical()
  for (.i in 1:11) {
    .before <- .k
    .c$hessian(.x, .gr(.x))
    .exact <- c(.exact, .k > .before)
    if (.i == 1L) {
      # the seed is the exact matrix, not the identity
      expect_equal(.c$b, diag(c(2, 8)))
    }
    .x <- .x * 0.7
  }
  expect_identical(which(.exact), c(1L, 6L, 11L))
  expect_identical(.c$calls, 3L)
  expect_false(.c$fallback)

  # an indefinite exact Hessian serves its step but does not seed the damped update
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, hessian = function(x, relStep) diag(c(2, -1))),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  expect_equal(.c$hessian(c(1, 1), .gr(c(1, 1))), diag(c(2, -1)))
  expect_equal(.c$b, diag(2))

  # foceiControl(outerTrustHybridEvery=) sets the interval
  .k <- 0L
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, outerTrustHybridEvery = 3L, hessian = .hess),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  .exact <- logical()
  .x <- c(1, 1)
  for (.i in 1:7) {
    .before <- .k
    .c$hessian(.x, .gr(.x))
    .exact <- c(.exact, .k > .before)
    .x <- .x * 0.7
  }
  expect_identical(which(.exact), c(1L, 4L, 7L))
  expect_identical(foceiControl()$outerTrustHybridEvery, 5L)
})

test_that("a refused exact Hessian under \"auto\" continues on BFGS without a note", {
  # "auto" asks for the exact Hessian only with the one-sweep option
  withr::local_options(nlmixr2est.outerHessianSweep = TRUE)
  .fn <- function(x) sum(x^2)
  .gr <- function(x) 2 * x
  .refuse <- function(x, relStep) stop("analytical outer Hessian unavailable (status -4)")
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "auto", fast = TRUE, hessian = .refuse),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  expect_no_warning(.h <- .c$hessian(c(1, 1), .gr(c(1, 1))))
  expect_equal(.h, diag(2))
  expect_true(.c$fallback)
  expect_identical(.c$method, "bfgs")
  .c <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, hessian = .refuse),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  expect_warning(.c$hessian(c(1, 1), .gr(c(1, 1))), "continues with BFGS")
})

test_that("the end-point check of a hybrid run asks for the exact Hessian, and differences when refused", {
  .fn <- function(x) x[1]^2 + 4 * x[2]^2
  .gr <- function(x) c(2 * x[1], 8 * x[2])
  .n <- 0L
  .hess <- function(x, relStep) {
    .n <<- .n + 1L
    diag(c(2, 8))
  }
  .cur <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, hessian = .hess),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  .cur$b <- diag(c(1e-3, 1e-3))
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  .x <- c(1e-5, 1e-5)
  expect_equal(.verify(.x, .gr(.x)), diag(c(2, 8)))
  expect_identical(.n, 1L)
  expect_equal(.cur$b, diag(c(2, 8)))
  expect_identical(.cur$xPrev, .x)

  # refused: the run is BFGS from here on, and the check differences the gradient
  .cur <- .trustOuterCurvature(
    list(outerTrustHessian = "hybrid", fast = TRUE, hessian = function(x, relStep) stop("refused")),
    .fn,
    .gr,
    1e-3,
    c(-Inf, -Inf),
    c(Inf, Inf)
  )
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  expect_warning(.h <- .verify(.x, .gr(.x)), "continues with BFGS")
  expect_equal(.h, diag(c(2, 8)), tolerance = 1e-6)
  expect_identical(.cur$method, "bfgs")
})

test_that("the end-point check does not call a BFGS run that stopped on a stationary point unconverged", {
  # a curvature far too small makes g' B^-1 g huge at a point that is stationary: the matrix is wrong, not the point
  .fn <- function(x) x[1]^2 + 4 * x[2]^2
  .gr <- function(x) c(2 * x[1], 8 * x[2])
  .lo <- c(-Inf, -Inf)
  .hi <- c(Inf, Inf)
  .state <- NULL
  .run <- function(verify) {
    .region <- .trustOuterRegion(c(0.3, 0.2), list(outerTrustFterm = 1e-8, outerTrustMterm = 1e-8))
    .state <<- .trustOuterState(.lo, .hi)
    .state$verify <- verify
    .cur <- list(hessian = function(x, g) diag(c(1e-3, 1e-3)))
    .obj <- .trustOuterObjfun(.fn, .gr, .cur, .lo, .hi, .region, .state)
    .trustOuterRun(.obj, c(0.3, 0.2), .region, 500L, 0L, .state)
  }
  .without <- .run(NULL)
  expect_true(.without$converged)
  expect_true(.without$underConverged)
  expect_match(.trustOuterMessage(.without), "stationary")
  .fd <- .trustOuterFd(.fn, .gr, 1e-3, .lo, .hi)
  .with <- .run(function(x, g, held) .fd(x, g, held))
  expect_true(.with$converged)
  expect_false(.with$underConverged)
  expect_lt(.with$newtonDecrement, 1e-8)
  expect_match(.trustOuterMessage(.with), "relative convergence")
  expect_equal(.with$argument, .without$argument)
  # a restart re-enters at the incumbent and reads its cached model: that must be the checked matrix
  expect_equal(.state$inc$hessian, diag(c(2, 8)), tolerance = 1e-6)
  expect_equal(.state$inc$hm, diag(c(2, 8)), tolerance = 1e-6)

  # a run that really stopped early is still reported: the exact curvature there says so
  .region <- .trustOuterRegion(c(0.3, 0.2), list(outerTrustFterm = 1e-8, outerTrustMterm = 1e-8))
  .state <- .trustOuterState(.lo, .hi)
  .checked <- 0L
  .state$verify <- function(x, g, held) {
    .checked <<- .checked + 1L
    .trustOuterFd(.fn, .gr, 1e-3, .lo, .hi)(x, g, held)
  }
  .cur <- list(hessian = function(x, g) diag(c(2, 8)))
  .obj <- .trustOuterObjfun(.fn, .gr, .cur, .lo, .hi, .region, .state)
  .early <- .trustOuterRun(.obj, c(0.3, 0.2), .region, 1L, 0L, .state)
  # out of budget: no restart can follow, so the check is not paid for
  expect_identical(.checked, 0L)
  expect_false(.early$converged)
  expect_true(.early$underConverged)
  expect_match(.trustOuterMessage(.early), "iteration limit")
})

test_that("the end-point check probes only the free coordinates and leaves the fit's state alone", {
  .fn <- function(x) x[1]^2 + 4 * (x[2] - 1)^2
  .gr <- function(x) c(2 * x[1], 8 * (x[2] - 1))
  # an equal-bound coordinate has no room for a difference step: held, it is not probed
  .lo <- c(-Inf, 0)
  .hi <- c(Inf, 0)
  .cur <- .trustOuterCurvature(list(outerTrustHessian = "bfgs"), .fn, .gr, 1e-3, .lo, .hi)
  .cur$b <- diag(c(1e-3, 5))
  .cur$xPrev <- c(9, 0)
  .cur$gPrev <- .gr(c(9, 0))
  .holds <- logical()
  .hold <- function(h) {
    .holds <<- c(.holds, h)
    TRUE
  }
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, .lo, .hi, hold = .hold)
  .x <- c(1e-5, 0)
  .h <- .verify(.x, .gr(.x), c(FALSE, TRUE))
  expect_equal(.h, diag(c(2, 5)), tolerance = 1e-6)
  expect_equal(.cur$b, .h)
  # the next secant pair starts at the checked point, not a trial the run left behind
  expect_identical(.cur$xPrev, .x)
  expect_identical(.cur$gPrev, .gr(.x))
  expect_identical(.holds, c(TRUE, FALSE))
  # nothing to check with when the curvature is exact
  .cur$method <- "analytic"
  expect_null(.verify(.x, .gr(.x), c(FALSE, TRUE)))
})

test_that("the end-point check undecides a failed probe but lets a stop request through", {
  .fn <- function(x) stop("probe failed")
  .gr <- function(x) 2 * x
  .cur <- .trustOuterCurvature(list(outerTrustHessian = "bfgs"), .fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  expect_null(.verify(c(1, 1), c(2, 2)))
  local_mocked_bindings(.nmStopFileRequested = function() TRUE)
  expect_error(.verify(c(1, 1), c(2, 2)), "probe failed")
})

test_that("the end-point check keeps the BFGS curvature where it cannot difference", {
  .fn <- function(x) x[1]^2 + 4 * (x[2] - 1)^2
  # a held coordinate whose gradient is not finite does not void the free block
  .gr <- function(x) c(2 * x[1], if (x[2] <= 0) NaN else 8 * (x[2] - 1))
  .cur <- .trustOuterCurvature(list(outerTrustHessian = "bfgs"), .fn, .gr, 1e-3, c(-Inf, 0), c(Inf, 2))
  .cur$b <- diag(c(1e-3, 5))
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, c(-Inf, 0), c(Inf, 2))
  expect_equal(.verify(c(1e-5, 0), .gr(c(1e-5, 0)), c(FALSE, TRUE)), diag(c(2, 5)), tolerance = 1e-6)

  # an equal-bound coordinate trust never left has no room for a step: it is not probed either
  .gr <- function(x) c(2 * x[1], 8 * (x[2] - 1))
  .cur <- .trustOuterCurvature(list(outerTrustHessian = "bfgs"), .fn, .gr, 1e-3, c(-Inf, 0), c(Inf, 0))
  .cur$b <- diag(c(1e-3, 5))
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, c(-Inf, 0), c(Inf, 0))
  expect_equal(.verify(c(1e-5, 0), .gr(c(1e-5, 0)), c(FALSE, FALSE)), diag(c(2, 5)), tolerance = 1e-6)

  # an indefinite difference is reported but does not replace B; the secant pair still restarts here
  .fn <- function(x) x[1]^2 - x[2]^2
  .gr <- function(x) c(2 * x[1], -2 * x[2])
  .cur <- .trustOuterCurvature(list(outerTrustHessian = "bfgs"), .fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  .cur$xPrev <- c(9, 9)
  .cur$gPrev <- .gr(c(9, 9))
  .verify <- .trustOuterVerify(.cur, .fn, .gr, 1e-3, c(-Inf, -Inf), c(Inf, Inf))
  expect_equal(.verify(c(0.1, 0.1), .gr(c(0.1, 0.1))), diag(c(2, -2)), tolerance = 1e-6)
  expect_equal(.cur$b, diag(2))
  expect_identical(.cur$xPrev, c(0.1, 0.1))
})
