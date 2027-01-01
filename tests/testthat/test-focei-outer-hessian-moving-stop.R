# The outer Hessian's third derivatives are differences along each eta.  The second derivatives jump
# where an observation meets the stop of an infusion whose duration has an eta, so a step across the
# stop must not enter the difference.
movingStopModel <- function() {
  ini({
    tcl <- log(2)
    tv <- log(10)
    tdur <- log(2)
    add.sd <- 0.5
    eta.cl ~ 0.1
    eta.dur ~ 0.1
  })
  model({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    dur(central) <- exp(tdur + eta.dur)
    cp <- central / v
    cp ~ add(add.sd)
  })
}

# The outer Hessians at two steps with eta = 0 kept, so every infusion stops 2 h after its start;
# `near` is the observation next to the stop.
movingStopHessians <- function(near, doses = 0, steps = c(1e-3, 1e-5)) {
  nd <- length(doses)
  data <- data.frame(
    ID = 1L,
    TIME = c(doses, 1, near, 3, 6, 10),
    DV = c(rep(NA, nd), 4.2, 8.9, 6.1, 4.1, 1.2),
    AMT = c(rep(100 / nd, nd), rep(0, 5)),
    RATE = c(rep(-2, nd), rep(0, 5)),
    EVID = c(rep(1L, nd), rep(0L, 5))
  )
  out <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    out <<- lapply(steps, function(h) tryCatch(control$hessian(par, relStep = h), error = conditionMessage))
    list(x = par, convergence = 0L, message = "probe")
  }
  withr::with_options(
    list(nlmixr2est.outerHessianSweep = FALSE),
    .nlmixr(
      movingStopModel,
      data,
      "focei",
      control = foceiControl(
        fast = TRUE,
        outerOpt = probe,
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        etaMat = matrix(0, 1, 2),
        maxInnerIterations = 0L,
        etaPolish = "none",
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
      )
    )
  )
  out
}

test_that("an observation within a difference step of an estimated infusion stop keeps the outer Hessian", {
  skip_on_cran()
  # the step 1e-3 moves the stop by 2e-3, the step 1e-5 by 2e-5
  for (near in c(1.9995, 2.0005, 1.9985, 2.0015, 1.9)) {
    h <- movingStopHessians(near)
    expect_true(is.numeric(h[[1]]), info = h[[1]])
    expect_equal(h[[1]], h[[2]], tolerance = 1e-4, info = paste("observation at", near))
  }
})

test_that("every element takes the same side when the observation is almost at the stop", {
  skip_on_cran()
  # the Hessian is continuous up to the stop on the observation's own side
  for (sgn in c(-1, 1)) {
    at <- movingStopHessians(2 + sgn * 1e-7, steps = 1e-3)[[1]]
    by <- movingStopHessians(2 + sgn * 1e-4, steps = 1e-5)[[1]]
    expect_true(is.numeric(at), info = at)
    expect_equal(at, by, tolerance = 1e-3, info = paste("side", sgn))
  }
})

test_that("an observation between two moving stops takes a smaller step or says why not", {
  skip_on_cran()
  h <- movingStopHessians(2.0003, doses = c(0, 6e-4))
  expect_true(is.numeric(h[[1]]), info = h[[1]])
  expect_equal(h[[1]], h[[2]], tolerance = 1e-4)
  h <- movingStopHessians(2.0005, doses = c(0, 2e-3))
  expect_true(is.numeric(h[[1]]), info = h[[1]])
  expect_equal(h[[1]], h[[2]], tolerance = 1e-4)
  h <- movingStopHessians(2.000001, doses = c(0, 2e-6), steps = 1e-3)
  expect_match(h[[1]], "subject 1: observation between two moving event times")
})

# DV is such that eta = 0 is the inner optimum, with a residual at the observation next to the stop
movingStopGradient <- function(model, near, dv, ..., data = NULL, analytic = TRUE, looser = FALSE) {
  data <- data %||%
    data.frame(
      ID = 1L,
      TIME = c(0, 0.7, 1.4, near, 2.6, 4, 7, 11),
      DV = c(NA, dv),
      AMT = c(100, rep(0, 7)),
      RATE = c(-2, rep(0, 7)),
      EVID = c(1L, rep(0L, 7))
    )
  out <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    analytic <- as.numeric(gr(par))
    h <- if (looser) 1e-3 else 5e-6
    difference <- vapply(
      seq_along(par),
      function(j) {
        at <- function(s) {
          x <- par
          x[j] <- x[j] + s
          fn(x)
        }
        (at(h) - at(-h)) / (2 * h)
      },
      numeric(1)
    )
    out <<- list(analytic = analytic, difference = difference)
    list(x = par, convergence = 0L, message = "probe")
  }
  tight <- list(
    maxInnerIterations = 2000L,
    epsilon = 1e-11,
    sigdig = 8,
    etaPolish = "none",
    rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = 1e-12, rtolSens = 1e-12)
  )
  args <- list(fast = TRUE, outerOpt = probe, print = 0, covMethod = "", calcTables = FALSE, ...)
  warned <- character(0)
  fit <- withCallingHandlers(
    suppressMessages(nlmixr(model, data, "focei", control = do.call(foceiControl, c(args, if (!looser) tight)))),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      tryInvokeRestart("muffleWarning")
    }
  )
  # a fit keeps some of its warnings in runInfo
  out$warned <- c(warned, fit$runInfo)
  if (analytic) {
    expect_gt(fit$env$nAnalyticGradDirect, 0)
  }
  out
}

movingStopLl <- function() {
  ini({
    tcl <- log(2)
    tv <- log(10)
    tdur <- log(2)
    add.sd <- 0.5
    eta.cl ~ 0.1
    eta.dur ~ 0.1
  })
  model({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    dur(central) <- exp(tdur + eta.dur)
    cp <- central / v
    ll(cp) ~ -log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
  })
}

movingStopData <- list(
  list(
    near = 1.9999,
    dv = c(3.2172518309, 6.4778464032, 7.9903378780, 7.2296955295, 5.7173191856, 2.9517396267, 1.3398688977)
  ),
  list(
    near = 2.00003,
    dv = c(3.0315541750, 6.1324951896, 7.7086322723, 7.3288891188, 5.7992315239, 3.0048597249, 1.3686293827)
  )
)

test_that("the gradient with detHessian = 'conditional' is right next to an estimated infusion stop", {
  skip_on_cran()
  for (d in movingStopData) {
    g <- movingStopGradient(movingStopModel, d$near, d$dv, detHessian = "conditional")
    expect_equal(g$analytic, g$difference, tolerance = 1e-3, info = paste("observation at", d$near))
  }
})

test_that("the gradient of an ll() model is right next to an estimated infusion stop", {
  skip_on_cran()
  for (d in movingStopData) {
    g <- movingStopGradient(movingStopLl, d$near, d$dv)
    expect_equal(g$analytic, g$difference, tolerance = 1e-3, info = paste("observation at", d$near))
  }
})

# Equal infusions at `starts`, 2 h long at eta = 0, observed at `t`: DV is such that eta = 0 is the inner optimum
movingStopTwo <- function(t, starts, amt) {
  cp <- function(e) {
    cl <- 2 * exp(e[1])
    dur <- 2 * exp(e[2])
    one <- function(s) {
      a <- 1 - exp(-cl / 10 * pmin(pmax(s, 0), dur))
      amt / dur / cl * a * exp(-cl / 10 * pmax(s - dur, 0))
    }
    rowSums(vapply(starts, function(s) one(t - s), numeric(length(t))))
  }
  h <- 1e-7
  j <- cbind(cp(c(h, 0)) - cp(c(-h, 0)), cp(c(0, h)) - cp(c(0, -h))) / (2 * h)
  .testSeed(3)
  e <- 0.3 * rnorm(length(t))
  dv <- cp(c(0, 0)) + e - j %*% solve(crossprod(j), crossprod(j, e))
  n <- length(starts)
  data <- data.frame(
    ID = 1L,
    TIME = c(starts, t),
    DV = c(rep(NA, n), dv),
    AMT = c(rep(amt, n), 0 * t),
    RATE = c(rep(-2, n), 0 * t),
    EVID = c(rep(1L, n), 0L * seq_along(t))
  )
  data[order(data$TIME, -data$EVID), ]
}

test_that("a gradient sees equal jumps on both sides of an observation", {
  skip_on_cran()
  # in the middle, and with one stop inside and one outside half the step
  for (d in list(c(2.0003, 6e-4), c(2.0005, 2e-3))) {
    data <- movingStopTwo(c(0.5, 1, 1.5, d[1], 3, 4, 6, 8, 11), c(0, d[2]), 50)
    g <- movingStopGradient(movingStopModel, detHessian = "conditional", data = data)
    expect_equal(g$analytic, g$difference, tolerance = 1e-3, info = paste("observation at", d[1]))
  }
})

test_that("an ll() gradient between two moving stops takes a smaller step", {
  skip_on_cran()
  # two of many observations: each jump is small in the subject's summed block
  t <- sort(c(seq(0.2, 1.9, 0.1), seq(2.1, 11.9, 0.1), seq(12.2, 13.9, 0.1), seq(14.1, 23, 0.1), 2 - 3e-5, 14 + 3e-5))
  data <- movingStopTwo(t, c(0, 12), 100)
  g <- movingStopGradient(movingStopLl, data = data, looser = TRUE)
  expect_false(any(grepl("between two moving", g$warned)))
  # -86.7 with both observations farther from the stops, -964 with the jumps in the difference
  expect_equal(g$analytic[2], -86.7, tolerance = 0.05)
  # the other two were 0.011 and 0.008, or 3 and 452, by the step search
  # (ratios: below its tolerance expect_equal() compares absolutely)
  expect_equal(g$analytic[c(1, 3)] / c(-0.0029, -0.0059), c(1, 1), tolerance = 0.1)
  # one stop inside and one outside half the step
  data <- movingStopTwo(c(0.5, 1, 1.5, 2.0001, 3, 4, 6, 8, 11), c(0, 4e-4), 50)
  g <- movingStopGradient(movingStopLl, data = data)
  expect_false(any(grepl("between two moving", g$warned)))
  expect_equal(g$analytic[1:3], g$difference[1:3], tolerance = 0.01)
})

test_that("a declined gradient names the subject between two moving stops by its ID", {
  skip_on_cran()
  data <- movingStopTwo(c(0.5, 1, 1.5, 2.000001, 3, 4, 6, 8, 11), c(0, 2e-6), 50)
  data$ID <- 7L
  for (type in c("conditional", "ll")) {
    g <- if (type == "ll") {
      movingStopGradient(movingStopLl, data = data, analytic = FALSE)
    } else {
      movingStopGradient(movingStopModel, detHessian = "conditional", data = data, analytic = FALSE)
    }
    w <- grep("outer gradient", g$warned, value = TRUE)
    expect_match(w, "subject 7: observation between two moving event times", all = FALSE, info = type)
    # each renders on one line of runInfo
    expect_true(all(nchar(w) < 75), info = type)
  }
})

test_that("the analytic covariance sees an observation between two moving stops", {
  skip_on_cran()
  fit <- function(gap, amt) {
    data <- do.call(
      rbind,
      lapply(1:3, function(i) {
        data.frame(
          ID = i,
          TIME = c(0, gap, 1, if (i == 1) 2 + gap / 2 else 1.7, 3, 6, 10),
          DV = c(NA, NA, c(4.2, 8.9, 6.1, 4.1, 1.2) * c(1, 1.15, 0.9)[i]),
          AMT = c(amt, rep(0, 5)),
          RATE = c(-2, -2, rep(0, 5)),
          EVID = c(1L, 1L, rep(0L, 5))
        )
      })
    )
    .nlmixrMsg(
      movingStopModel,
      data,
      "focei",
      control = foceiControl(
        fast = FALSE,
        print = 0,
        covMethod = "analytic",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        maxInnerIterations = 0L,
        etaMat = matrix(0, 3, 2),
        etaPolish = "none"
      )
    )
  }
  se <- function(f) sqrt(diag(as.matrix(f$cov)))[1:4]
  near <- fit(6e-4, c(50, 50))$fit
  expect_match(near$covMethod, "analytic")
  # (the second standard error was 0.030 with the jumps in the difference)
  expect_equal(se(near)[[2]] / se(fit(0.02, c(50, 50))$fit)[[2]], 1, tolerance = 0.05)
  # too close for any step: the differences across both stops, and the subject is named
  # (differences of the objective gave 0.040 and 0.011 for the second and third)
  close <- .covSite(".foceiAnalyticShiSides", fit(2e-6, c(80, 20)))
  expect_match(close$fit$runInfo, "subject 1: observation between two moving event times", all = FALSE)
  expect_match(close$fit$covMethod, "analytic")
  expect_equal(se(close$fit)[[3]] / se(fit(0.02, c(80, 20))$fit)[[3]], 1, tolerance = 0.05)
  # (the second keeps a few percent from the jumps)
  expect_equal(se(close$fit)[[2]] / se(fit(0.02, c(80, 20))$fit)[[2]], 1, tolerance = 0.1)
})

# every infusion stops 2 h after its start (eta = 0 kept); `near` is the observation next to the stop
movingStopCov <- function(near, ...) {
  data <- do.call(
    rbind,
    lapply(1:3, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, 1, if (i == 1) near else 1.7, 3, 6, 10),
        DV = c(NA, c(4.2, 8.9, 6.1, 4.1, 1.2) * c(1, 1.15, 0.9)[i]),
        AMT = c(100, rep(0, 5)),
        RATE = c(-2, rep(0, 5)),
        EVID = c(1L, rep(0L, 5))
      )
    })
  )
  .nlmixr(
    movingStopModel,
    data,
    "focei",
    control = foceiControl(
      print = 0,
      calcTables = FALSE,
      maxOuterIterations = 0L,
      maxInnerIterations = 0L,
      etaMat = matrix(0, 3, 2),
      etaPolish = "none",
      rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12),
      ...
    )
  )
}

test_that("the per-subject third-order differences use one side of a moving stop", {
  skip_on_cran()
  se <- function(near, batch) {
    withr::with_envvar(c(FOCEI_NO_FD3_BATCH = if (batch) "" else "1"), {
      f <- movingStopCov(near, fast = FALSE, covMethod = "analytic")
    })
    expect_match(f$covMethod, "analytic")
    sqrt(diag(as.matrix(f$cov)))[1:3]
  }
  for (near in c(1.99997, 2.00003)) {
    expect_equal(se(near, FALSE), se(near, TRUE), tolerance = 1e-4, info = paste("observation at", near))
  }
})

# one subject whose eta is exactly 0 at the estimates: the residuals are orthogonal to the derivatives
movingStopModeData <- function(near) {
  t <- c(0.7, 1.4, near, 2.6, 4, 7, 11)
  cc <- function(e) {
    cl <- 2 * exp(e[1])
    dur <- 2 * exp(e[2])
    k <- cl / 10
    100 / dur / cl * (1 - exp(-k * pmin(t, dur))) * exp(-k * pmax(t - dur, 0))
  }
  h <- 1e-6
  j1 <- (cc(c(h, 0)) - cc(c(-h, 0))) / (2 * h)
  # one-sided for eta.dur, on the observation's side of the stop
  s <- if (near > 2) -h / 10 else h / 10
  jac <- cbind(j1, (cc(c(0, s)) - cc(c(0, 0))) / s)
  res <- -c(0.3, -0.2, 1, 0.1, -0.3, 0.2, 0.1)
  res <- 0.6 * (res - jac %*% solve(crossprod(jac), crossprod(jac, res)))
  data.frame(
    ID = 1L,
    TIME = c(0, t),
    DV = c(NA, cc(c(0, 0)) + res),
    AMT = c(100, rep(0, 7)),
    RATE = c(-2, rep(0, 7)),
    EVID = c(1L, rep(0L, 7))
  )
}

test_that("the covariance by differences of the exact gradient uses one side of a moving stop", {
  skip_on_cran()
  fit <- function(near) {
    .nlmixr(
      movingStopModel,
      movingStopModeData(near),
      "focei",
      control = foceiControl(
        fast = TRUE,
        covMethod = "r",
        print = 0,
        calcTables = FALSE,
        maxOuterIterations = 0L,
        maxInnerIterations = 2000L,
        epsilon = 1e-11,
        sigdig = 8,
        etaPolish = "none",
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = 1e-12, rtolSens = 1e-12)
      )
    )
  }
  # the covariance's steps move the stop by about 1e-4 h; the standard errors are continuous on each side
  for (sgn in c(-1, 1)) {
    at <- fit(2 + sgn * 3e-5)
    by <- fit(2 + sgn * 5e-4)
    expect_true(isTRUE(at$env$covRGrad), info = paste("side", sgn))
    expect_equal(
      sqrt(diag(as.matrix(at$cov)))[1:3],
      sqrt(diag(as.matrix(by$cov)))[1:3],
      tolerance = 0.01,
      info = paste("side", sgn)
    )
  }
})

# rate() is linear in its eta, so a subject observed only before its stop (2 h) has second derivatives that are
# exactly 0 at the centre and jump just past it
movingStopLinearModel <- function() {
  ini({
    tr <- 50
    add.sd <- 0.5
    eta.r ~ 25
  })
  model({
    d/dt(central) <- -0.2 * central
    rate(central) <- tr + eta.r
    cp <- central / 10
    cp ~ add(add.sd)
  })
}

movingStopLinearFit <- function(near, est, ...) {
  data <- do.call(
    rbind,
    lapply(1:3, function(i) {
      t <- if (i == 1) c(0.5, 1, 1.5, near) else c(0.5, 1, 1.7, 3, 6, 10)
      cp <- 25 * (1 - exp(-0.2 * pmin(t, 2))) * exp(-0.2 * pmax(t - 2, 0))
      data.frame(
        ID = i,
        TIME = c(0, t),
        DV = c(NA, cp + 0.3 * rep_len(c(1, -1), length(t)) * c(1, 0.6, -0.8)[i]),
        AMT = c(100, 0 * t),
        RATE = c(-1, 0 * t),
        EVID = c(1L, rep(0L, length(t)))
      )
    })
  )
  .nlmixr(
    movingStopLinearModel,
    data,
    est,
    control = foceiControl(
      print = 0,
      calcTables = FALSE,
      maxInnerIterations = 0L,
      etaMat = matrix(0, 3, 1),
      etaPolish = "none",
      rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12),
      ...
    )
  )
}

test_that("second derivatives that are all 0 at the centre are judged: FOCE covariance", {
  skip_on_cran()
  for (type in c("nonmem", "foce+")) {
    se <- function(near) {
      f <- movingStopLinearFit(near, "foce", fast = FALSE, covMethod = "analytic", maxOuterIterations = 0L, foce = type)
      expect_match(f$covMethod, "analytic")
      sqrt(diag(as.matrix(f$cov)))
    }
    expect_equal(se(1.99999), se(1.9999), tolerance = 1e-3, info = type)
  }
})

test_that("second derivatives that are all 0 at the centre are judged: outer Hessian", {
  skip_on_cran()
  out <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    out <<- lapply(c(1e-3, 1e-5), function(h) control$hessian(par, relStep = h))
    list(x = par, convergence = 0L, message = "probe")
  }
  withr::with_options(
    list(nlmixr2est.outerHessianSweep = FALSE),
    movingStopLinearFit(1.99999, "focei", fast = TRUE, outerOpt = probe, covMethod = "")
  )
  expect_equal(out[[1]], out[[2]], tolerance = 1e-4)
})

test_that("stops that move in opposite directions: every entry of the block takes its own side", {
  skip_on_cran()
  m <- function() {
    ini({
      th <- 1e-7
      eta1 ~ 1
      eta2 ~ 1
    })
    model({
      rate(A) <- 50 * exp(th + eta1)
      dur(B) <- 2 * exp(th + eta2)
      d/dt(A) <- 0
      d/dt(B) <- 0
      cp <- A / 100 * (W == 1) + B / 100 * (W == 2)
      ll(cp) ~ -0.5 * (DV - cp)^2
    })
  }
  # eta = 0 is the inner optimum, and by symmetry the log-determinant's derivative in th is 0
  d <- data.frame(
    ID = 1,
    TIME = c(0, 0, 1.99995, 1.99995),
    AMT = c(100, 100, 0, 0),
    RATE = c(-1, -2, 0, 0),
    EVID = c(1, 1, 0, 0),
    CMT = c("A", "B", "A", "A"),
    DV = c(NA, NA, 0.999975, 0.999975),
    W = c(1, 2, 1, 2)
  )
  g <- movingStopGradient(m, data = d)
  expect_equal(g$analytic, g$difference, tolerance = 1e-3)
})

test_that("a smooth ll() block that curves fast in a parameter is not read as a moving event", {
  skip_on_cran()
  m <- function() {
    ini({
      th <- 1
      add.sd <- c(0, 0.001)
      ldur <- 0.69
      eta1 ~ 1
      eta2 ~ 0.1
    })
    model({
      d/dt(A) <- 0
      dur(A) <- exp(ldur + eta2)
      cp <- th + eta1 + A / 100
      ll(cp) ~ -log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, 5:7),
        AMT = c(100, 0, 0, 0),
        RATE = c(-2, 0, 0, 0),
        EVID = c(1, 0, 0, 0),
        CMT = "A",
        DV = c(NA, 2, 2, 2)
      )
    })
  )
  g <- movingStopGradient(m, data = d)
  expect_false(any(grepl("between two moving", g$warned)))
})

test_that("a probe outside a parameter's domain keeps the per-subject third-order differences", {
  skip_on_cran()
  # the modeled rate is 0.0005 + eta, so a wide step of its eta makes it negative
  m <- function() {
    ini({
      r0 <- fix(0.0005)
      tke <- log(0.2)
      add.sd <- 0.5
      eta.r ~ fix(1e-10)
      eta.ke ~ 0.05
    })
    model({
      d/dt(central) <- -exp(tke + eta.ke) * central
      rate(central) <- r0 + eta.r
      cp <- central * 1000
      cp ~ add(add.sd)
    })
  }
  t <- c(0.5, 1, 2, 4, 8, 12)
  d <- do.call(
    rbind,
    lapply(1:6, function(i) {
      k <- 0.2 * exp(0.2 * sin(5 * i))
      cp <- 0.5 / k * (1 - exp(-k * pmin(t, 2))) * exp(-k * pmax(t - 2, 0))
      data.frame(
        ID = i,
        TIME = c(0, t),
        AMT = c(0.001, 0 * t),
        RATE = c(-1, 0 * t),
        EVID = c(1, 0 * t),
        DV = c(NA, cp + 0.1 * cos(seq_along(t) + i))
      )
    })
  )
  f <- withr::with_envvar(
    c(FOCEI_NO_FD3_BATCH = "1"),
    suppressWarnings(suppressMessages(nlmixr2(
      m,
      d,
      "focei",
      foceiControl(print = 0, maxOuterIterations = 0L, covMethod = "analytic", calcTables = FALSE)
    )))
  )
  expect_match(f$covMethod, "analytic")
})

test_that("the per-subject differences find a stop that moves with an eta on a small scale", {
  skip_on_cran()
  # the wide probe of 1e-3 makes the smaller rate negative, and is coarse for the larger
  real <- .foceiAnalyticSolveSubjectFD3
  seen <- list()
  local_mocked_bindings(.foceiAnalyticSolveSubjectFD3 = function(...) {
    r <- real(...)
    seen[[length(seen) + 1L]] <<- r$Ath
    r
  })
  for (r0 in c(0.0005, 0.002)) {
    seen <- list()
    m <- function() {
      ini({
        tke <- log(0.2)
        add.sd <- 0.5
        eta.r ~ fix(1e-10)
        eta.ke ~ 0.05
      })
      model({
        d/dt(central) <- -exp(tke + eta.ke) * central
        rate(central) <- RBASE + eta.r
        cp <- central * 1000
        cp ~ add(add.sd)
      })
    }
    t <- c(0.5, 1, 1.99999, 4, 8)
    d <- do.call(
      rbind,
      lapply(1:3, function(i) {
        data.frame(
          ID = i,
          TIME = c(0, t),
          AMT = c(2 * r0, 0 * t),
          RATE = c(-1, 0 * t),
          EVID = c(1, 0 * t),
          RBASE = r0,
          DV = c(NA, 1 + 0.1 * cos(seq_along(t) + i))
        )
      })
    )
    withr::with_envvar(
      c(FOCEI_NO_FD3_BATCH = "1"),
      .nlmixr(
        m,
        d,
        "focei",
        control = foceiControl(
          print = 0,
          maxOuterIterations = 0L,
          maxInnerIterations = 0L,
          etaMat = matrix(0, 3, 2),
          etaPolish = "none",
          covMethod = "analytic",
          calcTables = FALSE
        )
      )
    )
    expect_length(seen, 3L)
    # before the stop the prediction is linear in the rate: no second derivative in eta.r to change
    # (4e9 with the jump in the difference)
    for (ath in seen) {
      expect_lt(max(abs(ath[1:3, 1, 1, 1])), 1)
    }
  }
})

test_that("an odd smooth effect at a mode of 0 is not read as a moving event", {
  skip_on_cran()
  m <- function() {
    ini({
      tv <- 1
      add.sd <- 0.3
      eta.r ~ 0.04
    })
    model({
      d/dt(central) <- -0.2 * central
      cp <- central / 10 * (tv + tanh(3 * eta.r) / 3)
      cp ~ add(add.sd)
    })
  }
  t <- c(0.5, 1, 2, 4, 8)
  cp <- 10 * exp(-0.2 * t)
  # orthogonal to the eta's derivative: the modes of subjects 1 and 2 are 0
  r <- c(0.2, -0.1, -0.2, 0.1, 0.15)
  r <- r - sum(r * cp) / sum(cp^2) * cp
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, t),
        AMT = c(100, 0 * t),
        EVID = c(1, 0 * t),
        DV = c(NA, cp * c(1, 1, 1.1, 0.9)[i] + r)
      )
    })
  )
  # the batched route goes on subject by subject without a word when it is refused
  real <- .foceiAnalyticSolveSubjectFD3
  single <- 0L
  local_mocked_bindings(.foceiAnalyticSolveSubjectFD3 = function(...) {
    single <<- single + 1L
    real(...)
  })
  for (batch in c("", "1")) {
    single <- 0L
    f <- withr::with_envvar(
      c(FOCEI_NO_FD3_BATCH = batch),
      .nlmixr(
        m,
        d,
        "focei",
        control = foceiControl(
          print = 0,
          fast = FALSE,
          maxOuterIterations = 0L,
          covMethod = "analytic",
          calcTables = FALSE
        )
      )
    )
    expect_match(f$covMethod, "analytic")
    expect_equal(single, if (batch == "") 0L else 4L)
    expect_false(any(grepl("between two moving", f$runInfo)))
  }
})

test_that("second derivatives that cancel are not read as moving events", {
  skip_on_cran()
  # the log of a bolus is linear in its etas: only the solves' error is left of the second derivatives
  m <- function() {
    ini({
      tke <- 0.2
      tv <- log(10)
      lnorm.sd <- 0.2
      eta.ke ~ 0.001
      eta.v ~ 0.05
    })
    model({
      ke <- tke + eta.ke
      v <- exp(tv + eta.v)
      d/dt(central) <- -ke * central
      cp <- central / v
      cp ~ lnorm(lnorm.sd)
    })
  }
  t <- c(0.5, 1, 2, 4, 8)
  d <- do.call(
    rbind,
    lapply(1:6, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, t),
        AMT = c(100, 0 * t),
        EVID = c(1, 0 * t),
        DV = c(NA, 10 * exp(-(0.2 + 0.01 * sin(i)) * t) * exp(0.2 * cos(3 * i + seq_along(t))))
      )
    })
  )
  hessian <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    gr(par)
    hessian <<- tryCatch(control$hessian(par), error = conditionMessage)
    list(x = par, convergence = 0L, message = "probe")
  }
  fit <- function(...) {
    .nlmixr(m, d, "focei", control = foceiControl(print = 0, calcTables = FALSE, covMethod = "", ...))
  }
  withr::with_options(list(nlmixr2est.outerHessianSweep = FALSE), fit(fast = TRUE, outerOpt = probe))
  expect_true(is.numeric(hessian), info = hessian)
  f <- fit(fast = TRUE, outerOpt = probe, detHessian = "conditional")
  expect_gt(f$env$nAnalyticGradDirect, 0)
  expect_false(any(grepl("declined|between two moving", f$runInfo)))
  f <- .nlmixr(
    m,
    d,
    "focei",
    control = foceiControl(print = 0, calcTables = FALSE, covMethod = "analytic", maxOuterIterations = 0L)
  )
  expect_match(f$covMethod, "analytic")
  expect_false(any(grepl("between two moving", f$runInfo)))
})
