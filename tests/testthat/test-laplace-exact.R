nmTest({
  test_that("est='laplace' is NONMEM's LAPLACE INTERACTION objective (Wang 2007 Eq. 15)", {
    skip_on_cran()
    set.seed(42)
    tt <- c(0.5, 1, 2, 4, 8)
    d <- do.call(
      rbind,
      lapply(1:12, function(i) {
        a <- 10 * exp(rnorm(1, 0, sqrt(0.1)))
        k <- 0.3 * exp(rnorm(1, 0, sqrt(0.1)))
        f <- a * exp(-k * tt)
        data.frame(ID = i, TIME = tt, DV = f * (1 + 0.15 * rnorm(5)))
      })
    )
    th <- c(9, 0.25)
    om <- c(0.15, 0.2)
    pb <- 0.2
    # Wang (2007) Eq. 15, without the n*log(2*pi) constant: exact mode, exact
    # (numerical) second derivative of the full conditional -2LL in eta,
    # residual-variance terms included
    wang15 <- 0
    for (i in unique(d$ID)) {
      di <- d[d$ID == i, ]
      l <- function(eta) {
        f <- th[1] * exp(eta[1]) * exp(-th[2] * exp(eta[2]) * di$TIME)
        v <- (f * pb)^2
        sum(log(v) + (di$DV - f)^2 / v)
      }
      oi <- diag(1 / om)
      o <- optim(
        c(0, 0),
        function(e) l(e) + sum(e * (oi %*% e)),
        method = "BFGS",
        control = list(reltol = 1e-14, maxit = 1000)
      )
      e <- o$par
      h <- numDeriv::hessian(l, e)
      wang15 <- wang15 + l(e) + sum(log(om)) + sum(e * (oi %*% e)) + as.numeric(determinant(h / 2 + oi)$modulus)
    }

    model <- function() {
      ini({
        ta <- log(9)
        tk <- log(0.25)
        pb <- 0.2
        eta.a ~ 0.15
        eta.k ~ 0.2
      })
      model({
        a <- exp(ta + eta.a)
        k <- exp(tk + eta.k)
        f <- a * exp(-k * time)
        f ~ prop(pb)
      })
    }
    .ctl <- list(print = 0L, calcTables = FALSE, covMethod = "", maxOuterIterations = 0L)
    fitL <- .nlmixr(model, d, "laplace", do.call(laplaceControl, .ctl))
    fitF <- .nlmixr(model, d, "focei", do.call(foceiControl, .ctl))
    # prop() with no zero prediction: the second-order route (no finite-difference Hessian), the same objective
    expect_equal(fitL$env$nInnerSolves[["hessFd"]], 0L)
    expect_equal(fitL$objf, wang15, tolerance = 1e-4)
    # FOCEi (Wang Eq. 16) is a different objective under proportional error
    expect_gt(abs(fitF$objf - wang15), 0.01)
  })

  test_that("est='laplace' ll() analytic gradient matches central differences per column", {
    skip_on_cran()
    # add + prop ll(): the residual thetas' third derivatives of the inner Hessian are
    # large, which a 2-point difference of dH/dtheta turns into a gradient bias
    set.seed(42)
    tt <- c(0.5, 1, 2, 4, 8, 12)
    d <- do.call(
      rbind,
      lapply(1:12, function(i) {
        a <- 10 * exp(rnorm(1, 0, sqrt(0.1)))
        k <- 0.3 * exp(rnorm(1, 0, sqrt(0.1)))
        f <- a * exp(-k * tt)
        data.frame(ID = i, TIME = tt, DV = f + sqrt(0.05^2 + (0.05 * f)^2) * rnorm(length(tt)))
      })
    )
    model <- function() {
      ini({
        ta <- log(9)
        tk <- log(0.25)
        add.sd <- 0.05
        prop.sd <- 0.05
        eta.a ~ 0.1
        eta.k ~ 0.1
      })
      model({
        a <- exp(ta + eta.a)
        k <- exp(tk + eta.k)
        f <- a * exp(-k * time)
        llsd <- sqrt(add.sd^2 + (prop.sd * f)^2)
        ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - f) / llsd)^2
      })
    }
    .th <- rxode2::rxCores()
    on.exit(rxode2::setRxThreads(.th), add = TRUE)
    rxode2::setRxThreads(1L)
    ctl <- laplaceControl(
      print = 0L,
      calcTables = FALSE,
      covMethod = "",
      fast = TRUE,
      sigdig = 10L,
      maxOuterIterations = 0L
    )
    fit <- suppressMessages(.nlmixr(model, d, "laplace", ctl))
    og <- nlmixr2ObjGrad(fit)
    expect_gt(attr(og, "nAnalyticGradDirect"), 0L)
    th <- fit$theta
    .obj <- function(t) nlmixr2ObjGrad(fit, theta = t)$objective
    # Richardson-extrapolated central difference of the objective
    fd <- vapply(
      names(th),
      function(n) {
        .d <- function(h) {
          tp <- th
          tm <- th
          tp[n] <- th[[n]] + h
          tm[n] <- th[[n]] - h
          (.obj(tp) - .obj(tm)) / (2 * h)
        }
        h <- 1e-3 * max(abs(th[[n]]), 0.1)
        (4 * .d(h / 2) - .d(h)) / 3
      },
      numeric(1)
    )
    for (n in names(th)) {
      expect_equal(og$gradient[[n]], fd[[n]], tolerance = 2e-6, label = n)
    }
  })
})
