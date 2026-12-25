nmTest({
  # A second steady-state dose with a modeled rate() or dur() took the second derivatives of its infusion from an
  # earlier dose's covariates, so the Laplace Hessian was wrong (#2590; fixed in rxode2)
  .rc <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-12, maxSS = 5000L)
  .omega <- c(0.09, 0.06)
  .obs <- c(0.7, 1.6, 3.1, 5.2, 6.3, 7.7, 10.3, 12.9, 15.1, 19.3, 23.6)
  .dv <- c(1.8, 2.7, 2.9, 2.4, 2.2, 1.9, 1.4, 2.1, 3.3, 2.0, 1.3)

  .data <- function(rate) {
    do.call(
      rbind,
      lapply(1:2, function(i) {
        .x <- rbind(
          data.frame(TIME = c(0, 12), AMT = 100, RATE = rate, II = c(12, 24), SS = c(1, 2), EVID = 1, CMT = 1, DV = 0),
          data.frame(TIME = .obs, AMT = 0, RATE = 0, II = 0, SS = 0, EVID = 0, CMT = 2, DV = .dv * c(0.9, 1.15)[i])
        )
        .x <- .x[order(.x$TIME, .x$EVID == 0), ]
        cbind(ID = i, .x, WT = 60 + 4 * i + ifelse(.x$TIME > 6, 7, 0) + ifelse(.x$TIME > 14, -5, 0))
      })
    )
  }

  # the Laplace objective from rxSolve() predictions: the mode by optim(), the Hessian by differences
  .reference <- function(mod, d, start) {
    .one <- function(i) {
      .s <- d[d$ID == i, ]
      .y <- .s$DV[.s$EVID == 0]
      .j <- function(e) {
        .f <- rxode2::rxSolve(
          mod,
          c(ecl = e[[1]], ex = e[[2]]),
          .s[, setdiff(names(.s), c("ID", "DV"))],
          returnType = "data.frame",
          addDosing = FALSE,
          atol = 1e-12,
          rtol = 1e-12,
          ssAtol = 1e-12,
          ssRtol = 1e-12,
          maxSS = 5000L,
          cores = 1L
        )$cp
        .v <- 0.35^2 + 0.12^2 * .f^2
        sum((.y - .f)^2 / .v + log(.v)) + sum(e^2 / .omega)
      }
      .e <- optim(start[i, ], .j, method = "BFGS", control = list(reltol = 1e-14, ndeps = c(1e-4, 1e-4)))$par
      .h <- optimHess(.e, .j, control = list(ndeps = c(1e-3, 1e-3))) / 2
      .j(.e) + sum(log(.omega)) + log(det(.h))
    }
    .one(1) + .one(2)
  }

  .check <- function(model, ref, rate) {
    .d <- .data(rate)
    .fit <- .nlmixr(
      model,
      .d,
      "laplace",
      laplaceControl(
        sigdig = 7,
        print = 0L,
        covMethod = "",
        maxOuterIterations = 0L,
        etaPolish = "none",
        rxControl = .rc
      )
    )
    # the Hessian of the second-order model, not its finite-difference stand-in
    expect_equal(.fit$env$nInnerSolves[["hessFd"]], 0L)
    .eta <- as.matrix(.fit$eta[, c("eta.cl", "eta.x")])
    expect_equal(.fit$objective, .reference(rxode2::rxode2(ref), .d, .eta), tolerance = 1e-5)
  }

  test_that("laplace: a second steady-state dose with a modeled rate() reads its own covariate (#2590)", {
    skip_on_cran()
    skip_if_not(utils::packageVersion("rxode2") > "5.1.8")
    .check(
      function() {
        ini({
          tcl <- 1.1
          tv <- 3.1
          tx <- 0.1
          eta.cl ~ 0.09
          eta.x ~ 0.06
          add.sd <- 0.35
          prop.sd <- 0.12
        })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          rate(depot) <- 33 * exp(tx + eta.x) * WT / 70
          d/dt(depot) <- -0.9 * depot
          d/dt(center) <- 0.9 * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd) + prop(prop.sd)
        })
      },
      "cl = exp(1.1 + ecl); v = exp(3.1); rate(depot) = 33 * exp(0.1 + ex) * WT / 70
       d/dt(depot) = -0.9 * depot; d/dt(center) = 0.9 * depot - cl / v * center; cp = center / v",
      -1
    )
  })

  test_that("laplace: a second steady-state dose with a modeled dur() reads its own covariate (#2590)", {
    skip_on_cran()
    skip_if_not(utils::packageVersion("rxode2") > "5.1.8")
    .check(
      function() {
        ini({
          tcl <- 1.1
          tv <- 3.1
          tx <- 0.1
          eta.cl ~ 0.09
          eta.x ~ 0.06
          add.sd <- 0.35
          prop.sd <- 0.12
        })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          dur(depot) <- 2.5 * exp(tx + eta.x) * 70 / WT
          d/dt(depot) <- -0.9 * depot
          d/dt(center) <- 0.9 * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd) + prop(prop.sd)
        })
      },
      "cl = exp(1.1 + ecl); v = exp(3.1); dur(depot) = 2.5 * exp(0.1 + ex) * 70 / WT
       d/dt(depot) = -0.9 * depot; d/dt(center) = 0.9 * depot - cl / v * center; cp = center / v",
      -2
    )
  })
})
