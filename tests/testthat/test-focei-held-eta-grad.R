# With maxInnerIterations = 0 the objective is evaluated at the etas given, not at their modes, so its gradient is the
# derivative with those etas held: no d eta-hat / d theta term.
nmTest({
  .m <- function() {
    ini({
      tk <- -0.3
      tv <- 1.1
      add.sd <- 0.5
      prop.sd <- 0.15
      eta.k + eta.v ~ c(0.2, 0.05, 0.1)
    })
    model({
      k <- exp(tk + eta.k)
      v <- exp(tv + eta.v)
      d / dt(central) <- -k * central
      cp <- central / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .mll <- function() {
    ini({
      tk <- -0.3
      tv <- 1.1
      sd <- 1
      eta.k + eta.v ~ c(0.2, 0.05, 0.1)
    })
    model({
      k <- exp(tk + eta.k)
      v <- exp(tv + eta.v)
      d / dt(central) <- -k * central
      cp <- central / v
      ll(err) ~ -log(sd) - 0.5 * ((DV - cp) / sd)^2 - 0.9189385332
    })
  }
  .time <- c(0.5, 1, 2, 4)
  .d <- do.call(
    rbind,
    lapply(1:3, function(i) {
      rbind(
        data.frame(ID = i, TIME = 0, DV = NA, AMT = 100, EVID = 1),
        data.frame(ID = i, TIME = .time, DV = c(25, 19, 12, 5) * (1 + i / 10), AMT = 0, EVID = 0)
      )
    })
  )
  .etas <- matrix(c(0.2, -0.15, 0.1, -0.1, 0.12, -0.08), 3, 2)
  .ctl <- function(fun, ...) {
    fun(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 10,
      maxInnerIterations = 0L,
      etaMat = .etas,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = 1L),
      ...
    )
  }
  .fit <- function(model, est, control) {
    suppressMessages(suppressWarnings(nlmixr2(model, .d, est, control)))
  }
  # central differences of the objective, the omega entries separately
  .fd <- function(fit, h = 1e-4) {
    .th <- fit$theta
    .om <- fit$omega
    .obj <- function(theta = .th, omega = .om) {
      suppressWarnings(nlmixr2ObjGrad(fit, theta = theta, omega = omega)$objective)
    }
    .t <- vapply(
      names(.th),
      function(p) {
        .e <- replace(.th * 0, p, h)
        (.obj(.th + .e) - .obj(.th - .e)) / (2 * h)
      },
      1
    )
    .o <- vapply(
      list(c(1, 1), c(2, 1), c(2, 2)),
      function(w) {
        .e <- .om * 0
        .e[w[1], w[2]] <- .e[w[2], w[1]] <- h
        (.obj(omega = .om + .e) - .obj(omega = .om - .e)) / (2 * h)
      },
      1
    )
    c(.t, stats::setNames(.o, c("eta.k", "(eta.k,eta.v)", "eta.v")))
  }

  test_that("nlmixr2ObjGrad() of a fit with held etas is the derivative of its objective", {
    .cases <- list(
      focei = list(.m, "focei", .ctl(foceiControl, maxOuterIterations = 0L)),
      foce = list(.m, "foce", .ctl(foceControl, maxOuterIterations = 0L)),
      focep = list(.m, "foce", .ctl(foceControl, maxOuterIterations = 0L, foce = "foce+")),
      laplace = list(.m, "laplace", .ctl(laplaceControl, maxOuterIterations = 0L)),
      agq = list(.m, "agq", .ctl(agqControl, maxOuterIterations = 0L, nAGQ = 3)),
      ll = list(.mll, "laplace", .ctl(laplaceControl, maxOuterIterations = 0L)),
      focei.adj = list(.m, "focei", .ctl(foceiControl, maxOuterIterations = 0L, fast = TRUE, adjointGrad = TRUE)),
      foce.adj = list(.m, "foce", .ctl(foceControl, maxOuterIterations = 0L, fast = TRUE, adjointGrad = TRUE)),
      laplace.adj = list(.m, "laplace", .ctl(laplaceControl, maxOuterIterations = 0L, fast = TRUE, adjointGrad = TRUE)),
      agq.adj = list(.m, "agq", .ctl(agqControl, maxOuterIterations = 0L, nAGQ = 3, fast = TRUE, adjointGrad = TRUE)),
      agq.ll.adj = list(
        .mll,
        "agq",
        .ctl(agqControl, maxOuterIterations = 0L, nAGQ = 3, fast = TRUE, adjointGrad = TRUE)
      )
    )
    if (!.foceiAdjointRxOk()) {
      .cases <- .cases[!grepl("adj", names(.cases))]
    }
    for (.n in names(.cases)) {
      .f <- do.call(.fit, .cases[[.n]])
      .g <- nlmixr2ObjGrad(.f)
      expect_equal(attr(.g, "nAnalyticGradDirect"), 1L, info = .n)
      if (grepl("adj", .n)) {
        expect_equal(attr(.g, "nAdjSeeded"), 1L, info = .n)
      }
      .ref <- .fd(.f)
      expect_equal(unname(.g$gradient[names(.ref)]), unname(.ref), tolerance = 1e-5, info = .n)
    }
  })

  test_that("an outer search with held etas gets the gradient of the objective (fast = TRUE)", {
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$g <- gr(par)
      .st$fd <- vapply(
        seq_along(par),
        function(i) {
          .e <- replace(numeric(length(par)), i, 1e-4)
          (fn(par + .e) - fn(par - .e)) / 2e-4
        },
        1
      )
      list(x = par, convergence = 0L, message = "hook")
    }
    .fit(.m, "focei", .ctl(foceiControl, fast = TRUE, outerOpt = .hook))
    expect_length(.st$g, 7L) # the hook ran
    expect_equal(.st$g, .st$fd, tolerance = 1e-4)
  })

  test_that("the default outer optimizer keeps its analytic gradient with held etas", {
    for (.adj in c(FALSE, TRUE)) {
      .f <- .fit(.m, "focei", .ctl(foceiControl, fast = TRUE, adjointGrad = .adj, maxOuterIterations = 3L))
      expect_null(.f$env$outerOptFallbackUsed)
      expect_true(.f$env$nAnalyticGrad > 0)
      expect_equal(.f$env$nFDGradFast, 0L)
    }
  })

  test_that("a finite-differenced subject keeps its held etas", {
    # mceta = 0 starts every inner search at eta = 0, which held etas must not see
    .f <- .fit(.m, "focei", .ctl(foceiControl, maxOuterIterations = 0L, mceta = 0L))
    .g <- nlmixr2ObjGrad(.f)
    withr::local_envvar(NLMIXR2EST_OUTER_FAIL_ID = "2")
    expect_equal(nlmixr2ObjGrad(.f)$gradient, .g$gradient, tolerance = 2e-3)
    # the subject is finite-differenced under this hook
    .f2 <- .fit(.m, "focei", .ctl(foceiControl, maxOuterIterations = 0L, mceta = 0L, fast = TRUE))
    expect_gt(.f2$env$nOuterFdInd, 0L)
  })

  test_that("a vae fit started inside a fit that holds its etas is unchanged", {
    .mvae <- function() {
      ini({
        tk <- -0.3
        tv <- 1.1
        add.sd <- 0.5
        eta.k ~ 0.2
      })
      model({
        k <- exp(tk + eta.k)
        v <- exp(tv)
        d / dt(central) <- -k * central
        cp <- central / v
        cp ~ add(add.sd)
      })
    }
    # the regressed thetas of a vae fit run by the outer optimizer
    .vaeIn <- function(inner) {
      .st <- new.env()
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .st$vae <- rxode2::rxWithSeed(
          42,
          .fit(
            .mvae,
            "vae",
            vaeControl(
              nonMuTheta = "grad",
              itersBurnIn = 10L,
              iters = 30L,
              klWarmup = 5L,
              gammaIter = 5L,
              print = 0L,
              calcTables = FALSE,
              returnVae = TRUE
            )
          )
        )
        stop("only the vae fit is looked at") # the outer fit cannot go on: its inner problem is gone
      }
      try(.fit(.m, "focei", .ctl2(inner, .hook)), silent = TRUE)
      .st$vae
    }
    .ctl2 <- function(inner, hook) {
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        maxInnerIterations = inner,
        etaMat = .etas,
        outerOpt = hook
      )
    }
    .held <- .vaeIn(0L)
    .free <- .vaeIn(100L)
    expect_gt(.held$nRegGrad, 0L)
    expect_equal(.held$nRegFallback, 0L)
    expect_equal(.held$regressTheta, .free$regressTheta, tolerance = 1e-10)
  })

  test_that("FO does not hold etas", {
    expect_false(.foceiEtasHeld(foceiControl(fo = TRUE, maxInnerIterations = 0L)))
    expect_true(.foceiEtasHeld(foceiControl(maxInnerIterations = 0L)))
  })

  test_that("a refit that holds a fit's modes keeps d eta-hat / d theta", {
    .f <- .fit(.m, "focei", foceiControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L))
    expect_false(.foceiEtasHeld(.f$foceiControl))
    .g <- nlmixr2ObjGrad(.f)
    .h <- 1e-4
    .obj <- function(tk) suppressWarnings(nlmixr2ObjGrad(.f, theta = c(tk = tk))$objective)
    .tk <- .f$theta[["tk"]]
    expect_equal(.g$gradient[["tk"]], (.obj(.tk + .h) - .obj(.tk - .h)) / (2 * .h), tolerance = 1e-3)
  })
})
