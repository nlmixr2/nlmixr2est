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
      laplace.adj = list(.m, "laplace", .ctl(laplaceControl, maxOuterIterations = 0L, fast = TRUE, adjointGrad = TRUE))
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

  test_that("the exact outer Hessian with held etas is the derivative of the gradient (#2510)", {
    skip_on_cran()
    .cases <- list(
      focei = list(.m, "focei", foceiControl),
      foce = list(.m, "foce", foceControl),
      agq = list(.m, "agq", agqControl, nAGQ = 3)
    )
    .sweeps <- FALSE
    if (withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep())) {
      .sweeps <- c(FALSE, TRUE)
    }
    for (.sweep in .sweeps) {
      withr::local_options(list(nlmixr2est.outerHessianSweep = .sweep))
      for (.n in names(.cases)) {
        .st <- new.env()
        .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
          fn(par)
          gr(par)
          .st$H <- control$hessian(par)
          .fd <- vapply(
            seq_along(par),
            function(i) {
              .e <- replace(numeric(length(par)), i, 1e-4)
              (gr(par + .e) - gr(par - .e)) / 2e-4
            },
            par
          )
          .st$fd <- (.fd + t(.fd)) / 2
          list(x = par, convergence = 0L, message = "probe")
        }
        .c <- .cases[[.n]]
        .args <- c(list(fast = TRUE, outerOpt = .probe, maxOuterIterations = 5L), .c[-(1:3)])
        .fit(.c[[1]], .c[[2]], do.call(.ctl, c(list(.c[[3]]), .args)))
        expect_equal(unname(.st$H), unname(.st$fd), tolerance = 1e-6, info = paste(.n, "sweep", .sweep))
      }
    }
  })

  test_that("the mu families with held etas have an exact outer Hessian (#2510)", {
    skip_on_cran()
    .mu <- function() {
      ini({
        level <- 0.1
        add.sd <- fix(0.5)
        eta.l ~ 0.3
      })
      model({
        pred <- exp(level + eta.l)
        pred ~ add(add.sd)
      })
    }
    .d <- data.frame(ID = rep(1:4, each = 2), TIME = 1:2, DV = c(1.2, 1.4) + rep(c(0, 0.3, -0.2, 0.1), each = 2))
    for (.est in c("mfocei", "ifocei", "mfoce")) {
      .st <- new.env()
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        .st$H <- control$hessian(par)
        .fd <- vapply(
          seq_along(par),
          function(i) {
            .e <- replace(numeric(length(par)), i, 1e-4)
            (gr(par + .e) - gr(par - .e)) / 2e-4
          },
          par
        )
        .st$fd <- matrix((.fd + t(.fd)) / 2, length(par))
        list(x = par, convergence = 0L, message = "probe")
      }
      .ctl <- if (.est == "mfoce") foceControl else foceiControl
      suppressMessages(suppressWarnings(nlmixr2(
        .mu,
        .d,
        .est,
        .ctl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          outerOpt = .probe,
          maxOuterIterations = 5L,
          maxInnerIterations = 0L,
          etaMat = matrix(0.2, 4, 1)
        )
      )))
      expect_equal(matrix(.st$H, nrow(.st$fd)), .st$fd, tolerance = 1e-6, info = .est)
    }
  })

  test_that("the mu families report the covariance at held etas, as focei does (#2510)", {
    skip_on_cran()
    .lin <- function() {
      ini({
        level <- 3
        add.sd <- fix(0.5)
        eta.l ~ fix(0.5)
      })
      model({
        pred <- level + eta.l
        pred ~ add(add.sd)
      })
    }
    .eta <- sqrt(0.4) * c(1, -1, 1, -1)
    .d <- data.frame(ID = rep(1:4, each = 2), TIME = rep(1:2, 4))
    .d$DV <- 3 + 1.25 * rep(.eta, each = 2) + rep(c(1, -1), 4) * 0.5 / sqrt(2)
    for (.est in c("mfocei", "ifocei", "mfoce")) {
      .ctl <- if (.est == "mfoce") foceControl else foceiControl
      for (.cov in c("analytic", "r")) {
        .f <- suppressMessages(suppressWarnings(nlmixr2(
          .lin,
          .d,
          .est,
          .ctl(
            print = 0L,
            calcTables = FALSE,
            covMethod = .cov,
            maxInnerIterations = 0L,
            maxOuterIterations = 0L,
            etaMat = matrix(.eta, 4, 1)
          )
        )))
        # eight observations of sd 0.5 around level + eta with the etas held: se = 0.5 / sqrt(8)
        expect_equal(unname(sqrt(diag(.f$cov))[1]), 0.5 / sqrt(8), tolerance = 1e-4, info = paste(.est, .cov))
        expect_true(any(grepl("conditional on the ETAs", .f$runInfo)), info = paste(.est, .cov))
      }
      # setCov() gives the marginal one, as the warning says: the balanced linear model's (omega + sd^2 / 2) / 4
      .an <- suppressMessages(suppressWarnings(nlmixr2(
        .lin,
        .d,
        .est,
        .ctl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "analytic",
          maxInnerIterations = 0L,
          maxOuterIterations = 0L,
          etaMat = matrix(.eta, 4, 1)
        )
      )))
      suppressMessages(suppressWarnings(setCov(.an, "r")))
      expect_identical(.an$covMethod, "r", info = .est)
      expect_equal(unname(sqrt(diag(.an$cov))[1]), sqrt((0.5 + 0.5^2 / 2) / 4), tolerance = 1e-3, info = .est)
    }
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

  test_that("a fit that reports its modes re-optimizes them at another point", {
    .m0 <- .fit(.m, "focei", foceiControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L))
    .f <- .fit(
      .m,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        maxInnerIterations = 0L,
        covMaxInnerIterations = 1000L,
        etaMat = as.matrix(.m0$eta[, -1])
      )
    )
    expect_false(.foceiEtasHeld(.f$foceiControl))
    .th <- c(tk = .f$theta[["tk"]] + 0.1)
    .g <- nlmixr2ObjGrad(.f, theta = .th)
    .g0 <- nlmixr2ObjGrad(.m0, theta = .th)
    expect_equal(.g$objective, .g0$objective, tolerance = 1e-6)
    expect_equal(.g$gradient, .g0$gradient, tolerance = 1e-3)
  })

  test_that("an inner problem set up outside a fit does not leave ETAs held", {
    .f <- .fit(.m, "focei", foceiControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L))
    .r <- function() {
      suppressMessages(suppressWarnings(foceiCovAnalytic(.f)))$R
    }
    .before <- .r()
    expect_true(is.matrix(.before))
    # sets up an inner problem at supplied ETAs (maxInnerIterations = 0) with no fit around it
    suppressMessages(suppressWarnings(foceiLikLoad(.m, .d)))
    foceiLikUnload()
    # .r() sets the rule of .f itself, so read the flag before it
    expect_false(foceiSetEtasHeld_(FALSE))
    rm(".covAnalytic", envir = .f$env)
    expect_equal(.r(), .before)
  })

  test_that("covMethod = 'analytic' with held etas is the covariance at those etas (#2510)", {
    .one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .iov <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        iov.cl ~ 0.1 | occ
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + iov.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$occ <- ifelse(.d$TIME > 3, 2, 1)
    .cov <- function(model, est, ctl, neta, covMethod, ...) {
      suppressMessages(suppressWarnings(nlmixr2(
        model,
        .d,
        est,
        ctl(
          print = 0L,
          calcTables = FALSE,
          covMethod = covMethod,
          covFull = FALSE,
          fast = FALSE,
          maxInnerIterations = 0L,
          maxOuterIterations = 0L,
          etaMat = matrix(rep(c(0.2, -0.15, 0.1, -0.1, 0.12), length.out = 12L * neta), 12L, neta),
          ...
        )
      )))
    }
    .cases <- list(
      focei = list(.one, "focei", foceiControl, 2L),
      agq = list(.one, "agq", agqControl, 2L, nAGQ = 3L),
      iov = list(.iov, "focei", foceiControl, 4L)
    )
    for (.n in names(.cases)) {
      .c <- .cases[[.n]]
      .args <- list(.c[[1]], .c[[2]], .c[[3]], .c[[4]])
      .a <- do.call(.cov, c(.args, list("analytic"), .c[-(1:4)]))
      .r <- do.call(.cov, c(.args, list("r"), .c[-(1:4)]))
      expect_match(.a$covMethod, "analytic", info = .n)
      expect_equal(sqrt(diag(.a$cov)), sqrt(diag(.r$cov)), tolerance = 0.01, info = .n)
      expect_true(any(grepl("conditional on the ETAs", .a$runInfo)), info = .n)
    }
    # setCov() after the fit, at a point whose information is positive definite
    .quiet <- function(x) suppressMessages(suppressWarnings(x))
    # sigdig = 5: with looser solves the steps of "r" alone move its standard errors by up to 0.4%
    .m <- .quiet(nlmixr2(.one, .d, "focei", foceiControl(print = 0L, covMethod = "", calcTables = FALSE, sigdig = 5)))
    .held <- function(covMethod) {
      .quiet(nlmixr2(
        .m$finalUi,
        .d,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          sigdig = 5,
          covMethod = covMethod,
          maxInnerIterations = 0L,
          maxOuterIterations = 0L,
          etaMat = as.matrix(.m$eta[, -1])
        )
      ))
    }
    .a <- .held("analytic")
    .r <- .held("r")
    .w <- testthat::capture_warnings(suppressMessages(setCov(.r, "analytic")))
    expect_true(any(grepl("\"analytic\" is conditional on the ETAs", .w, fixed = TRUE)))
    expect_equal(.r$cov, .a$cov[rownames(.r$cov), rownames(.r$cov)], tolerance = 1e-6)
    # the method the warning names re-optimizes the ETAs
    .quiet(setCov(.a, "r"))
    .quiet(setCov(.m, "r"))
    expect_equal(sqrt(diag(.a$cov)), sqrt(diag(.m$cov)), tolerance = 1e-3)
    # also after the fit's own conditional "r", which is in the cache
    .quiet(setCov(.r, "r (full)"))
    .quiet(setCov(.m, "r (full)"))
    expect_equal(sqrt(diag(.r$cov)), sqrt(diag(.m$cov)), tolerance = 1e-3)
    # fo with posthoc = FALSE holds the ETAs in its covariance pass
    .fo <- .quiet(nlmixr2(
      .one,
      .d,
      "fo",
      foControl(print = 0L, calcTables = FALSE, covMethod = "r", covFull = FALSE, posthoc = FALSE)
    ))
    expect_true(any(grepl("conditional on the ETAs", .fo$runInfo)))
    .se <- sqrt(diag(.fo$cov))
    .quiet(setCov(.fo, "r"))
    expect_gt(.fo$cov["tcl", "tcl"], 2 * .se[["tcl"]]^2)
  })
})
