nmTest({
  # agqControl(adjointGrad = TRUE): the adaptive-quadrature (nAGQ > 1) gradient from rxode2's discrete adjoint.  Every node
  # trajectory gets one backward sweep (seeds on f and R), the dependence of the node placement on the inner Hessian is one
  # more seed set at the mode (a fixed matrix A: -1/2 Ht^-1 and the Cholesky factor's derivative), and the mode enters
  # through lambda = H^-1 (b + d(A : Ht)/d eta) like the Laplace term of FOCEI.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .agqMod <- function() {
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
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .d <- nlmixr2data::theo_sd
  .ctl <- function(adj, iter = 0L, k = 3L, cores = 1L, method = "liblsoda", ...) {
    agqControl(
      nAGQ = k,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = method, atol = 1e-10, rtol = 1e-10, cores = cores),
      ...
    )
  }
  .fit <- function(...) suppressMessages(suppressWarnings(nlmixr2(.agqMod, .d, "agq", .ctl(...))))
  .fitMsg <- function(mod, ctl) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, .d, "agq", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }

  test_that("the AGQ adjoint gradient is the forward AGQ gradient (nAGQ = 3 and 2)", {
    .skipAdj()
    for (.k in c(3L, 2L)) {
      .f1 <- .fit(TRUE, k = .k)
      .f0 <- .fit(FALSE, k = .k, etaPolish = "none")
      .g1 <- .foceiGradDirect(.f1)
      .g0 <- .foceiGradDirect(.f0)
      expect_false(is.null(.g1))
      expect_gt(.f1$env$nAdjSeeded, 0L)
      expect_equal(.f0$env$nAdjSeeded, 0L)
      expect_equal(.g1, .g0, tolerance = 1e-6)
    }
  })

  # the gradient and a central Richardson difference of the fit's own objective, at the start values
  .gradFd <- function(...) {
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$g <- gr(par)
      .st$fd <- vapply(
        seq_along(par),
        function(i) {
          .D <- vapply(
            c(3.2e-2, 1.6e-2, 8e-3, 4e-3, 2e-3),
            function(h) {
              .e <- numeric(length(par))
              .e[i] <- h * max(abs(par[i]), 0.1)
              (fn(par + .e) - fn(par - .e)) / (2 * .e[i])
            },
            1
          )
          for (.l in 1:4) .D <- (4^.l * .D[-1] - .D[-length(.D)]) / (4^.l - 1)
          .D
        },
        1
      )
      list(x = par, convergence = 0L, message = "hook")
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(.agqMod, .d, "agq", .ctl(TRUE, iter = 1L, outerOpt = .hook, ...))))
    list(fit = .f, g = .st$g, fd = .st$fd)
  }

  test_that("the AGQ adjoint covers agqCenter start / prior, a node clamp and cholSEOpt (gradient = difference of the objective)", {
    .skipAdj()
    for (.o in list(list(agqCenter = "start"), list(agqCenter = "prior"), list(agqLow = -12), list(cholSEOpt = TRUE))) {
      .r <- do.call(.gradFd, .o)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-4)
    }
  })

  test_that("the AGQ adjoint gradient is the same on 1 and 4 threads", {
    .skipAdj()
    expect_identical(.foceiGradDirect(.fit(TRUE, cores = 1L)), .foceiGradDirect(.fit(TRUE, cores = 4L)))
  })

  test_that("an AGQ fit on the adjoint reaches the forward fit", {
    .skipAdj()
    .f1 <- .fit(TRUE, iter = 4L)
    .f0 <- .fit(FALSE, iter = 4L, etaPolish = "none")
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-5)
  })

  test_that("what the AGQ route does not cover says why once and keeps the forward gradient", {
    .skipAdj()
    # Laplace (nAGQ = 1) with a Gaussian endpoint is not part of this route
    .r <- .fitMsg(.agqMod, .ctl(TRUE, k = 1L, iter = 2L))
    expect_equal(
      sum(grepl("adjointGrad: Laplace \\(nAGQ = 1\\) is not covered; using the forward analytic gradient", .r$msg)),
      1L
    )
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    # another solver
    .r <- .fitMsg(.agqMod, .ctl(TRUE, iter = 2L, method = "dop853"))
    expect_equal(sum(grepl("adjointGrad: the 'dop853' solver is not covered", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    # censored observations with nAGQ > 1
    .dc <- .d
    .dc$CENS <- 0L
    .dc$CENS[.dc$EVID == 0 & .dc$TIME > 20 & .dc$ID == 1] <- 1L
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.agqMod, .dc, "agq", .ctl(TRUE, iter = 1L))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(sum(grepl("adjointGrad: censored observations are not covered with nAGQ > 1", .msg)), 1L)
    expect_equal(.f$env$nAdjSeeded, 0L)
    # an ll() endpoint with nAGQ > 1
    .llMod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
      })
    }
    # (covered by the Laplace-model route since the ll() AGQ gradient: no message, the adjoint runs)
    .r <- .fitMsg(.llMod, .ctl(TRUE, iter = 1L))
    expect_equal(sum(grepl("adjointGrad:", .r$msg)), 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("an AGQ option the route does not differentiate is declined with one message (Gaussian form)", {
    .skipAdj()
    for (.o in list(
      list(agqCenter = "start"),
      list(agqCenter = "prior"),
      list(agqLow = -50),
      list(agqHi = 50),
      list(cholSEOpt = TRUE)
    )) {
      .r <- .fitMsg(.agqMod, do.call(.ctl, c(list(TRUE, iter = 1L), .o)))
      .m <- .r$msg[grepl("adjointGrad:", .r$msg)]
      expect_equal(length(.m), 1L, info = names(.o))
      expect_match(.m, "adaptive quadrature with", fixed = TRUE, info = names(.o))
      expect_equal(.r$fit$env$nAdjSeeded, 0L, info = names(.o))
    }
  })

  test_that("a declined AGQ fit of an ll() endpoint runs on finite differences, not on the Laplace-type ll() gradient", {
    .skipAdj()
    .llF <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        tf <- -0.1
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- exp(tf)
        cp <- center / v
        ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
      })
    }
    .r <- .fitMsg(.llF, .ctl(TRUE, iter = 1L))
    .r0 <- .fitMsg(.llF, .ctl(FALSE, iter = 1L))
    expect_equal(sum(grepl("adjointGrad: .*using finite differences", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    # the same gradient route as adjointGrad = FALSE: none analytic
    expect_equal(.r$fit$env$nAnalyticGradDirect, .r0$fit$env$nAnalyticGradDirect)
    expect_equal(.r$fit$objf, .r0$fit$objf, tolerance = 1e-5)
  })

  test_that("per-subject check and refusal in the AGQ route: re-solved tighter, or the fit starts again once", {
    .skipAdj()
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
    on.exit(
      {
        Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE")
        Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
      },
      add = TRUE
    )
    .f0 <- .fit(FALSE, iter = 4L, etaPolish = "none")
    # needs the check / fails its first attempt: verified or re-solved tighter, the fit stays on the adjoint
    Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = "1:1,4:0")
    .r <- .fitMsg(.agqMod, .ctl(TRUE, iter = 4L))
    Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE")
    .n <- .r$fit$env$nAdjCheck
    expect_gt(.n[["retight"]], 0L)
    expect_equal(.n[["failed"]], 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_false(any(grepl("the fit starts again", .r$msg)))
    expect_equal(sum(grepl("reversal check ran on", .r$msg)), 1L)
    expect_equal(.r$fit$objf, .f0$objf, tolerance = 1e-5)
    # a subject that never verifies, or one refused in the solve: no per-subject finite difference for the quadrature, the fit
    # starts again on the forward gradient, once, and not by the accident of an empty matrix (site 19)
    for (.h in c("NLMIXR2EST_ADJ_CHECK_FORCE=3:99", "NLMIXR2EST_OUTER_FAIL_ID=2")) {
      .kv <- strsplit(.h, "=", fixed = TRUE)[[1L]]
      do.call(Sys.setenv, stats::setNames(list(.kv[2L]), .kv[1L]))
      .r <- .fitMsg(.agqMod, .ctl(TRUE, iter = 2L))
      Sys.unsetenv(.kv[1L])
      expect_equal(sum(grepl("the fit starts again", .r$msg)), 1L, info = .h)
      expect_false(any(grepl("site #19", .r$msg, fixed = TRUE)), info = .h)
      expect_equal(.r$fit$env$nAdjSeeded, 0L, info = .h)
    }
  })
})
