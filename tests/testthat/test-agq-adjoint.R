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
    # Laplace (nAGQ = 1) is not part of this route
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
    .r <- .fitMsg(.llMod, .ctl(TRUE, iter = 1L))
    expect_equal(sum(grepl("adjointGrad: an ll\\(\\) endpoint with nAGQ > 1 is not covered", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })
})
