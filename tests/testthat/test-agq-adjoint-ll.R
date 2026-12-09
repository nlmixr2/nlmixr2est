nmTest({
  # agqControl(adjointGrad = TRUE) on an ll() endpoint: the adaptive-quadrature (nAGQ > 1) gradient on the second-order
  # eta model of the Laplace adjoint route (one solve per node, the log-determinant contraction with -A).  The forward
  # route has no analytic gradient there; the reference is the Richardson difference of nlmixr2est's own objective.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .poisMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      tb <- 1.5
      ts <- 0.15
      eta.cl ~ 0.1
      eta.b ~ 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      lam <- exp(tb + eta.b - ts * cp)
      ll(err) ~ DV * log(lam) - lam - lgamma(DV + 1)
    })
  }
  .d <- local({
    set.seed(11)
    .t <- c(0.5, 1, 2, 4, 8, 12)
    .l <- lapply(1:8, function(i) {
      .cl <- 2.7 * exp(rnorm(1, 0, 0.3))
      .cp <- 320 * 1.5 / (31.5 * (1.5 - .cl / 31.5)) * (exp(-.cl / 31.5 * .t) - exp(-1.5 * .t))
      rbind(
        data.frame(ID = i, TIME = 0, AMT = 320, EVID = 1, CMT = "depot", DV = NA_real_),
        data.frame(ID = i, TIME = .t, AMT = 0, EVID = 0, CMT = "center", DV = rpois(length(.t), exp(1.5 - 0.15 * .cp)))
      )
    })
    do.call(rbind, .l)
  })
  .grad <- function(adj, cores = 1L, k = 3L, fd = FALSE, ...) {
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$g <- gr(par)
      if (fd) {
        .st$fd <- vapply(
          seq_along(par),
          function(i) {
            .D <- vapply(
              c(2e-3, 1e-3),
              function(h) {
                .e <- numeric(length(par))
                .e[i] <- h * max(abs(par[i]), 0.1)
                (fn(par + .e) - fn(par - .e)) / (2 * .e[i])
              },
              1
            )
            (4 * .D[2] - .D[1]) / 3
          },
          1
        )
      }
      list(x = par, convergence = 0L, message = "hook")
    }
    .ctl <- agqControl(
      nAGQ = k,
      adjointGrad = adj,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      sigdig = 10,
      maxInnerIterations = 1000L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores),
      outerOpt = .hook,
      ...
    )
    .f <- suppressMessages(suppressWarnings(nlmixr2(.poisMod, .d, "agq", .ctl)))
    list(fit = .f, g = .st$g, fd = .st$fd)
  }

  test_that("the ll() AGQ adjoint gradient matches the finite differences of the AGQ objective (nAGQ = 3 and 2)", {
    .skipAdj()
    for (.k in c(3L, 2L)) {
      .r <- .grad(TRUE, k = .k, fd = TRUE)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-4)
    }
  })

  test_that("the ll() AGQ adjoint covers agqCenter start / prior, a node clamp and cholSEOpt (gradient = difference of the objective)", {
    .skipAdj()
    for (.o in list(list(agqCenter = "start"), list(agqCenter = "prior"), list(agqLow = -30), list(cholSEOpt = TRUE))) {
      .r <- do.call(.grad, c(list(TRUE, k = 3L, fd = TRUE), .o))
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-4)
    }
  })

  test_that("the ll() AGQ adjoint gradient is the same on 1 and 4 threads", {
    .skipAdj()
    expect_identical(.grad(TRUE, cores = 1L)$g, .grad(TRUE, cores = 4L)$g)
  })

  test_that("an ll() AGQ fit on the adjoint route runs and does not use the finite-difference gradient", {
    .skipAdj()
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .poisMod,
      .d,
      "agq",
      agqControl(
        nAGQ = 3L,
        adjointGrad = TRUE,
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        maxOuterIterations = 5L,
        rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L)
      )
    )))
    expect_gt(.f$env$nAdjSeeded, 0L)
    expect_true(is.finite(.f$objf))
  })

  test_that("what the ll() AGQ route does not cover says why once and keeps the finite-difference gradient", {
    .skipAdj()
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        .poisMod,
        .d,
        "agq",
        agqControl(
          nAGQ = 3L,
          adjointGrad = TRUE,
          etaPolish = "newton",
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          maxOuterIterations = 1L,
          rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(sum(grepl("adjointGrad: etaPolish is not covered", .msg)), 1L)
    expect_equal(.f$env$nAdjSeeded, 0L)
  })
})
