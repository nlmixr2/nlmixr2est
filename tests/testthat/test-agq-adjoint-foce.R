nmTest({
  # agqControl(interaction = FALSE, adjointGrad = TRUE): FOCE-AGQ on the adjoint route.  FOCE keeps R at its eta = 0
  # value; with an R that does not move with eta that is every node's R, so the objective is FOCEI-AGQ's.  An R that
  # reads the prediction is R0 of the eta = 0 solve at every node: its seeds are swept on that solve.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  .addMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .propMod <- function() {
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
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  # an additive sd that moves with an eta: R at eta = 0 is not the nodes' own R
  .etaSdMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      lsd <- log(0.7)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.sd ~ 0.05
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      sd <- exp(lsd + eta.sd)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(sd)
    })
  }
  .d <- nlmixr2data::theo_sd
  .ctl <- function(adj, interaction = FALSE, iter = 0L, k = 3L, cores = 1L, ...) {
    agqControl(
      nAGQ = k,
      interaction = interaction,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores),
      ...
    )
  }
  .fit <- function(mod, ...) suppressMessages(suppressWarnings(nlmixr2(mod, .d, "agq", .ctl(...))))
  .fitMsg <- function(mod, ...) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, .d, "agq", .ctl(...))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  # the gradient and a central Richardson difference of the fit's own objective, at the start values
  .gradFd <- function(mod, ...) {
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
          for (.l in 1:4) {
            .D <- (4^.l * .D[-1] - .D[-length(.D)]) / (4^.l - 1)
          }
          .D
        },
        1
      )
      list(x = par, convergence = 0L, message = "hook")
    }
    .f <- .fit(mod, TRUE, iter = 1L, outerOpt = .hook, ...)
    list(fit = .f, g = .st$g, fd = .st$fd)
  }

  test_that("FOCE-AGQ with an additive error takes the adjoint route: gradient = difference of the objective", {
    .skipAdj()
    for (.k in c(3L, 2L)) {
      .r <- .gradFd(.addMod, k = .k)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-4)
    }
  })

  test_that("FOCE-AGQ with an additive error is FOCEI-AGQ: objective and gradient", {
    .skipAdj()
    .f1 <- .fit(.addMod, TRUE)
    .f0 <- .fit(.addMod, FALSE, interaction = TRUE, etaPolish = "none")
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-8)
    expect_equal(.foceiGradDirect(.f1), .foceiGradDirect(.f0), tolerance = 1e-6)
  })

  test_that("FOCE-AGQ adjoint: 1 and 4 threads give the same gradient; a fit runs", {
    .skipAdj()
    expect_identical(
      .foceiGradDirect(.fit(.addMod, TRUE, cores = 1L)),
      .foceiGradDirect(.fit(.addMod, TRUE, cores = 4L))
    )
    .f <- .fit(.addMod, TRUE, iter = 200L)
    expect_gt(.f$env$nAdjSeeded, 0L)
    expect_true(is.finite(.f$objf))
    expect_equal(as.integer(.f$foceiControl$interaction), 0L)
  })

  test_that("FOCE-AGQ with an error that reads the prediction: R0 swept on the eta = 0 solve (gradient = difference)", {
    .skipAdj()
    # a grid on the mode carries the inner mode's tolerance into the difference; a fixed grid does not
    for (.o in list(
      list(k = 3L, tol = 3e-4),
      list(k = 2L, tol = 3e-4),
      list(agqCenter = "start", tol = 1e-6),
      list(agqCenter = "prior", tol = 1e-6)
    )) {
      .r <- do.call(.gradFd, c(list(.propMod), .o[names(.o) != "tol"]))
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), .o$tol)
    }
  })

  test_that("FOCE-AGQ with an error that reads the prediction: 1 and 4 threads agree, a fit runs", {
    .skipAdj()
    expect_identical(
      .foceiGradDirect(.fit(.propMod, TRUE, cores = 1L)),
      .foceiGradDirect(.fit(.propMod, TRUE, cores = 4L))
    )
    .f <- .fit(.propMod, TRUE, iter = 200L)
    expect_gt(.f$env$nAdjSeeded, 0L)
    expect_true(is.finite(.f$objf))
  })

  test_that("FOCE-AGQ with foce = \"foce+\" and an error that reads the prediction declines once", {
    .skipAdj()
    .r <- .fitMsg(.propMod, TRUE, foce = "foce+")
    expect_equal(sum(grepl("foce+\" and an error that reads the prediction is not covered", .r$msg, fixed = TRUE)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    .f0 <- .fit(.propMod, FALSE, foce = "foce+")
    expect_equal(.r$fit$objf, .f0$objf)
  })

  test_that("FOCE-AGQ with a residual variance that moves with an eta: R0 at eta = 0 (gradient = difference)", {
    .skipAdj()
    for (.o in list(list(k = 3L, tol = 3e-4), list(agqCenter = "start", tol = 1e-6))) {
      .r <- do.call(.gradFd, c(list(.etaSdMod), .o[names(.o) != "tol"]))
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), .o$tol)
    }
  })

  test_that("FOCE-AGQ, foce = \"foce+\": a residual variance that moves with an eta declines at run time", {
    .skipAdj()
    .r <- .fitMsg(.etaSdMod, TRUE, foce = "foce+")
    expect_equal(sum(grepl("residual variance that moves with an eta", .r$msg)), 1L)
    .f0 <- .fit(.etaSdMod, FALSE, foce = "foce+")
    expect_equal(.r$fit$objf, .f0$objf)
  })
})
