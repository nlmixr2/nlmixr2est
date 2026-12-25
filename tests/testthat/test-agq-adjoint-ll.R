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
    .opts <- list(list(agqCenter = "start"), list(agqCenter = "prior"), list(llikLow = -30), list(cholSEOpt = TRUE))
    for (.o in .opts) {
      .r <- do.call(.grad, c(list(TRUE, k = 3L, fd = TRUE), .o))
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-4)
    }
  })

  # the plain (states-only) node model has no tangent states, so rxode2's reversal check cannot run on it: a subject-node that needs
  # it (a stiff effect compartment, two doses) is solved again on the checked model
  .stiffLl <- function() {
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
      ke0 <- 2000
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      d/dt(ce) <- ke0 * (center / v - ce)
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - ce) / add.sd)^2
    })
  }
  .tsS <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12.5, 14, 16, 20, 24)
  .dS <- do.call(
    rbind,
    lapply(1:6, function(i) {
      rbind(
        data.frame(ID = i, TIME = c(0, 12), AMT = 320 * (1 + 0.02 * i), EVID = 1L, CMT = "depot", DV = NA_real_),
        data.frame(ID = i, TIME = .tsS, AMT = 0, EVID = 0L, CMT = "ce", DV = 4 * exp(-0.1 * .tsS) * (1 + 0.05 * i))
      )
    })
  )
  .dS <- .dS[order(.dS$ID, .dS$TIME, -.dS$EVID), ]
  .stiffFit <- function(cores = 1L) {
    suppressMessages(suppressWarnings(nlmixr2(
      .stiffLl,
      .dS,
      "agq",
      agqControl(
        nAGQ = 3L,
        adjointGrad = TRUE,
        etaPolish = "none",
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        sigdig = 3,
        maxOuterIterations = 1L,
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-5, rtol = 1e-5, cores = cores)
      )
    )))
  }

  test_that("a ll() node that needs rxode2's reversal check is solved again on the checked model: same gradient as the checked nodes", {
    .skipAdj()
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
    .f1 <- .stiffFit()
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_gt(.f1$env$nAgqZNode, 0L)
    Sys.setenv(NLMIXR2EST_AGQ_ZNODES = "1")
    .fz <- .stiffFit()
    Sys.unsetenv("NLMIXR2EST_AGQ_ZNODES")
    expect_equal(.fz$env$nAgqZNode, 0L)
    expect_equal(.foceiGradDirect(.f1), .foceiGradDirect(.fz), tolerance = 1e-3)
    expect_identical(.foceiGradDirect(.stiffFit(cores = 4L)), .foceiGradDirect(.f1))
    # the mutation: without the status read the plain nodes are used unverified and the counter stays at zero
    Sys.setenv(NLMIXR2EST_AGQ_SKIPSTAT = "1")
    on.exit(Sys.unsetenv("NLMIXR2EST_AGQ_SKIPSTAT"), add = TRUE)
    expect_equal(.stiffFit()$env$nAgqZNode, 0L)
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

  test_that("censored observations (M2 / M3 / M4) of a dnorm() endpoint with nAGQ > 1: the censored density at every node", {
    .skipAdj()
    .cMod <- function() {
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
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dnorm()
      })
    }
    .t <- c(0.5, 1, 2, 4, 8, 12, 24)
    .dc <- do.call(
      rbind,
      lapply(1:8, function(i) {
        .cl <- 2.7 * exp(0.3 * sin(i))
        .cp <- 320 * 1.5 / (31.5 * (1.5 - .cl / 31.5)) * (exp(-.cl / 31.5 * .t) - exp(-1.5 * .t))
        rbind(
          data.frame(ID = i, TIME = 0, AMT = 320, EVID = 1, CMT = "depot", DV = NA_real_, CENS = 0L),
          data.frame(
            ID = i,
            TIME = .t,
            AMT = 0,
            EVID = 0,
            CMT = "center",
            DV = ifelse(.t >= 24, 1, .cp + 0.5 * cos(i * .t)),
            CENS = as.integer(.t >= 24)
          )
        )
      })
    )
    .m4 <- .dc
    .m4$LIMIT <- 0
    .m2 <- .dc
    .m2$CENS <- 0L
    .m2$LIMIT <- 0.2
    .fd <- function(par, fn, h) {
      vapply(
        seq_along(par),
        function(i) {
          .D <- vapply(
            h,
            function(.h) {
              .e <- numeric(length(par))
              .e[i] <- .h * max(abs(par[i]), 0.1)
              (fn(par + .e) - fn(par - .e)) / (2 * .e[i])
            },
            1
          )
          for (.l in seq_len(length(h) - 1L)) {
            .D <- (4^.l * .D[-1] - .D[-length(.D)]) / (4^.l - 1)
          }
          .D
        },
        1
      )
    }
    .run <- function(dat, ...) {
      .st <- new.env()
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .st$g <- gr(par)
        .st$fd <- .fd(par, fn, c(1.6e-2, 8e-3, 4e-3, 2e-3))
        list(x = par, convergence = 0L, message = "hook")
      }
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(
          .cMod,
          dat,
          "agq",
          agqControl(
            nAGQ = 3L,
            adjointGrad = TRUE,
            print = 0L,
            covMethod = "",
            calcTables = FALSE,
            fast = TRUE,
            sigdig = 10,
            maxInnerIterations = 1000L,
            rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = 1L),
            outerOpt = .hook,
            ...
          )
        )),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      list(fit = .f, g = .st$g, fd = .st$fd, msg = .msg)
    }
    for (.dat in list(.dc, .m4, .m2)) {
      .r <- .run(.dat)
      expect_equal(.r$msg[grepl("adjointGrad:", .r$msg)], character(0))
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      # the nodes ran on the plain (states-only) node model, which carries the censored density's f and r
      expect_gt(.r$fit$env$nAgqPlainNode, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-5)
    }
    # a fixed grid
    .r <- .run(.dc, agqCenter = "start")
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-6)
  })
})
