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
      outerOpt = .gradFdHook(.st, if (fd) c(2e-3, 1e-3)),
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
    for (.o in list(
      list(agqCenter = "start"),
      list(agqCenter = "prior"),
      list(llikLow = -6),
      list(cholSEOpt = TRUE)
    )) {
      .r <- do.call(.grad, c(list(TRUE, k = 3L, fd = TRUE), .o))
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-4)
    }
    # the clamp of that case does clip nodes: it changes the objective
    expect_gt(abs(.grad(TRUE, llikLow = -6)$fit$objf - .grad(TRUE)$fit$objf), 1)
  })

  .oneMod <- function() {
    ini({
      b <- 1
      eta.b ~ 1
    })
    model({
      d / dt(x) <- b + eta.b - x
      ll(err) ~ -0.5 * (DV - x)^2
    })
  }
  .oneCtl <- function(...) {
    agqControl(
      nAGQ = 2L,
      adjointGrad = TRUE,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 10,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = 1L),
      ...
    )
  }

  test_that("one node away from the mode has no analytic Laplace gradient", {
    skip_on_cran()
    .d <- data.frame(ID = 1L, TIME = log(2), DV = 3, AMT = 0, EVID = 0)
    for (.c in c("start", "prior")) {
      .st <- new.env()
      .ctl <- agqControl(
        nAGQ = 1L,
        agqCenter = .c,
        fast = TRUE,
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        sigdig = 10,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = 1L),
        outerOpt = .gradFdHook(.st, 1e-3)
      )
      suppressMessages(suppressWarnings(nlmixr2(.oneMod, .d, "agq", .ctl)))
      # the fit differences the objective here
      expect_equal(.st$g, .st$fd, tolerance = 1e-2, info = .c)
    }
  })

  test_that("a penalized subject has no gradient on a fixed AGQ grid (ll())", {
    .skipAdj()
    # subject 1's density is not finite at its held eta of zero, but it is at both prior nodes (+-1)
    .m <- function() {
      ini({
        b <- 1
        eta.b ~ 1
      })
      model({
        d / dt(x) <- b + eta.b - x
        ll(err) ~ -0.5 * (DV - x - sqrt(eta.b^2 + Z))^2
      })
    }
    .d <- data.frame(ID = 1:2, TIME = log(2), DV = 3, AMT = 0, EVID = 0, Z = c(-0.25, 1))
    .g <- function(data) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .m,
        data,
        "agq",
        .oneCtl(
          agqCenter = "prior",
          maxOuterIterations = 0L,
          maxInnerIterations = 0L,
          etaMat = matrix(0, nrow(data), 1)
        )
      )))
      .foceiGradDirect(.f)
    }
    .one <- .g(.d[2, ])
    expect_false(is.null(.one))
    expect_equal(.g(.d), .one, tolerance = 1e-8)
  })

  test_that("the post-fit gradient of an agqCenter = \"start\" fit is taken on the fit's own grid", {
    .skipAdj()
    .d <- data.frame(ID = 1, TIME = log(2), DV = 3, AMT = 0, EVID = 0)
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .oneMod,
      .d,
      "agq",
      .oneCtl(agqCenter = "start", maxOuterIterations = 0L)
    )))
    # the fit's grid is at the mode of b = 1 (eta = 1, H = 1.25); x(log(2)) = (b + eta) / 2
    .eta <- 1 + c(-1, 1) / sqrt(1.25)
    .obj <- function(b) -2 * log(sum(exp(-0.5 * (3 - (b + .eta) / 2)^2 - 0.5 * .eta^2)))
    .ref <- (.obj(5 + 1e-5) - .obj(5 - 1e-5)) / 2e-5
    .th <- .f$theta
    .th["b"] <- 5
    .r <- suppressMessages(suppressWarnings(nlmixr2ObjGrad(.f, theta = .th)))
    expect_equal(.r$gradient[["b"]], .ref, tolerance = 1e-5)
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
    # whether rxode2 asks for the check depends on its stiff solver: the test hook makes the first two subjects need it
    Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = "0:0,1:0")
    on.exit(Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE"), add = TRUE)
    .f1 <- .stiffFit()
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_gt(.f1$env$nAgqZNode, 0L)
    .g1 <- .foceiGradDirect(.f1)
    # (.foceiGradDirect() solves again: the nodes stay forced over it)
    Sys.setenv(NLMIXR2EST_AGQ_ZNODES = "1")
    on.exit(Sys.unsetenv("NLMIXR2EST_AGQ_ZNODES"), add = TRUE)
    .fz <- .stiffFit()
    .gz <- .foceiGradDirect(.fz)
    Sys.unsetenv("NLMIXR2EST_AGQ_ZNODES")
    expect_equal(.fz$env$nAgqZNode, 0L)
    expect_false(is.null(.gz))
    expect_equal(.g1, .gz, tolerance = 1e-3)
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
    .ctl <- agqControl(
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
    .r <- .nlmixrMsg(.poisMod, .d, "agq", .ctl)
    expect_equal(sum(grepl("adjointGrad: etaPolish is not covered", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("a censored dnorm() endpoint with nAGQ > 1 declines: the plain node model has no censoring outputs", {
    .skipAdj()
    .cMod <- function() {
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
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        .cMod,
        .dc,
        "agq",
        agqControl(
          nAGQ = 3L,
          adjointGrad = TRUE,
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
    expect_equal(sum(grepl("adjointGrad: censored observations are not covered with nAGQ > 1", .msg)), 1L)
    expect_equal(.f$env$nAdjSeeded, 0L)
  })

  # An observation at a zero prediction under an ll()-written sd that follows the prediction (#1838): the objective
  # scores it with rxode2's protected arithmetic, a constant
  .llProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      llsd <- prop.sd * cp
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }
  # DV * log(DV) at DV = 0 is protected too, but no eta enters it: the observation is not a constant
  .llPart <- function() {
    ini({
      tcl <- 0.5
      tb <- 1
      eta.cl ~ 0.3
    })
    model({
      cl <- exp(tcl + eta.cl)
      d/dt(center) <- -cl * center
      ll(err) ~ -0.5 * (DV - tb - center)^2 + DV * log(DV)
    })
  }
  .zeroDat <- function(dv = 0) {
    .z <- nlmixr2data::theo_sd
    .z$DV[.z$EVID == 0 & .z$TIME == 0] <- dv
    .z
  }
  .zeroFit <- function(mod, dat, center, cores = 2L, k = 3L) {
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .st$g <- as.numeric(gr(par))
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
      list(x = par, convergence = 0L, message = "hook")
    }
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        mod,
        dat,
        "agq",
        agqControl(
          nAGQ = k,
          agqCenter = center,
          adjointGrad = TRUE,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          sigdig = 10,
          maxInnerIterations = 1000L,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores),
          outerOpt = .hook
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, g = .st$g, fd = .st$fd, msg = grep("adjointGrad:", .msg, value = TRUE, fixed = TRUE))
  }

  test_that("a zero prediction under an ll()-written proportional sd is a constant on a fixed grid (#1838)", {
    .skipAdj()
    for (.c in c("start", "prior")) {
      .r <- .zeroFit(.llProp, .zeroDat(), .c)
      expect_length(.r$msg, 0L)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_equal(.r$g, .r$fd, tolerance = 1e-5)
    }
    # the prior's grid does not move with the data: the gradient is the one without those rows
    .z <- .zeroDat()
    .r2 <- .zeroFit(.llProp, .z[!(.z$EVID == 0 & .z$TIME == 0), ], "prior")
    expect_equal(.r$g, .r2$g, tolerance = 1e-6)
  })

  # -0.5 * (b1 - b2)^2 in every observation: a joint step of the parameters can leave it unchanged, so a protected
  # observation that depends on them was taken for a constant and lost its derivative
  .llPair <- function() {
    ini({
      b1 <- 1.2
      b2 <- 1
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      llsd <- prop.sd * cp
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2 - 0.5 * (b1 - b2)^2
    })
  }

  test_that("a protected observation that depends on two parameters' difference is not a constant", {
    .skipAdj()
    .r <- .zeroFit(.llPair, .zeroDat(), "prior")
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "zero prediction", fixed = TRUE)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    # b1 and b2 get their derivative (from differences of the objective)
    expect_equal(.r$g[1:2], .r$fd[1:2], tolerance = 5e-3)
  })

  test_that("the constant observations at the nodes are the same on 1 and 4 threads (#1838)", {
    .skipAdj()
    .r1 <- .zeroFit(.llProp, .zeroDat(), "prior", 1L)
    .r4 <- .zeroFit(.llProp, .zeroDat(), "prior", 4L)
    expect_gt(.r4$fit$env$nAdjSeeded, 0L)
    expect_equal(.r1$g, .r4$g, tolerance = 1e-10)
  })

  test_that("a zero prediction under an ll()-written proportional sd declines on the mode's grid (#1838)", {
    .skipAdj()
    .r <- .zeroFit(.llProp, .zeroDat(), "mode")
    expect_length(.r$msg, 1L)
    expect_match(.r$msg, "zero prediction", fixed = TRUE)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  # DV * v / (prop.sd * center): the protected value follows v, so the observation is not a constant.  It is beyond
  # 1e10 on the prior's grid; the shipped theo_sd on the start grid (v near 0) is below that
  test_that("a non-zero observation at a zero prediction declines on a fixed grid (#1838)", {
    .skipAdj()
    for (.a in list(list(.zeroDat(0.5), "prior"), list(nlmixr2data::theo_sd, "start"))) {
      .r <- .zeroFit(.llProp, .a[[1]], .a[[2]])
      expect_length(.r$msg, 1L)
      expect_match(.r$msg, "zero prediction", fixed = TRUE)
      expect_equal(.r$fit$env$nAdjSeeded, 0L)
    }
  })

  test_that("a protected term without an eta derivative keeps the observation's seeds at the nodes", {
    .skipAdj()
    .dP <- do.call(
      rbind,
      lapply(1:4, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, DV = 0, AMT = 0, EVID = 0L, CMT = 1L),
          data.frame(ID = i, TIME = 1, DV = 0, AMT = 10, EVID = 1L, CMT = 1L),
          data.frame(ID = i, TIME = c(2, 3, 5), DV = c(5, 3, 1) + i * 0.1, AMT = 0, EVID = 0L, CMT = 1L)
        )
      })
    )
    for (.c in c("mode", "prior")) {
      .r <- .zeroFit(.llPart, .dP, .c)
      expect_length(.r$msg, 0L)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_equal(.r$g, .r$fd, tolerance = 1e-4)
    }
  })

  # DV * log(DV) at DV = 0 is protected whether or not the prediction is zero, so only the outer model tells that the
  # observation became a constant (and stopped being one) when the lag passed its time
  test_that("an observation that becomes a constant between two gradients loses its seeds (#1838)", {
    .skipAdj()
    .lagMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- 0.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.2
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        alag(depot) <- tlag
        cp <- center / v
        llsd <- prop.sd * cp
        ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2 + DV * log(DV)
      })
    }
    .z <- nlmixr2data::theo_sd
    .z <- .z[!(.z$EVID == 0 & .z$TIME == 0), ]
    .z <- rbind(.z, transform(.z[.z$EVID != 0, ], TIME = 0.5, AMT = 0, EVID = 0, CMT = 2, DV = 0))
    .z <- .z[!(.z$EVID == 0 & .z$TIME > 0 & .z$TIME < 1 & .z$DV != 0), ]
    .z <- .z[order(.z$ID, .z$TIME), ]
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .g <- function(lag) {
        .p <- par
        .p[4] <- par[4] + lag
        fn(.p)
        as.numeric(gr(.p))
      }
      .st$g <- list(.g(0), .g(0.4), .g(0))
      list(x = par, convergence = 0L, message = "hook")
    }
    .fit <- function(dat) {
      suppressMessages(suppressWarnings(nlmixr2(
        .lagMod,
        dat,
        "agq",
        agqControl(
          nAGQ = 3L,
          agqCenter = "prior",
          adjointGrad = TRUE,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          scaleType = "multAdd",
          scaleTo = 0,
          scaleC = rep(1, 6),
          sigdig = 10,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = 2L),
          outerOpt = .hook
        )
      )))
    }
    .f <- .fit(.z)
    expect_gte(.f$env$nAdjSeeded, 3L)
    .with <- .st$g
    .fit(.z[!(.z$EVID == 0 & .z$TIME == 0.5), ])
    # past the lag the observation is a constant: the gradient is the one without it
    expect_equal(.with[[2]], .st$g[[2]], tolerance = 1e-6)
    # before it, it is not, and its seeds are back
    expect_equal(.with[[1]], .with[[3]], tolerance = 1e-8)
    expect_gt(max(abs(.with[[1]] - .st$g[[1]])), 1)
  })

  # cp^gam * log(cp) at cp = 0: only the eta derivative is protected, the log-density still follows e0 and add.sd
  test_that("a protected derivative alone does not make an observation a constant (#1838)", {
    .skipAdj()
    .hill <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        e0 <- 2
        emax <- 10
        lec <- 1
        lgam <- 0.4
        eta.cl ~ 0.1
        eta.gam ~ 0.05
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        ec50 <- exp(lec)
        gam <- exp(lgam + eta.gam)
        d/dt(center) <- -cl / v * center
        cp <- center / v
        eff <- e0 + emax * cp^gam / (ec50^gam + cp^gam)
        ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - eff) / add.sd)^2
      })
    }
    .t <- c(2, 3, 5, 9, 13, 25)
    .dH <- do.call(
      rbind,
      lapply(1:6, function(i) {
        .cp <- 10 * exp(-0.09 * exp(0.2 * sin(i)) * (.t - 1))
        .e <- 2 + 10 * .cp^1.5 / (exp(1.5) + .cp^1.5) + 0.5 * cos(3 * i * .t)
        rbind(
          data.frame(ID = i, TIME = 0, DV = 2.5 + 0.2 * cos(i), AMT = 0, EVID = 0, CMT = 1),
          data.frame(ID = i, TIME = 1, DV = 0, AMT = 320, EVID = 1, CMT = 1),
          data.frame(ID = i, TIME = .t, DV = .e, AMT = 0, EVID = 0, CMT = 1)
        )
      })
    )
    .chk <- function(center, k = 3L) {
      .r <- .zeroFit(.hill, .dH, center, k = k)
      expect_length(.r$msg, 0L)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_equal(.r$g, .r$fd, tolerance = 1e-5)
    }
    .chk("mode", 1L) # Laplace
    .chk("mode")
    # the nodes on the outer model, which has the eta derivatives
    Sys.setenv(NLMIXR2EST_AGQ_ZNODES = "1")
    on.exit(Sys.unsetenv("NLMIXR2EST_AGQ_ZNODES"), add = TRUE)
    .chk("prior")
  })

  test_that("Laplace (nAGQ = 1) with a clamp or a grid off the mode says why it is not on the adjoint", {
    .why <- function(...) {
      .ui <- list2env(list(control = agqControl(nAGQ = 1L, ...)))
      list(
        clamp = .foceiLapAdjTable$control$clamp(list(ui = .ui)),
        center = .foceiLapAdjTable$control$center(list(ui = .ui))
      )
    }
    expect_equal(.why(), list(clamp = NULL, center = NULL))
    expect_match(.why(llikLow = -30)$clamp, "finite llikLow / llikHi with nAGQ = 1")
    expect_match(.why(agqCenter = "prior")$center, "agqCenter = \"prior\" with nAGQ = 1")
  })
})
