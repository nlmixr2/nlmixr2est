nmTest({
  # agqControl(adjointGrad = TRUE) with an eta in a modeled f(), alag(), dur() or rate() (#1891): the mode adjoint
  # takes the contracted states' second-order dose jump of the Laplace route, and the plain node models need no jump
  # (the etas are quadrature parameters there).  An ll() endpoint has no forward analytic AGQ gradient: the reference
  # is the Richardson difference of the AGQ objective; a Gaussian endpoint's is the forward gradient.
  .skipAdj <- function(ll = TRUE) {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if(is.null(.nmRxFun(".rxAdjointDoseContracted")), "this rxode2 has no second-order dose jump")
    if (ll) {
      skip_if_not(.foceiAdjointDoseCaps()[["sens2DoseCopy"]], "this rxode2 doses the contracted copies into peers")
    }
  }
  .err <- function(ll) {
    if (ll) {
      quote(ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2)
    } else {
      quote(cp ~ add(add.sd))
    }
  }
  # an oral model with an eta in its bioavailability (FETA) and / or its lag (LAG)
  .oral <- function(lag, f, ll) {
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- 2
        tlag <- -2
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag + LAG)
        f(depot) <- 1 / (1 + exp(-(tf + FETA)))
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ERR
      })
    }
    body(.m) <- eval(substitute(substitute(b, list(LAG = lag, FETA = f, ERR = .err(ll))), list(b = body(.m))))
    .m
  }
  # an infusion with an eta in its modeled duration or rate; the window ends before the first observation, so the
  # objective is smooth for the difference
  .inf <- function(w, ll) {
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tw <- TW
        eta.cl ~ 0.3
        eta.w ~ 0.1
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(center) <- -cl / v * center
        WIN(center) <- exp(tw + eta.w)
        cp <- center / v
        ERR
      })
    }
    .s <- list(TW = if (w == "rate") 7 else -1.2, WIN = as.name(w), ERR = .err(ll))
    body(.m) <- eval(substitute(substitute(b, .s), list(b = body(.m))))
    .m
  }
  .infData <- function(rate) {
    .n <- 8L
    .t <- c(0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 24)
    .d <- rbind(
      data.frame(ID = seq_len(.n), TIME = 0, DV = 0, AMT = 320, RATE = rate, EVID = 1L),
      data.frame(ID = rep(seq_len(.n), each = length(.t)), TIME = rep(.t, .n), DV = 0, AMT = 0, RATE = 0, EVID = 0L)
    )
    .o <- .d$EVID == 0L
    .d$DV[.o] <- 320 /
      31.5 *
      exp(-exp(1) / 31.5 * .d$TIME[.o]) +
      rxode2::rxWithSeed(11, rxode2::rxnorm(0, 0.7, n = sum(.o)))
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }
  # the gradient the outer optimizer gets at the initial estimates (and its Richardson difference)
  .grad <- function(mod, dat, adj, fd = FALSE) {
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
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        mod,
        dat,
        "agq",
        agqControl(
          nAGQ = 3L,
          adjointGrad = adj,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          sigdig = 10,
          etaPolish = "none",
          maxInnerIterations = 1000L,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = 1L),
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
  .expectLl <- function(mod, dat) {
    .r <- .grad(mod, dat, TRUE, fd = TRUE)
    expect_length(.r$msg, 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    # the nodes are swept on the plain node model, not on the full one
    expect_true(isTRUE(.r$fit$env$foceiModel$outerNodeMeta$adj$plain))
    expect_lt(max(abs(.r$g - .r$fd)) / max(abs(.r$g)), 1e-5)
  }
  .expectGauss <- function(mod, dat) {
    .r <- .grad(mod, dat, TRUE)
    .r0 <- .grad(mod, dat, FALSE)
    expect_length(.r$msg, 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_true(isTRUE(.r$fit$env$foceiModel$outerNodeMeta$adj$plain))
    expect_equal(.r0$fit$env$nAdjSeeded, 0L)
    expect_equal(.r$g, .r0$g, tolerance = 1e-7)
  }
  .theo <- nlmixr2data::theo_sd

  test_that("ll() AGQ adjoint: an eta in a modeled bioavailability, lag or both is the difference of the objective", {
    .skipAdj()
    .expectLl(.oral(0, quote(eta.v), TRUE), .theo)
    .expectLl(.oral(quote(eta.cl), 0, TRUE), .theo)
    .expectLl(.oral(quote(eta.cl), quote(eta.v), TRUE), .theo)
  })

  test_that("ll() AGQ adjoint: an eta in a modeled duration or rate is the difference of the objective", {
    .skipAdj()
    .f <- .nmRxFun(".rxAdjointDoseContractedDur")
    skip_if(is.null(.f), "this rxode2 has no second-order dose jump for a modeled duration")
    .expectLl(.inf("dur", TRUE), .infData(-2))
    skip_if(
      any(grepl("grows with the squared amount", deparse(.f), fixed = TRUE)),
      "this rxode2 has no second-order dose jump for a modeled rate"
    )
    .expectLl(.inf("rate", TRUE), .infData(-1))
  })

  test_that("Gaussian AGQ adjoint: an eta in a modeled bioavailability, lag, duration or rate is the forward gradient", {
    .skipAdj(ll = FALSE)
    .expectGauss(.oral(0, quote(eta.v), FALSE), .theo)
    .expectGauss(.oral(quote(eta.cl), quote(eta.v), FALSE), .theo)
    .expectGauss(.inf("dur", FALSE), .infData(-2))
    .expectGauss(.inf("rate", FALSE), .infData(-1))
  })
})
