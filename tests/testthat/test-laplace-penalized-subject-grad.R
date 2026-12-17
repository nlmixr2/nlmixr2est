nmTest({
  # A subject the objective penalizes (its likelihood is not finite: the inner Hessian is not
  # positive definite) enters the objective as a constant, so the analytic outer gradient has no
  # term for it.  Two-endpoint model: subject 1 is penalized (a record with likelihood 0), subject 4 is not.
  test_that("Laplace analytic gradient leaves out a subject the objective penalizes", {
    skip_if_not_installed("nlmixr2data")
    one <- function() {
      ini({
        tka <- 0.5
        tcl <- -2
        tv <- 2
        emax <- 2
        ec50 <- 1
        add.pk <- 1
        add.pd <- 3
        eta.ka ~ 0.1
        eta.cl ~ 0.1
        eta.v ~ 0.05
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        pca <- emax * cp / (ec50 + cp)
        ll(cp) ~ -0.5 * log(2 * pi) - log(add.pk) - 0.5 * ((DV - cp) / add.pk)^2 + log(1 - bad)
        ll(pca) ~ -0.5 * log(2 * pi) - log(add.pd) - 0.5 * ((DV - pca) / add.pd)^2
      })
    }
    .w <- nlmixr2data::warfarin
    # one record of subject 1 has a likelihood of 0: -Inf, a penalized subject
    .w$bad <- 0
    .w$bad[which(.w$id == 1 & .w$dvid == "cp")[3]] <- 1
    .tol <- 1e-10
    .probe <- function(dat, pts = NULL) {
      .st <- new.env()
      .op <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .n <- length(par)
        .h <- 1e-4 * pmax(1, abs(par))
        if (is.null(pts)) {
          pts <- rbind(
            par,
            do.call(
              rbind,
              lapply(seq_len(.n), function(k) {
                .e <- numeric(.n)
                .e[k] <- .h[k]
                rbind(par + .e, par - .e)
              })
            )
          )
        }
        .st$f <- unname(apply(pts, 1, fn))
        fn(par)
        .st$g <- as.numeric(gr(par))
        .st$pts <- pts
        .st$h <- .h
        list(x = par, convergence = 0L, message = "probe")
      }
      suppressWarnings(suppressMessages(nlmixr2(
        one,
        dat,
        "laplace",
        laplaceControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          sigdig = 10,
          fast = TRUE,
          etaPolish = "newton",
          maxInnerIterations = 1000L,
          outerOpt = .op,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = .tol, rtol = .tol, atolSens = .tol, rtolSens = .tol)
        )
      )))
      .st
    }
    .two <- .probe(.w[.w$id %in% c(1, 4), ])
    .rest <- .probe(.w[.w$id == 4, ], .two$pts)
    # subject 1 is the constant penalty (-2 * -100) at every point of the stencil
    expect_equal(.two$f - .rest$f, rep(200, length(.two$f)), tolerance = 1e-8)
    .n <- length(.two$g)
    .fd <- vapply(seq_len(.n), function(k) (.two$f[2 * k] - .two$f[2 * k + 1]) / (2 * .two$h[k]), numeric(1))
    expect_lt(max(abs(.two$g - .fd)) / max(abs(.fd)), 1e-5)
    # ... and it is the gradient of the other subject alone
    expect_lt(max(abs(.two$g - .rest$g)) / max(abs(.rest$g)), 1e-6)
  })
})
