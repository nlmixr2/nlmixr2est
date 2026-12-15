# A subject whose objective contribution is replaced by the badSolveObjfAdj constant has
# no gradient.  The analytic outer gradient (foceiControl(fast = TRUE)) used to sum the
# per-subject gradient of EVERY subject, including those, so it was not the gradient of the
# objective: the fit ended at a different point than the finite-difference fit.
#
# Laplace with a proportional error on theo_sd: the observations at time 0 have prediction
# 0, so the variance is 0 and the log-density is not finite for subjects 1, 7 and 10.

nmTest({
  .pgModel <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45; wtcl <- 0.3
      eta.cl ~ 0.3; eta.v ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }

  .pgCtl <- function(fast = TRUE, propZero = "legacy", ...) {
    laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = fast,
      # the default zero rule (#1625) gives those subjects variance 1, so none is a penalty constant
      propZero = propZero,
      sigdig = 4,
      rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L, atol = 1e-12, rtol = 1e-12),
      ...
    )
  }

  # Richardson (h, h/2) central differences of the fit's own objective
  .pgFd <- function(fit, th) {
    obj <- function(par, val) {
      t2 <- th
      t2[par] <- val
      nlmixr2ObjGrad(fit, theta = t2)$objective
    }
    vapply(
      names(th),
      function(p) {
        x <- th[[p]]
        h <- 2e-3 * max(abs(x), 0.05)
        D <- function(h) (obj(p, x + h) - obj(p, x - h)) / (2 * h)
        (4 * D(h / 2) - D(h)) / 3
      },
      numeric(1)
    )
  }

  test_that("the analytic gradient treats penalty-constant subjects as constants", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(suppressWarnings(nlmixr2(
      .pgModel,
      nlmixr2data::theo_sd,
      "laplace",
      .pgCtl(maxOuterIterations = 0L)
    )))
    # subjects 1, 7 and 10 are penalty constants at the initial estimates
    expect_equal(fit$env$nPenalSubjGrad, 3L)
    g <- nlmixr2ObjGrad(fit, individual = TRUE)
    expect_equal(which(!is.finite(g$individual$OBJI)), c(1L, 7L, 10L))
    # those subjects contribute nothing to the gradient
    gc <- setdiff(names(g$individual), c("ID", "OBJI"))
    expect_true(all(unlist(g$individual[c(1L, 7L, 10L), gc]) == 0))
    # the gradient of the objective as evaluated
    th <- fit$theta[names(g$gradient)[names(g$gradient) %in% names(fit$theta)]]
    fd <- .pgFd(fit, th)
    expect_equal(unname(g$gradient[names(th)]), unname(fd), tolerance = 1e-5 * max(abs(fd)))
  })

  test_that("penalty-constant subjects are skipped in the differenced ll() Hessian blocks", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # a modeled alag() leaves out the 3rd-order block, so dH/dX is differenced (llHdiffFill)
    .lagModel <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; wtcl <- 0.3; tlag <- -1.5
        eta.cl ~ 0.3; eta.v ~ 0.1
        prop.sd <- 0.2
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        alag(depot) <- exp(tlag)
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(nlmixr2(
      .lagModel,
      nlmixr2data::theo_sd,
      "laplace",
      .pgCtl(maxOuterIterations = 0L)
    )))
    # counted only when the analytic gradient succeeded
    expect_gt(fit$env$nAnalyticGradDirect, 0L)
    expect_equal(fit$env$nPenalSubjGrad, 3L)
    g <- nlmixr2ObjGrad(fit)
    th <- fit$theta[names(g$gradient)[names(g$gradient) %in% names(fit$theta)]]
    fd <- .pgFd(fit, th)
    expect_equal(unname(g$gradient[names(th)]), unname(fd), tolerance = 1e-5 * max(abs(fd)))
  })

  test_that("the analytic gradient warns once when subjects are penalty constants", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the fit collects warnings and shows them with the fit; let the condition through
    .old <- options(nlmixr2.collectWarnings = FALSE)
    on.exit(options(.old), add = TRUE)
    .w <- character(0)
    suppressMessages(withCallingHandlers(
      nlmixr2(.pgModel, nlmixr2data::theo_sd, "laplace", .pgCtl(maxOuterIterations = 0L)),
      warning = function(w) {
        .w <<- c(.w, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ))
    expect_equal(sum(grepl("badSolveObjfAdj", .w, fixed = TRUE)), 1L)
  })

  test_that("fast = TRUE ends where fast = FALSE ends", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fFast <- suppressMessages(suppressWarnings(nlmixr2(
      .pgModel,
      nlmixr2data::theo_sd,
      "laplace",
      .pgCtl(TRUE)
    )))
    fFd <- suppressMessages(suppressWarnings(nlmixr2(
      .pgModel,
      nlmixr2data::theo_sd,
      "laplace",
      .pgCtl(FALSE)
    )))
    expect_lt(abs(fFast$objf - fFd$objf), 0.01)
  })

  test_that("a subject whose solve fails is a constant too, and the gradient stays analytic", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    d <- d[!(d$EVID == 0 & d$TIME == 0), ]
    # one long interval: only subject 5 needs more than maxsteps steps
    extra <- d[d$ID == 5 & d$EVID == 0, ][1, ]
    extra$TIME <- 3000
    extra$DV <- 0.3
    d <- rbind(d, extra)
    d <- d[order(d$ID, d$TIME, -d$EVID), ]
    m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; wtcl <- 0.3
        eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.6
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(nlmixr2(
      m,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        sigdig = 10,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(
          method = "liblsoda",
          cores = 1L,
          atol = 1e-10,
          rtol = 1e-10,
          maxsteps = 80L
        )
      )
    )))
    expect_equal(which(is.na(fit$etaObf$OBJI)), 5L)
    g <- nlmixr2ObjGrad(fit)
    expect_equal(fit$env$nPenalSubjGrad, 1L)
    th <- fit$theta[names(g$gradient)[names(g$gradient) %in% names(fit$theta)]]
    fd <- .pgFd(fit, th)
    expect_equal(unname(g$gradient[names(th)]), unname(fd), tolerance = 1e-5 * max(abs(fd)))
  })

  test_that("with the default zero rule no subject is a penalty constant", {
    skip_on_cran()
    skip_on_ci()
    # building the guarded model takes about 11 minutes (hours without rxode2 #step-derivatives), and a
    # cached legacy model may be reused for it: open until the model cache keys on propZero
    skip_if(!nzchar(Sys.getenv("NLMIXR2_SLOW_TESTS")), "set NLMIXR2_SLOW_TESTS to run")
    skip_if_not_installed("nlmixr2data")
    skip_if_not_installed("callr")
    # a fresh process and cache: the model cache does not tell the default zero rule from "legacy",
    # and the guarded model is slow to build, so no analytic gradient here
    res <- callr::r(
      function(model, ctl) {
        library(nlmixr2est)
        fit <- suppressMessages(suppressWarnings(nlmixr2(model, nlmixr2data::theo_sd, "laplace", ctl)))
        g <- nlmixr2ObjGrad(fit, individual = TRUE)
        list(OBJI = g$individual$OBJI, gradient = g$gradient)
      },
      args = list(model = .pgModel, ctl = .pgCtl(fast = FALSE, propZero = "focei", maxOuterIterations = 0L)),
      libpath = .libPaths(),
      env = c(callr::rcmd_safe_env(), R_USER_CACHE_DIR = tempfile("pgcache"))
    )
    expect_true(all(is.finite(res$OBJI)))
    expect_true(all(is.finite(res$gradient)))
  })
})
