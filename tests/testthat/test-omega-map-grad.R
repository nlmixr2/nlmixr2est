# The outer gradient reads Omega^-1 and its derivatives from the closed-form omega map only
# (src/omegaMap.cpp): a zero inside a block, an IOV block (BLOCK SAME) and many etas take the
# analytic gradient, equal to central differences of the objective.
nmTest({
  .omCtl <- function(fast) {
    foceiControl(
      print = 0L,
      covMethod = "",
      fast = fast,
      sigdig = 10,
      maxOuterIterations = 0L,
      maxInnerIterations = 500L,
      calcTables = FALSE,
      rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, cores = 1L)
    )
  }
  .omMod <- function(omega, iov = FALSE) {
    .eta <- if (iov) "eta.cl ~ 0.2; eta.v ~ 0.1; iov.cl + iov.v ~ c(0.05, 0.01, 0.05) | occ" else omega
    .cl <- if (iov) "tcl + eta.cl + iov.cl" else "tcl + eta.cl"
    .v <- if (iov) "tv + eta.v + iov.v" else "tv + eta.v"
    .ka <- if (iov) "tka" else "tka + eta.ka"
    eval(parse(
      text = sprintf(
        "function() {
        ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; %s })
        model({
          ka <- exp(%s); cl <- exp(%s); v <- exp(%s)
          d/dt(depot) <- -ka*depot; d/dt(center) <- ka*depot - cl/v*center
          cp <- center/v; cp ~ add(add.sd)
        })
      }",
        .eta,
        .ka,
        .cl,
        .v
      )
    ))
  }

  test_that("a zero inside an omega block takes the analytic gradient (central differences)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    mod <- .omMod("eta.ka + eta.cl + eta.v ~ c(0.4, 0.01, 0.2, 0, 0.01, 0.1)")
    fit <- suppressWarnings(suppressMessages(nlmixr2(mod, nlmixr2data::theo_sd, "focei", .omCtl(TRUE))))
    expect_gt(fit$env$nAnalyticGradDirect, 0L)
    expect_identical(fit$env$omegaGradFast, 1L)
    g <- nlmixr2ObjGrad(fit)$gradient
    om <- fit$omega
    # the zero element and one variance: the others follow the same code
    for (nm in c("(eta.ka,eta.v)", "eta.cl")) {
      ij <- if (nm == "eta.cl") c(2L, 2L) else c(3L, 1L)
      h <- 1e-4
      obj <- function(s) {
        o <- om
        o[ij[1], ij[2]] <- o[ij[2], ij[1]] <- om[ij[1], ij[2]] + s
        nlmixr2ObjGrad(fit, omega = o)$objective
      }
      expect_equal(unname(g[nm]), (obj(h) - obj(-h)) / (2 * h), tolerance = 1e-5)
    }
  })

  test_that("an IOV block (BLOCK SAME) takes the analytic gradient (central differences)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- .iovFitData()
    mod <- .omMod(iov = TRUE)
    fit <- suppressWarnings(suppressMessages(nlmixr2(mod, d, "focei", .omCtl(TRUE))))
    expect_gt(fit$env$nAnalyticGradDirect, 0L)
    expect_identical(fit$env$omegaGradFast, 1L)
    g <- nlmixr2est:::.foceiGradDirect(fit)
    k <- paste0("om.chol.", 3:5)
    # the occasion block rides on three estimation-scale parameters: d(element) / d(chol) numerically
    blk <- function(c12) matrix(c(0.05, c12, c12, 0.05), 2L)
    th <- function(m) rxode2::rxSymInvCholCreate(mat = m, diag.xform = "sqrt")$theta
    h <- 1e-7
    jac <- (th(blk(0.01 + h)) - th(blk(0.01 - h))) / (2 * h)
    obj <- function(c12) {
      u <- rxode2::ini(fit$finalUi, iov.cl + iov.v ~ c(0.05, c12, 0.05) | occ)
      suppressWarnings(suppressMessages(nlmixr2(u, d, "focei", .omCtl(FALSE))))$objf
    }
    fd <- (obj(0.01 + 3e-4) - obj(0.01 - 3e-4)) / 6e-4
    expect_equal(sum(jac * g[k]), fd, tolerance = 1e-4)
  })

  # 3 identifiable etas plus (n - 3) nuisance etas on ka/cl/v, with a WT slope on cl
  .omMany <- function(n) {
    ex <- if (n > 3) paste0("eta.x", seq_len(n - 3)) else character()
    tgt <- c("ka", "cl", "v")
    sm <- function(t) {
      k <- ex[(seq_along(ex) - 1) %% 3 + 1 == match(t, tgt)]
      paste0(t, " <- ", t, "B", if (length(k)) paste0(" * exp(", paste(k, collapse = " + "), ")"))
    }
    eval(parse(
      text = sprintf(
        "function() {
        ini({ tka <- 0.2; tcl <- 1.2; tv <- 3.2; wtcl <- 0.1; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
          %s add.sd <- 0.9 })
        model({
          kaB <- exp(tka + eta.ka); clB <- exp(tcl + wtcl*(WT-70)/70 + eta.cl); vB <- exp(tv + eta.v)
          %s; %s; %s
          d/dt(depot) <- -ka*depot; d/dt(center) <- ka*depot - cl/v*center
          cp <- center/v; cp ~ add(add.sd)
        })
      }",
        paste(vapply(ex, function(e) paste0(e, " ~ 0.05\n"), ""), collapse = " "),
        sm("ka"),
        sm("cl"),
        sm("v")
      )
    ))
  }

  test_that("the analytic gradient and covariance with 3 and 8 etas match differences of the objective", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    for (n in c(3L, 8L)) {
      fit <- suppressWarnings(suppressMessages(nlmixr2(.omMany(n), d, "focei", .omCtl(TRUE))))
      expect_gt(fit$env$nAnalyticGradDirect, 0L)
      g <- nlmixr2est:::.foceiGradDirect(fit)
      om <- fit$omega
      nm <- rownames(om)
      for (i in seq_len(n)) {
        h <- 1e-4
        obj <- function(s) {
          o <- om
          o[i, i] <- om[i, i] + s
          nlmixr2ObjGrad(fit, omega = o)$objective
        }
        expect_equal(unname(nlmixr2ObjGrad(fit)$gradient[nm[i]]), (obj(h) - obj(-h)) / (2 * h), tolerance = 1e-5)
      }
      # at the optimum the analytic covariance is the inverse Hessian that covMethod = "r" differences
      cv <- function(m) {
        ctl <- .omCtl(TRUE)
        ctl$covMethod <- m
        ctl$maxOuterIterations <- 500L
        .f <- suppressWarnings(suppressMessages(nlmixr2(.omMany(n), d, "focei", ctl)))
        .f$cov[seq_len(5L), seq_len(5L)]
      }
      expect_equal(cv("analytic"), cv("r"), tolerance = 0.05)
    }
  })
})
