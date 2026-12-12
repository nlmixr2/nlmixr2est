nmTest({
  m <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  # The Lagrangian's eta-stationarity term: the inner mode is solved to a tolerance
  # (n1qn1 epsilon), so the gradient must not carry it.  Without the term the mu-theta
  # rows moved ~2e-3 between the default and a converged inner mode.
  test_that("forward ll() fast gradient does not carry the inner tolerance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- function(eps) {
      suppressMessages(nlmixr2(
        m,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          fast = TRUE,
          maxOuterIterations = 0L,
          epsilon = eps,
          rxControl = rxode2::rxControl(
            atol = 1e-11,
            rtol = 1e-11,
            atolSens = 1e-11,
            rtolSens = 1e-11,
            method = "dop853"
          )
        )
      ))
    }
    fL <- .fit(1e-3)
    fT <- .fit(1e-12)
    th <- fL$theta * 1.02
    om <- fL$omega * 1.1
    gL <- nlmixr2ObjGrad(fL, theta = th, omega = om, individual = TRUE)
    gT <- nlmixr2ObjGrad(fT, theta = th, omega = om, individual = TRUE)
    expect_gt(attr(gL, "nAnalyticGradDirect"), 0L)
    # row by row: a pooled tolerance is dominated by the largest rows
    for (.n in names(gT$gradient)) {
      expect_equal(gL$gradient[[.n]], gT$gradient[[.n]], tolerance = 2e-5, label = .n)
    }
    # the per-subject split carries the term too
    .n <- names(gT$gradient)
    expect_equal(
      as.matrix(gL$individual[, .n]),
      as.matrix(gT$individual[, .n]),
      tolerance = 1e-4
    )
  })
  # dH/dX of the exact Laplace objective comes from the 3rd-order block d3 ll/(deta deta ddir)
  # of the outer model, including the covariate-reuse direction (wcl), a theta without an
  # eta (tka) and the omega rows.  Compared with central differences of the objective.
  mCov <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      wcl <- 0.01
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + wcl * WT + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  .fitTight <- function(model, ...) {
    suppressMessages(suppressWarnings(nlmixr2(
      model,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        maxOuterIterations = 0L,
        calcTables = FALSE,
        epsilon = 1e-12,
        rxControl = rxode2::rxControl(
          atol = 1e-12,
          rtol = 1e-12,
          atolSens = 1e-12,
          rtolSens = 1e-12,
          method = "dop853"
        ),
        ...
      )
    )))
  }
  .fdCheck <- function(f, pars, tol) {
    th <- f$theta
    th[] <- th * 1.02
    om <- f$omega * 1.1
    g <- nlmixr2ObjGrad(f, theta = th, omega = om)
    expect_gt(attr(g, "nAnalyticGradDirect"), 0L)
    for (p in pars) {
      h <- 1e-3 * max(abs(th[[p]]), 1)
      tp <- th
      tm <- th
      tp[[p]] <- tp[[p]] + h
      tm[[p]] <- tm[[p]] - h
      fd <- (nlmixr2ObjGrad(f, theta = tp, omega = om)$objective -
        nlmixr2ObjGrad(f, theta = tm, omega = om)$objective) /
        (2 * h)
      expect_equal(g$gradient[[p]], fd, tolerance = tol, info = p)
    }
  }
  test_that("forward ll() fast gradient is exact in dH/dX (covariate reuse, theta without eta)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fdCheck(.fitTight(mCov), c("tka", "tcl", "tv", "wcl", "add.sd"), 1e-4)
  })
  mFmod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      tf <- 1
      eta.f ~ 0.1
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  .outer <- function(model) {
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(model))
    assign("control", foceiControl(fast = TRUE), envir = ui)
    suppressMessages(rxUiGet.foceiOuter(list(ui)))
  }
  test_that("the ll() outer model carries the 3rd-order eta block, except with an eta in a dosing modifier", {
    skip_on_cran()
    o <- .outer(mCov)
    expect_false(is.null(o))
    # the chain-rule layout: the outer model carries the third-order eta block as x_abc states of the arguments u
    expect_false(is.null(o$cols$lap))
    .u3 <- o$cols$lap$U3
    expect_gt(sum(nzchar(.u3)), 0L)
    expect_true(all(.u3[nzchar(.u3)] %in% rxode2::rxModelVars(o$augMod)$lhs))
    expect_true(any(grepl("^rx_u[0-9]+f3_ETA_1__ETA_1__", .u3)))
    # an eta in f(): no 3rd-order dose jumps, dH/dX stays a difference of the 2nd-order block
    o <- .outer(mFmod)
    expect_false(is.null(o))
    expect_null(o$cols$f3)
    expect_null(o$cols$i3)
    expect_true(is.null(o$cols$lap) || !any(nzchar(o$cols$lap$U3)))
  })
  test_that("an eta in a dosing modifier keeps an analytic gradient (dH/dX differenced)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fdCheck(.fitTight(mFmod), c("tka", "tcl", "tv", "tf", "add.sd"), 1e-3)
  })
  # an eta in an initial value: the third-order eta block is carried as well, dH/dX exact
  mIc <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      tc0 <- log(0.5)
      eta.cl ~ 0.3
      eta.c0 ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      center(0) <- exp(tc0 + eta.c0)
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  test_that("an eta in an initial value keeps the third-order block and an exact gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    o <- .outer(mIc)
    expect_false(is.null(o))
    expect_gt(sum(nzchar(o$cols$lap$U3)), 0L)
    .fdCheck(.fitTight(mIc), c("tka", "tcl", "tv", "tc0", "add.sd"), 1e-4)
  })
})
