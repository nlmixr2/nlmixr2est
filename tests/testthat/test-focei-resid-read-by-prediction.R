# A residual-error parameter that the prediction, f(), alag(), an ODE or an initial value also reads moves the
# predictions: the analytic gradient and covariance have to give it the derivative of a structural parameter
# (nlmixr2/nlmixr2est#2699).
nmTest({
  .data <- do.call(
    rbind,
    lapply(1:4, function(i) {
      t <- c(0.5, 1, 2, 4, 8, 12)
      cp <- 100 / 30 * exp(-exp(1 + c(-0.3, 0.1, 0.2, -0.1)[i]) / 30 * t)
      rbind(
        data.frame(ID = i, TIME = 0, DV = 0, AMT = 100, EVID = 1),
        data.frame(ID = i, TIME = t, DV = cp + c(1, 0.2, 1, 0.1, 0.9, 0.7), AMT = 0, EVID = 0)
      )
    })
  )
  .model <- function(sd) {
    # without the source reference, which still reads .(sd)
    utils::removeSource(eval(bquote(function() {
      ini({
        tcl <- 1
        tv <- 3.4
        eta.cl ~ 0.09
        add.sd <- .(sd)
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        f(central) <- exp(-0.05 * add.sd)
        cp <- central / v + 0.2 * add.sd
        cp ~ add(add.sd)
      })
    })))
  }
  .fit <- function(sd, ..., ui = .model(sd), outer = 0L, data = .data) {
    suppressMessages(suppressWarnings(nlmixr2(
      ui,
      data,
      "focei",
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        maxOuterIterations = outer,
        rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11),
        ...
      )
    )))
  }

  # one model per way of reading the residual parameter
  .reads <- function(..., sd = 0.7, ini = list()) {
    .lines <- as.call(c(
      as.name("{"),
      quote(cl <- exp(tcl + eta.cl)),
      quote(v <- exp(tv)),
      ...,
      quote(cp ~ add(add.sd))
    ))
    .iniB <- as.call(c(
      as.name("{"),
      quote(tcl <- 1),
      quote(tv <- 3.4),
      quote(eta.cl ~ 0.09),
      call("<-", quote(add.sd), sd),
      ini
    ))
    eval(call("function", NULL, call("{", call("ini", .iniB), call("model", .lines))))
  }
  .ode <- quote(d/dt(central) <- -cl / v * central)
  .cp <- quote(cp <- central / v)
  .obs <- quote(cp <- central / v + 0.2 * add.sd)
  .shapes <- list(
    "the prediction only" = function(sd) .reads(.ode, .obs, sd = sd),
    "alag()" = function(sd) .reads(.ode, quote(alag(central) <- 0.2 * add.sd), .cp, sd = sd),
    "the ODE" = function(sd) .reads(quote(d/dt(central) <- -cl / v * central * (1 + 0.2 * add.sd)), .cp, sd = sd),
    "the initial value" = function(sd) .reads(.ode, quote(central(0) <- 10 * add.sd), .cp, sd = sd),
    "the time of a switch" = function(sd) {
      .reads(quote(d/dt(central) <- -cl / v * central * (1 + 3 * (t >= 5 * add.sd))), .cp, sd = sd)
    },
    "an eta on it" = function(sd) {
      .reads(.ode, quote(cp <- central / v + 0.2 * (add.sd + eta.b)), sd = sd, ini = list(quote(eta.b ~ 0.04)))
    }
  )
  .gradCheck <- function(g, ref, adj, info) {
    expect_gt(attr(g, "nAnalyticGradDirect"), 0)
    if (adj) {
      expect_gt(attr(g, "nAdjSeeded"), 0)
    }
    expect_equal(g$gradient[names(ref)], ref, tolerance = 1e-3, info = info)
  }

  test_that("the analytic gradient of a residual parameter that the prediction reads equals differences", {
    skip_on_cran()
    h <- 1e-4
    .shapes[["the prediction and f()"]] <- .model
    for (nm in names(.shapes)) {
      .m <- .shapes[[nm]]
      fd <- (.fit(ui = .m(0.7 + h), fast = FALSE, covMethod = "")$objective -
        .fit(ui = .m(0.7 - h), fast = FALSE, covMethod = "")$objective) /
        (2 * h)
      for (adj in c(FALSE, TRUE)) {
        g <- nlmixr2ObjGrad(.fit(ui = .m(0.7), fast = TRUE, covMethod = "", adjointGrad = adj))
        # the adjoint declines a switch that moves with a parameter: the forward gradient serves it
        .gradCheck(g, c(add.sd = fd), adj && nm != "the time of a switch", paste(nm, "adjointGrad", adj))
      }
    }
  })

  test_that("with two endpoints, and with the parameter fixed", {
    skip_on_cran()
    h <- 1e-4
    .two <- function(sd) {
      utils::removeSource(eval(bquote(function() {
        ini({
          tcl <- 1
          tv <- 3.4
          eta.cl ~ 0.09
          add.sd <- .(sd)
          eff.sd <- 0.5
        })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          d/dt(central) <- -cl / v * central
          cp <- central / v
          eff <- 10 - cp + 0.3 * add.sd
          cp ~ add(add.sd)
          eff ~ add(eff.sd)
        })
      })))
    }
    .obs2 <- .data[.data$EVID == 0, ]
    .d2 <- rbind(
      cbind(.data, CMT = ifelse(.data$EVID == 1, "central", "cp")),
      cbind(transform(.obs2, DV = 10 - DV + rep(c(0.3, -0.2, 0.1), 8)), CMT = "eff")
    )
    .d2 <- .d2[order(.d2$ID, .d2$TIME, -.d2$EVID), ]
    fd <- (.fit(ui = .two(0.7 + h), fast = FALSE, covMethod = "", data = .d2)$objective -
      .fit(ui = .two(0.7 - h), fast = FALSE, covMethod = "", data = .d2)$objective) /
      (2 * h)
    .fixed <- function(tcl) {
      .u <- rxode2::rxode2(.reads(.ode, .obs, sd = quote(fix(0.7))))
      .u <- rxode2::rxUiDecompress(.u)
      .ini <- .u$iniDf
      .ini$est[.ini$name == "tcl"] <- tcl
      assign("iniDf", .ini, .u)
      .u
    }
    expect_identical(.foceiResidReadThetas(.fixed(1)), integer(0))
    fdFix <- (.fit(ui = .fixed(1 + h), fast = FALSE, covMethod = "")$objective -
      .fit(ui = .fixed(1 - h), fast = FALSE, covMethod = "")$objective) /
      (2 * h)
    for (adj in c(FALSE, TRUE)) {
      g <- nlmixr2ObjGrad(.fit(ui = .two(0.7), fast = TRUE, covMethod = "", adjointGrad = adj, data = .d2))
      .gradCheck(g, c(add.sd = fd), adj, paste("two endpoints, adjointGrad", adj))
      g <- nlmixr2ObjGrad(.fit(ui = .fixed(1), fast = TRUE, covMethod = "", adjointGrad = adj))
      .gradCheck(g, c(tcl = fdFix), adj, paste("fixed, adjointGrad", adj))
    }
  })

  test_that("with an eta on it the exact Hessian is still served", {
    skip_on_cran()
    out <- NULL
    probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(out)) {
        fn(par)
        gr(par)
        H <- control$hessian(par)
        h <- 1e-3
        E <- diag(h, length(par))
        f0 <- fn(par)
        d2 <- function(i, j) {
          if (i == j) {
            return((fn(par + E[, i]) - 2 * f0 + fn(par - E[, i])) / h^2)
          }
          (fn(par + E[, i] + E[, j]) -
            fn(par + E[, i] - E[, j]) -
            fn(par - E[, i] + E[, j]) +
            fn(par - E[, i] - E[, j])) /
            (4 * h^2)
        }
        i <- seq_along(par)
        out <<- list(H = H, fd = outer(i, i, Vectorize(d2)))
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .fit(ui = .shapes[["an eta on it"]](0.7), fast = TRUE, covMethod = "", outerOpt = probe, sigdig = 8, outer = 1L)
    expect_equal(out$H, out$fd, tolerance = 1e-5, ignore_attr = TRUE)
  })

  # occasion etas in a nonlinear prediction, which the variance reads: every scaled derivative is nonzero
  .iovData <- rxode2::rxWithSeed(1, {
    d <- expand.grid(k = 1:5, occ = 1:3, ID = 1:20)
    d$tpd <- c(1, 4, 8, 16, 30)[d$k]
    cl <- exp(1 + rxode2::rxnorm(n = 20, sd = 0.3)[d$ID] + rxode2::rxnorm(n = 60, sd = 0.22)[(d$ID - 1) * 3 + d$occ])
    p <- 100 / exp(3.4) * exp(-cl / exp(3.4) * d$tpd) + 0.06
    d$DV <- p + rxode2::rxnorm(n = 300, sd = 0.3) + p * rxode2::rxnorm(n = 300, sd = 0.15)
    d$TIME <- (d$occ - 1) * 40 + d$tpd
    d$AMT <- 0
    d$EVID <- 0
    d[order(d$ID, d$TIME), ]
  })
  .iovSe <- function(ui, est, data, tol) {
    .f <- function(ui, ...) {
      suppressMessages(suppressWarnings(nlmixr2(
        ui,
        data,
        est,
        do.call(
          paste0(est, "Control"),
          list(print = 0L, calcTables = FALSE, rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11), ...)
        )
      )))
    }
    opt <- .f(ui, covMethod = "")$finalUi
    an <- .f(opt, fast = TRUE, covMethod = "analytic", maxOuterIterations = 0L)
    num <- .f(opt, fast = FALSE, covMethod = "r", hessEps = 1e-4, maxOuterIterations = 0L)
    expect_equal(an$covMethod, "analytic (full)")
    n <- rownames(num$cov)
    expect_equal(sqrt(diag(an$cov))[n], sqrt(diag(num$cov))[n], tolerance = tol, info = est)
  }

  test_that("inter-occasion variability keeps the analytic covariance", {
    skip_on_cran()
    one <- function() {
      ini({
        tcl <- 1
        tv <- 3.4
        eta.cl ~ 0.09
        iov.cl ~ 0.05 | occ
        add.sd <- 0.3
        prop.sd <- 0.15
      })
      model({
        cl <- exp(tcl + eta.cl + iov.cl)
        v <- exp(tv)
        cp <- 100 / v * exp(-cl / v * tpd) + 0.2 * add.sd
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    for (est in c("focei", "foce")) {
      .iovSe(one, est, .iovData, 2e-3)
    }
  })

  test_that("censored rows count in the analytic covariance with inter-occasion variability", {
    skip_on_cran()
    one <- function() {
      ini({
        tcl <- 1
        tv <- 3.4
        eta.cl ~ 0.09
        iov.cl ~ 0.05 | occ
        add.sd <- 0.3
      })
      model({
        cl <- exp(tcl + eta.cl + iov.cl)
        v <- exp(tv)
        cp <- 100 / v * exp(-cl / v * tpd)
        cp ~ add(add.sd)
      })
    }
    d <- .iovData
    d$CENS <- as.integer(d$DV < 0.3)
    d$DV <- pmax(d$DV, 0.3)
    expect_gt(sum(d$CENS), 10)
    # without the censored terms the standard errors are off by 1e-2
    for (est in c("focei", "foce")) {
      .iovSe(one, est, d, 2e-3)
    }
  })

  test_that("and so do its analytic standard errors", {
    skip_on_cran()
    # at the optimum, where the information is positive definite
    opt <- .fit(0.7, fast = FALSE, covMethod = "", outer = 500L)$finalUi
    an <- .fit(0.7, fast = TRUE, covMethod = "analytic", ui = opt)
    num <- .fit(0.7, fast = FALSE, covMethod = "r", hessEps = 1e-4, ui = opt)
    expect_equal(an$covMethod, "analytic (full)")
    n <- intersect(rownames(an$cov), rownames(num$cov))
    expect_true("add.sd" %in% n)
    expect_equal(sqrt(diag(an$cov))[n], sqrt(diag(num$cov))[n], tolerance = 1e-2)
  })

  test_that("a residual parameter only a reporting line reads stays a residual one", {
    skip_on_cran()
    one <- function() {
      ini({
        tcl <- 1
        tv <- 3.4
        eta.cl ~ 0.09
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        cp <- central / v
        ratio <- cp / add.sd
        cp ~ add(add.sd)
      })
    }
    expect_identical(.foceiResidReadThetas(rxode2::rxode2(one)), integer(0))
    expect_identical(.foceiResidReadThetas(rxode2::rxode2(.model(0.7))), 3L)
  })
})
