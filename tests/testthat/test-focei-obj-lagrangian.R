nmTest({
  # options(nlmixr2est.objLagrangian = TRUE): each subject's objective is evaluated as the Lagrangian
  # l + pi - lambda' S at the computed mode (S the inner score there, lambda' H = d pi / d eta), which removes the
  # first-order error (d pi / d eta) delta of the log-determinant term that a mode eta* + delta carries.
  .mod <- function() {
    ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.2; prop.sd <- 0.1 })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .data <- function() {
    rxode2::rxWithSeed(3, {
      .n <- 12L
      .ev <- rxode2::et(rxode2::et(amt = 100, cmt = "depot"), c(0.5, 1, 2, 4, 8, 12, 24), cmt = "center")
      .s <- as.data.frame(suppressWarnings(suppressMessages(rxode2::rxSolve(
        .mod,
        .ev,
        nSub = .n,
        returnType = "data.frame"
      ))))
      .d <- do.call(
        rbind,
        lapply(seq_len(.n), function(i) {
          .si <- .s[.s$sim.id == i, ]
          rbind(
            data.frame(ID = i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_),
            data.frame(
              ID = i,
              TIME = .si$time,
              EVID = 0L,
              AMT = 0,
              CMT = "center",
              DV = pmax(.si$cp + rxode2::rxnorm(0, 0.2, nrow(.si)), 1e-3)
            )
          )
        })
      )
      .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    })
  }
  .ctl <- function(hook, adj, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      sigdig = 3,
      etaPolish = "none",
      outerOpt = hook,
      maxInnerIterations = 300L,
      trustFterm = 1e-12,
      trustMterm = 1e-12,
      ...,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    )
  }
  # the perturbation check: eta-hat = eta* + delta for a known delta; the plain value errs like |delta|, the corrected like delta^2
  .probe <- function(.adj, ...) {
    .res <- NULL
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      fn(par)
      gr(par)
      fn(par)
      .out <- NULL
      .ids <- c(1L, 4L, 9L)
      .p0s <- lapply(.ids, function(.id) .foceiLagProbe(numeric(0), .id, 0L))
      # every direction drawn before any probe: a probe's solve reseeds the engine
      .ne <- length(.p0s[[1]]$eta)
      .dirs <- rxode2::rxWithSeed(1, matrix(rxode2::rxnorm(0, 1, .ne * 2L * length(.ids)), nrow = .ne))
      .k <- 0L
      for (.i in seq_along(.ids)) {
        .st <- .p0s[[.i]]$eta
        for (.d in c(1e-3, 1e-4)) {
          .k <- .k + 1L
          .dir <- .dirs[, .k] / sqrt(sum(.dirs[, .k]^2))
          .e <- .st + .d * .dir
          .pl <- .foceiLagProbe(.e, .ids[.i], 0L)$obj - .p0s[[.i]]$obj
          .lg <- .foceiLagProbe(.e, .ids[.i], 1L)$obj - .p0s[[.i]]$obj
          .out <- rbind(.out, c(.d, .pl, .lg))
        }
      }
      .res <<- .out
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.objLagrangian = TRUE))
    suppressMessages(suppressWarnings(try(nlmixr2(.mod, .data(), "focei", .ctl(.hook, .adj, ...)), silent = TRUE)))
    .res
  }
  # the perturbation check: eta-hat = eta* + delta for a known delta; the plain value errs like |delta|, the corrected like delta^2
  for (.cfg in list(
    list("FOCEI forward", FALSE, list()),
    list("FOCEI adjoint", TRUE, list()),
    list("FOCE forward", FALSE, list(interaction = FALSE, foce = "nonmem"))
  )) {
    test_that(paste0("the Lagrangian objective removes the first-order mode error (", .cfg[[1]], ")"), {
      skip_on_cran()
      if (.cfg[[2]]) {
        skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
      }
      .res <- do.call(.probe, c(list(.cfg[[2]]), .cfg[[3]]))
      expect_false(is.null(.res))
      # the plain error is first order (about 1e-4 at delta 1e-4); the corrected one is second order (about 1e-6)
      expect_lt(median(abs(.res[.res[, 1] == 1e-4, 3])), 0.1 * median(abs(.res[.res[, 1] == 1e-4, 2])))
      if (length(.cfg[[3]]) == 0L) {
        # FOCEI: second order already at 1e-3 (FOCE's own delta^2 term is larger there)
        expect_lt(median(abs(.res[.res[, 1] == 1e-3, 3])), 0.5 * median(abs(.res[.res[, 1] == 1e-3, 2])))
      }
    })
  }
  # the full Laplacian method (est = "laplace", ll() endpoint) on the adjoint route
  test_that("the Lagrangian objective removes the first-order mode error (Laplace adjoint)", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .lmod <- function() {
      ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; eta.cl ~ 0.1; eta.v ~ 0.08; lsd <- log(0.2) })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ll(err) ~ -0.5 * log(2 * pi) - lsd - 0.5 * ((DV - cp) / exp(lsd))^2
      })
    }
    .res <- NULL
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      fn(par)
      gr(par)
      fn(par)
      .out <- NULL
      for (.id in c(1L, 4L, 9L)) {
        .p0 <- .foceiLagProbe(numeric(0), .id, 0L)
        .st <- .p0$eta
        .dir <- rxode2::rxWithSeed(.id, rxode2::rxnorm(n = length(.st)))
        .dir <- .dir / sqrt(sum(.dir^2))
        .e <- .st + 1e-6 * .dir # this data's inner Hessian is large (~5e3): delta^2 H is below the first-order term only for delta <= 1e-5
        .out <- rbind(
          .out,
          c(
            .foceiLagProbe(.e, .id, 0L)$obj - .p0$obj,
            .foceiLagProbe(.e, .id, 1L)$obj - .p0$obj
          )
        )
      }
      .res <<- .out
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.objLagrangian = TRUE))
    .c <- laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = TRUE,
      sigdig = 9,
      outerOpt = .hook,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    )
    suppressMessages(suppressWarnings(try(nlmixr2(.lmod, .data(), "laplace", .c), silent = TRUE)))
    expect_false(is.null(.res))
    expect_lt(median(abs(.res[, 2])), 0.1 * median(abs(.res[, 1])))
  })
  # a multiplier belongs to the point of its gradient call: where log det H is more than a factor e away from there (here
  # a point 1.5 off the mode in every eta) the objective leaves the correction out and is the plain one
  test_that("the Lagrangian objective does not correct with the multiplier of another point", {
    skip_on_cran()
    .res <- NULL
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      gr(par) # the first gradient call takes log det H from the evaluation before it
      fn(par)
      .out <- NULL
      for (.id in c(4L, 9L)) {
        .p0 <- .foceiLagProbe(numeric(0), .id, 0L)
        .e <- .p0$eta + c(1.5, -1.5)[seq_along(.p0$eta)]
        .out <- rbind(
          .out,
          c(
            .foceiLagProbe(.e, .id, 0L)$obj - .p0$obj,
            .foceiLagProbe(.e, .id, 1L)$obj - .p0$obj
          )
        )
      }
      .res <<- .out
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.objLagrangian = TRUE))
    suppressMessages(suppressWarnings(try(nlmixr2(.mod, .data(), "focei", .ctl(.hook, FALSE)), silent = TRUE)))
    expect_false(is.null(.res))
    expect_true(all(is.finite(.res)))
    expect_equal(.res[, 2], .res[, 1])
  })
  # the full Laplacian method (est = "laplace", ll() endpoint) on the adjoint route
  test_that("the Lagrangian objective removes the first-order mode error (Laplace adjoint)", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .lmod <- function() {
      ini({ tka <- 0.3; tcl <- -1; tv <- 1.5; eta.cl ~ 0.1; eta.v ~ 0.08; lsd <- log(0.2) })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ll(err) ~ -0.5 * log(2 * pi) - lsd - 0.5 * ((DV - cp) / exp(lsd))^2
      })
    }
    .res <- NULL
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      fn(par)
      gr(par)
      fn(par)
      set.seed(1)
      .out <- NULL
      for (.id in c(1L, 4L, 9L)) {
        .p0 <- .foceiLagProbe(numeric(0), .id, 0L)
        .st <- .p0$eta
        .dir <- rnorm(length(.st))
        .dir <- .dir / sqrt(sum(.dir^2))
        # this data's inner Hessian is large (~5e3): delta^2 H is below the first-order term only for delta <= 1e-5
        .e <- .st + 1e-6 * .dir
        .out <- rbind(.out, c(.foceiLagProbe(.e, .id, 0L)$obj - .p0$obj, .foceiLagProbe(.e, .id, 1L)$obj - .p0$obj))
      }
      .res <<- .out
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.objLagrangian = TRUE))
    .rx <- rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    .c <- laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = TRUE,
      sigdig = 9,
      outerOpt = .hook,
      maxInnerIterations = 300L,
      rxControl = .rx
    )
    suppressMessages(suppressWarnings(try(nlmixr2(.lmod, .data(), "laplace", .c), silent = TRUE)))
    expect_false(is.null(.res))
    expect_lt(median(abs(.res[, 2])), 0.1 * median(abs(.res[, 1])))
  })
  # the default: on for the adjoint route, off where the exact-Hessian eta polish makes the modes exact (bit-identical to FALSE)
  test_that("objLagrangian default: on for the adjoint route, plain with the forward polish", {
    skip_on_cran()
    .fit <- function(opt, adj) {
      withr::local_options(list(nlmixr2est.objLagrangian = opt))
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .f <- numeric()
        .x <- par
        fn(.x)
        gr(.x)
        for (.k in 1:3) {
          .x <- .x * (1 + 2e-3 * .k)
          .f <- c(.f, fn(.x))
          gr(.x)
        }
        .out <<- .f
        list(x = par, convergence = 0L, message = "probe")
      }
      .out <- NULL
      .c <- if (adj) {
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          adjointGrad = TRUE,
          sigdig = 3,
          outerOpt = .hook,
          maxInnerIterations = 300L
        )
      } else {
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          sigdig = 3,
          outerOpt = .hook,
          maxInnerIterations = 300L
        )
      }
      suppressMessages(suppressWarnings(try(nlmixr2(.mod, .data(), "focei", .c), silent = TRUE)))
      .out
    }
    .a0 <- .fit(NULL, FALSE)
    .a1 <- .fit(FALSE, FALSE)
    expect_identical(.a0, .a1) # forward route, default etaPolish: the option unset is the plain objective
    if (.foceiAdjointRxOk()) {
      .b0 <- .fit(NULL, TRUE)
      .b1 <- .fit(TRUE, TRUE)
      .b2 <- .fit(FALSE, TRUE)
      expect_identical(.b0, .b1) # adjoint route: unset = on
      expect_gt(max(abs(.b0 - .b2)), 0) # and it is not the plain objective
    }
  })
  # a gradient-only (nlminb) fit with the correction reaches the objective of the fit at a 100x tighter inner tolerance
  test_that("a gradient-only fit with the Lagrangian objective ends where the tight-tolerance fit ends", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .fit <- function(lag, tol = NULL) {
      withr::local_options(list(nlmixr2est.objLagrangian = lag))
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        control$hessian <- NULL
        .nlminb(par, fn, gr, lower, upper, control)
      }
      .c <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        sigdig = 3,
        outerOpt = .hook,
        maxInnerIterations = 300L,
        trustFterm = tol,
        trustMterm = tol
      )
      suppressMessages(suppressWarnings(nlmixr2(.mod, .data(), "focei", .c)))$objf
    }
    .b <- .fit(TRUE)
    .c <- .fit(FALSE, 1e-7)
    expect_lt(.b - .c, 0.01)
  })
})
