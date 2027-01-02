nmTest({
  # The first point an optimizer sees: the exact outer Hessian against central differences of the gradient
  .hessProbe <- function(model, ctl, h = 1e-4) {
    .out <- NULL
    .opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.out)) {
        fn(par)
        gr(par)
        .hh <- control$hessian(par)
        .fd <- vapply(
          seq_along(par),
          function(j) {
            .e <- numeric(length(par))
            .e[j] <- h * max(1, abs(par[j]))
            fn(par + .e)
            .gp <- gr(par + .e)
            fn(par - .e)
            .gm <- gr(par - .e)
            (.gp - .gm) / (2 * .e[j])
          },
          numeric(length(par))
        )
        .out <<- list(H = .hh, FD = .fd)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .fit <- withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      suppressMessages(suppressWarnings(nlmixr2(
        model,
        nlmixr2data::theo_sd,
        "focei",
        do.call(
          foceiControl,
          c(
            list(
              print = 0L,
              calcTables = FALSE,
              covMethod = "",
              sigdig = 8L,
              fast = TRUE,
              outerOpt = .opt,
              rxControl = rxode2::rxControl(
                method = "liblsoda",
                atol = 1e-11,
                rtol = 1e-11,
                atolSens = 1e-11,
                rtolSens = 1e-11
              )
            ),
            ctl
          )
        )
      )))
    })
    # the Hessian the optimizer read came from the one-sweep route (fit$env$nHessSweep), not the full-grid one
    c(.out, list(nSweep = .fit$env$nHessSweep))
  }
  .addFixed <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- fix(0.7)
      prop.sd <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .propFixed <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      prop.sd <- fix(0.1)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .relErr <- function(r) max(abs(r$H - r$FD)) / max(abs(r$FD))
  .skipSweep <- function() {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
  }

  # (by default a fixed residual error is written into the model as a number, which is what runs here; with
  # literalFixRes = FALSE the first gradient fails, with and without the sweep)
  for (.fx in c("add", "prop")) {
    local({
      .f <- .fx
      test_that(paste0("a fixed (literal) ", .f, " residual error leaves the sweep Hessian exact"), {
        .skipSweep()
        one <- if (.f == "add") .addFixed else .propFixed
        .r <- .hessProbe(one, list(adjointGrad = TRUE, etaPolish = "none"))
        expect_gt(.r$nSweep, 0L)
        expect_equal(dim(.r$H), c(6L, 6L))
        expect_lt(.relErr(.r), 1e-3)
      })
    })
  }

  test_that("the sweep Hessian of a bolus model with an estimated bioavailability keeps the dose-jump derivative", {
    .skipSweep()
    # rxode2 before PR 2671 prunes the first-order rows of a theta that only moves the dose (f(depot) of tf), so
    # the forward gradient and the Hessian of such a model are wrong in rxode2, not in the sweep
    skip_if_not(
      any(grepl(".rxSensEventParams(", deparse(rxode2::.rxSens), fixed = TRUE)),
      "the installed rxode2 prunes the first-order rows of a theta that only moves a dose (rxode2 PR 2671)"
    )
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- 0.5
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        f(depot) <- 1 / (1 + exp(-tf))
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    # (the separate sweep once solved under another model's event sensitivities: the tf entry was 39.7, not 261.2)
    .r <- .hessProbe(one, list(adjointGrad = TRUE, etaPolish = "none"))
    expect_gt(.r$nSweep, 0L)
    expect_equal(dim(.r$H), c(8L, 8L))
    expect_lt(.relErr(.r), 1e-3)
  })

  test_that("FOCE (frozen variance, no polishing): the gradient and the Hessian are taken at the same etas", {
    .skipSweep()
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .r <- .hessProbe(one, list(interaction = FALSE, foce = "nonmem", adjointGrad = TRUE, etaPolish = "none"))
    expect_gt(.r$nSweep, 0L)
    expect_lt(.relErr(.r), 1e-3)
  })
})
