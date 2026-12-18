nmTest({
  # A dose-time observation has f = 0, which lnorm / a fixed boxCox floors: with an additive variance on
  # the transformed scale the row is flat, so the sweep keeps the subject with its f seeds zeroed (#2094)
  .base <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.3
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .cases <- list(
    lnorm = function() suppressMessages(.base() |> model(cp ~ lnorm(add.sd))),
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- fix(0.5)))
    }
  )
  .hess <- function(mod, sweep, interaction) {
    .h <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.h)) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
      suppressMessages(suppressWarnings(nlmixr2(
        mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          sigdig = 8L,
          fast = TRUE,
          interaction = interaction,
          outerOpt = .probe,
          rxControl = rxode2::rxControl(
            method = "liblsoda",
            atol = 1e-11,
            rtol = 1e-11,
            atolSens = 1e-11,
            rtolSens = 1e-11
          )
        )
      )))
    })
    .h
  }
  for (.n in names(.cases)) {
    test_that(paste0("a floored ", .n, " row keeps its subject in the sweep Hessian"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
      .m <- .cases[[.n]]()
      for (.int in c(TRUE, FALSE)) {
        .sweep <- .hess(.m, TRUE, .int)
        .main <- .hess(.m, FALSE, .int)
        expect_true(is.matrix(.sweep) && all(is.finite(.sweep)))
        expect_equal(dim(.sweep), dim(.main))
        expect_lt(max(abs(.sweep - .main)) / max(abs(.main)), 1e-6)
      }
    })
  }
})
