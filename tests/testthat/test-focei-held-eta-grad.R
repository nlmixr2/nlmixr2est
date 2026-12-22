# With maxInnerIterations = 0 the objective is evaluated at the etas given, not at their modes, so its gradient has no
# d eta-hat / d theta term.  The analytic gradient assumes the modes (-2 here, against -2.5 for the objective).
nmTest({
  test_that("an outer search with held etas gets the gradient of the objective (fast = TRUE)", {
    .m <- function() {
      ini({
        b <- 1
        add.sd <- fix(1)
        eta.b ~ 1
      })
      model({
        d / dt(x) <- b + eta.b - x
        x ~ add(add.sd)
      })
    }
    .d <- data.frame(ID = 1, TIME = log(2), DV = 3, AMT = 0, EVID = 0)
    .st <- new.env()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .st$g <- gr(par)
      .st$fd <- vapply(
        seq_along(par),
        function(i) {
          .e <- replace(numeric(length(par)), i, 1e-4)
          (fn(par + .e) - fn(par - .e)) / 2e-4
        },
        1
      )
      list(x = par, convergence = 0L, message = "hook")
    }
    suppressMessages(suppressWarnings(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        sigdig = 10,
        maxInnerIterations = 0L,
        etaMat = matrix(0, 1, 1),
        outerOpt = .hook,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = 1L)
      )
    )))
    expect_equal(.st$g, .st$fd, tolerance = 1e-3)
  })
})
