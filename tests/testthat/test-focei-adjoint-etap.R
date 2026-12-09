nmTest({
  # adjointGrad = TRUE hands the inner solver the true d eta-hat / d theta (Almquist Eq. 48 warm start), not
  # a zero matrix flagged valid: the objective evaluated right after an adjoint gradient call equals the one
  # evaluated right after a forward gradient call at the same theta (with the zero matrix it carried the inner
  # solver's tolerance noise, a few 1e-5 here and 1e-3 on larger models).
  test_that("the objective after an adjoint gradient call equals the one after a forward gradient call", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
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
    set.seed(3)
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
            DV = pmax(.si$cp + stats::rnorm(nrow(.si), 0, 0.2), 1e-3)
          )
        )
      })
    )
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .seq <- function(adj) {
      .out <- NULL
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .x <- par
        .fs <- numeric()
        for (.k in 1:4) {
          fn(.x)
          gr(.x)
          .x <- .x * (1 + 2e-3 * .k)
          .fs <- c(.fs, fn(.x))
        }
        .out <<- .fs
        list(x = par, convergence = 0L, message = "probe")
      }
      .ctl <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        sigdig = 3,
        etaPolish = "none",
        # (the same inner tolerance on both routes: adjointGrad's own default is two orders tighter)
        trustFterm = 1e-7,
        trustMterm = 1e-7,
        outerOpt = .hook,
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(atol = 1e-6, rtol = 1e-6)
      )
      suppressMessages(suppressWarnings(try(nlmixr2(.mod, .d, "focei", .ctl), silent = TRUE)))
      .out
    }
    .a <- .seq(TRUE)
    .f <- .seq(FALSE)
    expect_length(.a, 4L)
    expect_true(all(is.finite(.a)))
    expect_lt(max(abs(.a - .f)), 1e-7)
  })
})
