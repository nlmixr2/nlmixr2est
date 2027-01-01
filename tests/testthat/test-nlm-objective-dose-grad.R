nmTest({
  .d <- data.frame(id = 1, time = c(0, 1, 3, 8), dv = c(NA, 6, 8, 4), amt = c(300, 0, 0, 0), evid = c(1, 0, 0, 0))

  # the gradient of nlmObjectiveSetup() and the central differences of its objective
  .grads <- function(m, th, control = nlmControl(print = 0)) {
    on.exit(.nlmFreeEnv())
    suppressWarnings(suppressMessages(
      nlmObjectiveSetup(m, .d, control = control, gradient = TRUE, scale = "natural")
    ))
    list(
      g = as.numeric(attr(nlmSolveSwitch(th), "gradient")),
      fd = vapply(
        seq_along(th),
        function(i) {
          .h <- replace(numeric(length(th)), i, 1e-4)
          (as.numeric(nlmSolveSwitch(th + .h)) - as.numeric(nlmSolveSwitch(th - .h))) / 2e-4
        },
        numeric(1)
      )
    )
  }

  test_that("nlmObjectiveSetup() has the gradient of a linCmt() lag and bioavailability", {
    .m <- function() {
      ini({
        tka <- 0.3
        tcl <- 1
        tv <- 3
        tlag <- -1
        tf <- 0.5
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        cp <- linCmt()
        alag(depot) <- exp(tlag)
        f(depot) <- expit(tf)
        cp ~ add(add.sd)
      })
    }
    # the control's solveType does not matter: the gradient is asked for
    for (.type in c("grad", "fun")) {
      .r <- .grads(.m, c(0.3, 1, 3, -1, 0.5, 0.3), nlmControl(print = 0, solveType = .type))
      expect_true(all(abs(.r$fd) > 0.1))
      expect_equal(.r$g[4:5], .r$fd[4:5], tolerance = 1e-4)
    }
  })

  test_that("nlmObjectiveSetup() has the gradient of a model with linCmt() and ODEs", {
    .m <- function() {
      ini({
        tka <- 0.3
        tcl <- 1
        tv <- 3
        tlag <- -1
        tke <- -1
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        cp <- linCmt()
        alag(depot) <- exp(tlag)
        d/dt(eff) <- exp(tke) * (cp - eff)
        e2 <- cp + 0.5 * eff
        e2 ~ add(add.sd)
      })
    }
    .r <- .grads(.m, c(0.3, 1, 3, -1, -1, 0.3))
    expect_true(all(abs(.r$fd) > 0.1))
    expect_equal(.r$g, .r$fd, tolerance = 1e-4)
  })
})
