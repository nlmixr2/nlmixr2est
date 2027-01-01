nmTest({
  test_that("nlmObjectiveSetup() has the gradient of a linCmt() lag and bioavailability", {
    .solve <- utils::getFromNamespace("nlmSolveSwitch", "nlmixr2est")
    .free <- utils::getFromNamespace(".nlmFreeEnv", "nlmixr2est")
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
    .d <- data.frame(id = 1, time = c(0, 1, 3, 8), dv = c(NA, 6, 8, 4), amt = c(300, 0, 0, 0), evid = c(1, 0, 0, 0))
    .th <- c(0.3, 1, 3, -1, 0.5, 0.3)
    on.exit(.free())
    suppressWarnings(suppressMessages(
      nlmObjectiveSetup(.m, .d, control = nlmControl(print = 0), gradient = TRUE, scale = "natural")
    ))
    .g <- as.numeric(attr(.solve(.th), "gradient"))
    .fd <- vapply(
      4:5,
      function(i) {
        .h <- replace(numeric(6), i, 1e-4)
        (as.numeric(.solve(.th + .h)) - as.numeric(.solve(.th - .h))) / 2e-4
      },
      numeric(1)
    )
    expect_true(all(abs(.fd) > 0.1))
    expect_equal(.g[4:5], .fd, tolerance = 1e-4)
  })
})
