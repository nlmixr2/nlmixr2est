nmTest({
  test_that("nlm censors a transformed endpoint on the transformed scale", {
    .solve <- utils::getFromNamespace("nlmSolveSwitch", "nlmixr2est")
    .free <- utils::getFromNamespace(".nlmFreeEnv", "nlmixr2est")
    .obj <- function(m, d, th) {
      on.exit(.free())
      suppressMessages(nlmObjectiveSetup(m, d, control = nlmControl(print = 0), scale = "natural"))
      as.numeric(.solve(th))
    }
    .ln <- function() {
      ini({
        t1 <- 3.3
        lnorm.sd <- 0.25
      })
      model({
        cp <- t1
        cp ~ lnorm(lnorm.sd)
      })
    }
    .d <- data.frame(
      id = c(1, 1, 1, 2, 2),
      time = c(1, 2, 3, 1, 2),
      dv = c(3.1, 2, 2, 3.6, 5),
      cens = c(0, 1, 1, 0, -1),
      limit = c(NA, NA, 0.5, NA, NA),
      evid = 0
    )
    .z <- function(x) (log(x) - log(3.3)) / 0.25
    .ref <- -sum(dlnorm(c(3.1, 3.6), log(3.3), 0.25, log = TRUE)) -
      pnorm(.z(2), log.p = TRUE) -
      log(pnorm(.z(2)) - pnorm(.z(0.5))) +
      pnorm(.z(0.5), lower.tail = FALSE, log.p = TRUE) -
      pnorm(.z(5), lower.tail = FALSE, log.p = TRUE)
    expect_equal(.obj(.ln, .d, c(3.3, 0.25)), .ref, tolerance = 1e-8)
  })
})
