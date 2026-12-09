nmTest({
  # calc.2LL() must score the residual SD the way the kernel fitted it:
  # combined2 (the default) adds the components in quadrature, combined1 adds
  # them.  Checked against a closed-form one-eta reference (as for #903).
  .dose <- 320
  .v <- 70
  .times <- c(0.5, 1, 2, 4, 7, 12, 24)
  .testSeed(11)
  .eta <- rnorm(12, 0, 0.3)
  .d <- do.call(
    rbind,
    lapply(1:12, function(i) {
      .f <- .dose / .v * exp(-exp(log(4) + .eta[i]) / .v * .times)
      rbind(
        data.frame(ID = i, TIME = 0, DV = NA_real_, AMT = .dose, EVID = 1),
        data.frame(
          ID = i,
          TIME = .times,
          DV = .f + rnorm(length(.times), 0, sqrt(0.2^2 + 0.1^2 * .f^2)),
          AMT = 0,
          EVID = 0
        )
      )
    })
  )
  .obs <- .d[.d$EVID == 0, ]
  .mod <- function() {
    ini({
      tcl <- log(4)
      eta.cl ~ 0.09
      add.sd <- 0.3
      prop.sd <- 0.1
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- 70
      linCmt() ~ add(add.sd) + prop(prop.sd)
    })
  }
  # -2 log marginal likelihood, integrating the single eta numerically
  .ref <- function(tcl, om, sd) {
    -2 *
      sum(vapply(
        unique(.obs$ID),
        function(i) {
          .o <- .obs[.obs$ID == i, ]
          .lg <- function(e) {
            .f <- .dose / .v * exp(-exp(tcl + e) / .v * .o$TIME)
            sum(stats::dnorm(.o$DV, .f, sd(.f), log = TRUE)) + stats::dnorm(e, 0, sqrt(om), log = TRUE)
          }
          .m <- stats::optimize(.lg, c(-2, 2), maximum = TRUE)$objective
          .m +
            log(
              stats::integrate(
                function(e) exp(vapply(e, .lg, numeric(1)) - .m),
                -8 * sqrt(om),
                8 * sqrt(om),
                rel.tol = 1e-10,
                subdivisions = 2000L
              )$value
            )
        },
        numeric(1)
      ))
  }

  for (.form in c("combined2", "combined1")) {
    test_that(paste("saem calc.2LL scores a", .form, "error as the kernel fits it"), {
      .f <- suppressMessages(nlmixr2(
        .mod,
        .d,
        est = "saem",
        control = saemControl(nBurn = 60, nEm = 60, seed = 1, print = 0L, calcTables = FALSE, addProp = .form)
      ))
      expect_equal(attr(.f$saem, "saem.cfg")$addProp, if (.form == "combined2") 2 else 1)
      .a <- .f$theta[["add.sd"]]
      .b <- .f$theta[["prop.sd"]]
      .sd2 <- function(f) sqrt(.a^2 + .b^2 * f^2)
      .sd1 <- function(f) .a + .b * f
      .want <- .ref(.f$theta[["tcl"]], .f$omega[1, 1], if (.form == "combined2") .sd2 else .sd1)
      .other <- .ref(.f$theta[["tcl"]], .f$omega[1, 1], if (.form == "combined2") .sd1 else .sd2)
      .got <- suppressMessages(calc.2LL(.f$saem, nnodes.gq = 25, nsd.gq = 5, .f$phiM))
      expect_equal(.got, .want, tolerance = 1e-3)
      # the two forms are far enough apart that the check above tells them apart
      expect_gt(abs(.other - .want), 1)
    })
  }
})

test_that(".saemResidSd follows the kernel's residual SD forms", {
  .f <- c(0, 2, -3, 4)
  .sd <- function(...) as.vector(.saemResidSd(...))
  # scalar defaults are combined1 with no transform, one SD per observation
  expect_equal(.sd(.f, 0.5, 0.1), 0.5 + 0.1 * c(0, 2, 3, 4))
  expect_equal(.sd(.f, 0.5, 0.1, addProp = 2), sqrt(0.25 + 0.01 * c(0, 4, 9, 16)))
  # a zero variance is taken as 1, as FOCEi does
  expect_equal(.sd(.f, 0, 0.1, cres = 0.5), c(1, 0.1 * sqrt(c(2, 3, 4))))
  # propT() scales by the transformed prediction
  expect_equal(.sd(.f, 0, 0.1, f = .f - 1, propT = c(1, 1, 0, 0)), 0.1 * c(1, 1, 3, 4))
  expect_equal(.sd(.f, 0.5, 0.1, resW = 2), 2 * (0.5 + 0.1 * c(0, 2, 3, 4)))
  expect_equal(.sd(.f, 0, 0), rep(1, 4))
  # the legacy rule takes a zero prediction as 1
  expect_equal(.sd(.f, 0.5, 0.1, propZero = 1L), 0.5 + 0.1 * c(1, 2, 3, 4))
  expect_equal(.sd(.f, 0, 0.1, cres = 0.5, propZero = 1L), 0.1 * sqrt(c(1, 2, 3, 4)))
})
