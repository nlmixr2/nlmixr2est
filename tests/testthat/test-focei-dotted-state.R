nmTest({
  # a state name with a dot (`cen.tral`) is one symbol for symengine: the analytic outer gradient, covariance and inner
  # Hessian are those of the same model with an underscore
  .pk <- function(state, endpoint) {
    eval(str2lang(sprintf(
      "function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          sd <- 0.7
          eta.cl ~ 0.1
          eta.v ~ 0.05
        })
        model({
          ka <- exp(tka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          d/dt(depot) <- -ka * depot
          d/dt(%1$s) <- ka * depot - cl / v * %1$s
          %1$s(0) <- 0.01 * exp(eta.v)
          cp <- %1$s / v
          %2$s
        })
      }",
      state,
      endpoint
    )))
  }
  .fit <- function(state, endpoint, est, ctl) {
    .dat <- nlmixr2data::theo_sd
    .dat$CMT <- NULL
    suppressMessages(suppressWarnings(nlmixr2(.pk(state, endpoint), .dat, est, ctl)))
  }
  .same <- function(endpoint, est, ctl) {
    .a <- .fit("cen.tral", endpoint, est, ctl)
    .b <- .fit("cen_tral", endpoint, est, ctl)
    expect_equal(.a$objf, .b$objf, tolerance = 1e-6)
    expect_equal(.a$theta, .b$theta, tolerance = 1e-4)
    expect_equal(.a$env$covMethod, .b$env$covMethod)
    expect_equal(.a$env$extra, .b$env$extra)
    expect_match(.a$env$extra, "grad: analytic", fixed = TRUE)
    expect_false(any(grepl("restarting interrupted promise", .a$runInfo, fixed = TRUE)))
    .a
  }

  test_that("FOCEi with fast = TRUE and a dot in a state name: analytic gradient and covariance", {
    .f <- .same(
      "cp ~ add(sd)",
      "focei",
      foceiControl(print = 0, maxOuterIterations = 8, fast = TRUE, covMethod = "analytic")
    )
    expect_match(.f$env$covMethod, "analytic")
  })

  test_that("a log-likelihood endpoint and Laplace with a dot in a state name", {
    .ll <- "ll(e) ~ -log(sd) - 0.5 * ((DV - cp) / sd)^2"
    .same(.ll, "laplace", laplaceControl(print = 0, maxOuterIterations = 2, fast = TRUE, covMethod = ""))
  })

  test_that("diff() and lag() models with a dot in a state name", {
    # needs the rxode2 parser for names with a dot
    skip_if_not(exists(".rxSEparse", envir = asNamespace("rxode2")))
    for (.hist in c("diff(c0)", "lag(c0, 1)")) {
      .endpoint <- paste0("c0 <- cp\n cp2 <- c0 + 0.5 * ", .hist, "\n cp2 ~ add(sd)")
      .dat <- nlmixr2data::theo_sd
      .dat$CMT <- NULL
      .f <- lapply(c("cen.tral", "cen_tral"), function(state) {
        suppressMessages(suppressWarnings(nlmixr2(
          .pk(state, .endpoint),
          .dat,
          "focei",
          foceiControl(print = 0, maxOuterIterations = 2, fast = TRUE, covMethod = "")
        )))
      })
      expect_equal(.f[[1]]$objf, .f[[2]]$objf, tolerance = 1e-6)
      expect_equal(.f[[1]]$theta, .f[[2]]$theta, tolerance = 1e-4)
    }
  })
})
