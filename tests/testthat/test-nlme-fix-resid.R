nmTest({
  # issue 1579: a fixed residual parameter stays at its value under nlme
  .nlmeFixDat <- function() {
    .d <- Wang2007
    .d$DV <- .d$Y
    .d
  }

  .nlmeFixFit <- function(ini, err, addProp = "combined2", sigma = 0) {
    .f <- eval(parse(
      text = sprintf(
        "function() { ini({tke <- 0.5; eta.ke ~ 0.04; %s}); model({ke <- tke * exp(eta.ke); ipre <- 10 * exp(-ke * t); ipre ~ %s}) }",
        ini,
        err
      )
    ))
    .nlmixr(
      .f,
      .nlmeFixDat(),
      "nlme",
      control = nlmeControl(verbose = FALSE, addProp = addProp, sigma = sigma),
      table = tableControl(cwres = FALSE, npde = FALSE)
    )
  }

  test_that("a fixed add.sd, prop.sd and pow.sd stay fixed under nlme (issue 1579)", {
    .f <- .nlmeFixFit("add.sd <- fix(0.7)", "add(add.sd)")
    expect_equal(.f$theta[["add.sd"]], 0.7)
    .f <- .nlmeFixFit("pow.sd <- fix(0.2); pw <- fix(0.9)", "pow(pow.sd, pw)")
    expect_equal(.f$theta[c("pow.sd", "pw")], c(pow.sd = 0.2, pw = 0.9))
  })

  test_that("a fixed part of a combined residual stays fixed under nlme (issue 1579)", {
    .ini <- "add.sd <- fix(0.7); prop.sd <- 0.2"
    .f <- .nlmeFixFit(.ini, "add(add.sd) + prop(prop.sd)")
    expect_equal(.f$theta[["add.sd"]], 0.7)
    # a non-unit sigma must not scale the fixed combined2 coefficient
    .f <- .nlmeFixFit(.ini, "add(add.sd) + prop(prop.sd)", sigma = 2)
    expect_equal(.f$theta[["add.sd"]], 0.7)
    # combined1: sigma is the prop.sd, so both fixed or prop.sd alone
    .f <- .nlmeFixFit(.ini, "add(add.sd) + prop(prop.sd)", "combined1") |>
      suppressWarnings() |>
      try(silent = TRUE)
    expect_s3_class(.f, "try-error")
    expect_match(as.character(.f), "cannot fix 'add.sd'")
    .f <- .nlmeFixFit("add.sd <- fix(0.7); prop.sd <- fix(0.2)", "add(add.sd) + prop(prop.sd)", "combined1")
    expect_equal(.f$theta[c("add.sd", "prop.sd")], c(add.sd = 0.7, prop.sd = 0.2))
  })
})
