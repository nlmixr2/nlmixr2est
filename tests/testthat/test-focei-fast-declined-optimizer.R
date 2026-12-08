nmTest({
  test_that("a fast fit whose first gradient is not analytic takes the derivative-free optimizer", {
    ctl <- list(fast = TRUE, outerOptDefault = TRUE, outerOptTxt = "trust")
    opt <- function(par, fn, gr, lower, upper, control) {
      gr(par)
      list(x = par, who = "opt")
    }
    gr <- function(x) 1
    run <- function(control) {
      suppressMessages(.foceiOuterOpt(opt, par = 0, fn = identity, gr = gr, lower = -1, upper = 1, control = control))
    }
    testthat::local_mocked_bindings(.bobyqa = function(par, fn, gr, ...) list(x = par, who = "bobyqa"))
    testthat::local_mocked_bindings(.foceiGradAnalytic = function() FALSE)
    expect_equal(run(ctl)$who, "bobyqa")
    # an explicit outerOpt, or fast = FALSE, is never replaced
    expect_equal(run(modifyList(ctl, list(outerOptDefault = FALSE)))$who, "opt")
    expect_equal(run(modifyList(ctl, list(fast = FALSE)))$who, "opt")
    # an analytic gradient leaves the optimizer alone
    testthat::local_mocked_bindings(.foceiGradAnalytic = function() TRUE)
    expect_equal(run(ctl)$who, "opt")
    expect_message(
      {
        testthat::local_mocked_bindings(.foceiGradAnalytic = function() FALSE)
        .foceiOuterOpt(opt, par = 0, fn = identity, gr = gr, lower = -1, upper = 1, control = ctl)
      },
      "using the fast = FALSE outer optimizer"
    )
  })

  test_that("fast = TRUE does not end at a worse optimum than fast = FALSE when the gradient declines", {
    skip_if_not_installed("nlmixr2data")
    skip_on_cran()
    # a subject-constant covariate on a linCmt() parameter: the analytic gradient declined here
    # (before the carry fix), and the finite-difference gradient of the noisy objective sent
    # the trust optimizer to an objective of 119 against 103.9 for fast = FALSE.
    one.cmt <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; wtcl <- 0.5
        eta.ka ~ 0.2; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7; prop.sd <- 0.05
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .fit <- function(fast) {
      suppressMessages(suppressWarnings(nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, calcTables = FALSE, covMethod = "", fast = fast)
      )))
    }
    fF <- .fit(FALSE)
    fT <- .fit(TRUE)
    expect_lt(fT$objf, fF$objf + 0.5)
  })
})
