nmTest({
  skip_if_not(
    exists("rxPriorBuildSpec", envir = asNamespace("rxode2"), inherits = FALSE),
    "rxode2 without the shared prior kernel (nlmixr2/rxode2#1270)"
  )

  .priorMod <- function(eta = TRUE, prior = TRUE, tka = "0.45") {
    .txt <- paste0(
      "function() {\n",
      "ini({\n",
      "tka <- ",
      tka,
      "; tcl <- 1; tv <- 3.45\n",
      if (eta) "eta.ka ~ 0.6\n",
      "eta.cl ~ 0.3; eta.v ~ 0.1\n",
      "add.sd <- 0.7\n",
      if (prior) "prior(tka) ~ dnorm(0, 0.05)\n",
      "})\n",
      "model({\n",
      if (eta) "ka <- exp(tka + eta.ka)\n" else "ka <- exp(tka)\n",
      "cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)\n",
      "linCmt() ~ add(add.sd)\n",
      "})\n",
      "}"
    )
    rxode2::rxode2(eval(str2lang(.txt)))
  }

  .ctl <- function(...) {
    saemControl(seed = 42, print = 0, nBurn = 60, nEm = 60, calcTables = FALSE, covMethod = "", ...)
  }
  .fit <- function(ui, ...) {
    suppressWarnings(suppressMessages(nlmixr2(ui, nlmixr2data::theo_sd, "saem", ...)))
  }
  # the normal prior and thetaL2 differ only by the normal density's constant
  .l2 <- nlmixr2LikPenaltySpec("thetaL2", "tka", c(1 / 0.05^2, 0))
  .normConst <- 2 * log(sqrt(2 * pi) * 0.05)

  test_that("saem takes the prior as a likelihood penalty (#1988)", {
    .env <- new.env(parent = emptyenv())
    .env$ui <- .priorMod()
    .env$control <- saemControl()
    class(.env) <- c("saem", "nlmixr2Est")
    expect_equal(.nlmixr2PriorSupport(.env), "general")
    expect_true(.likPenaltyPriorViaPenalty(.env))
    .s <- .likPenaltySpecs(.env)
    expect_length(.s, 1L)
    expect_equal(.s[[1]]$name, "prior")
    expect_true(.s[[1]]$inObjf)
    .env$control <- saemControl(priorMethod = "none")
    expect_length(.likPenaltySpecs(.env), 0L)
    # focei's family keeps its own priorSpec route
    class(.env) <- c("focei", "nlmixr2Est")
    expect_false(.likPenaltyPriorViaPenalty(.env))
  })

  test_that("the prior penalty is -2 log p(theta)", {
    .env <- new.env(parent = emptyenv())
    .env$ui <- .priorMod()
    .env$control <- saemControl()
    class(.env) <- c("saem", "nlmixr2Est")
    expect_true(.likPenaltyActivate(.env))
    withr::defer(.likPenaltyDeactivate())
    for (.tka in c(0, 0.1, 0.45)) {
      expect_equal(
        .Call(`_nlmixr2est_likPenaltyPop`, c(.tka, 1, 3.45, 0.7), diag(3) * 0.1, 12L),
        -2 * stats::dnorm(.tka, 0, 0.05, log = TRUE)
      )
    }
  })

  test_that("a mu-referenced theta prior matches the equivalent thetaL2 penalty (#1988)", {
    skip_on_cran()
    .p <- .fit(.priorMod(), .ctl())
    .l <- .fit(.priorMod(prior = FALSE), .ctl(), likPenalty = .l2)
    .n <- .fit(.priorMod(), .ctl(priorMethod = "none"))
    expect_equal(.p$theta, .l$theta, tolerance = 1e-6)
    # the prior pulls tka from ~0.47 toward its mean
    expect_lt(abs(.p$theta[["tka"]]), 0.1)
    expect_gt(.n$theta[["tka"]], 0.3)
    expect_null(.n$likPenalty)
    expect_equal(.p$likPenalty$name, "prior")
    expect_true(.p$likPenalty$inObjf)
    expect_equal(.p$likPenalty$population, .l$likPenalty$population + .normConst, tolerance = 1e-6)
    # counted once in the objective; thetaL2 here is excluded from it
    expect_false(.l$likPenalty$inObjf)
    expect_equal(.p$objf, .l$objf + .p$likPenalty$population, tolerance = 1e-6)
  })

  test_that("a non-mu (phi0) theta prior matches the equivalent thetaL2 penalty (#1988)", {
    skip_on_cran()
    .p <- .fit(.priorMod(eta = FALSE), .ctl())
    .l <- .fit(.priorMod(eta = FALSE, prior = FALSE), .ctl(), likPenalty = .l2)
    .n <- .fit(.priorMod(eta = FALSE), .ctl(priorMethod = "none"))
    expect_equal(.p$theta, .l$theta, tolerance = 1e-6)
    expect_lt(abs(.p$theta[["tka"]]), abs(.n$theta[["tka"]]))
  })

  test_that("a prior on a bounded theta is read on its natural scale (#1988)", {
    skip_on_cran()
    .p <- .fit(.priorMod(tka = "c(-2, 0.45, 2)"), .ctl())
    expect_lt(abs(.p$theta[["tka"]]), 0.1)
    expect_equal(.p$likPenalty$population, -2 * stats::dnorm(.p$theta[["tka"]], 0, 0.05, log = TRUE), tolerance = 1e-6)
  })

  .resMod <- function(err = "add(add.sd)", ini = "add.sd <- 0.7", prior = "") {
    .txt <- paste0(
      "function() {\n",
      "ini({\n",
      "tka <- 0.45; tcl <- 1; tv <- 3.45\n",
      "eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1\n",
      ini,
      "\n",
      prior,
      "\n",
      "})\n",
      "model({\n",
      "ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)\n",
      "linCmt() ~ ",
      err,
      "\n",
      "})\n",
      "}"
    )
    rxode2::rxode2(eval(str2lang(.txt)))
  }

  test_that("an additive residual prior matches the equivalent thetaL2 penalty (#1988)", {
    skip_on_cran()
    .p <- .fit(.resMod(prior = "prior(add.sd) ~ dnorm(0.4, 0.02)"), .ctl())
    .l <- .fit(.resMod(), .ctl(), likPenalty = nlmixr2LikPenaltySpec("thetaL2", "add.sd", c(1 / 0.02^2, 0.4)))
    .n <- .fit(.resMod(), .ctl())
    expect_equal(.p$theta, .l$theta, tolerance = 1e-6)
    expect_lt(.p$theta[["add.sd"]], 0.55)
    expect_gt(.n$theta[["add.sd"]], 0.65)
  })

  test_that("a combined residual prior reaches the residual optimizer (#1988)", {
    skip_on_cran()
    .err <- "add(add.sd) + prop(prop.sd)"
    .ini <- "add.sd <- 0.7; prop.sd <- 0.05"
    .p <- .fit(.resMod(.err, .ini, "prior(prop.sd) ~ dnorm(0.2, 0.01)"), .ctl())
    .l <- .fit(
      .resMod(.err, .ini),
      .ctl(),
      likPenalty = nlmixr2LikPenaltySpec("thetaL2", "prop.sd", c(1 / 0.01^2, 0.2))
    )
    .n <- .fit(.resMod(.err, .ini), .ctl())
    expect_equal(.p$theta, .l$theta, tolerance = 1e-6)
    expect_lt(abs(.p$theta[["prop.sd"]] - 0.2), abs(.n$theta[["prop.sd"]] - 0.2))
  })
})
