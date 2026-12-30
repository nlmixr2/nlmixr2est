nmTest({
  skip_if_not(
    exists("rxPriorBuildSpec", envir = asNamespace("rxode2"), inherits = FALSE),
    "rxode2 without the shared prior kernel (nlmixr2/rxode2#1270)"
  )

  .priorMod <- function(eta = TRUE, prior = TRUE, tka = "0.45", sd = "0.05") {
    .txt <- paste0(
      "function() {\n",
      "ini({\n",
      "tka <- ",
      tka,
      "; tcl <- 1; tv <- 3.45\n",
      if (eta) "eta.ka ~ 0.6\n",
      "eta.cl ~ 0.3; eta.v ~ 0.1\n",
      "add.sd <- 0.7\n",
      if (prior) paste0("prior(tka) ~ dnorm(0, ", sd, ")\n"),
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

  .omMod <- function(om = "eta.ka ~ 0.6; eta.cl ~ 0.3", prior = "", iov = FALSE) {
    .txt <- paste0(
      "function() {\n",
      "ini({\n",
      "tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7\n",
      om,
      "\n",
      if (iov) "eta.v ~ 0.1; iov.cl ~ 0.1 | occ\n",
      prior,
      "\n",
      "})\n",
      "model({\n",
      "ka <- exp(tka + eta.ka)\n",
      if (iov) {
        "cl <- exp(tcl + eta.cl + iov.cl); v <- exp(tv + eta.v)\n"
      } else {
        "cl <- exp(tcl + eta.cl); v <- exp(tv)\n"
      },
      "linCmt() ~ add(add.sd)\n",
      "})\n",
      "}"
    )
    rxode2::rxode2(eval(str2lang(.txt)))
  }
  # saem's penalized omega M-step from the moment S under ui's prior
  .omStep <- function(ui, method, S, nsub = 12L) {
    .env <- new.env(parent = emptyenv())
    .env$ui <- ui
    .env$control <- saemControl(priorMethod = method)
    class(.env) <- c("saem", "nlmixr2Est")
    expect_true(.likPenaltyActivate(.env))
    withr::defer(.likPenaltyDeactivate())
    .Call(`_nlmixr2est_saemPenOmegaMstepTest`, c(0.45, 1, 3.45, 0.7), S, nsub)
  }

  test_that("an invWishart() prior gives the conjugate omega M-step (#1988)", {
    .ui <- .omMod("eta.ka + eta.cl ~ c(0.6, 0.1, 0.3)", "prior(eta.ka, eta.cl) ~ invWishart(10)")
    .psi <- matrix(c(0.6, 0.1, 0.1, 0.3), 2)
    .s <- matrix(c(0.4, 0.05, 0.05, 0.1), 2)
    # textbook: (N S + Psi) / (N + nu + p + 1)
    expect_equal(.omStep(.ui, "general", .s), (12 * .s + .psi) / (12 + 10 + 2 + 1), tolerance = 1e-5)
    # NONMEM NWPRI: (N S + rho Psi) / (N + rho)
    expect_equal(.omStep(.ui, "nwpri", .s), (12 * .s + 10 * .psi) / (12 + 10), tolerance = 1e-5)
  })

  test_that("a normal prior on an omega element matches the equivalent omegaL2 penalty (#1988)", {
    skip_on_cran()
    .p <- .fit(.omMod(prior = "prior(eta.ka) ~ dnorm(0.1, 0.02)"), .ctl())
    .l <- .fit(.omMod(), .ctl(), likPenalty = nlmixr2LikPenaltySpec("omegaL2", par = c(1 / 0.02^2, 0.1, 1)))
    .n <- .fit(.omMod(), .ctl())
    expect_equal(.p$omega, .l$omega, tolerance = 1e-6)
    expect_lt(abs(.p$omega["eta.ka", "eta.ka"] - 0.1), abs(.n$omega["eta.ka", "eta.ka"] - 0.1))
  })

  test_that("a prior on an occasion variance reaches the two-level IOV M-step (#1988)", {
    skip_on_cran()
    .d <- nlmixr2data::theo_md
    .d$occ <- 1
    .d$occ[.d$TIME >= 144] <- 2
    .fitIov <- function(ui, ...) {
      suppressWarnings(suppressMessages(nlmixr2(ui, .d, "saem", ...)))
    }
    .occ <- function(fit) fit$omega$occ["iov.cl", "iov.cl"]
    .p <- .fitIov(.omMod("eta.ka ~ 0.6; eta.cl ~ 0.3", "prior(iov.cl) ~ dnorm(0.3, 0.01)", iov = TRUE), .ctl())
    # iov.cl is the fourth ini() eta
    .l <- .fitIov(
      .omMod("eta.ka ~ 0.6; eta.cl ~ 0.3", iov = TRUE),
      .ctl(),
      likPenalty = nlmixr2LikPenaltySpec("omegaL2", par = c(1 / 0.01^2, 0.3, 4))
    )
    .n <- .fitIov(.omMod("eta.ka ~ 0.6; eta.cl ~ 0.3", iov = TRUE), .ctl())
    expect_equal(.occ(.p), .occ(.l), tolerance = 1e-6)
    expect_lt(abs(.occ(.p) - 0.3), abs(.occ(.n) - 0.3))
    expect_equal(.p$likPenalty$name, "prior")
  })

  test_that("saem's collapsed IOV form takes theta and occasion-variance priors (#1996)", {
    skip_on_cran()
    .d <- nlmixr2data::theo_md
    .d$occ <- 1
    .d$occ[.d$TIME >= 144] <- 2
    .fitIov <- function(ui, ...) {
      suppressWarnings(suppressMessages(nlmixr2(ui, .d, "saem", ..., control = .ctl(iovMethod = "collapsed"))))
    }
    .om <- "eta.ka ~ 0.6; eta.cl ~ 0.3"
    .occ <- function(fit) fit$omega$occ["iov.cl", "iov.cl"]
    # the occasion variance (iov.cl is the fourth ini() eta)
    .p <- .fitIov(.omMod(.om, "prior(iov.cl) ~ dnorm(0.3, 0.01)", iov = TRUE))
    .l <- .fitIov(
      .omMod(.om, iov = TRUE),
      likPenalty = nlmixr2LikPenaltySpec("omegaL2", par = c(1 / 0.01^2, 0.3, 4))
    )
    .n <- .fitIov(.omMod(.om, iov = TRUE))
    expect_equal(.occ(.p), .occ(.l), tolerance = 1e-6)
    expect_lt(abs(.occ(.p) - 0.3), abs(.occ(.n) - 0.3))
    expect_equal(.p$likPenalty$name, "prior")
    # tcl is split per occasion; its prior reads the copies' shared mean
    .pt <- .fitIov(.omMod(.om, "prior(tcl) ~ dnorm(2, 0.05)", iov = TRUE))
    .lt <- .fitIov(
      .omMod(.om, iov = TRUE),
      likPenalty = nlmixr2LikPenaltySpec("thetaL2", "tcl", c(1 / 0.05^2, 2))
    )
    expect_equal(.pt$theta[["tcl"]], .lt$theta[["tcl"]], tolerance = 1e-6)
    expect_lt(abs(.pt$theta[["tcl"]] - 2), abs(.n$theta[["tcl"]] - 2))
    # the covariance names the copies; the prior's curvature still reaches them
    .c <- suppressWarnings(suppressMessages(nlmixr2(
      .omMod(.om, "prior(tcl) ~ dnorm(2, 0.05)", iov = TRUE),
      .d,
      "saem",
      control = saemControl(seed = 42, print = 0, nBurn = 60, nEm = 60, calcTables = FALSE, iovMethod = "collapsed")
    )))
    expect_true(all(c("rx.tcl.1", "rx.tcl.2") %in% rownames(.c$cov)))
    expect_lt(sqrt(.c$cov["rx.tcl.1", "rx.tcl.1"]), 0.1)
    # a bounded theta is renamed after the rewrite (rxBoundedTr.tka)
    .b <- .omMod(.om, "prior(tcl) ~ dnorm(2, 0.05)", iov = TRUE)
    .b <- rxode2::ini(.b, tka = c(-2, 0.45, 2))
    .b <- .fitIov(.b)
    expect_lt(abs(.b$theta[["tcl"]] - 2), abs(.n$theta[["tcl"]] - 2))
  })

  test_that("a collapsed IOV covariance reaches the user's theta, Omega and Psi (#1996)", {
    .old <- .uiIovEnv$iovCollapsed
    withr::defer(.uiIovEnv$iovCollapsed <- .old)
    .uiIovEnv$iovCollapsed <- list(
      pars = data.frame(theta = "tcl", eta = "eta.cl", iov = "iov.cl"),
      levels = 1:2
    )
    .pt <- list(
      theta = c(tka = 0.45, tcl = 1, add.sd = 0.7),
      omega = diag(c(0.6, 0.3, 0.1)),
      etaNames = c("eta.ka", "eta.cl", "iov.cl")
    )
    .nm <- c("tka", "rx.tcl.1", "rx.tcl.2", "om.rx.eta.cl.1", "cov.rx.eta.cl.2.rx.eta.cl.1", "om.eta.ka")
    .c <- .likPenaltyCovCollapsed(.nm, .pt)
    expect_equal(.c$theta, c(NA, 2L, 2L, NA, NA, NA))
    expect_equal(.c$kind, c(NA, NA, NA, 1L, 2L, NA))
    # Omega + Psi on the diagonal, Omega off it
    expect_equal(.c$x, c(NA, 1, 1, 0.4, 0.3, NA))
    expect_equal(.c$eta[4:5], c(2L, 2L))
    expect_equal(.c$iov[4:5], c(3L, 3L))
    # how many share each mean, an unidentified (dropped) copy included
    expect_equal(.c$n, c(NA, 2L, 2L, 2L, 1L, NA))
    .uiIovEnv$iovCollapsed <- NULL
    expect_null(.likPenaltyCovCollapsed(.nm, .pt))
  })

  test_that("the prior's curvature on a small collapsed occasion variance is exact (#1996)", {
    .old <- .uiIovEnv$iovCollapsed
    withr::defer(.uiIovEnv$iovCollapsed <- .old)
    .env <- new.env(parent = emptyenv())
    .env$ui <- .omMod(prior = "prior(iov.cl) ~ invWishart(10)", iov = TRUE)
    .env$control <- saemControl()
    class(.env) <- c("saem", "nlmixr2Est")
    expect_true(.likPenaltyActivate(.env))
    withr::defer(.likPenaltyDeactivate())
    .uiIovEnv$iovCollapsed <- list(
      pars = data.frame(theta = "tcl", eta = "eta.cl", iov = "iov.cl"),
      levels = 1:2
    )
    .theta <- c(tka = 0.45, tcl = 1, tv = 3.45, add.sd = 0.7)
    .om <- function(psi) diag(c(0.6, 0.3, 0.1, psi))
    .pen <- function(psi) .Call(`_nlmixr2est_likPenaltyPop`, unname(.theta), .om(psi), 12L)
    .nm <- c("om.rx.eta.cl.1", "om.rx.eta.cl.2", "cov.rx.eta.cl.2.rx.eta.cl.1")
    .cov <- diag(0.25, 3)
    dimnames(.cov) <- list(.nm, .nm)
    # Psi is the diagonal mean minus the off-diagonal
    .j <- c(0.5, 0.5, -1)
    # at 1e-4 a step of 1e-3 SE would take Psi negative
    for (.psi in c(1e-4, 0.05, 0.1)) {
      .h <- 1e-3 * .psi
      .d2 <- (.pen(.psi + .h) - 2 * .pen(.psi) + .pen(.psi - .h)) / .h^2
      .pt <- list(theta = .theta, omega = .om(.psi), etaNames = c("eta.ka", "eta.cl", "eta.v", "iov.cl"))
      .new <- .likPenaltyCovPriorAdd(.cov, .pt)
      # Sherman-Morrison form of solve(solve(.cov) + d2 / 2 * j j')
      .cj <- drop(.cov %*% .j)
      .ref <- .cov - tcrossprod(.cj) * (.d2 / 2) / (1 + .d2 / 2 * sum(.j * .cj))
      expect_equal(.new, .ref, tolerance = 1e-4, label = paste("Psi", .psi))
    }
  })

  test_that("a flat prior's curvature survives a tiny collapsed occasion variance (#1996)", {
    .old <- .uiIovEnv$iovCollapsed
    withr::defer(.uiIovEnv$iovCollapsed <- .old)
    .env <- new.env(parent = emptyenv())
    .env$ui <- .omMod(prior = "prior(iov.cl) ~ dnorm(0.1, 0.05); prior(tcl) ~ dnorm(2, 0.05)", iov = TRUE)
    .env$control <- saemControl()
    class(.env) <- c("saem", "nlmixr2Est")
    expect_true(.likPenaltyActivate(.env))
    withr::defer(.likPenaltyDeactivate())
    .uiIovEnv$iovCollapsed <- list(
      pars = data.frame(theta = "tcl", eta = "eta.cl", iov = "iov.cl"),
      levels = 1:2
    )
    .nm <- c("om.rx.eta.cl.1", "om.rx.eta.cl.2", "cov.rx.eta.cl.2.rx.eta.cl.1")
    .cov <- diag(0.02^2, 3)
    dimnames(.cov) <- list(.nm, .nm)
    # tcl is far from its prior: a large penalty has the most rounding
    # Psi's information under the normal prior is 1 / sd^2 at any Psi
    .ref <- solve(solve(.cov) + tcrossprod(c(0.5, 0.5, -1)) / 0.05^2)
    for (.psi in c(1e-6, 1e-5, 1e-3)) {
      .pt <- list(
        theta = c(tka = 0.45, tcl = 1, tv = 3.45, add.sd = 0.7),
        omega = diag(c(0.6, 0.3, 0.1, .psi)),
        etaNames = c("eta.ka", "eta.cl", "eta.v", "iov.cl")
      )
      .new <- .likPenaltyCovPriorAdd(.cov, .pt)
      expect_equal(.new, .ref, tolerance = 0.01, ignore_attr = TRUE, label = paste("Psi", .psi))
    }
  })

  test_that("covariance parameters map linearly to the user's cells (#1996)", {
    # tka; one of two tcl copies (the other dropped); a two-occasion block
    .m <- .likPenaltyCovCells(list(
      theta = c(1L, 2L, NA, NA, NA),
      i = rep(NA_integer_, 5),
      j = rep(NA_integer_, 5),
      grp = c(NA, NA, 1L, 1L, 1L),
      kind = c(NA, NA, 1L, 1L, 2L),
      eta = c(NA, NA, 2L, 2L, 2L),
      iov = c(NA, NA, 3L, 3L, 3L),
      n = c(NA, 2L, 2L, 2L, 1L)
    ))
    expect_equal(.m$theta, c(1L, 2L, NA, NA))
    expect_equal(.m$i, c(NA, NA, 2L, 3L))
    expect_equal(
      .m$jac,
      rbind(c(1, 0, 0, 0, 0), c(0, 0.5, 0, 0, 0), c(0, 0, 0, 0, 1), c(0, 0, 0.5, 0.5, -1))
    )
  })

  test_that(".likPenaltyCovMap() places covariance parameters (#1988)", {
    .m <- .likPenaltyCovMap(
      c("tka", "om.eta.ka", "cov.eta.ka.eta.cl", "add.sd", "nope"),
      c("tka", "tcl", "add.sd"),
      c("eta.ka", "eta.cl")
    )
    expect_equal(.m$theta, c(1L, NA, NA, 3L, NA))
    expect_equal(.m$i, c(NA, 1L, 1L, NA, NA))
    expect_equal(.m$j, c(NA, 1L, 2L, NA, NA))
  })

  test_that("a nested focei does not build a second prior spec under saem's penalty (#1988)", {
    .env <- new.env(parent = emptyenv())
    .env$ui <- .priorMod()
    .env$control <- saemControl()
    class(.env) <- c("saem", "nlmixr2Est")
    expect_false(.likPenaltyPriorActive())
    expect_true(.likPenaltyActivate(.env))
    expect_true(.likPenaltyPriorActive())
    .likPenaltyDeactivate()
    expect_false(.likPenaltyPriorActive())
  })

  test_that("the prior's curvature reaches saem's covariance (#1988)", {
    skip_on_cran()
    .sd <- 0.02
    .ui <- .priorMod(sd = .sd)
    for (.cm in c("linFim", "sa")) {
      .ctlCov <- saemControl(seed = 42, print = 0, nBurn = 100, nEm = 100, calcTables = FALSE, covMethod = .cm)
      .p <- .fit(.ui, .ctlCov)
      .n <- .fit(.priorMod(prior = FALSE), .ctlCov)
      .se0 <- sqrt(.n$cov["tka", "tka"])
      .se <- sqrt(.p$cov["tka", "tka"])
      # the posterior precision is the likelihood's plus the prior's
      expect_equal(.se, 1 / sqrt(1 / .se0^2 + 1 / .sd^2), tolerance = 0.1, label = .cm)
      expect_equal(.p$parFixedDf["tka", "SE"], .se, tolerance = 1e-8, ignore_attr = TRUE, label = .cm)
      # the MAP estimate is stationary for the prior-inclusive objective
      expect_false(any(grepl("non-stationary", .p$runInfo)), label = .cm)
    }
  })

  test_that("the prior's curvature updates the finite block of a partial covariance (#1988)", {
    .env <- new.env(parent = emptyenv())
    .env$ui <- .priorMod(sd = "0.02")
    .env$control <- saemControl()
    class(.env) <- c("saem", "nlmixr2Est")
    expect_true(.likPenaltyActivate(.env))
    withr::defer(.likPenaltyDeactivate())
    .nm <- c("tka", "tcl", "tv")
    .cov <- diag(c(0.04, NA, 0.01))
    .cov[2, ] <- .cov[, 2] <- NA_real_
    dimnames(.cov) <- list(.nm, .nm)
    .pt <- list(
      theta = c(tka = 0.01, tcl = 1, tv = 3.45, add.sd = 0.7),
      omega = diag(c(0.6, 0.3, 0.1)),
      etaNames = c("eta.ka", "eta.cl", "eta.v")
    )
    .new <- .likPenaltyCovPriorAdd(.cov, .pt)
    expect_equal(.new["tka", "tka"], 1 / (1 / 0.04 + 1 / 0.02^2), tolerance = 1e-5)
    expect_equal(.new["tv", "tv"], 0.01)
    expect_true(all(is.na(.new["tcl", ])))
  })

  test_that("an sa covariance refit keeps the fit's priorMethod (#1988)", {
    .fit0 <- list(control = list(priorMethod = "none"))
    expect_equal(.covFitPriorMethod(.fit0), "none")
    expect_equal(.covFitPriorMethod(list(foceiControl = list(priorMethod = "nwpri"))), "nwpri")
    expect_equal(.covFitPriorMethod(list()), "auto")
  })
})
