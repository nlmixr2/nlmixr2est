# A fit moves the ini() estimates to its final values and leaves the priors as
# they were written (#2078)
nmTest({
  skip_on_cran()
  skip_if_not(exists("rxPriorBuildSpec", envir = asNamespace("rxode2")), "rxode2 without prior support")

  .mod <- function(priors, tcl = "1", iov = FALSE) {
    rxode2::rxode2(eval(str2lang(paste0(
      "function() {\n ini({\n",
      "tka <- 0.45; tcl <- ",
      tcl,
      "; tv <- 3.45\n",
      "eta.ka ~ 0.6\n eta.cl + eta.v ~ c(0.3, 0.01, 0.1)\n add.sd <- 0.7\n",
      if (iov) "iov.cl ~ 0.1 | occ\n",
      paste(priors, collapse = "\n"),
      "\n})\n model({\n ka <- exp(tka + eta.ka)\n cl <- exp(tcl + eta.cl",
      if (iov) " + iov.cl",
      ")\n v <- exp(tv + eta.v)\n linCmt() ~ add(add.sd)\n })\n}"
    ))))
  }

  .normal <- c(
    "prior(tka) ~ dnorm(0.4, 0.2)",
    "prior(tv) ~ dnorm(3.4, 0.5)",
    "prior(add.sd) ~ dcauchy(0, 5)",
    "prior(eta.ka) ~ dnorm(0.5, 0.3)"
  )
  .joint <- c("tka + tcl ~ c(0.1, 0.01, 0.1)", "om.eta.cl + om.eta.v ~ c(0.1, 0.01, 0.1)")

  .quiet <- function(x) suppressMessages(suppressWarnings(x))
  .fit <- function(ui, est = "focei", data = nlmixr2data::theo_sd, ...) {
    .ctl <- switch(
      est,
      focei = foceiControl(print = 0, ...),
      saem = saemControl(print = 0, nBurn = 30, nEm = 30, seed = 42, ...),
      impmap = impmapControl(print = 0L, nIter = 5L, isample = 100L, ...)
    )
    .quiet(nlmixr2(ui, data, est, control = .ctl))
  }
  # rows matched by name: the omega rows are rebuilt from the fitted matrix
  .expectPriors <- function(x, ui) {
    .new <- x$iniDf
    .old <- ui$iniDf
    expect_setequal(.new$name, .old$name)
    expect_identical(.new$prior[match(.old$name, .new$name)], .old$prior)
  }
  .expectIni <- function(fit, ui, fixed = character(0)) {
    .old <- ui$iniDf
    expect_true(any(!is.na(.old$prior)))
    .expectPriors(fit$finalUi, ui)
    .new <- fit$finalUi$iniDf
    .new <- .new[match(.old$name, .new$name), ]
    expect_identical(.new$fix, .old$fix)
    expect_equal(.new$lower, .old$lower)
    expect_equal(.new$upper, .old$upper)
    # every estimated row moved, to what the fit reports
    .moved <- abs(.new$est - .old$est) > 1e-8
    expect_identical(.old$name[!.moved], fixed)
    .th <- !is.na(.new$ntheta)
    expect_equal(.new$est[.th], unname(fixef(fit)[.new$name[.th]]))
    .om <- if (is.list(fit$omega)) fit$omega$id else fit$omega
    for (.n in c("eta.ka", "eta.cl", "eta.v")) {
      expect_equal(.new$est[.new$name == .n], .om[.n, .n])
    }
    expect_equal(.new$est[.new$name == "(eta.cl,eta.v)"], .om["eta.v", "eta.cl"])
    if ("iov.cl" %in% .new$name) {
      .iov <- .new$est[.new$name == "iov.cl"]
      expect_gt(.iov, 1e-3)
      expect_equal(.iov, fit$omega$occ["iov.cl", "iov.cl"])
    }
  }

  .uiNormal <- .mod(.normal)
  .uiJoint <- .mod(.joint)
  .fitNormal <- .fit(.uiNormal)
  .fitJoint <- .fit(.uiJoint)

  test_that("focei updates the estimates and keeps the priors (#2078)", {
    .ini0 <- .mod(.normal)$iniDf
    .expectIni(.fitNormal, .uiNormal)
    .expectIni(.fitJoint, .uiJoint)
    # the caller's model is not the one updated
    expect_identical(.uiNormal$iniDf, .ini0)
  })

  test_that("saem and impmap update the estimates and keep the priors (#2078)", {
    for (.est in c("saem", "impmap")) {
      .expectIni(.fit(.uiNormal, .est), .uiNormal)
      .expectIni(.fit(.uiJoint, .est), .uiJoint)
    }
  })

  test_that("invWishart(), bounded, fixed and occasion parameters keep their priors (#2078)", {
    # only the text: invWishart(nu) takes its scale from the omega estimates
    .ui <- .mod(c(.normal[1:3], "prior(eta.cl, eta.v) ~ invWishart(10)"))
    .expectIni(.fit(.ui), .ui)
    # a bounded theta is estimated through a transform and restored
    .ui <- .mod("prior(tcl) ~ dnorm(1, 0.3)", tcl = "c(0, 1, 5)")
    .expectIni(.fit(.ui), .ui)
    .expectIni(.fit(.ui, "saem"), .ui)
    .ui <- .mod(.normal, tcl = "fix(1)")
    .expectIni(.fit(.ui), .ui, fixed = "tcl")
    .dat <- nlmixr2data::theo_md
    .dat$occ <- ifelse(.dat$TIME >= 144, 2, 1)
    # an occasion effect, so its variance does not collapse to 0
    .w <- .dat$occ == 2 & .dat$EVID == 0
    .dat$DV[.w] <- .dat$DV[.w] * ifelse(.dat$ID[.w] %% 2 == 0, 1.5, 0.6)
    .ui <- .mod(c(.normal, "prior(iov.cl) ~ dcauchy(0, 1)"), iov = TRUE)
    .expectIni(.fit(.ui, data = .dat), .ui)
    .expectIni(.fit(.ui, "saem", data = .dat), .ui)
  })

  test_that("the priors survive reusing the fit (#2078)", {
    for (.x in list(list(.fitNormal, .uiNormal), list(.fitJoint, .uiJoint))) {
      .f <- .x[[1]]
      .ui <- .x[[2]]
      .zero <- function(priorMethod) {
        .fit(.f, maxOuterIterations = 0L, covMethod = "", calcTables = FALSE, priorMethod = priorMethod)
      }
      .auto <- .zero("auto")
      .expectPriors(.auto$finalUi, .ui)
      # same prior, not only the same text: the fit's own estimates give back
      # its objective, prior penalty included
      expect_equal(.auto$objective, .f$objective, tolerance = 1e-4)
      expect_gt(abs(.auto$objective - .zero("none")$objective), 0.5)
      # piping changes the estimate only
      .p <- .quiet(rxode2::ini(.f, tcl = 1.1))
      .expectPriors(.p, .ui)
      expect_equal(.p$iniDf$est[.p$iniDf$name == "tcl"], 1.1)
    }
  })

  test_that("addCwres() keeps the priors (#2078)", {
    .f <- .quiet(nlmixr2(
      .uiNormal,
      nlmixr2data::theo_sd,
      "focei",
      control = foceiControl(print = 0),
      table = tableControl(cwres = FALSE)
    ))
    expect_false("CWRES" %in% names(.f))
    .f <- .quiet(addCwres(.f))
    expect_true("CWRES" %in% names(.f))
    .expectIni(.f, .uiNormal)
  })

  test_that("priors from priorsFromFit() are not moved by the refit (#2078)", {
    .ui <- priorsFromFit(.mod(character(0)), .fitNormal, inflate = 2, verbose = FALSE)
    .f <- .fit(.ui)
    .expectIni(.f, .ui)
    # a new prior is taken only when asked for
    .same <- .quiet(priorsFromFit(.f, .f, verbose = FALSE))
    .expectPriors(.same, .ui)
    .next <- .quiet(priorsFromFit(.f, .f, replace = TRUE, verbose = FALSE))
    .w <- .next$iniDf$name == "tka"
    expect_equal(
      .next$iniDf$prior[.w],
      sprintf("dnorm(%.15g, %.15g)", fixef(.f)[["tka"]], sqrt(.f$cov["tka", "tka"]))
    )
  })
})
