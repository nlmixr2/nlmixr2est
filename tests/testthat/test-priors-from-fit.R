nmTest({
  skip_on_cran()
  skip_if_not(exists("rxUiPriors", envir = asNamespace("rxode2")), "rxode2 without prior support")

  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl + eta.v ~ c(0.3, 0.01, 0.1)
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }

  .fit <- suppressMessages(suppressWarnings(
    nlmixr2(.mod, nlmixr2data::theo_sd, "focei", control = foceiControl(print = 0))
  ))
  .est <- .fit$finalUi$iniDf
  .est <- stats::setNames(.est$est, .est$name)
  .se <- sqrt(diag(.fit$cov))
  .prior <- function(ui) {
    stats::setNames(ui$iniDf$prior, ui$iniDf$name)
  }
  .dnorm <- function(mean, sd) {
    sprintf("dnorm(%.15g, %.15g)", mean, sd)
  }

  test_that("priorsFromFit() imports every estimate and SE (#2078)", {
    .ui <- priorsFromFit(.mod, .fit, verbose = FALSE)
    .p <- .prior(.ui)
    for (.n in c("tka", "tcl", "tv", "add.sd")) {
      expect_equal(.p[[.n]], .dnorm(.est[[.n]], .se[[.n]]))
      expect_equal(.p[[.n]], .dnorm(.fit$parFixedDf[.n, "Estimate"], .fit$parFixedDf[.n, "SE"]))
    }
    for (.n in c("eta.ka", "eta.cl", "eta.v")) {
      expect_equal(.p[[.n]], .dnorm(.est[[.n]], .se[[paste0("om.", .n)]]))
    }
    ## lotri cannot hold a covariance-cell prior beside its block's variances
    expect_true(is.na(.p[["(eta.cl,eta.v)"]]))
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$name, c("tka", "tcl", "tv", "add.sd", "eta.ka", "eta.cl", "eta.v"))
    expect_equal(.tab$family, c("theta", "theta", "theta", "sigma", "omega", "omega", "omega"))
    expect_true(all(.tab$source == "imported"))
    ## the model's own initial estimates and the caller's model are untouched
    expect_equal(.ui$iniDf$est, rxode2::rxode2(.mod)$iniDf$est)
    expect_true(all(is.na(rxode2::rxode2(.mod)$iniDf$prior)))
  })

  test_that("each override changes only its parameters (#2078)", {
    .base <- .prior(priorsFromFit(.mod, .fit, verbose = FALSE))
    .ui <- priorsFromFit(.mod, .fit, inflate = 2, verbose = FALSE)
    .p <- .prior(.ui)
    for (.n in c("tka", "tcl", "tv", "add.sd")) {
      expect_equal(.p[[.n]], .dnorm(.est[[.n]], 2 * .se[[.n]]))
    }
    expect_equal(.p[["eta.ka"]], .dnorm(.est[["eta.ka"]], 2 * .se[["om.eta.ka"]]))

    .ui <- priorsFromFit(.mod, .fit, exclude = "tv", verbose = FALSE)
    .p <- .prior(.ui)
    expect_true(is.na(.p[["tv"]]))
    expect_equal(.p[names(.p) != "tv"], .base[names(.base) != "tv"])
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[.tab$name == "tv"], "excluded")

    ## rse keeps the centre and is not inflated
    .ui <- priorsFromFit(.mod, .fit, inflate = 3, rse = c(tcl = 0.5), verbose = FALSE)
    .p <- .prior(.ui)
    expect_equal(.p[["tcl"]], .dnorm(.est[["tcl"]], 0.5 * abs(.est[["tcl"]])))
    expect_equal(.p[["tka"]], .dnorm(.est[["tka"]], 3 * .se[["tka"]]))

    ## value keeps the imported (inflated) SD, also on a log-scale theta
    .ui <- priorsFromFit(.mod, .fit, value = c(eta.cl = 0.12), verbose = FALSE)
    .p <- .prior(.ui)
    expect_equal(.p[["eta.cl"]], .dnorm(0.12, .se[["om.eta.cl"]]))
    .ui2 <- priorsFromFit(.mod, .fit, value = c(tka = log(1.2)), inflate = 2, verbose = FALSE)
    expect_equal(.prior(.ui2)[["tka"]], .dnorm(log(1.2), 2 * .se[["tka"]]))
    expect_equal(.p[names(.p) != "eta.cl"], .base[names(.base) != "eta.cl"])

    ## both on one parameter: a new centre with a new spread
    .ui <- priorsFromFit(.mod, .fit, value = c(tka = 0.5), rse = c(tka = 0.2), verbose = FALSE)
    expect_equal(.prior(.ui)[["tka"]], .dnorm(0.5, 0.1))
    ## sd gives the spread as is, so a prior can be centered at 0
    .ui3 <- priorsFromFit(.mod, .fit, value = c(tka = 0), sd = c(tka = 0.3), inflate = 2, verbose = FALSE)
    expect_equal(.prior(.ui3)[["tka"]], "dnorm(0, 0.3)")
    expect_error(priorsFromFit(.mod, .fit, value = c(tka = 0), rse = c(tka = 0.2)), "give it an 'sd'")
    expect_error(priorsFromFit(.mod, .fit, rse = c(tka = 0.2), sd = c(tka = 0.2)), "both 'rse' and 'sd'")
    expect_error(priorsFromFit(.mod, .fit, sd = c(tka = 0)), "'sd' must be positive")
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source, c("overridden", rep("imported", 6)))
  })

  test_that("a user-written prior is kept and reported (#2078)", {
    .m <- rxode2::rxode2(.mod) |> rxode2::ini(prior(tka) ~ dnorm(0, 1))
    .ui <- priorsFromFit(.m, .fit, verbose = FALSE)
    expect_equal(.prior(.ui)[["tka"]], "dnorm(0, 1)")
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[.tab$name == "tka"], "user-written")
    expect_equal(.tab$prior[.tab$name == "tka"], "dnorm(0, 1)")
  })

  test_that("the applied priors are printed (#2078)", {
    expect_message(priorsFromFit(.mod, .fit), "imported")
  })

  test_that("priorsFromFit() refuses what it cannot honor (#2078)", {
    expect_error(priorsFromFit(.mod, .fit, 2), "must be named")
    expect_error(priorsFromFit(.mod, .fit, exclude = "foo"), "unknown parameter.*'foo'")
    expect_error(priorsFromFit(.mod, .fit, rse = c(foo = 0.1)), "unknown parameter.*'foo'")
    expect_error(priorsFromFit(.mod, .fit, rse = 0.1), "rse")
    expect_error(priorsFromFit(.mod, .fit, rse = c(tka = -1)), "positive")
    expect_error(priorsFromFit(.mod, .fit, inflate = 0), "positive")
    expect_error(priorsFromFit(.mod, .fit, value = c(eta.cl = -0.1)), "outside the bounds of 'eta.cl'")
    expect_error(priorsFromFit(.mod, .fit, value = c(add.sd = -1)), "outside the bounds of 'add.sd'")
    expect_error(priorsFromFit(.mod, .fit, exclude = "tka", rse = c(tka = 0.1)), "both excluded and overridden")
    expect_error(priorsFromFit(.mod, .fit, value = c(`(eta.cl,eta.v)` = 0.01)), "Omega covariance")
    .m <- rxode2::rxode2(.mod) |> rxode2::ini(prior(tka) ~ dnorm(0, 1))
    expect_error(priorsFromFit(.m, .fit, rse = c(tka = 0.1)), "already have a prior.*'tka'")
    ## a parameter the fit did not estimate
    .m2 <- rxode2::rxode2(.mod) |>
      rxode2::model(ke <- exp(tke), append = TRUE) |>
      rxode2::ini(tke = 0.1)
    expect_error(priorsFromFit(.m2, .fit, rse = c(tke = 0.1)), "does not supply 'tke'")
    expect_warning(.ui <- priorsFromFit(.m2, .fit, verbose = FALSE), "does not supply 'tke', so no prior")
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[.tab$name == "tke"], "not in fit")
    .m3 <- rxode2::rxode2(.mod) |> rxode2::ini(tv = fix(3.45))
    expect_error(priorsFromFit(.m3, .fit, rse = c(tv = 0.1)), "fixed")
    expect_error(priorsFromFit(.mod, .mod), "nlmixr2 fit")
  })

  test_that("excluding a user-written prior keeps it (#2078)", {
    .m <- rxode2::rxode2(.mod) |> rxode2::ini(prior(tka) ~ dnorm(0, 1))
    .ui <- priorsFromFit(.m, .fit, exclude = "tka", verbose = FALSE)
    expect_equal(.prior(.ui)[["tka"]], "dnorm(0, 1)")
  })

  test_that("parameters left without a prior are warned about (#2078)", {
    .fitNoCov <- suppressMessages(suppressWarnings(
      nlmixr2(.mod, nlmixr2data::theo_sd, "focei", control = foceiControl(print = 0, covMethod = ""))
    ))
    expect_warning(.ui <- priorsFromFit(.mod, .fitNoCov, verbose = FALSE), "no standard error for 'tka'")
    expect_true(all(is.na(.ui$iniDf$prior)))
    expect_true(all(attr(.ui, "priorsFromFit")$source == "no SE"))
    ## an rse supplies the missing spread
    .ui <- suppressWarnings(priorsFromFit(.mod, .fitNoCov, rse = c(tka = 0.2), verbose = FALSE))
    expect_equal(
      .prior(.ui)[["tka"]],
      .dnorm(.fitNoCov$finalUi$iniDf$est[1], 0.2 * abs(.fitNoCov$finalUi$iniDf$est[1]))
    )
    expect_error(priorsFromFit(.mod, .fitNoCov, value = c(tka = 0.2), verbose = FALSE), "give it an 'sd'")
    .all <- c("tka", "tcl", "tv", "add.sd", "eta.ka", "eta.cl", "eta.v")
    expect_warning(priorsFromFit(.mod, .fit, exclude = .all, verbose = FALSE), "no prior was taken")
  })

  test_that("inter-occasion variances are left alone (#2078)", {
    .iov <- rxode2::rxode2(.mod) |>
      rxode2::model(ka <- exp(tka + eta.ka + iov.ka)) |>
      rxode2::ini(iov.ka ~ 0.1 | occ)
    .tab <- attr(priorsFromFit(.iov, .fit, verbose = FALSE), "priorsFromFit")
    expect_false("iov.ka" %in% .tab$name)
    expect_error(priorsFromFit(.iov, .fit, rse = c(iov.ka = 0.1)), "inter-occasion")
    expect_true(all(.tab$source[.tab$name %in% c("tka", "eta.ka")] == "imported"))
  })

  test_that("a residual error matches only the same error type (#2078)", {
    .prop <- rxode2::rxode2(.mod) |> rxode2::model(linCmt() ~ prop(add.sd))
    expect_warning(.ui <- priorsFromFit(.prop, .fit, verbose = FALSE), "does not supply 'add.sd'")
    expect_true(is.na(.prior(.ui)[["add.sd"]]))
    expect_false(is.na(.prior(.ui)[["tka"]]))
  })

  test_that("a residual error matches only the same var() setting (#2078)", {
    .var <- rxode2::rxode2(.mod) |> rxode2::model(linCmt() ~ add(add.sd) + var())
    expect_warning(.ui <- priorsFromFit(.var, .fit, verbose = FALSE), "does not supply 'add.sd'")
    expect_true(is.na(.prior(.ui)[["add.sd"]]))
  })

  test_that("mixture probabilities are left alone (#2078)", {
    .mix <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tcl2 <- 2
        p1 <- 0.5
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl + eta.v ~ c(0.3, 0.01, 0.1)
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .tab <- attr(suppressWarnings(priorsFromFit(.mix, .fit, verbose = FALSE)), "priorsFromFit")
    expect_false("p1" %in% .tab$name)
    expect_equal(.tab$source[.tab$name == "tka"], "imported")
    expect_error(priorsFromFit(.mix, .fit, rse = c(p1 = 0.1)), "mixture probability")
  })

  test_that("Omega degrees of freedom keep Omega imports out (#2078)", {
    .iw <- rxode2::rxode2(.mod) |> rxode2::ini(prior(eta.cl) ~ invWishart(4))
    expect_warning(.ui <- priorsFromFit(.iw, .fit, verbose = FALSE), "degrees of freedom")
    .p <- .prior(.ui)
    expect_true(is.na(.p[["eta.ka"]]))
    expect_equal(.p[["eta.cl"]], "invWishart(4)")
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[.tab$name == "eta.ka"], "omega df")
    expect_false(is.na(.p[["tka"]]))
    expect_error(suppressWarnings(priorsFromFit(.iw, .fit, value = c(eta.ka = 0.3))), "degrees of freedom")
  })

  test_that("a theta entering its parameter differently is not matched (#2078)", {
    .lin <- rxode2::rxode2(.mod) |>
      rxode2::model(cl <- tcl * exp(eta.cl)) |>
      rxode2::ini(tcl = 2.7)
    expect_warning(.ui <- priorsFromFit(.lin, .fit, verbose = FALSE), "does not supply 'tcl'")
    expect_true(is.na(.prior(.ui)[["tcl"]]))
    expect_false(is.na(.prior(.ui)[["tka"]]))
  })

  test_that("an estimate outside the new bounds gives no prior (#2078)", {
    .bnd <- rxode2::rxode2(.mod) |> rxode2::ini(tka = c(0.6, 0.7, 2))
    expect_warning(.ui <- priorsFromFit(.bnd, .fit, verbose = FALSE), "outside the bounds of 'tka'")
    expect_true(is.na(.prior(.ui)[["tka"]]))
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[.tab$name == "tka"], "out of bounds")
  })

  test_that("replace= updates priors from an earlier call (#2078)", {
    .ui <- priorsFromFit(.mod, .fit, verbose = FALSE)
    .kept <- suppressWarnings(priorsFromFit(.ui, .fit, inflate = 3, verbose = FALSE))
    expect_equal(.prior(.kept), .prior(.ui))
    expect_true(all(attr(.kept, "priorsFromFit")$source == "user-written"))
    .new <- priorsFromFit(.ui, .fit, inflate = 3, replace = TRUE, verbose = FALSE)
    expect_equal(.prior(.new)[["tka"]], .dnorm(.est[["tka"]], 3 * .se[["tka"]]))
    expect_true(all(attr(.new, "priorsFromFit")$source == "imported"))
    expect_equal(
      priorsFromFit(.ui, .fit, rse = c(tka = 0.2), replace = TRUE, verbose = FALSE) |> .prior() |> getElement("tka"),
      .dnorm(.est[["tka"]], 0.2 * abs(.est[["tka"]]))
    )
  })

  test_that("a saem fit supplies priors too (#2078)", {
    .fitSaem <- suppressMessages(suppressWarnings(
      nlmixr2(.mod, nlmixr2data::theo_sd, "saem", control = saemControl(print = 0))
    ))
    .ui <- suppressWarnings(priorsFromFit(.mod, .fitSaem, verbose = FALSE))
    .p <- .prior(.ui)
    .pf <- .fitSaem$parFixedDf
    for (.n in c("tka", "tcl", "tv", "add.sd")) {
      expect_equal(.p[[.n]], .dnorm(.pf[.n, "Estimate"], .pf[.n, "SE"]))
    }
    .tab <- attr(.ui, "priorsFromFit")
    expect_true(all(.tab$source[.tab$family == "omega"] %in% c("imported", "no SE")))
    .seS <- sqrt(diag(.fitSaem$cov))
    for (.n in .tab$name[.tab$family == "omega" & .tab$source == "imported"]) {
      expect_equal(.tab$sd[.tab$name == .n], .seS[[paste0("om.", .n)]])
    }
  })

  test_that("replace= keeps priors nothing replaces (#2078)", {
    .m <- rxode2::rxode2(.mod) |>
      rxode2::model(ke <- exp(tke), append = TRUE) |>
      rxode2::ini(tke = 0.1, prior(tke) ~ dnorm(0, 1), prior(tka) ~ dnorm(0, 1), prior(tcl) ~ dnorm(0, 1))
    .ui <- suppressWarnings(priorsFromFit(.m, .fit, replace = TRUE, exclude = "tka", verbose = FALSE))
    .p <- .prior(.ui)
    expect_equal(.p[["tke"]], "dnorm(0, 1)")
    expect_equal(.p[["tka"]], "dnorm(0, 1)")
    expect_equal(.p[["tcl"]], .dnorm(.est[["tcl"]], .se[["tcl"]]))
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[match(c("tke", "tka", "tcl"), .tab$name)], c("user-written", "user-written", "imported"))
  })

  test_that("replace= keeps an invWishart() on the Omegas (#2078)", {
    .iw <- rxode2::rxode2(.mod) |> rxode2::ini(prior(eta.cl) ~ invWishart(4))
    .ui <- suppressWarnings(priorsFromFit(.iw, .fit, replace = TRUE, verbose = FALSE))
    .p <- .prior(.ui)
    expect_equal(.p[["eta.cl"]], "invWishart(4)")
    expect_true(is.na(.p[["eta.ka"]]))
    expect_error(
      suppressWarnings(priorsFromFit(.iw, .fit, replace = TRUE, value = c(eta.cl = 0.1))),
      "degrees of freedom"
    )
  })

  test_that("an eta entering its parameter differently is not matched (#2078)", {
    .addEta <- rxode2::rxode2(.mod) |> rxode2::model(cl <- exp(tcl) + eta.cl)
    expect_warning(.ui <- priorsFromFit(.addEta, .fit, verbose = FALSE), "does not supply.*'eta.cl'")
    expect_true(is.na(.prior(.ui)[["eta.cl"]]))
  })

  test_that("expit() bounds are part of the match (#2078)", {
    .e <- function(hi) {
      .txt <- sprintf(
        paste0(
          "function() {ini({tp <- 0; eta.p ~ 0.1; add.sd <- 0.1})\n",
          "model({p <- expit(tp + eta.p, 0, %s); cp <- p; cp ~ add(add.sd)})}"
        ),
        hi
      )
      suppressMessages(rxode2::rxode2(eval(str2lang(.txt))))
    }
    expect_false(identical(.priorsFromFitKey(.e(1)), .priorsFromFitKey(.e(10))))
    expect_identical(.priorsFromFitKey(.e(1)), .priorsFromFitKey(.e(1)))
  })

  test_that("swapped mu-reference partners are not matched (#2078)", {
    .swap <- rxode2::rxode2(.mod) |>
      rxode2::model(ka <- exp(tka + eta.cl)) |>
      rxode2::model(cl <- exp(tcl + eta.ka))
    expect_warning(.ui <- priorsFromFit(.swap, .fit, verbose = FALSE), "does not supply")
    .tab <- attr(.ui, "priorsFromFit")
    expect_true(all(.tab$source[.tab$name %in% c("tka", "tcl", "eta.ka", "eta.cl")] == "not in fit"))
    expect_equal(.tab$source[.tab$name == "tv"], "imported")
  })

  test_that("replace= refuses to split a joint prior (#2078)", {
    .m <- rxode2::rxode2(.mod) |>
      rxode2::ini(prior(tka, tcl) ~ multiNormal(c(0, 1), matrix(c(1, 0.1, 0.1, 1), 2)))
    expect_error(priorsFromFit(.m, .fit, replace = TRUE, exclude = "tka", verbose = FALSE), "joint prior")
    .ui <- priorsFromFit(.m, .fit, replace = TRUE, verbose = FALSE)
    expect_equal(.prior(.ui)[["tka"]], .dnorm(.est[["tka"]], .se[["tka"]]))
    .kept <- suppressWarnings(priorsFromFit(.m, .fit, verbose = FALSE))
    expect_equal(.prior(.kept)[c("tka", "tcl")], .prior(.m)[c("tka", "tcl")])
  })

  test_that("the key sees error-model settings and mu covariates (#2078)", {
    .k <- function(ini, model) {
      .txt <- sprintf("function() {ini({%s})\nmodel({%s})}", ini, model)
      .u <- suppressMessages(rxode2::rxode2(eval(str2lang(.txt))))
      stats::setNames(.priorsFromFitKey(.u), .u$iniDf$name)
    }
    .ini <- "tka <- 0.45; tcl <- 1; cl.wt <- 0.1; add.sd <- 0.7; eta.ka ~ 0.1; eta.cl ~ 0.1"
    .pk <- "ka <- exp(tka + eta.ka); v <- 3 + 0 * cl.wt; cp <- linCmt();"
    .base <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl); cp ~ add(add.sd)"))
    .cov <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl + WT * cl.wt); cp ~ add(add.sd)"))
    expect_false(identical(.base[["tcl"]], .cov[["tcl"]]))
    .age <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl + AGE * cl.wt); cp ~ add(add.sd)"))
    expect_false(identical(.cov[["cl.wt"]], .age[["cl.wt"]]))
    expect_identical(.base[["tka"]], .cov[["tka"]])
    .bc1 <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl); cp ~ add(add.sd) + boxCox(0.5)"))
    .bc2 <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl); cp ~ add(add.sd) + boxCox(1)"))
    expect_false(identical(.bc1[["add.sd"]], .bc2[["add.sd"]]))
    .ln1 <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl); cp ~ logitNorm(add.sd, 0, 100)"))
    .ln2 <- .k(.ini, paste(.pk, "cl <- exp(tcl + eta.cl); cp ~ logitNorm(add.sd, 0, 50)"))
    expect_false(identical(.ln1[["add.sd"]], .ln2[["add.sd"]]))
  })

  test_that("a joint prior reaching a row outside the import is kept whole (#2078)", {
    expect_error(
      .priorsFromFitJoint(c("tka", "p1"), rep("multiNormal(c(0, 0.5), m)", 2), c(TRUE, FALSE)),
      "joint prior"
    )
    expect_null(.priorsFromFitJoint(c("tka", "p1"), rep("multiNormal(c(0, 0.5), m)", 2), c(TRUE, TRUE)))
    expect_null(.priorsFromFitJoint(c("tka", "tcl"), c("dnorm(0, 1)", "dnorm(0, 1)"), c(TRUE, FALSE)))
  })

  test_that("an Omega block prior covers its whole block (#2078)", {
    .m <- rxode2::rxode2(.mod) |>
      rxode2::ini(prior(eta.cl, eta.v) ~ multiNormal(c(0.3, 0.1), lotri(eta.cl + eta.v ~ c(1, 0.1, 1))))
    .ui <- priorsFromFit(.m, .fit, verbose = FALSE)
    .tab <- attr(.ui, "priorsFromFit")
    expect_equal(.tab$source[.tab$name %in% c("eta.cl", "eta.v")], c("user-written", "user-written"))
    expect_true(is.na(.prior(.ui)[["eta.v"]]))
    expect_equal(.tab$source[.tab$name == "eta.ka"], "imported")
    expect_error(priorsFromFit(.m, .fit, replace = TRUE, exclude = "eta.v", verbose = FALSE), "joint prior")
    .ui <- priorsFromFit(.m, .fit, replace = TRUE, verbose = FALSE)
    expect_equal(.prior(.ui)[["eta.v"]], .dnorm(.est[["eta.v"]], .se[["om.eta.v"]]))
    expect_equal(.prior(.ui)[["eta.cl"]], .dnorm(.est[["eta.cl"]], .se[["om.eta.cl"]]))
  })

  test_that("a theta whose model line changes is not matched (#2078)", {
    .k <- function(model) {
      .txt <- sprintf(
        paste0(
          "function() {ini({tka <- 0.45; tcl <- 1; tv <- 3; cl.wt <- 0.75; add.sd <- 0.7; eta.cl ~ 0.1})\n",
          "model({ka <- exp(tka); v <- tv + 0 * cl.wt; %s; cp <- linCmt(); cp ~ add(add.sd)})}"
        ),
        model
      )
      .u <- suppressMessages(rxode2::rxode2(eval(str2lang(.txt))))
      stats::setNames(.priorsFromFitKey(.u), .u$iniDf$name)
    }
    .base <- .k("cl <- exp(tcl + eta.cl + log(WT) * cl.wt)")
    .ctr <- .k("cl <- exp(tcl + eta.cl + log(WT/70) * cl.wt)")
    .allo <- .k("cl <- exp(tcl + eta.cl) * (WT/70)^0.75")
    .plain <- .k("cl <- exp(tcl + eta.cl)")
    expect_false(identical(.base[["tcl"]], .ctr[["tcl"]]))
    expect_false(identical(.plain[["tcl"]], .allo[["tcl"]]))
    expect_identical(.base[["tka"]], .ctr[["tka"]])
    ## an added inter-occasion eta leaves the line's meaning alone
    expect_identical(
      .priorsFromFitDropTerms(quote(ka <- exp(tka + eta.ka + iov.ka)), "iov.ka"),
      quote(ka <- exp(tka + eta.ka))
    )
    expect_identical(
      .priorsFromFitDropTerms(quote(cl <- exp(tcl + eta.cl) * exp(iov.cl)), "iov.cl"),
      quote(cl <- exp(tcl + eta.cl))
    )
    expect_identical(
      .priorsFromFitDropTerms(quote(cl <- exp(tcl + eta.cl) * exp(eta.x)), "iov.cl"),
      quote(cl <- exp(tcl + eta.cl) * exp(eta.x))
    )
  })

  test_that("est= checks the priors against the method (#2078)", {
    expect_s3_class(priorsFromFit(.mod, .fit, est = "focei", verbose = FALSE), "rxUi")
    expect_error(priorsFromFit(.mod, .fit, est = "nlme", verbose = FALSE), "prior")
    ## saem takes priors since #1988
    expect_s3_class(priorsFromFit(.mod, .fit, est = "saem", verbose = FALSE), "rxUi")
    expect_error(priorsFromFit(.mod, .fit, est = "notAMethod", verbose = FALSE), "unknown estimation method")
    ## nothing imported: no prior for nlme to refuse
    .all <- c("tka", "tcl", "tv", "add.sd", "eta.ka", "eta.cl", "eta.v")
    expect_s3_class(
      suppressWarnings(priorsFromFit(.mod, .fit, exclude = .all, est = "nlme", verbose = FALSE)),
      "rxUi"
    )
  })

  test_that("a refit uses the imported priors (#2078)", {
    .ui <- priorsFromFit(.mod, .fit, inflate = 2, verbose = FALSE)
    .refit <- function(priorMethod, maxOuterIterations = 0L) {
      suppressMessages(suppressWarnings(
        nlmixr2(
          .ui,
          nlmixr2data::theo_sd,
          "focei",
          control = foceiControl(print = 0, priorMethod = priorMethod, maxOuterIterations = maxOuterIterations)
        )
      ))
    }
    ## at the initial estimates the objective moves by exactly -2 * the log
    ## prior, each normal truncated to its parameter's bounds (add.sd > 0)
    .tab <- attr(.ui, "priorsFromFit")
    .i <- match(.tab$name, .ui$iniDf$name)
    .lo <- .ui$iniDf$lower[.i]
    .hi <- .ui$iniDf$upper[.i]
    .lp <- stats::dnorm(.ui$iniDf$est[.i], .tab$mean, .tab$sd, log = TRUE) -
      log(stats::pnorm(.hi, .tab$mean, .tab$sd) - stats::pnorm(.lo, .tab$mean, .tab$sd))
    .expected <- -2 * sum(.lp)
    expect_equal(.refit("auto")$objective - .refit("none")$objective, .expected, tolerance = 1e-6)
    .fit2 <- .refit("auto", 1000L)
    expect_equal(.fit2$finalUi$iniDf$prior, .ui$iniDf$prior)
    ## a method without prior support refuses the model instead of ignoring it
    expect_error(
      suppressMessages(nlmixr2(.ui, nlmixr2data::theo_sd, "nlme", control = nlmeControl(verbose = FALSE))),
      "prior"
    )
  })
})
