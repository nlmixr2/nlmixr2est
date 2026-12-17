nmTest({
  # rxUse references every ini() parameter so each variant parses
  .modeledResidUi <- function(errLine, body = "", ini = "") {
    .txt <- sprintf(
      "function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        add.sd <- 0.7; prop.sd <- 0.1; pw <- 1; lam <- 0.5; cov.sd <- 0.001
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.sd ~ 0.1
        %s
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        cp <- linCmt()
        rxUse1 <- add.sd; rxUse2 <- prop.sd; rxUse3 <- pw; rxUse4 <- lam
        rxUse5 <- cov.sd; rxUse6 <- exp(eta.sd)
        %s
        %s
      })
    }",
      ini,
      body,
      errLine
    )
    rxode2::rxode2(eval(parse(text = .txt)))
  }
  .hook <- function(ui) {
    suppressWarnings(.preProcessSaemModeledResid(ui, "saem", NULL, NULL)$ui)
  }
  .lines <- function(ui) vapply(ui$lstExpr, deparse1, character(1))

  test_that("modeled residual components are detected per endpoint", {
    .ui <- .modeledResidUi("cp ~ add(a)", "a <- add.sd * exp(eta.sd)")
    expect_equal(.saemModeledResidualCond(.ui), "cp")
    .ui <- .modeledResidUi("cp ~ add(a)", "a <- add.sd + WT * cov.sd")
    expect_equal(.saemModeledResidualCond(.ui), "cp")
    .ui <- .modeledResidUi("cp ~ add(add.sd) + prop(b)", "b <- prop.sd * exp(eta.sd)")
    expect_equal(.saemModeledResidualCond(.ui), "cp")
    .ui <- .modeledResidUi("cp ~ add(add.sd) + pow(prop.sd, c2)", "c2 <- pw + cov.sd * WT")
    expect_equal(.saemModeledResidualCond(.ui), "cp")
    .ui <- .modeledResidUi("cp ~ add(add.sd) + boxCox(l2)", "l2 <- lam + WT * cov.sd")
    expect_equal(.saemModeledResidualCond(.ui), "cp")
  })

  test_that("unlocatable residual errors name the endpoint and argument (#1516)", {
    .ui <- .modeledResidUi(
      "cp ~ add(addErr) + prop(propErr)",
      "addErr <- add.sd; propErr <- 0"
    )
    expect_error(
      .ui$saemResNames,
      "endpoint 'cp': error argument(s) 'addErr', 'propErr' not in ini()",
      fixed = TRUE
    )
    .ui <- .modeledResidUi("cp ~ add(add.sd) + prop(prop.sd)")
    expect_equal(.ui$saemResNames, c("add.sd", "prop.sd"))
    expect_equal(
      .saemResItemMsg(data.frame(cond = "cp", a = NA_character_), 1L),
      "endpoint 'cp': cannot locate residual error parameter(s) in ini()"
    )
  })

  test_that("plain theta residual components are not promoted", {
    .ui <- .modeledResidUi("cp ~ add(add.sd) + prop(prop.sd)")
    expect_equal(.saemModeledResidualCond(.ui), character(0))
    expect_false(.saemGeneralLik(.ui))
    expect_equal(.ui$saemResMod, 4L)
    expect_null(.preProcessSaemModeledResid(.ui, "saem", NULL, NULL))
  })

  test_that("the saem hook rewrites a modeled residual to its + dnorm() twin", {
    nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi <- NULL
    on.exit(nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi <- NULL, add = TRUE)
    .ui <- .modeledResidUi("cp ~ add(a)", "a <- add.sd * exp(eta.sd)")
    expect_null(.preProcessSaemModeledResid(.ui, "focei", NULL, NULL))
    expect_warning(
      expect_warning(
        expect_warning(
          .new <- .preProcessSaemModeledResid(.ui, "saem", NULL, NULL)$ui,
          "modeled residual error for 'cp'"
        ),
        "temporary eta for eta-less likelihood theta"
      ),
      "MCMC nu raised to c(4, 4, 4)",
      fixed = TRUE
    )
    expect_equal(as.character(.new$predDf$distribution), "dnorm")
    expect_equal(.new$saemResMod, 0L)
    expect_true("a <- add.sd * exp(eta.sd)" %in% .lines(.new))
    expect_match(paste(deparse(.new$saemModel0), collapse = "\n"), "llikNorm", fixed = TRUE)
    # the model as written is kept for the reported fit
    expect_equal(nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi$lstExpr, .ui$lstExpr)
    nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi <- NULL
    .twin <- .hook(.modeledResidUi("cp ~ add(a) + dnorm()", "a <- add.sd * exp(eta.sd)"))
    expect_equal(.new$saemModel0, .twin$saemModel0)
  })

  test_that("a covariate on a residual theta without an eta stays in the model", {
    .ui <- .modeledResidUi("cp ~ add(a)", "a <- add.sd + WT * cov.sd")
    expect_equal(.ui$muRefCovariateDataFrame$covariateParameter, "cov.sd")
    .new <- .hook(.ui)
    expect_equal(nrow(.new$saemMuRefCovariateDataFrame), 0L)
    expect_true("WT" %in% .new$saemInPars)
    expect_true(all(c("rxBoundedTr.add.sd", "rxBoundedTr.cov.sd") %in% .new$saemParamsToEstimate))
    expect_true("a <- add.sd + WT * cov.sd" %in% .lines(.new))
  })

  test_that("a transform lambda gets an unbounded temporary eta", {
    .spec <- .saemPseudoEtaThetas(.modeledResidUi("cp ~ add(add.sd) + boxCox(lam) + dnorm()"))
    expect_equal(.spec$lower[.spec$theta == "lam"], -Inf)
    expect_equal(.spec$upper[.spec$theta == "lam"], Inf)
    .ui <- .hook(.modeledResidUi("cp ~ add(add.sd) + boxCox(l2)", "l2 <- lam + WT * cov.sd"))
    expect_true("rx.eta.lam" %in% .ui$iniDf$name)
    .ui <- .hook(.modeledResidUi("cp ~ add(a) + yeoJohnson(lam)", "a <- add.sd * exp(eta.sd)"))
    expect_true("rx.eta.lam" %in% .ui$iniDf$name)
  })

  test_that("temporary-eta thetas are named for the saem kernel", {
    .ui <- .hook(.modeledResidUi("cp ~ add(add.sd) + boxCox(lam) + dnorm()"))
    expect_setequal(.saemPseudoEtaThetaNames(.ui), c("rxBoundedTr.add.sd", "rxBoundedTr.lam"))
    expect_equal(.saemPseudoEtaThetaNames(.modeledResidUi("cp ~ add(add.sd)")), character(0))
  })

  test_that("temporary-eta phi1 columns are indexed for the saem kernel", {
    .ui <- .hook(.modeledResidUi("cp ~ add(add.sd) + boxCox(lam) + dnorm()"))
    # phi1 is tka, tcl, then the two temporary-eta thetas
    expect_equal(.saemPseudoPhi1Ix(.ui), c(2L, 3L))
    expect_length(.saemPseudoPhi1Ix(.modeledResidUi("cp ~ add(add.sd)")), 0L)
  })

  test_that("propF()/powF() prediction variables do not promote the endpoint", {
    .ui <- .modeledResidUi("cp ~ propF(prop.sd, f2)", "f2 <- 1")
    expect_equal(.saemModeledResidualCond(.ui), character(0))
    .ui <- .modeledResidUi("cp ~ powF(prop.sd, pw, f2)", "f2 <- 1")
    expect_equal(.saemModeledResidualCond(.ui), character(0))
  })

  test_that("the temporary eta scale follows the likelihood argument's range", {
    # a theta that IS the argument takes the argument's range
    .s <- .saemPseudoEtaThetas(.modeledResidUi("cp ~ add(add.sd) + dnorm()"))
    expect_equal(.s$theta, "add.sd")
    expect_equal(c(.s$lower, .s$upper), c(0, Inf))
    .s <- .saemPseudoEtaThetas(.hook(.modeledResidUi("cp ~ add(a)", "a <- add.sd")))
    expect_equal(nrow(.s), 0L) # already carries its temporary eta
    .new <- .hook(.modeledResidUi("cp ~ add(a)", "a <- add.sd"))
    expect_true("add.sd <- exp(rxBoundedTr.add.sd + rx.eta.add.sd)" %in% .lines(.new))
    expect_equal(.new$iniDf$est[.new$iniDf$name == "rxBoundedTr.add.sd"], log(0.7))
    expect_true(any(
      .new$muRefDataFrame$theta == "rxBoundedTr.add.sd" &
        .new$muRefDataFrame$eta == "rx.eta.add.sd"
    ))
    expect_equal(.new$boundedTransforms[[1]]$type, "lower_exp")
    # a theta inside an expression uses its own bounds: unbounded -> additive
    .new <- .hook(.modeledResidUi("cp ~ add(a)", "a <- add.sd * exp(eta.sd)"))
    expect_true("add.sd <- rxBoundedTr.add.sd + rx.eta.add.sd" %in% .lines(.new))
    expect_equal(.new$boundedTransforms[[1]]$type, "identity")
    # ... and a bounded theta inside an expression uses those bounds
    .new <- .hook(.modeledResidUi(
      "cp ~ add(a)",
      "a <- add.sd * exp(eta.sd) + WT * cov2",
      ini = "cov2 <- c(0, 0.01, 1)"
    ))
    expect_true("cov2 <- expit(rxBoundedTr.cov2 + rx.eta.cov2, 0, 1)" %in% .lines(.new))
    # t() degrees of freedom and a binomial probability
    .ui <- .modeledResidUi("cp ~ add(add.sd) + dt(nu)", ini = "nu <- 5")
    .s <- .saemPseudoEtaThetas(.ui)
    expect_equal(c(.s$lower[.s$theta == "nu"], .s$upper[.s$theta == "nu"]), c(0, Inf))
    .ub <- rxode2::rxode2(function() {
      ini({ tp <- 0; p <- 0.3; eta.p ~ 0.1 })
      model({ q <- expit(tp + eta.p); dv ~ dbinom(10, p) })
    })
    .s <- .saemPseudoEtaThetas(.ub)
    expect_equal(.s$theta, "p")
    expect_equal(c(.s$lower, .s$upper), c(0, 1))
  })

  test_that("temporary eta lines stay mu-referenced for every range", {
    .ui <- .modeledResidUi("cp ~ add(add.sd) + dnorm()")
    for (.r in list(c(0, Inf), c(0.1, Inf), c(-Inf, 5), c(0.1, 3), c(-Inf, Inf))) {
      .new <- .saemAddPseudoEtas(.ui, data.frame(theta = "add.sd", lower = .r[1], upper = .r[2]))
      expect_true(any(.new$muRefDataFrame$eta == "rx.eta.add.sd"), info = paste(.r, collapse = ","))
      expect_false("rx.eta.add.sd" %in% .new$nonMuEtas, info = paste(.r, collapse = ","))
    }
    .new <- .saemAddPseudoEtas(.ui, data.frame(theta = "add.sd", lower = 0.1, upper = Inf))
    expect_true(all(
      c("rx.l.add.sd <- exp(rxBoundedTr.add.sd + rx.eta.add.sd)", "add.sd <- 0.1 + rx.l.add.sd") %in% .lines(.new)
    ))
  })

  test_that("temporary etas skip mu-referenced, fixed, count and prediction thetas", {
    expect_equal(
      nrow(.saemPseudoEtaThetas(.hook(
        .modeledResidUi("cp ~ add(a)", "a <- exp(lam + eta.sd)")
      ))),
      0L
    )
    .s <- .saemPseudoEtaThetas(.modeledResidUi("cp ~ add(a) + dnorm()", "a <- add.sd * cp"))
    expect_equal(.s$theta, "add.sd")
    .uf <- rxode2::rxode2(function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- fixed(0.7); eta.ka ~ 0.6; eta.cl ~ 0.3 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
              cp <- linCmt(); cp ~ add(add.sd) + dnorm() })
    })
    expect_equal(nrow(.saemPseudoEtaThetas(.uf)), 0L)
    .ub <- rxode2::rxode2(function() {
      ini({ tp <- 0; n <- 10; p <- 0.3; eta.p ~ 0.1 })
      model({ q <- expit(tp + eta.p); dv ~ dbinom(n, p) })
    })
    expect_equal(.saemPseudoEtaThetas(.ub)$theta, "p")
    expect_equal(nrow(.saemPseudoEtaThetas(.modeledResidUi("cp ~ add(add.sd)"))), 0L)
  })

  test_that("ll() thetas informing the likelihood get temporary etas", {
    .ul <- rxode2::rxode2(function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tka.wt <- 0.01; lsd <- log(0.7)
        eta.ka ~ 0.6; eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + tka.wt * WT + eta.ka)
        cl <- exp(tcl + eta.cl); v <- exp(tv)
        sd <- exp(lsd)
        cp <- linCmt()
        ll(err) ~ -log(sd) - 0.5 * log(2 * pi) - 0.5 * ((DV - cp) / sd)^2
      })
    })
    .s <- .saemPseudoEtaThetas(.ul)
    # only the scale: tv feeds the linCmt() prediction, tka has an eta (#1812)
    expect_equal(.s$theta, "lsd")
    expect_true(all(is.infinite(c(.s$lower, .s$upper))))
    .new <- .hook(.ul)
    expect_true("rx.eta.lsd" %in% .new$iniDf$name)
    expect_false("rx.eta.tv" %in% .new$iniDf$name)
    expect_true("tka.wt" %in% .new$iniDf$name)
    expect_length(.new$nonMuEtas, 0L)
  })

  test_that("ll() thetas behind an ODE state stay structural (#1812)", {
    .uo <- rxode2::rxode2(function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        ll(cp) ~ -log(add.sd) - 0.5 * log(2 * pi) - 0.5 * ((DV - center / v) / add.sd)^2
      })
    })
    expect_equal(.saemPseudoEtaThetas(.uo)$theta, "add.sd")
  })

  test_that("each ll() endpoint keeps its own scale's temporary eta (#1812)", {
    .u2 <- rxode2::rxode2(function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; te <- 0.1; lsd1 <- 0; lsd2 <- 0
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        sd1 <- exp(lsd1); sd2 <- exp(lsd2)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ef <- te * cp
        ll(cp) ~ -log(sd1) - 0.5 * ((DV - cp) / sd1)^2
        ll(ef) ~ -log(sd2) - 0.5 * ((DV - ef) / sd2)^2
      })
    })
    # te feeds the second endpoint's prediction, so it stays structural
    expect_setequal(.saemPseudoEtaThetas(.u2)$theta, c("lsd1", "lsd2"))
  })

  test_that("each modeled endpoint's residual theta gets a temporary eta", {
    .u <- rxode2::rxode2(function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add1 <- 0.1; add2 <- 0.2
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta1 ~ 0.1; eta2 ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
              cp <- linCmt(); cp2 <- 2 * cp
              a1 <- add1 * exp(eta1)
              cp ~ add(a1)
              a2 <- add2 * exp(eta2)
              cp2 ~ add(a2) })
    })
    .new <- .hook(.u)
    expect_equal(as.character(.new$predDf$distribution), c("dnorm", "dnorm"))
    expect_equal(sum(grepl("~.*dnorm\\(\\)", .lines(.new))), 2L)
    # the first error line must not read as an assignment that hides add1
    expect_true(all(c("rx.eta.add1", "rx.eta.add2") %in% .new$iniDf$name))
  })

  test_that("temporary-eta transforms survive the bounded-transform hook", {
    .u <- rxode2::rxode2(function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; t1 <- c(0, 1, 2); add.sd <- 0.1
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.sd ~ 0.1 })
      model({ ka <- exp(tka + eta.ka) * t1; cl <- exp(tcl + eta.cl); v <- exp(tv)
              cp <- linCmt(); a <- add.sd * exp(eta.sd); cp ~ add(a) })
    })
    .new <- .hook(.u)
    .stash <- .new$boundedTransforms
    .bt <- suppressWarnings(.preProcessBoundedTransform(.new, "saem", NULL, saemControl())$ui)
    .names <- function(ui) vapply(ui$boundedTransforms, function(tr) tr$name, character(1))
    # the bounded-transform hook keeps the earlier transforms with the user's
    expect_setequal(.names(.bt), c("t1", "add.sd"))
    # ... and saem's restore adds nothing twice
    .bt <- .saemRestorePseudoTransforms(.bt, .stash)
    expect_setequal(.names(.bt), c("t1", "add.sd"))
    .bt <- .saemRestorePseudoTransforms(.bt, .stash)
    expect_length(.bt$boundedTransforms, 2L)
    # a ui that already carries the component (set directly, as nlmixr2Est0 does) and is
    # then compressed must still accept the merge
    .d <- rxode2::rxUiDecompress(suppressWarnings(
      .preProcessBoundedTransform(.new, "saem", NULL, saemControl())$ui
    ))
    .d$boundedTransforms <- .d$boundedTransforms
    .d <- .saemRestorePseudoTransforms(rxode2::rxUiCompress(.d), .stash)
    expect_setequal(.names(.d), c("t1", "add.sd"))
  })

  test_that("a bounded structural theta and a temporary eta are both back-transformed", {
    .m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; t1 <- c(0, 1, 2); add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.sd ~ 0.1 })
      model({ ka <- exp(tka + eta.ka) * t1; cl <- exp(tcl + eta.cl); v <- exp(tv)
              cp <- linCmt(); a <- add.sd * exp(eta.sd); cp ~ add(a) })
    }
    .f <- suppressWarnings(.nlmixr(
      .m,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(nBurn = 10, nEm = 10, seed = 42L, print = 0L, covMethod = "", calcTables = FALSE)
    ))
    expect_true(all(c("t1", "add.sd") %in% names(fixef(.f))))
    expect_false(any(grepl("^rx", names(fixef(.f)))))
    expect_true(fixef(.f)[["t1"]] > 0 && fixef(.f)[["t1"]] < 2)
  })

  test_that("a transformed likelihood endpoint carries its log-Jacobian in saem", {
    # deparse() wraps long lines, so compare without whitespace
    .jac <- "log(rxTBSd(DV,rx_lambda_,rx_yj_,rx_low_,rx_hi_))"
    .txt <- function(ui) gsub("[[:space:]]+", "", paste(deparse(ui$saemModel0), collapse = ""))
    .ub <- .modeledResidUi("cp ~ add(add.sd) + boxCox(lam) + dnorm()")
    expect_match(.txt(.ub), .jac, fixed = TRUE)
    .ul <- .modeledResidUi("cp ~ lnorm(add.sd) + dnorm()")
    expect_match(.txt(.ul), .jac, fixed = TRUE)
    # an untransformed endpoint has no Jacobian to add
    expect_false(grepl("rxTBSd", .txt(.modeledResidUi("cp ~ add(add.sd) + dnorm()")), fixed = TRUE))
    # the table model keeps the mean form (#1084), so no likelihood term there
    expect_false(grepl("rxTBSd", paste(deparse(.ub$saemModelPred0), collapse = "\n"), fixed = TRUE))
  })

  test_that("dnorm() is inserted before a | condition", {
    expect_equal(.saemAddDnormToErrLine(quote(cp ~ add(a) | cp)), quote(cp ~ add(a) + dnorm() | cp))
    expect_equal(.saemAddDnormToErrLine(quote(cp ~ add(add.sd) + prop(b))), quote(cp ~ add(add.sd) + prop(b) + dnorm()))
  })

  mMod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.sd ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      cp <- linCmt()
      a <- add.sd * exp(eta.sd)
      cp ~ add(a)
    })
  }
  mDnorm <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.sd ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      cp <- linCmt()
      a <- add.sd * exp(eta.sd)
      cp ~ add(a) + dnorm()
    })
  }

  test_that("saem fits a modeled residual exactly as its + dnorm() twin", {
    ctl <- saemControl(nBurn = 20, nEm = 20, seed = 42L, print = 0L, covMethod = "")
    fM <- .nlmixr(mMod, nlmixr2data::theo_sd, est = "saem", control = ctl)
    fD <- .nlmixr(mDnorm, nlmixr2data::theo_sd, est = "saem", control = ctl)
    expect_true(any(grepl("modeled residual error for 'cp'", fM$runInfo, fixed = TRUE)))
    expect_true(any(grepl("temporary eta for eta-less likelihood theta(s): add.sd", fM$runInfo, fixed = TRUE)))
    expect_equal(fixef(fM), fixef(fD))
    expect_equal(fM$omega, fD$omega)
    expect_equal(fM$objf, fD$objf)
    for (.f in list(fM, fD)) {
      # the temporary eta is gone and the model is reported as written
      expect_false(any(grepl(
        "^rx[.](eta|l)[.]|^rxBoundedTr",
        c(names(.f), names(.f$eta), rownames(.f$omega), names(fixef(.f)))
      )))
      expect_true("add.sd" %in% names(fixef(.f)))
      expect_false(any(grepl("^rx", .f$finalUi$iniDf$name)))
      # the table reports the prediction, not the log-density (#1084)
      .d <- as.data.frame(.f)
      expect_equal(.d$IPRED, .d$cp)
      expect_equal(.d$IRES, .d$DV - .d$IPRED)
      expect_equal(.d$IWRES, .d$IRES / .d$a)
    }
    expect_equal(fM$finalUi$lstExpr, rxode2::rxode2(mMod)$lstExpr)
  })
})
