nmTest({
  # Extended mu-referencing (.foceiAnalyticMuRefExtDirMap): a theta that acts only through an
  # eta-carrying individual parameter (dE/dtheta = c*dE/deta for every model expression,
  # c = dmu/dtheta free of etas, states and time) reuses the eta's sensitivities scaled by c,
  # whatever the (nonlinear) covariate model.

  .extMod <- function(clLine, extraIni = "", tcl = 1, err = "add(add.sd)", vLine = "v <- exp(tv + eta.v)") {
    .errIni <- if (grepl("^prop", err)) "prop.sd <- 0.1" else "add.sd <- 0.7"
    eval(parse(
      text = paste0(
        "function() { ini({ tka <- 0.45; tcl <- ",
        tcl,
        "; tv <- 3.45; ",
        extraIni,
        if (nzchar(extraIni)) "; " else "",
        "eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; ",
        .errIni,
        " });",
        " model({ ka <- exp(tka + eta.ka); ",
        clLine,
        "; ",
        vLine,
        ";",
        " d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center;",
        " cp <- center / v; cp ~ ",
        err,
        " }) }"
      )
    ))
  }
  .extUi <- function(f, constCovs = c("PMA", "WT")) {
    .ui <- rxode2::rxUiDecompress(f())
    rxode2::rxAssignControlValue(.ui, "foceiConstCovs", constCovs)
    .ui
  }
  # every eta plus every estimated structural theta that is not a plain mu-referenced typical value
  .extDirs <- function(ui) {
    .ini <- ui$iniDf
    .th <- .ini[!is.na(.ini$ntheta) & !.ini$fix & is.na(.ini$err), ]
    .eta <- .ini[!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2, ]
    c(
      paste0("ETA_", .eta$neta1, "_"),
      paste0("THETA_", .th$ntheta[!(.th$name %in% ui$muRefDataFrame$theta)], "_")
    )
  }
  .extMap <- function(ui) {
    .s <- ui$loadPruneSens
    .foceiAnalyticMuRefExtDirMap(
      ui,
      .s,
      rxode2::rxStateOde(.s),
      .extDirs(ui),
      list(),
      rxode2::rxGetControl(ui, "foceiConstCovs", NULL)
    )
  }
  .mat <- "cl <- exp(tcl + eta.cl) * PMA^exp(lhill) / (PMA^exp(lhill) + exp(ltm50)^exp(lhill))"
  .matIni <- "ltm50 <- 3.7; lhill <- 1.1"

  test_that("nonlinear covariate parameters and natural-scale typical values reuse the eta", {
    .m <- .extMap(.extUi(.extMod(.mat, .matIni)))
    expect_setequal(names(.m), c("THETA_4_", "THETA_5_"))
    expect_true(all(vapply(.m, function(x) x$etaDir, "") == "ETA_2_"))
    .m <- .extMap(.extUi(.extMod(
      "cl <- exp(tcl + eta.cl) * (1 + exp(lemax) * WT / (exp(lec50) + WT))",
      "lemax <- -0.7; lec50 <- 4.1"
    )))
    expect_setequal(names(.m), c("THETA_4_", "THETA_5_"))
    .m <- .extMap(.extUi(.extMod("cl <- exp(tcl + eta.cl) * (WT / 70)^wt.cl", "wt.cl <- 0.75")))
    expect_named(.m, "THETA_4_")
    .m <- .extMap(.extUi(.extMod("cl <- tcl * exp(eta.cl)", tcl = 2.7)))
    expect_named(.m, "THETA_2_")
    expect_equal(.m$THETA_2_$etaDir, "ETA_2_")
    # foceiControl(muRefExt = FALSE) turns the detection off
    .ui <- .extUi(.extMod(.mat, .matIni))
    rxode2::rxAssignControlValue(.ui, "muRefExt", FALSE)
    expect_length(.extMap(.ui), 0L)
    # a fixed theta may appear in the scale
    .m <- .extMap(.extUi(.extMod(.mat, "ltm50 <- 3.7; lhill <- fix(1.1)")))
    expect_named(.m, "THETA_4_")
  })

  test_that("reuse is refused when the identity cannot hold", {
    # time-varying covariate in the scale
    expect_length(.extMap(.extUi(.extMod(.mat, .matIni), constCovs = "WT")), 0L)
    # d(cl)/d(tcl) = 1 is not a constant multiple of d(cl)/d(eta.cl) = exp(eta.cl)
    expect_length(.extMap(.extUi(.extMod("cl <- exp(eta.cl) + tcl"))), 0L)
    # a function of the dose history changes within a subject, without a symbol to show it
    for (.fn in c("dosenum()", "tlast()", "tad()")) {
      expect_length(.extMap(.extUi(.extMod(paste0("cl <- exp(tcl) * (1 + 0.1 * ", .fn, ") + 0.3 * eta.cl")))), 0L)
      .ui <- .extUi(.extMod(paste0("cl <- exp(tcl + eta.cl + b * WT * ", .fn, ")"), "b <- 0.01"))
      expect_length(.foceiAnalyticCovDirMapConst(.ui, .extDirs(.ui)), 0L)
    }
    .ui <- .extUi(.extMod("cl <- exp(tcl + eta.cl + b * WT)", "b <- 0.01"))
    expect_named(.foceiAnalyticCovDirMapConst(.ui, .extDirs(.ui)), "THETA_4_")
    # eta.cl shared by cl and v: d/deta.cl moves v too, d/dlhill does not
    .m <- .extMap(.extUi(.extMod(.mat, .matIni, vLine = "v <- exp(tv + eta.v + 0.5 * eta.cl)")))
    expect_false(any(c("THETA_4_", "THETA_5_") %in% names(.m)))
    # one exponent on two parameters: d/dwt moves cl and v, d/deta.cl only cl
    .m <- .extMap(.extUi(.extMod(
      "cl <- exp(tcl + eta.cl) * (WT / 70)^wt",
      "wt <- 0.75",
      vLine = "v <- exp(tv + eta.v) * (WT / 70)^wt"
    )))
    expect_length(.m, 0L)
  })

  test_that("reuse is refused when the scale can have a pole in the parameter domain", {
    # scale (WT - 70) / (1 + crcl.cl * (WT - 70)): at 1 + crcl.cl * (WT - 70) == 0 the reused column
    # is Inf * 0 = NaN where the integrated one is finite
    expect_length(
      .extMap(.extUi(.extMod("cl <- exp(tcl + eta.cl) * (1 + crcl.cl * (WT - 70))", "crcl.cl <- 0.01"))),
      0L
    )
    expect_length(
      .extMap(.extUi(.extMod("cl <- exp(tcl + eta.cl) * (1 + emax * WT / (ec50 + WT))", "emax <- 0.5; ec50 <- 60"))),
      0L
    )
    # a divisor that stays positive keeps the reuse
    .m <- .extMap(.extUi(.extMod("cl <- exp(tcl + eta.cl) * (1 + exp(lemax) * WT)", "lemax <- -0.7")))
    expect_named(.m, "THETA_4_")
  })

  # solve the augmented model with and without the reuse at the same parameters
  .extCompare <- function(f, d, nStates = NULL, constCovs = c("PMA", "WT")) {
    .ui <- .extUi(f, constCovs)
    .dirs <- .extDirs(.ui)
    .ini <- .ui$iniDf
    .th <- .ini[!is.na(.ini$ntheta), ]
    .eta <- .ini[!is.na(.ini$neta1) & .ini$neta1 == .ini$neta2, ]
    .par <- c(
      stats::setNames(.th$est * 1.05 + 0.02, paste0("THETA_", .th$ntheta, "_")),
      stats::setNames(0.1 * (-1)^seq_len(nrow(.eta)) * seq_len(nrow(.eta)), paste0("ETA_", .eta$neta1, "_"))
    )
    .solve <- function(flag) {
      rxode2::rxAssignControlValue(.ui, "muRefExt", flag)
      .am <- .foceiAnalyticAugModelDirs(.ui, .dirs)
      list(
        n = length(rxode2::rxState(.am$augMod)),
        s = rxode2::rxSolve(.am$augMod, .par, d[d$ID == 3, ], returnType = "data.frame", atol = 1e-12, rtol = 1e-12)
      )
    }
    .on <- .solve(TRUE)
    .off <- .solve(FALSE)
    if (!is.null(nStates)) {
      expect_equal(c(.on$n, .off$n), nStates)
    }
    expect_lt(.on$n, .off$n)
    # the reuse changes how columns are computed, never which columns exist
    expect_setequal(
      grep("^rx_(f1|f2|rvar1|rvar2|rsig1)_", names(.on$s), value = TRUE),
      grep("^rx_(f1|f2|rvar1|rvar2|rsig1)_", names(.off$s), value = TRUE)
    )
    .cols <- grep("^rx_(f1|f2|rvar1|rvar2|rsig1)_.*THETA", names(.on$s), value = TRUE)
    # eta-only columns too: the reuse must leave them untouched
    for (.c in grep("^rx_(f1|f2|rvar1|rvar2|rsig1)_", names(.on$s), value = TRUE)) {
      expect_equal(.on$s[[.c]], .off$s[[.c]], tolerance = 1e-8, info = .c)
    }
    .cols
  }

  test_that("a dual scale 1 / (1 + b) is reused only when the bounds of b exclude the pole", {
    .dual <- "cl <- exp(tcl + eta.cl) * (1 + b)"
    # unbounded, or a bound that touches the pole b = -1: refused (the column would be Inf * 0)
    expect_length(.extMap(.extUi(.extMod(.dual, "b <- 0.2"))), 0L)
    expect_length(.extMap(.extUi(.extMod(.dual, "b <- c(-1, 0.2, 2)"))), 0L)
    expect_length(.extMap(.extUi(.extMod(.dual, "b <- c(-3, 0.2, 2)"))), 0L)
    # bounds keep 1 + b away from zero: served, with the eta's columns
    .m <- .extMap(.extUi(.extMod(.dual, "b <- c(-0.5, 0.2, 2)")))
    expect_named(.m, "THETA_4_")
    expect_equal(.m$THETA_4_$etaDir, "ETA_2_")
    .m <- .extMap(.extUi(.extMod(.dual, "b <- c(0.1, 3)")))
    expect_named(.m, "THETA_4_")
    # an upper bound below the pole also excludes it
    .m <- .extMap(.extUi(.extMod("cl <- exp(tcl + eta.cl) * (1 + b)", "b <- c(-5, -2, -1.5)")))
    expect_named(.m, "THETA_4_")
    # a negative summand can cancel a positive one: 1 + (1 + b)^3 vanishes at b = -2
    .b <- list(THETA_4_ = c(-3, -1.5), THETA_5_ = c(-2, -1.25))
    expect_false(.foceiMuRefExtPoleFree(1 / symengine::S("1 + (1 + THETA_4_)^3"), character(0), .b))
    .b$THETA_4_ <- c(0, 2)
    expect_false(.foceiMuRefExtPoleFree(1 / symengine::S("1 + (1 + THETA_4_)*(1 + THETA_5_)"), character(0), .b))
    expect_true(.foceiMuRefExtPoleFree(1 / symengine::S("1 + (2 + THETA_4_)^3"), character(0), .b))
    # a bound on the pole stays refused through the rounding of the interval endpoints
    expect_false(.foceiMuRefExtPoleFree(1 / symengine::S("1 - THETA_4_/49"), character(0), list(THETA_4_ = c(0, 49))))
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .extCompare(.extMod(.dual, "b <- c(-0.5, 0.2, 2)"), .d)
  })

  # Michaelis-Menten elimination with a weight exponent on vmax and km: D(E, theta) and c * D(E, eta) carry the same
  # exponent written as different sums, which cancel only once expanded inside the powers
  .mmMod <- function() {
    function() {
      ini({
        tka <- 0.45
        tvmax <- 1.2
        tkm <- 2.1
        wt.km <- 0.75
        wt.vmax <- 0.5
        eta.ka ~ 0.3
        eta.vmax ~ 0.2
        eta.km ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        vmax <- exp(tvmax + eta.vmax) * (WT / 70)^wt.vmax
        km <- exp(tkm + eta.km) * (WT / 70)^wt.km
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - vmax * center / (km + center)
        cp <- center
        cp ~ add(add.sd)
      })
    }
  }

  test_that("the deep expansion cancels exponent sums that expand() leaves", {
    .isZero <- function(.x) as.character(symengine::expand(.x)) == "0"
    .x <- symengine::S("exp(2 * (a + b) - a) - exp(a + 2 * b)")
    expect_false(.isZero(.x))
    expect_true(.isZero(.foceiMuRefExpandDeep(.x)))
    # the same inside log() and for a symbol as the base
    expect_true(.isZero(.foceiMuRefExpandDeep(symengine::S("log(2 * (a + b) - a) - log(a + 2 * b)"))))
    expect_true(.isZero(.foceiMuRefExpandDeep(symengine::S("w^(2 * (a + b) - a) - w^(a + 2 * b)"))))
    expect_false(.isZero(.foceiMuRefExpandDeep(symengine::S("exp(2 * (a + b) - a) - exp(a + b)"))))
    # nested shared subexpressions stop at the node limit instead of never finishing
    .x <- symengine::S("a")
    for (.i in 1:25) {
      .x <- .x / (symengine::S("k") + .x)
    }
    expect_error(.foceiMuRefExpandDeep(.x), "too large")
  })

  test_that("covariate exponents on both Michaelis-Menten parameters reuse their etas", {
    .m <- .extMap(.extUi(.mmMod()))
    expect_setequal(names(.m), c("THETA_4_", "THETA_5_"))
    expect_equal(.m$THETA_4_$etaDir, "ETA_3_")
    expect_equal(.m$THETA_5_$etaDir, "ETA_2_")
    expect_false(any(grepl("THETA", vapply(.m, function(x) x$scale, ""))))
    expect_length(.extMap(.extUi(.mmMod(), constCovs = character(0))), 0L)
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$WT <- 70 + 10 * sin(.d$ID)
    .extCompare(.mmMod(), .d)
  })

  test_that("the gradient with a reused nonlinear-elimination theta matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .res <- new.env()
    # an outer "optimizer" that only compares the gradient with central differences of the objective
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .x <- par + 0.01 * rep_len(c(1, -1), length(par))
      fn(.x)
      .res$g <- gr(.x)
      .res$fd <- vapply(
        seq_along(.x),
        function(i) {
          .h <- replace(0 * .x, i, 1e-4)
          (fn(.x + .h) - fn(.x - .h)) / 2e-4
        },
        numeric(1)
      )
      list(x = par, convergence = 0L, message = "hook")
    }
    .d <- nlmixr2data::theo_sd
    .d$WT <- 70 + 10 * sin(.d$ID)
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mmMod(),
      .d,
      "focei",
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        etaPolish = "none",
        sigdig = 10L,
        outerOpt = .hook,
        rxControl = rxode2::rxControl(cores = 1L, atol = 1e-10, rtol = 1e-10)
      )
    )))
    # the fit reused the covariate's eta and the gradient is the analytic one, not a difference fallback
    expect_true("WT" %in% .fit$control$foceiConstCovs)
    expect_gt(.fit$env$nAnalyticGradDirect, 0L)
    expect_equal(as.numeric(.res$g), .res$fd, tolerance = 1e-4)
  })

  test_that("reused sensitivity columns equal the full symbolic build", {
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$PMA <- 30 + 3 * .d$ID
    .d$WT <- 70 + 10 * sin(.d$ID)
    # maturation pair (cross curvature) with proportional error (variance columns)
    # the full grid stores each second-order pair once (#1802): 20 / 42 states where it stored 26 / 62.  Every
    # column of the solve is the same as the earlier layout's (checked to the last digit against the 26 / 62 build)
    .cols <- .extCompare(.extMod(.mat, .matIni, err = "prop(prop.sd)"), .d, nStates = c(20L, 42L))
    expect_true("rx_f2_THETA_4__THETA_5_" %in% .cols)
    expect_true(any(grepl("^rx_rvar2_.*THETA_4_", .cols)))
    # natural-scale typical value: c = 1/tcl, self curvature
    .cols <- .extCompare(.extMod("cl <- tcl * exp(eta.cl)", tcl = 2.7, err = "prop(prop.sd)"), .d)
    expect_true("rx_f2_THETA_2__THETA_2_" %in% .cols)
    # a mu-referenced covariate coefficient (theta-free scale) next to extended directions on
    # the same eta: mixed scales in the pair columns
    .cols <- .extCompare(
      .extMod(
        "cl <- exp(tcl + eta.cl + wt.cl * log(WT / 70)) * PMA^exp(lhill) / (PMA^exp(lhill) + exp(ltm50)^exp(lhill))",
        "wt.cl <- 0.75; ltm50 <- 3.7; lhill <- 1.1"
      ),
      .d
    )
    expect_true(all(c("rx_f2_THETA_4__THETA_5_", "rx_f2_THETA_5__THETA_6_") %in% .cols))
  })

  test_that("time-varying covariates: the typical value folds, the covariate effect does not", {
    # WT varies within the subject: c = 1/tcl folds, c = log(WT/70) for wt.cl does not
    .tv <- "cl <- tcl * exp(eta.cl) * (WT / 70)^wt.cl"
    .m <- .extMap(.extUi(.extMod(.tv, "wt.cl <- 0.75", tcl = 2.7), constCovs = "PMA"))
    expect_named(.m, "THETA_2_")
    expect_equal(.m$THETA_2_$etaDir, "ETA_2_")
    # with WT subject-constant both fold
    .m <- .extMap(.extUi(.extMod(.tv, "wt.cl <- 0.75", tcl = 2.7), constCovs = "WT"))
    expect_setequal(names(.m), c("THETA_2_", "THETA_4_"))
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$PMA <- 30 + 3 * .d$ID
    .d$WT <- 70 + 10 * sin(.d$ID) + 2 * .d$TIME
    .cols <- .extCompare(.extMod(.tv, "wt.cl <- 0.75", tcl = 2.7, err = "prop(prop.sd)"), .d, constCovs = "PMA")
    expect_true(all(c("rx_f1_THETA_2_", "rx_f1_THETA_4_", "rx_f2_THETA_2__THETA_4_") %in% .cols))
    # a maturation function of a subject-constant covariate next to a time-varying one
    .cols <- .extCompare(
      .extMod(paste0(.mat, " * (WT / 70)^wt.cl"), paste0(.matIni, "; wt.cl <- 0.75")),
      .d,
      constCovs = "PMA"
    )
    expect_true("rx_f2_THETA_4__THETA_6_" %in% .cols)
  })

  test_that("an eta shared by several parameters folds when the theta moves them as the eta does", {
    # eta.cl and the maturation thetas both act only through `base`, which drives cl and v
    .f <- .extMod(
      "base <- exp(tcl + eta.cl) * PMA^exp(lhill) / (PMA^exp(lhill) + exp(ltm50)^exp(lhill)); cl <- base",
      .matIni,
      vLine = "v <- exp(tv + eta.v) * base"
    )
    .m <- .extMap(.extUi(.f))
    expect_setequal(names(.m), c("THETA_4_", "THETA_5_"))
    expect_true(all(vapply(.m, function(x) x$etaDir, "") == "ETA_2_"))
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$PMA <- 30 + 3 * .d$ID
    .extCompare(.f, .d)
  })

  # the IOV-rewritten ui FOCEi estimates, with its occasion etas as subject-level etas
  .iovMod <- function(clLine, extraIni = "") {
    .f <- .extMod(clLine, paste0(extraIni, if (nzchar(extraIni)) "; ", "kappa.cl ~ 0.1 | occ"), tcl = 2.7)
    function() {
      .d <- .iovData()
      .state <- as.list(.uiIovEnv, all.names = TRUE)
      on.exit(.uiIovEnvRestore(.state))
      .uiApplyIov(rxode2::rxUiDecompress(.f()), "focei", .d, foceiControl())$ui
    }
  }
  .iovData <- function() {
    .d <- nlmixr2data::theo_sd
    .d$PMA <- 30 + 3 * .d$ID
    .d$occ <- ifelse(.d$TIME > 5, 2L, 1L)
    .d
  }

  test_that("IOV: a scale free of the occasion etas folds, one that reads them does not", {
    skip_if_not_installed("nlmixr2data")
    .ui <- .iovMod(paste0(sub("eta.cl)", "eta.cl + kappa.cl)", .mat, fixed = TRUE)), .matIni)()
    expect_true(.uiHasIov(.ui))
    .m <- .extMap(.extUi(function() .ui, constCovs = "PMA"))
    expect_setequal(names(.m), c("THETA_4_", "THETA_5_"))
    expect_true(all(vapply(.m, function(x) x$etaDir, "") == "ETA_2_"))
    # kappa outside the exp(): c = 1/tcl still holds whatever kappa is, so it folds
    .m <- .extMap(.extUi(.iovMod("cl <- tcl * exp(eta.cl) + kappa.cl"), constCovs = "PMA"))
    expect_named(.m, "THETA_2_")
    # c = 1/(tcl + kappa.cl) reads the occasion eta: refused
    expect_length(.extMap(.extUi(.iovMod("cl <- exp(eta.cl) * (tcl + kappa.cl)"), constCovs = "PMA")), 0L)
    # b folds onto the occasion eta only with scale 1/|magnitude|, which has a pole at its lower bound 0
    .m <- .extMap(.extUi(.iovMod("cl <- tcl * exp(eta.cl) + kappa.cl + b * (occ == 1)", "b <- 0.1"), constCovs = "PMA"))
    expect_false("THETA_4_" %in% names(.m))
    expect_true("THETA_2_" %in% names(.m))
    .d <- .iovData()
    .cols <- .extCompare(
      .iovMod(paste0(sub("eta.cl)", "eta.cl + kappa.cl)", .mat, fixed = TRUE)), .matIni),
      .d,
      constCovs = "PMA"
    )
    expect_true("rx_f2_THETA_4__THETA_5_" %in% .cols)
    .cols <- .extCompare(.iovMod("cl <- tcl * exp(eta.cl) + kappa.cl"), .d, constCovs = "PMA")
    expect_true("rx_f2_THETA_2__THETA_2_" %in% .cols)
  })

  test_that("IOV: the analytic outer gradient is the same with and without the fold", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- .iovData()
    .ctl <- foceiControl(
      fast = TRUE,
      maxOuterIterations = 0L,
      maxInnerIterations = 1000L,
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      compress = FALSE,
      rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11)
    )
    .f <- .extMod(
      paste0(sub("eta.cl)", "eta.cl + kappa.cl)", .mat, fixed = TRUE)),
      paste0(.matIni, "; kappa.cl ~ 0.1 | occ")
    )
    # record what the fit's own augmented build folds (a cached build would skip the map)
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    .folded <- character(0)
    .map <- .foceiAnalyticMuRefExtDirMap
    local_mocked_bindings(.foceiAnalyticMuRefExtDirMap = function(...) {
      .r <- .map(...)
      .folded <<- c(.folded, names(.r))
      .r
    })
    .fit <- .nlmixr(.f, .d, "focei", control = .ctl)
    expect_gt(.fit$env$nAnalyticGradDirect, 0)
    expect_true(all(c("THETA_4_", "THETA_5_") %in% .folded))
    .g <- .foceiGradDirect(.fit)
    .ctlOff <- .ctl
    .ctlOff$muRefExt <- FALSE
    .fitOff <- .nlmixr(.f, .d, "focei", control = .ctlOff)
    expect_equal(.foceiGradDirect(.fitOff), .g, tolerance = 1e-8)
  })

  test_that("reuse through a dosing modifier keeps the jump sensitivities", {
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$WT <- 70 + 10 * sin(.d$ID)
    .f <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tlag <- -1; wt.lag <- -0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.lag ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        lagD <- exp(tlag + eta.lag) * (1 + exp(wt.lag) * WT / 70)
        d/dt(depot) <- -ka * depot
        alag(depot) <- lagD
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .m <- .extMap(.extUi(.f, constCovs = "WT"))
    expect_named(.m, "THETA_5_")
    expect_equal(.m$THETA_5_$etaDir, "ETA_4_")
    .extCompare(.f, .d, constCovs = "WT")
  })

  test_that("reuse is refused for delay(), unmaterialized ODEs and error-model thetas", {
    # delay() with the default history: no rx__pastRhs_ variable, only the delay() call
    .ui <- .extUi(eval(parse(
      text = sub(
        "d/dt(center) <- ka * depot",
        "d/dt(center) <- ka * delay(depot, 0.5)",
        paste(deparse(.extMod(.mat, .matIni)), collapse = "\n"),
        fixed = TRUE
      )
    )))
    expect_length(.extMap(.ui), 0L)
    # an ODE right-hand side missing from the pruned env (matExp()/indLin() before .rxJacobian)
    .ui <- .extUi(.extMod(.mat, .matIni))
    .s <- .ui$loadPruneSens
    rm(list = "rx__d_dt_center__", envir = .s)
    expect_length(
      .foceiAnalyticMuRefExtDirMap(.ui, .s, rxode2::rxStateOde(.s), .extDirs(.ui), list(), c("PMA", "WT")),
      0L
    )
    # mtime() right-hand sides are outside the proof
    .ui <- .extUi(.extMod(.mat, .matIni))
    .s <- .ui$loadPruneSens
    expect_true(
      length(.foceiAnalyticMuRefExtDirMap(.ui, .s, rxode2::rxStateOde(.s), .extDirs(.ui), list(), c("PMA", "WT"))) > 0L
    )
    assign("..mtime", "mtime(rx_t1_) <- exp(ltm50)", envir = .s)
    expect_length(
      .foceiAnalyticMuRefExtDirMap(.ui, .s, rxode2::rxStateOde(.s), .extDirs(.ui), list(), c("PMA", "WT")),
      0L
    )
    # an error-model theta is never reused, even when offered as a direction
    .ui <- .extUi(.extMod("cl <- tcl * exp(eta.cl)", tcl = 2.7, err = "prop(prop.sd)"))
    .s <- .ui$loadPruneSens
    .sg <- paste0("THETA_", .ui$iniDf$ntheta[.ui$iniDf$name == "prop.sd"], "_")
    .m <- .foceiAnalyticMuRefExtDirMap(.ui, .s, rxode2::rxStateOde(.s), c(.extDirs(.ui), .sg), list(), character(0))
    expect_false(.sg %in% names(.m))
    expect_true("THETA_2_" %in% names(.m))
  })

  test_that("the analytic outer gradient with extended directions matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d$PMA <- 30 + 3 * .d$ID
    .ctl <- foceiControl(
      fast = TRUE,
      maxOuterIterations = 0L,
      maxInnerIterations = 1000L,
      epsilon = 1e-10,
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      compress = FALSE,
      rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11)
    )
    .f <- .extMod(.mat, .matIni)
    .fit <- .nlmixr(.f, .d, "focei", control = .ctl)
    expect_gt(.fit$env$nAnalyticGradDirect, 0)
    # the fit saw PMA as subject-constant, so the maturation thetas were reused
    .cc <- .fit$control$foceiConstCovs
    expect_true("PMA" %in% .cc)
    expect_gt(length(.extMap(.extUi(.f, constCovs = .cc))), 0L)
    .g <- .foceiGradDirect(.fit)
    # the full build (no reuse) gives the same analytic gradient
    .ctlOff <- .ctl
    .ctlOff$muRefExt <- FALSE
    .fitOff <- .nlmixr(.f, .d, "focei", control = .ctlOff)
    expect_false(.fitOff$control$muRefExt)
    expect_equal(.foceiGradDirect(.fitOff), .g, tolerance = 1e-8)
    .ui <- .fit$finalUi
    .objAt <- function(ui) .nlmixr(ui, .d, "focei", control = .ctl)$objf
    .h <- 1e-4
    expect_equal(
      .g[["ltm50"]],
      (.objAt(rxode2::ini(.ui, ltm50 = 3.7 + .h)) - .objAt(rxode2::ini(.ui, ltm50 = 3.7 - .h))) / (2 * .h),
      tolerance = 1e-3
    )
    expect_equal(
      .g[["lhill"]],
      (.objAt(rxode2::ini(.ui, lhill = 1.1 + .h)) - .objAt(rxode2::ini(.ui, lhill = 1.1 - .h))) / (2 * .h),
      tolerance = 1e-3
    )
  })
})
