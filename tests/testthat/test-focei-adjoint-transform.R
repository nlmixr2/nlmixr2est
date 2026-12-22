nmTest({
  # foceiControl(adjointGrad = TRUE) with a transformed DV (#1667): f, R and the data are on the
  # transformed scale, so a fixed transform needs nothing more than the untransformed route.  An
  # estimated lambda also moves the data, y = tbs(DV, lambda), and adds the transform Jacobian.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  # a dose-time observation has f = 0, which the log transform floors: keep the observations after the dose
  .d <- nlmixr2data::theo_sd
  .d <- .d[.d$EVID != 0 | .d$TIME > 0, ]

  .base <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .ctl <- function(adj, interaction, ...) {
    foceiControl(
      ...,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      interaction = interaction,
      etaPolish = "none",
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
    )
  }
  # the fit and its messages
  .fitMsg <- function(mod, ctl, dat = .d) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }

  .cases <- list(
    lnorm = function() suppressMessages(.base() |> model(cp ~ lnorm(add.sd))),
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- fix(0.5)))
    },
    yeoJohnson = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + yeoJohnson(lam)) |> ini(lam <- fix(0.5)))
    }
  )

  for (.n in names(.cases)) {
    test_that(paste0("a fixed ", .n, " transform takes the adjoint route, FOCEI and FOCE"), {
      .skipAdj()
      .m <- .cases[[.n]]()
      for (.int in c(TRUE, FALSE)) {
        .r1 <- .fitMsg(.m, .ctl(TRUE, .int))
        .r0 <- .fitMsg(.m, .ctl(FALSE, .int))
        expect_false(any(grepl("fitting as with adjointGrad = FALSE", .r1$msg)))
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_equal(.r1$fit$env$nAdjCheck[["failed"]], 0L)
        expect_equal(.r0$fit$env$nAdjSeeded, 0L)
        .g1 <- .foceiGradDirect(.r1$fit)
        expect_false(is.null(.g1))
        expect_equal(.g1, .foceiGradDirect(.r0$fit), tolerance = 1e-6)
      }
    })
  }

  .lamCases <- list(
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- 0.5))
    },
    yeoJohnson = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + yeoJohnson(lam)) |> ini(lam <- 0.5))
    },
    boxCoxProp = function() {
      suppressMessages(
        .base() |> model(cp ~ add(add.sd) + prop(prop.sd) + boxCox(lam)) |> ini(lam <- 0.5, prop.sd <- 0.1)
      )
    },
    # an eta without a mu-referenced theta: the lambda's direction is not its theta position
    nonMu = function() {
      suppressMessages(
        .base() |>
          model(ka <- exp(tka) + eta.ka) |>
          ini(eta.ka ~ 0.1) |>
          model(cp ~ add(add.sd) + boxCox(lam)) |>
          ini(lam <- 0.5)
      )
    }
  )
  # central difference of the objective in one theta, the etas re-optimized at each side
  .fdTheta <- function(fit, p, h = 1e-4) {
    .og <- function(dl) {
      .th <- fit$theta
      .th[p] <- .th[p] + dl
      suppressMessages(suppressWarnings(nlmixr2ObjGrad(fit, theta = .th)))$objective
    }
    (.og(h) - .og(-h)) / (2 * h)
  }

  for (.n in names(.lamCases)) {
    test_that(paste0("an estimated ", .n, " lambda takes the adjoint route, FOCEI and FOCE"), {
      .skipAdj()
      .m <- .lamCases[[.n]]()
      for (.int in c(TRUE, FALSE)) {
        .r1 <- .fitMsg(.m, .ctl(TRUE, .int))
        .r0 <- .fitMsg(.m, .ctl(FALSE, .int))
        expect_false(any(grepl("fitting as with adjointGrad = FALSE", .r1$msg)))
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_equal(.r1$fit$env$nAdjCheck[["failed"]], 0L)
        .g1 <- .foceiGradDirect(.r1$fit)
        expect_false(is.null(.g1))
        expect_equal(.g1, .foceiGradDirect(.r0$fit), tolerance = 1e-6)
        expect_equal(.g1[["lam"]], .fdTheta(.r0$fit, "lam"), tolerance = 1e-4)
      }
    })
  }

  for (.n in c("boxCox", "yeoJohnson")) {
    test_that(paste0("an estimated ", .n, " lambda keeps the Jacobian term of subjects rxode2 refuses"), {
      .skipAdj()
      skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
      on.exit(Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE"), add = TRUE)
      .m <- .lamCases[[.n]]()
      # under FOCE the eta Newton step meets the refusal first
      for (.int in c(TRUE, FALSE)) {
        Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE")
        .r0 <- .fitMsg(.m, .ctl(FALSE, .int))
        # two subjects refused (0-based ids): they take the forward gradient, the others stay on the adjoint
        Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = "1:99,4:99")
        .r1 <- .fitMsg(.m, .ctl(TRUE, .int))
        .g1 <- .foceiGradDirect(.r1$fit)
        Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE")
        expect_equal(.r1$fit$env$nAdjFwdInd, 2L)
        expect_equal(.r1$fit$env$nOuterFdInd, 0L)
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_equal(.g1, .foceiGradDirect(.r0$fit), tolerance = 1e-6)
        # the refused subjects' Jacobian term is in the lambda's gradient
        expect_equal(.g1[["lam"]], .fdTheta(.r0$fit, "lam"), tolerance = 1e-4)
        .chk <- .r1$msg[grepl("reversal check ran on", .r1$msg)]
        expect_match(.chk, "by the forward analytic gradient, 0 by the per-subject finite difference")
      }
    })
  }

  test_that("an estimated lambda with M3 censored rows (CENS, no LIMIT) takes the adjoint route", {
    .skipAdj()
    # the censored likelihood reads the transformed limit through y - f too
    .dc <- .d
    .dc$CENS <- ifelse(.dc$EVID == 0 & .dc$DV < 3, 1L, 0L)
    .dc$DV[.dc$CENS == 1L] <- 3
    # boxCoxProp under FOCE: the variance frozen at eta = 0 (the eta = 0 solve) with censored rows
    for (.m in list(.lamCases$boxCox(), .lamCases$boxCoxProp())) {
      for (.int in c(TRUE, FALSE)) {
        .f1 <- suppressMessages(suppressWarnings(nlmixr2(.m, .dc, "focei", .ctl(TRUE, .int))))
        .f0 <- suppressMessages(suppressWarnings(nlmixr2(.m, .dc, "focei", .ctl(FALSE, .int))))
        expect_gt(.f1$env$nAdjSeeded, 0L)
        .g1 <- .foceiGradDirect(.f1)
        expect_equal(.g1, .foceiGradDirect(.f0), tolerance = 1e-6)
        expect_equal(.g1[["lam"]], .fdTheta(.f0, "lam"), tolerance = 1e-4)
      }
    }
  })

  test_that("an estimated lambda with M3 censored rows under censOption = \"laplace\" has the exact gradient", {
    .skipAdj()
    # the exact censored determinant coefficients read y - f too
    .dc <- .d
    .dc$CENS <- ifelse(.dc$EVID == 0 & .dc$DV < 3, 1L, 0L)
    .dc$DV[.dc$CENS == 1L] <- 3
    for (.int in c(TRUE, FALSE)) {
      .f1 <- suppressMessages(suppressWarnings(nlmixr2(
        .lamCases$boxCox(),
        .dc,
        "focei",
        .ctl(TRUE, .int, censOption = "laplace")
      )))
      expect_gt(.f1$env$nAdjSeeded, 0L)
      expect_equal(.foceiGradDirect(.f1)[["lam"]], .fdTheta(.f1, "lam"), tolerance = 1e-4)
    }
  })

  test_that("an estimated lambda on one of two endpoints takes the adjoint route", {
    .skipAdj()
    # the untransformed endpoint's rows have dy/dlambda = 0 and no transform Jacobian
    .m <- suppressMessages(
      .lamCases$boxCox() |>
        model(ef <- 2 * cp, append = TRUE) |>
        model(ef ~ add(add.sd2), append = TRUE) |>
        ini(add.sd2 <- 0.5)
    )
    .o <- .d[.d$EVID == 0, ]
    .o$CMT <- "ef"
    .o$DV <- 2 * .o$DV
    .d2 <- rbind(transform(.d, CMT = ifelse(.d$EVID == 0, "cp", "depot")), .o)
    .d2 <- .d2[order(.d2$ID, .d2$TIME, -.d2$EVID), ]
    for (.int in c(TRUE, FALSE)) {
      .f1 <- suppressMessages(suppressWarnings(nlmixr2(.m, .d2, "focei", .ctl(TRUE, .int))))
      .f0 <- suppressMessages(suppressWarnings(nlmixr2(.m, .d2, "focei", .ctl(FALSE, .int))))
      expect_gt(.f1$env$nAdjSeeded, 0L)
      .g1 <- .foceiGradDirect(.f1)
      expect_equal(.g1, .foceiGradDirect(.f0), tolerance = 1e-6)
      expect_equal(.g1[["lam"]], .fdTheta(.f0, "lam"), tolerance = 1e-4)
    }
  })

  # a second endpoint, ef = 2 * cp, with its own transform: each lambda takes only its own endpoint's rows
  .lamPairs <- list(
    "two estimated lambdas" = function() {
      .lamCases$boxCox() |>
        model(ef <- 2 * cp, append = TRUE) |>
        model(ef ~ add(add.sd2) + yeoJohnson(lam2), append = TRUE) |>
        ini(add.sd2 <- 0.5, lam2 <- 0.8)
    },
    "an estimated lambda next to a fixed-lambda endpoint" = function() {
      .lamCases$boxCox() |>
        model(ef <- 2 * cp, append = TRUE) |>
        model(ef ~ add(add.sd2) + boxCox(lam2), append = TRUE) |>
        ini(add.sd2 <- 0.5, lam2 <- fix(0.3))
    }
  )
  .d2 <- local({
    .o <- .d[.d$EVID == 0, ]
    .o$CMT <- "ef"
    .o$DV <- 2 * .o$DV
    .r <- rbind(transform(.d, CMT = ifelse(.d$EVID == 0, "cp", "depot")), .o)
    .r[order(.r$ID, .r$TIME, -.r$EVID), ]
  })

  for (.n in names(.lamPairs)) {
    test_that(paste0(.n, " take the adjoint route, FOCEI and FOCE"), {
      .skipAdj()
      .m <- suppressMessages(.lamPairs[[.n]]())
      .est <- .m$iniDf$name[.m$iniDf$name %in% c("lam", "lam2") & !.m$iniDf$fix]
      for (.int in c(TRUE, FALSE)) {
        .r1 <- .fitMsg(.m, .ctl(TRUE, .int), dat = .d2)
        .r0 <- .fitMsg(.m, .ctl(FALSE, .int), dat = .d2)
        expect_false(any(grepl("fitting as with adjointGrad = FALSE", .r1$msg)))
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_equal(.r1$fit$env$nAdjCheck[["failed"]], 0L)
        .g1 <- .foceiGradDirect(.r1$fit)
        .g0 <- .foceiGradDirect(.r0$fit)
        expect_false(is.null(.g1))
        expect_false(is.null(.g0))
        expect_equal(.g1, .g0, tolerance = 1e-6)
        for (.p in .est) {
          expect_equal(.g1[[.p]], .fdTheta(.r0$fit, .p), tolerance = 1e-4)
        }
      }
    })
  }

  test_that("an estimated lambda with M2 rows (CENS = 0, finite LIMIT) is declined", {
    .skipAdj()
    # the bound moves with lambda too, by d tbs(LIMIT) / d lambda, which the route does not carry
    .dl <- .d
    .dl$CENS <- 0L
    .dl$LIMIT <- ifelse(.dl$EVID == 0, 0.5, NA_real_)
    .r <- .fitMsg(.lamCases$boxCox(), .ctl(TRUE, TRUE), dat = .dl)
    expect_equal(sum(grepl("an estimated lambda with LIMIT (M2/M4) data is not covered", .r$msg, fixed = TRUE)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("the warm start after an adjoint gradient call carries the lambda column of d eta-hat / d theta", {
    .skipAdj()
    # the objective right after each gradient call, along a path that moves lambda with the other thetas
    .seq <- function(adj) {
      .out <- NULL
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .x <- par
        .fs <- numeric()
        for (.k in 1:4) {
          fn(.x)
          gr(.x)
          .x <- .x * (1 + 2e-3 * .k)
          .fs <- c(.fs, fn(.x))
        }
        .out <<- .fs
        list(x = par, convergence = 0L, message = "probe")
      }
      .c <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        sigdig = 3,
        etaPolish = "none",
        outerOpt = .hook,
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(atol = 1e-6, rtol = 1e-6)
      )
      suppressMessages(suppressWarnings(try(nlmixr2(.lamCases$boxCox(), .d, "focei", .c), silent = TRUE)))
      .out
    }
    .a <- .seq(TRUE)
    .f <- .seq(FALSE)
    expect_length(.a, 4L)
    expect_true(all(is.finite(.a)))
    expect_lt(max(abs(.a - .f)), 1e-7)
  })

  test_that("an estimated lambda the route does not cover is named", {
    .why <- function(lam, ...) .foceiAdjointLambdaWhy(list(dir = list(lamNames = lam), facts = list(...)))
    expect_null(.why(character(0), limit = FALSE))
    expect_null(.why("lam", limit = FALSE))
    expect_null(.why(c("lam1", "lam2"), limit = FALSE))
    expect_match(.why("lam", limit = TRUE), "LIMIT \\(M2/M4\\)")
    expect_match(.why(c("lam1", "lam2"), limit = TRUE), "LIMIT \\(M2/M4\\)")
  })
})
