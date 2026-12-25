# foceiControl(outerShare = TRUE), the default: the forward outer model's text is written from one shared
# expression graph (rxode2:::.rxSeShare); its analytic gradient is the unshared one to round-off.
nmTest({
  test_that("foceiControl(outerShare=) is on by default and round-trips", {
    expect_true(foceiControl()$outerShare)
    expect_true(laplaceControl()$outerShare)
    expect_false(do.call(foceiControl, foceiControl(outerShare = FALSE))$outerShare)
    expect_error(foceiControl(outerShare = NA))
  })

  test_that("the outer model is shared unless the control or a reverse route says otherwise", {
    .mod <- function() {
      ini({
        tke <- 0.5
        eta.ke ~ 0.04
        prop.sd <- sqrt(0.1)
      })
      model({
        ke <- tke * exp(eta.ke)
        d/dt(ipre) <- -ke * ipre
        ipre ~ prop(prop.sd)
      })
    }
    .ui <- function(...) {
      .u <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod))
      assign("control", foceiControl(fast = TRUE, ...), envir = .u)
      .u
    }
    .can <- "share" %in% names(formals(rxode2::.rxSens))
    withr::local_options(list(nlmixr2est.outerHessianSweep = NULL))
    expect_identical(.foceiOuterShare(.ui()), .can)
    expect_false(.foceiOuterShare(.ui(outerShare = FALSE)))
    # the adjoint and sweep companions lose the shared definitions (#2217)
    expect_false(.foceiOuterShare(.ui(adjointGrad = TRUE)))
    # other methods' models stay as they are
    .saem <- .ui()
    assign("control", saemControl(), envir = .saem)
    expect_false(.foceiOuterShare(.saem))
    skip_if_not(.can)
    expect_false(identical(
      rxUiGet.foceiModelDigest(list(.ui())),
      rxUiGet.foceiModelDigest(list(.ui(outerShare = FALSE)))
    ))
    withr::local_options(list(nlmixr2est.outerHessianSweep = TRUE))
    expect_false(.foceiOuterShare(.ui()))
  })

  test_that("a linCmt() model keeps the rxOptExpr() text, which shares the linCmtB() reads", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ prop(prop.sd)
      })
    }
    withr::local_options(list(nlmixr2est.outerHessianSweep = NULL))
    .u <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod))
    assign("control", foceiControl(fast = TRUE), envir = .u)
    expect_false(.foceiOuterShare(.u))
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(fast = TRUE, maxOuterIterations = 0L, print = 0L, covMethod = "", calcTables = FALSE)
    )))
    .l <- strsplit(rxode2::rxNorm(.f$foceiModel$outer), "\n", fixed = TRUE)[[1]]
    # one line computes the concentration; it used to be written out in every line that reads it
    expect_lte(length(unlist(regmatches(.l, gregexpr("linCmtB\\([^()]*,-1,-1,", .l)))), 2L)
  })

  test_that("pi in shared text is the constant, not a parameter", {
    expect_identical(.nlmixr2estModelPi("x~log(2*pi)\npi2=pi.x+rx_pi_+M_PI"), "x~log(2*M_PI)\npi2=pi.x+rx_pi_+M_PI")
    # a string literal, and a model's own pi, stay
    for (.t in c("a=(b==\"pi\")", "params(pi, b)\na=pi*b", "pi=3\na=pi*b", "pi ~ 3\na=pi*b")) {
      expect_identical(.nlmixr2estModelPi(.t), .t)
    }
    expect_identical(.nlmixr2estModelPi("a=(pi==b)"), "a=(M_PI==b)")
    skip_on_cran()
    # sharing is the subject: a fit the sweep serves writes the unshared text
    withr::local_options(list(nlmixr2est.outerHessianSweep = FALSE))
    skip_if_not("share" %in% names(formals(rxode2::.rxSens)))
    .d <- data.frame(
      ID = rep(1:3, each = 5),
      TIME = rep(c(0, 1, 2, 4, 8), 3),
      DV = c(0, 9, 7.8, 5.1, 2.6, 0, 11, 9, 7, 3.1, 0, 8, 6.4, 4.2, 1.7),
      AMT = rep(c(10, 0, 0, 0, 0), 3),
      EVID = rep(c(1, 0, 0, 0, 0), 3)
    )
    # pi in the right-hand side of an ODE, and in a model with no ODE (whose outer model is not the pool)
    .ode <- function() {
      ini({
        tke <- log(0.2)
        tamp <- log(0.3)
        eta.ke ~ 0.1
        eta.amp ~ 0.1
        prop.sd <- 0.2
      })
      model({
        ke <- exp(tke + eta.ke)
        amp <- exp(tamp + eta.amp)
        d/dt(central) <- -ke * (1 + amp * sin(2 * pi * t / 24)) * central
        central ~ prop(prop.sd)
      })
    }
    .alg <- function() {
      ini({
        ta <- log(10)
        tk <- log(0.2)
        eta.a ~ 0.1
        eta.k ~ 0.1
        add.sd <- 0.5
      })
      model({
        cp <- exp(ta + eta.a) * exp(-exp(tk + eta.k) * time) * (1 + 0.1 * sin(2 * pi * time / 24))
        cp ~ add(add.sd)
      })
    }
    .g <- function(mod, d, est, ctl, share) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        mod,
        d,
        est,
        ctl(
          fast = TRUE,
          sigdig = 10,
          outerShare = share,
          maxOuterIterations = 0L,
          print = 0L,
          covMethod = "",
          calcTables = FALSE
        )
      )))
      # only the shared text is rewritten to M_PI.  Unshared, the outer model can declare an unused `pi`
      # (rxode2 fills a `pi` parameter with the constant); the gradients are compared below
      if (share) {
        for (.n in c("inner", "predOnly", "outer")) {
          expect_false("pi" %in% rxode2::rxModelVars(.f$foceiModel[[.n]])$params, info = .n)
        }
      }
      .foceiGradDirect(.f)
    }
    for (.est in c("focei", "laplace")) {
      .ctl <- if (.est == "focei") foceiControl else laplaceControl
      for (.m in list(list(.ode, .d), list(.alg, .d[.d$EVID == 0, c("ID", "TIME", "DV")]))) {
        .a <- .g(.m[[1]], .m[[2]], .est, .ctl, FALSE)
        .b <- .g(.m[[1]], .m[[2]], .est, .ctl, TRUE)
        expect_false(is.null(.a))
        expect_equal(.b, .a, tolerance = 1e-8)
      }
    }
  })

  test_that("shared outer model text gives the unshared analytic gradient (laplace, fast = TRUE)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not("share" %in% names(formals(rxode2::.rxSens)))
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .grad <- function(share) {
      .f <- suppressMessages(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(
          sigdig = 10,
          fast = TRUE,
          outerShare = share,
          maxOuterIterations = 0L,
          print = 0L,
          covMethod = "",
          calcTables = FALSE
        )
      ))
      list(g = .foceiGradDirect(.f), text = rxode2::rxNorm(.f$foceiModel$outer))
    }
    .a <- .grad(FALSE)
    .b <- .grad(TRUE)
    # the ll() chain rule writes this route's output lines itself: what is shared here is the
    # sensitivity text (rx_expr_s1_/s2_/s3_), not rx_expr_sf_
    expect_false(any(grepl("rx_expr_s", .a$text, fixed = TRUE)))
    expect_true(any(grepl("rx_expr_s", .b$text, fixed = TRUE)))
    expect_false(is.null(.a$g))
    expect_equal(.b$g, .a$g, tolerance = 1e-10)
  })

  test_that("shared outer model text gives the unshared FOCEI gradient (variance, sigma, covariate lines)", {
    skip_on_cran()
    # sharing is the subject: a fit the sweep serves writes the unshared text
    withr::local_options(list(nlmixr2est.outerHessianSweep = FALSE))
    skip_if_not_installed("nlmixr2data")
    skip_if_not("share" %in% names(formals(rxode2::.rxSens)))
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        cl.wt <- 0.75
        eta.ka ~ 0.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + cl.wt * log(WT / 70))
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .grad <- function(share) {
      .f <- suppressMessages(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          sigdig = 10,
          fast = TRUE,
          outerShare = share,
          maxOuterIterations = 0L,
          print = 0L,
          covMethod = "",
          calcTables = FALSE
        )
      ))
      list(g = .foceiGradDirect(.f), text = rxode2::rxNorm(.f$foceiModel$outer))
    }
    .a <- .grad(FALSE)
    .b <- .grad(TRUE)
    expect_false(any(grepl("rx_expr_sf_", .a$text, fixed = TRUE)))
    # the variance, sigma and covariate-scaled lines are all written from the shared graph
    .l <- strsplit(.b$text, "\n", fixed = TRUE)[[1]]
    expect_true(any(grepl("^rx_rvar1_.*rx_expr_sf_", .l)))
    expect_true(any(grepl("^rx_rsig_.*rx_expr_sf_", .l)))
    expect_true(any(grepl("rx_cs_", .b$text, fixed = TRUE)))
    expect_false(is.null(.a$g))
    expect_equal(.b$g, .a$g, tolerance = 1e-10)
  })
})
