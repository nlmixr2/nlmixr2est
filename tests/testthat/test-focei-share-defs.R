nmTest({
  test_that(".foceiShareDefs() finds the shared definitions the kept lines read, through other definitions", {
    .l <- c(
      "rx_expr_s1_1__~exp(THETA_1_)",
      "rx_expr_s1_2__~rx_expr_s1_1__*x1",
      "rx_expr_s1_3__~exp(THETA_2_)",
      "rx_expr_s1_10__~2*x1",
      "d/dt(x1)=-rx_expr_s1_2__",
      "rx_predf_=rx_expr_s1_3__*x1"
    )
    expect_equal(.foceiShareDefs(.l, .l[5]), c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
    expect_equal(.foceiShareDefs(.l, .l[5:6]), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
    # names match as whole tokens: rx_expr_s1_10__ is not rx_expr_s1_1__
    expect_equal(.foceiShareDefs(.l, "y=rx_expr_s1_10__"), c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
    # a root that only contains a definition's name as a prefix of a longer token reads nothing
    expect_false(any(.foceiShareDefs(.l, "y=rx_expr_s1_1__b+rx_expr_s1_3__x")))
    expect_false(any(.foceiShareDefs(.l[5:6], .l[5])))
  })

  test_that(".foceiShareInline() writes the definitions into the output expressions", {
    .l <- c("rx_expr_sf_1__~exp(x)", "rx_expr_sf_10__~2*x", "rx_expr_sf_2__~rx_expr_sf_1__+1")
    expect_identical(
      .foceiShareInline(.l, c(a = "rx_expr_sf_2__*rx_expr_sf_10__", b = "x")),
      c(a = "((exp(x))+1)*(2*x)", b = "x")
    )
  })

  # the derivatives of one evaluation: `n` counts the shared definitions the reverse routes kept, `opt` says whether
  # the adjoint model went through rxOptExpr()
  .shareRun <- function(mod, share, adjoint, sweep) {
    .n <- 0L
    .opt <- NA
    .res <- NULL
    .origDefs <- .foceiShareDefs
    .origSetup <- .foceiAdjointSetup
    testthat::local_mocked_bindings(
      .foceiShareDefs = function(lines, roots) {
        .r <- .origDefs(lines, roots)
        .n <<- .n + sum(.r)
        .r
      },
      .foceiAdjointSetup = function(am, ...) {
        .opt <<- grepl("rx_expr_[0-9]+ *~", rxode2::rxNorm(am$augMod))
        .origSetup(am, ...)
      }
    )
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.res)) {
        fn(par)
        .res <<- list(g = gr(par), h = if (sweep) control$hessian(par))
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    # a model kept from an earlier fit is not built, and its shared definitions are not counted: drop the bundles
    # on disk and the session's models
    unlink(list.files(rxode2::rxTempDir(), "^focei-.*[.]rds$", full.names = TRUE))
    for (.cache in list(.foceiAnalyticAugCache, .foceiLazySetCache)) {
      rm(list = ls(.cache, all.names = TRUE), envir = .cache)
    }
    withr::local_options(list(nlmixr2est.outerHessianSweep = sweep))
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        sigdig = 8L,
        fast = TRUE,
        adjointGrad = adjoint,
        outerShare = share,
        outerOpt = .probe,
        rxControl = rxode2::rxControl(
          method = "liblsoda",
          atol = 1e-11,
          rtol = 1e-11,
          atolSens = 1e-11,
          rtolSens = 1e-11
        )
      )
    )))
    c(.res, list(n = .n, opt = .opt, adj = .f$env$nAdjSeeded))
  }

  test_that("the outer model writes a factor shared by its ODEs, sensitivities and outputs once", {
    skip_if_not("share" %in% names(formals(rxode2::.rxSens)))
    .x <- symengine::S("exp(THETA_1_)")
    .exprs <- list(.x * symengine::S("x1"), .x * symengine::S("dx1") + .x, .x + symengine::S("x1"))
    # (tokens in any order; a temporary goes just before the first line that reads it)
    .l <- .foceiShareLines(
      c("d/dt(x1)=rxShTok2q", "cmt(cp);", "d/dt(dx1)=rxShTok1q", "rx_predf_=rxShTok3q"),
      .exprs[c(1L, 2L, 3L)]
    )
    expect_equal(sum(grepl("exp(", .l, fixed = TRUE)), 1L)
    expect_match(.l[1L], "^rx_expr_sf_1__~")
    expect_equal(
      sub("=.*$", "", .l[!grepl("~", .l, fixed = TRUE)]),
      c("d/dt(x1)", "cmt(cp);", "d/dt(dx1)", "rx_predf_")
    )
  })

  test_that("the adjoint and the Hessian sweep read shared text and reproduce the unshared derivatives", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not("share" %in% names(formals(rxode2::.rxSens)))
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    # adjoint gradient
    .a <- .shareRun(.mod, FALSE, TRUE, FALSE)
    .b <- .shareRun(.mod, TRUE, TRUE, FALSE)
    expect_gt(.b$adj, 0L)
    expect_equal(.a$n, 0L)
    expect_gt(.b$n, 0L)
    expect_equal(.b$g, .a$g, tolerance = 1e-8)
    expect_true(.b$opt)
    # one-sweep outer Hessian
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .a <- .shareRun(.mod, FALSE, FALSE, TRUE)
    .b <- .shareRun(.mod, TRUE, FALSE, TRUE)
    expect_equal(.a$n, 0L)
    expect_gt(.b$n, 0L)
    expect_true(is.matrix(.b$h) && all(is.finite(.b$h)))
    expect_equal(.b$g, .a$g, tolerance = 1e-8)
    expect_equal(.b$h, .a$h, tolerance = 1e-7)
  })

  test_that("a power of pi in an ODE keeps both reverse routes on shared text", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not("share" %in% names(formals(rxode2::.rxSens)))
    .mod <- function() {
      ini({
        tka <- 0.45
        tk <- -4.8
        tv <- 3.45
        eta.k ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        k <- exp(tk + eta.k)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - pi^2 * k * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .a <- .shareRun(.mod, FALSE, TRUE, FALSE)
    .b <- .shareRun(.mod, TRUE, TRUE, FALSE)
    expect_gt(.b$adj, 0L)
    expect_equal(.b$g, .a$g, tolerance = 1e-8)
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .a <- .shareRun(.mod, FALSE, FALSE, TRUE)
    .b <- .shareRun(.mod, TRUE, FALSE, TRUE)
    expect_equal(.b$h, .a$h, tolerance = 1e-7)
  })
})
