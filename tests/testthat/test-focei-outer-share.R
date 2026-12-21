# options(nlmixr2est.outerShare = TRUE): the forward outer model's text is written from one shared
# expression graph (rxode2:::.rxSeShare); its analytic gradient is the unshared one to round-off.
nmTest({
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
      withr::local_options(list(nlmixr2est.outerShare = share))
      .f <- suppressMessages(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(
          sigdig = 10,
          fast = TRUE,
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
      withr::local_options(list(nlmixr2est.outerShare = share))
      .f <- suppressMessages(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          sigdig = 10,
          fast = TRUE,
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
