nmTest({
  # The transform Jacobian of an estimated lambda goes on the lambda's own theta.  An eta with no
  # mu-referenced theta adds a direction but no theta, so the lambda's direction index is then not
  # its theta position (#1667).
  test_that("an estimated boxCox lambda next to a non-mu-referenced eta gets its own gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .d <- .d[.d$EVID != 0 | .d$TIME > 0, ]
    .m <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.ka ~ 0.1
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        lam <- 0.5
      })
      model({
        ka <- exp(tka) + eta.ka
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + boxCox(lam)
      })
    }
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        etaPolish = "none",
        sigdig = 8,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
      )
    )))
    .og <- function(th = .fit$theta) suppressMessages(suppressWarnings(nlmixr2ObjGrad(.fit, theta = th)))
    .g <- .og()
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    .h <- 1e-4
    for (.p in c("lam", "add.sd")) {
      .up <- .fit$theta
      .dn <- .fit$theta
      .up[.p] <- .up[.p] + .h
      .dn[.p] <- .dn[.p] - .h
      .fd <- (.og(.up)$objective - .og(.dn)$objective) / (2 * .h)
      expect_equal(.g$gradient[[.p]], .fd, tolerance = 1e-4)
    }
  })

  test_that("an estimated lambda next to another lambda-transformed endpoint keeps the finite-difference gradient", {
    skip_on_cran()
    .two <- function(lam2) {
      .f <- function() {
        ini({
          tka <- log(1.5)
          tcl <- log(2.7)
          tv <- log(31.5)
          eta.cl ~ 0.3
          eta.v ~ 0.1
          add.sd <- 0.7
          add.sd2 <- 0.3
          lam <- 0.5
        })
        model({
          ka <- exp(tka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          ef <- 2 * cp
          cp ~ add(add.sd) + boxCox(lam)
          ef ~ add(add.sd2)
        })
      }
      .ui <- rxode2::assertRxUi(.f)
      if (lam2) {
        .ui <- suppressMessages(.ui |> model(ef ~ add(add.sd2) + boxCox(lam2)) |> ini(lam2 <- fix(0.3)))
      }
      .idf <- .ui$iniDf
      .th <- setNames(.idf$est[!is.na(.idf$ntheta)], .idf$name[!is.na(.idf$ntheta)])
      !is.null(.foceiAnalyticGradSetup(.ui, .th, .ui$omega, caller = "focei"))
    }
    expect_true(.two(FALSE))
    expect_false(.two(TRUE))
  })
})
