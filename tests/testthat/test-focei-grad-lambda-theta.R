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

  # each lambda takes only its own endpoint's rows: dy/dlambda and the transform Jacobian (#2054)
  .twoLamCase <- function(lam2Fixed) {
    test_that(
      paste0(
        "two lambda-transformed endpoints get the analytic gradient (second lambda ",
        if (lam2Fixed) "fixed" else "estimated",
        ")"
      ),
      {
        skip_on_cran()
        skip_if_not_installed("nlmixr2data")
        .d <- nlmixr2data::theo_sd
        .d <- .d[.d$EVID != 0 | .d$TIME > 0, ]
        .o <- .d[.d$EVID == 0, ]
        .o$CMT <- "ef"
        .o$DV <- 2 * .o$DV
        .d <- rbind(transform(.d, CMT = ifelse(.d$EVID == 0, "cp", "depot")), .o)
        .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
        .m <- function() {
          ini({
          tka <- log(1.5)
          tcl <- log(2.7)
          tv <- log(31.5)
          eta.cl ~ 0.3
          eta.v ~ 0.1
          add.sd <- 0.7
          add.sd2 <- 0.5
          lam <- 0.5
          lam2 <- 0.3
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
          ef ~ add(add.sd2) + boxCox(lam2)
        })
        }
        if (lam2Fixed) {
          .m <- suppressMessages(rxode2::assertRxUi(.m) |> ini(lam2 <- fix(0.3)))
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
        for (.p in c(if (lam2Fixed) "lam" else c("lam", "lam2"), "add.sd", "add.sd2", "tcl")) {
          .up <- .fit$theta
          .dn <- .fit$theta
          .up[.p] <- .up[.p] + .h
          .dn[.p] <- .dn[.p] - .h
          .fd <- (.og(.up)$objective - .og(.dn)$objective) / (2 * .h)
          expect_equal(.g$gradient[[.p]], .fd, tolerance = 1e-4)
        }
      }
    )
  }
  .twoLamCase(TRUE)
  .twoLamCase(FALSE)
})
