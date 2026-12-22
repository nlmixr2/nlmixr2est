# Analytic AGQ outer gradient for an ll() endpoint (#1890): the node sum of the
# log-density replaces the Laplace data term, so for nAGQ > 1 it must agree with central
# differences of the AGQ objective and differ from the nAGQ = 1 gradient.

nmTest({
  .agqLlOneCmt <- function() {
    ini({
      tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(cp) ~ -0.5 * (DV - cp)^2 / add.sd^2 - log(add.sd) - 0.5 * log(2 * pi)
    })
  }
  .ctl <- function(..., sigdig = 7) {
    agqControl(
      maxOuterIterations = 0L,
      maxInnerIterations = 500L,
      covMethod = "",
      calcTables = FALSE,
      print = 0L,
      sigdig = sigdig,
      ...
    )
  }

  test_that("ll() analytic AGQ gradient matches central differences (nAGQ=2 and 3)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .g1 <- NULL
    for (.n in c(1L, 2L, 3L)) {
      .f <- suppressMessages(nlmixr2(.agqLlOneCmt, nlmixr2data::theo_sd, "agq", .ctl(nAGQ = .n, fast = TRUE)))
      .g <- .foceiGradDirect(.f)
      expect_false(is.null(.g))
      expect_false(any(grepl("analytic outer gradient declined", .f$runInfo, fixed = TRUE)))
      expect_gt(attr(nlmixr2ObjGrad(.f), "nAnalyticGradDirect"), 0)
      if (.n == 1L) {
        .g1 <- .g
        next
      }
      # the quadrature term ran: the gradient is not the Laplace one
      expect_gt(max(abs(.g - .g1[names(.g)]) / pmax(abs(.g), 1)), 1e-3)
      .base <- fixef(.f)
      .om <- diag(.f$omega)
      .ofv <- function(ui) {
        suppressMessages(suppressWarnings(nlmixr2(ui, nlmixr2data::theo_sd, "agq", .ctl(nAGQ = .n))))$objf
      }
      .at <- function(nm, val) .ofv(do.call(rxode2::ini, c(list(.f$finalUi), setNames(list(val), nm))))
      .cd <- function(nm, x0) {
        h <- 3e-3 * max(abs(x0), 1)
        (.at(nm, x0 + h) - .at(nm, x0 - h)) / (2 * h)
      }
      ## cached reference -- see helper-gradref.R
      .fd <- .gradRef(paste0("agq-ll-nAGQ", .n), function() {
        c(
          vapply(names(.base), function(nm) .cd(nm, .base[[nm]]), numeric(1)),
          # om.chol is var^(-1/4) under diagXform="sqrt": d obj/d om.chol = d obj/d var * -4 var^(5/4)
          vapply(names(.om), function(nm) .cd(nm, .om[[nm]]) * -4 * .om[[nm]]^1.25, numeric(1))
        )
      })
      expect_equal(unname(.g[names(.base)]), unname(.fd[names(.base)]), tolerance = 0.01)
      expect_equal(unname(.g[c("om.chol.1", "om.chol.2")]), unname(.fd[names(.om)]), tolerance = 0.01)
    }
  })

  test_that("ll() AGQ with an active llikLow/llikHi clamp matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fitAt <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .agqLlOneCmt,
        nlmixr2data::theo_sd,
        "agq",
        .ctl(
          nAGQ = 3L,
          fast = TRUE,
          sigdig = 8L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10),
          ...
        )
      )))
    }
    .objf0 <- .fitAt()$objf
    # the node log-weights lie around -10 to -15 here: each bound clamps some of them
    for (.args in list(list(llikLow = -15), list(llikHi = -12), list(llikLow = -14, llikHi = -11))) {
      .f <- do.call(.fitAt, .args)
      expect_gt(abs(.f$objf - .objf0), 0.1)
      .g <- nlmixr2ObjGrad(.f)
      expect_gt(attr(.g, "nAnalyticGradDirect"), 0)
      .th <- .f$theta
      .om <- .f$omega
      .ofv <- function(theta = .th, omega = .om) nlmixr2ObjGrad(.f, theta = theta, omega = omega)$objective
      .fd <- c(
        vapply(
          names(.th),
          function(nm) {
            h <- 1e-4 * max(abs(.th[[nm]]), 1)
            .p <- .th
            .p[nm] <- .p[nm] + h
            .m <- .th
            .m[nm] <- .m[nm] - h
            (.ofv(theta = .p) - .ofv(theta = .m)) / (2 * h)
          },
          numeric(1)
        ),
        vapply(
          seq_len(nrow(.om)),
          function(i) {
            .p <- .om
            .p[i, i] <- .p[i, i] + 1e-4
            .m <- .om
            .m[i, i] <- .m[i, i] - 1e-4
            (.ofv(omega = .p) - .ofv(omega = .m)) / 2e-4
          },
          numeric(1)
        )
      )
      expect_equal(unname(.g$gradient), unname(.fd), tolerance = 1e-5)
    }
  })

  test_that("ll() AGQ with a block omega matches central differences (nAGQ=2)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .blk <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
        eta.ka + eta.cl ~ c(0.6, 0.1, 0.3)
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        ll(cp) ~ -0.5 * (DV - cp)^2 / add.sd^2 - log(add.sd) - 0.5 * log(2 * pi)
      })
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .blk,
      nlmixr2data::theo_sd,
      "agq",
      .ctl(
        nAGQ = 2L,
        fast = TRUE,
        sigdig = 8L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
      )
    )))
    .g <- nlmixr2ObjGrad(.f)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0)
    .th <- .f$theta
    .om <- .f$omega
    .ofv <- function(theta = .th, omega = .om) nlmixr2ObjGrad(.f, theta = theta, omega = omega)$objective
    .omFd <- function(i, j) {
      .p <- .om
      .p[i, j] <- .p[j, i] <- .om[i, j] + 1e-4
      .m <- .om
      .m[i, j] <- .m[j, i] <- .om[i, j] - 1e-4
      (.ofv(omega = .p) - .ofv(omega = .m)) / 2e-4
    }
    .fd <- c(
      vapply(
        names(.th),
        function(nm) {
          h <- 1e-4 * max(abs(.th[[nm]]), 1)
          .p <- .th
          .p[nm] <- .p[nm] + h
          .m <- .th
          .m[nm] <- .m[nm] - h
          (.ofv(theta = .p) - .ofv(theta = .m)) / (2 * h)
        },
        numeric(1)
      ),
      .omFd(1, 1),
      .omFd(2, 1),
      .omFd(2, 2)
    )
    expect_equal(unname(.g$gradient), unname(.fd), tolerance = 1e-5)
  })

  .agqDt <- function() {
    ini({
      tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + dt(5)
    })
  }

  test_that("closed-form dt() AGQ gradient matches central differences (nAGQ=2)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .agqDt,
      nlmixr2data::theo_sd,
      "agq",
      .ctl(
        nAGQ = 2L,
        fast = TRUE,
        sigdig = 8L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
      )
    )))
    .g <- nlmixr2ObjGrad(.f)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0)
    .th <- .f$theta
    .om <- .f$omega
    .ofv <- function(theta = .th, omega = .om) nlmixr2ObjGrad(.f, theta = theta, omega = omega)$objective
    .fd <- c(
      vapply(
        intersect(names(.th), names(.g$gradient)), # the fixed dt() degrees of freedom is not estimated
        function(nm) {
          h <- 1e-4 * max(abs(.th[[nm]]), 1)
          .p <- .th
          .p[nm] <- .p[nm] + h
          .m <- .th
          .m[nm] <- .m[nm] - h
          (.ofv(theta = .p) - .ofv(theta = .m)) / (2 * h)
        },
        numeric(1)
      ),
      vapply(
        seq_len(nrow(.om)),
        function(i) {
          .p <- .om
          .p[i, i] <- .p[i, i] + 1e-4
          .m <- .om
          .m[i, i] <- .m[i, i] - 1e-4
          (.ofv(omega = .p) - .ofv(omega = .m)) / 2e-4
        },
        numeric(1)
      )
    )
    expect_equal(unname(.g$gradient), unname(.fd), tolerance = 1e-5)
  })

  test_that("ll() AGQ off the EBE grid or with censoring is downgraded to fast = FALSE", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fast <- function(model, data, ...) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(model, data, "agq", .ctl(nAGQ = 2L, fast = TRUE, ...))))
      isTRUE(.f$control$fast)
    }
    expect_false(.fast(.agqLlOneCmt, nlmixr2data::theo_sd, agqCenter = "start"))
    expect_false(.fast(.agqLlOneCmt, nlmixr2data::theo_sd, cholSEOpt = TRUE))
    expect_true(.fast(.agqLlOneCmt, nlmixr2data::theo_sd))
    # a finite clamp keeps the analytic gradient for a literal ll() endpoint only
    expect_true(.fast(.agqLlOneCmt, nlmixr2data::theo_sd, llikLow = -15))
    expect_false(.fast(.agqDt, nlmixr2data::theo_sd, llikLow = -15))
    # dnorm() keeps the analytic Laplace gradient with censored data (#1902), but its AGQ
    # nodes have no censored form
    .dn <- function() {
      ini({
        tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dnorm()
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$CENS <- 0L
    .d$CENS[.d$EVID == 0 & .d$DV < 1] <- 1L
    expect_false(.fast(.dn, .d))
  })

  test_that("ll() AGQ: the S matrix from the analytic per-subject gradients matches fast = FALSE", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(
      .agqLlOneCmt,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(nAGQ = 2L, fast = TRUE, calcTables = FALSE, print = 0L, covMethod = "")
    )))
    .at <- function(fast) {
      .c <- agqControl(nAGQ = 2L, fast = fast, calcTables = FALSE, print = 0L, maxOuterIterations = 0L, covMethod = "s")
      .eta <- .f0$eta
      .c$etaMat <- as.matrix(.eta[, setdiff(names(.eta), "ID"), drop = FALSE])
      suppressMessages(suppressWarnings(nlmixr2(.f0$finalUi, nlmixr2data::theo_sd, "agq", .c)))
    }
    .a <- .at(TRUE)
    .b <- .at(FALSE)
    expect_equal(sqrt(diag(.a$cov)), sqrt(diag(.b$cov)), tolerance = 1e-3)
  })

  test_that("ll() AGQ: fast=TRUE and fast=FALSE give the same objective at the same point", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .an <- suppressMessages(suppressWarnings(nlmixr2(
      .agqLlOneCmt,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(nAGQ = 2L, fast = TRUE, outerOpt = "lbfgsb3c", covMethod = "", calcTables = FALSE, print = 0L)
    )))
    expect_false(any(grepl("analytic outer gradient declined", .an$runInfo, fixed = TRUE)))
    .evalAt <- function(fast) {
      .ctl <- agqControl(
        nAGQ = 2L,
        fast = fast,
        outerOpt = "lbfgsb3c",
        covMethod = "",
        calcTables = FALSE,
        print = 0L,
        maxOuterIterations = 0L,
        maxInnerIterations = 0L
      )
      .eta <- .an$eta
      .ctl$etaMat <- as.matrix(.eta[, setdiff(names(.eta), "ID"), drop = FALSE])
      suppressMessages(suppressWarnings(nlmixr2(.an$ui, nlmixr2data::theo_sd, "agq", .ctl)))$objf
    }
    expect_equal(.evalAt(TRUE), .evalAt(FALSE), tolerance = 1e-6)
    expect_true(is.finite(.an$objf))
  })
})
