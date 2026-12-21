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
  .ctl <- function(...) {
    agqControl(
      maxOuterIterations = 0L,
      maxInnerIterations = 500L,
      covMethod = "",
      calcTables = FALSE,
      print = 0L,
      sigdig = 7,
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
