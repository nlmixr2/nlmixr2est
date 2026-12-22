nmTest({
  # the outer Hessian of a linCmt() fit at its first point, and Richardson differences of the exact gradient there
  .lcHess <- function(model, data, est = "focei", cores = 1L) {
    .r <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.r)) {
        fn(par)
        gr(par)
        .h <- control$hessian(par)
        .d <- function(k, h) {
          .p <- replace(par, k, par[k] + h)
          .q <- replace(par, k, par[k] - h)
          fn(.p)
          .g <- gr(.p)
          fn(.q)
          (.g - gr(.q)) / (2 * h)
        }
        .fd <- vapply(seq_along(par), function(k) (4 * .d(k, 1e-3) - .d(k, 2e-3)) / 3, numeric(length(par)))
        .r <<- list(h = .h, fd = .fd)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      model,
      data,
      est,
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        epsilon = 1e-10,
        outerOpt = .probe,
        rxControl = rxode2::rxControl(cores = cores)
      )
    )))
    c(.r, list(n = .f$env$nHessLinCmt, om = seq.int(to = nrow(.r$h), length.out = sum(!is.na(.f$iniDf$neta1)))))
  }
  .expectHess <- function(r, tol = 1e-5) {
    expect_gt(r$n, 0L)
    .rel <- function(i, j) max(abs(r$h[i, j] - r$fd[i, j])) / max(abs(r$fd[i, j]))
    .th <- setdiff(seq_len(nrow(r$h)), r$om)
    expect_lt(.rel(.th, .th), tol)
    expect_lt(.rel(.th, r$om), tol)
    # the omega block on its own: its entries are smaller than the thetas'
    expect_lt(.rel(r$om, r$om), tol)
  }
  .one <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wcl <- 0.3
      add.sd <- 0.7
      prop.sd <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }

  test_that("the outer Hessian of a linCmt() fit equals the differences of its exact gradient", {
    skip_on_cran()
    skip_if_not(.Call(`_nlmixr2est_lincmtEntry`, "linCmtThird", PACKAGE = "nlmixr2est"))
    r <- .lcHess(.one, nlmixr2data::theo_sd)
    .expectHess(r)
    # two threads: the same numbers
    expect_equal(.lcHess(.one, nlmixr2data::theo_sd, cores = 2L)$h, r$h, tolerance = 1e-10)
    .expectHess(.lcHess(.one, nlmixr2data::theo_sd, "foce"))
  })

  test_that("two compartments with thetas that have no eta and correlated etas", {
    skip_on_cran()
    skip_if_not(.Call(`_nlmixr2est_lincmtEntry`, "linCmtThird", PACKAGE = "nlmixr2est"))
    two <- function() {
      ini({
        tcl <- 1
        tv <- 3.2
        tka <- 0.5
        tq <- 0.5
        tv2 <- 2.5
        prop.sd <- 0.15
        eta.cl + eta.v ~ c(0.3, 0.02, 0.1)
        eta.v2 ~ 0.1
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ka <- exp(tka)
        q <- exp(tq)
        v2 <- exp(tv2 + eta.v2)
        cp <- linCmt()
        cp ~ prop(prop.sd)
      })
    }
    d <- nlmixr2data::theo_sd
    .expectHess(.lcHess(two, d[!(d$EVID == 0 & d$TIME == 0), ]))
  })

  test_that("events the third-order run does not step keep the differences", {
    skip_on_cran()
    skip_if_not(.Call(`_nlmixr2est_lincmtEntry`, "linCmtThird", PACKAGE = "nlmixr2est"))
    d <- nlmixr2data::theo_sd
    d$CMT <- ifelse(d$AMT > 0, 1, 2)
    # a second dose into the peripheral compartment, and a reset
    extra <- function(evid, amt, cmt) {
      e <- d[d$EVID != 0, ]
      e$TIME <- 6
      e$EVID <- evid
      e$AMT <- amt
      e$CMT <- cmt
      e$DV <- 0
      x <- rbind(d, e)
      x[order(x$ID, x$TIME, x$EVID == 0), ]
    }
    two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.2
        tq <- 0.5
        tv2 <- 2.5
        prop.sd <- 0.15
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        q <- exp(tq)
        v2 <- exp(tv2)
        cp <- linCmt()
        cp ~ prop(prop.sd)
      })
    }
    d <- d[!(d$EVID == 0 & d$TIME == 0), ]
    r <- .lcHess(two, extra(1, 100, 3))
    expect_equal(r$n, 0L)
    expect_lt(max(abs(r$h - r$fd)) / max(abs(r$fd)), 1e-4)
    # after a reset the differences route rests on the forward linCmt() sensitivities (rxode2#2927,
    # rxode2lincmt#66): only the refusal is this file's business
    expect_equal(.lcHess(two, extra(3, 0, 2))$n, 0L)
  })
})
