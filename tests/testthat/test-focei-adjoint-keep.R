nmTest({
  # An adjointGrad nlminb fit keeps the forward record of each subject's last inner solve and the gradient's solve at the
  # same (theta, eta, tolerance factor) replays it instead of solving forward again: same fit, fewer solves.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if(!isTRUE(.rxode2Optional()[["adjKeepCtl"]]), "this rxode2 has no kept forward record")
  }
  .d <- nlmixr2data::theo_sd
  .d$EVID[.d$EVID == 101] <- 1L
  .mod <- function() {
    ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.2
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
  .fit <- function(keep, step = 1e-3) {
    withr::local_options(list(nlmixr2est.adjKeepLast = keep, nlmixr2est.adjKeepStep = step))
    suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        adjointGrad = TRUE,
        outerOpt = "nlminb",
        maxOuterIterations = 12L,
        sigdig = 6,
        rxControl = rxode2::rxControl()
      )
    )))
  }
  test_that("the gradient replays the last inner solve: the same fit", {
    .skipAdj()
    .on <- .fit(TRUE)
    .off <- .fit(FALSE)
    expect_gt(unlist(.on$env$nAdjSeeded)[1], 0)
    expect_gt(.on$env$nAdjKeep[["replayed"]], 0)
    expect_equal(.off$env$nAdjKeep[["replayed"]], 0)
    expect_identical(.on$objf, .off$objf)
    expect_identical(.on$theta, .off$theta)
  })
  test_that("every solve kept (no move limit) is the same fit", {
    .skipAdj()
    .on <- .fit(TRUE, Inf)
    .off <- .fit(FALSE)
    expect_gt(.on$env$nAdjKeep[["replayed"]], 0)
    expect_identical(.on$objf, .off$objf)
  })
  # the gradients of an optimizer's calls in an unusual order: twice at one point, after a trial at another point
  .grads <- function(keep, cores, d, interaction = TRUE) {
    withr::local_options(list(nlmixr2est.adjKeepLast = keep))
    .g <- list()
    .opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      .x <- par + 0.02 * rep_len(c(1, -1), length(par))
      .y <- par - 0.03 * rep_len(c(1, -1), length(par))
      .add <- function(v) .g[[length(.g) + 1L]] <<- v
      fn(par)
      .add(gr(par))
      fn(.x)
      .add(gr(.x))
      .add(gr(.x))
      fn(.y)
      .add(gr(.x))
      .add(fn(.y))
      .add(gr(.y))
      list(x = par, convergence = 0L, message = "")
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        interaction = interaction,
        etaPolish = "none",
        outerOpt = .opt,
        sigdig = 6,
        rxControl = rxode2::rxControl(method = "liblsoda", cores = cores)
      )
    )))
    list(g = .g, keep = .f$env$nAdjKeep, seeded = unlist(.f$env$nAdjSeeded))
  }
  test_that("replayed gradients are the solved-again ones for every call order, subject and thread count", {
    .skipAdj()
    .d$CMT <- ifelse(.d$EVID == 1L, 1L, 2L)
    .d$SS <- 0L
    .d$II <- 0
    # (two subjects at steady state: rxode2 keeps no record of them, the gradient solves them again)
    .ss <- .d$ID %in% c(3, 7) & .d$EVID == 1L
    .d$SS[.ss] <- 1L
    .d$II[.ss] <- 24
    for (.c in c(1L, 4L)) {
      .on <- .grads(TRUE, .c, .d)
      .off <- .grads(FALSE, .c, .d)
      expect_gt(.on$seeded[1], 0)
      expect_equal(.on$seeded, .off$seeded)
      expect_true(all(vapply(.on$g, function(x) all(is.finite(x)), NA)))
      expect_identical(.on$g, .off$g)
      # some subjects replayed, and never the steady-state ones (at most 10 of 12 in each of the 5 gradients)
      expect_gt(.on$keep[["replayed"]], 0)
      expect_lte(.on$keep[["replayed"]], 50)
      expect_equal(.off$keep[["replayed"]], 0)
    }
  })
  test_that("a subject tightened by the reversal check is not served the record of the looser inner solve", {
    .skipAdj()
    withr::local_envvar(c(NLMIXR2EST_ADJ_CHECK_FORCE = "1:2,4:1"))
    .on <- .grads(TRUE, 1L, .d)
    .off <- .grads(FALSE, 1L, .d)
    expect_gt(.on$keep[["replayed"]], 0)
    expect_identical(.on$g, .off$g)
  })
  test_that("FOCE's eta = 0 solve is not served the record of the inner solve", {
    .skipAdj()
    withr::local_envvar(c(NLMIXR2EST_ADJ_CHECK_FORCE = "1:2,4:1"))
    .on <- .grads(TRUE, 1L, .d, interaction = FALSE)
    .off <- .grads(FALSE, 1L, .d, interaction = FALSE)
    expect_gt(.on$seeded[1], 0)
    expect_gt(.on$keep[["replayed"]], 0)
    expect_identical(.on$g, .off$g)
  })
  test_that("the final objective and the covariance step keep no records and count no sweeps", {
    .skipAdj()
    # (an evaluation: the only gradient is the post-hoc one, and nothing after it may record or declare blocks)
    .run <- function(cov) {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = cov,
          calcTables = FALSE,
          adjointGrad = TRUE,
          maxOuterIterations = 0L
        )
      )))
      list(kept = .f$env$nAdjKeep[["kept"]], seeded = unlist(.f$env$nAdjSeeded)[1], block = unlist(.f$env$nAdjBlock))
    }
    .none <- .run("")
    .rs <- .run("r,s")
    expect_equal(.rs$kept, .none$kept)
    expect_equal(unname(.none$block), unname(.none$seeded))
  })
  test_that("a second fit in the session starts without the first fit's setup", {
    .skipAdj()
    # (the second fit has more etas and reaches its first inner solves before it loads its own setup: with the
    # first fit's still loaded the kept records were written past their arrays)
    .one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .two <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        b <- 0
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
        cp <- center / v + b
        cp ~ add(add.sd)
      })
    }
    .run <- function(m) {
      suppressMessages(suppressWarnings(nlmixr2(
        m,
        .d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          adjointGrad = TRUE,
          etaPolish = "none",
          maxOuterIterations = 3L,
          sigdig = 4
        )
      )))
    }
    .run(.one)
    expect_true(is.finite(.run(.two)$objf))
  })
  test_that("a covariate that changes within a subject: no record is kept, and the gradient is the forward one", {
    .skipAdj()
    .d2 <- .d
    .d2$WT <- ifelse(.d2$TIME < 20, 60, 80) + .d2$ID
    .d3 <- .d2
    .d3$WT <- 60 + .d2$ID
    .m <- .mod |> rxode2::model(cl <- exp(tcl + eta.cl) * (WT / 70)^0.75)
    .one <- function(adj, d) {
      .g <- NULL
      .opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .x <- par + 0.02 * rep_len(c(1, -1), length(par))
        fn(.x)
        .g <<- as.numeric(gr(.x))
        list(x = par, convergence = 0L, message = "")
      }
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .m,
        d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adj,
          etaPolish = "none",
          outerOpt = .opt,
          sigdig = 8,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
        )
      )))
      list(g = .g, keep = .f$env$nAdjKeep[["replayed"]])
    }
    .a <- .one(TRUE, .d2)
    .b <- .one(FALSE, .d2)
    # (with the records of the inner solves the difference was 1e-4 to 1e-3)
    expect_lt(max(abs(.a$g - .b$g)) / max(abs(.b$g)), 1e-6)
    expect_equal(.a$keep, 0)
    expect_gt(.one(TRUE, .d3)$keep, 0)
  })
  test_that("no subject at steady state is replayed", {
    .skipAdj()
    .d$CMT <- ifelse(.d$EVID == 1L, 1L, 2L)
    .d$SS <- as.integer(.d$EVID == 1L)
    .d$II <- 24 * .d$SS
    .on <- .grads(TRUE, 1L, .d)
    expect_gt(.on$seeded[1], 0)
    expect_equal(.on$keep[["replayed"]], 0)
  })
})
