nmTest({
  test_that("optim makes sense", {
    dsn <- data.frame(i = 1:1000)
    dsn$time <- exp(rnorm(1000))
    dsn$DV <- rbinom(1000, 1, exp(-1 + dsn$time) / (1 + exp(-1 + dsn$time)))

    mod <- function() {
      ini({
        E0 <- 0.5
        Em <- 0.5
        E50 <- 2
        g <- fix(2)
      })
      model({
        v <- E0+Em*time^g/(E50^g+time^g)
        ll(bin) ~ DV * v - log(1 + exp(v))
      })
    }

    fit2 <- .nlmixr(mod, dsn, est = "optim")

    expect_true(inherits(fit2, "nlmixr2.optim"))

    fit3 <- fit2 |>
      ini(g=unfix) |>
      .nlmixr(dsn, "optim", optimControl(covMethod = "optim"))

    expect_true(inherits(fit3, "nlmixr2.optim"))

    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- log(c(0, 2.7, 100))
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }

    fit1 <- .nlmixr(one.cmt, nlmixr2data::theo_sd, est = "optim", optimControl(method = "L-BFGS-B"))

    expect_true(inherits(fit1, "nlmixr2.optim"))
  })

  test_that("optim sugar aliases dispatch and honor bounds", {
    # every alias is registered as an nlmixr2Est S3 method
    for (.a in c("neldermead", "bfgs", "cg", "lbfgsb", "sann", "brent")) {
      expect_true(!is.null(utils::getS3method("nlmixr2Est", .a)), info = .a)
    }
    # bounded-capable methods report unbounded=FALSE, the rest TRUE
    .unb <- function(a) attr(utils::getS3method("nlmixr2Est", a), "unbounded")(NULL)
    expect_false(.unb("brent"))
    expect_false(.unb("lbfgsb"))
    for (.a in c("neldermead", "bfgs", "cg", "sann")) {
      expect_true(.unb(.a), info = .a)
    }

    # the alias forces the corresponding optim() method end-to-end
    one.cmt <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7 })
      model({ ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)
        linCmt() ~ add(add.sd) })
    }
    fitNM <- .nlmixr(one.cmt, nlmixr2data::theo_sd, est = "neldermead")
    expect_equal(fitNM$optimControl$method, "Nelder-Mead")
    fitLB <- .nlmixr(one.cmt, nlmixr2data::theo_sd, est = "lbfgsb")
    expect_equal(fitLB$optimControl$method, "L-BFGS-B")
  })

  test_that("optim L-BFGS-B factr is two orders tighter than sigdig", {
    expect_equal(optimControl(sigdig = 3)$factr, 1e-5 / .Machine$double.eps)
    expect_equal(optimControl(sigdig = 3)$factr, foceiControl(sigdig = 3)$lbfgsFactr)
    expect_equal(optimControl(sigdig = NULL)$factr, 1e7)
    expect_equal(optimControl(factr = 1e9)$factr, 1e9)
  })

  test_that("optim L-BFGS-B reaches the n1qn1 optimum at the default sigdig", {
    skip_on_cran()
    set.seed(42)
    dsn <- data.frame(i = 1:1000)
    dsn$time <- exp(rnorm(1000))
    dsn$DV <- rbinom(1000, 1, exp(-1 + dsn$time) / (1 + exp(-1 + dsn$time)))
    mod <- function() {
      ini({
        E0 <- 0.5
        Em <- 0.5
        E50 <- 2
        g <- fix(2)
      })
      model({
        v <- E0 + Em * time^g / (E50^g + time^g)
        ll(bin) ~ DV * v - log(1 + exp(v))
      })
    }
    # 10^-sigdig factr stopped this fit ~1.6 OFV short
    .fit <- suppressWarnings(suppressMessages(
      nlmixr2(mod, dsn, est = "optim", optimControl(method = "L-BFGS-B", print = 0))
    ))
    .ref <- suppressWarnings(suppressMessages(
      nlmixr2(mod, dsn, est = "n1qn1", n1qn1Control(print = 0))
    ))
    expect_equal(.fit$objf, .ref$objf, tolerance = 1e-4)
  })

  test_that(".optimUnbound maps onto the bounds", {
    .lower <- c(0, -Inf, 0, -Inf, 1, 0)
    .upper <- c(Inf, 2, 1, Inf, 10, 0.004)
    .par <- c(0.7, 1, 0.3, -7, 1, 0.002)
    .t <- .optimUnbound(.par, .lower, .upper)
    # the start is kept, except on a bound
    expect_equal(.t$par, c(0.7, 1, 0.3, -7, 1.1, 0.002))
    expect_equal(.t$natural(.t$par), .t$par)
    expect_equal(.optimUnbound(5e-4, 0, Inf)$par, 5e-4)
    expect_equal(.t$deriv(.t$par)[1:4], rep(1, 4))
    for (.s in seq(-3, 3, by = 0.25)) {
      .u <- .t$par + .s
      .p <- .t$natural(.u)
      expect_true(all(.p >= .lower & .p <= .upper))
      .num <- (.t$natural(.u + 1e-6) - .t$natural(.u - 1e-6)) / 2e-6
      expect_equal(.t$deriv(.u), .num, tolerance = 1e-5)
    }
  })

  test_that("optim runs the requested method on a model with bounds (#2645)", {
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- function(est, ...) {
      suppressMessages(nlmixr2(.mod, nlmixr2data::theo_sd, est = est, control = optimControl(print = 0L, ...)))
    }
    .run <- function(est, ...) {
      .warn <- character(0)
      .f <- withCallingHandlers(.fit(est, ...), warning = function(w) {
        .warn <<- c(.warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      expect_false(any(grepl("L-BFGS-B", c(.warn, .f$runInfo, .f$optim$message))), info = est)
      .f
    }
    .nm <- .run("neldermead")
    expect_equal(.nm$optimControl$reltol, 1e-5)
    # Nelder-Mead and SANN never count a gradient, and SANN always uses `maxit`
    expect_true(is.na(.nm$optim$counts[[2]]))
    expect_equal(.nm$objf, 216.15, tolerance = 1e-3)
    .sann <- .run("sann", maxit = 50L)
    expect_equal(.sann$optim$counts[[1]], 50)
    expect_true(is.na(.sann$optim$counts[[2]]))
    .bfgs <- .run("bfgs")
    .cg <- .run("cg")
    expect_equal(.bfgs$objf, 216.15, tolerance = 1e-3)
    expect_equal(.cg$objf, 216.15, tolerance = 1e-3)
    expect_false(identical(.bfgs$optim$counts, .cg$optim$counts))
    # the bounds still reach L-BFGS-B
    expect_match(suppressWarnings(.fit("lbfgsb"))$optim$message, "CONVERGENCE")
  })

  test_that("optim does not stop at a negative objective (#2645)", {
    skip_on_cran()
    expect_equal(optimControl()$abstol, -Inf)
    .dat <- nlmixr2data::theo_sd
    .dat$DV <- .dat$DV / 1000
    .dat$AMT <- .dat$AMT / 1000
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.0007
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    for (.m in c("Nelder-Mead", "BFGS")) {
      .f <- suppressWarnings(suppressMessages(
        nlmixr2(.mod, .dat, est = "optim", control = optimControl(method = .m, print = 0L, reltol = 1e-8))
      ))
      expect_equal(.f$objf, -1607.5, tolerance = 1e-3, info = .m)
    }
  })

  test_that("optim keeps a residual error inside its bounds without L-BFGS-B (#2645)", {
    skip_on_cran()
    .mod <- function() {
      ini({
        a <- 5
        add.sd <- 1
        prop.sd <- 0.1
      })
      model({
        cp <- a * exp(-0.2 * time)
        cp ~ add(add.sd) + prop(prop.sd) + combined1()
      })
    }
    .time <- rep(seq(0, 12, by = 0.5), 8)
    # the sd grows as the prediction falls, so a free prop.sd is negative
    .dat <- data.frame(
      ID = 1,
      TIME = .time,
      DV = rxode2::rxWithSeed(42, {
        .pred <- 5 * exp(-0.2 * .time)
        .pred + (1 - 0.15 * .pred) * rxode2::rxnorm(n = length(.time))
      })
    )
    .dat <- .dat[order(.dat$TIME), ]
    for (.m in c("Nelder-Mead", "BFGS", "CG")) {
      for (.cov in c("r", "optim")) {
        .f <- suppressWarnings(suppressMessages(
          nlmixr2(.mod, .dat, est = "optim", control = optimControl(method = .m, print = 0L, covMethod = .cov))
        ))
        expect_gte(.f$theta[["add.sd"]], 0)
        expect_gte(.f$theta[["prop.sd"]], 0)
      }
    }

    # a start on the bound, where the map has no value
    .one <- function() {
      ini({
        a <- 5
        add.sd <- c(0.4, 0.4, 10)
      })
      model({
        cp <- a * exp(-0.2 * time)
        cp ~ add(add.sd)
      })
    }
    .f <- function(method, ...) {
      suppressWarnings(suppressMessages(
        nlmixr2(.one, .dat, est = "optim", control = optimControl(method = method, print = 0L, ...))
      ))
    }
    .ref <- .f("L-BFGS-B")
    expect_equal(.f("BFGS", solveType = "fun")$objf, .ref$objf, tolerance = 0.01)

    # an interval narrower than the difference step
    .narrow <- .one |> rxode2::ini(a = fix(5), add.sd = c(0.2, 0.2, 0.25)) |> suppressMessages()
    .n <- suppressWarnings(suppressMessages(
      nlmixr2(
        .narrow,
        .dat,
        est = "optim",
        control = optimControl(method = "BFGS", print = 0L, solveType = "fun", ndeps = 0.5)
      )
    ))
    expect_gt(.n$theta[["add.sd"]], 0.24)

    # the covariance on an active bound is on the scale of the parameters
    .low <- .one |> rxode2::ini(add.sd = c(2, 3, 10)) |> suppressMessages()
    .hess <- function(method) {
      suppressWarnings(suppressMessages(
        nlmixr2(.low, .dat, est = "optim", control = optimControl(method = method, print = 0L, covMethod = "optim"))
      ))$optim$hessian
    }
    expect_equal(diag(.hess("CG")), diag(.hess("L-BFGS-B")), tolerance = 0.05)
  })

  test_that("optim warns only about the bounds it ignores", {
    .mod <- function() {
      ini({
        a <- c(0, 5, 10)
        add.sd <- c(0, 1, 3)
      })
      model({
        cp <- a * exp(-0.2 * time)
        cp ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.mod)
    expect_warning(.optimWarnBounded(.ui, "BFGS"), "boundaries: a which are ignored in 'optim' with method='BFGS'")
    expect_silent(.optimWarnBounded(.ui, "L-BFGS-B"))
    .free <- suppressMessages(rxode2::ini(rxode2::rxode2(.mod), a = c(-Inf, 5, Inf)))
    expect_silent(.optimWarnBounded(.free, "BFGS"))
  })
})
