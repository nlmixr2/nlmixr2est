nmTest({
  # Warfarin subject 6 at these thetas has two inner modes on one flat ridge (#1811): eta.ka = -0.264 (inner
  # objective 6.625922, the lower one) and -0.372 (6.625939).  Their log det H differ by 0.86, so the objective
  # depended on which one the inner search started near.
  .dat <- nlmixr2data::warfarin
  .dat <- .dat[.dat$dvid == "cp" & .dat$id == 6, ]
  .dat <- data.frame(ID = 1, TIME = .dat$time, AMT = .dat$amt, DV = .dat$dv, EVID = .dat$evid, WT = .dat$wt)

  .mod <- function() {
    ini({
      tka <- -0.0873405540103
      tcl <- -2.2228258779096
      tv <- 1.9984283469501
      tq <- -2.8332689273511
      tvp <- 2.3045014259650
      wtcl <- 0.6317271742102
      wtv <- 0.7775300268863
      wtq <- 0.7070644734371
      wtvp <- 0.7884481397716
      add.sd <- 0.6395096675504
      prop.sd <- 0.0652522984652
      eta.ka ~ 0.6538591189173
      eta.cl ~ 0.2230045582764
      eta.v ~ 0.0475044514814
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v) * (WT / 70)^wtv
      q <- exp(tq) * (WT / 70)^wtq
      vp <- exp(tvp) * (WT / 70)^wtvp
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
      d/dt(periph) <- q / v * center - q / vp * periph
      cp <- center / v
      llsd <- sqrt(add.sd^2 + (prop.sd * cp)^2)
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2
    })
  }

  # the same likelihood as a Gaussian endpoint: the exact Hessian then comes from the second-order model
  .modG <- .mod
  .n <- length(body(.modG)[[3]][[2]])
  body(.modG)[[3]][[2]][[.n]] <- quote(cp ~ add(add.sd) + prop(prop.sd) + combined2())

  .eval <- function(ka, mod = .mod) {
    .eta <- matrix(c(ka, 0.17, 0.342), 1, dimnames = list(NULL, c("eta.ka", "eta.cl", "eta.v")))
    .ctl <- laplaceControl(
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 4,
      maxOuterIterations = 0,
      maxInnerIterations = 1000,
      etaMat = .eta
    )
    suppressMessages(suppressWarnings(nlmixr2(mod, .dat, "laplace", control = .ctl)))
  }

  .check <- function(mod) {
    .low <- .eval(-0.264, mod)
    .high <- .eval(-0.372, mod)
    # both searches look along the flat direction; only the one started at the higher mode moves
    expect_gt(.low$env$nEtaRidge[["flat"]], 0)
    expect_equal(.low$env$nEtaRidge[["moved"]], 0)
    expect_gt(.high$env$nEtaRidge[["moved"]], 0)
    expect_equal(.high$etaObf$eta.ka, .low$etaObf$eta.ka, tolerance = 5e-3)
    expect_lt(abs(.high$objf - .low$objf), 0.01)
    # 2 f + log det H + log det Omega at the lower mode, from tight-tolerance solves in plain R
    expect_lt(abs(.high$objf - (14.3732 - 8 * log(2 * pi))), 0.02)
  }

  test_that("the Laplace objective of an ll() endpoint uses the lower of two inner modes on a flat ridge", {
    skip_on_cran()
    .check(.mod)
  })

  test_that("the Laplace objective of a Gaussian endpoint uses the lower of two inner modes on a flat ridge", {
    skip_on_cran()
    .check(.modG)
  })

  test_that("the search also runs where the exact Hessian is never finite (finite differences)", {
    skip_on_cran()
    # a zero whose second derivative is NaN everywhere
    rxode2::rxFun("nanZero", "x", "double nanZero(double x) { return 0.0; }")
    rxode2::rxFun("nanZeroD", "x", "double nanZeroD(double x) { return 0.0; }")
    rxode2::rxFun("nanZeroDD", "x", "double nanZeroDD(double x) { return 0.0 / 0.0; }")
    suppressWarnings(rxode2::rxD("nanZero", list(function(x) paste0("nanZeroD(", x, ")"))))
    suppressWarnings(rxode2::rxD("nanZeroD", list(function(x) paste0("nanZeroDD(", x, ")"))))
    on.exit(
      for (.f in c("nanZero", "nanZeroD", "nanZeroDD")) {
        rxode2::rxRmFun(.f)
      }
    )
    for (.m in list(.mod, .modG)) {
      body(.m)[[3]][[2]][[2]] <- quote(ka <- exp(tka + eta.ka) + nanZero(eta.ka))
      .check(.m)
      .fit <- .eval(-0.372, .m)
      expect_gt(.fit$env$nInnerSolves[["hess2"]], 0)
      expect_gt(.fit$env$nInnerSolves[["hessFd"]], 0)
      # counted once for the subject
      expect_true(any(grepl("not finite for 1 subjects", .fit$runInfo)))
    }
  })

  test_that("derivative legs that start at eta = 0 use the mode the objective uses", {
    skip_on_cran()
    # the prior of eta.ka moved to 0.3 through the ll(): the same objective, and a search from eta = 0 (mceta = 0)
    # now ends in the higher mode
    .modS <- .mod
    .b <- body(.modS)[[3]][[2]]
    .b[[2]] <- quote(ka <- exp(tka - 0.3 + eta.ka))
    .b[[length(.b)]] <- quote(
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2 + (0.3 * eta.ka - 0.045) / 0.6538591189173 / 8
    )
    body(.modS)[[3]][[2]] <- .b
    .grad <- function(mceta, fast) {
      .g <- NULL
      .opt <- function(par, fn, gr, ...) {
        fn(par)
        .g <<- gr(par)
        list(x = par, convergence = 0L, message = "probe")
      }
      .ctl <- laplaceControl(
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        sigdig = 4,
        maxInnerIterations = 1000,
        mceta = mceta,
        fast = fast,
        outerOpt = .opt,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
      )
      .fit <- suppressMessages(suppressWarnings(nlmixr2(.modS, .dat, "laplace", control = .ctl)))
      list(g = .g, moved = .fit$env$nEtaRidge[["moved"]])
    }
    .zero <- .grad(0, FALSE)
    # the exact gradient at the lower mode
    .exact <- .grad(-2, TRUE)
    expect_gt(.zero$moved, 1)
    # legs left in the higher mode gave components near -5e4 here
    expect_lt(max(abs(.zero$g)), 1e4)
    # finite differences on the flat ridge are only good to about 20%
    expect_lt(max(abs(.zero$g - .exact$g)), 0.3 * max(abs(.exact$g)))
  })
})
