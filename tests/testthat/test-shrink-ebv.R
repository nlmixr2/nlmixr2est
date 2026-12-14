.ebvShrinkTab <- function(etas, omega) {
  .df <- data.frame(ID = seq_len(nrow(etas)), etas)
  .pars <- .Call(`_nlmixr2est_nlmixr2Parameters`, c(tv = 1), .df)
  .om <- diag(omega, ncol(etas))
  dimnames(.om) <- list(names(etas), names(etas))
  .Call(`_nlmixr2est_calcShrinkOnly`, .om, .pars$eta.lst, nrow(etas))
}

.ebvPhiC <- function(v, etaNames) {
  lapply(v, function(x) {
    .m <- diag(x, length(etaNames))
    dimnames(.m) <- list(etaNames, etaNames)
    .m
  })
}

test_that("EBV shrinkage is the mean conditional variance over omega", {
  .n <- c("eta.cl", "eta.v")
  .om <- diag(c(0.4, 0.2))
  dimnames(.om) <- list(.n, .n)
  .phiC <- .ebvPhiC(c(0.1, 0.2, 0.3), .n)
  .s <- .shrinkEbv(.shrinkEbvPhiC(.phiC), .om, c(.n, "IWRES"))
  expect_identical(rownames(.s), .shrinkEbvRows)
  expect_equal(.s["ebv var shrinkage (%)", "eta.cl"], 100 * 0.2 / 0.4)
  expect_equal(.s["ebv var shrinkage (%)", "eta.v"], 100)
  expect_equal(.s["ebv sd shrinkage (%)", "eta.cl"], 100 * (1 - sqrt(0.5)))
  expect_equal(.s["ebv sd shrinkage (%)", "eta.v"], 100)
  expect_true(all(is.na(.s[, "IWRES"])))
  # a conditional variance above omega: sd shrinkage is capped at 100%
  .s <- .shrinkEbv(.shrinkEbvPhiC(.ebvPhiC(c(0.5, 0.5), .n)), .om, .n)
  expect_equal(.s["ebv var shrinkage (%)", "eta.cl"], 125)
  expect_equal(.s["ebv sd shrinkage (%)", "eta.cl"], 100)
  # a non-invertible subject (NA) is left out of the mean
  .v <- .shrinkEbvPhiC(c(.ebvPhiC(c(0.1, 0.3), .n), list(NA_real_)))
  expect_identical(dim(.v), c(3L, 2L))
  expect_equal(.shrinkEbv(.v, .om, "eta.cl")[1, 1], 100 * 0.2 / 0.4)
  # one eta: still a subjects x 1 matrix
  expect_identical(dim(.shrinkEbvPhiC(.ebvPhiC(c(0.1, 0.3), "eta.cl"))), c(2L, 1L))
  # zero omega, unknown eta and no phiC give NA
  .om0 <- .om
  .om0["eta.v", "eta.v"] <- 0
  expect_true(is.na(.shrinkEbv(.v, .om0, "eta.v")[1, 1]))
  expect_true(is.na(.shrinkEbv(.v, .om, "eta.ka")[1, 1]))
  expect_null(.shrinkEbvPhiC(NULL))
  expect_true(all(is.na(.shrinkEbv(NULL, .om, .n))))
})

test_that("EBV rows are appended to the shrinkage table, other rows unchanged", {
  .s <- .ebvShrinkTab(data.frame(eta.cl = c(0.1, -0.3, 0.2, 0.05)), 0.4)
  .e <- new.env(parent = emptyenv())
  .e$omega <- matrix(0.4, 1, 1, dimnames = list("eta.cl", "eta.cl"))
  .e$phiC <- .ebvPhiC(c(0.1, 0.2, 0.3, 0.2), "eta.cl")
  .r <- .shrinkAddEbv(.s, .e)
  expect_identical(row.names(.r), c(row.names(.s), .shrinkEbvRows))
  expect_equal(.r[seq_len(nrow(.s)), ], .s)
  expect_equal(.r["ebv var shrinkage (%)", "eta.cl"], 50)
  expect_true(is.na(.r["ebv var shrinkage (%)", "IWRES"]))
  # adding twice keeps one set of rows
  expect_identical(.shrinkAddEbv(.r, .e), .r)
  # no phiC: the rows are NA
  .r <- .shrinkAddEbv(.s, new.env(parent = emptyenv()))
  expect_true(all(is.na(.r[.shrinkEbvRows, ])))
  # IOV: only the subject-level table is filled; Omega is a list by level
  .e$omega <- list(id = .e$omega, occ = matrix(1, 1, 1, dimnames = list("iov.cl", "iov.cl")))
  .l <- list(id = .s, occ = .ebvShrinkTab(data.frame(iov.cl = c(0.2, -0.1, 0.4)), 1))
  .r <- .shrinkAddEbv(.l, .e)
  expect_equal(.r$id["ebv var shrinkage (%)", "eta.cl"], 50)
  expect_true(all(is.na(.r$occ[.shrinkEbvRows, ])))
})

test_that("SAEM chain variances: an unsampled subject keeps its prior variance", {
  .e <- new.env(parent = emptyenv())
  .e$est <- "saem"
  .e$omega <- matrix(0.4, 1, 1, dimnames = list("eta.cl", "eta.cl"))
  .e$shrinkEbvSaem <- matrix(c(0.1, NA, 0.1), ncol = 1, dimnames = list(NULL, "eta.cl"))
  # the chains fill the ebv rows; phiC fills extra rows labeled by its pass
  .e$phiC <- .ebvPhiC(c(0.4, 0.4, 0.4), "eta.cl")
  .s <- .shrinkAddEbv(.ebvShrinkTab(data.frame(eta.cl = c(0.1, -0.3, 0.2)), 0.4), .e)
  expect_equal(.s["ebv var shrinkage (%)", "eta.cl"], 100 * mean(c(0.1, 0.4, 0.1)) / 0.4)
  expect_equal(.s["ebv focei var shrinkage (%)", "eta.cl"], 100)
  .e$phiCSource <- "FOCE"
  .s <- .shrinkAddEbv(.ebvShrinkTab(data.frame(eta.cl = c(0.1, -0.3, 0.2)), 0.4), .e)
  expect_equal(.s["ebv foce sd shrinkage (%)", "eta.cl"], 100)
  expect_false(any(grepl("focei", row.names(.s))))
  # a fit saved without phiCSource: focei rows
  .e$phiCSource <- NULL
  .s <- .shrinkAddEbv(.ebvShrinkTab(data.frame(eta.cl = c(0.1, -0.3, 0.2)), 0.4), .e)
  expect_equal(.s["ebv focei var shrinkage (%)", "eta.cl"], 100)
  rm("phiCSource", envir = .e)
  # temporary etas: phiC
  .e$saemPseudoEtas <- "rx.eta.tka"
  .s <- .shrinkAddEbv(.ebvShrinkTab(data.frame(eta.cl = c(0.1, -0.3, 0.2)), 0.4), .e)
  expect_equal(.s["ebv var shrinkage (%)", "eta.cl"], 100)
  .e$saemPseudoEtas <- NULL
  # no nEm iterations: no chain draws
  .c <- new.env(parent = emptyenv())
  .c$phiM <- array(0, c(3L, 3L, 4L, 1L))
  .c$saem0 <- list()
  .c$saemControl <- list(mcmc = list(niter = c(4L, 1L)))
  .c$ranef <- data.frame(ID = 1:3, eta.cl = 0)
  expect_null(.shrinkEbvSaemChains(.c))
  # an early stop after 1 of nEm = 100: the window counts what ran, not nEm
  .c$phiM <- array(0, c(3L, 3L, 5L, 1L))
  .c$saemControl <- list(mcmc = list(niter = c(4L, 100L)))
  expect_null(.shrinkEbvSaemChains(.c))
  # not SAEM: phiC
  .e$est <- "focei"
  .s <- .shrinkAddEbv(.ebvShrinkTab(data.frame(eta.cl = c(0.1, -0.3, 0.2)), 0.4), .e)
  expect_equal(.s["ebv var shrinkage (%)", "eta.cl"], 100)
})

test_that("an objective pass adds phiC without replacing the fit's own", {
  .pass <- function(v) {
    .n <- new.env(parent = emptyenv())
    .n$phiC <- .ebvPhiC(v, "eta.cl")
    .n$phiH <- .n$phiC
    .n$llikObs <- v
    list(env = .n)
  }
  # no phiC of its own (SAEM): taken, and the pass recorded
  .e <- new.env(parent = emptyenv())
  .addFoceiInfoToFit(.e, .pass(0.2), "FOCE")
  expect_equal(.e$phiC[[1]][1, 1], 0.2)
  expect_identical(.e$phiCSource, "FOCE")
  # a later pass replaces an added phiC
  .addFoceiInfoToFit(.e, .pass(0.3), "FOCEi")
  expect_equal(.e$phiC[[1]][1, 1], 0.3)
  expect_identical(.e$phiCSource, "FOCEi")
  # FO evaluates at eta = 0: never its phiC
  .addFoceiInfoToFit(.e, .pass(0.9), "FO")
  expect_equal(.e$phiC[[1]][1, 1], 0.3)
  expect_equal(.e$llikObs, 0.9)
  # the fit's own phiC (FOCEi fit) is kept
  .f <- new.env(parent = emptyenv())
  .f$phiC <- .ebvPhiC(0.1, "eta.cl")
  .addFoceiInfoToFit(.f, .pass(0.5), "FOCE")
  expect_equal(.f$phiC[[1]][1, 1], 0.1)
  expect_null(.f$phiCSource)
  expect_equal(.f$llikObs, 0.5)
})

nmTest({
  # y = tv + eta + eps is linear-Gaussian, so the FOCEi conditional variance
  # is exact: 1 / (n / sigma^2 + 1 / omega)
  .ebvLinFit <- function(nobs, omega, sd, nid = 60L, est = "focei", control = list()) {
    .lin <- function() {
      ini({
        tv <- 1
        eta.v ~ 0.3
        add.sd <- 0.5
      })
      model({
        v <- tv + eta.v
        v ~ add(add.sd)
      })
    }
    .d <- rxode2::rxWithSeed(1734L, {
      .eta <- stats::rnorm(nid, 0, sqrt(omega))
      data.frame(
        ID = rep(seq_len(nid), each = nobs),
        TIME = rep(seq_len(nobs), nid),
        DV = 1 + rep(.eta, each = nobs) + stats::rnorm(nid * nobs, 0, sd)
      )
    })
    suppressMessages(suppressWarnings(
      nlmixr2(.lin, .d, est = est, control = c(list(print = 0L, covMethod = ""), control))
    ))
  }

  .ebvClosed <- function(fit, nobs) {
    .om <- fit$omega["eta.v", "eta.v"]
    .s2 <- fit$theta[["add.sd"]]^2
    100 * (1 / (nobs / .s2 + 1 / .om)) / .om
  }

  test_that("EBV shrinkage matches the linear-Gaussian closed form", {
    .fit <- .ebvLinFit(4L, 0.3, 0.5)
    .s <- .fit$shrink
    expect_equal(.s["ebv var shrinkage (%)", "eta.v"], .ebvClosed(.fit, 4L), tolerance = 1e-4)
    .v <- .s["ebv var shrinkage (%)", "eta.v"]
    expect_equal(.s["ebv sd shrinkage (%)", "eta.v"], 100 * (1 - sqrt(1 - .v / 100)))
    expect_true(is.na(.s["ebv var shrinkage (%)", "IWRES"]))
    # the existing rows are unchanged
    .stored <- get("shrink", envir = .fit$env, inherits = FALSE)
    expect_equal(.s[row.names(.stored), ], .stored)
    expect_identical(tail(row.names(.s), 2), .shrinkShapiroRows)
  })

  test_that("rich data: both shrinkages near 0; sparse: both large", {
    .rich <- .ebvLinFit(20L, 0.5, 0.1)$shrink
    expect_lt(abs(.rich["ebv var shrinkage (%)", "eta.v"]), 2)
    expect_lt(abs(.rich["var shrinkage (%)", "eta.v"]), 10)
    .sparse <- .ebvLinFit(2L, 0.1, 1)$shrink
    expect_gt(.sparse["ebv var shrinkage (%)", "eta.v"], 50)
    expect_gt(.sparse["var shrinkage (%)", "eta.v"], 50)
  })

  test_that("SAEM: EBV shrinkage from the fit's own chains", {
    # the uninformative-eta probe flags every subject of this dose-free model
    .fit <- .ebvLinFit(4L, 0.3, 0.5, est = "saem", control = list(handleUninformativeEtas = FALSE))
    expect_null(.fit$env$phiC)
    .s <- .fit$shrink
    # Monte Carlo draws, so only close to the closed form
    expect_equal(.s["ebv var shrinkage (%)", "eta.v"], .ebvClosed(.fit, 4L), tolerance = 0.05)
    expect_true(is.matrix(.fit$env$shrinkEbvSaem))
    # the same draws addCondDist() takes from the chains
    # nmc = "auto" is resolved in the fit
    .cd <- addCondDist(.fit, nsamp = .fit$saemNmc * (.fit$saemControl$mcmc$niter[2] %/% 2L))
    expect_identical(attr(.cd$condDist, "method"), "saem")
    expect_equal(.s["ebv var shrinkage (%)", "eta.v"], .cd$condDistShrinkage[["eta.v"]])
    expect_false(any(grepl("^ebv foce", row.names(.s))))
    # addCwres() adds FOCEi rows; linear-Gaussian, so its phiC is exact at any eta
    .fit <- addCwres(.fit, updateObject = FALSE)
    expect_identical(.fit$env$phiCSource, "FOCEi")
    .s2 <- .fit$shrink
    expect_equal(.s2["ebv focei var shrinkage (%)", "eta.v"], .ebvClosed(.fit, 4L), tolerance = 1e-4)
    expect_equal(.s2["ebv var shrinkage (%)", "eta.v"], .s["ebv var shrinkage (%)", "eta.v"])
    expect_identical(tail(row.names(.s2), 2), .shrinkShapiroRows)
  })

  test_that("setOfv() on a FOCEi fit keeps the fit's own phiC", {
    .fit <- .ebvLinFit(4L, 0.3, 0.5)
    # a marker no objective pass reproduces
    .phiC <- lapply(.fit$env$phiC, function(m) m * 7)
    assign("phiC", .phiC, envir = .fit$env)
    .fit <- setOfv(.fit, "fo")
    .fit <- setOfv(.fit, "foce")
    expect_identical(.fit$env$phiC, .phiC)
    expect_false(exists("phiCSource", envir = .fit$env, inherits = FALSE))
  })
})
