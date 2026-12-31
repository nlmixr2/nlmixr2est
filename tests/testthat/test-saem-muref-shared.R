# a theta, eta or covariate coefficient with a use outside its mu-referenced
# expression is not mu-referenced by saem (#2596)

.murefSharedUi <- function(
  line = "",
  cl = "cl <- exp(tcl + eta.cl)",
  v = "v <- exp(tv + eta.v)",
  ini = "",
  ka = "ka <- exp(tka + eta.ka)"
) {
  .txt <- sprintf(
    "function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; %s
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7
      })
      model({
        %s; %s; %s
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        %s
        cp <- center / v
        cp ~ add(add.sd)
      })
    }",
    ini,
    ka,
    cl,
    v,
    line
  )
  suppressMessages(rxode2::rxode2(eval(str2lang(.txt))))
}

.murefSharedLines <- function(ui, ...) {
  .l <- vapply(.saemDropMuRefFromModel(ui, ...), deparse1, character(1))
  .l[grepl("^(cl|v|f\\(depot\\)|tvcl|dif) <-", .l)]
}

test_that("a mu-referenced theta also used alone keeps its eta in the saem model", {
  .ui <- .murefSharedUi("f(depot) <- exp(tcl - 1)")
  expect_equal(
    .murefSharedLines(.ui),
    c("cl <- exp(tcl + eta.cl)", "v <- exp(tv)", "f(depot) <- exp(tcl - 1)")
  )
  expect_equal(.ui$saemParamsToEstimate, c("tka", "tcl", "tv", "eta.cl"))
  expect_equal(.ui$saemEtaTrans, c(1L, 4L, 3L))
  expect_equal(.ui$saemFixed, c(tka = FALSE, tcl = FALSE, tv = FALSE, eta.cl = TRUE))
  .rep <- .ui$saemModelPredReplaceLst
  expect_equal(.rep[["tcl"]], "THETA[2]")
  expect_equal(.rep[["eta.cl"]], "ETA[2]")
  expect_equal(.rep[["tv"]], "THETA[3] + ETA[3]")
  # the use may come first
  .ui <- .murefSharedUi(cl = "fd <- exp(tcl); cl <- exp(tcl + eta.cl)", line = "f(depot) <- fd")
  expect_equal(.saemMuRef(.ui)$nonMuEtas, "eta.cl")
})

test_that("etas combined with each other are parameters of their own", {
  for (.op in c("-", "+")) {
    .f <- paste0("f(depot) <- exp(eta.v ", .op, " eta.cl)")
    .ui <- .murefSharedUi(.f)
    expect_equal(.murefSharedLines(.ui), c("cl <- exp(tcl + eta.cl)", "v <- exp(tv + eta.v)", .f))
    expect_setequal(.saemMuRef(.ui)$nonMuEtas, c("eta.cl", "eta.v"))
    expect_true(all(c("eta.cl", "eta.v") %in% .ui$saemParamsToEstimate))
  }
})

test_that("mu-references that hold in every use are kept", {
  .ui <- .murefSharedUi("x <- exp(tcl + eta.cl); f(depot) <- x / x")
  expect_equal(.ui$saemParamsToEstimate, c("tka", "tcl", "tv"))
  expect_equal(.murefSharedLines(.ui)[1:2], c("cl <- exp(tcl)", "v <- exp(tv)"))
  # the order and the parentheses of the sum do not matter
  .ui <- .murefSharedUi(cl = "cl <- exp(eta.cl + b * WT + tcl)", ini = "b <- 0.001;")
  expect_equal(.murefSharedLines(.ui), c("cl <- exp(tcl)", "v <- exp(tv)"))
  expect_equal(.ui$saemParamsToEstimate, c("tka", "tcl", "b", "tv"))
})

test_that("a use that only reports a value does not change the estimation model", {
  .ui <- .murefSharedUi("tvcl <- exp(tcl); dif <- exp(eta.v + eta.cl)")
  expect_equal(.ui$saemParamsToEstimate, c("tka", "tcl", "tv"))
  expect_equal(.murefSharedLines(.ui), c("cl <- exp(tcl)", "v <- exp(tv)", "tvcl <- 0", "dif <- 0"))
  # the prediction model outputs them as written
  expect_equal(
    .murefSharedLines(.ui, all = TRUE),
    c("cl <- exp(tcl + eta.cl)", "v <- exp(tv + eta.v)", "tvcl <- exp(tcl)", "dif <- exp(eta.v + eta.cl)")
  )
  expect_equal(.ui$saemModelPredReplaceLst[["tcl"]], "THETA[2]")
})

test_that("covariate coefficients follow the same rule", {
  .cl <- "cl <- exp(tcl + b * WT + eta.cl)"
  # the coefficient is used alone: tcl stays mu-referenced, WT is a solve input
  .ui <- .murefSharedUi("f(depot) <- exp(b)", cl = .cl, ini = "b <- 0.001;")
  expect_equal(.murefSharedLines(.ui)[1], "cl <- exp(tcl + b * WT)")
  expect_equal(.ui$saemInParsAndMuRefCovariates$inPars, "WT")
  expect_true("b" %in% .ui$saemParamsToEstimateCov)
  # tcl is used alone: WT stays a covariate of tv and is also a solve input
  .ui <- .murefSharedUi(
    "f(depot) <- exp(tcl - 1)",
    cl = .cl,
    v = "v <- exp(tv + b2 * WT + eta.v)",
    ini = "b <- 0.001; b2 <- 0.001;"
  )
  expect_equal(.murefSharedLines(.ui)[1:2], c("cl <- exp(tcl + b * WT + eta.cl)", "v <- exp(tv)"))
  expect_equal(.ui$saemInParsAndMuRefCovariates, list(inPars = "WT", covars = "WT"))
  expect_equal(.ui$saemMuRefCovariateDataFrame$covariateParameter, "b2")
})

test_that("a theta or coefficient multiplying another covariate is a use of its own", {
  .ui <- .murefSharedUi(v = "v <- exp(tv + eta.v + WT * tcl)")
  expect_equal(.murefSharedLines(.ui), c("cl <- exp(tcl + eta.cl)", "v <- exp(tv + WT * tcl)"))
  # nor does such a theta absorb its own covariate
  .ok <- .muRefHolds(
    list(quote(cl <- exp(tcl + eta.cl + b * WT)), quote(v <- exp(tv + eta.v + tcl * AGE))),
    data.frame(theta = c("tcl", "tv"), eta = c("eta.cl", "eta.v")),
    data.frame(theta = c("tcl", "tv"), covariate = c("WT", "AGE"), covariateParameter = c("b", "tcl"))
  )
  expect_equal(.ok, list(mu = c(FALSE, TRUE), cov = c(FALSE, FALSE)))
  .ui <- .murefSharedUi(
    cl = "cl <- exp(tcl + eta.cl + WT * b)",
    v = "v <- exp(tv + eta.v + AGE * b)",
    ini = "b <- 0.001;"
  )
  expect_equal(.murefSharedLines(.ui), c("cl <- exp(tcl + WT * b)", "v <- exp(tv + AGE * b)"))
  expect_equal(.ui$saemParamsToEstimate, c("tka", "tcl", "tv", "b"))
})

test_that("an eta is only dropped next to its own theta", {
  .mu <- data.frame(theta = c("tcl", "tv"), eta = c("eta.cl", "eta.v"))
  .cov <- data.frame(theta = "tcl", covariate = "WT", covariateParameter = "b")
  .drop <- function(e) deparse1(.saemDropParameters(e, .mu, .cov))
  expect_equal(.drop(quote(exp(tcl + eta.cl + b * WT - 1))), "exp(tcl - 1)")
  expect_equal(.drop(quote(exp(tcl + (eta.cl + b * WT)))), "exp(tcl)")
  expect_equal(.drop(quote(exp(eta.cl + eta.v - 1))), "exp(eta.cl + eta.v - 1)")
  expect_equal(.drop(quote(exp(tv + eta.v + b * WT))), "exp(tv + b * WT)")
})

test_that("bounds of a theta without an eta skip the covariate coefficients", {
  .ui <- .murefSharedUi(
    "f(depot) <- exp(tcl - 1)",
    ka = "ka <- exp(tka + b * WT + eta.ka)",
    ini = "b <- c(0, 0.001, 0.1);"
  )
  .ui <- suppressMessages(rxode2::ini(.ui, tcl = c(-2, 1, 3)))
  expect_equal(.ui$saemParamsToEstimate, c("tka", "b", "tcl", "tv", "eta.cl"))
  # kernel columns: tka, tcl, tv, eta.cl
  expect_equal(.saemPhi0Bounds(.ui, 1L), list(lower = -2, upper = 3))
})

test_that("collapsed IOV declines a random effect used more than once", {
  .reason <- function(line, cl = "cl <- exp(tcl + eta.cl + iov.cl)") {
    .ui <- .murefSharedUi(line, cl = cl, ini = "iov.cl ~ 0.05 | OCC;")
    .info <- .saemIovInfo(.ui, data.frame(OCC = 1:2))
    if (is.character(.info)) .info else .saemIovCollapsedDecline(.ui, .info)
  }
  expect_null(.reason("x <- 1"))
  expect_type(.reason("", "if (WT > 70) cl <- exp(tcl + eta.cl + iov.cl) else cl <- 1"), "character")
  for (.l in c(
    "f(depot) <- exp(iov.cl)",
    "f(depot) <- exp(tcl + eta.cl)",
    "dev <- eta.cl",
    "if (OCC == 1) x <- iov.cl",
    "f(depot) <- exp(tcl - 1)"
  )) {
    expect_type(.reason(.l), "character")
  }
})

test_that("another estimator's ui keeps rxode2's mu-references", {
  .ui <- rxode2::rxUiDecompress(.murefSharedUi("f(depot) <- exp(tcl - 1)"))
  assign("control", structure(list(), class = "monolixControl"), envir = .ui)
  expect_equal(.saemMuRef(.ui)$mu, .ui$muRefDataFrame)
  assign("control", saemControl(), envir = .ui)
  expect_equal(.saemMuRef(.ui)$nonMuEtas, "eta.cl")
})

test_that("nlme pairs only the mu-references that hold everywhere", {
  .ui <- rxode2::rxUiDecompress(.murefSharedUi("f(depot) <- exp(tcl - 1)"))
  assign("control", nlmeControl(), envir = .ui)
  expect_equal(
    deparse1(.ui$nlmeModel),
    "DV ~ .nlmixrNlmeFun(pars = list(tka = tka + eta.ka, tv = tv + eta.v, tcl = tcl, eta.cl = eta.cl), id = ID)"
  )
  expect_equal(.murefSharedLines(.ui, noCovs = TRUE)[1], "cl <- exp(tcl + eta.cl)")
  # two etas on one theta
  .ui <- rxode2::rxUiDecompress(.murefSharedUi("f(depot) <- exp(tv - 4)", v = "v <- exp(tcl + eta.v)"))
  assign("control", nlmeControl(), envir = .ui)
  expect_equal(.saemMuRef(.ui)$mu$eta, "eta.ka")
  expect_setequal(.saemMuRef(.ui)$nonMuEtas, c("eta.cl", "eta.v"))
})

test_that("removing an eta leaves the other parameters where they are", {
  .rm <- function(f, eta) {
    .new <- suppressMessages(.downgradeEtas(.murefSharedUi(paste("f(depot) <-", f)), eta))
    vapply(.new$lstExpr, deparse1, character(1))[c(1:3, 6)]
  }
  expect_equal(
    .rm("exp(tcl - 1)", "eta.ka"),
    c("ka <- exp(tka)", "cl <- exp(tcl + eta.cl)", "v <- exp(tv + eta.v)", "f(depot) <- exp(tcl - 1)")
  )
  expect_equal(.rm("exp(tcl - 1)", "eta.cl")[c(2, 4)], c("cl <- exp(tcl)", "f(depot) <- exp(tcl - 1)"))
  expect_equal(.rm("exp(eta.v + eta.cl)", "eta.ka")[4], "f(depot) <- exp(eta.v + eta.cl)")
  expect_equal(.rm("exp(eta.v + eta.cl)", "eta.cl")[c(2, 4)], c("cl <- exp(tcl)", "f(depot) <- exp(eta.v)"))
  expect_equal(.rm("exp(eta.cl)", "eta.cl")[4], "f(depot) <- exp(0)")
  expect_equal(.rm("exp(eta.cl + eta.v - 1)", "eta.ka")[4], "f(depot) <- exp(eta.cl + eta.v - 1)")
  expect_equal(.rm("exp(tcl - 1)", character(0))[1], "ka <- exp(tka + eta.ka)")
})

nmTest({
  test_that("saem fits the model as written (#2596)", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .ctl <- saemControl(print = 0, nBurn = 30, nEm = 30, seed = 1, covMethod = "", logLik = FALSE)
    for (.f in c("exp(tcl - 1)", "exp(eta.v - eta.cl)")) {
      .ui <- .murefSharedUi(paste("f(depot) <-", .f))
      .fit <- suppressMessages(nlmixr2(.ui, .d, "saem", .ctl))
      .par <- cbind(data.frame(id = seq_len(nrow(.fit$eta))), as.list(.fit$theta), .fit$eta[, -1])
      .mod <- rxode2::rxode2({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        f(depot) <- fd
        cp <- center / v
      })
      .par$fd <- eval(str2lang(.f), .par)
      .cp <- rxode2::rxSolve(.mod, .par, .d, returnType = "data.frame", addDosing = FALSE)$cp
      expect_equal(as.data.frame(.fit)$IPRED, .cp, tolerance = 1e-6)
      # and the kernel solved with the eta as a parameter
      expect_true("eta.cl" %in% rxode2::rxParam(attr(.fit$saem, "saem.cfg")$opt$.rx))
    }
  })

  test_that("nlme fits the model as written (#2596)", {
    skip_on_cran()
    .ui <- .murefSharedUi("base <- exp(tcl - 4)")
    .ui <- suppressMessages(rxode2::model(.ui, cp <- center / v + base))
    .fit <- suppressWarnings(suppressMessages(nlmixr2(
      .ui,
      nlmixr2data::theo_sd,
      "nlme",
      nlmeControl(verbose = FALSE, returnObject = TRUE)
    )))
    .df <- as.data.frame(.fit)
    expect_equal(.df$IPRED, .df$center / .df$v + exp(.fit$theta[["tcl"]] - 4), tolerance = 1e-6)
    expect_equal(.df$cl, exp(.fit$theta[["tcl"]] + .df$eta.cl), tolerance = 1e-6)
    # nlme's own predictions, not only the tables
    expect_equal(as.numeric(stats::fitted(.fit$nlme)), .df$IPRED, tolerance = 1e-4)
  })
})
