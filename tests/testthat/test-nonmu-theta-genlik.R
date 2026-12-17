# The non-mu theta step under general likelihoods: imp/impmap's M-step Newton
# update reads d(ll)/d(theta), and saem's nonMuThetaOpt="newton" reads
# d(rx_pred_)/d(phi0) where rx_pred_ is the per-observation loglik.

.genlikModels <- function() {
  list(
    dnorm = function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        linCmt() ~ add(add.sd) + dnorm()
      })
    },
    ll = function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        cp <- linCmt()
        ll(cp) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
      })
    },
    t = function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
        nu <- fix(5)
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        linCmt() ~ add(add.sd) + dt(nu)
      })
    }
  )
}

test_that("imp and impmap estimate non-mu thetas of general likelihoods like FOCEi", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  .d <- nlmixr2data::theo_sd
  .m <- .genlikModels()
  # dnorm() and the raw ll() are the normal density, so the add() fit is the
  # reference; t() is compared with FOCEi on the same model
  .norm <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  .ffNorm <- suppressWarnings(nlmixr2(.norm, .d, "focei", foceiControl(print = 0L, covMethod = "")))
  .ffT <- suppressWarnings(nlmixr2(.m$t, .d, "focei", foceiControl(print = 0L, covMethod = "")))
  .ctl <- list(
    imp = impControl(print = 0L, nIter = 40L, isample = 500L),
    impmap = impmapControl(print = 0L, nIter = 30L, isample = 300L)
  )
  for (.est in names(.ctl)) {
    for (.nm in names(.m)) {
      .ref <- if (.nm == "t") .ffT else .ffNorm
      rxode2::rxSetSeed(42)
      .fi <- suppressWarnings(nlmixr2(.m[[.nm]], .d, .est, .ctl[[.est]]))
      .info <- paste(.est, .nm)
      expect_true(all(is.finite(fixef(.fi))), info = .info)
      # tka and tv carry no eta: the M-step Newton update estimates them, and
      # add.sd through the likelihood (no err() for ll())
      expect_equal(unname(fixef(.fi)["tka"]), unname(fixef(.ref)["tka"]), tolerance = 0.05, info = .info)
      expect_equal(unname(fixef(.fi)["tv"]), unname(fixef(.ref)["tv"]), tolerance = 0.01, info = .info)
      expect_equal(unname(fixef(.fi)["add.sd"]), unname(fixef(.ref)["add.sd"]), tolerance = 0.02, info = .info)
    }
  }
})

# a covariate on tcl keeps the pooled phi1 step (which has no newton variant) out, so tka and tv are the phi0
.genlikTCov <- function() {
  function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      wt.cl <- 0.1
      eta.cl ~ 0.1
      add.sd <- 0.7
      nu <- fix(5)
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl + wt.cl * log(WT / 70)); v <- exp(tv)
      linCmt() ~ add(add.sd) + dt(nu)
    })
  }
}

test_that("saem's newton non-mu step under a t() likelihood matches the bobyqa refinement", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  .fit <- function(opt) {
    suppressWarnings(nlmixr2(
      .genlikTCov(),
      nlmixr2data::theo_sd,
      "saem",
      saemControl(print = 0, covMethod = "", calcTables = FALSE, seed = 1042, nonMuThetaOpt = opt)
    ))
  }
  .fitBo <- .fit("nelderMead")
  .n0 <- saemPhi0NewtonN_()
  .fitNt <- .fit("newton")
  .n <- saemPhi0NewtonN_() - .n0
  expect_gt(.n[["step"]], 0)
  expect_true(any(grepl("numerical (newton): tka, tv", .fitNt$runInfo, fixed = TRUE)))
  expect_true(any(grepl("numerical (bobyqa): tka, tv", .fitBo$runInfo, fixed = TRUE)))
  expect_equal(fixef(.fitNt)[["tka"]], fixef(.fitBo)[["tka"]], tolerance = 0.05)
  expect_equal(fixef(.fitNt)[["tv"]], fixef(.fitBo)[["tv"]], tolerance = 0.01)
  expect_equal(fixef(.fitNt)[["add.sd"]], fixef(.fitBo)[["add.sd"]], tolerance = 0.05)
})

test_that("saem's newton score under a t() likelihood matches finite differences", {
  skip_on_cran()
  skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
  saemPhi0NewtonCheck_(TRUE)
  on.exit(saemPhi0NewtonCheck_(FALSE))
  suppressWarnings(nlmixr2(
    .genlikTCov(),
    nlmixr2data::theo_sd,
    "saem",
    saemControl(
      nBurn = 2,
      nEm = 2,
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      seed = 1042,
      nonMuThetaOpt = "newton"
    )
  ))
  .r <- saemPhi0NewtonCheck_(FALSE)
  expect_length(.r$grad, 2L)
  expect_equal(.r$grad, .r$fd, tolerance = 1e-4)
})
