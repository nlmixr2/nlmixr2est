# Analytic FOCEI covariance: the standalone engine (foceiCov / foceiCovAnalytic)
# and the covMethod="analytic" seam (analytic R-matrix while the optimizer is live,
# with a finite-difference fallback out of scope).
#
# EVERY fit here PINS sigdig.  That is load-bearing, not decoration:
#
#   * These references are pinned to NONMEM output, so reproducing the standard
#     errors requires the same tolerances the ODE optimization ran at.  sigdig sets
#     both (rtol = 10^-sigdig, atol = 10^(-sigdig-3)) AND the optimizer tolerances,
#     so it fixes WHERE the fit converges, not just how accurately it is evaluated.
#   * The comparison tests additionally need MATCHED precision on both sides: the
#     gold-FD Hessian solves at a fixed 1e-12 and the analytic augmented solve is
#     10^-(sigdig+6), which is why those fits pin sigdig = 6 (449d18c49) rather
#     than 4.  Do not "simplify" them to one value.
#   * The observed information here is near-singular, and on the BLOCK-Omega model the
#     outer optimizer does not reach a local minimum below sigdig = 5: the objective at
#     the stopping point is 436.25 (sigdig 3) / 435.22 (sigdig 4) against 432.37
#     (sigdig 5), and the smallest eigenvalue of the observed information is negative
#     there (-4.8e+03 / -6.7e+02), so two SEs are NaN.  That is the point, not the
#     engine: an independent brute-force central-FD Hessian of the same objective at the
#     same estimates has the SAME negative eigenvalue (-671.23 at sigdig 4, against the
#     analytic -671.5) and the same NaN SEs.  See nlmixr2est#1055.  The block-Omega
#     tests therefore pin sigdig = 6.
#
# The unpinned fits previously inherited the package default, which moved 4 -> 3 in
# 7d3c7b62d and silently invalidated them.  sigdig = 4 restores what they were
# written against; pin it explicitly so a future default change cannot repeat this.

nmTest({
  .cov_one_cmt <- function() {
    ini({
      tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot)  <- -ka * depot
      d/dt(center) <-  ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  # Same one-compartment model with a declared block between eta.cl and eta.v -- the only
  # coverage of an off-diagonal Omega element.  theo_sd replicated 4x (48 subjects) so the
  # block is estimable.
  .cov_blk_omega <- function() {
    ini({
      tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
      eta.ka ~ 0.6
      eta.cl + eta.v ~ c(0.3, 0.03, 0.1)
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot)  <- -ka * depot
      d/dt(center) <-  ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .cov_blk_data <- function(n = 4L) {
    d0 <- nlmixr2data::theo_sd
    do.call(
      rbind,
      lapply(seq_len(n), function(k) {
        .x <- d0
        .x$ID <- .x$ID + (k - 1) * 100
        .x
      })
    )
  }

  test_that("foceiCov returns the full theta+sigma+Omega analytic covariance", {
    skip_on_cran()
    fit <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "")
    ))
    r <- foceiCovAnalytic(fit)
    expect_false(is.null(r))
    expect_identical(r$method, "analytic")
    # every population parameter present: 3 theta + 1 sigma + 3 Omega variances
    expect_setequal(r$params, c("tka", "tcl", "tv", "add.sd", "om.eta.ka", "om.eta.cl", "om.eta.v"))
    expect_true(all(is.finite(r$se)) && all(r$se > 0))
    # structural-theta SEs match NONMEM $COV MATRIX=R (0.19180/0.08352/0.04661)
    expect_equal(unname(r$se[c("tka", "tcl", "tv")]), c(0.18868, 0.08351, 0.04617), tolerance = 0.03)
    # R matrix symmetric positive-definite
    expect_lt(max(abs(r$R - t(r$R))), 1e-6)
    expect_true(all(eigen(r$R, symmetric = TRUE, only.values = TRUE)$values > 0))
  })

  test_that("block Omega is handled analytically, with off-diagonal covariance SEs", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # theo_sd alone (12 subjects) does not identify the off-diagonal covariance: its full
    # observed information is genuinely indefinite (the exact analytic R and a
    # finite-difference R agree on a small negative eigenvalue), so cov(eta.cl,eta.v) has a
    # negative variance and a NaN SE under BOTH methods.  Replicate the data so the block is
    # estimable.  sigdig = 6 (not 4) is load-bearing -- see the header: below sigdig = 5 the
    # outer optimizer stops short of a local minimum on this model and the observed
    # information is legitimately indefinite there, as a brute-force FD Hessian confirms.
    fit <- suppressMessages(nlmixr(
      .cov_blk_omega,
      .cov_blk_data(),
      "focei",
      foceiControl(sigdig = 6, print = 0L, covMethod = "")
    ))
    r <- foceiCovAnalytic(fit)
    expect_false(is.null(r))
    expect_identical(r$method, "analytic") # block Omega via the E-basis derivatives
    expect_true(any(grepl("^cov\\.", r$params))) # an off-diagonal Omega covariance SE
    expect_true(all(is.finite(r$se)) && all(r$se > 0))
    expect_true(r$pd)
    expect_true(all(eigen(r$cov, symmetric = TRUE, only.values = TRUE)$values > 0))
    # installed on the fit (the PD gate passed), so getVarCov() reuses it
    expect_identical(.covBaseName(fit$covMethod), "analytic")
    expect_equal(unname(fit$cov), unname(r$cov))
  })

  test_that("an indefinite analytic covariance is reported but not installed (#1055)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # One outer iteration stops far from the minimum, so the observed information is
    # indefinite (two SEs NaN).  The analytic pieces are still returned but must not
    # overwrite the fit's usable covariance.  A converged-but-loose fit (sigdig = 3 or 4)
    # was used before; whether it lands at a minimum moves with optimizer changes and
    # platform, so it does not reliably exercise the indefinite path.
    fit <- suppressMessages(nlmixr(
      .cov_blk_omega,
      .cov_blk_data(),
      "focei",
      foceiControl(
        sigdig = 3,
        maxOuterIterations = 1L,
        print = 0L,
        covMethod = "r,s",
        covFull = TRUE
      )
    ))
    .cov0 <- fit$cov
    .m0 <- fit$covMethod
    r <- suppressWarnings(foceiCovAnalytic(fit))
    expect_false(is.null(r))
    expect_false(r$pd) # the point is not a local minimum
    expect_true(anyNA(r$se))
    expect_lt(min(eigen(r$R, symmetric = TRUE, only.values = TRUE)$values), 0)
    expect_equal(fit$cov, .cov0) # the FD covariance survives
    expect_identical(fit$covMethod, .m0)
    # setCov() is the supported way to ask for the same thing; its own PD gate must
    # refuse and leave the covariance alone rather than install the indefinite one
    expect_error(setCov(fit, "analytic"), "left unchanged")
    expect_equal(fit$cov, .cov0)
    expect_identical(fit$covMethod, .m0)
  })

  test_that("single random-effect model is handled analytically (no sapply collapse)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    one.eta <- function() {
      # exactly one eta, all thetas mu-referenced
      ini({ tcl <- log(2.7); eta.cl ~ 0.1; add.sd <- 0.7 })
      model({
        ka <- 1.5; cl <- exp(tcl + eta.cl); v <- 31.5
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fit <- suppressMessages(nlmixr(
      one.eta,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "")
    ))
    r <- foceiCovAnalytic(fit)
    expect_false(is.null(r))
    expect_setequal(r$params, c("tcl", "add.sd", "om.eta.cl"))
    expect_true(all(is.finite(r$se)) && all(r$se > 0))
  })

  test_that("covMethod='analytic' installs the full analytic covariance on the fit", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    ))
    # covFull=TRUE swaps in the full theta+sigma+Omega cov (7x7), not the theta-only FD cov
    expect_true(is.matrix(fit$cov))
    expect_setequal(rownames(fit$cov), c("tka", "tcl", "tv", "add.sd", "om.eta.ka", "om.eta.cl", "om.eta.v"))
    .se <- sqrt(diag(fit$cov))
    expect_equal(unname(.se[c("tka", "tcl", "tv")]), c(0.18868, 0.08351, 0.04617), tolerance = 0.03)
    expect_true(all(is.finite(.se)) && all(.se > 0))
  })

  test_that("setCov(fit, 'analytic') recomputes the analytic covariance post-fit", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "r,s")
    ))
    expect_false(identical(.covBaseName(fit$covMethod), "analytic"))
    fit <- suppressMessages(suppressWarnings(setCov(fit, "analytic")))
    expect_identical(.covBaseName(fit$covMethod), "analytic")
    expect_true(all(is.finite(sqrt(diag(fit$cov)))))
    # issue #816: the displayed $parFixed must track the installed covariance,
    # not just the numeric $parFixedDf
    expect_equal(unname(fit$parFixedDf["add.sd", "SE"]), unname(sqrt(diag(fit$cov))["add.sd"]))
    .seNum <- suppressWarnings(as.numeric(fit$parFixed["add.sd", "SE"]))
    expect_true(is.finite(.seNum))
    expect_equal(.seNum, signif(unname(fit$parFixedDf["add.sd", "SE"]), 3), tolerance = 1e-2)
  })

  test_that("finite-difference covMethod='r,s' covFull=TRUE installs the true full FD sandwich", {
    withr::local_options(list(nlmixr2est.covExact = FALSE)) # the stencil route is the subject
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the full theta+sigma+Omega covariance over the SAME parameter set as the analytic engine
    # (structural + residual thetas plus the Omega variance-covariance elements; Omega perturbed
    # on the variance scale, no Jacobian), assembled as a TRUE sandwich solve(Rfull) %*% Sfull
    # %*% solve(Rfull) -- not merely the Hessian inverse.  The covariance solves are tight
    # (covSolveTol): at the fit's own rtol = 1e-4 the finite differences are noise-dominated
    # and whether the full R comes out positive definite is luck.  The sandwich made from an
    # indefinite R is refused; that is tested on hand-made pieces in
    # test-cov-fdfull-install.R.
    fa <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    ))
    ff <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        sigdig = 4,
        print = 0L,
        covMethod = "r,s",
        covFull = TRUE,
        covSolveTol = 1e-9,
        covInnerTol = 1e-10
      )
    ))
    .nm <- c("tka", "tcl", "tv", "add.sd", "om.eta.ka", "om.eta.cl", "om.eta.v")
    # full theta+sigma+Omega cov, and covR/covS/covRS carry the same full shape.  On a
    # fallback to "s (full)" the message carries R's eigenvalues and the FD steps, so a
    # failure says whether R is indefinite or the steps are noisy.  The full R is only
    # stashed when it inverted, so guard it: eigen() errors on NULL or non-finite input
    expect_equal(ff$control$covInnerTol, 1e-10)
    .fullR <- get0(".fdFullR", ff$env, inherits = FALSE)
    .why <- paste(
      "covMethod:",
      ff$covMethod,
      "; full R eigenvalues:",
      if (is.matrix(.fullR) && all(is.finite(.fullR))) {
        paste(format(eigen(.fullR, symmetric = TRUE, only.values = TRUE)$values, digits = 4), collapse = " ")
      } else {
        "<no full R>"
      },
      "; R repair:",
      format(get0(".fdFullRepair", ff$env, inherits = FALSE)$type),
      "; FD steps:",
      paste(format(get0(".fdFullH", ff$env, inherits = FALSE), digits = 3), collapse = " "),
      "; runInfo:",
      paste(ff$runInfo, collapse = "; ")
    )
    expect_identical(ff$covMethod, "r,s (full)", info = .why)
    expect_setequal(rownames(ff$cov), .nm)
    expect_setequal(rownames(ff$covRS), .nm)
    expect_setequal(rownames(ff$covR), .nm)
    expect_setequal(rownames(ff$covS), .nm)
    .seF <- sqrt(diag(ff$cov))
    expect_true(all(is.finite(.seF)) && all(.seF > 0))
    # it is the sandwich Rinv %*% S %*% Rinv, not the Hessian inverse .fdFullCov
    .Rinv <- get(".fdFullCov", ff$env)
    .S <- get(".fdFullS", ff$env)
    expect_gt(min(eigen(.Rinv, symmetric = TRUE, only.values = TRUE)$values), 0)
    expect_equal(unname(unclass(ff$cov)), unname(.Rinv %*% .S %*% .Rinv), tolerance = 1e-6)
    expect_false(isTRUE(all.equal(unclass(ff$cov), unclass(.Rinv), check.attributes = FALSE)))
    # the structural theta SEs stay in the analytic ballpark (sandwich != observed information,
    # so not identical, but the same order of magnitude on this model)
    .thF <- sqrt(diag(ff$cov))[c("tka", "tcl", "tv")]
    .thA <- sqrt(diag(fa$cov))[c("tka", "tcl", "tv")]
    expect_equal(unname(.thF), unname(.thA), tolerance = 0.25)
  })

  test_that("finite-difference covMethod='s' covFull=TRUE installs solve(Sfull)", {
    withr::local_options(list(nlmixr2est.covExact = FALSE)) # the stencil route is the subject
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "s", covFull = TRUE)
    ))
    expect_setequal(rownames(fit$cov), c("tka", "tcl", "tv", "add.sd", "om.eta.ka", "om.eta.cl", "om.eta.v"))
    .S <- get(".fdFullS", fit$env)
    expect_equal(unname(unclass(fit$cov)), unname(solve(.S)), tolerance = 1e-6)
    expect_true(all(is.finite(sqrt(diag(fit$cov)))) && all(diag(fit$cov) > 0))
  })

  test_that("finite-difference covMethod='r,s' covFull=FALSE keeps the finite-difference theta covariance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "r,s", covFull = FALSE)
    ))
    # FD covFull=FALSE cov is theta-only (residual/Omega are skipCov'd): no Omega/residual
    # rows, and it is a valid, finite, positive covariance -- not the full analytic matrix
    expect_true(is.matrix(fit$cov))
    expect_false(any(grepl("^om\\.", rownames(fit$cov))))
    expect_true(all(is.finite(diag(fit$cov))) && all(diag(fit$cov) > 0))
  })

  test_that("covMethod='analytic' falls back to the finite-difference cov out of scope", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the laplace censored determinant is out of analytic-covariance scope -> analytic bails and
    # the live finite-difference Hessian is used (a valid theta cov).  (censOption="gauss"
    # censored IS in scope now -- see the "covers censored M2/M3/M4" test below.)
    cm <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    d <- nlmixr2data::theo_sd
    d$CENS <- ifelse(d$DV < 2 & d$EVID == 0, 1L, 0L)
    d$DV[d$CENS == 1] <- 2
    # out of scope -> foceiCalcR warns (visibly) and uses the finite-difference cov, with
    # its solves tight (covSolveTol) so that the full R is a reliable positive definite
    fit <- suppressWarnings(suppressMessages(nlmixr(
      cm,
      d,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", censOption = "laplace", covSolveTol = 1e-9)
    )))
    expect_true(is.matrix(fit$cov))
    # analytic bowed out (laplace determinant is out of scope) -> the finite-difference
    # sandwich; with covFull=TRUE (default) that fallback now carries the full cov (om. rows)
    expect_false(identical(.covBaseName(fit$covMethod), "analytic"))
    expect_true(any(grepl("^om\\.", rownames(fit$cov))))
  })

  test_that("covMethod='analytic' covers censored M2/M3/M4 for FOCEI and FOCE (gauss); laplace uses FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    cm <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    base <- nlmixr2data::theo_sd
    dM3 <- base
    dM3$CENS <- ifelse(dM3$DV < 2 & dM3$EVID == 0, 1L, 0L)
    dM3$DV[dM3$CENS == 1] <- 2
    dM2 <- base
    dM2$CENS <- 0L
    dM2$LIMIT <- 0
    dM4 <- dM3
    dM4$LIMIT <- 0
    # FOCEI + gauss: full analytic cov (theta+sigma+Omega), close to the FD Hessian cov
    fitA <- suppressWarnings(suppressMessages(nlmixr(
      cm,
      dM3,
      "focei",
      foceiControl(print = 0L, covMethod = "analytic", sigdig = 6)
    )))
    expect_identical(.covBaseName(fitA$covMethod), "analytic")
    expect_true(any(grepl("^om\\.", rownames(fitA$cov))))
    expect_true(all(is.finite(sqrt(diag(fitA$cov)))))
    ## cached FD reference -- see helper-gradref.R
    seR <- .numRef("cov-cens-m3-focei", function() {
      sqrt(diag(
        suppressWarnings(suppressMessages(nlmixr(
          cm,
          dM3,
          "focei",
          foceiControl(print = 0L, covMethod = "r", sigdig = 6)
        )))$cov
      ))
    })
    # Strict per-element check on the theta/sigma block only -- the same restriction the
    # FOCE arm below already applies.  The finite-difference "r" Omega SEs are not stable
    # enough to support a 5% per-element bound: swept over sigdig 5/6/7 they move by
    # 10-14% (om.eta.ka 0.18209 / 0.16531 / 0.18150) while the analytic moves 2.7-6%
    # (0.17918 / 0.18414 / 0.18139).  The sigdig=6 r value is the outlier, not the
    # analytic one, so asserting 5% agreement here tests FD noise, not the engine.
    cp <- intersect(c("tka", "tcl", "tv", "add.sd"), intersect(rownames(fitA$cov), names(seR)))
    expect_lt(max(abs(sqrt(diag(fitA$cov))[cp] - seR[cp]) / (seR[cp] + 1e-8)), 0.05)
    # Omega SEs: assert they are real and in the right ballpark, at a tolerance the FD
    # reference can actually support.
    om <- grep("^om\\.", intersect(rownames(fitA$cov), names(seR)), value = TRUE)
    expect_true(length(om) > 0L)
    expect_true(all(is.finite(sqrt(diag(fitA$cov))[om])) && all(sqrt(diag(fitA$cov))[om] > 0))
    expect_lt(max(abs(sqrt(diag(fitA$cov))[om] - seR[om]) / (seR[om] + 1e-8)), 0.20)
    for (dd in list(dM2, dM4)) {
      f <- suppressWarnings(suppressMessages(nlmixr(
        cm,
        dd,
        "focei",
        foceiControl(sigdig = 4, print = 0L, covMethod = "analytic")
      )))
      expect_identical(.covBaseName(f$covMethod), "analytic")
      expect_true(any(grepl("^om\\.", rownames(f$cov))))
    }
    # FOCE (gauss) censored is in scope too: full analytic cov, theta/sigma SEs close to FD
    fF <- suppressWarnings(suppressMessages(nlmixr(
      cm,
      dM3,
      "focei",
      foceiControl(print = 0L, covMethod = "analytic", interaction = FALSE, sigdig = 6)
    )))
    expect_identical(.covBaseName(fF$covMethod), "analytic")
    expect_true(any(grepl("^om\\.", rownames(fF$cov))))
    ## cached FD reference -- see helper-gradref.R
    seFr <- .numRef("cov-cens-m3-foce", function() {
      sqrt(diag(
        suppressWarnings(suppressMessages(nlmixr(
          cm,
          dM3,
          "focei",
          foceiControl(print = 0L, covMethod = "r", interaction = FALSE, sigdig = 6)
        )))$cov
      ))
    })
    cpf <- intersect(c("tka", "tcl", "tv", "add.sd"), intersect(rownames(fF$cov), names(seFr)))
    expect_lt(max(abs(sqrt(diag(fF$cov))[cpf] - seFr[cpf]) / (seFr[cpf] + 1e-8)), 0.03)
    # foce+ (live conditional R) censored is in scope too
    fFp <- suppressWarnings(suppressMessages(nlmixr(
      cm,
      dM3,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", interaction = FALSE, foceType = "foce+")
    )))
    expect_identical(.covBaseName(fFp$covMethod), "analytic")
    expect_true(any(grepl("^om\\.", rownames(fFp$cov))))
    # the laplace censored determinant is out of analytic scope -> the finite-difference
    # sandwich; with covFull=TRUE (default) that fallback carries the full cov (om. rows).
    # Its solves are tight (covSolveTol), as in the fallback test above.
    fL <- suppressWarnings(suppressMessages(nlmixr(
      cm,
      dM3,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", censOption = "laplace", covSolveTol = 1e-9)
    )))
    expect_false(identical(.covBaseName(fL$covMethod), "analytic"))
    expect_true(any(grepl("^om\\.", rownames(fL$cov))))
  })

  test_that("covMethod='analytic' with pure proportional error near a zero prediction falls back to FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # pure proportional error IS in analytic scope, but its variance sp^2 f^2 vanishes as
    # f -> 0.  theo_sd is oral, so the predicted concentration is ~0 at the pre-dose time:
    # the near-zero-prediction guard must catch it and give a valid FD cov, never crash.
    pm <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; prop.sd <- 0.2 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd) })
    }
    fit <- suppressWarnings(suppressMessages(nlmixr(
      pm,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic")
    )))
    expect_true(is.matrix(fit$cov))
    # the near-zero-prediction guard drops to the finite-difference fallback
    expect_false(identical(.covBaseName(fit$covMethod), "analytic"))
    # covFull=TRUE (default) installs the full theta+sigma+Omega sandwich when its R is
    # positive definite, else the full S (#1152), else keeps the theta-only sandwich and
    # records why.  Which applies depends on where the FD stages are centred, so every
    # outcome is pinned here.
    .sh <- .foceiFdFullShapes(get(".fdFullCov", fit$env), get0(".fdFullS", fit$env))
    if (.sh$r$ok) {
      expect_true(any(grepl("^om\\.", rownames(fit$cov))))
    } else if (.sh$s$ok) {
      expect_identical(fit$covMethod, "s (full)")
      expect_true("\"r,s (full)\" needs a positive-definite R; using \"s (full)\"" %in% fit$runInfo)
    } else {
      expect_false(any(grepl("^om\\.", rownames(fit$cov))))
      expect_true("\"r,s (full)\" needs a positive-definite R; kept \"r,s\"" %in% fit$runInfo)
    }
  })

  test_that("FOCE and foce+ additive analytic R equal the FOCEI analytic R at the same EBEs", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # Additive error: R = sa^2 is constant, so live vs frozen R and the FOCEI interaction
    # term all coincide, and the FOCE inner problem IS the FOCEI one.  At the same EBEs all
    # three kernels must therefore agree to machine precision -- see #1056, where the live-R
    # (foce+) one did not.
    #
    # Two things separated them, both now fixed.  The FOCE kernel's general total-derivative
    # form ends in Phi_eta . eta_ab; Phi_eta was evaluated in full, but the inner problem
    # zeroes S_FOCE by construction, so only the interaction remainder Phi_f - q0 belongs
    # there (identically zero here) and the S part was the inner solver's own residual times
    # a not-small eta_ab.  And the FOCE assembler re-solved the EBEs while the FOCEI one used
    # the fit's; the covariance now uses the fit's on both routes.
    #
    # etaMat + maxInnerIterations=0 pins the foce+ fit to the FOCEI fit's EBEs, which is what
    # isolates the KERNELS.  Two independent fits would not do it: foce+ refines its EBEs to
    # the truncated-score root during estimation (focePlusRefinementRequired, src/inner.cpp)
    # and FOCEI does not, so at sigdig=4 the two fits sit 1.2e-3 apart in eta (plain FOCE,
    # which does not refine, sits 6.9e-09 away) -- estimation side, not the kernels.
    fitI <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "", maxOuterIterations = 0L)
    )))
    .em <- as.matrix(fitI$eta[, -1, drop = FALSE])
    dimnames(.em) <- NULL
    fitP <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        sigdig = 4,
        print = 0L,
        covMethod = "",
        maxOuterIterations = 0L,
        interaction = FALSE,
        foce = "foce+",
        etaMat = .em,
        maxInnerIterations = 0L
      )
    )))
    # the pinning has to have worked, or the comparison below is not about the kernels
    expect_equal(as.matrix(fitP$eta[, -1, drop = FALSE]), as.matrix(fitI$eta[, -1, drop = FALSE]))
    # the frozen-R ("nonmem") FOCE variant takes the same kernel with aRe = 0, so pin it too
    fitF <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        sigdig = 4,
        print = 0L,
        covMethod = "",
        maxOuterIterations = 0L,
        interaction = FALSE,
        etaMat = .em,
        maxInnerIterations = 0L
      )
    )))
    expect_equal(as.matrix(fitF$eta[, -1, drop = FALSE]), as.matrix(fitI$eta[, -1, drop = FALSE]))
    # not positive definite on this model+point, so the PD gate warns and leaves fit$cov
    # alone; the R matrix (what this compares) is returned either way
    rP <- suppressWarnings(foceiCovAnalytic(fitP))
    rI <- suppressWarnings(foceiCovAnalytic(fitI))
    rF <- suppressWarnings(foceiCovAnalytic(fitF))
    expect_false(is.null(rP))
    expect_identical(rP$method, "analytic")
    expect_false(is.null(rI))
    expect_identical(rF$method, "analytic")
    .fin <- is.finite(rP$se) & is.finite(rI$se)
    expect_gt(sum(.fin), 3L)
    expect_equal(unname(rP$se[.fin]), unname(rI$se[.fin]), tolerance = 1e-10)
    expect_lt(max(abs(rP$R - rI$R) / (abs(rI$R) + 1e-8)), 1e-10)
    expect_lt(max(abs(rF$R - rI$R) / (abs(rI$R) + 1e-8)), 1e-10)
  })

  test_that("foce+ and FOCEI additive analytic R converge as the inner solve tightens", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # The companion to the test above: two INDEPENDENT fits do not land on the same EBEs, so
    # their observed informations differ by whatever that eta gap buys.  It is foce+ that
    # moves -- at the same theta, plain FOCE's EBEs match FOCEI's to 6.9e-09 while foce+'s
    # differ by 1.2e-03, because foce+ alone refines its EBEs to the truncated-score root
    # during estimation (focePlusRefinementRequired, src/inner.cpp).  What must hold is that
    # the gap is the inner tolerance and nothing structural -- i.e. it shrinks with sigdig.
    # Measured 1.1e-2 (sigdig 4) -> 7.5e-5 (sigdig 7) on the raw R, 1.1e-3 -> 4.7e-6 on SEs.
    .fitBoth <- function(sd) {
      .p <- suppressWarnings(suppressMessages(nlmixr(
        .cov_one_cmt,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          sigdig = sd,
          print = 0L,
          covMethod = "",
          maxOuterIterations = 0L,
          interaction = FALSE,
          foce = "foce+"
        )
      )))
      .i <- suppressWarnings(suppressMessages(nlmixr(
        .cov_one_cmt,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(sigdig = sd, print = 0L, covMethod = "", maxOuterIterations = 0L)
      )))
      .rp <- suppressWarnings(foceiCovAnalytic(.p))
      .ri <- suppressWarnings(foceiCovAnalytic(.i))
      .f <- is.finite(.rp$se) & is.finite(.ri$se)
      c(
        R = max(abs(.rp$R - .ri$R) / (abs(.ri$R) + 1e-8)),
        se = max(abs(.rp$se[.f] - .ri$se[.f]) / (abs(.ri$se[.f]) + 1e-8))
      )
    }
    .g4 <- .fitBoth(4)
    .g7 <- .fitBoth(7)
    expect_lt(.g4[["R"]], 2e-2)
    expect_lt(.g7[["R"]], 5e-4) # measured 7.5e-5
    expect_lt(.g7[["se"]], 5e-5) # measured 4.7e-6
    expect_lt(.g7[["R"]], .g4[["R"]])
  })

  test_that("foce+ and FOCEI agree on the censored additive (f,R) cov at the same EBEs", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # The companion to the test above for the OTHER assembler: censoring routes both FOCEI
    # and foce+ to the general (f,R) path and its C++ kernel (foceiRSubjectFoceFR_), which
    # carried the same Phi_eta term.  The error is still additive, so R does not depend on
    # eta (aRe = 0) and the two observed informations must coincide at the same EBEs.
    .d <- nlmixr2data::theo_sd
    .d$CENS <- ifelse(.d$DV < 2 & .d$EVID == 0, 1L, 0L)
    .d$DV[.d$CENS == 1] <- 2
    fitI <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      .d,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "", maxOuterIterations = 0L)
    )))
    .em <- as.matrix(fitI$eta[, -1, drop = FALSE])
    dimnames(.em) <- NULL
    fitP <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      .d,
      "focei",
      foceiControl(
        sigdig = 4,
        print = 0L,
        covMethod = "",
        maxOuterIterations = 0L,
        interaction = FALSE,
        foce = "foce+",
        etaMat = .em,
        maxInnerIterations = 0L
      )
    )))
    expect_equal(as.matrix(fitP$eta[, -1, drop = FALSE]), as.matrix(fitI$eta[, -1, drop = FALSE]))
    rP <- suppressWarnings(foceiCovAnalytic(fitP))
    rI <- suppressWarnings(foceiCovAnalytic(fitI))
    expect_identical(rP$method, "analytic")
    expect_identical(rI$method, "analytic")
    expect_lt(max(abs(rP$R - rI$R) / (abs(rI$R) + 1e-8)), 1e-8)
  })

  # Wang 2007 monoexponential IV bolus: predictions 10*exp(-ke*t) are bounded away from
  # zero at every observation, so pure proportional error is genuinely in analytic scope.
  .cov_wang_prop <- function() {
    ini({ tke <- log(0.5); eta.ke ~ 0.04; prop.sd <- sqrt(0.1) })
    model({ ke <- exp(tke + eta.ke); d/dt(ipre) <- -ke * ipre; ipre ~ prop(prop.sd) })
  }
  .cov_wang_data <- function() {
    d <- nlmixr2data::Wang2007
    d$DV <- d$Y
    dose <- d[d$Time == 0, ]
    dose$EVID <- 101
    dose$AMT <- 10
    dat <- rbind(dose, data.frame(d, EVID = 0, AMT = 0))
    dat[order(dat$ID, -dat$EVID, dat$Time), ]
  }

  test_that("covMethod='analytic' handles pure proportional error away from zero (FOCEI and FOCE)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    dat <- .cov_wang_data()
    for (est in c("focei", "foce")) {
      fit <- suppressMessages(nlmixr(
        .cov_wang_prop,
        dat,
        est,
        foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
      ))
      r <- foceiCovAnalytic(fit)
      expect_false(is.null(r)) # in scope, not an FD fallback
      expect_identical(r$method, "analytic")
      expect_setequal(r$params, c("tke", "prop.sd", "om.eta.ke"))
      expect_true(all(is.finite(r$se)) && all(r$se > 0))
      # the full analytic cov is installed on the fit (om. row present)
      expect_true(any(grepl("^om\\.", rownames(fit$cov))))
      # analytic SEs match a Richardson finite-difference of the objective (validated to
      # ~1e-4 vs numDeriv); the reference values are the converged plateau / NONMEM MATRIX=R
      .ref <- if (est == "focei") {
        c(tke = 0.09234, prop.sd = 0.007446, om.eta.ke = 0.03684)
      } else {
        c(tke = 0.09065, prop.sd = 0.007624, om.eta.ke = 0.03624)
      }
      expect_equal(unname(r$se[names(.ref)]), unname(.ref), tolerance = 0.01)
    }
  })

  test_that("estimated boxCox lambda: analytic cov (FOCEI/FOCE/foce+) matches the r estimator", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # compare against covMethod="r" (the FD observed information, the same estimand as the
    # analytic R).  covMethod="s" was used historically only because the full-cov install
    # mislabeled it: it always installed the Hessian inverse.  Now that "s" is the true full
    # OPG solve(Sfull), it legitimately disagrees with observed information on 12 subjects
    # (see test-cov-focei.R), so it is not a validation target here.  sigdig=6 keeps the FD
    # R positive-definite enough to match within FD tolerance.
    mBox <- function() {
      ini({ tka <- 0.45; tcl <- 1.0; tv <- 3.45; eta.ka ~ 0.5; eta.cl ~ 0.08; eta.v ~ 0.05
            add.sd <- 0.7; lambda <- c(-2, 0.9, 3) })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) + boxCox(lambda) })
    }
    d <- nlmixr2data::theo_sd
    chk <- function(est, ctlExtra = list()) {
      ctlA <- do.call(
        foceiControl,
        c(list(print = 0L, covMethod = "analytic", covFull = TRUE, fast = TRUE, sigdig = 6), ctlExtra)
      )
      ctlR <- do.call(
        foceiControl,
        c(list(print = 0L, covMethod = "r", covFull = TRUE, fast = TRUE, sigdig = 6), ctlExtra)
      )
      fitA <- suppressMessages(nlmixr2(mBox, d, est, ctlA))
      expect_identical(.covBaseName(fitA$covMethod), "analytic") # analytic ran (not an FD fallback)
      seA <- sqrt(diag(fitA$cov))
      ## The covMethod="r" reference is a property of the model/data/theta, not of the
      ## analytic implementation under test -- cache it (see helper-gradref.R).  Only its
      ## standard errors are consumed, so only those are stored.
      .key <- paste0("cov-boxcox-", est, if (length(ctlExtra)) "-focep" else "")
      seS <- .numRef(.key, function() {
        sqrt(diag(suppressWarnings(suppressMessages(nlmixr2(mBox, d, est, ctlR)))$cov))
      })
      nm <- c("tka", "tcl", "tv", "add.sd", "lambda") # theta/sigma/lambda block (DV-affected)
      expect_true(all(is.finite(seA[nm])) && all(seA[nm] > 0))
      expect_equal(unname(seA[nm]), unname(seS[nm]), tolerance = 0.05)
    }
    chk("focei")
    chk("foce")
    chk("foce", list(foce = "foce+")) # focep: residual at the posthoc eta
  })

  test_that("two lambda-transformed endpoints: each lambda's chain stays on its own rows (#2054)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    d <- d[d$EVID != 0 | d$TIME > 0, ]
    .o <- d[d$EVID == 0, ]
    .o$CMT <- "ef"
    .o$DV <- 2 * .o$DV * exp(0.05 * sin(seq_len(nrow(.o))))
    d <- rbind(transform(d, CMT = ifelse(d$EVID == 0, "cp", "depot")), .o)
    d <- d[order(d$ID, d$TIME, -d$EVID), ]
    mTwo <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1
            add.sd <- 0.7; add.sd2 <- 0.5; lam <- 0.5; lam2 <- 0.3 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; ef <- 2 * cp
              cp ~ add(add.sd) + boxCox(lam); ef ~ add(add.sd2) + boxCox(lam2) })
    }
    chk <- function(m, nm) {
      .fit <- function(cm) {
        suppressWarnings(suppressMessages(nlmixr2(
          m,
          d,
          "focei",
          foceiControl(print = 0L, covMethod = cm, covFull = TRUE, fast = TRUE, sigdig = 6)
        )))
      }
      fitA <- .fit("analytic")
      expect_identical(.covBaseName(fitA$covMethod), "analytic")
      seA <- sqrt(diag(fitA$cov))[nm]
      seR <- sqrt(diag(.fit("r")$cov))[nm]
      expect_true(all(is.finite(seA)) && all(seA > 0))
      expect_equal(unname(seA), unname(seR), tolerance = 0.05)
    }
    # a fixed second lambda: its rows used to be charged to the estimated one
    chk(suppressMessages(rxode2::assertRxUi(mTwo) |> ini(lam2 <- fix(0.3))), c("tcl", "tv", "add.sd", "add.sd2", "lam"))
    chk(mTwo, c("tcl", "tv", "add.sd", "add.sd2", "lam", "lam2"))
  })

  test_that("lnorm and logitNorm transforms run the analytic cov (FOCEI and FOCE)", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # needs the rxode2 .rxFromSEnum empty-operand fix (nlmixr2/rxode2#1109) for the 2nd-order
    # sensitivities of a log/logit-transformed prediction; older rxode2 falls back to FD
    # eta.v ~ 0.1 (not 0.05): at 0.05 the om.eta.v direction of the FOCE observed
    # information is not identified -- its eigenvalue is resolved only to ~6e-3 while
    # its own magnitude is ~1e-4, so it flips sign with the solve tolerance (sigdig
    # 4 and 7 positive-definite, 5 and 6 not) and the PD guard bows out to the FD
    # covariance.  The finite-difference "r" reference agrees it is unidentified: it
    # returns no Omega SEs at all for that arm.  This test is about the lnorm/logitNorm
    # transform machinery, so identify the variance rather than assert PD-ness of a
    # singular direction.
    mLnorm <- function() {
      ini({ tka <- 0.45; tcl <- 1.0; tv <- 3.45; eta.ka ~ 0.5; eta.cl ~ 0.08; eta.v ~ 0.1
            lnorm.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ lnorm(lnorm.sd) })
    }
    mLogit <- function() {
      ini({ tka <- 0.45; tcl <- 1.0; tv <- 3.45; eta.ka ~ 0.5; eta.cl ~ 0.08; eta.v ~ 0.05
            logit.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ logitNorm(logit.sd, -0.1, 15) })
    }
    d <- nlmixr2data::theo_sd
    # lnorm: drop the predose observations (a zero prediction makes log(f) = -Inf)
    dPos <- d[!(d$EVID == 0 & d$TIME == 0), ]
    chk <- function(m, dat, est, key) {
      ctlA <- foceiControl(print = 0L, covMethod = "analytic", covFull = TRUE, fast = TRUE, sigdig = 6)
      ctlR <- foceiControl(print = 0L, covMethod = "r", covFull = TRUE, fast = TRUE, sigdig = 6)
      fitA <- suppressMessages(nlmixr2(m, dat, est, ctlA))
      expect_identical(.covBaseName(fitA$covMethod), "analytic") # analytic ran (not an FD fallback)
      seA <- sqrt(diag(fitA$cov))
      ## cached FD reference -- see helper-gradref.R
      seR <- .numRef(paste0("cov-", key, "-", est), function() {
        sqrt(diag(suppressMessages(nlmixr2(m, dat, est, ctlR))$cov))
      })
      nm <- intersect(names(seA), names(seR))
      expect_true(all(is.finite(seA[nm])) && all(seA[nm] > 0))
      expect_equal(unname(seA[nm]), unname(seR[nm]), tolerance = 0.1)
    }
    chk(mLnorm, dPos, "focei", "lnorm")
    chk(mLnorm, dPos, "foce", "lnorm")
    chk(mLogit, d, "focei", "logitnorm")
    chk(mLogit, d, "foce", "logitnorm")
  })

  test_that("mu-referenced covariate coefficients reuse eta sensitivities (bare + algebraic)", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # A subject-constant mu-ref covariate coefficient's sensitivities are the linked eta's scaled
    # by the covariate, so its state-sensitivity ODEs are skipped and its columns emitted as scaled
    # copies (always on).  The analytic path must run (not fall back) and give a finite, positive,
    # symmetric covariance for BOTH a BARE data-column covariate (muRefCovariateDataFrame) and an
    # ALGEBRAIC covariate expression (mu2RefCovariateReplaceDataFrame), with the covariate
    # coefficient's SE finite.  (Exactness vs the full non-reused build is a bit-identical property
    # of the eta-scaling identity, exercised by the other analytic-cov tests here now that reuse is
    # always on; a finite-difference cross-check is too ill-conditioned on theo_sd's ka to assert.)
    d <- nlmixr2data::theo_sd
    d$WTN <- d$WT / 70
    mBare <- function() {
      ini({ tka <- log(1.5); tcl <- log(0.1); tv <- log(8); cl.wt <- 0.1
            eta.ka ~ 0.5; eta.cl ~ 0.08; eta.v ~ 0.05; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl + cl.wt * WTN); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    mAlg <- function() {
      ini({ tka <- log(1.5); tcl <- log(0.1); tv <- log(8); cl.wt <- 0.75
            eta.ka ~ 0.5; eta.cl ~ 0.08; eta.v ~ 0.05; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl + cl.wt * log(WT / 70)); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    chk <- function(m, coefName) {
      fit <- suppressMessages(nlmixr2(
        m,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "analytic", covFull = TRUE, fast = TRUE, sigdig = 5)
      ))
      expect_identical(.covBaseName(fit$covMethod), "analytic") # analytic ran (covariate reuse in the aug model)
      se <- sqrt(diag(fit$cov))
      expect_true(all(is.finite(se)) && all(se > 0)) # finite, positive SEs
      expect_true(isSymmetric(unclass(fit$cov), tol = 1e-6))
      expect_true(coefName %in% names(se) && is.finite(se[[coefName]])) # covariate coeff SE present
    }
    chk(mBare, "cl.wt")
    chk(mAlg, "cl.wt")
  })

  test_that("a mu-referenced parameter with a shared eta stays analytic (own direction)", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # eta.cl is shared across cl and v, so df/dtcl (cl only) != df/deta.cl (cl and v).  The mu-ref
    # theta must NOT reuse eta.cl's sensitivity (that gave a wrong gradient/covariance for tcl);
    # it gets its own direction instead, so the analytic gradient and covariance stay analytic and
    # correct -- matching the finite-difference covariance.
    mShared <- function() {
      ini({ tka <- log(1.5); tcl <- log(0.1); tv <- log(8); eta.cl ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + 0.7 * eta.cl)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    ctlA <- foceiControl(print = 0L, covMethod = "analytic", covFull = TRUE, fast = TRUE, sigdig = 4)
    ctlFd <- foceiControl(print = 0L, covMethod = "r", covType = "fd", covFull = TRUE, fast = TRUE, sigdig = 4)
    fitA <- suppressMessages(nlmixr2(mShared, nlmixr2data::theo_sd, "focei", ctlA))
    expect_identical(.covBaseName(fitA$covMethod), "analytic") # stayed analytic (theta got its own direction)
    seA <- sqrt(diag(fitA$cov))
    ## cached FD reference -- see helper-gradref.R
    seFd <- .numRef("cov-shared-eta", function() {
      sqrt(diag(suppressMessages(nlmixr2(mShared, nlmixr2data::theo_sd, "focei", ctlFd))$cov))
    })
    nm <- intersect(names(seA), names(seFd))
    expect_true(all(is.finite(seA[nm])) && all(seA[nm] > 0))
    expect_equal(unname(seA[nm]), unname(seFd[nm]), tolerance = 0.05) # matches the finite-difference cov
  })

  test_that("a theta shared by two random effects stays analytic (own direction)", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    # tx is the mu-reference of BOTH eta.cl (in cl) and eta.v (in v), so df/dtx is the SUM
    # df/d(eta.cl) + df/d(eta.v).  The direction map cannot reuse a single eta column for that
    # (which used to decline to FD as "a theta shared by two random effects"); tx takes its own
    # true-sensitivity direction, where the augmented model differentiates df/dtx symbolically --
    # the correct sum.  Gradient and covariance stay analytic and match the finite-difference cov.
    mSharedTh <- function() {
      ini({ tka <- log(1.5); tx <- 1.0; eta.cl ~ 0.1; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka); cl <- exp(tx + eta.cl); v <- exp(tx + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    # Data GENERATED from the shared-theta structure: theo_sd would force cl = v = exp(tx) and
    # converge to a near-singular point where the cov itself declines, which is not what this
    # tests.  Seeded so the reference is stable.
    rxode2::rxSetSeed(1L)
    set.seed(1L)
    sim <- rxode2::rxode2({ka <- exp(log(1.5)); cl <- exp(1 + eta.cl); v <- exp(1 + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center; cp <- center / v})
    ev <- rxode2::et(amt = 100) |> rxode2::et(c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 16, 24)) |> rxode2::et(id = 1:24)
    s <- rxode2::rxSolve(
      sim,
      ev,
      omega = lotri::lotri(eta.cl ~ 0.1, eta.v ~ 0.1),
      returnType = "data.frame",
      atol = 1e-8,
      rtol = 1e-8
    )
    s <- s[s$time > 0, ]
    dat <- rbind(
      data.frame(ID = 1:24, TIME = 0, DV = NA_real_, AMT = 100, EVID = 1),
      data.frame(ID = s$id, TIME = s$time, DV = s$cp + stats::rnorm(nrow(s), 0, 0.7), AMT = 0, EVID = 0)
    )
    dat <- dat[order(dat$ID, dat$TIME, -dat$EVID), ]
    ctlA <- foceiControl(print = 0L, covMethod = "analytic", covFull = TRUE, fast = TRUE, sigdig = 4)
    ctlFd <- foceiControl(print = 0L, covMethod = "r", covType = "fd", covFull = TRUE, fast = TRUE, sigdig = 4)
    fitA <- suppressMessages(nlmixr2(mSharedTh, dat, "focei", ctlA))
    expect_identical(.covBaseName(fitA$covMethod), "analytic") # engaged analytic (not the FD fallback)
    seA <- sqrt(diag(fitA$cov))
    seFd <- sqrt(diag(suppressMessages(nlmixr2(mSharedTh, dat, "focei", ctlFd))$cov))
    nm <- intersect(names(seA), names(seFd))
    expect_true(all(is.finite(seA[nm])) && all(seA[nm] > 0))
    expect_equal(unname(seA[nm]), unname(seFd[nm]), tolerance = 0.05) # matches the finite-difference cov
  })

  test_that("the standalone analytic covariance declines gracefully out of scope (FO fit)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # FO/FOI is out of the analytic (FOCEI/FOCE) scope.  The runtime `fo` flag is not persisted to
    # fit$finalUi, so the standalone entry keys on the persisted estimation method -- otherwise an FO
    # fit would be silently assembled as FOCE and mislabelled "analytic".  It must return NULL (FD).
    m <- function() {
      ini({ tka <- log(1.5); tcl <- log(0.1); tv <- log(8); eta.ka ~ 0.3; eta.cl ~ 0.2; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    fitFo <- suppressMessages(nlmixr2(
      m,
      nlmixr2data::theo_sd,
      "fo",
      foceiControl(sigdig = 4, print = 0L, covMethod = "")
    ))
    expect_null(foceiCovAnalytic(fitFo)) # not a FOCE cov mislabelled "analytic"
  })

  test_that("covMethod='analytic' emits an informative message when it falls back to FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the laplace censored determinant is out of scope (only the gauss censored cov is ported);
    # with covMethod="analytic" the fallback to the FD cov is announced (message, not warning)
    # so the user knows why they did not get analytic.  (lnorm, fixed/estimated-lambda transforms
    # and the default gauss censored cov ARE in scope.)
    cm <- function() {
      ini({ tcl <- log(2.7); eta.cl ~ 0.1; add.sd <- 0.7 })
      model({ ka <- 1.5; cl <- exp(tcl + eta.cl); v <- 31.5
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    d <- nlmixr2data::theo_sd
    d$CENS <- ifelse(d$DV < 2 & d$EVID == 0, 1L, 0L)
    d$DV[d$CENS == 1] <- 2
    expect_message(
      suppressWarnings(nlmixr(
        cm,
        d,
        "focei",
        foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", censOption = "laplace")
      )),
      "covType=\"analytic\".*finite-difference"
    )
  })

  test_that("covMethod='analytic' fallback keeps the full theta+Omega covariance (covFull)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # linCmt() is out of analytic-covariance scope, so covType="analytic" (the
    # default) falls back to the finite-difference covariance.  With covFull=TRUE
    # (the default) that fallback must still install the full theta+sigma+Omega
    # covariance rather than silently dropping the Omega block to a theta-only
    # matrix (the reduced covariance the fallback produced before this fix).
    m <- function() {
      ini({ tka <- 0.45; tcl <- log(c(0, 2.7, 100)); tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v); linCmt() ~ add(add.sd) })
    }
    fit <- suppressWarnings(suppressMessages(
      nlmixr(m, nlmixr2data::theo_sd, "focei", foceiControl(sigdig = 4, print = 0L))
    ))
    expect_true(is.matrix(fit$cov))
    # the Omega variance rows are present (dropped before the FD-full fallback fix)
    expect_true(all(c("om.eta.ka", "om.eta.cl", "om.eta.v") %in% rownames(fit$cov)))
    # the structural + residual theta block is still there
    expect_true(all(c("tka", "tcl", "tv", "add.sd") %in% rownames(fit$cov)))
  })

  test_that("covMethod='analytic' handles a non-mu-referenced covariate coefficient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # a non-mu-referenced covariate coefficient (wt_cl) gets its own THETA-direction
    # sensitivity: the analytic full theta+sigma+Omega cov is installed, and the
    # covariate SE is finite/positive and matches a tight-tolerance finite-difference.
    cvm <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); wt_cl <- 0.75
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + wt_cl * log(WT / 70) + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    dat <- nlmixr2data::theo_sd
    fit <- suppressWarnings(suppressMessages(nlmixr(
      cvm,
      dat,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    )))
    expect_true(is.matrix(fit$cov))
    # covFull=TRUE installs the full analytic cov: covariate theta + Omega rows are present
    expect_true("wt_cl" %in% rownames(fit$cov))
    expect_true(any(grepl("^om\\.", rownames(fit$cov))))
    .se <- sqrt(diag(fit$cov))
    # covariate SE is finite and positive (not the mu-ref bail)
    expect_true(is.finite(.se[["wt_cl"]]) && .se[["wt_cl"]] > 0)
    # mu-ref thetas still match NONMEM $COV MATRIX=R (0.18868/0.08351/0.04617)
    expect_equal(unname(.se[c("tka", "tcl", "tv")]), c(0.18868, 0.08351, 0.04617), tolerance = 0.05)
    # covariate SE matches a tight-tolerance finite-difference R covariance (~0.607)
    ## cached FD reference -- see helper-gradref.R
    .sefd <- .numRef("cov-nonmu-covariate-coef", function() {
      sqrt(diag(
        suppressWarnings(suppressMessages(nlmixr(
          cvm,
          dat,
          "focei",
          foceiControl(print = 0L, covMethod = "r", sigdig = 7)
        )))$cov
      ))
    })
    expect_equal(unname(.se[["wt_cl"]]), unname(.sefd[["wt_cl"]]), tolerance = 0.05)
  })

  test_that("covMethod='analytic' reuses the structural theta for a covariate on an eta-less parameter", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # v has a covariate (wt_v) but NO eta: the coefficient's sensitivities are the structural
    # theta tv's scaled by the covariate (df/dwt_v = cov*df/dtv, since tv and wt_v enter the mu
    # identically), so the analytic path REUSES tv's already-integrated direction instead of
    # building wt_v its own sensitivity ODEs -- staying analytic (not an FD fallback) for both the
    # covariance and the fast outer gradient, and matching the finite-difference covariance.
    cvm <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); wt_v <- 0.75
            eta.ka ~ 0.6; eta.cl ~ 0.3; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + wt_v * log(WT / 70))
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    dat <- nlmixr2data::theo_sd
    fitA <- suppressWarnings(suppressMessages(nlmixr(
      cvm,
      dat,
      "focei",
      foceiControl(print = 0L, covMethod = "analytic", covFull = TRUE, fast = TRUE, sigdig = 6)
    )))
    expect_identical(.covBaseName(fitA$covMethod), "analytic") # reused tv's direction, not an FD fallback
    expect_true("wt_v" %in% rownames(fitA$cov)) # covariate theta present in the full cov
    .seA <- sqrt(diag(fitA$cov))
    expect_true(all(is.finite(.seA)) && all(.seA > 0))
    # matches the finite-difference covariance over the same full parameter set
    ## cached FD reference -- see helper-gradref.R
    .seR <- .numRef("cov-covariate-etaless-param", function() {
      sqrt(diag(
        suppressWarnings(suppressMessages(nlmixr(
          cvm,
          dat,
          "focei",
          foceiControl(print = 0L, covMethod = "r", covType = "fd", covFull = TRUE, fast = TRUE, sigdig = 6)
        )))$cov
      ))
    })
    .nm <- intersect(names(.seA), names(.seR))
    expect_equal(unname(.seA[.nm]), unname(.seR[.nm]), tolerance = 0.05)
  })

  test_that("covMethod='analytic' handles a non-mu-referenced eta (orphan Omega variance)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # cl <- exp(tcl)*exp(eta.cl) is NOT recognized as mu-referenced by nlmixr, so eta.cl
    # is an orphan eta: it keeps its own ETA-direction and an Omega variance named by the
    # eta (om.eta.cl).  The full analytic cov must install and the theta SEs must match a
    # tight-tolerance finite-difference R covariance.
    nonmu <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka)
        cl <- exp(tcl) * exp(eta.cl)                 # non-mu-referenced clearance
        v  <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    dat <- nlmixr2data::theo_sd
    fit <- suppressWarnings(suppressMessages(nlmixr(
      nonmu,
      dat,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    )))
    expect_true(is.matrix(fit$cov))
    # the orphan eta's variance is named by the eta, not a theta
    expect_true("om.eta.cl" %in% rownames(fit$cov))
    .se <- sqrt(diag(fit$cov))
    expect_true(is.finite(.se[["om.eta.cl"]]) && .se[["om.eta.cl"]] > 0)
    # theta SEs match a tight-tolerance finite-difference R covariance
    ## cached FD reference -- see helper-gradref.R
    .sefd <- .numRef("cov-orphan-eta", function() {
      sqrt(diag(
        suppressWarnings(suppressMessages(nlmixr(
          nonmu,
          dat,
          "focei",
          foceiControl(print = 0L, covMethod = "r", sigdig = 7)
        )))$cov
      ))
    })
    expect_equal(unname(.se[c("tka", "tcl", "tv")]), unname(.sefd[c("tka", "tcl", "tv")]), tolerance = 0.05)
  })

  test_that("covFull controls fit$cov shape without changing the theta SEs", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # covFull=TRUE installs the full theta+sigma+Omega cov; covFull=FALSE installs the
    # theta block (structural + residual, i.e. the non-skipped thetas), no Omega.  The
    # theta SEs are identical either way.
    fitT <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    ))
    fitF <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = FALSE)
    ))
    fitD <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic")
    ))
    .th <- c("tka", "tcl", "tv", "add.sd") # non-skipped thetas: structural + residual
    # covFull=TRUE adds the Omega block; covFull=FALSE is the theta block (no Omega)
    expect_true(any(grepl("^om\\.", rownames(fitT$cov))))
    expect_false(any(grepl("^om\\.", rownames(fitF$cov))))
    expect_setequal(rownames(fitF$cov), .th)
    expect_true(any(grepl("^om\\.", rownames(fitD$cov)))) # default is now covFull=TRUE (the full cov)
    # identical theta SEs, and covFull=FALSE is exactly the theta submatrix of the full cov
    expect_equal(sqrt(diag(fitF$cov))[.th], sqrt(diag(fitT$cov))[.th])
    expect_equal(unname(fitF$cov[.th, .th]), unname(fitT$cov[.th, .th]))
  })

  test_that("covMethod='analytic' restores the fit solve so tables stay intact", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    # the augmented sensitivity solves replace the global solve; it must be restored
    # or foceiFinalizeTables reads the last subject's solve (truncated per-obs tables)
    fa <- suppressMessages(nlmixr(
      .cov_one_cmt,
      d,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic")
    ))
    ff <- suppressMessages(nlmixr(.cov_one_cmt, d, "focei", foceiControl(sigdig = 4, print = 0L, covMethod = "r,s")))
    expect_equal(nrow(fa), nrow(ff))
  })

  test_that(".omegaBlocks uses the declared block, not converged values", {
    # a declared 2x2 block (etas 2-3) whose off-diagonal converges near zero must stay
    # one block, so its covariance parameter is not silently dropped from the cov
    Om <- diag(3)
    Om[2, 3] <- Om[3, 2] <- 1e-12
    idf <- data.frame(neta1 = c(1, 2, 3, 2), neta2 = c(1, 2, 3, 3))
    blk <- .omegaBlocks(Om, idf)
    expect_length(blk, 2L)
    expect_true(any(vapply(blk, function(b) all(c(2L, 3L) %in% b), logical(1))))
  })

  test_that("covMethod='analytic' joins subjects by ID code, not factor label (non-1..N IDs)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # subjects keyed by the etTrans integer code, not the original ID label: relabeling
    # theo_sd's IDs to 101..112 (or permuting them) must not change the covariance.
    d1 <- nlmixr2data::theo_sd # IDs 1..12
    d2 <- d1
    d2$ID <- d2$ID + 100L # IDs 101..112 (non-1..N)
    .testSeed(1)
    pm <- sample(1:12)
    d3 <- d1
    d3$ID <- pm[d1$ID] # a permutation of 1..N
    ctl <- foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    f1 <- suppressMessages(nlmixr(.cov_one_cmt, d1, "focei", ctl))
    f2 <- suppressMessages(nlmixr(.cov_one_cmt, d2, "focei", ctl))
    f3 <- suppressMessages(nlmixr(.cov_one_cmt, d3, "focei", ctl))
    expect_true(any(grepl("^om\\.", rownames(f2$cov)))) # analytic ran (not silent FD)
    expect_setequal(rownames(f1$cov), rownames(f2$cov))
    # SEs identical to the 1..N fit (a wrong join would silently pair the wrong events)
    expect_equal(sqrt(diag(f2$cov)), sqrt(diag(f1$cov)))
    expect_equal(sqrt(diag(f3$cov)), sqrt(diag(f1$cov)))
  })

  test_that("covMethod='analytic' falls back to FD under a bounded-parameter transform", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not_installed("minqa")
    # a finitely-bounded theta + an outer optimizer without native bounds (newuoa) rewrites
    # the model to an internal scale; the Jacobian hook corrects env$cov.  Analytic must bow
    # out (else it overwrites the Jacobian-corrected cov with the internal-scale one).
    bnd <- function() {
      ini({ tka <- log(1.5); tcl <- log(2.7); tv <- c(2, log(31.5), 5)
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot)  <- -ka * depot
        d/dt(center) <-  ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd) })
    }
    fit <- suppressWarnings(suppressMessages(nlmixr(
      bnd,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE, outerOpt = "newuoa")
    )))
    expect_true(is.matrix(fit$cov))
    expect_false(any(grepl("^om\\.", rownames(fit$cov)))) # FD (Jacobian-correct), not analytic
  })

  test_that("covMethod='analytic' handles SD-scale IOV and falls back for other iovXform", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    dat <- .covIovData()
    iovm <- .covIovModel
    # default sd scale: analytic path installs the full cov with the IOV variance row
    fSD <- suppressWarnings(suppressMessages(nlmixr(
      iovm,
      dat,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE, iovXform = "sd")
    )))
    expect_true(is.matrix(fSD$cov))
    expect_true(any(grepl("^om\\.", rownames(fSD$cov)))) # analytic ran
    expect_true("iov.cl" %in% rownames(fSD$cov)) # IOV shared-variance SE present
    # non-sd iovXform uses a different predictor/chain-rule -> must fall back to FD.
    # The point of this fit is the analytic-vs-FD seam: it must NOT take the analytic
    # path (no `om.` rows).  Whether the FD covariance then succeeds is orthogonal and,
    # on this fixture, fragile -- iov.cl is driven onto its boundary (see above), so the
    # theta-only FD Hessian is non-positive-definite and its guard yields no covariance.
    # Multi-threaded, parallel-solve reduction order flips that guard between "failed" and
    # a (near-singular) computed cov run to run; pinned to one thread the outcome is
    # deterministic -- and unmodified nlmixr2est main behaves identically single-threaded,
    # so this is the fixture, not the chunked optimization.  Pin the thread count so the
    # fall-back is deterministic, and assert the seam (never the analytic full cov).
    .oldThreads <- rxode2::rxCores()
    on.exit(rxode2::setRxThreads(.oldThreads), add = TRUE)
    rxode2::setRxThreads(1L)
    fVAR <- suppressWarnings(suppressMessages(nlmixr(
      iovm,
      dat,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE, iovXform = "var")
    )))
    rxode2::setRxThreads(.oldThreads)
    # the seam: iovXform="var" must NOT take the analytic path.  It falls back to a
    # finite-difference covariance -- which under covFull=TRUE can itself carry `om.`
    # rows -- so the analytic-vs-FD seam is the covMethod, not the presence of om. rows.
    expect_false(identical(.covBaseName(fVAR$covMethod), "analytic"))
  })

  test_that("covMethod selects the analytic-vs-FD seam and the reporting formula", {
    # covType was folded into covMethod: "analytic" is the exact observed-information R
    # (reported with the "r" formula, so covMethod=2L) carried to the solver as the internal
    # covType="analytic"; the finite-difference formulas keep covType="fd"; "" skips cov.
    .ca <- foceiControl(covMethod = "analytic")
    expect_identical(.ca$covMethod, 2L)
    expect_identical(.ca$covType, "analytic")
    expect_identical(foceiControl(covMethod = "r,s")$covMethod, 1L)
    expect_identical(foceiControl(covMethod = "r")$covMethod, 2L)
    expect_identical(foceiControl(covMethod = "s")$covMethod, 3L)
    expect_identical(foceiControl(covMethod = "r")$covType, "fd")
    expect_identical(foceiControl(covMethod = "")$covMethod, 0L) # "" skips the covariance step
    # the r,s sandwich is the default (integer slot 1, finite-difference)
    .cd <- foceiControl()
    expect_identical(.cd$covMethod, 1L)
    expect_identical(.cd$covType, "fd")
  })

  test_that("covMethod='analytic' covFull=FALSE respects skipCov (matches the FD shape)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # skipCov excludes tv from the theta cov: covFull=FALSE must install the same (2-theta)
    # shape as the finite-difference covMethod, not widen back to every structural theta.
    fitA <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        sigdig = 4,
        print = 0L,
        covMethod = "analytic",
        covFull = FALSE,
        skipCov = c(FALSE, FALSE, TRUE, TRUE)
      )
    )))
    ## cached FD reference -- only the cov SHAPE is compared, so only rownames are stored
    ## (see helper-gradref.R)
    .rnF <- .numRef("cov-skipcov-shape", function() {
      rownames(
        suppressWarnings(suppressMessages(nlmixr(
          .cov_one_cmt,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(sigdig = 4, print = 0L, covMethod = "r", covFull = FALSE, skipCov = c(FALSE, FALSE, TRUE, TRUE))
        )))$cov
      )
    })
    expect_setequal(rownames(fitA$cov), .rnF)
    expect_false("tv" %in% rownames(fitA$cov)) # skipCov'd theta excluded, not widened
  })

  .cov_combined <- function() {
    ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
          eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.2; prop.sd <- 0.1 })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot)  <- -ka * depot
      d/dt(center) <-  ka * depot - cl / v * center
      cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })
  }

  test_that("FOCE (interaction=FALSE) additive analytic cov equals the FOCEI analytic cov", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # additive error: R does not depend on eta, so the FOCEI interaction term (dR/deta) is
    # identically 0 and the FOCE (interaction=0) analytic covariance coincides with FOCEI.
    fI <- suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(sigdig = 4, print = 0L, covMethod = "analytic", covFull = TRUE)
    ))
    # evaluate the FOCE covariance at the SAME estimates (maxOuterIterations=0) so this
    # compares the covariance formulas, not two independently converged fits (which
    # differ by ~1-2% in the SEs from optimizer wobble)
    fF <- suppressWarnings(suppressMessages(nlmixr(
      fI$finalUi,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        sigdig = 4,
        print = 0L,
        covMethod = "analytic",
        covFull = TRUE,
        interaction = FALSE,
        maxOuterIterations = 0L
      )
    )))
    expect_true(any(grepl("^om\\.", rownames(fF$cov)))) # analytic ran (not silent FD)
    .th <- c("tka", "tcl", "tv")
    seF <- sqrt(diag(fF$cov))[.th]
    seI <- sqrt(diag(fI$cov))[.th]
    expect_true(all(is.finite(seF)) && all(seF > 0))
    expect_equal(unname(seF), unname(seI), tolerance = 1e-4)
  })

  # RESOLVED (nlmixr2est#1055).  This test was skipped as "FOCEI analytic R is wrong", on the
  # strength of 1.2%-377% disagreements against a brute-force FD Hessian.  Those came from
  # comparing a FOCEI fit's R against a gold built at a DIFFERENT (FOCE) fit's estimates -- a
  # convergence confound, not an assembly defect.  At one common point the FOCEI and FOCE
  # analytic R agree to 1.3e-5 with identical eigenvalues, and both reproduce the gold.  The
  # residual FOCEI error that did survive was the stored EBEs solving Phi_eta = 0 only to the
  # fit's inner tolerance, which the envelope/Schur data term assumes exactly.  That is an
  # estimation-side gap and the covariance does not paper over it by re-optimizing the fit's
  # EBEs (PR #1060); the gold below re-solves at every perturbed psi, so the agreement this
  # asserts is the acceptance gate at a sigdig where the two are close.
  #
  # 12 subjects (theo_sd unreplicated) do not identify the off-diagonal, so a couple of SEs are
  # NaN in BOTH the analytic and the gold -- as in the FOCE gold test below, the criterion is
  # that the analytic R MATRIX reproduces the gold-FD Hessian, not that it inverts.
  test_that("FOCEI analytic R matches the gold FD (block Omega)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    theo <- nlmixr2data::theo_sd
    fit <- suppressMessages(nlmixr(.cov_blk_omega, theo, "focei", foceiControl(print = 0L, covMethod = "", sigdig = 6)))
    r <- suppressWarnings(foceiCovAnalytic(fit))
    expect_false(is.null(r))
    expect_identical(r$method, "analytic")

    # gold standard: central-FD Hessian of the FOCEI objective (Phi + 0.5 log|H~|, additive
    # error so H~ = Omega^-1 + sum a a'/R), EBEs re-solved to Phi_eta = 0 at every perturbed
    # parameter vector.  Independent of the covariance engine: only the augmented SOLVE is
    # shared, and the batched solver is used because the per-subject one makes this ~10x
    # slower for the same numbers.
    ui <- fit$finalUi
    neta <- 3L
    etav <- paste0("ETA_", 1:neta, "_")
    am <- .foceiAnalyticAugModelDirs(ui, etav)
    thNames <- names(fit$theta)
    thBase <- setNames(as.numeric(fit$theta[thNames]), paste0("THETA_", seq_along(thNames), "_"))
    iTh <- match(c("tka", "tcl", "tv", "add.sd"), thNames)
    Om0 <- fit$omega
    byId <- split(fit$dataSav, as.character(fit$dataSav$ID))
    idCode <- as.integer(fit$eta$ID)
    nsub <- length(idCode)
    obsL <- lapply(idCode, function(k) {
      s <- byId[[as.character(k)]]
      s[s$EVID == 0, , drop = FALSE]
    })
    obsT <- lapply(obsL, function(.o) .o$TIME)
    Yl <- lapply(obsL, function(.o) .o$DV)
    eta0m <- as.matrix(fit$eta[, c("eta.ka", "eta.cl", "eta.v")])
    .sa <- function(th, etaM) .foceiAnalyticSolveAll(am, th, etaM, idCode, fit$dataSav, obsT, 1e-12)
    mkOm <- function(p) {
      M <- matrix(0, 3, 3)
      M[1, 1] <- p[1]
      M[2, 2] <- p[2]
      M[3, 2] <- M[2, 3] <- p[3]
      M[3, 3] <- p[4]
      M
    }
    objFOCEI <- function(psi) {
      th <- thBase
      th[iTh] <- psi[1:4]
      sa <- psi[4]
      Om <- mkOm(psi[5:8])
      Oi <- tryCatch(solve(Om), error = function(e) NULL)
      if (is.null(Oi)) {
        return(NA_real_)
      }
      dOm <- det(Om)
      if (!is.finite(dOm) || dOm <= 0) {
        return(NA_real_)
      }
      ldOm <- log(dOm)
      eta <- eta0m
      for (it in 1:50) {
        # Newton to Phi_eta = 0 (additive: no interaction)
        Es <- .sa(th, eta)
        if (is.null(Es)) {
          return(NA_real_)
        }
        mx <- 0
        for (i in seq_len(nsub)) {
          E <- Es[[i]]
          y <- Yl[[i]]
          R0 <- rep(sa^2, length(y))
          q0 <- -(y - E$f) / R0
          S <- as.numeric(Oi %*% eta[i, ])
          for (l in 1:neta) {
            S[l] <- S[l] + sum(q0 * E$a[, l])
          }
          mx <- max(mx, max(abs(S)))
          if (max(abs(S)) < 1e-12) {
            next
          }
          Hf <- Oi
          for (l in 1:neta) {
            for (m in 1:neta) {
              Hf[l, m] <- Hf[l, m] + sum((1 / R0) * E$a[, l] * E$a[, m] + q0 * E$A[, l, m])
            }
          }
          eta[i, ] <- eta[i, ] - solve(Hf, S)
        }
        if (mx < 1e-12) break
      }
      Es <- .sa(th, eta)
      if (is.null(Es)) {
        return(NA_real_)
      }
      tot <- 0
      for (i in seq_len(nsub)) {
        E <- Es[[i]]
        y <- Yl[[i]]
        R0 <- rep(sa^2, length(y))
        Phi <- 0.5 * sum((y - E$f)^2 / R0 + log(R0)) + 0.5 * as.numeric(t(eta[i, ]) %*% Oi %*% eta[i, ]) + 0.5 * ldOm
        Ht <- Oi
        for (l in 1:neta) {
          for (m in 1:neta) {
            Ht[l, m] <- Ht[l, m] + sum((1 / R0) * E$a[, l] * E$a[, m])
          }
        }
        tot <- tot + Phi + 0.5 * log(det(Ht))
      }
      tot
    }
    psi0 <- c(as.numeric(fit$theta[c("tka", "tcl", "tv", "add.sd")]), Om0[1, 1], Om0[2, 2], Om0[3, 2], Om0[3, 3])
    np <- length(psi0)
    h <- pmax(abs(psi0), 0.5) * 5e-5
    H <- matrix(0, np, np)
    f0 <- objFOCEI(psi0)
    for (i in 1:np) {
      ei <- numeric(np)
      ei[i] <- h[i]
      H[i, i] <- (objFOCEI(psi0 + 2 * ei) - 2 * f0 + objFOCEI(psi0 - 2 * ei)) / (4 * h[i]^2)
    }
    for (i in 1:(np - 1)) {
      for (j in (i + 1):np) {
        ei <- numeric(np)
        ei[i] <- h[i]
        ej <- numeric(np)
        ej[j] <- h[j]
        H[i, j] <- H[j, i] <- (objFOCEI(psi0 + ei + ej) -
          objFOCEI(psi0 + ei - ej) -
          objFOCEI(psi0 - ei + ej) +
          objFOCEI(psi0 - ei - ej)) /
          (4 * h[i] * h[j])
      }
    }
    pn <- c("tka", "tcl", "tv", "add.sd", "om.eta.ka", "om.eta.cl", "cov.eta.v.eta.cl", "om.eta.v")
    dimnames(H) <- list(pn, pn)
    expect_setequal(r$params, pn)
    Ran <- r$R[pn, pn]
    # exact on every numerically significant entry -- the off-diagonal Omega row included
    big <- abs(H) > 0.01 * max(abs(H))
    expect_lt(max(abs(Ran[big] - H[big]) / abs(H[big])), 3e-4)
    # and at central-FD accuracy on the matrix-norm scale everywhere else
    expect_lt(max(abs(Ran - H)), 1e-4 * max(abs(H))) # measured 2.1e-5
    # the off-diagonal Omega element is really in the comparison, not a zero row
    .cv <- which(pn == "cov.eta.v.eta.cl")
    expect_gt(max(abs(H[.cv, ])), 0.01 * max(abs(H)))
    # same eigen-spectrum (an indefinite gold must be reproduced as indefinite)
    expect_equal(
      eigen(Ran, symmetric = TRUE, only.values = TRUE)$values,
      eigen(H, symmetric = TRUE, only.values = TRUE)$values,
      tolerance = 1e-3
    )
  })

  test_that("FOCE (interaction=FALSE) combined analytic cov matches the corrected-FOCE gold FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # CORRECTED FOCE: the estimator freezes the residual variance R0 at the eta=0
    # POPULATION prediction (getPopR); the analytic path builds q0=-(y-f)/R0, p=1/R0 and
    # their theta-chain from an eta=0 augmented solve.  Validation is against a FULLY
    # INDEPENDENT finite-difference Hessian of the corrected-FOCE objective
    # (Phi(R0) + 0.5 log|H~_FOCE|, R0 at the eta=0 prediction, EBEs re-solved to
    # S_FOCE = sum(-(y-f)/R0 . a) + Omega^-1 eta = 0).  The FOCE objective differs from
    # FOCEI, so the covariances differ.  NB: for this model+data the corrected FOCE
    # observed information is indefinite (one negative eigenvalue), so a couple of SEs
    # are NaN in BOTH the analytic and the gold FD -- the correctness criterion is that
    # the analytic R MATRIX reproduces the gold-FD Hessian, not that it is invertible.
    theo <- nlmixr2data::theo_sd
    fitF <- suppressMessages(nlmixr(
      .cov_combined,
      theo,
      "focei",
      foceiControl(print = 0L, covMethod = "", interaction = FALSE, sigdig = 6)
    ))
    fitI <- suppressMessages(nlmixr(.cov_combined, theo, "focei", foceiControl(print = 0L, covMethod = "", sigdig = 6)))
    rF <- foceiCovAnalytic(fitF)
    rI <- foceiCovAnalytic(fitI)
    expect_false(is.null(rF))
    expect_identical(rF$method, "analytic")
    # FOCE combined != FOCEI combined (the interaction term is non-zero for prop error)
    expect_false(isTRUE(all.equal(unname(rF$R), unname(rI$R), tolerance = 1e-2)))

    # gold standard: central-FD Hessian of the CORRECTED FOCE objective (R0 = eta=0
    # population variance), EBEs re-solved to S_FOCE=0 at each perturbed parameter vector.
    ui <- fitF$finalUi
    neta <- 3L
    etav <- paste0("ETA_", 1:neta, "_")
    am <- .foceiAnalyticAugModelDirs(ui, etav)
    thNames <- names(fitF$theta)
    thBase <- setNames(as.numeric(fitF$theta[thNames]), paste0("THETA_", seq_along(thNames), "_"))
    iTh <- match(c("tka", "tcl", "tv", "add.sd", "prop.sd"), thNames)
    Om0 <- fitF$omega
    byId <- split(fitF$dataSav, as.character(fitF$dataSav$ID))
    ids <- fitF$eta$ID
    idCode <- as.integer(ids)
    eta0m <- as.matrix(fitF$eta[, c("eta.ka", "eta.cl", "eta.v")])
    subj <- lapply(seq_along(ids), function(i) {
      s <- byId[[as.character(idCode[i])]]
      obs <- s[s$EVID == 0, , drop = FALSE]
      list(s = s, times = obs$TIME, y = obs$DV, eta0 = eta0m[i, ])
    })
    .fa <- function(th, eta, s, times) .foceiAnalyticSolveFA(am, c(th, setNames(eta, etav)), s, times, tol = 1e-12)
    objFOCE <- function(psi) {
      th <- thBase
      th[iTh] <- psi[1:5]
      sa <- psi[4]
      sp <- psi[5]
      Om <- Om0
      diag(Om) <- psi[6:8]
      Oi <- solve(Om)
      ldOm <- log(det(Om))
      tot <- 0
      for (sj in subj) {
        y <- sj$y
        s <- sj$s
        times <- sj$times
        E0 <- .fa(th, rep(0, neta), s, times)
        if (is.null(E0)) {
          return(NA_real_)
        }
        R0 <- sa^2 + sp^2 * E0$f^2 # eta=0 population variance (fixed in eta)
        eta <- sj$eta0
        for (it in 1:100) {
          E <- .fa(th, eta, s, times)
          if (is.null(E)) {
            return(NA_real_)
          }
          q0 <- -(y - E$f) / R0
          S <- as.numeric(Oi %*% eta)
          for (l in 1:neta) {
            S[l] <- S[l] + sum(q0 * E$a[, l])
          }
          if (max(abs(S)) < 1e-12) {
            break
          }
          Hf <- Oi
          for (l in 1:neta) {
            for (m in 1:neta) {
              Hf[l, m] <- Hf[l, m] + sum((1 / R0) * E$a[, l] * E$a[, m] + q0 * E$A[, l, m])
            }
          }
          eta <- eta - solve(Hf, S)
        }
        E <- .fa(th, eta, s, times)
        f <- E$f
        Phi <- 0.5 * sum((y - f)^2 / R0 + log(R0)) + 0.5 * as.numeric(t(eta) %*% Oi %*% eta) + 0.5 * ldOm
        Ht <- Oi
        for (l in 1:neta) {
          for (m in 1:neta) {
            Ht[l, m] <- Ht[l, m] + sum((1 / R0) * E$a[, l] * E$a[, m])
          }
        }
        tot <- tot + Phi + 0.5 * log(det(Ht))
      }
      tot
    }
    psi0 <- c(as.numeric(fitF$theta[c("tka", "tcl", "tv", "add.sd", "prop.sd")]), diag(Om0))
    np <- length(psi0)
    h <- pmax(abs(psi0), 0.5) * 5e-5
    H <- matrix(0, np, np)
    f0 <- objFOCE(psi0)
    for (i in 1:np) {
      ei <- numeric(np)
      ei[i] <- h[i]
      H[i, i] <- (objFOCE(psi0 + 2 * ei) - 2 * f0 + objFOCE(psi0 - 2 * ei)) / (4 * h[i]^2)
    }
    for (i in 1:(np - 1)) {
      for (j in (i + 1):np) {
        ei <- numeric(np)
        ei[i] <- h[i]
        ej <- numeric(np)
        ej[j] <- h[j]
        H[i, j] <- H[j, i] <- (objFOCE(psi0 + ei + ej) -
          objFOCE(psi0 + ei - ej) -
          objFOCE(psi0 - ei + ej) +
          objFOCE(psi0 - ei - ej)) /
          (4 * h[i] * h[j])
      }
    }
    pn <- c("tka", "tcl", "tv", "add.sd", "prop.sd", "om.eta.ka", "om.eta.cl", "om.eta.v")
    dimnames(H) <- list(pn, pn)
    Ran <- rF$R[pn, pn]
    # the analytic observed-information R reproduces the gold-FD Hessian: exact on every
    # numerically significant entry (rel < 3e-4 on entries above 1% of the matrix norm;
    # tiny entries carry only central-FD roundoff).
    big <- abs(H) > 0.01 * max(abs(H))
    expect_lt(max(abs(Ran[big] - H[big]) / abs(H[big])), 3e-4)
    # and the whole matrix agrees at central-FD accuracy on the matrix-norm scale (an
    # entrywise relative bound blows up on entries ~1e-9 of the norm, which are pure
    # FD roundoff)
    expect_lt(max(abs(Ran - H)), 1e-5 * max(abs(H)))
    # finite SEs (the identified directions) match the gold FD
    seA <- suppressWarnings(sqrt(diag(solve(Ran))))
    seG <- suppressWarnings(sqrt(diag(solve(H))))
    fin <- is.finite(seA) & is.finite(seG)
    expect_gt(sum(fin), 4L) # most directions are identified
    expect_equal(unname(seA[fin]), unname(seG[fin]), tolerance = 5e-3)
  })

  test_that("foce+ (foce='foce+') combined analytic cov matches the live-R gold FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # foce+ keeps the LIVE conditional variance R = R(f(theta, eta-hat)) in the objective
    # while the inner problem still drops dR/deta (truncated gradient).  Validation is
    # against a fully independent central-FD Hessian of the live-R foce+ objective
    # (Phi(R) + 0.5 log|H~_FOCE|, EBEs re-solved to S = sum(-(y-f)/R . a) + Omega^-1 eta = 0
    # with R live inside the Newton).  Combined error makes foce+ differ from both
    # "nonmem" FOCE (frozen R0) and FOCEI (interaction term).
    theo <- nlmixr2data::theo_sd
    fitP <- suppressMessages(nlmixr(
      .cov_combined,
      theo,
      "focei",
      foceiControl(print = 0L, covMethod = "", interaction = FALSE, foce = "foce+", sigdig = 6)
    ))
    rP <- suppressWarnings(foceiCovAnalytic(fitP)) # indefinite here -- the PD gate warns
    expect_false(is.null(rP))
    expect_identical(rP$method, "analytic")

    ui <- fitP$finalUi
    neta <- 3L
    etav <- paste0("ETA_", 1:neta, "_")
    am <- .foceiAnalyticAugModelDirs(ui, etav)
    thNames <- names(fitP$theta)
    thBase <- setNames(as.numeric(fitP$theta[thNames]), paste0("THETA_", seq_along(thNames), "_"))
    iTh <- match(c("tka", "tcl", "tv", "add.sd", "prop.sd"), thNames)
    Om0 <- fitP$omega
    byId <- split(fitP$dataSav, as.character(fitP$dataSav$ID))
    ids <- fitP$eta$ID
    idCode <- as.integer(ids)
    eta0m <- as.matrix(fitP$eta[, c("eta.ka", "eta.cl", "eta.v")])
    subj <- lapply(seq_along(ids), function(i) {
      s <- byId[[as.character(idCode[i])]]
      obs <- s[s$EVID == 0, , drop = FALSE]
      list(s = s, times = obs$TIME, y = obs$DV, eta0 = eta0m[i, ])
    })
    .fa <- function(th, eta, s, times) .foceiAnalyticSolveFA(am, c(th, setNames(eta, etav)), s, times, tol = 1e-12)
    objFOCEP <- function(psi) {
      th <- thBase
      th[iTh] <- psi[1:5]
      sa <- psi[4]
      sp <- psi[5]
      Om <- Om0
      diag(Om) <- psi[6:8]
      Oi <- solve(Om)
      ldOm <- log(det(Om))
      tot <- 0
      for (sj in subj) {
        y <- sj$y
        s <- sj$s
        times <- sj$times
        eta <- sj$eta0
        for (it in 1:100) {
          E <- .fa(th, eta, s, times)
          if (is.null(E)) {
            return(NA_real_)
          }
          R <- sa^2 + sp^2 * E$f^2 # live conditional variance
          q0 <- -(y - E$f) / R
          q1 <- 1 / R + (y - E$f) * (2 * sp^2 * E$f) / R^2 # dq0/df with live R
          S <- as.numeric(Oi %*% eta)
          for (l in 1:neta) {
            S[l] <- S[l] + sum(q0 * E$a[, l])
          }
          if (max(abs(S)) < 1e-12) {
            break
          }
          Hf <- Oi
          for (l in 1:neta) {
            for (m in 1:neta) {
              Hf[l, m] <- Hf[l, m] + sum(q1 * E$a[, l] * E$a[, m] + q0 * E$A[, l, m])
            }
          }
          eta <- eta - solve(Hf, S)
        }
        E <- .fa(th, eta, s, times)
        f <- E$f
        R <- sa^2 + sp^2 * f^2
        Phi <- 0.5 * sum((y - f)^2 / R + log(R)) + 0.5 * as.numeric(t(eta) %*% Oi %*% eta) + 0.5 * ldOm
        Ht <- Oi
        for (l in 1:neta) {
          for (m in 1:neta) {
            Ht[l, m] <- Ht[l, m] + sum((1 / R) * E$a[, l] * E$a[, m])
          }
        }
        tot <- tot + Phi + 0.5 * log(det(Ht))
      }
      tot
    }
    psi0 <- c(as.numeric(fitP$theta[c("tka", "tcl", "tv", "add.sd", "prop.sd")]), diag(Om0))
    np <- length(psi0)
    h <- pmax(abs(psi0), 0.5) * 5e-5
    H <- matrix(0, np, np)
    f0 <- objFOCEP(psi0)
    for (i in 1:np) {
      ei <- numeric(np)
      ei[i] <- h[i]
      H[i, i] <- (objFOCEP(psi0 + 2 * ei) - 2 * f0 + objFOCEP(psi0 - 2 * ei)) / (4 * h[i]^2)
    }
    for (i in 1:(np - 1)) {
      for (j in (i + 1):np) {
        ei <- numeric(np)
        ei[i] <- h[i]
        ej <- numeric(np)
        ej[j] <- h[j]
        H[i, j] <- H[j, i] <- (objFOCEP(psi0 + ei + ej) -
          objFOCEP(psi0 + ei - ej) -
          objFOCEP(psi0 - ei + ej) +
          objFOCEP(psi0 - ei - ej)) /
          (4 * h[i] * h[j])
      }
    }
    pn <- c("tka", "tcl", "tv", "add.sd", "prop.sd", "om.eta.ka", "om.eta.cl", "om.eta.v")
    dimnames(H) <- list(pn, pn)
    Ran <- rP$R[pn, pn]
    # exact on every numerically significant entry (entries below 1% of the matrix norm
    # sit at ~1e-7 of it and carry only central-FD roundoff, so they get a norm-scaled bound)
    big <- abs(H) > 0.01 * max(abs(H))
    expect_lt(max(abs(Ran[big] - H[big]) / abs(H[big])), 3e-4)
    expect_lt(max(abs(Ran - H)), 1e-5 * max(abs(H)))
    # finite SEs (the identified directions) match the gold FD
    seA <- suppressWarnings(sqrt(diag(solve(Ran))))
    seG <- suppressWarnings(sqrt(diag(solve(H))))
    fin <- is.finite(seA) & is.finite(seG)
    # the foce+ information is indefinite on this fixture: exactly half the directions
    # can be identified (in BOTH the analytic and the gold FD), so >= not >
    expect_gte(sum(fin), 4L)
    expect_equal(unname(seA[fin]), unname(seG[fin]), tolerance = 5e-3)
    # This bound is also what guards `refineFocePlusEta()` (src/inner.cpp), the Newton
    # polish that puts the fit's EBEs on the truncated-score root the gold FD re-solves
    # to 1e-12.  Measured with the polish disabled, the same comparison gives relBig
    # 0.252 and an SE gap of 7.5% (and one direction stops being identified), against
    # 5.9e-06 and 3.1e-06 with it -- three orders of margin, so deleting the polish
    # fails here rather than passing quietly.
  })

  test_that("est='focep' installs the full analytic covariance", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # Runs at the DEFAULT sigdig on purpose: #1069 stalled here at objf 121.560 (against
    # 116.804) because a FOCE+ EBE polish that reached the solve's noise floor reported the
    # subject's likelihood as NA, and the observed information at that stalled point had a
    # real negative eigenvalue, so the PD gate refused to install it.  Pinning sigdig would
    # hide a return of that.
    #
    # The polish stops at the solve's noise floor at this sigdig, so the score it leaves
    # is ~1e-3 rather than 0, and the analytic assemblers drop it as if it were 0.  That
    # costs what the tolerance buys and no more: against the gold FD above, this model
    # gives 2.7e-3 relative on the significant entries of R and 2.5e-4 on the SEs at
    # sigdig 3, 1.0e-4 / 1.4e-5 at 4, and 5.9e-6 / 3.1e-6 at 6.
    fit <- suppressWarnings(suppressMessages(nlmixr(
      .cov_one_cmt,
      nlmixr2data::theo_sd,
      "focep",
      focepControl(print = 0L, covMethod = "analytic", covFull = TRUE)
    )))
    expect_lt(fit$objf, 118)
    expect_identical(.covBaseName(fit$covMethod), "analytic")
    expect_true(any(grepl("^om\\.", rownames(fit$cov))))
    .se <- sqrt(diag(fit$cov))
    expect_true(all(is.finite(.se)) && all(.se > 0))
  })

  test_that("analytic augmented model honors a parameter-dependent state initial condition", {
    # Regression guard for the analytic covariance/gradient ASSEMBLY on a model whose
    # prediction is driven by a parameter-dependent initial condition (A(0) <- A0 =
    # exp(lA0 + eta.A0)).  With five random effects the augmented sensitivity model is
    # large enough that rxode2's rxOptExpr() chunks it by default, so this exercises
    # rxode2's compartment-scoped disguise (a chunk must never see `A(0)=` without its
    # `d/dt(A)=`).  This unit-tests the assembly directly -- it builds and solves the
    # augmented model, but never runs an estimation.
    skip_on_cran()
    .icMod <- function() {
      ini({
        lA0 <- log(5); lk <- log(0.3); lkin <- log(1); ltl <- log(2); lc <- log(0.5)
        eta.A0 ~ 0.09; eta.k ~ 0.09; eta.kin ~ 0.09; eta.tl ~ 0.09; eta.c ~ 0.09
        add.sd <- 0.5
      })
      model({
        A0 <- exp(lA0 + eta.A0); k <- exp(lk + eta.k); kin <- exp(lkin + eta.kin)
        tl <- exp(ltl + eta.tl); cc <- exp(lc + eta.c)
        d/dt(A) <- kin * expit(t - tl) - k * A + cc
        A(0) <- A0
        ao <- A
        ao ~ add(add.sd)
      })
    }
    ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.icMod))
    neta <- 5L
    am <- .foceiAnalyticAugModelDirs(ui, paste0("ETA_", seq_len(neta), "_"))
    expect_false(is.null(am))
    expect_false(is.null(am$augMod))
    # solve at t = 0 with eta = 0: the prediction MUST equal the IC A0 = exp(lA0) = 5.
    # A dropped IC would start the state at 0; a mis-placed IC (e.g. re-appended after the
    # optimized body) would read wrong variable values -- both change f(0) away from 5.
    .thr <- ui$iniDf[!is.na(ui$iniDf$ntheta), ]
    .thr <- .thr[order(.thr$ntheta), ]
    .params <- c(
      stats::setNames(.thr$est, paste0("THETA_", .thr$ntheta, "_")),
      stats::setNames(rep(0, neta), paste0("ETA_", seq_len(neta), "_"))
    )
    .ev <- data.frame(ID = 1L, TIME = c(0, 0.5, 1), EVID = 0L, AMT = 0, DV = 0)
    E <- .foceiAnalyticSolveFA(am, .params, .ev, times = c(0, 0.5, 1))
    expect_false(is.null(E))
    expect_equal(E$f[1], 5, tolerance = 1e-4) # A(0) = A0
    expect_true(E$f[2] < E$f[1]) # the ODE evolves away from the IC
  })

  test_that("covMethod='analytic' SEs do not depend on foceiControl(fast=)", {
    # the analytic covariance is the route under test: the sweep (on by default) takes R ahead of it
    withr::local_options(nlmixr2est.outerHessianSweep = FALSE)
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # The augmented solves are run at solveTol (covSolveTol, else tightened from sigdig)
    # because the 3rd-order tensor is recovered by differencing them twice.  The pooled
    # route used to drop that and solve at the FIT's tolerance instead, and since the
    # pool is only available with fast=TRUE, `fast=` moved the standard errors.  Both
    # routes now solve at solveTol.
    #
    # On THIS model at sigdig = 4 that defect is 1.16e-5 relative; at sigdig = 3 it is only
    # 1.9e-4, so a tolerance chosen off the 1.7e-2 seen on a 5-ETA 2-compartment model
    # would pass with the bug still in.  Do not loosen 1e-8 below without re-measuring.
    #
    # #1057: a SECOND way `fast=` moved the SEs, unrelated to the tolerance.  With
    # maxOuterIterations = 0, fast=TRUE evaluates the analytic gradient once (so
    # .foceiGradDirect() has something to report), and that evaluation ran one more inner
    # optimization pass per subject before foceiOuterFinal re-solved the inner problem.
    # Under the default warm start (mceta < 0 keeps the last eta) the inner solve converges
    # only to its own tolerance, so the extra pass left different ETAs and the SEs followed:
    # 1.8e-4 relative on om.eta.ka.  With the diagnostic evaluation guarded, the two routes
    # agree to 2.7e-12 -- so 1e-8 sits ~3700x above what is left and ~100x below what a
    # tolerance regression costs (measured: solving the augmented model at the fit's 1e-4
    # instead of its own moves the SEs 1.4e-6).
    .m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    .d <- nlmixr2data::theo_sd
    # fit ONCE, then evaluate the covariance at that theta under both settings, so the
    # optimizer cannot contribute a difference of its own
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(print = 0L, covMethod = "", fast = TRUE, sigdig = 4)
    )))
    .se <- function(fast) {
      .n0 <- .odeSwapInfo()$pooledSolveN
      .b0 <- .foceiOuterFlagged$n
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        .f0$finalUi,
        .d,
        "focei",
        # etaPolish moves only fast=TRUE etas to the mode; hold it off to compare the routes
        foceiControl(
          print = 0L,
          covMethod = "analytic",
          fast = fast,
          sigdig = 4,
          maxOuterIterations = 0L,
          etaPolish = "none"
        )
      )))
      expect_equal(.covBaseName(.f$covMethod), "analytic") # a fallback would compare the wrong thing
      .i <- .odeSwapInfo()
      list(
        se = sqrt(diag(.f$cov)),
        pooled = .i$pooledSolveN - .n0,
        bailed = .foceiOuterFlagged$n - .b0,
        cores = .i$pooledSolveCores,
        eta = as.matrix(.f$eta[, -1, drop = FALSE]),
        objf = .f$objf
      )
    }
    # fast = TRUE with etaPolish = "none" reports the Lagrangian objective by default, which
    # is closer to the objective at the exact mode than the plain value the other route
    # reports (at sigdig = 4 here 1.3e-6 against 3.7e-4 absolute, 116.80341 and 116.80379
    # against 116.80341284 at sigdig = 12), so the two routes' objectives differ by design.
    # This test compares the routes' eta, objective and SEs at one theta, so it uses the
    # plain objective on both.
    withr::local_options(list(nlmixr2est.objLagrangian = FALSE))
    .rT <- .se(TRUE)
    .rF <- .se(FALSE)
    # Without this the comparison is vacuous: if fast=TRUE stopped reaching the pool the
    # two runs would be the same route and would agree no matter what tolerance it used.
    # pooledSolveN counts the ATTEMPT, so it rises even when a flagged subject sends the
    # population back to rxSolve; $n counts exactly those, and must not move.
    expect_gt(.rT$pooled, 0L)
    expect_equal(.rT$bailed, 0L)
    expect_equal(.rF$pooled, 0L)
    # ... and that the pooled solve is actually threaded.  pooledSolveCores is the count
    # its subject loop ran with AFTER every clamp, so this covers the whole chain the
    # unit test on .foceiPoolCores() cannot reach: rxControl(cores = 0) -> rxode2's
    # threads -> min2(cores, getOpCores(op)) -> doParallel.  Measured 11 with the fix and
    # 1 without, on a host reporting 11 threads.
    if (rxode2::getRxThreads() > 1L) {
      expect_gt(.rT$cores, 1L)
    }
    # The SEs are a function of the EBEs, so compare the INPUT before the output: this is
    # what #1057 actually broke, and it fails first and says so, instead of leaving a
    # tolerance on the SEs to be blamed.  0.0003 apart with the bug in.
    expect_equal(unname(.rT$eta), unname(.rF$eta), tolerance = 1e-8)
    expect_equal(.rT$objf, .rF$objf, tolerance = 1e-8)
    .n <- intersect(names(.rT$se), names(.rF$se))
    expect_gt(length(.n), 0L)
    expect_equal(unname(.rT$se[.n]), unname(.rF$se[.n]), tolerance = 1e-8)
  })
})

test_that("a constant compartment initial condition does not leak a symbol into the augmented model", {
  # `rx_<state>_ini_0__` comes back from the pruned env as a plain R numeric when
  # the initial condition is a constant, and `symengine::D()` refuses one.  That
  # refusal used to be swallowed by `rxFromSE()`, which is non-standard
  # evaluating and deparsed its own argument name, so the augmented model was
  # emitted with `rx__sens_<state>_BY_<dir>__(0)=.l` and the fit died with
  # "parameter(s) are required for solving: .l" (#1115).
  .model <- function() {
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
      center(0) <- 0.03
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .ui <- nlmixr2(.model)
  .am <- suppressMessages(suppressWarnings(
    .foceiAnalyticAugModelDirs(.ui, .foceiOuterDirs(.ui)$dirs)
  ))
  .lines <- strsplit(rxode2::rxNorm(.am$augMod), "\n")[[1]]
  .ic <- grep("\\(0\\)[ ]*=", .lines, value = TRUE)
  # the base state keeps its constant, and no sensitivity compartment is given
  # an initial condition built out of an R symbol
  expect_true(any(grepl("^center\\(0\\)=0.03", .ic)))
  expect_false(any(grepl("=\\s*\\.[A-Za-z]", .lines)))
  # every parameter the augmented model needs is a real model parameter
  expect_false(any(grepl("^\\.", rxode2::rxModelVars(.am$augMod)$params)))
})
