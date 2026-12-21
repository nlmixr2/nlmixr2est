nmTest({
  test_that("SAEM covMethod='sa' (stochastic-approximation Louis FIM) full covariance", {
    # The dedicated fixed-theta cov phase must (a) leave the estimate unperturbed,
    # (b) produce a PD full theta + Omega + residual covariance, and (c) agree with
    # the linearized FIM.

    one.cmt <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v  <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }

    ctlL <- saemControl(nBurn = 200, nEm = 300, print = 0, seed = 1L, covMethod = "linFim")
    ctlS <- saemControl(nBurn = 200, nEm = 300, print = 0, seed = 1L, covMethod = "sa", nSaCov = 1000)

    fL <- .nlmixr(one.cmt, theo_sd, est = "saem", control = ctlL)
    fS <- .nlmixr(one.cmt, theo_sd, est = "saem", control = ctlS)

    # (a) the cov phase is frozen at theta_hat -- the reported estimate is unchanged
    expect_equal(unname(fS$theta), unname(fL$theta), tolerance = 1e-6)

    # (b) full PD covariance, method label preserved
    expect_equal(fS$covMethod, "sa")
    expect_true(is.matrix(fS$cov) && nrow(fS$cov) >= 4L)
    expect_true(all(is.finite(fS$cov)))
    expect_true(min(eigen(fS$cov, symmetric = TRUE, only.values = TRUE)$values) > 0)

    # Omega diagonal and residual rows are present and named on the eta
    expect_true(all(c("om.eta.ka", "om.eta.cl", "om.eta.v", "add.sd") %in% rownames(fS$cov)))

    # (c) SA and linFim SEs agree (different estimators -> allow Monte-Carlo tolerance)
    .cmn <- intersect(rownames(fS$cov), rownames(fL$cov))
    .seS <- sqrt(diag(fS$cov))[.cmn]
    .seL <- sqrt(diag(fL$cov))[.cmn]
    expect_equal(unname(.seS), unname(.seL), tolerance = 0.25)

    # residual SE surfaced in the parameter table
    expect_true(is.finite(fS$parFixedDf["add.sd", "SE"]))
    expect_gt(fS$parFixedDf["add.sd", "SE"], 0)

    # issue #816: the FORMATTED $parFixed must carry the same residual SE as
    # $parFixedDf / sqrt(diag($cov)) -- it previously printed uninitialized
    # memory (a denormal like 9.4e-323).  A theta with no covariance row must
    # be blank, never garbage.
    for (.f in list(fS, fL)) {
      if ("add.sd" %in% rownames(.f$cov)) {
        expect_equal(unname(.f$parFixedDf["add.sd", "SE"]), unname(sqrt(diag(.f$cov))["add.sd"]))
        .seNum <- suppressWarnings(as.numeric(.f$parFixed["add.sd", "SE"]))
        expect_true(is.finite(.seNum))
        expect_gt(.seNum, 1e-100)
        expect_equal(.seNum, signif(unname(.f$parFixedDf["add.sd", "SE"]), 3), tolerance = 1e-2)
        .rseNum <- suppressWarnings(as.numeric(.f$parFixed["add.sd", "%RSE"]))
        expect_true(is.finite(.rseNum))
        expect_gt(.rseNum, 1e-100)
      } else {
        expect_identical(unname(.f$parFixed["add.sd", "SE"]), "")
      }
    }
  })

  test_that("the sa covariance phase skips the optimizations its zero gain discards", {
    # tka is not mu-referenced, so nonMuTheta="regress" refines phi0 every iteration;
    # add+prop runs the residual-error optimizer.
    m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; prop.sd <- 0.1
        eta.cl ~ 0.3; eta.v ~ 0.1
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    .ctl <- function(covMethod) {
      saemControl(
        nBurn = 20,
        nEm = 20,
        print = 0,
        seed = 1L,
        covMethod = covMethod,
        nSaCov = 15L,
        calcTables = FALSE,
        nonMuTheta = "regress"
      )
    }
    .n0 <- saemGainFrozenSkipN_()
    fL <- .nlmixr(m, theo_sd, est = "saem", control = .ctl("linFim"))
    expect_equal(unname(saemGainFrozenSkipN_() - .n0), c(0, 0))

    .n0 <- saemGainFrozenSkipN_()
    fS <- .nlmixr(m, theo_sd, est = "saem", control = .ctl("sa"))
    .d <- saemGainFrozenSkipN_() - .n0
    expect_equal(unname(.d[["phi0"]]), 15)
    expect_equal(unname(.d[["resid"]]), 15)
    # skipping leaves the estimate exactly where the frozen-gain update would
    expect_equal(unname(fS$theta), unname(fL$theta), tolerance = 1e-6)
  })

  test_that("SAEM covMethod='fim' inverts the (mu-block-corrected) estimation-phase FIM", {
    # Regression: the shared per-iteration integrand omits the deterministic mu-block
    # complete Hessian, so before the correction Ha's theta block was indefinite and
    # covMethod='fim' produced NaN SEs.  With the correction fim is a valid PD full
    # covariance agreeing with the linearized FIM.

    one.cmt <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v  <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }

    ctlL <- saemControl(nBurn = 200, nEm = 300, print = 0, seed = 1L, covMethod = "linFim")
    ctlF <- saemControl(nBurn = 200, nEm = 300, print = 0, seed = 1L, covMethod = "fim")

    fL <- .nlmixr(one.cmt, theo_sd, est = "saem", control = ctlL)
    fF <- .nlmixr(one.cmt, theo_sd, est = "saem", control = ctlF)

    expect_equal(fF$covMethod, "fim")
    expect_true(is.matrix(fF$cov) && nrow(fF$cov) >= 4L)
    expect_true(all(is.finite(fF$cov)))
    expect_true(min(eigen(fF$cov, symmetric = TRUE, only.values = TRUE)$values) > 0)
    expect_true(all(c("om.eta.ka", "om.eta.cl", "om.eta.v", "add.sd") %in% rownames(fF$cov)))

    .cmn <- intersect(rownames(fF$cov), rownames(fL$cov))
    expect_equal(unname(sqrt(diag(fF$cov))[.cmn]), unname(sqrt(diag(fL$cov))[.cmn]), tolerance = 0.25)

    expect_true(is.finite(fF$parFixedDf["add.sd", "SE"]))
    expect_gt(fF$parFixedDf["add.sd", "SE"], 0)
  })

  test_that("SAEM iteration history records off-diagonal Omega covariances", {
    # block-Omega model: the off-diagonal covariance trajectory (cov.<eta>.<eta>) is
    # recorded in parHistData, named consistently with the covariance matrix, and its
    # final value matches the fitted Omega off-diagonal.
    blk <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.3; prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl + eta.v ~ c(0.3, 0.05, 0.1)
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    f <- .nlmixr(
      blk,
      theo_sd,
      est = "saem",
      control = saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "linFim")
    )
    ph <- f$parHistData
    expect_true("cov.eta.v.eta.cl" %in% names(ph))
    expect_equal(ph[["cov.eta.v.eta.cl"]][nrow(ph)], unname(f$omega["eta.cl", "eta.v"]), tolerance = 0.05)

    # a diagonal-Omega model must not gain any covariance columns (no regression)
    diagM <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) })
    }
    fd <- .nlmixr(diagM, theo_sd, est = "saem", control = saemControl(nBurn = 100, nEm = 120, print = 0, seed = 1L))
    expect_false(any(grepl("^cov\\.", names(fd$parHistData))))
  })

  test_that("fim/sa splice linFim's variance block for off-diagonal Omega / combined residuals", {
    # The analytic FIM cannot reliably do off-diagonal Omega or non-additive residuals;
    # those variance params are spliced from linFim's blocB.  On a block-Omega model the
    # sa covariance must include cov.<eta>.<eta>, and every variance-block SE must equal
    # linFim's varCov computed on the same fit (theta stays simulation-based) -- a
    # declared Omega block replaces the WHOLE variance block, because the Louis score
    # divides by the diagonal of Gamma2_phi1 only and so never saw the off-diagonals.
    # A diagonal-Omega model keeps its analytic Omega block instead (#1022); that half
    # is asserted in the multi-endpoint (#893) test below.
    blk <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl + eta.v ~ c(0.3, 0.05, 0.1)
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    fS <- .nlmixr(
      blk,
      theo_sd,
      est = "saem",
      control = saemControl(nBurn = 200, nEm = 300, print = 0, seed = 1L, covMethod = "sa", nSaCov = 1000)
    )
    skip_if_not(identical(fS$covMethod, "sa")) # near-singular fits legitimately fall back
    expect_true("cov.eta.v.eta.cl" %in% rownames(fS$cov))
    .saem <- fS$saem
    attr(.saem, "env") <- fS$env
    .vc <- attr(suppressWarnings(calc.COV(.saem)), "varCov")
    .vn <- colnames(.vc)
    expect_equal(unname(sqrt(diag(fS$cov[.vn, .vn]))), unname(sqrt(diag(.vc))), tolerance = 1e-6)
  })

  test_that("a general log-likelihood endpoint is scored by its own density (#871)", {
    # calc.2LL and calc.COV used to build a Gaussian residual SD for every row.  An
    # ll() endpoint has res.mod == 0, so the residual M-step never runs and ares/bres
    # keep their placeholder 10/1 -- every log-density was scored as a normal mean
    # with SD 10 + |ll|.  Both are checked against an exponential time-to-event model
    # whose marginal likelihood is a one-dimensional quadrature, so the reference is
    # closed form rather than a second fit.
    .mkTte <- function(seed = 1L, n = 150L, meanT = 40) {
      .testSeed(seed)
      do.call(
        rbind,
        lapply(seq_len(n), function(i) {
          lami <- meanT * exp(rnorm(1, 0, sqrt(0.15)))
          data.frame(ID = i, TIME = lami * -log(runif(1)), DV = 1, EVID = 0, CMT = 1)
        })
      )
    }
    expTte <- function() {
      ini({ tlam <- log(25); eta.lam ~ 0.2 })
      model({
        lam <- exp(tlam + eta.lam)
        ll(dv) ~ -log(lam) - time / lam
      })
    }
    .d <- .mkTte(1L)
    # covMethod="sa" is the saemControl default; it must route to linFim here
    .f <- .nlmixr(
      expTte,
      .d,
      est = "saem",
      control = saemControl(nBurn = 150, nEm = 80, nmc = 3, seed = 1, print = 0L, calcTables = FALSE, covMethod = "sa")
    )

    # the per-observation ll() mask needs res.mod to survive into the trimmed
    # post-fit saem.cfg -- without it neither function can tell the rows apart
    expect_false(is.null(attr(.f$saem, "saem.cfg")$res.mod))
    expect_equal(attr(.f$saem, "saem.cfg")$res.mod, 0L)
    # sa/fim are refused for a general likelihood (the Louis correction has no
    # residual error to anchor it); linFim is what gets reported
    expect_equal(.f$covMethod, "linFim")

    # nb_param (#893): the C++ kernel still accumulates Ha/HaSa every fit
    # regardless of the reported covMethod -- for a general-likelihood model
    # (distribution==4) it must carry NO residual slot at all (theta + eta
    # only), not a spurious always-zero one
    expect_equal(nrow(.f$saem$Ha), 1L + 1L)

    .tlam <- fixef(.f)[["tlam"]]
    .om <- .f$omega[1, 1]
    # exact marginal -2LL and its observed information, by quadrature over the eta
    .nll <- function(p) {
      if (p[2] <= 0) {
        return(1e10)
      }
      .s <- sqrt(p[2])
      -sum(vapply(
        .d$TIME,
        function(t) {
          log(
            integrate(
              function(e) {
                .lam <- exp(p[1] + e)
                exp(-log(.lam) - t / .lam) * dnorm(e, 0, .s)
              },
              -8 * .s,
              8 * .s,
              rel.tol = 1e-10
            )$value
          )
        },
        numeric(1)
      ))
    }

    # objective: a fine quadrature must reproduce the exact marginal -2LL.  Before
    # the fix this read 1124 against an exact 1392.
    expect_equal(calc.2LL(.f$saem, nnodes.gq = 13, nsd.gq = 5, .f$phiM), 2 * .nll(c(.tlam, .om)), tolerance = 1e-3)

    # standard errors: the linearized FIM must approximate the exact observed
    # information.  Before the fix these were off by roughly the placeholder SD.
    .se <- sqrt(diag(solve(optimHess(c(.tlam, .om), .nll))))
    .got <- sqrt(diag(.f$cov))
    expect_equal(length(.got), 2L)
    expect_equal(unname(.got), unname(.se), tolerance = 0.25)
    # a hard guard: the pre-fix values were an order of magnitude out
    expect_true(all(.got / .se > 0.5 & .got / .se < 2))

    # "fim" is refused for the same reason as "sa"
    .ff <- .nlmixr(
      expTte,
      .d,
      est = "saem",
      control = saemControl(nBurn = 40, nEm = 20, nmc = 3, seed = 1, print = 0L, calcTables = FALSE, covMethod = "fim")
    )
    expect_equal(.ff$covMethod, "linFim")
  })

  test_that("covMethod='fim' orders the Fisher information by [phi1][phi0], not model order (#906)", {
    # Two models where the SAME two thetas mu-reference (get an eta) and the SAME
    # one does not (phi0) -- only the phi0 theta's *position* in the model changes.
    # Before the fix: (1) the phi0 mu information decays to ~0, so its reported SE
    # collapsed to a nonsense ~1e-6 (defect 1); and (2) the kernel orders its Fisher
    # information [phi1 mu][phi0 mu], not saemParamsToEstimate/iniDf order, so
    # whichever theta actually sits at that phi0 row got its SE silently attributed
    # to a DIFFERENT parameter name whenever phi0 was not already last (defect 2).
    lastPhi0 <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
              linCmt() ~ add(add.sd) })
    }
    firstPhi0 <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }

    ctlFim <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "fim")

    for (.mod in list(list(fn = lastPhi0, phi0 = "tv"), list(fn = firstPhi0, phi0 = "tka"))) {
      fFim <- .nlmixr(.mod$fn, theo_sd, est = "saem", control = ctlFim)
      skip_if_not(identical(fFim$covMethod, "fim"))

      # reference: the linearized FIM on the SAME converged fit (exact-match target
      # for the phi0 splice; every structural theta is linearized directly here, so
      # this is unaffected by defects 1/2 and safe to compare row-by-row against)
      .saem <- fFim$saem
      attr(.saem, "env") <- fFim$env
      .cm <- suppressWarnings(calc.COV(.saem))
      .tn <- fFim$ui$saemParamsToEstimate[!fFim$ui$saemFixed]
      dimnames(.cm) <- list(.tn, .tn)
      seLin <- sqrt(diag(.cm)) # theta-only (calc.COV's return has no variance block)
      seFim <- sqrt(diag(fFim$cov))
      .cmn <- c("tka", "tcl", "tv", "add.sd")
      expect_true(all(c("tka", "tcl", "tv") %in% names(seLin)))
      expect_true(all(.cmn %in% names(seFim)))

      # defect 1: no SE has collapsed toward 0 -- in particular the phi0 theta's,
      # which is spliced in from this exact linearized FIM and so must match it
      expect_true(all(seFim[.cmn] > 1e-3))
      expect_equal(unname(seFim[[.mod$phi0]]), unname(seLin[[.mod$phi0]]), tolerance = 1e-8)

      # defect 2: the reported row order matches the linearized reference better
      # than any other assignment of names to rows -- catches a silent row
      # permutation that #906 could not (add.sd is excluded: it is never part of
      # the reordered phi block).  A per-name nearest-neighbor check is too
      # strict: fim and linFim are different estimators, and two thetas can
      # have SEs closer to each other than the estimators are.
      .thn <- c("tka", "tcl", "tv")
      .perms <- list(
        c(1, 2, 3),
        c(1, 3, 2),
        c(2, 1, 3),
        c(2, 3, 1),
        c(3, 1, 2),
        c(3, 2, 1)
      )
      .cost <- vapply(
        .perms,
        function(.p) sum(abs(log(seFim[.thn] / seLin[.thn[.p]]))),
        numeric(1)
      )
      expect_equal(
        which.min(.cost),
        1L,
        info = sprintf(
          "model with phi0=%s: fim %s vs linFim %s",
          .mod$phi0,
          paste(signif(seFim[.thn], 3), collapse = "/"),
          paste(signif(seLin[.thn], 3), collapse = "/")
        )
      )
    }
  })

  test_that("covMethod='sa' also splices a real phi0 SE and keeps names in order (#906)", {
    firstPhi0 <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    ctlSa <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "sa", nSaCov = 300)
    fSa <- .nlmixr(firstPhi0, theo_sd, est = "saem", control = ctlSa)
    skip_if_not(identical(fSa$covMethod, "sa"))

    .saem <- fSa$saem
    attr(.saem, "env") <- fSa$env
    .cm <- suppressWarnings(calc.COV(.saem))
    .tn <- fSa$ui$saemParamsToEstimate[!fSa$ui$saemFixed]
    dimnames(.cm) <- list(.tn, .tn)
    seLin <- sqrt(diag(.cm))
    seSa <- sqrt(diag(fSa$cov))

    expect_true(all(seSa[c("tka", "tcl", "tv", "add.sd")] > 1e-3))
    expect_equal(unname(seSa[["tka"]]), unname(seLin[["tka"]]), tolerance = 1e-8)
    # tcl must not have picked up tv's (pre-fix, mislabeled) value or vice versa
    expect_true(abs(seSa[["tcl"]] - seLin[["tcl"]]) < abs(seSa[["tcl"]] - seLin[["tv"]]))
    expect_true(abs(seSa[["tv"]] - seLin[["tv"]]) < abs(seSa[["tv"]] - seLin[["tcl"]]))
  })

  test_that("covMethod='fim' drops phi0/fixed rows by raw FIM position, not fixed-filtered position (#906 review)", {
    # Antigravity review of #906 caught a follow-on bug in the fix itself: the
    # kernel's FIM keeps a row for a fix()ed theta (nb_param in src/saem.cpp
    # does not subtract fixed thetas), so computing the phi0 drop position
    # against a fixed-FILTERED name vector silently drops the wrong row
    # whenever a fixed phi1 theta sits ahead of the (correctly identified)
    # phi0 theta in kernel order.  Here tcl (phi1, mu-referenced) is fixed and
    # sits before tka (phi0) in kernel order ([phi1 mu][phi0 mu] = tcl,tv,tka).
    m <- function() {
      ini({ tka <- 0.45; tcl <- fix(1); tv <- 3.45; add.sd <- 0.7
            eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    ctlFim <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "fim")
    fFim <- .nlmixr(m, theo_sd, est = "saem", control = ctlFim)
    skip_if_not(identical(fFim$covMethod, "fim"))

    # tcl is fixed -- no row reported for it at all
    expect_false("tcl" %in% rownames(fFim$cov))
    # tka (phi0) and tv (phi1) must each carry a real, correctly-labeled SE,
    # not a near-zero one (the wrong-row-dropped failure mode kept the
    # degenerate phi0 row in the inverted block instead of removing it)
    .se <- sqrt(diag(fFim$cov))
    expect_true(all(c("tka", "tv") %in% names(.se)))
    expect_true(all(.se[c("tka", "tv")] > 1e-3))

    .saem <- fFim$saem
    attr(.saem, "env") <- fFim$env
    .cm <- suppressWarnings(calc.COV(.saem))
    .tn <- fFim$ui$saemParamsToEstimate[!fFim$ui$saemFixed]
    dimnames(.cm) <- list(.tn, .tn)
    seLin <- sqrt(diag(.cm))
    expect_equal(unname(.se[["tka"]]), unname(seLin[["tka"]]), tolerance = 1e-8)
    expect_true(abs(.se[["tv"]] - seLin[["tv"]]) < abs(.se[["tv"]] - seLin[["tka"]]))
  })

  test_that("covMethod='fim'/'sa' refuses (falls back to linFim) rather than mislabel a phi0 covariate model (#906 review)", {
    # A mu-ref covariate makes saemParamsToEstimate interleave covariate
    # coefficient names with the plain thetas, so it no longer lines up 1:1
    # with the kernel's phi block -- there is no known-good FIM row order for
    # a model with BOTH a covariate and a phi0 theta.  Silently reporting from
    # raw model order would reintroduce #906; the safe behavior is to refuse
    # and fall back, the same way a general likelihood is refused.
    m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            wt.cl <- 0.1
            eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({
        ka <- exp(tka)   # phi0
        cl <- exp(tcl + eta.cl + wt.cl * WT)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    ctlFim <- saemControl(nBurn = 100, nEm = 100, print = 0, seed = 1L, covMethod = "fim")
    fFim <- .nlmixr(m, theo_sd, est = "saem", control = ctlFim)
    expect_equal(fFim$covMethod, "linFim")
  })

  test_that("fim/sa/linFim Omega rows belong to the eta of their phi1 column", {
    # The kernel's phi1 columns follow the thetas (ka, cl, v) whatever order the
    # etas are declared in, so declaring them v, cl, ka fits the same model, bit
    # for bit, and each om.<eta> row must be the same.
    refM <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    swapM <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.v ~ 0.1; eta.cl ~ 0.3; eta.ka ~ 0.6 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    # a 3-cycle of the declaration order (the swap above is its own inverse,
    # so it cannot tell a map from its inverse)
    cycleM <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.cl ~ 0.3; eta.v ~ 0.1; eta.ka ~ 0.6 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    # A non-mu-referenced eta's pseudo-theta is the last phi1 column (and tcl,
    # with no eta of its own, a phi0 theta), so declaring eta.v before eta.cl
    # matches the kernel's order.  fim's row layout counts the pseudo-theta's
    # phi1 column.
    nonMuM <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl) * (1 + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    nonMuRefM <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.v ~ 0.1; eta.cl ~ 0.3 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl) * (1 + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    .eta <- c("eta.ka", "eta.cl", "eta.v")
    for (.m in list(list(ref = refM, alt = list(swapM, cycleM)), list(ref = nonMuRefM, alt = list(nonMuM)))) {
      for (.cm in c("fim", "linFim")) {
        ctl <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = .cm, calcTables = FALSE)
        fR <- .nlmixr(.m$ref, theo_sd, est = "saem", control = ctl)
        expect_identical(fR$covMethod, .cm)
        .nm <- rownames(fR$cov)
        expect_true(all(paste0("om.", .eta) %in% .nm))
        if (identical(.m$ref, refM) && identical(.cm, "fim")) {
          # the phi1 columns are ka, cl, v; with every theta estimated and
          # mu-referenced nothing is dropped, so om.eta.v is the delta method on
          # row 3 + 3 of solve(Ha): d(var)/d(log var) = var
          .g <- fR$saem$Gamma2_phi1
          expect_equal(
            sqrt(fR$cov["om.eta.v", "om.eta.v"]),
            .g[3, 3] * sqrt(solve(fR$saem$Ha)[6, 6]),
            tolerance = 1e-10
          )
          expect_equal(fR$omega["eta.v", "eta.v"], .g[3, 3], tolerance = 1e-10)
        }
        for (.alt in .m$alt) {
          fS <- .nlmixr(.alt, theo_sd, est = "saem", control = ctl)
          expect_identical(fS$covMethod, .cm)
          expect_equal(fS$omega[.eta, .eta], fR$omega[.eta, .eta])
          expect_setequal(rownames(fS$cov), .nm)
          expect_equal(fS$cov[.nm, .nm], fR$cov, info = .cm)
        }
      }
    }
  })

  test_that("fim/sa/linFim warn when the Omega rows cannot be matched to their etas", {
    # an eta-to-phi1-column map that is not one column per eta (a mixture that
    # splits an eta, occasion etas) leaves the Omega rows out, with a warning
    .m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    local_mocked_bindings(.saemEtaPhi1Col = function(ui, nphi1) NULL)
    for (.cm in c("fim", "sa", "linFim")) {
      ctl <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = .cm, calcTables = FALSE)
      f <- .nlmixr(.m, theo_sd, est = "saem", control = ctl)
      expect_true(
        any(
          f$runInfo == "etas not matched to the SAEM Omega columns; Omega rows left out"
        ),
        info = .cm
      )
      expect_identical(f$covMethod, .cm)
      expect_identical(rownames(f$cov), c("tka", "tcl", "tv", "add.sd"), info = .cm)
    }
  })

  test_that("an sa/fim covariance that falls back to the linearized FIM says why", {
    .m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    ctl <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "fim", calcTables = FALSE)
    f <- .nlmixr(.m, theo_sd, est = "saem", control = ctl)
    expect_identical(f$covMethod, "fim")
    .H <- f$saem$Ha
    expect_true(is.matrix(.saemFimToCovReason(.H, f$env)))
    expect_match(.saemFimToCovReason(-.H, f$env), "^the covariance is not PD: ")
    expect_identical(.saemFimToCovReason(replace(.H, 1L, NA), f$env), "no finite information matrix")
    expect_identical(.saemFimToCovReason(.H[1:2, 1:2], f$env), "the information rows cannot be matched to the thetas")
    .sing <- .H
    .sing[, 2] <- .sing[, 1]
    .sing[2, ] <- .sing[1, ]
    expect_identical(.saemFimToCovReason(.sing, f$env), "the information matrix is singular")
    expect_null(.saemFimToCov(-.H, f$env))
    # the reason reaches the fallback message
    local_mocked_bindings(.saemFimToCovReason = function(.H, env) "the covariance is not positive definite")
    .acc <- new.env(parent = emptyenv())
    .acc$m <- character(0)
    f2 <- withCallingHandlers(
      suppressWarnings(nlmixr(.m, theo_sd, est = "saem", control = ctl)),
      message = function(m) {
        .acc$m <- c(.acc$m, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_true(any(
      .acc$m ==
        "covMethod=\"fim\" could not be computed (the covariance is not positive definite); using the linearized FIM\n"
    ))
    expect_identical(f2$covMethod, "linFim")
  })

  test_that("covMethod='r,s' installs the inverse of Ha's theta block, by kernel row (#906)", {
    # saemControl(covMethod = "r,s"/"r"/"s") inverts the theta block of the
    # estimation-phase information Ha, laid out [phi1 mu][phi0 mu] with a row
    # for a fixed theta too, so each theta takes its own kernel row (not the
    # model-order, fixed-filtered position) and the matrix is labelled "Ha".
    fixedM <- function() {
      ini({ tka <- 0.45; tcl <- fix(1); tv <- 3.45; add.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    phi0M <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
            eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    ctl <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "r,s", calcTables = FALSE)
    for (.mod in list(list(fn = fixedM, kept = c("tka", "tv")), list(fn = phi0M, kept = c("tcl", "tv")))) {
      f <- .nlmixr(.mod$fn, theo_sd, est = "saem", control = ctl)
      expect_identical(f$covMethod, "Ha")
      .cfg <- attr(f$saem, "saem.cfg")
      .raw <- f$ui$saemParamsToEstimate[c(.cfg$i1, .cfg$i0) + 1L] # Ha's structural rows
      .rows <- match(.mod$kept, .raw)
      .ref <- solve(f$saem$Ha[.rows, .rows])
      dimnames(.ref) <- list(.mod$kept, .mod$kept)
      expect_setequal(rownames(f$cov), .mod$kept)
      for (.a in .mod$kept) {
        for (.b in .mod$kept) {
          expect_equal(f$cov[.a, .b], .ref[.a, .b], info = paste(.a, .b))
        }
      }
    }
    # the phi0 theta (tka) has no Ha row of its own: no standard error, and it says so
    expect_true(is.na(f$parFixedDf["tka", "SE"]))
    expect_true(is.finite(f$parFixedDf["tcl", "SE"]))
    expect_true(any(grepl(
      "no \"Ha\" SE for non-mu-referenced theta(s) tka",
      f$runInfo,
      fixed = TRUE
    )))
  })

  test_that("multi-endpoint fim/sa: one residual FIM slot per endpoint (#893)", {
    # Before the fix, src/saem.cpp had exactly ONE log-sigma2 slot no matter how
    # many endpoints the model declared, so a multi-endpoint fit's residual score
    # always came from whichever endpoint the per-chain loop processed last,
    # divided by endpoint 0's sigma2 -- and because that slot couples to theta/
    # Omega through the full Fisher information matrix, R's .saemFimToCov() never
    # even surfaced a residual SE for a multi-endpoint model (nrow(.ri) > 1
    # always skipped the residual block entirely).  A pure-additive two-endpoint
    # model must now get a REAL, separate SE for each endpoint's residual.
    pkpd <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tslope <- 1
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7; add2.sd <- 5
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v  <- exp(tv + eta.v)
        slope <- exp(tslope)
        cp <- linCmt()
        pca <- slope * cp
        cp ~ add(add.sd)
        pca ~ add(add2.sd)
      })
    }
    ctl <- saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "sa", nSaCov = 500)
    f <- .nlmixr(pkpd, warfarin, est = "saem", control = ctl)
    skip_if_not(identical(f$covMethod, "sa")) # near-singular fits legitimately fall back

    # nb_param carries one slot per endpoint: theta(4) + eta(3) + residual(2)
    expect_equal(nrow(f$saem$Ha), 4L + 3L + 2L)

    # both endpoints' additive residual SEs are real (not dropped/NA)
    expect_true(all(c("add.sd", "add2.sd") %in% rownames(f$cov)))
    expect_true(is.finite(f$parFixedDf["add.sd", "SE"]) && f$parFixedDf["add.sd", "SE"] > 0)
    expect_true(is.finite(f$parFixedDf["add2.sd", "SE"]) && f$parFixedDf["add2.sd", "SE"] > 0)

    # a mixed add+prop / add model: the pure-additive endpoint still gets a real
    # analytic slot, the combined endpoint's slot is an exact-zero row dropped
    # before solve() (its SE instead comes from the linFim splice)
    pkpd2 <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tslope <- 1
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.7; prop.sd <- 0.1; add2.sd <- 5
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v  <- exp(tv + eta.v)
        slope <- exp(tslope)
        cp <- linCmt()
        pca <- slope * cp
        cp ~ add(add.sd) + prop(prop.sd)
        pca ~ add(add2.sd)
      })
    }
    f2 <- .nlmixr(
      pkpd2,
      warfarin,
      est = "saem",
      control = saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "sa", nSaCov = 500, nmc = 3)
    )
    .Ha <- f2$saem$HaSa
    expect_equal(nrow(.Ha), 4L + 3L + 2L)
    # the combined endpoint's slot (cp, first endpoint) is exactly zero;
    # the pure-additive endpoint's slot (pca, second) is not
    .zeroRow <- apply(.Ha, 1L, function(r) all(r == 0))
    expect_equal(unname(.zeroRow[8]), TRUE)
    expect_equal(unname(.zeroRow[9]), FALSE)
    if (identical(f2$covMethod, "sa")) {
      # Which slots the ANALYTIC FIM itself can supply is what the dropped
      # zero row decides, and that is deterministic: assert it on the
      # pre-splice matrix.  The reported $cov is not the place for this --
      # .saemSpliceLinFimVar fills the dropped slot from linFim whenever
      # calc.COV succeeds, which puts add.sd/prop.sd back (by design, #1022),
      # so asserting their ABSENCE there was really asserting that the splice
      # had failed.
      .an <- .saemFimToCov(f2$saem$HaSa, f2$env)
      expect_true("add2.sd" %in% rownames(.an))
      expect_false("add.sd" %in% rownames(.an))
      expect_false("prop.sd" %in% rownames(.an))
      # the pure-additive slot survives into the reported cov either way
      expect_true("add2.sd" %in% rownames(f2$cov))

      # #1022: Omega is DIAGONAL here, so the splice must supply ONLY the two
      # residual parameters the analytic FIM could not (the zeroed cp slot) and
      # leave the analytic Omega block alone.  Taking the whole variance block
      # from linFim instead -- what it used to do -- propagates the
      # near-singular (add.sd, prop.sd) pair into the Omega rows: om.eta.ka's
      # SE read 560 against an Omega estimate of 1.1, where the analytic FIM
      # says 0.51.
      .saem <- f2$saem
      attr(.saem, "env") <- f2$env
      .vc <- attr(suppressWarnings(suppressMessages(calc.COV(.saem))), "varCov")
      .om <- c("om.eta.ka", "om.eta.cl", "om.eta.v")
      expect_true(all(.om %in% rownames(.an)) && all(.om %in% rownames(.vc)))
      .seRep <- sqrt(diag(f2$cov))
      # the mechanism: Omega SEs are the ANALYTIC ones, the spliced residuals
      # are linFim's
      expect_equal(unname(.seRep[.om]), unname(sqrt(diag(.an))[.om]), tolerance = 1e-8)
      expect_equal(
        unname(.seRep[c("add.sd", "prop.sd")]),
        unname(sqrt(diag(.vc))[c("add.sd", "prop.sd")]),
        tolerance = 1e-8
      )
      # and a bound the pre-fix value (SE 560 on an Omega of 1.1) fails outright
      expect_true(all(.seRep[.om] < 5 * diag(f2$omega)[c("eta.ka", "eta.cl", "eta.v")]))
    }
    # the pure-additive endpoint's SE is real regardless (its slot was never
    # dropped); the combined endpoint's SE depends on the linFim splice
    # succeeding, which is a convergence question unrelated to this fix and
    # already covered by the "fim/sa splice" test above
    expect_true(is.finite(f2$parFixedDf["add2.sd", "SE"]) && f2$parFixedDf["add2.sd", "SE"] > 0)
  })

  test_that(".saemCovRowOrder never duplicates a row (theta/Omega name clash)", {
    # The Omega rows are recognized by an "om."/"cov." name prefix, which a
    # structural theta or residual parameter is free to match.  A name counted in
    # two groups would appear twice in the ordering vector, and cov[.ord, .ord]
    # would then duplicate its row AND column -- a bigger, singular matrix.
    .idf <- data.frame(
      name = c("cov.tka", "tcl", "add.sd"),
      ntheta = c(1L, 2L, 3L),
      err = c(NA_character_, NA_character_, "add"),
      stringsAsFactors = FALSE
    )
    .rn <- c("tcl", "om.eta.cl", "add.sd", "cov.tka")
    .ord <- .saemCovRowOrder(.rn, .idf)
    expect_equal(anyDuplicated(.ord), 0L)
    expect_equal(sort(.ord), sort(.rn))
    # theta (iniDf order) -> Omega -> residual; cov.tka stays a theta
    expect_equal(.ord, c("cov.tka", "tcl", "om.eta.cl", "add.sd"))
    # ... and a residual named om.err stays with the residuals
    .idf2 <- data.frame(
      name = c("tka", "om.err"),
      ntheta = c(1L, 2L),
      err = c(NA_character_, "add"),
      stringsAsFactors = FALSE
    )
    expect_equal(.saemCovRowOrder(c("om.eta.ka", "om.err", "tka"), .idf2), c("tka", "om.eta.ka", "om.err"))
    # a name no group claims keeps its place, at the end
    expect_equal(.saemCovRowOrder(c("tka", "zz"), .idf2), c("tka", "zz"))
  })

  test_that(".saemOmegaIsDiagonal asks the fitted Omega, not linFim's names", {
    # Which splice branch runs is decided here.  It must read the fitted
    # Gamma2_phi1: .foceiOmegaPairs drops FIXED Omega elements, so a model with a
    # fix()ed off-diagonal produces no "cov." name in calc.COV's variance block
    # while still breaking the Louis score's diagonal-only assumption.
    # A plain list stands in for the fit environment ($ resolves the same way).
    expect_true(.saemOmegaIsDiagonal(list(saem = list(Gamma2_phi1 = diag(c(0.3, 0.1))))))
    expect_true(.saemOmegaIsDiagonal(list(saem = list(Gamma2_phi1 = matrix(0.3, 1, 1)))))
    expect_false(.saemOmegaIsDiagonal(
      list(saem = list(Gamma2_phi1 = matrix(c(0.3, 0.05, 0.05, 0.1), 2, 2)))
    ))
    # unreadable Omega -> FALSE, which keeps the (previous) wholesale splice
    expect_false(.saemOmegaIsDiagonal(list(saem = list(Gamma2_phi1 = NULL))))
    expect_false(.saemOmegaIsDiagonal(list()))
    expect_false(.saemOmegaIsDiagonal(list(saem = list(Gamma2_phi1 = matrix(NA_real_, 2, 2)))))
  })

  test_that(".saemFimFixedResidSlots takes the residual block from the END of nb_param", {
    # nb_param = nphi1 + nlambda + nendpnt with the residual slots LAST, so the
    # base is derived from the matrix size.  Getting it from a theta+Omega row
    # count instead would drop an Omega row when the two disagree.
    .idf <- data.frame(
      name = c("tka", "add.sd", "add2.sd"),
      condition = c(NA_character_, "cp", "pca"),
      err = c(NA_character_, "add", "add"),
      fix = c(FALSE, TRUE, FALSE),
      stringsAsFactors = FALSE
    )
    .predDf <- data.frame(cond = c("cp", "pca"), stringsAsFactors = FALSE)
    # 4 theta + 3 eta + 2 endpoints: the residual slots are 8 and 9, cp is fixed
    expect_equal(.saemFimFixedResidSlots(.idf, .predDf, 9L), 8L)
    .idf$fix <- c(FALSE, FALSE, TRUE)
    expect_equal(.saemFimFixedResidSlots(.idf, .predDf, 9L), 9L)
    .idf$fix <- c(FALSE, TRUE, TRUE)
    expect_equal(.saemFimFixedResidSlots(.idf, .predDf, 9L), c(8L, 9L))
    .idf$fix <- c(FALSE, FALSE, FALSE)
    expect_equal(.saemFimFixedResidSlots(.idf, .predDf, 9L), integer(0))
    # a combined endpoint has two iniDf rows: not a single fixed additive slot
    .idf2 <- rbind(
      .idf,
      data.frame(name = "prop.sd", condition = "cp", err = "prop", fix = TRUE, stringsAsFactors = FALSE)
    )
    expect_equal(.saemFimFixedResidSlots(.idf2, .predDf, 9L), integer(0))
    # degenerate sizes are no-ops rather than negative indices
    expect_equal(.saemFimFixedResidSlots(.idf, .predDf, 2L), integer(0))
    expect_equal(.saemFimFixedResidSlots(.idf, data.frame(cond = character(0)), 9L), integer(0))
  })

  test_that("a fix()ed additive residual gets no fim/sa covariance row", {
    # src/saem.cpp fills an endpoint's log-sigma2 slot whether or not that
    # endpoint's residual is estimated, and only the all-zero (non-additive) and
    # fixed-theta rows were dropped before inverting.  So a fix()ed add.sd came
    # back with an SE -- printed as a back-transformed 95% CI on a value the fit
    # never estimated -- and every other parameter got the marginal rather than
    # the conditional information.
    m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- fix(0.7)
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              linCmt() ~ add(add.sd) })
    }
    f <- .nlmixr(
      m,
      theo_sd,
      est = "saem",
      control = saemControl(nBurn = 100, nEm = 120, print = 0, seed = 1L, covMethod = "sa", nSaCov = 200)
    )
    skip_if_not(identical(f$covMethod, "sa"))
    # dropped before inverting, so it is in neither the pre-splice analytic
    # matrix nor the reported covariance
    expect_false("add.sd" %in% rownames(.saemFimToCov(f$saem$HaSa, f$env)))
    expect_false("add.sd" %in% rownames(f$cov))
    expect_true(is.na(f$parFixedDf["add.sd", "SE"]))
    expect_equal(unname(f$parFixed["add.sd", "SE"]), "FIXED")
    # printed as the point value alone -- no interval
    expect_false(grepl("(", f$parFixed["add.sd", "Back-transformed(95%CI)"], fixed = TRUE))
    # the estimated parameters still get real SEs from the reduced matrix
    expect_true(all(sqrt(diag(f$cov))[c("tka", "tcl", "tv")] > 1e-3))
    expect_true(all(c("om.eta.ka", "om.eta.cl", "om.eta.v") %in% rownames(f$cov)))

    # multi-endpoint: dropping the FIRST endpoint's slot must not move the
    # SECOND endpoint's.  The residual block is the last nendpnt rows of
    # nb_param, so both the drop and the read derive their base from the matrix
    # size; taking it from a theta+Omega row count instead could disagree and
    # report one endpoint's variance under the other's name.
    pkpdFix <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tslope <- 1
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- fix(0.7); add2.sd <- 5
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        slope <- exp(tslope); cp <- linCmt(); pca <- slope * cp
        cp ~ add(add.sd)
        pca ~ add(add2.sd)
      })
    }
    fm <- .nlmixr(
      pkpdFix,
      warfarin,
      est = "saem",
      control = saemControl(nBurn = 150, nEm = 200, print = 0, seed = 1L, covMethod = "sa", nSaCov = 300)
    )
    skip_if_not(identical(fm$covMethod, "sa"))
    expect_false("add.sd" %in% rownames(fm$cov))
    expect_true("add2.sd" %in% rownames(fm$cov))
    expect_true(
      is.finite(fm$parFixedDf["add2.sd", "SE"]) &&
        fm$parFixedDf["add2.sd", "SE"] > 0
    )
    expect_true(is.na(fm$parFixedDf["add.sd", "SE"]))
  })

  test_that(".saemLlObsMask refuses to guess rather than mis-score (#871)", {
    .ix <- c(1L, 1L, 2L, 2L)
    # res.mod present: per-observation, res.mod == 0 marks the ll() endpoint
    expect_equal(
      .saemLlObsMask(list(res.mod = c(0L, 1L), opt = list(distribution = 4)), .ix),
      c(TRUE, TRUE, FALSE, FALSE)
    )
    expect_equal(.saemLlObsMask(list(res.mod = c(1L, 1L), opt = list(distribution = 1)), .ix), rep(FALSE, 4))
    # res.mod missing (a fit stored before it was kept): a single endpoint can be
    # attributed from the scalar distribution, more than one cannot
    expect_equal(.saemLlObsMask(list(opt = list(distribution = 4)), c(1L, 1L)), c(TRUE, TRUE))
    expect_equal(.saemLlObsMask(list(opt = list(distribution = 1)), .ix), rep(FALSE, 4))
    expect_error(.saemLlObsMask(list(opt = list(distribution = 4)), .ix), "res.mod")
    # a general-likelihood cfg whose res.mod marks no ll() row is inconsistent;
    # scoring those rows as normal is the defect, so fail instead
    expect_error(.saemLlObsMask(list(res.mod = c(1L, 1L), opt = list(distribution = 4)), .ix), "res.mod")
    # no distribution at all (an old cfg) must not error
    expect_equal(.saemLlObsMask(list(opt = list()), .ix), rep(FALSE, 4))
  })

  test_that(".saemResEndpointIdx matches a residual parameter to its ix_endpnt endpoint (#904)", {
    # predDf$cond is in ix_endpnt (endpoint) order; a residual parameter's condition
    # is matched positionally against it, not assumed to line up with .ri's row order
    expect_equal(.saemResEndpointIdx(c("cp", "effect", "cp"), c("cp", "effect")), c(1L, 2L, 1L))
    # a condition naming no endpoint fails rather than being silently attributed
    # to the wrong (or first) one
    expect_equal(.saemResEndpointIdx(c("cp", "bogus"), c("cp", "effect")), c(1L, NA_integer_))
  })

  test_that("the sa covariance phase leaves the conditional means as the estimation left them", {
    # the phase appends zero gains after the estimation's; a gain schedule longer
    # than the estimation would keep updating the conditional means into it
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- function(cm) {
      .nlmixr(
        .m,
        nlmixr2data::theo_sd,
        "saem",
        saemControl(print = 0, nBurn = 50, nEm = 50, seed = 7, calcTables = FALSE, covMethod = cm)
      )
    }
    .lin <- .fit("linFim")
    .sa <- .fit("sa")
    expect_identical(.sa$theta, .lin$theta)
    expect_identical(.sa$eta, .lin$eta)
  })

  test_that("a saemFit prints the standard errors of the Ha theta block by name", {
    # tka has no eta: Ha lays its rows out [tcl tv][tka], not in theta order
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .f <- .nlmixr(
      .m,
      nlmixr2data::theo_sd,
      "saem",
      saemControl(print = 0, nBurn = 30, nEm = 30, seed = 7, calcTables = FALSE, covMethod = "r,s")
    )
    expect_identical(.f$covMethod, "Ha")
    .out <- utils::capture.output(.s <- summary(.f$saem))
    expect_true(is.na(.s$se[1]))
    expect_equal(.s$se[2:3], unname(sqrt(diag(.f$cov))[c("tcl", "tv")]), tolerance = 1e-12)
    expect_identical(utils::capture.output(print(.f$saem)), .out)
  })

  test_that(".saemSpliceConditional() makes a conditional covariance marginal (#2307)", {
    .src <- matrix(c(4, 3.9, 3.9, 4), 2, dimnames = list(c("a", "p"), c("a", "p")))
    # the covariance of `a` given `p`, plus a variance row the source does not carry
    .cond <- matrix(c(4 - 3.9^2 / 4, 0.01, 0.01, 1), 2, dimnames = list(c("a", "om.a"), c("a", "om.a")))
    .full <- .saemSpliceConditional(.cond, .src, "p")
    expect_equal(.full[c("a", "p"), c("a", "p")], .src)
    expect_equal(.full["om.a", "om.a"], 1)
    expect_equal(.full["om.a", "p"], 0)
    # conditioning on `p` again gives back the conditional covariance
    .back <- .full[1:2, 1:2] - .full[1:2, 3, drop = FALSE] %*% t(.full[1:2, 3, drop = FALSE]) / .full[3, 3]
    expect_equal(.back, .cond)
    expect_true(all(eigen(.full, only.values = TRUE)$values > 0))
  })

  test_that(".saemSpliceConditional() handles several rows, scales and NA rows (#2307)", {
    .nm <- c("p1", "a", "b", "p2")
    .sd <- c(1e5, 1, 2, 1e-4)
    .cor <- matrix(c(1, 0.9, 0.2, 0.1, 0.9, 1, 0.3, 0.2, 0.2, 0.3, 1, 0.4, 0.1, 0.2, 0.4, 1), 4)
    .src <- .cor * outer(.sd, .sd)
    dimnames(.src) <- list(.nm, .nm)
    .m <- c("p1", "p2")
    .r <- c("b", "a")
    .d <- sqrt(diag(.src[.m, .m]))
    .cond <- .src[.r, .r] -
      (.src[.r, .m] / rep(.d, each = 2)) %*% solve(.cor[c(1, 4), c(1, 4)], t(.src[.r, .m] / rep(.d, each = 2)))
    .full <- .saemSpliceConditional(.cond, .src, .m)
    expect_equal(.full[.nm, .nm], .src, tolerance = 1e-8)
    # the analytic (conditional) block is kept, not replaced by the source's
    .cond2 <- .cond * 2
    .full <- .saemSpliceConditional(.cond2, .src, .m)
    .b <- .src[.r, .m] %*% (solve(.src[.m, .m] / outer(.d, .d)) / outer(.d, .d))
    expect_equal(.full[.r, .r], .cond2 + .b %*% .src[.m, .m] %*% t(.b), tolerance = 1e-8)
    expect_equal(.full[.r, .m], .src[.r, .m], tolerance = 1e-8)
    expect_false(isTRUE(all.equal(.full[.r, .r], .src[.r, .r])))
    # an NA (rank-deficient) source row is a whole NA row (#2326); the rest keep
    # their cross-terms
    .na <- .src
    .na["p2", ] <- .na[, "p2"] <- NA_real_
    .full <- .saemSpliceConditional(.cond, .na, .m)
    expect_true(all(is.finite(.full[c(.r, "p1"), c(.r, "p1")])))
    expect_equal(.full[c(.r, "p1"), "p1"], .src[c(.r, "p1"), "p1"])
    expect_true(all(is.na(.full["p2", ])) && all(is.na(.full[, "p2"])))
    .na <- .src
    .na["a", ] <- .na[, "a"] <- NA_real_
    .full <- .saemSpliceConditional(.cond, .na, .m)
    expect_equal(.full["a", "a"], .cond["a", "a"])
    expect_equal(unname(.full["a", .m]), c(0, 0))
    expect_equal(.full["b", .m], .src["b", .m])
    # a singular block of thetas without an eta falls back to the block splice, with a note
    .sing <- .src
    .sing["p2", ] <- .sing[, "p2"] <- .sing["p1", ] * c(1, 1, 1, 1)
    .sing["p2", "p2"] <- .sing["p1", "p1"]
    expect_warning(
      .full <- .saemSpliceConditional(.cond, .sing, .m),
      "without cross-terms"
    )
    expect_equal(unname(.full["a", .m]), c(0, 0))
  })

  test_that("covMethod='sa'/'fim' keep a confounded phi0 theta's correlation (#2307)", {
    rxode2::rxWithSeed(42, {
      d <- data.frame(ID = rep(1:40, each = 6), TIME = rep(c(.5, 1, 2, 4, 8, 12), 40))
      d$C <- d$TIME * 0.05
      eta <- rep(rxode2::rxnorm(0, 0.3, n = 40), each = 6)
      d$DV <- 0.3 * d$C / (80 + d$C) * exp(eta) * 100 * exp(rxode2::rxnorm(0, 0.1, n = 240))
    })
    mm <- function() {
      ini({ lvm <- log(30); lkm <- log(300); eta.vm ~ 0.1; prop.sd <- 0.1 })
      model({ vm <- exp(lvm + eta.vm); km <- exp(lkm); y <- vm * C / (km + C); y ~ prop(prop.sd) })
    }
    for (.m in c("sa", "fim")) {
      .f <- .nlmixr(mm, d, est = "saem", control = saemControl(print = 0, seed = 1L, covMethod = .m))
      expect_equal(.f$covMethod, .m)
      .r <- cov2cor(.f$cov)
      expect_gt(abs(.r["lvm", "lkm"]), 0.99)
      # the mu-referenced theta's SE is marginal over lkm, not conditional on it
      expect_gt(sqrt(.f$cov["lvm", "lvm"]), 0.5 * sqrt(.f$cov["lkm", "lkm"]))
      expect_true(any(grepl("condition number is large", .f$runInfo)))
      expect_true(any(grepl("highly correlated estimates: lvm/lkm", .f$runInfo)))
      expect_equal(unname(.f$parFixedDf["lvm", "SE"]), sqrt(.f$cov["lvm", "lvm"]))
    }
  })

  test_that(".saemCrossTied() finds thetas tied across the phi0 split (#2326)", {
    .x <- rxode2::rxWithSeed(1, matrix(rxode2::rxnorm(0, 1, n = 200), 50))
    colnames(.x) <- c("a", "p", "k", "b")
    .x[, "p"] <- 2 * .x[, "a"]
    .r <- .saemLinR(.x)
    expect_setequal(.saemCrossTied(.r, c("a", "k"), c("p", "b")), c("a", "p"))
    # a tie within one group is linFim's own (it NAs one of them), not a cross tie
    expect_identical(.saemCrossTied(.r, c("a", "p", "k"), "b"), character(0))
    .ok <- .x
    .ok[, "p"] <- .x[, "a"] + .x[, "b"]
    .r <- .saemLinR(.ok)
    # p = a + b: a mu-referenced and a phi0 theta, so a, p and b are all tied
    expect_setequal(.saemCrossTied(.r, c("a", "k"), c("p", "b")), c("a", "p", "b"))
    expect_identical(.saemCrossTied(NULL, "a", "p"), character(0))
    # a cross tie is found when a group also ties within itself: t1 = t2 = a
    .x3 <- .x
    colnames(.x3) <- c("t1", "t2", "a", "k")
    .x3[, "t2"] <- .x3[, "t1"]
    .x3[, "a"] <- .x3[, "t1"]
    expect_setequal(.saemCrossTied(.saemLinR(.x3), c("a", "k"), c("t1", "t2")), c("t1", "t2", "a"))
    # ... and not when the within-group tie is all there is
    .x3[, "a"] <- .x[, "k"] + 0.5 * .x[, "b"]
    expect_identical(.saemCrossTied(.saemLinR(.x3), c("a", "k"), c("t1", "t2")), character(0))
  })

  test_that(".saemSpliceConditional() keeps identified thetas marginal over a tie (#2326)", {
    .x <- rxode2::rxWithSeed(3, matrix(rxode2::rxnorm(0, 1, n = 200), 50))
    colnames(.x) <- c("t1", "t2", "a", "k")
    .x[, "k"] <- .x[, "k"] + .x[, "t1"]
    # a = t1 + t2: the tie covers one of the two directions of (t1, t2)
    .x[, "a"] <- .x[, "t1"] + .x[, "t2"]
    .ik <- function(.c) solve(crossprod(.x[, .c]))
    .truth <- .ik(c("t1", "t2", "k"))["k", "k"]
    # the analytic covariance is conditional on the thetas without an eta
    .cond <- .ik(c("a", "k"))
    .cond <- rbind(cbind(.cond, 0), c(0, 0, 0.5))
    dimnames(.cond) <- list(c("a", "k", "om.a"), c("a", "k", "om.a"))
    for (.o in list(c("t1", "t2", "a", "k"), c("a", "k", "t1", "t2"))) {
      .src <- .nlmixr2RobustCov(.x[, .o])
      dimnames(.src) <- list(.o, .o)
      attr(.src, "linR") <- .saemLinR(.x[, .o])
      expect_warning(.full <- .saemSpliceConditional(.cond, .src, c("t1", "t2")), "a, t1, t2")
      expect_equal(.full["k", "k"], .truth, tolerance = 1e-8)
      expect_equal(.full["om.a", "om.a"], 0.5)
      expect_true(all(is.na(.full[c("a", "t1", "t2"), ])))
    }
    # a variance row the design does not carry keeps its analytic value: the
    # redundant theta without an eta is held fixed, not the tied theta
    .info <- rbind(cbind(crossprod(.x[, c("a", "k")]), c(3, 0)), c(3, 0, 20))
    .condOm <- solve(.info)
    dimnames(.condOm) <- dimnames(.cond)
    .src <- .nlmixr2RobustCov(.x)
    dimnames(.src) <- list(colnames(.x), colnames(.x))
    attr(.src, "linR") <- .saemLinR(.x)
    expect_warning(.full <- .saemSpliceConditional(.condOm, .src, c("t1", "t2")), "a, t1, t2")
    expect_equal(.full["om.a", "om.a"], .condOm["om.a", "om.a"])
    # a theta without an eta that the design does not move has no SE, and leaves
    # the others marginal over the tie
    .x0 <- cbind(.x, t0 = 0)
    .src <- .nlmixr2RobustCov(.x0)
    dimnames(.src) <- list(colnames(.x0), colnames(.x0))
    attr(.src, "linR") <- .saemLinR(.x0)
    expect_warning(.full <- .saemSpliceConditional(.cond, .src, c("t1", "t2", "t0")), "a, t1, t2")
    expect_equal(.full["k", "k"], .truth, tolerance = 1e-8)
    expect_true(all(is.na(.full["t0", ])))
  })

  test_that(".covJacobian() keeps an NA row to itself (#2326)", {
    .nm <- c("a", "k", "s")
    .cov <- matrix(c(NA, NA, NA, NA, 1, 0.1, NA, 0.1, 2), 3, dimnames = list(.nm, .nm))
    .j <- diag(c(2, 3, 1))
    .c <- .covJacobian(.cov, .j, .nm)
    expect_true(all(is.na(.c["a", ])) && all(is.na(.c[, "a"])))
    expect_equal(.c[c("k", "s"), c("k", "s")], matrix(c(9, 0.3, 0.3, 2), 2), ignore_attr = TRUE)
  })

  test_that("splices and installs keep unidentified rows whole NA rows (#2326)", {
    .nm <- c("a", "k")
    .cov <- matrix(c(NA, NA, NA, 1), 2, dimnames = list(.nm, .nm))
    .src <- matrix(2, 1, 1, dimnames = list("s", "s"))
    .full <- .saemSpliceBlock(.cov, .src, "s")
    expect_true(all(is.na(.full["a", ])) && all(is.na(.full[, "a"])))
    expect_equal(.full[c("k", "s"), c("k", "s")], diag(c(1, 2)), ignore_attr = TRUE)
    .g <- .covGuardPartial(.full)
    expect_true(.g$ok)
    expect_true(all(is.na(.g$cov["a", ])))
    expect_false(.covGuard(.full)$ok)
    .bad <- .full
    .bad["a", "k"] <- .bad["k", "a"] <- 0
    expect_false(.covGuardPartial(.bad)$ok)
  })

  test_that(".saemSpliceConditional() gives tied thetas whole NA rows (#2326)", {
    .nm <- c("a", "p", "k")
    .src <- matrix(c(2, 0, 0.1, 0, 3, 0.2, 0.1, 0.2, 1), 3, dimnames = list(.nm, .nm))
    .cond <- .src[c("a", "k"), c("a", "k")]
    .x <- rxode2::rxWithSeed(2, matrix(rxode2::rxnorm(0, 1, n = 60), 20))
    .x[, 2] <- .x[, 1]
    colnames(.x) <- .nm
    attr(.src, "linR") <- .saemLinR(.x)
    expect_warning(
      .full <- .saemSpliceConditional(.cond, .src, "p"),
      "no SE for thetas tied to one without an eta: a, p"
    )
    expect_true(all(is.na(.full[c("a", "p"), ])))
    expect_true(all(is.na(.full[, c("a", "p")])))
    expect_gt(.full["k", "k"], 0)
    # a linFim NA row without a tie is block-spliced as a whole NA row
    .na <- .src
    attr(.na, "linR") <- NULL
    .na["p", ] <- .na[, "p"] <- NA_real_
    .full <- .saemSpliceConditional(.cond, .na, "p")
    expect_true(all(is.na(.full["p", ])))
    expect_true(all(is.na(.full[, "p"])))
    expect_equal(.full[c("a", "k"), c("a", "k")], .cond)
  })

  test_that("covMethod='sa'/'fim' give no SE to a theta tied with a phi0 theta (#2326)", {
    rxode2::rxWithSeed(42, {
      d <- data.frame(ID = rep(1:40, each = 6), TIME = rep(c(.5, 1, 2, 4, 8, 12), 40))
      d$XX <- d$TIME
      eta <- rep(rxode2::rxnorm(0, 1, n = 40), each = 6)
      d$DV <- 10 + 2 * d$TIME + eta + rxode2::rxnorm(0, 0.5, n = 240)
    })
    # linear in phi, so the finite-difference columns of a and tsh tie to rounding
    # and linFim pivots one of them out; the ini() order picks which
    m1 <- function() {
      ini({ a <- 3; tsh <- 4; tk <- 1; eta.a ~ 1; add.sd <- 0.5 })
      model({ ap <- a + eta.a; y <- ap + tsh + tk * XX; y ~ add(add.sd) })
    }
    m2 <- function() {
      ini({ tsh <- 4; a <- 3; tk <- 1; eta.a ~ 1; add.sd <- 0.5 })
      model({ ap <- a + eta.a; y <- tsh + ap + tk * XX; y ~ add(add.sd) })
    }
    # a tie within the thetas without an eta as well, and a combined residual
    # (spliced from linFim's variance block)
    m3 <- function() {
      ini({ t1 <- 2; t2 <- 2; a <- 3; tk <- 1; eta.a ~ 1; add.sd <- 0.5; prop.sd <- 0.01 })
      model({ ap <- a + eta.a; y <- ap + t1 + t2 + tk * XX; y ~ add(add.sd) + prop(prop.sd) })
    }
    # a correlated Omega (the whole variance block from linFim)
    m4 <- function() {
      ini({ tsh <- 4; a <- 3; tk <- 1; eta.a + eta.k ~ c(1, 0.01, 0.1); add.sd <- 0.5 })
      model({ ap <- a + eta.a; k <- tk + eta.k; y <- tsh + ap + k * XX; y ~ add(add.sd) })
    }
    .chk <- function(.mod, .m, .tied, .res) {
      .f <- .nlmixr(.mod, d, est = "saem", control = saemControl(print = 0, seed = 1L, covMethod = .m))
      expect_equal(.f$covMethod, .m)
      expect_true(is.matrix(.f$cov))
      expect_true(all(is.na(.f$cov[.tied, ])) && all(is.na(.f$cov[, .tied])))
      expect_true(all(is.na(.f$parFixedDf[.tied, "SE"])))
      expect_equal(unname(.f$parFixedDf["tk", "SE"]), sqrt(.f$cov["tk", "tk"]))
      # the full covariance is installed, with its variance rows
      expect_true(all(c("om.eta.a", .res) %in% rownames(.f$cov)))
      expect_true(all(is.finite(.f$parFixedDf[.res, "SE"])))
      expect_false(any(grepl("is not finite", .f$runInfo)))
      .note <- paste0("no SE for thetas tied to one without an eta: ", paste(sort(.tied), collapse = ", "))
      expect_true(any(grepl(.note, .f$runInfo, fixed = TRUE)))
    }
    for (.mod in list(m1, m2)) {
      for (.m in c("sa", "fim")) {
        .chk(.mod, .m, c("a", "tsh"), "add.sd")
      }
    }
    .chk(m3, "sa", c("a", "t1", "t2"), c("add.sd", "prop.sd"))
    .chk(m4, "sa", c("a", "tsh"), "add.sd")
    # a bounded theta: the Jacobian keeps the NA rows to themselves
    m5 <- function() {
      ini({ tsh <- 4; a <- 3; tk <- c(0, 1, 5); eta.a ~ 1; add.sd <- 0.5 })
      model({ ap <- a + eta.a; y <- tsh + ap + tk * XX; y ~ add(add.sd) })
    }
    .chk(m5, "sa", c("a", "tsh"), "add.sd")
    # linFim's own full covariance keeps the row it pivoted out a whole NA row
    .f <- .nlmixr(m2, d, est = "saem", control = saemControl(print = 0, seed = 1L, covMethod = "linFim"))
    expect_equal(.f$covMethod, "linFim")
    expect_true("add.sd" %in% rownames(.f$cov))
    expect_true(all(is.na(.f$cov["a", ])) && all(is.na(.f$cov[, "a"])))
    expect_true(is.finite(.f$parFixedDf["add.sd", "SE"]))
    expect_false(any(grepl("is not finite", .f$runInfo)))
    # a simulation draws no parameter uncertainty from a covariance with NA rows
    expect_warning(expect_null(.simThetaMat(.f$cov)), "no parameter uncertainty simulated")
    expect_identical(.simThetaMat(.f$cov["tk", "tk", drop = FALSE]), .f$cov["tk", "tk", drop = FALSE])
    expect_warning(.s <- rxode2::rxSolve(.f, nStud = 2), "no parameter uncertainty simulated")
    expect_true(nrow(.s) > 0)
    # and setCov() installs the sa covariance with its NA rows
    suppressWarnings(setCov(.f, "sa"))
    expect_equal(.f$covMethod, "sa")
    expect_true(all(is.na(.f$cov[c("a", "tsh"), ])))
    expect_true(is.finite(.f$cov["tk", "tk"]))
  })
})
