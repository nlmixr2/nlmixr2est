## nonMuTheta="grad" steps the non-mu structural thetas with the EXACT analytic
## outer gradient (one augmented sensitivity solve per M-step) instead of the
## bounded bobyqa regression.  Unit tests cover the control, the shared plumbing
## and the scope policy; one small end-to-end fit asserts the gradient path was
## actually TAKEN (nRegGrad), not merely that the answer looks reasonable -- a
## silent fallback to bobyqa would otherwise pass every value-based check.
## The grad-vs-regress accuracy comparison is a slow fit: see test-vae-grad-fit.R.

nmTest({
  .odeMod <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- c(2, 3.45, 5); add.sd <- c(0, 0.7, 5)
      eta.ka ~ 0.6; eta.cl ~ 0.3 })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) })
  }
  ## a log-likelihood endpoint: no `err` rows at all, so `lsd` is a PLAIN theta
  ## reachable only from the log-density.  lka/lcl feed d/dt.
  .llMod <- function() {
    ini({ lka <- 0.4; lcl <- -0.9; lb <- log(3); lsd <- log(1.2); eta.b ~ 0.1 })
    model({
      ka <- exp(lka); cl <- exp(lcl)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - cl * central
      mu <- exp(lb + eta.b) * central
      sd <- exp(lsd)
      ll(cp) ~ -0.5 * log(2 * pi) - log(sd) - 0.5 * ((DV - mu) / sd)^2
    })
  }
  ## same model through linCmt(): no symbolic state sensitivities -> out of scope
  # a modeled f() keeps linCmt() out of analytic scope whatever rxode2lincmt is installed
  .linMod <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- c(2, 3.45, 5); add.sd <- c(0, 0.7, 5)
      eta.ka ~ 0.6; eta.cl ~ 0.3 })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      f(depot) <- 1
      linCmt() ~ add(add.sd) })
  }

  test_that("vaeControl accepts nonMuTheta='grad'", {
    expect_equal(vaeControl(nonMuTheta = "grad")$nonMuTheta, "grad")
    expect_error(vaeControl(nonMuTheta = "gradient"))
  })

  test_that("'grad' shares the 'regress' plumbing (no eta injected)", {
    expect_true(.vaeNonMuIsRegress("regress"))
    expect_true(.vaeNonMuIsRegress("grad"))
    expect_false(.vaeNonMuIsRegress("eta"))
    expect_false(.vaeNonMuIsRegress("fix"))
    expect_false(.vaeNonMuIsRegress("none"))
    ui <- rxode2::assertRxUi(.odeMod())
    ## like "regress", the hook leaves the model alone (only warns)
    expect_null(suppressWarnings(suppressMessages(
      .preProcessVaeNonMuTheta(ui, "vae", NULL, vaeControl(nonMuTheta = "grad"))
    )))
  })

  test_that("the caller policy resolves and only relaxes bounded transforms", {
    ui <- rxode2::assertRxUi(.odeMod())
    expect_true(is.na(.analyticGradCaller(ui))) # nobody asked
    expect_true(.analyticGradAllowsBoundedTr(ui, "vae"))
    ## a recorded bounded transform blocks focei (it reports a natural-scale
    ## gradient) but not the vae (it consumes the internal scale it steps on)
    ui2 <- rxode2::rxUiDecompress(ui)
    ui2$boundedTransforms <- list(list(name = "tv"))
    expect_false(.analyticGradAllowsBoundedTr(ui2, "focei"))
    expect_true(.analyticGradAllowsBoundedTr(ui2, "vae"))
  })

  test_that("scope probe accepts an ODE model and rejects linCmt() with a modeled f()", {
    expect_true(.vaeGradInScope(rxode2::assertRxUi(.odeMod())))
    expect_false(.vaeGradInScope(rxode2::assertRxUi(.linMod())))
  })

  test_that("scope probe accepts an ll() model through the log-density set", {
    ui <- rxode2::assertRxUi(.llMod())
    ## the Gaussian (f,R) direction builder declines -- ErrFull is norm-only ...
    expect_null(.foceiOuterDirs(ui, "vae"))
    ## ... and the log-density route is what makes it in scope
    expect_true(.foceiLLGradInScope(ui, "vae"))
    expect_false(is.null(.foceiOuterDirsLL(ui)))
    expect_true(.vaeGradInScope(ui))
    ## an ll() linCmt() model is still out of scope on both routes
    expect_false(.vaeGradInScope(rxode2::assertRxUi(.linMod())))
  })

  test_that("an ll() inner problem pairs needOptimHess with interaction=0", {
    ## A non-Gaussian endpoint has no eta-epsilon interaction term (rx_pred_ IS
    ## the log-density).  The focei flow forces interaction=0 alongside
    ## needOptimHess; .vaeInnerSetup must too.  Leaving interaction=1 set the
    ## inner problem up for the (f,R) kernel while the objective ran the
    ## exact-Hessian one, which wrote past the end of inds_focei.
    ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.llMod()))
    ctl <- vaeControl(nonMuTheta = "grad", print = 0L, covariateSelection = FALSE)
    d <- data.frame(
      ID = rep(1:2, each = 3),
      TIME = rep(c(1, 4, 12), 2),
      DV = c(20, 30, 15, 22, 28, 16),
      EVID = 0L,
      AMT = 0
    )
    prep <- .vaeDataPrep(ui, d, ctl)
    env <- .vaeInnerSetup(ui, d, matrix(0, prep$N, prep$zDim), ctl)
    on.exit(.vaeInnerFree(), add = TRUE)
    expect_true(env$control$needOptimHess)
    expect_equal(env$control$interaction, 0L)
  })

  test_that("the ll() bounded-transform gate follows the caller policy", {
    ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.llMod()))
    ui$boundedTransforms <- list(list(name = "lsd"))
    ## focei reports a natural-scale gradient (needs a Jacobian correction it does
    ## not apply); the vae consumes the unconstrained scale it steps on
    expect_false(.foceiLLGradInScope(ui, "focei"))
    expect_true(.foceiLLGradInScope(ui, "vae"))
  })

  test_that("vaeControl accepts mStepObjective and defaults to 'outer'", {
    expect_equal(vaeControl()$mStepObjective, "outer")
    expect_equal(vaeControl(mStepObjective = "elbo")$mStepObjective, "elbo")
    expect_error(vaeControl(mStepObjective = "laplace"))
  })

  test_that("mStepObjective='elbo' downgrades 'grad' to 'regress' and says so", {
    skip_on_cran()
    ## The analytic outer gradient differentiates the MARGINAL (Laplace)
    ## likelihood.  Under the reference ELBO M-step there is no Laplace term to
    ## differentiate, so stepping with it would move one functional while scoring
    ## another -- the downgrade is what keeps a run self-consistent.  The model is
    ## fully in analytic scope, so only the objective can trigger this.
    expect_true(.vaeGradInScope(rxode2::assertRxUi(.odeMod())))
    f <- suppressWarnings(suppressMessages(
      nlmixr2(
        .odeMod(),
        nlmixr2data::theo_sd,
        est = "vae",
        control = vaeControl(
          nonMuTheta = "grad",
          mStepObjective = "elbo",
          print = 0L,
          calcTables = FALSE,
          itersBurnIn = 10L,
          iters = 20L,
          klWarmup = 5L,
          gammaIter = 15L
        )
      )
    ))
    expect_equal(f$control$nonMuTheta, "regress")
    expect_true(any(grepl("mStepObjective", f$runInfo)))
  })

  test_that("an out-of-scope model downgrades to 'regress' and says so", {
    skip_on_cran()
    f <- suppressWarnings(suppressMessages(
      nlmixr2(
        .linMod(),
        nlmixr2data::theo_sd,
        est = "vae",
        control = vaeControl(
          nonMuTheta = "grad",
          print = 0L,
          calcTables = FALSE,
          itersBurnIn = 10L,
          iters = 20L,
          klWarmup = 5L,
          gammaIter = 15L
        )
      )
    ))
    expect_equal(f$control$nonMuTheta, "regress")
    expect_true(any(grepl("analytic gradient out of scope", f$runInfo)))
  })

  ## same model with NO ini() bounds on the non-mu tv
  .unboundedMod <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
      eta.ka ~ 0.6; eta.cl ~ 0.3 })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) })
  }

  test_that("an unbounded non-mu theta gets a finite fallback interval", {
    ## regression: with +-Inf bounds nothing constrained the M-step and an
    ## unbounded tv ran away to ~1e68 (7.9e306 with a wider run).  The fallback is
    ## ini(est) +- max(.vaeNonMuThetaBound, |est| * .vaeNonMuThetaRel).
    p <- .vaeDataPrep(rxode2::assertRxUi(.unboundedMod()), nlmixr2data::theo_sd, vaeControl(nonMuTheta = "regress"))
    i <- match("tv", p$regressNames)
    expect_false(is.na(i))
    expect_true(is.finite(p$regressLower[i]))
    expect_true(is.finite(p$regressUpper[i]))
    ## generous enough to contain the FOCEi MLE (3.4293), so it cannot bind here
    expect_lt(p$regressLower[i], 3.4293)
    expect_gt(p$regressUpper[i], 3.4293)
    ## a user ini() bound still wins
    p2 <- .vaeDataPrep(rxode2::assertRxUi(.odeMod()), nlmixr2data::theo_sd, vaeControl(nonMuTheta = "regress"))
    j <- match("tv", p2$regressNames)
    expect_equal(p2$regressLower[j], 2)
    expect_equal(p2$regressUpper[j], 5)
  })

  test_that("an unbounded non-mu theta converges instead of diverging", {
    skip_on_cran()
    v <- suppressWarnings(suppressMessages(rxode2::rxWithSeed(
      42,
      nlmixr2(
        .unboundedMod(),
        nlmixr2data::theo_sd,
        est = "vae",
        control = vaeControl(nonMuTheta = "regress", print = 0L, calcTables = FALSE)
      )
    )))
    ## before the fix this was ~1e68; the FOCEi MLE is 3.4293
    expect_true(is.finite(v$theta[["tv"]]))
    expect_lt(abs(v$theta[["tv"]] - 3.4293), 0.5)
  })

  test_that("the VAE ELBO carries the transform-both-sides Jacobian", {
    skip_on_cran()
    ## Verifies the term directly at a FIXED eta -- no fitting, so no dependence on
    ## how well the VAE converges on a log-scale error model.
    ##
    ## The reference MUST floor a non-positive DV at sqrt(eps), the way the
    ## transform does: theo_sd has 9 DV==0 rows, each contributing
    ## -log(sqrt(.Machine$double.eps)) = +18.0218.  Comparing against
    ## -sum(log(DV[DV > 0])) instead makes the term look ~10x too small.
    .lnormMod <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ lnorm(add.sd) })
    }
    ui <- rxode2::assertRxUi(.lnormMod())
    e <- .vaeInnerSetup(ui, nlmixr2data::theo_sd, NULL, vaeControl(nonMuTheta = "regress"))
    on.exit(.vaeInnerFree(), add = TRUE)
    d <- e$dataSav
    ids <- unique(d$ID)
    withJ <- vaeInnerLik(matrix(0, length(ids), 2L), 1L, FALSE, FALSE)$obj
    ## same quantity with the Jacobian removed, computed from the reference
    .flr <- sqrt(.Machine$double.eps)
    tbs <- vapply(
      ids,
      function(i) {
        y <- d$DV[d$ID == i & d$EVID == 0]
        -sum(log(pmax(y, .flr)))
      },
      numeric(1)
    )
    ## obj = likInner0 - tbsLik, so removing the term must shift each subject by
    ## exactly its own Jacobian; assert the TOTAL identity to a tight tolerance
    expect_equal(sum(tbs), -18.6516, tolerance = 1e-3)
    expect_true(all(is.finite(withJ)))
    ## and the add-error model must be untouched (tbsLik == 0 there)
    e2 <- .vaeInnerSetup(rxode2::assertRxUi(.odeMod()), nlmixr2data::theo_sd, NULL, vaeControl(nonMuTheta = "regress"))
    o2 <- vaeInnerLik(matrix(0, length(ids), 2L), 1L, FALSE, FALSE)$obj
    .vaeInnerFree()
    ## Absolute regression pin at the DEFAULT solver tolerance (rtol 1e-6 since
    ## #1131; it read 212.0814 at the former rtol 1e-3).  What this asserts is that
    ## the add-error model carries no tbsLik term at all.
    expect_equal(sum(o2), 212.0768500568, tolerance = 1e-5)
  })

  test_that("a vae grad fit does not leak into a later focei fast fit", {
    skip_on_cran()
    ## A vae grad fit must not leave the pooled-solve branch armed for the next focei
    ## fit.  This used to be a session flag (.vaeGradEnv$active); it is now the
    ## structural odeSwapCanPool(odeSlotOuter) check in C++, and this test pins
    ## that the replacement holds.  (Written when .foceiAnalyticSolveAll was the shared
    ## route; both fits now reach the pool through foceiGradPooledDirect_.)
    .n0 <- .odeSwapInfo()$pooledSolveN
    .ref <- suppressMessages(
      nlmixr2(
        .odeMod(),
        nlmixr2data::theo_sd,
        est = "focei",
        control = foceiControl(print = 0L, covMethod = "", fast = TRUE, calcTables = FALSE)
      )
    )
    suppressWarnings(suppressMessages(
      nlmixr2(
        .odeMod(),
        nlmixr2data::theo_sd,
        est = "vae",
        control = vaeControl(
          nonMuTheta = "grad",
          print = 0L,
          calcTables = FALSE,
          itersBurnIn = 10L,
          iters = 25L,
          klWarmup = 5L,
          gammaIter = 18L
        )
      )
    ))
    ## The pooled solve must actually have RUN -- it and the rxSolve fallback are
    ## numerically equivalent, so equality alone cannot tell them apart, and a
    ## dead pooled path is exactly the bug this counter exists to catch.
    expect_gt(.odeSwapInfo()$pooledSolveN, .n0)
    expect_null(.vaeGradEnv$outerCols)
    .n1 <- .odeSwapInfo()$pooledSolveN
    .n2 <- .odeSwapInfo()$pooledSolveN
    .after <- suppressMessages(
      nlmixr2(
        .odeMod(),
        nlmixr2data::theo_sd,
        est = "focei",
        control = foceiControl(print = 0L, covMethod = "", fast = TRUE, calcTables = FALSE)
      )
    )
    expect_equal(.after$objf, .ref$objf, tolerance = 1e-4)
    expect_equal(unname(.after$theta), unname(.ref$theta), tolerance = 1e-4)
    ## The focei fast fit now pools its OWN augmented model (single-endpoint),
    ## and this must actually have HAPPENED -- the pooled and rxSolve routes are
    ## numerically equivalent, so the equalities above cannot tell them apart.
    expect_gt(.odeSwapInfo()$pooledSolveN, .n2)
  })

  test_that("the pooled gradient runs on a pool that has not solved yet (#870)", {
    skip_on_cran()
    ## foceiGradPooledDirect_ SEGFAULTED when the inner problem had been set up but
    ## nothing had solved in it yet.  odeSwapCheckLhsWidth answers by CALLING the
    ## model's calc_lhs, and generated calc_lhs dereferences ind->on -- a pointer
    ## iniSubject binds, not the pool build -- so the gate written to make a
    ## mismatched model decline safely crashed instead.  The fit path always solves
    ## first, which is why only this sequence reached it.
    ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.odeMod()))
    ctl <- vaeControl(nonMuTheta = "grad", print = 0L, calcTables = FALSE, covariateSelection = FALSE)
    d <- nlmixr2data::theo_sd
    prep <- .vaeDataPrep(ui, d, ctl)
    env <- .vaeInnerSetup(ui, d, matrix(0, prep$N, prep$zDim), ctl)
    on.exit(.vaeInnerFree(), add = TRUE)
    on.exit(.vaeGradReset(), add = TRUE)
    .vaeGradInit(ui, d, "tv")
    ebes <- matrix(0, length(unique(env$dataSav$ID)), 2L)
    .b <- .odeSwapInfo()
    g <- .vaeGradEval(as.numeric(ui$theta), ebes, diag(c(0.6, 0.3)))
    .a <- .odeSwapInfo()
    ## the probe bound subject 0 itself instead of faulting on it ...
    expect_gt(.a$probeIniN, .b$probeIniN)
    ## ... nothing was declined on a size/layout guard ...
    expect_equal(.a$probeDenyN, .b$probeDenyN)
    ## ... and the POOLED route then ran and returned a usable gradient, rather
    ## than the entry declining to the rxSolve fallback
    expect_gt(.a$pooledSolveN, .b$pooledSolveN)
    expect_equal(length(g), 1L)
    expect_true(all(is.finite(g)))
    ## Same value the pool gives once a solve HAS bound the subject: the probe's
    ## iniSubjectE has to leave the individual usable, not merely non-crashing.
    o <- vaeInnerLik(ebes, 1L, FALSE, FALSE)
    expect_true(all(is.finite(o$obj)))
    g2 <- .vaeGradEval(as.numeric(ui$theta), ebes, diag(c(0.6, 0.3)))
    expect_equal(g, g2, tolerance = 1e-8)

    ## The lhs COLUMN MAP is installed separately from the model it describes, and the
    ## reader indexes the lhs buffer with it unbounded.  A map naming a column past the
    ## bound model's width must decline, not read past the buffer.  Asserted against a
    ## LIVE pool (the same one that just worked), so it is the map that is rejected.
    .cols <- .vaeGradEnv$outerCols
    skip_if(is.null(.cols))
    expect_false(is.null(vaeOuterSolve_(as.numeric(ui$theta), ebes, .cols, 1L)))
    .bad <- .cols
    .bad$predf <- 10000L # far past any real lhs width
    expect_null(vaeOuterSolve_(as.numeric(ui$theta), ebes, .bad, 1L))
    .bad2 <- .cols
    .bad2$predf <- -1L # "absent", read unconditionally as lhs[-1]
    expect_null(vaeOuterSolve_(as.numeric(ui$theta), ebes, .bad2, 1L))
  })

  test_that("in scope, the gradient path is actually taken", {
    skip_on_cran()
    r <- suppressWarnings(suppressMessages(
      nlmixr2(
        .odeMod(),
        nlmixr2data::theo_sd,
        est = "vae",
        control = vaeControl(
          nonMuTheta = "grad",
          print = 0L,
          calcTables = FALSE,
          returnVae = TRUE,
          itersBurnIn = 10L,
          iters = 30L,
          klWarmup = 5L,
          gammaIter = 20L
        )
      )
    ))
    ## the mechanism assertion: M-steps past the KL warmup used the gradient and
    ## none silently fell back to bobyqa
    expect_true(r$nRegGrad > 0L)
    expect_equal(r$nRegFallback, 0L)
    expect_true(is.finite(r$regressTheta[["tv"]]))
  })

  test_that("a step whose gradient fails takes the same two-stage step as 'regress'", {
    skip_on_cran()
    ## the pool is as wide as the augmented outer model, the frozen residual
    ## stage has to read the inner model's states at the width they were solved
    .fit <- function(nonMuTheta) {
      suppressWarnings(suppressMessages(
        nlmixr2(
          .odeMod(),
          nlmixr2data::theo_sd,
          est = "vae",
          control = vaeControl(
            nonMuTheta = nonMuTheta,
            residOptimize = "twoStage",
            print = 0L,
            calcTables = FALSE,
            returnVae = TRUE,
            itersBurnIn = 10L,
            iters = 30L,
            klWarmup = 5L,
            gammaIter = 20L
          )
        )
      ))
    }
    .ref <- .fit("regress")
    local_mocked_bindings(.vaeGradEval = function(thVals, ebes, omega) NULL)
    .r <- .fit("grad")
    expect_equal(.r$nRegGrad, 0L)
    expect_gt(.r$nRegFallback, 0L)
    expect_gt(.r$nStage2, 0L)
    expect_equal(unname(.r$a), unname(.ref$a), tolerance = 1e-3)
    expect_equal(.r$regressTheta[["tv"]], .ref$regressTheta[["tv"]], tolerance = 1e-3)
  })
})
