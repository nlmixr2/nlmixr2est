.newuoa <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
  # The outer optimizer for foceiControl(outerOpt = "newuoa"), so a
  # foceiControl() list's maxOuterIterations becomes maxfun here, as in
  # .uobyqa() and .bobyqa().  RcppTrust::newuoa() is a thread-safe port of
  # minqa::newuoa() with the same arguments, control list and result.
  .ctl <- .controlMaxfun(control)
  if (is.null(.ctl$npt)) {
    .ctl$npt <- length(par) * 2 + 1
  }
  if (is.null(.ctl$rhobeg)) {
    .ctl$rhobeg <- 0.2
  }
  if (is.null(.ctl$rhoend)) {
    .ctl$rhoend <- 1e-4
  }
  .ctl$iprint <- 0L
  .ctl <- .ctl[names(.ctl) %in% c("npt", "rhobeg", "rhoend", "iprint", "maxfun")]
  .ret <- try(RcppTrust::newuoa(par, fn, control = .ctl))
  if (inherits(.ret, "try-error")) {
    .ret <- list()
    .ret$x <- rep(NA_real_, length(.ret$par))
    .ret$message <- "try-error"
    .ret$convergence <- -42L
    .ret$value <- NA_real_
    return(.ret)
  }
  .ret$x <- .ret$par
  .ret$message <- .ret$msg
  .ret$convergence <- .ret$ierr
  .ret$value <- .ret$fval
  return(.ret)
}
.saemCheckCfg <- function(cfg) {
  checkmate::assertIntegerish(cfg$itmax, lower = 1, len = 1, .var.name = "saem.cfg$itmax")
  checkmate::assertNumeric(cfg$tol, lower = 0, len = 1, .var.name = "saem.cfg$tol")
  # currently supports 1=nealder meade and 2=newoua
  checkmate::assertIntegerish(cfg$type, lower = 1, upper = 2, len = 1, .var.name = "saem.cfg$type")
  checkmate::assertNumeric(cfg$lambdaRange, lower = 0, len = 1, .var.name = "saem.cfg$lambdaRange")
  checkmate::assertIntegerish(cfg$maxOdeRecalc, lower = 0, len = 1, .var.name = "saem.cfg$maxOdeRecalc")
  checkmate::assertNumeric(cfg$odeRecalcFactor, lower = 0, len = 1, .var.name = "saem.cfg$odeRecalcFactor")
  # nmc number of mc interations
  checkmate::assertIntegerish(cfg$nmc, lower = 0, len = 1, .var.name = "saem.cfg$nmc")
  # nu is the number of selection for each probability type.
  checkmate::assertIntegerish(cfg$nu, lower = 0, len = 3, .var.name = "saem.cfg$nu")
  # Overall number of iterations
  checkmate::assertIntegerish(cfg$niter, lower = 0, len = 1, .var.name = "saem.cfg$niter")
  # Number of iterations where the correlation is ignored
  checkmate::assertIntegerish(cfg$nb_correl, lower = 0, len = 1, .var.name = "saem.cfg$nb_correl")
  # Number of iteractionons for phi0
  checkmate::assertIntegerish(cfg$niter_phi0, lower = 0, len = 1, .var.name = "saem.cfg$niter_phi0")
  checkmate::assertNumeric(cfg$coef_phi0, lower = 0, len = 1, .var.name = "saem.cfg$coef_phi0")
  # Coefficient for SA step and number of SA iterations
  checkmate::assertIntegerish(cfg$nb_sa, lower = 0, len = 1, .var.name = "saem.cfg$nb_sa")
  checkmate::assertNumeric(cfg$coef_sa, lower = 0, len = 1, .var.name = "saem.cfg$coef_sa")
  #
  checkmate::assertNumeric(cfg$rmcmc, lower = 0, len = 1, .var.name = "saem.cfg$rmcmc")
  # Number of parameters with thetas and etas (nphi1) and simply thetas (nphi0)
  checkmate::assertIntegerish(cfg$nphi1, lower = 0, .var.name = "saem.cfg$nphi1")
  checkmate::assertIntegerish(cfg$nphi0, lower = 0, .var.name = "saem.cfg$nphi0")
  .nphi1 <- cfg$nphi1
  .nphi0 <- cfg$nphi0
  .nphi <- .nphi0 + .nphi1
  # minimum value of a parameter
  checkmate::assertNumeric(cfg$minv, lower = 0, len = .nphi, .var.name = "saem.cfg$minv")
  # N is the number of IDs
  checkmate::assertIntegerish(cfg$N, lower = 0, len = 1, .var.name = "saem.cfg$N")
  # Total number of items in the dataset
  checkmate::assertIntegerish(cfg$ntotal, lower = 0, len = 1, .var.name = "saem.cfg$ntotal")
  .ntotal <- cfg$ntotal
  # observed
  checkmate::assertNumeric(cfg$y, len = .ntotal, .var.name = "saem.cfg$y")

  # event table matrix
  checkmate::assertMatrix(cfg$evt, mode = "numeric", .var.name = "saem.cfg$evt")
  # phi matrix
  checkmate::assertMatrix(cfg$phiM, mode = "numeric", ncols = .nphi, .var.name = "saem.cfg$phiM")

  checkmate::assertIntegerish(cfg$mlen, lower = 1, len = 1, .var.name = "saem.cfg$mlen")

  # maximum number of measurments for an indiviaul

  checkmate::assertIntegerish(cfg$indio, min.len = 1, .var.name = "saem.cfg$indio")

  # covstruct and Mcovariables
  checkmate::assertMatrix(cfg$covstruct1, mode = "numeric", .var.name = "saem.cfg$covstruct1")
  checkmate::assertMatrix(cfg$Mcovariables, mode = "numeric", .var.name = "saem.cfg$Mcovariables")

  # indicator colum for phi1 and phi0
  checkmate::assertIntegerish(cfg$i1, .var.name = "saem.cfg$i1")

  checkmate::assertMatrix(cfg$Gamma2_phi1, mode = "numeric", .var.name = "saem.cfg$Gamma2_phi1")
  checkmate::assertMatrix(cfg$Gamma2_phi1fixedIx, mode = "integerish", .var.name = "saem.cfg$Gamma2_phi1fixedIx")

  .Gamma2_phi1fixed <- cfg$Gamma2_phi1fixed
  # phi1fixed indicator
  checkmate::assertIntegerish(
    cfg$Gamma2_phi1fixed,
    lower = 0,
    upper = 1,
    len = 1,
    .var.name = "saem.cfg$Gamma2_phi1fixed"
  )
  if (.Gamma2_phi1fixed == 1) {
    checkmate::assertMatrix(cfg$Gamma2_phi1fixedValues, mode = "numeric", .var.name = "saem.cfg$Gamma2_phi1fixedValues")
  }
  checkmate::assertMatrix(cfg$mprior_phi1, mode = "numeric", .var.name = "saem.cfg$mprior_phi1")

  checkmate::assertMatrix(cfg$COV1, mode = "numeric", .var.name = "saem.cfg$COV1")
  checkmate::assertMatrix(cfg$LCOV1, mode = "numeric", .var.name = "saem.cfg$LCOV1")
  checkmate::assertMatrix(cfg$COV21, mode = "numeric", .var.name = "saem.cfg$COV21")
  checkmate::assertMatrix(cfg$MCOV1, mode = "numeric", .var.name = "saem.cfg$MCOV1")

  checkmate::assertIntegerish(cfg$jcov1, .var.name = "saem.cfg$jcov1")
  checkmate::assertIntegerish(cfg$ind_cov1, .var.name = "saem.cfg$ind_cov1")

  checkmate::assertMatrix(cfg$statphi11, mode = "numeric", .var.name = "cfg$statphi11")
  checkmate::assertMatrix(cfg$statphi12, mode = "numeric", .var.name = "cfg$statphi12")
  if (.nphi0 > 0) {
    checkmate::assertIntegerish(cfg$i0, .var.name = "saem.cfg$i0")
    checkmate::assertMatrix(cfg$Gamma2_phi0, mode = "numeric", .var.name = "saem.cfg$Gamma2_phi0")
    checkmate::assertMatrix(cfg$mprior_phi0, mode = "numeric", .var.name = "saem.cfg$mprior_phi0")
    checkmate::assertMatrix(cfg$COV0, mode = "numeric", .var.name = "saem.cfg$COV0")
    checkmate::assertMatrix(cfg$LCOV0, mode = "numeric", .var.name = "saem.cfg$LCOV0")
    checkmate::assertMatrix(cfg$COV20, mode = "numeric", .var.name = "saem.cfg$COV20")
    checkmate::assertMatrix(cfg$MCOV0, mode = "numeric", .var.name = "saem.cfg$MCOV0")
    checkmate::assertIntegerish(cfg$jcov0, .var.name = "saem.cfg$jcov0")
    checkmate::assertIntegerish(cfg$ind_cov0, .var.name = "saem.cfg$ind_cov0")
    checkmate::assertMatrix(cfg$statphi01, mode = "numeric", .var.name = "cfg$statphi01")
    checkmate::assertMatrix(cfg$statphi02, mode = "numeric", .var.name = "cfg$statphi02")
  }

  checkmate::assertIntegerish(cfg$nlambda1, len = 1, .var.name = "saem.cfg$nlambda1")
  checkmate::assertIntegerish(cfg$nlambda0, len = 1, .var.name = "saem.cfg$nlambda0")
  checkmate::assertIntegerish(cfg$ilambda1, .var.name = "saem.cfg$ilambda1")
  checkmate::assertIntegerish(cfg$ilambda0, .var.name = "saem.cfg$ilambda0")

  checkmate::assertIntegerish(cfg$nendpnt, len = 1, .var.name = "saem.cfg$nendpnt")
  .nendpnt <- cfg$nendpnt
  checkmate::assertIntegerish(cfg$ix_sorting, .var.name = "ix_sorting")
  checkmate::assertNumeric(cfg$ys, .var.name = "saem.cfg$ys")
  checkmate::assertIntegerish(cfg$y_offset, .var.name = "saem.cfg$y_offset")
  # The should match the number of endpoints
  checkmate::assertIntegerish(cfg$res.mod, len = .nendpnt, .var.name = "saem.cfg$res.mod")
  checkmate::assertNumeric(cfg$ares, len = .nendpnt, .var.name = "saem.cfg$ares")
  checkmate::assertNumeric(cfg$bres, len = .nendpnt, .var.name = "saem.cfg$bres")
  checkmate::assertNumeric(cfg$cres, len = .nendpnt, .var.name = "saem.cfg$cres")
  checkmate::assertNumeric(cfg$lres, len = .nendpnt, .var.name = "saem.cfg$lres")
  checkmate::assertIntegerish(cfg$yj, lower = 0, len = .nendpnt, .var.name = "saem.cfg$yj")
  checkmate::assertIntegerish(cfg$propT, lower = 0, upper = 1, len = .nendpnt, .var.name = "saem.cfg$yj")
  checkmate::assertNumeric(cfg$lambda, len = .nendpnt, .var.name = "cfg$lambda")
  checkmate::assertNumeric(cfg$low, len = .nendpnt, .var.name = "cfg$low")
  checkmate::assertNumeric(cfg$hi, len = .nendpnt, .var.name = "cfg$hi")
  checkmate::assertNumeric(cfg$addProp, len = .nendpnt, .var.name = "cfg$addProp")
  checkmate::assertIntegerish(cfg$ix_endpnt, .var.name = "cfg$ix_endpnt")
  checkmate::assertMatrix(cfg$ix_idM, mode = "integerish", .var.name = "cfg$ix_idM")
  checkmate::assertIntegerish(cfg$res_offset, .var.name = "cfg$res_offset")

  checkmate::assertIntegerish(cfg$nb_fixOmega, len = 1, lower = 0, .var.name = "cfg$nb_fixOmega")
  checkmate::assertIntegerish(cfg$nb_fixResid, len = 1, lower = 0, .var.name = "cfg$nb_fixResid")

  checkmate::assertNumeric(cfg$resValue, .var.name = "cfg$resValue")
  checkmate::assertIntegerish(cfg$resFixed, lower = 0, upper = 1, .var.name = "cfg$resFixed")
}

#' Multiplier on the ODE tolerances during the SAEM burn-in
#'
#' @param burnRtol burn-in relative tolerance (`NULL` for none)
#' @param rxControl the fit's `rxControl()`
#' @return a factor of at least 1
#' @noRd
.saemBurnTolFactor <- function(burnRtol, rxControl) {
  .rtol <- suppressWarnings(max(as.numeric(rxControl$rtol)))
  if (is.null(burnRtol) || !is.finite(.rtol) || .rtol <= 0) {
    return(1)
  }
  max(1, burnRtol / .rtol)
}

.saemCensOutCode <- function(data) {
  .n <- toupper(names(data))
  .cens <- if ("CENS" %in% .n) data[[which(.n == "CENS")[1]]] else 0
  .lim <- if ("LIMIT" %in% .n) data[[which(.n == "LIMIT")[1]]] else NA_real_
  .hasLim <- any(is.finite(.lim))
  if (.hasLim) {
    return(2L)
  }
  if (any(.cens != 0, na.rm = TRUE)) {
    return(1L)
  }
  0L
}

#' Fit a UI model with saem
#'
#' @param ui rxode2 ui
#' @param data nlmixr data
#' @param timeVaryingCovariates Time varying covarites in the data
#' @param pseudoEtas saem's temporary etas (`.saemPseudoEtaRecord()`)
#' @param idLvl ID labels of `data`, matching `saemControl(etaMat=)` IDs
#' @return lower level saem fit
#' @author Matthew L. Fidler
#' @noRd
.saemFitModel <- function(
  ui,
  data,
  timeVaryingCovariates = character(0),
  pseudoEtas = character(0),
  idLvl = NULL,
  resW = NULL
) {
  # Stage the time-varying/non-time-varying mu-ref covariate split so
  # $saemModel0 collapses to the phi + timeVaryingCovariate*beta model (shared
  # with the mu-referenced focei family, see .nlmixrSetMuRefTimeVarying).
  .nlmixrSetMuRefTimeVarying(ui, timeVaryingCovariates)
  on.exit(.nlmixrRmMuRefTimeVarying(ui))
  # a censored general likelihood needs the density's inputs (saemModel)
  .censOut <- if (.saemGeneralLik(ui)) .saemCensOutCode(data) else 0L
  if (.censOut > 0L) {
    assign(".saemCensOut", .censOut, envir = ui)
    on.exit(rm(list = ".saemCensOut", envir = ui), add = TRUE)
  }
  # Building the saem model list does the symengine translation and rxode2
  # compilation -- timed as "configure" (mapped to "setup") so it is not
  # silently absorbed into the "other" bucket.
  .model <- nlmixrWithTiming("configure", {
    ui$saemModelList
  })
  # Phase 4 (SAEM general-likelihood theta plan): attach the phi1-inner
  # exact-Hessian model and its pred-only FD-fallback peer so .configsaem can
  # thread them into opt$saemPhi1Hess2/opt$saemPhi1Pred -- setupRx registers
  # them as odeSwap peers of SAEM's own model for the phi1 theta step.
  # the pooled theta step scores FOCEi's log-density, which has no censoring
  # inputs, so a censored fit keeps saem's own model
  if (.saemGeneralLik(ui) && .censOut == 0L) {
    .p1 <- nlmixrWithTiming("configure", ui$saemPhi1Inner)
    if (!is.null(.p1) && isTRUE(.p1$ok)) {
      .model$saemPhi1Hess2 <- .p1$innerHess2
      .model$saemPhi1Pred <- .p1$predNoLhs
      .model$saemPhi1ThetaKind <- as.integer(.p1$thetaKind)
      .model$saemPhi1ThetaCol <- as.integer(.p1$thetaCol)
      .model$saemPhi1ThetaFixedVal <- as.numeric(.p1$thetaFixedVal)
      .model$saemPhi1EtaCol <- as.integer(.p1$etaCol)
      .model$saemPhi1DvCol <- as.integer(.p1$dvCol)
      .model$saemPhi1DvColHess2 <- as.integer(.p1$dvColHess2)
    }
  }
  .model <- .saemNewtonAttach(ui, .model, .censOut)
  if (.censOut > 0L) {
    # the newton variant, when present, is the model the fit solves
    .rxCens <- if (is.null(.model$saemNewtonRx)) attr(.model$saem_mod, "rx") else .model$saemNewtonRx
    .lhs <- rxode2::rxModelVars(.rxCens)$lhs
    .ix <- match(c("rx_cx_", "rx_cmu_", "rx_csd_", "rx_cnu_", "rx_clim_"), .lhs) - 1L
    .model$saemGenCensIx <- ifelse(is.na(.ix), -1L, .ix)
  }
  .inits <- ui$saemInit
  .rxControl <- rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl())
  if (!is.null(.model$saemPhi1Hess2)) {
    # innerHess2 has forward sensitivities and refuses an adjoint method
    .adjFrom <- .rxControl$method
    .rxControl <- .rxControlAdjointForward(.rxControl)
    .rxControlAdjointNote(.adjFrom, .rxControl$method)
    # the post-fit focei pass then solves the same way without a second note
    rxode2::rxAssignControlValue(ui, "rxControl", .rxControl)
  }
  ## Delay differential equation models need a dense-output solver so delay()
  ## history is RECORDED (dense=TRUE) and interpolated; the SAEM default
  ## (liblsoda/lsoda) does neither, which mis-evaluates delay() throughout the fit
  ## and yields a non-finite covariance linearization.  Mirror rxode2::rxSolve()'s
  ## hasDelay enforcement here so the SAEM solve and the covariance dopred both use
  ## the dense dop853 path.
  .saemMv <- rxode2::rxModelVars(attr(.model$saem_mod, "rx"))
  if (isTRUE(.saemMv$flags[["hasDelay"]] == 1L)) {
    .rxControl$method <- 0L # dop853 (dense; no analytic Jacobian required)
    .rxControl$stiff2 <- 0L
    .rxControl$dense <- TRUE # record dense history for delay() interpolation
  } else if (is.list(.saemMv$indLin) && length(.saemMv$indLin) == 4L) {
    ## matExp()/indLin(): rxUiGet.saemModel() emits the native (unflattened)
    ## matExp()/indLin() text (#859), which has no d/dt() at all -- it only
    ## solves through rxode2's matrix-exponential driver.
    .rxControl$method <- 3L # indLin
  }
  .ue <- .uninformativeEtas(
    ui,
    handleUninformativeEtas = rxode2::rxGetControl(ui, "handleUninformativeEtas", TRUE),
    data = data,
    attr(.model$saem_mod, "rx"),
    rxControl = .rxControl
  )
  .seed <- rxode2::rxGetControl(ui, "seed", 99)
  # Run the whole fit -- the config-time R draws (rnorm) AND the C++ SAEM loop /
  # f-SAEM IMH kernel, which both draw through rxode2's threefry engine -- inside
  # rxWithSeed.  It sets BOTH R's RNG and the rxode2 engine seed and restores them
  # afterward, so the first fit of a session is properly seeded and fits never
  # contaminate each other's seed state (replaces set.seed + low-level seedEng()).
  rxode2::rxWithSeed(.seed, rxseed = .seed, {
    .cfg <- nlmixrWithTiming("configure", {
      .cfg <- .configsaem(
        model = .model,
        data = data,
        inits = .inits,
        mcmc = rxode2::rxGetControl(ui, "mcmc", list(niter = c(200, 300), nmc = "auto", nu = c(2, 2, 2))),
        rxControl = .rxControl,
        distribution = if (.saemGeneralLik(ui)) "general" else "normal",
        fixedOmega = ui$saemModelOmegaFixed,
        fixedOmegaValues = ui$saemModelOmegaFixedValues,
        parHistThetaKeep = ui$saemParHistThetaKeep,
        parHistOmegaKeep = ui$saemParHistOmegaKeep,
        parHistOmegaOffPairs = {
          .oi <- ui$saemParHistOmegaOffInfo
          if (is.null(.oi)) matrix(integer(0), ncol = 2L) else .oi$pairs
        },
        seed = rxode2::rxGetControl(ui, "seed", 99),
        pseudoI1 = .saemPseudoPhi1Ix(ui, pseudoEtas),
        DEBUG = rxode2::rxGetControl(ui, "DEBUG", 0),
        tol = rxode2::rxGetControl(ui, "tol", 1e-6),
        itmax = rxode2::rxGetControl(ui, "itmax", 30),
        type = rxode2::rxGetControl(ui, "type", "newuoa"),
        lambdaRange = rxode2::rxGetControl(ui, "lambdaRange", 3),
        powRange = rxode2::rxGetControl(ui, "powRange", 10),
        odeRecalcFactor = rxode2::rxGetControl(ui, "odeRecalcFactor", 10^0.5),
        maxOdeRecalc = rxode2::rxGetControl(ui, "maxOdeRecalc", 10^0.5),
        indTolRelax = rxode2::rxGetControl(ui, "indTolRelax", TRUE),
        propZero = rxode2::rxGetControl(ui, "propZero", "focei"),
        # a general likelihood discards the SA covariance phase
        # (.saemCalcCov), so do not pay for it either
        nSaCov = if (
          identical(rxode2::rxGetControl(ui, "covMethod", "linFim"), "sa") &&
            !.saemGeneralLik(ui)
        ) {
          as.integer(rxode2::rxGetControl(ui, "nSaCov", 500L))
        } else {
          0L
        },
        nmcCov = as.integer(rxode2::rxGetControl(ui, "nmcCov", 0L)),
        nres = ui$saemModNumEst,
        perSa = rxode2::rxGetControl(ui, "perSa", 0.75),
        perNoCor = rxode2::rxGetControl(ui, "perNoCor", 0.75),
        perFixOmega = rxode2::rxGetControl(ui, "perFixOmega", 0.1),
        perFixResid = rxode2::rxGetControl(ui, "perFixResid", 0.1),
        resFixed = as.integer(ui$saemResFixed),
        ue = .ue,
        # the revisit re-decides the same mask, so it only applies where
        # the mask is in force at all
        revisitUninformativeEtas = rxode2::rxGetControl(ui, "handleUninformativeEtas", TRUE) &&
          rxode2::rxGetControl(ui, "revisitUninformativeEtas", FALSE),
        mixProb = ui$saemMixProb,
        mixProbMethod = rxode2::rxGetControl(ui, "mixProbMethod", "regress"),
        mixProbStepExp = rxode2::rxGetControl(ui, "mixProbStepExp", 1),
        emStepExp = rxode2::rxGetControl(ui, "emStepExp", 1),
        mixProbPriorN = rxode2::rxGetControl(ui, "mixProbPriorN", 20),
        mixSampleMethod = rxode2::rxGetControl(ui, "mixSampleMethod", "parallel"),
        omegaShareSubpop = ui$saemOmegaShareSubpop,
        omegaPool = ui$saemOmegaPool,
        # collapsed IOV also shares the group's MEAN (one theta)
        omegaPoolMean = as.integer(identical(
          rxode2::rxGetControl(ui, "iovMethod", "twoLevel"),
          "collapsed"
        )),
        fixedNoEta = rxode2::rxGetControl(ui, "fixedNoEta", "hold")
      )
      .cfg$nonMuTheta <- rxode2::rxGetControl(ui, "nonMuTheta", "regress")
      # integer gate the SAEM C++ reads: when 1, non-mu (phi0) thetas are
      # estimated by the bounded direct optimizer (bounds from phi0Lower/Upper)
      # for normal models too, not just general-likelihood.
      .cfg$nonMuThetaRegress <- as.integer(identical(.cfg$nonMuTheta, "regress"))
      # cost controls for that refinement; it re-solves the ODE per objective
      # evaluation, so it is the dominant per-iteration cost for a model whose
      # non-mu thetas are structural
      # "newton" falls back to nelderMead when the exact model could not be built
      .cfg$nonMuThetaOptType <- as.integer(
        match(
          rxode2::rxGetControl(ui, "nonMuThetaOpt", "newton"),
          c("optimize", "nelderMead", "newuoa", "newton"),
          nomatch = 1L
        ) -
          1L
      )
      if (.cfg$nonMuThetaOptType == 3L && is.null(.model$saemNewtonRx)) {
        .cfg$nonMuThetaOptType <- 1L
      }
      .cfg$nonMuThetaSweeps <- as.integer(rxode2::rxGetControl(ui, "nonMuThetaSweeps", 2L))
      .cfg$nonMuThetaMaxEval <- as.integer(rxode2::rxGetControl(ui, "nonMuThetaMaxEval", 20L))
      .cfg$nonMuThetaTol <- as.numeric(rxode2::rxGetControl(ui, "nonMuThetaTol", 1e-4))
      .cfg$nonMuThetaStart <- as.integer(identical(rxode2::rxGetControl(ui, "nonMuThetaStart", "all"), "half"))
      .cfg$nonMuThetaEvery <- as.integer(rxode2::rxGetControl(ui, "nonMuThetaEvery", 1L))
      # windowed early stop of the EM phase (src/saemAutoStop.h)
      .cfg$autoStop <- as.integer(isTRUE(rxode2::rxGetControl(ui, "autoStop", FALSE)))
      .cfg$stopWindow <- as.integer(rxode2::rxGetControl(ui, "stopWindow", 50L))
      .cfg$stopConsecutive <- as.integer(rxode2::rxGetControl(ui, "stopConsecutive", 4L))
      .cfg$stopRtol <- as.numeric(rxode2::rxGetControl(ui, "stopRtol", 1e-3))
      .cfg$stopAtol <- as.numeric(rxode2::rxGetControl(ui, "stopAtol", 1e-4))
      .cfg$saCovAutoStop <- as.integer(isTRUE(rxode2::rxGetControl(ui, "saCovAutoStop", TRUE)))
      .cfg$muNonCentered <- as.integer(isTRUE(rxode2::rxGetControl(ui, "muNonCentered", FALSE)))
      .cfg$omegaNonCentered <- as.integer(isTRUE(rxode2::rxGetControl(ui, "omegaNonCentered", FALSE)))
      .cfg$nonCenteredPhase <- as.integer(identical(rxode2::rxGetControl(ui, "nonCenteredPhase", "all"), "burnin"))
      # conditional-mode EBEs, computed in C++ after the last SAEM iteration
      .cfg$ebeMode <- as.integer(identical(rxode2::rxGetControl(ui, "ebe", "mode"), "mode"))
      .cfg$ebeMaxEval <- as.integer(rxode2::rxGetControl(ui, "ebeMaxEval", 200L))
      .cfg$ebeTol <- as.numeric(rxode2::rxGetControl(ui, "ebeTol", 1e-3))
      .cfg$burnTolFactor <- .saemBurnTolFactor(
        rxode2::rxGetControl(ui, "burnRtol", NULL),
        .rxControl
      )
      # Phase 4 (SAEM general-likelihood theta plan): cadence/budget for the
      # phi1 (mu-referenced theta) Laplace-corrected refinement -- see
      # saemControl()'s own docs for phi1ThetaEvery/phi1ThetaMaxEval.
      .cfg$phi1ThetaEvery <- as.integer(rxode2::rxGetControl(ui, "phi1ThetaEvery", 1L))
      .cfg$phi1ThetaMaxEval <- as.integer(rxode2::rxGetControl(ui, "phi1ThetaMaxEval", 50L))
      .cfg$phi1Hessian <- as.integer(isTRUE(rxode2::rxGetControl(ui, "phi1Hessian", FALSE)))
      # warm-start residual params from observed per-endpoint moments (npag-style)
      .cfg$residWarmStart <- as.integer(rxode2::rxGetControl(ui, "residWarmStart", TRUE))
      .cfg$nuFirst <- as.integer(rxode2::rxGetControl(ui, "nuFirst", 20L))
      .cfg$nu1B <- as.integer(rxode2::rxGetControl(ui, "nu1B", 0L))
      .cfg$nb1B <- as.integer(rxode2::rxGetControl(ui, "nb1B", 10L))
      .cfg$kappa1B <- as.numeric(rxode2::rxGetControl(ui, "kappa1B", 1))
      # mixProbMethod="regress": fix per-subject mixture membership (hard classify
      # once) instead of the soft-EM responsibility step.
      .cfg$mixProbRegress <- as.integer(identical(
        rxode2::rxGetControl(ui, "mixProbMethod", "regress"),
        "regress"
      ))
      .cfg$cres <- ui$saemCres
      .cfg <- .saemResIni(.cfg, ui)
      .cfg$yj <- ui$saemYj
      .cfg$lres <- ui$saemLres
      .cfg$low <- ui$saemLow
      .cfg$hi <- ui$saemHi
      .cfg$propT <- ui$saemPropT
      .cfg$addProp <- ui$saemAddProp
      # a general log-likelihood endpoint has no residual params, so these are
      # empty; coerce NULL to the typed empty the config checks expect
      .cfg$resValue <- as.numeric(ui$saemResValue)
      # Iteration-print flows through the shared scaleApplyIterPrintControl
      # (src/scale.h); U auto-skips since Plambda has no optimizer scaling,
      # leaving # and X. xform (xPar/probitIdx/bounds) drives the X row's
      # back-transform via scaleAttachXform, same as every other estimator.
      .cfg$parHistNames <- as.character(ui$saemParHistNames)
      .cfg$xform <- .iterPrintXParFromUi(ui, .cfg$parHistNames)
      .cfg$iterPrintControl <- rxode2::rxGetControl(ui, "iterPrintControl", iterPrintControl())
      # The general-likelihood phi0 step is optimized with the bounded bobyqa
      # (.boundedResidOpt) and the ODE states frozen.  Provide the phi0 (fixed-
      # effect-only) parameter bounds, in phi0 (i0) column order, from the theta
      # iniDf so the optimization stays in a valid region.
      if (!is.null(.cfg$nphi0) && .cfg$nphi0 > 0L) {
        .pars <- ui$saemParamsToEstimate
        # .cfg$i0 is 0-based (converted for C++'s own use, R/saem_fit.R's
        # `i0 <- i0 - 1`), so it must be shifted back to R's 1-based indexing
        # here.  Left un-shifted, this silently looked up the WRONG parameter's
        # name (off by one) -- e.g. a general-likelihood endpoint's bounded
        # residual theta (prop.err) resolved to whichever theta sits one
        # position earlier, which typically has no declared bound, so
        # phi0Lower/Upper fell back to -Inf/Inf and refinePhi0Lik's bounded
        # bobyqa ran completely unconstrained for it.
        .phi0Names <- .pars[.cfg$i0 + 1L]
        .lo <- ui$iniDf$lower[match(.phi0Names, ui$iniDf$name)]
        .hi <- ui$iniDf$upper[match(.phi0Names, ui$iniDf$name)]
        .cfg$phi0Lower <- ifelse(is.na(.lo), -Inf, .lo)
        .cfg$phi0Upper <- ifelse(is.na(.hi), Inf, .hi)
      }
      .bnd <- .saemLambda1Bounds(ui, .cfg)
      .cfg$lambda1Lower <- .bnd$lower
      .cfg$lambda1Upper <- .bnd$upper
      .cfg$plateauStop <- as.integer(isTRUE(rxode2::rxGetControl(ui, "plateauStop", FALSE)))
      .cfg$plateauWindow <- as.integer(rxode2::rxGetControl(ui, "plateauWindow", 50L))
      .cfg$plateauTol <- as.numeric(rxode2::rxGetControl(ui, "plateauTol", 1e-3))
      .cfg$plateauMinFrac <- as.numeric(rxode2::rxGetControl(ui, "plateauMinFrac", 0.5))
      .cfg$stopFile <- as.integer(
        !is.null(rxode2::rxGetControl(ui, "stopFile", NULL)) ||
          !is.null(rxode2::rxGetControl(ui, "maxTime", NULL))
      )
      .mixShift <- .mixSharedEtaShift(ui, ui$saemParamsToEstimate)
      .cfg$mixShiftComp <- .mixShift$comp
      .cfg$mixShiftEta <- .mixShift$eta
      if (isTRUE(rxode2::rxGetControl(ui, "saemHoldPar", FALSE))) {
        .cfg <- .saemHoldCfg(.cfg)
      }
      .cfg <- .saemEtaMatCfg(.cfg, rxode2::rxGetControl(ui, "etaMat", NULL), ui, idLvl, pseudoEtas)
      .cfg <- .saemWarmCfg(.cfg, rxode2::rxGetControl(ui, "saemWarmState", NULL))
      # known per-observation residual SD multiplier (.saemResidWeightData())
      if (!is.null(resW)) {
        .cfg$resW <- as.double(resW)
      }
      .saemCheckCfg(.cfg)
      .cfg
    })
    .mstep <- .saemMstepTable(
      ui,
      .cfg,
      phi1Pooled = !is.null(.model$saemPhi1Pred),
      pseudoEtas = pseudoEtas
    )
    .mstepNote <- .saemMstepNote(.mstep, .cfg)
    if (!is.null(.mstepNote)) {
      warning(.mstepNote, call. = FALSE)
    }
    .saemRes <- nlmixrWithTiming("saem", {
      .r <- .saemNewtonWithEventSens(.model$saemNewtonRx, .model$saem_mod(.cfg))
      # the kernel runs the covMethod="sa" phase; report it as covariance
      .nlmixrSplitTiming("covariance", .r$saCovTime)
      .r
    })
    .resCfg <- attr(.saemRes, "saem.cfg")
    if (is.list(.resCfg)) {
      .resCfg$saemMstep <- .mstep
      attr(.saemRes, "saem.cfg") <- .resCfg
    }
    .pi <- .saemRes$plateauIter
    if (length(.pi) == 1L && .pi > 0L) {
      # count only the iterations run when an nBurn="auto" burn-in ended early
      .bi <- .saemRes$burnInfo
      .sk <- if (is.list(.bi)) max(0L, .bi$nBurnPlan - .bi$nBurn) else 0L
      warning(
        sprintf("parameters plateaued; stopped at iteration %d of %d", .pi - .sk, .cfg$niter - .sk),
        call. = FALSE
      )
    }
    .saemBurnAutoFinish(.saemRes)
  })
}

#' Drop the burn-in iterations an `nBurn = "auto"` fit skipped
#'
#' The kernel keeps the schedule's iteration index, so the rows between the
#' burn-in it used and `nBurnMax` were never run.  They are removed from every
#' per-iteration record, and the burn-in used (and, at `nBurnMax`, what still
#' trended) is noted in `$runInfo`.
#' @param res the saem kernel's result
#' @return `res`, trimmed
#' @noRd
.saemBurnAutoFinish <- function(res) {
  .cfg <- attr(res, "saem.cfg")
  .info <- res$burnInfo
  if (!isTRUE(.cfg$nBurnAuto == 1L) || !is.list(.info)) {
    return(res)
  }
  .used <- .info$nBurn
  .skip <- seq_len(.info$nBurnPlan - .used) + .used
  if (length(.skip) > 0L) {
    res$par_hist <- res$par_hist[-.skip, , drop = FALSE]
    for (.f in c("mcmcAccept", "mcmcAcceptCol", "mcmcStuck", "mcmcPhiSd", "mcmcPhiAcf")) {
      if (is.matrix(res[[.f]]) && nrow(res[[.f]]) >= .info$nBurnPlan) {
        res[[.f]] <- res[[.f]][-.skip, , drop = FALSE]
      }
    }
    if (is.array(res$phiM) && length(dim(res$phiM)) == 4L) {
      res$phiM <- res$phiM[,, -.skip, , drop = FALSE]
    }
    .cfg$niter <- .cfg$niter - length(.skip)
  }
  .cfg$nPhase1 <- .used
  attr(res, "saem.cfg") <- .cfg
  warning(sprintf("auto burn-in used %d iterations", .used), call. = FALSE)
  .trend <- as.logical(.info$trending)
  if (any(.trend)) {
    .pre <- "burn-in hit nBurnMax, still trending: "
    warning(paste0(.pre, .vaeTruncList(.cfg$parHistNames[.trend], prefix = .pre)), call. = FALSE)
  }
  res
}

#' Hold every population parameter of a SAEM run where it was supplied
#'
#' For the `"sa"` covariance at another fit's estimates (`.covRecomputeSa()`):
#' the MCMC chains equilibrate and the covariance phase accumulates the Louis
#' information at those estimates, not at a re-estimate.  It uses the kernel's
#' own `fix()` handling without marking anything fixed in the model, so the
#' covariance still has a row for every parameter:
#' * thetas (and covariate coefficients) are put back after every M-step;
#' * Omega (with its covariances) and the residual parameters are put back
#'   from the second iteration on, `perFixOmega`/`perFixResid` being 0, and
#'   the correlations are not zeroed at the start;
#' * the residual parameters do not start from the observed moments;
#' * the Louis residual score reads an estimated additive or proportional
#'   sigma as its held value (`statreseCov`), not the warm-up's residuals.
#'
#' Mixture proportions are not held.
#' @param cfg `.configsaem()` configuration
#' @return `cfg`
#' @noRd
.saemHoldCfg <- function(cfg) {
  cfg$fixed.i1 <- seq_len(cfg$nlambda1) - 1L
  cfg$fixed.i0 <- seq_len(cfg$nlambda0) - 1L
  cfg$Gamma2_phi1fixed <- 1L
  cfg$Gamma2_phi1fixedIx <- matrix(as.integer(cfg$covstruct1 != 0), nrow(cfg$covstruct1))
  # par_hist keeps recording the residuals the model estimates
  cfg$resKeep <- which(cfg$resFixed == 0L) - 1L
  .off <- cfg$res_offset[seq_along(cfg$res.mod)] + 1L
  .held <- cfg$res.mod %in% c(1, 2) & cfg$resFixed[.off] == 0L
  cfg$statreseCov <- ifelse(.held, as.numeric(diff(cfg$y_offset)) * cfg$resValue[.off]^2, NA_real_)
  cfg$resFixed <- rep(1L, length(cfg$resFixed))
  cfg$nb_fixOmega <- 0L
  cfg$nb_fixResid <- 0L
  cfg$nb_correl <- 0L
  cfg$residWarmStart <- 0L
  # a held run has nothing to converge
  cfg$plateauStop <- 0L
  cfg$stopFile <- 0L
  cfg
}

#' Start the additive/proportional residual at the ini() values
#'
#' `.configsaem()` only sets placeholders (`ares = 10`, `bres = 1`), zeroed where
#' the error model lacks the component; those zeros and general-likelihood
#' endpoints are left alone.  The kernel's residual warm-start clamps to [0.2x, 5x]
#' of these values.
#' @param cfg `.configsaem()` configuration
#' @param ui rxode2 ui
#' @return `cfg`
#' @noRd
.saemResIni <- function(cfg, ui) {
  .w <- cfg$res.mod > 0L & cfg$ares != 0
  cfg$ares[.w] <- ui$saemAres[.w]
  .w <- cfg$res.mod > 0L & cfg$bres != 0
  cfg$bres[.w] <- ui$saemBres[.w]
  cfg
}

#' Continue another SAEM fit's chains
#'
#' For the `"sa"` covariance recompute of a SAEM fit (`.covRecomputeSa()`),
#' which runs no warm-up iterations:
#' * the chains start where the fit's last iteration left them;
#' * the additive/proportional residual parameters start at their held values
#'   (`resValue`), not the kernel's placeholder start;
#' * the residual statistic the covariance phase's Louis residual score reads
#'   as sigma2 (`statrese / n`) starts at the fit's own final sigma2.  Without
#'   it, the held values give it: `ares^2` additive, `bres^2` proportional;
#' * the posterior means (`mpost_phi`), where the linearized FIM spliced into
#'   the covariance is taken, start at the fit's;
#' * Omega starts at the held values, covariances included.
#'
#' A chain state of the wrong shape (another data set, `nmc`, or
#' parameterization) and mixture fits leave the configuration alone.
#' @param cfg `.configsaem()` configuration
#' @param state `NULL`, or `.saemChainState()`'s list: `phiM`, the
#'   `(N * nmc) x nphi` chain state (row `i + k * N` holds subject `i` of chain
#'   `k`); `sigma2`, the per-endpoint sigma2 or `NULL`; and `mpostPhi`, the
#'   `N x nphi` posterior means or `NULL`
#' @return `cfg`
#' @noRd
.saemWarmCfg <- function(cfg, state) {
  .phiM <- state$phiM
  if (
    is.null(.phiM) ||
      !is.matrix(.phiM) ||
      ncol(.phiM) != ncol(cfg$phiM) ||
      nrow(.phiM) %% cfg$N != 0L ||
      nrow(.phiM) > nrow(cfg$phiM) ||
      isTRUE(cfg$nMix > 1L)
  ) {
    return(cfg)
  }
  # a fit that kept fewer chains (nmcEm) starts the extra chains from copies
  .phiM <- .phiM[rep_len(seq_len(nrow(.phiM)), nrow(cfg$phiM)), , drop = FALSE]
  .i1 <- cfg$i1 + 1L
  .i0 <- cfg$i0 + 1L
  .mean <- unname(rowsum(.phiM, rep(seq_len(cfg$N), cfg$nmc), reorder = TRUE)) / cfg$nmc
  cfg$phiM <- .phiM
  cfg$statphi11 <- .mean[, .i1, drop = FALSE]
  cfg$statphi01 <- .mean[, .i0, drop = FALSE]
  cfg$statphi12 <- crossprod(.phiM[, .i1, drop = FALSE]) / cfg$nmc
  cfg$statphi02 <- crossprod(.phiM[, .i0, drop = FALSE]) / cfg$nmc
  .first <- cfg$resValue[cfg$res_offset[seq_along(cfg$res.mod)] + 1L]
  .second <- cfg$resValue[cfg$res_offset[seq_along(cfg$res.mod)] + 2L]
  .add <- cfg$res.mod %in% c(1, 4)
  .prop <- cfg$res.mod == 2
  cfg$ares[.add] <- .first[.add]
  cfg$bres[.prop] <- .first[.prop]
  cfg$bres[cfg$res.mod == 4] <- .second[cfg$res.mod == 4]
  .sigma2 <- as.numeric(state$sigma2)
  if (length(.sigma2) != length(cfg$res.mod)) {
    # other residual models whiten by their own error model, so SSR / n is near 1
    .sigma2 <- rep(1, length(cfg$res.mod))
    .sigma2[cfg$res.mod == 1] <- cfg$ares[cfg$res.mod == 1]^2
    .sigma2[.prop] <- cfg$bres[.prop]^2
  }
  cfg$statrese <- as.numeric(diff(cfg$y_offset)) * .sigma2
  # the held Omega with its covariances; the kernel otherwise starts from its diagonal
  # and restores the rest only from the second iteration on
  .ix <- cfg$Gamma2_phi1fixedIx == 1L
  if (length(.ix) > 0L && identical(dim(.ix), dim(cfg$Gamma2_phi1))) {
    cfg$Gamma2_phi1[.ix] <- cfg$Gamma2_phi1fixedValues[.ix]
  }
  if (is.matrix(state$mpostPhi) && identical(dim(state$mpostPhi), c(as.integer(cfg$N), ncol(.phiM)))) {
    cfg$mpost_phi <- state$mpostPhi
  }
  cfg
}

#' Get the saem control statement and install it into the ui
#'
#' @param env Environment with ui in it
#' @param ... Other arguments
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.saemFamilyControl <- function(env, ...) {
  .ui <- env$ui
  .control <- env$control
  if (is.null(.control)) {
    .control <- saemControl()
  }
  if (!inherits(.control, "saemControl")) {
    .control <- do.call(nlmixr2est::saemControl, .control)
  }
  assign("control", .control, envir = .ui)
}
#' Get SAEM theta
#'
#' @param env Environment that has ui and saem in it
#' @return Nothining, environment is assigned a theta
#' @author Matthew L. Fidler
#' @noRd
.getSaemTheta <- function(env) {
  .ui <- env$ui
  .saem <- env$saem
  .iniDf <- .ui$iniDf
  .predDf <- .ui$predDf
  .thetaNames <- .iniDf[!is.na(.iniDf$ntheta), "name"]
  .theta <- setNames(rep(NA_real_, length(.thetaNames)), .thetaNames)
  .saemThetaNames <- .ui$saemParamsToEstimate
  .thetaSaem <- setNames(as.vector(fixed.effects(env$saem)), .saemThetaNames)
  .resMat <- .saem$resMat
  .varSpec <- FALSE
  for (n in .thetaNames) {
    if (n %in% .saemThetaNames) {
      .theta[n] <- .thetaSaem[n]
    }
  }
  .hasVariance <- any(names(.predDf) == "variance")
  # Whole-fit flag, not per-condition: a "norm" condition mixed with a genuine
  # general-likelihood condition is promoted to "dnorm" at model-generation
  # time (.createSaemLineObject, R/saemRxUiGetModel.R), so once the fit as a
  # whole is general-lik its res.mod is 0 for EVERY condition, not just the
  # ones whose own raw distribution already said so.
  .genLik <- .saemGeneralLik(.ui)
  for (i in seq_along(.predDf$cond)) {
    # A general-likelihood endpoint has no residual M-step (res.mod == 0,
    # .resMat/.saem$arCor are not populated for it) -- its err-tagged theta
    # (e.g. add.sd inside dt()/cauchy()'s rx_rll_, or a plain ll() theta) was
    # already correctly read from .thetaSaem (Plambda) above. Overwriting it
    # from .resMat here would replace that correct, kernel-tracked value with
    # stale/uninitialized residual-M-step output.
    if (.genLik || .predDf$distribution[i] != "norm") {
      next
    }
    .x <- paste(.predDf$cond[i])
    .tmp <- .iniDf[which(.iniDf$condition == .x), ]
    .w <- which(vapply(
      .tmp$err,
      function(x) any(x == c("prop", "propT", "propF", "pow", "powT", "powF")),
      logical(1),
      USE.NAMES = FALSE
    ))
    if (length(.w) == 1) {
      .var <- FALSE
      if (.hasVariance) {
        .var <- .predDf$variance[i]
      }
      if (.var) {
        .theta[paste(.tmp$name[.w])] <- .resMat[i, 2]^2
        .varSpec <- TRUE
      } else {
        .theta[paste(.tmp$name[.w])] <- .resMat[i, 2]
      }
    }
    .w <- which(vapply(.tmp$err, function(x) any(x == c("pow2", "powF2", "powT2")), logical(1), USE.NAMES = FALSE))
    if (length(.w) == 1) {
      .theta[paste(.tmp$name[.w])] <- .resMat[i, 3]
    }
    .w <- which(vapply(
      seq_along(.tmp$err),
      function(x) {
        .x <- .tmp$err[x]
        if (
          any(
            .x ==
              c(
                "add",
                "norm",
                "dnorm",
                "lnorm",
                "dlnorm",
                "dlogn",
                "logn",
                "logitNorm",
                "probitNorm"
              )
          )
        ) {
          if (!is.na(.tmp$est[x])) {
            return(TRUE)
          }
        }
        FALSE
      },
      logical(1),
      USE.NAMES = FALSE
    ))
    if (length(.w) == 1) {
      .var <- FALSE
      if (.hasVariance) {
        .var <- .predDf$variance[i]
      }
      if (.var) {
        .theta[paste(.tmp$name[.w])] <- .resMat[i, 1]^2
        .varSpec <- TRUE
      } else {
        .theta[paste(.tmp$name[.w])] <- .resMat[i, 1]
      }
    }
    .w <- which(vapply(
      .tmp$err,
      function(x) {
        any(x == c("boxCox", "yeoJohnson"))
      },
      logical(1),
      USE.NAMES = FALSE
    ))
    if (length(.w) == 1) {
      .theta[paste(.tmp$name[.w])] <- .resMat[i, 4]
    }
    # AR(1) autocorrelation estimated by the whitened M-step in src/saem.cpp
    .w <- which(vapply(.tmp$err, function(x) any(x == "ar"), logical(1), USE.NAMES = FALSE))
    if (length(.w) == 1 && !is.null(.saem$arCor)) {
      .theta[paste(.tmp$name[.w])] <- .saem$arCor[i]
    }
  }
  if (length(.ui$mixProbs) > 0) {
    # saem estimates the proportions on the natural [0, 1] scale (the kernel's
    # simplex SA/M-step), unlike focei's mlogit thetas; flag it so the shared
    # pre-final-table hook does not mlogit back-transform an already-natural
    # value (#1058).
    env$mixProbNatural <- TRUE
  }
  if (length(.ui$mixProbs) > 0 && !is.null(.saem$mixProb)) {
    .estMix <- .saem$mixProb[seq_along(.ui$mixProbs)]
    .estMixClamped <- pmax(1e-6, pmin(1 - 1e-6, .estMix))
    .sumP <- sum(.estMixClamped)
    if (.sumP >= 1.0) {
      .estMixClamped <- .estMixClamped / (.sumP + 1e-6)
    }
    # Check collapse against the raw (pre-clamp) estimate, not the
    # clamp/raw difference: a component collapsed near 0 (e.g. 1e-8)
    # changes by only ~1e-6 in absolute terms when clamped to 1e-6, so
    # comparing the clamp delta against a tolerance misses the most
    # common collapse case. Rescaling (sum >= 1) is checked separately.
    .collapsed <- any(.estMix < 1e-3 | .estMix > 1 - 1e-3)
    .rescaled <- .sumP >= 1.0
    if (.collapsed || .rescaled) {
      warning(
        "one or more estimated mixture probabilities collapsed toward 0/1 or required ",
        "rescaling; this may indicate the mixture components are not well identified",
        call. = FALSE
      )
    }
    .theta[.ui$mixProbs] <- .estMixClamped
  }

  env$fullTheta <- .theta
  if (.varSpec) {
    .minfo("variance residual estimates transformed from standard deviation")
    warning("variance residual estimates transformed from standard deviation", call. = FALSE)
  }
  invisible()
}
#' Note a degenerate final SAEM omega in the fit's $runInfo
#'
#' A collapsed (zero) or non-finite variance is the visible signature of an
#' over-parameterized model; the downstream repair (`.foceiRepairOmega`) keeps
#' the fit running, so without this the fit looks healthy (#923).
#'
#' @param ome final SAEM omega
#' @param fixed names of eta variances that were fixed by the user (a fixed
#'   zero is a modeling choice, not a collapse)
#' @return Nothing, called for the warning side effect
#' @author Matthew L. Fidler
#' @noRd
.saemWarnDegenerateOmega <- function(ome, fixed = character(0)) {
  if (!is.matrix(ome) || nrow(ome) == 0L) {
    return(invisible())
  }
  if (any(!is.finite(ome))) {
    warning("omega has non-finite values; model may be over-parameterized", call. = FALSE)
    return(invisible())
  }
  .d <- diag(ome)
  .d <- .d[!(names(.d) %in% fixed)]
  if (length(.d) == 0L) {
    return(invisible())
  }
  .zero <- names(.d)[.d <= 0]
  if (length(.zero) == 0L) {
    return(invisible())
  }
  if (length(.zero) == length(.d)) {
    warning("all omega variances are zero; model may be over-parameterized", call. = FALSE)
  } else {
    .pre <- "omega variance collapsed to zero: "
    warning(paste0(.pre, .vaeTruncList(.zero, prefix = .pre)), call. = FALSE)
  }
  invisible()
}

#' Note diverged final SAEM estimates in the fit's $runInfo
#'
#' A diverged fit (a residual SD of 1e38, an exploding omega) otherwise
#' returns as an ordinary fit with only a covariance failure noted (#1298).
#'
#' @param theta final SAEM thetas (named)
#' @param omega final SAEM omega
#' @param fixed names of fixed parameters (not checked)
#' @param expNames thetas and etas inside `exp()`, whose back-transformed
#'   value (or CV%) overflows above `log(.Machine$double.xmax)`
#' @param bound magnitude above which any other estimate counts as diverged
#' @return Nothing, called for the warning side effect
#' @author Matthew L. Fidler
#' @noRd
.saemWarnDiverged <- function(theta, omega, fixed = character(0), expNames = character(0), bound = 1e10) {
  .x <- theta
  if (is.matrix(omega) && nrow(omega) > 0L) {
    .x <- c(.x, setNames(diag(omega), rownames(omega)))
  }
  .x <- .x[!(names(.x) %in% fixed)]
  .lim <- ifelse(names(.x) %in% expNames, log(.Machine$double.xmax), bound)
  .bad <- names(.x)[!is.finite(.x) | abs(.x) > .lim]
  if (length(.bad) > 0L) {
    .pre <- "estimates diverged: "
    warning(paste0(.pre, .vaeTruncList(.bad, prefix = .pre)), call. = FALSE)
  }
  invisible()
}

#' Random effects that saem has no population parameter for
#'
#' saem parameterizes a random effect by the phi (population) parameter it is
#' added to and gives that phi ONE Gamma2_phi1 column, so a random effect has
#' no column of its own in two cases: it is paired with no phi at all, or it
#' shares a phi with an earlier random effect.  Either way it is silently
#' dropped from `model$omega` -- an `NA` or repeated index in a matrix
#' assignment writes nothing new -- and the model is fitted without it.
#'
#' @param ui rxode2 ui
#' @return character vector of the diagonal eta names with no phi column
#' @author Matthew L. Fidler
#' @noRd
.saemEtaNoPhi <- function(ui) {
  .iniDf <- ui$iniDf
  .etas <- .iniDf[!is.na(.iniDf$neta1), ]
  .etas <- .etas$name[.etas$neta1 == .etas$neta2]
  .tr <- ui$saemEtaTrans
  # Report the WHOLE colliding group, not just the repeats: which eta of the
  # group the kernel keeps is not well defined -- `saemEtaNames` labels the
  # shared column with the LAST of them while `saemOmegaTrans` maps the FIRST
  # onto it -- so blaming one of the two would name an arbitrary half.
  .pairs <- .saemMuRefUse(ui)$pairs
  # duplicated(.tr) backstops a collision outside mu-referencing
  .shared <- .etas %in% .pairs$eta[.pairs$nEtaOnTheta >= 2L] | .tr %in% .tr[duplicated(.tr)]
  .etas[is.na(.tr) | .shared]
}

#' Refuse a model whose random effect saem has no parameter for
#'
#' saem parameterizes a random effect by the population parameter it is added
#' to (`theta + eta`), or carries it through `nonMuEtas`, and gives that phi
#' one phi1 column.  An eta paired with no phi, or sharing one with another
#' eta, owns no column, so it is silently dropped from the kernel's
#' `model$omega` and never sampled -- the model that gets fitted is not the
#' model that was written, and the only symptom is a "subscript out of bounds"
#' when the reported omega is assembled at the very end of the run (#1047).
#'
#' @param ui rxode2 ui
#' @return Nothing, called for the error side effect
#' @author Matthew L. Fidler
#' @noRd
.saemAssertEtaPhi <- function(ui) {
  .bad <- .saemEtaNoPhi(ui)
  if (length(.bad) == 0L) {
    return(invisible())
  }
  stop(
    "random effect(s) have no population parameter of their own, so 'saem' ",
    "cannot sample them: ",
    paste(.bad, collapse = ", "),
    "\nas a work-around put each on its own simple 'theta + eta' line",
    call. = FALSE
  )
}

#' Get SAEM omega
#'
#' @param env Environment that has ui and saem in it
#' @return Nothing, environment is assigned the omega
#' @author Matthew L. Fidler
#' @noRd
.getSaemOmega <- function(env) {
  ## Reorder based on translation
  .saem <- env$saem
  .ui <- env$ui
  .etaTrans <- .ui$saemOmegaTrans
  ## saem eta ->  ui eta
  .df <- .ui$iniDf
  .eta <- .df[!is.na(.df$neta1), ]
  .etaNames <- .eta[.eta$neta1 == .eta$neta2, "name"]
  .len <- length(.etaNames)
  .ome <- matrix(rep(0, .len * .len), .len, .len, dimnames = list(.etaNames, .etaNames))
  # Gamma2_phi1Report keeps fix()ed cells; falls back to Gamma2_phi1 for older
  # cached fits without the field.
  .curOme <- if (!is.null(.saem$Gamma2_phi1Report)) .saem$Gamma2_phi1Report else .saem$Gamma2_phi1
  # Backstop for #1047: .saemAssertEtaPhi() refuses such a model up front, so
  # reaching here means the UI's etas and the kernel's phi1 block disagree.
  # A missing Gamma2_phi1 has to be counted as zero columns: `x > nrow(NULL)`
  # is logical(0), so comparing against it would make every eta look in range.
  .nOme <- if (is.matrix(.curOme)) nrow(.curOme) else 0L
  .off <- is.na(.etaTrans) | .etaTrans > .nOme
  if (any(.off)) {
    stop("saem reported no variance for random effect(s): ", paste(.etaNames[.off], collapse = ", "), call. = FALSE)
  }
  .mat <- nlme::random.effects(.saem)
  .mat2 <- .mat[, .etaTrans, drop = FALSE]
  colnames(.mat2) <- .etaNames
  # the SAEM conditional-mean etas are kept as fit$etaSaem
  env$etaSaem <- data.frame(ID = seq_along(.mat2[, 1]), setNames(as.data.frame(.mat2), .etaNames))
  env$ebe <- rxode2::rxGetControl(.ui, "ebe", "mode")
  if (identical(env$ebe, "mode") && is.matrix(.saem$etaMode) && all(dim(.saem$etaMode) == dim(.mat))) {
    .mat2 <- .saem$etaMode[, .etaTrans, drop = FALSE]
    colnames(.mat2) <- .etaNames
  }
  for (i in seq_along(.eta$name)) {
    .e1 <- .eta$neta1[i]
    .e2 <- .eta$neta2[i]
    .o1 <- .etaTrans[.e1]
    .o2 <- .etaTrans[.e2]
    .ome[.e1, .e2] <- .curOme[.o1, .o2]
    .ome[.e2, .e1] <- .curOme[.o2, .o1]
  }
  env$omega <- .ome
  .saemWarnDegenerateOmega(.ome, fixed = .eta[.eta$neta1 == .eta$neta2 & .eta$fix, "name"])
  # Always save the N-row (per-subject) etaMat so FOCEi post-processing
  # gets the correct number of rows, even for mixture models.
  env$.etaMatBase <- .mat2
  if (length(.ui$mixProbs) > 0) {
    .nMix <- length(.ui$mixProbs) + 1
    env$.etaMat <- .mat2[rep(seq_len(nrow(.mat2)), .nMix), , drop = FALSE]
  } else {
    env$.etaMat <- .mat2
  }
  env$etaObf <- data.frame(ID = seq_along(.mat2[, 1]), setNames(as.data.frame(.mat2), .etaNames), OBJI = NA)
  invisible()
}
#' Add Parameter History
#'
#' @param env saem fit environment
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.saemAddParHist <- function(env) {
  .saem <- env$saem
  .ui <- env$ui

  .allThetaNames <- .ui$saemParHistNames

  .m <- .saem$par_hist
  if (ncol(.m) > length(.allThetaNames)) {
    .m <- .m[, seq_along(.allThetaNames), drop = FALSE]
  }
  # a covariance-only run (.covRecomputeSa) has no iterations
  .ph <- data.frame(
    iter = seq_len(nrow(.m)),
    as.data.frame(.m),
    type = rep("Unscaled", nrow(.m)),
    check.names = FALSE
  )
  names(.ph) <- c("iter", .allThetaNames, "type")
  .ph <- .saemIovCollapseParHist(.ph, .uiIovEnv$iovTwoLevel)
  .cls <- class(.ph)
  # an nBurn="auto" fit records the burn-in it used
  .nBurn <- attr(.saem, "saem.cfg")$nPhase1
  attr(.cls, "niter") <- if (is.null(.nBurn)) env$saemControl$mcmc$niter[1] else .nBurn
  class(.ph) <- .cls
  assign("parHistData", .ph, envir = env)
  .as <- .saem$autoStop
  if (is.list(.as) && length(.as) > 0L) {
    for (.f in c("drift", "mcse", "tol")) {
      .v <- as.numeric(.as[[.f]])
      if (length(.v) >= length(.allThetaNames)) {
        .v <- setNames(.v[seq_along(.allThetaNames)], .allThetaNames)
      }
      .as[[.f]] <- .v
    }
    assign("saemAutoStop", .as, envir = env)
  }
  .sc <- .saem$saCovStop
  if (is.list(.sc) && length(.sc) > 0L) {
    assign("saemSaCovStop", .sc, envir = env)
  }
  .saemAddMcmcDiag(env)
}

#' Names for the per-phi-column MCMC traces
#'
#' `ui$saemParams` is ONE string -- `"params(tka,tcl,...)"` -- so a
#' `length(nm) == ncol(m)` check against it never holds.
#' `saemParamsToEstimate` is the character vector of the same names; parsing
#' the string is the fallback for a ui that lacks it.
#'
#' @param env nlmixr2 estimation environment
#' @return character vector of sampled-parameter names, or NULL
#' @noRd
#' @author Matthew L. Fidler
.saemPhiTraceNames <- function(env) {
  .nm <- tryCatch(env$ui$saemParamsToEstimate, error = function(e) NULL)
  if (is.character(.nm)) {
    return(.nm)
  }
  .s <- tryCatch(env$ui$saemParams, error = function(e) NULL)
  if (!is.character(.s) || length(.s) != 1L) {
    return(NULL)
  }
  trimws(strsplit(sub("^params\\(", "", sub("\\)$", "", trimws(.s))), ",")[[1]])
}

#' Surface saem's MCMC mixing diagnostics on the fit environment
#'
#' Per-iteration traces the C++ side records (`mcmcCloseIter()`, src/saem.cpp).
#' They exist because saem computed its acceptance rate and discarded it, so a
#' chain that had stopped moving looked exactly like one exploring properly.
#'
#' - `$mcmcAccept`  pooled acceptance rate per iteration, one column per kernel
#'   (`prior`, `rw`, `coord`).
#' - `$mcmcAcceptCol` kernel 3's acceptance rate PER SAMPLED PARAMETER.  Kernel
#'   3 proposes one coordinate at a time, so its acceptance is already a
#'   per-column quantity; `$mcmcAccept` pools it and hides a single parameter
#'   behaving differently from the rest.  A column near 1 while the others sit
#'   near their target is a coordinate whose proposals the likelihood is not
#'   rejecting -- its chain then explores the prior rather than the posterior.
#' - `$mcmcStuck`   fraction of SUBJECTS that accepted nothing that iteration.
#'   The one a pooled rate cannot show: a healthy-looking 0.3 is equally
#'   consistent with everyone at 0.3 and with half the population never moving.
#' - `$mcmcPhiSd`   pooled SD of each sampled parameter across subjects.
#' - `$mcmcPhiAcf`  lag-1 autocorrelation of each parameter against the previous
#'   iteration's draws.  The direct measure: 1.0 means the chain did not move.
#'
#' @param env nlmixr2 estimation environment
#' @return Nothing, called for side effects
#' @noRd
#' @author Matthew L. Fidler
.saemAddMcmcDiag <- function(env) {
  .saem <- env$saem
  .acc <- .saem$mcmcAccept
  if (!is.matrix(.acc) || nrow(.acc) == 0L) {
    return(invisible())
  }
  colnames(.acc) <- c("prior", "rw", "coord")[seq_len(ncol(.acc))]
  assign("mcmcAccept", .acc, envir = env)
  .stuck <- .saem$mcmcStuck
  if (is.matrix(.stuck) && ncol(.stuck) == 1L) {
    assign("mcmcStuck", as.numeric(.stuck[, 1]), envir = env)
  }
  .nm <- .saemPhiTraceNames(env)
  for (.f in c("mcmcPhiSd", "mcmcPhiAcf", "mcmcAcceptCol")) {
    .m <- .saem[[.f]]
    if (!is.matrix(.m) || nrow(.m) == 0L) {
      next
    }
    if (is.character(.nm) && length(.nm) == ncol(.m)) {
      colnames(.m) <- .nm
    }
    assign(.f, .m, envir = env)
  }
  .saemMcmcAcceptWarn(env)
  invisible()
}

#' Note in `$runInfo` a random-walk acceptance rate far from its target
#'
#' Judges the mean of the last 100 post-burn-in (`nEm`) iterations, so an
#' early-bad, late-good chain passes; fewer than 20 are too few to judge.  Kernel 1 (proposals from the population
#' distribution) is skipped: `rmcmc` does not scale it.
#'
#' @param env nlmixr2 estimation environment
#' @return the tail acceptance of the judged kernels, invisibly
#' @noRd
.saemMcmcAcceptWarn <- function(env) {
  .ctl <- env$saemControl
  .lim <- .ctl$mcmcAcceptWarn
  if (length(.lim) != 2L || anyNA(.lim) || isTRUE(.ctl$saemHoldPar)) {
    return(invisible())
  }
  .acc <- env$mcmcAccept
  .niter <- .ctl$mcmc$niter
  .n <- min(nrow(.acc), sum(.niter))
  .from <- max(.niter[1] + 1L, .n - 99L)
  .k <- intersect(c("rw", "coord"), colnames(.acc))
  if (.n - .from + 1L < 20L || length(.k) == 0L) {
    return(invisible())
  }
  .acc <- .acc[seq.int(.from, .n), .k, drop = FALSE]
  .r <- colMeans(.acc, na.rm = TRUE)
  .r <- .r[is.finite(.r)]
  .fmt <- function(w) {
    paste(sprintf("%s %.0f%%", names(.r)[w], 100 * .r[w]), collapse = ", ")
  }
  .lo <- .r < .lim[1]
  .hi <- .r > .lim[2]
  if (any(.lo)) {
    warning(sprintf("MCMC acceptance low (%s); try a smaller rmcmc", .fmt(.lo)), call. = FALSE)
  }
  if (any(.hi)) {
    warning(sprintf("MCMC acceptance high (%s); try a larger rmcmc", .fmt(.hi)), call. = FALSE)
  }
  invisible(.r)
}
#' Stochastic-approximation (Louis) FIM covariance for SAEM
#'
#' After the estimation iterations, a dedicated covariance phase (`nSaCov`
#' iterations, `src/saem.cpp`) holds the parameters at the converged estimate
#' (gain frozen at 0) and keeps resimulating the individual parameters from their
#' conditional distribution p(phi|y,theta_hat).  The per-iteration Louis
#' observed-information integrand is Monte-Carlo averaged into `saem$HaSa`, giving
#' a converged Fisher information decoupled from the cooling schedule (Monolix's
#' "stochastic approximation" standard errors; Kuhn & Lavielle 2005).  Its inverse
#' is the covariance in (theta, log-Omega-variance, log-sigma2) coordinates; a
#' delta-method Jacobian maps it to the reported scale.
#'
#' The complete-data score currently carries only the diagonal Omega (log-variance)
#' and a single residual variance, so a declared Omega block gets its diagonal
#' variances here and only single-endpoint additive residual SEs are surfaced.
#' @param env saem fit environment
#' @return named full covariance matrix `c(theta, om.<eta>, residual)`, or `NULL`
#' @noRd
.saemSaCov <- function(env) {
  .saemFimToCov(env$saem$HaSa, env)
}
#' Kernel FIM slots belonging to a `fix()`ed additive residual
#'
#' `src/saem.cpp` fills an endpoint's log-sigma2 slot whether or not that
#' endpoint's residual is `fix()`ed, but a fixed value is not estimated, so the
#' slot is dropped before inverting the same way a fixed theta's row is
#' (`calc.COV`'s variance block excludes it too).
#'
#' `nb_param = nphi1 + nlambda + nResidEp` with the residual slots LAST, so the
#' block starts at `.np - nendpnt` -- taken from the matrix itself rather than
#' from a theta+Omega row count, because dropping the wrong row here would
#' silently remove an Omega row instead.
#' @param .idf model `iniDf`
#' @param .predDf model `predDf`
#' @param .np FIM dimension
#' @return integer FIM positions to drop, possibly empty
#' @noRd
.saemFimFixedResidSlots <- function(.idf, .predDf, .np) {
  .nEp <- length(.predDf$cond)
  if (.nEp == 0L || .np <= .nEp) {
    return(integer(0))
  }
  .base <- .np - .nEp
  .base +
    which(vapply(
      seq_len(.nEp),
      function(.i) {
        .rows <- .idf[which(.idf$condition == paste(.predDf$cond[.i]) & !is.na(.idf$err)), , drop = FALSE]
        nrow(.rows) == 1L && isTRUE(.rows$fix)
      },
      logical(1)
    ))
}
#' The mixing-probability rows of a SAEM information matrix to report
#'
#' The kernel scores every free probability on the probability scale, in the
#' last `nMixP` rows.  A fixed one, or one not at its score zero (penalized), is
#' left out, and the fit's own block (`.mixCovAppendBlock()`) is used instead.
#' @param env saem fit environment
#' @param npCore the rows before the probabilities
#' @param nMixP how many rows the probabilities take
#' @return list(rows, names) of the rows to keep
#' @noRd
.saemFimMixProbRows <- function(env, npCore, nMixP) {
  .none <- list(rows = integer(0), names = character(0))
  .mp <- env$ui$mixProbs
  if (nMixP == 0L || length(.mp) != nMixP) {
    return(.none)
  }
  .saem <- env$saem
  .a <- .saemLinFimMixProbFree(.saem, env$ui, .saemLinFimMixW(.saem, nrow(.saem$mixWeights)))
  if (is.null(.a)) {
    return(.none)
  }
  list(rows = npCore + match(rownames(.a), .mp), names = rownames(.a))
}

#' Row layout of the structural-theta block of a SAEM information matrix
#'
#' `src/saem.cpp` orders the leading block of `Ha`/`HaSa` `[phi1 mu][phi0 mu]`
#' (mu-referenced thetas first, then thetas with no eta), not
#' `saemParamsToEstimate` order, and keeps a row for every `fix()`ed theta and
#' for the (fixed) pseudo-theta a non-mu-referenced eta gets at the end of
#' `saemParamsToEstimate`, which is a phi1 column like any other.  The order
#' comes from `saem.cfg$i1`/`i0`.  Without them (an old cached fit that
#' predates saving them, or a mu-referenced covariate that interleaves
#' coefficient names with the plain thetas) the rows follow
#' `saemParamsToEstimate` only when there is no phi0 theta; otherwise there is
#' no safe way to tell which rows are phi0, and reading them in model order
#' would give one parameter's information to another.
#' @param env saem fit environment
#' @return list(tn = parameter names in row order, fx = their fixed flags, phi0
#'   = the phi0 theta names), or `NULL` when the order cannot be verified
#' @noRd
.saemFimThetaLayout <- function(env) {
  .ui <- env$ui
  .pars <- .ui$saemParamsToEstimate
  .fixed <- .ui$saemFixed
  .saemCfg <- attr(env$saem, "saem.cfg")
  .i1 <- .saemCfg$i1
  .i0 <- .saemCfg$i0 # 0-based model-order phi indices
  .nStruct <- length(.i1) + length(.i0)
  if (!is.null(.i1) && .nStruct > 0L && .nStruct == length(.pars)) {
    .ord <- c(.i1, .i0) + 1L
    # a shared-eta component theta (#1296) has real information, not 1/gamma2_phi0
    .i0 <- setdiff(.i0, as.integer(env$saem$mixOwnPhi))
    return(list(tn = .pars[.ord], fx = .fixed[.ord], phi0 = .pars[.i0 + 1L]))
  }
  if (isTRUE(.saemCfg$nphi0 > 0L)) {
    return(NULL)
  }
  list(tn = .pars, fx = .fixed, phi0 = character(0))
}
#' Warn that a SAEM covariance leaves out its Omega rows
#'
#' Used when the etas cannot be matched one to one to the kernel's phi1
#' columns (for example a mixture that splits an eta, or occasion etas), so the
#' Omega rows of the Fisher information cannot be named.  They are left out of
#' the covariance rather than reported as `NA`, which would reject the whole
#' matrix.
#' @return invisibly `NULL`
#' @noRd
.saemOmegaRowsWarn <- function() {
  warning(
    "etas not matched to the SAEM Omega columns; Omega rows left out",
    call. = FALSE
  )
}
#' The `Gamma2_phi1` column of each eta
#'
#' The kernel's phi1 columns follow the model-order parameters that carry an
#' eta, which need not be the order the etas were declared in;
#' `ui$saemOmegaTrans` maps each eta to its column, as `.getSaemOmega()` uses it
#' to report Omega.
#' @param ui rxode2 ui
#' @param nphi1 number of phi1 columns (`ncol(Gamma2_phi1)`)
#' @return integer column of each eta, in eta order, or `NULL` when the map is
#'   not one column per eta
#' @noRd
.saemEtaPhi1Col <- function(ui, nphi1) {
  .t <- tryCatch(as.integer(ui$saemOmegaTrans), error = function(e) NULL)
  if (length(.t) == 0L || length(.t) != nphi1 || anyNA(.t) || !identical(sort(.t), seq_len(nphi1))) {
    return(NULL)
  }
  .t
}
#' FIM rows of fix()ed eta variances
#'
#' @param .idf the model's `iniDf`
#' @param .etaN eta names, in `.foceiEtaThetaMap()` order
#' @param .col each eta's phi1 column (`.saemEtaPhi1Col()`), or `NULL`
#' @param .nth number of structural-theta rows ahead of the log-variance rows
#' @return the log-variance rows of the fixed etas (possibly empty)
#' @noRd
.saemFimFixedOmegaRows <- function(.idf, .etaN, .col, .nth) {
  if (length(.col) == 0L || length(.col) != length(.etaN)) {
    return(integer(0))
  }
  .om <- .idf[!is.na(.idf$neta1) & .idf$neta1 == .idf$neta2, , drop = FALSE]
  .fix <- .etaN %in% .om$name[.om$fix]
  .nth + .col[.fix]
}
# largest relative Monte Carlo error of a standard error that still counts as
# resolved by the draws, and the fewest batches that can judge it
.saemFimMaxRelMcse <- 0.1
.saemFimMinBatch <- 4L

#' Relative Monte Carlo error of the standard errors from a SAEM information
#'
#' With little information left after the missing part is taken out (an `omega`
#' near 0, say), the draws' noise is as large as what is left, and a standard
#' error can be far too small although its matrix is positive definite.  The
#' spread of the batches' information gives each variance's error by the delta
#' method, `d(C) = -C d(I) C` (#2360).
#' @param .C the inverse of the kept rows of the information
#' @param .batch the kernel's `HaBatch`/`HaSaBatch`: one information per batch
#' @param .keep the kept rows
#' @param .tie group of each kept row; rows of one group estimate one parameter
#'   (`.saemIovCollapseCov()`), so they are judged by its tied standard error
#' @return relative error of each kept row's standard error; `Inf` with too few
#'   batches to judge, `NULL` for a fit saved without them
#' @noRd
.saemFimRelMcse <- function(.C, .batch, .keep, .tie = seq_along(.keep)) {
  if (is.null(.batch)) {
    return(NULL)
  }
  .nB <- dim(.batch)[3]
  if (.nB < .saemFimMinBatch) {
    return(rep(Inf, length(.keep)))
  }
  .grp <- unique(.tie)
  .a <- outer(.tie, .grp, "==") + 0
  if (length(.grp) < length(.tie)) {
    .C <- solve(crossprod(.a, solve(.C, .a)))
  }
  .d <- vapply(
    seq_len(.nB),
    function(.b) {
      .j <- crossprod(.a, matrix(.batch[.keep, .keep, .b], length(.keep)) %*% .a)
      diag(.C %*% .j %*% .C)
    },
    double(length(.grp))
  )
  .d <- matrix(.d, length(.grp))
  .rse <- apply(.d, 1L, stats::sd) / sqrt(.nB) / (2 * abs(diag(.C)))
  .rse[match(.tie, .grp)]
}
#' Group the information rows of a two-level IOV's pooled occasion variances
#' @param .n number of kept rows
#' @param .idx kept row of each parameter
#' @param .nm parameter names
#' @param .groups named list, IOV parameter -> its per-occasion eta names
#' @return group of each kept row
#' @noRd
.saemFimTie <- function(.n, .idx, .nm, .groups) {
  .tie <- seq_len(.n)
  for (.g in .groups) {
    .w <- .idx[.nm %in% paste0("om.", .g)]
    .tie[.w] <- .w[1]
  }
  .tie
}
#' Keep only what the draws resolve in a SAEM covariance
#'
#' @param .cov reported-scale covariance
#' @param .rse relative Monte Carlo error of each row's standard error, or `NULL`
#' @param .th names of the population parameters in `.cov`
#' @return `.cov` without its unresolved variance rows, which are named in the
#'   `unresolved` attribute, or a string when a population parameter is not
#'   resolved
#' @noRd
.saemFimResolved <- function(.cov, .rse, .th) {
  .bad <- rownames(.cov)[which(is.na(.rse) | .rse > .saemFimMaxRelMcse)]
  if (length(.bad) == 0L) {
    return(.cov)
  }
  .badTh <- .bad[.bad %in% .th]
  if (length(.badTh) > 0L) {
    return(paste("the draws do not resolve the SE of", paste(.badTh, collapse = ", ")))
  }
  .ok <- setdiff(rownames(.cov), .bad)
  .cov <- .cov[.ok, .ok, drop = FALSE]
  attr(.cov, "unresolved") <- .bad
  .cov
}
#' Say where the variance SEs the draws did not resolve came from
#' @param .bad unresolved variance parameters
#' @param .cov covariance after the linearized-FIM splice, whose `noisy`
#'   attribute names the rows the splice took over because of them
#' @param m the covariance method
#' @param .groups named list, IOV parameter -> its per-occasion eta names
#' @return nothing, called for the warnings
#' @noRd
.saemFimUnresolvedWarn <- function(.bad, .cov, m, .groups = NULL) {
  .show <- function(.nm) {
    for (.v in names(.groups)) {
      .nm[.nm %in% paste0("om.", .groups[[.v]])] <- paste0("om.", .v)
    }
    paste(unique(.nm), collapse = ", ")
  }
  .lin <- attr(.cov, "noisy")
  if (length(.lin) > 0L) {
    .covWarn(sprintf("\"%s\" draws too noisy; \"linFim\" SE for %s", m, .show(.lin)))
  }
  .none <- setdiff(.bad, rownames(.cov))
  if (length(.none) > 0L) {
    .covWarn(sprintf("\"%s\" draws too noisy; no SE for %s", m, .show(.none)))
  }
  invisible()
}
#' Invert a SAEM Fisher Information Matrix into a reported-scale covariance
#'
#' Shared by `covMethod="sa"` (converged FIM `saem$HaSa`) and `covMethod="fim"`
#' (the estimation-phase FIM `saem$Ha`).  Both are the observed information in
#' (theta, log-Omega-variance, log-sigma2) coordinates; this inverts and maps them
#' to the reported scale via a delta-method Jacobian.  The result is required to be
#' positive definite (a noisy/indefinite FIM gives why it was not, so the caller
#' can fall back to the linearized FIM).
#'
#' The kernel orders the leading structural-theta block `[phi1 mu][phi0 mu]`
#' (mu-referenced thetas first, then thetas with no eta), not
#' `saemParamsToEstimate` order, so the theta block is reordered from
#' `saem.cfg$i1`/`i0` (#906 defect 2).  A phi0 theta's mu information is
#' `1/gamma2_phi0`, a pseudo-variance the M-step decays toward 0 (a fixed effect
#' carried as a degenerate random effect); its rows/cols are dropped before
#' inverting rather than reported (#906 defect 1) -- the caller splices a real
#' SE in from the linearized FIM (`.saemSplicePhi0Theta`).
#' @param .H Fisher information matrix (nb_param x nb_param)
#' @param env saem fit environment
#' @param .batch the information of each batch of draws (`HaBatch`/`HaSaBatch`);
#'   `NULL` skips the check that the draws resolve the standard errors
#' @return named full covariance matrix `c(theta, om.<eta>, residual)`, or `NULL`
#' @noRd
.saemFimToCov <- function(.H, env, .batch = NULL) {
  .r <- .saemFimToCovReason(.H, env, .batch)
  if (is.character(.r)) NULL else .r
}
#' `.saemFimToCov()`, saying why when there is no covariance
#' @inheritParams .saemFimToCov
#' @return the covariance, or a string saying why there is none
#' @noRd
.saemFimToCovReason <- function(.H, env, .batch = NULL) {
  .ui <- env$ui
  .saem <- env$saem
  if (is.null(.H) || !is.matrix(.H) || nrow(.H) == 0L || !all(is.finite(.H)) || all(.H == 0)) {
    return("no finite information matrix")
  }
  .np <- nrow(.H) # original nb_param layout; every position below is keyed to this
  # a mixture's free probabilities take the last rows (#2286)
  .nMixP <- if (is.null(.saem$HaMixP)) 0L else as.integer(.saem$HaMixP)
  .npCore <- .np - .nMixP
  .lay <- .saemFimThetaLayout(env)
  .nth <- length(.lay$tn)
  if (is.null(.lay) || .nth == 0L || .np < .nth) {
    return("the information rows cannot be matched to the thetas")
  }
  .tn <- .lay$tn
  .fx <- .lay$fx
  .phi0Nm <- .lay$phi0
  # .tn is in the SAME raw row order as .H's leading structural block -- the
  # kernel keeps a row for a fix()ed theta too (nb_param in src/saem.cpp does
  # not subtract fixed thetas), so it stays UNFILTERED here (a fixed-filtered
  # .tn would misalign every later position with .H's actual rows); .idx
  # below is built from .ini, which already excludes fixed names, so a fixed
  # name's raw position in .tn is never selected on its own.
  #
  # Drop three kinds of row/col before inverting, all keyed to this ORIGINAL
  # (nb_param) layout, translated to the reduced matrix only at the very end
  # via .orig2sub:
  #  - the degenerate phi0 mu rows (#906 defect 1): a phi0 theta's mu
  #    information is 1/gamma2_phi0, a pseudo-variance the M-step decays
  #    toward 0 (a fixed effect carried as a degenerate random effect); as
  #    gamma2_phi0 -> 0 the marginal covariance of the surviving parameters
  #    (the Schur complement of the full inverse) converges to this reduced
  #    inverse anyway, since the correction term vanishes with
  #    1/gamma2_phi0 -> Inf.  The caller splices a real SE in from the
  #    linearized FIM (.saemSplicePhi0Theta).
  #  - the fixed theta rows: nothing to report for a known, not estimated,
  #    value.  A fix()ed additive residual's slot goes with them
  #    (.saemFimFixedResidSlots) -- the kernel fills it whether or not the
  #    value is estimated, so left in it both reported an SE (and a CI) for a
  #    fixed parameter and gave every other parameter the marginal instead of
  #    the conditional information.
  #  - a fix()ed eta variance's log-variance row (#2328): the kernel fills one
  #    for every phi1 eta, so left in it, like a fixed residual, gave the
  #    other parameters the marginal information.
  #  - any all-zero row: src/saem.cpp gives a non-additive endpoint's
  #    residual slot (and a general-log-likelihood endpoint) an exactly-zero
  #    row/col in every entry, which would make the full matrix singular
  #    (its column is zero too: Ha/HaSa is symmetric and d2logk/D11 never
  #    write a cross term into an excluded slot).
  .idf <- .ui$iniDf
  .predDf <- .ui$predDf
  .etaN <- tryCatch(.foceiEtaThetaMap(.ui)$etaNames, error = function(e) NULL)
  .nEta <- length(.etaN)
  .zeroRows <- which(apply(.H, 1L, function(.r) all(.r == 0)))
  .mixP <- .saemFimMixProbRows(env, .npCore, .nMixP)
  .omVar <- tryCatch(diag(as.matrix(.saem$Gamma2_phi1)), error = function(e) NULL)
  .col <- .saemEtaPhi1Col(.ui, length(.omVar))
  .drop <- Reduce(
    union,
    list(
      which(.fx),
      match(.phi0Nm, .tn),
      .zeroRows,
      .saemFimFixedResidSlots(.idf, .predDf, .npCore),
      .saemFimFixedOmegaRows(.idf, .etaN, .col, .nth),
      setdiff(.npCore + seq_len(.nMixP), .mixP$rows)
    )
  )
  .keep <- if (length(.drop) > 0L) seq_len(.np)[-.drop] else seq_len(.np)
  if (length(.keep) == 0L) {
    return("no estimated parameter has information")
  }
  .C <- suppressWarnings(tryCatch(solve(.H[.keep, .keep, drop = FALSE]), error = function(e) NULL))
  if (is.null(.C) || !all(is.finite(.C))) {
    return("the information matrix is singular")
  }
  .orig2sub <- rep(NA_integer_, .np)
  .orig2sub[.keep] <- seq_along(.keep)
  # structural theta block (natural scale; H[1:nth] rows are .tn)
  .ini <- .idf[is.na(.idf$err) & !is.na(.idf$ntheta) & !.idf$fix, "name"]
  if (length(.ui$mixProbs) > 0) {
    .ini <- .ini[!(.ini %in% .ui$mixProbs)]
  }
  .ini <- .ini[.ini %in% .tn]
  .idx <- match(.ini, .tn)
  .nm <- .ini
  .jac <- rep(1, length(.ini))
  # diagonal Omega block: log-variance -> variance, d(var)/d(log var) = var.  The
  # log-variance rows follow the phi1 columns, not the order the etas were declared
  # in, so each eta takes the row of its own column.
  if (.nEta > 0L && length(.col) == .nEta && .np >= .nth + length(.omVar)) {
    .idx <- c(.idx, .nth + .col)
    .nm <- c(.nm, paste0("om.", .etaN))
    .jac <- c(.jac, .omVar[.col])
  } else if (.nEta > 0L) {
    .saemOmegaRowsWarn()
  }
  # per-endpoint additive residual: src/saem.cpp lays out one log-sigma2 slot per
  # endpoint (in .predDf$cond order, matching resMat's rows) as the LAST nendpnt
  # rows of nb_param -- d(sd)/d(log sigma2) = 0.5 sd.  Only a PURE additive,
  # estimated endpoint has a real slot; any other endpoint's slot was dropped above
  # (all-zero row, or fix()ed) and simply has no surviving column to select here.
  # The base comes from .np, the same way .saemFimFixedResidSlots derives it, so
  # the row dropped and the row read are always the same one.
  .nEp <- length(.predDf$cond)
  if (.nEp > 0L && .npCore > .nEp) {
    .base <- .npCore - .nEp
    for (.i in seq_len(.nEp)) {
      .sub <- .orig2sub[.base + .i]
      if (is.na(.sub)) {
        next
      }
      .cond <- paste(.predDf$cond[.i])
      .rows <- .idf[which(.idf$condition == .cond & !is.na(.idf$err)), , drop = FALSE]
      if (nrow(.rows) != 1L || !identical(.rows$err, "add")) {
        next
      }
      .ares <- tryCatch(.saem$resMat[.i, 1], error = function(e) NA_real_)
      if (is.finite(.ares) && .ares > 0) {
        .idx <- c(.idx, .base + .i)
        .nm <- c(.nm, .rows$name)
        .jac <- c(.jac, 0.5 * .ares)
      }
    }
  }
  .idx <- c(.idx, .mixP$rows)
  .nm <- c(.nm, .mixP$names)
  .jac <- c(.jac, rep(1, length(.mixP$rows)))
  .sub <- .orig2sub[.idx]
  .have <- !is.na(.sub)
  .idx <- .sub[.have]
  .nm <- .nm[.have]
  .jac <- .jac[.have]
  .cov <- outer(.jac, .jac) * .C[.idx, .idx, drop = FALSE] # delta method to reported scale
  dimnames(.cov) <- list(.nm, .nm)
  # require a valid (finite, PD) covariance; otherwise let the caller fall back
  .g <- .covGuard(.cov)
  if (!.g$ok) {
    return(paste("the covariance", .g$reason))
  }
  .tie <- .saemFimTie(length(.keep), .idx, .nm, .uiIovEnv$iovTwoLevel)
  .saemFimResolved(.cov, .saemFimRelMcse(.C, .batch, .keep, .tie)[.idx], c(.ini, .mixP$names))
}
#' Splice linFim structural-theta SEs for phi0 (non-mu-referenced) parameters
#'
#' `.saemFimToCov` drops phi0 (no-eta) theta rows before inverting because their mu
#' information (`1/gamma2_phi0`) is decayed toward 0 and blows up their SE (#906
#' defect 1).  This recovers a real SE for those parameters from the linearized FIM
#' (`calc.COV`, which linearizes every structural theta directly, mu-referenced or
#' not) and splices it in block-diagonally, matching the existing variance-block
#' splice (`.saemSpliceLinFimVar`).  If there are no phi0 thetas this is a no-op.
#' @param .cov analytic fim/sa covariance (phi1 theta + whatever else it covers)
#' @param env saem fit environment
#' @return covariance with phi0 theta SEs spliced in, or `NULL` if a required
#'   splice could not be completed (the caller falls back to the linearized FIM)
#' @noRd
.saemSplicePhi0Theta <- function(.cov, env) {
  .ui <- env$ui
  .idf <- .ui$iniDf
  .allTheta <- .idf[is.na(.idf$err) & !is.na(.idf$ntheta) & !.idf$fix, "name"]
  if (length(.ui$mixProbs) > 0) {
    .allTheta <- .allTheta[!(.allTheta %in% .ui$mixProbs)]
  }
  .rn <- rownames(.cov)
  .miss <- .allTheta[!(.allTheta %in% .rn)]
  if (length(.miss) == 0L) {
    return(.cov)
  }
  .saem <- env$saem
  attr(.saem, "env") <- env
  .cm <- suppressWarnings(tryCatch(calc.COV(.saem), error = function(e) NULL))
  if (is.null(.cm) || inherits(.cm, "try-error")) {
    return(NULL)
  }
  .tn <- c(.ui$saemParamsToEstimate[!.ui$saemFixed], attr(.cm, "mixProbNames"))
  if (!identical(dim(.cm), c(length(.tn), length(.tn)))) {
    return(NULL)
  }
  dimnames(.cm) <- list(.tn, .tn)
  .miss <- .miss[.miss %in% .tn]
  if (length(.miss) == 0L) {
    return(.cov)
  }
  .saemSpliceBlock(.cov, .cm, .miss)
}
#' Append parameters a SAEM covariance does not have as their own block
#'
#' Both splices add the parameters the analytic FIM could not supply from the
#' linearized FIM block-diagonally, with zero cross-terms to the rows already
#' present (the linearized FIM is itself block-diagonal between the fixed-effect
#' and variance blocks, so no cross-term is discarded within a block).
#' @param .cov covariance to extend
#' @param .src covariance carrying the missing rows
#' @param .miss names to splice in (all present in `.src`)
#' @return `.cov` extended by the `.miss` block
#' @noRd
.saemSpliceBlock <- function(.cov, .src, .miss) {
  .rn <- rownames(.cov)
  .fn <- c(.rn, .miss)
  .full <- matrix(0, length(.fn), length(.fn), dimnames = list(.fn, .fn))
  .full[.rn, .rn] <- .cov
  .full[.miss, .miss] <- .src[.miss, .miss, drop = FALSE]
  .full
}
#' The linearized FIM's variance block (blocB), or `NULL`
#'
#' `calc.COV()` returns the structural-theta covariance with the inverted
#' variance block (all Omega variances/covariances + residual parameters) as its
#' `varCov` attribute.  This is the guarded accessor: `NULL` whenever `covFull`
#' is off, the linearization fails, or the block is missing/non-finite.
#' @param env saem fit environment
#' @return named variance covariance matrix, or `NULL`
#' @noRd
.saemLinFimVarBlock <- function(env) {
  if (!isTRUE(rxode2::rxGetControl(env$ui, "covFull", TRUE))) {
    return(NULL)
  }
  .saem <- env$saem
  attr(.saem, "env") <- env
  .cm <- suppressWarnings(tryCatch(calc.COV(.saem), error = function(e) NULL))
  if (is.null(.cm) || inherits(.cm, "try-error")) {
    return(NULL)
  }
  .vc <- attr(.cm, "varCov")
  if (is.null(.vc) || !is.matrix(.vc) || !all(is.finite(.vc))) {
    return(NULL)
  }
  .vc
}
#' Reported row order for a SAEM fim/sa covariance
#'
#' Structural thetas in `iniDf` order, then the Omega rows, then the residual
#' parameters in `iniDf` order, so the order does not depend on which rows the
#' splices happened to append.  Each name is classified from `iniDf` FIRST: a
#' theta or residual a user named `cov.tka`/`om.err` matches the Omega name
#' prefix as well, and a name landing in two groups would duplicate its row and
#' column and hand back a singular matrix.  Names no group claims keep their
#' original position, at the end.
#' @param .rn current covariance rownames
#' @param .idf model `iniDf`
#' @return `.rn` permuted -- the same set, each name exactly once
#' @noRd
.saemCovRowOrder <- function(.rn, .idf) {
  .thOrd <- .idf$name[!is.na(.idf$ntheta) & is.na(.idf$err)]
  .thOrd <- .thOrd[.thOrd %in% .rn]
  .resOrd <- .idf$name[!is.na(.idf$err)]
  .resOrd <- .resOrd[.resOrd %in% .rn]
  .omOrd <- .rn[grepl("^om\\.|^cov\\.", .rn) & !(.rn %in% c(.thOrd, .resOrd))]
  .ord <- unique(c(.thOrd, .omOrd, .resOrd))
  c(.ord, .rn[!(.rn %in% .ord)])
}
#' Is the fitted Omega diagonal (so the Louis Omega score is valid)?
#'
#' `d1_loggamma2_phi1` (`src/saem.cpp`) divides element-wise by the DIAGONAL of
#' `Gamma2_phi1`, so the analytic FIM's Omega information only describes a
#' diagonal Omega.  Asked of the fitted matrix rather than of the names
#' `calc.COV` built, because a `fix()`ed off-diagonal carries no `cov.` name
#' (`.foceiOmegaPairs` drops fixed elements) yet still invalidates the score.  An
#' unreadable Omega answers `FALSE`, which keeps the wholesale splice.
#' @param env saem fit environment
#' @return `TRUE` only when Omega is known to be diagonal
#' @noRd
.saemOmegaIsDiagonal <- function(env) {
  .om <- tryCatch(as.matrix(env$saem$Gamma2_phi1), error = function(e) NULL)
  if (!is.matrix(.om) || nrow(.om) == 0L || nrow(.om) != ncol(.om) || !all(is.finite(.om))) {
    return(FALSE)
  }
  nrow(.om) == 1L || !any(.om[upper.tri(.om)] != 0)
}
#' Splice the linearized-FIM variance block into a fim/sa covariance
#'
#' The analytic (simulation) FIM reliably covers theta + diagonal Omega + additive
#' residuals, but not off-diagonal Omega covariances or proportional/combined residual
#' error: `src/saem.cpp` gives a non-additive endpoint's residual slot an exactly-zero
#' row (`.saemFimToCov` drops it), so those parameters are taken from linFim's
#' `calc.COV` (blocB), which handles them via the marginal covariance.  Filling a
#' dropped slot from linFim is the intended design, not a leak (#1022).
#'
#' How much is taken depends on whether Omega is diagonal
#' (`.saemOmegaIsDiagonal`), because the Louis score divides by the DIAGONAL of
#' `Gamma2_phi1` only (`d1_loggamma2_phi1`, `src/saem.cpp`):
#'
#' * a non-diagonal Omega -- the analytic Omega information ignores the
#'   off-diagonals, so only the structural-theta block is kept and the WHOLE variance
#'   block comes from linFim.
#' * a diagonal Omega -- the analytic FIM covers every Omega variance correctly, so
#'   only the variance parameters it could not supply are spliced in.  Replacing the
#'   whole block here used to hand back linFim's marginal Omega SEs instead, which a
#'   near-singular residual pair inflates by orders of magnitude (#1022).
#'
#' Models the analytic FIM already covers in full are returned unchanged.
#' @param .cov analytic fim/sa covariance (theta + whatever variance params it covers)
#' @param env saem fit environment
#' @param .unres variance rows left out of `.cov` because the draws do not resolve
#'   them (`.saemFimResolved()`)
#' @return covariance with the linFim variance block spliced in, or `.cov`
#'   unchanged; its `noisy` attribute names the rows taken only because of `.unres`
#' @noRd
.saemSpliceLinFimVar <- function(.cov, env, .unres = NULL) {
  .vc <- .saemLinFimVarBlock(env)
  if (is.null(.vc)) {
    return(.cov)
  }
  .vn <- colnames(.vc)
  .rn <- rownames(.cov)
  .miss <- .vn[!(.vn %in% .rn)]
  if (length(.miss) == 0L) {
    return(.cov)
  } # analytic already covers the variance block
  if (.saemOmegaIsDiagonal(env)) {
    # diagonal Omega: keep the analytic block (and its theta cross-terms) and splice
    # only the missing residual parameters
    .full <- .saemSpliceBlock(.cov, .vc, .miss)
    attr(.full, "noisy") <- .miss[.miss %in% .unres]
    return(.full)
  }
  # keep the simulation structural-theta block; take the whole variance block from
  # linFim.  Which rows are thetas comes from iniDf, not from an "om./cov." name
  # prefix: a structural theta a user happened to name cov.tka matches that prefix
  # and would be dropped from the reported covariance entirely.
  .idf <- env$ui$iniDf
  .thNm <- .idf$name[!is.na(.idf$ntheta) & is.na(.idf$err)]
  .th <- .rn[.rn %in% .thNm & !(.rn %in% .vn)]
  .fn <- c(.th, .vn)
  .full <- matrix(0, length(.fn), length(.fn), dimnames = list(.fn, .fn))
  if (length(.th) > 0L) {
    .full[.th, .th] <- .cov[.th, .th, drop = FALSE]
  }
  .full[.vn, .vn] <- .vc
  if (all(.miss %in% .unres)) {
    attr(.full, "noisy") <- .vn
  }
  .full
}

#' Calculate the covariance term
#'
#' @param env saem environment
#' @return nothing, adds $cov to environment if calculated
#' @author Matthew L. Fidler
#' @noRd
.saemCalcCov <- function(env) {
  .ui <- env$ui
  .req <- rxode2::rxGetControl(.ui, "covMethod", "linFim")
  if (identical(.req, "")) {
    return(invisible())
  }
  .fb <- .covFallbackOf(list(covFallback = rxode2::rxGetControl(.ui, "covFallback", NULL)), "saemControl")
  .chain <- c(.req, .fb[[.req]])
  if (identical(.req, "analytic")) {
    # the analytic observed-information covariance is computed post-fit
    # (.saemInstallAnalyticCov, once the fit object exists); its fallbacks are computed
    # now as the ready covariance
    assign(".saemCovAnalyticPending", TRUE, envir = env)
    .chain <- .chain[-1L]
    if (identical(.chain[1], "linFim")) rxode2::rxAssignControlValue(.ui, "covMethod", "linFim")
  }
  .acc <- new.env(parent = emptyenv())
  .acc$tried <- list()
  for (.i in seq_along(.chain)) {
    .next <- if (.i < length(.chain)) .chain[.i + 1L] else NA_character_
    .done <- .saemCovRung(env, .chain[.i], .next)
    .covTriedAdd(.acc, .chain[.i], if (.done) "used" else "not usable")
    if (.done) {
      break
    }
  }
  if (length(.acc$tried) > 0L) {
    env$covTried <- do.call(rbind, .acc$tried)
  }
  invisible()
}

#' What a SAEM covariance falls back to, for its messages
#' @param nxt the next method, or `NA`
#' @return description
#' @noRd
.saemCovNextText <- function(nxt) {
  if (is.na(nxt)) {
    return("no covariance")
  }
  switch(nxt, linFim = "the linearized FIM", Ha = "the SAEM information matrix", sprintf("covMethod=\"%s\"", nxt))
}

#' One SAEM covariance method of the walk in `.saemCalcCov()`
#'
#' "sa" and "fim" invert a SAEM observed-information matrix with linFim splices;
#' "linFim" the linearized FIM; "Ha" (and the "r,s", "r" and "s" requests) the theta
#' block of the SAEM information matrix.
#' @param env fit environment
#' @param m the method
#' @param nxt the method it falls back to, `NA` for none
#' @return whether the walk is done (a covariance installed, or none possible)
#' @noRd
.saemCovRung <- function(env, m, nxt) {
  .ui <- env$ui
  if (m %in% c("sa", "fim")) {
    if (.saemGeneralLik(.ui)) {
      # The complete-data Louis FIM behind "sa"/"fim" subtracts the information lost
      # to the latent eta as Var[score], estimated from a handful of MCMC chains.  A
      # general log-likelihood endpoint carries no residual error to anchor that, and
      # measured against an exact marginal likelihood the result is several-fold too
      # small, where the linearized FIM is close.
      message(sprintf(
        "covMethod=\"%s\" is not supported with a general likelihood; using %s",
        m,
        .saemCovNextText(nxt)
      ))
      if (identical(nxt, "linFim")) {
        rxode2::rxAssignControlValue(.ui, "covMethod", "linFim")
      }
      return(FALSE)
    }
    # Both invert a SAEM observed-information matrix (.saemFimToCov): "sa" uses the
    # converged fixed-theta FIM (saem$HaSa), "fim" the estimation-phase FIM (saem$Ha).
    .src <- if (identical(m, "sa")) c("HaSa", "HaSaBatch") else c("Ha", "HaBatch")
    .H <- env$saem[[.src[1]]]
    .cov <- .unres <- NULL
    .why <- "could not be computed"
    nlmixrWithTiming("covariance", {
      .cov <- .saemFimToCovReason(.H, env, env$saem[[.src[2]]])
      .unres <- attr(.cov, "unresolved")
      if (is.character(.cov)) {
        .why <- sprintf("could not be computed (%s)", .cov)
        .cov <- NULL
      }
      # phi0 (non-mu-referenced) thetas were dropped in .saemFimToCov (their mu
      # information is degenerate); splice a real SE in from the linearized FIM.
      if (!is.null(.cov)) {
        .cov <- .saemSplicePhi0Theta(.cov, env)
      }
      # off-diagonal Omega / proportional-combined residuals are not reliably in the
      # analytic FIM; splice those from linFim's variance block (blocB).
      if (!is.null(.cov)) {
        .cov <- .saemSpliceLinFimVar(.cov, env, .unres)
      }
      # the splices add blocks .saemFimToCov never checked
      if (!is.null(.cov)) {
        .noisy <- attr(.cov, "noisy")
        .g <- .saemCovGuard(.cov)
        .why <- sprintf("could not be computed (the covariance with its spliced rows %s)", .g$reason)
        .cov <- if (.g$ok) structure(.g$cov, noisy = .noisy) else NULL
      }
    })
    if (!is.null(.cov)) {
      .saemFimUnresolvedWarn(.unres, .cov, m, .uiIovEnv$iovTwoLevel)
      # the kernel's Fisher information (and so .saemFimToCov's row order) is
      # [phi1 mu][phi0 mu], not iniDf/model order -- reorder the reported theta
      # block back to iniDf order so it does not depend on which parameters
      # happen to be mu-referenced (names carry identity everywhere this cov
      # is consumed, but a predictable row order is still worth keeping).  The
      # variance rows are ordered the same way, so the order does not depend on
      # which rows the two splices happened to append either.
      .ord <- .saemCovRowOrder(rownames(.cov), .ui$iniDf)
      .cov <- .cov[.ord, .ord, drop = FALSE]
      # finalization needs a structural-theta cov; stash the full matrix and install
      # it after the fit is built (.saemInstallFullCov).  The control covMethod is reset
      # to its default during finalization, so record the intended label separately.
      # two-level IOV: tie the per-occasion `om.rx.<iov>.<k>` copies (no-op
      # otherwise) before the theta block is taken, since tying moves it too
      .cov <- .saemIovCollapseCov(.cov, .uiIovEnv$iovTwoLevel)
      .rn <- rownames(.cov)
      .keep <- !grepl("^om\\.|^cov\\.", .rn) & !(.rn %in% .ui$iniDf$name[!is.na(.ui$iniDf$err)])
      env$cov <- .cov[.rn[.keep], .rn[.keep], drop = FALSE]
      .saemMixCovPreRotated(env)
      assign(".saemFullCov", .cov, envir = env)
      assign(".saemCovMethod", m, envir = env)
      env$covMethod <- m
      return(TRUE)
    }
    message(sprintf("covMethod=\"%s\" %s; using %s", m, .why, .saemCovNextText(nxt)))
    if (identical(nxt, "linFim")) {
      rxode2::rxAssignControlValue(.ui, "covMethod", "linFim")
    }
    return(FALSE)
  }
  .done <- FALSE
  nlmixrWithTiming("covariance", {
    .tn <- .ui$saemParamsToEstimate[!.ui$saemFixed]
    if (identical(m, "linFim") && length(.tn) == 0) {
      .covWarn("no population parameters in the model, no covariance matrix calculated")
      env$cov <- NULL
      env$covMethod <- "none"
      .done <- TRUE
    } else if (identical(m, "linFim")) {
      .r <- .saemLinFimCov(env, .tn, nxt)
      if (!is.null(.r)) {
        .saemInstallThetaCov(env, .r)
        .done <- TRUE
      }
    } else {
      .r <- .saemHaThetaCov(env)
      if (is.character(.r)) {
        .covRejectWarn(env, .saemHaThetaName, .r)
      } else {
        .saemInstallThetaCov(env, .r)
        .done <- TRUE
      }
    }
  })
  .done
}

# saemControl(covMethod = "r,s"/"r"/"s") computes no R or S matrix: it inverts
# the theta block of the estimation-phase information Ha (.saemHaThetaCov), so
# that covariance carries its own name, never an FD one.  "|.|" marks the block
# repaired by sqrtm(Ha %*% Ha) before inverting, as "|r|" does for R.
.saemHaThetaName <- "Ha"
.saemHaThetaRepairedName <- "|Ha|"

#' Check the identified block of a SAEM covariance
#'
#' A linearized FIM marks a parameter it cannot identify with an `NA` row and
#' column (`.nlmixr2RobustCov()`), which the output keeps as a missing
#' standard error; every other entry must pass `.covGuard()`.
#' @param cov candidate covariance matrix
#' @return list(ok, cov = `cov` with its identified block symmetrized, reason)
#' @noRd
.saemCovGuard <- function(cov) {
  if (!is.matrix(cov) || nrow(cov) != ncol(cov)) {
    return(list(ok = FALSE, cov = NULL, reason = "could not be computed"))
  }
  .id <- which(!is.na(diag(cov)))
  .g <- .covGuard(cov[.id, .id, drop = FALSE])
  if (.g$ok) {
    cov[.id, .id] <- .g$cov
  }
  list(ok = .g$ok, cov = cov, reason = .g$reason)
}

#' Warn that the linearized-FIM covariance was not used
#' @param why what happened to it
#' @param nxt the method the walk tries next, `NA` for none
#' @return invisibly `NULL`
#' @noRd
.saemLinFimWarn <- function(why, nxt) {
  .covWarn(sprintf("\"linFim\" %s; %s", why, if (is.na(nxt)) "none installed" else sprintf("trying \"%s\"", nxt)))
}

#' The SAEM linearized-FIM covariance (`calc.COV()`), if it is usable
#'
#' Warns when it is not, in which case the caller falls back to
#' `.saemHaThetaCov()`.
#' @param env saem fit environment
#' @param tn the free parameters `calc.COV()` returns rows for
#' @return list(cov, label, varCov = calc.COV's variance block), or `NULL`
#' @noRd
.saemLinFimCov <- function(env, tn, nxt = "Ha") {
  .saem <- env$saem
  attr(.saem, "env") <- env
  ## the FIM linearization (calc.COV) can be ill-conditioned / non-symmetric
  ## (e.g. some delay differential equation models); fall back to the SAEM
  ## information matrix rather than aborting the whole fit.
  .covm <- try(calc.COV(.saem), silent = TRUE)
  if (inherits(.covm, "try-error")) {
    .saemLinFimWarn("failed", nxt)
    return(NULL)
  }
  # .covm may have NA rows/columns for ill-identified parameters; validate only
  # the well-identified submatrix (.nlmixr2RobustCov()).
  # a mixture's free probabilities come after the thetas
  tn <- c(tn, attr(.covm, "mixProbNames"))
  .rep <- if (identical(dim(.covm), rep(length(tn), 2L))) .saemCovRepair(.covm, partial = TRUE) else NULL
  .g <- if (!is.null(.rep)) .saemCovGuard(.rep$mat) else NULL
  if (!isTRUE(.g$ok)) {
    .saemLinFimWarn("not usable", nxt)
    return(NULL)
  }
  .cov <- .g$cov
  dimnames(.cov) <- list(tn, tn)
  # a mixture's covariance between the rows and the variance block
  .cross <- attr(.covm, "crossCov")
  if (!is.null(.cross) && !.rep$sqrtm) {
    rownames(.cross) <- tn
  } else {
    .cross <- NULL
  }
  list(
    cov = .cov,
    label = if (.rep$sqrtm) "|linFim|" else "linFim",
    varCov = attr(.covm, "varCov"),
    crossCov = .cross
  )
}

#' Covariance from the theta block of SAEM's estimation-phase information `Ha`
#'
#' The inverse of the rows of `Ha` that belong to the free mu-referenced
#' thetas, labelled by their kernel row order (`.saemFimThetaLayout()`).  It
#' leaves out their cross-information with the Omega and residual parameters,
#' so it is the covariance conditional on those; it is neither an R nor an S
#' matrix.  A phi0 theta's row holds the pseudo-information `1/gamma2_phi0`
#' that the M-step drives toward infinity (#906), so a phi0 theta is left out
#' and has no standard error.
#' @param env saem fit environment
#' @return list(cov, label, phi0 = the free phi0 thetas left out), or a
#'   `.covGuard()`-style reason when there is no usable covariance
#' @noRd
.saemHaThetaCov <- function(env) {
  .lay <- .saemFimThetaLayout(env)
  .H <- env$saem$Ha
  if (is.null(.lay) || !is.matrix(.H) || nrow(.H) < length(.lay$tn)) {
    return("has information rows not matching the thetas")
  }
  .keep <- which(!.lay$fx & !(.lay$tn %in% .lay$phi0))
  if (length(.keep) == 0L) {
    return("has no estimated mu-referenced theta")
  }
  .h <- .H[.keep, .keep, drop = FALSE]
  .rep <- .saemCovRepair(.h)
  if (is.null(.rep)) {
    return(.covGuard(.h)$reason)
  }
  .cov <- tryCatch(solve(.rep$mat), error = function(e) NULL)
  .g <- .covGuard(.cov)
  if (!.g$ok) {
    return(.g$reason)
  }
  .tn <- .lay$tn[.keep]
  # a repaired block already warns through its label
  if (!.rep$sqrtm && any(.saemFimRelMcse(.g$cov, env$saem$HaBatch, .keep) > .saemFimMaxRelMcse)) {
    .covWarn(sprintf("\"%s\" draws too noisy; SEs may be too small", .saemHaThetaName))
  }
  .cov <- .g$cov
  dimnames(.cov) <- list(.tn, .tn)
  list(
    cov = .cov,
    label = if (.rep$sqrtm) .saemHaThetaRepairedName else .saemHaThetaName,
    phi0 = .lay$tn[!.lay$fx & .lay$tn %in% .lay$phi0]
  )
}

#' Mark a SAEM covariance's mixing-probability rows as on the reported scale
#'
#' saem estimates the probabilities themselves, not their log-odds, so the
#' finalization must not rotate them.
#' @param env saem fit environment, with `env$cov` installed
#' @return nothing, called for side effects
#' @noRd
.saemMixCovPreRotated <- function(env) {
  if (any(rownames(env$cov) %in% env$ui$mixProbs)) {
    env$.mixCovPreRotated <- TRUE
  }
  invisible()
}

#' Install a theta-shaped SAEM covariance for the output finalization
#'
#' Installs the structural-theta block as `env$cov` under `r$label`; a linFim
#' result with a finite variance block also stashes the full theta + residual +
#' Omega matrix for `.saemInstallFullCov()`.
#' @param env saem fit environment
#' @param r a `.saemLinFimCov()` or `.saemHaThetaCov()` result
#' @return nothing, called for side effects
#' @noRd
.saemInstallThetaCov <- function(env, r) {
  .ui <- env$ui
  .idf <- .ui$iniDf
  .ini <- paste(.idf$name[is.na(.idf$err) & !is.na(.idf$ntheta) & !.idf$fix])
  # a mixing probability is kept when the covariance estimated it jointly
  .ini <- .ini[.ini %in% rownames(r$cov)]
  env$cov <- r$cov[.ini, .ini, drop = FALSE] # structural-theta block
  .saemMixCovPreRotated(env)
  env$covMethod <- r$label
  # covFull: assemble the full theta + residual + Omega block-diagonal cov
  # (calc.COV attaches the variance block as "varCov").  The shared output
  # finalization expects a theta-dimensioned cov, so stash the full matrix and
  # install it AFTER the fit is built (.saemInstallFullCov), mirroring focei;
  # the label it was computed under goes with it.  Only linFim has one: the
  # Ha theta block is never paired with linFim's variance block.
  .vc <- r$varCov
  if (isTRUE(rxode2::rxGetControl(.ui, "covFull", TRUE)) && is.matrix(.vc) && all(is.finite(.vc))) {
    .vn <- colnames(.vc)
    .fn <- c(.ini, .vn)
    .full <- matrix(0, length(.fn), length(.fn), dimnames = list(.fn, .fn))
    .full[.ini, .ini] <- env$cov
    .full[.vn, .vn] <- .vc
    .cr <- r$crossCov
    if (is.matrix(.cr)) {
      .cr <- .cr[.ini, .vn, drop = FALSE]
      .cr[!is.finite(.cr)] <- 0 # an unidentified theta's row
      .full[.ini, .vn] <- .cr
      .full[.vn, .ini] <- t(.cr)
    }
    # two-level IOV: the K per-occasion columns are ONE variance, so they
    # appear K times here under their internal `om.rx.<iov>.<k>` names.
    # Contract them (no-op when the fit did not take that path).
    .full <- .saemIovCollapseCov(.full, .uiIovEnv$iovTwoLevel)
    assign(".saemFullCov", .full, envir = env)
    assign(".saemCovMethod", r$label, envir = env)
  }
  if (length(r$phi0) > 0L) {
    # the thetas without an SE are the NA rows of the parameter table
    .pre <- sprintf("no \"%s\" SE for non-mu-referenced theta(s) ", r$label)
    .covWarn(paste0(.pre, .vaeTruncList(r$phi0, prefix = .pre, budget = .covWarnWidth)))
  }
  if (r$label %in% c("|linFim|", .saemHaThetaRepairedName)) {
    .covRepairWarn(.covUnrepaired(r$label), r$label)
  }
  invisible()
}

#' Factor a SAEM covariance or information matrix, repairing one that is not
#' positive definite
#'
#' `chol()`, else the `|x|` rung of the native covariance step (`covAccept_()`),
#' which refuses a non-finite or numerically rank-deficient matrix.
#' @param x square matrix
#' @param partial factor only its identified (finite-diagonal) submatrix, see
#'   `.nlmixr2CholPartial()`
#' @return list(mat = `x` itself or its repair, sqrtm = whether it was
#'   repaired), or `NULL` when both fail
#' @noRd
.saemCovRepair <- function(x, partial = FALSE) {
  .ch <- if (partial) .nlmixr2CholPartial(x) else try(chol(x), silent = TRUE)
  if (!inherits(.ch, "try-error") && all(is.finite(.ch))) {
    return(list(mat = x, sqrtm = FALSE))
  }
  .a <- .covAbs(x)
  if (is.null(.a)) {
    return(NULL)
  }
  list(mat = .a$M, sqrtm = !identical(.a$type, ""))
}


#' Get the likelihood name for SAEM
#'
#' @param nnodesGq Number of nodes for Gaussian Quadrature
#' @param nsdGq Number of standard deviations to expand around for
#'   Guassian Quadrature
#' @return Name of the likelihood function
#' @author Matthew L. Fidler
#' @noRd
.saemGetLikName <- function(nnodesGq, nsdGq) {
  if (nnodesGq == 1) {
    paste0("laplace", nsdGq)
  } else {
    paste0("gauss", nnodesGq, "_", nsdGq)
  }
}

#' The `c(nnodesGq, nsdGq)` a `.saemGetLikName()` name encodes, or `NULL` for any other name
#' @noRd
.saemParseLikName <- function(type) {
  .regL <- rex::rex(start, "laplace", capture(.regNum), end)
  .regG <- rex::rex(start, "gauss", capture(.regNum), "_", capture(.regNum), end)
  if (regexpr(.regL, type, perl = TRUE) != -1) {
    c(1, as.numeric(sub(.regL, "\\1", type, perl = TRUE)))
  } else if (regexpr(.regG, type, perl = TRUE) != -1) {
    as.numeric(c(sub(.regG, "\\1", type, perl = TRUE), sub(.regG, "\\2", type, perl = TRUE)))
  }
}

#' Calculate the likelihood and the time
#'
#' @param saem saem object
#' @param nnodesGq Number of nodes for Gaussian Quadrature
#' @param nsdGq Number of standard deviations for Gaussian Quadrature
#' @return List of likelihood cauclation time and named objective function value
#' @author Matthew L. Fidler
#' @noRd
.saemCalcLikelihoodTime <- function(saem, nnodesGq, nsdGq, phiM) {
  .likTime <- proc.time()
  .saemObf <- calc.2LL(saem, nnodes.gq = nnodesGq, nsd.gq = nsdGq, phiM)
  .rn <- .saemGetLikName(nnodesGq, nsdGq)
  .likTime <- proc.time() - .likTime
  .likTime <- .likTime["elapsed"]
  list(.likTime, setNames(.saemObf, .rn))
}

#' Calculate the likelihood if requested
#'
#' @param env saem environment
#' @param ...  Other arguments
#' @return Nothing, assigns .saemObf and .likTime in environment
#' @author Matthew L. Fidler
#' @noRd
.saemCalcLikelihood <- function(env, ...) {
  .ui <- env$ui
  env$adjObf <- rxode2::rxGetControl(.ui, "adjObf", TRUE)
  .saem <- env$saem
  .saemCfg <- attr(.saem, "saem.cfg")
  # N x nmc x niter x nphi, kept in memory by the C++ fit (#1276)
  env$phiM <- .saem$phiM
  .saem$phiM <- NULL
  env$saem <- .saem
  .likTime <- 0
  .obf <- rxode2::rxGetControl(.ui, "logLik", FALSE)
  .nnodesGq <- rxode2::rxGetControl(.ui, "nnodesGq", 3)
  # saemControl() stores this as nsdGq; the old "nsd.gq" spelling never matched,
  # so a user-supplied nsdGq was silently ignored
  .nsdGq <- rxode2::rxGetControl(.ui, "nsdGq", 1.6)
  if (is.na(.obf)) {
    .saemObf <- NA_real_
  } else if (is.null(.obf)) {
    .tmp <- .saemCalcLikelihoodTime(.saem, .nnodesGq, .nsdGq, env$phiM)
    .likTime <- .tmp[[1]]
    .saemObf <- .tmp[[2]]
  } else if (is(.obf, "logical")) {
    if (is.na(.obf)) {
      .saemObf <- NA_real_
    } else if (.obf) {
      .tmp <- .saemCalcLikelihoodTime(.saem, .nnodesGq, .nsdGq, env$phiM)
      .likTime <- .tmp[[1]]
      .saemObf <- .tmp[[2]]
    } else {
      .saemObf <- NA_real_
    }
  } else if (is(.obf, "numeric")) {
    .saemObf <- .obf
  }
  env$objective <- .saemObf
  env$.likTime <- .likTime
}

#' Convert the saem options to focei options
#' @param env saem environment that has `$saemControl` assigns focei control to `$control`
#' @return Nothing called for side effects
#' @author Matthew L. Fidler
#' @noRd
.saemControlToFoceiControl <- function(env, assign = TRUE) {
  .saemControl <- env$saemControl
  # For mixture models the env$.etaMat is the replicated (N*nMix)-row matrix
  # used internally during SAEM.  For the FOCEi post-processing step we need
  # exactly N rows (one per subject).  env$.etaMatBase always holds the
  # N-row version, falling back to env$.etaMat for non-mixture models.
  .etaForFocei <- if (exists(".etaMatBase", envir = env, inherits = FALSE)) {
    env$.etaMatBase
  } else {
    env$.etaMat
  }
  # saem substitutes fixed thetas as saemControl(literalFix=) says (a control
  # saved before that option existed has none, and saem did not substitute
  # them then) and never substitutes fixed residual parameters
  # (saemControl() has no literalFixRes)
  .foceiControl <- .foceiOwnEtaControl(
    .saemControl,
    .etaForFocei,
    scaleTo = 0,
    skipCov = env$ui$foceiSkipCov,
    literalFix = isTRUE(.saemControl$literalFix),
    literalFixRes = FALSE,
    indTolRelax = .saemControl$indTolRelax,
    resetThetaP = 0,
    resetThetaFinalP = 0,
    # the objective and output passes evaluate the prior saem estimated under
    priorMethod = if (is.null(.saemControl$priorMethod)) "auto" else .saemControl$priorMethod,
    est = "saem"
  )
  if (exists(".etaMat", envir = env, inherits = FALSE)) {
    rm(list = ".etaMat", envir = env)
  }
  if (exists(".etaMatBase", envir = env, inherits = FALSE)) {
    rm(list = ".etaMatBase", envir = env)
  }
  if (assign) {
    env$control <- .foceiControl
  }
  .foceiControl
}

#' @export
#' @rdname nmObjGetFoceiControl
nmObjGetFoceiControl.saem <- function(x, ...) {
  .env <- x[[1]]
  .saemControlToFoceiControl(.env, assign = FALSE)
}

#' The fit-header text that names a saem fit's objective function
#'
#' @param type objective function type: a row name of the fit's `$objDf`
#' @return the text; a type it cannot describe is an error
#' @noRd
.saemExtraText <- function(type) {
  .t <- tolower(type)
  if (.t == "focei") {
    return(crayon::silver$italic("OBJF by FOCEi approximation"))
  }
  if (.t == "foce") {
    return(crayon::silver$italic("OBJF by FOCE approximation"))
  }
  if (.t == "fo") {
    return(crayon::silver$italic("OBJF by FO approximation"))
  }
  if (.t == "imp") {
    return(crayon::silver$italic("OBJF by importance sampling (IMP)"))
  }
  if (.t == "impmap") {
    return(crayon::silver$italic("OBJF by importance sampling (IMPMAP)"))
  }
  if (type == "") {
    return(crayon::silver$italic("OBJF not calculated"))
  }
  .q <- .saemParseLikName(type)
  if (is.null(.q)) {
    stop("the saem fit has no description of objective function '", type, "'", call. = FALSE)
  }
  crayon::silver$italic(sprintf(
    "OBJF by %s",
    paste0(
      ifelse(.q[1] == 1, "Laplacian (n.sd=", sprintf("Gaussian Quadrature (n.nodes=%s, n.sd=", .q[1])),
      .q[2],
      ")"
    )
  ))
}

#' Set the extra text for saem
#'
#' @param .env saem environment
#' @param type objective function type
#' @return Nothing, called for side effects
#' @author Matthew L. Fidler
#' @noRd
.setSaemExtra <- function(.env, type) {
  if (inherits(.env, "nlmixr2FitData")) {
    .env <- .env$env
  }
  .env$extra <- .saemExtraText(type)
  invisible()
}

#' Install the stashed full SAEM covariance (theta + residual + Omega) on the fit
#'
#' The shared output finalization expects a theta-dimensioned covariance, so
#' `.saemCalcCov` stashes the full named matrix in `.saemFullCov` and installs the
#' structural-theta block for finalization.  This swaps in the full matrix as
#' `fit$cov` afterward, under the label `.saemCalcCov` computed it with, and
#' refreshes the parameter table, mirroring focei's `.foceiInstallAnalyticCov`.
#' @param fit saem fit (or its environment)
#' @return nothing, called for side effects
#' @noRd
.saemInstallFullCov <- function(fit) {
  .env <- .setCovEnv(fit)
  if (!is.environment(.env) || !exists(".saemFullCov", envir = .env, inherits = FALSE)) {
    return(invisible())
  }
  # the label recorded with the stash; the control covMethod is reset during
  # finalization
  .m <- get0(".saemCovMethod", envir = .env, inherits = FALSE)
  if (!.covIsName(.m)) {
    .m <- "linFim"
  }
  # the theta-block SEs are already in the parameter table; surface the residual
  # (error-model theta) SEs, which are missing there (Omega variances are reported
  # as BSV, with their SEs available in $cov)
  .covInstall(
    .env,
    get(".saemFullCov", envir = .env),
    .m,
    what = .covFullName(.m),
    stash = FALSE,
    refresh = "missing"
  )
  invisible()
}

#' Install the analytic FOCEI covariance on a SAEM fit (post-fit)
#'
#' `covMethod="analytic"` computes the linearized FIM as the ready fallback
#' during estimation (`.saemCalcCov`) and flags the analytic attempt.  Once the
#' fit object exists this computes the FOCEI analytic observed-information
#' covariance at the converged SAEM estimates and installs it (PD-guarded),
#' keeping the `linFim` covariance recoverable via `covList`.  On any failure it
#' warns and keeps the linearized FIM.
#' @param fit saem fit (or its environment)
#' @return nothing, called for side effects
#' @noRd
.saemInstallAnalyticCov <- function(fit) {
  .env <- .setCovEnv(fit)
  if (
    !is.environment(.env) ||
      !isTRUE(tryCatch(get(".saemCovAnalyticPending", envir = .env, inherits = FALSE), error = function(e) FALSE))
  ) {
    return(invisible())
  }
  .r <- tryCatch(.foceiCovAnalyticCalc(fit), error = function(e) NULL)
  # the analytic assembly is always the full theta + sigma + Omega matrix
  if (.covInstall(.env, .r$cov, .covFullName("analytic"), what = "analytic")) {
    # cache the structural-theta shape so setCov(fit, "analytic") can swap to it
    .covCacheAdd(.env, "analytic", .covToReportedScale(.env, .covAnalyticScope(.env, .env$cov, FALSE)))
    .covCacheDrop(.env, .env$covMethod)
    assign(".covAnalytic", .r, envir = .env) # getVarCov()/$cov reuse it
  }
  invisible()
}

#' Build the saem fit object, degrading to a table-free fit on failure
#'
#' The SAEM run itself is finished by this point (thetas, omega and the
#' objective function are already in `env`), so a failure while assembling the
#' output should not throw the completed run away (#923).  Retry once with the
#' table/residual step off; only a second failure is an error, and it reports
#' the original one.
#'
#' @param env saem environment ready for `nlmixr2CreateOutputFromUi()`
#' @return the fit object
#' @author Matthew L. Fidler
#' @noRd
.saemCreateOutput <- function(env) {
  .snap <- as.list(env, all.names = TRUE)
  .build <- function() {
    nlmixr2CreateOutputFromUi(
      env$ui,
      data = env$origData,
      control = env$control,
      table = env$table,
      env = env,
      est = "saem"
    )
  }
  .ret <- try(.build(), silent = TRUE)
  if (!inherits(.ret, "try-error")) {
    return(.ret)
  }
  .msg <- attr(.ret, "condition")$message
  # the failed attempt has already written into env; put it back the way it was
  rm(list = ls(envir = env, all.names = TRUE), envir = env)
  list2env(.snap, envir = env)
  env$control$calcTables <- FALSE
  env$table$cwres <- FALSE
  env$table$npde <- FALSE
  .ret <- try(.build(), silent = TRUE)
  if (inherits(.ret, "try-error")) {
    stop(.msg, call. = FALSE)
  }
  .tablesDroppedSet(.ret, TRUE)
  .pre <- "fit degraded, no tables: "
  warning(paste0(.pre, .vaeTruncList(gsub("[\r\n]+", " ", .msg), prefix = .pre)), call. = FALSE)
  .ret
}

#' Fit the saem family of models
#'
#' @param env Environment from nlmixr2Est
#' @param ... Other arguments
#' @return fit environment with $saem, $saemControl, $dataSav, $origData, $ui
#' @author Matthew L. Fidler
#' @noRd
.saemFamilyFit <- function(env, ...) {
  .ui <- env$ui
  .control <- .ui$control
  # a negative sigma in a hand-written ll() must score NaN, not a safe-log reward (#1812)
  .rxc <- .npSafeLogDomain(.control$rxControl, .ui)
  if (!identical(.rxc$safeLog, .control$rxControl$safeLog)) {
    .control$rxControl <- .rxc
    rxode2::rxAssignControlValue(.ui, "rxControl", .rxc)
  }
  .data <- env$data
  .foceiNoteConstCovs(.ui, .data)
  .ret <- new.env(parent = emptyenv())
  .ret$table <- env$table
  # the fold and the finalizer remove exactly these (.saemPseudoEtaRecord())
  .ret$saemPseudoEtas <- .saemPseudoEtaRecord(env$saemPseudoTransforms)
  nlmixrWithTiming("setup", {
    .tv <- .foceiPreProcessData(.data, .ret, .ui, .control$rxControl)
    if (is.null(.tv)) {
      .tv <- .nlmixrTimeVaryingCovariates(.ret$dataSav, .ui, .control$rxControl)
    }
  })

  # a known residual weight scales the endpoint's observations (.saemResidWeightUi())
  .wSpecs <- env$saemResidWeights
  .wData <- .saemResidWeightData(.ret$dataSav, .wSpecs, nrow(.ui$predDf))
  .ret$nobsCens <- sum(.saemObsCens(.ret$dataSav)$cens != 0)
  .ret$saem <- .saemFitModel(
    .ui,
    .wData$data,
    timeVaryingCovariates = .tv,
    pseudoEtas = .ret$saemPseudoEtas,
    idLvl = .ret$idLvl,
    resW = .wData$resW
  )
  if (length(.wSpecs) > 0L) {
    .cfg <- attr(.ret$saem, "saem.cfg")
    .cfg$residLogW <- .wData$logW
    attr(.ret$saem, "saem.cfg") <- .cfg
  }
  # Re-stage the mu-ref time-varying split for the post-processing: the theta
  # table and parameter history are named from saemParamsToEstimate/
  # saemParHistNames, which only put a time-varying covariate in the correct
  # (Plambda) order while the split is staged (.saemFitModel stages it only for
  # the fit itself, then unstages on exit).
  .nlmixrSetMuRefTimeVarying(.ui, .tv)
  on.exit(.nlmixrRmMuRefTimeVarying(.ui), add = TRUE)
  .ret$ui <- .ui
  .saemCalcCov(.ret)
  .ret <- nlmixrWithTiming("postprocess", {
    if (!is.null(.ret$saem$tolFactor)) {
      .ret$tolFactor <- .ret$saem$tolFactor
    }
    # the hold flag of a covariance recompute (.covEngineControl) applies to
    # this run only
    .control$saemHoldPar <- NULL
    .control$saemWarmState <- NULL
    .ret$control <- .control
    nmObjHandleControlObject(.ret$control, .ret)
    .getSaemTheta(.ret)
    .getSaemOmega(.ret)
    .saemFoldPseudoEtas(.ret)
    .mre <- .ui$muRefCurEval
    .saemWarnDiverged(
      .ret$fullTheta,
      .ret$omega,
      fixed = .ui$iniDf$name[.ui$iniDf$fix],
      expNames = .mre$parameter[.mre$curEval == "exp"]
    )
    # Must run before .saemMixFix(), or ui$theta silently falls back to ini()
    # values for every param.
    .ret$est <- "saem"
    .nlmixr2FitUpdateParams(.ret)
    # Builds mixList/mixNum/mixIcov; must run before nlmixr2CreateOutputFromUi.
    .saemMixFix(.ret, .ui)
    .ui <- .ret$ui
    .saemAddParHist(.ret)
    .saemCalcLikelihood(.ret)
    .ret$theta <- .ui$saemThetaDataFrame
    # tables and the objective use the residual as the model wrote it
    .ui <- .saemResidWeightRestoreUi(.ui, .wSpecs)
    .ret$ui <- .ui
    .ret$model <- .ui$saemModelPred
    # The control must stay on the ui until the predOnly model is built; the build
    # reads optExpression/sumProd off of it (#864)
    if (is.environment(.ui) && exists("control", envir = .ui, inherits = FALSE)) {
      rm(list = "control", envir = .ui)
    }
    .ret$message <- "" # no message for now
    .saemControlToFoceiControl(.ret)
    # later hooks (IOV, bounded transforms) can drop the temporary-eta transforms
    .ui <- .saemRestorePseudoTransforms(.ui, env$saemPseudoTransforms)
    .ret$ui <- .ui
    .ret <- .saemCreateOutput(.ret)
    # covFull/sa: swap in the stashed full theta+residual+Omega covariance now that
    # the theta-dimensioned fit table has been built.
    .saemInstallFullCov(.ret)
    # covMethod="analytic": now that the linFim fallback is installed and the fit
    # table is built, attempt the FOCEI analytic covariance at the converged
    # estimates (keeps linFim on any failure).
    .saemInstallAnalyticCov(.ret)
    # saem leaves the mixture proportions out of its kernel parameter vector, so
    # its covariance has no mixture rows; append that block (NONMEM 7.51) from
    # the fit's own responsibilities.  (.mixFixTable(), which used to follow,
    # was removed in #1052 -- with the solve fixed it corrupted correct values.)
    .mixEnv <- if (rxode2::rxIs(.ret, "nlmixr2FitData")) .ret$env else .ret
    .mixCovAppendBlock(.mixEnv)
    if (isTRUE(get0(".mixCovPreRotated", envir = .mixEnv, inherits = FALSE))) {
      # the covariance estimated the proportions itself: the block's warning
      .mixWarnBoundary(.mixEnv$mixProbabilities)
    }
    .setSaemExtra(.ret, "FOCEi")
    .ret
  })
  .env <- .ret$env
  .env$method <- "SAEM "
  .ret
}

#' Time-varying covariates of a saem fit's data
#'
#' @param ui rxode2 ui
#' @param data nlmixr2 data (`NULL` gives none)
#' @param control saem control, for its `rxControl` (the default when it has none)
#' @return names of the time-varying covariates
#' @noRd
.saemTimeVaryingCovs <- function(ui, data, control) {
  if (is.null(data)) {
    return(character(0))
  }
  .rx <- control$rxControl
  if (is.null(.rx)) {
    .rx <- rxode2::rxControl()
  }
  tryCatch(.nlmixrTimeVaryingCovariates(data, ui, .rx), error = function(e) character(0))
}

#' Bounded mu-referenced typical values and covariate coefficients of a saem model
#'
#' Only a coefficient in the closed-form (phi1) M-step: its theta has an eta,
#' and a covariate coefficient's covariate is not time-varying
#' (`.nlmixrSetMuRefTimeVarying()`) with mu-referenced covariates on (`muRefCov`).
#'
#' A mu7 typical value (`rxBoundedTr.tv = log(tv)`) keeps its log bounds as a
#' phi1 intercept, so it is listed too, as are a collapsed IOV rewrite's theta
#' copies, whose pooled mean the M-step clamps.
#'
#' @param ui rxode2 ui
#' @param timeVarying time-varying covariates (`.saemTimeVaryingCovs()`)
#' @param control saem control; needed before it is attached to `ui`
#' @return names of the phi1 coefficients with a finite bound
#' @noRd
.saemLambda1BoundNames <- function(ui, timeVarying = character(0), control = NULL) {
  .iniDf <- ui$iniDf
  .mu <- ui$muRefDataFrame$theta
  # a mu-referenced typical value (the intercept) is a phi1 coefficient too (#1797)
  .int <- .iniDf$name[!is.na(.iniDf$ntheta) & !.iniDf$fix & .iniDf$name %in% .mu]
  .int <- union(intersect(c(.mu7LogThetas(ui), .saemIovCollapsedBoundCopies(ui)), .mu), .int)
  .cov <- character(0)
  if (!isFALSE(control$muRefCov)) {
    .df <- rxUiGet.saemMuRefCovariateDataFrame(list(ui))
    .keep <- !(.df$covariate %in% timeVarying) & .df$theta %in% .mu
    .cov <- .df$covariateParameter[.keep]
  }
  .cov <- c(.int, .cov)
  .w <- match(.cov, .iniDf$name)
  .cov[is.finite(.iniDf$lower[.w]) | is.finite(.iniDf$upper[.w])]
}

#' Bounds of each phi1 coefficient (`Plambda1`) in kernel order
#'
#' `Plambda1` runs over the phi1 columns, each its intercept then its covariate
#' coefficients in `saemCovars` order (`R/saem_fit.R`).  The intercepts of
#' mu-referenced thetas (mu7 included) and the covariate coefficients carry bounds.
#'
#' @param ui rxode2 ui
#' @param cfg `.configsaem()` configuration (0-based `i1`)
#' @return list with `lower` and `upper`, empty when nothing is bounded
#' @noRd
.saemLambda1Bounds <- function(ui, cfg) {
  .none <- list(lower = numeric(0), upper = numeric(0))
  .bnd <- .saemLambda1BoundNames(ui)
  if (length(.bnd) == 0L) {
    return(.none)
  }
  .cov <- rxUiGet.saemMuRefCovariateDataFrame(list(ui))
  .phi <- names(rxUiGet.saemLogEta(list(ui)))
  .covs <- rxUiGet.saemCovars(list(ui))
  .nm <- matrix(NA_character_, 1L + length(.covs), length(.phi))
  .nm[1L, ] <- .phi
  .nm[cbind(1L + match(.cov$covariate, .covs), match(.cov$theta, .phi))] <- .cov$covariateParameter
  .nm <- .nm[, cfg$i1 + 1L, drop = FALSE]
  .nm <- .nm[!is.na(.nm)]
  if (length(.nm) != cfg$nlambda1) {
    return(.none)
  }
  .w <- match(.nm, .bnd)
  .iniDf <- ui$iniDf
  .r <- match(.nm, .iniDf$name)
  list(
    lower = ifelse(is.na(.w), -Inf, .iniDf$lower[.r]),
    upper = ifelse(is.na(.w), Inf, .iniDf$upper[.r])
  )
}

#' Warn about the bounds saem ignores
#'
#' The IOV rewrite's magnitude thetas carry a lower bound the user did not
#' write, and the M-step honors a phi1 coefficient's bounds, so both are
#' left out of the warning.
#'
#' @param ui rxode2 ui
#' @param timeVarying time-varying covariates (`.saemTimeVaryingCovs()`)
#' @param control saem control
#' @return nothing, called for the warning
#' @noRd
.saemWarnBounded <- function(ui, timeVarying = character(0), control = NULL) {
  .iniDf <- ui$iniDf
  .iov <- !is.na(.iniDf$ntheta) & !is.na(.iniDf$backTransform) & grepl("^nlmixr2iov", .iniDf$backTransform)
  # the M-step holds a phi1 coefficient (mu-referenced typical value or covariate) inside its bounds
  .iov <- .iov | .iniDf$name %in% .saemLambda1BoundNames(ui, timeVarying, control)
  .uiW <- ui
  if (any(.iov)) {
    .iniDf$lower[.iov] <- -Inf
    .iniDf$upper[.iov] <- Inf
    # re-parsing the copy repeats the rewrite's own parse notes
    suppressWarnings(rxode2::ini(.uiW) <- .iniDf)
  }
  rxode2::warnRxBounded(.uiW, " which are ignored in 'saem'", .var.name = ui$modelName)
}

#' @rdname nlmixr2Est
#' @export
nlmixr2Est.saem <- function(env, ...) {
  .ui <- env$ui
  # saem supports a general log-likelihood endpoint (ll() ~ expr) the saemix way
  # (the model returns the per-obs loglik; the RWM kernels use -ll as the
  # observation loss); only require normality for the ordinary case.
  if (!.saemGeneralLik(.ui)) {
    rxode2::assertRxUiTransformNormal(.ui, " for the estimation routine 'saem'", .var.name = .ui$modelName)
  }
  rxode2::assertRxUiIovNoCor(.ui, " for the estimation routine 'saem'", .var.name = .ui$modelName)
  rxode2::assertRxUiMixedOnly(.ui, .noRandomEffectMsg("saem"), .var.name = .ui$modelName)
  .saemAssertEtaPhi(.ui)
  .saemWarnBounded(.ui, .saemTimeVaryingCovs(.ui, env$data, env$control), env$control)
  if (length(.ui$mixProbs) > 0) {
    message("mixture SAEM computation scales with the number of sub-populations")
  }
  .saemFamilyControl(env, ...)
  on.exit(
    {
      if (is.environment(.ui) && exists("control", envir = .ui, inherits = FALSE)) {
        rm("control", envir = .ui)
      }
    },
    add = TRUE
  )
  .saemFamilyFit(env, ...)
}
attr(nlmixr2Est.saem, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.saem, "nlmixr2Priors") <- "general"
attr(nlmixr2Est.saem, "nlmixr2PriorsViaPenalty") <- TRUE
attr(nlmixr2Est.saem, "covPresent") <- TRUE
attr(nlmixr2Est.saem, "unbounded") <- TRUE
attr(nlmixr2Est.saem, "mu") <- TRUE
# Whether the shared IOV pre-processing rewrite (.uiApplyIov(), R/iov.R) runs.
# It turns `iov.x ~ v | occ` into a magnitude theta multiplying per-occasion
# unit-variance etas, which is what every other estimation method wants.  With
# iovMethod="twoLevel" saem keeps the occasion term as a second variance
# component and handles it itself, so the rewrite has to stay out of the way.
attr(nlmixr2Est.saem, "iov") <- function(control) {
  !(identical(control$iovMethod, "twoLevel") ||
    identical(control$iovMethod, "collapsed"))
}
# The shared rewrite gives saem pooled per-occasion etas rather than a magnitude
# theta, so the occasion variance gets the closed-form M-step (#1319).
attr(nlmixr2Est.saem, "iovPool") <- TRUE
# Models the two-level handling cannot take; a reason here sends the model back
# to the shared rewrite (iovMethod="theta") instead of failing.
attr(nlmixr2Est.saem, "iovNativeScope") <- function(ui, data, control) {
  .i <- .saemIovInfo(.saemIovScopeUi(ui, data, control), data)
  if (is.character(.i)) {
    return(.i)
  }
  if (identical(control$iovMethod, "collapsed")) {
    return(.saemIovCollapsedDecline(ui, .i))
  }
  NULL
}


#' Solve options for a post-fit saem prediction
#'
#' A mixture fit solves each subject under its assigned component, as
#' `calc.COV()` does; without it a subject keeps whichever component the last
#' solve left.
#'
#' @param saemCfg saem configuration list (`attr(fit, "saem.cfg")`)
#' @param env fit environment
#' @return the `opt` list to pass to `dopred()`
#' @noRd
.saemDopredOpt <- function(saemCfg, env) {
  .opt <- saemCfg$opt
  if (is.environment(env) && exists("mixIcov", envir = env, inherits = FALSE)) {
    .opt$mixest <- as.integer(env$mixIcov$mixest)
  }
  .opt
}

#' @rdname nmObjGet
#' @export
nmObjGet.saemDopredIpred <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  if (exists("saem0", envir = .env)) {
    .saem <- .env$saem
    .saemCfg <- attr(.saem, "saem.cfg")
    .dopred <- attr(.saem, "dopred")
    .dopred(.saem$mpost_phi, .saemCfg$evt, .saemDopredOpt(.saemCfg, .env))
  } else {
    NULL
  }
}

#' @rdname nmObjGet
#' @export
nmObjGet.saemDopredPred <- function(x, ...) {
  .obj <- x[[1]]
  .env <- .obj$env
  if (exists("saem0", envir = .env)) {
    .saem <- .env$saem
    .saemCfg <- attr(.saem, "saem.cfg")
    .dopred <- attr(.saem, "dopred")
    .dopred(.saem$mprior_phi, .saemCfg$evt, .saemDopredOpt(.saemCfg, .env))
  } else {
    NULL
  }
}
#attr(nmObjGet.saemDopredIpred, "desc") <- "Get ipred from low level saem"
