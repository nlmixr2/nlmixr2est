#' Per-observation mask of general log-likelihood (`ll()`) rows
#'
#' `res.mod == 0` marks an `ll()` endpoint and `ix_endpnt` maps each observation
#' to its endpoint.  `distribution == 4` says only that SOME endpoint is `ll()`,
#' so it can stand in for a missing `res.mod` (a fit stored before it was kept in
#' `saem.cfg`) only when there is one endpoint to attribute it to.  Anything
#' ambiguous fails rather than guessing: guessing wrong in either direction
#' silently reinstates the defect this mask exists to prevent.
#'
#' @param saemCfg saem configuration list (`attr(fit, "saem.cfg")`)
#' @param ixEndpnt 1-based per-observation endpoint index
#' @return logical vector, one element per observation
#' @noRd
.saemLlObsMask <- function(saemCfg, ixEndpnt) {
  .gen <- isTRUE(saemCfg$opt$distribution == 4)
  .resMod <- saemCfg$res.mod
  .bad <- function() {
    stop("saem.cfg has a general likelihood but no 'res.mod'; cannot tell ll() observations apart", call. = FALSE)
  }
  if (!is.null(.resMod)) {
    # a general-likelihood fit whose res.mod marks no ll() ENDPOINT was not built
    # from the ui; scoring those rows as normal is exactly the defect.  Test the
    # cfg, not the observations -- an ll() endpoint with no rows in this data set
    # is legitimately an all-FALSE mask.
    if (.gen && !any(.resMod == 0L)) {
      .bad()
    }
    return(.resMod[ixEndpnt] == 0L)
  }
  if (!.gen) {
    return(rep(FALSE, length(ixEndpnt)))
  }
  if (max(ixEndpnt) > 1L) {
    .bad()
  }
  rep(TRUE, length(ixEndpnt))
}

#' Censoring of each observation of saem's data
#'
#' @param data event table (matrix or data frame) with an `EVID` column
#' @return list of `cens` (0 without a `CENS` column) and `limit` (`-Inf` where
#'   there is no `LIMIT`), one value per `EVID == 0` row
#' @noRd
.saemObsCens <- function(data) {
  .nm <- toupper(colnames(data))
  .obs <- data[, which(.nm == "EVID")[1]] == 0
  .col <- function(name, none) {
    .w <- which(.nm == name)
    if (length(.w) == 0L) {
      return(rep(none, sum(.obs)))
    }
    .v <- as.numeric(data[.obs, .w[1]])
    .v[is.na(.v)] <- none
    .v
  }
  list(cens = .col("CENS", 0), limit = .col("LIMIT", -Inf))
}

#' 1-based endpoint index of a residual parameter, aligned to `ix_endpnt`
#'
#' `ares`/`bres`/... (and so `ix_endpnt`) are built in `predDf` row order
#' (`saemRxUiGet.R`); match a residual parameter's `iniDf$condition` to
#' `predDf$cond` the same way rather than assuming row order lines up with
#' `.ri`, so a residual parameter's `dVi/d(param)` can be masked to only its
#' own endpoint's observations (#904).
#'
#' @param condition character vector, the `condition` of each residual `iniDf` row
#' @param cond character vector, `predDf$cond` in endpoint (`ix_endpnt`) order
#' @return integer vector, one 1-based endpoint index per `condition` entry;
#'   `NA_integer_` where no endpoint matches
#' @noRd
.saemResEndpointIdx <- function(condition, cond) {
  match(as.character(condition), as.character(cond))
}

#' Elementwise log(exp(a) + exp(b)) without overflowing
#'
#' @param a,b numeric vectors of the same length
#' @return numeric vector of `log(exp(a) + exp(b))`
#' @noRd
.logspaceAdd <- function(a, b) {
  .m <- pmax(a, b)
  .ret <- .m + log1p(exp(-abs(a - b)))
  # both -Inf (or either +Inf) leaves a-b undefined; the max is the answer
  .bad <- !is.finite(.m)
  .ret[.bad] <- .m[.bad]
  .ret
}

#' Node count the Gaussian-quadrature objective can afford
#'
#' The grid is `nnodes^nphi1` whole-population solves, and `nphi1` grows by one
#' per occasion LEVEL for every IOV parameter -- three occasion parameters over
#' two occasions already makes `3^9 = 19683`.  Step the node count down until
#' the grid fits a budget rather than silently running an astronomically large
#' one.  1 is the Laplace route, which `calc.2LL()` already names in its message.
#' `gqg.mlx()` only tabulates up to 25 nodes; above that it returns an empty
#' grid, which crashed `calc.2LL()`, so the count is capped there too.
#'
#' @param nnodes requested nodes per dimension
#' @param nphi1 number of mu-referenced (random-effect) phi columns
#' @param maxNodes grid budget; `getOption("nlmixr2.saemGqMaxNodes", 50000)`
#' @return the node count to use, never above `nnodes` or 25 and never below 1
#' @noRd
.saemGqNodes <- function(nnodes, nphi1, maxNodes = getOption("nlmixr2.saemGqMaxNodes", 50000)) {
  nnodes <- min(nnodes, 25)
  if (nnodes <= 1 || nphi1 <= 0) {
    return(nnodes)
  }
  if (nnodes^nphi1 <= maxNodes) {
    return(nnodes)
  }
  max(1, min(nnodes, floor(maxNodes^(1 / nphi1))))
}

#' The saem kernel's zero-prediction rule for a fit's configuration
#'
#' @param cfg the fit's `saem.cfg`
#' @return 0 for `saemControl(propZero = "focei")`, 1 for `"legacy"`; a fit saved
#'   before the option existed was run under the legacy rule, 1
#' @noRd
.saemPropZero <- function(cfg) {
  if (is.null(cfg$propZero)) 1L else as.integer(cfg$propZero)
}

#' Prediction factor the saem kernel scales a proportional error by
#'
#' @param f predictions
#' @param propZero 1 for the legacy rule (`handleF()` in `src/saem.cpp` takes a
#'   zero prediction as 1); 0 keeps `abs(f)`, as FOCEi does
#' @return `abs(f)`, with exact zeros replaced by 1 under the legacy rule
#' @noRd
.saemPropFactor <- function(f, propZero = 0L) {
  .fa <- abs(f)
  if (propZero == 1L) {
    .fa[.fa == 0] <- 1
  }
  .fa
}

#' Per-observation residual SD, as the saem kernel computes it
#'
#' Mirrors `modeObsSd()`/`saemFormG()`: `propT()` scales by the transformed
#' prediction, `pow()` raises it to `cres`, combined2 adds in quadrature, and a
#' zero SD is taken as 1; with `propZero = 0` a tiny one is also floored at
#' `sqrt(.foceiRFloor)`, as FOCEi floors the variance (#1625).
#'
#' @param fsave untransformed predictions
#' @param ares,bres per-observation residual parameters
#' @param resW per-observation residual weights, or NULL
#' @param f transformed predictions (used where `propT` is 1)
#' @param cres per-observation `pow()` exponents
#' @param addProp per-observation combined form, 1 (`a+b*f`) or 2 (in quadrature)
#' @param propT per-observation 1 when the error scales the transformed prediction
#' @param propZero the kernel's zero-prediction rule, see `.saemPropZero()`
#' @return residual SD, clamped to `[1e-200, 1e300]`; attribute `"zero"` marks
#'   the rows whose SD was replaced, so their variance has no parameter in it
#' @noRd
.saemResidSd <- function(fsave, ares, bres, resW = NULL, f = fsave, cres = 1, addProp = 1, propT = 0L, propZero = 0L) {
  # ifelse() returns the length of its test, so recycle the scalars first
  .n <- length(fsave)
  .fa <- .saemPropFactor(ifelse(rep_len(propT, .n) == 1, f, fsave), propZero)
  .fac <- .fa^cres
  g <- ifelse(rep_len(addProp, .n) == 1, ares + bres * .fac, sqrt(ares^2 + bres^2 * .fac^2))
  if (!is.null(resW)) {
    g <- g * resW
  }
  .zero <- g == 0
  g[.zero] <- 1
  if (propZero == 0L) {
    .floor <- sqrt(.foceiRFloor)
    g[g < .floor] <- .floor
  }
  g <- pmin(pmax(g, 1.0e-200), 1.0e300)
  attr(g, "zero") <- .zero
  g
}

#' Role of each residual parameter in the saem kernel's error model
#'
#' Classified by error type, as `.saemGetIniDf[ABC]ResName()` assign them to
#' `ares`/`bres`/`cres` (#1632).
#'
#' @param err `iniDf$err` of the residual parameters
#' @return 1 for the additive SD `a`, 2 for the proportional/power SD `b`, 3 for
#'   the `pow()` exponent, `NA` for anything else (transform parameters such as a
#'   `boxCox()`/`yeoJohnson()` lambda, `ar()` correlations)
#' @noRd
.saemResParType <- function(err) {
  .t <- rep(NA_integer_, length(err))
  .t[err %in% c("add", "norm", "dnorm", "lnorm", "dlnorm", "logn", "dlogn", "probitNorm", "logitNorm")] <- 1L
  .t[err %in% c("prop", "propT", "propF", "pow", "powT", "powF")] <- 2L
  .t[err %in% c("pow2", "powF2", "powT2")] <- 3L
  .t
}

#' Derivative of the residual variance in one residual parameter
#'
#' `V = g^2`; combined1 has `g = w*(a + b*fac)`, combined2
#' `g = w*sqrt(a^2 + b^2*fac^2)`, with `fac = base^c` the prediction factor
#' `.saemResidSd()` uses.
#'
#' @param type 1 for the additive SD `a`, 2 for the proportional SD `b`, 3 for
#'   the `pow()` exponent `c`
#' @param g residual SD from `.saemResidSd()`
#' @param fac prediction factor (`|f|^cres`, as `.saemPropFactor()` gives it)
#' @param ares,bres,w,addProp per-observation residual parameters and weights
#' @param logBase `log()` of the prediction factor's base (`log|f|`), used by type 3
#' @return `dV/da`, `dV/db` or `dV/dc` per observation
#' @noRd
.saemResidVarDeriv <- function(type, g, fac, ares, bres, w, addProp, logBase = 0) {
  .c2 <- rep_len(addProp, length(g)) == 2
  if (type == 1L) {
    ifelse(.c2, 2 * ares * w^2, 2 * g * w)
  } else if (type == 2L) {
    ifelse(.c2, 2 * bres * fac^2 * w^2, 2 * g * fac * w)
  } else {
    # d(fac)/dc = fac * log(base)
    ifelse(.c2, 2 * bres^2 * fac^2 * logBase * w^2, 2 * g * bres * fac * logBase * w)
  }
}

#' Second derivative of the residual variance in two residual parameters
#'
#' With `s = V^(1/2)/w`, combined1 has `s = a + b*fac` and
#' `d2V = 2 w^2 (s_x s_y + s s_xy)`; combined2 has `V = w^2 (a^2 + b^2 fac^2)`.
#' @param tx,ty the two parameters' `.saemResParType()`
#' @inheritParams .saemResidVarDeriv
#' @return per-observation `d2V/dx dy`
#' @noRd
.saemResidVarDeriv2 <- function(tx, ty, g, fac, ares, bres, w, addProp, logBase = 0) {
  .c2 <- rep_len(addProp, length(g)) == 2
  .t <- sort(c(tx, ty))
  .key <- paste(.t, collapse = "")
  .lb <- fac * logBase
  # combined2: d2(a^2 + b^2 fac^2) / 2
  .h2 <- switch(.key, "11" = 1, "22" = fac^2, "33" = 2 * bres^2 * .lb^2, "23" = 2 * bres * fac * .lb, 0)
  # combined1: s_x s_y + s s_xy
  .sx <- list(1, fac, bres * .lb)
  .sxy <- switch(.key, "23" = .lb, "33" = bres * .lb * logBase, 0)
  .h1 <- .sx[[.t[1]]] * .sx[[.t[2]]] + g / w * .sxy
  2 * w^2 * ifelse(.c2, .h2, .h1)
}

##' Log-likelihood using Gaussian Quadrature
##'
##' Estimate the log-likelihood using Gaussian Quadrature (multidimensional
##' grid)
##'
##'
##' @param fit saemFit fit
##'
##' @inheritParams saemControl
##'
##' @return log-likelihood calculated by Gaussian Quadrature
##'
##' @references  Kuhn E, Lavielle M. Maximum likelihood estimation in nonlinear
##' mixed effects models. Computational Statistics and Data Analysis 49, 4
##' (2005), 1020-1038.
##'
##' Comets E, Lavenu A, Lavielle M. SAEMIX, an R version of the SAEM algorithm.
##' 20th meeting of the Population Approach Group in Europe, Athens, Greece
##' (2011), Abstr 2173.
##'
##' @noRd
calc.2LL <- function(fit, nnodes.gq = 8, nsd.gq = 4, phiM) {
  ## nnodes.gq=8, nsd.gq=4
  saem.cfg <- attr(fit, "saem.cfg")
  .propZero <- .saemPropZero(saem.cfg)
  dopred <- attr(fit, "dopred")
  resMat <- fit$resMat
  transMat <- fit$transMat
  ares <- resMat[, 1]
  bres <- resMat[, 2]
  cres <- resMat[, 3]
  lambda <- transMat[, 1]
  yj <- transMat[, 2]
  low <- transMat[, 3]
  hi <- transMat[, 4]
  i1 <- saem.cfg$i1 + 1
  nphi1 <- saem.cfg$nphi1
  nphi0 <- saem.cfg$nphi0
  nphi <- nphi0 + nphi1
  N <- saem.cfg$N
  ntotal <- saem.cfg$ntotal
  ix_endpnt <- saem.cfg$ix_endpnt[1:ntotal] + 1
  ares <- ares[ix_endpnt]
  bres <- bres[ix_endpnt]
  cres <- cres[ix_endpnt]
  # a fit saved before addProp/propT were kept is scored as before: combined1
  addProp <- if (is.null(saem.cfg$addProp)) 1 else saem.cfg$addProp[ix_endpnt]
  propT <- if (is.null(saem.cfg$propT)) 0L else saem.cfg$propT[ix_endpnt]
  lambda <- lambda[ix_endpnt]
  yj <- yj[ix_endpnt]
  low <- low[ix_endpnt]
  hi <- hi[ix_endpnt]
  i1 <- saem.cfg$i1 + 1
  # an ll() row's prediction IS its log-density; scoring it as a normal mean
  # would use the placeholder residual (ares=10, bres=1) the M-step never updates
  .isLL <- .saemLlObsMask(saem.cfg, ix_endpnt)
  # M3/M4 rows are probabilities: no log(2*pi) and no transform Jacobian (#2577)
  .cens <- .saemObsCens(saem.cfg$evt)
  .dens <- !.isLL & .cens$cens == 0
  .nGauss <- sum(.dens)
  .isCens <- which(!.isLL & (.cens$cens != 0 | is.finite(.cens$limit)))
  .lim <- .cens$limit
  .fin <- is.finite(.lim)
  .lim[.fin] <- .Call(`_nlmixr2est_powerD`, .lim[.fin], lambda[.fin], as.integer(yj[.fin]), low[.fin], hi[.fin])

  phi <- fit$mpost_phi
  Omega <- fit$Gamma2_phi1
  yobs <- saem.cfg$y
  evt <- saem.cfg$evt
  id <- evt[evt[, "EVID"] == 0, "ID"]
  nb_measures <- table(id)
  mlen <- max(nb_measures)
  io <- t(sapply(nb_measures, function(x) rep(1:0, c(x, mlen - x))))
  ind.io <- grep(1, t(io))
  DYF <- matrix(0, mlen, N)
  cond.mean.phi <- apply(phiM, c(1, 4), mean)
  var.all <- lapply(1:N, function(k) {
    x <- phiM[k, , , ]
    dim(x) <- c(dim(phiM)[2] * dim(phiM)[3], nphi)
    var(x)
  })
  condsd.eta <- t(sapply(var.all, function(x) sqrt(diag(x))))
  # a chain that never moved gives a zero-width box; use the prior sd instead
  .priorSd <- matrix(sqrt(diag(Omega)), N, nphi1, byrow = TRUE)
  .sd1 <- matrix(condsd.eta[, i1], N, nphi1)
  .bad <- !is.finite(.sd1) | .sd1 <= 0
  .sd1[.bad] <- .priorSd[.bad]

  .pen <- .saemLikPenaltyTheta(fit, saem.cfg)
  .penNobs <- as.integer(nb_measures)
  .mix <- .saemGqMix(fit, saem.cfg)
  .nodes <- .saemGqNodes(nnodes.gq, max(vapply(.mix$active, length, integer(1))))
  if (.nodes != nnodes.gq) {
    warning("-2LL grid too large; used nnodesGq=", .nodes, call. = FALSE)
    nnodes.gq <- .nodes
  }
  if (nnodes.gq == 1) {
    message(sprintf("Calculating Laplace -2LL (nsd=%s)", nsd.gq))
  } else {
    message(sprintf("Calculating -2LL by Gaussian quadrature (nnodes=%s,nsd=%s)", nnodes.gq, nsd.gq))
  }
  .grids <- lapply(.mix$active, function(.act) {
    if (length(.act) == 0L) {
      return(list(x = matrix(0, 1L, 0L), w = 1))
    }
    y <- gqg.mlx(length(.act), nnodes.gq)
    # xform [0,1] => [-1, 1]
    list(x = (y$nodes - 0.5) * 2, w = y$weights * (2^length(.act)))
  })
  rxode2::rxProgress(sum(vapply(.grids, function(g) nrow(g$x), integer(1))))
  ysave <- yobs
  yobs <- .Call(`_nlmixr2est_powerD`, yobs, lambda, as.integer(yj), as.double(low), as.double(hi))
  on.exit(.nmProgressClose())
  # per-subject log-likelihood of each component, integrated over that
  # component's own random effects; the others integrate to 1 under the prior
  .lk <- matrix(-Inf, N, length(.mix$active))
  for (.k in seq_along(.mix$active)) {
    .act <- .mix$active[[.k]]
    .nd <- length(.act)
    .opt <- saem.cfg$opt
    if (!is.null(.mix$prob)) {
      .opt$mixest <- rep(as.integer(.k), N)
    }
    .x <- .grids[[.k]]$x
    .w <- .grids[[.k]]$w
    b <- .sd1[, .act, drop = FALSE] * nsd.gq
    a <- cond.mean.phi[, i1[.act], drop = FALSE]
    .omegaK <- Omega[.act, .act, drop = FALSE]
    .iOmegaK <- if (.nd > 0L) solve(.omegaK) else .omegaK
    phi[, i1] <- fit$mprior_phi[, i1]
    # accumulated in the LOG domain: a transformed endpoint with a small
    # residual SD makes the per-subject log-density large enough that
    # exp(ltot) overflows to Inf (#903)
    lQ <- rep(-Inf, N)
    for (j in seq_len(nrow(.x))) {
      if (.nd > 0L) {
        phi[, i1[.act]] <- a + b * matrix(rep(.x[j, ], N), ncol = .nd, byrow = TRUE)
      }
      fsave <- as.vector(dopred(phi, saem.cfg$evt, .opt))
      f <- .Call(`_nlmixr2est_powerD`, fsave, lambda, as.integer(yj), as.double(low), as.double(hi))
      g <- .saemResidSd(fsave, ares, bres, saem.cfg$resW, f, cres, addProp, propT, .propZero)
      .dyf <- -0.5 * ((yobs - f) / g)^2 - log(g)
      # a failed solve (1e99, NaN) keeps the Gaussian loss: its censored one can be 0
      .ic <- .isCens[is.finite(.dyf[.isCens]) & abs(fsave[.isCens]) < 1.0e99]
      .dyf[.ic] <- .Call(`_nlmixr2est_censNormalLl`, .cens$cens[.ic], yobs[.ic], .lim[.ic], .dyf[.ic], f[.ic], g[.ic]^2)
      # user_function() writes 1e99 where the solve returned NaN.  On a normal row
      # that is a huge residual, but on an ll() row the prediction IS the
      # log-density, so passing the sentinel through makes a FAILED node the best
      # one in the quadrature.  Score it the way the kernel's MCMC does
      # (_saemGenLikBadSolvePenalty, src/saem.cpp).
      .ll <- fsave[.isLL]
      .ll[!is.finite(.ll) | .ll >= 1.0e99] <- -1.0e10
      .dyf[.isLL] <- .ll
      DYF[ind.io] <- .dyf
      ly <- colSums(DYF)
      dphi1 <- phi[, i1[.act], drop = FALSE] - fit$mprior_phi[, i1[.act], drop = FALSE]
      lphi1 <- -0.5 * rowSums((dphi1 %*% .iOmegaK) * dphi1)
      ltot <- ly + lphi1
      if (!is.null(.pen)) {
        .penEta <- .saemLikPenaltyEta(phi[, i1, drop = FALSE] - fit$mprior_phi[, i1, drop = FALSE], saem.cfg$penEtaOrd)
        ltot <- ltot + .Call(`_nlmixr2est_likPenaltySubjLL`, .pen, .penEta, .penNobs)
      }
      ltot[is.na(ltot)] <- -Inf
      lQ <- .logspaceAdd(lQ, log(.w[j]) + ltot)
      rxode2::rxTick()
    }
    .lk[, .k] <- lQ + rowSums(log(b)) - 0.5 * (if (.nd > 0L) log(det(.omegaK)) else 0) - 0.5 * .nd * log(2 * pi)
  }
  rxode2::rxProgressStop()
  if (is.null(.mix$prob)) {
    .li <- .lk[, 1]
  } else {
    .li <- log(.mix$prob[1]) + .lk[, 1]
    for (.k in seq_along(.mix$prob)[-1]) {
      .li <- .logspaceAdd(.li, log(.mix$prob[.k]) + .lk[, .k])
    }
  }
  # - 2 * saem.cfg$extraLL
  # only an uncensored Gaussian row's DYF omits its -0.5*log(2*pi); an ll() row already
  # carries the constant its own expression supplies.
  #
  # lQ is the likelihood of the TRANSFORMED observations, so the transform's
  # log-Jacobian (what powerL returns, e.g. -log(y) for lnorm) is ADDED to get
  # the likelihood of the original data -- the same convention FOCEi uses when
  # it accumulates tbsLik (#903)
  # An ll() row already carries its Jacobian in the log-density (.saemAddTbsJacobian);
  # adding powerL there would count it twice with the kernel's stale starting lambda.
  .g <- .dens
  ll2 <- 2 *
    sum(.li) -
    .nGauss * log(2 * pi) +
    2 * .Call(`_nlmixr2est_powerL`, ysave[.g], lambda[.g], as.integer(yj[.g]), as.double(low[.g]), as.double(hi[.g]))
  if (!is.null(.pen)) {
    ll2 <- ll2 -
      .Call(`_nlmixr2est_likPenaltyPop`, .pen, .saemLikPenaltyOmega(Omega, saem.cfg$penEtaOrd, saem.cfg), as.integer(N))
  }
  # observations divided by a known residual weight (.saemResidWeightData())
  if (!is.null(saem.cfg$residLogW)) {
    ll2 <- ll2 - 2 * saem.cfg$residLogW
  }
  -ll2
}

#' Natural thetas for the likelihood penalty at a saem fit's estimates
#' @param fit saem fit
#' @param cfg saem configuration (with `penMap`/`penTheta0`)
#' @return theta vector, or NULL when no penalty is active
#' @noRd
.saemLikPenaltyTheta <- function(fit, cfg) {
  if (.likPenaltyInfo()[["n"]] == 0L) {
    return(NULL)
  }
  .map <- cfg$penMap
  .th <- cfg$penTheta0
  if (is.null(.map)) {
    return(NULL)
  }
  .pl <- as.vector(fit$Plambda)
  .w <- which(.map >= 0L)
  if (length(.pl) == length(.map) && length(.w) > 0L) {
    # a theta several fixed effects map to (collapsed IOV) reads their mean
    .m <- tapply(.pl[.w], .map[.w], mean)
    .th[as.integer(names(.m)) + 1L] <- as.vector(.m)
  }
  .th
}

#' Put saem phi1 etas in ini() eta order for the subject penalty
#' @param eta1 eta matrix in phi1 (`i1`) column order
#' @param ord 0-based phi1 slot of each ini() eta, -1 for none (NULL: as is)
#' @return eta matrix in ini() order
#' @noRd
.saemLikPenaltyEta <- function(eta1, ord) {
  if (is.null(ord)) {
    return(eta1)
  }
  .ret <- matrix(0, nrow(eta1), length(ord))
  .w <- which(ord >= 0L & ord < ncol(eta1))
  .ret[, .w] <- eta1[, ord[.w] + 1L]
  .ret
}

#' saem omega (phi1 order) in ini() eta order for the likelihood penalty
#' @param omega phi1-order omega (`fit$Gamma2_phi1`)
#' @param ord phi1 slot (0-based) of each ini() eta, -1 for none
#' @param cfg saem configuration; its `penOmOrd`/`penOmOff`/`penOmKind` (an
#'   IOV rewrite, see `.saemLikPenaltyOmegaMap()`) take precedence over `ord`
#' @return the reordered omega
#' @noRd
.saemLikPenaltyOmega <- function(omega, ord, cfg = NULL) {
  .kind <- cfg$penOmKind
  if (!is.null(.kind)) {
    .ord <- cfg$penOmOrd
    .off <- cfg$penOmOff
    .n <- length(.ord)
    .ok <- .ord >= 0L & .ord < ncol(omega)
    .ret <- matrix(0, .n, .n)
    for (.k in which(.ok)) {
      for (.l in which(.ok)) {
        if (.k == .l) {
          .a <- .ord[.k] + 1L
          .b <- .off[.k] + 1L
          if (.kind[.k] == 0L) {
            .ret[.k, .k] <- omega[.a, .a]
          } else if (.b >= 1L && .b <= ncol(omega)) {
            .ret[.k, .k] <- if (.kind[.k] == 1L) omega[.a, .b] else omega[.a, .a] - omega[.a, .b]
          }
        } else if (.kind[.k] != 2L && .kind[.l] != 2L) {
          .ret[.k, .l] <- omega[.ord[.k] + 1L, .ord[.l] + 1L]
        }
      }
    }
    return(.ret)
  }
  if (is.null(ord)) {
    return(omega)
  }
  .ret <- matrix(0, length(ord), length(ord))
  .w <- which(ord >= 0L & ord < ncol(omega))
  .ret[.w, .w] <- omega[ord[.w] + 1L, ord[.w] + 1L]
  .ret
}

#' Mixture layout of the Gaussian-quadrature objective
#'
#' A mixture subject's likelihood is the probability-weighted sum of its
#' likelihood under each component, and a component does not integrate over
#' the random effects only the other components use.
#'
#' @param fit saemFit fit
#' @param saemCfg saem configuration list (`attr(fit, "saem.cfg")`)
#' @return list with `prob` (component probabilities, `NULL` without a
#'   mixture) and `active` (per component, the phi1 positions it integrates)
#' @noRd
.saemGqMix <- function(fit, saemCfg) {
  .nphi1 <- saemCfg$nphi1
  .prob <- as.vector(fit$mixProb)
  if (length(.prob) < 2L) {
    return(list(prob = NULL, active = list(seq_len(.nphi1))))
  }
  .owner <- saemCfg$omegaShareSubpop
  if (length(.owner) != .nphi1) {
    .owner <- rep(0L, .nphi1)
  }
  list(
    prob = .prob,
    active = lapply(seq_along(.prob), function(k) which(.owner == 0L | .owner == k))
  )
}
gqg.mlx <- function(dim, nnodes.gq) {
  # GQG.MLX Nodes and weights for numerical integration on grids
  # (multidimensional Gaussian Quadrature)
  #    dim  : dimension of the integration problem
  #    nnodes.gq   : number of points on any 1-D grid
  #
  #    x    = matrix of nodes with dim columns
  #    w    = row vector of corresponding weights
  #
  if (nnodes.gq > 25) {
    message("The number of nodes for Gaussian Quadrature should be less than 25.")
    return(list(nodes = NULL, weights = c()))
  }
  if (nnodes.gq == 1) {
    n <- c(5.0000000000000000e-001)
    w <- c(1.0000000000000000e+000)
  }
  if (nnodes.gq == 2) {
    n <- c(7.8867513459481287e-001)
    w <- c(5.0000000000000000e-001)
  }
  if (nnodes.gq == 3) {
    n <- c(5.0000000000000000e-001, 8.8729833462074170e-001)
    w <- c(4.4444444444444570e-001, 2.7777777777777712e-001)
  }
  if (nnodes.gq == 4) {
    n <- c(6.6999052179242813e-001, 9.3056815579702623e-001)
    w <- c(3.2607257743127516e-001, 1.7392742256872484e-001)
  }
  if (nnodes.gq == 5) {
    n <- c(5.0000000000000000e-001, 7.6923465505284150e-001, 9.5308992296933193e-001)
    w <- c(2.8444444444444655e-001, 2.3931433524968501e-001, 1.1846344252809174e-001)
  }
  if (nnodes.gq == 6) {
    n <- c(6.1930959304159849e-001, 8.3060469323313235e-001, 9.6623475710157603e-001)
    w <- c(2.3395696728634746e-001, 1.8038078652407072e-001, 8.5662246189581834e-002)
  }
  if (nnodes.gq == 7) {
    n <- c(5.0000000000000000e-001, 7.0292257568869854e-001, 8.7076559279969723e-001, 9.7455395617137919e-001)
    w <- c(2.0897959183673620e-001, 1.9091502525256090e-001, 1.3985269574463935e-001, 6.4742483084431701e-002)
  }
  if (nnodes.gq == 8) {
    n <- c(5.9171732124782495e-001, 7.6276620495816450e-001, 8.9833323870681348e-001, 9.8014492824876809e-001)
    w <- c(1.8134189168918213e-001, 1.5685332293894469e-001, 1.1119051722668793e-001, 5.0614268145185180e-002)
  }
  if (nnodes.gq == 9) {
    n <- c(
      5.0000000000000000e-001,
      6.6212671170190451e-001,
      8.0668571635029518e-001,
      9.1801555366331788e-001,
      9.8408011975381304e-001
    )
    w <- c(
      1.6511967750063075e-001,
      1.5617353852000226e-001,
      1.3030534820146844e-001,
      9.0324080347429253e-002,
      4.0637194180784583e-002
    )
  }
  if (nnodes.gq == 10) {
    n <- c(
      5.7443716949081558e-001,
      7.1669769706462361e-001,
      8.3970478414951222e-001,
      9.3253168334449232e-001,
      9.8695326425858587e-001
    )
    w <- c(
      1.4776211235737713e-001,
      1.3463335965499873e-001,
      1.0954318125799158e-001,
      7.4725674575290599e-002,
      3.3335672154342001e-002
    )
  }
  if (nnodes.gq == 11) {
    n <- c(
      5.0000000000000000e-001,
      6.3477157797617245e-001,
      7.5954806460340585e-001,
      8.6507600278702468e-001,
      9.4353129988404771e-001,
      9.8911432907302843e-001
    )
    w <- c(
      1.3646254338895086e-001,
      1.3140227225512388e-001,
      1.1659688229599563e-001,
      9.3145105463867520e-002,
      6.2790184732452625e-002,
      2.7834283558084916e-002
    )
  }
  if (nnodes.gq == 12) {
    n <- c(
      5.6261670425573451e-001,
      6.8391574949909006e-001,
      7.9365897714330869e-001,
      8.8495133709715235e-001,
      9.5205862818523745e-001,
      9.9078031712335957e-001
    )
    w <- c(
      1.2457352290670189e-001,
      1.1674626826917781e-001,
      1.0158371336153328e-001,
      8.0039164271673444e-002,
      5.3469662997659276e-002,
      2.3587668193254314e-002
    )
  }
  if (nnodes.gq == 13) {
    n <- c(
      5.0000000000000000e-001,
      6.1522915797756739e-001,
      7.2424637551822335e-001,
      8.2117466972017006e-001,
      9.0078904536665494e-001,
      9.5879919961148907e-001,
      9.9209152735929407e-001
    )
    w <- c(
      1.1627577661543741e-001,
      1.1314159013144903e-001,
      1.0390802376844462e-001,
      8.9072990380973202e-002,
      6.9436755109893875e-002,
      4.6060749918864378e-002,
      2.0242002382656228e-002
    )
  }
  if (nnodes.gq == 14) {
    n <- c(
      5.5402747435367183e-001,
      6.5955618446394482e-001,
      7.5762431817907705e-001,
      8.4364645240584268e-001,
      9.1360065753488251e-001,
      9.6421744183178681e-001,
      9.9314190434840621e-001
    )
    w <- c(
      1.0763192673157916e-001,
      1.0259923186064811e-001,
      9.2769198738969161e-002,
      7.8601583579096995e-002,
      6.0759285343951711e-002,
      4.0079043579880291e-002,
      1.7559730165874574e-002
    )
  }
  if (nnodes.gq == 15) {
    n <- c(
      5.0000000000000000e-001,
      6.0059704699871730e-001,
      6.9707567353878175e-001,
      7.8548608630426942e-001,
      8.6220886568008503e-001,
      9.2410329170521366e-001,
      9.6863669620035298e-001,
      9.9399625901024269e-001
    )
    w <- c(
      1.0128912096278091e-001,
      9.9215742663556039e-002,
      9.3080500007781286e-002,
      8.3134602908497196e-002,
      6.9785338963077315e-002,
      5.3579610233586157e-002,
      3.5183023744054159e-002,
      1.5376620998057434e-002
    )
  }
  if (nnodes.gq == 16) {
    n <- c(
      5.4750625491881877e-001,
      6.4080177538962946e-001,
      7.2900838882861363e-001,
      8.0893812220132189e-001,
      8.7770220417750155e-001,
      9.3281560119391593e-001,
      9.7228751153661630e-001,
      9.9470046749582497e-001
    )
    w <- c(
      9.4725305227534431e-002,
      9.1301707522462000e-002,
      8.4578259697501462e-002,
      7.4797994408288562e-002,
      6.2314485627767105e-002,
      4.7579255841246545e-002,
      3.1126761969323954e-002,
      1.3576229705875955e-002
    )
  }
  if (nnodes.gq == 17) {
    n <- c(
      5.0000000000000000e-001,
      5.8924209074792389e-001,
      6.7561588172693821e-001,
      7.5634526854323847e-001,
      8.2883557960834531e-001,
      8.9075700194840068e-001,
      9.4011957686349290e-001,
      9.7533776088438384e-001,
      9.9528773765720868e-001
    )
    w <- c(
      8.9723235178103419e-002,
      8.8281352683496447e-002,
      8.4002051078225143e-002,
      7.7022880538405308e-002,
      6.7568184234262890e-002,
      5.5941923596702053e-002,
      4.2518074158589644e-002,
      2.7729764686993612e-002,
      1.2074151434273140e-002
    )
  }
  if (nnodes.gq == 18) {
    n <- c(
      5.4238750652086765e-001,
      6.2594311284575277e-001,
      7.0587558073142131e-001,
      7.7988541553697377e-001,
      8.4584352153017661e-001,
      9.0185247948626157e-001,
      9.4630123324877791e-001,
      9.7791197478569880e-001,
      9.9578258421046550e-001
    )
    w <- c(
      8.4571191481571939e-002,
      8.2138241872916504e-002,
      7.7342337563132801e-002,
      7.0321457335325452e-002,
      6.1277603355739306e-002,
      5.0471022053143716e-002,
      3.8212865127444665e-002,
      2.4857274447484968e-002,
      1.0808006763240719e-002
    )
  }
  if (nnodes.gq == 19) {
    n <- c(
      5.0000000000000000e-001,
      5.8017932282011264e-001,
      6.5828204998181494e-001,
      7.3228537068798050e-001,
      8.0027265233084055e-001,
      8.6048308866761469e-001,
      9.1135732826857141e-001,
      9.5157795180740901e-001,
      9.8010407606741501e-001,
      9.9620342192179212e-001
    )
    w <- c(
      8.0527224924391946e-002,
      7.9484421696977337e-002,
      7.6383021032929960e-002,
      7.1303351086803413e-002,
      6.4376981269668232e-002,
      5.5783322773667113e-002,
      4.5745010811225124e-002,
      3.4522271368820669e-002,
      2.2407113382849821e-002,
      9.7308941148624341e-003
    )
  }
  if (nnodes.gq == 20) {
    n <- c(
      5.3826326056674867e-001,
      6.1389292557082253e-001,
      6.8685304435770977e-001,
      7.5543350097541362e-001,
      8.1802684036325757e-001,
      8.7316595323007540e-001,
      9.1955848591110945e-001,
      9.5611721412566297e-001,
      9.8198596363895696e-001,
      9.9656429959254744e-001
    )
    w <- c(
      7.6376693565363113e-002,
      7.4586493236301996e-002,
      7.1048054659191187e-002,
      6.5844319224588346e-002,
      5.9097265980759248e-002,
      5.0965059908620318e-002,
      4.1638370788352433e-002,
      3.1336024167054569e-002,
      2.0300714900193556e-002,
      8.8070035695753026e-003
    )
  }
  if (nnodes.gq == 21) {
    n <- c(
      5.0000000000000000e-001,
      5.7278092708044759e-001,
      6.4401065840120053e-001,
      7.1217106010371944e-001,
      7.7580941794360991e-001,
      8.3356940209870611e-001,
      8.8421998173783889e-001,
      9.2668168229165859e-001,
      9.6004966707520034e-001,
      9.8361341928315316e-001,
      9.9687608531019478e-001
    )
    w <- c(
      7.3040566824845346e-002,
      7.2262201994985134e-002,
      6.9943697395536658e-002,
      6.6134469316668845e-002,
      6.0915708026864350e-002,
      5.4398649583574356e-002,
      4.6722211728016994e-002,
      3.8050056814189707e-002,
      2.8567212713428641e-002,
      1.8476894885426285e-002,
      8.0086141288864491e-003
    )
  }
  if (nnodes.gq == 22) {
    n <- c(
      5.3486963665986109e-001,
      6.0393021334411068e-001,
      6.7096791044604209e-001,
      7.3467791899337853e-001,
      7.9382020175345580e-001,
      8.4724363159334137e-001,
      8.9390840298960406e-001,
      9.3290628886015003e-001,
      9.6347838609358694e-001,
      9.8503024891771429e-001,
      9.9714729274119962e-001
    )
    w <- c(
      6.9625936427816129e-002,
      6.8270749173007697e-002,
      6.5586752393531317e-002,
      6.1626188405256251e-002,
      5.6466148040269712e-002,
      5.0207072221440600e-002,
      4.2970803108533975e-002,
      3.4898234212260300e-002,
      2.6146667576341692e-002,
      1.6887450792407110e-002,
      7.3139976491353280e-003
    )
  }
  if (nnodes.gq == 23) {
    n <- c(
      5.0000000000000000e-001,
      5.6662841214923310e-001,
      6.3206784048517251e-001,
      6.9515051901514546e-001,
      7.5475073892300371e-001,
      8.0980493788182306e-001,
      8.5933068156597514e-001,
      9.0244420080942001e-001,
      9.3837617913522076e-001,
      9.6648554341300807e-001,
      9.8627123560905761e-001,
      9.9738466749877608e-001
    )
    w <- c(
      6.6827286093053176e-002,
      6.6231019702348404e-002,
      6.4452861094041150e-002,
      6.1524542153364815e-002,
      5.7498320111205814e-002,
      5.2446045732270824e-002,
      4.6457883030017563e-002,
      3.9640705888359551e-002,
      3.2116210704262994e-002,
      2.4018835865542369e-002,
      1.5494002928489686e-002,
      6.7059297435702412e-003
    )
  }
  if (nnodes.gq == 24) {
    n <- c(
      5.3202844643130276e-001,
      5.9555943373680820e-001,
      6.5752133984808170e-001,
      7.1689675381302254e-001,
      7.7271073569441984e-001,
      8.2404682596848777e-001,
      8.7006209578927718e-001,
      9.1000099298695147e-001,
      9.4320776350220048e-001,
      9.6913727600136634e-001,
      9.8736427798565474e-001,
      9.9759360999851066e-001
    )
    w <- c(
      6.3969097673376246e-002,
      6.2918728173414318e-002,
      6.0835236463901793e-002,
      5.7752834026862883e-002,
      5.3722135057982914e-002,
      4.8809326052057039e-002,
      4.3095080765976693e-002,
      3.6673240705540205e-002,
      2.9649292457718385e-002,
      2.2138719408709880e-002,
      1.4265694314466934e-002,
      6.1706148999928351e-003
    )
  }
  if (nnodes.gq == 25) {
    n <- c(
      5.0000000000000000e-001,
      5.6143234630535521e-001,
      6.2193344186049426e-001,
      6.8058615290469393e-001,
      7.3650136572285752e-001,
      7.8883146512061142e-001,
      8.3678318423673415e-001,
      8.7962963151867890e-001,
      9.1672131438041693e-001,
      9.4749599893913761e-001,
      9.7148728561448716e-001,
      9.8833196072975871e-001,
      9.9777848489524912e-001
    )
    w <- c(
      6.1588026863357799e-002,
      6.1121221495155122e-002,
      5.9727881767892461e-002,
      5.7429129572855862e-002,
      5.4259812237131867e-002,
      5.0267974533525363e-002,
      4.5514130991481903e-002,
      4.0070350167500532e-002,
      3.4019166906178545e-002,
      2.7452347987917691e-002,
      2.0469578350653148e-002,
      1.3177493307516108e-002,
      5.6968992505125535e-003
    )
  }
  n1 <- 1 - n
  if (nnodes.gq %% 2 == 0) {
    x <- c(rev(n1), n)
    w <- c(rev(w), w)
  } else {
    x <- c(rev(n1[-1]), n)
    w <- c(rev(w[-1]), w)
  }
  mw <- nodes <- matrix(0, nrow = nnodes.gq**dim, ncol = dim)
  for (j in 1:dim) {
    nodes[, j] <- rep(rep(x, each = nnodes.gq**(dim - j)), nnodes.gq**(j - 1))
    mw[, j] <- rep(rep(w, each = nnodes.gq**(dim - j)), nnodes.gq**(j - 1))
  }
  weights <- apply(mw, 1, prod)
  return(list(nodes = nodes, weights = weights))
}

cutoff <- function(x, cut = .Machine$double.xmin) {
  x[x < cut] <- cut
  x
}

#' Second derivatives of the per-observation log-likelihood with respect to phi
#'
#' Central differences of `dopred()`, which for an `ll()` endpoint returns the
#' log-density itself.  The step is `|phi|*1e-4` (about `eps^(1/4)`, the scale a
#' second derivative wants), floored at `1e-4` absolute rather than at the `1e-10`
#' the first-difference `DF` uses: a second difference divides by the SQUARE of
#' the step, so a phi near zero would divide roundoff by 1e-20.
#'
#' Costs `2*nphi^2` population solves against the Gaussian route's `nphi`, paid
#' once per covariance step.
#'
#' @param dopred saem prediction function, `attr(fit, "dopred")`
#' @param saemCfg saem configuration list
#' @param hatPhi N x nphi matrix of conditional modes
#' @param id 1-based subject index, one element per observation
#' @param nphi number of phi columns
#' @return ntotal x nphi x nphi array of second derivatives
#' @noRd
.saemLlObsHess <- function(dopred, saemCfg, hatPhi, id, nphi) {
  .h <- cutoff(abs(hatPhi) * 1e-4, 1e-4)
  .ev <- function(.j, .sj, .k = NULL, .sk = 0) {
    .p <- hatPhi
    .p[, .j] <- .p[, .j] + .sj * .h[, .j]
    if (!is.null(.k)) {
      .p[, .k] <- .p[, .k] + .sk * .h[, .k]
    }
    as.vector(dopred(.p, saemCfg$evt, saemCfg$opt))
  }
  .l0 <- as.vector(dopred(hatPhi, saemCfg$evt, saemCfg$opt))
  .lp <- lapply(seq_len(nphi), function(.j) .ev(.j, 1))
  .lm <- lapply(seq_len(nphi), function(.j) .ev(.j, -1))
  .ret <- array(0, c(length(.l0), nphi, nphi))
  for (.j in seq_len(nphi)) {
    .ret[, .j, .j] <- (.lp[[.j]] - 2 * .l0 + .lm[[.j]]) / (.h[id, .j]^2)
  }
  if (nphi > 1L) {
    for (.j in seq_len(nphi - 1L)) {
      for (.k in seq(.j + 1L, nphi)) {
        .v <- (.ev(.j, 1, .k, 1) - .ev(.j, 1, .k, -1) - .ev(.j, -1, .k, 1) + .ev(.j, -1, .k, -1)) /
          (4 * .h[id, .j] * .h[id, .k])
        .ret[, .j, .k] <- .v
        .ret[, .k, .j] <- .v
      }
    }
  }
  .ret
}

#' One subject's contribution to the linearized FIM when any row is an `ll()` row
#'
#' Builds the conditional information of `phi` -- `DF' diag(g^2)^-1 DF` over the
#' normal rows plus the observed information over the `ll()` rows -- and
#' marginalizes over the random effects with the same Schur complement the
#' Gaussian route reaches through `Vi` and the Woodbury identity, so a normal
#' model computed either way agrees.  The result is returned as a matrix square
#' root so the caller's `.nlmixr2RobustCov()` (and its rank-deficiency handling)
#' is unchanged.
#'
#' @param i subject index
#' @param ix logical, this subject's observation rows
#' @param DF per-observation first differences with respect to phi
#' @param g per-observation residual SD (normal rows)
#' @param isLL per-observation `ll()` mask
#' @param d2LL second derivatives from [.saemLlObsHess()]
#' @param omega Omega matrix
#' @param iOmega `solve(omega)`
#' @param nphi,i1 number of phi columns; indexes of the random-effect columns
#' @param mcov `saem.cfg$Mcovariables`
#' @param covEstIx estimated covariate-parameter mask
#' @param doVar assemble the variance block?
#' @param nom,omPairs number of Omega pairs and the pairs themselves
#' @return list with `x` (square-root block) and `b` (variance FIM, or `NULL`)
#' @noRd
.saemLlSubjectPart <- function(i, ix, DF, g, isLL, d2LL, omega, iOmega, nphi, i1, mcov, covEstIx, doVar, nom, omPairs) {
  .H <- matrix(0, nphi, nphi)
  .gx <- which(ix & !isLL)
  if (length(.gx) > 0L) {
    .DFg <- DF[.gx, , drop = FALSE]
    dim(.DFg) <- c(length(.gx), nphi)
    .H <- crossprod(.DFg / g[.gx])
  }
  .lx <- which(ix & isLL)
  if (length(.lx) > 0L) {
    .H <- .H - apply(d2LL[.lx, , , drop = FALSE], c(2, 3), sum)
  }
  .H <- 0.5 * (.H + t(.H))
  # marginalize the random effects: M = H - H[,i1] (Omega^-1 + H[i1,i1])^-1 H[i1,]
  .M <- .H -
    .H[, i1, drop = FALSE] %*%
      solve(iOmega + .H[i1, i1, drop = FALSE]) %*%
      .H[i1, , drop = FALSE]
  .M <- 0.5 * (.M + t(.M))
  .e <- eigen(.M, symmetric = TRUE)
  # a user ll() is not required to be concave, so drop any negative direction
  # rather than take the square root of a negative eigenvalue
  .S <- sqrt(pmax(.e$values, 0)) * t(.e$vectors)
  .Ai <- kronecker(diag(nphi), mcov[i, ])
  .b <- NULL
  if (doVar && nom > 0L) {
    # tr(Vi^-1 dVi/da Vi^-1 dVi/db) = tr(E_a M11 E_b M11) with M11 = M[i1, i1].
    # Take it from the clamped M the theta block uses, not the raw one -- a
    # negative direction there would put a negative variance in the block.
    .M11 <- crossprod(.S)[i1, i1, drop = FALSE]
    .A <- vector("list", nom)
    for (pp in seq_len(nom)) {
      .a <- omPairs[pp, 1]
      .bb <- omPairs[pp, 2]
      .E <- matrix(0, length(i1), length(i1))
      .E[.a, .bb] <- 1
      if (.a != .bb) {
        .E[.bb, .a] <- 1
      }
      .A[[pp]] <- .E %*% .M11
    }
    .b <- matrix(0, nom, nom)
    for (ii in seq_len(nom)) {
      for (ij in ii:nom) {
        .val <- sum(.A[[ii]] * t(.A[[ij]])) / 2
        .b[ii, ij] <- .b[ij, ii] <- .val
      }
    }
  }
  rxode2::rxTick()
  list(x = .S %*% t(.Ai[covEstIx, , drop = FALSE]), b = .b)
}

#' Variance-block (blocB) part of one subject's linearized FIM
#'
#' @param ix logical, this subject's observation rows
#' @param DFi.i1 this subject's random-effect columns of the linearization
#' @param invVi `Vi^-1`
#' @param v residual and Omega layout plus per-observation residual terms, as
#'   built in `calc.COV()`
#' @return the subject's variance-parameter information matrix
#' @noRd
.saemLinFimVarPart <- function(ix, DFi.i1, invVi, v) {
  .saemLinFimVarInfo(.saemLinFimVarA(ix, DFi.i1, invVi, v))
}

#' `Vi^-1 dVi/d(param)` for each variance parameter of one subject
#'
#' @inheritParams .saemLinFimVarPart
#' @return list of matrices, residual parameters then Omega elements
#' @noRd
.saemLinFimVarA <- function(ix, DFi.i1, invVi, v) {
  # A_k = Vi^{-1} dVi/d(param_k) for each variance parameter
  .A <- lapply(seq_along(v$resNames), function(r) {
    .dv <- .saemLinFimResDeriv(.saemResidVarDeriv, ix, v, r, v$resType[r])
    sweep(invVi, 2L, .dv, "*") # Vi^{-1} diag(.dv)
  })
  for (pp in seq_len(v$nom)) {
    .a <- v$omPairs[pp, 1]
    .bb <- v$omPairs[pp, 2]
    .DV <- tcrossprod(DFi.i1[, .a], DFi.i1[, .bb]) # dVi/d(Omega_ab)
    if (.a != .bb) {
      .DV <- .DV + t(.DV)
    }
    .A[[length(.A) + 1L]] <- invVi %*% .DV
  }
  .A
}

#' The expected variance-parameter information from `.saemLinFimVarA()`
#'
#' @param .A `.saemLinFimVarA()`
#' @return the information matrix
#' @noRd
.saemLinFimVarInfo <- function(.A) {
  # blocB[ii,ij] = tr(A_ii A_ij)/2 = sum(A_ii * t(A_ij))/2
  .nvar <- length(.A)
  .b <- matrix(0, .nvar, .nvar)
  for (ii in seq_len(.nvar)) {
    for (ij in ii:.nvar) {
      .b[ii, ij] <- .b[ij, ii] <- sum(.A[[ii]] * t(.A[[ij]])) / 2
    }
  }
  .b
}

#' One subject's contribution to the linearized FIM of a Gaussian model
#'
#' Spectral decomposition of `Vi` (the idea is from saemix).
#' @param i subject index
#' @param ix logical, this subject's observation rows
#' @param DF per-observation first differences with respect to phi
#' @param g per-observation residual SD
#' @param omega Omega matrix
#' @param nphi,i1 number of phi columns; indexes of the random-effect columns
#' @param mcov `saem.cfg$Mcovariables`
#' @param covEstIx estimated covariate-parameter mask
#' @param v variance-block layout for `.saemLinFimVarPart()`, `NULL` to skip it
#' @param res per-observation residual `y - f` (transformed scale), `NULL` to
#'   skip the score
#' @return list with `x` (square-root block), `b` (variance FIM, or `NULL`) and
#'   `s` (the theta score of the linearized model, or `NULL`)
#' @noRd
.saemGaussSubjectPart <- function(i, ix, DF, g, omega, nphi, i1, mcov, covEstIx, v, res = NULL) {
  nobs <- sum(ix)
  DFi <- DF[ix, ]
  dim(DFi) <- c(nobs, nphi)
  DFi.i1 <- DFi[, i1]
  dim(DFi.i1) <- c(nobs, length(i1))
  m <- diag(nobs)
  diag(m) <- g[ix]^2
  Vi <- DFi.i1 %*% omega %*% t(DFi.i1) + m
  VD <- try(eigen(Vi, symmetric = TRUE))
  if (inherits(VD, "try-error")) {
    stop("Spectral decom failure when computing FIM")
  }
  D <- Re(VD$values)
  V <- Re(VD$vectors)
  m <- diag(length(D))
  diag(m) <- 1 / sqrt(D)
  invVi.5 <- m %*% t(V) # backsolve(chol(Vi), diag(11)); chol() is worse
  Ai <- kronecker(diag(nphi), mcov[i, ])
  # drop = FALSE avoids a vector collapse (and wrong transpose) when only one covariate parameter is estimated
  DFAi <- DFi %*% t(Ai[covEstIx, , drop = FALSE])
  .A <- if (!is.null(v)) .saemLinFimVarA(ix, DFi.i1, crossprod(invVi.5), v)
  .b <- if (!is.null(v)) .saemLinFimVarInfo(.A)
  .x <- invVi.5 %*% DFAi
  .ret <- list(x = .x, b = .b)
  if (!is.null(res)) {
    .vr <- crossprod(invVi.5) %*% res[ix] # Vi^-1 r
    .ret$s <- drop(crossprod(DFAi, .vr))
    if (!is.null(.A)) {
      .ret <- c(.ret, .saemLinFimVarScore(.A, res[ix], .vr, DFAi))
      .ret$bo <- .saemLinFimVarObs(.A, .vr, Vi, colSums(invVi.5^2), .saemLinFimVarD2(ix, v))
    }
  }
  rxode2::rxTick()
  .ret
}

#' A residual variance derivative on one subject's rows
#'
#' Zero off the parameter's own endpoint (#904) and where the SD was replaced
#' (constant).
#' @param fn `.saemResidVarDeriv()` or `.saemResidVarDeriv2()`
#' @param ix the subject's rows
#' @param v the variance-block config, `.saemLinFimVarPart()`'s
#' @param r the residual parameter whose endpoint applies
#' @param ... the parameter type(s) `fn` takes first
#' @return per-row derivative
#' @noRd
.saemLinFimResDeriv <- function(fn, ix, v, r, ...) {
  .d <- fn(..., v$g[ix], v$fac0[ix], v$ares[ix], v$bres[ix], v$resW[ix], v$addProp[ix], v$logBase0[ix])
  .d[v$endpnt[ix] != v$resEndpnt[r] | v$gZero[ix]] <- 0
  .d
}

#' Each residual-parameter pair's second derivative of one subject's variance
#'
#' @inheritParams .saemLinFimVarPart
#' @return `nres` x `nres` list of per-observation `d2V`, `NULL` where it is zero
#' @noRd
.saemLinFimVarD2 <- function(ix, v) {
  .nr <- length(v$resNames)
  .d2 <- vector("list", .nr * .nr)
  dim(.d2) <- c(.nr, .nr)
  for (a in seq_len(.nr)) {
    for (b in seq_len(a)) {
      if (v$resEndpnt[a] != v$resEndpnt[b]) {
        next
      }
      .d <- .saemLinFimResDeriv(.saemResidVarDeriv2, ix, v, a, v$resType[a], v$resType[b])
      .d2[[a, b]] <- .d2[[b, a]] <- .d
    }
  }
  .d2
}

#' Observed variance-parameter information of one subject
#'
#' `-tr(A_a A_b)/2 + r' Vi^-1 dV_a Vi^-1 dV_b Vi^-1 r + tr(Vi^-1 d2V)/2 -
#' r' Vi^-1 d2V Vi^-1 r / 2`; only residual pairs have a (diagonal) `d2V`.
#' @param .A `.saemLinFimVarA()`
#' @param vr `Vi^-1 r`
#' @param V `Vi`
#' @param iVd `diag(Vi^-1)`
#' @param d2 `.saemLinFimVarD2()`
#' @return the information matrix
#' @noRd
.saemLinFimVarObs <- function(.A, vr, V, iVd, d2) {
  .n <- length(.A)
  .av <- vapply(.A, function(.a) drop(.a %*% vr), numeric(length(vr)))
  dim(.av) <- c(length(vr), .n)
  .b <- crossprod(.av, V %*% .av) - .saemLinFimVarInfo(.A)
  .nr <- nrow(d2)
  for (a in seq_len(.nr)) {
    for (b in seq_len(.nr)) {
      if (!is.null(d2[[a, b]])) {
        .b[a, b] <- .b[a, b] + sum(d2[[a, b]] * (iVd - drop(vr)^2)) / 2
      }
    }
  }
  .b
}

#' Variance scores and theta-variance cross information of one subject
#'
#' For the linearized model `r ~ N(0, Vi)`, the score of variance parameter `a`
#' is `-tr(A_a)/2 + r' A_a Vi^-1 r / 2` and the observed theta-variance
#' information is `DFA' A_a Vi^-1 r`, with `A_a = Vi^-1 dVi/da`.  Its
#' expectation is zero, so a single Gaussian leaves it out; a mixture does not
#' (#2286).
#' @param .A `.saemLinFimVarA()`
#' @param r the subject's residual
#' @param vr `Vi^-1 r`
#' @param DFAi the subject's theta columns of the linearization
#' @return list(sv = variance scores, cr = theta x variance cross information)
#' @noRd
.saemLinFimVarScore <- function(.A, r, vr, DFAi) {
  # A_a Vi^-1 r = Vi^-1 dVi/da Vi^-1 r
  .av <- vapply(.A, function(.a) drop(.a %*% vr), numeric(length(vr)))
  dim(.av) <- c(length(vr), length(.A))
  list(
    sv = vapply(.A, function(.a) -sum(diag(.a)) / 2, numeric(1)) + drop(crossprod(.av, r)) / 2,
    cr = crossprod(DFAi, .av)
  )
}

#' SAEM component weights for the linearized FIM of a mixture
#'
#' @param fit saemFit fit
#' @param n number of subjects
#' @return `n` x components matrix of SAEM's final subject weights, or `NULL`
#'   without a mixture
#' @noRd
.saemLinFimMixW <- function(fit, n) {
  .w <- fit$mixWeights
  if (!is.matrix(.w) || ncol(.w) < 2L || nrow(.w) != n) {
    return(NULL)
  }
  .w
}

#' Each mixture component's posterior phi for the linearized FIM
#'
#' The parallel sampler keeps each component's etas; `mpost_phi` blends them by
#' membership, which would linearize a softly classified subject away from
#' either component's mode.  msaem has one eta per subject.
#' @param fit saemFit fit
#' @param hatPhi the fit's `mpost_phi`
#' @param i1 phi1 (random-effect) columns
#' @return list of one `hatPhi` per component
#' @noRd
.saemLinFimMixPhi <- function(fit, hatPhi, i1) {
  .m <- fit$mpostPhiMix
  .k <- ncol(fit$mixWeights)
  if (length(.m) != .k) {
    return(rep(list(hatPhi), .k))
  }
  lapply(.m, function(.p) {
    hatPhi[, i1] <- .p[, i1]
    hatPhi
  })
}

#' Linearized-FIM parts of a mixture, each component weighted by membership
#'
#' The fit's assignment (`mixIcov`) is built after the covariance, so without
#' this every subject was linearized with no component selected (#2280).  Each
#' subject contributes `w_ik` of its information under component `k`.
#' @param w subject x component weights, `.saemLinFimMixW()`
#' @param cfg saem configuration
#' @param linParts function(cfg, hat.phi) giving the per-subject parts under
#'   `cfg$opt`, linearized at `hat.phi`
#' @param phiK list of each component's `hat.phi`, `.saemLinFimMixPhi()`
#' @param pA the mixing probabilities' complete-data scores,
#'   `.saemLinFimMixProbScore()`, or `NULL` to treat them as known
#' @return list of parts, as `linParts()` returns them
#' @noRd
.saemLinFimMixParts <- function(w, cfg, linParts, phiK, pA = NULL) {
  .pk <- lapply(seq_len(ncol(w)), function(k) {
    cfg$opt$mixest <- rep(k, nrow(w))
    linParts(cfg, phiK[[k]])
  })
  .parts <- unlist(
    lapply(seq_along(.pk), function(k) {
      lapply(seq_along(.pk[[k]]), function(i) {
        .p <- .pk[[k]][[i]]
        list(
          x = sqrt(w[i, k]) * .p$x,
          b = if (is.null(.p$b)) NULL else w[i, k] * .p$b,
          cr = if (is.null(.p$cr)) NULL else w[i, k] * .p$cr,
          bo = if (is.null(.p$bo)) NULL else w[i, k] * .p$bo
        )
      })
    }),
    recursive = FALSE
  )
  attr(.parts, "labelVar") <- .saemLinFimLabelVar(w, .pk, pA)
  .cr <- lapply(.parts, `[[`, "cr")
  if (length(.cr) > 0L && !any(vapply(.cr, is.null, logical(1)))) {
    # the observed theta-variance and variance information, membership weighted
    attr(.parts, "crossInfo") <- Reduce(`+`, .cr)
    attr(.parts, "varObsInfo") <- Reduce(`+`, lapply(.parts, `[[`, "bo"))
  }
  if (!is.null(pA)) {
    # complete-data information of the free probabilities, sum_i A diag(w_i) A'
    attr(.parts, "mixInfo") <- pA %*% (colSums(w / rowSums(w)) * t(pA))
  }
  .parts
}

#' Complete-data scores of a mixture's free probabilities
#'
#' Column `k` is the score of the free probabilities when the subject belongs to
#' component `k`: `1/p_l` on its own row, `-1/p_K` for the last component.
#' @param p every component's probability, in `mix()` order
#' @param free which of the first `K - 1` are estimated
#' @param w subject x component weights, to check the probabilities are at the
#'   score-zero point
#' @return the free-probability x component score matrix, or `NULL` when none is
#'   free or the probabilities are not at their score zero (penalized)
#' @noRd
.saemLinFimMixProbScore <- function(p, free, w) {
  .k <- length(p)
  if (.k < 2L || length(free) != .k - 1L || !any(free) || any(!is.finite(p)) || any(p <= 0)) {
    return(NULL)
  }
  .a <- cbind(diag(1 / p[-.k], .k - 1L), -1 / p[.k])[free, , drop = FALSE]
  # each subject's observed score, A w_i; their sum is zero at the MLE
  .si <- .a %*% t(w / rowSums(w))
  .s <- rowSums(.si)
  .stat <- tryCatch(drop(crossprod(.s, solve(tcrossprod(.si), .s))), error = function(e) NA_real_)
  if (!is.finite(.stat) || .stat > 1e-3) {
    return(NULL)
  }
  .a
}

#' Whether a SAEM fit's data has censored observations
#'
#' @param env fit environment
#' @return `TRUE` when some row has a nonzero `CENS`
#' @noRd
.saemLinFimCensored <- function(env) {
  .d <- env$origData
  .n <- toupper(names(.d))
  "CENS" %in% .n && any(.d[[which(.n == "CENS")[1]]] != 0, na.rm = TRUE)
}

#' Whether any subject is only softly classified
#'
#' @param w subject x component weights
#' @return `TRUE` when some subject's label is uncertain
#' @noRd
.saemLinFimMixSoft <- function(w) {
  .w <- w / rowSums(w)
  any(.w * (1 - .w) > sqrt(.Machine$double.eps))
}

#' The free mixing probabilities' scores for a mixture's linearized FIM
#'
#' @param fit saemFit fit
#' @param ui the model
#' @param w `.saemLinFimMixW()`
#' @return `.saemLinFimMixProbScore()` with the probabilities' names as row
#'   names, or `NULL`
#' @noRd
.saemLinFimMixProbFree <- function(fit, ui, w) {
  .mp <- tryCatch(ui$mixProbs, error = function(e) NULL)
  .p <- fit$mixProb
  if (is.null(w) || length(.mp) != ncol(w) - 1L || length(.p) != ncol(w)) {
    return(NULL)
  }
  .idf <- ui$iniDf
  .free <- !.idf$fix[match(.mp, .idf$name)]
  .a <- .saemLinFimMixProbScore(.p, .free, w)
  if (!is.null(.a)) {
    rownames(.a) <- .mp[.free]
  }
  .a
}

#' Label variance of a mixture's linearized theta score
#'
#' Weighting each component's information by membership treats the weights as
#' the labels; Louis' identity takes away the score's variance over the label,
#' `sum_k w_ik (s_ik - m_i)(s_ik - m_i)'`.  Subjects with an `ll()` row have no
#' linearized score; only their probability scores are kept.
#' @param w subject x component weights
#' @param pk per component, the per-subject parts (with their score `s`)
#' @param pA the free probabilities' complete-data scores
#'   (`.saemLinFimMixProbScore()`), appended below the theta scores, or `NULL`
#' @return the missing-information matrix, or `NULL` when no subject has one
#' @noRd
.saemLinFimLabelVar <- function(w, pk, pA = NULL) {
  .M <- NULL
  .skip <- FALSE
  # the theta-score length, for subjects that have none
  .nth <- max(0L, vapply(pk[[1]], function(.p) length(.p$s) + length(.p$sv), integer(1)))
  for (i in seq_len(nrow(w))) {
    # the theta scores, then the variance scores when the block is joint
    .s <- lapply(pk, function(.p) if (is.null(.p[[i]]$s)) NULL else c(.p[[i]]$s, .p[[i]]$sv))
    .wi <- w[i, ]
    if (sum(.wi) <= 0) {
      next
    }
    if (any(vapply(.s, is.null, logical(1)))) {
      .skip <- .skip || max(.wi) < sum(.wi)
      if (is.null(pA) || .nth == 0L) {
        next
      }
      .s <- rep(list(numeric(.nth)), length(.s))
    }
    .wi <- .wi / sum(.wi)
    .s <- rbind(do.call(cbind, .s), pA)
    .d <- .s - drop(.s %*% .wi)
    .Mi <- .d %*% (.wi * t(.d))
    .M <- if (is.null(.M)) .Mi else .M + .Mi
  }
  if (.skip) {
    .covWarn("linFim label variance left out for subjects with ll() rows")
  }
  .M
}

#' Take a mixture's label variance out of the linearized information
#'
#' @param X stacked square-root information blocks
#' @param labelVar `.saemLinFimLabelVar()`, over the thetas, then the variance
#'   parameters when `varInfo` is given, then the free probabilities
#' @param cov `.nlmixr2RobustCov(X)`, whose `NA` rows mark unidentified thetas
#' @param mixInfo the free probabilities' complete-data information, when
#'   `labelVar` carries their scores; `NULL` treats them as known
#' @param varInfo list(C = theta x variance observed cross information, B =
#'   observed variance information), when `labelVar` carries the variance scores;
#'   `NULL` leaves the variance block out
#' @return the covariance of the identified thetas from `X'X - labelVar`, or
#'   `cov` when that is not positive definite.  With `mixInfo`, the covariance
#'   has the probabilities' rows appended.  With `varInfo`, the variance block
#'   is the `varCov` attribute and its covariance with the rows is `crossCov`.
#' @noRd
.saemLinFimLabelCov <- function(X, labelVar, cov, mixInfo = NULL, varInfo = NULL) {
  if (length(which(!is.na(diag(cov)))) == 0L) {
    return(cov)
  }
  .nv <- if (is.null(varInfo)) 0L else nrow(varInfo$B)
  .np <- if (is.null(mixInfo)) 0L else nrow(mixInfo)
  # keep the thetas' correction, with the variance block and then the
  # probabilities apart (#2308)
  .tries <- unique(list(
    c(.nv > 0L, .np > 0L),
    c(FALSE, .np > 0L),
    c(.nv > 0L, FALSE),
    c(FALSE, FALSE)
  ))
  for (.try in .tries) {
    .drop <- c(
      if (!.try[1]) ncol(X) + seq_len(.nv),
      if (!.try[2]) ncol(X) + .nv + seq_len(.np)
    )
    .lv <- if (length(.drop) == 0L) labelVar else labelVar[-.drop, -.drop, drop = FALSE]
    .ret <- .saemLinFimLabelCov0(
      X,
      .lv,
      cov,
      if (.try[2]) mixInfo,
      if (.try[1]) varInfo
    )
    if (!is.null(.ret)) {
      break
    }
  }
  if (!is.null(.ret) && .nv > 0L && !.try[1]) {
    .covWarn("linFim variance block not joint: information not positive definite")
  }
  if (!is.null(.ret) && .np > 0L && !.try[2]) {
    .covWarn("linFim probabilities not joint: information not positive definite")
  }
  if (is.null(.ret)) {
    .covWarn("linFim label variance left out: information not positive definite")
    return(cov)
  }
  .ret
}

#' `.saemLinFimLabelCov()`, `NULL` when the information is not positive definite
#' @inheritParams .saemLinFimLabelCov
#' @noRd
.saemLinFimLabelCov0 <- function(X, labelVar, cov, mixInfo = NULL, varInfo = NULL) {
  .keep <- which(!is.na(diag(cov)))
  .nth <- ncol(X)
  .nv <- if (is.null(varInfo)) 0L else nrow(varInfo$B)
  .np <- if (is.null(mixInfo)) 0L else nrow(mixInfo)
  .vi <- length(.keep) + seq_len(.nv)
  .pi <- length(.keep) + .nv + seq_len(.np)
  .kp <- c(.keep, .nth + seq_len(.nv + .np))
  .info <- matrix(0, length(.kp), length(.kp))
  .info[seq_along(.keep), seq_along(.keep)] <- crossprod(X[, .keep, drop = FALSE])
  if (.nv > 0L) {
    .info[.vi, .vi] <- varInfo$B
    .info[seq_along(.keep), .vi] <- varInfo$C[.keep, , drop = FALSE]
    .info[.vi, seq_along(.keep)] <- t(varInfo$C[.keep, , drop = FALSE])
  }
  if (.np > 0L) {
    .info[.pi, .pi] <- mixInfo
  }
  .info <- .info - labelVar[.kp, .kp, drop = FALSE]
  .ch <- tryCatch(chol(.info), error = function(e) NULL)
  if (is.null(.ch) || !all(is.finite(.ch))) {
    return(NULL)
  }
  .inv <- chol2inv(.ch)
  # the rows reported: the thetas, then the probabilities
  .ri <- c(seq_along(.keep), .pi)
  .rows <- c(.keep, .nth + seq_len(.np))
  .cov <- matrix(NA_real_, .nth + .np, .nth + .np)
  .cov[seq_len(.nth), seq_len(.nth)] <- cov
  .cov[.rows, .rows] <- .inv[.ri, .ri]
  if (.nv > 0L) {
    attr(.cov, "varCov") <- .inv[.vi, .vi, drop = FALSE]
    .cross <- matrix(NA_real_, .nth + .np, .nv)
    .cross[.rows, ] <- .inv[.ri, .vi, drop = FALSE]
    attr(.cov, "crossCov") <- .cross
  }
  .cov
}

##' Covariance matrix by Fisher Information Matrix via linearization
##'
##' Get the covariance matrix of fixed effect estimates via calculating Fisher Information Matrix by linearization
##'
##' @param fit0 saemFit fit
##'
##' @return standard error of fixed effects
##'
##' @references Comets E, Lavenu A, Lavielle M. SAEMIX, an R version of the SAEM algorithm.
##' 20th meeting of the Population Approach Group in Europe, Athens, Greece
##' (2011), Abstr 2173.
##'
##' @noRd
calc.COV <- function(fit0) {
  message("Calculating covariance matrix")
  if (is(fit0, "saemFit")) {
    fit <- fit0
  } else {
    stop("'calc.COV' needs a 'saemFit' object", call. = FALSE)
  }
  .env <- attr(fit, "env")
  saem.cfg <- attr(fit, "saem.cfg")
  .rx <- .env$model
  .pars <- .rx$params
  .pars <- setNames(rep(1.1, length(.pars)), .pars)
  dopred <- attr(fit, "dopred")
  resMat <- fit$resMat
  ares <- resMat[, 1]
  bres <- resMat[, 2]
  transMat <- fit$transMat
  ares <- resMat[, 1]
  bres <- resMat[, 2]
  lambda <- transMat[, 1]
  yj <- transMat[, 2]
  low <- transMat[, 3]
  hi <- transMat[, 4]
  i1 <- saem.cfg$i1 + 1
  nphi1 <- saem.cfg$nphi1
  nphi0 <- saem.cfg$nphi0
  nphi <- nphi0 + nphi1
  N <- saem.cfg$N
  .mixW <- .saemLinFimMixW(fit, N)
  rxode2::rxProgress((N + nphi) * max(1L, ncol(.mixW)))
  on.exit(.nmProgressClose())

  ntotal <- saem.cfg$ntotal
  ix_endpnt <- saem.cfg$ix_endpnt[1:ntotal] + 1
  ares <- ares[ix_endpnt]
  bres <- bres[ix_endpnt]
  cres <- fit$resMat[ix_endpnt, 3]
  addProp <- if (is.null(saem.cfg$addProp)) 1 else saem.cfg$addProp[ix_endpnt]
  propT <- if (is.null(saem.cfg$propT)) 0L else saem.cfg$propT[ix_endpnt]
  lambda <- lambda[ix_endpnt]
  yj <- yj[ix_endpnt]
  low <- low[ix_endpnt]
  hi <- hi[ix_endpnt]
  .isLL <- .saemLlObsMask(saem.cfg, ix_endpnt)
  if (is.null(names(saem.cfg$inits$theta))) {
    names(saem.cfg$inits$theta) <- rep("", length(saem.cfg$inits$theta))
  }
  s <- matrix(names(saem.cfg$inits$theta), ncol = nphi, byrow = TRUE)
  fix.ix <- c(s) == "FIXED"
  s <- matrix(saem.cfg$inits$theta, ncol = nphi, byrow = TRUE)
  cov.ix <- !is.na(c(s))
  cov.est.ix <- !fix.ix & cov.ix

  phi <- hat.phi <- fit$mpost_phi
  omega <- fit$Gamma2_phi1
  evt <- saem.cfg$evt
  id <- evt[evt[, "EVID"] == 0, "ID"] + 1

  saem.cfg$opt <- .saemDopredOpt(saem.cfg, .env)

  .propZero <- .saemPropZero(saem.cfg)
  # An ll() endpoint has no mean to linearize and no residual variance -- dopred()
  # returns the log-density itself -- so those rows contribute the observed
  # information of their own log-likelihood instead (#871).
  .anyLL <- any(.isLL)
  .iOmega <- if (.anyLL) solve(omega) else NULL
  # a mixture's label variance needs each subject's linearized score
  .muPhi <- fit$mprior_phi
  .yT <- if (!is.null(.mixW)) {
    .Call(`_nlmixr2est_powerD`, saem.cfg$y, lambda, as.integer(yj), as.double(low), as.double(hi))
  }

  # covFull: also assemble the variance block (residual + Omega) of the linearized
  # FIM (saemix func_FIM.R blocB), returned as attributes on the theta cov.  The FIM
  # is block-diagonal (no fixed-effect<->variance cross-terms), so the theta and
  # variance blocks are inverted separately.
  .env <- attr(fit, "env")
  .ui <- if (is.environment(.env)) .env$ui else NULL
  .covFull <- !is.null(.ui) && isTRUE(rxode2::rxGetControl(.ui, "covFull", TRUE))
  .omPairs <- NULL
  .omNames <- character(0)
  .resNames <- character(0)
  .resType <- integer(0)
  .resEndpnt <- integer(0)
  if (.covFull) {
    .idf <- .ui$iniDf
    .etaN <- tryCatch(.foceiEtaThetaMap(.ui)$etaNames, error = function(e) NULL)
    # the pairs are eta indices (iniDf order); `omega` and DFi.i1 are in phi1
    # column order, which need not be the order the etas were declared in
    .op <- tryCatch(.foceiOmegaPairs(omega, .idf), error = function(e) NULL)
    .col <- .saemEtaPhi1Col(.ui, ncol(omega))
    if (
      !is.null(.op) &&
        !is.null(.etaN) &&
        !is.null(.col) &&
        nrow(.op) > 0L &&
        ncol(omega) == length(.etaN) &&
        max(.op) <= length(.etaN)
    ) {
      .omPairs <- matrix(.col[.op], ncol = 2L)
      .omNames <- .foceiOmegaCovNames(.op, .etaN)
    } else if (ncol(omega) > 0L && (is.null(.op) || nrow(.op) > 0L)) {
      .saemOmegaRowsWarn()
    }
    .ri <- .idf[!is.na(.idf$err) & !.idf$fix, , drop = FALSE]
    # a transform parameter (boxCox()/yeoJohnson() lambda) or ar() correlation is
    # not a residual SD; leave it out rather than give it a variance derivative
    .ri <- .ri[!is.na(.saemResParType(.ri$err)), , drop = FALSE]
    if (nrow(.ri) > 0L) {
      .resNames <- .ri$name
      .resType <- .saemResParType(.ri$err)
      # dVi/d(residual param) is only nonzero on its OWN endpoint's rows (#904).
      # Fail rather than guess a wrong endpoint (#856).
      .resEndpnt <- .saemResEndpointIdx(.ri$condition, .ui$predDf$cond)
      if (anyNA(.resEndpnt)) {
        # drop the WHOLE variance block, not just the residual rows: leaving
        # .omPairs in place would still invert an Omega-only blocB submatrix,
        # silently discarding its (generally nonzero) correlation with the
        # residual parameters this cfg cannot place -- an unflagged, degraded
        # Omega covariance is worse than reporting no variance block at all.
        .covWarn("covFull variance block dropped; residual parameter endpoint unknown")
        .resNames <- character(0)
        .resType <- integer(0)
        .resEndpnt <- integer(0)
        .omPairs <- NULL
        .omNames <- character(0)
      }
    }
  }
  .nom <- if (is.null(.omPairs)) 0L else nrow(.omPairs)
  .nvar <- length(.resNames) + .nom
  .doVar <- .covFull && .nvar > 0L
  # the residual entries of the variance block are built in observation space from
  # dVi/da, dVi/db, which have no counterpart once any row is a log-density; a
  # pure-ll() model has no residual parameters, so only a future mixed model loses
  # the block rather than reporting a wrong one
  if (.anyLL && length(.resNames) > 0L) {
    .doVar <- FALSE
  }
  # the per-subject information parts, linearized at hat.phi under cfg$opt
  .linParts <- function(cfg, hat.phi) {
    phi <- hat.phi
    dphi <- cutoff(abs(phi) * 1e-4, 1e-10)
    f1 <- sapply(1:nphi, function(j) {
      phi[, j] <- hat.phi[, j] + dphi[, j]
      ret <- .Call(
        `_nlmixr2est_powerD`,
        as.vector(dopred(phi, cfg$evt, cfg$opt)),
        lambda,
        as.integer(yj),
        as.double(low),
        as.double(hi)
      )
      rxode2::rxTick()
      return(ret)
    })
    f0 <- f0s <- as.vector(dopred(hat.phi, cfg$evt, cfg$opt))
    f0 <- .Call(`_nlmixr2est_powerD`, f0, lambda, as.integer(yj), as.double(low), as.double(hi))
    DF <- (f1 - f0) / dphi[id, ]
    g <- .saemResidSd(f0s, ares, bres, cfg$resW, f0, cres, addProp, propT, .propZero)
    .d2LL <- if (.anyLL) .saemLlObsHess(dopred, cfg, hat.phi, id, nphi) else NULL
    # the linearized model's residual at eta = 0, f0 - DF (hat.phi - mu)
    .res <- if (!is.null(.yT)) {
      .yT - f0 + rowSums(DF[, i1, drop = FALSE] * (hat.phi - .muPhi)[id, i1, drop = FALSE])
    }
    .base0 <- .saemPropFactor(ifelse(rep_len(propT, length(f0s)) == 1, f0, f0s), .propZero)
    .fac0 <- .base0^cres
    .logBase0 <- ifelse(.base0 > 0, log(.base0), 0) # base^c*log(base) -> 0 at a zero prediction
    .gZero <- attr(g, "zero")
    # a known residual weight multiplies both residual SD components
    .resW <- if (is.null(saem.cfg$resW)) rep(1, length(f0s)) else saem.cfg$resW
    .addProp <- rep_len(addProp, length(f0s))
    .v <- if (.doVar) {
      list(
        resNames = .resNames,
        resType = .resType,
        resEndpnt = .resEndpnt,
        omPairs = .omPairs,
        nom = .nom,
        endpnt = ix_endpnt,
        g = g,
        fac0 = .fac0,
        ares = ares,
        bres = bres,
        resW = .resW,
        addProp = .addProp,
        logBase0 = .logBase0,
        gZero = .gZero
      )
    }
    lapply(1:N, function(i) {
      ix <- id == i
      if (.anyLL) {
        return(.saemLlSubjectPart(
          i,
          ix,
          DF,
          g,
          .isLL,
          .d2LL,
          omega,
          .iOmega,
          nphi,
          i1,
          saem.cfg$Mcovariables,
          cov.est.ix,
          .doVar,
          .nom,
          .omPairs
        ))
      }
      .saemGaussSubjectPart(i, ix, DF, g, omega, nphi, i1, saem.cfg$Mcovariables, cov.est.ix, .v, .res)
    })
  }
  .pA <- .saemLinFimMixProbFree(fit, .env$ui, .mixW)
  .parts <- if (is.null(.mixW)) {
    .linParts(saem.cfg, hat.phi)
  } else {
    .saemLinFimMixParts(.mixW, saem.cfg, .linParts, .saemLinFimMixPhi(fit, hat.phi, i1), .pA)
  }
  X <- do.call("rbind", lapply(.parts, `[[`, "x"))
  ret <- .nlmixr2RobustCov(X)
  .labelVar <- attr(.parts, "labelVar")
  .blocB <- if (.doVar) Reduce(`+`, lapply(.parts, `[[`, "b"))
  .vn <- c(.resNames, .omNames)
  if (!is.null(.labelVar)) {
    # a mixture's variance block is joint with the thetas (#2286)
    .cross <- attr(.parts, "crossInfo")
    .varInfo <- NULL
    if (!is.null(.cross) && !is.null(.blocB)) {
      if (.saemLinFimMixSoft(.mixW) && !.saemLinFimCensored(.env)) {
        .varInfo <- list(C = .cross, B = attr(.parts, "varObsInfo"))
      } else {
        # labels known: each subject is one Gaussian, the block-diagonal linFim.
        # A censored row has no Gaussian residual for the observed terms.
        .vi <- ncol(X) + seq_len(nrow(.blocB))
        .labelVar <- .labelVar[-.vi, -.vi, drop = FALSE]
      }
    }
    ret <- .saemLinFimLabelCov(X, .labelVar, ret, attr(.parts, "mixInfo"), .varInfo)
    if (nrow(ret) > ncol(X)) {
      # the free probabilities' rows, appended after the thetas
      attr(ret, "mixProbNames") <- rownames(.pA)
    }
    if (!is.null(attr(ret, "crossCov"))) {
      colnames(attr(ret, "crossCov")) <- .vn
    }
  }
  if (.doVar) {
    # the variance block is an optional add-on to the (existing) theta cov; keep it
    # silent so a near-singular block at degenerate settings never pollutes $runInfo
    .varCov <- attr(ret, "varCov")
    if (is.null(.varCov)) {
      .varCov <- suppressWarnings(tryCatch(solve(.blocB), error = function(e) NULL))
    }
    attr(ret, "varCov") <- NULL
    if (!is.null(.varCov) && all(is.finite(.varCov))) {
      dimnames(.varCov) <- list(.vn, .vn)
      attr(ret, "varCov") <- .varCov
      attr(ret, "varNames") <- .vn
    }
  }
  rxode2::rxProgressStop()
  return(ret)
}
