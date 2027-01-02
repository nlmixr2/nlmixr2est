# Two-level (inter-occasion) variability for saem.
#
# saemControl(iovMethod = "twoLevel") turns the shared IOV pre-processing
# rewrite off (see the "iov" attribute on nlmixr2Est.saem) and hands the
# occasion term to the code here instead.
#
# The shared rewrite (.uiApplyIov(), R/iov.R) carries the occasion magnitude as
# a population parameter multiplying per-occasion unit-variance etas.  saem
# would move that VARIANCE through its fixed-effect-only (phi0) path and shrink
# it toward zero, so for saem (the "iovPool" attribute) the rewrite emits the
# same pooled per-occasion etas as below instead (#1319).
#
# Panhard X, Samson A (2009), "Extension of the SAEM algorithm for nonlinear
# mixed effects models with two levels of random effects", Biostatistics 10(1),
# 121-135, write the same model with the occasion term as a second variance
# component,
#
#   phi_ik = mu + b_i + c_ik,  b_i ~ N(0, Omega),  c_ik ~ N(0, Psi)
#
# which keeps the parameter mu-referenced and makes Psi an ordinary variance.
# The expansion here writes that model out for the kernel: one zero-mean eta
# per occasion level, entering ADDITIVELY behind occasion indicators, with the
# K variances constrained equal in the M-step (poolOmegaGroups, src/saem.cpp).

#' Flatten a `+` chain into its terms
#'
#' @param x language object
#' @return list of the chain's terms (the object itself when it is not a `+`)
#' @noRd
.saemIovFlattenPlus <- function(x) {
  if (is.call(x) && identical(x[[1]], quote(`+`)) && length(x) == 3L) {
    c(.saemIovFlattenPlus(x[[2]]), .saemIovFlattenPlus(x[[3]]))
  } else {
    list(x)
  }
}

#' Every maximal `+` chain in an expression
#'
#' @param x language object
#' @return list of chains, each a list of terms
#' @noRd
.saemIovPlusChains <- function(x) {
  if (!is.call(x)) {
    return(list())
  }
  if (identical(x[[1]], quote(`+`)) && length(x) == 3L) {
    return(list(.saemIovFlattenPlus(x)))
  }
  .sub <- as.list(x)[-1]
  if (length(.sub) == 0L) {
    return(list())
  }
  do.call(`c`, c(list(list()), lapply(.sub, .saemIovPlusChains)))
}

#' The mu-referenced theta an occasion eta rides on
#'
#' The occasion eta has to sit in the same additive position as a
#' mu-referenced eta -- that additive position is what makes the parameter
#' `mu + b_i + c_ik` rather than something the closed-form M-step cannot reach.
#'
#' @param ui rxode2 ui
#' @param iovName name of the occasion eta
#' @return one-row data frame of `theta`/`eta`, or `NULL` when the occasion eta
#'   does not share an additive position with exactly one mu-referenced eta
#' @noRd
.saemIovThetaFor <- function(ui, iovName) {
  .muRef <- ui$muRefDataFrame
  .chains <- do.call(`c`, c(list(list()), lapply(ui$lstExpr, .saemIovPlusChains)))
  .hit <- NULL
  for (.ch in .chains) {
    .nm <- vapply(
      .ch,
      function(t) {
        if (is.name(t)) as.character(t) else ""
      },
      character(1),
      USE.NAMES = FALSE
    )
    if (!(iovName %in% .nm)) {
      next
    }
    .w <- which(.nm %in% .muRef$eta)
    if (length(.w) != 1L) {
      next
    }
    .e <- .nm[.w]
    .hit <- unique(rbind(.hit, .muRef[.muRef$eta == .e, c("theta", "eta")]))
  }
  if (is.null(.hit) || nrow(.hit) != 1L) {
    return(NULL)
  }
  .hit
}

#' Describe a model's two-level (IOV) structure for saem
#'
#' @param ui rxode2 ui, with the `iov.x ~ v | occ` rows still in `iniDf`
#' @param data data set the fit will use; the occasion levels come from it
#' @return `NULL` when the model has no IOV.  Otherwise a list with `occVar`,
#'   `levels`, `pars` (a data frame of `iov`/`theta`/`eta`/`est`/`fix`, plus
#'   the IIV variance and the theta's value, fix flag and bounds) and
#'   `etaNames` (a list, per IOV parameter, of the per-occasion eta names).  A
#'   model outside the scope of this handling returns a character string saying
#'   why, so the caller can fall back to `iovMethod = "theta"`.
#' @noRd
.saemIovInfo <- function(ui, data) {
  .iniDf <- ui$iniDf
  .w <- which(.iovOccRows(.iniDf))
  if (length(.w) == 0L) {
    return(NULL)
  }
  .occ <- unique(lotri::lotriBaseCondition(.iniDf$condition[.w]))
  if (length(.occ) != 1L) {
    return("two-level IOV needs one occasion variable")
  }
  .off <- .w[which(
    !is.na(.iniDf$neta1[.w]) &
      .iniDf$neta1[.w] != .iniDf$neta2[.w]
  )]
  if (length(.off) > 0L) {
    return("two-level IOV cannot do correlated occasions")
  }
  if (is.null(data[[.occ]])) {
    stop("IOV variable '", .occ, "' is not present in the data ", call. = FALSE)
  }
  .lvl <- sort(unique(data[[.occ]]))
  if (!is.numeric(.lvl)) {
    stop("IOV variable '", .occ, "' must be numeric", call. = FALSE)
  }
  .pars <- NULL
  for (.i in .w) {
    .nm <- .iniDf$name[.i]
    .th <- .saemIovThetaFor(ui, .nm)
    if (is.null(.th)) {
      return("two-level IOV needs a mu-referenced parameter")
    }
    .we <- which(.iniDf$name == .th$eta & is.na(.iniDf$ntheta))
    .wt <- which(.iniDf$name == .th$theta & is.na(.iniDf$neta1))
    .pars <- rbind(
      .pars,
      data.frame(
        iov = .nm,
        theta = .th$theta,
        eta = .th$eta,
        est = .iniDf$est[.i],
        fix = .iniDf$fix[.i],
        # the IIV variance and the theta's own value, which
        # the collapsed form needs to build its blocks
        iiv = .iniDf$est[.we],
        thetaEst = .iniDf$est[.wt],
        thetaFix = .iniDf$fix[.wt],
        thetaLower = .iniDf$lower[.wt],
        thetaUpper = .iniDf$upper[.wt],
        stringsAsFactors = FALSE
      )
    )
  }
  list(
    occVar = .occ,
    levels = .lvl,
    pars = .pars,
    idOcc = .saemIovIdOcc(data, .occ),
    etaNames = setNames(lapply(.pars$iov, function(v) paste0("rx.", v, ".", .lvl)), .pars$iov)
  )
}

#' The occasions each subject has in the data
#'
#' @param data estimation data
#' @param occ occasion variable name
#' @return data frame of unique `ID` (character) / `occ` pairs, or `NULL`
#'   when the data have no `ID` column
#' @noRd
.saemIovIdOcc <- function(data, occ) {
  .idc <- which(tolower(names(data)) == "id")
  if (length(.idc) != 1L) {
    return(NULL)
  }
  .o <- data[[occ]]
  .ok <- !is.na(.o)
  unique(data.frame(
    ID = as.character(data[[.idc]][.ok]),
    occ = .o[.ok],
    stringsAsFactors = FALSE
  ))
}

#' Rewrite a ui so saem sees the occasion term as a second variance component
#'
#' Each `iov.x ~ v | occ` row becomes one zero-mean eta per observed occasion
#' level, all sharing the declared variance, combined behind occasion
#' indicators on a line of their own:
#'
#' \preformatted{  rx.iov.cl <- (occ == 1)*rx.iov.cl.1 + (occ == 2)*rx.iov.cl.2}
#'
#' Keeping the combination on its own line matters: rxode2 refuses
#' `theta + eta1 + eta2` in one additive position ("mu-ref err: currently do
#' not theta + eta1 + eta2"), but accepts `theta + eta + <variable>`, which
#' leaves `eta.cl` mu-referenced to `tcl` and puts the occasion etas in
#' `nonMuEtas` -- exactly the phi layout the kernel needs (their phi means are
#' pinned at 0 and their variances are ordinary omega entries).
#'
#' @param ui rxode2 ui
#' @param info the result of [.saemIovInfo()]
#' @return the rewritten ui
#' @noRd
.saemIovExpandUi <- function(ui, info) {
  .ui <- rxode2::rxUiDecompress(ui)
  .nm <- info$pars$iov
  # free the user's symbol: it names an eta today and has to name the combined
  # per-record value instead
  .ui <- suppressWarnings(
    eval(str2lang(paste0("rxode2::rxRename(.ui, ", paste(paste0("rx.", .nm, "=", .nm), collapse = ", "), ")")))
  )
  .iniDf <- .ui$iniDf
  .thetas <- .iniDf[is.na(.iniDf$neta1), , drop = FALSE]
  .etas <- .iniDf[is.na(.iniDf$ntheta), , drop = FALSE]
  .template <- .etas[1, ]
  if (any(names(.template) == "prior")) {
    .template$prior <- NA_character_
  }
  .template$label <- NA_character_
  # drop the occasion rows (renamed above) and renumber what is left
  .drop <- paste0("rx.", .nm)
  .etas <- .etas[!(.etas$name %in% .drop), , drop = FALSE]
  .maxEta <- 0L
  if (nrow(.etas) > 0L) {
    .etas$neta1 <- as.integer(factor(.etas$neta1, levels = sort(unique(.etas$neta1))))
    .etas$neta2 <- as.integer(factor(.etas$neta2, levels = sort(unique(.etas$neta2))))
    .maxEta <- max(.etas$neta1)
  }
  for (.i in seq_along(.nm)) {
    for (.l in info$levels) {
      .cur <- .template
      .cur$name <- paste0("rx.", .nm[.i], ".", .l)
      .cur$label <- paste0(.nm[.i], "(", info$occVar, "==", .l, ")")
      .cur$est <- info$pars$est[.i]
      .cur$fix <- info$pars$fix[.i]
      .cur$condition <- "id"
      .maxEta <- .cur$neta1 <- .cur$neta2 <- .maxEta + 1L
      .etas <- rbind(.etas, .cur)
    }
  }
  .lines <- c(
    .iovLocfLines(ui, info$occVar),
    lapply(seq_along(.nm), function(.i) {
      str2lang(paste0(
        "rx.",
        .nm[.i],
        " <- ",
        paste(paste0("(", info$occVar, " == ", info$levels, ")*", info$etaNames[[.i]]), collapse = " + ")
      ))
    }),
    # the realized per-record value, kept as an output column so the fit's data
    # frame carries `iov.x` the way the shared rewrite's does
    # (.uiFinalizeIov() renames `iov.x.rx` back to `iov.x`)
    lapply(.nm, function(v) str2lang(paste0(v, ".rx <- rx.", v)))
  )
  assign("iniDf", rbind(.thetas, .etas), envir = .ui)
  assign("lstExpr", c(.lines, .ui$lstExpr), envir = .ui)
  # .uiFinalizeIov() (R/iov.R) undoes the rewrite after the fit -- restoring the
  # `iov.x ~ v | occ` row, splitting $omega into $id/$occ, building $iov and the
  # shrinkage table.  All of that is shared; hand it the same state the shared
  # rewrite leaves behind, plus `iovTwoLevel` to say the variance comes off the
  # pooled occasion etas rather than a magnitude theta.
  .uiIovEnv$ui <- ui
  .uiIovEnv$iovVars <- .nm
  .uiIovEnv$iovDrop <- unlist(info$etaNames, use.names = FALSE)
  .uiIovEnv$lines <- .lines
  .uiIovEnv$iovTwoLevel <- info$etaNames
  .uiIovEnv$iovCollapsed <- NULL
  .uiIovEnv$muModel <- NULL
  .uiIovEnv$iovRename <-
    str2lang(paste0("rxode2::rxRename(.ui, ", paste(paste0(.nm, "=", "rx.", .nm), collapse = ", "), ")"))
  rxode2::rxUiDecompress(suppressWarnings(suppressMessages(.ui$fun())))
}

#' Strip `(` wrappers from an expression
#'
#' `(occ == 1)` parses as a call to `(` around the comparison, so a structural
#' match has to look through it.
#'
#' @param x language object
#' @return `x` with any enclosing `(` calls removed
#' @noRd
.saemIovUnparen <- function(x) {
  while (is.call(x) && identical(x[[1]], quote(`(`)) && length(x) == 2L) {
    x <- x[[2]]
  }
  x
}

#' Is this expression a `==` comparison?
#'
#' @param o language object
#' @return logical
#' @noRd
.saemIovIsCmp <- function(o) is.call(o) && identical(o[[1]], quote(`==`))

#' The eta of an `(occ == level) * eta` term
#'
#' @param term language object, one term of a `+` chain
#' @param etas names of the model's diagonal etas
#' @return the eta name, or `NA_character_` when the term is not of that shape
#' @noRd
.saemIovIndicatorSym <- function(term) {
  .t <- .saemIovUnparen(term)
  if (!is.call(.t)) {
    return(NA_character_)
  }
  if (!identical(.t[[1]], quote(`*`))) {
    return(NA_character_)
  }
  if (length(.t) != 3L) {
    return(NA_character_)
  }
  .a <- .saemIovUnparen(.t[[2]])
  .b <- .saemIovUnparen(.t[[3]])
  if (.saemIovIsCmp(.a) && is.name(.b)) {
    return(as.character(.b))
  }
  if (.saemIovIsCmp(.b) && is.name(.a)) {
    return(as.character(.a))
  }
  NA_character_
}

#' The eta an `(occ == level) * <sym>` term ultimately names
#'
#' @param term language object, one term of a `+` chain
#' @param etas names of the model's diagonal etas
#' @param ui rxode2 ui, needed only to follow the collapsed form's variable
#' @return the eta name, or `NA_character_`
#' @noRd
.saemIovIndicatorEta <- function(term, etas, ui = NULL) {
  .sym <- .saemIovIndicatorSym(term)
  if (is.na(.sym)) {
    return(NA_character_)
  }
  if (.sym %in% etas) {
    return(.sym)
  }
  # collapsed form: the indicator multiplies a VARIABLE whose own line carries
  # the occasion's mu-referenced eta (rx.cl.1 <- exp(rx.tcl.1 + rx.eta.cl.1)),
  # so follow it through to that eta
  if (is.null(ui)) {
    return(NA_character_)
  }
  .li <- .saemIovLineFor2(ui, .sym, etas)
  if (is.na(.li)) {
    return(NA_character_)
  }
  .li
}

#' The single diagonal eta on the line defining `sym`, if there is exactly one
#'
#' @param ui rxode2 ui
#' @param sym name of an assigned variable
#' @param etas names of the model's diagonal etas
#' @return the eta name, or `NA_character_`
#' @noRd
.saemIovLineFor2 <- function(ui, sym, etas) {
  for (.l in ui$lstExpr) {
    if (!is.call(.l)) {
      next
    }
    if (!(identical(.l[[1]], quote(`<-`)) || identical(.l[[1]], quote(`=`)))) {
      next
    }
    if (!is.name(.l[[2]]) || as.character(.l[[2]]) != sym) {
      next
    }
    .v <- intersect(all.vars(.l[[3]]), etas)
    if (length(.v) == 1L) {
      return(.v)
    }
    return(NA_character_)
  }
  NA_character_
}

#' The right-hand side of an assignment, or NULL
#'
#' @param line language object, one model line
#' @return the right-hand side, or `NULL` when the line is not an assignment
#' @noRd
.saemIovRhs <- function(line) {
  if (!is.call(line)) {
    return(NULL)
  }
  if (!(identical(line[[1]], quote(`<-`)) || identical(line[[1]], quote(`=`)))) {
    return(NULL)
  }
  .saemIovUnparen(line[[3]])
}

#' The etas of a line that is exactly a sum of `(occ == level) * eta` terms
#'
#' @param line one model line
#' @param etas names of the model's diagonal etas
#' @return character vector of the etas, or `NULL` when the line is not that shape
#' @noRd
.saemIovIndicatorSumEtas <- function(line, etas, ui = NULL) {
  .rhs <- .saemIovRhs(line)
  if (is.null(.rhs) || !is.call(.rhs)) {
    return(NULL)
  }
  if (!identical(.rhs[[1]], quote(`+`))) {
    return(NULL)
  }
  .terms <- .saemIovFlattenPlus(.rhs)
  if (length(.terms) < 2L) {
    return(NULL)
  }
  .e <- vapply(.terms, .saemIovIndicatorEta, character(1), etas = etas, ui = ui, USE.NAMES = FALSE)
  if (anyNA(.e) || anyDuplicated(.e) > 0L) {
    return(NULL)
  }
  .e
}

#' Occasion-eta pool groups read back out of the model
#'
#' The pooling constraint is recovered from the model text rather than carried
#' alongside it: a line whose right-hand side is exactly a sum of
#' `(occ == level) * eta` terms says those etas are one occasion parameter
#' observed at different levels, so they estimate ONE variance (`Psi`).  The
#' legacy rewrite's line is a PRODUCT (`magnitude * (sum)`), so it does not
#' match and is left alone.
#'
#' @param ui rxode2 ui, already expanded by [.saemIovExpandUi()]
#' @return list of character vectors, one per pool group; empty when there is
#'   nothing to pool
#' @noRd
.saemIovPoolFromModel <- function(ui) {
  .idf <- ui$iniDf
  .etas <- .idf[!is.na(.idf$neta1) & .idf$neta1 == .idf$neta2, "name"]
  .groups <- lapply(ui$lstExpr, .saemIovIndicatorSumEtas, etas = .etas, ui = ui)
  .groups[!vapply(.groups, is.null, logical(1))]
}

# Pool-group id for every phi1 column, in Gamma2_phi1 (saemEtaNames) order.
# Columns sharing a non-zero id estimate one variance; 0 means the column has
# its own.
#' @export
rxUiGet.saemOmegaPool <- function(x, ...) {
  .ui <- x[[1]]
  .names <- rxUiGet.saemEtaNames(x, ...)
  .ret <- rep(0L, length(.names))
  .groups <- .saemIovPoolFromModel(.ui)
  .g <- 0L
  for (.grp in .groups) {
    .w <- which(.names %in% .grp)
    if (length(.w) < 2L) {
      next
    }
    .g <- .g + 1L
    .ret[.w] <- .g
  }
  .ret
}
attr(rxUiGet.saemOmegaPool, "rstudio") <- c(0L, 0L)

#' The model whose mu-referencing decides two-level IOV
#'
#' The two-level form only renames the occasion eta, so it can expand a line
#' the later mu rewrite (`.uiApplyMuRewrite()`) mu-references; the collapsed
#' form rebuilds the line and needs it mu-referenced as written.
#'
#' @param ui rxode2 ui
#' @param data estimation data
#' @param control saem control
#' @return the ui to judge
#' @noRd
.saemIovScopeUi <- function(ui, data, control) {
  if (identical(control$iovMethod, "twoLevel")) {
    return(.muRewritePreview(ui, "saem", data, control))
  }
  ui
}

#' Occasion levels in force on the records the fit scores
#'
#' A missing occasion is filled the way the expansion's `locf()` reads it:
#' carried forward in time within the subject (back from its first value before
#' that).
#'
#' @param data estimation data
#' @param occVar name of the occasion variable
#' @return the distinct non-missing occasion levels on observation records
#' @noRd
.saemIovObsLevels <- function(data, occVar) {
  .d <- as.data.frame(data)
  # an upper-case column wins over a covariate spelled the same in lower case
  .d <- .d[, order(names(.d) != toupper(names(.d))), drop = FALSE]
  names(.d) <- toupper(names(.d))
  .d <- .d[, !duplicated(names(.d)), drop = FALSE]
  .obs <- if (is.null(.d[["DV"]]) || is.null(.d[["TIME"]])) {
    .nlmixrDataObsRows(data)
  } else {
    .nmObsRows(.nmWithEvid(.d))
  }
  .occ <- data[[occVar]]
  .id <- if (is.null(.d[["ID"]])) rep(1L, nrow(.d)) else .d[["ID"]]
  .time <- if (is.null(.d[["TIME"]])) seq_len(nrow(.d)) else .nmAsDouble(.d[["TIME"]])
  for (.w in split(seq_len(nrow(.d)), .id)) {
    # in etTrans() order: by time, events before observations at a tie
    .w <- .w[order(.time[.w], .obs[.w])]
    .k <- which(!is.na(.occ[.w]))
    if (length(.k) > 0L) {
      # the last non-missing record at or before each one
      .occ[.w] <- .occ[.w][.k[pmax(findInterval(seq_along(.w), .k), 1L)]]
    }
  }
  .occ <- .occ[.obs]
  unique(.occ[!is.na(.occ)])
}

#' Two-level IOV expansion, as a pre-processing hook
#'
#' Runs at the same point in the pipeline as the shared rewrite it replaces --
#' which matters: `.preProcessBoundedTransform` runs LAST and rewrites a bounded
#' theta into an lhs expression (`tcl <- 4.6 - exp(rxBoundedTr.tcl)`), which
#' takes that theta out of `muRefDataFrame`.  Expanding after that would see a
#' parameter that is no longer mu-referenced and decline, while the shared
#' rewrite had already stood down -- leaving the occasion term unhandled.
#'
#' @param ui rxode2 ui
#' @param est estimation routine name
#' @param data data set for the fit
#' @param control control object
#' @return `NULL`, or a list with the rewritten `ui`
#' @noRd
#' @author Matthew L. Fidler
.uiApplyIovTwoLevel <- function(ui, est, data, control) {
  if (!identical(est, "saem")) {
    return(NULL)
  }
  .m <- control$iovMethod
  if (!(identical(.m, "twoLevel") || identical(.m, "collapsed"))) {
    return(NULL)
  }
  .info <- .saemIovInfo(.saemIovScopeUi(ui, data, control), data)
  # a character is a decline; .uiApplyIov() has already fallen back to the
  # shared rewrite for it, so there is nothing left to do here
  if (!is.list(.info)) {
    return(NULL)
  }
  if (identical(.m, "collapsed")) {
    # one observed level cannot split Omega from Psi
    if (length(.saemIovObsLevels(data, .info$occVar)) >= 2L) {
      return(list(ui = .saemIovExpandUiCollapsed(ui, .info)))
    }
    warning("collapsed IOV needs 2+ observed occasions; used iovMethod='twoLevel'", call. = FALSE)
    # the collapsed flag also switches the M-step's shared-mean pooling
    control$iovMethod <- "twoLevel"
    return(list(ui = .saemIovExpandUi(ui, .info), control = control))
  }
  list(ui = .saemIovExpandUi(ui, .info))
}

preProcessHooksAdd(".uiApplyIovTwoLevel", .uiApplyIovTwoLevel)


#' Substitute symbols in an expression, dropping some from `+` chains
#'
#' @param x language object
#' @param sub named character vector, `old = new`
#' @param drop character vector of symbols to remove from any `+` chain
#' @return the rewritten expression
#' @noRd
.saemIovSubst <- function(x, sub, drop = character(0)) {
  if (is.name(x)) {
    .n <- as.character(x)
    if (.n %in% names(sub)) {
      return(as.name(sub[[.n]]))
    }
    return(x)
  }
  if (!is.call(x)) {
    return(x)
  }
  if (identical(x[[1]], quote(`+`)) && length(x) == 3L) {
    .terms <- .saemIovFlattenPlus(x)
    .keep <- Filter(function(t) !(is.name(t) && as.character(t) %in% drop), .terms)
    .keep <- lapply(.keep, .saemIovSubst, sub = sub, drop = drop)
    if (length(.keep) == 0L) {
      return(0)
    }
    .out <- .keep[[1]]
    for (.i in seq_along(.keep)[-1]) {
      .out <- call("+", .out, .keep[[.i]])
    }
    return(.out)
  }
  as.call(lapply(as.list(x), .saemIovSubst, sub = sub, drop = drop))
}

#' The model line that defines a parameter from its mu-referenced eta
#'
#' @param ui rxode2 ui
#' @param eta name of the mu-referenced eta
#' @return the index of the line, or `NA_integer_`
#' @noRd
.saemIovLineFor <- function(ui, eta) {
  .w <- which(vapply(
    ui$lstExpr,
    function(l) {
      .rhs <- .saemIovRhs(l)
      !is.null(.rhs) && eta %in% all.vars(.rhs)
    },
    logical(1)
  ))
  if (length(.w) != 1L) {
    return(NA_integer_)
  }
  .w
}


#' Reason the collapsed sampler cannot take this model
#'
#' On top of [.saemIovInfo()]'s own scope: the collapsed form shares ONE theta
#' across the occasion columns, and the exact constrained solve for it is the
#' equal-weight average only because the block is compound-symmetric (`1` is an
#' eigenvector of a CS matrix, so `Gamma^-1 1` is proportional to `1`).  That
#' argument needs the intercept-only design, so a mu-referenced covariate on the
#' occasion parameter's theta is out of scope.
#'
#' @param ui rxode2 ui
#' @param info the result of [.saemIovInfo()]
#' @return `NULL`, or a short character reason
#' @noRd
.saemIovCollapsedDecline <- function(ui, info) {
  if (!is.list(info)) {
    return(NULL)
  }
  .cov <- ui$muRefCovariateDataFrame
  if (is.data.frame(.cov) && any(.cov$theta %in% info$pars$theta)) {
    return("collapsed IOV cannot do a covariate on that theta")
  }
  NULL
}
#' The bounded per-occasion theta copies of a collapsed IOV rewrite
#'
#' @param ui rxode2 ui after the collapsed rewrite
#' @return names of the `rx.<theta>.<level>` copies with a finite bound
#' @noRd
.saemIovCollapsedBoundCopies <- function(ui) {
  .info <- .uiIovEnv$iovCollapsed
  if (is.null(.info)) {
    return(character(0))
  }
  .nm <- unlist(lapply(.info$pars$theta, function(t) paste0("rx.", t, ".", .info$levels)), use.names = FALSE)
  .iniDf <- ui$iniDf
  .w <- match(.nm, .iniDf$name)
  .nm <- .nm[!is.na(.w)]
  .w <- .w[!is.na(.w)]
  .nm[is.finite(.iniDf$lower[.w]) | is.finite(.iniDf$upper[.w])]
}
#' Collapse the pooled occasion columns of a saem parameter history
#'
#' The K per-occasion variances move together (`poolOmegaGroups`), so the
#' history keeps one `V(<iov>)` column for them instead of K internal
#' `V(rx.<iov>.<k>)` copies.
#'
#' @param ph parameter history data frame
#' @param groups named list, user IOV parameter -> its per-occasion eta names
#' @return the collapsed data frame
#' @noRd
.saemIovCollapseParHist <- function(ph, groups) {
  for (.v in names(groups)) {
    .w <- which(names(ph) %in% paste0("V(", groups[[.v]], ")"))
    if (length(.w) == 0L) {
      next
    }
    names(ph)[.w[1]] <- paste0("V(", .v, ")")
    if (length(.w) > 1L) {
      ph <- ph[, -.w[-1], drop = FALSE]
    }
  }
  ph
}

#' Contract the pooled occasion columns of a covariance matrix
#'
#' `$cov` carries one row/column per phi1 column, so the K per-occasion columns
#' of a two-level parameter appear K times under their internal `om.rx.<iov>.<k>`
#' names.  They estimate ONE variance -- the M-step pins them equal
#' (`poolOmegaGroups`, src/saem.cpp) -- so tie them: with `J` mapping the shared
#' parameters onto the copies, the tied information is `J' I J` (`I` the
#' inverse of `cv`).  A `cv` that cannot be inverted is contracted by averaging
#' the copies instead (the delta method for `mean(v_1, ..., v_K)`).  Rows with a
#' non-finite variance are left out of both and come back NA.
#'
#' The collapsed row keeps the position of the group's first member so the rest
#' of the matrix keeps its order.
#'
#' @param cv covariance matrix, or `NULL`
#' @param groups named list, user IOV parameter -> its per-occasion eta names
#' @return the contracted matrix
#' @noRd
.saemIovCollapseCov <- function(cv, groups) {
  if (!is.matrix(cv) || is.null(rownames(cv)) || length(groups) == 0L) {
    return(cv)
  }
  .nm <- rownames(cv)
  .grp <- lapply(groups, function(g) {
    .w <- match(paste0("om.", g), .nm)
    .w[!is.na(.w)]
  })
  # a single observed level is a group of one: still renamed to `om.<iov>`
  .grp <- .grp[vapply(.grp, length, integer(1)) >= 1L]
  if (length(.grp) == 0L) {
    return(cv)
  }
  .rows <- .saemIovCovRows(.nm, .grp)
  .j <- matrix(0, nrow = length(.nm), ncol = length(.rows))
  for (.k in seq_along(.rows)) {
    .j[.rows[[.k]]$idx, .k] <- 1
  }
  # an unidentified (NA) row stays NA without spoiling the rest
  .ok <- is.finite(diag(cv))
  .oo <- colSums(.j[!.ok, , drop = FALSE]) == 0
  .out <- matrix(NA_real_, length(.rows), length(.rows))
  .cvo <- cv[.ok, .ok, drop = FALSE]
  .jo <- .j[.ok, .oo, drop = FALSE]
  .sub <- tryCatch(
    {
      .tied <- solve(crossprod(.jo, solve(.cvo, .jo)))
      (.tied + t(.tied)) / 2
    },
    error = function(e) NULL
  )
  if (is.null(.sub) || !all(is.finite(.sub))) {
    .a <- t(.jo) / colSums(.jo)
    .sub <- .a %*% .cvo %*% t(.a)
  }
  .out[.oo, .oo] <- .sub
  .rn <- vapply(.rows, function(r) r$nm, character(1))
  dimnames(.out) <- list(.rn, .rn)
  .out
}
#' The rows a contracted covariance matrix will have
#'
#' One entry per output row, in input order: the input indices that feed it and
#' the name it takes.  A pooled group contributes a single entry at the position
#' of its first member, so the rest of the matrix keeps its order.
#'
#' @param nm rownames of the input matrix
#' @param grp named list of pooled index vectors, each of length >= 1
#' @return list of `list(idx, nm)`
#' @noRd
.saemIovCovRows <- function(nm, grp) {
  # group id of every row; 0 where the row is not pooled
  .of <- integer(length(nm))
  for (.j in seq_along(grp)) {
    .of[grp[[.j]]] <- .j
  }
  .rows <- list()
  .seen <- integer(0)
  for (.i in seq_along(nm)) {
    .j <- .of[.i]
    if (.j == 0L) {
      .rows[[length(.rows) + 1L]] <- list(idx = .i, nm = nm[.i])
    } else if (!(.j %in% .seen)) {
      .seen <- c(.seen, .j)
      .rows[[length(.rows) + 1L]] <-
        list(idx = grp[[.j]], nm = paste0("om.", names(grp)[.j]))
    }
  }
  .rows
}
#' Build one IOV parameter's collapsed lines, thetas and eta block
#'
#' @param ui rxode2 ui being rewritten
#' @param lst its model lines
#' @param info the `.saemIovInfo()` result
#' @param i row of `info$pars` to build
#' @param lvl occasion levels
#' @param thetaTpl,etaTpl template `iniDf` rows
#' @return list of `lines`, `dropTheta`, `dropEta`, `theta` and `etaBlock`
#' @noRd
.saemIovCollapsedOne <- function(ui, lst, info, i, lvl, thetaTpl, etaTpl) {
  .th <- info$pars$theta[i]
  .et <- info$pars$eta[i]
  .iv <- info$pars$iov[i]
  .li <- .saemIovLineFor(ui, .et)
  if (is.na(.li)) {
    stop("cannot find the model line for '", .et, "'", call. = FALSE)
  }
  .line <- lst[[.li]]
  .lhs <- as.character(.line[[2]])
  .rhs <- .line[[3]]
  .colNames <- paste0("rx.", .lhs, ".", lvl)
  .thNames <- paste0("rx.", .th, ".", lvl)
  .etNames <- paste0("rx.", .et, ".", lvl)
  .lines <- lapply(seq_along(lvl), function(.k) {
    call(
      "<-",
      as.name(.colNames[.k]),
      .saemIovSubst(.rhs, sub = stats::setNames(c(.thNames[.k], .etNames[.k]), c(.th, .et)), drop = .iv)
    )
  })
  .lines[[length(.lines) + 1L]] <-
    str2lang(paste0(.lhs, " <- ", paste(paste0(.colNames, "*(", info$occVar, " == ", lvl, ")"), collapse = " + ")))
  .theta <- do.call(
    rbind,
    lapply(seq_along(lvl), function(.k) {
      .cur <- thetaTpl
      .cur$name <- .thNames[.k]
      .cur$est <- info$pars$thetaEst[i]
      .cur$fix <- info$pars$thetaFix[i]
      .cur$label <- NA_character_
      # the template is the first theta's row; a copy reports its own theta's rule
      if ("backTransform" %in% names(.cur)) {
        .cur$backTransform <- ui$iniDf$backTransform[ui$iniDf$name == .th][1]
      }
      # the copies keep the theta's bounds; the M-step holds the pooled mean
      # inside them (.saemLambda1BoundNames())
      .cur$lower <- info$pars$thetaLower[i]
      .cur$upper <- info$pars$thetaUpper[i]
      .cur$condition <- NA_character_
      .cur$err <- NA_character_
      .cur
    })
  )
  list(
    lines = .lines,
    dropTheta = .th,
    dropEta = c(.et, .iv),
    theta = .theta,
    # the joint covariance of phi_i over occasions: Omega + Psi on the
    # diagonal, Omega off it
    etaBlock = list(
      names = .etNames,
      tpl = etaTpl,
      diag = info$pars$iiv[i] + info$pars$est[i],
      off = info$pars$iiv[i],
      fix = info$pars$fix[i]
    )
  )
}
#' Rewrite a ui for the collapsed (Panhard & Samson) sampler
#'
#' Where [.saemIovExpandUi()] keeps `b_i` and `c_ik` as separate columns, this
#' carries `phi_ik = mu + b_i + c_ik` in ONE column per occasion:
#'
#' \preformatted{  rx.cl.1 <- exp(rx.tcl.1 + rx.eta.cl.1)
#'   rx.cl.2 <- exp(rx.tcl.2 + rx.eta.cl.2)
#'   cl <- rx.cl.1*(occ == 1) + rx.cl.2*(occ == 2)}
#'
#' One mu-reference per LINE is load bearing: rxode2 detects only the first
#' additive `theta + eta` group in a line, so putting both occasions on one line
#' leaves the second eta non-mu-referenced.  Split this way, every occasion
#' column is an ordinary mu-referenced parameter -- its own phi column, its own
#' omega entry, mean estimated rather than pinned.
#'
#' The etas are declared as one CORRELATED block so `covstruct` carries the
#' off-diagonals: the block is `Omega + Psi` on the diagonal and `Omega` off it,
#' which is the joint covariance of `phi_i` across occasions.  The equality
#' constraints that make it compound-symmetric (and tie the K thetas to the
#' single `mu` the user declared) are imposed in the M-step.
#'
#' @param ui rxode2 ui
#' @param info the result of [.saemIovInfo()]
#' @return the rewritten ui
#' @noRd
.saemIovExpandUiCollapsed <- function(ui, info) {
  # rxUiDecompress is NOT a copy: work on one, so `ui` stays the user's model
  # for the prior penalty (.likPenaltyPriorUi()).  The finalizer still takes
  # the snapshot below as VALUES.
  .ui <- rxode2::rxUiDecompress(rxode2::.copyUi(ui))
  info$origIniDf <- .ui$iniDf
  info$origLstExpr <- .ui$lstExpr
  .oe <- .ui$iniDf
  info$etaOrder <- .oe$name[!is.na(.oe$neta1) & .oe$neta1 == .oe$neta2 & !(.oe$name %in% info$pars$iov)]
  .iniDf <- .ui$iniDf
  .lst <- .ui$lstExpr
  .lvl <- info$levels
  .thetas <- .iniDf[is.na(.iniDf$neta1), , drop = FALSE]
  .etas <- .iniDf[is.na(.iniDf$ntheta), , drop = FALSE]
  .thetaTpl <- .thetas[1, ]
  .etaTpl <- .etas[1, ]
  if (any(names(.thetaTpl) == "prior")) {
    .thetaTpl$prior <- NA_character_
  }
  if (any(names(.etaTpl) == "prior")) {
    .etaTpl$prior <- NA_character_
  }

  .built <- lapply(seq_along(info$pars$iov), function(.i) {
    .saemIovCollapsedOne(.ui, .lst, info, .i, .lvl, .thetaTpl, .etaTpl)
  })
  .newLines <- c(.iovLocfLines(ui, info$occVar), do.call(`c`, lapply(.built, function(b) b$lines)))
  .dropTheta <- vapply(.built, function(b) b$dropTheta, character(1))
  .dropEta <- unlist(lapply(.built, function(b) b$dropEta), use.names = FALSE)
  .addTheta <- do.call(rbind, lapply(.built, function(b) b$theta))
  .addEtaBlocks <- lapply(.built, function(b) b$etaBlock)

  .lst <- .lst[-vapply(info$pars$eta, function(e) .saemIovLineFor(.ui, e), integer(1))]
  .thetas <- .thetas[!(.thetas$name %in% .dropTheta), , drop = FALSE]
  .etas <- .etas[!(.etas$name %in% .dropEta), , drop = FALSE]
  .thetas <- rbind(.thetas, .addTheta)
  .thetas$ntheta <- seq_len(nrow(.thetas))
  .maxEta <- 0L
  if (nrow(.etas) > 0L) {
    .etas$neta1 <- as.integer(factor(.etas$neta1, levels = sort(unique(.etas$neta1))))
    .etas$neta2 <- as.integer(factor(.etas$neta2, levels = sort(unique(.etas$neta2))))
    .maxEta <- max(.etas$neta1)
  }
  for (.b in .addEtaBlocks) {
    .idx <- .maxEta + seq_along(.b$names)
    .maxEta <- max(.idx)
    for (.a in seq_along(.b$names)) {
      for (.c in seq_len(.a)) {
        .cur <- .b$tpl
        .cur$neta1 <- .idx[.a]
        .cur$neta2 <- .idx[.c]
        .cur$est <- if (.a == .c) .b$diag else .b$off
        .cur$fix <- .b$fix
        .cur$condition <- "id"
        .cur$label <- NA_character_
        .cur$name <- if (.a == .c) {
          .b$names[.a]
        } else {
          paste0("(", .b$names[.c], ",", .b$names[.a], ")")
        }
        .etas <- rbind(.etas, .cur)
      }
    }
  }
  assign("iniDf", rbind(.thetas, .etas), envir = .ui)
  assign("lstExpr", c(.newLines, .lst), envir = .ui)
  .uiIovEnv$ui <- ui
  .uiIovEnv$iovVars <- info$pars$iov
  .uiIovEnv$iovDrop <- unlist(lapply(.addEtaBlocks, function(b) b$names), use.names = FALSE)
  .uiIovEnv$lines <- .newLines
  .uiIovEnv$iovTwoLevel <- NULL
  .uiIovEnv$iovCollapsed <- info
  .uiIovEnv$muModel <- NULL
  .uiIovEnv$iovRename <- NULL
  rxode2::rxUiDecompress(suppressWarnings(suppressMessages(.ui$fun())))
}
#' Recover Omega, Psi and mu from a collapsed fit's compound-symmetric block
#'
#' The fitted block is `Omega + Psi` on the diagonal and `Omega` off it, and the
#' M-step holds it compound-symmetric, so reading any one entry of each kind is
#' enough; the mean over the group is used so a fit stopped mid-annealing still
#' gives a sensible answer.
#'
#' @param om fitted omega matrix over the collapsed etas
#' @param th named fitted theta vector
#' @param info the `.saemIovInfo()` result stashed at expansion time
#' @return list of `theta`, `omega` and `psi`, each named by IOV parameter
#' @noRd
.saemIovCollapsedParts <- function(om, th, info) {
  .lvl <- info$levels
  .theta <- .omega <- .psi <- stats::setNames(rep(NA_real_, nrow(info$pars)), info$pars$iov)
  for (.i in seq_len(nrow(info$pars))) {
    .en <- paste0("rx.", info$pars$eta[.i], ".", .lvl)
    .tn <- paste0("rx.", info$pars$theta[.i], ".", .lvl)
    .en <- .en[.en %in% rownames(om)]
    .tn <- .tn[.tn %in% names(th)]
    if (length(.en) < 2L || length(.tn) < 1L) {
      next
    }
    .d <- mean(diag(om[.en, .en, drop = FALSE]))
    .o <- om[.en, .en, drop = FALSE]
    .o <- mean(.o[upper.tri(.o)])
    .theta[.i] <- mean(th[.tn])
    .omega[.i] <- .o
    .psi[.i] <- .d - .o
  }
  list(theta = .theta, omega = .omega, psi = .psi)
}
#' Rebuild the user's original ui from a collapsed fit
#'
#' Puts the collapsed block's estimates back on the parameters the user wrote:
#' the mu theta, its IIV variance and its IOV variance.
#'
#' @param env the fit environment, modified in place
#' @param info the `.saemIovInfo()` result
#' @param parts the `.saemIovCollapsedParts()` decomposition
#' @return `NULL`, called for its side effects
#' @noRd
.saemIovRestoreUi <- function(env, info, parts) {
  .fitIni <- env$ui$iniDf
  .orig <- rxode2::rxUiDecompress(.uiIovEnv$ui)
  .ini <- info$origIniDf
  # carry every estimate that survived the rewrite unchanged
  .keep <- match(.ini$name, .fitIni$name)
  .ok <- !is.na(.keep)
  .ini$est[.ok] <- .fitIni$est[.keep[.ok]]
  # then the three the collapsed block owns
  for (.i in seq_len(nrow(info$pars))) {
    .p <- info$pars[.i, ]
    .ini$est[.ini$name == .p$theta & is.na(.ini$neta1)] <- parts$theta[[.i]]
    .ini$est[.ini$name == .p$eta & is.na(.ini$ntheta)] <- parts$omega[[.i]]
    .ini$est[.ini$name == .p$iov & is.na(.ini$ntheta)] <- parts$psi[[.i]]
  }
  .newIni <- as.expression(lotri::as.lotri(.ini))
  .newIni[[1]] <- quote(`ini`)
  # .getUiFunFromIniAndModel() hands back a model FUNCTION, not a ui -- the
  # shared finalizer only ends up with a ui because its rxRename() call
  # evaluates one.  There is no rename here, so build the ui explicitly.
  .uiFun <- .getUiFunFromIniAndModel(.orig, .newIni, rxode2::as.model(info$origLstExpr))
  .ui <- rxode2::rxUiDecompress(
    suppressWarnings(suppressMessages(.uiFun()))
  )
  assign("ui", .ui, envir = env)
  assign("iniDf0", info$origIniDf, envir = env)
  assign("omega", .ui$omega, envir = env)
  invisible()
}
#' Put a collapsed fit's estimates back on the user's parameter names
#'
#' Drops the generated `rx.<theta>.<k>` entries from `fixef` in favour of the
#' single mu theta, and splits the collapsed etas into `ranef` and `iov`.
#'
#' @inheritParams .saemIovRestoreUi
#' @return `NULL`, called for its side effects
#' @noRd
.saemIovRestoreEst <- function(env, info, parts) {
  .fx <- env$fixef
  .drop <- unlist(
    lapply(seq_len(nrow(info$pars)), function(i) {
      paste0("rx.", info$pars$theta[i], ".", info$levels)
    }),
    use.names = FALSE
  )
  .fx <- .fx[!(names(.fx) %in% .drop)]
  for (.i in seq_len(nrow(info$pars))) {
    .fx[[info$pars$theta[.i]]] <- parts$theta[[.i]]
  }
  assign("fixef", .fx[.saemIovUserOrder(names(.fx), info)], envir = env)

  # The collapsed columns hold phi_ik = mu + b_i + c_ik jointly; split them
  # into the conditional estimates of b_i and c_ik under the fitted variances.
  .split <- .saemIovSplitRanef(env$ranef, info, parts)
  if (!is.null(.split)) {
    assign("ranef", .split$ranef, envir = env)
    if (!is.null(.split$iov)) assign("iov", .split$iov, envir = env)
  }
  invisible()
}
#' Names in the user's theta order, anything else after
#'
#' @param nm names to order
#' @param info the `.saemIovInfo()` result
#' @return `nm`, reordered
#' @noRd
.saemIovUserOrder <- function(nm, info) {
  .ini <- info$origIniDf
  .th <- .ini$name[!is.na(.ini$ntheta)][order(.ini$ntheta[!is.na(.ini$ntheta)])]
  .th <- intersect(.th, nm)
  c(.th, setdiff(nm, .th))
}
#' SEs of collapsed thetas: the delta-method SE of their copies' shared mean
#'
#' @param copies named list, theta -> the names of its per-occasion copies
#' @param cov covariance matrix over the copies
#' @return named numeric vector, `NA` where `cov` lacks a copy
#' @noRd
.saemIovCollapsedSe <- function(copies, cov) {
  vapply(
    copies,
    function(.tn) {
      if (!is.matrix(cov) || !all(.tn %in% rownames(cov))) {
        return(NA_real_)
      }
      .v <- sum(cov[.tn, .tn, drop = FALSE]) / length(.tn)^2
      if (is.finite(.v) && .v >= 0) sqrt(.v) else NA_real_
    },
    double(1)
  )
}
#' Shrinkage of restored etas, in the rows of an existing shrinkage table
#'
#' @param om named variance matrix of the etas
#' @param eta data frame of an id column followed by one column per eta
#' @param rows row names of the table the result is laid into
#' @return data frame with one column per eta and the rows `rows`
#' @noRd
.saemIovShrinkCols <- function(om, eta, rows) {
  .pars <- .Call(`_nlmixr2est_nlmixr2Parameters`, double(0), eta)
  .s <- as.data.frame(.Call(`_nlmixr2est_calcShrinkOnly`, om, .pars$eta.lst, nrow(eta)))
  .s <- .s[match(rows, rownames(.s)), colnames(om), drop = FALSE]
  rownames(.s) <- rows
  .s
}
#' Put a collapsed fit's shrinkage back on the user's etas
#'
#' Recomputes `$shrink` from the restored between-subject etas and occasion
#' deviations, laid out as the shared rewrite lays it: `id` and one table per
#' occasion variable.
#'
#' @inheritParams .saemIovRestoreUi
#' @return `NULL`, called for its side effects
#' @noRd
.saemIovRestoreShrink <- function(env, info, parts) {
  .sh <- get0("shrink", envir = env, inherits = FALSE)
  .re <- get0("ranef", envir = env, inherits = FALSE)
  if (!is.data.frame(.sh) || !is.data.frame(.re)) {
    return(invisible())
  }
  .copies <- unlist(lapply(info$pars$eta, function(e) paste0("rx.", e, ".", info$levels)), use.names = FALSE)
  .eta <- intersect(info$pars$eta, names(.re))
  if (!any(.copies %in% names(.sh)) || length(.eta) == 0L) {
    return(invisible())
  }
  .om <- env$ui$omega
  .omId <- if (is.list(.om)) .om$id else .om
  .rows <- rownames(.sh)
  .id <- .sh[, !(names(.sh) %in% .copies), drop = FALSE]
  .new <- .saemIovShrinkCols(.omId[.eta, .eta, drop = FALSE], .re[, c(names(.re)[1], .eta), drop = FALSE], .rows)
  .id <- cbind(.id, .new)
  .id <- .id[, c(intersect(info$etaOrder, names(.id)), setdiff(names(.id), info$etaOrder)), drop = FALSE]
  .ret <- list(id = .id)
  .iov <- get0("iov", envir = env, inherits = FALSE)[[info$occVar]]
  .psi <- parts$psi[names(parts$psi) %in% names(.iov)]
  if (is.data.frame(.iov) && length(.psi) > 0L) {
    .iov <- .iov[.iovPresentRows(env$origData, .iov[[1]], .iov[[info$occVar]], info$occVar), , drop = FALSE]
    .pm <- diag(unname(.psi), length(.psi))
    dimnames(.pm) <- list(names(.psi), names(.psi))
    .ret[[info$occVar]] <- .saemIovShrinkCols(.pm, .iov[, c(names(.iov)[1], names(.psi)), drop = FALSE], .rows)
  }
  assign("shrink", .ret, envir = env)
  invisible()
}
#' Put a collapsed fit's parameter tables back on the user's theta names
#'
#' Each IOV parameter's `rx.<theta>.<k>` rows become one `<theta>` row: the
#' shared mean, the delta-method SE of that mean from `$cov`, and the BSV of
#' the restored between-subject eta.
#'
#' @inheritParams .saemIovRestoreUi
#' @return `NULL`, called for its side effects
#' @noRd
.saemIovRestoreParFixed <- function(env, info, parts) {
  .pf <- get0("parFixedDf", envir = env, inherits = FALSE)
  if (!is.data.frame(.pf) || nrow(.pf) == 0L) {
    return(invisible())
  }
  .cov <- get0("cov", envir = env, inherits = FALSE)
  .ci <- .parFixedCiLevel(env)
  .qn <- stats::qnorm(1 - (1 - .ci) / 2)
  .om <- .omegaMatrix(env$ui$omega)
  .ce <- env$ui$muRefCurEval
  .drop <- character(0)
  .copies <- list()
  for (.i in seq_len(nrow(info$pars))) {
    .th <- info$pars$theta[.i]
    .tn <- intersect(paste0("rx.", .th, ".", info$levels), rownames(.pf))
    .e <- parts$theta[[.i]]
    if (length(.tn) == 0L || .th %in% rownames(.pf) || !is.finite(.e)) {
      next
    }
    .row <- .pf[.tn[1], , drop = FALSE]
    rownames(.row) <- .th
    if ("Parameter" %in% names(.row)) {
      .lab <- info$origIniDf$label[info$origIniDf$name == .th]
      .row$Parameter <- if (length(.lab) == 1L) .lab else NA_character_
    }
    .copies[[.th]] <- .tn
    .se <- .saemIovCollapsedSe(.copies[.th], .cov)[[.th]]
    .row$Estimate <- .e
    .row$SE <- .se
    if ("%RSE" %in% names(.row)) {
      .row[["%RSE"]] <- if (is.finite(.e) && .e != 0) abs(.se / .e) * 100 else NA_real_
    }
    if ("Back-transformed" %in% names(.row)) {
      # the copy's own estimate first, so the copy's back-transform is matched
      .x <- c(.pf[.tn[1], "Estimate"], .e, .e - .qn * .se, .e + .qn * .se)
      .y <- .nlmixr2WithFitEnvir(.updateParFixedBackTransformRow(env$ui, .th, .x, .row[["Back-transformed"]]), env)
      .y <- if (is.null(.y)) rep(NA_real_, 3L) else .y[-1]
      .row[["Back-transformed"]] <- .y[1]
      if (all(c("CI Lower", "CI Upper") %in% names(.row))) {
        .row[["CI Lower"]] <- .y[2]
        .row[["CI Upper"]] <- .y[3]
      }
    }
    .bsv <- which(startsWith(names(.row), "BSV("))
    if (length(.bsv) == 1L) {
      .eta <- info$pars$eta[.i]
      .env <- new.env(parent = emptyenv())
      .row[[.bsv]] <- .updateParFixedGetEtaRow(.eta, .env, .om, character(0), .ce, 3L)$v
    }
    if ("Shrink(SD)%" %in% names(.row)) {
      .sh <- get0("shrink", envir = env, inherits = FALSE)
      .sh <- if (is.list(.sh) && !is.data.frame(.sh)) .sh$id else .sh
      .v <- if (is.data.frame(.sh) && info$pars$eta[.i] %in% names(.sh)) .sh["sd shrinkage (%)", info$pars$eta[.i]]
      .row[["Shrink(SD)%"]] <- if (length(.v) == 1L) .v else NA_real_
    }
    .pf <- rbind(.pf, .row)
    .drop <- c(.drop, .tn)
  }
  if (length(.drop) == 0L) {
    return(invisible())
  }
  .pf <- .pf[!(rownames(.pf) %in% .drop), , drop = FALSE]
  env$parFixedDf <- .pf[.saemIovUserOrder(rownames(.pf), info), , drop = FALSE]
  # `$cov` keeps the copies, so a later setCov() refresh needs this map
  env$iovCollapsedCopies <- .copies
  # carry a copy's FIXED / fix() decoration over to the restored row
  .chr <- get0("parFixed", envir = env, inherits = FALSE)
  if (is.data.frame(.chr)) {
    .rn <- rownames(.chr)
    for (.th in setdiff(rownames(env$parFixedDf), .rn)) {
      .w <- which(.rn %in% paste0("rx.", .th, ".", info$levels))
      if (length(.w) > 0L) .rn[.w[1]] <- .th
    }
    rownames(.chr) <- .rn
    env$parFixed <- .chr
  }
  .updateParFixedRegenChr(env, .ci)
  invisible()
}
#' Restore the user's model after a collapsed (Panhard & Samson) fit
#'
#' Registered as a post-final hook.  The collapsed expansion replaced the user's
#' line outright, so this rebuilds from the ORIGINAL ui rather than unpicking the
#' rewritten one: it takes the pre-rewrite `iniDf`/`model` and writes the fitted
#' values back into it -- the shared `mu` from the pooled thetas, the
#' between-subject variance from the block's off-diagonal, and the
#' inter-occasion variance from diagonal minus off-diagonal.
#'
#' @param ret fit object
#' @return the fit, with the user's parameterization restored
#' @noRd
.saemIovFinalizeCollapsed <- function(ret) {
  .info <- .uiIovEnv$iovCollapsed
  if (is.null(.info) || is.null(.uiIovEnv$ui)) {
    return(ret)
  }
  if (is.environment(ret$env) && !is.null(ret$ui)) {
    .om <- ret$env$ui$omega
    if (is.list(.om)) {
      .om <- .om$id
    }
    .parts <- .saemIovCollapsedParts(.om, ret$env$fixef, .info)
    .saemIovRestoreUi(ret$env, .info, .parts)
    .saemIovRestoreEst(ret$env, .info, .parts)
    .saemIovRestoreShrink(ret$env, .info, .parts)
    .saemIovRestoreParFixed(ret$env, .info, .parts)
    # the occasion etas are saem's own, not the rewrite's (nmObjGet.etaMat())
    assign("iovNative", "collapsed", envir = ret$env)
  }
  if (inherits(ret, "data.frame")) {
    .w <- which(grepl("^rx[.]", names(ret)))
    if (length(.w) > 0L) {
      .cls <- class(ret)
      class(ret) <- "data.frame"
      ret <- ret[, -.w]
      class(ret) <- .cls
    }
  }
  ret
}
postFinalObjectHooksAdd(".saemIovFinalizeCollapsed", .saemIovFinalizeCollapsed)
#' Conditional weight of the occasion copies' mean on the between-subject eta
#'
#' Under `eta_k = b + c_k`, `b ~ N(0, omega)`, `c_k ~ N(0, psi)`, the
#' conditional mean of `b` given `K` copies is this weight times their mean.
#'
#' @param omega between-subject variance
#' @param psi inter-occasion variance
#' @param k number of copies each subject's data inform
#' @return numeric weight(s) in `[0, 1]`, one per `k`
#' @noRd
.saemIovBlupWeight <- function(omega, psi, k) {
  .om <- if (is.finite(omega)) max(omega, 0) else NA_real_
  .ps <- if (is.finite(psi)) max(psi, 0) else NA_real_
  if (is.na(.om) || is.na(.ps)) {
    return(rep(1, length(k)))
  }
  if (.om == 0) {
    return(rep(0, length(k)))
  }
  k * .om / (.ps + k * .om)
}
#' Which occasion copies each subject's data inform
#'
#' @param id the `ranef` subject ids
#' @param info the `.saemIovInfo()` result
#' @return logical matrix, subjects by `info$levels`
#' @noRd
.saemIovObservedMask <- function(id, info) {
  .lvl <- info$levels
  .has <- matrix(FALSE, length(id), length(.lvl))
  .io <- info$idOcc
  if (!is.data.frame(.io) || nrow(.io) == 0L) {
    return(.has)
  }
  .r <- match(.io$ID, as.character(id))
  .c <- match(.io$occ, .lvl)
  .ok <- !is.na(.r) & !is.na(.c)
  .has[cbind(.r[.ok], .c[.ok])] <- TRUE
  .has
}
#' Split the collapsed etas into between-subject and inter-occasion parts
#'
#' The collapsed columns hold `eta_ik = b_i + c_ik` jointly.  `b_i` is its
#' conditional mean given the `K_i` occasions subject `i` has, which shrinks the
#' mean of those copies by [.saemIovBlupWeight()]; `c_ik` is the copy minus
#' `b_i`, and 0 (its conditional mean) for an occasion absent from the
#' subject's data.  A dose-only occasion still counts: its copy moves later
#' observations, so dropping it would bias `b_i`.
#'
#' @param re the fit's `ranef` data frame
#' @param info the `.saemIovInfo()` result
#' @param parts the `.saemIovCollapsedParts()` decomposition
#' @return `NULL`, or a list of the rewritten `ranef` and the `iov` tables
#' @noRd
.saemIovSplitRanef <- function(re, info, parts) {
  if (!is.data.frame(re)) {
    return(NULL)
  }
  .tab <- list()
  for (.i in seq_len(nrow(info$pars))) {
    .lv <- which(paste0("rx.", info$pars$eta[.i], ".", info$levels) %in% names(re))
    if (length(.lv) < 2L) {
      next
    }
    .en <- paste0("rx.", info$pars$eta[.i], ".", info$levels[.lv])
    .m <- as.matrix(re[, .en, drop = FALSE])
    .id <- if ("ID" %in% names(re)) re$ID else seq_len(nrow(re))
    .obs <- .saemIovObservedMask(.id, info)[, .lv, drop = FALSE]
    # a subject the data do not place uses every copy: exact too, only noisier
    .obs[rowSums(.obs) == 0L, ] <- TRUE
    .k <- rowSums(.obs)
    .b <- .saemIovBlupWeight(parts$omega[[.i]], parts$psi[[.i]], .k) * rowSums(.m * .obs) / .k
    re[[info$pars$eta[.i]]] <- .b
    .dev <- (.m - .b) * .obs
    .one <- data.frame(
      ID = rep(.id, times = length(.en)),
      occ = rep(info$levels[.lv], each = nrow(.m)),
      dev = as.vector(.dev)
    )
    names(.one) <- c("ID", info$occVar, info$pars$iov[.i])
    .tab[[info$pars$iov[.i]]] <- .one
    re <- re[, !(names(re) %in% .en), drop = FALSE]
  }
  # put the restored etas back in the ui's own order; appending them leaves
  # ranef in a different column order from every other path's
  .want <- intersect(c("ID", info$etaOrder), names(re))
  if (length(.want) == length(names(re))) {
    re <- re[, .want, drop = FALSE]
  }
  if (length(.tab) == 0L) {
    return(list(ranef = re, iov = NULL))
  }
  # one table per occasion variable, matching the shared rewrite's shape
  .one <- .tab[[1]]
  for (.n in names(.tab)[-1]) {
    .one[[.n]] <- .tab[[.n]][[.n]]
  }
  .one <- .one[order(.one[[1]], .one[[2]]), , drop = FALSE]
  rownames(.one) <- NULL
  list(ranef = re, iov = stats::setNames(list(.one), info$occVar))
}
