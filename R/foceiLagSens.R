# Sensitivities through history functions (lag(), diff(), ...) of a calculated
# variable (#1176).  rxode2's symengine binds a lagged calculated
# variable to a bare symbol, so its derivatives stop there.  A history function
# is linear, so d(lag(v))/d(p) = lag(d(v)/d(p)): each lagged variable gets a
# sensitivity lhs and every derivative is chained through it.

.foceiHistFn <- c("lag", "lead", "diff", "first", "last", "lag0", "lead0", "diff0")

#' Which `var=expr` lines define a lagged variable
#'
#' rxode2 reads a lagged variable assigned more than once through snapshot
#' lines `rx_lagv<i>_<var>=<var>` and `rx_diffv<i>_<var>=diff(<var>)`
#' (rxode2#1435); they belong with its definitions.
#' @param lhs `var=expr` lines
#' @param vars lagged variable names
#' @return logical, one per line
#' @noRd
.foceiIsLagDef <- function(lhs, vars) {
  .n <- sub("=.*$", "", lhs)
  .re <- "^rx_(lag|diff|diff0)v[0-9]+_"
  .snap <- grepl(.re, .n)
  (.n %in% vars & !.snap) | (.snap & sub(.re, "", .n) %in% vars)
}

#' The definitions of the lagged calculated variables
#'
#' The AR(1) residual's own lagged variables (`rx_ar*`) are excluded; the
#' AR(1) gradient correction handles those.
#' @param s symengine environment
#' @return the `var=expr` lines of `s$..lhs` that define them
#' @noRd
.foceiLagDefs <- function(s) {
  .v <- s$..laggedVars
  if (length(.v) == 0L || is.null(s$..lhs)) {
    return(character(0))
  }
  .v <- .v[!grepl("^rx_ar", .v)]
  s$..lhs[.foceiIsLagDef(s$..lhs, .v)]
}

#' Whether rxode2 text uses any of the given variables
#'
#' @param txt rxode2 text
#' @param vars variable names
#' @param hist when `TRUE`, only count a use as a history function argument
#' @return logical
#' @noRd
.foceiLagRefs <- function(txt, vars, hist = FALSE) {
  .pre <- if (hist) paste0("\\b(", paste(.foceiHistFn, collapse = "|"), ")\\(\\s*") else "(?<![A-Za-z0-9_.])"
  .post <- if (hist) "\\s*[,)]" else "(?![A-Za-z0-9_.])"
  any(vapply(
    vars,
    function(v) any(grepl(paste0(.pre, gsub(".", "\\.", v, fixed = TRUE), .post), txt, perl = TRUE)),
    logical(1)
  ))
}

#' Whether a model uses a history function of a calculated variable
#'
#' A dosing `lag(cmt) <-` is not a history function, and a covariate's
#' history needs no sensitivity.
#' @param ui rxode2 UI
#' @return logical
#' @noRd
.foceiUsesLagVar <- function(ui) {
  # a tte() endpoint carries its previous record's cumulative hazard by lag0()
  if (.nlmixr2estUiHasTte(ui)) {
    return(TRUE)
  }
  .lhs <- tryCatch(rxode2::rxModelVars(ui)$lhs, error = function(e) character(0))
  .lhs <- .lhs[!grepl("^rx_ar", .lhs)]
  if (length(.lhs) == 0L) {
    return(FALSE)
  }
  .acc <- new.env(parent = emptyenv())
  .acc$found <- FALSE
  .walk <- function(e) {
    if (.acc$found || !is.call(e)) {
      return(invisible())
    }
    .f <- e[[1]]
    if (is.name(.f) && as.character(.f) %in% c("<-", "=", "~")) {
      .walk(e[[3]])
      return(invisible())
    }
    if (
      is.name(.f) &&
        as.character(.f) %in% .foceiHistFn &&
        length(e) >= 2L &&
        is.name(e[[2]]) &&
        as.character(e[[2]]) %in% .lhs
    ) {
      .acc$found <- TRUE
      return(invisible())
    }
    lapply(as.list(e)[-1], .walk)
    invisible()
  }
  .lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  lapply(.lst, .walk)
  .acc$found
}

#' Parse a model expression text for symengine, with dots in names
#'
#' `symengine::S()` stops at a dot (a state `cen.tral`); rxode2's
#' `.rxSEparse()` takes it.  An rxode2 without it parses as before.
#' @param x expression text, or a symengine object
#' @return symengine object
#' @noRd
.foceiSEparse <- function(x) {
  .parse <- get0(".rxSEparse", envir = asNamespace("rxode2"))
  if (is.character(x) && !is.null(.parse)) {
    return(.parse(x))
  }
  symengine::S(x)
}

#' Parse the right side of a lagged definition for symengine
#'
#' A model variable called `tad`, `podo`, ... stays that variable and is
#' not read as the dose history: rxToSE() is told which of those names the model
#' binds.  It then writes a history call's variable as `symengine::Symbol("x")`.
#' @param x rxode2 expression text
#' @param s symengine environment
#' @return symengine object
#' @noRd
.foceiLagToSE <- function(x, s) {
  .own <- intersect(sub("=.*$", "", s$..lhs), sub("\\(\\)$", "", .foceiVaryNames()))
  if (length(.own) == 0L) {
    return(.foceiSEparse(rxode2::rxToSE(x))) # rxToSE() is NSE: a plain variable
  }
  .env <- new.env(parent = emptyenv())
  for (.v in .own) {
    assign(.v, 1, envir = .env)
  }
  .foceiSEparse(gsub("symengine::Symbol\\(\"([^\"]*)\"\\)", "\\1", rxode2::rxToSE(x, envir = .env)))
}

#' The symengine name of a model name
#'
#' A state, parameter or variable called `e`, `E`, `I`, ... stands in the
#' symengine expressions under another name (rxode2's reserved names, as
#' `rx_SymPy_Res_E`).  Every symbol, lookup or comparison made from a user's name
#' goes through here.  Other names, and names already translated, do not change.
#' @param x character vector of names
#' @return character vector of symengine names
#' @noRd
.foceiSEname <- function(x) {
  unname(get(".rxSEres", envir = asNamespace("rxode2"))(x))
}

#' The symengine symbol of a model name
#'
#' `symengine::Symbol()`, not `symengine::S()`: `S()` parses its text and stops
#' at a dot (a state `cen.tral`).
#' @param x one name
#' @return symengine symbol
#' @noRd
.foceiSEsym <- function(x) {
  symengine::Symbol(.foceiSEname(x))
}

#' The model names among an expression's symbols
#'
#' @param syms symbol names of a symengine expression
#' @param x model names, such as the covariates
#' @return the elements of `x` (as the model writes them) that `syms` holds
#' @noRd
.foceiNamesIn <- function(syms, x) {
  x[.foceiSEname(x) %in% syms]
}

#' Sensitivities through the lagged variables
#'
#' Each lagged variable `v` gets the lhs `rx_lsens_<i>_<p>` = d(v)/d(p) for
#' each parameter `p`, and a history call `h(v, ...)` differentiates to
#' `h(rx_lsens_<i>_<p>, ...)`.
#' @param s symengine environment holding the state sensitivities
#' @param stateVars the model states
#' @param pars the parameter symbols, e.g. `ETA_1_`
#' @param exprs names of the symengine expressions that will be differentiated
#' @param statePars the parameters with state sensitivities
#' @return list with `lines` (the
#'   sensitivity lhs, in model order), `dfe(e, p, lagOnly)`, the symengine
#'   total derivative of `e` by `p` (only its terms through the lagged
#'   variables when `lagOnly`), and `txt(d, p)`, its rxode2 text
#' @noRd
.foceiLagSens <- function(s, stateVars, pars, exprs = "rx_pred_", statePars = pars) {
  .defs <- .foceiLagDefs(s)
  .defVar <- sub("=.*$", "", .defs)
  .defRhs <- sub("^[^=]*=", "", .defs)
  .vars <- unique(.defVar)
  .varsSE <- .foceiSEname(.vars)
  .sym <- .foceiSEparse
  .nm <- .foceiSEsym
  .exprs <- lapply(exprs[vapply(exprs, exists, logical(1), envir = s)], get, envir = s)
  .rhsSE <- lapply(.defRhs, .foceiLagToSE, s = s)
  # history calls of a lagged variable, taken from the symengine trees: a
  # text round trip does not keep them identical (`lag(c0, 1)` vs `1.0`)
  .acc <- new.env(parent = emptyenv())
  .acc$histSE <- list()
  .walk <- function(e) {
    if (symengine::get_type(e) == "FunctionSymbol") {
      .a <- as.list(symengine::get_args(e))
      if (
        sub("\\(.*$", "", as.character(e)) %in% .foceiHistFn && length(.a) >= 1L && as.character(.a[[1]]) %in% .varsSE
      ) {
        .acc$histSE[[as.character(e)]] <- e
        return(invisible())
      }
    }
    lapply(as.list(symengine::get_args(e)), .walk)
    invisible()
  }
  lapply(c(.exprs, .rhsSE), function(e) .walk(.sym(e)))
  .histSE <- unname(.acc$histSE)
  .calls <- vapply(
    .histSE,
    function(e) {
      # rxFromSE() is NSE: hand it a plain variable
      rxode2::rxFromSE(e)
    },
    character(1)
  )
  .lsens <- function(i, p) paste0("rx_lsens_", i, "_", p)
  # the history call with its variable replaced by that variable's sensitivity
  .histSens <- vapply(
    .calls,
    function(x) {
      .e <- str2lang(x)
      .e[[2]] <- as.name(.lsens(match(as.character(.e[[2]]), .vars), "rxLagParPh"))
      deparse1(.e)
    },
    character(1),
    USE.NAMES = FALSE
  )
  .subsHist <- function(e) {
    for (j in seq_along(.histSE)) {
      e <- symengine::subs(e, .histSE[[j]], .nm(paste0("rx_hist_", j, "_")))
    }
    e
  }
  .chain <- function(e, p, lagOnly = FALSE) {
    .ret <- symengine::S(0)
    if (!lagOnly) {
      .ret <- symengine::D(e, .nm(p))
      for (.st in if (p %in% statePars) stateVars) {
        .ret <- .ret + symengine::D(e, .nm(.st)) * .nm(paste0("rx__sens_", .st, "_BY_", p, "__"))
      }
    }
    for (i in seq_along(.vars)) {
      .ret <- .ret + symengine::D(e, .nm(.vars[i])) * .nm(.lsens(i, p))
    }
    for (j in seq_along(.histSE)) {
      .ret <- .ret + symengine::D(e, .nm(paste0("rx_hist_", j, "_"))) * .nm(paste0("rx_hsens_", j, "_"))
    }
    .ret
  }
  .unsub <- function(e, p) {
    .txt <- rxode2::rxFromSE(e)
    for (j in seq_along(.histSE)) {
      .txt <- gsub(paste0("\\brx_hist_", j, "_(?![A-Za-z0-9_.])"), .calls[j], .txt, perl = TRUE)
      .txt <- gsub(
        paste0("\\brx_hsens_", j, "_(?![A-Za-z0-9_.])"),
        gsub("rxLagParPh", p, .histSens[j], fixed = TRUE),
        .txt,
        perl = TRUE
      )
    }
    .txt
  }
  .rhsSE <- lapply(.rhsSE, .subsHist)
  .lines <- unlist(lapply(seq_along(.defRhs), function(d) {
    vapply(
      pars,
      function(p) paste0(.lsens(match(.defVar[d], .vars), p), "=", .unsub(.chain(.rhsSE[[d]], p), p)),
      character(1),
      USE.NAMES = FALSE
    )
  }))
  list(
    lines = .lines,
    dfe = function(e, p, lagOnly = FALSE) .chain(.subsHist(.sym(e)), p, lagOnly),
    txt = .unsub
  )
}

#' The lagged-variable eta sensitivities of a FOCEi inner model
#'
#' @param x list holding the rxode2 UI
#' @param s symengine environment holding the eta sensitivities
#' @param stateVars the model states
#' @return `NULL` when the model uses no history function of a variable; else
#'   the `.foceiLagSens()` list, with its lines stored on `s$..lagSens`
#' @noRd
.foceiLagEtaSens <- function(x, s, stateVars) {
  s$..lagSens <- NULL
  s$..lagEta <- NULL
  if (!.foceiUsesLagVar(x[[1]])) {
    return(NULL)
  }
  .eta <- paste0("ETA_", seq_len(s$..maxEta), "_")
  # the combined eta+theta build (#958) carries theta columns too
  .theta <- if (!is.null(s$..combThetaIdx)) paste0("THETA_", s$..combThetaIdx, "_")
  .statePars <- c(.eta, if (length(s$..combThetaStruct)) paste0("THETA_", s$..combThetaStruct, "_"))
  .ddt <- if (isTRUE(s$..lagOde)) paste0("rx__d_dt_", stateVars, "__")
  .lag <- .foceiLagSens(
    s,
    stateVars,
    c(.eta, .theta),
    c("rx_pred_", "rx_r_", "rx_pred_f_", "rx_lambda_", .ddt),
    statePars = .statePars
  )
  .foceiLagOdeSens(s, .lag, stateVars, .statePars)
  s$..lagSens <- .lag$lines
  s$..lagEta <- .lag
  .lag
}

#' Refuse a history call rxode2 does not define in an ODE
#'
#' rxode2 takes only the previous record of a calculated variable: `lag(v)`,
#' `lag0(v)`, `diff(v)` and `diff0(v)`, of order 1.
#' @param e symengine ODE right-hand side
#' @param vars lagged variable names
#' @return nothing; an error for any other history call
#' @noRd
.foceiLagOdeCheck <- function(e, vars) {
  for (.h in .foceiLagHistCalls(e, vars)) {
    .a <- as.list(symengine::get_args(.h))
    .fn <- sub("\\(.*$", "", as.character(.h))
    if (
      !(.fn %in% c("lag", "lag0", "diff", "diff0")) ||
        (length(.a) > 1L && !identical(suppressWarnings(as.numeric(as.character(.a[[2]]))), 1))
    ) {
      stop("only lag(v), lag0(v), diff(v) or diff0(v) can be used in an ODE", call. = FALSE)
    }
  }
  invisible()
}

#' Add the history-call terms to the state sensitivity ODEs
#'
#' An ODE reading `lag(v)` holds the previous record's `v`, so its
#' sensitivity ODE gains `D(f, lag(v)) * lag(dv/dp)` (#2309); symengine sees
#' `lag(v)` as a constant.
#' @param s symengine environment holding the state sensitivities
#' @param lag the `.foceiLagSens()` list, built with the ODEs in `exprs`
#' @param stateVars the model states
#' @param pars the parameters with state sensitivities
#' @return `s`, invisibly, with `s$..sens` updated
#' @noRd
.foceiLagOdeSens <- function(s, lag, stateVars, pars) {
  if (!isTRUE(s$..lagOde)) {
    return(invisible(s))
  }
  .sens <- s$..sens
  .nm <- sub("=.*$", "", .sens)
  .vars <- unique(sub("=.*$", "", .foceiLagDefs(s)))
  for (.st in stateVars) {
    .e <- get0(paste0("rx__d_dt_", .st, "__"), envir = s, inherits = FALSE)
    if (!inherits(.e, "Basic")) {
      next
    }
    .foceiLagOdeCheck(.e, .vars)
    for (.p in pars) {
      .d <- lag$dfe(.e, .p, lagOnly = TRUE)
      if (identical(as.character(.d), "0")) {
        next
      }
      .w <- which(.nm == paste0("d/dt(rx__sens_", .st, "_BY_", .p, "__)"))
      if (length(.w) != 1L) {
        stop("cannot place the lag() sensitivity of an ODE", call. = FALSE)
      }
      # an initial-condition line can follow the ODE on its own line
      .l <- strsplit(.sens[.w], "\n")[[1]]
      .l[1] <- paste0(.l[1], "+(", lag$txt(.d, .p), ")")
      .sens[.w] <- paste(.l, collapse = "\n")
    }
  }
  s$..sens <- .sens
  invisible(s)
}

#' rxode2 text of a derivative that may hold lagged-variable sensitivities
#'
#' @param lag `.foceiLagSens()` list, or `NULL`
#' @param d symengine derivative
#' @param dfe name of the sensitivity it defines (`..._BY_ETA_<n>___`)
#' @return rxode2 text
#' @noRd
.foceiLagTxt <- function(lag, d, dfe) {
  if (is.null(lag)) {
    return(rxode2::rxFromSE(d))
  }
  lag$txt(d, sub("^.*_BY_((ETA|THETA)_[0-9]+_)__$", "\\1", dfe))
}
