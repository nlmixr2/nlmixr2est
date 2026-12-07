#' ETA-bar table from a fit's shrinkage statistics
#'
#' @param values the result of `.etaNormalityValues()`
#' @param shrink the fit's shrinkage table (or list of them)
#' @param skip names of ETAs to leave out (fixed or zero omega)
#' @return data frame with columns `eta`, `mean`, `se`, `statistic`,
#'   `p.value` and `n`, one row per tested ETA; `NULL` when none is tested
#' @author Matthew L. Fidler
#' @noRd
.etaBarDf <- function(values, shrink, skip = character(0)) {
  .rn <- c(mean = "mean", sd = "sd", statistic = "t statistic", p.value = "p-value")
  .rows <- lapply(setdiff(names(values$eta), skip), function(.e) {
    .s <- .etaNormalityShrink(shrink, .e, rn = .rn)
    .n <- sum(is.finite(values$eta[[.e]]))
    # constant estimates (an uninformative eta) carry no test
    if (.n < 2L || !is.finite(.s[["sd"]]) || .s[["sd"]] <= 0) {
      return(NULL)
    }
    data.frame(
      eta = .e,
      mean = .s[["mean"]],
      se = .s[["sd"]] / sqrt(.n),
      statistic = .s[["statistic"]],
      p.value = .s[["p.value"]],
      n = .n,
      stringsAsFactors = FALSE
    )
  })
  .rows <- .rows[!vapply(.rows, is.null, logical(1))]
  if (length(.rows) == 0L) {
    return(NULL)
  }
  .ret <- do.call(rbind, .rows)
  rownames(.ret) <- NULL
  .ret
}

#' ETAs whose mean is significantly different from zero
#'
#' @param etaBar the result of `.etaBarDf()`
#' @param alpha the significance level
#' @return names of the tested ETAs with `p.value < alpha`
#' @author Matthew L. Fidler
#' @noRd
.etaBarSigEtas <- function(etaBar, alpha = 0.05) {
  if (!is.data.frame(etaBar)) {
    return(character(0))
  }
  etaBar$eta[is.finite(etaBar$p.value) & etaBar$p.value < alpha]
}

#' Is any ETA's mean significantly different from zero?
#'
#' @inheritParams .etaBarSigEtas
#' @return `TRUE` when any tested ETA has `p.value < alpha`
#' @author Matthew L. Fidler
#' @noRd
.etaBarSignificant <- function(etaBar, alpha = 0.05) {
  length(.etaBarSigEtas(etaBar, alpha)) > 0L
}

#' Note in `$runInfo` the ETAs whose mean differs from zero
#'
#' @param fit the finalized fit
#' @return the significant ETA names, invisibly
#' @author Matthew L. Fidler
#' @noRd
.etaBarWarn <- function(fit) {
  .sig <- .etaBarSigEtas(tryCatch(fit$etaBar, error = function(e) NULL))
  if (length(.sig) > 0L) {
    warning(.runInfoNameMsg("eta mean differs from 0 (p<0.05): ", .sig), call. = FALSE)
  }
  invisible(.sig)
}

#' @details `$etaBar`'s t-test is approximate: shrunken ETAs pull the mean
#'   toward zero, and few subjects make the t distribution a rough guide.
#' @rdname nmObjGet
#' @export
nmObjGet.etaBar <- function(x, ...) {
  .env <- x[[1]]
  .values <- .etaNormalityValues(.env)
  .ui <- get0("ui", envir = .env, inherits = FALSE)
  if (!is.null(.ui)) {
    .ui <- rxode2::rxUiDecompress(.ui)
  }
  .shrink <- get0("shrink", envir = .env, inherits = FALSE)
  .etaBarDf(.values, .shrink, skip = .etaNormalityFixed(.ui$iniDf))
}
attr(nmObjGet.etaBar, "desc") <- "ETA-bar: t-test that each ETA's mean is zero"
attr(nmObjGet.etaBar, "rstudio") <- data.frame(
  eta = "eta.cl",
  mean = 0,
  se = 1,
  statistic = 0,
  p.value = 1,
  n = 3L
)

#' @rdname nmObjGet
#' @export
nmObjGet.etaBarSignificant <- function(x, ...) {
  .etaBarSignificant(nmObjGet.etaBar(x, ...))
}
attr(nmObjGet.etaBarSignificant, "desc") <- "TRUE when any ETA-bar p-value is below 0.05"
attr(nmObjGet.etaBarSignificant, "rstudio") <- FALSE
