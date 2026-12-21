#' The `rx_llflat_` row guard of a log-density (#2228)
#'
#' rxode2 evaluates `log(0)`, `x/0` and `0^-n` with a protected constant, so a row that hits one
#' has a value that does not move with the parameters while its generated derivatives do.  The
#' guard is nonzero on such a row, and the estimation then takes the row as a constant of the
#' objective.  Only operands that read a parameter or a state count; an `rxEq(CMT, c)` factor
#' restricts the operands it multiplies to the rows of that endpoint.
#' @param pred symengine log-density
#' @param states names of the model's states
#' @param toRx converts a symengine expression to rxode2 text
#' @return the `rx_llflat_=` line, or `character(0)` when no operand can hit the protection
#' @noRd
.foceiLlFlatLine <- function(pred, states, toRx = function(e) rxode2::rxFromSE(e)) {
  .terms <- .foceiLlFlatTerms(symengine::S(pred), character(0), states, toRx)
  .terms <- unique(.terms)
  if (!length(.terms)) {
    return(character(0))
  }
  paste0("rx_llflat_=", paste(.terms, collapse = "+"))
}

#' Is the inner `rx_pred_` a log-density, so it gets the `rx_llflat_` guard?
#' @param ui model UI
#' @param build also take the llik-forced build (all endpoints written as log-densities)
#' @return logical
#' @noRd
.foceiLlFlatOn <- function(ui, build = TRUE) {
  (build && isTRUE(.getRxPredLlikOption())) ||
    isTRUE(tryCatch(any(as.character(ui$predDfFocei$distribution) != "norm"), error = function(e) FALSE))
}

#' Does a symengine expression read a parameter or a state?
#' @param e symengine expression
#' @param states names of the model's states
#' @return logical
#' @noRd
.foceiLlFlatMoves <- function(e, states) {
  .sy <- vapply(symengine::free_symbols(e), symengine::get_str, "")
  any(grepl("^(THETA|ETA)_[0-9]+_$", .sy) | startsWith(.sy, "rx__sens_") | .sy %in% states)
}

#' The guard terms of one symengine expression
#' @param e symengine expression
#' @param cond rxode2 text of the endpoint indicators that multiply `e`
#' @inheritParams .foceiLlFlatLine
#' @return character vector of guard terms
#' @noRd
.foceiLlFlatTerms <- function(e, cond, states, toRx) {
  .t <- symengine::get_type(e)
  if (.t %in% c("Symbol", "Integer", "RealDouble", "Rational", "Constant")) {
    return(character(0))
  }
  .a <- as.list(symengine::get_args(e))
  .term <- function(test) paste(c(cond, test), collapse = "*")
  .out <- character(0)
  if (.t == "Mul") {
    .ind <- vapply(
      .a,
      function(.x) symengine::get_type(.x) == "FunctionSymbol" && startsWith(symengine::get_str(.x), "rxEq("),
      logical(1)
    )
    cond <- c(cond, vapply(.a[.ind], toRx, ""))
    .a <- .a[!.ind]
  } else if (.t == "Log" && .foceiLlFlatMoves(.a[[1]], states)) {
    .out <- .term(paste0("(", toRx(.a[[1]]), "<=0)"))
  } else if (.t == "Pow" && .foceiLlFlatMoves(.a[[1]], states)) {
    .p <- .a[[2]]
    .b <- paste0("(", toRx(.a[[1]]), "==0)")
    if (symengine::get_type(.p) %in% c("Integer", "RealDouble", "Rational")) {
      if (as.numeric(symengine::get_str(symengine::evalf(.p))) < 0) .out <- .term(.b)
    } else {
      .out <- .term(c(.b, paste0("(", toRx(.p), "<0)")))
    }
  }
  c(.out, unlist(lapply(.a, .foceiLlFlatTerms, cond = cond, states = states, toRx = toRx)))
}
