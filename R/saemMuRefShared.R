#' Does this ui belong to saem (or to no estimation method yet)?
#'
#' @param ui rxode2 ui
#' @param control control classes that count as saem's
#' @return `FALSE` when another estimator's control is attached
#' @noRd
.saemOwnsUi <- function(ui, control = "saemControl") {
  .ctl <- get0("control", envir = rxode2::rxUiDecompress(ui), inherits = FALSE)
  is.null(oldClass(.ctl)) || inherits(.ctl, control)
}

#' Terms of an additive expression
#'
#' Parentheses and unary plus are transparent; what is subtracted is not a term.
#'
#' @param x expression
#' @return list with `terms` and `rest` (the subtracted expressions)
#' @noRd
.muRefSumTerms <- function(x) {
  if (is.call(x) && (identical(x[[1]], quote(`(`)) || (identical(x[[1]], quote(`+`)) && length(x) == 2L))) {
    return(.muRefSumTerms(x[[2]]))
  }
  if (is.call(x) && length(x) == 3L && identical(x[[1]], quote(`+`))) {
    .l <- .muRefSumTerms(x[[2]])
    .r <- .muRefSumTerms(x[[3]])
    return(list(terms = c(.l$terms, .r$terms), rest = c(.l$rest, .r$rest)))
  }
  if (is.call(x) && length(x) == 3L && identical(x[[1]], quote(`-`))) {
    .l <- .muRefSumTerms(x[[2]])
    return(list(terms = .l$terms, rest = c(.l$rest, list(x[[3]]))))
  }
  list(terms = list(x), rest = list())
}

#' Name of a sum's term: a parameter, or the coefficient of a mu-referenced covariate
#'
#' @param term expression
#' @param cov mu-referenced covariate data frame
#' @return the name, `"covariate*coefficient"`, or `NA` for any other term
#' @noRd
.muRefTermName <- function(term, cov) {
  if (is.name(term)) {
    return(as.character(term))
  }
  if (!.saemDropParametersIsMuRefCovariate(term, cov)) {
    return(NA_character_)
  }
  .n <- c(as.character(term[[2]]), as.character(term[[3]]))
  if (any(cov$covariate == .n[1] & cov$covariateParameter == .n[2])) {
    paste(.n, collapse = "*")
  } else {
    paste(rev(.n), collapse = "*")
  }
}

#' Every additive expression of a model line, as the names of its terms
#'
#' A name outside a sum is a sum of its own.
#'
#' @param x expression
#' @param cov mu-referenced covariate data frame
#' @return list of character vectors
#' @noRd
.muRefSums <- function(x, cov) {
  if (!is.name(x) && !is.call(x)) {
    return(list())
  }
  .s <- .muRefSumTerms(x)
  .n <- vapply(.s$terms, .muRefTermName, character(1), cov = cov)
  .sub <- c(.s$terms[is.na(.n)], .s$rest)
  .inner <- lapply(.sub, function(e) {
    # a term is not a sum itself, so only its arguments are left to walk
    if (is.call(e) && !(as.character(e[[1]])[1] %in% c("+", "-", "("))) {
      do.call(`c`, c(list(list()), lapply(as.list(e)[-1L], .muRefSums, cov = cov)))
    } else if (is.call(e) && length(e) == 2L && identical(e[[1]], quote(`-`))) {
      .muRefSums(e[[2]], cov)
    } else {
      .muRefSums(e, cov)
    }
  })
  c(list(.n[!is.na(.n)]), do.call(`c`, c(list(list()), .inner)))
}

#' Mu-references that hold everywhere the parameters are used
#'
#' saem solves with one parameter in place of `theta + eta + cov * coef`, so
#' the terms have to appear together, once, in every expression that has any
#' of them.
#'
#' @param lines model lines
#' @param mu `ui$muRefDataFrame`
#' @param cov `ui$muRefCovariateDataFrame`
#' @return list of logical vectors `mu` and `cov`, one element per row
#' @noRd
.muRefHolds <- function(lines, mu, cov) {
  .sums <- do.call(`c`, c(list(list()), lapply(lines, .muRefSums, cov = cov)))
  .count <- function(n) vapply(.sums, function(s) sum(s == n), integer(1))
  .together <- function(a, b) {
    .a <- .count(a)
    all(.a == .count(b)) && all(.a <= 1L)
  }
  .terms <- unlist(.sums)
  # coefficient of each covariate * coefficient term
  .coefs <- sub("^.*[*]", "", .terms[grepl("*", .terms, fixed = TRUE)])
  list(
    mu = vapply(
      seq_along(mu$theta),
      function(i) .together(mu$theta[i], mu$eta[i]) && !(mu$theta[i] %in% .coefs),
      logical(1)
    ),
    cov = vapply(
      seq_along(cov$theta),
      function(i) {
        .coef <- cov$covariateParameter[i]
        .term <- paste0(cov$covariate[i], "*", .coef)
        # saem has one coefficient per theta and covariate
        sum(cov$theta == cov$theta[i] & cov$covariate == cov$covariate[i]) == 1L &&
          .together(cov$theta[i], .term) &&
          !(.coef %in% .terms) &&
          !(cov$theta[i] %in% .coefs) &&
          sum(.coefs == .coef) == sum(.terms == .term)
      },
      logical(1)
    )
  )
}

#' Model lines that only report a value the likelihood never reads
#'
#' @param ui rxode2 ui
#' @return logical vector, one element per model line
#' @noRd
.saemReportLines <- function(ui) {
  .need <- .objectiveDepends(ui)
  vapply(
    ui$lstExpr,
    function(l) {
      !is.null(.need) &&
        is.call(l) &&
        length(l) == 3L &&
        (identical(l[[1]], quote(`<-`)) || identical(l[[1]], quote(`=`))) &&
        is.name(l[[2]]) &&
        !(as.character(l[[2]]) %in% .need)
    },
    logical(1)
  )
}

#' Mu-references saem and nlme use
#'
#' A theta, eta or covariate coefficient with a use outside its mu-referenced
#' expression is not mu-referenced (#2596): its eta becomes a parameter of its
#' own, as rxode2's `nonMuEtas` are.
#'
#' @param ui rxode2 ui
#' @param all also count uses in lines that only report a value.  The kernel
#'   never solves those, but the prediction model outputs them.
#' @return list with `mu` (rows of `ui$muRefDataFrame`), `nonMuEtas`,
#'   `covDrop` (coefficients that are not mu-referenced) and `report` (lines
#'   whose uses were not counted)
#' @noRd
.saemMuRef <- function(ui, all = FALSE) {
  .mu <- ui$muRefDataFrame
  .cov <- ui$muRefCovariateDataFrame
  .lines <- ui$lstExpr
  .ret <- list(mu = .mu, nonMuEtas = ui$nonMuEtas, covDrop = character(0), report = rep(FALSE, length(.lines)))
  if (length(.mu$theta) + length(.cov$theta) == 0L || !.saemOwnsUi(ui, c("saemControl", "nlmeControl"))) {
    return(.ret)
  }
  .ok <- .muRefHolds(.lines, .mu, .cov)
  if (!all && !(all(.ok$mu) && all(.ok$cov))) {
    .ret$report <- .saemReportLines(ui)
    .ok <- .muRefHolds(.lines[!.ret$report], .mu, .cov)
  }
  if (.saemOwnsUi(ui)) {
    # saem refuses two etas on one theta as written (.saemAssertEtaPhi())
    .ok$mu <- .ok$mu | .mu$theta %in% .mu$theta[duplicated(.mu$theta)]
  }
  .ret$mu <- .mu[.ok$mu, , drop = FALSE]
  .ret$nonMuEtas <- c(ui$nonMuEtas, setdiff(.mu$eta[!.ok$mu], ui$nonMuEtas))
  .ret$covDrop <- .cov$covariateParameter[!.ok$cov]
  .ret
}
