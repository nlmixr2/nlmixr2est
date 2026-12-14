# mu5 helpers: a multiplicative 0/1 covariate effect
#
# `cl <- exp(tcl + eta.cl) * (1 + clSex * SEX)` keeps `clSex` out of the
# mu-referenced phi; saem cannot then separate it from `eta.cl` (#1315).  For a
# covariate that only takes 0 and 1, `1 + clSex*SEX == exp(log(1 + clSex)*SEX)`;
# the rewrite itself is `.muRule5()` (R/muRewrite.R).

#' Is a data column a 0/1 covariate?
#'
#' @param data estimation data
#' @param cov column name
#' @return `TRUE` when every non-missing value is 0 or 1
#' @noRd
.mu5IsBinary <- function(data, cov) {
  if (!is.data.frame(data) || !(cov %in% names(data))) {
    return(FALSE)
  }
  .v <- data[[cov]]
  if (!is.numeric(.v) && !is.logical(.v)) {
    return(FALSE)
  }
  .v <- .v[!is.na(.v)]
  length(.v) > 0L && all(.v %in% c(0, 1))
}

#' Match a `(1 + theta*COV)` factor
#'
#' @param f factor
#' @param thetas candidate theta names
#' @param covs 0/1 covariate names
#' @return `c(theta=, cov=)` or `NULL`
#' @noRd
.mu5Match <- function(f, thetas, covs) {
  while (is.call(f) && identical(f[[1]], quote(`(`))) {
    f <- f[[2]]
  }
  if (!is.call(f) || !identical(f[[1]], quote(`+`)) || length(f) != 3L) {
    return(NULL)
  }
  .one <- function(x) is.numeric(x) && length(x) == 1L && x == 1
  .term <- if (.one(f[[2]])) {
    f[[3]]
  } else if (.one(f[[3]])) {
    f[[2]]
  } else {
    NULL
  }
  if (!is.call(.term) || !identical(.term[[1]], quote(`*`)) || length(.term) != 3L) {
    return(NULL)
  }
  .a <- .term[[2]]
  .b <- .term[[3]]
  if (!is.name(.a) || !is.name(.b)) {
    return(NULL)
  }
  .a <- as.character(.a)
  .b <- as.character(.b)
  if (.a %in% thetas && .b %in% covs) {
    return(c(theta = .a, cov = .b))
  }
  if (.b %in% thetas && .a %in% covs) {
    return(c(theta = .b, cov = .a))
  }
  NULL
}

#' Number of times each name appears in the model
#'
#' @param lstExpr model lines
#' @param names names to count
#' @return named integer vector
#' @noRd
.mu5Count <- function(lstExpr, names) {
  .all <- unlist(lapply(lstExpr, function(e) all.names(e)))
  vapply(names, function(n) sum(.all == n), integer(1))
}
