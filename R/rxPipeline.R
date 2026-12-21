##' @export
et.nlmixr2FitData <- function(x, ..., envir = parent.frame()) {
  .si <- x$simInfo
  rxode2::.clearPipe(
    rx = rxode2::rxode2(.si$rx),
    params = .si$params,
    thetaMat = .simThetaMat(.si$thetaMat),
    dfObs = .si$dfObs,
    omega = .si$omega,
    dfSub = .si$dfSub,
    sigma = .si$sigma
  )
  do.call(rxode2::et, c(list(...), list(envir = envir)), envir = envir)
}

##' @export
rxParams.nlmixr2FitData <- function(obj, ...) {
  .si <- obj$simInfo
  rxode2::.clearPipe(
    rx = rxode2::rxode2(.si$rx),
    events = nlme::getData(obj),
    thetaMat = .simThetaMat(.si$thetaMat),
    dfObs = .si$dfObs,
    omega = .si$omega,
    dfSub = .si$dfSub,
    sigma = .si$sigma
  )
  do.call(rxode2::rxParams, list(...))
}

#' The fit's covariance as a simulation's parameter uncertainty
#'
#' A covariance with unidentified (whole NA) theta rows has its other rows
#' marginal over them, so no subset of it is a valid draw: none is used.
#' @param thetaMat the fit's covariance, or `NULL`
#' @return `thetaMat`, or `NULL` with a warning when it has NA rows
#' @noRd
.simThetaMat <- function(thetaMat) {
  if (is.matrix(thetaMat) && anyNA(diag(thetaMat))) {
    warning("no parameter uncertainty simulated: some thetas have no SE", call. = FALSE)
    return(NULL)
  }
  thetaMat
}
