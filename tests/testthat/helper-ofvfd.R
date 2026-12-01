# Central differences of a fit's objective in its fixed effects `nm` (step h), each leg
# refit at the fit's final estimates with one parameter moved (#1496 adjoint tests)
.ofvFd <- function(fit, d, est, ctl, nm = names(fixef(fit)), h = 1e-3) {
  base <- fixef(fit)
  ofvAt <- function(k, val) {
    ui2 <- do.call(rxode2::ini, c(list(fit$finalUi), setNames(list(val), k)))
    suppressMessages(suppressWarnings(nlmixr2(ui2, d, est, ctl)))$objf
  }
  vapply(nm, function(k) (ofvAt(k, base[k] + h) - ofvAt(k, base[k] - h)) / (2 * h), numeric(1))
}
