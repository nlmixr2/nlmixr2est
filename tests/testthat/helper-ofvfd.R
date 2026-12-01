# Central differences of a fit's objective in its fixed effects `nm` (step h), each leg
# refit at the fit's final estimates with one parameter moved (#1496 adjoint tests);
# richardson: the extrapolation of the steps h and 2h (error O(h^4))
.ofvFd <- function(fit, d, est, ctl, nm = names(fixef(fit)), h = 1e-3, richardson = FALSE) {
  base <- fixef(fit)
  ofvAt <- function(k, val) {
    ui2 <- do.call(rxode2::ini, c(list(fit$finalUi), setNames(list(val), k)))
    suppressMessages(suppressWarnings(nlmixr2(ui2, d, est, ctl)))$objf
  }
  vapply(
    nm,
    function(k) {
      f <- function(x) ofvAt(k, base[k] + x)
      if (richardson) {
        (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)
      } else {
        (f(h) - f(-h)) / (2 * h)
      }
    },
    numeric(1)
  )
}
