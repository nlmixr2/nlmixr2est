#' ETA shrinkage and distribution statistics of a fit (`fit$shrink`)
#'
#' `fit$shrink` is a data frame with one column per ETA (and an `IWRES`
#' column) and one row per statistic.  Its shrinkage rows are centred on the
#' mean of the ETA estimates with an \eqn{n-1} divisor.
#'
#' For an ETA with estimates (EBEs)
#' \eqn{\eta_1, \ldots, \eta_n} over \eqn{n} subjects and estimated variance
#' \eqn{\omega^2}:
#'
#' - `mean`: \eqn{\bar\eta = \frac{1}{n}\sum_i \eta_i}
#' - `var`: the sample variance, centred on the mean with an \eqn{n-1}
#'   divisor, \eqn{s^2 = \frac{1}{n-1}\sum_i (\eta_i - \bar\eta)^2}
#' - `sd`: \eqn{s}
#' - `skewness`, `kurtosis`: the sample skewness and excess kurtosis
#' - `var shrinkage (%)`: \eqn{(1 - s^2/\omega^2) \times 100}
#' - `sd shrinkage (%)`: \eqn{(1 - s/\omega) \times 100}
#' - `t statistic`, `p-value`: the t-test of a zero ETA mean,
#'   \eqn{t = \bar\eta\sqrt{n}/s} on \eqn{n-1} degrees of freedom
#' - `sd shrinkage (uncentered, %)`: the root-mean-square form
#'   \eqn{(1 - \sqrt{\frac{1}{n}\sum_i \eta_i^2}/\omega) \times 100}
#' - `Shapiro-Wilk W`, `Shapiro-Wilk p-value`: the normality test of the
#'   estimates (see `fit$etaNormality`)
#'
#' The `var` and `sd` shrinkage rows are therefore centred: they measure the
#' spread of the EBEs about their own mean, not about zero.  When the EBE
#' mean is 0 they differ from the uncentred `sd shrinkage (uncentered, %)`
#' row used by some other tools only through the \eqn{n-1} versus \eqn{n}
#' divisor; when the mean is far from 0 the two can differ greatly, and the
#' `t statistic`/`p-value` rows flag that case.
#'
#' The `IWRES` column applies the same formulas to the individual weighted
#' residuals (over observations) with \eqn{\omega^2 = 1}.  An IOV fit's `$shrink` is a list of
#' these tables: `id` for the between-subject ETAs and one per occasion
#' variable, whose combined columns average the per-occasion statistics.
#'
#' @name nlmixr2Shrinkage
#' @md
#' @seealso [nmObjGet()]
#' @author Matthew L. Fidler
NULL
