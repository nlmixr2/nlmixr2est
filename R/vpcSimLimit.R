#' Does the simulation model of the installed rxode2 have the bounds itself?
#'
#' Without them (rxode2 before `rxSimBounds()`), `vpcSim()` truncates the model
#' with `.vpcSimTruncate()`.
#'
#' @return logical
#' @noRd
.rxHasSimBounds <- function() {
  "rxSimBounds" %in% getNamespaceExports("rxode2")
}

#' Add the bounds of the censored data to the parameters of a simulation
#'
#' @param params parameters of the simulation, a named vector, data frame or
#'   matrix with column names
#' @param ui rxode2 ui of the fit
#' @param data data of the fit
#' @return `params`, with the bounds it does not already have
#' @noRd
.vpcSimBoundParams <- function(params, ui, data) {
  .bounds <- utils::getFromNamespace("rxSimBounds", "rxode2")(ui, data)
  .bounds <- .bounds[!(names(.bounds) %in% c(names(params), colnames(params)))]
  if (length(.bounds) == 0L) {
    return(params)
  }
  if (is.data.frame(params)) {
    params[names(.bounds)] <- as.list(.bounds)
    return(params)
  }
  if (is.matrix(params)) {
    .new <- matrix(.bounds, nrow(params), length(.bounds), byrow = TRUE, dimnames = list(NULL, names(.bounds)))
    return(cbind(params, .new))
  }
  c(params, .bounds)
}

#' Bounds that the censored data put on each endpoint
#'
#' With `CENS = 1`, a finite `LIMIT` is the lowest value an observation can
#' have (M4); with `CENS = -1` it is the highest.  With `CENS = 0` the
#' observations beyond `LIMIT` were removed from the data (M2).  An endpoint is
#' not bounded on a side with a censored row that has no `LIMIT` (M3), or that
#' has only M2 rows for some of its observations.
#'
#' @param data translated data of the fit (`dataSav`)
#' @param predDf endpoint information of the model
#' @return data frame with the `var`, `lower` and `upper` of the bounded
#'   endpoints with a normal residual error; `NULL` when there are none
#' @noRd
.vpcSimBounds <- function(data, predDf) {
  names(data) <- tolower(names(data))
  if (!all(c("limit", "dv") %in% names(data))) {
    return(NULL)
  }
  if (is.null(data$cens)) {
    data$cens <- 0 # the translation drops a CENS column that is all 0
  }
  # `cens` rows on the side, and the M2 rows (`m2`) with their limit on that side
  .bound <- function(cur, side, fun, none) {
    .cens <- cur$cens == side
    .m2 <- cur$cens == 0 & is.finite(cur$limit) & (cur$limit <= cur$dv) == (side == 1)
    if (!all(is.finite(cur$limit[.cens])) || !(any(.cens) || all(.m2)) || !any(.cens | .m2)) {
      return(none)
    }
    fun(cur$limit[.cens | .m2])
  }
  .obs <- data[data$evid == 0, , drop = FALSE]
  .ret <- do.call(
    rbind,
    lapply(which(predDf$distribution %in% c("norm", "dnorm")), function(i) {
      .cur <- .obs
      if (nrow(predDf) > 1L) {
        .cur <- .obs[.obs$cmt == predDf$cmt[i], , drop = FALSE]
      }
      .lower <- .bound(.cur, 1, min, -Inf)
      .upper <- .bound(.cur, -1, max, Inf)
      # a bounded transformation already keeps the simulations inside its range
      if (grepl("logit|probit", as.character(predDf$transform[i]))) {
        if (.lower <= predDf$trLow[i]) {
          .lower <- -Inf
        }
        if (.upper >= predDf$trHi[i]) .upper <- Inf
      }
      data.frame(var = predDf$var[i], lower = .lower, upper = .upper)
    })
  )
  .ret <- .ret[is.finite(.ret$lower) | is.finite(.ret$upper), , drop = FALSE]
  if (is.null(.ret) || nrow(.ret) == 0L) NULL else .ret
}

#' Model lines that truncate a standard normal residual draw
#'
#' `eps` is mapped to the same quantile of the truncated distribution, so no
#' other random number is needed, and a draw far from the bound is unchanged.
#'
#' @param eps quoted name of the residual draw
#' @param mean,sd quoted mean and standard deviation of the (transformed)
#'   observation; with `ar()` they are conditional on the previous residual
#' @param lower,upper bounds on the scale of the data
#' @return list of quoted model lines; the truncated draw is `rx.vpcEps`
#' @noRd
.vpcSimTruncLines <- function(eps, mean, sd, lower, upper) {
  .z <- function(bound) {
    bquote((rxTBS(.(bound), rx_lambda_, rx_yj_, rx_low_, rx_hi_) - rx.vpcMean) / rx.vpcSd)
  }
  # the bound itself is used once the probability beyond it underflows
  if (!is.finite(upper)) {
    .lines <- bquote({
      rx.vpcZ ~ .(.z(lower))
      rx.vpcP ~ pnorm(-rx.vpcZ) * pnorm(-.(eps))
      rx.vpcEps ~ rx.vpcZ
      if (rx.vpcP > 1e-300) {
        rx.vpcEps ~ -qnorm(rx.vpcP)
      }
    })
  } else if (!is.finite(lower)) {
    .lines <- bquote({
      rx.vpcZ ~ .(.z(upper))
      rx.vpcP ~ pnorm(rx.vpcZ) * pnorm(.(eps))
      rx.vpcEps ~ rx.vpcZ
      if (rx.vpcP > 1e-300) {
        rx.vpcEps ~ qnorm(rx.vpcP)
      }
    })
  } else {
    .lines <- bquote({
      rx.vpcZ ~ .(.z(lower))
      rx.vpcZu ~ .(.z(upper))
      rx.vpcP ~ pnorm(rx.vpcZ) + (pnorm(rx.vpcZu) - pnorm(rx.vpcZ)) * pnorm(.(eps))
      rx.vpcEps ~ min(max(0, rx.vpcZ), rx.vpcZu)
      if (rx.vpcP > 1e-300 && rx.vpcP < 1) {
        rx.vpcEps ~ min(max(qnorm(rx.vpcP), rx.vpcZ), rx.vpcZu)
      }
    })
  }
  # without (new) residual error the draw is not used; an infinite prediction
  # (log(0) at a dose) would make the ar() state NaN for the later records
  list(
    bquote(rx.vpcMean ~ .(mean)),
    bquote(rx.vpcSd ~ .(sd)),
    bquote(rx.vpcEps ~ .(eps)),
    bquote(if (rx.vpcSd > 0 && abs(rx.vpcMean) < 1e300) .(.lines))
  )
}

#' Mean and standard deviation in the residual line of a simulation model
#'
#' The line is `sim <- rxTBSi(rx_pred_ + sd * eps, ...)`, or with `ar()`
#' `rx.arNew.<var> <- phi * <previous residual> + sd * eps`.
#'
#' @param line quoted model line
#' @param var endpoint variable
#' @return list with the quoted `mean` and `sd`; `NULL` for any other line
#' @noRd
.vpcSimResidual <- function(line, var) {
  .sum <- line[[3]]
  .ar <- identical(line[[2]], as.name(paste0("rx.arNew.", var)))
  if (identical(line[[2]], quote(sim)) && is.call(.sum) && length(.sum) > 1L) {
    .sum <- .sum[[2]]
  } else if (!.ar) {
    return(NULL)
  }
  .eps <- as.name(paste0("rxerr.", var))
  .isCall <- function(x, op) is.call(x) && length(x) == 3L && identical(x[[1]], op)
  if (!.isCall(.sum, quote(`+`)) || !.isCall(.sum[[3]], quote(`*`)) || !identical(.sum[[3]][[3]], .eps)) {
    return(NULL)
  }
  list(
    mean = if (.ar) bquote(rx_pred_ + .(.sum[[2]])) else .sum[[2]],
    sd = .sum[[3]][[2]]
  )
}

#' Truncate the residual error of a simulation model
#'
#' @param model quoted simulation model from `.getSimModel()`
#' @param bounds data frame from `.vpcSimBounds()`
#' @return `model`, with the residual draw of each bounded endpoint truncated
#' @noRd
.vpcSimTruncate <- function(model, bounds) {
  .addLines <- function(line) {
    .w <- which(paste0("rxerr.", bounds$var) %in% all.names(line))
    .res <- if (length(.w) == 1L) .vpcSimResidual(line, bounds$var[.w])
    if (is.null(.res)) {
      return(list(line))
    }
    .eps <- as.name(paste0("rxerr.", bounds$var[.w]))
    .new <- do.call(substitute, list(line, setNames(list(quote(rx.vpcEps)), as.character(.eps))))
    c(.vpcSimTruncLines(.eps, .res$mean, .res$sd, bounds$lower[.w], bounds$upper[.w]), list(.new))
  }
  .walk <- function(x) {
    if (!is.call(x)) {
      return(x)
    }
    if (!identical(x[[1]], quote(`{`))) {
      return(as.call(lapply(x, .walk)))
    }
    .lines <- lapply(as.list(x)[-1], function(line) {
      if (identical(line[[1]], quote(`<-`)) || identical(line[[1]], quote(`~`))) {
        .addLines(line)
      } else {
        list(.walk(line))
      }
    })
    as.call(c(list(quote(`{`)), do.call(c, .lines)))
  }
  .ret <- .walk(model)
  attributes(.ret) <- attributes(model)
  .ret
}
