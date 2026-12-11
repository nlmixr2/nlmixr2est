#' Split a log-density into its arguments u and the function of them (forward outer gradient)
#'
#' The log-density `L` of an ll() endpoint is written as `G(u_1, .., u_A)` where each `u_i` is a
#' largest subexpression that reads states, etas or thetas of `act` and not the observation
#' (`data`): the prediction and the scale of a Gaussian endpoint, the rate of a Poisson one, the
#' pieces of a free ll() expression.  Nodes that are functions of one another (`log(r)`, `1/r`
#' and `r`) are merged into the smaller node while that lowers the number of arguments.
#' The outer model then carries `u` and its derivatives and the partials of `G` in `u`, instead of
#' the derivatives of `L` itself.
#' @param pred symengine log-density
#' @param act names of the states and of the direction symbols
#' @param data names of the observation symbols
#' @param maxA most arguments accepted
#' @return list(nodes, syms, G) or `NULL` when the log-density does not split
#' @noRd
.foceiLapSplit <- function(pred, act, data = c("DV", "CENS", "LIMIT", "cens", "limit"), maxA = 5L) {
  .L <- symengine::S(pred)
  .sy <- function(.e) vapply(symengine::free_symbols(.e), symengine::get_str, "")
  .str <- function(.e) symengine::get_str(.e)
  .active <- function(.e) any(.sy(.e) %in% act)
  .find <- function(.e) {
    .s <- .sy(.e)
    if (!any(.s %in% act)) {
      return(list())
    }
    if (!any(.s %in% data)) {
      return(list(.e))
    }
    unlist(lapply(symengine::get_args(.e), .find), recursive = FALSE)
  }
  .uniq <- function(.l) .l[!duplicated(vapply(.l, .str, ""))]
  .U <- .uniq(.find(.L))
  .size <- function(.l) sum(nchar(vapply(.l, .str, "")))
  repeat {
    .did <- FALSE
    for (.k in seq_along(.U)) {
      .u <- .U[[.k]]
      .ch <- Filter(.active, as.list(symengine::get_args(.u)))
      if (!length(.ch)) {
        next
      }
      .U2 <- .uniq(c(.U[-.k], .ch))
      if (length(.U2) < length(.U) || (length(.U2) == length(.U) && .size(.U2) < .size(.U))) {
        .U <- .U2
        .did <- TRUE
        break
      }
    }
    if (!.did) break
  }
  if (!length(.U) || length(.U) > maxA) {
    return(NULL)
  }
  .G <- .L
  .syms <- paste0("rx_u", seq_along(.U), "_")
  for (.k in order(-nchar(vapply(.U, .str, "")))) {
    .G <- symengine::subs(.G, .U[[.k]], symengine::S(.syms[.k]))
  }
  if (any(.sy(.G) %in% act)) {
    return(NULL)
  }
  .in <- .syms %in% .sy(.G)
  if (!all(.in)) {
    .U <- .U[.in]
    .syms <- .syms[.in]
  }
  list(nodes = .U, syms = .syms, G = .G)
}

#' Partials of `G` in its arguments to order `order`, as rx text
#' @param sp result of [.foceiLapSplit()]
#' @param order 2 or 3
#' @param toRx symengine to text
#' @return named character vector of lines, with the output names
#'   (`rx_Lp1_i_`, `rx_Lp2_i_j_`, `rx_Lp3_i_j_k_`; the trailing `_` keeps a
#'   constant an output column)
#' @noRd
.foceiLapPartials <- function(sp, order, toRx) {
  .n <- length(sp$syms)
  .D <- function(.e, .i) symengine::D(.e, symengine::S(sp$syms[.i]))
  .out <- character(0)
  .add <- function(.o, .nm, .e) {
    .t <- toRx(.e)
    if (!identical(.t, "0")) {
      .o[[.nm]] <- .t
    }
    .o
  }
  for (.i in seq_len(.n)) {
    .d1 <- .D(sp$G, .i)
    .out <- .add(.out, paste0("rx_Lp1_", .i, "_"), .d1)
    for (.j in .i:.n) {
      .d2 <- .D(.d1, .j)
      .out <- .add(.out, paste0("rx_Lp2_", .i, "_", .j, "_"), .d2)
      if (order >= 3L) {
        for (.k in .j:.n) {
          .out <- .add(.out, paste0("rx_Lp3_", .i, "_", .j, "_", .k, "_"), .D(.d2, .k))
        }
      }
    }
  }
  .out
}

.foceiLapPerms3 <- list(c(1L, 2L, 3L), c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L))

#' The lhs column names of the chain rule: `A` slots of the partials and the u derivatives
#'
#' Index tables for the C++ chain rule `foceiLapChain`: every entry is the name of the output
#' column, or `""` for a derivative that is zero.  `L1[i]`, `L2[i, j]`, `L3[i, j, k]` are the
#' partials of G (symmetric, filled in every permutation); `U1[i, d]`, `U2[i, a, b]`,
#' `U3[i, a, b, c]` the derivatives of u_i along the directions `dirs` (U3 only for the two first
#' directions among the `neta` etas).
#' @noRd
.foceiLapCols <- function(nA, dirs, neta, P2, P3, have, lp, triv) {
  .nd <- length(dirs)
  .ix <- function(.nm) match(.nm, dirs)
  .L1 <- rep("", nA)
  .L2 <- rep("", nA * nA)
  .L3 <- if (!is.null(P3)) rep("", nA^3) else character(0)
  for (.i in seq_len(nA)) {
    .nm <- paste0("rx_Lp1_", .i, "_")
    if (.nm %in% lp) {
      .L1[.i] <- .nm
    }
    for (.j in .i:nA) {
      .nm <- paste0("rx_Lp2_", .i, "_", .j, "_")
      if (.nm %in% lp) {
        .L2[c((.i - 1L) * nA + .j, (.j - 1L) * nA + .i)] <- .nm
      }
      if (!is.null(P3)) {
        for (.k in .j:nA) {
          .nm <- paste0("rx_Lp3_", .i, "_", .j, "_", .k, "_")
          if (.nm %in% lp) {
            for (.p in .foceiLapPerms3) {
              .t <- c(.i, .j, .k)[.p]
              .L3[((.t[1L] - 1L) * nA + .t[2L] - 1L) * nA + .t[3L]] <- .nm
            }
          }
        }
      }
    }
  }
  .U1 <- rep("", nA * .nd)
  .U2 <- rep("", nA * .nd * .nd)
  .U3 <- if (!is.null(P3)) rep("", nA * neta * neta * .nd) else character(0)
  for (.i in seq_len(nA)) {
    for (.d in dirs) {
      .nm <- paste0("rx_u", .i, "f1_", .d)
      if (.nm %in% have) .U1[(.i - 1L) * .nd + .ix(.d)] <- .nm
    }
    if (!triv[.i]) {
      for (.r in seq_len(nrow(P2))) {
        .nm <- paste0("rx_u", .i, "f2_", P2$i[.r], "_", P2$j[.r])
        .a <- .ix(P2$i[.r])
        .b <- .ix(P2$j[.r])
        if (!(.nm %in% have)) {
          next
        }
        .U2[((.i - 1L) * .nd + .a - 1L) * .nd + .b] <- .nm
        .U2[((.i - 1L) * .nd + .b - 1L) * .nd + .a] <- .nm
      }
      for (.r in seq_len(if (is.null(P3)) 0L else nrow(P3))) {
        .nm <- paste0("rx_u", .i, "f3_", P3$i[.r], "_", P3$j[.r], "_", P3$k[.r])
        if (!(.nm %in% have)) {
          next
        }
        .t <- c(.ix(P3$i[.r]), .ix(P3$j[.r]), .ix(P3$k[.r]))
        for (.p in list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))) {
          .a <- .t[.p[1L]]
          .b <- .t[.p[2L]]
          .c <- .t[.p[3L]]
          if (.a <= neta && .b <= neta) {
            .U3[(((.i - 1L) * neta + .a - 1L) * neta + .b - 1L) * .nd + .c] <- .nm
          }
        }
      }
    }
  }
  list(nA = nA, L1 = .L1, L2 = .L2, L3 = .L3, U1 = .U1, U2 = .U2, U3 = .U3, neta = as.integer(neta))
}

#' Lines of the inner Hessian's `d2(log-density)/d(eta_i)d(eta_j)` by the chain rule over `u`
#'
#' The expanded second derivative of a log-density through the states is thousands of characters
#' per entry; with `L = G(u)` it is `sum_k G_k u_k,ij + sum_kl G_kl u_k,i u_l,j`, where the
#' derivatives of `u` and the partials of `G` are short.  Every helper line is a suppressed
#' temporary (`~`); the `rx__d2pred_i_j__` outputs come last, in the order of the plain build.
#' @param pred symengine log-density
#' @param st state names
#' @param etaVars eta symbols
#' @param g1 function(expr, dir) first derivative through the states
#' @param g2 function(expr, dir, dir) second derivative through the states
#' @param toRx symengine to text
#' @return character vector of lines, or `NULL` when the log-density does not split
#' @noRd
.foceiHdEta2Chain <- function(pred, st, etaVars, g1, g2, toRx) {
  .sp <- .foceiLapSplit(pred, c(st, etaVars))
  if (is.null(.sp)) {
    return(NULL)
  }
  .na <- length(.sp$syms)
  if (.na == 1L && identical(symengine::get_str(.sp$G), .sp$syms)) {
    return(NULL)
  }
  .ne <- length(etaVars)
  .lp <- .foceiLapPartials(.sp, 2L, toRx)
  .l1 <- paste0("rxh_u", seq_len(.na), "f1_")
  .l2 <- paste0("rxh_u", seq_len(.na), "f2_")
  .lines <- c(
    paste0(.sp$syms, " ~ ", vapply(.sp$nodes, toRx, "")),
    paste0(sub("^rx_", "rxh_", names(.lp)), " ~ ", .lp)
  )
  .d1 <- matrix("0", .na, .ne)
  .d2 <- array("0", c(.na, .ne, .ne))
  for (.k in seq_len(.na)) {
    for (.a in seq_len(.ne)) {
      .d1[.k, .a] <- toRx(g1(.sp$nodes[[.k]], etaVars[.a]))
      for (.b in .a:.ne) {
        .d2[.k, .a, .b] <- .d2[.k, .b, .a] <- toRx(g2(.sp$nodes[[.k]], etaVars[.a], etaVars[.b]))
      }
    }
  }
  .nm1 <- function(.k, .a) paste0(.l1[.k], .a, "_")
  .nm2 <- function(.k, .a, .b) paste0(.l2[.k], min(.a, .b), "_", max(.a, .b), "_")
  .def <- function(.nm, .e) if (length(.nm)) paste0(.nm, " ~ ", .e) else character(0)
  .lines <- c(
    .lines,
    unlist(lapply(seq_len(.na), function(.k) {
      .z <- which(.d1[.k, ] != "0")
      c(
        .def(.nm1(.k, .z)[seq_along(.z)], .d1[.k, .z]),
        unlist(lapply(seq_len(.ne), function(.a) {
          .y <- which(.d2[.k, .a, ] != "0" & seq_len(.ne) >= .a)
          .def(vapply(.y, function(.b) .nm2(.k, .a, .b), ""), .d2[.k, .a, .y])
        }))
      )
    }))
  )
  .have <- sub(" ~.*$", "", .lines)
  for (.j in seq_len(.ne)) {
    for (.i in seq_len(.j)) {
      .t <- character(0)
      for (.k in seq_len(.na)) {
        .a <- paste0("rxh_Lp1_", .k, "_")
        if (.a %in% .have && .d2[.k, .i, .j] != "0") {
          .t <- c(.t, paste0(.a, "*", .nm2(.k, .i, .j)))
        }
        for (.l in .k:.na) {
          .p <- paste0("rxh_Lp2_", .k, "_", .l, "_")
          .x <- c(
            if (.d1[.k, .i] != "0" && .d1[.l, .j] != "0") paste0(.nm1(.k, .i), "*", .nm1(.l, .j)),
            if (.l != .k && .d1[.l, .i] != "0" && .d1[.k, .j] != "0") paste0(.nm1(.l, .i), "*", .nm1(.k, .j))
          )
          if ((.p %in% .have) && length(.x)) {
            .t <- c(.t, paste0(.p, "*(", paste(.x, collapse = "+"), ")"))
          }
        }
      }
      .lines <- c(.lines, paste0("rx__d2pred_", .i, "_", .j, "__=", if (length(.t)) paste(.t, collapse = "+") else "0"))
    }
  }
  .lines
}
