# The once-per-row prelude and epilogue of the linCmt() carry emission
# (foceiLinCmtCarry.R): the fast-path pin, the -5 advance, and -- when a
# pair has an f()/alag() channel -- the amounts/lag trackers and the
# dose-entry indicators the jump contributions read (foceiLinCmtCarryEvent.R
# for the math).

#' Lines emitted once per row before any pair (with the first pair)
#' @noRd
.rxFoceiLinCmtCarryPrelude <- function(cx) {
  .l <- character(0)
  if (cx$anyJump || cx$anyMultCov) {
    # pin the full -5 advance: a jump contribution does not telescope, nor
    # does a multCov pair's g, which moves with its covariates while the
    # linCmt() parameters can stay the same (an occasion eta at 0)
    .l <- c(
      .l,
      paste0(
        "rx_lcCarryPin_~",
        .rxFoceiLinCmtCarryCall(cx$pfx, -8L, 0L, cx$trans, cx$zero)
      )
    )
  }
  # once-per-row advance of every carry column (M depends only on the
  # interval's theta, so one call serves every pair AND every tracker)
  .l <- c(
    .l,
    cx$covInterval$lines,
    paste0(
      "rx_lcCarryAdv_~",
      .rxFoceiLinCmtCarryCall(cx$pfx, -5L, 0L, cx$trans, cx$thetasInterval)
    )
  )
  if (!cx$anyJump) {
    return(.l)
  }
  for (.r in cx$rows) {
    .l <- c(
      .l,
      # amounts at this row (post-dose) and the advanced amounts
      # tracker M_r A_{r-1}; their difference is the interval's input
      paste0(
        "rx_lcCarryA",
        .r,
        "_~",
        .rxFoceiLinCmtCarryCall(cx$pfx, .r, -2L, cx$trans, cx$zero)
      ),
      paste0(
        "rx_lcCarryPA",
        .r,
        "_~",
        .rxFoceiLinCmtCarryCall(cx$pfx, -6L, .r + cx$m * cx$aCol, cx$trans, cx$zero)
      ),
      paste0("rx_lcCarryD", .r, "_~(rx_lcCarryA", .r, "_-rx_lcCarryPA", .r, "_)")
    )
  }
  if (!cx$anyLag) {
    return(.l)
  }
  for (.r in cx$rows) {
    .l <- c(
      .l,
      paste0(
        "rx_lcCarryL",
        .r,
        "_~",
        .rxFoceiLinCmtCarryCall(cx$pfx, -6L, .r + cx$m * cx$lCol, cx$trans, cx$zero)
      )
    )
  }
  # K_r P_r: the kernel's right-hand side applied to the advanced amounts,
  # with the interval's covariates, as the advance has them
  .kp <- .rxFoceiLinCmtCarryCovSub(
    .rxFoceiCarryRhsTxt(
      cx$ncmt,
      cx$oral0,
      as.numeric(cx$trans),
      cx$slotExpr,
      paste0("rx_lcCarryPA", cx$rows, "_")
    ),
    cx$covInterval
  )
  for (.r in cx$rows) {
    .l <- c(.l, paste0("rx_lcCarryKP", .r, "_~", .kp[.r + 1L]))
  }
  .l <- c(.l, .rxFoceiLinCmtCarrySsKp(cx))
  .absD <- paste(paste0("abs(rx_lcCarryD", cx$rows, "_)"), collapse = "+")
  .absL <- paste(paste0("abs(rx_lcCarryL", cx$rows, "_)"), collapse = "+")
  .scale <- paste(paste0("abs(rx_lcCarryA", cx$rows, "_)+abs(rx_lcCarryPA", cx$rows, "_)"), collapse = "+")
  c(
    .l,
    # did an input enter at this row / at the previous row?  D is a
    # difference of two solves of the same state, so compare it against
    # the amounts' own scale, not against zero
    paste0("rx_lcCarryDel_~ifelse((", .absD, ")>1e-8*(", .scale, ")+1e-300,1,0)"),
    paste0("rx_lcCarryDelP_~ifelse((", .absL, ")>1e-8*(", .scale, ")+1e-300,1,0)")
  )
}

#' K_r P_r as the row's input uses it, with a steady state's own parameters
#'
#' An added steady state (ss = 2) is a record of its own at the dose's data
#' time: it moves the amounts, but not with the lag, so what is there before
#' it must drop out of the lag's derivative.  The term of the next row takes
#' away K (P + A_ss) with the record's own parameters, so the term here has
#' to add K P with those, not with the interval's.  A read of which1 = -15
#' tells such a record; for a steady state that replaces the amounts P is 0.
#' @noRd
.rxFoceiLinCmtCarrySsKp <- function(cx) {
  if (!.rxFoceiLinCmtCarrySsLagOn(cx)) {
    return(character(0))
  }
  .own <- .rxFoceiCarryRhsTxt(
    cx$ncmt,
    cx$oral0,
    as.numeric(cx$trans),
    cx$slotExpr,
    paste0("rx_lcCarryPA", cx$rows, "_")
  )
  c(
    paste0(
      "rx_lcCarrySs_~ifelse(abs(",
      .rxFoceiLinCmtCarryCall(cx$pfx, -15L, cx$central, cx$trans, cx$zero),
      ")>0,1,0)"
    ),
    paste0(
      "rx_lcCarryKPd",
      cx$rows,
      "_~rx_lcCarrySs_*(",
      .own[cx$rows + 1L],
      ")+(1-rx_lcCarrySs_)*rx_lcCarryKP",
      cx$rows,
      "_"
    )
  )
}

#' Does an alag() channel's term need the parameters of a steady-state record?
#' Not when each interval has its end record's (no `covInterval`).
#' @noRd
.rxFoceiLinCmtCarrySsLagOn <- function(cx) {
  cx$anyLag && cx$ssPart && !is.null(cx$covInterval)
}

#' Lines emitted once per row after every pair (with the last pair): keep
#' the amounts / lag trackers at this row's values
#' @noRd
.rxFoceiLinCmtCarryEpilogue <- function(cx) {
  if (!cx$anyJump) {
    return(character(0))
  }
  .l <- character(0)
  for (.r in cx$rows) {
    .z7 <- cx$zero
    .z7[3] <- paste0("rx_lcCarryD", .r, "_")
    .l <- c(
      .l,
      paste0(
        "rx_lcCarryUA",
        .r,
        "_~",
        .rxFoceiLinCmtCarryCall(cx$pfx, -7L, .r + cx$m * cx$aCol, cx$trans, .z7)
      )
    )
    if (cx$anyLag) {
      .z7[3] <- paste0("(rx_lcCarryD", .r, "_-rx_lcCarryL", .r, "_)")
      .l <- c(
        .l,
        paste0(
          "rx_lcCarryUL",
          .r,
          "_~",
          .rxFoceiLinCmtCarryCall(cx$pfx, -7L, .r + cx$m * cx$lCol, cx$trans, .z7)
        )
      )
    }
  }
  .l
}
