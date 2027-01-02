# Codegen substitution for the linCmt() sensitivity carry (phase 3b.3).
#
# For a carry-eligible (eta, channels) pair (see foceiLinCmtCarryEligible.R,
# gated in foceiLinCmtCarryGates.R) the ordinary symengine expansion of
# d(rx_pred_)/d(eta) is WRONG whenever a covariate makes a linCmt()
# parameter -- or a modeled f() -- vary within a subject: linCmtB()'s
# production Jacobian reconstructs the carried Alast sensitivity assuming
# theta is constant across the subject, and #920's f()/alag() terms are
# row-local under the same assumption.  This file replaces the naive
# generated line for such a pair with lines that drive the exact carry
# recurrence through linCmtB()'s which1=-5/-6/-7 sentinels (rxode2's
# per-subject ind->linCmtCarryT storage):
#
#   s_i = M_i s_{i-1} + g_i J_local_i(:, k) + jump_i
#
# using ONLY quantities the generated model can read back per row:
#   - M_i s_{i-1}: the which1=-5 advance (applies this row's transition
#     matrix to every carry column at once; emitted once per row).
#   - J_local_i(:, k) = J_i(:, k) - M_i J_{i-1}(:, k): the production
#     cumulative amount Jacobian satisfies this identity BY CONSTRUCTION of
#     its constant-theta reconstruction, so the local Jacobian is recovered
#     from the restorable J_i (which1=row, which2=col) and a second
#     dedicated "tracker" carry column that holds J_{i-1}(:, k) -- after the
#     -5 advance the tracker reads back as exactly M_i J_{i-1}(:, k).
#   - g_i = d(theta_slot)/d(eta): the pair's dEtaFormula, an ordinary local
#     expression.
#   - jump_i (without the dose sensitivities of linCmtB(which1 = -16), which
#     stand beside the carry): the f()/alag() contribution of the input that entered during
#     the row's interval, built from an amounts tracker the same way
#     (foceiLinCmtCarryEvent.R); it does not telescope, so the row is
#     pinned to the full advance (which1=-8).
#
# Each eligible pair therefore consumes one carry column, and each slot one
# tracker column that the slot's pairs share, plus one shared amounts column
# when any pair has a jump channel and one shared lag column when any has an
# alag() channel.  A fit past the cap is solved as ODEs instead
# (.uiApplyOdeLinCmtCarryCap(), #1318); a direct build drops the pairs past it
# with an "approximate gradient" warning, or fails when that is not enough
# (foceiLinCmtCarryGates.R).  calc_lhs fires exactly
# once per event row in solve order (dose rows included, a lagged dose on
# its own shifted row, output filtering notwithstanding), which is what
# makes lhs-driven stepping sound; the -5 advance derives its interval from
# its own previous invocation time (rxode2 side) because ind->tprior is
# stale in the post-solve lhs pass.
#
# Steady-state dose rows (an ss column or classic EVIDs) keep the carry: the
# -5 advance restarts there, and the part of J_i the steady state brought
# (which1=-15) takes the row's own g_i instead of the interval's.  The
# objective equals the ODE model's.  The outer gradient through the direction
# carry needs rxode2lincmt#107 (.rxFoceiLinCmtCarrySsCapable()); without it
# that gradient is declined.
#
# Known limitations (documented, all bias to the status quo):
# - covsInterpolation="linear": cannot be represented by linCmt()'s
#   one-sample-per-row evaluation; the build skips substitution, and the
#   fit path (.foceiFamilyReturn) errors when the data confirms the
#   covariate actually varies within a subject.
# - Jump channels need every dose to enter the modified compartment, and
#   an alag() or covariate-driven f() channel a bolus-only regimen (checked
#   against the data in .foceiFamilyReturn); modeled rate()/dur() are not
#   channels at all.
# - The analytic 2nd-order inner Hessian (fast=TRUE ll()) has no
#   second-order carry; models with eligible pairs keep the Shi21
#   finite-difference Hessian fallback (gated in .foceiMaybeAddHdEta2).

#' Render one linCmtB() model-text call for the carry lines
#' @noRd
.rxFoceiLinCmtCarryCall <- function(pfx, which1, which2, trans, thetas) {
  paste0(
    "linCmtB(",
    pfx,
    ",",
    which1,
    ",",
    which2,
    ",",
    trans,
    ",",
    paste(thetas, collapse = ","),
    ")"
  )
}
# (the per-model context and the final composition live in
# foceiLinCmtCarryCompose.R)

#' One pair's per-row lines: g, the per-compartment J/tracker reads, the
#' -7 carry add (kernel + jump terms) and the tracker update
#' @noRd
.rxFoceiLinCmtCarryPairLines <- function(cx, pairs, w) {
  .p <- w - 1L # 0-based pair column; the slot's tracker column is trk[w]
  .slot <- pairs$slot[w]
  .hasSlot <- !is.na(.slot)
  .l <- character(0)
  .g <- paste0("rx_lcCarryG", .p, "_")
  .f <- paste0("rx_lcCarryF", .p, "_")
  .lg <- paste0("rx_lcCarryLg", .p, "_")
  # the stored reprs (render=FALSE) are rendered here; rxFromSE() deparses
  # its argument EXPRESSION, so it must see a bare symbol bound to the string
  if (.hasSlot) {
    .gRepr <- pairs$dEtaFormula[w]
    .gTxt <- rxode2::rxFromSE(.gRepr)
    # g over the interval for the carry, and at the record for the
    # observation's direct scaling term
    .l <- c(
      .l,
      paste0(.g, "~", .rxFoceiLinCmtCarryCovSub(.gTxt, cx$covInterval)),
      paste0("rx_lcCarryGr", .p, "_~", .gTxt)
    )
  }
  if (!is.na(pairs$fD[w])) {
    .fRepr <- pairs$fD[w]
    .l <- c(.l, paste0(.f, "~", rxode2::rxFromSE(.fRepr)))
  }
  if (!is.na(pairs$lagD[w])) {
    .lRepr <- pairs$lagD[w]
    .l <- c(.l, paste0(.lg, "~", rxode2::rxFromSE(.lRepr)))
  }
  .kcol <- if (isTRUE(.slot == 7L)) 2L * cx$ncmt else .slot - 1L
  for (.r in cx$rows) {
    .terms <- character(0)
    .z7 <- cx$zero
    if (.hasSlot) {
      .j <- paste0("rx_lcCarryJ", .p, "r", .r, "_")
      .pv <- paste0("rx_lcCarryP", .p, "r", .r, "_")
      .dloc <- paste0("(", .j, "-", .pv, ")")
      .l <- c(
        .l,
        paste0(.j, "~", .rxFoceiLinCmtCarryCall(cx$pfx, .r, .kcol, cx$trans, .z7)),
        paste0(
          .pv,
          "~",
          .rxFoceiLinCmtCarryCall(
            cx$pfx,
            -6L,
            .r + cx$m * cx$trk[w],
            cx$trans,
            .z7
          )
        )
      )
      .terms <- c(.terms, paste0(.g, "*", .dloc))
      if (!is.null(cx$covInterval) && cx$ssPart) {
        # a steady state on this row is solved with the row's own parameters,
        # not the interval's
        .terms <- c(
          .terms,
          paste0(
            "(rx_lcCarryGr",
            .p,
            "_-",
            .g,
            ")*",
            .rxFoceiLinCmtCarryCall(cx$pfx, -15L, .r + cx$m * .kcol, cx$trans, cx$zero)
          )
        )
      }
    }
    if (!is.na(pairs$fD[w])) {
      .terms <- c(.terms, paste0("rx_lcCarryD", .r, "_*", .f))
    }
    if (!is.na(pairs$lagD[w])) {
      .terms <- c(
        .terms,
        if (.rxFoceiLinCmtCarrySsLagOn(cx)) {
          paste0(.lg, "*(rx_lcCarryKPd", .r, "_*rx_lcCarryDel_-rx_lcCarryKP", .r, "_*rx_lcCarryDelP_)")
        } else {
          paste0("rx_lcCarryKP", .r, "_*", .lg, "*(rx_lcCarryDel_-rx_lcCarryDelP_)")
        }
      )
    }
    .z7[3] <- paste(.terms, collapse = "+") # -7's added value rides in the p2 slot
    .l <- c(
      .l,
      paste0(
        "rx_lcCarryS",
        .p,
        "r",
        .r,
        "_~",
        .rxFoceiLinCmtCarryCall(cx$pfx, -7L, .r + cx$m * .p, cx$trans, .z7)
      )
    )
    # the slot's last pair moves its shared tracker on, after every pair of
    # the slot has read it
    if (.hasSlot && cx$trkLast[w]) {
      .z7[3] <- .dloc
      .l <- c(
        .l,
        paste0(
          "rx_lcCarryU",
          .p,
          "r",
          .r,
          "_~",
          .rxFoceiLinCmtCarryCall(
            cx$pfx,
            -7L,
            .r + cx$m * cx$trk[w],
            cx$trans,
            .z7
          )
        )
      )
    }
  }
  .l
}

#' Substituted d(rx_pred_)/d(eta) lines for one carry-eligible pair
#'
#' Replaces the naive generated gradient line for pair `w` with the full
#' carry block: the once-per-row prelude (first pair only), the pair's own
#' intermediates (all `~`, evaluation order is load-bearing), the tracker
#' epilogue (last pair only) and the final `dfe=` composition.
#'
#' @param pairs data.frame from `.rxFoceiLinCmtCarryPairsForBuild()`
#' @param w 1-based row of `pairs` being emitted
#' @param s symengine env holding `rx_pred_`
#' @param dfe generated gradient lhs name (rx__sens_rx_pred__BY_ETA_n___)
#' @return multi-line model text (newline-joined) replacing the naive line
#' @noRd
.rxFoceiLinCmtCarryEmit <- function(pairs, w, s, dfe) {
  .cx <- .rxFoceiLinCmtCarryCtx(pairs, s)
  .l <- character(0)
  if (w == 1L) {
    .l <- c(.l, .rxFoceiLinCmtCarryPrelude(.cx), .cx$concLine)
  }
  .l <- c(.l, .rxFoceiLinCmtCarryPairLines(.cx, pairs, w))
  if (w == .cx$nP) {
    .l <- c(.l, .rxFoceiLinCmtCarryEpilogue(.cx))
  }
  paste(c(.l, .rxFoceiLinCmtCarryFinal(.cx, pairs, w, dfe)), collapse = "\n")
}
