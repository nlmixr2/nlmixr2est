#' The dose flag (last two digits) of classic `EVID`s, `SS = 3` read as `SS = 1`
#'
#' The one place the steady-state event codes of a classic `EVID` are read, so every gate agrees with rxode2's
#' `getWh()`: 9 (lagged), 10 and 40 (constant infusion) are `SS = 1`; 19 (lagged) and 20 are `SS = 2`; 11, 12 and
#' 13 are the `SS = 3` forms of 10, 9 and 40, which rxode2 solves like `SS = 1` but seeded from the current state.
#' @param evid classic `EVID`s (> 100)
#' @return the flags, with 11, 12 and 13 returned as 10, 9 and 40
#' @noRd
.foceiClassicDoseFlag <- function(evid) {
  .wh0 <- evid %% 100
  .wh0[.wh0 %in% 11] <- 10
  .wh0[.wh0 %in% 12] <- 9
  .wh0[.wh0 %in% 13] <- 40
  .wh0
}
