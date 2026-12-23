#' Does the outer Hessian of this `linCmt()` fit take its third-order terms from one run over the solve's tape?
#'
#' rxode2lincmt's `linCmtThird` sums the concentration with the Hessian's own weights and returns the sums' derivatives
#' in the slots to the third order, so the call needs one solve of the second-order outer model instead of the
#' differences of that model along every eta.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtHessAsk <- function(ui) {
  .foceiUsesLinCmt(ui) &&
    .foceiOuterWantsHessian(ui) &&
    as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) <= 1L &&
    !identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional") &&
    isTRUE(unname(.rxode2Optional()["linCmtAdjSet"])) &&
    tryCatch(
      isTRUE(.Call(`_nlmixr2est_lincmtThirdOk`, PACKAGE = "nlmixr2est")),
      error = function(e) FALSE
    )
}

#' Why the outer model of a `linCmt()` fit cannot take its estimated dose parameters from the solve's tape
#'
#' The forward `linCmtB()` reads have no second order for an estimated `f()`, `rate()` or `dur()` (and for some lags).
#' `linCmtThird` has: with one sum per observation it gives the first and second derivatives of every prediction, and
#' with the Hessian's weights the third order, so the outer gradient and Hessian are those of any other model.
#' @param ui rxode2 ui, with the constant covariates noted ([.foceiNoteConstCovs()])
#' @param control the fit's control
#' @param data the fit's data
#' @return `NULL` or a reason (character); `NA` when the model has no such parameter
#' @noRd
.foceiLinCmtTapeWhy <- function(ui, control, data) {
  if (!.foceiLinCmtDoseModeled(ui, c("f", "alag", "lag", "rate", "dur"))) {
    return(NA_character_)
  }
  if (!all(ui$predDf$distribution == "norm") || isTRUE(control$laplace) || !identical(as.integer(control$nAGQ), 1L)) {
    return("only for the FOCEi and FOCE objective of a Gaussian endpoint")
  }
  .ok <- .foceiLinCmtAdjOk()
  if (!isTRUE(.ok)) {
    return(attr(.ok, "reason"))
  }
  .third <- tryCatch(isTRUE(.Call(`_nlmixr2est_lincmtThirdOk`, PACKAGE = "nlmixr2est")), error = function(e) FALSE)
  if (!.third || !isTRUE(unname(.rxode2Optional()["linCmtAdjSetThread"]))) {
    return("the installed rxode2 or rxode2lincmt has no third order with dose parameters")
  }
  if (!.foceiLinCmtInnerDoses() || identical(control$eventSens, "fd")) {
    return("the inner problem has no sensitivity to every dose parameter")
  }
  .eta <- paste0("ETA_", seq_len(max(0L, as.integer(ui$iniDf$neta1), na.rm = TRUE)), "_", recycle0 = TRUE)
  .sc <- tryCatch(.foceiLinCmtSlotScope(ui, ui$loadPruneSens, .eta), error = function(e) conditionMessage(e))
  if (is.character(.sc)) {
    return(.sc)
  }
  if (!any(.sc$used > 7L)) {
    return(NA_character_)
  }
  .foceiLinCmtSsDoseWhy(ui, .foceiAdjointFacts(ui, data))
}

#' Does this fit take its dose parameters from the tape? (decided once, in `.foceiFamilyControl()`)
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtTapeDoses <- function(ui) isTRUE(rxode2::rxGetControl(ui, "linCmtTapeDoses", FALSE))

#' Say once per fit that a `linCmt()` outer Hessian comes from differences of the second-order solves, and why
#' @param where the model's ui, or the finished fit's environment
#' @param why the reason
#' @param of which subjects (text)
#' @noRd
.foceiLinCmtHessSay <- function(where, why, of = "") {
  .foceiDecline(
    where,
    "linCmtHessian",
    why,
    sprintf("linCmt() outer Hessian: %s; the third-order terms%s are finite-differenced", why, of),
    fun = .minfo
  )
}

#' The nonzero derivatives of one expression in the outer directions, to the third order (with an eta among the three)
#' @param e symengine expression
#' @param dirs direction symbols
#' @param eta which of them are etas (logical)
#' @return list of list(at = the directions in ascending order, e = the derivative)
#' @noRd
.foceiLinCmtHessDeriv <- function(e, dirs, eta) {
  .next <- function(.l) {
    .r <- lapply(.l, function(.x) {
      .from <- if (length(.x$at)) .x$at[length(.x$at)] else 1L
      lapply(seq.int(.from, length(dirs)), function(.i) {
        list(at = c(.x$at, .i), e = symengine::D(.x$e, symengine::S(dirs[.i])))
      })
    })
    Filter(function(.x) !.rxFoceiCarryIsZero(.x$e), unlist(.r, recursive = FALSE))
  }
  .d1 <- .next(list(list(at = integer(0), e = e)))
  .d2 <- .next(.d1)
  .d3 <- Filter(function(.x) any(eta[.x$at]), .next(.d2))
  c(.d1, .d2, .d3)
}

#' The outer model lines the `linCmt()` outer Hessian reads: the slots with their derivatives in every direction and
#' those of the residual variance in the prediction and the residual thetas
#' @param ui rxode2 ui
#' @param s the model's symengine environment
#' @param dirs direction symbols (`ETA_<i>_`, `THETA_<j>_`)
#' @param sigTh the residual thetas' numbers
#' @return list(lines, cols), or the reason (character)
#' @noRd
.foceiLinCmtHessLines <- function(ui, s, dirs, sigTh = integer(0)) {
  .sc <- .foceiLinCmtSlotScope(ui, s, dirs)
  if (is.character(.sc)) {
    return(.sc)
  }
  if (any(.sc$used > 7L) && !.foceiLinCmtTapeDoses(ui)) {
    return("an estimated f(), alag(), rate() or dur()")
  }
  .conc <- .foceiEcCall(.sc$txt, "-1", -1L)
  .lines <- character(0)
  .add <- function(.nm, .e) {
    .txt <- gsub("rx_lcF_", .conc, .foceiEcSe(.e), fixed = TRUE)
    .lines <<- c(.lines, paste0(.nm, "=", .txt))
    .nm
  }
  .slot <- vapply(
    seq_along(.sc$used),
    function(.p) .add(paste0("rx_lhS", .sc$used[.p], "_"), .sc$sl[[.p]]),
    character(1)
  )
  .d <- list()
  for (.p in seq_along(.sc$used)) {
    .l <- .foceiLinCmtHessDeriv(.sc$sl[[.p]], dirs, startsWith(dirs, "ETA_"))
    .d <- c(.d, lapply(.l, function(.x) list(slot = .p, at = .x$at, e = .x$e)))
  }
  .dNm <- vapply(
    .d,
    function(.x) .add(paste0("rx_lhD", .sc$used[.x$slot], "_", paste(.x$at, collapse = "_"), "_"), .x$e),
    character(1)
  )
  # slot, then the directions (0: none), one column per derivative
  .at <- vapply(.d, function(.x) as.integer(c(.x$slot, .x$at, 0L, 0L)[1:4]), integer(4))
  .R <- Reduce(function(.e, .i) symengine::D(.e, .sc$F), 1:3, .sc$rF, accumulate = TRUE)
  .sg <- lapply(sigTh, function(.t) symengine::S(paste0("THETA_", .t, "_")))
  .rf <- vapply(1:3, function(.k) .add(paste0("rx_lhR", .k, "_"), .R[[.k + 1L]]), character(1))
  .rs <- character(0)
  for (.i in seq_along(.sg)) {
    .r1 <- symengine::D(.R[[2L]], .sg[[.i]])
    .rs <- c(.rs, .add(paste0("rx_lhRs", .i, "_"), .r1))
    .rs <- c(.rs, .add(paste0("rx_lhRfs", .i, "_"), symengine::D(.R[[3L]], .sg[[.i]])))
    for (.j in seq_along(.sg)) {
      .rs <- c(.rs, .add(paste0("rx_lhRss", .i, "_", .j, "_"), symengine::D(.r1, .sg[[.j]])))
    }
  }
  list(
    lines = .lines,
    cols = list(
      slot = .slot,
      d = .dNm,
      r = c(.rf, .rs),
      at = as.integer(.at),
      used = .sc$used,
      ncmt = as.integer(.sc$txt[4L]),
      oral = as.integer(.sc$txt[5L])
    )
  )
}

.foceiLinCmtEventCache <- new.env(parent = emptyenv())

#' Do the installed rxode2 and rxode2lincmt carry the `linCmt()` sensitivities over a reset, replace or multiply?
#'
#' Neither package names the repair (nlmixr2/rxode2#2927: the first order, nlmixr2/rxode2lincmt#66: the second), so
#' one small solve asks for it: a bolus into the central compartment, then nothing, a reset, or a multiply by 0.5.  By
#' linearity both orders are afterwards 0, or half of those without the record.  Once per session.
#' @return logical
#' @noRd
.foceiLinCmtEventsOk <- function() {
  if (is.null(.foceiLinCmtEventCache$ok)) {
    .foceiLinCmtEventCache$ok <- isTRUE(tryCatch(
      suppressMessages(suppressWarnings(.foceiLinCmtEventsProbe())),
      error = function(e) FALSE
    ))
  }
  .foceiLinCmtEventCache$ok
}

#' The solve of `.foceiLinCmtEventsOk()`
#' @return logical (`NA` when a value is missing)
#' @noRd
.foceiLinCmtEventsProbe <- function() {
  .call <- function(w1, w2) {
    sprintf("linCmtB(rx__PTR__, t, 2, 1, 1, %d, %d, 1, cl, v, 0, 0, 0, 0, ka)", w1, w2)
  }
  .m <- rxode2::rxode2(paste(
    c(
      "cl <- 2",
      "v <- 20",
      "ka <- 1",
      paste0("cp <- ", .call(-1L, -1L)),
      paste0("d1 <- ", .call(-2L, 0L)),
      paste0("d2 <- ", .call(-21L, 0L))
    ),
    collapse = "\n"
  ))
  .one <- function(id, evid, amt) {
    data.frame(id = id, time = c(0, 1, 6, 9), evid = c(1, 0, evid, 0), amt = c(100, 0, amt, 0), cmt = 2)
  }
  .ev <- rbind(.one(1, 2, 0), .one(2, 3, 0), .one(3, 6, 0.5))
  .r <- as.data.frame(rxode2::rxSolve(.m, events = .ev, returnType = "data.frame", addDosing = FALSE, cores = 1L))
  .r <- .r[.r$time == 9, c("d1", "d2")]
  .ref <- unlist(.r[1L, ])
  .off <- abs(rbind(unlist(.r[2L, ]), unlist(.r[3L, ]) - 0.5 * .ref))
  all(.ref != 0) && all(.off < 1e-6 * rep(abs(.ref), each = 2L))
}

#' No outer Hessian of a `linCmt()` fit whose data hold a record its installed sensitivities do not follow
#'
#' The Hessian, from one solve or from differences, reads the forward second-order sensitivities.  Without the repair
#' they are silently wrong after a reset, so the fit gets no exact Hessian at all: the optimizer and the covariance
#' step take the routes they have for a refused one.
#' @param ui model UI holding the fit's control
#' @param data the fit's data
#' @return invisibly NULL
#' @noRd
.foceiLinCmtEventPrepare <- function(ui, data) {
  .why <- NULL
  if (.foceiUsesLinCmt(ui) && .foceiOuterWantsHessian(ui) && .foceiLinCmtHasEvents(data) && !.foceiLinCmtEventsOk()) {
    .why <- paste0(
      "the data hold a reset, replace or multiply record, which the linCmt() sensitivities of the installed ",
      "rxode2 and rxode2lincmt do not follow (they need nlmixr2/rxode2#2927 and nlmixr2/rxode2lincmt#66)"
    )
    .foceiDecline(ui, "linCmtHessian", .why, paste0("linCmt() outer Hessian: not used, ", .why), fun = .minfo)
  }
  rxode2::rxAssignControlValue(ui, "linCmtEventWhy", .why)
  invisible(NULL)
}

#' Do the data hold a reset (EVID 3 or 4), replace (5) or multiply (6) record?
#' @param data the fit's data
#' @return logical; `TRUE` when the data cannot be read
#' @noRd
.foceiLinCmtHasEvents <- function(data) {
  .rd <- .foceiEventFrame(data)
  if (is.null(.rd)) {
    return(TRUE)
  }
  .evid <- suppressWarnings(as.numeric(.rd[["EVID"]]))
  # (a classic rxode2 EVID holds the kind in its 10000s: 4 replace, 5 multiply)
  any(.evid %in% 3:6 | (.evid > 100 & (.evid %/% 10000) %% 10 %in% 4:5), na.rm = TRUE)
}
