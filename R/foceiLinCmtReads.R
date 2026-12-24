# What the installed rxode2 / rxode2lincmt's second-order linCmt() reads can follow.  Where they cannot, the reads
# give a number that is silently wrong, so the fit keeps the finite-difference inner Hessian.

.foceiLinCmtReadsCache <- new.env(parent = emptyenv())

#' Run a probe of the installed packages once per session
#' @param name cache entry
#' @param probe function without arguments; an error or `NA` counts as "no"
#' @return logical
#' @noRd
.foceiLinCmtProbeOnce <- function(name, probe) {
  if (is.null(.foceiLinCmtReadsCache[[name]])) {
    .foceiLinCmtReadsCache[[name]] <- isTRUE(tryCatch(
      suppressMessages(suppressWarnings(probe())),
      error = function(e) FALSE
    ))
  }
  .foceiLinCmtReadsCache[[name]]
}

#' Do the installed rxode2 and rxode2lincmt carry the `linCmt()` sensitivities over a reset, replace or multiply?
#'
#' Neither package names the repair (nlmixr2/rxode2#2927: the first order, nlmixr2/rxode2lincmt#58: the second), so
#' one small solve asks for it: a bolus into the central compartment, then nothing, a reset, or a multiply by 0.5.  By
#' linearity both orders are afterwards 0, or half of those without the record.  Once per session.
#' @return logical
#' @noRd
.foceiLinCmtEventsOk <- function() .foceiLinCmtProbeOnce("events", .foceiLinCmtEventsProbe)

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

#' Does the installed rxode2lincmt's eta carry keep the rate of the interval that an infusion's stop ends?
#'
#' Without nlmixr2/rxode2lincmt#53 the model's own pass over a record overwrites that rate, and the carry of a
#' parameter that changes within a subject is then wrong from there on.  `rxSolve()` does not take that path, so the
#' package's own carry simulator is asked: one infusion, the clearance changing after its stop, read in the solve's
#' pass (only reported with the repair) and after it.  Once per session.
#' @return logical
#' @noRd
.foceiLinCmtInfusionCarryOk <- function() .foceiLinCmtProbeOnce("infusion", .foceiLinCmtInfusionCarryProbe)

#' The simulation of `.foceiLinCmtInfusionCarryOk()`
#' @return logical
#' @noRd
.foceiLinCmtInfusionCarryProbe <- function() {
  .sim <- get(".linCmtEtaCarrySim", envir = asNamespace("rxode2lincmt"))
  # one direction, on the clearance (slot 0 of 7; 16 directions per entry)
  .g <- c(1, numeric(7L * 16L - 1L))
  .lay <- list(G = .g, GG = numeric(7L * 256L), F = numeric(4L * 16L), FF = numeric(4L * 256L))
  # infusion start, observation, stop, observation
  .theta <- cbind(c(2, 2, 2, 3), 20, 0, 0, 0, 0, 0)
  .r <- .sim(c(0, 1, 2, 4), c(0L, -1L, 0L, -1L), numeric(4), c(25, 0, -25, 0), .theta, 1L, 0L, 1L, list(.lay))
  .in <- .r$inSolve$C1[, 1L]
  .after <- .r$passes[[1L]]$C1[, 1L]
  length(.in) == 4L && all(is.finite(.in)) && .in[4L] != 0 && all(abs(.in - .after) <= 1e-8 * max(abs(.after)))
}

#' Do the data hold a reset (EVID 3 or 4), replace (5), multiply (6) or compartment turn-off record?
#' @param data the fit's data
#' @return logical; `TRUE` when the data cannot be read
#' @noRd
.foceiLinCmtHasEvents <- function(data) {
  .rd <- .foceiEventFrame(data)
  if (is.null(.rd)) {
    return(TRUE)
  }
  .evid <- suppressWarnings(as.numeric(.rd[["EVID"]]))
  .classic <- .foceiClassicEvid(.evid)
  any(.evid %in% 3:6 | .classic$kind %in% 4:5, na.rm = TRUE) || .foceiHasCmtOff(.rd[["CMT"]], .classic)
}

#' Do the data hold an infusion?
#' @param data the fit's data
#' @return logical; `TRUE` when the data cannot be read
#' @noRd
.foceiLinCmtHasInfusion <- function(data) {
  .rd <- .foceiEventFrame(data)
  if (is.null(.rd)) {
    return(TRUE)
  }
  .evid <- suppressWarnings(as.numeric(.rd[["EVID"]]))
  # (classic EVIDs: replace (4) and multiply (5) are no infusions; a steady-state constant one (40) has its rate in AMT)
  .classic <- .foceiClassicEvid(.evid)
  any(
    unlist(lapply(
      .rd[intersect(c("RATE", "DUR"), names(.rd))],
      function(.x) suppressWarnings(as.numeric(as.character(.x))) != 0
    )),
    na.rm = TRUE
  ) ||
    any(.classic$kind %in% c(1, 2, 6:9) | .classic$flag == 40, na.rm = TRUE)
}

#' Does an eta enter a modeled lag time?
#'
#' Follows the assignments of the model block; a condition that reads an eta counts for what it assigns.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtEtaLag <- function(ui) {
  .dep <- as.character(ui$iniDf$name[!is.na(ui$iniDf$neta1)])
  .found <- FALSE
  .walk <- function(e, cond) {
    if (!is.call(e)) {
      return(invisible(NULL))
    }
    if (deparse1(e[[1L]]) %in% c("<-", "=", "~")) {
      if (cond || any(all.vars(e[[3L]]) %in% .dep)) {
        if (is.call(e[[2L]]) && deparse1(e[[2L]][[1L]]) %in% c("alag", "lag")) {
          .found <<- TRUE
        } else {
          .dep <<- union(.dep, all.vars(e[[2L]]))
        }
      }
    } else if (identical(e[[1L]], quote(`if`))) {
      .cond <- cond || any(all.vars(e[[2L]]) %in% .dep)
      lapply(as.list(e)[-(1:2)], .walk, cond = .cond)
    } else {
      lapply(as.list(e)[-1L], .walk, cond = cond)
    }
    invisible(NULL)
  }
  lapply(ui$lstExpr, .walk, cond = FALSE)
  .found
}

#' Why the second-order `linCmt()` reads of the installed packages cannot serve this fit
#' @param ui rxode2 ui
#' @param data the fit's data
#' @return the reason, or `NULL`
#' @noRd
.foceiLinCmtReadsWhy <- function(ui, data) {
  if (!.foceiUsesLinCmt(ui)) {
    NULL
  } else if (.foceiLinCmtEtaLag(ui)) {
    "a lag time of a linCmt() model that depends on an eta"
  } else if (.foceiLinCmtHasEvents(data) && !.foceiLinCmtEventsOk()) {
    paste0(
      "the data hold a reset, replace, multiply or compartment-off record, which the linCmt() sensitivities ",
      "of the installed rxode2 and rxode2lincmt do not follow ",
      "(they need nlmixr2/rxode2#2927 and nlmixr2/rxode2lincmt#58)"
    )
  } else if (.foceiLinCmtHasInfusion(data) && .laplaceCovVaries(ui, data) && !.foceiLinCmtInfusionCarryOk()) {
    paste0(
      "an infusion with a linCmt() covariate that changes within a subject, which the sensitivities of the ",
      "installed rxode2lincmt do not follow (they need nlmixr2/rxode2lincmt#53)"
    )
  }
}
