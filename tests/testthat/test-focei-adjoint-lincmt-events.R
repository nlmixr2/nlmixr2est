# adjointGrad = TRUE on linCmt() models with dosing events: reset, replace, multiply, doses into any compartment,
# several doses at one time, EVID 2 / missing DV / MDV = 1 records and steady state (SS = 1 and 2, without lag) are
# transposed by the costate sweep: no decline.  The reference is the forward gradient of the same model written as
# ODEs.  (rxode2 cannot turn a linCmt() compartment off.)
# compartment numbers
.evCmt <- function(oral) list(depot = 1, central = 1 + oral, p1 = 2 + oral, p2 = 3 + oral)

.evRec <- function(time, evid, amt = 0, cmt = 1, rate = 0, ss = 0, ii = 0, dv = NA, mdv = NA) {
  data.frame(
    TIME = time,
    EVID = evid,
    AMT = amt,
    CMT = cmt,
    RATE = rate,
    SS = ss,
    II = ii,
    DV = dv,
    MDV = if (is.na(mdv)) as.integer(evid != 0) else mdv
  )
}

# one data set: `first` the records at time 0, `ev` the event records at their times; obsFirst: an observation at an
# event's time comes before the event
.evData <- function(oral, ev = NULL, first = NULL, obsFirst = FALSE, obs = c(0.5, 1, 2, 4, 6, 9, 12, 18, 24), n = 6L) {
  set.seed(7)
  .c <- .evCmt(oral)
  if (is.null(first)) {
    first <- .evRec(0, 1, 100, 1)
  }
  do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      .o <- do.call(
        rbind,
        lapply(obs, function(t) {
          .evRec(t, 0, cmt = .c$central, dv = 100 / exp(3.45) * exp(-0.1 * t) * exp(rnorm(1, 0, 0.3)) + 0.2)
        })
      )
      .z <- rbind(first, if (obsFirst) rbind(.o, ev) else rbind(ev, .o))
      .z <- .z[order(.z$TIME), ]
      cbind(ID = i, .z)
    })
  )
}

.evCases <- function(ncmt, oral) {
  .c <- .evCmt(oral)
  .dose <- function(t, cmt = 1, amt = 60, ...) .evRec(t, 1, amt, cmt, ...)
  .r <- list(
    reset = list(ev = rbind(.evRec(6, 3), .dose(12))),
    resetDose = list(ev = .evRec(6, 4, 60, 1)),
    resetDoseObsFirst = list(ev = .evRec(6, 4, 60, 1), obsFirst = TRUE),
    replace = list(ev = .evRec(6, 5, 30, .c$central)),
    replaceObsFirst = list(ev = .evRec(6, 5, 30, .c$central), obsFirst = TRUE),
    multiply = list(ev = .evRec(6, 6, 0.4, .c$central)),
    multiplyObsFirst = list(ev = .evRec(6, 6, 0.4, .c$central), obsFirst = TRUE),
    evid2 = list(ev = .evRec(7, 2)),
    missingDv = list(ev = .evRec(7, 0, cmt = .c$central)),
    mdv1 = list(ev = .evRec(7, 0, cmt = .c$central, dv = 3, mdv = 1)),
    lastDose = list(ev = .dose(24)),
    lastDoseObsFirst = list(ev = .dose(24), obsFirst = TRUE),
    ssBolus = list(first = .evRec(0, 1, 100, 1, ss = 1, ii = 12)),
    ssInf = list(first = .evRec(0, 1, 100, .c$central, rate = 25, ss = 1, ii = 12)),
    ssConst = list(first = .evRec(0, 1, 0, .c$central, rate = 5, ss = 1, ii = 0)),
    ss2Bolus = list(ev = .evRec(6, 1, 40, 1, ss = 2, ii = 12)),
    ss2Inf = list(ev = .evRec(6, 1, 40, .c$central, rate = 20, ss = 2, ii = 12)),
    ssLater = list(ev = .evRec(9, 1, 40, 1, ss = 1, ii = 12)),
    multiplyDose = list(ev = rbind(.evRec(6, 6, 0.4, .c$central), .dose(6, .c$central))),
    doseMultiply = list(ev = rbind(.dose(6, .c$central), .evRec(6, 6, 0.4, .c$central))),
    replaceDose = list(ev = rbind(.evRec(6, 5, 30, .c$central), .dose(6, .c$central))),
    multiplyTwice = list(ev = rbind(.evRec(6, 6, 0.4, .c$central), .evRec(6, 6, 1.5, .c$central))),
    # an event at the time of an added steady state
    resetSs2 = list(ev = rbind(.evRec(6, 3), .evRec(6, 1, 40, 1, ss = 2, ii = 12))),
    evid4Ss2 = list(ev = rbind(.evRec(6, 4, 60, 1), .evRec(6, 1, 40, 1, ss = 2, ii = 12))),
    replaceSs2 = list(ev = rbind(.evRec(6, 5, 30, .c$central), .evRec(6, 1, 40, 1, ss = 2, ii = 12))),
    multiplySs2 = list(ev = rbind(.evRec(6, 6, 0.4, .c$central), .evRec(6, 1, 40, 1, ss = 2, ii = 12))),
    ssThenDose = list(first = rbind(.evRec(0, 1, 100, 1, ss = 1, ii = 12), .dose(0, .c$central)))
  )
  if (oral) {
    .r$centralDose <- list(ev = .dose(6, .c$central))
    .r$twoCmts <- list(ev = rbind(.dose(6, 1), .dose(6, .c$central, 30)))
    .r$replaceDepot <- list(ev = .evRec(3, 5, 30, 1))
    .r$multiplyDepot <- list(ev = .evRec(3, 6, 0.3, 1))
  }
  if (ncmt >= 2) {
    .r$peripheral <- list(ev = .dose(6, .c$p1))
    .r$peripheralFirst <- list(first = .dose(0, .c$p1, 100))
    .r$twoCmtsPer <- list(ev = rbind(.dose(6, 1), .dose(6, .c$p1, 30)))
    .r$multiplyPer <- list(ev = .evRec(6, 6, 0.4, .c$p1))
    .r$replacePerDose <- list(ev = rbind(.evRec(6, 5, 30, .c$p1), .dose(6, .c$central)))
  }
  if (ncmt >= 3) {
    .r$threeCmts <- list(ev = rbind(.dose(6, .c$central), .dose(6, .c$p1, 30), .dose(6, .c$p2, 20)))
  }
  .r
}

.evFit <- function(...) .lcAdjFit(..., shift = 0.01)

# the forward linCmtB() sensitivities, which the inner problem uses, do not follow a replace or multiply record, so the
# etas of these fits differ from the ODE model's: both gradients are taken at the ODE model's etas
.evFwdWrong <- "replace|multiply"

test_that("adjointGrad serves dosing events of linCmt() models with the ODE model's forward gradient", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  for (.s in list(c(1, 0, 1), c(1, 1, 2), c(2, 0, 2), c(2, 1, 1), c(3, 0, 1), c(3, 1, 2))) {
    .m <- .dpModel(.s[1], .s[2], character(0))
    .mo <- .dpModel(.s[1], .s[2], character(0), ode = TRUE)
    .cs <- .evCases(.s[1], .s[2])
    for (.n in names(.cs)) {
      .d <- do.call(.evData, c(list(oral = .s[2]), .cs[[.n]]))
      .eta <- if (grepl(.evFwdWrong, .n, ignore.case = TRUE)) .evFit(.mo, .d, FALSE)$eta
      .a <- .evFit(.m, .d, TRUE, .s[3], eta = .eta)
      .l <- paste(.n, "ncmt", .s[1], "oral", .s[2])
      expect_gt(.a$n, 0L, label = .l)
      expect_false(.a$declined, label = .l)
      .f <- .evFit(.mo, .d, FALSE, .s[3], eta = .eta)
      expect_lt(.lcAdjRel(.a, .f), 1e-8, label = .l)
    }
  }
})

test_that("adjointGrad with dosing events of linCmt() models agrees with central differences", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  .m <- .dpModel(2, 1, character(0))
  .mo <- .dpModel(2, 1, character(0), ode = TRUE)
  .cs <- .evCases(2, 1)
  for (.n in c("reset", "peripheral", "twoCmts", "ssThenDose", "ssBolus", "ss2Inf")) {
    .d <- do.call(.evData, c(list(oral = 1), .cs[[.n]]))
    .f <- .evFit(.mo, .d, FALSE, fd = TRUE)
    .a <- .evFit(.m, .d, TRUE)
    expect_lt(max(abs(.a$g - .f$fd) / (abs(.f$fd) + 1)), 1e-5, label = .n)
  }
})
