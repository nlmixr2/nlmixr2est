# Data-dependent confirmation for the linCmt() sensitivity carry, the
# eligibility row layout, the fit-time data checks the jump channels need,
# and the UI-facing entry point.  "Time-varying" is a data property: with no data a
# covariate in ui$allCovs is only a CANDIDATE (varying = NA); with data,
# actual within-subject variation is confirmed (TRUE/FALSE).  The symbolic
# detection itself lives in foceiLinCmtCarryEligible.R.

#' Does a covariate vary within any subject in the data?
#'
#' @return `NA` when the data has no usable ID/covariate column, otherwise
#'   `TRUE`/`FALSE`
#' @noRd
.rxFoceiCarryCovVaries <- function(data, cov) {
  .n <- names(data)
  .idCol <- .n[tolower(.n) == "id"]
  if (length(.idCol) != 1L || !(cov %in% .n)) {
    return(NA)
  }
  any(vapply(
    split(data[[cov]], data[[.idCol]]),
    function(v) {
      v <- v[!is.na(v)]
      length(unique(v)) > 1L
    },
    logical(1)
  ))
}

#' NA without data, else whether any of the covariates varies within a subject
#' @noRd
.rxFoceiCarryVarying <- function(covs, data) {
  if (is.null(data)) {
    return(NA)
  }
  .v <- vapply(covs, function(cv) .rxFoceiCarryCovVaries(data, cv), logical(1))
  if (all(is.na(.v))) NA else isTRUE(any(.v, na.rm = TRUE))
}

#' Empty carry-eligibility result (fixed column layout)
#' @noRd
.rxFoceiCarryEmpty <- function() {
  data.frame(
    slot = integer(0),
    slotName = character(0),
    eta = character(0),
    etaName = character(0),
    covs = character(0),
    shape = character(0),
    formula = character(0),
    dEtaFormula = character(0),
    varying = logical(0),
    fD = character(0),
    fCov = logical(0),
    fCmt = character(0),
    lagD = character(0),
    lagCmt = character(0),
    stringsAsFactors = FALSE
  )
}

#' Carry-eligible pairs straight from a model UI (test/entry convenience)
#'
#' @param ui rxode2 UI model
#' @inheritParams .rxFoceiLinCmtCarryEligible
#' @return see `.rxFoceiLinCmtCarryEligible`
#' @noRd
.foceiLinCmtCarryPairs <- function(ui, data = NULL, interpolation = c("locf", "nocb", "midpoint", "linear")) {
  .ui <- rxode2::assertRxUi(ui)
  # cheap UI-level exits before ui$foceiEtaS builds a full symengine
  # environment (~0.25 s per call): no linCmt() or no covariate means no
  # pair can exist, and the empty result is identical
  if (rxode2::.rxLinNcmt(.ui)["numLin"] <= 0L) {
    return(.rxFoceiCarryEmpty())
  }
  if (length(.ui$allCovs) == 0L) {
    return(.rxFoceiCarryEmpty())
  }
  interpolation <- match.arg(interpolation)
  # the data-independent candidate result is a pure function of the model
  # digest; skip the foceiEtaS symengine build on a repeat fit of the same
  # model.  Data-dependent checks never reach this memo (data = NULL only).
  .key <- if (
    is.null(data) &&
      !identical(Sys.getenv("NLMIXR2EST_CARRY_MEMO"), "off")
  ) {
    tryCatch(rxUiGet.foceiModelDigest(list(.ui)), error = function(e) NULL)
  }
  .cached <- .foceiLinCmtCarryMemoGet(.key)
  if (!is.null(.cached)) {
    return(.cached)
  }
  .s <- .ui$foceiEtaS
  .etaVars <- paste0("ETA_", seq_len(.s$..maxEta), "_")
  .ret <- .rxFoceiLinCmtCarryEligible(
    list(.ui),
    .s,
    .etaVars,
    data = data,
    interpolation = interpolation
  )
  # the final shape rides with the result so consumers (the fit-time
  # jump-data check) never rebuild the symengine environment for it
  attr(.ret, "oral0") <- tryCatch(
    .rxFoceiLinCmtCarryShape(.s)$oral0,
    error = function(e) NULL
  )
  # whether the build can carry this parameterization at all
  attr(.ret, "modelOk") <- tryCatch(
    .rxFoceiLinCmtCarryModelOk(.s),
    error = function(e) FALSE
  )
  .foceiLinCmtCarryMemoPut(.key, .ret)
  .ret
}

#' One eligibility data.frame row (rxFromSE() is substitute()-based: it
#' deparses a non-character argument's EXPRESSION, so it must always be
#' handed the repr STRING; render=FALSE keeps the raw repr for callers that
#' render later themselves)
#' @noRd
.rxFoceiCarryPairRow <- function(eta, etaName, slot, jump, mods, why, varying, render) {
  .txt <- function(x) .rxFoceiCarryTxt(x, render)
  data.frame(
    slot = if (is.null(slot)) NA_integer_ else slot$k,
    slotName = if (is.null(slot)) NA_character_ else .rxFoceiLinCmtCarrySlotNames[slot$k],
    eta = eta,
    etaName = etaName,
    covs = paste(why, collapse = ","),
    shape = if (is.null(slot)) NA_character_ else slot$shape,
    formula = if (is.null(slot)) NA_character_ else .txt(paste(slot$expr)),
    dEtaFormula = if (is.null(slot)) NA_character_ else .txt(paste(slot$g)),
    varying = varying,
    fD = .txt(jump$fD),
    fCov = isTRUE(jump$fCov),
    fCmt = if (is.null(jump$fD)) NA_character_ else mods$f$cmt,
    lagD = .txt(jump$lagD),
    lagCmt = if (is.null(jump$lagD)) NA_character_ else mods$lag$cmt,
    stringsAsFactors = FALSE
  )
}

#' Expected data CMT values for a linCmt() compartment name
#' @noRd
.rxFoceiCarryCmtValues <- function(cmt, oral0) {
  if (identical(cmt, "depot")) {
    return(list(num = 1L, chr = "depot"))
  }
  if (identical(cmt, "central")) {
    return(list(num = oral0 + 1L, chr = "central"))
  }
  list(num = NA_integer_, chr = cmt)
}

#' Do every dose's CMT values point at the modified compartment?
#' @noRd
.rxFoceiCarryDoseCmtOk <- function(dose, cmt, oral0) {
  if (!("CMT" %in% names(dose))) {
    return(TRUE)
  }
  .v <- dose[["CMT"]]
  .ok <- .rxFoceiCarryCmtValues(cmt, oral0)
  if (is.numeric(.v)) {
    return(all(.v == .ok$num))
  }
  all(as.character(.v) == .ok$chr)
}

#' Does the regimen contain an infusion (RATE/DUR)?
#' @noRd
.rxFoceiCarryHasInfusion <- function(dose) any(dose$RATE != 0)

#' Event data with upper-case names and every dose record in the same columns
#'
#' The one reader of what kind of dose a record is.  A classic event id (> 100) is written as the columns it stands
#' for (`.foceiClassicEvid()`): rxode2 does not read its `RATE`, `DUR`, `SS` and `CMT`.  An id that is neither a dose
#' nor a replace / multiply record becomes `EVID` 7.
#' @param data event data.frame
#' @return data.frame with numeric `EVID`, `AMT`, `SS` and `RATE` (the duration where there is no rate; 1 for a classic
#'   infusion, -1 / -2 for one with a modeled rate / duration) and `KIND`: `"bolus"`, `"infDur"` (a duration in the
#'   data), `"infFixed"` (a rate in the data), `"infModelRate"` or `"infModelDur"`; `NULL` when `data` cannot be read
#' @noRd
.rxFoceiCarryPlainEvid <- function(data) {
  .d <- .foceiEventFrame(data)
  if (is.null(.d)) {
    return(NULL)
  }
  .num <- function(n) {
    .v <- if (n %in% names(.d)) suppressWarnings(as.numeric(as.character(.d[[n]]))) else rep(0, nrow(.d))
    .v[is.na(.v)] <- 0
    .v
  }
  .e <- if ("EVID" %in% names(.d)) .num("EVID") else as.numeric(.num("AMT") != 0)
  .rate <- .num("RATE")
  .dur <- .num("DUR")
  .ss <- .num("SS")
  .id <- .foceiClassicEvid(.e)
  .cl <- which(.id$cls)
  if (length(.cl) > 0L) {
    .how <- .id$kind[.cl]
    .flag <- .id$flag[.cl]
    .cmt <- if ("CMT" %in% names(.d)) as.character(.d$CMT) else rep("1", nrow(.d))
    .cmt[.cl] <- as.character(.id$cmt[.cl])
    .d$CMT <- utils::type.convert(.cmt, as.is = TRUE)
    # 9 and 7 start and stop a modeled rate, 8 and 6 a modeled duration; 40 is a constant infusion
    .rate[.cl] <- ifelse(.how == 1 | (.how == 0 & .flag == 40), 1, -(.how %in% c(7, 9)) - 2 * (.how %in% c(6, 8)))
    .dur[.cl] <- as.numeric(.how == 2)
    .code <- match(.flag, c(1, 9, 10, 40, 19, 20))
    .ss[.cl] <- ifelse(.id$ss3[.cl], 3, c(0, 1, 1, 1, 2, 2)[.code])
    # the others change, stop or skip a dose; no code is read as "nothing there"
    .e[.cl] <- ifelse(.how == 4, 5, ifelse(.how == 5, 6, ifelse(is.na(.code), 7, 1)))
    .ss[is.na(.ss)] <- 0
  }
  .d$EVID <- .e
  .d$AMT <- .num("AMT")
  .d$RATE <- ifelse(.rate == 0, .dur, .rate)
  .d$SS <- .ss
  .d$KIND <- ifelse(.dur > 0, "infDur", "bolus")
  .d$KIND[.rate > 0] <- "infFixed"
  .d$KIND[.rate < 0] <- ifelse(.rate[.rate < 0] == -2, "infModelDur", "infModelRate")
  .d
}

#' Dose rows (EVID 1/4) of an event data.frame, or NULL when there are none
#' @noRd
.rxFoceiCarryDoseRows <- function(data) {
  .d <- .rxFoceiCarryPlainEvid(data)
  .dose <- .d[.d$EVID %in% c(1, 4), , drop = FALSE]
  if (nrow(.dose) == 0L) {
    return(NULL)
  }
  .dose
}

#' Does an alag() pair meet the data's added steady states?
#'
#' Without the carry the lag has no derivative at an ss = 2 record and the fit
#' stops, so the approximate carry of an older rxode2lincmt or rxode2 is kept.
#' @param constCovs covariates constant within every subject of the data
#' @noRd
.rxFoceiCarryLagSs2 <- function(pairs, data, constCovs = NULL) {
  .lag <- pairs[!is.na(pairs$lagD), , drop = FALSE]
  nrow(.lag) > 0L && !all(.rxFoceiLinCmtCarryConstPairs(.lag, constCovs)) && .rxFoceiLinCmtHasSs2(data)
}

#' Fit-time data check for jump pairs: every dose must enter the modified
#' compartment, and a lag pair or a covariate-driven F pair needs a
#' bolus-only regimen.  Returns NULL when fine, else a short reason.
#' @noRd
.rxFoceiCarryJumpDataProblem <- function(pairs, data, oral0) {
  .jump <- pairs[!is.na(pairs$fD) | !is.na(pairs$lagD), , drop = FALSE]
  if (nrow(.jump) == 0L) {
    return(NULL)
  }
  .dose <- .rxFoceiCarryDoseRows(data)
  if (is.null(.dose)) {
    return(NULL)
  }
  .cmts <- unique(c(.jump$fCmt, .jump$lagCmt))
  .cmts <- .cmts[!is.na(.cmts)]
  if (length(.cmts) > 1L) {
    return("f() and alag() on different compartments")
  }
  if (!.rxFoceiCarryDoseCmtOk(.dose, .cmts, oral0)) {
    return("doses outside the f()/alag() compartment")
  }
  .needBolus <- any(!is.na(.jump$lagD)) || any(isTRUE(.jump$fCov))
  if (.needBolus && .rxFoceiCarryHasInfusion(.dose)) {
    return("infusions with alag()/covariate f()")
  }
  NULL
}
