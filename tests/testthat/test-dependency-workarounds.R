# Work-arounds for rxode2 features newer than the oldest rxode2 nlmixr2est
# supports (DESCRIPTION).  Off CRAN, each block warns once the installed rxode2
# is a release that has its feature, and names what to remove then; before
# that it is quiet.  A new work-around adds a block here, and a row to
# .depBlocks so the files it touches are checked against what it names.

# The warning a work-around's block gives for the installed version of `pkg`,
# or NULL unless the block's probe found the feature (`present`) and that
# version is a release after `dev` (the development version that added the
# feature, or the last one without it).  A development build (x.y.z.9000 and
# later) is never a release, and a release without the feature still needs
# the work-around.  `raise` adds the DESCRIPTION minimum to raise.
.depWorkaroundWarning <- function(installed, dev, remove, present, pkg = "rxode2", raise = TRUE) {
  if (!isTRUE(present) || !.depIsRelease(installed) || installed <= dev) {
    return(NULL)
  }
  paste0(
    pkg,
    " ",
    installed,
    " is a release after ",
    dev,
    ", so this work-around can go: ",
    remove,
    if (raise) paste0("; and raise DESCRIPTION to ", pkg, " (>= ", installed, ")")
  )
}

# A release rather than a development version (a fourth component of 9000 or
# more)
.depIsRelease <- function(version) {
  .p <- unlist(numeric_version(version))
  length(.p) < 4L || .p[[4L]] < 9000L
}

# Does the file use any of `symbols`?
.depFileUses <- function(file, symbols) {
  .l <- readLines(file, warn = FALSE)
  any(vapply(symbols, .depLinesUse, logical(1), lines = .l))
}

.depLinesUse <- function(symbol, lines) {
  any(grepl(symbol, lines, fixed = TRUE))
}

# The files under R/ and src/ (when the source tree is there) and
# tests/testthat that use any of `symbols`, other than this file
.depFilesUsing <- function(symbols) {
  .root <- testthat::test_path("..", "..")
  .dirs <- c(file.path(.root, c("R", "src")), testthat::test_path())
  .f <- unlist(lapply(
    .dirs[dir.exists(.dirs)],
    list.files,
    pattern = "\\.(R|c|cpp|h|hpp)$",
    full.names = TRUE
  ))
  .f <- .f[basename(.f) != "test-dependency-workarounds.R"]
  basename(.f[vapply(.f, .depFileUses, logical(1), symbols = symbols)])
}

# stand-ins for the version and probe mocks
.depVersion519 <- function() numeric_version("5.1.9")
.depVersionDev <- function() numeric_version("5.1.9.9000")
.depTrue <- function() TRUE
.depLincmtVersion011 <- function() numeric_version("0.1.1")
.depLincmtVersion010 <- function() numeric_version("0.1.0")
.depFalse <- function() FALSE

.depIntervalCovsRemove <- paste(
  "the linCmt() carry's end-record fallback for an rxode2 without interval covariates",
  "(rxode2 PR 1517): remove R/foceiLinCmtCarryInterval.R and its calls in",
  ".rxFoceiLinCmtCarryMidCovs() and .rxFoceiLinCmtCarryCovInterval()",
  "(R/foceiLinCmtCarryCompose.R), .carryTwinInterps() (helper-lincmt-carry.R), the",
  "probe's skips in test-focei-lincmt-carry-fit.R, test-focei-lincmt-carry-iov.R",
  "and test-focei-lincmt-carry-fit-fallback.R",
  "and its check in test-focei-lincmt-carry-emit.R, and this block"
)

# The interval-covariate block's warning for the installed rxode2
.depIntervalCovsWarning <- function() {
  .depWorkaroundWarning(
    .rxode2Version(),
    "5.1.8.9000",
    .depIntervalCovsRemove,
    present = .rxFoceiLinCmtIntervalCovs()
  )
}

# Each block: what its warning names to remove, the symbols of its probe,
# skips and fallbacks, and a file the scan must find (anchor), so a scan run
# from the wrong root fails instead of passing on what little it saw
.depBlocks <- list(
  intervalCovs = list(
    remove = .depIntervalCovsRemove,
    anchor = "foceiLinCmtCarryInterval.R",
    symbols = c(
      ".rxFoceiLinCmtIntervalCovs",
      ".rxFoceiLinCmtIntervalProbe",
      ".carryIntervalEnv",
      ".carryTwinInterps"
    )
  )
)

test_that("the work-around warning is given only for a release with the feature", {
  expect_null(.depWorkaroundWarning(numeric_version("5.1.8"), "5.1.8.9000", "x", present = TRUE))
  expect_null(.depWorkaroundWarning(numeric_version("5.1.8.9000"), "5.1.8.9000", "x", present = TRUE))
  # a development build after the development version is not a release
  expect_null(.depWorkaroundWarning(numeric_version("5.1.8.9001"), "5.1.8.9000", "x", present = TRUE))
  expect_null(.depWorkaroundWarning(numeric_version("5.1.9.9000"), "5.1.8.9000", "x", present = TRUE))
  # a release without the feature still needs the work-around
  expect_null(.depWorkaroundWarning(numeric_version("5.1.9"), "5.1.8.9000", "x", present = FALSE))
  expect_null(.depWorkaroundWarning(numeric_version("5.1.9"), "5.1.8.9000", "x", present = NA))
  expect_match(
    .depWorkaroundWarning(numeric_version("5.1.9"), "5.1.8.9000", "x", present = TRUE),
    "rxode2 5.1.9 is a release after 5.1.8.9000.*x; and raise DESCRIPTION to rxode2 \\(>= 5.1.9\\)"
  )
  expect_true(.depIsRelease("5.1.9"))
  expect_true(.depIsRelease("6.0.0.1"))
  expect_false(.depIsRelease("5.1.8.9000"))
})

test_that("interval-covariate work-around: warns only for a release with interval covariates", {
  local_mocked_bindings(.rxode2Version = .depVersion519, .rxFoceiLinCmtIntervalCovs = .depFalse)
  expect_null(.depIntervalCovsWarning())
  local_mocked_bindings(.rxFoceiLinCmtIntervalCovs = .depTrue)
  expect_match(.depIntervalCovsWarning(), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depIntervalCovsWarning())
})

.depResetRemove <- paste(
  "the linCmt() carry's reset twins wait for an rxode2lincmt that restarts the",
  "carried sensitivities at a reset (rxode2lincmt PR 4): if this one does, remove",
  ".carrySkipReset() and its probe, .carryResetRestarts(), .carryResetEnv and",
  ".carryResetProbe() (helper-lincmt-carry.R), its calls in",
  "test-focei-lincmt-carry-fit.R, and this block"
)

# Was `pkg` installed from CRAN?  rxode2lincmt's development builds carry no
# .9000 suffix, so its version alone cannot tell a release.
.depFromCran <- function(pkg) {
  identical(utils::packageDescription(pkg)$Repository, "CRAN")
}

# The reset block's warning for the installed rxode2lincmt: only a CRAN
# release after 0.1.0, the last one without the restart
.depResetWarning <- function(present = .carryResetRestarts(), cran = .depFromCran("rxode2lincmt")) {
  if (!isTRUE(cran)) {
    return(NULL)
  }
  .depWorkaroundWarning(
    .rxode2lincmtVersion(),
    "0.1.0",
    .depResetRemove,
    present = present,
    pkg = "rxode2lincmt",
    raise = FALSE
  )
}

.depBlocks$reset <- list(
  remove = .depResetRemove,
  anchor = "helper-lincmt-carry.R",
  symbols = c(".carrySkipReset", ".carryResetRestarts", ".carryResetEnv", ".carryResetProbe")
)

test_that("the work-around warning names the package, and the minimum only when asked", {
  expect_match(
    .depWorkaroundWarning(numeric_version("0.1.2"), "0.1.1", "x", present = TRUE, pkg = "rxode2lincmt", raise = FALSE),
    "^rxode2lincmt 0.1.2 is a release after 0.1.1, so this work-around can go: x$"
  )
})

test_that("rxode2lincmt reset work-around: warns only for a CRAN release that restarts the carry", {
  local_mocked_bindings(.rxode2lincmtVersion = .depLincmtVersion011)
  expect_null(.depResetWarning(present = FALSE, cran = TRUE))
  expect_match(
    .depResetWarning(present = TRUE, cran = TRUE),
    "rxode2lincmt 0.1.1 is a release after 0.1.0",
    fixed = TRUE
  )
  # a development build of the same version
  expect_null(.depResetWarning(present = TRUE, cran = FALSE))
  local_mocked_bindings(.rxode2lincmtVersion = .depLincmtVersion010)
  expect_null(.depResetWarning(present = TRUE, cran = TRUE))
})

test_that("rxode2lincmt reset work-around: the carry's reset twins", {
  skip_on_cran()
  .w <- .depResetWarning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

test_that("interval-covariate work-around: the linCmt() carry's end-record fallback", {
  skip_on_cran()
  .w <- .depIntervalCovsWarning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depCarryCapRemove <- paste(
  "the linCmt() carry's 8-column fallback for an rxode2 without",
  "linCmtCarryMaxPairs() (its RX_LINCMT_CARRY_MAXPAIRS of 32): have",
  ".rxFoceiLinCmtCarryMaxPairs() (R/foceiLinCmtCarryGates.R) call",
  "rxode2::linCmtCarryMaxPairs(), drop the skip_if() on",
  ".rxFoceiLinCmtCarryMaxPairs() < 10L in test-focei-lincmt-carry-iov.R's",
  "nine-pair test, and remove this block, the probe test after it and the",
  ".carryCapError() and .carryCap0() it uses (helper-lincmt-carry.R)"
)

# Does the installed rxode2 have linCmtCarryMaxPairs()?
.depCarryCapPresent <- function() {
  exists("linCmtCarryMaxPairs", envir = asNamespace("rxode2"), inherits = FALSE)
}

# The carry-cap block's warning for the installed rxode2
.depCarryCapWarning <- function(present = .depCarryCapPresent()) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depCarryCapRemove, present = present)
}

.depBlocks$carryCap <- list(
  remove = .depCarryCapRemove,
  anchor = "foceiLinCmtCarryGates.R",
  symbols = c('exists("linCmtCarryMaxPairs"', ".rxFoceiLinCmtCarryMaxPairs() < 10L", ".carryCapError", ".carryCap0")
)

test_that("carry-cap work-around: 8 carry columns without linCmtCarryMaxPairs()", {
  if (.depCarryCapPresent()) {
    expect_identical(.rxFoceiLinCmtCarryMaxPairs(), get("linCmtCarryMaxPairs", envir = asNamespace("rxode2"))())
  } else {
    expect_identical(.rxFoceiLinCmtCarryMaxPairs(), 8L)
  }
})

test_that("carry-cap work-around: warns only for a release with linCmtCarryMaxPairs()", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depCarryCapWarning(present = FALSE))
  expect_match(.depCarryCapWarning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depCarryCapWarning(present = TRUE))
})

test_that("carry-cap work-around: the linCmt() carry's 8-column fallback", {
  skip_on_cran()
  .w <- .depCarryCapWarning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

test_that("the carry-cap probe gives 8 when rxode2's count fails or is no count", {
  skip_if_not(exists("linCmtCarryMaxPairs", envir = asNamespace("rxode2"), inherits = FALSE))
  local_mocked_bindings(linCmtCarryMaxPairs = .carryCapError, .package = "rxode2")
  expect_identical(.rxFoceiLinCmtCarryMaxPairs(), 8L)
  local_mocked_bindings(linCmtCarryMaxPairs = .carryCap0, .package = "rxode2")
  expect_identical(.rxFoceiLinCmtCarryMaxPairs(), 8L)
  local_mocked_bindings(linCmtCarryMaxPairs = .carryCap32, .package = "rxode2")
  expect_identical(.rxFoceiLinCmtCarryMaxPairs(), 32L)
})

.depSlot104Remove <- paste(
  "rxode2's setIndNewind() (slot 104): remove nmSetIndNewind from src/rxode2Optional.h",
  "and its row of rxode2OptionalSlots in src/inner.cpp, the NULL check in lhsWalkRecord()",
  "(src/inner.h, which then calls setIndNewind()) and in tablePool.cpp's record walk,",
  "the skip in test-lhs-walk-newind.R,",
  "and this block; if no entry is left, also the rest of the rxode2Optional machinery:",
  "src/rxode2Optional.h (and its entry in src/Makevars.in HEADERS), iniRxode2Optional() and rxode2Optional() in src/inner.cpp,",
  "their registration in src/init.c, .rxode2Optional() in R/zzz.R (and its uses in",
  "R/tablePool.R, R/foceiHessianSweep.R, R/foceiAdjoint.R and test-table-pool.R, test-focei-adjoint-check.R, test-focei-adjoint-blocks.R,",
  "test-agq-adjoint-ll.R, test-focei-adjoint-check-seeds.R, test-laplace-adjoint.R, test-agq-adjoint.R, test-focei-adjoint-refusal.R,",
  "test-odeswap-peer-solvable.R) and its tests in test-lhs-walk-newind.R"
)

# The slot-104 block's warning for the installed rxode2
.depSlot104Warning <- function(present = .rxode2Optional()[["setIndNewind"]]) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot104Remove, present = present)
}

.depBlocks$slot104 <- list(
  remove = .depSlot104Remove,
  anchor = "zzz.R",
  symbols = c("nmSetIndNewind", "rxode2Optional")
)

test_that("slot-104 work-around: warns only for a release with setIndNewind()", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot104Warning(present = FALSE))
  expect_match(.depSlot104Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot104Warning(present = TRUE))
})

test_that("slot-104 work-around: rxode2's setIndNewind()", {
  skip_on_cran()
  .w <- .depSlot104Warning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depSlot105Remove <- paste(
  "rxode2's output-record walk and keep columns (slots 105-112): remove the nmDf* entries",
  "from src/rxode2Optional.h and their rows of rxode2OptionalSlots in src/inner.cpp;",
  "tablePoolHasRxWalk_() (src/tablePool.cpp, its registration in src/init.c,",
  "src/RcppExports.cpp and R/RcppExports.R) and the walk tablePool.cpp does itself",
  "(tablePoolRowStarts(), tablePoolWalkInd(), the doDose = NA branch); .tablePoolRxWalk()",
  "and the legacy keep reads in R/tablePool.R; the skips in test-resid.R and",
  "test-table-pool.R; and this block"
)

# The slot-105 block's warning for the installed rxode2
.depSlot105Warning <- function(present = .tablePoolRxWalk()) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot105Remove, present = present)
}

.depBlocks$slot105 <- list(
  remove = .depSlot105Remove,
  anchor = "tablePool.R",
  symbols = c("nmDfWalk", "nmDfKeep", "nmDfLevels", "tablePoolHasRxWalk_", ".tablePoolRxWalk")
)

test_that("slot-105 work-around: warns only for a release with the record walk", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot105Warning(present = FALSE))
  expect_match(.depSlot105Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot105Warning(present = TRUE))
})

test_that("slot-105 work-around: rxode2's output-record walk", {
  skip_on_cran()
  .w <- .depSlot105Warning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depSlot113Remove <- paste(
  "rxode2's rxDfSolveRefused() (slot 113): remove nmDfSolveRefused from src/rxode2Optional.h",
  "and its dfSolveRefused row of rxode2OptionalSlots in src/inner.cpp; the NULL check in",
  "tablePoolRefused() (src/tablePool.cpp); .tablePoolMethods and .tablePoolMethodOk() in",
  "R/tablePool.R (every method pools); the method-decline expectations in",
  "test-table-pool.R and the dfSolveRefused row in test-lhs-walk-newind.R; and this block"
)

# The slot-113 block's warning for the installed rxode2
.depSlot113Warning <- function(present = .rxode2Optional()[["dfSolveRefused"]]) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot113Remove, present = present)
}

.depBlocks$slot113 <- list(
  remove = .depSlot113Remove,
  anchor = "tablePool.R",
  symbols = c("nmDfSolveRefused", "dfSolveRefused", "tablePoolRefused", ".tablePoolMethodOk")
)

test_that("slot-113 work-around: warns only for a release with rxDfSolveRefused()", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot113Warning(present = FALSE))
  expect_match(.depSlot113Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot113Warning(present = TRUE))
})

test_that("slot-113 work-around: rxode2's rxDfSolveRefused()", {
  skip_on_cran()
  .w <- .depSlot113Warning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depSlot123Remove <- paste(
  "rxode2's discrete adjoint (slots 122, 123, 128, 129, 135, 136, 138, 139): remove the nmAdj* entries from",
  "src/rxode2Optional.h and their rows of rxode2OptionalSlots in src/inner.cpp; the pointer",
  "checks in foceiHessianSweepOn() and loadGradPooledSetupList() (src/inner.cpp); the layout swap in",
  "src/odeSwap.cpp; .foceiHessianSweep() (R/foceiHessianSweep.R), .foceiAdjointRxOk() (R/foceiAdjoint.R),",
  "the adj rows in test-lhs-walk-newind.R; and this block"
)

# The slot-123 block's warning for the installed rxode2
.depSlot123Warning <- function(present = .rxode2Optional()[["adjSeedKSet"]]) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot123Remove, present = present)
}

.depBlocks$slot123 <- list(
  remove = .depSlot123Remove,
  anchor = "rxode2Optional.h",
  symbols = c("nmAdjSeedKSet", "nmAdjLayoutSwap")
)

test_that("slot-123 work-around: warns only for a release with the adjoint entries", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot123Warning(present = FALSE))
  expect_match(.depSlot123Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot123Warning(present = TRUE))
})

.depSlot143Remove <- paste(
  "rxode2's rxode2AdjXComb() (slot 143): remove nmAdjXComb and nmSlotAdjXComb from src/rxode2Optional.h,",
  "its row of rxode2OptionalSlots and the NULL checks (adjPairSetBlocks())",
  "in src/inner.cpp, the blk / adjBlk fields of the adjoint set-up (R/foceiAdjoint.R), test-focei-adjoint-blocks.R, and this block"
)

# The slot-143 block's warning for the installed rxode2
.depSlot143Warning <- function(present = .rxode2Optional()[["adjXComb"]]) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot143Remove, present = present)
}

.depBlocks$slot143 <- list(
  remove = .depSlot143Remove,
  anchor = "rxode2Optional.h",
  symbols = c("nmAdjXComb", "nmSlotAdjXComb")
)

test_that("slot-143 work-around: warns only for a release with rxode2AdjXComb()", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot143Warning(present = FALSE))
  expect_match(.depSlot143Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot143Warning(present = TRUE))
})

test_that("slot-143 work-around: rxode2's rxode2AdjXComb()", {
  skip_on_cran()
  .w <- .depSlot143Warning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depSlot146Remove <- paste(
  "rxode2's rxPeerSolvable() (slot 146): remove nmPeerSolvable from src/rxode2Optional.h",
  "and its peerSolvable row of rxode2OptionalSlots in src/inner.cpp; call rxPeerSolvable()",
  "without the NULL check in odeSwapPeerOk() (src/odeSwap.cpp); the skip in",
  "test-odeswap-peer-solvable.R; the peerSolvable row in test-lhs-walk-newind.R; and this block"
)

# The slot-146 block's warning for the installed rxode2
.depSlot146Warning <- function(present = .rxode2Optional()[["peerSolvable"]]) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot146Remove, present = present)
}

.depBlocks$slot146 <- list(
  remove = .depSlot146Remove,
  anchor = "odeSwap.cpp",
  symbols = c("nmPeerSolvable", "peerSolvable")
)

test_that("slot-146 work-around: warns only for a release with rxPeerSolvable()", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot146Warning(present = FALSE))
  expect_match(.depSlot146Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot146Warning(present = TRUE))
})

test_that("slot-146 work-around: rxode2's rxPeerSolvable()", {
  skip_on_cran()
  .w <- .depSlot146Warning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depEtTransEvidRemove <- paste(
  "rxode2's etTransEvid(): remove .nmEtTransEvid518(), .nmEtTransEvid518Col(), .nmRateDurIsDose() and .nmCmtOff(), and call",
  "rxode2::etTransEvid() without the NULL check in .nmEtTransEvid() (R/utils.R);",
  "the fallback test and the etTransEvid checks in test-utils.R; and this block"
)

# The etTransEvid() block's warning for the installed rxode2
.depEtTransEvidWarning <- function(present = !is.null(.nmRxFun("etTransEvid"))) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depEtTransEvidRemove, present = present)
}

.depBlocks$etTransEvid <- list(
  remove = .depEtTransEvidRemove,
  anchor = "utils.R",
  symbols = c("etTransEvid", "nmEtTransEvid518", "nmCmtOff")
)

test_that("etTransEvid() work-around: warns only for a release with it", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depEtTransEvidWarning(present = FALSE))
  expect_match(.depEtTransEvidWarning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depEtTransEvidWarning(present = TRUE))
})

test_that("etTransEvid() work-around: rxode2's etTransEvid()", {
  skip_on_cran()
  .w <- .depEtTransEvidWarning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

.depSlot147Remove <- paste(
  "rxode2's rxLhsStoreSet()/rxLhsStoreGet() (slots 147-148): remove nmLhsStoreSet and",
  "nmLhsStoreGet from src/rxode2Optional.h and their rows of rxode2OptionalSlots in",
  "src/inner.cpp; the NULL check in lhsStoreFoceiEnsure(); the skip in test-focei-lhs-store.R;",
  "the lhsStore rows in test-lhs-walk-newind.R; and this block"
)

# The slot-147 block's warning for the installed rxode2
.depSlot147Warning <- function(present = all(.rxode2Optional()[c("lhsStoreSet", "lhsStoreGet")])) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depSlot147Remove, present = present)
}

.depBlocks$slot147 <- list(
  remove = .depSlot147Remove,
  anchor = "inner.cpp",
  symbols = c("nmLhsStoreSet", "nmLhsStoreGet", "lhsStoreSet", "lhsStoreGet")
)

test_that("slot-147 work-around: warns only for a release with rxLhsStoreSet()", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depSlot147Warning(present = FALSE))
  expect_match(.depSlot147Warning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depSlot147Warning(present = TRUE))
})

test_that("slot-147 work-around: rxode2's rxLhsStoreSet()", {
  skip_on_cran()
  .w <- .depSlot147Warning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

# after every block has added its row
.depMuRefUseRemove <- paste(
  "the local ui$muRefUse for an rxode2 without it (rxode2 PR 2599): remove",
  ".muRefUseLocal() and its call in .muRefUse() (R/foceiCovAnalytic.R), the",
  "fallback test in test-muref-use.R, and this block"
)

# Does the installed rxode2 have ui$muRefUse?
.depMuRefUsePresent <- function() {
  exists("rxUiGet.muRefUse", envir = asNamespace("rxode2"), inherits = FALSE)
}

# The muRefUse block's warning for the installed rxode2
.depMuRefUseWarning <- function(present = .depMuRefUsePresent()) {
  .depWorkaroundWarning(.rxode2Version(), "5.1.8.9000", .depMuRefUseRemove, present = present)
}

.depBlocks$muRefUse <- list(
  remove = .depMuRefUseRemove,
  anchor = "foceiCovAnalytic.R",
  symbols = c(".muRefUseLocal")
)

test_that("muRefUse work-around: warns only for a release with ui$muRefUse", {
  local_mocked_bindings(.rxode2Version = .depVersion519)
  expect_null(.depMuRefUseWarning(present = FALSE))
  expect_match(.depMuRefUseWarning(present = TRUE), "rxode2 5.1.9 is a release after 5.1.8.9000", fixed = TRUE)
  local_mocked_bindings(.rxode2Version = .depVersionDev)
  expect_null(.depMuRefUseWarning(present = TRUE))
})

test_that("muRefUse work-around: the local ui$muRefUse", {
  skip_on_cran()
  .w <- .depMuRefUseWarning()
  if (!is.null(.w)) {
    warning(.w, call. = FALSE)
  }
  succeed()
})

test_that("each work-around names every file that uses its probe, skips and fallbacks", {
  # an installed package (R CMD check, covr) has an R/ of .rdb files, not the
  # sources, so it cannot show what R/ uses
  skip_if_not(
    length(list.files(file.path(testthat::test_path("..", ".."), "R"), "\\.R$")) > 0L,
    "no R/*.R beside tests/: the file-name check needs the source tree"
  )
  for (.b in names(.depBlocks)) {
    .files <- .depFilesUsing(.depBlocks[[.b]]$symbols)
    expect_true(.depBlocks[[.b]]$anchor %in% .files, label = paste(.b, "scan finds its anchor"))
    for (.f in .files) {
      expect_true(grepl(.f, .depBlocks[[.b]]$remove, fixed = TRUE), label = paste(.b, "names", .f))
    }
  }
})
