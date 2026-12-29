# Pick the full-tier test files a pull request's changes can affect, so the
# fast tier runs them before merge instead of the nightly run finding them.
#
# CI_CHANGED_FILES="<path>\n..." Rscript .github/scripts/ci-related.R [shardSeconds] [maxShards]
#
# A test file is picked when the pull request changes it, when a changed
# R/<stem>.R or src/<stem>.<ext> names it (the stem matches a run of the
# test name's "-" separated words, case ignored: R/agqCheck.R picks
# test-agq-check.R and src/inner.cpp picks every test-*-inner-*.R), or when a
# rule in tests/ci-related.txt maps a changed path to it.  Files the fast
# tier already runs (tests/ci-core.txt) are left out.
#
# Prints "files=<names, comma separated>" and "n=<shards>" for $GITHUB_OUTPUT:
# enough shards of ~shardSeconds recorded time (default 1200), at most
# maxShards (default 8).  n=0 when nothing is picked.
.args <- commandArgs(trailingOnly = TRUE)
.shardSec <- if (length(.args) >= 1L) as.numeric(.args[1]) else 1200
.maxShards <- if (length(.args) >= 2L) as.integer(.args[2]) else 8L

.readList <- function(.file) {
  if (!file.exists(.file)) {
    return(character(0))
  }
  .l <- trimws(sub("#.*$", "", readLines(.file, warn = FALSE)))
  .l[.l != ""]
}

.changed <- strsplit(Sys.getenv("CI_CHANGED_FILES"), "\n", fixed = TRUE)[[1]]
.changed <- trimws(.changed)
.changed <- .changed[.changed != ""]

.tests <- sub("^test-(.*)[.][Rr]$", "\\1", list.files("tests/testthat", "^test-.*[.][Rr]$"))

# every run of consecutive words in a test name, joined without the "-"
.wordRuns <- function(.name) {
  .w <- strsplit(tolower(.name), "-", fixed = TRUE)[[1]]
  .ret <- character(0)
  for (.i in seq_along(.w)) {
    for (.j in .i:length(.w)) {
      .ret <- c(.ret, paste(.w[.i:.j], collapse = ""))
    }
  }
  .ret
}
.runs <- lapply(.tests, .wordRuns)

.pick <- rep(FALSE, length(.tests))
.why <- character(length(.tests))
.mark <- function(.keep, .reason) {
  .new <- .keep & !.pick
  .why[.new] <<- .reason
  .pick <<- .pick | .keep
}

.testRe <- "^tests/testthat/test-(.*)[.][Rr]$"
.direct <- sub(.testRe, "\\1", .changed[grepl(.testRe, .changed)])
.mark(.tests %in% .direct, "changed")

.srcRe <- "^(R|src)/([^/]+)[.](R|r|c|cc|cpp|h|hpp)$"
.stems <- unique(tolower(sub(.srcRe, "\\2", .changed[grepl(.srcRe, .changed)])))
# registration and utility files name no feature
.stems <- setdiff(.stems, c("init", "rcppexports", "utilc", "utils", "util", "zzz"))
for (.s in .stems) {
  .mark(vapply(.runs, function(.r) .s %in% .r, logical(1)), .s)
}

# tests/ci-related.txt: "<changed-path regex> <test-name regex>" per line
.rules <- .readList("tests/ci-related.txt")
for (.r in .rules) {
  .p <- strsplit(.r, "[[:space:]]+")[[1]]
  if (length(.p) != 2L) {
    stop("tests/ci-related.txt: expected '<path regex> <test regex>': ", .r, call. = FALSE)
  }
  if (any(grepl(.p[1], .changed, perl = TRUE))) {
    .mark(grepl(.p[2], .tests, perl = TRUE), .p[1])
  }
}

.core <- .readList("tests/ci-core.txt")
.pick <- .pick & !(.tests %in% .core)

.files <- .tests[.pick]
.time <- rep(NA_real_, length(.files))
if (file.exists("tests/ci-timings.csv")) {
  .tm <- utils::read.csv("tests/ci-timings.csv", stringsAsFactors = FALSE)
  .time <- .tm$seconds[match(.files, .tm$file)]
  .time[is.na(.time)] <- stats::median(.tm$seconds)
}
.time[is.na(.time)] <- 0
.n <- if (length(.files) == 0L) 0L else min(.maxShards, max(1L, ceiling(sum(.time) / .shardSec)))

for (.i in order(.why[.pick], .files)) {
  message(sprintf("%-45s %7.0f s  (%s)", .files[.i], .time[.i], .why[.pick][.i]))
}
message(length(.files), " related test files, ~", round(sum(.time)), " s recorded, ", .n, " shards")
cat("files=", paste(.files, collapse = ","), "\n", sep = "")
cat("n=", .n, "\n", sep = "")
