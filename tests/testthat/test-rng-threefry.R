# Every random draw in nlmixr2est goes through rxode2's threefry engine, never
# R's own RNG (see CLAUDE.md "Random draws -- threefry only").
nmTest({
  .rngPkgDir <- function(sub) {
    .d <- testthat::test_path("..", "..", sub)
    if (dir.exists(.d)) .d else NULL
  }

  test_that("package R code calls no R RNG draw or seeding function", {
    .dir <- .rngPkgDir("R")
    skip_if(is.null(.dir), "package R/ sources not available")
    .banned <- c(
      "rnorm",
      "runif",
      "rbinom",
      "rpois",
      "rgamma",
      "rbeta",
      "rexp",
      "rchisq",
      "rt",
      "rf",
      "rlnorm",
      "rweibull",
      "rlogis",
      "rcauchy",
      "rgeom",
      "rnbinom",
      "rhyper",
      "rmultinom",
      "rsignrank",
      "rwilcox",
      "sample",
      "sample.int",
      "set.seed",
      "RNGkind"
    )
    # also an RNG function passed by value (do.call(runif, ...), sapply(x,
    # rnorm), stats::runif) or by name (do.call("runif"), get("runif")); rt and
    # rf are common variable names, so as a bare symbol or string only after ::
    .byValue <- setdiff(.banned, c("rt", "rf"))
    .scan <- function(f) {
      .pd <- utils::getParseData(parse(f, keep.source = TRUE))
      .pd <- .pd[.pd$terminal, ]
      .pd <- .pd[order(.pd$line1, .pd$col1), ]
      .prev <- c("", utils::head(.pd$token, -1))
      .str <- gsub("^[\"']|[\"']$", "", .pd$text)
      .w <- (.pd$token == "SYMBOL_FUNCTION_CALL" & .pd$text %in% .banned) |
        (.pd$token == "SYMBOL" & .pd$text %in% .banned & .prev %in% c("NS_GET", "NS_GET_INT")) |
        (.pd$token == "SYMBOL" & .pd$text %in% .byValue) |
        (.pd$token == "STR_CONST" & .str %in% .byValue)
      if (any(.w)) sprintf("%s:%d %s", basename(f), .pd$line1[.w], .pd$text[.w])
    }
    .hits <- unlist(lapply(list.files(.dir, pattern = "[.][Rr]$", full.names = TRUE), .scan))
    expect_identical(.hits, NULL)
    # the scan sees every form above
    .tmp <- withr::local_tempfile(fileext = ".R")
    writeLines(
      c(
        "f <- function(x) {",
        "  stats::runif(1)",
        "  do.call(runif, list(1))",
        "  do.call(\"rnorm\", list(1))",
        "  sapply(x, rnorm)",
        "  g <- stats::rt",
        "  set.seed(1)",
        "  rt <- rf <- 1",
        "}"
      ),
      .tmp
    )
    expect_equal(length(.scan(.tmp)), 6L)
  })

  test_that("package C/C++ code calls no R RNG draw or RNG state function", {
    .dir <- .rngPkgDir("src")
    skip_if(is.null(.dir), "package src/ sources not available")
    .re <- paste0(
      "\\bR::r[a-z]+\\s*\\(|\\bRf_r[a-z]+\\s*\\(|\\bRcpp::r[a-z]+\\s*\\(|",
      "\\b(unif_rand|norm_rand|exp_rand|GetRNGstate|PutRNGstate)\\s*\\("
    )
    .files <- list.files(.dir, pattern = "[.](c|cc|cpp|h|hpp)$", full.names = TRUE)
    .files <- .files[!grepl("RcppExports", .files)]
    .hits <- unlist(lapply(.files, function(f) {
      .txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
      # drop comments, keeping line breaks so line numbers stay right
      .txt <- gsub("/\\*.*?\\*/", "", .txt, perl = TRUE)
      .lines <- sub("//.*$", "", strsplit(.txt, "\n", fixed = TRUE)[[1]])
      .w <- grep(.re, .lines, perl = TRUE)
      if (length(.w)) sprintf("%s:%d %s", basename(f), .w, trimws(.lines[.w]))
    }))
    expect_identical(.hits, NULL)
  })

  test_that("threefry draw sites leave R's RNG untouched once rxode2 is seeded", {
    .testSeed(1)
    rxode2::rxSetSeed(42L)
    .r0 <- .Random.seed
    .p1 <- .vaeEncoderInitParams(2L, 3L, 1L, c(0, 0), c(0.1, 0.1))
    expect_identical(.Random.seed, .r0)
    rxode2::rxSetSeed(42L)
    expect_identical(.vaeEncoderInitParams(2L, 3L, 1L, c(0, 0), c(0.1, 0.1)), .p1)
    .tablePoolSeedAdvance(list(rx = 42L, r = .r0), 10L, 3L)
    expect_identical(.Random.seed, .r0)
    expect_equal(rxode2::rxGetSeed(), 52L)
  })
})
