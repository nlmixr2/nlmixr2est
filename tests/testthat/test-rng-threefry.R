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
    .draws <- c(
      "rnorm",
      "runif",
      "rbinom",
      "rpois",
      "rgamma",
      "rbeta",
      "rexp",
      "rchisq",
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
      "sample"
    )
    .alt <- paste(.draws, collapse = "|")
    # a draw through R's or Rcpp's API, Rcpp sugar called bare (using namespace
    # Rcpp; rt and rf are common variable names, so only qualified), an RNG
    # state function, or an Rcpp RNGScope (GetRNGstate()/PutRNGstate())
    .reCall <- paste0(
      "\\bR::r[a-z]+\\s*\\(|\\bRf_r[a-z]+\\s*\\(|\\bRcpp::r[a-z]+\\s*\\(|",
      "(?<![\\w:.>])(",
      .alt,
      ")\\s*\\(|",
      "\\b(unif_rand|norm_rand|exp_rand|GetRNGstate|PutRNGstate|RNGScope)\\b"
    )
    # an R RNG function reached by name from C++: Function("runif"),
    # Rf_install("rnorm"), env["sample"] (not Rcpp's named argument _["..."])
    .reName <- paste0(
      "\\b(Function(\\s+\\w+)?|Rf_install|install|Rf_findFun|findFun)\\s*\\(\\s*\"(",
      .alt,
      "|set\\.seed|RNGkind)\"|",
      "(?<!\\b_)\\[\\s*\"(",
      .alt,
      "|set\\.seed|RNGkind)\"\\s*\\]"
    )
    .scanC <- function(f) {
      .txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
      # drop comments, keeping their line breaks so line numbers stay right
      .m <- gregexpr("(?s)/\\*.*?\\*/", .txt, perl = TRUE)
      regmatches(.txt, .m) <- lapply(regmatches(.txt, .m), function(x) {
        gsub("[^\n]", "", x)
      })
      .lines <- sub("//.*$", "", strsplit(.txt, "\n", fixed = TRUE)[[1]])
      # calls are looked for outside string literals, names inside them
      .code <- gsub("\"(\\\\.|[^\"\\\\])*\"", "\"\"", .lines, perl = TRUE)
      .w <- sort(unique(c(
        grep(.reCall, .code, perl = TRUE),
        grep(.reName, .lines, perl = TRUE)
      )))
      if (length(.w)) sprintf("%s:%d %s", basename(f), .w, trimws(.lines[.w]))
    }
    .files <- list.files(.dir, pattern = "[.](c|cc|cpp|h|hpp)$", full.names = TRUE)
    # Rcpp's generated exports carry an RNGScope each
    .files <- .files[!grepl("RcppExports", .files)]
    .hits <- unlist(lapply(.files, .scanC))
    expect_identical(.hits, NULL)
    # the scan sees every form above, and none of the look-alikes
    .tmp <- withr::local_tempfile(fileext = ".cpp")
    writeLines(
      c(
        "/* runif(1)",
        "   rnorm(1) */",
        "double a = R::rnorm(0.0, 1.0);",
        "double b = Rf_runif(0.0, 1.0);",
        "NumericVector c = Rcpp::rnorm(3);",
        "NumericVector d = runif(1, 1.0, 2.0);",
        "IntegerVector e = sample(10, 2);",
        "double g = unif_rand();",
        "GetRNGstate();",
        "Rcpp::RNGScope scope;",
        "Function h(\"rnorm\");",
        "SEXP i = Rf_install(\"sample\");",
        "Function j = env[\"runif\"];",
        "double k = rt(o, t) + rf(1); // runif(1)",
        "stop(\"a sample (%d) of runif(\");",
        "List l = List::create(_[\"sample\"] = 1);",
        "double m = rxUnifEng(0.0, 1.0) + x.rnorm(1);"
      ),
      .tmp
    )
    expect_equal(sub(" .*", "", .scanC(.tmp)), sprintf("%s:%d", basename(.tmp), 3:13))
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
