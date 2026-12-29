# Common model fits for testing
# This file is loaded before tests run (helper- prefix ensures early loading)
# Fits are cached to disk to avoid recomputation across test runs
#
# This dramatically reduces test execution time by:
# 1. Computing fits once during test suite initialization
# 2. Reusing the same fit objects across multiple test files
# 3. Saving fits to disk (.rds files) to avoid recomputation even on first run
#
# WHEN TO USE CENTRALIZED FITS:
# - Use these fits when testing fit properties, not the fitting process itself
# - Only for standard model/data/estimator combinations
# - When you don't modify the model or data within the test
# - When you don't require specific control parameters (beyond standard saemControlFast)
#
# WHEN TO KEEP LOCAL FITS:
# - Testing the estimation process itself
# - Using custom control parameters
# - Modifying models (e.g., with model() or ini() pipes)
# - Testing error conditions or edge cases
# - When you need to modify the fit object (create a copy first: fitLocal <- fit)

# Version identifier for cache invalidation
#
# Keyed off both the package version AND a hash of the package's R/ and
# src/ sources, so a `devtools::load_all()` picking up local code changes
# (without a DESCRIPTION version bump, the common case while iterating on
# a branch) automatically invalidates every cached fit instead of silently
# reusing fits computed under the old code -- see the mfocei muModel/
# muRefCovAlg regression this masked.
#
# The key also hashes the INSTALLED build of nlmixr2est and rxode2 (compiled
# library, lazy-load database, DESCRIPTION), so it is never empty: under
# load_package = "installed" (no R/ or src/ next to the tests) a fixture
# written by one build or branch is rejected by another.
.fitCacheFilesHash <- function(.files) {
  .files <- sort(.files[file.exists(.files)])
  if (length(.files) == 0 || !requireNamespace("digest", quietly = TRUE)) {
    return("nofiles")
  }
  .h <- vapply(.files, digest::digest, character(1), file = TRUE, algo = "xxhash32")
  digest::digest(.h, algo = "xxhash32")
}

.fitCacheSrcHash <- function() {
  .pkgRoot <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  .srcFiles <- list.files(
    file.path(.pkgRoot, c("R", "src")),
    pattern = "\\.(R|cpp|h|hpp)$",
    full.names = TRUE,
    recursive = TRUE
  )
  .fitCacheFilesHash(.srcFiles)
}

.fitCachePkgHash <- function(.pkg) {
  .path <- tryCatch(find.package(.pkg), error = function(e) "")
  if (!nzchar(.path)) {
    return("nopkg")
  }
  .files <- c(
    list.files(file.path(.path, "libs"), pattern = "\\.(so|dll|dylib)$", full.names = TRUE),
    list.files(file.path(.path, "R"), pattern = "\\.(rdb|rdx)$", full.names = TRUE),
    file.path(.path, "DESCRIPTION")
  )
  .fitCacheFilesHash(.files)
}

.fitCacheKey <- function() {
  paste0(
    "v1.0.3-nlmixr2est-",
    utils::packageVersion("nlmixr2est"),
    "-rxode2-",
    utils::packageVersion("rxode2"),
    "-",
    .fitCacheSrcHash(),
    "-",
    .fitCachePkgHash("nlmixr2est"),
    "-",
    .fitCachePkgHash("rxode2")
  )
}
.fitCacheVersion <- .fitCacheKey()

# Cache directory for fit objects: never the source tree.  Under R CMD check a
# session temp dir; otherwise the per-user cache (NLMIXR2EST_FIXTURE_DIR overrides).
.fitCacheDir <- local({
  .d <- Sys.getenv("NLMIXR2EST_FIXTURE_DIR", "")
  if (nzchar(.d)) {
    .d
  } else if (nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))) {
    file.path(tempdir(), "nlmixr2est-fit-fixtures")
  } else {
    file.path(tools::R_user_dir("nlmixr2est", "cache"), "test-fits")
  }
})

# Ensure cache directory exists
if (!dir.exists(.fitCacheDir)) {
  dir.create(.fitCacheDir, recursive = TRUE)
}

# Drop temp files a killed worker left mid-write; the age gate spares a live
# worker's file that is still being written
local({
  .stale <- list.files(.fitCacheDir, pattern = "^fit-.*[.]tmp$", full.names = TRUE)
  .age <- difftime(Sys.time(), file.mtime(.stale), units = "hours")
  unlink(.stale[!is.na(.age) & .age > 6])
})

# On CRAN every consumer of these fixtures skips (they are all wrapped in
# nmTest(), i.e. nlmixr2Validate, which returns early unless NOT_CRAN=="true"),
# AND the shipped .rds cache never matches on CRAN anyway: the cache key hashes
# R/ + src/ sources, but an installed package under R CMD check has no src/*.cpp,
# so the hash is empty and every fit would be recomputed for nothing.  Skip
# computing them on CRAN entirely -- keyed on the exact same condition nmTest
# uses, so fixtures and their consuming tests skip in lockstep.
.fitOnCran <- !identical(Sys.getenv("NOT_CRAN"), "true")

#' Helper function to load or create cached fit
#'
#' @param name Human-readable name for the fit (for logging)
#' @param fitFn Function that computes the fit (called if cache miss)
#' @param cacheFile Name of the cache file (e.g., "fit-one-compartment-saem.rds")
#' @return The fit object (either from cache or freshly computed)
.getCachedFit <- function(name, fitFn, cacheFile) {
  # CRAN: consumers skip (nmTest) and the cache never matches, so do not fit.
  if (.fitOnCran) {
    message(sprintf("[skip] CRAN: not computing fixture fit: %s", name))
    return(NULL)
  }
  cachePath <- file.path(.fitCacheDir, cacheFile)

  # Try to load from cache
  if (file.exists(cachePath)) {
    tryCatch(
      {
        cached <- readRDS(cachePath)
        if (!is.null(cached$version) && cached$version == .fitCacheVersion) {
          message(sprintf("[ok] Loading cached fit: %s", name))
          return(cached$fit)
        } else {
          message(sprintf(
            "[warn] Cache version mismatch for %s (expected %s, got %s)",
            name,
            .fitCacheVersion,
            cached$version
          ))
        }
      },
      error = function(e) {
        warning(sprintf("Failed to load cache for %s: %s", name, e$message))
      }
    )
  }

  # Compute fit if cache miss or invalid
  message(sprintf("[..] Computing fit: %s (this may take a while...)", name))
  fit <- fitFn()
  AIC(fit) # Force evaluation of AIC

  # Save to cache: write beside the target and move it into place, so a parallel
  # worker or a second run never reads a partly written file
  .tmp <- tempfile("fit-", tmpdir = .fitCacheDir, fileext = ".tmp")
  tryCatch(
    {
      saveRDS(list(version = .fitCacheVersion, fit = fit), .tmp)
      if (!file.rename(.tmp, cachePath)) {
        stop("could not move the cache file into place", call. = FALSE)
      }
      message(sprintf("[ok] Cached fit saved: %s", name))
    },
    error = function(e) {
      warning(sprintf("Failed to save cache for %s: %s", name, e$message))
    },
    finally = unlink(.tmp)
  )

  fit
}

# =============================================================================
# ONE COMPARTMENT MODEL FITS (most common)
# Uses: one.compartment model from helper-models.R
# Data: theo_sd (from nlmixr2data)
# =============================================================================

#' One compartment SAEM fit (most commonly used in tests)
#' Used in: test-ini-ui.R, test-coerce.R, test-broom.R, test-print.R,
#'          test-saem-aic.R, test-00-reload-ll.R, and many more
one.compartment.fit.saem <- .getCachedFit(
  name = "one.compartment.fit.saem",
  fitFn = function() {
    .nlmixr(one.compartment, theo_sd, est = "saem", control = saemControlFast)
  },
  cacheFile = "fit-one-compartment-saem.rds"
)

#' One compartment SAEM fit with CWRES precomputed
#' Used in: test-cwres.R
one.compartment.fit.saem.cwres <- .getCachedFit(
  name = "one.compartment.fit.saem.cwres",
  fitFn = function() {
    .nlmixr(
      one.compartment,
      theo_sd,
      est = "saem",
      control = saemControlFast,
      table = tableControl(cwres = TRUE)
    )
  },
  cacheFile = "fit-one-compartment-saem-cwres.rds"
)

#' One compartment FOCEI fit (second most common)
#' Used in: test-broom.R, test-nmobj.R, test-predict.R, test-keep.R, etc.
one.compartment.fit.focei <- .getCachedFit(
  name = "one.compartment.fit.focei",
  fitFn = function() {
    .nlmixr(one.compartment, theo_sd, est = "focei", control = foceiControl(print = 0, maxOuterIterations = 0L))
  },
  cacheFile = "fit-one-compartment-focei.rds"
)

#' One compartment FOCEI fit using the fast helper controls
#' Used in: test-broom.R and any tests that only inspect object structure/output
one.compartment.fit.focei.fast <- .getCachedFit(
  name = "one.compartment.fit.focei.fast",
  fitFn = function() {
    .nlmixr(one.compartment, theo_sd, est = "focei", control = foceiControlFast)
  },
  cacheFile = "fit-one-compartment-focei-fast.rds"
)

#' One compartment FOCE fit
#' Used in: test-broom.R
one.compartment.fit.foce <- .getCachedFit(
  name = "one.compartment.fit.foce",
  fitFn = function() {
    .nlmixr(one.compartment, theo_sd, est = "foce", control = foceiControlFast)
  },
  cacheFile = "fit-one-compartment-foce.rds"
)

#' One compartment FOI fit
#' Used in: test-broom.R
one.compartment.fit.foi <- .getCachedFit(
  name = "one.compartment.fit.foi",
  fitFn = function() {
    .nlmixr(one.compartment, theo_sd, est = "foi", control = list(print = 0))
  },
  cacheFile = "fit-one-compartment-foi.rds"
)

#' One compartment FO fit
#' Used in: test-broom.R
one.compartment.fit.fo <- .getCachedFit(
  name = "one.compartment.fit.fo",
  fitFn = function() {
    .nlmixr(one.compartment, theo_sd, est = "fo", control = list(print = 0))
  },
  cacheFile = "fit-one-compartment-fo.rds"
)

#' One compartment posthoc fit
#' Used in: test-broom.R
one.compartment.fit.posthoc <- .getCachedFit(
  name = "one.compartment.fit.posthoc",
  fitFn = function() {
    suppressMessages(suppressWarnings(
      nlmixr(one.compartment, theo_sd, est = "posthoc", control = posthocControl(covMethod = 0, calcTables = FALSE))
    ))
  },
  cacheFile = "fit-one-compartment-posthoc.rds"
)

# =============================================================================
# ONE COMPARTMENT WITH LAG MODEL FITS
# Uses: one.compartment.with.lag model from helper-models.R
# Data: warfarin (filtered to dvid=="cp")
# =============================================================================

#' One compartment with lag FOCEI fit
#' Used in: test-lag.R, test-model.R
one.compartment.with.lag.fit.focei <- .getCachedFit(
  name = "one.compartment.with.lag.fit.focei",
  fitFn = function() {
    d <- nlmixr2data::warfarin |>
      dplyr::filter(dvid == "cp")
    .nlmixr(one.compartment.with.lag, d, est = "focei", control = foceiControl(print = 0))
  },
  cacheFile = "fit-one-compartment-lag-focei.rds"
)

#' One compartment with lag SAEM fit
#' Used in: test-model.R
one.compartment.with.lag.fit.saem <- .getCachedFit(
  name = "one.compartment.with.lag.fit.saem",
  fitFn = function() {
    d <- nlmixr2data::warfarin |>
      dplyr::filter(dvid == "cp")
    .nlmixr(one.compartment.with.lag, d, est = "saem", control = saemControlFast)
  },
  cacheFile = "fit-one-compartment-lag-saem.rds"
)

message("[ok] Helper-fits.R loaded successfully")
message(sprintf("  Cache version: %s", .fitCacheVersion))
message(sprintf("  Cache directory: %s", .fitCacheDir))
