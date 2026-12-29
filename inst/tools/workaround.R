## This is only for nlmixr
for (f in c("src/RcppExports.cpp", "inst/include/nlmixr2est_RcppExports.h")) {
  l <- readLines(f)
  w <- which(regexpr("^[#]include <RcppArmadillo.h>", l) != -1)
  if (length(w) == 1) {
    l <- l[-w]
    message("Excluding RcppArmadillo from ", f)
    writeLines(l, f)
  }
}

unlink("R/nlmixr2_md5.R")

cpp <- list.files("src", pattern = ".(c|h|cpp|f)$")
include <- list.files("inst/include")
Rfiles <- list.files("R/", pattern = ".R")
md5 <- digest::digest(lapply(
  c(paste0("src/", cpp), paste0("inst/include/", include), paste0("R/", Rfiles)),
  digest::digest,
  file = TRUE
))

md5file <- file("R/nlmixr2_md5.R", "wb")
writeLines(sprintf("nlmixr2.md5 <- \"%s\"\n", md5), md5file)
close(md5file)

.in <- suppressWarnings(readLines("src/Makevars.in"))

.in <- gsub("@ARMA@", file.path(find.package("RcppArmadillo"), "include"), .in)
.in <- gsub("@BH@", file.path(find.package("BH"), "include"), .in)
.in <- gsub("@RCPP@", file.path(find.package("Rcpp"), "include"), .in)
.in <- gsub("@RXP@", file.path(find.package("rxode2"), "include"), .in)
.in <- gsub("@EG@", file.path(find.package("RcppEigen"), "include"), .in)

# rxode2 builds whose rx_peer_fns carries the peer's state names (state / nState)
.rxPeerState <- function() {
  .h <- file.path(find.package("rxode2"), "include", "rxode2.h")
  if (!file.exists(.h)) {
    return(FALSE)
  }
  .l <- readLines(.h)
  .e <- grep("^[}][ ]*rx_peer_fns;", .l)
  if (length(.e) != 1L) {
    return(FALSE)
  }
  .s <- grep("^typedef struct", .l[seq_len(.e)])
  if (length(.s) == 0L) {
    return(FALSE)
  }
  any(grepl("[^A-Za-z_]nState;", .l[max(.s):.e]))
}
.in <- gsub(
  "@PEERSTATE@",
  if (.rxPeerState()) "-DNLMIXR2EST_PEER_STATE" else "",
  .in
)


if (.Platform$OS.type == "windows") {
  .makevars <- file("src/Makevars.win", "wb")
  .i <- "I"
} else {
  .makevars <- file("src/Makevars", "wb")
  if (
    any(grepl("Pop!_OS", utils::osVersion, fixed = TRUE)) ||
      any(grepl("Ubuntu", utils::osVersion, fixed = TRUE))
  ) {
    .i <- "isystem"
  } else {
    .i <- "I"
  }
}

writeLines(gsub("@ISYSTEM@", .i, .in), .makevars)
close(.makevars)
