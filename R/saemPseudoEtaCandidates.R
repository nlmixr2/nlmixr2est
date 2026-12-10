#' The theta a model variable is a plain alias of
#'
#' Follows `a <- b; b <- theta` style assignments that precede line `idx`.
#'
#' @param lines deparsed model lines
#' @param lhs `.rxLineLhs(lines)`
#' @param idx line index of the error model
#' @param v variable name
#' @return the aliased name, or `NA` when `v` is an expression of several terms
#' @noRd
.saemAliasTheta <- function(lines, lhs, idx, v) {
  .cur <- v
  for (.k in seq_len(50L)) {
    .w <- which(!is.na(lhs) & lhs == .cur & seq_along(lhs) < idx)
    if (length(.w) == 0L) {
      return(.cur)
    }
    .rhs <- trimws(sub(";[ \t]*$", "", sub("^[^<=~]*(<-|=|~)", "", lines[max(.w)])))
    if (!grepl("^[A-Za-z._][A-Za-z0-9._]*$", .rhs)) {
      return(NA_character_)
    }
    .cur <- .rhs
  }
  NA_character_
}

#' Thetas informing the likelihood of one non-`ll()` endpoint
#'
#' @param ui rxode2 ui
#' @param i `predDf` row
#' @param lines deparsed model lines
#' @param lhs `.rxLineLhs(lines)`
#' @return list with `resid` (likelihood thetas), `predDeps` (prediction
#'   dependencies), `skip` and `argRange`
#' @noRd
.saemEndpointCandidates <- function(ui, i, lines, lhs) {
  .pred <- ui$predDf
  .iniDf <- ui$iniDf
  .idx <- .pred$line[i]
  .ret <- list(
    resid = character(0),
    skip = character(0),
    argRange = list(),
    predDeps = .rxMtimeDeps(lines, lhs, .idx, paste(.pred$var[i]))
  )
  for (.c in intersect(c("a", "b", "c", "d", "e", "f", "lambda"), names(.pred))) {
    .v <- .pred[[.c]][i]
    if (is.na(.v)) {
      next
    }
    .ret$resid <- c(.ret$resid, .rxMtimeDeps(lines, lhs, .idx, .v))
    .ret <- .saemAddArgRange(.ret, .saemAliasTheta(lines, lhs, .idx, .v), .pred[i, , drop = FALSE], .c)
  }
  .err <- which(!is.na(.iniDf$err) & .iniDf$condition == .pred$cond[i])
  .bad <- grepl("^ar$|^binom$", .iniDf$err[.err])
  .ret$skip <- c(.ret$skip, .iniDf$name[.err[.bad]])
  .ret$resid <- c(.ret$resid, .iniDf$name[.err[!.bad]])
  .ret
}

#' Thetas informing the likelihood of one `ll()` endpoint
#'
#' A linCmt()/ODE state hides the assignments that feed it, so every variable
#' read by a structural line before the endpoint (one not feeding the `ll()`
#' expression directly, or a `d/dt()`-style line) counts as a prediction
#' dependency; only thetas reaching the likelihood outside the structural
#' model (a residual scale, say) remain as likelihood thetas.
#'
#' @inheritParams .saemEndpointCandidates
#' @return list with `resid`, `predDeps`, `skip` and `argRange`
#' @noRd
.saemLlEndpointCandidates <- function(ui, i, lines, lhs) {
  .pred <- ui$predDf
  .idx <- .pred$line[i]
  .rhs <- sub("^[^~]*~", "", lines[.idx])
  .resid <- .rxMtimeDeps(lines, lhs, .idx, .rhs)
  .predDeps <- .rxMtimeDeps(lines, lhs, .idx, paste(.pred$var[i]))
  # error lines are masked to NA in lhs; skip every endpoint line
  .struct <- setdiff(which(seq_along(lines) < .idx & (is.na(lhs) | !(lhs %in% .resid))), .pred$line)
  for (.s in .struct) {
    .predDeps <- c(.predDeps, .rxMtimeDeps(lines, lhs, .s, sub("^[^=~]*(<-|=|~)", "", lines[.s])))
  }
  list(resid = .resid, predDeps = unique(.predDeps), skip = character(0), argRange = list())
}

#' Thetas informing each likelihood endpoint of a model
#'
#' @param ui rxode2 ui
#' @return list with `resid`, `predDeps`, `skip` and `argRange`
#' @noRd
.saemLikelihoodCandidates <- function(ui) {
  .pred <- ui$predDf
  .lines <- vapply(ui$lstExpr, deparse1, character(1))
  .lhs <- .rxLineLhs(.lines)
  # an error model `cp ~ add(a)` is not an assignment to cp; treating it as one
  # pulls one endpoint's residual thetas into a later endpoint's prediction
  .lhs[.pred$line] <- NA_character_
  .all <- list(resid = character(0), predDeps = character(0), skip = character(0), argRange = list())
  for (i in seq_along(.pred$cond)) {
    .dist <- paste(.pred$distribution[i])
    if (.dist == "ordinal") {
      next
    }
    .one <- if (.dist == "LL") {
      .saemLlEndpointCandidates(ui, i, .lines, .lhs)
    } else {
      .saemEndpointCandidates(ui, i, .lines, .lhs)
    }
    for (.n in c("resid", "predDeps", "skip", "argRange")) {
      .all[[.n]] <- c(.all[[.n]], .one[[.n]])
    }
  }
  .all
}
