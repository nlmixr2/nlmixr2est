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

#' Names read by the structural model
#'
#' A variable is likelihood-only when every line reading it is an endpoint or
#' assigns another likelihood-only variable.  Every other line is structural,
#' including an unread assignment (`ka <- exp(tka)` feeds `linCmt()` by name).
#'
#' @param ui rxode2 ui
#' @param lhs `.rxLineLhs()` of the model lines, endpoint lines masked to `NA`
#' @return names read by structural lines
#' @noRd
.saemStructuralNames <- function(ui, lhs) {
  .end <- ui$predDf$line
  .uses <- lapply(ui$lstExpr, function(e) {
    if (is.call(e) && length(e) == 3L && as.character(e[[1]]) %in% c("<-", "=", "~")) all.vars(e[[3]]) else all.vars(e)
  })
  .lik <- unique(lhs[!is.na(lhs)])
  repeat {
    .ok <- vapply(
      .lik,
      function(v) {
        .k <- which(vapply(.uses, function(u) v %in% u, logical(1)))
        length(.k) > 0L && all(.k %in% .end | lhs[.k] %in% .lik)
      },
      logical(1)
    )
    if (all(.ok)) {
      break
    }
    .lik <- .lik[.ok]
  }
  .struct <- setdiff(which(is.na(lhs) | !(lhs %in% .lik)), .end)
  unique(unlist(.uses[.struct]))
}

#' Thetas informing the likelihood of one `ll()` endpoint
#'
#' A linCmt()/ODE state hides the assignments that feed it, so every name the
#' structural model reads (`.saemStructuralNames()`) counts as a prediction
#' dependency; only thetas reaching the likelihood outside it (a residual
#' scale, say) remain as likelihood thetas.
#'
#' @inheritParams .saemEndpointCandidates
#' @return list with `resid`, `predDeps`, `skip` and `argRange`
#' @noRd
.saemLlEndpointCandidates <- function(ui, i, lines, lhs) {
  .pred <- ui$predDf
  .idx <- .pred$line[i]
  .resid <- .rxMtimeDeps(lines, lhs, .idx, sub("^[^~]*~", "", lines[.idx]))
  .predDeps <- c(.rxMtimeDeps(lines, lhs, .idx, paste(.pred$var[i])), .saemStructuralNames(ui, lhs))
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
