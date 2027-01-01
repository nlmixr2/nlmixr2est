# .foceiInstallFdFullCov() checks every full-shape covariance it stores or caches
# (R/foceiCovFdFull.R); no fit, just the R install from stashed C++ pieces.

.fdNames <- c("tka", "om.eta.ka")

.fdEnv <- function(covMethod, Rinv, S = NULL) {
  .e <- new.env(parent = emptyenv())
  dimnames(Rinv) <- list(.fdNames, .fdNames)
  .e$.fdFullCov <- Rinv
  if (!is.null(S)) {
    dimnames(S) <- list(.fdNames, .fdNames)
    .e$.fdFullS <- S
  }
  # what the native theta-only step installed
  .e$cov <- matrix(0.25, 1, 1, dimnames = list("tka", "tka"))
  .e$covR <- matrix(0.2, 1, 1, dimnames = list("tka", "tka"))
  .e$covMethod <- covMethod
  .e
}

.fdS <- matrix(c(2, 0.5, 0.5, 1), 2)
.fdRbad <- matrix(c(4, 1, 1, -0.5), 2) # indefinite

test_that(".foceiFdFullShapes() judges the sandwich by its pieces", {
  .sh <- .foceiFdFullShapes(.fdRbad, .fdS)
  expect_false(.sh$r$ok)
  expect_identical(.sh$r$reason, "is not positive definite")
  expect_true(.sh$s$ok)
  # R^-1 S R^-1 is positive definite for any non-singular R, so on its own it passes
  expect_true(.covGuard(.fdRbad %*% .fdS %*% .fdRbad)$ok)
  expect_false(.sh[["r,s"]]$ok)
  expect_identical(.sh[["r,s"]]$reason, "needs a positive-definite R")
  .sh <- .foceiFdFullShapes(matrix(c(4, 1, 1, 3), 2), matrix(c(1, 1, 1, 1), 2))
  expect_true(.sh$r$ok)
  expect_identical(.sh$s$reason, "could not be computed")
  expect_identical(.sh[["r,s"]]$reason, "needs a positive-definite S")
  .sh <- .foceiFdFullShapes(matrix(c(4, 1, 1, 3), 2), NULL)
  expect_true(.sh$r$ok)
  expect_false(.sh$s$ok)
})

test_that("an indefinite full R falls back from the sandwich to the full S (#1152)", {
  .e <- .fdEnv("r,s", .fdRbad, .fdS)
  .w <- .covSite(".foceiInstallFdFullCov", capture_warnings(.ok <- .foceiInstallFdFullCov(.e)))
  expect_identical(.w, "\"r,s (full)\" needs a positive-definite R; using \"s (full)\"")
  expect_true(.ok)
  expect_identical(.e$covMethod, "s (full)")
  expect_equal(unname(.e$cov), unname(solve(.fdS)))
  expect_equal(unname(.e$covS), unname(solve(.fdS)))
  expect_false(exists("covR", envir = .e, inherits = FALSE))
  expect_false(exists("covRS", envir = .e, inherits = FALSE))
  # the native theta-only shapes stay swappable; the unusable full ones are not cached
  expect_identical(sort(names(.e$covList)), c("r", "r,s"))
  expect_equal(.e$covList[["r"]], matrix(0.2, 1, 1, dimnames = list("tka", "tka")))
  expect_equal(.e$covList[["r,s"]], matrix(0.25, 1, 1, dimnames = list("tka", "tka")))
})

test_that("an indefinite full R stays out of covR and covList when another shape installs", {
  .e <- .fdEnv("s", .fdRbad, .fdS)
  expect_true(.foceiInstallFdFullCov(.e))
  expect_identical(.e$covMethod, "s (full)")
  expect_equal(unname(.e$cov), unname(solve(.fdS)))
  expect_equal(unname(.e$covS), unname(solve(.fdS)))
  expect_false(exists("covR", envir = .e, inherits = FALSE))
  expect_false(exists("covRS", envir = .e, inherits = FALSE))
  # the native shapes are cached; of the full ones only the usable S is (and it is installed)
  expect_identical(sort(names(.e$covList)), c("r", "s"))
})

# a 3 x 3 full R with eigenvalues 10, 3 and `lmin`, stashed as the C++ full stage
# stashes it (.fdFullRepair from covFullRepair_() at foceiControl()'s tolerances)
.fdRepairEnv <- function(covMethod, lmin, S = NULL) {
  .q <- qr.Q(qr(matrix(c(1, 2, 3, -1, 1, 0.5, 2, 0, 1), 3)))
  .R <- .q %*% diag(c(10, 3, lmin)) %*% t(.q)
  .R <- 0.5 * (.R + t(.R))
  .n <- c("tka", "tcl", "om.eta.ka")
  dimnames(.R) <- list(.n, .n)
  .e <- new.env(parent = emptyenv())
  .e$.fdFullR <- .R
  .e$.fdFullCov <- solve(.R)
  .e$.fdFullRepair <- covFullRepair_(.R, (.Machine$double.eps)^(1 / 3), 1e-3)
  if (!is.null(S)) {
    dimnames(S) <- list(.n, .n)
    .e$.fdFullS <- S
  }
  .e$cov <- matrix(0.25, 1, 1, dimnames = list("tka", "tka"))
  .e$covMethod <- covMethod
  .e
}

test_that("covFullRepair_() repairs the full R by the native step's rule", {
  .tol <- (.Machine$double.eps)^(1 / 3)
  expect_null(covFullRepair_(.fdRepairEnv("r", 1)$.fdFullR, .tol, 1e-3))
  .R <- .fdRepairEnv("r", -0.05)$.fdFullR
  .rep <- covFullRepair_(.R, .tol, 1e-3)
  expect_identical(.rep$type, "|r|")
  expect_identical(dimnames(.rep$cov), dimnames(.R))
  expect_equal(.rep$cov, chol2inv(covAccept_(.R, .tol, 1e-3)$U), ignore_attr = TRUE)
  .rep <- covFullRepair_(.fdRepairEnv("r", 1e-7)$.fdFullR, .tol, 1e-3)
  expect_identical(.rep$type, "r+")
})

test_that("a native \"|r|\" repairs the full R the same way, whatever its noise-level sign", {
  # one small eigenvalue: whether the full R comes out indefinite or barely PD must not
  # decide whether the full covariance is installed
  .neg <- .fdRepairEnv("|r|", -0.05)
  .pos <- .fdRepairEnv("|r|", 0.05)
  expect_true(.foceiInstallFdFullCov(.neg))
  expect_true(.foceiInstallFdFullCov(.pos))
  expect_identical(.neg$covMethod, "|r| (full)")
  expect_identical(dim(.neg$cov), dim(.pos$cov))
  # the repair is sqrtm(R %*% R): |eigenvalues|, as the native step does
  .e <- eigen(.neg$.fdFullR, symmetric = TRUE)
  .abs <- .e$vectors %*% diag(1 / abs(.e$values)) %*% t(.e$vectors)
  expect_equal(unname(.neg$cov), .abs, tolerance = 1e-6)
  expect_equal(unname(.neg$covR), .abs, tolerance = 1e-6)
  # a native step that did not repair R still rejects an indefinite full R
  .r <- .fdRepairEnv("r", -0.05)
  expect_false(suppressWarnings(.foceiInstallFdFullCov(.r)))
  expect_identical(dim(.r$cov), c(1L, 1L))
})

test_that("a repaired full R feeds the sandwich and relabels a native \"r+\"", {
  .S <- diag(c(2, 1, 0.5))
  .e <- .fdRepairEnv("|r|,s", -0.05, .S)
  expect_true(.foceiInstallFdFullCov(.e))
  expect_identical(.e$covMethod, "|r|,s (full)")
  .eg <- eigen(.e$.fdFullR, symmetric = TRUE)
  .abs <- .eg$vectors %*% diag(1 / abs(.eg$values)) %*% t(.eg$vectors)
  expect_equal(unname(.e$cov), .abs %*% .S %*% .abs, tolerance = 1e-6)
  expect_equal(unname(.e$covR), .abs, tolerance = 1e-6)
  # the full R's own rule decides the label: too far from PD for "r+" -> "|r|"
  .e <- .fdRepairEnv("r+", -0.05)
  expect_true(.foceiInstallFdFullCov(.e))
  expect_identical(.e$covMethod, "|r| (full)")
  .e <- .fdRepairEnv("r+", -1e-5)
  expect_true(.foceiInstallFdFullCov(.e))
  expect_identical(.e$covMethod, "r+ (full)")
  .ch <- cholSEpd_(.e$.fdFullR, (.Machine$double.eps)^(1 / 3))
  expect_false(.ch$pd)
  expect_equal(unname(.e$cov), solve(unname(.e$.fdFullR) + diag(as.vector(.ch$E))), tolerance = 1e-8)
  expect_equal(unname(.e$covR), unname(.e$cov))
  # a near-singular full R is repaired by the same rule whichever sign its smallest
  # eigenvalue has, not only when it fails the plain positive-definite check
  .p <- .fdRepairEnv("r+", 1e-7)
  .n <- .fdRepairEnv("r+", -1e-7)
  expect_true(.foceiInstallFdFullCov(.p))
  expect_true(.foceiInstallFdFullCov(.n))
  expect_identical(.p$covMethod, "r+ (full)")
  expect_identical(.n$covMethod, "r+ (full)")
  expect_equal(.p$cov, .n$cov, tolerance = 1e-4)
  # a requested sandwich over a native "|r|" (theta-only S unusable) names the repair
  .e <- .fdRepairEnv("|r|", -0.05, .S)
  .e$ui <- new.env(parent = emptyenv())
  .e$ui$control <- list(covMethod = .covMethodSlot[["r,s"]])
  expect_true(.foceiInstallFdFullCov(.e))
  expect_identical(.e$covMethod, "|r|,s (full)")
  expect_equal(unname(.e$cov), .abs %*% .S %*% .abs, tolerance = 1e-6)
})

test_that("the full |r| covariance agrees with the native one and does not depend on history", {
  skip_on_cran()
  .m <- function() {
    ini({
      tka <- 0.4; tcl <- -2.0; tv <- 2.0; tq <- -1.5; tvp <- 2.5
      wtcl <- 0.75; wtv <- 1; wtq <- 0.75; wtvp <- 1
      eta.ka ~ 0.3; eta.cl ~ 0.1; eta.v ~ 0.05
      add.sd <- 0.3; prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
      v <- exp(tv + eta.v) * (WT / 70)^wtv; q <- exp(tq) * (WT / 70)^wtq
      vp <- exp(tvp) * (WT / 70)^wtvp
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
      d/dt(periph) <- q / v * center - q / vp * periph
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .d <- nlmixr2data::warfarin
  .d <- .d[.d$dvid == "cp", c("id", "time", "amt", "dv", "evid", "wt")]
  names(.d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT")
  .d <- .d[.d$ID %in% unique(.d$ID)[1:8], ]
  .fit <- function(prune) {
    .ctl <- foceiControl(
      print = 0L,
      calcTables = FALSE,
      covMethod = "r",
      interaction = 0L,
      maxOuterIterations = 0L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
    )
    withr::with_options(
      list(nlmixr2est.dropZeroSens = prune),
      suppressMessages(suppressWarnings(nlmixr2(.m, .d, "focei", .ctl)))
    )
  }
  .f1 <- .fit(TRUE)
  .f2 <- .fit(FALSE)
  .f3 <- .fit(TRUE)
  # every run installs the full shape (14 x 14), whatever the sign of the noise eigenvalue
  for (.f in list(.f1, .f2, .f3)) {
    expect_identical(.f$covMethod, "|r| (full)")
    expect_identical(dim(.f$cov), c(14L, 14L))
  }
  expect_equal(.f1$cov, .f3$cov)
  # where the native theta-only "|r|" covariance exists, the full one agrees with it:
  # the |R| block the native step inverted, rebuilt from the full R
  .nat <- .f1$env$covList[[.covFdType(.covBaseName(.f1$covMethod))]]
  expect_true(is.matrix(.nat))
  .nm <- rownames(.nat)
  .Rb <- .f1$env$.fdFullR[.nm, .nm]
  .e <- eigen(.Rb, symmetric = TRUE)
  .abs <- solve(.e$vectors %*% diag(abs(.e$values)) %*% t(.e$vectors))
  expect_equal(unname(.nat), .abs, tolerance = 1e-2)
})

test_that("the installed full covariance refreshes the condition numbers", {
  .R <- matrix(c(4, 1, 1, 3), 2)
  .e <- .fdEnv("r", .R)
  .e$objDf <- data.frame(OBJF = 1, "Condition#(Cov)" = 99, "Condition#(Cor)" = 99, check.names = FALSE)
  expect_true(.foceiInstallFdFullCov(.e))
  .ev <- eigen(.R, symmetric = TRUE, only.values = TRUE)$values
  expect_equal(.e$objDf[["Condition#(Cov)"]], max(.ev) / min(.ev))
  expect_equal(.e$conditionNumberCov, max(.ev) / min(.ev))
  expect_equal(unname(.e$fullCor), unname(.cov2cor(.R)))
})

test_that("same() copies move with their master in the full FD stage (#1316)", {
  # eta.cl, eta.v, then three occasions of a correlated iov.cl/iov.v block
  .onm <- c("eta.cl", "eta.v", paste0("rx.", c("iov.cl", "iov.v"), ".", rep(1:3, each = 2)))
  .same <- c(0L, 0L, 0L, 0L, 3L, 4L, 3L, 4L)
  .pairs <- .omegaDeclaredPairs(
    diag(8),
    data.frame(
      name = c(.onm[1:2], .onm[3], "(c1)", .onm[4], .onm[5], "(c2)", .onm[6], .onm[7], "(c3)", .onm[8]),
      neta1 = c(1, 2, 3, 4, 4, 5, 6, 6, 7, 8, 8),
      neta2 = c(1, 2, 3, 3, 4, 5, 5, 6, 7, 7, 8),
      fix = FALSE
    )
  )
  .tie <- .foceiFdFullSameTie(.pairs, rep(FALSE, nrow(.pairs)), .same, .onm, c("tcl", "iov.cl", "iov.v"))
  expect_identical(sum(.tie$free), 5L)
  expect_identical(.tie$cpA, c(5L, 6L, 6L, 7L, 8L, 8L))
  expect_identical(.tie$cpB, c(5L, 5L, 6L, 7L, 7L, 8L))
  # each copy points at its master element among the free pairs
  .free <- .pairs[.tie$free, , drop = FALSE]
  expect_identical(.free[.tie$cpOf + 1L, , drop = FALSE], .pairs[c(3, 4, 5, 3, 4, 5), , drop = FALSE])
  expect_identical(
    .foceiOmegaCovNames(.free, .tie$onm),
    c("om.eta.cl", "om.eta.v", "om.iov.cl", "cov.iov.v.iov.cl", "om.iov.v")
  )
  # no same() map: untouched
  expect_true(all(.foceiFdFullSameTie(.pairs, rep(FALSE, nrow(.pairs)), NULL, .onm)$free))
})

test_that("a same() group is named by the parameter it repeats", {
  .th <- c("tcl", "iov.cl", "iov")
  # occasion levels sharing a prefix, or holding a dot
  expect_identical(.foceiSameGroupName("rx.iov.cl.1", c("rx.iov.cl.10", "rx.iov.cl.2"), .th), "iov.cl")
  expect_identical(.foceiSameGroupName("rx.iov.cl.day.1", "rx.iov.cl.day.2", .th), "iov.cl")
  # a user's own same() block keeps its master's name
  expect_identical(.foceiSameGroupName("eta.cl", "eta.v", .th), "eta.cl")
  expect_identical(.foceiSameGroupName("rx.eta.cl", "rx.eta.v", .th), "rx.eta.cl")
  # occasion levels that read as another theta: the expansion's record decides
  .old <- .uiIovEnv$iovMaster
  on.exit(.uiIovEnv$iovMaster <- .old)
  .uiIovEnv$iovMaster <- list(iov = "rx.iov.cl.1")
  expect_identical(.foceiSameGroupName("rx.iov.cl.1", "rx.iov.cl.2", .th), "iov")
})

test_that("chained, fixed and malformed same() maps tie as expected (#1316)", {
  .pairs <- cbind(1:3, 1:3)
  .onm <- c("eta.a", "eta.b", "eta.c")
  .ok <- rep(FALSE, 3)
  # eta.c repeats eta.b, which repeats eta.a
  .tie <- .foceiFdFullSameTie(.pairs, .ok, c(0L, 1L, 2L), .onm)
  expect_identical(.tie$free, c(TRUE, FALSE, FALSE))
  expect_identical(.tie$cpA, 2:3)
  expect_identical(.tie$cpOf, c(0L, 0L))
  # a fixed master's copies stay put; a fixed copy of a free master moves with it
  .tie <- .foceiFdFullSameTie(.pairs, c(TRUE, FALSE, FALSE), c(0L, 0L, 1L), .onm)
  expect_identical(.tie$free, c(FALSE, TRUE, FALSE))
  expect_length(.tie$cpA, 0L)
  .tie <- .foceiFdFullSameTie(.pairs, c(FALSE, FALSE, TRUE), c(0L, 0L, 1L), .onm)
  expect_identical(.tie$free, c(TRUE, TRUE, FALSE))
  expect_identical(.tie$cpA, 3L)
  expect_identical(.tie$cpOf, 0L)
  # a map rxode2 would not produce leaves the matrix untied
  for (.s in list(c(0L, 5L, 0L), c(2L, 1L, 0L), c(1L, 0L, 0L), c(0L, -1L, 1L))) {
    expect_identical(.foceiFdFullSameTie(.pairs, .ok, .s, .onm)$free, !.ok)
  }
  # two copies of one eta correlated inside a block; a copy correlated with a non-copy
  .p2 <- rbind(c(1L, 1L), c(2L, 2L), c(3L, 2L), c(3L, 3L))
  expect_identical(.foceiFdFullSameTie(.p2, rep(FALSE, 4), c(0L, 1L, 1L), .onm)$free, rep(TRUE, 4))
  expect_identical(.foceiFdFullSameTie(.p2, rep(FALSE, 4), c(0L, 0L, 1L), .onm)$free, rep(TRUE, 4))
  # a copy covariance its (uncorrelated) master does not declare
  .p3 <- rbind(c(1L, 1L), c(2L, 2L), c(3L, 3L), c(4L, 3L), c(4L, 4L))
  expect_identical(.foceiFdFullSameTie(.p3, rep(FALSE, 5), c(0L, 0L, 1L, 2L), paste0("e", 1:4))$free, rep(TRUE, 5))
  # an element spanning two copy blocks; a copy block missing its master's covariance
  .p5 <- .omegaDeclaredPairs(
    diag(6),
    data.frame(
      name = paste0("x", 1:10),
      neta1 = c(1L, 2L, 2L, 3L, 4L, 4L, 5L, 5L, 6L, 6L),
      neta2 = c(1L, 1L, 2L, 3L, 3L, 4L, 4L, 5L, 5L, 6L),
      fix = FALSE
    )
  )
  .s5 <- c(0L, 0L, 1L, 2L, 1L, 2L)
  expect_true(all(.foceiFdFullSameTie(.p5, rep(FALSE, nrow(.p5)), .s5, paste0("e", 1:6))$free))
  .p6 <- rbind(c(1L, 1L), c(2L, 1L), c(2L, 2L), c(3L, 3L), c(4L, 4L))
  expect_true(all(.foceiFdFullSameTie(.p6, rep(FALSE, 5), c(0L, 0L, 1L, 2L), paste0("e", 1:4))$free))
  # a copy of half a correlated block, and a copy ahead of its master
  .p7 <- rbind(c(1L, 1L), c(2L, 1L), c(2L, 2L), c(3L, 3L))
  expect_true(all(.foceiFdFullSameTie(.p7, rep(FALSE, 4), c(0L, 0L, 1L), .onm)$free))
  expect_true(all(.foceiFdFullSameTie(.p7, rep(FALSE, 4), c(2L, 0L, 0L), .onm)$free))
  # a 2x2 master with its first variance fixed: copies index the free pairs
  .p4 <- rbind(c(1L, 1L), c(2L, 1L), c(2L, 2L), c(3L, 3L), c(4L, 3L), c(4L, 4L))
  .tie <- .foceiFdFullSameTie(.p4, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE), c(0L, 0L, 1L, 2L), paste0("e", 1:4))
  expect_identical(.tie$free, c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(.tie$cpA, c(4L, 4L))
  expect_identical(.tie$cpB, c(3L, 4L))
  expect_identical(.tie$cpOf, c(0L, 1L))
})

test_that(".foceiFdFullParams() ties a user's same() blocks (#1316)", {
  .f <- function() {
    ini({
      tcl <- 1
      add.sd <- 1
      eta.a + eta.b ~ c(0.3, 0.1, 0.2)
      eta.c + eta.d ~ same()
      eta.e + eta.f ~ same()
    })
    model({
      cl <- tcl * exp(eta.a + eta.b + eta.c + eta.d + eta.e + eta.f)
      cl ~ add(add.sd)
    })
  }
  .ui <- suppressWarnings(suppressMessages(rxode2::rxode2(.f)))
  .e <- new.env(parent = emptyenv())
  .e$ui <- .ui
  .e$omega <- .ui$omega
  .p <- suppressWarnings(.foceiFdFullParams(.e))
  expect_identical(.p$names, c("tcl", "add.sd", "om.eta.a", "cov.eta.b.eta.a", "om.eta.b"))
  expect_identical(.p$omA, c(1L, 2L, 2L))
  expect_identical(.p$omB, c(1L, 1L, 2L))
  expect_identical(.p$cpA, c(3L, 4L, 4L, 5L, 6L, 6L))
  expect_identical(.p$cpB, c(3L, 3L, 4L, 5L, 5L, 6L))
  expect_identical(.p$cpOf, c(0L, 1L, 2L, 0L, 1L, 2L))
  # every master fixed: no Omega parameter, and the names stay a character vector
  .ui2 <- .ui
  .idf <- .ui2$iniDf
  .idf$fix[!is.na(.idf$neta1) & .idf$neta1 <= 2] <- TRUE
  suppressWarnings(suppressMessages(.ui2$iniDf <- .idf))
  .e$ui <- .ui2
  .p <- suppressWarnings(.foceiFdFullParams(.e))
  expect_identical(.p$names, c("tcl", "add.sd"))
  expect_length(.p$omA, 0L)
})

test_that("the full FD stage moves a same() copy with its master (#1316)", {
  skip_on_cran()
  .f <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.cl ~ 0.3
      eta.v ~ same()
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- suppressWarnings(suppressMessages(
    nlmixr2(.f, nlmixr2data::theo_sd, "focei", control = foceiControl(print = 0, calcTables = FALSE))
  ))
  .R <- .fit$env$.fdFullR
  expect_identical(rownames(.R), c("tka", "tcl", "tv", "add.sd", "om.eta.cl"))
  # its curvature is the objective's when eta.cl and eta.v move together
  .ofv <- function(v) {
    .ui <- suppressMessages(eval(bquote(rxode2::ini(.fit$finalUi, eta.cl ~ .(v)))))
    suppressWarnings(suppressMessages(nlmixr2(
      .ui,
      nlmixr2data::theo_sd,
      "focei",
      control = foceiControl(
        print = 0,
        calcTables = FALSE,
        maxOuterIterations = 0,
        covMethod = ""
      )
    )))$objf
  }
  .x0 <- .fit$env$.fdFullX0[5]
  .h <- .fit$env$.fdFullH[5]
  # the stage's 5-point stencil: at the Gill step a 3-point one is off by its truncation
  .o <- vapply(c(2, 1, 0, -1, -2), function(k) .ofv(.x0 + k * .h), numeric(1))
  .r <- 0.5 * (-.o[1] + 16 * .o[2] - 30 * .o[3] + 16 * .o[4] - .o[5]) / (12 * .h^2)
  expect_equal(.R[5, 5], .r, tolerance = 0.01)
})
