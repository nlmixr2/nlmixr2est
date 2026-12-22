nmTest({
  # The AGQ analytic gradient (fast = TRUE) of an estimated boxCox/yeoJohnson lambda: the lambda
  # also moves the transformed DV, so every node's residual sensitivity is a - dy/dlambda (#1667).
  .d <- nlmixr2data::theo_sd
  .d <- .d[.d$EVID != 0 | .d$TIME > 0, ]
  .base <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .cases <- list(
    boxCox = function() suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- 0.5)),
    yeoJohnson = function() suppressMessages(.base() |> model(cp ~ add(add.sd) + yeoJohnson(lam)) |> ini(lam <- 0.5)),
    # an eta without a mu-referenced theta: the lambda's direction is not its theta position
    nonMu = function() {
      suppressMessages(
        .base() |>
          model(ka <- exp(tka) + eta.ka) |>
          ini(eta.ka ~ 0.1) |>
          model(cp ~ add(add.sd) + boxCox(lam)) |>
          ini(lam <- 0.5)
      )
    }
  )
  for (.n in names(.cases)) {
    test_that(paste0("the AGQ gradient of an estimated lambda (", .n, ") is the finite difference"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .cases[[.n]](),
        .d,
        "agq",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          nAGQ = 3L,
          etaPolish = "none",
          sigdig = 8,
          maxOuterIterations = 0L,
          maxInnerIterations = 300L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
      .og <- function(th = .fit$theta) suppressMessages(suppressWarnings(nlmixr2ObjGrad(.fit, theta = th)))
      .g <- .og()
      expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
      .h <- 1e-4
      for (.p in c("lam", "add.sd")) {
        .up <- .fit$theta
        .dn <- .fit$theta
        .up[.p] <- .up[.p] + .h
        .dn[.p] <- .dn[.p] - .h
        .fd <- (.og(.up)$objective - .og(.dn)$objective) / (2 * .h)
        expect_equal(.g$gradient[[.p]], .fd, tolerance = 1e-4)
      }
    })
  }

  test_that("the AGQ adjoint gradient carries an estimated lambda on every grid", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .runs <- list(
      list("boxCox", "mode"),
      list("yeoJohnson", "mode"),
      list("nonMu", "mode"),
      list("boxCox", "start"),
      list("boxCox", "prior")
    )
    for (.r in .runs) {
      .st <- new.env()
      # the gradient and central differences of the fit's own objective, at the start values
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .st$g <- gr(par)
        .st$fd <- vapply(
          seq_along(par),
          function(i) {
            .d <- function(h) {
              .e <- replace(numeric(length(par)), i, h)
              (fn(par + .e) - fn(par - .e)) / (2 * h)
            }
            (4 * .d(2e-3) - .d(4e-3)) / 3
          },
          1
        )
        list(x = par, convergence = 0L, message = "hook")
      }
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .cases[[.r[[1]]]](),
        .d,
        "agq",
        agqControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = TRUE,
          nAGQ = 3L,
          agqCenter = .r[[2]],
          sigdig = 8,
          maxOuterIterations = 1L,
          maxInnerIterations = 300L,
          outerOpt = .hook,
          rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
      .info <- paste(unlist(.r), collapse = " ")
      expect_gt(.fit$env$nAdjSeeded, 0L)
      expect_lt(max(abs(.st$g - .st$fd)) / max(abs(.st$fd)), 1e-4, label = .info)
      expect_equal(.st$g, .st$fd, tolerance = 1e-4, info = .info)
    }
  })

  test_that("an estimated lambda with M3 rows: FOCEI, FOCE and AGQ gradients are exact under both censOptions", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the exact censored determinant coefficients read y - f, so their lambda direction carries dy/dlambda
    .dc <- .d
    .dc$CENS <- ifelse(.dc$EVID == 0 & .dc$DV < 3, 1L, 0L)
    .dc$DV[.dc$CENS == 1L] <- 3
    .runs <- expand.grid(e = c("focei", "foce", "agq"), cens = c("gauss", "laplace"), stringsAsFactors = FALSE)
    for (.r in seq_len(nrow(.runs))) {
      .e <- c(.runs$e[.r], if (.runs$e[.r] == "foce") "0" else "1")
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .cases$boxCox(),
        .dc,
        .e[1],
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          nAGQ = if (.e[1] == "agq") 3L else 0L,
          interaction = .e[2] == "1",
          censOption = .runs$cens[.r],
          etaPolish = "none",
          sigdig = 8,
          maxOuterIterations = 0L,
          maxInnerIterations = 300L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
      .og <- function(th = .fit$theta) suppressMessages(suppressWarnings(nlmixr2ObjGrad(.fit, theta = th)))
      .g <- .og()
      expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
      .up <- .fit$theta
      .dn <- .fit$theta
      .up["lam"] <- .up["lam"] + 1e-4
      .dn["lam"] <- .dn["lam"] - 1e-4
      expect_equal(.g$gradient[["lam"]], (.og(.up)$objective - .og(.dn)$objective) / 2e-4, tolerance = 1e-4)
    }
  })
})
