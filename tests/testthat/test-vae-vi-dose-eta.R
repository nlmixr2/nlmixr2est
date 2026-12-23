## An eta in f() or alag() reaches the prediction only through the doses.  The
## inner problem of vae, emvi and fbvi has to solve with the inner model's event
## ("jump") sensitivities, or the eta gradient lacks that part.

nmTest({
  .doseEtaMod <- function(prop) {
    .m <- if (prop == "f") {
      function() {
        ini({ tcl <- 0.5; tv <- 2; tka <- 0; tp <- -0.3; add.sd <- 0.3
          eta.cl ~ 0.06; eta.p ~ 0.09 })
        model({ cl <- exp(tcl + eta.cl); v <- exp(tv); ka <- exp(tka)
          d/dt(depot) <- -ka * depot
          d/dt(central) <- ka * depot - cl / v * central
          f(depot) <- exp(tp + eta.p)
          cp <- central / v; cp ~ add(add.sd) })
      }
    } else {
      function() {
        ini({ tcl <- 0.5; tv <- 2; tka <- 0; tp <- -1; add.sd <- 0.3
          eta.cl ~ 0.06; eta.p ~ 0.09 })
        model({ cl <- exp(tcl + eta.cl); v <- exp(tv); ka <- exp(tka)
          d/dt(depot) <- -ka * depot
          d/dt(central) <- ka * depot - cl / v * central
          alag(depot) <- exp(tp + eta.p)
          cp <- central / v; cp ~ add(add.sd) })
      }
    }
    rxode2::assertRxUi(.m)
  }

  .doseEtaDat <- function() {
    .t <- c(0.9, 1.9, 4.3, 7.7, 12.9, 14.6, 19.7)
    .dv <- c(3.6, 6.1, 6.3, 3.9, 4.6, 7.1, 4.2)
    do.call(
      rbind,
      lapply(1:3, function(i) {
        .d <- data.frame(
          ID = i,
          TIME = c(0, 12, .t),
          DV = c(NA, NA, .dv * (0.8 + 0.1 * i)),
          AMT = c(100, 80, 0 * .t),
          EVID = c(1, 1, 0 * .t),
          CMT = c(1, 1, 2 + 0 * .t)
        )
        .d[order(.d$TIME, -.d$EVID), ]
      })
    )
  }

  ## central differences of f() over every entry of the matrix x
  .fdMat <- function(f, x, h = 1e-4) {
    .g <- x
    for (.i in seq_along(x)) {
      .p <- .m <- x
      .p[.i] <- x[.i] + h
      .m[.i] <- x[.i] - h
      .g[.i] <- (f(.p) - f(.m)) / (2 * h)
    }
    .g
  }

  .eta <- matrix(c(-0.1, 0.05, 0.1, 0.2, -0.15, 0.1), 3, 2)
  .rx <- rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)

  for (.prop in c("f", "alag")) {
    test_that(paste0("vae: the inner eta gradient carries an eta on ", .prop, "()"), {
      .ctl <- vaeControl(rxControl = .rx)
      .vaeInnerSetup(.doseEtaMod(.prop), .doseEtaDat(), .eta, .ctl)
      on.exit(.vaeInnerFree(), add = TRUE)
      .an <- .vaeInnerEval(.eta, .ctl, grad = TRUE)$lp
      .fd <- .fdMat(function(x) sum(.vaeInnerEval(x, .ctl)$obj), .eta)
      expect_equal(.an, .fd, tolerance = 1e-4)
    })

    test_that(paste0("emvi/fbvi: the ELBO gradient carries an eta on ", .prop, "()"), {
      .ui <- .doseEtaMod(.prop)
      .dat <- .doseEtaDat()
      .prep <- .adviDataPrep(.ui, .dat)
      .adviInnerSetup(.ui, .dat, .eta, emviControl(rxControl = .rx))
      on.exit(.adviInnerFree(), add = TRUE)
      .th <- .prep$theta
      .lo <- log(.prep$omega)
      .mi <- as.integer(.prep$muRefThetaIdx)
      .eps <- matrix(c(0.3, -0.8, 0.5, -0.2, 0.9, -0.4), 3, 2)
      ## mean-field: log-sd per eta; full-rank: packed lower triangle
      .mf <- matrix(-2, 3, 2)
      .fr <- matrix(c(0.13, 0.02, 0.13), 3, 3, byrow = TRUE)
      for (.g in list(
        function(mu, th) adviElboGrad_(mu, .mf, th, .lo, .eps, .mi),
        function(mu, th) adviElboGradFR_(mu, .fr, th, .lo, .eps, .mi)
      )) {
        .a <- .g(.eta, .th)
        expect_equal(.a$gMu, .fdMat(function(x) .g(x, .th)$elbo, .eta), tolerance = 1e-4)
        ## tp gets its gradient from the eta score
        .k <- .mi[2]
        .fdTh <- .fdMat(function(x) .g(.eta, replace(.th, .k, x))$elbo, .th[.k])
        expect_equal(.a$gTheta[.k], unname(.fdTh), tolerance = 1e-4)
      }
    })
  }
})
