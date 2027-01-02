# Analytic FOCEI outer gradient (foceiControl(fast=TRUE)): the analytic gradient
# agrees with central differences of the objective, a fast fit matches a
# finite-difference fit, out-of-scope models fall back transparently, and the
# fast/derivative-free control defaults behave.
#
# Weekly-batched via .slowBatches in tests/testthat.R -- do NOT add skip_on_ci().
# The weekly runner also sets CI=true, so skip_on_ci() here would skip these
# everywhere and leave the fast/analytic-gradient path with no CI coverage.

nmTest({
  .fast_one_cmt <- function() {
    ini({
      tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5)
      eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot)  <- -ka * depot
      d/dt(center) <-  ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  test_that("fast=TRUE control defaults: outerOpt + derivative-free downgrade", {
    expect_equal(foceiControl()$outerOpt, -1L)
    expect_equal(foceiControl()$outerOptTxt, "bobyqa")
    expect_equal(foceiControl(fast = TRUE)$outerOpt, -1L)
    expect_equal(foceiControl(fast = TRUE)$outerOptTxt, "trust")
    # trust is the fast FOCEi and FOCE default (#2099); AGQ and adjointGrad keep nlminb
    expect_equal(foceiControl(fast = TRUE, interaction = FALSE)$outerOptTxt, "trust")
    expect_equal(foceControl(fast = TRUE)$outerOptTxt, "trust")
    expect_equal(foceiControl(fast = TRUE, nAGQ = 2)$outerOptTxt, "nlminb")
    # the mu-referenced family has no analytic outer Hessian, so keeps nlminb (#2136)
    expect_equal(foceiControl(fast = TRUE, muModel = "lin")$outerOptTxt, "nlminb")
    expect_equal(mfoceiControl(fast = TRUE)$outerOptTxt, "nlminb")
    expect_equal(.foceiFastCtl(list(mfoceiControl()), mfoceiControl)$outerOptTxt, "nlminb")
    expect_equal(mfoceiControl(fast = TRUE, outerOpt = "trust")$outerOptTxt, "trust")
    expect_equal(.foceiFamilyControlAs(foceiControl(fast = TRUE), "mfoceiControl")$outerOptTxt, "nlminb")
    expect_equal(
      .foceiFamilyControlAs(foceiControl(fast = TRUE, outerOpt = "trust"), "mfoceiControl")$outerOptTxt,
      "trust"
    )
    expect_equal(foceiControl(fast = TRUE, adjointGrad = TRUE)$outerOptTxt, "nlminb")
    # a defaulted trust goes back to bobyqa when the fit is downgraded
    expect_equal(.foceiDowngradeFast(foceiControl(fast = TRUE))$outerOptTxt, "bobyqa")
    # a fast foceiControl() given to est="foce" re-defaults for that method
    .re <- function(ctl, f) do.call(f, .foceiDropDefaultOuterOpt(ctl))
    expect_equal(.re(foceiControl(fast = TRUE), foceControl)$outerOptTxt, "trust")
    .agq <- .foceiDropDefaultOuterOpt(foceiControl(fast = TRUE, nAGQ = 2))
    .agq$nAGQ <- 0L
    expect_equal(do.call(foceControl, .agq)$outerOptTxt, "trust")
    expect_true(.re(foceiControl(fast = TRUE), foceControl)$fast)
    expect_equal(.re(foceiControl(fast = TRUE, outerOpt = "trust"), foceControl)$outerOptTxt, "trust")
    expect_true(foceiControl(fast = TRUE)$fast)
    expect_false(foceiControl()$fast)
    # an explicit outerOpt still wins under fast
    expect_equal(foceiControl(fast = TRUE, outerOpt = "nlminb")$outerOpt, -1L)
    expect_equal(foceiControl(fast = TRUE, outerOpt = "lbfgsb3c")$outerOpt, 1L)
    # a defaulted rel.tol tightens under fast, follows a *f wrapper and a downgrade
    expect_equal(foceiControl()$rel.tol, 1e-3)
    expect_equal(foceiControl(fast = TRUE)$rel.tol, 1e-5)
    expect_equal(foceiControl(fast = TRUE, rel.tol = 1e-4)$rel.tol, 1e-4)
    expect_equal(.foceiFastCtl(list(foceiControl()), foceiControl)$rel.tol, 1e-5)
    expect_equal(.foceiFastCtl(list(foceiControl(rel.tol = 1e-3)), foceiControl)$rel.tol, 1e-3)
    expect_equal(.foceiDowngradeFast(foceiControl(fast = TRUE))$rel.tol, 1e-3)
    # a defaulted optimizer re-defaults under a *f wrapper; an explicit one is kept
    expect_equal(.foceiFastCtl(list(foceiControl()), foceiControl)$outerOptTxt, "trust")
    expect_equal(
      .foceiFastCtl(list(foceiControl(outerOpt = "nlminb")), foceiControl)$outerOptTxt,
      "nlminb"
    )
    # derivative-free outerOpt + fast -> fast cleared with a warning
    expect_warning(.c <- foceiControl(fast = TRUE, outerOpt = "bobyqa"), "derivative-free")
    expect_false(.c$fast)
  })

  test_that("analytic outer gradient matches central differences (theta + sigma)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # posthoc (eta*-only) at deliberately off initials so gradients are large-signal
    off <- function() {
      ini({ tka <- 0.2; tcl <- 1.2; tv <- 3.2; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.9 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) })
    }
    d <- nlmixr2data::theo_sd
    ph <- suppressMessages(nlmixr2(
      off,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L
      )
    ))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g))
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L)
      )))$objf
    }
    h <- 1e-3
    ## cached: the reference is a property of the model/data/theta, not of the
    ## gradient implementation -- see helper-gradref.R
    fd <- .gradRef("focei-theta-sigma", function() {
      vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
    })
    # large-signal gradients: analytic vs central-difference within 1% relative
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.01)
  })

  test_that("analytic gradient of a combined error declared prop first matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # the augmented model emits its residual derivative columns in ini() order and the
    # kernel's sigma slots run additive first; with prop.sd declared first each sigma
    # gradient read the other's column.  Tight tolerances keep the central differences
    # free of inner-problem noise (at sigdig 4 tka's differs from the exact value by 2.5).
    propFirst <- function() {
      ini({ tka <- 0.2; tcl <- 1.2; tv <- 3.2; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; prop.sd <- 0.2; add.sd <- 0.5 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })
    }
    d <- nlmixr2data::theo_sd
    .ctl <- function(fast) {
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = fast,
        sigdig = 8,
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12),
        maxOuterIterations = 0L,
        maxInnerIterations = 300L
      )
    }
    ph <- suppressMessages(nlmixr2(propFirst, d, "focei", .ctl(TRUE)))
    g <- .foceiGradDirect(ph)
    expect_identical(names(g)[4:5], c("prop.sd", "add.sd"))
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(ui2, d, "focei", .ctl(FALSE))))$objf
    }
    h <- 1e-3
    fd <- .gradRef("focei-combined-prop-first", function() {
      vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
    })
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 1e-3)
    # and the estimation steps on it: one fast iteration from either ini() order lands on
    # the same estimates
    addFirst <- function() {
      ini({ tka <- 0.2; tcl <- 1.2; tv <- 3.2; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.5; prop.sd <- 0.2 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })
    }
    # tight ODE tolerances (sensitivities too): at liblsoda's defaults the two ini() orders
    # can take different step / method-switch paths
    .one <- foceiControl(
      print = 0L,
      covMethod = "",
      fast = TRUE,
      maxOuterIterations = 1L,
      calcTables = FALSE,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    )
    .a <- suppressMessages(suppressWarnings(nlmixr2(addFirst, d, "focei", .one)))
    .p <- suppressMessages(suppressWarnings(nlmixr2(propFirst, d, "focei", .one)))
    expect_equal(.p$theta[names(.a$theta)], .a$theta, tolerance = 1e-10)
    # trust's Hessian is assembled in a different order, so allow rounding
    expect_equal(.p$objf, .a$objf, tolerance = 1e-8)
  })

  test_that("estimated boxCox/yeoJohnson lambda: analytic gradient matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # both-sides transform with an ESTIMATED lambda: lambda is a theta-like direction
    # (df'/dlambda) plus the DV-transform residual chain (dy'/dlambda) and the -2 log|J|
    # Jacobian.  Off initials so every gradient (incl. lambda) is large-signal.
    d <- nlmixr2data::theo_sd
    mkBox <- function() {
      ini({ tka <- 0.15; tcl <- 1.25; tv <- 3.15; eta.ka ~ 0.5; eta.cl ~ 0.25; eta.v ~ 0.1
            add.sd <- 0.75; lambda <- c(-1, 0.7, 2) })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) + boxCox(lambda) })
    }
    mkYj <- function() {
      ini({ tka <- 0.15; tcl <- 1.25; tv <- 3.15; eta.ka ~ 0.5; eta.cl ~ 0.25; eta.v ~ 0.1
            add.sd <- 0.75; lambda <- c(-1, 0.7, 2) })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ add(add.sd) + yeoJohnson(lambda) })
    }
    chk <- function(mk, est, nm) {
      ph <- suppressMessages(nlmixr2(
        mk,
        d,
        est,
        foceiControl(
          print = 0L,
          covMethod = "",
          fast = TRUE,
          sigdig = 4,
          maxOuterIterations = 0L,
          maxInnerIterations = 300L
        )
      ))
      g <- .foceiGradDirect(ph)
      expect_false(is.null(g))
      base <- fixef(ph)
      ofvAt <- function(nm, val) {
        ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
        suppressMessages(suppressWarnings(nlmixr2(
          ui2,
          d,
          est,
          foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L)
        )))$objf
      }
      h <- 1e-3
      ## cached: the reference is a property of the model/data/theta, not of the
      ## gradient implementation -- see helper-gradref.R.  The key carries `est`:
      ## FOCE and FOCEI minimize different objectives, so they cannot share one.
      fd <- .gradRef(paste0("lambda-boxcox-yeojohnson-", nm, "-", est), function() {
        vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
      })
      expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.01, info = paste(nm, est))
    }
    chk(mkBox, "focei", "boxcox")
    chk(mkYj, "focei", "yeojohnson")
    ## FOCE restored: it was dropped as out of scope (#836), but that decline was
    ## measured before the shared ODE solve pool fix (#839) and no longer holds.
    chk(mkBox, "foce", "boxcox")
    chk(mkYj, "foce", "yeojohnson")
  })

  test_that("analytic outer gradient matches FD for a covariate model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # a covariate (wtCl*WT) in the structural model: exercises the covariate direction
    # and the param() covariate declaration in the augmented outer model
    .testSeed(1)
    d <- do.call(
      rbind,
      lapply(1:12, function(i) {
        data.frame(
          ID = i,
          TIME = c(0, .5, 1, 2, 4, 8),
          EVID = c(101, 0, 0, 0, 0, 0),
          AMT = c(100, 0, 0, 0, 0, 0),
          DV = c(NA, 8, 9, 7, 4, 1) + rnorm(6, 0, .3),
          WT = runif(1, 50, 90)
        )
      })
    )
    covm <- function() {
      ini({ tka <- 0.2; tcl <- 1.2; tv <- 3.2; wtCl <- 0.01; eta.cl ~ 0.3; prop.sd <- 0.2 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl + wtCl * WT); v <- exp(tv)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ prop(prop.sd) })
    }
    ph <- suppressMessages(suppressWarnings(nlmixr2(
      covm,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 200L
      )
    )))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g))
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 200L)
      )))$objf
    }
    h <- 1e-3
    ## cached: the reference is a property of the model/data/theta, not of the
    ## gradient implementation -- see helper-gradref.R
    fd <- .gradRef("covariate-model", function() {
      vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
    })
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.01)
  })

  test_that("a covariate coefficient also used in another line keeps its own direction", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # wtcl is mu-referenced in cl and also moves q, so d(objf)/d(wtcl) is not the
    # WT-scaled eta.cl direction: the coefficient must be integrated, not reused
    shared <- function() {
      ini({
        tka <- 0.3; tcl <- 1.1; tv <- 3.3; wtcl <- 0.5
        eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
        v <- exp(tv + eta.v)
        q <- 2 * exp(wtcl * log(WT / 70))
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / 20 * peri
        d/dt(peri) <- q / v * center - q / 20 * peri
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    u <- nlmixr2(shared)
    dirs <- c("ETA_1_", "ETA_2_", "THETA_4_")
    expect_false("THETA_4_" %in% names(.foceiAnalyticCovDirMap(u, dirs)))
    ctl <- function(...) {
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 1000L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
        ...
      )
    }
    f <- suppressMessages(suppressWarnings(
      nlmixr2(u, nlmixr2data::theo_sd, "focei", ctl(fast = TRUE))
    ))
    g <- .foceiGradDirect(f)
    expect_false(is.null(g))
    ofvAt <- function(w) {
      uw <- suppressMessages(rxode2::ini(u, wtcl = w))
      suppressMessages(suppressWarnings(
        nlmixr2(uw, nlmixr2data::theo_sd, "focei", ctl())
      ))$objf
    }
    h <- 1e-3
    fd <- (ofvAt(0.5 + h) - ofvAt(0.5 - h)) / (2 * h)
    expect_equal(unname(g[["wtcl"]]), fd, tolerance = 1e-3)
  })

  test_that("a mu-referenced theta also used in another line keeps its own direction", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # tcl also moves q, so d(objf)/d(tcl) is not the eta.cl direction
    shared <- function() {
      ini({
        tka <- 0.3; tcl <- 1.1; tv <- 3.3
        eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        q <- 2 * exp(tcl)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / 20 * peri
        d/dt(peri) <- q / v * center - q / 20 * peri
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    u <- nlmixr2(shared)
    expect_equal(.foceiSharedThetas(u), "tcl")
    ctl <- function(...) {
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 1000L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
        ...
      )
    }
    f <- suppressMessages(suppressWarnings(
      nlmixr2(u, nlmixr2data::theo_sd, "focei", ctl(fast = TRUE))
    ))
    g <- .foceiGradDirect(f)
    expect_false(is.null(g))
    ofvAt <- function(w) {
      uw <- suppressMessages(rxode2::ini(u, tcl = w))
      suppressMessages(suppressWarnings(
        nlmixr2(uw, nlmixr2data::theo_sd, "focei", ctl())
      ))$objf
    }
    h <- 1e-3
    fd <- (ofvAt(1.1 + h) - ofvAt(1.1 - h)) / (2 * h)
    expect_equal(unname(g[["tcl"]]), fd, tolerance = 1e-3)
  })

  test_that("a theta mu-referencing two etas gets its own direction and matches FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # tx is the mu-reference of both eta.cl and eta.v, so d(objf)/d(tx) is neither eta column;
    # the covariate b on tx cannot reuse an eta direction either (which eta is ambiguous)
    sharedMu <- function() {
      ini({
        tka <- 0.3; tx <- 2; b <- 0.5
        eta.cl ~ 0.3; eta.v ~ 0.1
        add.sd <- 0.8
      })
      model({
        ka <- exp(tka)
        cl <- exp(tx + eta.cl)
        v <- exp(tx + eta.v + b * log(WT / 70))
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    u <- nlmixr2(sharedMu)
    expect_identical(.foceiEtaThetaMap(u)$thetaForEta, c("tx", "tx"))
    expect_false("THETA_3_" %in% names(.foceiAnalyticCovDirMap(u, c("ETA_1_", "ETA_2_", "THETA_2_", "THETA_3_"))))
    ctl <- function(...) {
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 1000L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
        ...
      )
    }
    f <- suppressMessages(suppressWarnings(
      nlmixr2(u, nlmixr2data::theo_sd, "focei", ctl(fast = TRUE))
    ))
    g <- .foceiGradDirect(f)
    expect_false(is.null(g))
    expect_gt(f$env$nAnalyticGradDirect, 0)
    ofvAt <- function(nm, w) {
      uw <- suppressMessages(do.call(rxode2::ini, c(list(u), stats::setNames(list(w), nm))))
      suppressMessages(suppressWarnings(
        nlmixr2(uw, nlmixr2data::theo_sd, "focei", ctl())
      ))$objf
    }
    h <- 1e-3
    for (nm in c("tx", "tka", "b")) {
      w <- u$iniDf$est[u$iniDf$name == nm]
      fd <- (ofvAt(nm, w + h) - ofvAt(nm, w - h)) / (2 * h)
      expect_equal(unname(g[[nm]]), fd, tolerance = 1e-3)
    }
  })

  test_that("a use inside an if() block blocks the covariate direction reuse", {
    # q is built from `qLine`; THETA_4_ is wtcl in every variant
    mk <- function(
      qLine,
      clLine = quote(cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))),
      kaLine = quote(ka <- exp(tka))
    ) {
      f <- function() {
        ini({
          tka <- 0.3; tcl <- 1.1; tv <- 3.3; wtcl <- 0.5
          eta.cl ~ 0.3; eta.v ~ 0.1
          add.sd <- 0.8
        })
        model({
          KALINE
          CLLINE
          v <- exp(tv + eta.v)
          q <- 2
          QLINE
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / 20 * peri
          d/dt(peri) <- q / v * center - q / 20 * peri
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
      b <- do.call(substitute, list(body(f), list(KALINE = kaLine, CLLINE = clLine, QLINE = qLine)))
      body(f) <- b
      suppressMessages(f())
    }
    dirs <- c("ETA_1_", "ETA_2_", "THETA_2_", "THETA_4_")
    reused <- function(u) "THETA_4_" %in% names(.foceiAnalyticCovDirMap(u, dirs))
    # control: q does not depend on wtcl, eta.cl or tcl -> reuse
    expect_true(reused(mk(quote(if (WT > 70) q <- 3))))
    # the coefficient inside the if()
    expect_false(reused(mk(quote(if (WT > 70) q <- 2 * exp(wtcl * log(WT / 70))))))
    # the linked eta inside the if()
    expect_false(reused(mk(quote(if (WT > 70) q <- 2 * exp(eta.cl)))))
    # eta-less parameter: the structural theta inside the if()
    expect_false(reused(mk(
      quote(if (WT > 70) q <- 2 * exp(tcl)),
      quote(cl <- exp(tcl + wtcl * log(WT / 70))),
      quote(ka <- exp(tka + eta.cl))
    )))
  })

  test_that("analytic outer gradient matches FD for a multiple-endpoint model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # Two modeled endpoints (PK cp + PD pca).  These pool: the augmented model sizes
    # the shared solve, and OdeSwapCmtScope re-bases the CMT covariate to each peer's
    # own basis while it reads (rxode2 normalizes CMT with the COMPILING model's
    # sensitivity count, so one translated table cannot serve peers of different
    # sensitivity depth).  Without that re-base every endpoint branch of the inner
    # model missed and the EBEs collapsed to ~0 -- see plans/dry-ode-swap-phaseC.md.
    d <- nlmixr2data::warfarin
    pkpd <- function() {
      ini({ tka <- 0.5; tcl <- -2; tv <- 2; emax <- 2; ec50 <- 1; add.pk <- 1; add.pd <- 3; eta.cl ~ 0.1 })
      model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; pca <- emax * cp / (ec50 + cp)
              cp ~ add(add.pk) | cp
              pca ~ add(add.pd) | pca })
    }
    ph <- suppressMessages(suppressWarnings(nlmixr2(
      pkpd,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 100L
      )
    )))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g))
    ## the mechanism: a multi-endpoint model really does pool now
    expect_identical(.odeSwapInfo()$poolName, "outer")
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 100L)
      )))$objf
    }
    h <- 1e-3
    ## cached: the reference is a property of the model/data/theta, not of the
    ## gradient implementation -- see helper-gradref.R
    fd <- .gradRef("multiple-endpoint", function() {
      vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
    })
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.01)
  })

  test_that("a domain-clamped lnorm prediction falls back to per-subject FD (#867)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # theo_sd ships an EVID==0, TIME==0 observation for every subject; a depot model
    # predicts center == 0 there, so a log/lnorm transform-both-sides endpoint's
    # untransformed prediction is non-positive at that row.  rxode2 floors the
    # transformed prediction at a constant there, so the OBJECTIVE is locally
    # constant, but the augmented outer model keeps differentiating the unclamped
    # expression -- the analytic gradient stopped being the gradient of the
    # objective actually minimized (nlmixr2/nlmixr2est#867).
    mLnorm <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; prop.sd <- 0.7
            eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
              cp <- center / v; cp ~ lnorm(prop.sd) })
    }
    d <- nlmixr2data::theo_sd
    ph <- suppressMessages(nlmixr2(
      mLnorm,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L
      )
    ))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g))
    # every one of the 12 subjects carries a TIME==0 row here, so every subject's
    # analytic column is declined in favor of the per-subject finite difference --
    # a fit that silently kept the (wrong) analytic column would also "look done",
    # so assert the fallback was actually taken.
    expect_gt(as.integer(ph$env$nOuterFdInd), 0L)
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L)
      )))$objf
    }
    h <- 1e-3
    ## cached: the reference is a property of the model/data/theta, not of the
    ## gradient implementation -- see helper-gradref.R.  This objective has a real
    ## kink at the domain boundary (all 12 subjects clamp at TIME==0), so agreement
    ## here is looser than the smooth-objective tests above -- before the fix tv's
    ## analytic/FD ratio was sign-flipped (-6.07), not merely noisy.  Regenerated for #2055:
    ## the old reference differenced an objective whose etas never left 0 (0/0 sensitivity).
    fd <- .gradRef("lnorm-domain-clamp-867", function() {
      vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
    })
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.2)
  })

  test_that("fast=TRUE fit matches the finite-difference fit", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    ## cached fast=FALSE reference -- the fd estimation path is exercised in its own
    ## tests; here it only supplies the target (see helper-gradref.R)
    f0 <- .numRef("fit-fd-one-cmt-focei", function() {
      .f <- suppressMessages(nlmixr2(.fast_one_cmt, d, "focei", foceiControl(print = 0L, covMethod = "", fast = FALSE)))
      list(objf = .f$objf, fixef = unname(fixef(.f)))
    })
    fF <- suppressMessages(nlmixr2(
      .fast_one_cmt,
      d,
      "focei",
      foceiControl(print = 0L, covMethod = "", sigdig = 5, fast = TRUE)
    ))
    expect_equal(fF$objf, f0$objf, tolerance = 0.02)
    expect_equal(unname(fixef(fF)), f0$fixef, tolerance = 1e-2)
    # the analytic gradient must actually be CONSUMED by the optimizer (a fit that
    # silently falls back to FD also "matches", so assert usage directly)
    .gt <- fF$parHistData$type
    expect_gt(sum(.gt == "Analytic Gradient"), 0)
    expect_equal(sum(.gt %in% c("Gill83 Gradient", "Mixed Gradient", "Forward Difference", "Central Difference")), 0)
    expect_match(fF$extra, "grad: analytic")
    # ... with the omega derivatives from the closed-form omega map
    expect_identical(fF$env$omegaGradFast, 1L)
    # the objective through the rxSymInvChol handle: the gradient still reads the map, same fit
    fH <- withr::with_envvar(
      c(NLMIXR2_NO_FAST_OMEGA = "1"),
      suppressMessages(nlmixr2(
        .fast_one_cmt,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 5, fast = TRUE)
      ))
    )
    expect_identical(fH$env$omegaGradFast, 1L)
    expect_gt(sum(fH$parHistData$type == "Analytic Gradient"), 0)
    expect_equal(fH$objf, fF$objf, tolerance = 1e-4)
    expect_equal(unname(fixef(fH)), unname(fixef(fF)), tolerance = 1e-3)
  })

  test_that("modeled dosing parameters (f/lag) use jump sensitivities and match FD", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    # bioavailability f() and absorption lag() modeled on theta/eta: the outer gradient
    # (and its EBE derivative) needs the dose-based second-order jump sensitivities.
    mDose <- function() {
      ini({ tka <- 0.3; tcl <- 1.1; tv <- 3.3; tf <- 0.1; tl <- -1.5
            eta.ka ~ 0.4; eta.cl ~ 0.2; eta.f ~ 0.1; add.sd <- 0.6 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
              fdepot <- exp(tf + eta.f); ld <- exp(tl)
              d/dt(depot) <- -ka * depot; f(depot) <- fdepot; lag(depot) <- ld
              d/dt(center) <- ka * depot - cl / v * center; cp <- center / v; cp ~ add(add.sd) })
    }
    ph <- suppressMessages(suppressWarnings(nlmixr2(
      mDose,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L
      )
    )))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g)) # jump sensitivities keep it in scope
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L)
      )))$objf
    }
    h <- 1e-3
    ## cached: the reference is a property of the model/data/theta, not of the
    ## gradient implementation -- see helper-gradref.R
    fd <- .gradRef("modeled-dosing-f-lag", function() {
      vapply(names(base), function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h), numeric(1))
    })
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.02)
  })

  test_that("mceta=-2 (Eq-48) is the default and all fast mceta modes agree", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    expect_equal(foceiControl()$mceta, -2L) # new global default
    d <- nlmixr2data::theo_sd
    ofv <- vapply(
      c(-2L, -1L, 0L),
      function(mc) {
        suppressMessages(nlmixr2(
          .fast_one_cmt,
          d,
          "focei",
          foceiControl(print = 0L, covMethod = "", fast = TRUE, mceta = mc)
        ))$objf
      },
      numeric(1)
    )
    # Eq-48 extrapolation / jump / reset must all reach the same optimum
    expect_equal(ofv[1], ofv[2], tolerance = 0.02)
    expect_equal(ofv[1], ofv[3], tolerance = 0.02)
    # mceta=-2 with fast=FALSE degrades to keep-last-eta (no analytic sensitivity) and fits
    f <- suppressMessages(nlmixr2(
      .fast_one_cmt,
      d,
      "focei",
      foceiControl(print = 0L, covMethod = "", fast = FALSE, mceta = -2L)
    ))
    expect_true(is.finite(f$objf))
  })

  test_that("linCmt() keeps fast=TRUE with second-order reads, else downgrades it", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    lin <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; eta.ka ~ 0.6 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl); v <- exp(tv); linCmt() ~ add(add.sd) })
    }
    d <- nlmixr2data::theo_sd
    .msgs <- character(0)
    fF <- withCallingHandlers(
      suppressWarnings(nlmixr2(lin, d, "focei", foceiControl(print = 0L, covMethod = "", fast = TRUE))),
      message = function(m) {
        .msgs <<- c(.msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    if (.foceiLinCmtHasSecondOrder()) {
      # second-order linCmt() reads (#1498): the analytic gradient stays on
      expect_false(any(grepl("using fast = FALSE", .msgs)))
      expect_true(isTRUE(fF$foceiControl$fast))
    } else {
      # downgraded once, up front (not a per-iteration symengine rebuild + FD fallback)
      expect_true(any(grepl("using fast = FALSE", .msgs)))
      expect_false(isTRUE(fF$foceiControl$fast))
    }
    expect_true(is.finite(fF$objf))
  })

  test_that("FOCEI + prop(): analytic gradient matches central differences near the optimum", {
    skip_on_cran()
    # Exercises the (f,R) determinant chain d(dfr)/ddir = pfrf*a + pfRR*aR (foceiGradSubjectFR_)
    # for a prediction-dependent variance: aR = dR/ddir is nonzero only under FOCEI with
    # prop()/pow()/combined error, so additive error and every FOCE variant (frozen variance)
    # leave this path untested.  Data are simulated at the initial estimates, so the gradient
    # is evaluated near the optimum where the log|Ht| determinant term is a first-order
    # contributor -- the covariate test above sits far from the optimum, where a data-fit
    # gradient of ~5e4 masks a determinant error of several hundred percent.
    obsT <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 16, 24)
    m <- function() {
      ini({ tka <- log(1); tcl <- log(4); tv <- log(60)
            eta.ka ~ 0.09; eta.cl ~ 0.09; eta.v ~ 0.09
            prop.sd <- 0.1 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
              d/dt(depot) <- -ka * depot
              d/dt(center) <- ka * depot - (cl / v) * center
              cp <- center / v
              cp ~ prop(prop.sd) })
    }
    d <- do.call(
      rbind,
      lapply(1:40, function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, AMT = 100, DV = 0, EVID = 101),
          data.frame(ID = i, TIME = obsT, AMT = 0, DV = 0, EVID = 0)
        )
      })
    )
    # Etas and residuals come from threefry draws (rxnorm), not an rxSolve() simulation:
    # rxSolve's per-subject seeding moved between rxode2 versions and changed the data
    # under the cached reference (#1690).
    .draw <- rxode2::rxWithSeed(7001, {
      list(eta = rxode2::rxnorm(n = 40 * 3, sd = 0.3), eps = rxode2::rxnorm(n = nrow(d)))
    })
    eta <- matrix(.draw$eta, 40, 3)
    eps <- .draw$eps
    d$eta.ka <- eta[d$ID, 1]
    d$eta.cl <- eta[d$ID, 2]
    d$eta.v <- eta[d$ID, 3]
    sim <- rxode2::rxode2({
      ka <- exp(eta.ka)
      cl <- 4 * exp(eta.cl)
      v <- 60 * exp(eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - (cl / v) * center
      cp <- center / v
    })
    cp <- rxode2::rxSolve(sim, d, addDosing = TRUE, returnType = "data.frame")$cp
    d$DV <- cp * (1 + 0.1 * eps)
    d$DV[d$EVID != 0] <- 0
    d$eta.ka <- d$eta.cl <- d$eta.v <- NULL
    ph <- suppressMessages(suppressWarnings(nlmixr2(
      m,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 500L
      )
    )))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g))
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "focei",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 500L)
      )))$objf
    }
    # per-parameter step: a flat h=1e-3 perturbs prop.sd=0.1 by 1%, which leaves the central
    # difference itself carrying ~10% error
    ## cached: see helper-gradref.R
    fd <- .gradRef("focei-prop-near-optimum", function() {
      vapply(
        names(base),
        function(nm) {
          h <- 1e-3 * max(abs(base[[nm]]), 0.05)
          (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h)
        },
        numeric(1)
      )
    })
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.02)
  })
  test_that("FOCE inner Newton accepts a noise-floor stall without moving the gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # Issue #843.  FOCE's frozen-variance Newton drives |S| down until it hits the ODE
    # solve's own noise, then cannot reach convTol however it steps -- and the whole
    # gradient used to go to finite differences over a residual score of 1.5e-9.  It now
    # accepts the best iterate when the Newton DECREMENT (the objective it still has left
    # to give) is negligible.
    #
    # The stall is a mid-fit event, so force it here instead of hunting for the theta
    # that produces it: foceEbeTol both sets the unreachable score target and bounds the
    # decrement, so a tiny value makes every subject stall AND keeps the acceptance
    # meaningful.  Asserting only that the counter moved would prove the branch ran, never
    # that it was right, so the gradient is checked two ways -- against the non-stalling
    # run at the same theta, and against central differences.
    d <- nlmixr2data::theo_sd
    .at <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .fast_one_cmt,
        d,
        "foce",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L, ...)
      )))
    }
    # a target the solve reaches (the 1e-9 default can sit at its noise floor)
    # etaPolish = "none": the stall acceptance is the Newton's own path; with the default polish
    # ("newton") the same unreachable target is met by the polish and counts no stall
    # (5 stalls with "none" on main and here; "newton": 24 on main, 0 with the earlier stops)
    .ok <- .at(fast = TRUE, foceEbeTol = 1e-7, etaPolish = "none") # no stall
    .st <- .at(fast = TRUE, foceEbeTol = 1e-13, etaPolish = "none") # unreachable target: stalls, accepted
    # ...and a decrement bound nothing meets.  etaPolish shares that bound, so under
    # "newton" every subject fails the polish and the whole gradient declines instead.
    .no <- .at(fast = TRUE, foceEbeTol = 1e-30, etaPolish = "none")
    expect_equal(unname(.ok$env$nNewtonStall), 0L)
    expect_gt(unname(.st$env$nNewtonStall), 0L) # the acceptance really ran
    expect_equal(unname(.st$env$nFDGradFast), 0L) # ...and did not decline
    expect_equal(unname(.st$env$nNewtonFail[["maxit"]]), 0L)
    # The gate must still be able to say NO, or a regression that accepts everything
    # would look identical.  Same stall, decrement bound driven below anything the solve
    # can deliver: rejected, attributed to the Newton, and the rejected subjects are
    # finite-differenced on their own rather than declining the whole gradient.
    expect_equal(unname(.no$env$nNewtonStall), 0L)
    expect_gt(.no$env$nNewtonFail[["maxit"]], 0L)
    expect_equal(.no$env$nGradDecline[["newton"]], 0L)
    expect_equal(unname(.no$env$nOuterFdInd), .no$env$nNewtonFail[["maxit"]])
    expect_equal(.no$env$nNewtonFail[["singular"]], 0L) # rejected by the gate, not by Hf
    gOk <- .foceiGradDirect(.ok)
    gNo <- .foceiGradDirect(.no)
    expect_equal(length(gNo), length(gOk))
    expect_lt(max(abs(gNo - gOk) / pmax(abs(gOk), 1)), 0.05)
    gSt <- .foceiGradDirect(.st)
    expect_false(is.null(gOk))
    expect_false(is.null(gSt))
    # accepting at the noise floor must not move the gradient it hands back
    expect_equal(unname(gSt), unname(gOk), tolerance = 1e-6)
    # the default polish at the same unreachable target: no decline, same gradient
    .pol <- .at(fast = TRUE, foceEbeTol = 1e-13)
    expect_equal(unname(.pol$env$nFDGradFast), 0L)
    expect_equal(unname(.foceiGradDirect(.pol)), unname(gOk), tolerance = 1e-6)
    base <- fixef(.ok)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(.ok$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(
        ui2,
        d,
        "foce",
        foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L)
      )))$objf
    }
    # h = 1e-4, not the 1e-3 used elsewhere: at this theta a 1e-3 step on add.sd puts the
    # central difference 15% off its own h -> 0 limit (measured 4.88 at 1e-3 vs 4.247 at
    # 1e-4 and 4.249 analytic), identically so under est="focei" -- a step-size artifact
    # in the reference, not a property of FOCE.
    h <- 1e-4
    ## cached: a property of the model/data/theta, not of the gradient -- helper-gradref.R
    fd <- .gradRef("foce-newton-stall", function() {
      vapply(
        names(base),
        function(nm) {
          (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h)
        },
        numeric(1)
      )
    })
    expect_equal(unname(gSt[names(base)]), unname(fd), tolerance = 0.01)
    # at the fit's own EBEs, which the posthoc gradient no longer moves (#1057)
    expect_lt(max(abs(gNo[names(base)] - fd) / pmax(abs(fd), 1)), 0.05)
  })

  test_that("Omega derivatives come from the closed-form map: rxode2's values, and a zero inside a block", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .ui <- rxode2::rxUiDecompress(nlmixr2(.fast_one_cmt))
    rxode2::rxAssignControlValue(.ui, "fast", TRUE)
    for (.om in list(
      lotri::lotri(eta.ka ~ 0.6, eta.cl ~ 0.3, eta.v ~ 0.1),
      lotri::lotri(eta.ka + eta.cl + eta.v ~ c(0.6, 0.02, 0.3, 0.01, 0.03, 0.1))
    )) {
      .oe <- .foceiEstOmegaDeriv(.ui, .om)
      .rx <- rxode2::rxSymInvCholCreate(mat = .om, diag.xform = "sqrt")
      expect_equal(.oe$dOi, .rx$d.omegaInv, tolerance = 1e-12)
      expect_equal(.oe$tr28, as.numeric(.rx$tr.28), tolerance = 1e-12)
    }
    # a zero inside a block is a free cell of the block, not a refusal
    .oz <- .foceiEstOmegaDeriv(.ui, lotri::lotri(eta.ka + eta.cl + eta.v ~ c(0.6, 0.02, 0.3, 0, 0.03, 0.1)))
    expect_length(.oz$dOi, 6L)
  })
})
