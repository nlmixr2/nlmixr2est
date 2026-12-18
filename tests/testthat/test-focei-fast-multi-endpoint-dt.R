nmTest({
  # fast = TRUE with two endpoints, one of them a closed-form log-density (dt(), dcauchy(),
  # dnorm()), gave a wrong objective when the larger peer model sized the shared odeSwap
  # pool (#1635).  The fast objective must equal the fast = FALSE one.
  .m <- function(err) {
    f <- function() {
      ini({
        tktr <- log(1); tka <- log(1); tcl <- log(0.1); tv <- log(10)
        eta.ka ~ 0.5; eta.cl ~ 0.1; eta.v ~ 0.1
        prop.err <- 0.1; pkadd.err <- 0.1
        temax <- logit(0.8); tec50 <- log(0.5); tkout <- log(0.05); te0 <- log(100)
        eta.e0 ~ 0.1; pdadd.err <- 10
      })
      model({
        ktr <- exp(tktr); ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        emax <- expit(temax); ec50 <- exp(tec50); kout <- exp(tkout); e0 <- exp(te0 + eta.e0)
        DCP <- center / v; PD <- 1 - emax * DCP / (ec50 + DCP); effect(0) <- e0; kin <- e0 * kout
        d / dt(depot) <- -ktr * depot; d / dt(gut) <- ktr * depot - ka * gut
        d / dt(center) <- ka * gut - cl / v * center; d / dt(effect) <- kin * PD - kout * effect
        cp <- center / v
        cp ~ prop(prop.err) + add(pkadd.err)
        .err
      })
    }
    body(f) <- eval(substitute(substitute(b, list(.err = err)), list(b = body(f))))
    f
  }
  .dat <- nlmixr2data::warfarin[nlmixr2data::warfarin$id %in% unique(nlmixr2data::warfarin$id)[1:10], ]
  .obj <- function(m, fast) {
    .ctl <- foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = fast,
      maxOuterIterations = 0L,
      sigdig = 8
    )
    suppressMessages(nlmixr2(m, .dat, "focei", .ctl))$objf
  }
  .errs <- list(
    dt = quote(effect ~ add(pdadd.err) + dt(5) | pca),
    dcauchy = quote(effect ~ add(pdadd.err) + dcauchy() | pca),
    dnorm = quote(effect ~ add(pdadd.err) + dnorm() | pca)
  )
  for (.n in names(.errs)) {
    test_that(paste0("fast = TRUE objective equals fast = FALSE: PK + ", .n, "() endpoint (#1635)"), {
      .m1 <- .m(.errs[[.n]])
      .off <- .obj(.m1, FALSE)
      .on <- .obj(.m1, TRUE)
      expect_true(is.finite(.off))
      expect_equal(.on, .off, tolerance = 1e-8)
    })
  }
})
