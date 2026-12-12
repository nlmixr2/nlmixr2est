# The outer gradient asks foceiHessianOmega for the first derivatives of Omega^-1 only (the
# second derivatives, O(no^2 neta^3), were built and discarded); the covariance step still
# asks for both.  Neither result may move: baselines/omega-first-derivs.rds holds the analytic
# gradient (.foceiGradDirect) and the analytic covariance computed before the change, on a
# 3-eta and an 8-eta theo model with a WT slope (extra etas are nuisance random effects on
# ka/cl/v).  They matched identical() on the machine that made the baseline; across BLAS
# builds the last bits can differ, so the test allows 1e-10.

nmTest({
  test_that("outer gradient and analytic covariance are unchanged by first-derivative-only Omega^-1", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    mk <- function(n) {
      # 3 identifiable etas + (n-3) extra additive etas on cl/v/ka with a WT slope
      ex <- if (n > 3) paste0("eta.x", seq_len(n - 3)) else character()
      tgt <- c("cl", "v", "ka")
      ini <- c(
        "tka <- 0.2\ntcl <- 1.2\ntv <- 3.2\nwtcl <- 0.1\neta.ka ~ 0.6\neta.cl ~ 0.3\neta.v ~ 0.1",
        vapply(ex, function(e) paste0(e, " ~ 0.05"), ""),
        "add.sd <- 0.9"
      )
      add <- function(t) {
        i <- which(tgt == t)
        k <- ex[(seq_along(ex) - 1) %% 3 + 1 == i]
        if (length(k)) {
          paste0("\n", t, " <- ", t, "B * exp(", paste(k, collapse = " + "), ")")
        } else {
          paste0("\n", t, " <- ", t, "B")
        }
      }
      txt <- sprintf(
        "function() {\nini({\n%s\n})\nmodel({\nkaB <- exp(tka + eta.ka)\nclB <- exp(tcl + wtcl*(WT-70)/70 + eta.cl)\nvB <- exp(tv + eta.v)%s%s%s\nd/dt(depot) <- -ka*depot\nd/dt(center) <- ka*depot - cl/v*center\ncp <- center/v\ncp ~ add(add.sd)\n})\n}",
        paste(ini, collapse = "\n"),
        add("ka"),
        add("cl"),
        add("v")
      )
      eval(parse(text = txt, keep.source = TRUE))
    }
    d <- nlmixr2data::theo_sd
    ref <- readRDS(test_path("baselines", "omega-first-derivs.rds"))
    ctl <- function(cov) {
      foceiControl(
        print = 0L,
        covMethod = cov,
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L,
        calcTables = FALSE
      )
    }
    for (n in c(3, 8)) {
      f <- suppressMessages(suppressWarnings(nlmixr2(mk(n), d, "focei", ctl(""))))
      expect_equal(.foceiGradDirect(f), ref[[paste0("grad", n)]], tolerance = 1e-10)
      f2 <- suppressMessages(suppressWarnings(nlmixr2(mk(n), d, "focei", ctl("analytic"))))
      expect_equal(f2$cov, ref[[paste0("cov", n)]], tolerance = 1e-10)
    }
  })
})
