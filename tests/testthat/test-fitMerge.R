nmTest({
  test_that("the merges keep the fit's or the data's columns as named (#2652)", {
    dat <- nlmixr2data::theo_sd
    # the model calculates `v` too, between about 25 and 40
    dat$v <- 1000 + dat$ID
    dat$STUDY <- ifelse(dat$ID > 6, "b", "a")
    dat$ARM <- factor(ifelse(dat$ID %% 2 == 0, "x", "y"))
    dat$ROW <- seq_len(nrow(dat))

    fit <- .nlmixr(
      one.compartment,
      dat,
      "posthoc",
      control = list(print = 0),
      table = tableControl(keep = c("STUDY", "ARM"))
    )
    .isObs <- dat$EVID == 0

    for (.m in c("dataMergeLeft", "dataMergeRight", "dataMergeInner", "dataMergeFull")) {
      .d <- do.call(`$`, list(fit, .m))
      expect_true(all(.d$v > 1000), info = .m)
      expect_false(is.unsorted(.d$ROW), info = .m)
    }

    for (.m in c("fitMergeRight", "fitMergeInner")) {
      .d <- do.call(`$`, list(fit, .m))
      expect_equal(nrow(.d), sum(.isObs), info = .m)
      expect_equal(.d$v, fit$v, info = .m)
      expect_equal(.d$ROW, dat$ROW[.isObs], info = .m)
      expect_equal(as.character(.d$STUDY), dat$STUDY[.isObs], info = .m)
    }

    for (.m in c("fitMergeLeft", "fitMergeFull")) {
      .d <- do.call(`$`, list(fit, .m))
      expect_equal(nrow(.d), nrow(dat), info = .m)
      expect_equal(.d$v[.isObs], fit$v, info = .m)
      # the fit has no dosing records, so their record columns come from the data
      expect_equal(.d$TIME, dat$TIME, info = .m)
      expect_equal(.d$EVID, dat$EVID, info = .m)
      expect_equal(.d$AMT, dat$AMT, info = .m)
      expect_equal(.d$DV, dat$DV, info = .m)
      expect_equal(as.character(.d$STUDY), dat$STUDY, info = .m)
      expect_equal(as.character(.d$ARM), as.character(dat$ARM), info = .m)
      # but the data's `v` is not the model's `v`
      expect_true(all(is.na(.d$v[!.isObs])), info = .m)
      expect_true(all(is.na(.d$IPRED[!.isObs])), info = .m)
    }
  })
})
