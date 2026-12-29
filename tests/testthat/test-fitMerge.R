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

  test_that("the fitMerge data keep text, compartments and doses consistent (#2652)", {
    dat <- nlmixr2data::theo_sd
    .isObs <- dat$EVID == 0
    .fit <- function(model, data, ...) {
      .nlmixr(model, data, "posthoc", control = list(print = 0), table = tableControl(...))
    }

    # text in a column with a standard name is not returned as codes
    d1 <- dat
    d1$DVID <- ifelse(.isObs, "cp", "dose")
    f1 <- .fit(one.compartment, d1, keep = "DVID")
    expect_equal(as.character(f1$fitMergeLeft$DVID), d1$DVID)

    # the dosing records are in the fit, but not all of their values
    f2 <- .fit(one.compartment, dat, addDosing = TRUE)
    .d <- f2$fitMergeLeft
    expect_equal(nrow(.d), nrow(dat))
    expect_equal(.d$DV, dat$DV)
    expect_equal(.d$AMT, dat$AMT)
    expect_false(anyNA(.d$CMT))

    # a subject without observations keeps its ID
    d3 <- dat[dat$ID != 12 | dat$EVID != 0, ]
    f3 <- .fit(one.compartment, d3)
    for (.m in c("dataMergeLeft", "fitMergeLeft")) {
      expect_equal(as.character(do.call(`$`, list(f3, .m))$ID), as.character(d3$ID), info = .m)
    }

    # a value from the model is not mixed with a data column like it
    d4 <- dat
    d4$limit <- 0.1
    f4 <- .fit(rxode2::model(one.compartment, limit <- v * 2, append = TRUE), d4)
    expect_true(all(is.na(f4$fitMergeLeft$limit[!.isObs])))
    expect_equal(f4$fitMergeLeft$limit[.isObs], f4$limit)

    # a compartment number becomes the name that the fit uses
    m5 <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
        lsd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        lcp <- log(cp + 1)
        cp ~ add(add.sd)
        lcp ~ add(lsd)
      })
    }
    d5 <- dat
    d5$CMT <- ifelse(.isObs, 3, 1)
    d5b <- dat[.isObs, ]
    d5b$DV <- log(d5b$DV + 1)
    d5b$CMT <- 4
    d5 <- rbind(d5, d5b)
    d5 <- d5[order(d5$ID, d5$TIME, d5$CMT), ]
    f5 <- .fit(m5, d5)
    expect_equal(as.character(f5$fitMergeLeft$CMT), c("depot", "center", "cp", "lcp")[d5$CMT])
  })
})
