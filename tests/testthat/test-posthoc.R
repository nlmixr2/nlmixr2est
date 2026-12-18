nmTest({
  test_that("test that posthoc does the correct thing with one subject", {
    skip_on_cran()

    d <- readRDS(test_path("datos_pac.rds"))

    mod.dos.cmpt <- function() {
      ini({
        # *1* Efectos fijos "theta" + Error
        # A) Parametros poblacionales y su valor poblacional
        ltcl <- log(5.42*0.001) #Ln_Cl L/Dia
        ltv1 <- log(52.4*0.001) #Ln_v1 L
        ltQ <-  log(2.26*0.001) #Ln_Q  L/Dia
        ltv2 <- log(19.6*0.001) #Ln_v2 L
        # B) Variabilidad en las observaciones
        add.err  <- 0.15 #error_aditivo
        prop.err <- 0.15 #error_proporcional
        # *2* Efectos aleatorios "omega". Variabilidad entre sujetos "omega"
        # Variabilidad de los parametros poblacionales (varianza)
        eta.cl  ~ 0.3001**2 #eta_cl
        eta.v1  ~ 0.1255**2 #eta_v1
        eta.v2  ~ 0.5165**2 #eta_v2
      })
      model({
        # First parameters are defined in terms of the initial estimates
        # parameter names.
        cl <- exp(ltcl+LWT -0.313*LW65 -0.855*LALB41+ ATI*log(1.292)+ IMM*log(0.863)  + eta.cl)
        v1 <- exp(ltv1+LWT -0.233*LW65 +eta.v1)
        Q  <- exp(ltQ+LWT)
        v2 <- exp(ltv2 +LWT-0.588*LW65  +eta.v2)
        # After the differential equations are defined
        k <- cl/v1
        k12 <- Q/v1
        k21 <- Q/v2
        d/dt(central)  = -(k+k12)*central+k21*peripheral # masa (mg) de IFX en compart. central
        d/dt(peripheral) = k12*central-k21*peripheral    #Free Drug second compartment amount
        # And the concentration is then calculated
        conc=central/v1
        conc ~ add(add.err) + prop(prop.err)
      })
    }
    # Calculations required by the model of interest
    funcion_transf_logaritmica <- function(nombre_dataframe) {
      nombre_dataframe$LWT <- log(nombre_dataframe$WT)
      nombre_dataframe$LW65 <- log(nombre_dataframe$WT / 65)
      nombre_dataframe$LALB41 <- log(nombre_dataframe$ALB / 4.1)
      nombre_dataframe <- data.frame(nombre_dataframe)
    }

    d <- funcion_transf_logaritmica(d)

    f <- .nlmixr(mod.dos.cmpt, d, "posthoc", control = list(calcTables = FALSE))

    f2 <- suppressMessages(addTable(f))

    expect_false(all(f2$eta.cl == 0.0))
    expect_false(all(f2$eta.v1 == 0.0))
    expect_false(all(f2$eta.v2 == 0.0))
  })
})

nmTest({
  test_that("posthoc FOCE/FOCE+ report their own objective, not FOCEi (#1746)", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.3
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    .q <- function(ui, est, ctl) {
      suppressMessages(suppressWarnings(.nlmixr(ui, nlmixr2data::theo_sd, est, control = ctl)))
    }
    .zero <- list(print = 0, maxOuterIterations = 0L, covMethod = "", calcTables = FALSE)
    fit <- .q(one.cmt, "foce", list(print = 0, maxOuterIterations = 5L, covMethod = "", calcTables = FALSE))
    ui <- fit$finalUiEnv

    # the table step used to add a FOCEi row and report it
    ph <- .q(ui, "posthoc", list(print = 0))
    expect_identical(rownames(ph$objDf)[1], "FOCE")
    expect_identical(ph$ofvType, "foce")
    foce0 <- .q(ui, "foce", .zero)
    expect_equal(ph$objf, foce0$objf, tolerance = 1e-4)

    # the mu-referenced FOCE variants take the same table path (their mu
    # regression moves the thetas, so only the row is compared)
    ifoce0 <- .q(ui, "ifoce", c(.zero[-4], list(calcTables = TRUE)))
    expect_identical(rownames(ifoce0$objDf)[1], "FOCE")
    expect_identical(ifoce0$ofvType, "foce")

    # FOCE+
    php <- .q(ui, "posthoc", list(print = 0, foce = "foce+"))
    focep0 <- .q(ui, "focep", .zero)
    expect_identical(rownames(php$objDf)[1], "FOCE")
    expect_equal(php$objf, focep0$objf, tolerance = 1e-4)

    # FOCEi is unchanged
    phi <- .q(ui, "posthoc", list(print = 0, interaction = TRUE))
    focei0 <- .q(ui, "focei", .zero)
    expect_identical(rownames(phi$objDf)[1], "FOCEi")
    expect_equal(phi$objf, focei0$objf, tolerance = 1e-4)

    # the output pass that finalizes saem forces interaction = 0 but still adds FOCEi
    .saem <- .nlmixr(
      ui,
      nlmixr2data::theo_sd,
      "saem",
      control = saemControl(print = 0, nBurn = 10, nEm = 10),
      table = tableControl(cwres = TRUE)
    )
    expect_true(is.finite(.saem$objDf["FOCEi", "OBJF"]))

    # fo reports its FOCE posthoc row; its FO objective is a separate row
    fo0 <- .q(ui, "fo", .zero)
    expect_equal(fo0$objDf["FOCE", "OBJF"], foce0$objf, tolerance = 1e-4)
    expect_gt(abs(fo0$objDf["FO", "OBJF"] - foce0$objf), 1)
  })
})

test_that("posthoc keeps a focei-family control instead of resetting it (#1729)", {
  .ctl <- suppressMessages(getValidNlmixrControl(foceiControl(sigdig = 5, maxOuterIterations = 500L), "posthoc"))
  expect_s3_class(.ctl, "posthocControl", exact = TRUE)
  expect_equal(.ctl$interaction, 1L)
  expect_equal(.ctl$sigdig, 5)
  expect_identical(.ctl$maxOuterIterations, 0L)
  expect_message(
    getValidNlmixrControl(foceiControl(), "posthoc"),
    "converting foceiControl to posthocControl",
    fixed = TRUE
  )
  .ctl <- suppressMessages(getValidNlmixrControl(foceiControl(interaction = FALSE), "posthoc"))
  expect_equal(.ctl$interaction, 0L)
  # the method settings of the source control are kept
  .ctl <- suppressMessages(getValidNlmixrControl(focepControl(), "posthoc"))
  expect_equal(.ctl[c("interaction", "foce", "foceType")], focepControl()[c("interaction", "foce", "foceType")])
  # the mu-referenced regression would move the thetas posthoc evaluates at
  .ctl <- suppressMessages(getValidNlmixrControl(foceiControl(muModel = "lin"), "posthoc"))
  expect_identical(.ctl$muModel, "none")
  .ctl <- suppressMessages(getValidNlmixrControl(mfoceiControl(sigdig = 5), "posthoc"))
  expect_s3_class(.ctl, "posthocControl", exact = TRUE)
  expect_equal(.ctl$sigdig, 5)
  expect_identical(.ctl$muModel, "none")
  .ctl <- suppressMessages(getValidNlmixrControl(agqControl(nAGQ = 3), "posthoc"))
  expect_equal(.ctl$nAGQ, 3)
  # laplace is selected by the control's class; posthoc keeps it as a field (#1747)
  for (.c in c("laplaceControl", "mlaplaceControl", "ilaplaceControl")) {
    .ctl <- suppressMessages(getValidNlmixrControl(do.call(.c, list(sigdig = 5)), "posthoc"))
    expect_s3_class(.ctl, "posthocControl", exact = TRUE)
    expect_true(.ctl$laplace)
    expect_equal(.ctl$sigdig, 5)
    expect_identical(.ctl$muModel, "none")
  }
  expect_false(suppressMessages(getValidNlmixrControl(foceiControl(), "posthoc"))$laplace)
  # a stieltjes control keeps its quadrature; its first stage does not apply (#1747)
  .st <- stieltjesControl(stage1 = "foce", agqGrid = c(5, 2, 0.5, 0.95), sigdig = 5)
  .ctl <- suppressMessages(getValidNlmixrControl(.st, "posthoc"))
  expect_s3_class(.ctl, "posthocControl", exact = TRUE)
  expect_null(.ctl$stage1)
  .f <- c("nAGQ", "agqRule", "agqGrid", "agqCenter", "interaction", "sigdig")
  expect_equal(.ctl[.f], .st[.f])
  expect_false(.ctl$laplace)
  expect_false(posthocControl()$laplace)
  expect_true(getValidNlmixrControl(posthocControl(laplace = TRUE), "posthoc")$laplace)
  expect_error(posthocControl(laplace = NA))
  # the foceiControl that runs posthoc does not carry the field
  .env <- new.env()
  .env$posthocControl <- posthocControl(laplace = TRUE)
  expect_null(.posthocToFoceiControl(.env, assign = FALSE)$laplace)
  # unrelated controls still fall back to the default
  expect_message(.ctl <- getValidNlmixrControl(saemControl(), "posthoc"), "invalid control")
  expect_equal(.ctl$interaction, 0L)
  expect_equal(suppressMessages(getValidNlmixrControl(NULL, "posthoc"))$interaction, 0L)
})

nmTest({
  test_that("posthoc with a FOCEi fit's own control reproduces its objective (#1729)", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.3
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    fit <- .nlmixr(one.cmt, nlmixr2data::theo_sd, "focei", control = foceiControl(print = 0, covMethod = ""))
    expect_equal(fit$control$interaction, 1L)
    ph <- suppressMessages(.nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = fit$control))
    expect_equal(ph$control$interaction, 1L)
    expect_equal(ph$objf, fit$objf, tolerance = 1e-3)
    phFoce <- suppressMessages(.nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = list(print = 0)))
    # the FOCE objective of this near-additive fit sits 0.087 away (0.0873 with a tight inner solve)
    expect_gt(abs(phFoce$objf - fit$objf), 0.05)
    expect_lt(abs(ph$objf - fit$objf), 0.01)
    # an agq fit's own control keeps its quadrature settings, so posthoc matches
    .fit <- .nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      "agq",
      control = list(print = 0, covMethod = "", maxOuterIterations = 5L)
    )
    .ph <- suppressMessages(.nlmixr(.fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = .fit$control))
    expect_equal(.ph$control$nAGQ, .fit$control$nAGQ)
    expect_equal(.ph$objf, .fit$objf, tolerance = 1e-3)
  })

  test_that("posthoc with a Laplace fit's own control reproduces its objective (#1747)", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    fit <- .nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      "laplace",
      control = list(print = 0, covMethod = "", maxOuterIterations = 10L)
    )
    ph <- suppressMessages(.nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = fit$control))
    expect_true(ph$control$laplace)
    expect_equal(ph$objf, fit$objf, tolerance = 1e-3)
    # without the Laplace treatment the objective differs
    phFocei <- suppressMessages(
      .nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = posthocControl(print = 0, interaction = TRUE))
    )
    expect_gt(abs(phFocei$objf - fit$objf), 1)
  })

  test_that("posthoc with a Stieltjes fit's own control reproduces its objective (#1747)", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    fit <- .nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      "stieltjes",
      # fast = FALSE: the gap to FOCEi checked below depends on where 10 iterations stop
      control = list(print = 0, covMethod = "", maxOuterIterations = 10L, fast = FALSE)
    )
    ph <- suppressMessages(.nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = fit$control))
    .f <- c("nAGQ", "agqRule", "agqGrid", "agqCenter", "interaction")
    expect_equal(ph$control[.f], fit$control[.f])
    # the fit's frozen grid is reused, so posthoc reproduces its objective
    .grid <- fit$control$agqStartGrid
    expect_identical(.grid$id, as.character(unique(nlmixr2data::theo_sd$ID)))
    expect_equal(dim(.grid$center), c(3L, 12L))
    expect_identical(.grid$eta, c("eta.ka", "eta.cl", "eta.v"))
    expect_equal(ph$objf, fit$objf, tolerance = 1e-6)
    # without it the grid is placed at the evaluated estimates, as "mode" places it
    .noGrid <- fit$control
    .noGrid$agqStartGrid <- NULL
    phStart <- suppressMessages(.nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = .noGrid))
    .mode <- .noGrid
    .mode$agqCenter <- "mode"
    phMode <- suppressMessages(.nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = .mode))
    expect_equal(phStart$objf, phMode$objf, tolerance = 1e-6)
    # a grid placed for other subjects is not reused
    .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID != 1, ]
    phSub <- suppressMessages(.nlmixr(fit$finalUiEnv, .d, "posthoc", control = fit$control))
    expect_true(any(grepl("saved quadrature grid does not match", phSub$runInfo, fixed = TRUE)))
    # nor one whose etas are in another order
    expect_warning(
      expect_null(.agqStartGridFor(.grid, 1L, .grid$id, rev(.grid$eta))),
      "does not match"
    )
    expect_identical(.agqStartGridFor(.grid, 1L, .grid$id, .grid$eta), .grid)
    expect_null(.agqStartGridFor(.grid, 0L, .grid$id, .grid$eta))
    # the same subjects in another order take their own slices
    .rev <- .agqStartGridFor(.grid, 1L, rev(.grid$id), .grid$eta)
    expect_identical(.rev$id, rev(.grid$id))
    expect_equal(.rev$center, .grid$center[, 12:1])
    expect_equal(.rev$scale, .grid$scale[,, 12:1])
    expect_equal(.rev$logDet, rev(.grid$logDet))
    .bad <- .grid
    .bad$scale <- aperm(.bad$scale, c(3, 1, 2))
    expect_warning(expect_null(.agqStartGridFor(.bad, 1L, .grid$id, .grid$eta)), "does not match")
    .bad$scale <- NULL
    expect_warning(expect_null(.agqStartGridFor(.bad, 1L, .grid$id, .grid$eta)), "does not match")
    # only posthoc reuses the grid: a refit and setCov() place their own
    expect_null(suppressMessages(getValidNlmixrControl(fit$control, "stieltjes"))$agqStartGrid)
    expect_null(fit$foceiControl$agqStartGrid)
    expect_false(any(grepl("agqStartGrid", deparse(rxUiDeparse(fit$control, "ctl")), fixed = TRUE)))
    expect_false(any(grepl("agqStartGrid", deparse(rxUiDeparse(ph$control, "ctl")), fixed = TRUE)))
    phFocei <- suppressMessages(
      .nlmixr(fit$finalUiEnv, nlmixr2data::theo_sd, "posthoc", control = posthocControl(print = 0, interaction = TRUE))
    )
    expect_gt(abs(ph$objf - phFocei$objf), 0.5)
  })
})
