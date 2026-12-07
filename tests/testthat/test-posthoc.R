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
