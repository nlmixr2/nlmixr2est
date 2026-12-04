nmTest({
  skip_on_ci()
  skip_on_cran()
  rxode2::rxUnloadAll()
  skip_on_os("windows")

  #################################################################################
  # Box-Cox Regression
  #################################################################################

  .propVals <- c(39.458, 39.458, 39.207, 39.207, 39.213, 39.213, 39.297, 39.297, 39.227, 39.227)
  .propModVals <- c(63.353, 63.353, 63.063, 63.063, 63.063, 63.063, 62.792, 62.792, 62.732, 62.732)
  .propFVals <- c(6.496, 6.496, 6.275, 6.275, 9.262, 9.262, 6.599, 6.599, 6.584, 6.584)
  .propFModVals <- c(19.177, 19.177, 18.202, 18.202, 18.333, 18.333, 19.194, 19.194, 18.911, 18.911)
  .addVals <- c(-2.059, -2.059, -2.059, -2.059, 0.026, 0.026, -1.938, -1.938, -1.936, -1.936)
  .addModVals <- c(3.238, 3.238, 2.438, 2.438, 3.311, 3.311, 3.378, 3.378, 3.271, 3.271)
  .powVals <- c(9.966, 9.966, 9.331, 9.331, 9.651, 9.651, 10.069, 10.069, 9.955, 9.955)
  .powF1Vals <- c(27.301, 27.301, 26.854, 26.854, 26.888, 26.888, 27.254, 27.254, 27.119, 27.119)
  .powF2Vals <- c(17.831, 17.831, 16.617, 16.617, 16.852, 16.852, 17.958, 17.958, 17.656, 17.656)
  .powF3Vals <- c(79.733, 79.733, 79.448, 79.448, 79.448, 79.448, 79.055, 79.055, 79.01, 79.01)
  .powFModVals <- c(0.776, 0.776, 0.58, 0.58, 3.2, 3.2, 0.883, 0.883, 0.871, 0.871)
  .powFMod1Vals <- c(24.877, 24.877, 24.518, 24.518, 24.554, 24.554, 24.839, 24.839, 24.732, 24.732)
  .powFMod2Vals <- c(49.312, 49.312, 49.296, 49.296, 52.603, 52.603, 49.367, 49.367, 49.367, 49.367)
  .powFMod3Vals <- c(10.848, 10.848, 9.446, 9.446, 9.96, 9.96, 11.024, 11.024, 10.75, 10.75)
  .boxCoxPropTVals <- c(35.132, 35.132, 34.879, 34.694, 34.709, 34.709, 34.983, 34.983, 35.132, 35.132)
  .boxCoxPropTModVals <- c(58.21, 58.21, 57.802, 57.802, 57.803, 57.803, 57.59, 57.59, 57.492, 57.492)
  .boxCoxPropTVals <- c(35.132, 35.132, 34.694, 34.694, 34.709, 34.709, 34.983, 34.983, 34.849, 34.849)
  .boxCoxPowTVals <- c(9.11, 9.11, 8.215, 8.215, 8.644, 8.644, 9.224, 9.224, 9.061, 9.061)
  .boxCoxPowTF1Vals <- c(25.57, 25.57, 24.951, 24.951, 25.002, 25.002, 25.538, 25.538, 25.349, 25.349)
  .boxCoxPowTF2Vals <- c(16.506, 16.506, 14.981, 14.981, 15.314, 15.314, 16.681, 16.681, 16.319, 16.319)
  .boxCoxPowTF3Vals <- c(76.496, 76.496, 76.179, 76.179, 76.179, 76.179, 75.791, 75.791, 75.737, 75.737)
  .boxCoxAddModPropTMod2 <- c(100.737, 100.737, 100.437, 100.437, 100.437, 100.437, 99.851, 99.851, 99.803, 99.803)
  .boxCoxAddPropT2Vals <- c(35.457, 35.457, 35.224, 35.056, 35.07, 35.07, 35.315, 35.315, 35.195, 35.195)
  .boxCoxPropT2ModVals <- c(58.21, 58.21, 57.802, 57.802, 57.803, 57.803, 57.59, 57.59, 57.492, 57.492)
  .boxCoxPropAddPropT2Vals <- c(100.737, 100.737, 100.351, 100.437, 100.437, 100.437)
  .addProp2 <- c(39.735, 39.735, 39.499, 39.499, 39.505, 39.505, 39.581, 39.581, 39.516, 39.516)
  .addModPropMod2 <- c(106.308, 106.308, 106.079, 106.079, 106.079, 106.079, 105.589, 105.589, 105.559, 105.559)
  .addModPropFModVals2 <- c(54.317, 54.317, 54.165, 54.165, 54.166, 54.166, 53.991, 53.991, 53.957, 53.957)
  .addPropFVals2 <- c(-2.321, -2.321, -2.454, -2.454, -0.65, -0.65, -2.174, -2.174, -2.181, -2.181)
  .addModPropMod1 <- c(106.308, 106.308, 106.079, 106.079, 106.079, 106.079, 105.589, 105.589, 105.559, 105.559)
  .addProp1 <- c(43.554, 43.554, 43.394, 43.394, 43.398, 43.398, 43.4, 43.4, 43.359, 43.359)

  testWang2007ErrorModel(
    "prop+boxCox->prop",
    function(f) {
      f |> model(ipre ~ prop(prop.sd) + boxCox(lambda)) |> ini(prop.sd=sqrt(0.1), lambda=1)
    },
    .propVals
  )

  testWang2007ErrorModel(
    "prop+boxCox->propMod",
    function(f) {
      f |> model(ipre ~ prop(f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .propModVals
  )

  # In this case propT = prop
  testWang2007ErrorModel(
    "propT+boxCox->propT",
    function(f) {
      f |> model(ipre ~ propT(prop.sd) + boxCox(lambda)) |> ini(prop.sd=sqrt(0.1), lambda=1)
    },
    .boxCoxPropTVals
  )

  testWang2007ErrorModel(
    "propTMod+boxCox->propTMod",
    function(f) {
      f |> model(ipre ~ propT(f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .boxCoxPropTModVals
  )

  testWang2007ErrorModel(
    "propF+boxCox->propF",
    function(f) {
      f |> model(ipre ~ propF(prop.sd, f2) + boxCox(lambda)) |> ini(prop.sd=sqrt(0.1), lambda=1)
    },
    .propFVals
  )

  testWang2007ErrorModel(
    "propFMod+boxCox->propFMod",
    function(f) {
      f |> model(ipre ~ propF(lipre, f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .propFModVals
  )

  ################################################################################
  # boxCox -> Additive Model Tests
  ################################################################################
  testWang2007ErrorModel(
    "add+boxCox->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), lambda=1)
    },
    .addVals
  )

  testWang2007ErrorModel(
    "addMod+boxCox->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .addModVals
  )

  ################################################################################
  # boxCox -> Power Model Tests
  ################################################################################
  testWang2007ErrorModel(
    "boxCox+pow1->prop",
    function(f) {
      f |> model(ipre ~ pow(pow.sd, pw) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), pw=1, lambda=1)
    },
    .propVals
  )

  testWang2007ErrorModel(
    "boxCox+powT1=propT=prop",
    function(f) {
      f |> model(ipre ~ powT(pow.sd, pw) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), pw=1, lambda=1)
    },
    .boxCoxPropTVals
  )

  testWang2007ErrorModel(
    "boxCox+powF1=propF",
    function(f) {
      f |> model(ipre ~ powF(pow.sd, pw, f2) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), pw=1, lambda=1)
    },
    .propFVals
  )

  testWang2007ErrorModel(
    "boxCox+pow1Mod=propMod",
    function(f) {
      f |> model(ipre ~ pow(f2, pw) + boxCox(lambda)) |> ini(pw=1, lambda=1)
    },
    .propModVals
  )

  testWang2007ErrorModel(
    "boxCox+pow->pow",
    function(f) {
      f |> model(ipre ~ pow(pow.sd, pw) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), pw=0.5, lambda=1)
    },
    .powVals
  )

  testWang2007ErrorModel(
    "boxCox+powF1->powF1",
    function(f) {
      f |> model(ipre ~ pow(f2, pw) + boxCox(lambda)) |> ini(pw=0.5, lambda=1)
    },
    .powF1Vals
  )

  testWang2007ErrorModel(
    "boxCox+powF2->powF2",
    function(f) {
      f |> model(ipre ~ pow(pow.sd, f2) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), lambda=1)
    },
    .powF2Vals
  )

  testWang2007ErrorModel(
    "boxCox+powF3->powF3",
    function(f) {
      f |> model(ipre ~ pow(lipre, f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .powF3Vals
  )

  testWang2007ErrorModel(
    "boxCox+powT->powT",
    function(f) {
      f |> model(ipre ~ powT(pow.sd, pw) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), pw=0.5, lambda=1)
    },
    .boxCoxPowTVals
  )

  testWang2007ErrorModel(
    "boxCox+powTF1->powTF1",
    function(f) {
      f |> model(ipre ~ powT(f2, pw) + boxCox(lambda)) |> ini(pw=0.5, lambda=1)
    },
    .boxCoxPowTF1Vals
  )

  testWang2007ErrorModel(
    "boxCox+powFT2->powFT2",
    function(f) {
      f |> model(ipre ~ powT(pow.sd, f2) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), lambda=1)
    },
    .boxCoxPowTF2Vals
  )

  testWang2007ErrorModel(
    "boxCox+powTF3->powTF3",
    function(f) {
      f |> model(ipre ~ powT(lipre, f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .boxCoxPowTF3Vals
  )

  testWang2007ErrorModel(
    "boxCox+powFMod->powFMod",
    function(f) {
      f |> model(ipre ~ powF(pow.sd, pw, f2) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), pw=0.5, lambda=1)
    },
    .powFModVals
  )

  testWang2007ErrorModel(
    "boxCox+powFMod1->powFMod1",
    function(f) {
      f |> model(ipre ~ powF(lipre, pw, f2) + boxCox(lambda)) |> ini(pw=0.5, lambda=1)
    },
    .powFMod1Vals
  )

  testWang2007ErrorModel(
    "boxCox+powFMod2->powFMod2",
    function(f) {
      f |> model(ipre ~ powF(pow.sd, lipre, f2) + boxCox(lambda)) |> ini(pow.sd=sqrt(0.1), lambda=1)
    },
    .powFMod2Vals
  )

  testWang2007ErrorModel(
    "boxCox+powFMod3->powFMod3",
    function(f) {
      f |> model(ipre ~ powF(lipre, f3, f2) + boxCox(lambda)) |> ini(lambda=1)
    },
    .powFMod3Vals
  )

  ################################################################################
  # Box-Cox Add+Proportional tests (combined 2)
  ################################################################################
  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+prop, combined 2->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + prop(prop.sd) + boxCox(lambda)) |> ini(prop.sd=0, lambda=1)
    },
    .addModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2->prop",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |> ini(add.sd=0, prop.sd=sqrt(0.1), lambda=1)
    },
    .propVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(f2) + boxCox(lambda)) |> ini(add.sd=0, lambda=1)
    },
    .propModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(f2) + prop(f3) + boxCox(lambda)) |> ini(lambda=1)
    },
    .addModPropMod2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2->add+prop, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2->add+prop, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp2,
    addProp = 1
  )

  ## propT
  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propT, combined 2->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propT(prop.sd) + boxCox(lambda)) |> ini(prop.sd=0, lambda=1)
    },
    .addModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2->propT",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda)) |> ini(add.sd=0, prop.sd=sqrt(0.1), lambda=1)
    },
    c(35.132, 35.132, 34.694, 34.694, 34.709, 34.709, 34.983, 34.983, 34.849, 34.849),
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propTMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propT(f2) + boxCox(lambda)) |> ini(add.sd=0, lambda=1)
    },
    .boxCoxPropTModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propTMod, combined 2->propTMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propT(f3) + boxCox(lambda)) |> ini(lambda=1)
    },
    .boxCoxAddModPropTMod2,
    addProp = 2
  )

  .boxCoxAddPropTc2Vals <- c(35.457, 35.457, 35.056, 35.056, 35.07, 35.07, 35.315, 35.315, 35.195, 35.195)

  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .boxCoxAddPropTc2Vals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2 (specified)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .boxCoxAddPropTc2Vals,
    addProp = 1
  )

  # propF
  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propF, combined 2->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propF(prop.sd, f2) + boxCox(lambda)) |> ini(prop.sd=0, lambda=1)
    },
    .addModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propFMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propF(lipre, f2) + boxCox(lambda)) |> ini(add.sd=0, lambda=1)
    },
    .propFModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propFMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propF(lipre, f3) + boxCox(lambda)) |> ini(lambda=1)
    },
    .addModPropFModVals2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addPropFVals2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2 (specified)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addPropFVals2,
    addProp = 1
  )

  ################################################################################
  # Box-Box Add+Proportional tests (combined 1)
  ################################################################################
  testWang2007ErrorModel(
    "boxCox+add+prop, combined 1->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+addMod+prop, combined 1->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + prop(prop.sd) + boxCox(lambda)) |> ini(prop.sd=0, lambda=1)
    },
    .addModVals,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 1->prop",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |> ini(add.sd=0, prop.sd=sqrt(0.1), lambda=1)
    },
    .propVals,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+add+propMod, combined 1->propMod",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(f2) + boxCox(lambda)) |> ini(add.sd=0, lambda=1)
    },
    .propModVals,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propMod, combined 1->propMod",
    function(f) {
      f |> model(ipre ~ add(f2) + prop(f3) + boxCox(lambda)) |> ini(lambda=1)
    },
    .addModPropMod1,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2->add+prop, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp2,
    addProp = 1
  )

  ## propT
  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propT, combined 2->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propT(prop.sd) + boxCox(lambda)) |> ini(prop.sd=0, lambda=1)
    },
    .addModVals,
    addProp = 2
  )

  .boxCoxPropT <- c(35.132, 35.132, 34.694, 34.694, 34.709, 34.709, 34.983, 34.983, 34.849, 34.849)

  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2->prop",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda)) |> ini(add.sd=0, prop.sd=sqrt(0.1), lambda=1)
    },
    .boxCoxPropT,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propTMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propT(f2) + boxCox(lambda)) |> ini(add.sd=0, lambda=1)
    },
    .boxCoxPropT2ModVals,
    addProp = 2
  )
  .boxCoxAddPropT3Vals <- c(100.737, 100.737, 100.437, 100.437, 100.437, 100.437, 99.851, 99.851, 99.803, 99.803)

  testWang2007ErrorModel(
    "boxCox+addMod+propTMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propT(f3) + boxCox(lambda)) |> ini(lambda=1)
    },
    .boxCoxAddPropT3Vals,
    addProp = 2
  )

  .boxCoxAddPropT2Vals <- c(35.457, 35.457, 35.056, 35.056, 35.07, 35.07, 35.315, 35.315, 35.195, 35.195)

  testWang2007ErrorModel(
    "boxCox+add+propT, combined 2 (specified)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propT(prop.sd) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .boxCoxAddPropT2Vals,
    addProp = 1
  )

  # propF
  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propF, combined 2->addMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propF(prop.sd, f2) + boxCox(lambda)) |> ini(prop.sd=0, lambda=1)
    },
    .addModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2->prop",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda)) |> ini(add.sd=0, prop.sd=sqrt(0.1), lambda=1)
    },
    .propFVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propFMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(add.sd) + propF(lipre, f2) + boxCox(lambda)) |> ini(add.sd=0, lambda=1)
    },
    .propFModVals,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+addMod+propFMod, combined 2->propMod",
    function(f) {
      f |> model(ipre ~ add(f2) + propF(lipre, f3) + boxCox(lambda)) |> ini(lambda=1)
    },
    .addModPropFModVals2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addPropFVals2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+propF, combined 2 (specified)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + propF(prop.sd, f2) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addPropFVals2,
    addProp = 1
  )

  #################################################################################################
  testWang2007ErrorModel(
    "boxCox+add+prop, combined 1",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp1,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 1->add",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |> ini(add.sd=sqrt(0.1), prop.sd=0, lambda=1)
    },
    .addVals,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 1->prop",
    function(f) {
      f |> model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda)) |> ini(add.sd=0, prop.sd=sqrt(0.1), lambda=1)
    },
    .propVals,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 1 (override)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda) + combined1()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp1,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+prop, combined 2 (override)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + prop(prop.sd) + boxCox(lambda) + combined2()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), lambda=1)
    },
    .addProp2,
    addProp = 1
  )

  ################################################################################
  # Add+Pow tests (combined 2)
  ################################################################################
  testWang2007ErrorModel(
    "boxCox+add+pow combined 2 -> add+prop combined2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + pow(prop.sd, pw) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), pw=1, lambda=1)
    },
    .addProp2,
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+pow combined 2 -> add+pow combined 2",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + pow(prop.sd, pw) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), pw=0.5, lambda=1)
    },
    c(10.886, 10.886, 10.417, 10.417, 10.662, 10.662, 10.978, 10.978, 10.894, 10.894),
    addProp = 2
  )

  testWang2007ErrorModel(
    "boxCox+add+pow combined 1 -> add+prop combined1",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + pow(prop.sd, pw) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), pw=1, lambda=1)
    },
    .addProp1,
    addProp = 1
  )

  .addPow1 <- c(16.231, 16.231, 16.008, 16.008, 16.093, 16.093, 16.278, 16.278, 16.231, 16.231)

  testWang2007ErrorModel(
    "boxCox+add+pow combined 1",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + pow(prop.sd, pw) + boxCox(lambda)) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), pw=0.5, lambda=1)
    },
    .addPow1,
    addProp = 1
  )

  testWang2007ErrorModel(
    "boxCox+add+pow combined 1 (override)->add+pow combined 1 (override)",
    function(f) {
      f |>
        model(ipre ~ add(add.sd) + pow(prop.sd, pw) + boxCox(lambda) + combined1()) |>
        ini(add.sd=sqrt(0.1), prop.sd=sqrt(0.1), pw=0.5, lambda=1)
    },
    .addPow1,
    addProp = 2
  )

  rxode2::rxUnloadAll()
})
