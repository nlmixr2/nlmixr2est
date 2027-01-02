# Package index

## All functions

- [`BIC(`*`<nlmixr2FitCore>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/BIC.nlmixr2FitCore.md)
  [`BIC(`*`<nlmixr2FitCoreSilent>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/BIC.nlmixr2FitCore.md)
  : Bayesian information criterion for nlmixr2 fits

- [`aaaCranNlmixrThreads()`](https://nlmixr2.github.io/nlmixr2est/reference/aaaCranNlmixrThreads.md)
  : This function is to set the number of threads to 2

- [`addCondDist()`](https://nlmixr2.github.io/nlmixr2est/reference/addCondDist.md)
  : Add each subject's conditional distribution of the etas to a fit

- [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  : Add CWRES

- [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md)
  : NPDE calculation for nlmixr2

- [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md)
  : Add table information to nlmixr2 fit object without tables

- [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  : Control options for the agq estimation method

- [`assertNlmixrFit()`](https://nlmixr2.github.io/nlmixr2est/reference/assertNlmixrFit.md)
  : Assert that this is a nlmixr2 fit object

- [`assertNlmixrFitData()`](https://nlmixr2.github.io/nlmixr2est/reference/assertNlmixrFitData.md)
  : Assert that this is a nlmixr2 fit data object

- [`bobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/bobyqaControl.md)
  : Control for bobyqa estimation method in nlmixr2

- [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  [`iBoxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  [`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  [`iYeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  : Cox Box, Yeo Johnson and inverse transformation

- [`cholSE()`](https://nlmixr2.github.io/nlmixr2est/reference/cholSE.md)
  : Generalized Cholesky Matrix Decomposition

- [`.augPredIpredModel()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-augPredIpredModel.md)
  : Augment Prediction for Ipred Model

- [`.nlmFamilyFitGeneric()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmFamilyFitGeneric.md)
  : Shared fit driver for the nlm-family estimation methods

- [`.nlmixr0preProcessCovariatesPresent()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixr0preProcessCovariatesPresent.md)
  : Preprocess Covariates needed (or other data items)

- [`.nlmixr0preProcessNpMuExpand()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixr0preProcessNpMuExpand.md)
  : Preprocessing hook: mu-expand non-mu structural fixed-effect thetas
  for the nonparametric engines, before the rest of the pipeline builds
  on the ui. Doing it here (rather than mutating the ui mid-setup) keeps
  the injected pseudo-etas consistent through covariate/mu processing
  and model compilation. Off when control\$muExpand is FALSE.

- [`.nlmixrPreprocessLiteralFix()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixrPreprocessLiteralFix.md)
  : This literally fixes parameters in the model

- [`.preProcessDataUi()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-preProcessDataUi.md)
  : Preprocess the zero omegas

- [`.preProcessLinCmtOde()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-preProcessLinCmtOde.md)
  : Translate a mixed \`linCmt()\`/ODE model to all-ODEs

- [`.preProcessVaeNonMuTheta()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-preProcessVaeNonMuTheta.md)
  : VAE preprocessing hook: inject etas for non-mu-referenced thetas per
  vaeControl(nonMuTheta=).

- [`.preProcessZeroOmega()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-preProcessZeroOmega.md)
  : Preprocess the zero omegas

- [`.preProcessZeroTheta()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-preProcessZeroTheta.md)
  : Handle theta initial estimates that are exactly zero

- [`.uiApplyOdeLinCmtCarryCap()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-uiApplyOdeLinCmtCarryCap.md)
  : Solve a \`linCmt()\` model past the carry cap as ODEs

- [`.uiApplyOdeLinCmtDose()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-uiApplyOdeLinCmtDose.md)
  : Solve a \`linCmt()\` model as ODEs when its dose has no \`linCmt()\`
  sensitivity

- [`emviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/emviControl.md)
  : Control for the variational inference methods emvi and fbvi in
  nlmixr2

- [`etaSamples()`](https://nlmixr2.github.io/nlmixr2est/reference/etaSamples.md)
  : Draw each subject's etas from their conditional distribution

- [`fbviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/fbviControl.md)
  : Control for the fbvi (full-Bayes variational inference) method

- [`foControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foControl.md)
  : Control options for the FO estimation method

- [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md)
  : Control options for the foce estimation method

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  : Control Options for FOCEi

- [`foceiLikIterPrintStart()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikIterPrintStart.md)
  [`foceiLikIterPrintEnd()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikIterPrintStart.md)
  : Iteration printing / parameter history over a loaded likelihood

- [`foceiLikLoad()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikLoad.md)
  : Load a general FOCE-family likelihood into memory

- [`foceiLikRun()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikRun.md)
  : Evaluate a loaded general FOCE-family likelihood at supplied etas

- [`foceiLikUnload()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikUnload.md)
  : Unload the general FOCE-family likelihood from memory

- [`foceiOuterOptRegister()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiOuterOptRegister.md)
  : Register an outer optimizer for the FOCEi family

- [`focepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/focepControl.md)
  : Control options for the focep (FOCE+) estimation method

- [`foiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foiControl.md)
  : Control options foir the FOI estimation method

- [`formatMinWidth()`](https://nlmixr2.github.io/nlmixr2est/reference/formatMinWidth.md)
  : Format numeric values to minimize the printing width

- [`getValidNlmixrControl()`](https://nlmixr2.github.io/nlmixr2est/reference/getValidNlmixrControl.md)
  [`getValidNlmixrCtl()`](https://nlmixr2.github.io/nlmixr2est/reference/getValidNlmixrControl.md)
  : Get valid nlmixr control object

- [`iagqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/iagqControl.md)
  : Control options for the iagq estimation method

- [`ifoceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ifoceControl.md)
  : Control options for the ifoce estimation method

- [`ifoceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ifoceiControl.md)
  : Control options for the ifocei estimation method

- [`ifocepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ifocepControl.md)
  : Control options for the ifocep (IRLS FOCE+) estimation method

- [`ilaplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ilaplaceControl.md)
  : Control options for the ilaplace estimation method

- [`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md)
  : Control for the imp (importance-sampling EM without MAP search)
  method

- [`impCovControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impCovControl.md)
  : Options for the importance-sampling covariance in setCov()

- [`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md)
  : Control options for the impmap (importance-sampling EM) estimation
  method

- [`iterPrintControl()`](https://nlmixr2.github.io/nlmixr2est/reference/iterPrintControl.md)
  : Control iteration-time print formatting

- [`itsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/itsControl.md)
  : Control for the iterative two-stage (ITS) estimation method

- [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md)
  : Control options for the Laplace estimation method

- [`lbfgsb3cControl()`](https://nlmixr2.github.io/nlmixr2est/reference/lbfgsb3cControl.md)
  : Control for lbfgsb3c estimation method in nlmixr2

- [`magqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/magqControl.md)
  : Control options for the magq estimation method

- [`mfoceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfoceControl.md)
  : Control options for the mfoce estimation method

- [`mfoceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfoceiControl.md)
  : Control options for the mfocei estimation method

- [`mfocepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfocepControl.md)
  : Control options for the mfocep (mu-referenced FOCE+) estimation
  method

- [`mlaplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mlaplaceControl.md)
  : Control options for the mlaplace estimation method

- [`n1qn1Control()`](https://nlmixr2.github.io/nlmixr2est/reference/n1qn1Control.md)
  : Control for n1qn1 estimation method in nlmixr2

- [`newuoaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/newuoaControl.md)
  : Control for newuoa estimation method in nlmixr2

- [`nlmControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmControl.md)
  : nlmixr2 defaults controls for nlm

- [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md)
  : nlmixr2 nlminb defaults

- [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  [`nlmixr()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  : nlmixr2 fits population PK and PKPD non-linear mixed effects models.

- [`nlmixr2AllEst()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AllEst.md)
  : Show all the current estimation methods

- [`nlmixr2AllEstType()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AllEstType.md)
  : Tagged list of the available nlmixr2 estimation methods

- [`nlmixr2AugPredSolve()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AugPredSolve.md)
  [`augPred(`*`<nlmixr2FitData>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AugPredSolve.md)
  : Augmented Prediction for nlmixr2 fit

- [`nlmixr2CreateOutputFromUi()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2CreateOutputFromUi.md)
  : Create nlmixr output from the UI

- [`nlmixr2Est()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md)
  : Generic for nlmixr2 estimation methods

- [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md)
  : Get the optimal forward difference interval by Gill83 method

- [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  : Calculate Hessian

- [`nlmixr2Keywords`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Keywords.md)
  : A list and description of the fields in the nlmxir2 object

- [`nlmixr2LikPenaltyAdd()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltyAdd.md)
  : Attach likelihood penalties to a model

- [`nlmixr2LikPenaltySpec()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltySpec.md)
  : Likelihood penalty specification

- [`nlmixr2LikPenaltyUdf()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltyUdf.md)
  : Register a likelihood penalty from an rxode2 user-function expansion

- [`nlmixr2Logo()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Logo.md)
  : Messages the nlmixr2 logo...

- [`nlmixr2ModelAverage()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ModelAverage.md)
  : Average individual predictions across several candidate models

- [`nlmixr2ModelAverageModel()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ModelAverageModel.md)
  : Combine candidate fits into one switched rxode2 simulation model

- [`nlmixr2ModelAverageSim()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ModelAverageSim.md)
  : Simulate a new scenario from a model average

- [`nlmixr2NlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md)
  [`nlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md)
  : Control Values for nlme Fit with extra options for nlmixr

- [`nlmixr2ObjGrad()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ObjGrad.md)
  : Objective function and analytic gradient of a FOCEi-family fit at
  new parameters

- [`nlmixr2Shrinkage`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Shrinkage.md)
  :

  ETA shrinkage and distribution statistics of a fit (`fit$shrink`)

- [`nlmixr2Validate()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Validate.md)
  [`nmTest()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Validate.md)
  : Validate nlmixr2

- [`nlmixr2Version()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Version.md)
  : Display nlmixr2's version

- [`nlmixr2fix()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2fix.md)
  : Try to fix a nlmixr2 fit

- [`nlmixrAddObjectiveFunctionDataFrame()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixrAddObjectiveFunctionDataFrame.md)
  : Add objective function data frame to the current objective function

- [`nlmixrAddTiming()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixrAddTiming.md)
  : Manually add time to a nlmixr2 object

- [`nlmixrCbind()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixrCbind.md)
  : nlmixrCbind

- [`nlmixrClone()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixrClone.md)
  : Clone nlmixr environment

- [`nlmixrWithTiming()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixrWithTiming.md)
  : Time a part of a nlmixr operation and add to nlmixr object

- [`nlsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlsControl.md)
  : nlmixr2 defaults controls for nls

- [`nmNearPD()`](https://nlmixr2.github.io/nlmixr2est/reference/nmNearPD.md)
  : C++ implementation of Matrix's nearPD

- [`nmObjGetControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetControl.md)
  : Get control object from fit

- [`nmObjGetEstimationModel()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetEstimationModel.md)
  : Get the estimation model for a fit object depending on the object
  type

- [`nmObjGetFoceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetFoceiControl.md)
  : Method for getting focei compatible control object from nlmixr
  object

- [`nmObjGetIpredModel()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetIpredModel.md)
  [`nmObjGetEstimationModel(`*`<saem>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetIpredModel.md)
  [`nmObjGetEstimationModel(`*`<default>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetIpredModel.md)
  : Get the ipred model for a fit object depending on the object type

- [`nmObjGetPredOnly()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGetPredOnly.md)
  : Get the pred-only model for a fit depending on the object type

- [`nmObjHandleControlObject()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjHandleControlObject.md)
  : Handle the control object

- [`nmObjHandleModelObject()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjHandleModelObject.md)
  : Handle Model Object

- [`nmObjUiSetCompressed()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjUiSetCompressed.md)
  : Set if the nlmixr2 object will return a compressed ui

- [`nmsimplex()`](https://nlmixr2.github.io/nlmixr2est/reference/nmsimplex.md)
  : Nelder-Mead simplex search

- [`npagControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npagControl.md)
  : Control for the npag (nonparametric adaptive grid) method

- [`npbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npbControl.md)
  : Control for the npb (nonparametric Bayes) method

- [`ofv()`](https://nlmixr2.github.io/nlmixr2est/reference/ofv.md) :
  Return the objective function

- [`optimControl()`](https://nlmixr2.github.io/nlmixr2est/reference/optimControl.md)
  : nlmixr2 optim defaults

- [`posthocControl()`](https://nlmixr2.github.io/nlmixr2est/reference/posthocControl.md)
  : Control options for the posthoc estimation method

- [`predict(`*`<nlmixr2FitCore>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/predict.nlmixr2FitCore.md)
  : Predict method for nlmixr2 fit core objects

- [`print(`*`<saemFit>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/print.saemFit.md)
  : Print an SAEM model fit summary

- [`priorsFromFit()`](https://nlmixr2.github.io/nlmixr2est/reference/priorsFromFit.md)
  : Build normal priors for a model from a previous fit

- [`qrpemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/qrpemControl.md)
  : Control for the qrpem (quasi-random parametric EM) estimation method

- [`residuals(`*`<nlmixr2FitData>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/residuals.nlmixr2FitData.md)
  : Extract residuals from the FOCEI fit

- [`rmEta()`](https://nlmixr2.github.io/nlmixr2est/reference/rmEta.md) :
  Remove an eta from the model

- [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md)
  : Options for the finite-difference covariance in setCov()

- [`saControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saControl.md)
  : Options for the SAEM stochastic-approximation covariance in setCov()

- [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  : Control Options for SAEM

- [`` `setCov<-`() ``](https://nlmixr2.github.io/nlmixr2est/reference/setCov-set.md)
  : Install an already-computed covariance result on a fit

- [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  : Set the covariance type based on prior calculated covariances

- [`setCovAllMethods()`](https://nlmixr2.github.io/nlmixr2est/reference/setCovAllMethods.md)
  : List the covariance methods setCov() can compute

- [`setCovOptions()`](https://nlmixr2.github.io/nlmixr2est/reference/setCovOptions.md)
  : The cache key of a covariance method's options

- [`setCovValue()`](https://nlmixr2.github.io/nlmixr2est/reference/setCovValue.md)
  : The covariance, method name and options a result installs

- [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md)
  [`getOfvType()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md)
  : Set/get Objective function type for a nlmixr2 object

- [`sqrtm()`](https://nlmixr2.github.io/nlmixr2est/reference/sqrtm.md) :
  Return the square root of general square matrix A

- [`stieltjesControl()`](https://nlmixr2.github.io/nlmixr2est/reference/stieltjesControl.md)
  : Control options for the two-stage Stieltjes estimation method

- [`summary(`*`<saemFit>`*`)`](https://nlmixr2.github.io/nlmixr2est/reference/summary.saemFit.md)
  : Print an SAEM model fit summary

- [`tableControl()`](https://nlmixr2.github.io/nlmixr2est/reference/tableControl.md)
  : Output table/data.frame options

- [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md)
  : Control for the trust estimation method in nlmixr2

- [`uobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/uobyqaControl.md)
  : Control for uobyqa estimation method in nlmixr2

- [`vaeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeControl.md)
  : Control for vae (variational autoencoder) estimation method in
  nlmixr2

- [`vaeCovariates()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeCovariates.md)
  : Covariates explored by the VAE covariate search

- [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  : VPC simulation
