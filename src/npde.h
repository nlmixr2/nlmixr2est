#ifndef __NPDE_H__
#define __NPDE_H__

#define _(String) (String)

#if defined(__cplusplus)
#include "armahead.h"
#include "censResid.h"
#include "res.h"

#define NPDE_CHOL 0
#define NPDE_CHOL_PINV 1
#define NPDE_DECORRELATE_EIGEN  2
#define NPDE_DECORRELATE_EIGEN_PINV  3
#define NPDE_CHOLSE 4
#define NPDE_CHOLSE_PINV 5
#define NPDE_NPD 99

// Gibbs sweeps of the censored-observation imputation; with n observations
// the NPDE reserves the seeds [seed, seed + n*(2*NPDE_CENS_SWEEPS + 1))
#define NPDE_CENS_SWEEPS 50

#define EWRES_EIGEN 1
#define EWRES_CHOL 2

struct calcNpdeInfoId {
  arma::mat matsim;
  arma::umat namat;
  arma::mat epredt;
  arma::mat epred;
  arma::umat obs;
  arma::mat varsim;
  arma::mat ymat;
  arma::mat ymat2;
  arma::mat ydsim;
  arma::mat ydsim2;
  arma::mat yobst;
  arma::mat yobst2;
  arma::mat yobs;
  arma::mat ydobs;
  arma::mat ydobs2;
  arma::mat tcomp;
  arma::mat tcomp2;
  arma::mat pd;
  arma::mat pd2;
  arma::mat npde;
  arma::mat npd;
  arma::mat eres;
  arma::vec ewres;
  unsigned int warn = 0;
};

extern "C" {
#endif

  SEXP _nlmixr2est_npdeDecorrelate(SEXP vIn, SEXP eigenIn);
  SEXP _nlmixr2est_npdeCalc(SEXP npdeSim, SEXP dvIn, SEXP evidIn, SEXP censIn, SEXP limitIn, SEXP npdeOpt);
  SEXP _nlmixr2est_npdeTteCalc(SEXP fl, SEXP fu, SEXP exact, SEXP wUp, SEXP wDown, SEXP seed, SEXP nOther);

#if defined(__cplusplus)
}
#endif

#endif
