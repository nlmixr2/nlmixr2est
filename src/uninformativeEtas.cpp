#define STRICT_R_HEADER
#include "armahead.h"
#include "uninformativeEtas.h"


using namespace Rcpp;
using namespace arma;

extern "C" SEXP _nlmixr2est_uninformativeEta(SEXP rhoS) {
  Environment rho = as<Environment>(rhoS);
  int nid = as<int>(rho["nid"]);
  int neta = as<int>(rho["neta"]);
  double tol = as<double>(rho["tol"]);
  IntegerVector id = as<IntegerVector>(rho["id"]);
  IntegerVector pm = as<IntegerVector>(rho["pm"]);
  IntegerVector w = as<IntegerVector>(rho["w"]);
  NumericVector val = as<NumericVector>(rho["val"]);
  int n = val.size();
  // each subject's observation number, pairing the eta-, eta0 and eta+ predictions;
  // without it, the order of appearance within (subject, eta, level)
  std::vector<int> obs(n);
  if (rho.exists("obs")) {
    IntegerVector o = as<IntegerVector>(rho["obs"]);
    std::copy(o.begin(), o.end(), obs.begin());
  } else {
    std::vector<int> cnt((size_t)nid * neta * 3, 0);
    for (int i = 0; i < n; ++i) {
      if (pm[i] < -1 || pm[i] > 1) continue;
      obs[i] = ++cnt[((size_t)(id[i] - 1) * neta + (w[i] - 1)) * 3 + (pm[i] + 1)];
    }
  }
  // compact layout: each (subject, eta) cell gets as many observation slots as its
  // own largest observation number, so memory follows the row count
  size_t ncell = (size_t)nid * neta;
  std::vector<size_t> nobs(ncell, 0), off(ncell + 1, 0);
  for (int i = 0; i < n; ++i) {
    size_t c = (size_t)(id[i] - 1) * neta + (w[i] - 1);
    if (obs[i] > 0 && (size_t)obs[i] > nobs[c]) nobs[c] = (size_t)obs[i];
  }
  for (size_t c = 0; c < ncell; ++c) off[c + 1] = off[c] + 3 * nobs[c];
  // prediction per (cell, observation, level) and how often each was filled
  std::vector<double> pred(off[ncell], 0.0);
  std::vector<int> seen(off[ncell], 0);
  // size of the predictions `ret` is built from, to tell "the eta does not move the
  // prediction" apart from "there is no prediction to move".  Largest, not a sum: a sum
  // grows with the observation count, so the same underflowing subject would change
  // verdict on nothing but how often it happened to be sampled.  NaN never wins the
  // comparison, so a failed solve leaves this at zero.
  NumericMatrix scale=NumericMatrix(nid, neta);
  std::fill(scale.begin(), scale.end(), 0.0);
  IntegerMatrix retL=IntegerMatrix(nid, neta);
  for (int i = 0; i < n; i++) {
    int curid = id[i] - 1;
    int curpm = pm[i];
    int cureta = w[i] - 1;
    double curAbs = std::abs(val[i]);
    if (curAbs > scale(curid, cureta)) scale(curid, cureta) = curAbs;
    if (curpm < -1 || curpm > 1 || obs[i] < 1) continue;
    size_t k = off[(size_t)curid * neta + cureta] + (size_t)(obs[i] - 1) * 3 + (curpm + 1);
    pred[k] = val[i];
    seen[k]++;
  }
  for (int i = 0; i < nid; ++i) {
    for (int j = 0; j < neta; ++j) {
      // per observation, so opposite-signed effects cannot cancel across observations;
      // an observation missing a level (or seen twice) is not evidence either way
      double ret = 0.0;
      size_t c = (size_t)i * neta + j;
      for (size_t k = off[c]; k < off[c + 1]; k += 3) {
        int ns = seen[k] + seen[k + 1] + seen[k + 2];
        if (ns == 0) continue;
        if (seen[k] != 1 || seen[k + 1] != 1 || seen[k + 2] != 1) {
          ret = NA_REAL;
          break;
        }
        ret += ueInformStat(pred[k], pred[k + 1], pred[k + 2]);
      }
      // This runs once, at the initial estimates.  If those are poor enough that the
      // prediction underflows (or fails outright) at every observed time, perturbing the
      // eta moves nothing for a reason unrelated to the eta -- do not freeze it for the
      // whole fit on that.  `ret` is checked too: a solve that failed on ONE arm leaves it
      // NaN while the other arms keep `scale` finite and over tol, and NaN > tol is false.
      bool havePred = R_finite(ret) && R_finite(scale(i, j)) && scale(i, j) > tol;
      retL(i, j) = (std::abs(ret) > tol) || !havePred;
    }
  }
  return as<SEXP>(retL);
}
