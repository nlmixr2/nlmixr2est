#define STRICT_R_HEADER
#include "censEst.h"

int globalCensFlag = 0;

SEXP censEstGetFactor() {
  Rcpp::IntegerVector ret = Rcpp::IntegerVector::create(globalCensFlag + 1);
  ret.attr("class") = "factor";
  // M2 = 1
  // M3 = 2
  // M4 = 4
  ret.attr("levels") = Rcpp::CharacterVector::create("No censoring", //1
                                  "M2 censoring", //2
                                  "M3 censoring", //3
                                  "M2 and M3 censoring", //4
                                  "M4 censoring", // 5
                                  "M2 and M4 censoring", // 6
                                  "M3 and M4 censoring", // 7
                                  "M2, M3 and M4 censoring" // 8
                                  );
  return ret;
}

// doCensNormal1() over vectors of the same length: the log-likelihood of each row
// given its CENS and LIMIT, on the scale of dv, f and the variance r; ll is the
// row's uncensored log-density.
extern "C" SEXP _nlmixr2est_censNormalLl(SEXP censS, SEXP dvS, SEXP limS, SEXP llS,
                                         SEXP fS, SEXP rS) {
  BEGIN_RCPP
  Rcpp::NumericVector cens(censS), dv(dvS), lim(limS), ll(llS), f(fS), r(rS);
  const R_xlen_t n = cens.size();
  if (dv.size() != n || lim.size() != n || ll.size() != n || f.size() != n || r.size() != n) {
    Rcpp::stop("all arguments must be the same length");
  }
  Rcpp::NumericVector ret(n);
  const int flag = globalCensFlag; // the flag describes the estimation, not this call
  for (R_xlen_t i = 0; i < n; ++i) ret[i] = doCensNormal1(cens[i], dv[i], lim[i], ll[i], f[i], r[i]);
  globalCensFlag = flag;
  return ret;
  END_RCPP
}
