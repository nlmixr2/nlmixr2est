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

//' The censored log-likelihood of one row and its partials (for testing)
//'
//' @param cens,dv,lim the row's CENS, observed bound and LIMIT
//' @param f,r prediction and variance
//' @param nu Student-t degrees of freedom; 0 is the normal
//' @return `ll`, `dll` (f, r); for the normal also `rho`, the partials of
//'   -ll in f and r (f, r, ff, fr, rr, fff, ffr, frr, rrr), `dv`, that in the
//'   observed bound, and `lim`, those in the LIMIT (L, fL, rL, ffL, frL, rrL)
//' @noRd
//[[Rcpp::export]]
Rcpp::List censRowPartials_(double cens, double dv, double lim, double f, double r, double nu) {
  if (nu > 0.0) {
    return Rcpp::List::create(
      Rcpp::_["ll"] = doCensT1(cens, dv, lim, 0.0, f, r, nu),
      Rcpp::_["dll"] = Rcpp::NumericVector::create(dCensT1(cens, dv, lim, 0.0, f, r, nu, 1.0, 0.0),
                                                   dCensT1(cens, dv, lim, 0.0, f, r, nu, 0.0, 1.0)));
  }
  Rcpp::NumericVector rho(9), rhoLim(6);
  censNormalPartials(cens, dv, lim, f, r, 3, rho.begin());
  censNormalLimPartials(cens, dv, lim, f, r, rhoLim.begin());
  double rhoDv, rhoL;
  censNormalDvPartials(cens, dv, lim, f, r, rho[0], &rhoDv, &rhoL);
  return Rcpp::List::create(
    Rcpp::_["ll"] = doCensNormal1(cens, dv, lim, 0.0, f, r),
    Rcpp::_["dll"] = Rcpp::NumericVector::create(dCensNormal1(cens, dv, lim, 0.0, f, r, 1.0, 0.0),
                                                 dCensNormal1(cens, dv, lim, 0.0, f, r, 0.0, 1.0)),
    Rcpp::_["rho"] = rho, Rcpp::_["dv"] = rhoDv, Rcpp::_["lim"] = rhoLim);
}
