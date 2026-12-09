#define STRICT_R_HEADER
#include "npde.h"
#include <rxode2ptr.h>
#include "nmMcmcRng.h"
#include "nmSeqSeed.h"
#include <cmath>

// Prediction discrepancies of tte() event times (Cerou et al. 2018).  An
// observation lies in [TL, TR] (equal for an exact event, TR = Inf when right
// censored) and its pd is drawn uniformly on [F(TL), F(TR)].  An empirical F
// is a step function: an exact pd is spread over the step above it,
// U(pd, pd + wUp), a pd of 0 over the first step, U(0, wUp), and a pd of 1
// over the last, U(1 - wDown, 1) (1/K each when the K simulations weigh the
// same).  A smooth F (wUp = wDown = 0) is only kept off 0 and 1.  Each
// observation i draws from its own seed, after the seeds the NPDE of the
// nOther observations of the other endpoints reserves.
//[[Rcpp::export]]
Rcpp::List npdeTteCalc(Rcpp::NumericVector fl, Rcpp::NumericVector fu,
                       Rcpp::IntegerVector exact, Rcpp::NumericVector wUp,
                       Rcpp::NumericVector wDown, int seed, int nOther) {
  int n = fl.size();
  if (fu.size() != n || exact.size() != n || wUp.size() != n || wDown.size() != n) {
    Rcpp::stop("'fl', 'fu', 'exact', 'wUp' and 'wDown' must have the same length");
  }
  Rcpp::NumericVector pd(n), npde(n);
  const double eps = 1e-10;
  const uint64_t offset = (uint64_t)nOther * (2u * NPDE_CENS_SWEEPS + 1u);
  for (int i = 0; i < n; ++i) {
    if (ISNAN(fl[i]) || ISNAN(fu[i])) {
      pd[i] = npde[i] = NA_REAL;
      continue;
    }
    nmSeqSeedSet(seed, offset, (uint64_t)i);
    double u1 = rxUnifEng(0.0, 1.0);
    double u2 = rxUnifEng(0.0, 1.0);
    double lo = std::min(fl[i], fu[i]);
    double hi = std::max(fl[i], fu[i]);
    double p = exact[i] ? lo : lo + u1 * (hi - lo);
    if (p <= 0.0) {
      p = u2 * wUp[i];
    } else if (p >= 1.0) {
      p = 1.0 - u2 * wDown[i];
    } else if (exact[i]) {
      p += u2 * wUp[i];
    }
    p = std::min(std::max(p, eps), 1.0 - eps);
    pd[i] = p;
    npde[i] = R::qnorm(p, 0.0, 1.0, 1, 0);
  }
  setRxThreadId(-1);
  return Rcpp::List::create(Rcpp::Named("pd") = pd, Rcpp::Named("npde") = npde);
}
