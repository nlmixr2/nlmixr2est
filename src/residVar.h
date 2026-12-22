#ifndef __RESIDVAR_H__
#define __RESIDVAR_H__
#include <cfloat>
#include <cmath>
#include <RcppArmadillo.h>

// Residual-variance floor shared by the objective, the analytic outer gradient and
// the helpers that score a row outside them (#1132, #1794): below it R is constant,
// so every user must treat its derivatives as zero.  DBL_MIN^(1/8) keeps the censored
// partials' R^-5.5 finite yet floors no real prediction (#1285).
static const double foceiRFloor = std::pow(DBL_MIN, 0.125);

// FOCEi's rule for a residual variance: <= 0 is 1, a tiny one the floor.  NaN passes through.
static inline double foceiResidVar(double r) {
  if (r <= 0.0) return 1.0;
  return (r < foceiRFloor) ? foceiRFloor : r;
}

// The variance column of a residual table under that rule: a copy, as the column is the
// solve's own memory.  propZero = "legacy" (options `opt`) keeps it as solved.
static inline arma::vec residVarTable(const arma::vec &r, Rcpp::List &opt) {
  arma::vec ret(r);
  if (opt.containsElementNamed("propZero") && TYPEOF(opt["propZero"]) == STRSXP &&
      Rcpp::as<std::string>(opt["propZero"]) == "legacy") return ret;
  ret.transform([](double v) { return foceiResidVar(v); });
  return ret;
}

#endif // __RESIDVAR_H__
