#ifndef NLMIXR2EST_UNINFORMATIVE_ETAS_H
#define NLMIXR2EST_UNINFORMATIVE_ETAS_H

#include <cmath>

// Informativeness statistic of an eta from the summed predictions at eta-, eta0
// and eta+.  Both first differences, not the second difference alone: the second
// difference vanishes whenever the eta enters the prediction linearly (#1756).
// It is never smaller than |sm + sp - 2*s0|, so no eta the second difference
// called informative becomes uninformative.
static inline double ueInformStat(double sm, double s0, double sp) {
  return std::fabs(sp - s0) + std::fabs(sm - s0);
}

#endif
