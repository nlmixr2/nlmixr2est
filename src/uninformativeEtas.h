#ifndef NLMIXR2EST_UNINFORMATIVE_ETAS_H
#define NLMIXR2EST_UNINFORMATIVE_ETAS_H

#include <cmath>

// Informativeness of an eta at one observation from its predictions at eta-,
// eta0 and eta+, summed over a subject's observations.  Both first differences,
// not the second difference alone: that vanishes for a linear eta effect (#1756).
// It is never smaller than |sm + sp - 2*s0|, so no eta the second difference
// called informative becomes uninformative.
static inline double ueInformStat(double sm, double s0, double sp) {
  return std::fabs(sp - s0) + std::fabs(sm - s0);
}

#endif
