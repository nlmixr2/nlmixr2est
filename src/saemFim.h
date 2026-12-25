// Running averages behind SAEM's Louis information (#2331, #2360).
#ifndef NLMIXR2EST_SAEM_FIM_H
#define NLMIXR2EST_SAEM_FIM_H

#include <RcppArmadillo.h>

// Louis' identity, I = E[-H] - sum_i (E[s_i s_i'] - E[s_i] E[s_i]'), over the
// posterior draws of independent subjects i with complete-data scores s_i.
struct saemFimAvg {
  arma::mat g;  // average of -H - sum_i s_i s_i'
  arma::mat s;  // average scores, one row per subject

  void init(int n, int p) {
    g.zeros(p, p);
    s.zeros(n, p);
  }

  // One iteration's chain averages, with a running-average gain
  void add(const arma::mat &gi, const arma::mat &si, double gain) {
    g += gain * (gi - g);
    s += gain * (si - s);
  }

  arma::mat info() const { return g + s.t() * s; }
};

#endif
