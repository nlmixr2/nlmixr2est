// Running averages behind SAEM's Louis information (#2331, #2360).
#ifndef NLMIXR2EST_SAEM_FIM_H
#define NLMIXR2EST_SAEM_FIM_H

#include <RcppArmadillo.h>
#include <vector>

// Louis' identity, I = E[-H] - sum_i (E[s_i s_i'] - E[s_i] E[s_i]'), over the
// posterior draws of independent subjects i with complete-data scores s_i.
// Batch means of the same averages give its Monte Carlo error; the batches
// double in length whenever maxBatch of them are full, so their number stays
// between maxBatch / 2 and maxBatch however long the run is.
struct saemFimAvg {
  static const int maxBatch = 20;
  arma::mat g;  // average of -H - sum_i s_i s_i'
  arma::mat s;  // average scores, one row per subject
  std::vector<arma::mat> bg, bs;  // complete batches' averages
  arma::mat cg, cs;               // sums of the batch being filled
  int len = 1, nCur = 0;          // iterations per batch, and in the current one

  void init(int n, int p) {
    g.zeros(p, p);
    s.zeros(n, p);
    restart();
  }

  void restart() {
    bg.clear(); bs.clear();
    cg.zeros(arma::size(g)); cs.zeros(arma::size(s));
    len = 1; nCur = 0;
  }

  // One iteration's chain averages, with a running-average gain; a gain of 1
  // starts the average (and the batches) over
  void add(const arma::mat &gi, const arma::mat &si, double gain) {
    if (gain >= 1.0) restart();
    g += gain * (gi - g);
    s += gain * (si - s);
    if (gain > 0.0) batch(gi, si);
  }

  void batch(const arma::mat &gi, const arma::mat &si) {
    cg += gi;
    cs += si;
    if (++nCur < len) return;
    bg.push_back(cg / len);
    bs.push_back(cs / len);
    cg.zeros(); cs.zeros();
    nCur = 0;
    if ((int)bg.size() < maxBatch) return;
    for (int b = 0; b < maxBatch / 2; ++b) {
      bg[b] = 0.5 * (bg[2 * b] + bg[2 * b + 1]);
      bs[b] = 0.5 * (bs[2 * b] + bs[2 * b + 1]);
    }
    bg.resize(maxBatch / 2);
    bs.resize(maxBatch / 2);
    len *= 2;
  }

  arma::mat info() const { return g + s.t() * s; }

  // The information of each batch, its score outer product linearized at the
  // overall average: their spread is the Monte Carlo error of info()
  arma::cube batchInfo() const {
    arma::cube r(g.n_rows, g.n_cols, bg.size());
    const arma::mat ss = s.t() * s;
    for (size_t b = 0; b < bg.size(); ++b) {
      const arma::mat x = bs[b].t() * s;
      r.slice(b) = bg[b] + x + x.t() - ss;
    }
    return r;
  }
};

#endif
