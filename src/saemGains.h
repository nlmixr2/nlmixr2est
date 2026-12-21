// SAEM stochastic-approximation gains in closed form.
#ifndef NLMIXR2EST_SAEM_GAINS_H
#define NLMIXR2EST_SAEM_GAINS_H

#include <cmath>

struct saemGainSet {
  double sa;      // parameter (sufficient-statistic) step
  double saSplit; // msaem mixProb and split-eta columns
  double avg;     // running averages: posterior phi moments
  double fim;     // running average of the Louis information
  double mix;     // annealed mixProb
};

// The gains of schedule iteration kiter (0-based).
//  - sa: 1 through the burn-in (kiter < nBurn), then 1/(k + 1)^emExp on the k-th
//    EM iteration, continuing the burn-in's last 1/1; with no burn-in the EM phase
//    starts at 1/1.  An nBurn="auto" stop jumps kiter to nBurn, so the EM phase
//    starts at 1/2 however long the burn-in ran.
//  - avg and mix count the iterations actually run, n = kiter - burnShift + 1:
//    avg is 1 for n <= 300, then 1/(n - 300); mix is 1/n^mixExp (mixExp < 0: sa).
//  - fim is avg, but starts averaging halfway through the EM phase when that comes
//    first, so a short run still averages (#2331).  The midpoint is the planned one: a
//    run stopped before it (autoStop, plateauStop, stop file) keeps its last draw.
//  - saSplit stays 1 for the first 80% of the iterations run, then follows sa.
// Every gain is 0 in the covariance phase (kiter >= niter), which freezes theta.
static inline saemGainSet saemGains(unsigned int kiter, unsigned int nBurn,
                                    unsigned int niter, unsigned int burnShift,
                                    double mixExp, double emExp) {
  saemGainSet g = {0.0, 0.0, 0.0, 0.0, 0.0};
  if (kiter >= niter) return g;
  const unsigned int nRun = kiter - burnShift;
  const unsigned int avgFlat = 300;
  g.sa = kiter < nBurn ? 1.0 : 1.0 / std::pow((double)(kiter - nBurn + (nBurn > 0 ? 2 : 1)), emExp);
  g.saSplit = nRun < (unsigned int)(0.8 * (niter - burnShift)) ? 1.0 : g.sa;
  g.avg = nRun < avgFlat ? 1.0 : 1.0 / (double)(nRun - avgFlat + 1);
  // in iterations run, as avgFlat is
  const unsigned int fimHalf = nBurn - burnShift + (niter > nBurn ? (niter - nBurn) / 2 : 0);
  const unsigned int fimFlat = fimHalf < avgFlat ? fimHalf : avgFlat;
  g.fim = nRun < fimFlat ? 1.0 : 1.0 / (double)(nRun - fimFlat + 1);
  g.mix = mixExp < 0.0 ? g.sa : 1.0 / std::pow((double)(nRun + 1), mixExp);
  return g;
}

#endif
