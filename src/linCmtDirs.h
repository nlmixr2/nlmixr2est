#ifndef __NM_LINCMTDIRS_H__
#define __NM_LINCMTDIRS_H__
// From rxode2lincmt's sweep of a linCmt() subject (linCmtAdjObs), which works in the kernel's slots, to the etas: the
// part the adjoint gradient and the exact inner Hessian share.
// C = A / v, the slots s with D = ds/deta and D2 = d2s/deta2, g = dA/ds.  For a weight w on every observation
//   v sum_o w C_lm = sum_sr H_sr D_sl D_rm + sum_o w (sum_s g_s D2_slm - a_m D_vl - a_l D_vm - C D2_vlm)
// with a_l = dC/deta_l and H_sr = sum_o w A_sr, the one matrix the sweep gives.
#include <algorithm>
#include <vector>
#include "armahead.h"

typedef struct {   // rxode2lincmt's linCmtAdjObsArgs (linCmtAdjApi.h)
  int ncmt, oral, trans;
  const double *th;
  int nLane;
  const int *lane;
  int nObs;
  const int *obsRow;
  int (*seed)(void *ctx, const double *g, double *wH, double *wA);
  void *ctx;
  double *H, *p;
  int why;
  const double *laneVal;
} lcAdjObsArgs;
// rxode2lincmt's LINCMT_ADJ_OBS_LAYOUT for this struct; its entry linCmtAdjObsLayout gives the installed one
static const int lcAdjObsLayout = 2000 + (int)sizeof(lcAdjObsArgs);
typedef int (*lcAdjObs_t)(rx_solving_options_ind *ind, lcAdjObsArgs *a);

// its reasons (linCmtAdjObsArgs::why)
static inline const char *lcSweepWhy(int why) {
  switch (why) {
  case 3: return "no record of the solve";
  case 4: return "a dosing record it does not follow";
  case 6: return "dosing records that do not give the amounts of the solve";
  default: return "bad arguments";
  }
}

typedef struct {   // rxode2lincmt's linCmtThirdArgs (linCmtAdjApi.h)
  int ncmt, oral, trans;
  const double *th;
  int nLane;
  const int *lane;
  int nObs;
  const int *obsRow;
  int nW;
  const double *w;
  double *out;
  int why;
  const double *laneVal;
  int order;
} lcThirdArgs;
// rxode2lincmt's LINCMT_THIRD_LAYOUT for this struct; its entry linCmtThirdLayout gives the installed one
static const int lcThirdLayout = 2000 + (int)sizeof(lcThirdArgs);
typedef int (*lcThird_t)(rx_solving_options_ind *ind, lcThirdArgs *a);
static inline const char *lcThirdWhy(int why) {
  switch (why) {
  case 0: return "its solve or sensitivities were not usable";
  case 4: return "it has a dosing record the third-order run does not follow";
  case 6: return "two of its disposition rates nearly coincide";
  default: return "its records are not in the order of the solve";
  }
}

struct LcDirs {
  int nobs, q, m, vp;          // observations, etas, slots, the central volume's place among them
  double v;                    // its value
  const double *f;             // C of every observation
  const double *lcD, *lcD2;    // slot-major, then the eta or the pair (i <= j)
  double D(int s, int l) const { return lcD[(size_t)s * q + l]; }
  double D2(int s, int l, int k) const {
    const int i = std::min(l, k), j = std::max(l, k);
    return lcD2[(size_t)s * (q * (q + 1) / 2) + (size_t)j * (j + 1) / 2 + i];
  }
  // dC/deta_l of every observation
  void first(const double *g, int l, double *a) const {
    const double dv = D(vp, l) / v;
    for (int o = 0; o < nobs; ++o) a[o] = -f[o] * dv;
    for (int s = 0; s < m; ++s) {
      const double d = D(s, l) / v;
      if (d != 0.0) for (int o = 0; o < nobs; ++o) a[o] += g[(size_t)o * m + s] * d;
    }
  }
  // sum_o b (g_s - C at s = v) for a weight column b, the weight of the slots' second eta derivatives
  void slotWeight(const double *g, const double *b, double *gb) const {
    std::fill(gb, gb + m, 0.0);
    for (int o = 0; o < nobs; ++o) {
      for (int s = 0; s < m; ++s) gb[s] += b[o] * g[(size_t)o * m + s];
      gb[vp] -= b[o] * f[o];
    }
  }
  // sum_o (kap a_l a_j + w C_lj) but for the sweep's part; a: nobs x q
  template <class Mat>
  void quad(const double *g, const double *a, const double *w, const double *kap, std::vector<double> &gw,
            std::vector<double> &aw, Mat &Q) const {
    gw.resize((size_t)m); aw.assign((size_t)q, 0.0);
    slotWeight(g, w, gw.data());
    for (int l = 0; l < q; ++l) {
      const double *al = a + (size_t)l * nobs;
      for (int o = 0; o < nobs; ++o) aw[(size_t)l] += w[o] * al[o];
    }
    for (int l = 0; l < q; ++l)
      for (int j = 0; j <= l; ++j) {
        const double *al = a + (size_t)l * nobs, *aj = a + (size_t)j * nobs;
        double r = -(D(vp, l) * aw[(size_t)j] + aw[(size_t)l] * D(vp, j));
        for (int s = 0; s < m; ++s) r += gw[(size_t)s] * D2(s, l, j);
        r /= v;
        for (int o = 0; o < nobs; ++o) r += kap[o] * al[o] * aj[o];
        Q(l, j) = Q(j, l) = r;
      }
  }
  // the sweep's part, sum_sr H_sr D_sl D_rj / v
  template <class Mat>
  void sweep(const double *H, Mat &Q) const {
    for (int j = 0; j < q; ++j)
      for (int r = 0; r < m; ++r) {
        const double d = D(r, j) / v;
        if (d == 0.0) continue;
        for (int l = 0; l < q; ++l)
          for (int s = 0; s < m; ++s) Q(l, j) += D(s, l) * H[(size_t)s * m + r] * d;
      }
  }
};
// The lanes, the kernel's slot vector and the central volume's place of the slots `used` (their numbers in the order of
// linCmtB()'s arguments, > 7 a dose parameter: the kernel's lane code + 1) with the values val; -1 without a volume
static inline int lcLanes(const std::vector<int> &used, const double *val, int ncmt, int oral, std::vector<int> &lane,
                          std::vector<double> &th) {
  lane.clear(); th.assign((size_t)(2 * ncmt + oral), 0.0);
  int vp = -1;
  for (size_t s = 0; s < used.size(); ++s) {
    const int k = used[s];
    lane.push_back(k > 7 || k <= 2 * ncmt ? k - 1 : 2 * ncmt);
    if (k <= 7) th[(size_t)lane.back()] = val[s];
    if (k == 2) vp = (int)s;
  }
  return vp;
}
// The positions of the observations among a solved subject's records
static inline void lcObsRows(const rx_solving_options_ind *ind, std::vector<int> &obsRow) {
  obsRow.clear();
  for (int i = 0; i < ind->n_all_times; ++i) {
    const int raw = ind->ix[i];
    if ((raw >= 0 ? ind->evid[raw] : ind->extraDoseEvid[-1 - raw]) == 0) obsRow.push_back(i);
  }
}
#endif
