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

// The columns of a model read from its tape (.foceiLinCmtSlotLines()): the value of every used slot; its derivatives
// that are not 0 (at: the slot, then up to three directions, 1-based, 0 none); and those of R = R(f, sigma): R', R'',
// (order 3: R''',) then per residual theta d2R/df dsigma (order 3: d3R/df2 dsigma, d3R/df dsigma dsigma_j).
// `used`: a slot's number in the order of linCmtB()'s arguments (1 .. 2 ncmt, 7 = ka), or 8 + 4 * compartment + dose
// parameter; the first nLane are the lanes the kernel differentiates.
struct LcCols {
  std::vector<int> slot, d, r, at, used;
  int nLane = 0, nDir = 0, ncmt = 0, oral = 0, order = 0, nSig = 0;
  template <class F> void read(Rcpp::List l, F ix) {   // ix: a list entry of columns to their positions
    slot = ix(l["slot"]); d = ix(l["d"]); r = ix(l["r"]);
    at = Rcpp::as<std::vector<int> >(l["at"]); used = Rcpp::as<std::vector<int> >(l["used"]);
    nLane = l["nLane"]; nDir = l["nDir"]; ncmt = l["ncmt"]; oral = l["oral"]; order = l["order"];
    nSig = l["nSig"];
  }
  int sig(int k) const { return order < 3 ? 2 + k : 3 + k * (2 + nSig); }   // r's place of d2R/df dsigma_k
  bool dose() const { return std::any_of(used.begin(), used.end(), [](int k) { return k > 7; }); }
  // do they fit the kernel, the directions and each other?  The readers index their buffers by them
  bool ok(int order_, int nDir_) const {
    return order == order_ && nDir == nDir_ && nDir > 0 && ncmt > 0 && ncmt < 4 && (oral == 0 || oral == 1) &&
      slot.size() == used.size() && nLane <= (int)used.size() && (int)r.size() == sig(nSig) && atOk() && usedOk();
  }
  bool atOk() const {   // a lane and one to three directions
    if (at.size() != 4 * d.size()) return false;
    for (size_t p = 0; p < at.size(); ++p) if (at[p] < (p % 4 < 2) || at[p] > (p % 4 ? nDir : nLane)) return false;
    return true;
  }
  bool usedOk() const {   // each once, v1 (2) among the lanes
    for (size_t s = 0; s < used.size(); ++s) {
      const int k = used[s];
      const bool par = k >= 1 && (k <= 2 * ncmt || (k == 7 && oral == 1));
      if (!par && !(k >= 8 && k < 8 + 4 * (ncmt + oral))) return false;
      if (std::count(used.begin(), used.end(), k) != 1) return false;
    }
    return std::find(used.begin(), used.begin() + nLane, 2) != used.begin() + nLane;
  }
};
struct LcVals {   // the values of one subject
  struct Item { int slot, a, b, c; double v; };
  std::vector<double> slot, D;   // D: slot-major, then the direction
  std::vector<Item> d2, d3;
  arma::mat r;                   // [obs][LcCols::r]
  int rows = 0, why = 0;         // the rows read; rxode2lincmt's reason for a refusal
  void reset(const LcCols &C, int nobs) {
    slot.assign(C.slot.size(), 0.0); D.assign(C.slot.size() * C.nDir, 0.0);
    d2.clear(); d3.clear();
    r.zeros(nobs, C.r.size());
    rows = why = 0;
  }
  // observation o from the model's outputs l: the slots are constant in a subject, a floored R is constant (`flat`)
  void row(const LcCols &C, int o, const double *l, bool flat) {
    if (o == 0) first(C, l);
    ++rows;
    if (o < (int)r.n_rows && !flat) for (size_t p = 0; p < C.r.size(); ++p) r(o, p) = l[C.r[p]];
  }
  void first(const LcCols &C, const double *l) {
    for (size_t p = 0; p < slot.size(); ++p) slot[p] = l[C.slot[p]];
    for (size_t p = 0; p < C.d.size(); ++p) {
      const int *at = &C.at[4 * p];
      const double v = l[C.d[p]];
      if (at[2] == 0) D[(size_t)(at[0] - 1) * C.nDir + at[1] - 1] = v;
      else (at[3] == 0 ? d2 : d3).push_back({at[0] - 1, at[1] - 1, at[2] - 1, at[3] - 1, v});
    }
  }
};

struct LcDirs {
  int nobs, q, m, vp;          // observations, etas, lanes, the central volume's place among them
  double v;                    // its value
  const double *f;             // C of every observation
  const LcVals &V;
  double D(int s, int l) const { return V.D[(size_t)s * q + l]; }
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
        double r = -(D(vp, l) * aw[(size_t)j] + aw[(size_t)l] * D(vp, j)) / v;
        for (int o = 0; o < nobs; ++o) r += kap[o] * al[o] * aj[o];
        Q(l, j) = Q(j, l) = r;
      }
    for (const auto &x : V.d2) {
      const double r = gw[(size_t)x.slot] * x.v / v;
      Q(x.a, x.b) += r;
      if (x.a != x.b) Q(x.b, x.a) += r;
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
// The lanes, the kernel's slot vector and the central volume's place among the lanes, from the slots' values
static inline int lcLanes(const LcCols &C, const std::vector<double> &val, std::vector<int> &lane,
                          std::vector<double> &th) {
  lane.clear(); th.assign((size_t)(2 * C.ncmt + C.oral), 0.0);
  int vp = -1;
  for (int s = 0; s < (int)C.used.size(); ++s) {
    const int k = C.used[(size_t)s], at = k > 7 || k <= 2 * C.ncmt ? k - 1 : 2 * C.ncmt;
    if (s < C.nLane) lane.push_back(at);
    if (k <= 7) th[(size_t)at] = val[(size_t)s];
    if (k == 2) vp = s;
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
