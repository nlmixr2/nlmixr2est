// The outer Hessian of a linCmt() model from ONE solve of its second-order outer model (included by inner.cpp).
// foceiRSubjectFR_ reads the third order only as T(s, t) = sum_o,l alpha_l d3f(l, s, t) + beta_l d3R(l, s, t).  With
// R = R(f, sigma) and f = C(slots), that is the third derivative of sum_o w_l C, w_l = alpha_l + beta_l dR/df, in the
// slots (rxode2lincmt's linCmtThird, over the tape of the solve), the slots' own derivatives (constant in a subject),
// and products of what the solve gives.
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
} lcThirdArgs;
// rxode2lincmt's LINCMT_THIRD_LAYOUT for this struct; its entry linCmtThirdLayout gives the installed one
static const int lcThirdLayout = 1000 + (int)sizeof(lcThirdArgs);
extern "C" SEXP _nlmixr2est_lincmtThirdOk(void) {   // R_GetCCallable raises an R error without the entry: tryCatch()
  const int have = ((int (*)(void))R_GetCCallable("rxode2lincmt", "linCmtThirdLayout"))();
  return Rf_ScalarLogical(have == lcThirdLayout);
}
typedef int (*lcThird_t)(rx_solving_options_ind *ind, lcThirdArgs *a);
static lcThird_t lcThirdFn = NULL;

struct LhCtx {
  const HsCtx &H;
  std::vector<arma::mat> &corr;
  std::vector<int> &why;   // rxode2lincmt's reason for a refused subject
};
struct LhSub {   // one subject: the rows' own columns
  std::vector<double> slot, d;
  arma::mat r;   // [obs][lhR]
};
static bool linCmtHessOn(const FoceiGradPooledSetup &g) {
  return op_focei.lcEventWhy.empty() && !g.lhSlot.empty() && nmLinCmtAdjSet != NULL && g.nAGQ <= 1 &&
    g.lhAt.size() == 4 * g.lhD.size() && (int)g.lhR.size() == 3 + g.nsig * (2 + g.nsig);
}
static void lhReadRow(const FoceiGradPooledSetup &G, int ko, const double *l, LhSub &S) {
  if (ko == 0) {
    for (size_t p = 0; p < G.lhSlot.size(); ++p) S.slot[p] = l[G.lhSlot[p]];
    for (size_t p = 0; p < G.lhD.size(); ++p) S.d[p] = l[G.lhD[p]];
  }
  if (ko >= (int)S.r.n_rows || l[G.rvarf] < foceiRFloor) return;   // a floored R is constant
  for (size_t p = 0; p < G.lhR.size(); ++p) S.r(ko, p) = l[G.lhR[p]];
}
// the slots' derivatives as arrays over (slot, direction) and lists of the higher orders
struct LhSlots {
  struct Item { int slot, a, b, c; double v; };
  arma::mat D;                       // [slot][direction]
  std::vector<Item> d2, d3;
  LhSlots(const FoceiGradPooledSetup &G, const LhSub &S) : D(G.lhSlot.size(), G.nd, arma::fill::zeros) {
    for (size_t p = 0; p < S.d.size(); ++p) {
      const int *at = &G.lhAt[4 * p];
      if (at[2] == 0) D(at[0] - 1, at[1] - 1) = S.d[p];
      else (at[3] == 0 ? d2 : d3).push_back({at[0] - 1, at[1] - 1, at[2] - 1, at[3] - 1, S.d[p]});
    }
  }
};
// the derivatives of one weighted sum: g, H and T' D_l
struct LhSum {
  arma::vec g;
  arma::mat H, TD;
  LhSum(const double *o, const arma::vec &dl) : g(o + 1, dl.n_elem), H(dl.n_elem, dl.n_elem),
                                                TD(dl.n_elem, dl.n_elem, arma::fill::zeros) {
    const int n = (int)dl.n_elem;
    const double *h = o + 1 + n, *t = h + n * (n + 1) / 2;
    for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) {
      H(i, j) = H(j, i) = *h++;
      for (int k = 0; k <= j; ++k) third(i, j, k, *t++, dl);
    }
  }
  void third(int i, int j, int k, double v, const arma::vec &dl) {
    TD(j, k) += v * dl[i];
    if (j != k) TD(k, j) += v * dl[i];
    if (i != j) {
      TD(i, k) += v * dl[j];
      if (i != k) TD(k, i) += v * dl[j];
    }
    if (k != i && k != j) {
      TD(i, j) += v * dl[k];
      if (i != j) TD(j, i) += v * dl[k];
    }
  }
};
// d3 sum_o w_l C along (eta l, s, t), added over l
static void lhConc(const LhSlots &P, const double *out, int len, int ne, arma::mat &T) {
  const int nd = (int)P.D.n_cols, m = (int)P.D.n_rows;
  arma::mat Q(m, m, arma::fill::zeros), U(m, nd, arma::fill::zeros);   // U(j, s) = sum_l H_ij d2 slot_i(l, s)
  arma::vec h(m, arma::fill::zeros);
  arma::mat add(nd, nd, arma::fill::zeros);
  std::vector<LhSum> sum;
  for (int l = 0; l < ne; ++l) {
    sum.emplace_back(out + (size_t)l * len, arma::vec(P.D.col(l)));
    Q += sum.back().TD;
    h += sum.back().H * P.D.col(l);
  }
  for (const auto &x : P.d2) {
    if (x.a < ne) U.col(x.b) += x.v * sum[(size_t)x.a].H.col(x.slot);
    if (x.b < ne && x.a != x.b) U.col(x.a) += x.v * sum[(size_t)x.b].H.col(x.slot);
    add(x.a, x.b) += h[x.slot] * x.v;
    if (x.a != x.b) add(x.b, x.a) += h[x.slot] * x.v;
  }
  for (const auto &x : P.d3) {
    int p[3] = {x.a, x.b, x.c};
    std::sort(p, p + 3);
    do if (p[0] < ne) add(p[1], p[2]) += sum[(size_t)p[0]].g[x.slot] * x.v; while (std::next_permutation(p, p + 3));
  }
  const arma::mat UD = U.t() * P.D;
  T.submat(0, 0, nd - 1, nd - 1) += P.D.t() * Q * P.D + UD + UD.t() + add;
}
// the products of lower orders in d3R: b = beta, r = dR/df.. of lhReadRow
static void lhVar(const FoceiGradPooledSetup &G, const VaeOuterE &E, const arma::mat &b, const arma::mat &r,
                  arma::mat &T) {
  const int nd = G.nd, ns = G.nsg, ne = G.neta;
  arma::vec bA(nd);
  for (int o = 0; o < E.nobs; ++o) {
    double ba = 0.0;
    for (int l = 0; l < ne; ++l) ba += b(o, l) * E.a(o, l);
    for (int s = 0; s < nd; ++s) {
      bA[s] = 0.0;
      for (int l = 0; l < ne; ++l) bA[s] += b(o, l) * E.A(o, l, s);
    }
    for (int s = 0; s < nd; ++s) for (int t = 0; t < nd; ++t)
      T(s, t) += r(o, 1) * (ba * E.A(o, s, t) + E.a(o, s) * bA[t] + E.a(o, t) * bA[s]) +
        r(o, 2) * ba * E.a(o, s) * E.a(o, t);
    for (int k = 0; k < ns; ++k) {
      const int at = 3 + (G.sigCol[(size_t)k] - 1) * (2 + G.nsig);   // the model's own order of the residual thetas
      for (int s = 0; s < nd; ++s) {
        const double v = r(o, at) * bA[s] + r(o, at + 1) * ba * E.a(o, s);
        T(s, nd + k) += v; T(nd + k, s) += v;
      }
      for (int j = 0; j < ns; ++j) T(nd + k, nd + j) += r(o, at + 1 + G.sigCol[(size_t)j]) * ba;
    }
  }
}
// the solve's outputs of one subject into E and S
static bool lhRead(rx_solving_options_ind *ind, int cSub, const HsCtx &H, std::vector<int> &obsRow, LhSub &S) {
  const FoceiGradPooledSetup &G = *H.G;
  for (int i = 0; i < ind->n_all_times; ++i) {
    const int raw = ind->ix[i];
    if ((raw >= 0 ? ind->evid[raw] : ind->extraDoseEvid[-1 - raw]) == 0) obsRow.push_back(i);
  }
  const int nobs = (int)obsRow.size();
  VaeOuterE &E = (*H.Es)[(size_t)cSub];
  if (nobs == 0) return false;
  outerAllocE(E, G, nobs, G.neta);
  E.nobs = nobs;
  S.slot.assign(G.lhSlot.size(), 0.0); S.d.assign(G.lhD.size(), 0.0);
  S.r.zeros(nobs, G.lhR.size());
  std::vector<double> lhs((size_t)std::max(op_focei.vaeOuterNlhs, odeSwapNlhs(odeSlotOuter)));
  std::function<void(int, const double *)> grab = [&](int ko, const double *l) { lhReadRow(G, ko, l, S); };
  if (!outerReadE(odeSlotOuter, rx, H.op, ind, cSub, &rxVaeOuter, G, G.neta, nobs, lhs.data(), E, &grab)) return false;
  E.ok = true;
  return foceiHessianExpand(E, G, H.pop == nullptr);
}
static int lhCbRun(rx_solving_options_ind *ind, int cSub, const LhCtx &X) {
  const HsCtx &H = X.H;
  const FoceiGradPooledSetup &G = *H.G;
  VaeOuterE &E = (*H.Es)[(size_t)cSub];
  int &ok = (*H.ok)[(size_t)cSub];
  ok = 0;
  std::vector<int> obsRow, lane;
  LhSub S;
  GradPooledBlocks obs;
  if (!lhRead(ind, cSub, H, obsRow, S)) return 0;
  (*H.pre)[(size_t)cSub] = 1;
  if (!foceiHessianStackObs(G, E, cSub, E.nobs, obs)) return 0;
  arma::mat al, be;
  hsSeedEtaKernel(cSub, E.nobs, H, E, obs, al, be);
  const int ne = G.neta, m = (int)G.lhUsed.size(), nc = 2 * G.lhNcmt;
  std::vector<double> th((size_t)(nc + G.lhOral), 0.0);
  for (int s = 0; s < m; ++s) {
    lane.push_back(std::min(G.lhUsed[(size_t)s] - 1, nc));   // ka is the slot after the last volume
    th[(size_t)lane.back()] = S.slot[(size_t)s];
  }
  arma::mat w = al.cols(0, ne - 1);
  w += be.cols(0, ne - 1).each_col() % S.r.col(0);
  const int len = 1 + m + m * (m + 1) / 2 + m * (m + 1) * (m + 2) / 6;
  std::vector<double> out((size_t)len * ne);
  lcThirdArgs a = {G.lhNcmt, G.lhOral, 1, th.data(), m, lane.data(), E.nobs, obsRow.data(), ne, w.memptr(),
                   out.data(), 0};
  // (3: no record changes the central amount before an observation: the sums are 0)
  if (!lcThirdFn(ind, &a) && a.why != 3) { X.why[(size_t)cSub] = a.why; return 0; }
  arma::mat &T = X.corr[(size_t)cSub];
  T.zeros(G.nd + G.nsg, G.nd + G.nsg);
  lhConc(LhSlots(G, S), out.data(), len, ne, T);
  lhVar(G, E, be, S.r, T);
  ok = T.is_finite();
  return 0;
}
static int lhCb(rx_solving_options_ind *ind, int cSub, void *ctx) {
  const LhCtx &X = *(const LhCtx *)ctx;
  return adjSeedGuard(cSub, 0, X.H.op->neq, &(*X.H.ok)[(size_t)cSub], [&]() { return lhCbRun(ind, cSub, X); });
}
// the refusals of a call: the first one of the fit is said once at its end
static void linCmtHessRefused(const std::vector<char> &refused, const std::vector<int> &why) {
  const size_t id = std::find(refused.begin(), refused.end(), 1) - refused.begin();
  if (id == refused.size() || !op_focei.lcHessWhy.empty()) return;
  const int n = (int)std::count(refused.begin(), refused.end(), 1);
  const char *txt = why[id] == 6 ? "two of its disposition rates nearly coincide" :
    why[id] == 4 ? "it has a steady-state record the third-order run does not follow" :
    why[id] == 0 ? "its solve or sensitivities were not usable" : "its records are not in the order of the solve";
  op_focei.lcHessWhy = "subject no. " + std::to_string(id + 1) + " was refused (" + txt + ")";
  if (n > 1) op_focei.lcHessWhy += ", and " + std::to_string(n - 1) + " more";
}
// The solve and T of every subject; refused [subject]: 1 for one that needs the differences (T = 0)
static void linCmtHessSolve(const FoceiGradPooledSetup &g, const std::vector<double> &theta, const arma::mat &eta,
                            int cores, std::vector<VaeOuterE> &base, std::vector<arma::mat> &corr,
                            const std::vector<VaeOuterE> *pop, std::vector<char> &refused) {
  const size_t ns = base.size();
  rx_solving_options *op = getSolvingOptions(rx);
  std::vector<char> pre(ns, 0);
  std::vector<int> ok(ns, 0), why(ns, 0);
  std::vector<arma::vec> gam(ns), del(ns);
  corr.assign(ns, arma::mat());
  HsCtx H{&g, op, &base, &pre, &ok, &gam, &del, nullptr, pop, false};
  LhCtx X{H, corr, why};
  {
    struct Reg { ~Reg() { nmLinCmtAdjSet(NULL, NULL); } } reg;
    lcThirdFn = (lcThird_t)R_GetCCallable("rxode2lincmt", "linCmtThird");   // here: the main thread
    nmLinCmtAdjSet((void *)lhCb, &X);
    outerSolveFill(odeSlotOuter, &rxVaeOuter, theta, eta, g, cores, op, (int)ns, g.neta, base, -1, &pre);
  }
  refused.assign(ns, 0);
  for (size_t id = 0; id < ns; ++id) if (!ok[id]) {
    refused[id] = 1;
    corr[id].zeros(g.nd + g.nsg, g.nd + g.nsg);
  }
  linCmtHessRefused(refused, why);
}
