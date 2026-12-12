#include "omegaMap.h"
#include <array>

// Contiguous blocks of the zero pattern: cut after row r when nothing links rows <= r to columns > r.
static std::vector<int> omegaBlockEnds(const arma::mat &p) {
  const int d = p.n_rows;
  std::vector<int> ends;
  for (int r = 0; r < d - 1; ++r) {
    bool linked = false;
    for (int a = 0; a <= r && !linked; ++a)
      for (int b = r + 1; b < d && !linked; ++b) linked = p(a, b) != 0.0 || p(b, a) != 0.0;
    if (!linked) ends.push_back(r);
  }
  ends.push_back(d - 1);
  return ends;
}

// A block repeats an earlier one when all its rows name the same earlier block (same = its row numbers).
static int omegaMaster(const std::vector<int> &st, const std::vector<int> &en, int b, const arma::ivec &same) {
  if (same.n_elem == 0) return -1;
  const int m = en[b] - st[b] + 1;
  for (int a = 0; a < b; ++a) {
    if (en[a] - st[a] + 1 != m) continue;
    bool eq = true;
    for (int r = 0; r < m && eq; ++r) eq = same(st[b] + r) != 0 && same(st[b] + r) == st[a] + r + 1;
    if (eq) return a;
  }
  return -1;
}

OmegaMap omegaMapBuild(const arma::mat &pattern, const arma::ivec &same, int xf) {
  OmegaMap m;
  m.d = pattern.n_rows;
  const std::vector<int> en = omegaBlockEnds(pattern);
  std::vector<int> st(en.size(), 0), first(en.size(), 0);
  for (size_t b = 1; b < en.size(); ++b) st[b] = en[b - 1] + 1;
  for (size_t b = 0; b < en.size(); ++b) {
    const int sz = en[b] - st[b] + 1, mast = omegaMaster(st, en, b, same);
    if (mast >= 0) first[b] = first[mast];
    else { first[b] = m.ntheta; m.ntheta += sz * (sz + 1) / 2; }
    int c = first[b];
    for (int col = 0; col < sz; ++col)
      for (int row = 0; row <= col; ++row) {
        m.k.push_back(c++);
        m.i.push_back(st[b] + row);
        m.j.push_back(st[b] + col);
        m.xf.push_back(row == col ? xf : (int)OMEGA_XF_ID);
      }
  }
  return m;
}

// f, f', f'' of one cell at theta
static void omegaCell(int xf, double t, double *f) {
  switch (xf) {
  case OMEGA_XF_SQRT: f[0] = t * t; f[1] = 2.0 * t; f[2] = 2.0; break;
  case OMEGA_XF_LOG: f[0] = f[1] = f[2] = std::exp(t); break;
  default: f[0] = t; f[1] = 1.0; f[2] = 0.0;
  }
}

// dOi_k = dU_k'U + U'dU_k, summed over the cells of theta k (row j += f' U[i,:], column j += f' U[:,i])
static void omegaFirst(const OmegaMap &m, const arma::vec &theta, const OmegaInvOut &o, OmegaInvOut &r) {
  r.dOi.zeros(m.d, m.d, m.ntheta);
  r.tr28.zeros(m.ntheta);
  for (size_t e = 0; e < m.size(); ++e) {
    double g[3];
    omegaCell(m.xf[e], theta[m.k[e]], g);
    arma::mat &D = r.dOi.slice(m.k[e]);
    const arma::rowvec ui = o.U.row(m.i[e]);
    D.row(m.j[e]) += g[1] * ui;
    D.col(m.j[e]) += g[1] * ui.t();
    if (m.i[e] == m.j[e]) r.tr28[m.k[e]] += g[1] / g[0];
  }
}

// d2Oi_kl = dU_k'dU_l + dU_l'dU_k + delta_kl (ddU_k'U + U'ddU_k); d2 ld5 is diagonal in (k, l)
static void omegaSecond(const OmegaMap &m, const arma::vec &theta, const OmegaInvOut &o, OmegaInvOut &r) {
  const int K = m.ntheta;
  std::vector<std::array<double, 3>> g(m.size());
  for (size_t e = 0; e < m.size(); ++e) omegaCell(m.xf[e], theta[m.k[e]], g[e].data());
  r.d2Oi.zeros(m.d, m.d, K * K);
  r.d2ld5.zeros(K, K);
  for (size_t e = 0; e < m.size(); ++e) {
    const int k = m.k[e], i = m.i[e], j = m.j[e];
    arma::mat &D = r.d2Oi.slice(k * K + k);
    D.row(j) += g[e][2] * o.U.row(i);
    D.col(j) += g[e][2] * o.U.row(i).t();
    if (i == j) r.d2ld5(k, k) += (g[e][2] * g[e][0] - g[e][1] * g[e][1]) / (g[e][0] * g[e][0]);
    for (size_t e2 = 0; e2 < m.size(); ++e2) {
      if (m.i[e2] != i) continue;   // (dU_k'dU_l)(j, j2) = f'_e f'_e2 when both cells share the row i
      const double v = g[e][1] * g[e2][1];
      r.d2Oi(j, m.j[e2], k * K + m.k[e2]) += v;
      r.d2Oi(m.j[e2], j, k * K + m.k[e2]) += v;
    }
  }
}

OmegaInvOut omegaInvCompute(const OmegaMap &m, const arma::vec &theta, int order) {
  OmegaInvOut r;
  r.U.zeros(m.d, m.d);
  for (size_t e = 0; e < m.size(); ++e) {
    double f[3];
    omegaCell(m.xf[e], theta[m.k[e]], f);
    r.U(m.i[e], m.j[e]) = f[0];
  }
  r.Oi = r.U.t() * r.U;
  for (int a = 0; a < m.d; ++a) r.ld5 += std::log(r.U(a, a));
  r.ld = 2.0 * r.ld5;
  if (order >= 1) omegaFirst(m, theta, r, r);
  if (order >= 2) omegaSecond(m, theta, r, r);
  return r;
}

// For the tests only: the map and every quantity as R objects.  xf: 1 sqrt, 2 log, 3 identity.
//[[Rcpp::export]]
Rcpp::List omegaMapDerivs_(const arma::mat &pattern, const arma::ivec &same, int xf, const arma::vec &theta,
                         int order) {
  const OmegaMap m = omegaMapBuild(pattern, same, xf == 3 ? 0 : xf);
  Rcpp::List ret = Rcpp::List::create(
    Rcpp::_["map"] = Rcpp::DataFrame::create(Rcpp::_["k"] = m.k, Rcpp::_["i"] = m.i, Rcpp::_["j"] = m.j,
                                             Rcpp::_["xf"] = m.xf),
    Rcpp::_["ntheta"] = m.ntheta);
  if ((int)theta.n_elem != m.ntheta) return ret;
  const OmegaInvOut o = omegaInvCompute(m, theta, order);
  ret["U"] = o.U; ret["Oi"] = o.Oi; ret["ld5"] = o.ld5; ret["ld"] = o.ld;
  auto slices = [](const arma::cube &c) {
    Rcpp::List l(c.n_slices);
    for (arma::uword s = 0; s < c.n_slices; ++s) l[s] = Rcpp::wrap(arma::mat(c.slice(s)));
    return l;
  };
  if (order >= 1) { ret["dOi"] = slices(o.dOi); ret["tr28"] = o.tr28; }
  if (order >= 2) { ret["d2Oi"] = slices(o.d2Oi); ret["d2ld5"] = o.d2ld5; }
  return ret;
}
