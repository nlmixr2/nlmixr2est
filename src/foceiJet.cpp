// Test entry points of the jet evaluator (foceiJet.h). Nothing in the estimation calls these yet.
#include <Rcpp.h>
#include <string>
#include "foceiJet.h"
#include "rxomp.h"

static JetProg jetProgFromR(const Rcpp::IntegerVector &op, const Rcpp::IntegerVector &a, const Rcpp::IntegerVector &b,
                            const Rcpp::NumericVector &cst, int nIn, const Rcpp::IntegerVector &out) {
  JetProg p;
  p.nOps = op.size();
  p.nIn = nIn;
  p.nC = cst.size();
  if (a.size() != p.nOps || b.size() != p.nOps) Rcpp::stop("op, a and b must have the same length");
  p.op.assign(op.begin(), op.end());
  p.a.assign(a.begin(), a.end());
  p.b.assign(b.begin(), b.end());
  p.c.assign(cst.begin(), cst.end());
  p.out.assign(out.begin(), out.end());
  const int base = nIn + p.nC;
  for (int k = 0; k < p.nOps; k++) {
    if (p.op[k] < 0 || p.op[k] >= JOP_COUNT) Rcpp::stop("operation %d: unknown code %d", k + 1, p.op[k]);
    if (p.a[k] < 0 || p.a[k] >= base + k) Rcpp::stop("operation %d: operand a out of range", k + 1);
    bool bs = jetOpTakesSlotB(p.op[k]);
    if (bs && (p.b[k] < 0 || p.b[k] >= base + k)) Rcpp::stop("operation %d: operand b out of range", k + 1);
    if ((p.op[k] == JOP_POWR || p.op[k] == JOP_PLAIN + JOP_POWR) && p.b[k] < nIn) Rcpp::stop("operation %d: a real exponent must be a constant", k + 1);
  }
  for (int o : p.out)
    if (o < 0 || o >= p.nSlots()) Rcpp::stop("output slot out of range");
  return p;
}

static JetGuards jetGuardsFromR(const Rcpp::IntegerVector &g) {
  if (g.size() != 3) Rcpp::stop("guards: safeLog, safeZero, safePow");
  return JetGuards{g[0], g[1], g[2]};
}

//' Evaluate an operation list on jets at nPts points (test entry)
//' @param X inputs, (q + 2) x nIn x nPts, column-major
//' @return outputs, (q + 2) x nOut x nPts
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector foceiJetEval_(Rcpp::IntegerVector op, Rcpp::IntegerVector a, Rcpp::IntegerVector b,
                                  Rcpp::NumericVector cst, int nIn, Rcpp::IntegerVector out, Rcpp::NumericVector X,
                                  int q, int nPts, Rcpp::IntegerVector guards, int nThreads) {
  if (q < 1 || q > 8) Rcpp::stop("q must be 1 to 8");
  JetProg p = jetProgFromR(op, a, b, cst, nIn, out);
  JetGuards g = jetGuardsFromR(guards);
  const size_t S = (size_t)q + 2, nOut = p.out.size();
  if ((size_t)X.size() != S * nIn * nPts) Rcpp::stop("X has the wrong length");
  Rcpp::NumericVector res(S * nOut * nPts);
  const double *x = X.begin();
  double *r = res.begin();
  if (nThreads < 1) nThreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nThreads)
#endif
  {
    std::vector<double> w((size_t)p.nSlots() * S);  // one work array per thread, reused for every point
    jetInitWork(p, w.data(), q);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < nPts; i++) {
      for (size_t j = 0; j < S * nIn; j++) w[j] = x[(size_t)i * S * nIn + j];
      jetEvalRun(p, w.data(), q, g);
      for (size_t o = 0; o < nOut; o++)
        for (size_t j = 0; j < S; j++) r[((size_t)i * nOut + o) * S + j] = w[(size_t)p.out[o] * S + j];
    }
  }
  return res;
}

//' The same list on plain numbers at nPts points (test entry)
//' @param X inputs, nIn x nPts
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector foceiJetEvalPlain_(Rcpp::IntegerVector op, Rcpp::IntegerVector a, Rcpp::IntegerVector b,
                                       Rcpp::NumericVector cst, int nIn, Rcpp::IntegerVector out, Rcpp::NumericVector X,
                                       int nPts, Rcpp::IntegerVector guards) {
  JetProg p = jetProgFromR(op, a, b, cst, nIn, out);
  JetGuards g = jetGuardsFromR(guards);
  const size_t nOut = p.out.size();
  if ((size_t)X.size() != (size_t)nIn * nPts) Rcpp::stop("X has the wrong length");
  Rcpp::NumericVector res(nOut * nPts);
  std::vector<double> w(p.nSlots());
  jetInitWorkPlain(p, w.data());
  for (int i = 0; i < nPts; i++) {
    for (int j = 0; j < nIn; j++) w[j] = X[(size_t)i * nIn + j];
    jetEvalPlain(p, w.data(), g);
    for (size_t o = 0; o < nOut; o++) res[(size_t)i * nOut + o] = w[p.out[o]];
  }
  return res;
}
