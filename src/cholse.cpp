#define STRICT_R_HEADER
#include "armahead.h"


using namespace Rcpp;
using namespace arma;

arma::mat gershNested(arma::mat A, int j, int n) {
  arma::mat g(n, 1, fill::zeros);
  double sumToI, sumAfterI;
  for (int ii = j; ii < n; ++ii){
    if (ii == 0){
      sumToI=0.0;
    } else if (j == ii){
      sumToI=arma::sum(arma::abs(A(ii, span(ii-1, j))));
    } else {
      sumToI=arma::sum(arma::abs(A(ii, span(j, ii-1))));
    }
    if (ii == n-1){
      sumAfterI = 0;
    } else {
      sumAfterI = arma::sum(arma::abs(A(span(ii+1, n-1), ii)));
    }
    g(ii, 0) = sumToI+sumAfterI-A(ii,ii);
  }
  return g;
}
// Suggested from https://gking.harvard.edu/files/help.pdf
// Translated from
//http://www.dynare.org/dynare-matlab-m2html/matlab/chol_SE.html
// Use tau1=sqrt(eps) instead of eps^1/3; In my tests eps^1/3 produces NaNs
bool cholSE0(arma::mat &Ao, arma::mat &E, arma::mat A, double tol) {
  int n = A.n_rows;
  double tau1 = tol;//
  double tau2 = tol;//tau1;
  bool phase1 = true;
  double delta = 0;
  int j;
  arma::mat P(n,1);
  // for (j = n; j--;) p(j,0) = j+1;
  arma::mat g(n,1, fill::zeros);
  // arma::mat E(n,1, fill::zeros);
  E = mat(n, 1, fill::zeros);
  double gamma = A(n-1,n-1);
  if (gamma < 0) phase1 = false;
  for (j = 0; j < n-1; j++){
    if (A(j, j) < 0) phase1 = false;
    if (A(j, j) > gamma) gamma = A(j,j);
  }
  double taugam = tau1*gamma;
  if (!phase1) g = gershNested(A, 0, n);
  // N=1 case
  if (n == 1){
    delta = tau2*std::fabs(A(0,0)) - A(0,0);
    if (delta > 0) E(0,0) = delta;
    if (A(0,0) == 0) E(0,0) = tau2;
    A(0,0)=_safe_sqrt(A(0,0)+E(0,0));
    Ao = A;
    return true;
  }
  int jp1, ii, k;
  double tempjj, temp=1., normj, tmp;
  for (j = 0; j < n-1;  j++){
    // Pivoting not included
    if (phase1){
      jp1 = j+1;
      if (A(j,j)>0){
        arma::mat tmp = (A(span(jp1,n-1),span(jp1,n-1))).diag() - A(span(jp1, n-1),j)%A(span(jp1, n-1),j)/A(j,j);
        double mintmp = tmp[0];
        for (ii = 1; ii < (int)tmp.size(); ii++) mintmp = (mintmp < tmp[ii]) ? mintmp : tmp[ii];
        if (mintmp < taugam) phase1=false;
      } else phase1 = false;

      if (phase1){
        // Do the normal cholesky update if still in phase 1
        A(j,j) = _safe_sqrt(A(j,j));
        tempjj = A(j,j);
        for (ii = jp1; ii < n; ii++){
          A(ii,j) = A(ii,j)/tempjj;
        }
        for (ii=jp1; ii <n; ii++){
          temp=A(ii,j);
          for (k = jp1; k < ii+1; k++){
            A(ii,k) = A(ii,k)-(temp * A(k,j));
          }
        }
        if (j == n-2){
          A(n-1,n-1)=_safe_sqrt(A(n-1,n-1));
        }
      } else {
        // Calculate the negatives of the lower Gershgorin bounds
        g=gershNested(A,j,n);
      }
    }

    if (!phase1){
      if (j != n-2){
        // Calculate delta and add to the diagonal. delta=max{0,-A(j,j) + max{normj,taugam},delta_previous}
        // where normj=sum of |A(i,j)|,for i=1,n, delta_previous is the delta computed at the previous iter and taugam is tau1*gamma.
        normj=arma::sum(arma::abs(A(span(j+1, n-1),j)));
        if (delta < 0) delta = 0;
        tmp  = -A(j,j)+normj;
        if (delta < tmp) delta = tmp;
        tmp  = -A(j,j)+taugam;
        if (delta < tmp) delta = tmp;
        // get adjustment based on formula on bottom of p. 309 of Eskow/Schnabel (1991)
        E(j,0) =  delta;
        A(j,j) = A(j,j) + E(j,0);
        // Update the Gershgorin bound estimates (note: g(i) is the negative of the Gershgorin lower bound.)
        if (A(j,j) != normj){
          temp = (normj/A(j,j)) - 1;
          for (ii = j+1; ii < n; ii++){
            g(ii) = g(ii) + std::fabs(A(ii,j)) * temp;
          }
        }
        for (int ii = j+1; ii < n; ii++){
          g(ii,0) = g(ii,0) + std::fabs(A(ii,j)) * temp;
        }
        // Do the cholesky update
        A(j,j) = _safe_sqrt(A(j,j));
        tempjj = A(j,j);
        for (ii = j+1; ii < n; ii++){
          A(ii,j) = A(ii,j) / tempjj;
        }
        for (ii = j+1; ii < n; ii++){
          temp = A(ii,j);
          for (k = j+1; k < ii+1; k++){
            A(ii,k) = A(ii,k) - (temp * A(k,j));
          }
        }
      } else {
        // Find eigenvalues of final 2 by 2 submatrix
        // Find delta such that:
        // 1.  the l2 condition number of the final 2X2 submatrix + delta*I <= tau2
        // 2. delta >= previous delta,
        // 3. min(eigvals) + delta >= tau2 * gamma, where min(eigvals) is the smallest eigenvalue of the final 2X2 submatrix
        // A(n-2,n-1)=A(n-1,n-2);
        //set value above diagonal for computation of eigenvalues
        A(n-2,n-1)=A(n-1,n-2); //set value above diagonal for computation of eigenvalues
        mat Ain = A(span(n-2, n-1),span(n-2, n-1));
        Ain = 0.5*(Ain+Ain.t());
        // the two-argument form fails instead of throwing (this runs on worker threads)
        vec eigvals;
        if (!eig_sym(eigvals, Ain)) eigvals = vec(2).fill(datum::nan);
        // Formula 5.3.2 of Schnabel/Eskow (1990)
        if (delta < 0) delta = 0;
        tmp= (max(eigvals)-min(eigvals))/(1-tau1);
        if (tmp < gamma) tmp = gamma;
        tmp=tau2*tmp;
        tmp =tmp - min(eigvals);
        if (delta < tmp) delta = tmp;
        if (delta > 0){
          A(n-2, n-2) = A(n-2,n-2) + delta;
          A(n-1, n-1) = A(n-1,n-1) + delta;
          E(n-2, 0) = delta;
          E(n-1, 0) = delta;
        }
        // Final update
        A(n-2,n-2) = _safe_sqrt(A(n-2,n-2));
        A(n-1,n-2) = A(n-1,n-2)/A(n-2,n-2);
        A(n-1,n-1) = A(n-1,n-1) - A(n-1,n-2)*A(n-1,n-2);
        A(n-1,n-1) = _safe_sqrt(A(n-1,n-1));
      }
    }
  }
  Ao = (trimatl(A)).t();
  return phase1;
}

// The last 2x2 step of cholSE0 on the Schur complement S (tangents dS, one slice per direction): the shared
// delta and its tangent.  Equal eigenvalues (two etas without data) take the mean of their derivatives.
static bool cholSELastDelta(const arma::mat &S, const arma::cube &dS, double tol, double gamma,
                            const arma::vec &dGamma, double &delta, arma::vec &dDelta) {
  const int j = (int)S.n_rows - 2, nq = (int)dS.n_slices;
  arma::vec ev;
  arma::mat V;
  if (!arma::eig_sym(ev, V, arma::symmatl(S.submat(j, j, j + 1, j + 1)))) return false;
  const double spread = (ev[1] - ev[0]) / (1.0 - tol);
  const double cand = tol * std::max(spread, gamma) - ev[0];
  if (delta >= cand) return true;   // the previous step's delta carries over
  const bool equal = !(ev[1] - ev[0] > 4.0 * arma::datum::eps * std::fabs(ev[1]));
  delta = cand;
  for (int q = 0; q < nq; q++) {
    const arma::mat D = dS.slice(q).submat(j, j, j + 1, j + 1);
    const double d0 = equal ? 0.5 * arma::trace(D) : arma::as_scalar(V.col(0).t() * D * V.col(0));
    const double d1 = equal ? d0 : arma::as_scalar(V.col(1).t() * D * V.col(1));
    dDelta[q] = tol * (spread < gamma ? dGamma[q] : (d1 - d0) / (1.0 - tol)) - d0;
  }
  return true;
}

// An earlier corrected step j of cholSE0: delta = max(previous, |S(j+1:n, j)|_1 - S_jj, tol * gamma - S_jj)
static void cholSEStepDelta(const arma::mat &S, const arma::cube &dS, int j, double tol, double gamma,
                            const arma::vec &dGamma, double &delta, arma::vec &dDelta) {
  const int n = (int)S.n_rows, nq = (int)dS.n_slices;
  double normj = 0.0;
  for (int i = j + 1; i < n; i++) normj += std::fabs(S(i, j));
  const bool useNorm = normj >= tol * gamma;
  const double cand = (useNorm ? normj : tol * gamma) - S(j, j);
  if (delta >= cand) return;
  delta = cand;
  for (int q = 0; q < nq; q++) {
    double d = useNorm ? 0.0 : tol * dGamma[q];
    for (int i = j + 1; i < n && useNorm; i++)
      d += arma::sign(S(i, j)) * dS(i, j, q);
    dDelta[q] = d - dS(j, j, q);
  }
}

// Eliminates pivot j of S and of its tangents
static void cholSEEliminate(arma::mat &S, arma::cube &dS, int j) {
  const int n = (int)S.n_rows;
  const double p = S(j, j);
  for (arma::uword q = 0; q < dS.n_slices; q++) {
    arma::mat &D = dS.slice(q);
    for (int i = j + 1; i < n; i++)
      for (int k = j + 1; k < n; k++)
        D(i, k) -= (D(i, j) * S(k, j) + S(i, j) * D(k, j) - S(i, j) * S(k, j) * D(j, j) / p) / p;
  }
  for (int i = j + 1; i < n; i++)
    for (int k = i; k < n; k++) S(k, i) = S(i, k) = S(i, k) - S(i, j) * S(k, j) / p;
}

// The replay of cholSE0's corrected steps: the Schur complement S, the shared delta and their tangents along
// each symmetric unit direction (a, b), a >= b
struct CholSEReplay {
  arma::mat S;
  arma::cube dS;
  double tol, gamma, delta = 0.0;
  arma::vec dGamma, dDelta;
  CholSEReplay(const arma::mat &A, double tol) : S(arma::symmatl(A)), tol(tol), gamma(A.diag().max()) {
    const int n = (int)A.n_rows, nq = n * (n + 1) / 2;
    // tied largest diagonals share dGamma, which is exact when they move together
    const double nTop = (double)arma::accu(A.diag() == gamma);
    dS.zeros(n, n, nq);
    dGamma.zeros(nq);
    dDelta.zeros(nq);
    for (int b = 0, q = 0; b < n; b++)
      for (int a = b; a < n; a++, q++) {
        dS(a, b, q) = dS(b, a, q) = 1.0;
        if (a == b && A(a, a) == gamma) dGamma[q] = 1.0 / nTop;
      }
  }
  // step j, where cholSE0 added Ej: false when the replay does not give Ej
  bool add(int j, double Ej) {
    if (j < (int)S.n_rows - 2) cholSEStepDelta(S, dS, j, tol, gamma, dGamma, delta, dDelta);
    else if (!cholSELastDelta(S, dS, tol, gamma, dGamma, delta, dDelta)) return false;
    if (!(std::fabs(delta - Ej) <= 1e-8 * std::max(gamma, Ej))) return false;
    S(j, j) += delta;
    for (arma::uword q = 0; q < dDelta.n_elem; q++) dS(j, j, q) += dDelta[q];
    return true;
  }
};

// The derivative of E_j along each direction as symmetric weights: dE_j = accu(dE.slice(j) % dA)
static arma::cube cholSEWeights(const arma::mat &dEq) {
  const int n = (int)dEq.n_cols;
  arma::cube dE(n, n, n);
  for (int j = 0; j < n; j++)
    for (int b = 0, q = 0; b < n; b++)
      for (int a = b; a < n; a++, q++)
        dE(a, b, j) = dE(b, a, j) = (a == b ? 1.0 : 0.5) * dEq(q, j);
  return dE;
}

// cholSE0's added diagonal E of a positive definite A, and its derivative along a symmetric dA:
// dE_j = accu(dE.slice(j) % dA) (dE is empty when nothing was added).  The steps that added something are
// replayed with their tangents.  False when the replay does not reproduce E.
// Where two of cholSE0's rules tie, E has a kink and dE is one of its one-sided values or their mean.
bool cholSE0Deriv(const arma::mat &A, double tol, arma::vec &E, arma::cube &dE) {
  const int n = (int)A.n_rows;
  arma::mat U, Em;
  dE.reset();
  if (n == 0 || !A.is_finite()) return false;
  cholSE0(U, Em, A, tol);
  E = arma::vectorise(Em);
  if (!E.is_finite() || !U.is_finite()) return false;
  if (!arma::any(E != 0.0)) return true;
  if (n == 1) {   // E = tol |A| - A
    dE.set_size(1, 1, 1);
    dE.fill(tol - 1.0);
    return A(0, 0) > 0;
  }
  CholSEReplay R(A, tol);
  arma::mat dEq(R.dDelta.n_elem, n, arma::fill::zeros);
  for (int j = 0; j < n - 1; j++) {
    if (E[j] != 0.0) {
      if (!R.add(j, E[j])) return false;
      dEq.col(j) = R.dDelta;
      if (j == n - 2) dEq.col(n - 1) = R.dDelta;   // the last two share one delta
    }
    if (!(R.S(j, j) > 0)) return false;
    cholSEEliminate(R.S, R.dS, j);
  }
  dE = cholSEWeights(dEq);
  return dE.is_finite();
}

// cholSE0Deriv() for R: ok, E and dE (n x n x n; NULL when nothing was added)
//[[Rcpp::export]]
List cholSEderiv_(NumericMatrix A, double tol) {
  arma::vec E;
  arma::cube dE;
  const bool ok = cholSE0Deriv(as<arma::mat>(A), tol, E, dE);
  List ret = List::create(_["ok"] = ok, _["E"] = NumericVector(E.begin(), E.end()), _["dE"] = R_NilValue);
  if (dE.n_elem > 0) ret["dE"] = dE;
  return ret;
}

arma::mat cholSE__(arma::mat A, double tol) {
  arma::mat Ao, E;
  cholSE0(Ao, E, A, tol);
  return Ao;
}
//[[Rcpp::export]]
NumericMatrix cholSE_(NumericMatrix A, double tol){
  arma::mat Ao, E;
  cholSE0(Ao, E, as<arma::mat>(A), tol);
  return wrap(Ao);
}

// Whether M0's eigenvalues reach down to rounding level (or cannot be computed)
static bool covRankDeficient(const arma::mat &M0) {
  arma::vec ev;
  if (!arma::eig_sym(ev, arma::symmatu(M0))) return true;
  ev = arma::abs(ev);
  return ev.min() <= ev.max() * M0.n_rows * arma::datum::eps;
}

// The "|.|" rung: U = chol(|M0|), |M0| = V |L| V' from M0's eigendecomposition (the matrix
// sqrtm(M0 %*% M0) without squaring its condition number: a near-singular M0 whose smallest
// eigenvalue is -2e-7 against 2e3 had no Cholesky factor of the squared form), and that matrix
// in *Mabs when given
static bool covAbsRung(const arma::mat &M0, arma::mat &U, arma::mat *Mabs) {
  arma::vec ev;
  arma::mat V, ch;
  if (!arma::eig_sym(ev, V, arma::symmatu(M0))) return false;
  arma::mat H1 = V * arma::diagmat(arma::abs(ev)) * V.t();
  H1 = 0.5 * (H1 + H1.t());
  if (!H1.is_finite() || !arma::chol(ch, H1)) return false;
  U = ch;
  if (Mabs != nullptr) *Mabs = H1;
  return true;
}

// Whether an information matrix (R) or score cross-product (S) M0 can be used, after
// cholSE0 (pd, E, U): 1 as it is; 2 corrected, cholSE0's factor of M0 + diag(E), when
// every added diagonal is within cholAccept ("+"); 3 chol(|M0|) ("|.|", U
// replaced, and the matrix itself in *Mabs when given); 0 not usable.  The "+" rung also
// needs a positive largest diagonal (cholSE0 scales E by it) and a finite E and factor.
// cholSE0 calls every 1x1 matrix positive definite, so a 1x1 M0 is judged by its value.
// A numerically rank-deficient M0 may be "+" but never "|.|" (sqrtm lifts rounding-level
// eigenvalues to about sqrt(eps)).
int covAcceptRule(const arma::mat &M0, bool pd, const arma::vec &E, arma::mat &U,
                  double cholAccept, arma::mat *Mabs) {
  // cholSE0 calls a matrix with NaN positive definite
  if (M0.n_elem == 0 || !M0.is_finite()) return 0;
  if (pd && (M0.n_elem != 1 || M0(0, 0) > 0)) return 1;
  if (M0.diag().max() > 0 && E.is_finite() && U.is_finite() && !arma::any(E > cholAccept)) {
    return 2;
  }
  if (covRankDeficient(M0)) return 0;
  return covAbsRung(M0, U, Mabs) ? 3 : 0;
}

// cholSE0() then covAcceptRule() on M0 in one call: covAcceptRule()'s code, U the factor
// of the matrix used, and cholSE0's added diagonal in *Eout when given.
int covAccept(const arma::mat &M0, double cholSEtol, double cholAccept, arma::mat &U,
              arma::mat *Mabs, arma::vec *Eout) {
  if (M0.n_elem == 0 || !M0.is_finite()) return 0;
  arma::mat E;
  bool pd = cholSE0(U, E, M0, cholSEtol);
  arma::vec Ev = arma::vectorise(E);
  if (Eout != nullptr) *Eout = Ev;
  return covAcceptRule(M0, pd, Ev, U, cholAccept, Mabs);
}

// covAccept() for R callers: type "" (as it is), "+", "|" or "failed", the factor U,
// the matrix it factors (|A| for "|", else A) and cholSE0's added diagonal E (the "+"
// correction).  A negative cholAccept never takes "+": a matrix is used as it is or as |A|.
//[[Rcpp::export]]
List covAccept_(NumericMatrix A, double cholSEtol, double cholAccept) {
  arma::mat M0 = as<arma::mat>(A), U, Mabs;
  arma::vec E;
  int rc = covAccept(M0, cholSEtol, cholAccept, U, &Mabs, &E);
  static const char *types[4] = {"failed", "", "+", "|"};
  NumericMatrix M = A;
  if (rc == 3) {
    M = wrap(Mabs);
    M.attr("dimnames") = A.attr("dimnames");
  }
  return List::create(_["type"] = types[rc], _["U"] = U, _["M"] = M,
                      _["E"] = NumericVector(E.begin(), E.end()));
}

// cholSE0's factor U (U'U = A + diag(E)), E and whether A was factored without
// adding anything (pd), for callers that apply foceiCovUsable()'s rules in R.
//[[Rcpp::export]]
List cholSEpd_(NumericMatrix A, double tol) {
  arma::mat Ao, E;
  bool pd = cholSE0(Ao, E, as<arma::mat>(A), tol);
  // the objects themselves: create() wraps each once its result is protected
  return List::create(_["U"] = Ao, _["E"] = arma::vec(arma::vectorise(E)),
                      _["pd"] = pd);
}
