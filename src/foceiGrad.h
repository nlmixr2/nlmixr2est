#ifndef __FOCEIGRAD_H__
#define __FOCEIGRAD_H__
#if defined(__cplusplus)
#include <functional>

struct FoceiHessianNode {
  arma::vec f, R;
  arma::mat a, aR;
  arma::cube A, AR;
};

struct FoceiHessianQuadrature {
  arma::mat points, weights;
  std::function<bool(const arma::vec&, FoceiHessianNode&)> evaluate;
};

arma::mat foceiRSubjectFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                         const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                         const arma::mat& dvSens, const arma::mat& dvSens2,
                         const arma::ivec& censv, const arma::vec& limv,
                         const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                         const arma::vec& ehat, const arma::mat& Oi,
                         const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                         int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                         const FoceiHessianQuadrature *quadrature = nullptr);

arma::mat foceiRSubjectFoceFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                             const arma::mat& aRe, const arma::mat& aRc,
                             const arma::cube& ARe, const arma::cube& ARc,
                             const arma::mat& dvSens, const arma::mat& dvSens2,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                             int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP);

// Per-subject FOCEI (f,R) outer-gradient kernel.  Declared here so the pooled driver in
// inner.cpp can call it directly: that driver already holds the per-subject sensitivity
// structures in C++, and routing them out to R only to have R stack them and hand them
// back was the round trip Phase 8E removes.
void foceiGradSubjectFR_(const arma::mat& a, const arma::cube& A,
                         const arma::mat& aR, const arma::cube& AR,
                         const arma::mat& Rsig, const arma::cube& RsigDir,
                         const arma::mat& dvSens,
                         const arma::ivec& censv, const arma::vec& limv, int censOpt,
                         const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                         const arma::vec& ehat, const arma::mat& Oi,
                         const arma::cube& dOiEst, const arma::vec& tr28,
                         int neta, int nth, int nsg, int nom,
                         const arma::ivec& dirTh, const arma::ivec& sigCol,
                         arma::vec& g_out, arma::mat& etaP_out, bool innerScore = true);

// First-order (lean) FOCEI per-subject gradient from the sweep's contracted second-order
// pieces (#1496); see foceiGrad.cpp.
void foceiGradSubjectLeanFR_(const arma::mat& a, const arma::mat& aR,
                             const arma::mat& Rsig, const arma::cube& RsigDir,
                             const arma::ivec& censv, const arma::vec& limv, int censOpt,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             const arma::mat& C, const arma::vec& up, const arma::mat& Mx,
                             const arma::vec& trT, int neta, int nth, int nsg, int nom,
                             const arma::ivec& dirTh, const arma::ivec& sigCol,
                             arma::vec& g_out, arma::mat& etaP_out, bool innerScore_);
// Seeds of the lean three-pass sweep (#1496): pass 0 (C, up NULL) nu_c and sweep A,
// pass 1 sweep B with v from C and up.  W (default Ht^-1), rhs0 (default 2 s) and direct
// (default 1) select AGQ (W_agq, 2 gbar, 0).
void foceiLeanSeedsFR_(const arma::mat& a, const arma::mat& aR,
                       const arma::ivec& censv, const arma::vec& limv, int censOpt,
                       const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                       const arma::vec& ehat, const arma::mat& Oi, int neta, bool innerScore_,
                       const arma::mat* C, const arma::vec* up,
                       arma::vec& rf, arma::vec& rR,
                       arma::vec& ca, arma::vec& caR, arma::mat& cA, arma::mat& cAR,
                       arma::vec* vOut, const arma::mat* W = nullptr, const arma::vec* rhs0 = nullptr,
                       double direct = 1.0);
// AGQ node score and the lean AGQ node block / kernel (#1496), see foceiGrad.cpp.
void foceiAgqNodeScore(int cens, double y, double lim, double f, double R, double &rf, double &rR);
bool foceiAgqLeanPre_(const arma::mat& a, const arma::mat& aR,
                      const arma::ivec& censv, const arma::vec& limv, int censOpt,
                      const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                      const arma::mat& aN, const arma::mat& aRN, const arma::vec& fN, const arma::vec& RN,
                      const arma::mat& qx, const arma::mat& qw,
                      const arma::vec& ehat, const arma::mat& Oi, int neta,
                      arma::mat& W, arma::vec& pk, arma::vec& gbar, arma::mat& etaN);
void foceiGradSubjectAgqLeanFR_(const arma::mat& a, const arma::mat& aR,
                                const arma::mat& Rsig, const arma::cube& RsigDir,
                                const arma::ivec& censv, const arma::vec& limv, int censOpt,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                                const arma::vec& fN, const arma::vec& RN,
                                const arma::mat& qx, const arma::mat& qw,
                                const arma::vec& ehat, const arma::mat& Oi,
                                const arma::cube& dOiEst, const arma::vec& tr28,
                                const arma::mat& C, const arma::vec& w,
                                int neta, int nth, int nsg, int nom,
                                const arma::ivec& dirTh, const arma::ivec& sigCol,
                                arma::vec& g_out, arma::mat& etaP_out, bool& ok_out);

// Per-subject FOCEI kernel for detHessian="conditional": the Laplace determinant is
// the FULL conditional Hessian (the same H that drives etaP), so its parameter chain
// needs the 3rd-order sensitivities Ath/AthR (foceiRSubjectFR_'s layout:
// Ath(o, l, s + t*ndir) = d A(o,s,t)/d eta_l).  Residual sigmas are already expanded
// into directions (foceiHessianExpand); dirP is 1-based per (theta, sigma) parameter.
void foceiGradSubjectFullFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                             const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                             arma::vec& g_out, arma::mat& etaP_out, bool innerScore = true);

// Per-subject FOCE (frozen-R0) kernel.  aRe drives the eta block (0 for nonmem, live
// E$aR for foce+), aRc the parameter columns; no AR cube.  fp = foce+ (1) / nonmem (0).
void foceiGradSubjectFoceFR_(const arma::mat& a, const arma::cube& A,
                             const arma::mat& aRe, const arma::mat& aRc,
                             const arma::mat& R0sig, const arma::mat& dvSens,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             int neta, int nth, int nsg, int nom,
                             const arma::ivec& dirTh, const arma::ivec& sigCol, int fp,
                             arma::vec& g_out, arma::mat& etaP_out, int censOpt = 0);

// First-order (lean) FOCE kernel and seeds (#1496); see foceiGrad.cpp.
void foceLeanSeedsFR_(const arma::mat& a, const arma::mat& aRe,
                      const arma::ivec& censv, const arma::vec& limv, int censOpt,
                      const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                      const arma::vec& ehat, const arma::mat& Oi, int neta, int fp,
                      const arma::mat* Cf, const arma::vec* up,
                      arma::vec& q0, arma::vec& ca, arma::vec& caR, arma::mat& cA,
                      arma::vec& w, arma::vec* vOut);
void foceiGradSubjectFoceLeanFR_(const arma::mat& a, const arma::mat& aRe, const arma::mat& aRc,
                                 const arma::mat& R0sig, const arma::ivec& censv,
                                 const arma::vec& limv, const arma::vec& fv, const arma::vec& yv,
                                 const arma::vec& R0v, const arma::vec& ehat, const arma::mat& Oi,
                                 const arma::cube& dOiEst, const arma::vec& tr28,
                                 const arma::mat& Cf, const arma::vec& up,
                                 int neta, int nth, int nsg, int nom,
                                 const arma::ivec& dirTh, const arma::ivec& sigCol, int fp,
                                 arma::vec& g_out, arma::mat& etaP_out, int censOpt);

// Per-subject AGQ kernel.  The node arrays are node-major: node k occupies rows
// k*nobs .. k*nobs+nobs-1, and y is node-invariant.  Reports failure through ok_out
// (non-throwing chol/inv) rather than throwing, unlike the two kernels above.
void foceiGradSubjectAgqFR_(const arma::mat& a, const arma::cube& A,
                            const arma::mat& aR, const arma::cube& AR,
                            const arma::mat& Rsig, const arma::cube& RsigDir,
                            const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                            const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                            const arma::vec& fN, const arma::vec& RN,
                            const arma::mat& qx, const arma::mat& qw,
                            const arma::vec& ehat, const arma::mat& Oi,
                            const arma::cube& dOiEst, const arma::vec& tr28,
                            int neta, int nth, int nsg, int nom,
                            const arma::ivec& dirTh, const arma::ivec& sigCol,
                            arma::vec& g_out, arma::mat& etaP_out, bool& ok_out,
                            const arma::ivec& censv = arma::ivec(),
                            const arma::vec& limv = arma::vec(), int censOpt = 0);
#endif
#endif
