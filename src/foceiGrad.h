#ifndef __FOCEIGRAD_H__
#define __FOCEIGRAD_H__
#if defined(__cplusplus)
#include <functional>

struct FoceiHessianNode {
  arma::vec f, R;
  arma::mat a, aR;
  arma::cube A, AR;
  arma::mat T;   // sweep route: the node's second-order contractions the arrays lack (ndir x ndir), else empty
};

struct FoceiHessianQuadrature {
  arma::mat points, weights;
  std::function<bool(const arma::vec&, FoceiHessianNode&)> evaluate;
  // sweep route: the contractions of the mode's second-order tensors with the weights (gam on d2f, del on d2R,
  // alpha(o, l) on d2(df/deta_l), beta(o, l) on d2(dR/deta_l)) the kernel forms once the nodes are known;
  // returns T = Q - gam A - del AR over the directions (empty function: the arrays hold everything)
  std::function<bool(const arma::vec&, const arma::vec&, const arma::mat&, const arma::mat&, arma::mat&)> mode;
  // llikLow/llikHi: the clamp of a node's log-weight (a clamped node is a constant)
  double low = R_NegInf, hi = R_PosInf;
  // FOCE-AGQ sweep route: the contractions over the trajectory at eta = 0 with the weight del on d2R0 alone
  std::function<bool(const arma::vec&, arma::mat&)> population;
  // FOCE+-AGQ: every node reads its own R (live), not R0
  bool liveR = false;
};

arma::mat foceiRSubjectFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                         const arma::mat& aR, const arma::cube& AR, const arma::cube& AthR,
                         const arma::mat& dvSens, const arma::mat& dvSens2,
                         const arma::ivec& censv, const arma::vec& limv,
                         const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                         const arma::vec& ehat, const arma::mat& Oi,
                         const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                         int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                         const FoceiHessianQuadrature *quadrature = nullptr,
                         const arma::mat *sweep = nullptr, arma::mat *etaPOut = nullptr);

// The weights with which foceiRSubjectFR_ reads the second derivatives of the outputs along two
// directions (it is linear in them): gam on d2f, del on d2R, alpha(o, l) on d2(df/deta_l),
// beta(o, l) on d2(dR/deta_l).  One reverse sweep seeded with them gives every such contraction.
void foceiHessianSweepSeeds(const arma::mat& a, const arma::cube& A, const arma::mat& aR, const arma::cube& AR,
                            const arma::ivec& censv, const arma::vec& limv,
                            const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                            const arma::mat& Oi, int neta, int ndir,
                            arma::vec& gam, arma::vec& del, arma::mat& alpha, arma::mat& beta);

// An AGQ node of the sweep route: the weights of the node's own second derivatives (gam = rho_f on d2f,
// del = rho_R on d2R; the node density has no weight on the second derivatives of a or aR).
void foceiHessianSweepSeedsNode(const arma::ivec& censv, const arma::vec& limv,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                arma::vec& gam, arma::vec& del);

arma::mat foceiRSubjectFoceFR_(const arma::mat& a, const arma::cube& A, const arma::cube& Ath,
                             const arma::mat& aRe, const arma::mat& aRc,
                             const arma::cube& ARe, const arma::cube& ARc,
                             const arma::mat& dvSens, const arma::mat& dvSens2,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOi, const arma::cube& d2Oi, const arma::mat& d2LD,
                             int neta, int ndir, int ndirP, int nom, const arma::ivec& dirP,
                             const arma::mat *sweep = nullptr, const arma::mat *sweep0 = nullptr,
                             arma::mat *etaPOut = nullptr,
                             const FoceiHessianQuadrature *quadrature = nullptr);

// FOCE with the variance frozen at eta = 0 (foceType 0): the weights with which foceiRSubjectFoceFR_ reads
// the second derivatives along two directions (it is linear in them).  gam on d2f and alpha(o, l) on
// d2(df/deta_l), both of the trajectory at eta-hat; del on d2R0 of the trajectory at eta = 0 (R0v is
// that trajectory's variance).  Two seeded sweeps, one per trajectory, give every contraction.
// foce+ (live R, interaction-free inner score): gam on d2f, del on d2R, alpha(o, l) on d2(df/deta_l) of the one
// trajectory at eta-hat (no weight on d2(dR/deta))
void foceiHessianSweepSeedsFocePlus(const arma::mat& a, const arma::cube& A, const arma::mat& aR,
                                    const arma::ivec& censv, const arma::vec& limv,
                                    const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                    const arma::mat& Oi, int neta,
                                    arma::vec& gam, arma::vec& del, arma::mat& alpha);
void foceiHessianSweepSeedsFoce(const arma::mat& a, const arma::cube& A,
                                const arma::ivec& censv, const arma::vec& limv,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                                const arma::mat& Oi, int neta,
                                arma::vec& gam, arma::vec& del, arma::mat& alpha);

// Per-subject FOCEI (f,R) outer-gradient kernel.  Declared here so the pooled driver in
// inner.cpp can call it directly: that driver already holds the per-subject sensitivity
// structures in C++, and routing them out to R only to have R stack them and hand them
// back was the round trip Phase 8E removes.
// The ETAs are held (maxInnerIterations = 0): they are not modes, so d eta-hat / d p = 0 in the outer gradient
extern bool foceiEtasHeld;
inline void foceiHoldEtaP(arma::mat& etaP) { if (foceiEtasHeld) etaP.zeros(); }
// The only way to set the flag: for one fit, and restored after it
struct FoceiHeldEtas {
  const bool saved;
  explicit FoceiHeldEtas(bool held) : saved(foceiEtasHeld) { foceiEtasHeld = held; }
  ~FoceiHeldEtas() { foceiEtasHeld = saved; }
};

void foceiGradSubjectFR_(const arma::mat& a, const arma::cube& A,
                         const arma::mat& aR, const arma::cube& AR,
                         const arma::mat& Rsig, const arma::cube& RsigDir,
                         const arma::mat& dvSens, const arma::mat& limSens,
                         const arma::ivec& censv, const arma::vec& limv, int censOpt,
                         const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                         const arma::vec& ehat, const arma::mat& Oi,
                         const arma::cube& dOiEst, const arma::vec& tr28,
                         int neta, int nth, int nsg, int nom,
                         const arma::ivec& dirTh, const arma::ivec& sigCol,
                         arma::vec& g_out, arma::mat& etaP_out, bool innerScore = true,
                         arma::vec* lamOut = nullptr);

// adjointGrad = TRUE (see foceiGrad.cpp): one subject's FOCEI / FOCE seeds and gradient entries
struct FoceiAdj {
  arma::vec rf, rR, rff, rfR, rRR, mu, R0bar;
  arma::vec heldRhs;   // held ETAs: the mu solve's right-hand side
  // seeds: nobs x (2 + 2 neta) on (f, R, df/deta, dR/deta): seedA the objective's and log-determinant's,
  // seedS (one slice per inner-score row) the Hessian's, seedLd / seedB the closed-form pieces
  arma::mat Hti, seedLd, seedA, seedB;
  arma::cube seedS;
};
bool foceiAdjLd(FoceiAdj& K, const arma::mat& a, const arma::mat& aR, const arma::ivec& censv,
                const arma::vec& limv, int censOpt, const arma::vec& fv, const arma::vec& yv,
                const arma::vec& Rv, const arma::uvec& floored, const arma::mat& Oi, bool foce, bool live = false);
bool foceiAdjMu(FoceiAdj& K, const arma::mat& a, const arma::mat& aR, const arma::mat& H,
                const arma::vec& rhs, const arma::uvec& floored, bool foce, bool popR, bool live = false);
void foceiAdjGrad(const FoceiAdj& K, const arma::vec& ehat, const arma::mat& Oi,
                  const arma::cube& dOiEst, const arma::vec& tr28, const arma::mat& Rsig,
                  const arma::cube& RsigDir, const arma::ivec& sigCol, int nth, int nsg, int nom,
                  bool foce, arma::vec& muScore, arma::vec& g);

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
                             const arma::mat& R0sig, const arma::mat& dvSens, const arma::mat& limSens,
                             const arma::ivec& censv, const arma::vec& limv,
                             const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                             const arma::vec& ehat, const arma::mat& Oi,
                             const arma::cube& dOiEst, const arma::vec& tr28,
                             int neta, int nth, int nsg, int nom,
                             const arma::ivec& dirTh, const arma::ivec& sigCol, int fp,
                             arma::vec& g_out, arma::mat& etaP_out, int censOpt = 0,
                             arma::vec* lamOut = nullptr);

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
                            const arma::vec& limv = arma::vec(), int censOpt = 0,
                            double aqLow = R_NegInf, double aqHi = R_PosInf,
                            const arma::mat& dvSens = arma::mat());
// Per-subject FOCE-AGQ ("nonmem") kernel: R frozen at eta = 0 at every node (R0v, aRc and R0sig from the
// eta = 0 solve), the frozen-variance mode, and the node solves' fN / aN (node-major as above).
void foceiGradSubjectFoceAgqFR_(const arma::mat& a, const arma::cube& A,
                                const arma::mat& aRc, const arma::mat& R0sig,
                                const arma::vec& fv, const arma::vec& yv, const arma::vec& R0v,
                                const arma::mat& aN, const arma::vec& fN,
                                const arma::mat& qx, const arma::mat& qw,
                                const arma::vec& ehat, const arma::mat& Oi,
                                const arma::cube& dOiEst, const arma::vec& tr28,
                                int neta, int nth, int nsg, int nom,
                                const arma::ivec& dirTh, const arma::ivec& sigCol,
                                arma::vec& g_out, arma::mat& etaP_out, bool& ok_out,
                                const arma::ivec& censv, const arma::vec& limv, int censOpt,
                                double aqLow, double aqHi);
// Per-subject FOCE+-AGQ ("foce+") kernel: R live at the mode and at every node (aRN / RsigN / RN node-major).
void foceiGradSubjectFocePlusAgqFR_(const arma::mat& a, const arma::cube& A,
                                    const arma::mat& aR, const arma::mat& Rsig,
                                    const arma::vec& fv, const arma::vec& yv, const arma::vec& Rv,
                                    const arma::mat& aN, const arma::mat& aRN, const arma::mat& RsigN,
                                    const arma::vec& fN, const arma::vec& RN,
                                    const arma::mat& qx, const arma::mat& qw,
                                    const arma::vec& ehat, const arma::mat& Oi,
                                    const arma::cube& dOiEst, const arma::vec& tr28,
                                    int neta, int nth, int nsg, int nom,
                                    const arma::ivec& dirTh, const arma::ivec& sigCol,
                                    arma::vec& g_out, arma::mat& etaP_out, bool& ok_out,
                                    const arma::ivec& censv, const arma::vec& limv, int censOpt,
                                    double aqLow, double aqHi);
#endif
#endif
