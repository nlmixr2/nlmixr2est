#ifndef NLMIXR2EST_LIKINNER0TRIAL_H
#define NLMIXR2EST_LIKINNER0TRIAL_H

#include <vector>

// While a LikInner0TrialScope is alive, a likInner0() bad-solve retry loosens only
// that subject's tolerance and restores it afterwards, so a rejected trial point
// cannot loosen rxode2's shared tolerances for the rest of the fit (#1940).
// Open it outside any OpenMP region; the subject-parallel solves read it.
void likInner0TrialBegin();
void likInner0TrialEnd();
struct LikInner0TrialScope {
  LikInner0TrialScope() { likInner0TrialBegin(); }
  ~LikInner0TrialScope() { likInner0TrialEnd(); }
  LikInner0TrialScope(const LikInner0TrialScope&) = delete;
  LikInner0TrialScope& operator=(const LikInner0TrialScope&) = delete;
};
// Trial-scoped likInner0() solves that needed a retry (odeSwapInfo_()$likTrialRelaxN).
int likTrialRelaxN();
// Trial scopes opened (odeSwapInfo_()$likTrialScopeN).
int likTrialScopeN();
// rxode2's live atol/rtol and each subject's tolerance factor (test hooks).
void likTolState(double& atol, double& rtol, std::vector<double>& tolFactor);

#endif
