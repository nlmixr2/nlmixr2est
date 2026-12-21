#define STRICT_R_HEADER
#include <stdio.h>
#include <stdarg.h>
#include <thread>
#include <chrono>
#include <vector>
#include <climits>
#include <algorithm>
#include <functional>
#include <R_ext/Rdynload.h>
#include <RcppArmadillo.h>
#include <rxode2ptr.h>
#include "nmMcmcRng.h"
#include "nmSeqSeed.h"
#include "nmParallel.h"
#include "utilc.h"
#include "censEst.h"
#include "nearPD.h"
#include "inner.h"
#include "odeSwap.h"
#include "rxomp.h"
#include <memory>
#include "solveWarnHelper.h"
#include "truncNorm.h"
#include "saemBurnTrend.h"
#include "saemGains.h"
#include "minqaC.h"
#include "saemAutoStop.h"
#include "likPenalty.h"
#include "stopFile.h"
#include "likPenaltyOmega.h"
#include "newtonStep.h"
#include "uninformativeEtas.h"

#define _(String) (String)

#define PHI(x) 0.5*(1.0+erf((x)/M_SQRT2))


#ifndef __SAEM_CLASS_RCPP_HPP__
#define __SAEM_CLASS_RCPP_HPP__
#define MAXENDPNT 40
#define max2( a , b )  ( (a) > (b) ? (a) : (b) )
using namespace std;
using namespace arma;
using namespace Rcpp;

// scale.h needs Rcpp:: types in scope (CharacterVector, RObject, warning, stop)
// -- must be included AFTER the `using namespace Rcpp;` above.
#include "scale.h"

typedef void (*fn_ptr) (double *, double *);

extern "C" void nelder_fn(fn_ptr func, int n, double *start, double *step,
			  int itmax, double ftol_rel, double rcoef, double ecoef, double ccoef,
			  int *iconv, int *it, int *nfcall, double *ynewlo, double *xmin,
			  int *iprint);
extern "C" void nelder_fn_abs(fn_ptr func, int n, double *start, double *step,
                              int itmax, double ftol_abs, double rcoef, double ecoef,
                              double ccoef, int *iconv, int *it, int *nfcall,
                              double *ynewlo, double *xmin, int *iprint);

double *_saemYptr;
double *_saemFptr;
int _saemLen;
int _saemYj;
int _saemAddProp;
double _saemLambda;
double _saemLow;
double _saemHi;
fn_ptr _saemFn;
double *_saemStart;
double *_saemStep;
double _saemLambdaR;
double _saemPowR;
int _saemPropT=0;
bool _warnAtolRtol=false;
// ODE-freeze for the general-likelihood phi0 optimization: when true, user_function
// skips par_solve and reuses the states already in the solve buffers, recomputing
// only the per-observation log-likelihood (phi0 params are independent of the ODE).
static bool _saemFreezeOde=false;
static std::vector<double> _saemFtCache;
static std::vector<double> _saemYtrCache;
static std::vector<double> _saemFaCache;
static std::vector<double> _saemFaAdjustCache;
static double* _saemCacheYptr = nullptr;
static double* _saemCacheFptr = nullptr;
// The residual-step transform cache used to be keyed on the ADDRESS of ysb/fsb.
// Those are per-iteration locals, freed and reallocated every M-step, so the
// allocator routinely hands back the same address with completely different
// CONTENTS -- the guard then reported "unchanged" and the residual optimizer
// scored every later iteration against the FIRST iteration's predictions.  Key
// it on a counter bumped wherever the data behind the cache is set instead.
static unsigned long _saemResidGen = 0;
static unsigned long _saemCacheGen = (unsigned long)-1;
static int _saemCacheLen = -1;
static int _saemCacheYj = -1;
static int _saemCachePropT = -1;
static double _saemCacheLambda = std::numeric_limits<double>::quiet_NaN();
static double _saemCacheLow = std::numeric_limits<double>::quiet_NaN();
static double _saemCacheHi = std::numeric_limits<double>::quiet_NaN();
static int _saemCachePropZero = -1;
struct saem_state_t {
  int _saemIncreaseTol=0;
  int _saemIncreasedTol2=0;
  double _saemOdeRecalcFactor = 1.0;
  int _saemMaxOdeRecalc = 0;
  bool _saemIndTolRelax = true;
  // tolFactor every subject returns to when a non-sticky relaxation ends
  double _saemBaseTolFactor = 1.0;
  // solves made under a loosened burn-in base (diagnostic)
  long _saemBurnTolSolveN = 0;
  mat _saemUE;
  int _saemMixest = 0;
};
static saem_state_t* current_saem_state = nullptr;
static void saemSetBaseTolFactor(double base);

int _saemFixedIdx[4] = {0, 0, 0, 0};
double _saemFixedValue[4] = {0.0, 0.0, 0.0, 0.0};

// res_mod defines
#define rmAdd 1
#define rmProp 2
#define rmPow 3
#define rmAddProp 4
#define rmAddPow 5
#define rmAddLam 6
#define rmPropLam 7
#define rmPowLam 8
#define rmAddPropLam 9
#define rmAddPowLam 10

// saemControl(propZero=): 0 ("focei") takes a residual variance <= 0 as 1 and floors
// a tiny one, as FOCEi does; 1 ("legacy") is the old rule, a zero prediction taken
// as 1 in the proportional term
static int _saemPropZero = 0;
// sqrt() of FOCEi's variance floor (foceiRFloor = DBL_MIN^0.125, src/inner.cpp)
static const double saemSdFloor = std::pow(DBL_MIN, 0.0625);

// FOCEi's zero convention applied to a residual SD (a no-op for the legacy rule)
static inline double saemFoceiSd(double g) {
  if (_saemPropZero != 0) return g;
  if (!(g > 0.0)) return 1.0;
  return (g < saemSdFloor) ? saemSdFloor : g;
}

// a prop()-only row whose residual variance is 0 under propZero="focei"
static inline bool saemPropZeroRow(int powt, double ft, double f) {
  return _saemPropZero == 0 && (powt ? ft : f) == 0.0;
}

static inline void saemFoceiSdVec(vec &g) {
  if (_saemPropZero != 0) return;
  for (arma::uword i = 0; i < g.n_elem; ++i) g[i] = saemFoceiSd(g[i]);
}

static inline double handleF(int powt, double &ft, double &f, bool trunc, bool adjustF) {
  double xmin = 1.0e-200, xmax=1e300;
  double fa = powt ? ft : f;
  if (adjustF && fa == 0.0 && _saemPropZero == 1) {
    fa = 1.0;
  }
  if (trunc){
    if (fa < xmin) fa = xmin;
    else if (fa > xmax) fa = xmax;
  }
  return fa;
}

// Per-observation combined-error SD for the E-step/simulation, matching the
// per-endpoint combined1/combined2 branch the M-step objective functions use
// (objC()/objD(): combined1 g = a + b*|f|^c, combined2 g = sqrt(a^2+b^2*f^(2c))).
// c (cres) defaults to 1 for every non-pow() residual model (rmAdd/rmProp/
// rmAddProp and their lambda siblings), so this reduces to the pre-#972
// formula there; only rmPow/rmAddPow/rmPowLam/rmAddPowLam actually estimate
// c != 1 (#972).
// Fills g in place (a scalar loop, no temporaries) so it can run inside the
// pre-allocated per-chain E-step scratch buffers (_scratch_g) without
// defeating their point.
static inline void saemFormG(vec &g, const vec &a, const vec &b, const vec &ft, const vec &c, const uvec &addPropVec) {
  const arma::uword n = ft.n_elem;
  for (arma::uword i = 0; i < n; ++i) {
    double fa = std::fabs(ft[i]);
    // c[i]==1 is every non-pow() endpoint (the overwhelming common case) --
    // skip pow() there so g is bit-identical to the pre-#972 formula instead
    // of merely numerically equal (SAEM's MCMC acceptance is sensitive
    // enough to a ULP-level g difference that it is not a no-op in practice).
    double fac = (c[i] == 1.0) ? fa : std::pow(fa, c[i]);
    if (addPropVec[i] == 1) {
      g[i] = a[i] + b[i]*fac;
    } else {
      g[i] = std::sqrt(a[i]*a[i] + b[i]*b[i]*fac*fac);
    }
  }
}

static inline void ensureSaemFixedTransformCache() {
  if (_saemCacheGen == _saemResidGen &&
      _saemCacheYptr == _saemYptr &&
      _saemCacheFptr == _saemFptr &&
      _saemCacheLen == _saemLen &&
      _saemCacheYj == _saemYj &&
      _saemCachePropT == _saemPropT &&
      _saemCacheLambda == _saemLambda &&
      _saemCacheLow == _saemLow &&
      _saemCacheHi == _saemHi &&
      _saemCachePropZero == _saemPropZero) {
    return;
  }

  _saemFtCache.resize(_saemLen);
  _saemYtrCache.resize(_saemLen);
  _saemFaCache.resize(_saemLen);
  _saemFaAdjustCache.resize(_saemLen);
  for (int i = 0; i < _saemLen; ++i) {
    double ft = _powerD(_saemFptr[i], _saemLambda, _saemYj, _saemLow, _saemHi);
    double f = _saemFptr[i];
    _saemFtCache[i] = ft;
    _saemYtrCache[i] = _powerD(_saemYptr[i], _saemLambda, _saemYj, _saemLow, _saemHi);
    _saemFaCache[i] = handleF(_saemPropT, ft, f, false, false);
    _saemFaAdjustCache[i] = handleF(_saemPropT, ft, f, false, true);
  }
  _saemCacheGen = _saemResidGen;
  _saemCacheYptr = _saemYptr;
  _saemCacheFptr = _saemFptr;
  _saemCacheLen = _saemLen;
  _saemCacheYj = _saemYj;
  _saemCachePropT = _saemPropT;
  _saemCacheLambda = _saemLambda;
  _saemCacheLow = _saemLow;
  _saemCacheHi = _saemHi;
  _saemCachePropZero = _saemPropZero;
}

// -2 log|d h/d y| of observation i: turns the transformed-scale density into the
// DV's, and depends on lambda, so the lambda objectives need it
static inline double saemTbsJac2(int i, double lambda) {
  return 2.0*_powerL(_saemYptr[i], lambda, _saemYj, _saemLow, _saemHi);
}

// -2 log-likelihood of observation i for the lambda objectives, on the DV's scale
static inline double saemLamTerm(int i, double ytr, double ft, double g, double lambda) {
  double cur = (ytr - ft)/g;
  return cur*cur + 2*log(g) - saemTbsJac2(i, lambda);
}

#define toLambda(x) _powerDi(x, 1.0, 4, -_saemLambdaR, _saemLambdaR)
#define toLambdaEst(x) _powerD((x < -0.99*_saemLambdaR ? -0.99*_saemLambdaR : (x > 0.99*_saemLambdaR ? 0.99*_saemLambdaR : x)), 1.0, 4, -_saemLambdaR, _saemLambdaR)

#define toPow(x) _powerDi(x, 1.0, 4, -_saemPowR, _saemPowR)
#define toPowEst(x) _powerD((x < -0.99*_saemPowR ? -0.99*_saemPowR : (x > 0.99*_saemPowR ? 0.99*_saemPowR : x)), 1.0, 4, -_saemPowR, _saemPowR)

// add+prop
void obj(double *ab, double *fx) {
  ensureSaemFixedTransformCache();
  int i;
  double g, sum, cur, fa;
  double xmin = 1.0e-200, xmax=1e300, ft, ytr;
  double ab02;
  double ab12;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  ab02 = ab02*ab02;
  ab12 = ab12*ab12;
  for (i=0, sum=0; i<_saemLen; ++i) {
    ft = _saemFtCache[i];
    ytr = _saemYtrCache[i];
    fa = _saemFaCache[i];
    if (_saemAddProp == 1) {
      g = ab02 + ab12*fa;
    } else {
      g = sqrt(ab02*ab02 + ab12*ab12*fa*fa);
    }
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    cur = (ytr-ft)/g;
    sum += cur*cur + 2*log(g);
  }
  *fx = sum;
}

// add + pow
void objC(double *ab, double *fx) {
  ensureSaemFixedTransformCache();
  int i;
  double g, sum, cur, ft, ytr, fa=1.0;
  double xmin = 1.0e-200, xmax = 1e300;
  double ab02, ab12, ab22;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  if (_saemFixedIdx[2] == 1) {
    ab22 = _saemFixedValue[2];
  } else {
    ab22 = ab[curi++];
  }
  double pw = toPow(ab22);
  for (i=0, sum=0; i<_saemLen; ++i) {
    ft = _saemFtCache[i];
    ytr = _saemYtrCache[i];
    fa = _saemFaCache[i];
    if (_saemAddProp == 1){
      g = ab02*ab02 + ab12*ab12*pow(fa, pw);
    } else {
      double ab0 = ab02*ab02;
      double ab1 = ab12*ab12;
      g = sqrt(ab0*ab0 + ab1*ab1*pow(fa, 2*pw));
    }
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    cur = (ytr-ft)/g;
    sum += cur * cur + 2*log(g);
  }
  *fx = sum;
}

// Power only
void objD(double *ab, double *fx) {
  ensureSaemFixedTransformCache();
  int i;
  double g, sum, cur, ft, ytr;
  double xmin = 1.0e-200, xmax = 1e300;
  double ab02, ab12;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  double pw = toPow(ab12);
  double fa;
  for (i=0, sum=0; i<_saemLen; ++i) {
    ft = _saemFtCache[i];
    ytr = _saemYtrCache[i];
    fa = _saemFaAdjustCache[i];
    g = ab02*ab02*pow(fa, pw);
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    cur = (ytr-ft)/g;
    sum += cur * cur + 2*log(g);
  }
  *fx = sum;
}

// add+_saemLambda only
void objE(double *ab, double *fx) {
  int i;
  double g, sum, ft, ytr;
  double xmin = 1.0e-200, xmax = 1e300;
  double ab02, ab12;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  double lambda = toLambda(ab12);
  for (i=0, sum=0; i<_saemLen; ++i) {
    // nelder_() does not al_saemLow _saemLower bounds; we force ab[] be positive here
    ft = _powerD(_saemFptr[i],  lambda, _saemYj, _saemLow, _saemHi);
    ytr = _powerD(_saemYptr[i], lambda, _saemYj, _saemLow, _saemHi);
    g = ab02*ab02;
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    sum += saemLamTerm(i, ytr, ft, g, lambda);
  }
  *fx = sum;
}

// prop+_saemLambda only
void objF(double *ab, double *fx) {
  int i;
  double g, sum, ft, ytr, fa;
  double xmin = 1.0e-200, xmax = 1e300;
  double ab02, ab12;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  double lambda = toLambda(ab12);
  for (i=0, sum=0; i<_saemLen; ++i) {
    // nelder_() does not al_saemLow _saemLower bounds; we force ab[] be positive here
    ft = _powerD(_saemFptr[i],  lambda, _saemYj, _saemLow, _saemHi);
    ytr = _powerD(_saemYptr[i], lambda, _saemYj, _saemLow, _saemHi);
    fa = handleF(_saemPropT, ft, _saemFptr[i], false, true);
    g = ab02*ab02*fa;
    if (g == 0) g = 1;
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    sum += saemLamTerm(i, ytr, ft, g, lambda);
  }
  *fx = sum;
}

// pow+_saemLambda only
void objG(double *ab, double *fx) {
  int i;
  double g, sum, ft, ytr, fa;
  double xmin = 1.0e-200, xmax = 1e300;
  double ab02, ab12, ab22;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  if (_saemFixedIdx[2] == 1) {
    ab22 = _saemFixedValue[2];
  } else {
    ab22 = ab[curi++];
  }
  double lambda = toLambda(ab22);
  double pw = toPow(ab12);
  for (i=0, sum=0; i<_saemLen; ++i) {
    // nelder_() does not al_saemLow _saemLower bounds; we force ab[] be positive here
    ft = _powerD(_saemFptr[i],  lambda, _saemYj, _saemLow, _saemHi);
    ytr = _powerD(_saemYptr[i], lambda, _saemYj, _saemLow, _saemHi);
    fa = handleF(_saemPropT, ft, _saemFptr[i], false, true);
    g = ab02*ab02*pow(fa, pw);
    if (g == 0) g = 1.0;
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    sum += saemLamTerm(i, ytr, ft, g, lambda);
  }
  *fx = sum;
}

// add + prop + _saemLambda
void objH(double *ab, double *fx) {
  int i;
  double g, sum, fa;
  double xmin = 1.0e-200, xmax = 1e300, ft, ytr;
  double ab02, ab12, ab22;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  if (_saemFixedIdx[2] == 1) {
    ab22 = _saemFixedValue[2];
  } else {
    ab22 = ab[curi++];
  }
  double lambda = toLambda(ab22);
  for (i=0, sum=0; i<_saemLen; ++i) {
    // nelder_() does not al_saemLow _saemLower bounds; we force ab[] be positive here
    ft = _powerD(_saemFptr[i],  lambda, _saemYj, _saemLow, _saemHi);
    ytr = _powerD(_saemYptr[i], lambda, _saemYj, _saemLow, _saemHi);
    // focei: rx_r_ = eff^2 * prop.sd^2 + add_sd^2
    // focei g = sqrt(eff^2*prop.sd^2 + add.sd^2)
    fa = handleF(_saemPropT, ft, _saemFptr[i], false, false);
    if (_saemAddProp == 1) {
      g = ab02*ab02 + ab12*ab12*fa;
    } else {
      double ab0 = ab02*ab02;
      double ab1 = ab12*ab12;
      g = sqrt(ab0*ab0 + ab1*ab1*fa*fa);
    }
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    sum += saemLamTerm(i, ytr, ft, g, lambda);
  }
  *fx = sum;
}

// add + pow + _saemLambda
void objI(double *ab, double *fx) {
  int i;
  double g, sum, fa=1.0;
  double xmin = 1.0e-200, xmax = 1e300, ft, ytr;
  double ab02, ab12, ab22, ab32;
  int curi = 0;
  if (_saemFixedIdx[0] == 1) {
    ab02 = _saemFixedValue[0];
  } else {
    ab02 = ab[curi++];
  }
  if (_saemFixedIdx[1] == 1) {
    ab12 = _saemFixedValue[1];
  } else {
    ab12 = ab[curi++];
  }
  if (_saemFixedIdx[2] == 1) {
    ab22 = _saemFixedValue[2];
  } else {
    ab22 = ab[curi++];
  }
  if (_saemFixedIdx[3] == 1) {
    ab32 = _saemFixedValue[3];
  } else {
    ab32 = ab[curi++];
  }

  double lambda = toLambda(ab32);
  double pw = toPow(ab22);
  for (i=0, sum=0; i<_saemLen; ++i) {
    // nelder_() does not al_saemLow _saemLower bounds; we force ab[] be positive here
    ft = _powerD(_saemFptr[i],  lambda, _saemYj, _saemLow, _saemHi);
    ytr = _powerD(_saemYptr[i], lambda, _saemYj, _saemLow, _saemHi);
    fa = handleF(_saemPropT, ft, _saemFptr[i], false, false);
    if (_saemAddProp == 1) {
      g = ab02*ab02 + ab12*ab12*pow(fa, pw);
    } else {
      double ab0 = ab02*ab02;
      double ab1 = ab12*ab12;
      fa = pow(fa, pw);
      g = sqrt(ab0*ab0 + ab1*ab1*fa*fa);
    }
    g = saemFoceiSd(g);
    if (g < xmin) g = xmin;
    if (g > xmax) g = xmax;
    sum += saemLamTerm(i, ytr, ft, g, lambda);
  }
  *fx = sum;
}

// Population likelihood penalty (likPenalty.h) on the residual parameters of
// the endpoint being optimized: slot kind (0 SD as x^2, 1 power, 2 lambda),
// slot theta (-1 none), and the theta/omega the penalty is read at.
static int _saemResPenN = 0;
static int _saemResPenKind[4] = {0, 0, 0, 0};
static int _saemResPenTheta[4] = {-1, -1, -1, -1};
static std::vector<double> _saemResPenTh, _saemResPenOm;
static int _saemResPenNe = 0, _saemResPenNsub = 0;
static double _saemResPenScale = 1.0;
static fn_ptr _saemResPenInner = NULL;

static inline double saemResPenNat(int kind, double x) {
  if (kind == 1) return toPow(x);
  if (kind == 2) return toLambda(x);
  return x * x;
}

// -2LL-scale penalty with each slot k at natural value nat[k] (skipped if NaN)
static double saemResPenAt(const double *nat) {
  std::vector<double> th(_saemResPenTh);
  for (int k = 0; k < _saemResPenN; ++k) {
    int t = _saemResPenTheta[k];
    if (t >= 0 && t < (int)th.size() && !ISNAN(nat[k])) th[(size_t)t] = nat[k];
  }
  return nlmixrPenPopAll((int)th.size(), th.data(), _saemResPenNe,
                         _saemResPenNe > 0 ? _saemResPenOm.data() : NULL,
                         _saemResPenNsub, NULL, NULL);
}

// residual objective plus the penalty at the decoded optimizer values
static void objResPen(double *ab, double *fx) {
  _saemResPenInner(ab, fx);
  double nat[4] = {NA_REAL, NA_REAL, NA_REAL, NA_REAL};
  int curi = 0;
  for (int k = 0; k < _saemResPenN; ++k) {
    if (_saemFixedIdx[k] == 1) continue;
    nat[k] = saemResPenNat(_saemResPenKind[k], ab[curi++]);
  }
  *fx += _saemResPenScale * saemResPenAt(nat);
}

int _saemItmax = 100;
double _saemTol = 1e-4;
int _saemType = 1;

static inline void _saemOpt(int n, double *pxmin) {
  if (n == 0) return;
  if (n == 1) {
    // bracket + Brent; matched nlm's optimum and beat boost's brent_find_minima
    pxmin[0] = min1D([](double x) { double fx; _saemFn(&x, &fx); return fx; },
                     _saemStart[0], 1e-8);
  } else {
    if (_saemType == 1) {
      int iconv, it, nfcall, iprint=0, itmax=_saemItmax*n;
      double ynewlo;
      nelder_fn(_saemFn, n, _saemStart, _saemStep, itmax, _saemTol, 1.0, 2.0, .5,
                &iconv, &it, &nfcall, &ynewlo, pxmin, &iprint);
    } else if (_saemType == 2) {
      minqaCRes ret = newuoaC(n, _saemStart,
                              [](const double *x) {
                                double fx; _saemFn(const_cast<double*>(x), &fx); return fx;
                              },
                              0.2, _saemTol, _saemItmax*n*n);
      double f = ret.value;
      if (ret.convergence < 0 || ISNA(f)) {
        RSprintf("newoua failed, switch to nelder-mead\n");
        int iconv, it, nfcall, iprint=0, itmax=_saemItmax*n;
        double ynewlo;
        nelder_fn(_saemFn, n, _saemStart, _saemStep, itmax, _saemTol, 1.0, 2.0, .5,
                  &iconv, &it, &nfcall, &ynewlo, pxmin, &iprint);
      } else {
        for (int i = n; i--;) {
          pxmin[i] = ret.x[i];
        }
      }
    }
  }
}

// Diagnostic: optimizations skipped because the SA gain was frozen at zero
// (phi0 refinement, residual-error optimization).
static long _saemSkipPhi0N = 0;
// saemControl(nonMuThetaOpt="newton"): lhs offset of each phi0 column's exact
// d(rx_pred_)/d(phi0) (-1 none), and those columns as read by the last native
// solve, one row per row of user_function's g
static arma::ivec _saemPhi0SensIx;
// censored general likelihoods: lhs offsets of d(rx_cmu_) then d(rx_csd_)
static arma::ivec _saemPhi0SensCensIx;
static arma::mat _saemPhi0SensG;
static long _saemPhi0NewtonN = 0, _saemPhi0NewtonEvalN = 0;
// Test hook: when armed, the next Newton step stores its assembled score and
// the central-difference gradient of the same objective, then disarms
static bool _saemPhi0NewtonCheck = false;
static arma::vec _saemPhi0NewtonCheckGrad, _saemPhi0NewtonCheckFd;
static long _saemSkipResidN = 0;

// Run the residual-error optimizer, unless the stochastic-approximation gain is frozen
// at zero.  Every endpoint's M-step writes this result back as
//     x = x + gainSa*(g(pxmin) - x),
// so where gainSa is zero -- the dedicated SA covariance phase, which holds theta at
// theta_hat while the MCMC E-step resimulates phi -- the optimization is discarded in
// full.  Seeding pxmin from the start point (_saemStart, the very values _saemOpt itself
// would start from) reproduces that write exactly: 0*(g(start) - x) is 0 for finite
// g(start), so x is left at x.  n == 0 writes nothing, matching _saemOpt's own no-op.
static inline void _saemOptOrSkip(int n, double *pxmin, bool gainFrozen) {
  if (gainFrozen) {
    for (int i = 0; i < n; i++) pxmin[i] = _saemStart[i];
    if (n > 0) _saemSkipResidN++;
    return;
  }
  _saemOpt(n, pxmin);
}


struct mcmcphi {
  int nphi;
  int block;  // 0 phi1, 1 phi0 (seed layout)
  uvec i;
  mat Gamma_phi;
  mat Gdiag_phi;
  mat Gwalk_phi;  // kernel 2 step: Gdiag_phi, or rmcmc*chol(omega) (rwOmega)
  mat IGamma2_phi;
  mat mprior_phiM;
};

struct mcmcaux {
  int nM;
  uvec indio;
  //double sigma2;  //not needed?
  vec y;
  mat evtM;
  List optM;
};


uvec getObsIdx(umat m) {
  uvec x;
  x.set_size(0);

  for (unsigned int b=0; b<m.n_rows; ++b) {
    uvec i=linspace<uvec>(m(b,0), m(b,1), m(b,1) - m(b,0) + 1);
    x = join_cols(x, i);
  }
  return x;
}


// True when every column of the par_hist window w moved less than tol relative to
// its magnitude.  Thetas (the first nTh columns) below 1 in magnitude use the
// absolute change, since most are log-scale; the off-diagonal omegas after the nOm
// omega diagonals are scaled by offScale (sqrt(w_ii * w_jj)).
static bool saemPlateauWindow(const mat &w, uword nTh, uword nOm, const vec &offScale, double tol) {
  if (w.n_rows < 2) return false;
  for (uword j = 0; j < w.n_cols; ++j) {
    vec c = w.col(j);
    if (!c.is_finite()) return false;
    double scale;
    if (j < nTh) {
      scale = std::max(std::fabs(mean(c)), 1.0);
    } else if (j >= nTh + nOm && j - nTh - nOm < offScale.n_elem) {
      scale = offScale(j - nTh - nOm);
    } else {
      scale = std::fabs(mean(c));
    }
    if (!(scale > 0.0) || (c.max() - c.min()) > tol * scale) return false;
  }
  return true;
}

//' Test hook for the SAEM plateau-stop criterion
//'
//' @param w window of par_hist rows
//' @param nTh number of theta columns
//' @param nOm number of omega-diagonal columns
//' @param offScale scale of each off-diagonal omega column
//' @param tol relative tolerance
//' @return logical
//' @noRd
//[[Rcpp::export]]
bool saemPlateauTest_(arma::mat w, int nTh, int nOm, arma::vec offScale, double tol) {
  return saemPlateauWindow(w, (uword)nTh, (uword)nOm, offScale, tol);
}

// phi0 objective for the general-likelihood direct optimization (bounded bobyqa
// via boundedResidOptC); gPhi0Self is the active SAEM object.  Defined after the
// class body.
class SAEM;
static SAEM* gPhi0Self = nullptr;
static double gPhi0Obj(const double *p);
// Coordinate-descent state for the normal-model phi0 direct optimization:
// gPhi0Work is the full phi0 vector, gPhi0Coord the coordinate optimize() varies.
static arma::vec gPhi0Work;
static int gPhi0Coord = 0;
// Free (non-FIXED) phi0 coordinates the bounded optimizer varies; gPhi0Full holds
// the full phi0 vector so FIXED coordinates keep their ini value in the objective.
static arma::vec gPhi0Full;
static std::vector<int> gPhi0FreeIx;
static double gPhi0Obj1D(double x);
// Shared state for the multivariate phi0 refinements (nelder-mead and newuoa).
// Both are unbounded, so the objective clamps each candidate into the trust
// region before evaluating it, and both need their evaluation budget enforced
// here: nelder_fn's itmax counts IMPROVING iterations rather than evaluations,
// and newuoa's own maxfun stop still returns whatever point it was holding.  The
// objective therefore tracks the best point it actually saw, and the caller
// takes that rather than whatever the optimizer reports.
static arma::vec gPhi0Lo, gPhi0Hi, gPhi0RefBest;
static int gPhi0RefEvalMax = 0, gPhi0RefEvalN = 0;
// Smallest budget for a quadratic-model optimizer (newuoa/bobyqa): 2n+3 only
// builds its first model, so require 20 evaluations per free coordinate.
static inline int saemQuadEvalMin(int nFree) { return std::max(20 * nFree, 2 * nFree + 3); }
static double gPhi0RefBestF = 0.0;
static double gPhi0RefObj(const double *p);
static void gPhi0NmFn(double *p, double *fx);

// phi1 objective for the general-likelihood Laplace-corrected direct
// optimization (Phase 4, SAEM general-likelihood theta plan) -- the phi1
// sibling of gPhi0Self/gPhi0Obj above, same bounded-bobyqa wiring.  Defined
// after the class body.
static SAEM* gPhi1Self = nullptr;
static double gPhi1Obj(const double *p);
static arma::vec gPhi1Full;
static std::vector<int> gPhi1FreeIx;
// Diagnostic: how many times refinePhi1Lik actually ran, so a test can prove
// the mechanism executed rather than infer it from matching estimates alone
// (evaluation criterion #2 in the plan).
static long _saemPhi1RefineN = 0;
// Diagnostic: refinements scored with the analytic innerHess2 (odeSlotHess2).
static long _saemPhi1AnalyticHessN = 0;
// Diagnostic: cached-prediction refreshes after a phi0 change (cumulative), and
// the largest stale-vs-fresh prediction difference they replaced (last fit).
static long _saemFsaveRefreshN = 0;
static double _saemFsaveDrift = 0.0;

// Closed-form sequential seed layout of one SAEM fit (nmSeqSeed.h).  Per
// iteration: every mixture component's MCMC steps -- phi1 then phi0, methods 1,
// 2 and 3 (3 once per phi column), nu times each -- one seed per chain row, then
// every component's censored-value draws, one seed per observation.
struct saemSeedLayout {
  uint64_t nu[3] = {0, 0, 0}, nphi[2] = {0, 0};
  uint64_t nuMass = 0; // mass-matrix kernel steps, phi1 block only, after kernel 1
  uint64_t nComp = 1, nM = 0, nmc = 0, ntotal = 0;
  uint64_t nuFirst = 20; // kernel-step multiplier at kiter 0
  // saemControl(nmcCov=): from iteration covStart (>= 1) on, nmcCov chains
  int covStart = INT_MAX;
  uint64_t nMCov = 0, nmcCov = 0;
  uint64_t nMAt(int kiter) const { return kiter >= covStart ? nMCov : nM; }
  uint64_t nmcAt(int kiter) const { return kiter >= covStart ? nmcCov : nmc; }
  // MCMC steps per component; nu is nuFirst x at kiter 0
  uint64_t steps(int kiter) const {
    uint64_t f = kiter == 0 ? nuFirst : 1u;
    return f * (2u * (nu[0] + nu[1]) + nu[2] * (nphi[0] + nphi[1]) + nuMass);
  }
  uint64_t stride(int kiter) const {
    return nComp * (steps(kiter) * nMAt(kiter) + nmcAt(kiter) * ntotal);
  }
  uint64_t iterBase(int kiter) const {
    if (kiter == 0) return 0u;
    if (kiter <= covStart) return stride(0) + (uint64_t)(kiter - 1) * stride(1);
    return iterBase(covStart) + (uint64_t)(kiter - covStart) * stride(covStart);
  }
  // first seed of a step; block 0 is phi1, 1 is phi0
  uint64_t step(int kiter, int comp, int block, int method, int u, int k1) const {
    uint64_t f = kiter == 0 ? nuFirst : 1u;
    uint64_t s = (uint64_t)comp * steps(kiter);
    const uint64_t mb = block == 0 ? nuMass : 0u;
    if (block == 1) s += f * (nu[0] + nu[1] + nu[2] * nphi[0] + nuMass);
    if (method == 1) s += (uint64_t)u;
    else if (method == 4) s += f * nu[0] + (uint64_t)u;
    else if (method == 2) s += f * (nu[0] + mb) + (uint64_t)u;
    else s += f * (nu[0] + mb + nu[1]) + (uint64_t)u * nphi[block] + (uint64_t)k1;
    return iterBase(kiter) + s * nMAt(kiter);
  }
  // first seed of chain k's observations
  uint64_t cens(int kiter, int comp, int k) const {
    return iterBase(kiter) + nComp * steps(kiter) * nMAt(kiter) +
      ((uint64_t)comp * nmcAt(kiter) + (uint64_t)k) * ntotal;
  }
};

// Draw one MCMC step, chain row r (k*N + subject) from seed + offset + r: its
// noise columns, then its acceptance uniform.
static inline void _saemDrawRows(int seed, uint64_t offset, arma::mat &noise,
                                 arma::vec &accU) {
  for (arma::uword r = 0; r < noise.n_rows; ++r) {
    nmSeqSeedSet(seed, offset, r);
    for (arma::uword c = 0; c < noise.n_cols; ++c) noise(r, c) = rxNormEng(0.0, 1.0);
    accU(r) = rxUnifEng(0.0, 1.0);
  }
}

// Simulate the "true" value of a censored (M3/M4) observation from the
// truncated normal implied by the current transformed prediction/residual SD
// -- data augmentation (Samson, Lavielle & Mentre 2006) so the M-step
// residual SSR sees a draw from the censored region instead of the recorded
// LOQ/limit.  M2 rows carry a real measurement and are returned unchanged.
// cens/limDv/lim follow the doCensNormal1() convention (all on the
// transformed scale here); sd is the endpoint's current residual SD.  The
// draw itself is rxTruncNorm() (truncNorm.h) -- the same Botev (2015)
// algorithm CWRES's censored-observation simulation uses (censResid.h's
// truncnorm(), via rxode2's rxRmvn) -- rather than a plain inverse-CDF draw,
// which loses precision once the truncation bounds are a few SDs from the
// mean (the regime a BQL row's bound often sits in).
static inline double simCensDv(double cens, double limDv, double lim, double f,
                               double sd) {
  if (!(cens == 1.0 || cens == -1.0)) return limDv;
  double lo = R_NegInf, hi = R_PosInf;
  if (R_FINITE(lim) && !ISNA(lim)) {
    // M4: truncation interval is between limDv (the LOQ) and lim (the other,
    // informative bound); cens picks which side is which.
    if (cens > 0) { lo = lim;   hi = limDv; } else { lo = limDv; hi = lim; }
  } else if (cens > 0) {
    // M3, left-censored: y <= limDv
    hi = limDv;
  } else {
    // M3, right-censored: y >= limDv
    lo = limDv;
  }
  double zl = R_FINITE(lo) ? (lo - f) / sd : R_NegInf;
  double zu = R_FINITE(hi) ? (hi - f) / sd : R_PosInf;
  if (!(zu > zl)) return limDv;        // degenerate/inverted bound: keep the historical value
  return f + sd * rxTruncNorm(zl, zu);
}

// Phase 4 (SAEM general-likelihood theta plan): phi1Objective (a class
// method, below) solves the odeSlotHess2 peer directly, so it needs the
// process rx_solve* -- defined further down in this same translation unit
// (after the class body), forward-declared here so the class can reference
// it. Every field/function this pulls in (rxHess2, OdeSwapScope/CmtScope,
// odeSwapSolveInd, ...) already comes from inner.h/odeSwap.h, included above.
extern rx_solve* _rx;

// Phase 4: THETA[k]/ETA[k] -> phi column maps and pool-readiness state,
// shared between phi1Objective (a method, uses odeSlotHess2/odeSlotPred) and
// user_function (a free function, uses odeSlotPred for its own per-row
// solve) -- see the fuller doc comment and real definitions after the class
// body, alongside _saemPhi1PoolActive.
extern bool _saemPhi1PoolReady;
extern bool _saemPhi1UseAnalyticHess;
extern arma::ivec _saemPhi1H2ThetaKind;
extern arma::ivec _saemPhi1H2ThetaCol;
extern arma::vec _saemPhi1H2ThetaFixedVal;
extern arma::ivec _saemPhi1H2EtaCol;
extern bool _saemPhi1WantHessian;
extern int _saemPhi1PredOffset;
// 0-based DV parameter-slot position, resolved by .saemPhi1TargetMap
// (R/saemPhi1Inner.R) purely as a readiness check -- confirms the compiled
// general-likelihood model actually declares a DV parameter. DV itself is
// supplied by the ordinary solve setup (see rxUiGet.saemInParsAndMuRefCovariates,
// R/saemRxUiGet.R), not written here. -1 when not resolved.
extern int _saemPhi1DvCol;
extern int _saemPhi1DvColHess2;
extern int _saemPhi1H2PredOffset;
extern int _saemPhi1H2HessOffset;
extern arma::uvec _saemPhi1I0;
extern arma::uvec _saemPhi1I1;
extern bool _saemPhi1PoolActive;
extern t_calc_lhs saem_lhs;
extern t_update_inis saem_inis;
extern arma::ivec _saemGenCensIx;

// saem model's lhs column of rx_pred_; a lag()ged calculated variable is an
// output ahead of it (see setupRx())
static int _saemPredIx = 0;
// a solved model reads lag(), diff(), ... of a calculated variable
static bool _saemLhsHist = false;

// One record of a subject's post-solve walk
//
// Observations are always evaluated.  The other records rxSolve() evaluates
// are, too, when the model reads a calculated variable of an earlier record.
// @param ind the subject's solving options
// @param j record index
// @param w the walk's state
// @param calc called with the record's time; runs its calc_lhs
// @return true for an observation
// @noRd
template <class F>
static inline bool saemWalkRecord(rx_solving_options_ind *ind, int j, LhsWalk &w, F calc) {
  setIndIdx(ind, j);
  int kk = getIndIx(ind, j);
  int evid = getIndEvid(ind, kk);
  if (evid != 0 && !(_saemLhsHist && lhsWalkOnly(evid))) return false;
  double t = 0.0;
  lhsWalkRecord(ind, j, w, &t);
  calc(t);
  return evid == 0;
}

// Log-likelihood of one general-likelihood observation, censoring included
//
// A censored (or M2) observation of a normal, t or Cauchy endpoint is scored
// as FOCEi does, from the density's inputs the saem model outputs (lhs
// columns _saemGenCensIx: transformed DV, mean, sd, nu, transformed limit).
// @param lhs the row's lhs values
// @param cens CENS of the row
// @param lim LIMIT of the row
// @param ll the row's log-density (rx_pred_)
// @return the log-likelihood
// @noRd
static inline double saemGenLikCens(const double *lhs, double cens, double lim, double ll) {
  if (_saemGenCensIx.n_elem != 5 || std::isnan(ll)) return ll;
  if (cens == 0.0 && !R_FINITE(lim)) return ll;
  double nu = lhs[_saemGenCensIx(3)];
  if (nu < 0.0) return ll;
  double limT = (R_FINITE(lim) && _saemGenCensIx(4) >= 0) ? lhs[_saemGenCensIx(4)] : lim;
  double x = lhs[_saemGenCensIx(0)], mu = lhs[_saemGenCensIx(1)];
  double sd = lhs[_saemGenCensIx(2)];
  if (nu == 0.0) return doCensNormal1(cens, x, limT, ll, mu, sd*sd);
  return doCensT1(cens, x, limT, ll, mu, sd*sd, nu);
}

// d/d(phi0) of saemGenLikCens(): dll is the uncensored score, dmu/dsd the
// derivatives of rx_cmu_/rx_csd_
static inline double saemGenLikCensD(const double *lhs, double cens, double lim,
                                     double dll, double dmu, double dsd) {
  if (_saemGenCensIx.n_elem != 5) return dll;
  if (cens == 0.0 && !R_FINITE(lim)) return dll;
  double nu = lhs[_saemGenCensIx(3)];
  if (nu < 0.0) return dll;
  double limT = (R_FINITE(lim) && _saemGenCensIx(4) >= 0) ? lhs[_saemGenCensIx(4)] : lim;
  double x = lhs[_saemGenCensIx(0)], mu = lhs[_saemGenCensIx(1)];
  double sd = lhs[_saemGenCensIx(2)];
  if (nu == 0.0) return dCensNormal1(cens, x, limT, dll, mu, sd*sd, dmu, 2.0*sd*dsd);
  return dCensT1(cens, x, limT, dll, mu, sd*sd, nu, dmu, 2.0*sd*dsd);
}

// class def starts
void setupRx(List &opt, SEXP evtIn, int nmc, int N);
static inline void saemSetLhsInis();

// A penalty theta's value: the mean of the entries mapped to it.  Collapsed
// IOV maps every per-occasion copy of a mu theta to the one theta it shares.
struct PenThetaMean {
  std::vector<double> s;
  std::vector<int> n;
  explicit PenThetaMean(size_t nt) : s(nt, 0.0), n(nt, 0) {}
  void add(int t, double v) {
    if (t < 0 || (size_t)t >= s.size()) return;
    s[(size_t)t] += v;
    ++n[(size_t)t];
  }
  void apply(std::vector<double> &th) const {
    for (size_t t = 0; t < s.size() && t < th.size(); ++t) {
      if (n[t] > 0) th[t] = s[t] / (double)n[t];
    }
  }
};

class SAEM {
  typedef mat (*user_funct) (const mat&, const mat&, const List&);

public:
  SAEM() {
    user_fn = NULL;
  }

  ~SAEM() {}

  // Mixture solves the general-likelihood phi0 objective sums over: one per
  // component under soft EM, one under fixed membership (mixProbMethod=
  // "regress", each subject solved under its own component).
  int phi0NComp() const { return (nMix > 1 && !mixProbRegress) ? nMix : 1; }

  // Weight of solve row r (chain-major, ntotal rows a chain) in component j.
  double phi0RowW(uword r, int j) const {
    if (nMix <= 1 || mixProbRegress) return 1.0;
    return mixWeights(obs_subject(r % (uword)ntotal), j);
  }

  // Mixture component j's chain state with its phi0 columns at p, solved;
  // returns the per-observation log-likelihood column.  The parallel sampler
  // moves phiM_mix; MSAEM keeps its single trajectory in phiM.
  vec phi0Solve(const double *p, int j) {
    mat phiCand = mixSampleMethod == 1 ? phiM : phiM_mix(mixProbRegress ? 0 : j);
    for (int c = 0; c < nphi0; c++) phiCand.col(i0(c)).fill(p[c]);
    if (mixProbRegress) return user_fn(phiCand, mx.evtM, mx.optM).col(0);
    current_saem_state->_saemMixest = j + 1;
    vec f = user_fn(phiCand, evt, optM).col(0);
    current_saem_state->_saemMixest = 0;
    return f;
  }

  // Total observation -log-likelihood at candidate fixed-effect (phi0) values p,
  // holding the current phi1 samples fixed (general-likelihood / distribution==4:
  // the model prediction column is the per-observation log-likelihood).  Summed
  // over all chains, which is the SAEM stochastic-approximation objective.
  double phi0Objective(double *p) {
    double v;
    if (distribution == 4 && nMix > 1) {
      v = 0.0;
      for (int j = 0; j < phi0NComp(); ++j) {
        vec f = phi0Solve(p, j);
        // a row its subject does not belong to cannot veto the candidate
        for (uword r = 0; r < f.n_elem; ++r) {
          const double w = phi0RowW(r, j);
          if (w != 0.0) v -= w * f(r);
        }
      }
      if (!std::isfinite(v)) return 1e300;
      return v + penPhi0(p);
    }
    mat phiCand = phiM;
    for (int c = 0; c < nphi0; c++) {
      phiCand.col(i0(c)).fill(p[c]);
    }
    mat fMat = user_fn(phiCand, evt, optM);
    if (distribution == 4) {
      // general log-likelihood: the prediction column IS the per-obs loglik
      v = -accu(fMat.col(0));
    } else {
      // normal models (nonMuTheta="regress"): residual objective from f
      v = phi0NormalSSR(fMat.col(0));
    }
    if (!std::isfinite(v)) return 1e300;
    return v + penPhi0(p);
  }

  // Population likelihood penalty (-LL scale, summed over the chains like the
  // objective) with the intercept-only phi0 thetas at candidate values p.
  double penPhi0(const double *p) {
    if (_penMap.empty() || nlmixrPenNPop() == 0 || nphi0 == 0) return 0.0;
    std::vector<double> th(_penTheta);
    PenThetaMean acc(th.size());
    const arma::uword nr = MCOV0.n_rows;
    for (int c = 0; c < nphi0; ++c) {
      for (arma::uword k = 0; k < jcov0.n_elem; ++k) {
        if (jcov0(k) != (arma::uword)c * nr) continue;
        acc.add(_penMap[(size_t)ilambda0(k)], p[c]);
      }
    }
    acc.apply(th);
    std::vector<double> om;
    int ne = penOmega(om);
    double pen = nlmixrPenPopAll((int)th.size(), th.data(), ne, penOmPtr(om, ne), N, NULL, NULL);
    return 0.5 * (double)nmc * pen;
  }

  // Side-effect-free observation -log-likelihood objective for the normal-model
  // phi0 direct optimization (nonMuTheta="regress").  This is the SAME
  // per-observation Gaussian -loglik the MCMC acceptance uses (arDYF /
  // independent branch): 0.5*((yt-ft)/g)^2 + log(g), with residual SD
  // g = ares(b) + bres(b)*|ft| (saem.cpp:1457) and TBS transform ft via
  // _powerD.  Properly normalized across error models and endpoints (unlike a
  // raw SSR), summed over MCMC chains.  Does NOT touch the AR accumulators /
  // M-step state (unlike arResk), so it is safe to call inside the optimizer.
  // The TBS data jacobian is omitted: it is constant in phi0, so it does not
  // change the argmin.  AR correlation is left to the M-step.

  // Interweaved non-centered steps (Yu and Meng 2011) for the mu-referenced
  // (phi1) random effects.  The sampled-moment (centered) M-step is fast when
  // the data identify each subject well; when a random effect is small
  // relative to the data's information about it, the sampled etas barely move
  // and its mean and variance crawl.  These steps update them in the
  // non-centered parameterization instead -- with every subject's deviation
  // (mean step) or standardized deviation (scale step) held fixed, so the data
  // likelihood decides -- by one BHHH step each, with NONMEM's step-halving
  // rule.  Chains, priors and SAEM's sufficient statistics move together.

  // observation objective with selected phi1 columns shifted by delta
  double phi1ShiftObjective(const vec &delta, const uvec &cols, vec *subjectLoss = nullptr) {
    mat phiCand = phiM;
    for (uword j = 0; j < cols.n_elem; ++j) phiCand.col(i1(cols(j))) += delta(j);
    return phi1CandObjective(phiCand, subjectLoss);
  }

  // observation objective with selected phi1 columns' deviations scaled by exp(logScale)
  double phi1ScaleObjective(const vec &logScale, const uvec &cols, vec *subjectLoss = nullptr) {
    mat phiCand = phiM;
    const mat mu = repmat(mprior_phi1, nmc, 1);
    for (uword j = 0; j < cols.n_elem; ++j) {
      const uword c = cols(j);
      phiCand.col(i1(c)) = mu.col(c) + std::exp(logScale(j)) * (phiM.col(i1(c)) - mu.col(c));
    }
    return phi1CandObjective(phiCand, subjectLoss);
  }

  double phi1CandObjective(const mat &phiCand, vec *subjectLoss) {
    mat fMat = user_fn(phiCand, evt, optM);
    if (subjectLoss) subjectLoss->zeros(N);
    if (!fMat.col(0).is_finite() || any(fMat.col(0) >= 1e99)) return 1e300;
    double v;
    if (distribution == 4) {
      v = -accu(fMat.col(0));
      if (subjectLoss) {
        for (int k = 0; k < nmc; ++k)
          for (int j = 0; j < ntotal; ++j) (*subjectLoss)(obs_subject(j)) -= fMat(k * ntotal + j, 0);
      }
    } else {
      v = phi0NormalSSR(fMat.col(0), subjectLoss);
    }
    return std::isfinite(v) ? v : 1e300;
  }

  // one BHHH direction from central-difference per-subject scores; false when
  // the scores or the curvature are unusable
  bool ncBhhhStep(const std::function<double(const vec &, vec *)> &obj, uword n,
                  double &initial, vec &step) {
    vec zero(n, fill::zeros), subject;
    initial = obj(zero, &subject);
    if (initial >= 1e300) return false;
    mat scores(n, N);
    vec gradient(n);
    const double h = std::cbrt(std::numeric_limits<double>::epsilon());
    for (uword j = 0; j < n; ++j) {
      vec d = zero, up, down;
      d(j) = h;
      const double fp = obj(d, &up);
      d(j) = -h;
      const double fm = obj(d, &down);
      if (fp >= 1e300 || fm >= 1e300) return false;
      const double scale = 2.0 * h * nmc;
      scores.row(j) = ((up - down) / scale).t();
      gradient(j) = (fp - fm) / scale;
    }
    mat curvature = scores * scores.t();
    if (!gradient.is_finite() || !curvature.is_finite()) return false;
    return newtonRidgeSolveSaem(curvature, gradient, step);
  }

  // Newton direction from H step = -grad, with a small ridge when H is singular.
  static bool newtonRidgeSolveSaem(const mat &H, const vec &grad, vec &step) {
    return newtonRidgeSolve(H, -grad, step, NewtonRidge{0.0, 1e-8, 1.0, std::max(1.0, H.diag().max()), 2},
                            solve_opts::likely_sympd + solve_opts::no_approx);
  }

  // a free intercept-only phi1 column: its mu IS the theta
  bool ncFreeInterceptCol(int c) const {
    uvec li = arma::find(LCOV1.col(c) == 1);
    if (li.n_elem != 1) return false;
    return !any(fixedIx1 == li(0));   // fixedIx1 indexes LAMBDA rows
  }

  bool _phi1Shifted = false;
  long _muNonCenteredN = 0, _omegaNonCenteredN = 0;
  long get_muNonCenteredN() { return _muNonCenteredN; }
  long get_burnTolRefreshN() { return _burnTolRefreshN; }
  long get_omegaNonCenteredN() { return _omegaNonCenteredN; }

  void muNonCenteredStep(double gain) {
    std::vector<uword> sel;
    for (int c = 0; c < nphi1; ++c) if (ncFreeInterceptCol(c)) sel.push_back((uword)c);
    if (sel.empty()) return;
    const uvec cols = conv_to<uvec>::from(sel);
    double initial;
    vec step;
    auto obj = [&](const vec &d, vec *sl) { return phi1ShiftObjective(d, cols, sl); };
    if (!ncBhhhStep(obj, cols.n_elem, initial, step)) return;
    vec delta;
    if (!newtonBacktrack(gain, std::sqrt(2.0), 8, [&](double t) {
          delta = t * step;
          return phi1ShiftObjective(delta, cols) < initial;
        })) {
      return;
    }
    // eta = phi - mu and the omega estimate are unchanged by the shift
    vec D(nphi1, fill::zeros);
    D(cols) = delta;
    const vec sumPhi = sum(statphi11, 0).t();
    for (uword j = 0; j < cols.n_elem; ++j) {
      phiM.col(i1(cols(j))) += delta(j);
      mprior_phi1.col(cols(j)) += delta(j);
      statphi11.col(cols(j)) += delta(j);
    }
    statphi12 += D * sumPhi.t() + sumPhi * D.t() + (double)N * D * D.t();
    phi1BackSolveMCOV();
    _phi1Shifted = true;
    _muNonCenteredN++;
  }

  void omegaNonCenteredStep(double gain) {
    std::vector<uword> sel;
    for (int c = 0; c < nphi1; ++c) {
      if (Gamma2_phi1fixed == 1 && any(Gamma2_phi1fixedIx == (uword)(c * nphi1 + c))) continue;
      if (!(Gamma2_phi1(c, c) > 0.0)) continue;
      sel.push_back((uword)c);
    }
    if (sel.empty()) return;
    const uvec cols = conv_to<uvec>::from(sel);
    double initial;
    vec step;
    auto obj = [&](const vec &d, vec *sl) { return phi1ScaleObjective(d, cols, sl); };
    if (!ncBhhhStep(obj, cols.n_elem, initial, step)) return;
    // a log-scale step beyond a factor of e is not a local move
    const double big = abs(step).max();
    if (big > 1.0) step *= 1.0 / big;
    vec ls;
    bool ok = false;
    for (int attempt = 0; attempt < 8 && !ok; ++attempt, gain /= std::sqrt(2.0)) {
      ls = gain * step;
      ok = phi1ScaleObjective(ls, cols) < initial;
    }
    if (!ok) return;
    vec dg(nphi1, fill::ones);
    for (uword j = 0; j < cols.n_elem; ++j) dg(cols(j)) = std::exp(ls(j));
    const mat D = diagmat(dg);
    const mat mu = repmat(mprior_phi1, nmc, 1);
    for (uword j = 0; j < cols.n_elem; ++j) {
      const uword c = cols(j);
      phiM.col(i1(c)) = mu.col(c) + dg(c) * (phiM.col(i1(c)) - mu.col(c));
    }
    // the same map on the sufficient statistics (mu_i = mprior_phi1 row i):
    //   s_i' = mu_i + D (s_i - mu_i);  S' = M + D Q + Q' D + D (S - Q - Q' - M) D
    // with M = sum mu_i mu_i' and Q = sum (s_i - mu_i) mu_i'
    const mat Mm = mprior_phi1.t() * mprior_phi1;
    const mat Q = (statphi11 - mprior_phi1).t() * mprior_phi1;
    statphi12 = Mm + D * Q + Q.t() * D + D * (statphi12 - Q - Q.t() - Mm) * D;
    statphi11 = mprior_phi1 + (statphi11 - mprior_phi1) * D;
    Gamma2_phi1 = D * Gamma2_phi1 * D;
    _phi1Shifted = true;
    _omegaNonCenteredN++;
  }

  double phi0NormalSSR(const vec &fall, vec *subjectLoss = nullptr) {
    const double double_xmin = 1.0e-200, xmax = 1e300;
    double v = 0.0;
    for (int k = 0; k < nmc; k++) {
      vec fk = fall.subvec(k * ntotal, (k + 1) * ntotal - 1);
      fk = fk(ix_sorting);
      for (int b = 0; b < nendpnt; b++) {
        int nb = (int)(y_offset(b + 1) - y_offset(b));
        for (int i = 0; i < nb; i++) {
          double fi = fk(y_offset(b) + i);
          double ft = _powerD(fi, lambda(b), yj(b), low(b), hi(b));
          double yt = hasFixedObsTransform ? ysTrans(y_offset(b) + i)
            : _powerD(ys(y_offset(b) + i), lambda(b), yj(b), low(b), hi(b));
          double g = (ares(b) + bres(b) * std::fabs(ft)) * resWAt(ix_sorting(y_offset(b) + i));
          g = saemFoceiSd(g);
          if (g == 0.0) g = 1.0;
          else if (g < double_xmin) g = double_xmin;
          else if (g > xmax) g = xmax;
          double e = yt - ft;
          const double loss = 0.5 * (e / g) * (e / g) + std::log(g);
          v += loss;
          if (subjectLoss) (*subjectLoss)(obs_subject(ix_sorting(y_offset(b) + i))) += loss;
        }
      }
    }
    return v;
  }

  // saemix "ind.fix10" step: refine the fixed-effect-only (phi0) parameters of a
  // general-likelihood model by a direct optimization of the observation
  // log-likelihood (seeded at the current phi(theta) values), then apply a
  // stochastic-approximation update and keep MCOV0 consistent so the next
  // iteration's mprior_phi0 = COV0*MCOV0 reproduces it.  Only the intercept-only
  // (no phi0 covariate) case is handled.
  //
  // phi0 does not enter the ODE, so the states are solved once and then held
  // fixed (ODE-freeze) while phi0 is optimized -- each objective evaluation only
  // recomputes the log-likelihood.  The model emits no analytic d(ll)/d(phi0), so
  // the optimization is derivative-free (nelder-mead / newuoa), reusing the shared
  // _saemOpt driver selected by the `type` control (_saemType).
  // Detect (once) whether any phi0 param changes the structural prediction f.
  // Perturb each phi0 column and re-solve; if f never moves, phi0 touches only
  // the residual/likelihood and the ODE can be frozen during its optimization.
  bool phi0AffectsOde() {
    bool savedFreeze = _saemFreezeOde;
    _saemFreezeOde = false;
    vec f0 = user_fn(phiM, evt, optM).col(0);
    double maxd = 0.0;
    for (int c = 0; c < nphi0; c++) {
      mat pp = phiM;
      pp.col(i0(c)) += 0.1;
      vec f1 = user_fn(pp, evt, optM).col(0);
      double d = arma::abs(f1 - f0).max();
      if (std::isfinite(d) && d > maxd) maxd = d;
    }
    // restore states at the true phiM
    { mat _t = user_fn(phiM, evt, optM); (void)_t; }
    _saemFreezeOde = savedFreeze;
    return maxd > 1e-8;
  }

  // Does the phi0 refinement need a LIVE re-solve?
  //
  // Freezing the ODE (saemix ind.fix10) is only valid for a phi0 parameter the
  // SOLVE does not see -- a likelihood SD, a residual parameter.  An IOV
  // magnitude theta is a phi0 parameter that drives the STRUCTURAL model, and
  // with the solve frozen the objective is exactly constant in it, so the
  // bounded optimizer walks to its upper bound and the SA update turns that
  // into an unbounded runaway (#1000).  Answer by measuring the frozen/live
  // discrepancy on the free phi0 columns, never by assuming from
  // `distribution`.  Must run after gPhi0FreeIx is filled.
  bool phi0NeedsLiveSolve() {
    bool savedFreeze = _saemFreezeOde;
    bool needs = false;
    _saemFreezeOde = false;
    { mat _t = user_fn(phiM, evt, optM); (void)_t; }   // states at phiM
    for (size_t fi = 0; fi < gPhi0FreeIx.size() && !needs; ++fi) {
      mat pp = phiM;
      pp.col(i0(gPhi0FreeIx[fi])) += 0.1;
      _saemFreezeOde = true;
      vec ff = user_fn(pp, evt, optM).col(0);   // frozen: states still at phiM
      _saemFreezeOde = false;
      vec fl = user_fn(pp, evt, optM).col(0);   // live
      double d = arma::abs(ff - fl).max();
      if (!std::isfinite(d) || d > 1e-8) needs = true;
      { mat _t = user_fn(phiM, evt, optM); (void)_t; } // restore states at phiM
    }
    _saemFreezeOde = savedFreeze;
    return needs;
  }

  // Impose the two-level (IOV) equality constraint on an Omega-shaped matrix.
  //
  // Columns sharing an omegaPool group id are the same occasion parameter at
  // different occasion levels, so their variances are one parameter.  Replace
  // each group's diagonal entries by their mean.  A user-FIXED occasion
  // variance needs no special case here: Gamma2_phi1fixedIx is restored after
  // this runs, so the pin wins.
  //
  // With `byPresent`, G holds moments divided by N (the M-step's G1), and a
  // subject's occasion that is absent from the data is an uninformative eta,
  // frozen at its prior mean, so it adds a zero deviation to that sum.  Pool
  // over the subject-occasions that exist instead (#1504): the sum of the
  // group's moments over the number of (subject, occasion) cells the
  // uninformative-eta mask keeps.  On balanced data every count is N and this
  // is the plain mean.
  double poolPresentCount(unsigned int a, unsigned int b) {
    const mat &ue = current_saem_state->_saemUE;
    if (ue.n_rows < (unsigned int)N || ue.n_cols != (unsigned int)nphi ||
        i1.n_elem != (unsigned int)nphi1) {
      return (double)N;
    }
    unsigned int ca = i1(a), cb = i1(b);
    double n = 0.0;
    for (int i = 0; i < N; ++i) {
      if (ue(i, ca) != 0.0 && ue(i, cb) != 0.0) n += 1.0;
    }
    return n;
  }

  // Set every (a, b) entry in `pairs` (and its transpose) to their pooled
  // value: the plain mean, or with `byPresent` the moment sum over the present
  // cells.  Nothing present anywhere keeps the plain mean.
  void poolPairs(mat &G, const std::vector<std::pair<unsigned int, unsigned int> > &pairs,
                 bool byPresent) {
    if (pairs.empty()) return;
    double s = 0.0, w = 0.0;
    for (const auto &p : pairs) {
      s += G(p.first, p.second);
      if (byPresent) w += poolPresentCount(p.first, p.second);
    }
    double m = s / (double)pairs.size();
    if (byPresent && w > 0.0) m = (double)N * s / w;
    for (const auto &p : pairs) {
      G(p.first, p.second) = m;
      G(p.second, p.first) = m;
    }
  }

  void poolOmegaGroups(mat &G, bool byPresent = false) {
    if (omegaPool.n_elem != (unsigned int)nphi1) return;
    if (omegaPool.n_elem == 0) return;
    unsigned int maxg = omegaPool.max();
    for (unsigned int g = 1; g <= maxg; ++g) {
      uvec ix = find(omegaPool == g);
      if (ix.n_elem < 2) continue;
      std::vector<std::pair<unsigned int, unsigned int> > diag, off;
      for (unsigned int a = 0; a < ix.n_elem; ++a) {
        diag.emplace_back(ix(a), ix(a));
        for (unsigned int b = a + 1; b < ix.n_elem; ++b) off.emplace_back(ix(a), ix(b));
      }
      poolPairs(G, diag, byPresent);
      // and the WITHIN-group off-diagonals, which carry Omega in the collapsed
      // form; equal diagonals plus equal off-diagonals is what makes the block
      // compound-symmetric.  A cross moment needs both occasions present.
      poolPairs(G, off, byPresent);
    }
  }

  // Impose the collapsed form's shared-mean constraint on the GLS solution.
  // Exact rather than a projection: see omegaPoolMean.
  void poolLambdaGroups(vec &P) {
    if (!omegaPoolMean) return;
    if (omegaPool.n_elem != (unsigned int)nphi1) return;
    if (lambdaCol1.n_elem != P.n_elem) return;
    unsigned int maxg = omegaPool.max();
    for (unsigned int g = 1; g <= maxg; ++g) {
      uvec cols = find(omegaPool == g);
      if (cols.n_elem < 2) continue;
      std::vector<unsigned int> li;
      for (unsigned int l = 0; l < P.n_elem; ++l) {
        if (lambdaCol1(l) < (unsigned int)nphi1 &&
            omegaPool(lambdaCol1(l)) == g) li.push_back(l);
      }
      if (li.size() < 2) continue;
      double m = 0.0;
      for (size_t k = 0; k < li.size(); ++k) m += P(li[k]);
      m /= (double)li.size();
      for (size_t k = 0; k < li.size(); ++k) P(li[k]) = m;
    }
  }

  // Re-run the uninformative-eta test at the current estimates.
  //
  // The test (R/uninformativeEtas.R) perturbs each eta and asks whether the prediction
  // moves, and it runs ONCE, at the INITIAL estimates.  Poor initial estimates make it
  // answer a question about the estimates rather than about the eta, and whatever it
  // decides is carried for the whole fit.  Probing again at the end of burn-in, with
  // theta and Omega where SAEM has moved them, gets the verdict the data supports.
  //
  // Predictions come from user_fn -- the same evaluation the loop already does every
  // iteration -- so this adds no rxSolve of its own and no R callback: the cached _rx
  // and rxode2's solve state are untouched.  user_fn draws no random numbers, so the
  // RNG stream (and hence the rest of the fit) is unchanged.
  // The revisit writes into the mask and reads the flat prediction vector through
  // ix_idM, so both have to have the layout it assumes; anything else means the two
  // sides disagree and writing would be writing somewhere else entirely.
  bool ueRevisitLayoutOk() {
    if (ueRevisitCols.n_elem == 0 || N <= 0 || nmc <= 0 || ntotal <= 0) return false;
    if (current_saem_state->_saemUE.n_rows != (unsigned int)(N * nmc) ||
        current_saem_state->_saemUE.n_cols != (unsigned int)nphi) return false;
    // ix_idM is indexed by PSEUDO-subject (chain c, subject i) at row c*N+i and already
    // carries that chain's offset into the flat prediction vector -- do not re-derive it
    if (ix_idM.n_rows != (unsigned int)(N * nmc)) return false;
    return ueDelta.n_elem == ueRevisitCols.n_elem;
  }

  // Read one solved perturbation level back: chain `c` of the solve carries level `l`
  // of column `jj`.  Predictions land in `lv` at the subject's chain-0 position, so
  // the three levels of one observation share a row.
  void ueProbeAccum(const vec &g, unsigned int jj, int c, int l,
                    mat &lv, mat &scl, umat &bad) {
    for (int i = 0; i < N; ++i) {
      unsigned int row = (unsigned int)(c * N + i);
      unsigned int st = ix_idM(row, 0), en = ix_idM(row, 1);
      unsigned int st0 = ix_idM(i, 0), en0 = ix_idM(i, 1);
      // en < st is how a subject with no observations arrives (end = start - 1,
      // which wraps); either way there is nothing to read and nothing to judge
      if (en < st || en >= g.n_elem || en0 < st0 || en0 >= lv.n_rows ||
          en - st != en0 - st0) { bad(i, jj) = 1; continue; }
      for (unsigned int idx = st; idx <= en; ++idx) {
        double p = g(idx);
        // user_fn substitutes 1e99 for a NaN prediction, so a failed solve
        // arrives finite and huge rather than as NaN -- catch the sentinel.
        if (!R_finite(p) || std::abs(p) >= 1.0e99) { bad(i, jj) = 1; continue; }
        lv(st0 + (idx - st), l) = p;
        double a = std::abs(p);
        if (a > scl(i, jj)) scl(i, jj) = a;
      }
    }
  }

  // The informativeness statistic for one eta column, spreading the three perturbation
  // levels across the MCMC chains so each solve carries up to three of them.
  void ueProbeCol(unsigned int jj, unsigned int col, const mat &phiBase,
                  mat &ret, mat &scl, umat &bad) {
    // The probe half-width comes from the INITIAL Omega, exactly as the first test's
    // does, so the two evaluations differ only in theta -- which is the whole point.
    // Reading the CURRENT Omega instead would make the revisit fight itself: a frozen
    // eta contributes nothing to its own variance, so Omega shrinks, the probe narrows,
    // and the eta looks even less informative the longer it has been frozen.
    double delta = ueDelta(jj);
    if (!R_finite(delta) || delta <= 0) return;
    const int nLev = std::min(nmc, 3);      // perturbation levels carried per solve
    const double lev[3] = {-1.0, 0.0, 1.0};
    unsigned int len0 = 0;                  // chain-0 prediction length
    for (int i = 0; i < N; ++i) {
      if (ix_idM(i, 1) >= ix_idM(i, 0) && ix_idM(i, 1) < (uword)ntotal) {
        len0 = std::max(len0, (unsigned int)ix_idM(i, 1) + 1);
      }
    }
    mat lv(len0, 3, fill::zeros);           // predictions at eta-, eta0, eta+
    for (int l0 = 0; l0 < 3; l0 += nLev) {
      mat phiProbe(N * nmc, nphi);
      for (int c = 0; c < nmc; ++c) {
        int l = std::min(l0 + (c % nLev), 2);   // pad any unused tail chains
        phiProbe.rows(c * N, c * N + N - 1) = phiBase;
        phiProbe.submat(c * N, col, c * N + N - 1, col) += lev[l] * delta;
      }
      vec g = user_fn(phiProbe, evt, optM).col(0);
      for (int c = 0; c < nLev && l0 + c < 3; ++c) {
        ueProbeAccum(g, jj, c, l0 + c, lv, scl, bad);
      }
    }
    // per observation, so opposite-signed effects cannot cancel across observations
    for (int i = 0; i < N; ++i) {
      if (bad(i, jj)) continue;
      double st = 0.0;
      for (unsigned int o = ix_idM(i, 0); o <= ix_idM(i, 1); ++o) {
        st += ueInformStat(lv(o, 0), lv(o, 1), lv(o, 2));
      }
      ret(i, jj) = st;
    }
  }

  // Same verdict as _nlmixr2est_uninformativeEta: only take "uninformative" when the
  // predictions it is built from are real.
  void ueApplyMask(unsigned int jj, unsigned int col,
                   const mat &ret, const mat &scl, const umat &bad) {
    for (int i = 0; i < N; ++i) {
      double st = ret(i, jj);
      bool havePred = !bad(i, jj) && R_finite(st) &&
        R_finite(scl(i, jj)) && scl(i, jj) > ueTol;
      double m = ((std::abs(st) > ueTol) || !havePred) ? 1.0 : 0.0;
      double was = current_saem_state->_saemUE(i, col);
      if (was == 0.0 && m == 1.0) ueRevisitUnfroze++;
      else if (was == 1.0 && m == 0.0) ueRevisitFroze++;
      for (int c = 0; c < nmc; ++c) {
        current_saem_state->_saemUE(c * N + i, col) = m;
      }
    }
  }

  void revisitUninformativeEtas() {
    if (!ueRevisitLayoutOk()) return;
    ueRevisitRan = 1;
    const unsigned int nc = ueRevisitCols.n_elem;

    // base phi at eta = 0: each subject's mu-referenced population value
    mat phiBase(N, nphi, fill::zeros);
    phiBase.cols(i1) = mprior_phi1;
    if (nphi0 > 0) phiBase.cols(i0) = mprior_phi0;

    mat ret(N, nc, fill::zeros);            // the informativeness statistic
    mat scl(N, nc, fill::zeros);            // largest |pred| it is built from
    umat bad(N, nc, fill::zeros);           // a solve that failed anywhere in the cell

    bool savedFreeze = _saemFreezeOde;
    _saemFreezeOde = false;                 // the probe needs a live re-solve
    for (unsigned int jj = 0; jj < nc; ++jj) {
      unsigned int col = ueRevisitCols(jj);
      if (col < (unsigned int)nphi) ueProbeCol(jj, col, phiBase, ret, scl, bad);
    }
    { mat _t = user_fn(phiM, evt, optM); (void)_t; }  // restore states at the true phiM
    _saemFreezeOde = savedFreeze;

    for (unsigned int jj = 0; jj < nc; ++jj) {
      unsigned int col = ueRevisitCols(jj);
      if (col < (unsigned int)nphi) ueApplyMask(jj, col, ret, scl, bad);
    }
  }

  // Score `grad` (of the -loglik objective) and information `H` over the free
  // phi0 coordinates of a normal model, exactly differentiating phi0NormalSSR
  // through f; H is the expected (Gauss-Newton) information, so it is PSD.
  void phi0NewtonNormal(const vec &f, const mat &S, vec &grad, mat &H) {
    const double double_xmin = 1.0e-200, xmax = 1e300;
    const int nF = (int)gPhi0FreeIx.size();
    rowvec sv(nF);
    for (int k = 0; k < nmc; k++) {
      for (int b = 0; b < nendpnt; b++) {
        int nb = (int)(y_offset(b + 1) - y_offset(b));
        for (int i = 0; i < nb; i++) {
          const uword oi = ix_sorting(y_offset(b) + i);
          const uword row = (uword)k * ntotal + oi;
          double fi = f(row);
          double ft = _powerD(fi, lambda(b), yj(b), low(b), hi(b));
          double dft = _powerDD(fi, lambda(b), yj(b), low(b), hi(b));
          double yt = hasFixedObsTransform ? ysTrans(y_offset(b) + i)
            : _powerD(ys(y_offset(b) + i), lambda(b), yj(b), low(b), hi(b));
          double w = resWAt(oi);
          double g = (ares(b) + bres(b) * std::fabs(ft)) * w;
          double dg = (ft >= 0.0 ? 1.0 : -1.0) * bres(b) * w;
          if (g == 0.0 || g < double_xmin || g > xmax) {
            g = (g == 0.0) ? 1.0 : std::min(std::max(g, double_xmin), xmax);
            dg = 0.0;
          }
          double e = yt - ft;
          double dLdft = -e / (g * g) + (1.0 / g - e * e / (g * g * g)) * dg;
          double info = (1.0 + 2.0 * dg * dg) / (g * g);
          for (int fi2 = 0; fi2 < nF; fi2++) sv(fi2) = S(row, gPhi0FreeIx[(size_t)fi2]);
          if (!std::isfinite(dLdft) || !std::isfinite(dft) || !sv.is_finite()) continue;
          grad += (dLdft * dft) * sv.t();
          H += (info * dft * dft) * (sv.t() * sv);
        }
      }
    }
  }

  // The same for a general likelihood (rx_pred_ is the per-observation
  // loglik): the exact score, and the BHHH information from each chain row's
  // (subject's) summed score.
  void phi0NewtonLik(const mat &S, vec &grad, mat &H) {
    const int nF = (int)gPhi0FreeIx.size();
    mat rowScore(nF, (uword)N * nmc, fill::zeros);
    phi0NewtonLikAdd(S, -1, rowScore);
    grad -= sum(rowScore, 1);
    H += rowScore * rowScore.t();
  }

  // Add each chain row's (subject's) summed score to rowScore, weighted by
  // the subject's responsibility for mixture component jMix (-1: weight 1).
  void phi0NewtonLikAdd(const mat &S, int jMix, mat &rowScore) {
    const int nF = (int)gPhi0FreeIx.size();
    for (int k = 0; k < nmc; ++k) {
      for (int j = 0; j < ntotal; ++j) {
        const uword row = (uword)k * ntotal + j;
        const uword col = (uword)k * N + obs_subject(j);
        const double w = jMix < 0 ? 1.0 : phi0RowW(row, jMix);
        if (w == 0.0) continue;
        for (int fi = 0; fi < nF; ++fi) {
          double d = S(row, gPhi0FreeIx[(size_t)fi]);
          if (std::isfinite(d)) rowScore(fi, col) += w * d;
        }
      }
    }
  }

  // Score and BHHH information of a general-likelihood mixture: the
  // responsibility-weighted score of each subject over the components.
  // Returns the objective (the -loglik), or NaN when a solve failed.
  double phi0NewtonLikMix(const Rcpp::NumericVector &par0, vec &grad, mat &H) {
    const int nF = (int)gPhi0FreeIx.size();
    std::vector<double> p(par0.begin(), par0.end());
    mat rowScore(nF, (uword)N * nmc, fill::zeros);
    double f0 = 0.0;
    for (int j = 0; j < phi0NComp(); ++j) {
      vec f = phi0Solve(p.data(), j);
      if (_saemPhi0SensG.n_rows != f.n_elem) return NA_REAL;
      for (uword r = 0; r < f.n_elem; ++r) {
        const double w = phi0RowW(r, j);
        if (w == 0.0) continue;
        if (!std::isfinite(f(r)) || f(r) >= 1e99) return NA_REAL;
        f0 -= w * f(r);
      }
      phi0NewtonLikAdd(_saemPhi0SensG, j, rowScore);
    }
    grad -= sum(rowScore, 1);
    H += rowScore * rowScore.t();
    return f0;
  }

  // Penalty gradient/Hessian over the free phi0 coordinates by central
  // differences (no solve involved).
  void phi0NewtonPenalty(const Rcpp::NumericVector &par0, vec &grad, mat &H) {
    if (_penMap.empty() || nlmixrPenNPop() == 0) return;
    const int nF = (int)gPhi0FreeIx.size();
    std::vector<double> p(par0.begin(), par0.end());
    const double h = 1e-4, p0 = penPhi0(p.data());
    for (int a = 0; a < nF; ++a) {
      const int ca = gPhi0FreeIx[(size_t)a];
      p[ca] = par0[ca] + h; const double fp = penPhi0(p.data());
      p[ca] = par0[ca] - h; const double fm = penPhi0(p.data());
      p[ca] = par0[ca];
      grad(a) += (fp - fm) / (2.0 * h);
      H(a, a) += std::max(0.0, (fp - 2.0 * p0 + fm) / (h * h));
    }
  }

  void phi0NewtonCheck(const Rcpp::NumericVector &par0, const vec &grad) {
    const int nF = (int)gPhi0FreeIx.size();
    std::vector<double> p(par0.begin(), par0.end());
    _saemPhi0NewtonCheckGrad = grad;
    _saemPhi0NewtonCheckFd.set_size(nF);
    for (int a = 0; a < nF; ++a) {
      const int c = gPhi0FreeIx[(size_t)a];
      const double h = 1e-5 * std::max(1.0, std::fabs(par0[c]));
      p[c] = par0[c] + h; const double fp = phi0Objective(p.data());
      p[c] = par0[c] - h; const double fm = phi0Objective(p.data());
      p[c] = par0[c];
      _saemPhi0NewtonCheckFd(a) = (fp - fm) / (2.0 * h);
    }
  }

  // Objective, gradient and Gauss-Newton Hessian (before penalty) at par0;
  // false when the solve or the mixture likelihood fails.
  bool phi0NewtonModel(const Rcpp::NumericVector &par0, bool doFreeze,
                       vec &grad, mat &H, double &f0) {
    if (distribution == 4 && nMix > 1) {
      f0 = phi0NewtonLikMix(par0, grad, H);
      return !ISNA(f0);
    }
    mat phiCur = phiM;
    for (int c = 0; c < nphi0; c++) phiCur.col(i0(c)).fill(par0[c]);
    _saemFreezeOde = false;
    vec f = user_fn(phiCur, evt, optM).col(0);
    mat S = _saemPhi0SensG;
    _saemFreezeOde = doFreeze;
    if (S.n_rows != f.n_elem || !f.is_finite() || any(f >= 1e99)) return false;
    if (distribution == 4) {
      phi0NewtonLik(S, grad, H);
      f0 = -accu(f);
    } else {
      phi0NewtonNormal(f, S, grad, H);
      f0 = phi0NormalSSR(f);
    }
    return true;
  }

  // nonMuThetaOpt="newton": one Newton step on the free phi0 coordinates from
  // the exact sensitivities of the solve at the current phi0, projected into
  // [lo, hi] and step-halved until the objective decreases (at most
  // nonMuThetaMaxEval evaluations).  xmin stays at par0 when no step helps.
  void phi0NewtonStep(const Rcpp::NumericVector &par0, const Rcpp::NumericVector &lo,
                      const Rcpp::NumericVector &hi, bool doFreeze,
                      Rcpp::NumericVector &xmin) {
    for (int c = 0; c < nphi0; c++) xmin[c] = par0[c];
    const int nF = (int)gPhi0FreeIx.size();
    vec grad(nF, fill::zeros);
    mat H(nF, nF, fill::zeros);
    double f0;
    std::vector<double> p(par0.begin(), par0.end());
    if (!phi0NewtonModel(par0, doFreeze, grad, H, f0)) return;
    f0 += penPhi0(p.data());
    phi0NewtonPenalty(par0, grad, H);
    vec step;
    if (!grad.is_finite() || !H.is_finite() || !std::isfinite(f0)) return;
    if (_saemPhi0NewtonCheck) {
      _saemPhi0NewtonCheck = false;
      phi0NewtonCheck(par0, grad);
    }
    if (!newtonRidgeSolveSaem(H, grad, step)) return;
    phi0NewtonLineSearch(par0, lo, hi, step, f0, p, xmin);
  }

  // Projected step-halving: accept the first step that lowers the objective.
  void phi0NewtonLineSearch(const Rcpp::NumericVector &par0, const Rcpp::NumericVector &lo,
                            const Rcpp::NumericVector &hi, const vec &step, double f0,
                            std::vector<double> &p, Rcpp::NumericVector &xmin) {
    const int nF = (int)gPhi0FreeIx.size();
    newtonBacktrack(1.0, 2.0, nonMuThetaMaxEval, [&](double t) {
      for (int fi = 0; fi < nF; ++fi) {
        const int c = gPhi0FreeIx[(size_t)fi];
        p[c] = std::min(std::max(par0[c] + t * step(fi), lo[c]), hi[c]);
      }
      _saemPhi0NewtonEvalN++;
      if (!(phi0Objective(p.data()) < f0)) return false;
      for (int c = 0; c < nphi0; c++) xmin[c] = p[c];
      _saemPhi0NewtonN++;
      return true;
    });
  }

  void refinePhi0Lik() {
    if (nphi0 <= 0) return;
    // A user-FIXED phi0 theta must not be touched here.  Once this refinement
    // owns phi0 the stochastic update that restores MCOV0(fixedIx0) is skipped
    // (skipStochPhi0), so anything this function writes to a fixed entry is
    // never put back and the theta drifts off its ini value.  fixedIx0 indexes
    // phi0 columns (refinePhi0Lik only handles the intercept-only phi0 case).
    std::vector<bool> phi0Fix((size_t)nphi0, false);
    for (unsigned int j = 0; j < fixedIx0.n_elem; ++j) {
      if (fixedIx0(j) < (unsigned int)nphi0) phi0Fix[(size_t)fixedIx0(j)] = true;
    }
    // a shared-eta mixture component theta follows its eta's recentering
    // (mixShiftRecenter); re-optimizing it here pulls the components together
    for (unsigned int o = 0; o < mixOwn0.n_elem; ++o) {
      if (mixOwn0(o) < (unsigned int)nphi0) phi0Fix[(size_t)mixOwn0(o)] = true;
    }
    gPhi0FreeIx.clear();
    for (int c = 0; c < nphi0; ++c) {
      if (!phi0Fix[(size_t)c]) gPhi0FreeIx.push_back(c);
    }
    if (gPhi0FreeIx.empty()) return;
    // Snapshot the fixed MCOV0 entries: the closing least-squares update rewrites
    // all of MCOV0 from mprior_phi0, which redistributes a fixed theta's value
    // across the design even when its coordinate never moved.
    vec mcov0Fixed;
    if (fixedIx0.n_elem > 0) mcov0Fixed = vec(MCOV0(jcov0(fixedIx0)));
    // Decide whether to freeze the ODE during the phi0 optimization.  General-
    // likelihood phi0 params (a likelihood SD) never enter the ODE.  For a
    // normal model under nonMuTheta="regress", phi0 thetas that drive the ODE
    // (ka, V, ...) need a LIVE re-solve each evaluation, but phi0 params that
    // touch only the residual/likelihood (not f) should be frozen -- solve once,
    // recompute only the objective, exactly like npag's ELS residual step.  The
    // f-sensitivity is detected once (perturb each phi0, see if f moves).
    _saemFreezeOde = false;
    { mat _tmp = user_fn(phiM, evt, optM); (void)_tmp; }  // establish states
    bool doFreeze;
    if (distribution == 4) {
      // NOT unconditionally frozen: a general-likelihood model can still carry a
      // phi0 that drives the solve (an IOV magnitude theta), and freezing makes
      // the objective constant in it -- see phi0NeedsLiveSolve() and #1000.
      if (_phi0NeedsLive < 0) _phi0NeedsLive = phi0NeedsLiveSolve() ? 1 : 0;
      // a mixture alternates component solves, so no single frozen state fits
      doFreeze = (_phi0NeedsLive == 0) && nMix <= 1;
    } else if (nonMuThetaRegress) {
      if (_phi0OdeSensitive < 0) _phi0OdeSensitive = phi0AffectsOde() ? 1 : 0;
      doFreeze = (_phi0OdeSensitive == 0);
    } else {
      doFreeze = false;
    }
    _saemFreezeOde = doFreeze;
    // optimize phi0 with the BOUNDED bobyqa (boundedResidOptC), honoring the
    // ini-block bounds of the phi0 thetas.  An unbounded method (newuoa/
    // nelder-mead) could push a phi0 like a likelihood SD into an invalid region.
    gPhi0Self = this;
    Rcpp::NumericVector par0(nphi0), lo(nphi0), hi(nphi0);
    // Normal-model phi0 thetas (nonMuTheta="regress") drive the ODE, so the
    // observation objective has huge NaN plateaus far from the current value;
    // an unbounded bobyqa span breaks there.  Constrain each step to a LOCAL
    // trust region around the current value (intersected with any ini bounds)
    // so the SA iteration refines it gradually, like a clamped regression step.
    // localTrust also selects the optimizer; trustBounds only clamps the step.
    bool localTrust = (distribution != 4) && nonMuThetaRegress;
    // A general-likelihood phi0 that drives the solve (an IOV magnitude) gets the
    // same absolute trust region: its ini bounds are typically (0, Inf), and an
    // unbounded span over an ODE-driven objective is what let it run away (#1000).
    // A general-likelihood phi0 the solve never sees keeps the original wide bounds.
    bool trustBounds = localTrust || (distribution == 4 && _phi0NeedsLive == 1);
    for (int c = 0; c < nphi0; c++) {
      par0[c] = mprior_phi0(0, c);
      double userLo = ((int)phi0Lower.n_elem == nphi0) ? phi0Lower(c) : R_NegInf;
      double userHi = ((int)phi0Upper.n_elem == nphi0) ? phi0Upper(c) : R_PosInf;
      if (trustBounds) {
        // ABSOLUTE trust radius (not relative to par0): a relative radius lets a
        // param that starts to drift grow its own step and run away.
        double trust = 0.75;
        double tl = par0[c] - trust, th = par0[c] + trust;
        lo[c] = std::isfinite(userLo) ? std::max(userLo, tl) : tl;
        hi[c] = std::isfinite(userHi) ? std::min(userHi, th) : th;
      } else {
        lo[c] = userLo;
        hi[c] = userHi;
      }
    }
    Rcpp::NumericVector xmin(nphi0);
    // SA covariance phase (covMethod="sa"): gainSa is frozen at 0 there, so
    // the closing update below is mprior_phi0 <- cur + 0*(xmin[c] - cur), i.e. cur, for
    // any finite xmin -- the entire result of this optimization is discarded.  Take
    // xmin == par0 == cur, which reproduces that write exactly, and skip the optimizer
    // along with the ODE re-solve it spends on every objective evaluation.  The MCOV0
    // back-solve and the fixed-entry restore below still run, so every value this
    // function writes is unchanged.
    bool phi0GainFrozen = (gainSa == 0.0);
    if (phi0GainFrozen) {
      for (int c = 0; c < nphi0; c++) xmin[c] = par0[c];
      _saemSkipPhi0N++;
    } else if (nonMuThetaOptType == 3 && _saemPhi0SensIx.n_elem == (unsigned int)nphi0) {
      phi0NewtonStep(par0, lo, hi, doFreeze, xmin);
    } else if (localTrust) {
      // Normal-model phi0 objective is extremely ill-conditioned (a tiny
      // proportional-error SD makes it change by orders of magnitude over a
      // small phi0 step), which breaks bobyqa's quadratic model.  Two
      // derivative-free options within the local trust bounds:
      //   nonMuThetaOpt="optimize"   -- coordinate descent with Brent (stats::optimize
      //     port); exact per coordinate but costs sweeps*nphi0*~20 objective
      //     evaluations, each a full ODE re-solve when phi0 drives the model.
      //   nonMuThetaOpt="nelderMead" -- one clamped nelder-mead over all free
      //     coordinates; a fixed, much smaller budget, and it sees the coupling
      //     between coordinates that coordinate descent cannot.
      //   nonMuThetaOpt="newuoa"     -- the same, with newuoa's quadratic model
      //     built from those evaluations instead of a simplex.
      // Both spend at most nonMuThetaMaxEval objective evaluations (enforced by
      // gPhi0RefObj) and both are clamped into the trust region.
      gPhi0Self = this;
      gPhi0Work.set_size(nphi0);
      for (int c = 0; c < nphi0; c++) gPhi0Work[c] = par0[c];
      int nFree = (int)gPhi0FreeIx.size();
      if (nonMuThetaOptType == 1 || (nonMuThetaOptType == 2 && nFree > 1)) {
        gPhi0Lo.set_size(nphi0);
        gPhi0Hi.set_size(nphi0);
        for (int c = 0; c < nphi0; c++) { gPhi0Lo(c) = lo[c]; gPhi0Hi(c) = hi[c]; }
        gPhi0RefBest.set_size(nFree);
        gPhi0RefEvalN = 0;
        gPhi0RefBestF = 0.0;
        // the budget is per free coordinate (Monolix: 20 x number of parameters)
        gPhi0RefEvalMax = nonMuThetaMaxEval * nFree;
        if (nonMuThetaOptType == 1) {
          std::vector<double> st((size_t)nFree), stp((size_t)nFree), xm((size_t)nFree);
          for (int fi = 0; fi < nFree; fi++) {
            int c = gPhi0FreeIx[(size_t)fi];
            st[(size_t)fi] = par0[c];
            xm[(size_t)fi] = par0[c];
            double span = hi[c] - lo[c];
            stp[(size_t)fi] = (R_finite(span) && span > 0.0) ? 0.1*span : 0.1;
          }
          int iconv, it, nfcall, iprint = 0;
          double ynewlo;
          // itmax is deliberately generous; gPhi0RefObj owns the real budget
          nelder_fn_abs(gPhi0NmFn, nFree, st.data(), stp.data(), 100*nFree,
                        nonMuThetaTol, 1.0, 2.0, 0.5,
                    &iconv, &it, &nfcall, &ynewlo, xm.data(), &iprint);
        } else {
          // newuoa's first model takes npt = 2n+1 evaluations; the budget is
          // at least 20n in total (saemQuadEvalMin)
          int npt = 2*nFree + 1;
          gPhi0RefEvalMax = std::max(gPhi0RefEvalMax, saemQuadEvalMin(nFree));
          std::vector<double> parFree((size_t)nFree);
          double rhobeg = R_PosInf;
          for (int fi = 0; fi < nFree; fi++) {
            int c = gPhi0FreeIx[(size_t)fi];
            parFree[(size_t)fi] = par0[c];
            double span = hi[c] - lo[c];
            if (R_finite(span) && span > 0.0 && 0.2*span < rhobeg) rhobeg = 0.2*span;
          }
          if (!R_finite(rhobeg) || rhobeg <= 0.0) rhobeg = 0.2;
          // the result is ignored: gPhi0RefObj tracks the best point it saw
          newuoaC(nFree, parFree.data(), [](const double *p) { return gPhi0RefObj(p); },
                  rhobeg, nonMuThetaTol, gPhi0RefEvalMax, npt);
        }
        for (int fi = 0; fi < nFree; fi++) {
          gPhi0Work[gPhi0FreeIx[(size_t)fi]] = gPhi0RefBest(fi);
        }
      } else {
        for (int sweep = 0; sweep < nonMuThetaSweeps; sweep++) {
          for (int c = 0; c < nphi0; c++) {
            if (phi0Fix[(size_t)c]) continue;
            if (!(hi[c] > lo[c])) continue;
            gPhi0Coord = c;
            gPhi0Work[c] = boundedMin1D(gPhi0Obj1D, gPhi0Work[c], lo[c], hi[c], nonMuThetaTol);
          }
        }
      }
      for (int c = 0; c < nphi0; c++) xmin[c] = gPhi0Work[c];
    } else {
      // Optimize only the free coordinates: gPhi0Obj expands them back into
      // gPhi0Full, which holds the FIXED coordinates at their ini values.
      gPhi0Full.set_size(nphi0);
      for (int c = 0; c < nphi0; c++) gPhi0Full[c] = par0[c];
      int nFree = (int)gPhi0FreeIx.size();
      std::vector<double> parFree((size_t)nFree), loFree((size_t)nFree), hiFree((size_t)nFree);
      for (int fi = 0; fi < nFree; fi++) {
        int c = gPhi0FreeIx[(size_t)fi];
        parFree[(size_t)fi] = par0[c];
        loFree[(size_t)fi] = lo[c];
        hiFree[(size_t)fi] = hi[c];
      }
      // bobyqa, like newuoa, needs 2n+1 points before its first step
      minqaCRes ret = boundedResidOptC(nFree, parFree.data(), loFree.data(),
                                       hiFree.data(), gPhi0Obj, 0.0,
                                       std::max(nonMuThetaMaxEval * nFree,
                                                saemQuadEvalMin(nFree)));
      for (int c = 0; c < nphi0; c++) xmin[c] = par0[c];
      for (int fi = 0; fi < nFree; fi++) xmin[gPhi0FreeIx[(size_t)fi]] = ret.x[(size_t)fi];
    }
    _saemFreezeOde = false;
    for (int c = 0; c < nphi0; c++) {
      double cur = mprior_phi0(0, c);
      mprior_phi0.col(c).fill(cur + gainSa * (xmin[c] - cur));
    }
    phi0BackSolveMCOV(mcov0Fixed);
  }

  // Back-solve MCOV0 from mprior_phi0, one phi0 column at a time
  //
  // MCOV0 is block structured by LCOV0 (each lambda row belongs to exactly
  // one phi0 column), so one least-squares against all of COV0 is rank
  // deficient whenever nphi0 > 1 and fills MCOV0 off-structure; each column
  // is solved against only its own design columns instead.
  // @param mcov0Fixed MCOV0 entries of the FIXED phi0 parameters, kept as-is
  // @return nothing; updates MCOV0
  // @noRd
  void phi0BackSolveMCOV(const vec &mcov0Fixed) {
    for (int c = 0; c < nphi0; c++) {
      uvec li = arma::find(LCOV0.col(c) == 1);
      if (li.n_elem == 0) continue;
      mat Xc = COV0.cols(li);
      vec bc;
      if (arma::solve(bc, Xc.t() * Xc, Xc.t() * mprior_phi0.col(c))) {
        for (unsigned int j = 0; j < li.n_elem; ++j) MCOV0(li(j), c) = bc(j);
      }
    }
    if (fixedIx0.n_elem > 0) MCOV0(jcov0(fixedIx0)) = mcov0Fixed;
  }

  // Phase 4 (SAEM general-likelihood theta plan): Laplace-corrected objective
  // for the phi1 (mu-referenced theta) direct optimization -- the phi1
  // sibling of phi0Objective.  No EBE mode-search: for candidate theta p
  // (nphi1 free coordinates, intercept-only -- guaranteed by _saemPhi1PoolReady/
  // .saemPhi1TargetMap, which declines any phi1 covariate), every one of the
  // nM=N*nmc chain-replicated rows is scored by solving innerHess2
  // (odeSlotHess2) at phi_i_NEW = mu_i(p) + eta_i, where
  // eta_i = phiM(i, i1) - mprior_phi1(subject, .) is that row's CURRENT,
  // UNCHANGED deviation from whatever mu was active when phiM was last
  // sampled by do_mcmc.  Reads back rx_pred_ (the log-density) and
  // rx__d2pred_i_j__ (the exact 2nd-order eta-Hessian AT THAT SUPPLIED
  // POINT, not a re-optimized mode) and scores -2*rx_pred_ + log|H|, with
  // H = -d2pred + Omega^-1 (matching calcEtaHessian's own sign convention,
  // src/inner.cpp).  Summed over every row -- no division by nmc, since this
  // only ever feeds an argmin (matching phi0Objective's own convention).  A
  // row whose solve fails or whose H is not positive-definite makes the
  // whole candidate return phi0Objective's own 1e300 sentinel.  Parallelized
  // the same way inner.cpp's own per-subject loops are.
  // One row's rx_pred_ (summed over its observations) at a supplied eta
  // vector, for the FD-fallback path -- solves odeSlotPred (no sensitivities)
  // fresh at etaVec, under a scope the caller already has open for this row.
  // Sets `bad` on solve failure.
  double phi1PredAt(int i, rx_solving_options_ind *ind, rx_solving_options *op,
                     OdeSwapScope &neqGuard, int nH2Theta,
                     const arma::vec &etaVec, bool &bad) {
    int nEta = (int)etaVec.n_elem;
    for (int k = 0; k < nEta; ++k) setIndParPtr(ind, nH2Theta + k, etaVec(k));
    setIndSolve(ind, -1);
    resetOpBadSolve(op);  // courtesy only; racy under cores>1, not relied on below
    odeSwapSolveInd(odeSlotPred, i);
    if (odeSwapIndBadSolveSlot(op, ind, odeSlotPred)) { bad = true; return 0.0; }
    iniSubjectE(i, 1, ind, op, _rx, rxPred.update_inis);
    double *lhs = neqGuard.lhs();
    double pred = 0.0;
    LhsWalk lhsWalk;
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      if (!saemWalkRecord(ind, j, lhsWalk, [&](double t) {
            odeLhs(rxPred, i, t, getOpIndSolve(op, ind, j), lhs);
          })) continue;
      pred += lhs[_saemPhi1PredOffset];
    }
    return pred;
  }

  // Solve odeSlotHess2 (the exact analytic eta-Hessian model) at eta0 for row
  // i, accumulating rx_pred_ into rowPred and the packed lower-triangular
  // d2pred into H.  Returns false (row is bad) on solve failure, matching the
  // inline `rowBad[i] = 1; continue;` this replaced.
  bool phi1AnalyticHessAt(int i, rx_solving_options_ind *ind, rx_solving_options *op,
                          OdeSwapScope &neqGuard, int nH2Theta,
                          const arma::vec &eta0, double &rowPred, arma::mat &H) {
    int nEta = (int)eta0.n_elem;
    for (int k = 0; k < nEta; ++k) setIndParPtr(ind, nH2Theta + k, eta0(k));
    setIndSolve(ind, -1);
    resetOpBadSolve(op);
    odeSwapSolveInd(odeSlotHess2, i);
    if (odeSwapIndBadSolveSlot(op, ind, odeSlotHess2)) return false;
    iniSubjectE(i, 1, ind, op, _rx, rxHess2.update_inis);
    double *lhs = neqGuard.lhs();
    LhsWalk lhsWalk;
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      if (!saemWalkRecord(ind, j, lhsWalk, [&](double t) {
            odeLhs(rxHess2, i, t, getOpIndSolve(op, ind, j), lhs);
          })) continue;
      rowPred += lhs[_saemPhi1H2PredOffset];
      int r = 0;
      for (int jc = 0; jc < nphi1; ++jc)
        for (int ic = 0; ic <= jc; ++ic) {
          H(ic, jc) += -lhs[_saemPhi1H2HessOffset + r];
          ++r;
        }
    }
    return true;
  }

  // Finite-difference eta-Hessian fallback at eta0 for row i, re-solving
  // odeSlotPred (via phi1PredAt) at small perturbations of eta0 -- the same
  // Shi(2021)-style fallback discipline calcEtaHessian uses, simplified to a
  // fixed step (see phi1Objective's own docs on fdH).  Sets `bad` on any
  // perturbed solve's failure; H accumulates in place.
  void phi1FDHessAt(int i, rx_solving_options_ind *ind, rx_solving_options *op,
                     OdeSwapScope &neqGuard, int nH2Theta, double fdH,
                     const arma::vec &eta0, double rowPred, arma::mat &H, bool &bad) {
    int nEta = (int)eta0.n_elem;
    for (int k = 0; k < nEta && !bad; ++k) {
      arma::vec ep = eta0, em = eta0;
      ep(k) += fdH; em(k) -= fdH;
      double fp = phi1PredAt(i, ind, op, neqGuard, nH2Theta, ep, bad);
      double fm = bad ? 0.0 : phi1PredAt(i, ind, op, neqGuard, nH2Theta, em, bad);
      if (!bad) H(k, k) += -(fp - 2.0 * rowPred + fm) / (fdH * fdH);
    }
    for (int jc = 1; jc < nEta && !bad; ++jc) {
      for (int ic = 0; ic < jc && !bad; ++ic) {
        arma::vec epp = eta0, epm = eta0, emp = eta0, emm = eta0;
        epp(ic) += fdH; epp(jc) += fdH;
        epm(ic) += fdH; epm(jc) -= fdH;
        emp(ic) -= fdH; emp(jc) += fdH;
        emm(ic) -= fdH; emm(jc) -= fdH;
        double fpp = phi1PredAt(i, ind, op, neqGuard, nH2Theta, epp, bad);
        double fpm = bad ? 0.0 : phi1PredAt(i, ind, op, neqGuard, nH2Theta, epm, bad);
        double fmp = bad ? 0.0 : phi1PredAt(i, ind, op, neqGuard, nH2Theta, emp, bad);
        double fmm = bad ? 0.0 : phi1PredAt(i, ind, op, neqGuard, nH2Theta, emm, bad);
        if (!bad) {
          double hij = -(fpp - fpm - fmp + fmm) / (4.0 * fdH * fdH);
          H(ic, jc) += hij;
          H(jc, ic) += hij;
        }
      }
    }
  }

  // Score row i's Laplace objective from its rowPred (log-density, already
  // accumulated by phi1AnalyticHessAt/phi1FDHessAt) and eta-Hessian H
  // (accumulated in place, not yet including the Omega prior): adds the
  // Omega^-1 (IGamma2_phi1) prior term, mirrors it into the lower triangle,
  // computes log|H|, and validates it (finite, positive-definite -- H must
  // be a valid precision matrix for -2*loglik + log|H| to be a real Laplace
  // score). Returns false (row is bad) on any failure.
  bool phi1LaplaceScore(double rowPred, arma::mat &H, double &score) {
    for (int jc = 0; jc < nphi1; ++jc)
      for (int ic = 0; ic <= jc; ++ic) {
        H(ic, jc) += IGamma2_phi1(ic, jc);
        H(jc, ic) = H(ic, jc);
      }
    double logdetH, sgnH;
    if (!arma::log_det(logdetH, sgnH, H) || !(sgnH > 0) || !R_finite(logdetH)) return false;
    score = -2.0 * rowPred + logdetH;
    return true;
  }

  double phi1Objective(double *p) {
    rx_solving_options *op = getSolvingOptions(_rx);
    int cores = getOpCores(op);
    bool doParallel = (cores > 1) && solveMethodThreadSafe(op);
    int nH2Theta = (int)_saemPhi1H2ThetaKind.n_elem;
    int nEta = (int)_saemPhi1H2EtaCol.n_elem;
    int slot = _saemPhi1UseAnalyticHess ? odeSlotHess2 : odeSlotPred;
    // A fixed relative-or-absolute step for the FD Hessian fallback -- a
    // simpler, deliberately non-adaptive alternative to calcEtaHessian's own
    // Shi(2021) stepping (src/shi21.h); see R/saemPhi1Inner.R's own docs on
    // this being a documented v1 simplification, not a load-bearing choice.
    const double fdH = 1e-4;
    std::vector<double> rowScore((size_t)nM, 0.0);
    std::vector<int> rowBad((size_t)nM, 0);
    // The event-sensitivity shape is a process global, installed/cleared only by
    // OdeSwapEsBatch, which MUST run OUTSIDE the OpenMP region below.  odeSlotHess2
    // carries its OWN shape (odeEsHess2); odeSlotPred carries none, but per
    // OdeSwapEsBatch's own contract (src/odeSwap.cpp) a "no ES" slot STILL needs a
    // batch constructed for it, so a shape left installed by some earlier solve
    // (this session's own odeSlotHess2 call, or a prior FOCEi fit's fit-wide inner
    // load) gets explicitly deactivated rather than silently reused with the wrong
    // dimensions on this solve's dosing events.  Always construct one, for `slot`.
    std::unique_ptr<OdeSwapEsBatch> phi1EsBatch(new OdeSwapEsBatch(slot));
    nmForEachSubject(_rx, nM, cores, doParallel, [&](int i) {
      int subj = i % N;
      rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
      OdeSwapScope neqGuard(slot, ind, op);
      OdeSwapCmtScope cmtGuard(slot, op, ind);
      for (int k = 0; k < nH2Theta; ++k) {
        int kind = _saemPhi1H2ThetaKind(k);
        int col = _saemPhi1H2ThetaCol(k);
        double val = (kind == 1) ? p[col] :
          ((kind == 0) ? mprior_phi0(0, col) : _saemPhi1H2ThetaFixedVal(k));
        setIndParPtr(ind, k, val);
      }
      arma::vec eta0(nEta);
      for (int k = 0; k < nEta; ++k) {
        int col = _saemPhi1H2EtaCol(k);
        eta0(k) = phiM(i, i1(col)) - mprior_phi1(subj, col);
      }
      bool bad = false;
      double rowPred = 0.0;
      arma::mat H(nphi1, nphi1, arma::fill::zeros);
      if (!_saemPhi1WantHessian) {
        // saemControl(phi1Hessian=FALSE), the default: plain -2*loglik, no
        // Hessian/Omega-prior term at all -- see the field's own docs.
        rowPred = phi1PredAt(i, ind, op, neqGuard, nH2Theta, eta0, bad);
      } else if (_saemPhi1UseAnalyticHess) {
        if (!phi1AnalyticHessAt(i, ind, op, neqGuard, nH2Theta, eta0, rowPred, H)) {
          rowBad[i] = 1; return;
        }
      } else {
        rowPred = phi1PredAt(i, ind, op, neqGuard, nH2Theta, eta0, bad);
        // restore of the row's solve/lhs state to eta0 is unnecessary --
        // calcEtaHessian's own FD fallback leaves the last perturbation's
        // solve behind too (its caller re-solves before any further read),
        // but SAEM's OWN model (odeSlotSaem) is what user_function reads
        // next, an independent peer/solve buffer.
        if (!bad) phi1FDHessAt(i, ind, op, neqGuard, nH2Theta, fdH, eta0, rowPred, H, bad);
      }
      if (bad) { rowBad[i] = 1; return; }
      if (!_saemPhi1WantHessian) {
        if (!R_finite(rowPred)) { rowBad[i] = 1; return; }
        rowScore[i] = -2.0 * rowPred;
        return;
      }
      if (!phi1LaplaceScore(rowPred, H, rowScore[i])) { rowBad[i] = 1; return; }
    });
    double total = 0.0;
    for (int i = 0; i < nM; ++i) {
      if (rowBad[i]) return 1e300;
      total += rowScore[i];
    }
    if (!std::isfinite(total)) return 1e300;
    return total + penPhi1(p);
  }

  // Population likelihood penalty (-2LL scale, summed over the chains like
  // phi1Objective) with the intercept-only phi1 thetas at candidate values p.
  double penPhi1(const double *p) {
    if (_penMap.empty() || nlmixrPenNPop() == 0 || nphi1 == 0) return 0.0;
    std::vector<double> th(_penTheta);
    PenThetaMean acc(th.size());
    const arma::uword nr = MCOV1.n_rows;
    for (int c = 0; c < nphi1; ++c) {
      for (arma::uword k = 0; k < jcov1.n_elem; ++k) {
        if (jcov1(k) != (arma::uword)c * nr) continue;
        acc.add(_penMap[(size_t)ilambda1(k)], p[c]);
      }
    }
    acc.apply(th);
    std::vector<double> om;
    int ne = penOmega(om);
    return (double)nmc * nlmixrPenPopAll((int)th.size(), th.data(), ne, penOmPtr(om, ne), N, NULL, NULL);
  }

  // Phase 4: bobyqa-driven refinement of phi1's mu (mirrors refinePhi0Lik's
  // own .boundedResidOpt/minqa::bobyqa wiring exactly -- see the user's own
  // direction that the optimizer is bobyqa and the objective evaluation is
  // pure C++, no R calls). Intercept-only (no phi1 covariate, guaranteed by
  // _saemPhi1PoolReady): each free phi1 column's current mu (mprior_phi1(0,c),
  // identical across all N subjects) seeds bobyqa, unbounded (the Laplace
  // objective is well-behaved -- no ini() bounds apply to a mu-ref theta the
  // way phi0Lower/phi0Upper do to fixed-effect-only ones). The result is
  // damped by the SA step gainSa exactly like refinePhi0Lik's own
  // mprior_phi0 update, and MCOV1 is back-solved so next iteration's
  // mprior_phi1=COV1*MCOV1 reproduces it -- the row-level phiM/eta values
  // do_mcmc already holds are left completely untouched.
  // Back-solve MCOV1's per-column covariate loadings against mprior_phi1,
  // restricted to each phi1 column's own LCOV1 design columns -- mirrors
  // phi0Objective's own MCOV0 back-solve (src/saem.cpp) for the identical
  // rank-deficiency reason: a single least-squares against all of COV1 is
  // rank deficient whenever nphi1 > 1 with no phi1 covariate (every column
  // of COV1 is then the same intercept column).
  void phi1BackSolveMCOV() {
    for (int c = 0; c < nphi1; ++c) {
      uvec li = arma::find(LCOV1.col(c) == 1);
      if (li.n_elem == 0) continue;
      mat Xc = COV1.cols(li);
      vec bc;
      mat XtX = Xc.t() * Xc;
      vec Xty = Xc.t() * mprior_phi1.col(c);
      if (arma::solve(bc, XtX, Xty)) {
        if (lambda1Bound(bc, XtX, Xty, li, uvec(), true)) {
          mprior_phi1.col(c) = Xc * bc;
        }
        for (unsigned int j = 0; j < li.n_elem; ++j) MCOV1(li(j), c) = bc(j);
      }
    }
  }

  bool hasLambda1Bounds() const {
    const arma::uword n = static_cast<arma::uword>(nlambda1);
    return lambda1Lower.n_elem > 0 && lambda1Lower.n_elem == n &&
      lambda1Upper.n_elem == n;
  }

  // distance of x(j) outside the bounds of Plambda1 coefficient li(j)
  double lambda1Outside(const vec &x, const uvec &li, arma::uword j) const {
    const double lo = lambda1Lower(li(j));
    const double hi = lambda1Upper(li(j));
    if (x(j) < lo) return lo - x(j);
    if (x(j) > hi) return x(j) - hi;
    return 0.0;
  }

  // move x(j) to the bound it is past; `at` is -1 lower, 1 upper, 0 free
  void lambda1ClampTo(vec &x, const uvec &li, std::vector<int> &at,
                      arma::uword j) const {
    const bool low = x(j) < lambda1Lower(li(j));
    x(j) = low ? lambda1Lower(li(j)) : lambda1Upper(li(j));
    at[j] = low ? -1 : 1;
  }

  // clamp every unheld coefficient outside its bounds; true when any moved
  bool lambda1ClampAll(vec &x, const uvec &li, const std::vector<bool> &keep,
                       std::vector<int> &at) const {
    bool clamped = false;
    for (arma::uword j = 0; j < x.n_elem; ++j) {
      if (!keep[j] && lambda1Outside(x, li, j) > 0.0) {
        lambda1ClampTo(x, li, at, j);
        clamped = true;
      }
    }
    return clamped;
  }

  // one active-set change: bind the coefficient furthest outside, or (when
  // feasible) release the bound whose multiplier has the wrong sign; false
  // when nothing changed
  bool lambda1ActiveStep(vec &x, const mat &C, const vec &rhs, const uvec &li,
                         const std::vector<bool> &keep,
                         std::vector<int> &at) const {
    const arma::uword n = x.n_elem;
    arma::uword worst = n;
    double worstD = 0.0;
    for (arma::uword j = 0; j < n; ++j) {
      if (keep[j] || at[j] != 0) continue;
      const double d = lambda1Outside(x, li, j);
      if (d > worstD) {
        worstD = d;
        worst = j;
      }
    }
    if (worst < n) {
      lambda1ClampTo(x, li, at, worst);
      return true;
    }
    const vec g = C * x - rhs;
    arma::uword rel = n;
    double relG = 0.0;
    for (arma::uword j = 0; j < n; ++j) {
      const double m = at[j] * g(j);
      if (m > relG) {
        relG = m;
        rel = j;
      }
    }
    if (rel == n) return false;
    at[rel] = 0;
    return true;
  }

  // minimize the quadratic over the free coefficients, the rest held; false
  // when the system is singular
  static bool lambda1SolveFree(vec &x, const mat &C, const vec &rhs,
                               const std::vector<bool> &keep,
                               const std::vector<int> &at) {
    std::vector<uword> fr, ac;
    for (arma::uword j = 0; j < x.n_elem; ++j) {
      if (keep[j] || at[j] != 0) {
        ac.push_back(j);
      } else {
        fr.push_back(j);
      }
    }
    if (fr.empty()) return true;
    uvec F(fr), A(ac);
    vec xf;
    if (!arma::solve(xf, C(F, F), rhs(F) - C(F, A) * x(A))) return false;
    x(F) = xf;
    return true;
  }

  // Hold the bounded Plambda1 coefficients `x` (at Plambda1 indices `li`) inside
  // their bounds.  Without `refit` each one outside is clamped; with it the
  // M-step quadratic 0.5 x'Cx - rhs'x is minimized over the box by an active
  // set, the `held` (local) entries kept where they are.  Returns true when
  // anything ends at a bound it was moved to.
  bool lambda1Bound(vec &x, const mat &C, const vec &rhs, const uvec &li,
                    const uvec &held, bool refit) {
    if (!hasLambda1Bounds()) return false;
    const arma::uword n = x.n_elem;
    std::vector<bool> keep(n, false);
    for (arma::uword j = 0; j < held.n_elem; ++j) {
      if (held(j) < n) keep[held(j)] = true;
    }
    std::vector<int> at(n, 0);
    if (!refit) return lambda1ClampAll(x, li, keep, at);
    for (arma::uword it = 0; it < 4 * n + 4; ++it) {
      if (!lambda1ActiveStep(x, C, rhs, li, keep, at)) break;
      if (!lambda1SolveFree(x, C, rhs, keep, at)) break;
    }
    const bool atBound = std::any_of(at.begin(), at.end(),
                                     [](int a) { return a != 0; });
    // a failed or exhausted search still leaves x inside the box
    const bool moved = lambda1ClampAll(x, li, keep, at);
    return atBound || moved;
  }

  static void phi1MarkIx(std::vector<bool> &mark, const uvec &ix, int n) {
    for (unsigned int j = 0; j < ix.n_elem; ++j) {
      if (ix(j) < (unsigned int)n) mark[(size_t)ix(j)] = true;
    }
  }

  // phi1 columns refinePhi1Lik may move: not fixed, and not a temporary eta's theta,
  // which keeps the sampled-mean update (see skipStochPhi1)
  void phi1SetFreeIx() {
    std::vector<bool> phi1Fix((size_t)nphi1, false);
    phi1MarkIx(phi1Fix, fixedIx1, nphi1);
    phi1MarkIx(phi1Fix, pseudoIx1, nphi1);
    gPhi1FreeIx.clear();
    for (int c = 0; c < nphi1; ++c) {
      if (!phi1Fix[(size_t)c]) gPhi1FreeIx.push_back(c);
    }
  }

  void refinePhi1Lik() {
    if (!_saemPhi1PoolReady || nphi1 <= 0) return;
    phi1SetFreeIx();
    if (gPhi1FreeIx.empty()) return;

    gPhi1Self = this;
    Rcpp::NumericVector par0(nphi1);
    for (int c = 0; c < nphi1; ++c) par0[c] = mprior_phi1(0, c);
    gPhi1Full.set_size(nphi1);
    for (int c = 0; c < nphi1; ++c) gPhi1Full[c] = par0[c];

    // Bounded local trust region around the current mu (mirrors
    // refinePhi0Lik's own localTrust clamp, src/saem.cpp) -- an UNBOUNDED
    // search lets bobyqa wander toward a point where the eta-Hessian
    // degenerates (log|H| -> -Inf reads as a spuriously low objective,
    // "rewarding" the wander), which then destabilizes the EM's own
    // Gamma2_phi1 update on the resulting garbage mprior_phi1 (measured:
    // an unbounded search on a single-eta TTE model eventually hit
    // "problem with matrix inverse" after enough burn-in iterations).
    const double trust = 0.75;
    int nFree = (int)gPhi1FreeIx.size();
    std::vector<double> parFree((size_t)nFree), loFree((size_t)nFree), hiFree((size_t)nFree);
    for (int fi = 0; fi < nFree; fi++) {
      int c = gPhi1FreeIx[(size_t)fi];
      parFree[(size_t)fi] = par0[c];
      loFree[(size_t)fi] = par0[c] - trust;
      hiFree[(size_t)fi] = par0[c] + trust;
    }
    minqaCRes ret = boundedResidOptC(nFree, parFree.data(), loFree.data(),
                                     hiFree.data(), gPhi1Obj, 0.0,
                                     std::max(phi1ThetaMaxEval, saemQuadEvalMin(nFree)));
    const std::vector<double> &rxOpt = ret.x;
    Rcpp::NumericVector xmin(nphi1);
    for (int c = 0; c < nphi1; ++c) xmin[c] = par0[c];
    for (int fi = 0; fi < nFree; ++fi) xmin[gPhi1FreeIx[(size_t)fi]] = rxOpt[fi];

    for (int c = 0; c < nphi1; ++c) {
      double cur = mprior_phi1(0, c);
      mprior_phi1.col(c).fill(cur + gainSa * (xmin[c] - cur));
    }
    phi1BackSolveMCOV();
    _saemPhi1RefineN++;
    if (_saemPhi1WantHessian && _saemPhi1UseAnalyticHess) _saemPhi1AnalyticHessN++;
  }

  void set_fn(user_funct f) {
    user_fn = f;
  }

  // Continuous-time AR(1) whitening of a residual/SD pair, in place.  e and g are
  // indexed in the original 1-chain observation order (length ntotal).  For each
  // AR endpoint obs with a previous same-subject-same-endpoint record:
  //   phi_i = cor^dt_i, eps_i = e_i - phi_i*e_{prev}, gstar_i = g_i*sqrt(1-phi_i^2).
  // The first record of each subject/endpoint (arPrev<0) is left marginal.  The
  // previous residual is the RAW (pre-whitening) residual, so snapshot e first.
  void arWhiten(vec &e, vec &g) {
    if (!hasAr) return;
    vec e0 = e;
    for (arma::uword i = 0; i < e.n_elem; ++i) {
      int b = (int)ix_endpnt(i);
      if (!arActive(b)) continue;
      arma::sword p = arPrev(i);
      if (p < 0) continue;
      double phi = std::pow(arCor(b), arDt(i));
      double om = 1.0 - phi*phi;
      if (om < 1e-8) om = 1e-8;
      e(i) = e0(i) - phi*e0((arma::uword)p);
      g(i) *= std::sqrt(om);
    }
  }

  // Per-observation Gaussian -LL contribution with the AR(1) whitening applied
  // (reduces to the independent 0.5*((yt-ft)/g)^2 + log(g) when no AR).  Also
  // writes the whitened (conditional) prediction/SD into _scratch_ftAr/_scratch_gAr
  // so a censored row on the SAME chain can be scored against the AR(1)
  // conditional distribution, not the marginal (ft, g) -- see #918.
  vec arDYFhyp(const vec &yt, const vec &ft, const vec &g) {
    vec e = yt - ft;
    vec gg = g;
    arWhiten(e, gg);
    _scratch_ftAr = yt - e;
    _scratch_gAr = gg;
    return 0.5*(e/gg)%(e/gg) + log(gg);
  }

  // Replace the normal per-observation loss in `DYFm` with the censored one
  // (#876).  doCensNormal1 speaks the FOCEi inner's language -- it takes and
  // returns a LOG-LIKELIHOOD, wants the VARIANCE, and reads the DV on the
  // TRANSFORMED scale -- while the SAEM chain carries the NEGATED
  // log-likelihood (a loss), the residual SD `g`, and the untransformed y.
  // Translating in both directions is what makes a censored row score the
  // same here as in likInner0: without it an M3/M4 row's censored term
  // arrives with its sign flipped (a log-likelihood stored back as a loss)
  // and its scale wrong (SD passed where a variance is wanted). An
  // uncensored row comes back untouched.
  inline void applyCensLoss(mat &DYFm, const uvec &indioK, const vec &censk,
                            const vec &ytk, const vec &limT, const vec &ft,
                            const vec &g) const {
    for (int j = ntotal; j--;) {
      DYFm(indioK(j)) = -doCensNormal1(censk[j], ytk[j], limT[j],
                                       -DYFm(indioK(j)), ft[j], g[j]*g[j]);
    }
  }

  // Final per-endpoint estimated AR(1) correlation (0 for non-AR endpoints).
  vec get_arCor() { return arCor; }

  // Reset the AR(1) M-step accumulators (called with the statr reset each iter).
  void arResetMstep() {
    for (int b = 0; b < nendpnt; ++b) {
      arPairR[b].clear(); arPairP[b].clear();
      arPairDt[b].clear(); arPairW[b].clear();
      arFirstSSR[b] = 0.0; arNobs[b] = 0;
    }
  }

  // AR(1) correlation M-step for endpoint b: grid-search the profiled negative
  // log-likelihood g(cor) = n*log(WSSR(cor)) + sum w*log(1-phi^2) over cor in
  // [0, ~1), then take a stochastic-approximation step toward the maximizer.
  // WSSR(cor) = firstSSR + sum w*eps(cor)^2/(1-phi^2), eps = r_i - cor^dt*r_prev.
  void arUpdateCor(int b) {
    const double double_xmin = 1.0e-200;
    size_t np = arPairR[b].size();
    if (np == 0 || arNobs[b] == 0) return;
    double best = std::numeric_limits<double>::infinity();
    double corHat = arCor(b);
    for (int gi = 0; gi <= 99; ++gi) {
      double c = gi*0.0099;
      double wssr = arFirstSSR[b];
      double logdet = 0.0;
      for (size_t j = 0; j < np; ++j) {
        double phi = std::pow(c, arPairDt[b][j]);
        double om = 1.0 - phi*phi; if (om < 1e-8) om = 1e-8;
        double eps = arPairR[b][j] - phi*arPairP[b][j];
        wssr += arPairW[b][j]*eps*eps/om;
        logdet += arPairW[b][j]*std::log(om);
      }
      if (wssr < double_xmin) wssr = double_xmin;
      double g = arNobs[b]*std::log(wssr) + logdet;
      if (g < best) { best = g; corHat = c; }
    }
    arCor(b) = arCor(b) + gainSa*(corHat - arCor(b));
    if (arCor(b) < 0.0) arCor(b) = 0.0;
    if (arCor(b) > 0.999) arCor(b) = 0.999;
  }

  // One endpoint's residual SSR contribution for one MCMC chain / mixture
  // component (weightCol into mixWeights).  Independent path = original sum of
  // standardized r^2.  AR path accumulates the whitened SSR (eps^2/(1-phi^2))
  // and stores the (r, r_prev, dt, w) pairs + first-obs SSR for arUpdateCor.
  // With propZero="focei" a prop()-only row whose prediction is 0 has variance 1
  // whatever bres is, so it is left out of the SSR and its weight added to zeroW
  // (the M-step divides by the remaining count).
  double arResk(int b, const vec &f_cur, const vec &y_cur, int weightCol, double &zeroW) {
    const double double_xmin = 1.0e-200, xmax = 1e300;
    double resk = 0.0;
    if (arActive(b)) {
      for (int i = 0; i < (int)y_cur.size(); i++) {
        int idx_orig = ix_sorting(y_offset(b) + i);
        double ft = _powerD(f_cur[i], lambda(b), yj(b), low(b), hi(b));
        double r_ji = y_cur[i] - ft;
        if (res_mod(b) == rmProp) {
          double fci = f_cur[i];
          if (saemPropZeroRow(propT(b), ft, fci)) {
            _arRorig(idx_orig) = NA_REAL; // breaks the AR chain like a first record
            continue;
          }
          double fa = handleF(propT(b), ft, fci, true, true);
          if (fa <= double_xmin) fa = 1.0;
          r_ji /= fa;
        }
        r_ji /= resWAt(idx_orig);
        _arRorig(idx_orig) = r_ji;
      }
      for (int i = 0; i < (int)y_cur.size(); i++) {
        int idx_orig = ix_sorting(y_offset(b) + i);
        int i_subj = obs_subject(idx_orig);
        double w = (weightCol < 0) ? 1.0 : mixWeights(i_subj, weightCol);
        double r_ji = _arRorig(idx_orig);
        if (ISNAN(r_ji)) {
          zeroW += w;
          continue;
        }
        arma::sword p = arPrev(idx_orig);
        double contrib;
        if (p < 0 || ISNAN(_arRorig((arma::uword)p))) {
          contrib = r_ji*r_ji;
          arFirstSSR[b] += w*contrib;
        } else {
          double phi = std::pow(arCor(b), arDt(idx_orig));
          double om = 1.0 - phi*phi; if (om < 1e-8) om = 1e-8;
          double rp = _arRorig((arma::uword)p);
          double eps = r_ji - phi*rp;
          contrib = eps*eps/om;
          arPairR[b].push_back(r_ji); arPairP[b].push_back(rp);
          arPairDt[b].push_back(arDt(idx_orig)); arPairW[b].push_back(w);
        }
        arNobs[b] += 1;
        if (contrib > xmax) contrib = xmax;
        else if (contrib < double_xmin) contrib = double_xmin;
        resk += w * contrib;
        if (weightCol >= 0 && _mixSsr.n_elem > 0) _mixSsr(i_subj, weightCol, b) += contrib;
      }
    } else {
      for (int i = 0; i < (int)y_cur.size(); i++) {
        int idx_orig = ix_sorting(y_offset(b) + i);
        int i_subj = obs_subject(idx_orig);
        double ft = _powerD(f_cur[i], lambda(b), yj(b), low(b), hi(b));
        double r_ji = y_cur[i] - ft;
        if (res_mod(b) == rmProp) {
          double fci = f_cur[i];
          if (saemPropZeroRow(propT(b), ft, fci)) {
            zeroW += (weightCol < 0) ? 1.0 : mixWeights(i_subj, weightCol);
            continue;
          }
          double fa = handleF(propT(b), ft, fci, true, true);
          if (fa <= double_xmin) fa = 1.0;
          r_ji /= fa;
        }
        r_ji /= resWAt(idx_orig);
        double r_ji_sq = r_ji * r_ji;
        if (r_ji_sq > xmax) r_ji_sq = xmax;
        else if (r_ji_sq < double_xmin) r_ji_sq = double_xmin;
        double w = (weightCol < 0) ? 1.0 : mixWeights(i_subj, weightCol);
        resk += w * r_ji_sq;
        if (weightCol >= 0 && _mixSsr.n_elem > 0) _mixSsr(i_subj, weightCol, b) += r_ji_sq;
      }
    }
    return resk;
  }

  // Data augmentation for the M-step residual SSR (see #916): return a copy of
  // this chain/endpoint's transformed observation vector with every censored
  // (M3/M4) row replaced by a draw from the truncated normal implied by this
  // chain's prediction (simCensDv()), so arResk()/the direct SSR see a value
  // consistent with the censoring instead of the recorded LOQ/limit.
  // cens_cur/limit_cur are RAW (untransformed), same length/order as y_cur/
  // f_cur (chain-sliced, ix_sorting-applied, endpoint span).
  //
  // y_cur is on whatever scale the caller's hasFixedObsTransform branch put
  // it on (ysTrans, i.e. already transformed, when the TBS transform is
  // fixed; the raw ys when it is estimated -- see arResk()'s own read of
  // y_cur a few lines below every call site).  simCensDv() itself works
  // entirely on the TRANSFORMED scale (that is what f/sd/the truncation
  // bounds are in), so both the limDv fed to it and the value it returns are
  // converted between that scale and y_cur's ambient one via _powerD()/
  // _powerDi() -- a no-op when hasFixedObsTransform is true.  This keeps a
  // censored row's simulated replacement on the SAME scale as its
  // uncensored neighbors in the returned vector; it does not touch the
  // separate, pre-existing mismatch between y_cur and f_cur that arResk()
  // itself has for EVERY row (censored or not) when the transform is
  // estimated, which traces to #914 (the saem lambda member never actually
  // updates from its initial value) and is out of scope here.
  vec augmentCensY(int b, const vec &f_cur, const vec &y_cur,
                    const vec &cens_cur, const vec &limit_cur,
                    int kiter, int k, int mixIdx) {
    if (!arma::any(cens_cur != 0.0)) return y_cur;
    vec y_aug = y_cur;
    // one seed per observation: this chain's rows, endpoint b's span
    const uint64_t seedOff = _seedLayout.cens(kiter, mixIdx < 0 ? 0 : mixIdx, k) +
      (uint64_t)y_offset(b);
    const double double_xmin = 1.0e-200, xmax = 1e300;
    for (unsigned int i = 0; i < y_aug.n_elem; i++) {
      if (cens_cur[i] == 0.0) continue;
      double fci = f_cur[i];
      double ft = _powerD(fci, lambda(b), yj(b), low(b), hi(b));
      double ftT = handleF(propT(b), ft, fci, false, true);
      double sd = (ares(b) + bres(b) * std::fabs(ftT)) * resWAt(ix_sorting(y_offset(b) + i));
      sd = saemFoceiSd(sd);
      if (sd == 0.0) sd = 1.0;
      else if (sd < double_xmin) sd = double_xmin;
      else if (sd > xmax) sd = xmax;
      double limT = _powerD(limit_cur[i], lambda(b), yj(b), low(b), hi(b));
      double limDvT = hasFixedObsTransform ? y_cur[i] :
        _powerD(y_cur[i], lambda(b), yj(b), low(b), hi(b));
      nmSeqSeedSet(saemSeed, seedOff, i);
      double simT = simCensDv(cens_cur[i], limDvT, limT, ft, sd);
      y_aug[i] = hasFixedObsTransform ? simT :
        _powerDi(simT, lambda(b), yj(b), low(b), hi(b));
    }
    setRxThreadId(-1);
    return y_aug;
  }

  // Fill this chain's per-endpoint residual log-sigma2 score/Hessian entries
  // from resy(b,k) (endpoint b's residual SSR for MCMC chain k).  Only a pure
  // additive endpoint (res_mod==rmAdd) has a valid single-parameter
  // log-sigma2 score; every other endpoint's slot is held at exactly 0 (see
  // the nb_param comment in inits()).  d1_logsigma2 must already be sized
  // nResidEp; d2logk is nb_param x nb_param.
  void fillResidLogSigma2(int k, const mat &resy, vec &d1_logsigma2, mat &d2logk) {
    int resBase = nlambda + nphi1;
    for (int b = 0; b < nendpnt; b++) {
      int idx = residEpIdx[b];
      if (idx < 0) continue;
      int col = resBase + idx;
      if (res_mod(b) == rmAdd) {
        double nb = (double)(y_offset(b + 1) - y_offset(b));
        d1_logsigma2[idx] = 0.5 * resy(b, k) / sigma2[b] - 0.5 * nb;
        d2logk(col, col) = -0.5 * resy(b, k) / sigma2[b];
      } else {
        d1_logsigma2[idx] = 0.0;
        d2logk(col, col) = 0.0;
      }
    }
  }

  mat get_resMat() {
    mat m(nendpnt,4);
    m.col(0) = ares;
    m.col(1) = bres;
    m.col(2) = cres;
    m.col(3) = lres;
    return m;
  }

  mat get_trans() {
    mat m(nendpnt, 4);
    m.col(0) = lambda;
    m.col(1) = conv_to<vec>::from(yj); // convert uvec to double mat
    m.col(2) = low;
    m.col(3) = hi;
    return m;
  }

  mat get_mprior_phi() {
    mat m = mpost_phi;
    m.cols(i1) = mprior_phi1;
    return m;
  }

  mat get_mpost_phi() {
    return mpost_phi;
  }

  NumericVector get_phiM() {
    return phiMHist;
  }

  mat get_Plambda() {
    return Plambda;
  }

  mat get_Gamma2_phi1() {
    return Gamma2_phi1;
  }

  mat get_Gamma2_phi1Report() {
    if (Gamma2_phi1Report.n_elem == Gamma2_phi1.n_elem) return Gamma2_phi1Report;
    return Gamma2_phi1;
  }

  int get_HaMixP() { return nMixP; }
  int get_mixFimDrawsN() { return _mixFimDrawsN; }

  mat get_Ha() {
    return Ha;
  }

  vec get_sig2() {
    return vcsig2;                                       //FIXME: regression due to multiple endpnts?
  }

  List get_resInfo() {
    vec sig2(bres.size());
    std::copy(sigma2, sigma2+bres.size(), &sig2[0]);
    // the vectors go in as themselves: create() wraps each into its protected
    // result (the scan in test-gc-protect.R keeps wrap() out of create())
    return List::create(_["sigma2"]  = sig2,
			_["ares"]    = ares,
			_["bres"]    = bres,
			_["cres"]    = cres,
			_["lres"]    = lres,
			_["res_mod"] = res_mod);
  }

  mat get_mcmcAccTrace()    { return mcmcAccTrace; }
  double get_accept1B()     { return massAccD > 0 ? massAccN / massAccD : NA_REAL; }
  mat get_mcmcAccColTrace() { return mcmcAccColTrace; }
  mat get_mcmcStuckTrace()  { return mcmcStuckTrace; }
  mat get_phiSdTrace()      { return phiSdTrace; }
  mat get_phiAcfTrace()     { return phiAcfTrace; }

  mat get_par_hist() {
    return par_hist;
  }

  List get_burnInfo() {
    LogicalVector trending(burnTrending.begin(), burnTrending.end());
    return List::create(_["nBurn"] = nBurnUsed, _["nBurnPlan"] = nPhase1,
                        _["trending"] = trending);
  }

  double get_saCovTime() { return saCovTime; }
  List get_saCovStop() {
    if (!saCovStopOn) return List::create();
    return List::create(_["iter"] = saCovStopIter > 0 ? saCovStopIter : NA_INTEGER,
                        _["nSaCov"] = nSaCov,
                        _["drift"] = saemAutoStopVec(_saCovStop.drift),
                        _["mcse"] = saemAutoStopVec(_saCovStop.mcse),
                        _["tol"] = saemAutoStopVec(_saCovStop.tol));
  }

  List get_autoStop() {
    if (!autoStopOn) return List::create();
    return List::create(_["iter"] = autoStopIter > 0 ? autoStopIter : NA_INTEGER,
                        _["niter"] = niter,
                        _["drift"] = saemAutoStopVec(_autoStop.drift),
                        _["mcse"] = saemAutoStopVec(_autoStop.mcse),
                        _["tol"] = saemAutoStopVec(_autoStop.tol));
  }

  IntegerVector get_ueRevisitInfo() {
    return IntegerVector::create(_["ran"] = ueRevisitRan,
                                 _["unfroze"] = ueRevisitUnfroze,
                                 _["froze"] = ueRevisitFroze);
  }
  // 0-based phi columns of the shared-eta component thetas (#1296)
  uvec get_mixOwnPhi() {
    return i0(mixOwn0);
  }

  mat get_HaSa() {
    return HaSa;
  }

  vec get_mixProb() {
    return mixProb;
  }

  mat get_mixWeights() {
    return mixWeights;
  }

  mat get_eta() {
    mat eta = mpost_phi.cols(i1);
    eta -= mprior_phi1;
    mat ue = current_saem_state->_saemUE.rows(0, eta.n_rows - 1);
    ue = ue.cols(i1);
    eta = eta % ue;
    return eta;
  }

  mat get_etaUe() {
    mat ue = current_saem_state->_saemUE.rows(0, N - 1);
    return ue.cols(i1);
  }

  // Conditional-mode EBEs (saemControl(ebe="mode")), the Monolix "EBEs" task:
  // per subject, minimize the data -loglik plus the Omega prior over the
  // informative phi1 columns, starting from the SAEM conditional mean.
  mat etaMode;
  ivec etaModeConv;   // 0 ok, 1 maxfun, 2 not improved, 3 no free eta, -1 failed
  int ebeMode = 0;
  int ebeMaxEval = 200;
  double ebeTol = 1e-6;

  // Conditional-mode etas from computeEtaMode()
  // @return N x nphi1 matrix; the SAEM eta where no mode was taken
  // @noRd
  mat get_etaMode() { return etaMode; }

  // Per-subject convergence of computeEtaMode()
  // @return codes: 0 ok, 1 maxfun, 2 not improved, 3 no free eta, -1 failed
  // @noRd
  ivec get_etaModeConv() { return etaModeConv; }

  // Append one observation's prediction, censoring flag and limit
  // @param ind the subject's solving options
  // @param kk the observation's record index
  // @param cur prediction (NaN is stored as 1e99)
  // @param f predictions (appended)
  // @param cens censoring flags (appended)
  // @param lim censoring limits (appended)
  // @return nothing
  // @noRd
  void modeRowPush(rx_solving_options_ind *ind, int kk, double cur,
                   std::vector<double> &f, std::vector<double> &cens,
                   std::vector<double> &lim) {
    f.push_back(std::isnan(cur) ? 1.0e99 : cur);
    cens.push_back(hasRxCens(_rx) ? getIndCens(ind, kk) : 0.0);
    lim.push_back(hasRxLimit(_rx) ? getIndLimit(ind, kk) : R_NegInf);
  }

  // Pooled general-likelihood path of modeRowPred()
  //
  // Solves row i through the odeSwap pred slot (with its neq and compartment
  // guards spanning the reads) and reads the likelihood column.
  // @param i subject (chain-0 row)
  // @param phi full phi row
  // @param op solving options
  // @param ind the subject's solving options
  // @param f predictions (output)
  // @param cens censoring flags (output)
  // @param lim censoring limits (output)
  // @return false on a failed solve
  // @noRd
  bool modeRowPredPool(int i, const vec &phi, rx_solving_options *op,
                       rx_solving_options_ind *ind, std::vector<double> &f,
                       std::vector<double> &cens, std::vector<double> &lim) {
    int nH2Theta = (int)_saemPhi1H2ThetaKind.n_elem;
    int nEta = (int)_saemPhi1H2EtaCol.n_elem;
    for (int k = 0; k < nH2Theta; ++k) {
      int kind = _saemPhi1H2ThetaKind(k);
      int col = _saemPhi1H2ThetaCol(k);
      double val = (kind == 1) ? phi(_saemPhi1I1(col)) :
        ((kind == 0) ? phi(_saemPhi1I0(col)) : _saemPhi1H2ThetaFixedVal(k));
      setIndParPtr(ind, k, val);
    }
    for (int k = 0; k < nEta; ++k) setIndParPtr(ind, nH2Theta + k, 0.0);
    OdeSwapScope neqGuard(odeSlotPred, ind, op);
    OdeSwapCmtScope cmtGuard(odeSlotPred, op, ind);
    setIndSolve(ind, -1);
    odeSwapSolveInd(odeSlotPred, i);
    if (odeSwapIndBadSolveSlot(op, ind, odeSlotPred)) return false;
    iniSubjectE(i, 1, ind, op, _rx, rxPred.update_inis);
    double *lhs = neqGuard.lhs();
    LhsWalk lhsWalk;
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      if (!saemWalkRecord(ind, j, lhsWalk, [&](double t) {
            odeLhs(rxPred, i, t, getOpIndSolve(op, ind, j), lhs);
          })) continue;
      int kk = getIndIx(ind, j);
      // FOCEi's log-density leaves out the transform's log-Jacobian, as in
      // saemReadRowsPooled()
      double cur = lhs[_saemPhi1PredOffset] +
        _powerL(getIndDv(ind, kk), getIndLambda(ind), getIndLambdaYj(ind),
                getIndLogitLow(ind), getIndLogitHi(ind));
      modeRowPush(ind, kk, cur, f, cens, lim);
    }
    return true;
  }

  // Solve row i with the SAEM ODE retry rules
  //
  // A non-finite solve is retried with a relaxed tolerance factor, up to
  // `maxOdeRecalc` times, as the SAEM solve does.
  // @param i subject (chain-0 row)
  // @param op solving options
  // @param ind the subject's solving options
  // @return false if the solve stays bad
  // @noRd
  bool modeRowSolveInd(int i, rx_solving_options *op, rx_solving_options_ind *ind) {
    int neq = getOpNeq(op);
    double tol0 = getIndTolFactor(ind);
    bool bad = false;
    for (int r = 0; ; ++r) {
      setIndSolve(ind, -1);
      odeSwapUseCacheFns(&rxInner, ind);
      ind_solve(_rx, (unsigned int)i, rxInner.dydt_liblsoda, rxInner.dydt_lsoda_dum,
                rxInner.jdum_lsoda, rxInner.dydt, rxInner.update_inis,
                rxInner.global_jt);
      bad = false;
      if (neq > 0) {
        double *sol = getIndSolve(ind);
        int ns = neq * getIndNallTimes(ind);
        for (int q = 0; q < ns; ++q) {
          if (!std::isfinite(sol[q])) { bad = true; break; }
        }
      }
      if (!bad || r >= current_saem_state->_saemMaxOdeRecalc) break;
      setIndTolFactor(ind, getIndTolFactor(ind) * current_saem_state->_saemOdeRecalcFactor);
    }
    if (!current_saem_state->_saemIndTolRelax) setIndTolFactor(ind, tol0);
    return !bad;
  }

  // Observation predictions of chain-0 row i at a full phi row
  //
  // Solves only this subject, so subjects can run in parallel.
  // @param i subject (chain-0 row)
  // @param phi full phi row
  // @param doParam which model parameters phi fills (non-pooled path)
  // @param mixest mixture component to use, or 0
  // @param f predictions (output)
  // @param cens censoring flags (output)
  // @param lim censoring limits (output)
  // @return false on a failed solve
  // @noRd
  bool modeRowPred(int i, const vec &phi, const std::vector<int> &doParam,
                   int mixest, std::vector<double> &f, std::vector<double> &cens,
                   std::vector<double> &lim) {
    rx_solving_options *op = getSolvingOptions(_rx);
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
    if (mixest > 0) setIndMixest(ind, mixest);
    f.clear(); cens.clear(); lim.clear();
    if (_saemPhi1PoolActive) return modeRowPredPool(i, phi, op, ind, f, cens, lim);
    int k = 0;
    for (size_t j = 0; j < doParam.size(); ++j) {
      if (doParam[j] == 1) setIndParPtr(ind, (int)j, phi(k++));
    }
    if (!modeRowSolveInd(i, op, ind)) return false;
    iniSubjectE(i, 1, ind, op, _rx, saem_inis);
    double *lhs = getIndLhs(ind);
    LhsWalk lhsWalk;
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      if (!saemWalkRecord(ind, j, lhsWalk, [&](double t) {
            saem_lhs(i, t, getOpIndSolve(op, ind, j), lhs);
          })) continue;
      int kk = getIndIx(ind, j);
      double ll = saemGenLikCens(lhs, hasRxCens(_rx) ? getIndCens(ind, kk) : 0.0,
                                 hasRxLimit(_rx) ? getIndLimit(ind, kk) : R_NegInf,
                                 lhs[_saemPredIx]);
      modeRowPush(ind, kk, ll, f, cens, lim);
    }
    return true;
  }

  // Residual sd of observation j, as do_mcmc computes it
  // @param j observation index
  // @param fq untransformed prediction
  // @param ft transformed prediction (output)
  // @return the residual sd, clamped to [1e-200, 1e300]
  // @noRd
  double modeObsSd(int j, double fq, double &ft) {
    const double double_xmin = 1.0e-200, xmax = 1e300;
    int cur = ix_endpnt(j);
    ft = _powerD(fq, lambda(cur), yj(cur), low(cur), hi(cur));
    double fa = std::fabs(handleF(propT(cur), ft, fq, false, true));
    double fac = (veccres[j] == 1.0) ? fa : std::pow(fa, veccres[j]);
    double gq = (vecaddProp[j] == 1) ? vecares[j] + vecbres[j]*fac :
      std::sqrt(vecares[j]*vecares[j] + vecbres[j]*vecbres[j]*fac*fac);
    gq = saemFoceiSd(gq);
    if (gq == 0.0) gq = 1.0;
    return std::min(std::max(gq, double_xmin), xmax);
  }

  // AR(1) conditioning of observation j on the subject's previous observation
  // @param s index of the subject's first observation
  // @param j observation index
  // @param e0 the subject's unconditioned residuals (from s)
  // @param e residual (updated)
  // @param gg residual sd (updated)
  // @return nothing
  // @noRd
  void modeObsAr(int s, int j, const std::vector<double> &e0, double &e, double &gg) {
    int cur = ix_endpnt(j);
    if (!hasAr || !arActive(cur)) return;
    arma::sword p = arPrev(j);
    if (p < s || p >= j) return;
    double phiAr = std::pow(arCor(cur), arDt(j));
    double om = std::max(1.0 - phiAr*phiAr, 1e-8);
    e = e0[j - s] - phiAr*e0[p - s];
    gg *= std::sqrt(om);
  }

  // Normal-family observation loss of modeRowLoss()
  //
  // Covers transforms, add/prop/combined residuals, AR(1) and M3/M4
  // censoring.
  // @param s index of the subject's first observation
  // @param f predictions
  // @param cens censoring flags
  // @param lim censoring limits
  // @param yt transformed observations
  // @return the -log-likelihood
  // @noRd
  double modeRowLossNormal(int s, const std::vector<double> &f,
                           const std::vector<double> &cens,
                           const std::vector<double> &lim, const vec &yt) {
    int n = (int)f.size();
    std::vector<double> e0(n), g(n);
    for (int q = 0; q < n; ++q) {
      double ft;
      g[q] = modeObsSd(s + q, f[q], ft);
      e0[q] = yt(s + q) - ft;
    }
    double sum = 0.0;
    for (int q = 0; q < n; ++q) {
      int j = s + q;
      int cur = ix_endpnt(j);
      double e = e0[q], gg = g[q];
      modeObsAr(s, j, e0, e, gg);
      double loss = 0.5*(e/gg)*(e/gg) + std::log(gg);
      if (cens[q] != 0.0 || R_FINITE(lim[q])) {
        double limT = _powerD(lim[q], lambda(cur), yj(cur), low(cur), hi(cur));
        loss = -doCensNormal1(cens[q], yt(j), limT, -loss, yt(j) - e, gg*gg);
      }
      sum += loss;
    }
    return sum;
  }

  // A subject's observation loss (the do_mcmc per-observation term)
  // @param s index of the subject's first observation
  // @param f predictions
  // @param cens censoring flags
  // @param lim censoring limits
  // @param yt transformed observations
  // @return the -log-likelihood
  // @noRd
  double modeRowLoss(int s, const std::vector<double> &f,
                     const std::vector<double> &cens, const std::vector<double> &lim,
                     const vec &yt) {
    int n = (int)f.size();
    double sum = 0.0;
    switch (distribution) {
    case 1:
      return modeRowLossNormal(s, f, cens, lim, yt);
    case 2:
      for (int q = 0; q < n; ++q) sum += -y(s + q)*std::log(f[q]) + f[q];
      break;
    case 3:
      for (int q = 0; q < n; ++q)
        sum += -y(s + q)*std::log(f[q]) - (1 - y(s + q))*std::log(1 - f[q]);
      break;
    case 4:
      for (int q = 0; q < n; ++q) {
        double fq = f[q];
        if (fq >= 1.0e99) fq = _saemGenLikBadSolvePenalty;
        if (fq > _saemGenLikCeiling) fq = _saemGenLikCeiling;
        sum += -fq;
      }
      break;
    }
    return sum;
  }

  // Residual SD multiplier of observation i (original order)
  double resWAt(arma::uword i) const {
    return hasResW ? resW(i) : 1.0;
  }

  // Per-observation residual SD parameters, including any known weight
  void setVecRes() {
    vecares = ares(ix_endpnt);
    vecbres = bres(ix_endpnt);
    if (hasResW) {
      vecares %= resW;
      vecbres %= resW;
    }
  }

  // Observation-level residual state at the final estimates
  // @return the transformed observations
  // @noRd
  vec modeResidSetup() {
    setVecRes();
    veccres = cres(ix_endpnt);
    vec yt = y;
    if (distribution != 1) return yt;
    if (hasFixedObsTransform) return yTrans;
    for (int j = 0; j < ntotal; ++j) {
      int cur = ix_endpnt(j);
      yt(j) = _powerD(y(j), lambda(cur), yj(cur), low(cur), hi(cur));
    }
    return yt;
  }

  // Free phi1 columns of subject i's mode search
  //
  // Uninformative etas keep their SAEM value; temporary etas (which stand in
  // for a theta) are held by modeSubject() at their mean.
  // @param i subject
  // @param ue uninformative-eta mask
  // @param sd Omega sd of each phi1 column
  // @return the free phi1 column indices
  // @noRd
  std::vector<int> modeFreeCols(int i, const mat &ue, const vec &sd) {
    std::vector<int> freeC;
    for (int c = 0; c < nphi1; ++c) {
      bool pseudo = any(pseudoIx1 == (uword)c);
      if (!pseudo && ue(i, i1(c)) != 0.0 && sd(c) > 0.0) freeC.push_back(c);
    }
    return freeC;
  }

  // Minimize a mode objective over standardized coordinates from 0
  //
  // NEWUOA for nf >= 2, min1D() for nf == 1.
  // @param nf number of free coordinates
  // @param obj objective (tracks its own best point)
  // @return the optimizer's convergence code
  // @noRd
  int modeMinimize(int nf, const minqaCFn &obj) {
    std::vector<double> z0(nf, 0.0);
    if (nf == 1) {
      min1D([&](double z) { return obj(&z); }, 0.0, ebeTol);
      return 0;
    }
    return newuoaC(nf, z0.data(), obj, 0.5, ebeTol, ebeMaxEval, 2*nf + 1).convergence;
  }

  // Conditional mode of one subject over its free phi1 columns
  //
  // Starts from the SAEM conditional mean; keeps it when the search does
  // not improve on it.
  // @param i subject
  // @param yt transformed observations
  // @param IG inverse of Omega over the realIx columns
  // @param realIx phi1 columns in the prior: reported etas with nonzero variance
  // @param sd Omega sd of each phi1 column
  // @param ue uninformative-eta mask
  // @param doParam which model parameters phi fills
  // @param mixest mixture component to use, or 0
  // @param pseudoMean mean SAEM eta of each phi1 column; a temporary eta is
  //   held there, the value its fold moves into the reported theta
  // @return nothing; fills row i of etaMode and etaModeConv
  // @noRd
  void modeSubject(int i, const vec &yt, const mat &IG, const uvec &realIx,
                   const vec &sd, const mat &ue, const std::vector<int> &doParam,
                   int mixest, const rowvec &pseudoMean) {
    std::vector<int> freeC = modeFreeCols(i, ue, sd);
    int nf = (int)freeC.size();
    if (nf == 0) return;
    vec start = mpost_phi.row(i).t();
    if (nphi0 > 0) start.elem(i0) = mprior_phi0.row(i).t();
    rowvec mu1 = mprior_phi1.row(i);
    for (unsigned int k = 0; k < pseudoIx1.n_elem; ++k) {
      int c = (int)pseudoIx1(k);
      if (c < nphi1) start(i1(c)) = mu1(c) + pseudoMean(c);
    }
    int s = ix_idM(i, 0);
    std::vector<double> f, cens, lim;
    double fBest = R_PosInf;
    std::vector<double> zBest(nf, 0.0);
    auto obj = [&](const double *z) -> double {
      vec phi = start;
      for (int k = 0; k < nf; ++k) phi(i1(freeC[k])) += z[k]*sd(freeC[k]);
      double v = 1.0e300;
      if (modeRowPred(i, phi, doParam, mixest, f, cens, lim)) {
        // the reported model has no temporary etas: its prior is the
        // marginal Omega of the other etas
        vec phi1 = phi.elem(i1);
        rowvec d = phi1.elem(realIx).t() - mu1.cols(realIx);
        v = modeRowLoss(s, f, cens, lim, yt) + 0.5*as_scalar(d*IG*d.t());
        if (nlmixrPenNSubject() > 0) {
          vec e1 = phi1 - mu1.t();
          v -= penSubjLL(i, e1.memptr(), (int)e1.n_elem, (int)(ix_idM(i, 1) - ix_idM(i, 0) + 1));
        }
        if (!std::isfinite(v)) v = 1.0e300;
      }
      if (v < fBest) {
        fBest = v;
        std::copy(z, z + nf, zBest.begin());
      }
      return v;
    };
    std::vector<double> z0(nf, 0.0);
    double f0 = obj(z0.data());
    int conv = modeMinimize(nf, obj);
    if (conv < 0 || !(fBest < f0)) {
      etaModeConv(i) = (conv < 0) ? -1 : 2;
      return;
    }
    for (int k = 0; k < nf; ++k) {
      int c = freeC[k];
      etaMode(i, c) = start(i1(c)) + zBest[k]*sd(c) - mu1(c);
    }
    etaModeConv(i) = conv;
  }

  // phi1 columns in the mode prior: reported etas with nonzero variance
  //
  // A collapsed (zero-variance) eta is held, not free (modeFreeCols), so it
  // only adds a constant to the prior; leave it out or Greal is singular (#1270).
  // @param G reported Omega
  // @return the prior's phi1 columns
  // @noRd
  uvec modePriorCols(const mat &G) {
    std::vector<uword> realC;
    for (int c = 0; c < nphi1; ++c) {
      if (!any(pseudoIx1 == (uword)c) && G(c, c) > 0.0) realC.push_back((uword)c);
    }
    return uvec(realC);
  }

  // Conditional mode (EBE) of every subject at the final estimates
  //
  // Runs after the last SAEM iteration, in parallel over subjects, when
  // `ebe="mode"`.
  // @return nothing; fills etaMode and etaModeConv
  // @noRd
  // Pseudo-eta columns are held at their mean across subjects
  rowvec modePseudoCenter() {
    rowvec pseudoMean = mean(etaMode, 0);
    for (unsigned int k = 0; k < pseudoIx1.n_elem; ++k) {
      if ((int)pseudoIx1(k) < nphi1) etaMode.col(pseudoIx1(k)).fill(pseudoMean(pseudoIx1(k)));
    }
    return pseudoMean;
  }

  // native paramUpdate positions; empty when the pooled phi1 map owns them
  std::vector<int> modeDoParam() {
    std::vector<int> doParam;
    if (!_saemPhi1PoolActive) {
      IntegerVector pu = optM["paramUpdate"];
      doParam.assign(pu.begin(), pu.end());
    }
    return doParam;
  }

  // 1-based most likely mixture component per subject (0 = no mixture)
  ivec modeMixComp() {
    ivec mixComp(N, fill::zeros);
    if (nMix > 1 && mixWeights.n_rows == (unsigned int)N) {
      for (int i = 0; i < N; ++i) mixComp(i) = (int)mixWeights.row(i).index_max() + 1;
    }
    return mixComp;
  }

  void computeEtaMode() {
    etaMode = get_eta();
    etaModeConv.set_size(N);
    etaModeConv.fill(3);
    if (!ebeMode || nphi1 == 0) return;
    rowvec pseudoMean = modePseudoCenter();
    rx_solving_options *op = getSolvingOptions(_rx);
    vec yt = modeResidSetup();
    // the reported Omega (before the variance floor), as the fit's model has
    mat G = get_Gamma2_phi1Report();
    uvec realIx = modePriorCols(G);
    mat Greal = G.submat(realIx, realIx);
    mat IG = Greal.n_elem == 0 ? Greal : invSympdNearPd(Greal, "Gamma2_phi1 (Omega)");
    vec sd = sqrt(G.diag());
    std::vector<int> doParam = modeDoParam();
    ivec mixComp = modeMixComp();
    mat ue = current_saem_state->_saemUE;
    int cores = getOpCores(op);
    bool doParallel = (cores > 1) && solveMethodThreadSafe(op);
    std::unique_ptr<OdeSwapEsBatch> predEsBatch;
    if (_saemPhi1PoolActive) predEsBatch.reset(new OdeSwapEsBatch(odeSlotPred));
#ifdef _OPENMP
#pragma omp parallel for num_threads(cores) schedule(dynamic) if(doParallel)
#endif
    for (int i = 0; i < N; ++i) {
#ifdef _OPENMP
      if (doParallel) setRxThreadId(omp_get_thread_num());
#endif
      try {
        modeSubject(i, yt, IG, realIx, sd, ue, doParam, mixComp(i), pseudoMean);
      } catch (...) {
        etaModeConv(i) = -1;
      }
    }
    setRxThreadId(-1);
  }

  // per-component posterior etas (same mask as get_eta()); empty without a mixture
  List get_etaMix() {
    List ret(mpost_phi_mix.n_elem);
    if (mpost_phi_mix.n_elem == 0) return ret;
    mat ue = current_saem_state->_saemUE.rows(0, N - 1);
    ue = ue.cols(i1);
    for (unsigned int j = 0; j < mpost_phi_mix.n_elem; j++) {
      mat eta = mpost_phi_mix(j).cols(i1);
      eta -= mprior_phi1;
      ret[j] = wrap(eta % ue);
    }
    return ret;
  }

  // each component's posterior mean phi; msaem's comes from its one trajectory,
  // each draw weighted by its responsibilities
  List get_mpostPhiMix() {
    if (mixSampleMethod == 1) return mpostMsaemMeans();
    const bool own = phiM_mix.n_elem == mpost_phi_mix.n_elem;
    List ret(own ? mpost_phi_mix.n_elem : 0);
    for (int j = 0; j < ret.size(); j++) ret[j] = wrap(mpost_phi_mix(j));
    return ret;
  }

  // msaem: component j's mean, E[gamma_j phi] / E[gamma_j]; a subject with no
  // weight on j keeps its blended mean
  mat mpostMsaemMean(int j) {
    mat m = mpost_phi;
    const vec den = mpostMsaemDen.col(j);
    const uvec ok = find(den > 0.0);
    mat num = mpostMsaemNum(j).rows(ok);
    num.each_col() /= den.elem(ok);
    m.rows(ok) = num;
    m.cols(i0) = mpost_phi.cols(i0);
    return m;
  }

  // msaem's component means, with the averaged responsibilities as "w"
  List mpostMsaemMeans() {
    const bool have = mpostMsaemNum.n_elem > 0 && accu(mpostMsaemDen) > 0.0;
    List ret(have ? mpostMsaemNum.n_elem : 0);
    for (int j = 0; j < ret.size(); j++) ret[j] = wrap(mpostMsaemMean(j));
    if (have) ret.attr("w") = wrap(mpostMsaemDen);
    return ret;
  }

  // msaem: average E[gamma_j phi] and E[gamma_j] over the chains' draws, gamma
  // being each row's responsibilities (mixPostWRow)
  void mpostMsaemAccum(const cube &phiC) {
    for (int j = 0; j < nMix; j++) {
      mat num(N, nphi, fill::zeros);
      vec den(N, fill::zeros);
      for (int k = 0; k < nmc; k++) {
        const vec g = mixPostWRow.col(j).subvec(k * N, (k + 1) * N - 1);
        num += phiC.slice(k).each_col() % g;
        den += g;
      }
      mpostMsaemNum(j) += gainAvg * (num / nmc - mpostMsaemNum(j));
      mpostMsaemDen.col(j) += gainAvg * (den / nmc - mpostMsaemDen.col(j));
    }
  }

  void inits(List x) {
    _saemItmax = as<int>(x["itmax"]);
    _saemTol = as<double>(x["tol"]);
    _saemType = as<int>(x["type"]);
    _saemLambdaR = fabs(as<double>(x["lambdaRange"]));
    _saemPowR = fabs(as<double>(x["powRange"]));
    current_saem_state->_saemIncreaseTol=0;
    current_saem_state->_saemIncreasedTol2=0;
    current_saem_state->_saemMaxOdeRecalc = abs(as<int>(x["maxOdeRecalc"]));
    current_saem_state->_saemOdeRecalcFactor = fabs(as<double>(x["odeRecalcFactor"]));
    current_saem_state->_saemIndTolRelax = as<bool>(x["indTolRelax"]);
    current_saem_state->_saemBaseTolFactor = 1.0;
    current_saem_state->_saemBurnTolSolveN = 0;
    burnTolFactor = x.containsElementNamed("burnTolFactor") ? as<double>(x["burnTolFactor"]) : 1.0;
    current_saem_state->_saemUE = as<mat>(x["ue"]);

    nmc = as<int>(x["nmc"]);
    nu = as<uvec>(x["nu"]);
    nuMass = x.containsElementNamed("nu1B") ? as<int>(x["nu1B"]) : 0;
    nuFirst = x.containsElementNamed("nuFirst") ? std::max(1, as<int>(x["nuFirst"])) : 20;
    massStart = x.containsElementNamed("nb1B") ? as<int>(x["nb1B"]) : 10;
    massKappa = x.containsElementNamed("kappa1B") ? as<double>(x["kappa1B"]) : 1.0;
    niter = as<int>(x["niter"]);
    saemSeed = x.containsElementNamed("seed") ? as<int>(x["seed"]) : 99;
    nb_correl = as<int>(x["nb_correl"]);
    nb_fixOmega = as<int>(x["nb_fixOmega"]);
    nb_fixResid = as<int>(x["nb_fixResid"]);
    resValue = as<vec>(x["resValue"]);
    resFixed = as<uvec>(x["resFixed"]);
    // the residuals par_hist records: the estimated ones, unless the config names
    // them (the "sa" recompute at another fit's estimates holds every residual
    // through resFixed and keeps the fit's own list, see .saemHoldCfg())
    if (x.containsElementNamed("resKeep")) {
      resKeep = as<uvec>(x["resKeep"]);
    } else {
      resKeep = find(resFixed==0);
    }
    niter_phi0 = as<int>(x["niter_phi0"]);
    coef_phi0 = as<double>(x["coef_phi0"]);
    // ini-block bounds of the phi0 thetas (i0 column order) for the bounded
    // general-likelihood phi0 optimization.
    if (x.containsElementNamed("phi0Lower")) {
      phi0Lower = as<vec>(x["phi0Lower"]);
      phi0Upper = as<vec>(x["phi0Upper"]);
    }
    nb_sa = as<int>(x["nb_sa"]);
    // Phase-1 (SA/burn) iteration count for the print's SA/EM row tag; -1
    // (missing, e.g. a saved cfg from an older version) disables the tag.
    nPhase1 = x.containsElementNamed("nPhase1") ? as<int>(x["nPhase1"]) : -1;
    // nBurn="auto" (#1401): the burn-in may end before nPhase1 once no tracked
    // parameter still trends; the schedule then jumps to the EM phase
    nBurnAuto = x.containsElementNamed("nBurnAuto") ? as<int>(x["nBurnAuto"]) : 0;
    if (nBurnAuto != 0 && nPhase1 > 0) {
      nBurnMin = as<int>(x["nBurnMin"]);
      burnWindow = as<int>(x["nBurnWindow"]);
      burnBatch = as<int>(x["nBurnBatch"]);
      burnTcrit = R::qt(0.975, (double)(burnBatch - 2), 1, 0);
    } else {
      nBurnAuto = 0;
    }
    nBurnUsed = nPhase1;
    // uninformative-eta revisit (absent in a cfg saved by an older version -> off)
    ueRevisitIter = x.containsElementNamed("ueRevisitIter") ? as<int>(x["ueRevisitIter"]) : -1;
    if (x.containsElementNamed("ueRevisitCols")) ueRevisitCols = as<uvec>(x["ueRevisitCols"]);
    if (x.containsElementNamed("ueDelta")) ueDelta = as<vec>(x["ueDelta"]);
    if (x.containsElementNamed("ueTol")) ueTol = as<double>(x["ueTol"]);
    coef_sa = as<double>(x["coef_sa"]);
    rmcmc = as<double>(x["rmcmc"]);
    rwOmega = as<int>(x["rwOmega"]);
    // SA (stochastic-approximation) covariance phase: after the niter estimation
    // iterations, run nSaCov extra iterations with the gain frozen at zero so the
    // parameters stay at the converged estimate (theta_hat).  Only the MCMC E-step
    // resimulates phi ~ p(phi|y,theta_hat); the per-iteration Louis observed-information
    // integrand (DDa) is Monte-Carlo averaged into HaSa, giving a converged Fisher
    // information decoupled from the cooling schedule (cf. Monolix "stochastic
    // approximation" standard errors; Kuhn & Lavielle 2005).  nSaCov==0 is a no-op.
    nSaCov = x.containsElementNamed("nSaCov") ? as<int>(x["nSaCov"]) : 0;
    nmcEst = nmc;
    nmcCov = x.containsElementNamed("nmcCov") ? as<int>(x["nmcCov"]) : 0;
    _setupOpt = as<List>(x["opt"]);
    _setupEvt = x["evt"];
    emStepExp = x.containsElementNamed("emStepExp") ? as<double>(x["emStepExp"]) : 1.0;
    autoStopOn = x.containsElementNamed("autoStop") && as<int>(x["autoStop"]) != 0;
    saCovStopOn = nSaCov > 0 && x.containsElementNamed("saCovAutoStop") &&
      as<int>(x["saCovAutoStop"]) != 0;
    if (autoStopOn || saCovStopOn) {
      autoStopWindow = as<int>(x["stopWindow"]);
      autoStopConsec = as<int>(x["stopConsecutive"]);
      autoStopRtol = as<double>(x["stopRtol"]);
      autoStopAtol = as<double>(x["stopAtol"]);
    }
    // opt-in early stop of the EM phase once par_hist plateaus (#1395)
    plateauStop = x.containsElementNamed("plateauStop") ? as<int>(x["plateauStop"]) : 0;
    plateauWindow = x.containsElementNamed("plateauWindow") ? as<int>(x["plateauWindow"]) : 50;
    plateauTol = x.containsElementNamed("plateauTol") ? as<double>(x["plateauTol"]) : 1e-3;
    plateauMinFrac = x.containsElementNamed("plateauMinFrac") ? as<double>(x["plateauMinFrac"]) : 0.5;
    plateauIter = -1;
    // poll saemControl(stopFile=, maxTime=) once per iteration (#1507, #1514)
    stopFilePoll = x.containsElementNamed("stopFile") ? as<int>(x["stopFile"]) : 0;
    stopIter = -1;
    minv = as<vec>(x["minv"]);

    N = as<int>(x["N"]);
    ntotal = as<int>(x["ntotal"]);
    mlen = as<int>(x["mlen"]);
    y  = as<vec>(x["y"]);
    evt  = as<mat>(x["evt"]);
    phiM = as<mat>(x["phiM"]);
    indio = as<uvec>(x["indio"]);
    nM = N*nmc;

    nMix = x.containsElementNamed("nMix") ? as<int>(x["nMix"]) : 1;
    if (nMix > 1) {
      mixProb = as<vec>(x["mixProb"]);
      mixProbInit = mixProb;
      mixWeights.zeros(N, nMix);
      priorWeights.zeros(N, nMix);
      mixProbMethod = x.containsElementNamed("mixProbMethod") ? as<int>(x["mixProbMethod"]) : 0;
      mixProbStepExp = x.containsElementNamed("mixProbStepExp") ? as<double>(x["mixProbStepExp"]) : -1.0;
      mixProbPriorN = x.containsElementNamed("mixProbPriorN") ? as<double>(x["mixProbPriorN"]) : 0.0;
      mixSampleMethod = x.containsElementNamed("mixSampleMethod") ? as<int>(x["mixSampleMethod"]) : 0;
    } else {
      mixProb.clear();
    }

    // mixtures keep per-component chains and a tiled mixest: no chain switch
    nmcEm = x.containsElementNamed("nmcEm") ? as<int>(x["nmcEm"]) : nmc;
    if (nmcEm < 1 || nmcEm > nmc || nMix > 1 || nPhase1 < 0) nmcEm = nmc;
    nmcHist = (nmcEm < nmc && nPhase1 < niter) ? nmcEm : nmc;

    opt = as<List>(x["opt"]);                                      //CHECKME
    optM = as<List>(x["optM"]);                                    //CHECKME

    pc1 = as<uvec>(x["pc1"]);
    covstruct1 = as<mat>(x["covstruct1"]);
    Mcovariables = as<mat>(x["Mcovariables"]);

    nphi1 = as<int>(x["nphi1"]);
    i1 = as<uvec>(x["i1"]);
    Gamma2_phi1 = as<mat>(x["Gamma2_phi1"]);
    Gamma2_phi1Init = Gamma2_phi1;
    // reported until the first M-step replaces it (a run with no estimation iteration)
    Gamma2_phi1Report = Gamma2_phi1;
    Gamma2_phi1fixedIxIn = as<umat>(x["Gamma2_phi1fixedIx"]);
    Gamma2_phi1fixedIx = find(Gamma2_phi1fixedIxIn);
    Gamma2_phi1fixed = as<int>(x["Gamma2_phi1fixed"]);
    if (Gamma2_phi1fixed==1) {
      Gamma2_phi1fixedValues = as<mat>(x["Gamma2_phi1fixedValues"]);
    }
    mprior_phi1 = as<mat>(x["mprior_phi1"]);
    COV1 = as<mat>(x["COV1"]);
    LCOV1 = as<mat>(x["LCOV1"]);
    COV21 = as<mat>(x["COV21"]);
    MCOV1 = as<mat>(x["MCOV1"]);
    jcov1 = as<uvec>(x["jcov1"]);
    ind_cov1 = as<uvec>(x["ind_cov1"]);
    statphi11 = as<mat>(x["statphi11"]);
    statphi12 = as<mat>(x["statphi12"]);
    omegaShareSubpop = x.containsElementNamed("omegaShareSubpop") ? as<uvec>(x["omegaShareSubpop"]) : uvec();
    mixShiftComp = x.containsElementNamed("mixShiftComp") ? as<ivec>(x["mixShiftComp"]) : ivec();
    mixShiftEta = x.containsElementNamed("mixShiftEta") ? as<ivec>(x["mixShiftEta"]) : ivec();
    omegaPool = x.containsElementNamed("omegaPool") ? as<uvec>(x["omegaPool"]) : uvec();
    omegaPoolMean = x.containsElementNamed("omegaPoolMean") ? as<int>(x["omegaPoolMean"]) : 0;
    _buildLambdaCol1 = true;
    statphi11_mix.set_size(std::max(nMix, 1));
    statphi12d_mix.set_size(std::max(nMix, 1));
    for (int _j = 0; _j < std::max(nMix, 1); _j++) {
      statphi11_mix(_j) = statphi11;
      statphi12d_mix(_j) = statphi11 % statphi11;
    }

    nphi0 = as<int>(x["nphi0"]);
    if (nphi0>0) {
      i0 = as<uvec>(x["i0"]);
      Gamma2_phi0 = as<mat>(x["Gamma2_phi0"]);
      // C_i mu_{k+1} = mprior_phi0
      mprior_phi0 = as<mat>(x["mprior_phi0"]);
      COV0 = as<mat>(x["COV0"]);
      LCOV0 = as<mat>(x["LCOV0"]);
      COV20 = as<mat>(x["COV20"]);
      MCOV0 = as<mat>(x["MCOV0"]);
      jcov0 = as<uvec>(x["jcov0"]);
      ind_cov0 = as<uvec>(x["ind_cov0"]);
      statphi01 = as<mat>(x["statphi01"]);
      statphi02 = as<mat>(x["statphi02"]);
    }
    fixedIx0 = as<uvec>(x["fixed.i0"]);
    holdIx0 = x.containsElementNamed("hold.i0") ? as<uvec>(x["hold.i0"]) : uvec();
    {
      std::vector<uword> fr;
      for (int c = 0; c < nphi0; ++c) {
        if (!any(holdIx0 == (uword)c)) fr.push_back((uword)c);
      }
      free0 = uvec(fr);
    }
    if (nphi0 > 0) holdGamma2_phi0 = Gamma2_phi0.diag();
    fixedIx1 = as<uvec>(x["fixed.i1"]);
    pseudoIx1 = as<uvec>(x["pseudo.i1"]);
    if (x.containsElementNamed("lambda1Lower") && x.containsElementNamed("lambda1Upper")) {
      lambda1Lower = as<vec>(x["lambda1Lower"]);
      lambda1Upper = as<vec>(x["lambda1Upper"]);
    }

    nlambda1 = as<int>(x["nlambda1"]);
    nlambda0 = as<int>(x["nlambda0"]);
    nlambda = nlambda1 + nlambda0;
    nphi = nphi1+nphi0;
    Plambda.zeros(nlambda);
    ilambda1 = as<uvec>(x["ilambda1"]);
    ilambda0 = as<uvec>(x["ilambda0"]);
    // the starting estimates until the first M-step replaces them; a run with no
    // estimation iteration (the "sa" recompute of a SAEM fit) reports these
    Plambda.elem(ilambda1) = MCOV1.elem(jcov1);
    if (nphi0 > 0) Plambda.elem(ilambda0) = MCOV0.elem(jcov0);
    _penMap.clear();
    _penTheta.clear();
    _penEtaOrd.clear();
    if (x.containsElementNamed("penEtaOrd")) {
      IntegerVector eo = as<IntegerVector>(x["penEtaOrd"]);
      _penEtaOrd.assign(eo.begin(), eo.end());
    }
    _penOmOrd.clear(); _penOmOff.clear(); _penOmKind.clear();
    if (x.containsElementNamed("penOmOrd") && x.containsElementNamed("penOmOff") &&
        x.containsElementNamed("penOmKind")) {
      IntegerVector oo = as<IntegerVector>(x["penOmOrd"]), of = as<IntegerVector>(x["penOmOff"]),
        ok = as<IntegerVector>(x["penOmKind"]);
      if (oo.size() == of.size() && oo.size() == ok.size()) {
        _penOmOrd.assign(oo.begin(), oo.end());
        _penOmOff.assign(of.begin(), of.end());
        _penOmKind.assign(ok.begin(), ok.end());
      }
    }
    if (x.containsElementNamed("penMap") && x.containsElementNamed("penTheta0")) {
      IntegerVector pm = as<IntegerVector>(x["penMap"]);
      NumericVector pt = as<NumericVector>(x["penTheta0"]);
      if (pm.size() == nlambda) {
        _penMap.assign(pm.begin(), pm.end());
        _penTheta.assign(pt.begin(), pt.end());
        penSyncTheta();
      }
    }
    if (x.containsElementNamed("penResMap")) {
      IntegerVector rm = as<IntegerVector>(x["penResMap"]);
      _penResMap.assign(rm.begin(), rm.end());
    }

    DYF = zeros<mat>(mlen, nM);
    phi.set_size(N, nphi, nmc);

    //FIXME
    nendpnt=as<int>(x["nendpnt"]);
    distribution=as<int>(x["distribution"]);
    // One FIM residual slot per endpoint that carries a residual parameter --
    // none when the whole model is a general log-likelihood (distribution==4;
    // "any LL endpoint" forces the WHOLE model to distribution==4, so no
    // endpoint has a real residual in that case).  Sizing to nendpnt (not
    // nres, the total residual PARAMETER count) is deliberate: the analytic
    // Louis FIM only ever tracks a single log-sigma2 score/Hessian per
    // endpoint, valid only for a pure additive residual (res_mod==rmAdd);
    // any other endpoint's slot exists (so nb_param has a fixed layout) but
    // its d1_logsigma2/d2logk entries are held at exactly 0 in every
    // iteration, so its row/col of Ha/HaSa stays exactly 0 and
    // .saemFimToCov (R/saem.R) can drop it and fall back to the linFim
    // splice for that endpoint's residual SE.
    nResidEp = (distribution == 4) ? 0 : nendpnt;
    for (int b = 0; b < MAXENDPNT; ++b) residEpIdx[b] = -1;
    for (int b = 0; b < nResidEp; ++b) residEpIdx[b] = b;
    // a mixture's free probabilities take the last nMixP slots (#2286)
    nMixP = nMix > 1 ? nMix - 1 : 0;
    nb_param = nphi1 + nlambda + nResidEp + nMixP;
    ix_sorting=as<uvec>(x["ix_sorting"]);
    ys = y(ix_sorting);    //ys: obs sorted by endpnt
    y_offset=as<uvec>(x["y_offset"]);
    res_mod = as<uvec>(x["res.mod"]);
    ares = as<vec>(x["ares"]);
    bres = as<vec>(x["bres"]);
    cres = as<vec>(x["cres"]);
    lres = as<vec>(x["lres"]);
    yj = as<uvec>(x["yj"]);
    propT=as<uvec>(x["propT"]);
    // lambda mirrors lres (the M-step's working boxCox/yeoJohnson estimate);
    // seed it from lres, not x["lambda"] (which the R side always ships as 1),
    // and keep it synced wherever lres is updated below (#914).
    lambda = lres;
    low = as<vec>(x["low"]);
    hi = as<vec>(x["hi"]);

    ix_endpnt=as<uvec>(x["ix_endpnt"]);
    ix_idM=as<umat>(x["ix_idM"]);
    res_offset=as<uvec>(x["res_offset"]);
    addProp=as<uvec>(x["addProp"]);
    _saemPropZero = x.containsElementNamed("propZero") ? as<int>(x["propZero"]) : 0;
    arCor=as<vec>(x["arCor"]);
    arActive=as<uvec>(x["arActive"]);
    arPrev=as<arma::ivec>(x["arPrev"]);
    arDt=as<vec>(x["arDt"]);
    hasAr = (int)accu(arActive);
    hasFixedObsTransform = true;
    for (unsigned int b = 0; b < res_mod.n_elem; ++b) {
      if (res_mod[b] >= rmAddLam && res_mod[b] <= rmAddPowLam) {
        hasFixedObsTransform = false;
        break;
      }
    }
    if (hasFixedObsTransform) {
      // Compute yTrans for N subjects only (not repeated nmc times)
      yTrans = y;
      for (unsigned int i = 0; i < yTrans.n_elem; ++i) {
        int cur = ix_endpnt(i);
        yTrans[i] = _powerD(y[i], lambda(cur), yj(cur), low(cur), hi(cur));
      }
      ysTrans = ys;
      for (int b = 0; b < nendpnt; ++b) {
        for (unsigned int i = y_offset(b); i < y_offset(b + 1); ++i) {
          ysTrans[i] = _powerD(ys[i], lambda(b), yj(b), low(b), hi(b));
        }
      }
    }
    nres = res_offset.max();
    vcsig2.set_size(nres);
    // the leading additive/proportional entries of each endpoint are scales,
    // tested on the log scale by the nBurn="auto" trend test
    resLogScale = zeros<uvec>(nres);
    for (int b = 0; b < nendpnt; ++b) {
      int m = (int)res_mod(b);
      int nLog = (m == rmAddProp || m == rmAddPow || m == rmAddPropLam || m == rmAddPowLam) ? 2 : 1;
      for (int k = 0; k < nLog && res_offset(b) + k < (unsigned int)nres; ++k) resLogScale(res_offset(b) + k) = 1;
    }
    hasResW = x.containsElementNamed("resW");
    if (hasResW) {
      resW = as<vec>(x["resW"]);
      if ((int)resW.n_elem != ntotal) Rcpp::stop("'resW' must have one value per observation");
    }
    setVecRes();
    veccres = cres(ix_endpnt);
    veclres = lres(ix_endpnt);
    vecaddProp = addProp(ix_endpnt);
    // Pre-allocate per-chain scratch buffers for the distribution==1 hot loops
    _scratch_ft.set_size(ntotal);
    _scratch_limitT.set_size(ntotal);
    _scratch_ftT.set_size(ntotal);
    _scratch_g.set_size(ntotal);
    _scratch_ftAr.set_size(ntotal);
    _scratch_gAr.set_size(ntotal);
    _scratch_indio = indio;  // same length as indio, initialise from it
    _arRorig.set_size(ntotal);
    for (int b=0; b<nendpnt; ++b) {
      sigma2[b] = 10;
      if (res_mod(b) == rmAdd) {
        sigma2[b] = max(ares(b)*ares(b), 10.0);
      }
      if (res_mod(b) == rmProp) {
        sigma2[b] = max(bres(b)*bres(b), 1.0);
      }
      statrese[b] = 0.0;
    }
    // a run that continues another fit's chains (.saemWarmCfg) starts from that
    // fit's residual statistic: no warm-up iteration is left to settle it, and the
    // Louis residual score reads it as sigma2
    if (x.containsElementNamed("statrese")) {
      vec sr = as<vec>(x["statrese"]);
      for (int b = 0; b < nendpnt && b < (int)sr.n_elem; ++b) {
        statrese[b] = sr(b);
        double nb = (double)(y_offset(b + 1) - y_offset(b));
        if (nb > 0) sigma2[b] = sr(b) / nb;
      }
    }

    // the covariance phase's residual statistic for an estimated sigma held at its
    // value (.saemHoldCfg): n * sigma^2, NA where the residuals give it
    if (x.containsElementNamed("statreseCov")) {
      statreseCov = as<vec>(x["statreseCov"]);
    } else {
      statreseCov.reset();
    }

    par_hist = as<mat>(x["par.hist"]);
    parHistThetaKeep=as<uvec>(x["parHistThetaKeep"]);
    parHistThetaKeep = find(parHistThetaKeep);
    parHistOmegaKeep=as<uvec>(x["parHistOmegaKeep"]);
    parHistOmegaKeep = find(parHistOmegaKeep);
    // off-diagonal Omega covariances recorded in the iteration history: 0-indexed
    // (row, col) pairs into Gamma2_phi1, appended after the diagonal variances
    parHistOmegaOffPairs = x.containsElementNamed("parHistOmegaOffPairs") ?
      as<umat>(x["parHistOmegaOffPairs"]) : umat(0, 2);

    obs_subject.set_size(ntotal);
    for (int i = 0; i < N; i++) {
      int start = ix_idM(i, 0);
      int end = ix_idM(i, 1);
      for (int idx = start; idx <= end; idx++) {
        obs_subject(idx) = i;
      }
    }

    // Set up the shared scale.h iteration-print struct (scaleTypeNone; xform
    // sub-list wired via scaleAttachXform, same path as other estimators).
    scaleNames = as<CharacterVector>(x["parHistNames"]);
    // Off-diagonal Omega covariances add parHistOmegaOffPairs.n_rows rows;
    // mixture models add (nMix - 1) mixture-weight rows.
    int nprint = parHistThetaKeep.n_elem + parHistOmegaKeep.n_elem + parHistOmegaOffPairs.n_rows + resKeep.n_elem + (nMix > 1 ? nMix - 1 : 0);
    scaleInitPar.assign(std::max(nprint, 1), 0.0);
    scaleC.assign(std::max(nprint, 1), NA_REAL);
    scaleSetup(&scale,
               scaleInitPar.data(),
               scaleC.data(),
               scaleNames,
               /*useColor*/0, /*printNcol*/1, /*print*/0,
               normTypeConstant,
               scaleTypeNone,
               1e-7, 1e7, 0.0,
               nprint);
    scaleAttachXform(&scale, as<List>(x["xform"]));
    scaleApplyIterPrintControl(&scale, as<List>(x["iterPrintControl"]));
    // saem has no per-iteration objective function; suppress the Function
    // Val column entirely so users don't see "nan" in every iteration row.
    scale.showOfv = 0;
    scale.save = 0; // par_hist already records the iteration history
    if (nPhase1 >= 0) {
      scale.keyExtra = "SA: Stochastic-approximation (burn-in) phase; EM: EM phase\n";
    }

    L  = zeros<vec>(nb_param);
    Ha = zeros<mat>(nb_param,nb_param);
    HaG = Ha;
    Hb = zeros<mat>(nb_param,nb_param);
    mpost_phi = zeros<mat>(N, nphi);
    cpost_phi = zeros<mat>(N, nphi);
    // a run that continues another fit's chains (.saemWarmCfg) starts from that fit's
    // posterior means: with no estimation iteration nothing accumulates them, and the
    // linearized FIM (calc.COV) is taken there
    if (x.containsElementNamed("mpost_phi")) {
      mat mp = as<mat>(x["mpost_phi"]);
      if (mp.n_rows == (unsigned int)N && mp.n_cols == (unsigned int)nphi) mpost_phi = mp;
    }
    mpost_phi_mix.set_size(nMix > 1 ? nMix : 0);
    for (int j = 0; j < nMix && nMix > 1; j++) mpost_phi_mix(j) = zeros<mat>(N, nphi);
    mpostMsaemNum.set_size(nMix > 1 ? nMix : 0);
    for (int j = 0; j < nMix && nMix > 1; j++) mpostMsaemNum(j) = zeros<mat>(N, nphi);
    mpostMsaemDen.zeros(N, nMix > 1 ? nMix : 0);

    //handle situation when nphi0=0
    mprior_phi0.set_size(N, nphi0);
    statphi01.set_size(N, nphi0);

    mx.nM     = nM;
    mx.y      = y;
    mx.indio  = indio;
    mx.evtM   = evt;
    mx.optM   = optM;

    nonMuThetaRegress = x.containsElementNamed("nonMuThetaRegress") ?
      as<int>(x["nonMuThetaRegress"]) : 0;
    nonMuThetaOptType = x.containsElementNamed("nonMuThetaOptType") ?
      as<int>(x["nonMuThetaOptType"]) : 0;
    nonMuThetaMaxEval = x.containsElementNamed("nonMuThetaMaxEval") ?
      as<int>(x["nonMuThetaMaxEval"]) : 20;
    ebeMode = x.containsElementNamed("ebeMode") ? as<int>(x["ebeMode"]) : 0;
    ebeMaxEval = x.containsElementNamed("ebeMaxEval") ? as<int>(x["ebeMaxEval"]) : 200;
    ebeTol = x.containsElementNamed("ebeTol") ? as<double>(x["ebeTol"]) : 1e-6;
    nonMuThetaSweeps = x.containsElementNamed("nonMuThetaSweeps") ?
      as<int>(x["nonMuThetaSweeps"]) : 2;
    // nonMuThetaStart="half" waits for niter_phi0; "all" refines from the start
    phi0RefineStart = (x.containsElementNamed("nonMuThetaStart") &&
                       as<int>(x["nonMuThetaStart"]) == 1) ?
      (x.containsElementNamed("niter_phi0Refine") ? as<int>(x["niter_phi0Refine"]) : niter_phi0) : 0;
    nonMuThetaEvery = x.containsElementNamed("nonMuThetaEvery") ?
      as<int>(x["nonMuThetaEvery"]) : 1;
    if (nonMuThetaEvery < 1) nonMuThetaEvery = 1;
    muNonCentered = x.containsElementNamed("muNonCentered") ? as<int>(x["muNonCentered"]) : 0;
    omegaNonCentered = x.containsElementNamed("omegaNonCentered") ? as<int>(x["omegaNonCentered"]) : 0;
    nonCenteredPhase = x.containsElementNamed("nonCenteredPhase") ? as<int>(x["nonCenteredPhase"]) : 0;
    nonMuThetaTol = x.containsElementNamed("nonMuThetaTol") ?
      as<double>(x["nonMuThetaTol"]) : 1.0e-4;
    phi1ThetaEvery = x.containsElementNamed("phi1ThetaEvery") ?
      as<int>(x["phi1ThetaEvery"]) : 1;
    if (phi1ThetaEvery < 1) phi1ThetaEvery = 1;
    phi1ThetaMaxEval = x.containsElementNamed("phi1ThetaMaxEval") ?
      as<int>(x["phi1ThetaMaxEval"]) : 50;
    // Phase 4 (SAEM general-likelihood theta plan): THETA[k]/ETA[k] -> phi
    // column maps, present only for a general-lik fit whose
    // saemPhi1TargetMap resolved (R/saemPhi1Inner.R).  Two-tier fallback
    // discipline, matching calcEtaHessian's own (src/inner.cpp): the exact
    // analytic Hessian (innerHess2/odeSlotHess2) when it built, else a
    // finite-difference Hessian over the bare predNoLhs/odeSlotPred model
    // (e.g. linCmt(), where innerHess2 is always NULL) -- _saemPhi1UseAnalyticHess
    // picks which.  _saemPhi1PoolReady requires only the pred offset (always
    // present); a fit whose map did not resolve at all keeps the historic
    // SA-recursion for phi1, unchanged.
    //
    // _saemPhi1PoolReady/_saemPhi1UseAnalyticHess are process-wide globals
    // that outlive a fit (mirrors why _saemPhi1PoolActive/odeSwapClearAll
    // needed the same discipline in setupRx): a LATER fit whose own map did
    // NOT resolve (or is not general-lik at all) never enters the branch
    // below, so without this reset it silently inherits a PRIOR pooled
    // fit's _saemPhi1PoolReady=true and stale THETA/ETA maps sized for a
    // DIFFERENT model -- refinePhi1Lik/phi1Objective then run for a plain
    // normal fit using garbage offsets (measured: segfaulted inside
    // gPhi1Obj, confirmed via valgrind's backtrace).
    _saemPhi1PoolReady = false;
    _saemPhi1UseAnalyticHess = false;
    _saemPhi1WantHessian = x.containsElementNamed("phi1Hessian") &&
      as<int>(x["phi1Hessian"]) != 0;
    if (opt.containsElementNamed("saemPhi1ThetaKind")) {
      _saemPhi1H2ThetaKind = as<ivec>(opt["saemPhi1ThetaKind"]);
      _saemPhi1H2ThetaCol = as<ivec>(opt["saemPhi1ThetaCol"]);
      _saemPhi1H2ThetaFixedVal = as<vec>(opt["saemPhi1ThetaFixedVal"]);
      _saemPhi1H2EtaCol = as<ivec>(opt["saemPhi1EtaCol"]);
      _saemPhi1DvCol = opt.containsElementNamed("saemPhi1DvCol") ?
        as<int>(opt["saemPhi1DvCol"]) : -1;
      _saemPhi1DvColHess2 = opt.containsElementNamed("saemPhi1DvColHess2") ?
        as<int>(opt["saemPhi1DvColHess2"]) : -1;
      _saemPhi1PredOffset = odeSwapLhsIndex(odeSlotPred, "rx_pred_");
      // a refused hess2 peer leaves the finite-difference Hessian over pred
      bool haveHess2 = odeSwapLoaded(odeSlotHess2) && odeSwapPeerOk(odeSlotHess2);
      _saemPhi1H2PredOffset = haveHess2 ? odeSwapLhsIndex(odeSlotHess2, "rx_pred_") : -1;
      _saemPhi1H2HessOffset = haveHess2 ? odeSwapLhsIndex(odeSlotHess2, "rx__d2pred_1_1__") : -1;
      _saemPhi1UseAnalyticHess = haveHess2 && _saemPhi1H2PredOffset >= 0 &&
        _saemPhi1H2HessOffset >= 0 && _saemPhi1DvColHess2 >= 0;
      _saemPhi1PoolReady = _saemPhi1PredOffset >= 0 && _saemPhi1DvCol >= 0 &&
        _saemPhi1H2EtaCol.n_elem == (unsigned int)nphi1 &&
        (_saemPhi1UseAnalyticHess || odeSwapLoaded(odeSlotPred));
      // user_function (a free function) needs i0/i1 too, to map
      // _saemPhi1H2ThetaCol/_saemPhi1H2EtaCol (0-based within phi0's/phi1's
      // own subset) into _phi's nphi-wide column space.
      _saemPhi1I0 = i0;
      _saemPhi1I1 = i1;
    }
    residWarmStart = x.containsElementNamed("residWarmStart") ?
      as<int>(x["residWarmStart"]) : 1;
    mixProbRegress = x.containsElementNamed("mixProbRegress") ?
      as<int>(x["mixProbRegress"]) : 0;
    // Mixtures: the direct phi0 optimizer does not partition a per-component
    // structural theta (tcl1/tcl2) by subject membership, so it would leave an
    // under-populated component's theta unconstrained (runaway).  Fall back to
    // the stochastic phi0 block, which respects membership via the per-chain
    // mixest regressor.  (nMix is read earlier in inits.)  Likewise the residual
    // warm-start (formed at the population eta=0 prediction) is especially
    // unreliable for a mixture -- the poor initial fit inflates the residual and
    // flattens the likelihood, preventing the components from separating.  Both
    // gates must follow the reads above so they are not overwritten.
    if (nMix > 1) { nonMuThetaRegress = 0; residWarmStart = 0; }
    // (mixProbMethod="regress" degeneracy fallback is decided in saem_fit AFTER
    // the initial hard classification -- see below.)
    DEBUG=as<int>(x["DEBUG"]);
  }

  // Warm-start the residual-error parameters (ares/bres) from the observed
  // per-endpoint moments at the initial predictions, like npag's npResidMoments:
  // additive SD = sqrt(mean(err^2)), proportional SD = sqrt(mean((err/f)^2)),
  // on the transform-both-sides scale.  Only seeds the scale(s) an endpoint's
  // error model actually uses; a combined (add+prop) endpoint splits the
  // variance half/half as a warm start.  fsaveFull is chain-major f (>= ntotal).
  void warmStartResid(const vec &fsaveFull, bool force = false) {
    if ((!residWarmStart && !force) || distribution == 4) return;
    if ((int)fsaveFull.n_elem < ntotal) return;
    vec fk = fsaveFull.subvec(0, ntotal - 1);
    fk = fk(ix_sorting);
    for (int b = 0; b < nendpnt; b++) {
      int rm = (int)res_mod(b);
      bool hasAdd = (rm==rmAdd || rm==rmAddProp || rm==rmAddPow ||
                     rm==rmAddLam || rm==rmAddPropLam || rm==rmAddPowLam);
      bool hasProp = (rm==rmProp || rm==rmAddProp || rm==rmPropLam || rm==rmAddPropLam);
      // Max |ft| in this endpoint.  SAEM computes this at the population (eta=0)
      // prediction, so at small |ft| the residual is dominated by between-subject
      // variability, not residual noise -- exclude those (< 5% of max) from the
      // proportional moment so BSV does not inflate the warm-started prop SD.
      double fmax = 0.0;
      for (unsigned int i = y_offset(b); i < y_offset(b+1); i++) {
        double aft = std::fabs(_powerD(fk(i), lambda(b), yj(b), low(b), hi(b)));
        if (std::isfinite(aft) && aft > fmax) fmax = aft;
      }
      double fthr = 0.05 * fmax;
      double sAdd = 0.0, sProp = 0.0; int n = 0, nProp = 0;
      for (unsigned int i = y_offset(b); i < y_offset(b+1); i++) {
        double ft = _powerD(fk(i), lambda(b), yj(b), low(b), hi(b));
        double yt = hasFixedObsTransform ? ysTrans(i)
          : _powerD(ys(i), lambda(b), yj(b), low(b), hi(b));
        double err = (ft - yt) / resWAt(ix_sorting(i));
        if (!std::isfinite(err)) continue;
        sAdd += err * err; n++;
        if (std::fabs(ft) <= fthr) continue;
        // proportional guard for f==0: denominator 1 when |f| is tiny so a
        // near-zero prediction does not blow up the proportional moment.
        double denom = (std::fabs(ft) <= 1e-6) ? 1.0 : ft;
        double ratio = err / denom;
        if (std::isfinite(ratio)) { sProp += ratio * ratio; nProp++; }
      }
      if (n == 0) continue;
      if (nProp == 0) nProp = 1;
      double split = (hasAdd && hasProp) ? std::sqrt(0.5) : 1.0;
      double mAdd = std::sqrt(sAdd / n) * split;
      double mProp = std::sqrt(sProp / nProp) * split;
      // SAEM computes this moment at the UNCONVERGED initial phi (npag/npb use
      // converged posterior etas), so it is contaminated by structural misfit
      // and can be far too large -- clamp the warm-started value to [0.2x, 5x]
      // the user's ini value so a poor initial fit cannot push the residual into
      // a runaway basin (an over-large residual flattens the S-step likelihood,
      // which then keeps the residual large).  The f==0 guard above is the
      // shared fix; this clamp is SAEM-specific.
      if (hasAdd && std::isfinite(mAdd) && mAdd > 0.0 && ares(b) > 0.0)
        ares(b) = std::min(std::max(mAdd, 0.2*ares(b)), 5.0*ares(b));
      if (hasProp && std::isfinite(mProp) && mProp > 0.0 && bres(b) > 0.0)
        bres(b) = std::min(std::max(mProp, 0.2*bres(b)), 5.0*bres(b));
    }
    // keep the per-observation SD vectors (used in the S-step g = vecares +
    // vecbres*|ft|) consistent with the warm-started scalars.
    setVecRes();
  }

  // Resolve the shared-eta component thetas (#1296) to local indices.  Only an
  // intercept-only phi0 column whose partner is a phi1 column qualifies;
  // everything else keeps the phi0 search.
  // Whether phi0 column c0 is owned by a mixture component's shift; if so,
  // fills its 0-based component, phi1 eta column and theta (LCOV0 row).
  bool mixShiftOwns(int c0, unsigned int &j0, unsigned int &e1Out, unsigned int &l0Out) {
    int p = (int)i0(c0);
    int j = mixShiftComp(p), e = mixShiftEta(p) - 1;
    if (j < 1 || j > nMix || e < 0) return false;
    uvec e1 = find(i1 == (unsigned int)e);
    uvec l0 = find(LCOV0.col(c0) == 1);
    // a held (fixed) theta keeps its value, so it keeps the phi0 path
    if (e1.n_elem != 1 || l0.n_elem != 1 || any(fixedIx0 == l0(0))) return false;
    j0 = (unsigned int)(j - 1);
    e1Out = e1(0);
    l0Out = l0(0);
    return true;
  }

  void mixShiftResolve() {
    std::vector<unsigned int> own0, comp, eta1, free0, lam0;
    bool use = nMix > 1 && (int)mixShiftComp.n_elem == nphi &&
      (int)mixShiftEta.n_elem == nphi;
    for (int c0 = 0; c0 < nphi0; c0++) {
      unsigned int cj = 0, ej = 0, lj = 0;
      if (use && mixShiftOwns(c0, cj, ej, lj)) {
        own0.push_back((unsigned int)c0);
        comp.push_back(cj);
        eta1.push_back(ej);
        lam0.push_back(lj);
      } else if (!any(holdIx0 == (uword)c0)) {
        free0.push_back((unsigned int)c0);
      }
    }
    mixOwn0 = conv_to<uvec>::from(own0);
    mixOwnComp = conv_to<uvec>::from(comp);
    mixOwnEta1 = conv_to<uvec>::from(eta1);
    mixFree0 = conv_to<uvec>::from(free0);
    mixOwnLam0 = conv_to<uvec>::from(lam0);
    mixOwnTheta.set_size(mixOwn0.n_elem);
    mixPostW.zeros(N, std::max(nMix, 1));
    if (nMix > 1) _mixSsr.zeros(N, nMix, nendpnt);
    else _mixSsr.reset();
    // the initial phiM draws carry the phi0 search variance; an owned column is
    // never resampled, so start it at the population value
    for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
      unsigned int c0 = mixOwn0(o);
      phiM.col(i0(c0)) = repmat(mprior_phi0.col(c0), nmc, 1);
    }
  }

  // Shared-eta mixture (#1296): component j's own theta enters as theta_j + eta,
  // so move gain * the eta's weighted mean in component j's chain into theta_j
  // and shift those etas back.  Every prediction is unchanged; this is the M-step
  // mu-referencing gives a split eta, and keeps eta mean-zero per component.
  // The theta column moves in every chain (only component j reads it), and the
  // M-step takes the theta from mixOwnTheta, so state and estimate agree.
  void mixShiftRecenter(double gain) {
    if (mixSampleMethod == 1) {
      mixShiftRecenterMsaem(gain);
      return;
    }
    for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
      unsigned int j = mixOwnComp(o);
      unsigned int col0 = i0(mixOwn0(o)), colE = i1(mixOwnEta1(o));
      // regress solves every subject in chain 0 under its own component
      mat &ch = phiM_mix(mixProbRegress ? 0 : j);
      // the mean shift that maximizes the eta prior, Omega's correlations
      // included: (Omega^-1 dbar)_e / (Omega^-1)_ee
      double sw = 0.0;
      rowvec dbar(nphi1, fill::zeros);
      for (int row = 0; row < N * nmc; row++) {
        double w = mixWeights(row % N, j);
        if (w <= 0.0) continue;
        sw += w;
        uvec r1(1); r1(0) = (uword)row;
        dbar += w * (ch.submat(r1, i1) - mprior_phi1.row(row % N));
      }
      unsigned int e = mixOwnEta1(o);
      double m = (sw > 0.0 && IGamma2_phi1(e, e) > 0.0) ?
        gain * dot(IGamma2_phi1.row(e), dbar / sw) / IGamma2_phi1(e, e) : 0.0;
      if (!std::isfinite(m)) m = 0.0;
      for (unsigned int jj = 0; jj < (unsigned int)nMix; jj++) {
        mat &cj = phiM_mix(jj);
        if (mixProbRegress || jj == j) {
          for (int row = 0; row < N * nmc; row++) {
            // in regress, only component j's subjects carry theta_j + eta
            if (mixProbRegress && mixWeights(row % N, j) <= 0.0) continue;
            cj(row, colE) -= m;
          }
        }
        cj.col(col0) += m;
      }
      mixOwnTheta(o) = mprior_phi0(0, mixOwn0(o)) + m;
    }
  }

  // msaem E-step from the per-row (subject x chain) observation losses: the
  // pooled per-subject posterior (losses averaged over chains) and each row's own
  void mixPostFromRows(const mat &LyRow) {
    mixPostWRow.set_size(N * nmc, nMix);
    for (int row = 0; row < N * nmc; row++) mixPostWRow.row(row) = mixPostRow(LyRow.row(row));
    for (int i = 0; i < N; i++) {
      rowvec l(nMix, fill::zeros);
      for (int k = 0; k < nmc; k++) l += LyRow.row(i + k * N);
      mixPostW.row(i) = mixPostRow(l / nmc);
      if (!mixProbRegress) mixWeights.row(i) = mixPostW.row(i);
    }
  }

  // p(z | eta, y) from one row of per-component losses; the prior when degenerate
  rowvec mixPostRow(const rowvec &l) {
    double minL = l.min();
    rowvec w(nMix);
    for (int j = 0; j < nMix; j++) w(j) = mixProb(j) * exp(minL - l(j));
    double sumW = accu(w);
    return sumW > 0.0 ? rowvec(w / sumW) : rowvec(mixProb.t());
  }

  // Recentering weight of phiM row `row` for component j (#2289).  During
  // burn-in the pooled per-subject posterior keeps overlapping components
  // apart; it credits an ambiguous subject's eta to both components and
  // overstates their separation, so the SA phase uses each row's own posterior.
  double mixRecenterW(int row, unsigned int j, double gain) {
    return gain < 1.0 ? mixPostWRow(row, j) : mixPostW(row % N, j);
  }

  // msaem reads its own posterior, the weights its eta draw follows (#1977)
  double mixShiftW(int i, unsigned int j) {
    return mixSampleMethod == 1 ? mixPostW(i, j) : mixWeights(i, j);
  }

  // The FIM's label weights for chain k: msaem scores each draw at its own
  // responsibilities, so they average to the marginal ones (#2308)
  bool mixFimDraws() const {
    return mixSampleMethod == 1 && !mixProbRegress && mixPostWRow.n_rows == (uword)(N * nmc);
  }
  double mixFimW(int i, int k, unsigned int j) {
    return mixFimDraws() ? mixPostWRow(i + k * N, j) : mixShiftW(i, j);
  }
  double mixFimMeanW(int i, unsigned int j) {
    double w = 0.0;
    for (int k = 0; k < nmc; k++) w += mixFimW(i, k, j);
    return w / nmc;
  }
  // chain k's residual SSR of endpoint b at the draw's own responsibilities
  double mixDrawSsr(int k, int b) {
    double r = 0.0;
    for (int i = 0; i < N; i++) {
      for (int j = 0; j < nMix; j++) r += mixPostWRow(i + k * N, j) * _mixSsr(i, j, b);
    }
    return r;
  }
  // msaem's probabilities at the responsibilities averaged over the earlier
  // iterations, held fixed across the chains (frozen in the "sa" phase) so the
  // score keeps its variance over the draws; the first iteration uses its own
  vec mixDrawAvgProb() {
    mat w = mpostMsaemDen;
    const vec sw = sum(w, 1);
    if (w.n_rows != (uword)N || !all(sw > 0.0)) w = mixPostWRow;
    else w.each_col() /= sw;
    const rowvec n = sum(w, 0);
    return (n / std::max(accu(n), 1e-300)).t();
  }
  // msaem reports its responsibilities averaged over the draws, not the last
  // draw's: the marginal ones its FIM and linFim score
  void mixReportDrawAvg() {
    if (nMix < 2 || mixSampleMethod != 1 || mixProbRegress) return;
    if (mpostMsaemDen.n_rows != (uword)N) return;
    const vec sw = sum(mpostMsaemDen, 1);
    if (!all(sw > 0.0)) return;
    mixWeights = mpostMsaemDen;
    mixWeights.each_col() /= sw;
  }

  // msaem: one eta per subject serves every component, so each row gives back
  // its weight (mixRecenterW) of component j's shift; predictions are unchanged for a subject
  // classified with certainty.  All shifts come from the same state.
  void mixShiftRecenterMsaem(double gain) {
    vec m(mixOwn0.n_elem, fill::zeros);
    const mat p1 = phiM.cols(i1);
    for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
      unsigned int j = mixOwnComp(o), e = mixOwnEta1(o);
      double sw = 0.0;
      rowvec dbar(nphi1, fill::zeros);
      for (int row = 0; row < N * nmc; row++) {
        double w = mixRecenterW(row, j, gain);
        if (w <= 0.0) continue;
        sw += w;
        dbar += w * (p1.row(row) - mprior_phi1.row(row % N));
      }
      if (sw > 0.0 && IGamma2_phi1(e, e) > 0.0) {
        m(o) = gain * dot(IGamma2_phi1.row(e), dbar / sw) / IGamma2_phi1(e, e);
      }
      if (!std::isfinite(m(o))) m(o) = 0.0;
    }
    for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
      unsigned int j = mixOwnComp(o);
      unsigned int col0 = i0(mixOwn0(o)), colE = i1(mixOwnEta1(o));
      for (int row = 0; row < N * nmc; row++) {
        phiM(row, colE) -= mixRecenterW(row, j, gain) * m(o);
      }
      phiM.col(col0) += m(o);
      mixOwnTheta(o) = mprior_phi0(0, mixOwn0(o)) + m(o);
    }
  }

  // A shared-eta component theta is the mean of its eta over the component's
  // subjects, so its score is the weighted eta score.  phi1Of(j) gives chain k's
  // phi1 rows that component j reads; kw is the chain whose weights apply.
  template <typename F>
  void mixShiftScore(int k, int kw, F phi1Of, vec &d1logk, mat &d2logk) {
    for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
      unsigned int j = mixOwnComp(o), e = mixOwnEta1(o);
      unsigned int l0 = nlambda1 + mixOwnLam0(o);
      const mat &p1 = phi1Of(j);
      double sc = 0.0, de = 0.0;
      for (int i = 0; i < N; i++) {
        double w = mixFimW(i, kw, j);
        if (w <= 0.0) continue;
        rowvec d = p1.row(i + k * N) - mprior_phi1.row(i);
        sc += w * dot(IGamma2_phi1.row(e), d);
        de += w * d(e);
      }
      d1logk(l0) = sc;
      d2logk(l0, nlambda + e) = -de / gamma2_phi1(e);
      d2logk(nlambda + e, l0) = -de / gamma2_phi1(e);
    }
  }

  // Subject i's complete-data score if it belonged to component j, less terms
  // that do not depend on j; d1/d0 are its phi deviations.
  vec mixSubjScore(int i, unsigned int j, const rowvec &d1, const rowvec &d0, int nb) {
    vec sc(nb, fill::zeros);
    const rowvec mc = Mcovariables.row(i);
    if (nlambda1 > 0) {
      mat Md1 = (IGamma2_phi1 * (d1.t() * mc)).t();
      sc.subvec(0, nlambda1 - 1) = Md1(ind_cov1);
    }
    if (nlambda0 > 0) {
      mat Md0 = (IGamma2_phi0 * (d0.t() * mc)).t();
      sc.subvec(nlambda1, nlambda - 1) = Md0(ind_cov0);
    }
    if (nphi1 > 0) sc.subvec(nlambda, nlambda + nphi1 - 1) = 0.5 * (d1 % d1).t() / gamma2_phi1;
    for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
      unsigned int e = mixOwnEta1(o);
      sc(nlambda1 + mixOwnLam0(o)) = (mixOwnComp(o) == j) ? dot(IGamma2_phi1.row(e), d1) : 0.0;
    }
    // additive log-sigma2 score (fillResidLogSigma2) from this chain's SSR
    if (_mixSsr.n_elem > 0) {
      for (int b = 0; b < nendpnt; b++) {
        int idx = residEpIdx[b];
        if (idx < 0 || res_mod(b) != rmAdd) continue;
        sc(nlambda + nphi1 + idx) = 0.5 * _mixSsr(i, j, b) / sigma2[b];
      }
    }
    for (int l = 0; l < nMixP; l++) sc(nb - nMixP + l) = mixProbScoreJ(l, j);
    return sc;
  }

  // Complete-data score of free probability l for a subject in component j
  double mixProbScoreJ(int l, int j) {
    const int K = nMix - 1;
    double s = 0.0;
    if (j == l && mixProbW(l) > 0.0) s += 1.0 / mixProbW(l);
    if (j == K && mixProbW(K) > 0.0) s -= 1.0 / mixProbW(K);
    return s;
  }

  // The free probabilities' score and complete-data Hessian, each label
  // replaced by its weight; mixLabelScoreVar() adds the label variance.  Taken
  // at mean(mixWeights), the reported value, not the (regularized) iteration's;
  // msaem's at chain k's draw, taken at the mean over the draws (#2308).
  void mixProbScore(int k, vec &d1logk, mat &d2logk) {
    if (nMixP == 0) return;
    const int base = nb_param - nMixP, K = nMix - 1;
    rowvec n = sum(mixWeights, 0);
    if (mixFimDraws()) {
      n = sum(mixPostWRow.rows(k * N, (k + 1) * N - 1), 0);
      mixProbW = mixDrawAvgProb();
    } else {
      mixProbW = (n / std::max(accu(n), 1e-300)).t();
    }
    const double hK = mixProbW(K) > 0.0 ? n(K) / (mixProbW(K) * mixProbW(K)) : 0.0;
    for (int l = 0; l < nMixP; l++) {
      double s = 0.0;
      for (int j = 0; j <= K; j++) s += n(j) * mixProbScoreJ(l, j);
      d1logk(base + l) = s;
      for (int m = 0; m < nMixP; m++) {
        double h = hK;
        if (m == l && mixProbW(l) > 0.0) h += n(l) / (mixProbW(l) * mixProbW(l));
        d2logk(base + l, base + m) = -h;
      }
    }
  }

  // The chain-k score replaces each subject's label with its weight, which
  // keeps the mean but drops the label variance Louis' identity needs in
  // E[d1 d1'] (#2280).  Adds sum_i Cov_z(s_i) to D11.  phi1Of(j)/phi0Of(j)
  // give the rows component j reads; kw is the chain whose weights apply.
  template <typename F1, typename F0>
  void mixLabelScoreVar(int k, int kw, F1 phi1Of, F0 phi0Of, mat &D11) {
    // the regress assignment fixes the labels: no label variance
    if (mixProbRegress) return;
    const int nb = D11.n_rows;
    mat s(nb, nMix);
    vec w(nMix);
    for (int i = 0; i < N; i++) {
      vec m(nb, fill::zeros);
      for (int j = 0; j < nMix; j++) {
        w(j) = mixFimW(i, kw, j);
        if (w(j) <= 0.0) continue;
        const rowvec d1 = phi1Of(j).row(i + k * N) - mprior_phi1.row(i);
        const rowvec d0 = phi0Of(j).row(i + k * N) - mprior_phi0.row(i);
        s.col(j) = mixSubjScore(i, j, d1, d0, nb);
        m += w(j) * s.col(j);
      }
      const double sw = sum(w.elem(find(w > 0.0)));
      if (sw <= 0.0) continue;
      m /= sw;
      for (int j = 0; j < nMix; j++) {
        if (w(j) <= 0.0) continue;
        const vec dv = s.col(j) - m;
        D11 += (w(j) / sw) * dv * dv.t();
      }
    }
  }

  // Burn-in solves at a looser ODE tolerance; EM and SA-cov at the full one
  // (#1608).  niter, not just nPhase1: a stop inside the burn-in shortens niter.
  void burnTolSwitch(unsigned int kiter) {
    const double base = ((int)kiter < std::min(nPhase1, niter)) ? burnTolFactor : 1.0;
    if (base == current_saem_state->_saemBaseTolFactor) return;
    saemSetBaseTolFactor(base);
    // the E-step scores the current state from fsave: re-solve it at the new
    // tolerance (mixture chains re-solve theirs every iteration)
    if (nMix > 1) return;
    mat fr = user_fn(phiM, evt, optM);
    fsave = fr.col(0);
    cens = fr.col(1);
    limit = fr.col(2);
    _burnTolRefreshN++;
  }

  // rebuild the rxode2 solve for nNew chains; chain c of a subject keeps the
  // tolFactor of chain c % nmc
  void resetupChains(int nNew) {
    const int nOld = nmc;
    std::vector<double> tf((size_t)N * nOld);
    for (int r = 0; r < N * nOld; ++r) tf[r] = getIndTolFactor(getSolvingOptionsInd(_rx, r));
    setupRx(_setupOpt, _setupEvt, nNew, N);
    saemSetLhsInis();
    _rx = getRxSolve_();
    for (int r = 0; r < N * nNew; ++r) {
      setIndTolFactor(getSolvingOptionsInd(_rx, r), tf[(size_t)((r / N) % nOld) * N + r % N]);
    }
    nmSeqSeedStart(saemSeed, _seedReserved);
    nmc = nNew;
    nM = N * nNew;
    mx.nM = nM;
    DYF = zeros<mat>(mlen, nM);
    phi.set_size(N, nphi, nmc);
  }

  void refreshFsave() {
    mat fr = user_fn(phiM, evt, optM);
    fsave = fr.col(0);
    cens = fr.col(1);
    limit = fr.col(2);
  }

  // enter the SA covariance phase with nmcCov chains; chain c starts at chain c % nmc
  void growChains() {
    const int nOld = nmc, nNew = nmcCov;
    uvec r(N * nNew);
    for (int i = 0; i < N * nNew; ++i) r(i) = (uword)(((i / N) % nOld) * N + i % N);
    _ixIdMEst = ix_idM;
    _ueEst = current_saem_state->_saemUE;
    phiM = mat(phiM.rows(r));
    current_saem_state->_saemUE = mat(_ueEst.rows(r));
    const uword nObs = _ixIdMEst(N - 1, 1) + 1;  // observations of one chain
    ix_idM.set_size(N * nNew, 2);
    for (int c = 0; c < nNew; ++c) {
      for (int i = 0; i < N; ++i) {
        ix_idM(c * N + i, 0) = _ixIdMEst(i, 0) + (uword)c * nObs;
        ix_idM(c * N + i, 1) = _ixIdMEst(i, 1) + (uword)c * nObs;
      }
    }
    resetupChains(nNew);
    refreshFsave();
    chainsGrown = true;
  }

  // back to the estimation chains, at the snapshot taken entering the phase
  void shrinkChains() {
    phiM = _savPhiM;
    ix_idM = _ixIdMEst;
    current_saem_state->_saemUE = _ueEst;
    resetupChains(nmcEst);
    refreshFsave();
    chainsGrown = false;
  }

  void saem_fit() {
    _seedLayout.nu[0] = (uint64_t)nu(0);
    _seedLayout.nu[1] = (uint64_t)nu(1);
    _seedLayout.nu[2] = (uint64_t)nu(2);
    _seedLayout.nuMass = (uint64_t)(nphi1 > 0 && nMix <= 1 ? nuMass : 0);
    _seedLayout.nuFirst = (uint64_t)nuFirst;
    _seedLayout.nphi[0] = (uint64_t)nphi1;
    _seedLayout.nphi[1] = (uint64_t)free0.n_elem;
    _seedLayout.nComp = (uint64_t)std::max(nMix, 1);
    _seedLayout.nM = (uint64_t)nM;
    _seedLayout.nmc = (uint64_t)nmc;
    _seedLayout.ntotal = (uint64_t)ntotal;
    // the draws own every iteration's seeds; the solves take the sequence after
    // mixtures carry per-component chain state, and a pooled general-likelihood
    // solve registers peers sized to the chains; both keep nmc
    if (nmcCov <= nmc || nSaCov <= 0 || niter <= 0 || nMix > 1 || _saemPhi1PoolActive) nmcCov = 0;
    if (nmcCov > 0) {
      _seedLayout.covStart = niter;
      _seedLayout.nMCov = (uint64_t)N * (uint64_t)nmcCov;
      _seedLayout.nmcCov = (uint64_t)nmcCov;
    }
    const uint64_t seedReserved = _seedLayout.iterBase(niter + nSaCov);
    _seedReserved = seedReserved;
    if (seedReserved > 0xFFFFFFFFull) {
      Rcpp::warning("random draws exceed the seed range; some seeds repeat");
    }
    nmSeqSeedStart(saemSeed, seedReserved);
    mixShiftResolve();
    double double_xmin = 1.0e-200; //FIXME hard-coded xmin, also in neldermean.hpp
    double xmax = 1e300;
    _warnAtolRtol = false;
    // kept in memory, not a temp file: cluster temp cleaners deleted it mid-fit (#1276)
    phiMHist = NumericVector((R_xlen_t)niter * N * nmcHist * nphi);
    phiMHist.attr("dim") = IntegerVector::create(N, nmcHist, niter, nphi);

    if (DEBUG>0) {
      RSprintf("initialization successful\n");
    }
    // Emit the column header once; periodic re-emits are handled in scalePrintFun.
    scalePrintHeader(&scale);
    if (nMix > 1) {
      phiM_mix.set_size(nMix);
      fsave_mix.set_size(nMix);
      cens_mix.set_size(nMix);
      limit_mix.set_size(nMix);
      for (int jMix = 0; jMix < nMix; jMix++) {
        phiM_mix(jMix) = phiM;
        current_saem_state->_saemMixest = jMix + 1;
        mat initMat = user_fn(phiM, evt, optM);
        fsave_mix(jMix) = initMat.col(0);
        cens_mix(jMix) = initMat.col(1);
        limit_mix(jMix) = initMat.col(2);
      }
      current_saem_state->_saemMixest = 0;
    } else {
      fsaveMat = user_fn(phiM, evt, optM);
      limit = fsaveMat.col(2);
      cens = fsaveMat.col(1);
      fsave = fsaveMat.col(0);
    }
    if (DEBUG>0){
      RSprintf("initial user_fn successful\n");
    }
    warmStartResid(nMix > 1 ? fsave_mix(0) : fsave);
    if (nMix > 1 && mixProbRegress) {
      // mixProbMethod="regress": classify each subject to its best component
      // once (hard) and hold membership fixed -- mixWeights becomes a 0/1
      // indicator, so the existing responsibility-weighted machinery (arResk,
      // sufficient stats, phiM_weighted) collapses to a hard assignment.  The
      // soft-EM E-step and the mixProb SA update are skipped below.
      mixFixedAssign = mixModeClassify();
      // Fall back to soft-EM (regularized) when the classification leaves a
      // component empty (its theta would be unconstrained) -- which is also what a
      // split-ETA mixture with symmetric initial estimates gives, since its
      // hypotheses tie and every subject goes to component 1.
      bool allPop = true;
      for (int j = 0; j < nMix; j++) {
        int cnt = 0;
        for (int i = 0; i < N; i++) if ((int)mixFixedAssign(i) == j + 1) cnt++;
        if (cnt == 0) { allPop = false; break; }
      }
      if (!allPop) {
        mixProbRegress = 0;
        mixProbMethod = 1; // regularized
        Rcpp::warning("mix() classification left a component empty; used soft EM");
      } else {
      mixWeights.zeros(N, nMix);
      for (int i = 0; i < N; i++) {
        unsigned int a = mixFixedAssign(i);
        if (a >= 1 && a <= (unsigned int)nMix) mixWeights(i, a - 1) = 1.0;
      }
      mixProb = mean(mixWeights, 0).t();
      // Supply the fixed assignment as a per-subject mixest regressor so the
      // S-step can solve each subject once under its OWN component (mixest=0 in
      // user_function -> per-subject indMixest), instead of nMix per-component
      // chains.  Tile over the nmc MCMC chains (phiM row k*N+i is subject i).
      Rcpp::IntegerVector mixestFull(N * nmc);
      for (int k = 0; k < nmc; k++)
        for (int i = 0; i < N; i++)
          mixestFull[k * N + i] = (int)mixFixedAssign(i);
      mx.optM["mixest"] = mixestFull;
      } // end allPop else
    }
    if (nMix > 1 && mixSampleMethod == 1 && omegaShareSubpop.n_elem == (unsigned int)nphi1) {
      // MSAEM stratified init: nudge each subject's MCMC draw/prior mean toward its
      // best-fitting hypothesis (mixNaiveClassify) so iteration 0 isn't symmetric.
      uvec cls = mixNaiveClassify(1.5);
      for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
        unsigned int subpop = omegaShareSubpop(c);
        if (subpop < 1) continue;
        double sdCol = std::sqrt(Gamma2_phi1(c, c));
        if (!std::isfinite(sdCol) || sdCol <= 0) continue;
        for (int i = 0; i < N; i++) {
          double nudge = (cls(i) == subpop ? 1.0 : -1.0) * 2.0 * sdCol;
          mprior_phi1(i, c) += nudge;
          for (int k = 0; k < nmc; k++) {
            phiM(i + k * N, i1(c)) += nudge;
          }
        }
      }
    }
    if (nSaCov > 0) {
      HaSa = zeros<mat>(nb_param, nb_param); HaSaG = HaSa; covD1 = zeros<vec>(nb_param); covCount = 0;
    }
    // the stop window only sees the EM phase, after the sampled phi0 variance
    // starts annealing, the phi1 refinement starts and (msaem) the split-ETA
    // separation phase ends; a phi0 refined from the first iteration is never
    // sampled, so it need not wait
    autoStopIter = -1;
    int autoStopStart = std::max(nPhase1, 0);
    if (nphi0 > 0 && (!phi0Refined(0) || _saemPhi1PoolReady)) {
      autoStopStart = std::max(autoStopStart, niter_phi0);
    }
    if (nMix > 1 && mixSampleMethod == 1) autoStopStart = std::max(autoStopStart, (int)(0.8 * niter));
    if (autoStopOn) {
      _autoStop.init(autoStopWindow, autoStopConsec, autoStopRtol, autoStopAtol,
                     (int)par_hist.n_cols);
    }
    // an interrupt inside the burn-in must not leave the subjects loosened
    struct _BurnTolGuard {
      ~_BurnTolGuard() { saemSetBaseTolFactor(1.0); }
    } _burnTolGuard;
    for (unsigned int kiter=0; kiter<(unsigned int)(niter + nSaCov); kiter++) {
      if (nmcEm < nmc && kiter == (unsigned int)nPhase1) nmcShrink();
      burnTolSwitch(kiter);
      saemGains(kiter);
      // entering the SA covariance phase: snapshot the converged estimate so it can be
      // restored afterward (the cov-phase iterations fluctuate the parameters).
      if (nSaCov > 0 && kiter == (unsigned int)niter) {
        saCovT0 = std::chrono::steady_clock::now();
        // an estimated sigma held at its value (.saemHoldCfg) is the Louis score's sigma2;
        // the frozen gain then keeps it for the whole phase
        for (int b = 0; b < nendpnt && b < (int)statreseCov.n_elem; ++b) {
          if (!R_FINITE(statreseCov(b))) continue;
          statrese[b] = statreseCov(b);
          double nb = (double)(y_offset(b + 1) - y_offset(b));
          if (nb > 0) sigma2[b] = statrese[b] / nb;
        }
        if (saCovStopOn) {
          _saCovStop.init(autoStopWindow, autoStopConsec, autoStopRtol, autoStopAtol,
                          (int)nb_param);
        }
        _savPlambda = Plambda; _savGamma2_phi1 = Gamma2_phi1; _savGamma2_phi0 = Gamma2_phi0;
        _savGamma2_phi1Report = Gamma2_phi1Report; _savMprior_phi1 = mprior_phi1;
        _savMprior_phi0 = mprior_phi0; _savAres = ares; _savBres = bres; _savCres = cres;
        _savLres = lres; _savVcsig2 = vcsig2; _savPhiM = phiM; _savHa = Ha;
        if (nMix > 1) { _savMixProb = mixProb; _savMixWeights = mixWeights; }
        if (nmcCov > 0) {
          // a plateau/stop request may have moved niter since the seed layout was set
          _seedLayout.covStart = niter;
          growChains();
        }
      }
      // End of burn-in: re-decide which etas the data informs, now that theta and Omega
      // have moved off the initial estimates the first test was run at.
      if (ueRevisitIter >= 0 && kiter == (unsigned int)ueRevisitIter) {
        revisitUninformativeEtas();
      }
      IGamma2_phi1=invSympdNearPd(Gamma2_phi1, "omega");
      gamma2_phi1=Gamma2_phi1.diag();
      D1Gamma21=LCOV1*IGamma2_phi1;
      D2Gamma21=D1Gamma21*LCOV1.t();
      CGamma21=COV21%D2Gamma21;

      IGamma2_phi0=invSympdNearPd(Gamma2_phi0, "omega of the etas without a theta");
      gamma2_phi0=Gamma2_phi0.diag();
      D1Gamma20=LCOV0*IGamma2_phi0;
      D2Gamma20=D1Gamma20*LCOV0.t();
      CGamma20=COV20%D2Gamma20;

      //    MCMC
      mcmcphi mphi1, mphi0;
      set_mcmcphi(mphi1, i1, nphi1, Gamma2_phi1, IGamma2_phi1, mprior_phi1);
      _penMphi1 = &mphi1;
      // fix()ed phi0 thetas and shared-eta component thetas are not sampled,
      // nor phi0 once refinePhi0Lik() owns it (#2039)
      mphi0.nphi = phi0Refined(kiter) ? 0 : (int)mixFree0.n_elem;
      if (mphi0.nphi > 0) {
        set_mcmcphi(mphi0, i0(mixFree0), mphi0.nphi,
                    Gamma2_phi0.submat(mixFree0, mixFree0),
                    IGamma2_phi0.submat(mixFree0, mixFree0), mprior_phi0.cols(mixFree0));
      }
      mphi1.block = 0;
      mphi0.block = 1;

      int nu1, nu2, nu3;
      if (kiter==0) {
        nu1=nuFirst*nu(0);
        nu2=nuFirst*nu(1);
        nu3=nuFirst*nu(2);
      } else {
        nu1=nu(0);
        nu2=nu(1);
        nu3=nu(2);
      }

      mat Statphi11 = zeros<mat>(N, nphi1);
      mat Statphi01 = zeros<mat>(N, nphi0);
      mat Statphi12 = zeros<mat>(nphi1, nphi1);
      mat Statphi02 = zeros<mat>(nphi0, nphi0);
      field<mat> Statphi11_mix(std::max(nMix, 1));
      field<mat> Statphi12d_mix(std::max(nMix, 1));
      for (int _j = 0; _j < std::max(nMix, 1); _j++) {
        Statphi11_mix(_j) = zeros<mat>(N, nphi1);
        Statphi12d_mix(_j) = zeros<mat>(N, nphi1);
      }
      double statr[MAXENDPNT], statz[MAXENDPNT];
      for (int b = 0; b < nendpnt; b++) {
        statr[b] = 0.0;
        statz[b] = 0.0;
      }
      arResetMstep();
      double resk = 0.0;
      vec D1 = zeros<vec>(nb_param);
      mat D11 = zeros<mat>(nb_param, nb_param);
      mat D2 = zeros<mat>(nb_param, nb_param);
      mat d2logk = zeros<mat>(nb_param, nb_param);
      mat resy(nendpnt, nmc);  // resy(b, k): endpoint b's residual SSR for chain k
      vec fsM;
      fsM.set_size(0);

      if (nMix > 1 && mixSampleMethod == 1) {
        // MSAEM (Lavielle & Mbogning 2014): S-step uses a single MCMC trajectory per
        // subject (phiM) targeting the marginal mixture density; no label is simulated/masked.
        vec U_y = mixObsLoss(phiM, mx);
        if (nphi1 > 0) {
          vec U_phi;
          do_mcmc_msaem(1, nu1, mx, mphi1, phiM, U_y, U_phi, (int)kiter);
          mat dphi = phiM.cols(i1) - mphi1.mprior_phiM;
          U_phi = 0.5 * sum(dphi % (dphi * IGamma2_phi1), 1);
          do_mcmc_msaem(2, nu2, mx, mphi1, phiM, U_y, U_phi, (int)kiter);
          do_mcmc_msaem(3, nu3, mx, mphi1, phiM, U_y, U_phi, (int)kiter);
        }
        if (mphi0.nphi > 0) {
          vec U_phi;
          do_mcmc_msaem(1, nu1, mx, mphi0, phiM, U_y, U_phi, (int)kiter);
          mat dphi = phiM.cols(mphi0.i) - mphi0.mprior_phiM;
          U_phi = 0.5 * sum(dphi % (dphi * mphi0.IGamma2_phi), 1);
          do_mcmc_msaem(2, nu2, mx, mphi0, phiM, U_y, U_phi, (int)kiter);
          do_mcmc_msaem(3, nu3, mx, mphi0, phiM, U_y, U_phi, (int)kiter);
        }
        if (DEBUG > 0) Rcout << "mcmc successful (msaem)\n";

        // E-step: posterior responsibility gamma_{i,m} (softmax, see mixWeights below) from
        // the one simulated phi, plus per-hypothesis predictions for the residual term below.
        field<vec> fsave_hyp(nMix);
        field<vec> cens_hyp(nMix);
        field<vec> limit_hyp(nMix);
        mat LyRow(N * nmc, nMix, fill::zeros);
        for (int mHyp = 0; mHyp < nMix; mHyp++) {
          current_saem_state->_saemMixest = mHyp + 1;
          mat hypMat = user_fn(phiM, evt, optM);
          fsave_hyp(mHyp) = hypMat.col(0);
          vec fHyp = hypMat.col(0);
          vec censHyp = hypMat.col(1);
          vec limitHyp = hypMat.col(2);
          cens_hyp(mHyp) = censHyp;
          limit_hyp(mHyp) = limitHyp;
          mat DYFhyp = zeros<mat>(mlen, nM);
          if (distribution == 1) {
            vec yt = hasFixedObsTransform ? yTrans : y;
            if (!hasFixedObsTransform) {
              for (int i = ntotal; i--;) {
                int cur = ix_endpnt(i);
                yt(i) = _powerD(y(i), lambda(cur), yj(cur), low(cur), hi(cur));
              }
            }
            const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
            for (int k = 0; k < nmc; k++) {
              int obs_start = k * ntotal;
              vec fk = fHyp.subvec(obs_start, obs_start + ntotal - 1);
              const vec censk = censHyp.subvec(obs_start, obs_start + ntotal - 1);
              const vec limitk = limitHyp.subvec(obs_start, obs_start + ntotal - 1);
              _scratch_ft = fk;
              _scratch_limitT = limitk;
              for (int i = ntotal; i--;) {
                int cur = ix_endpnt(i);
                _scratch_limitT(i) = _powerD(limitk(i), lambda(cur), yj(cur), low(cur), hi(cur));
                _scratch_ft(i) = _powerD(fk(i), lambda(cur), yj(cur), low(cur), hi(cur));
                _scratch_ftT(i) = handleF(propT(cur), _scratch_ft(i), fk(i), false, true);
              }
              saemFormG(_scratch_g, vecares, vecbres, _scratch_ftT, veccres, vecaddProp);
              saemFoceiSdVec(_scratch_g);
              _scratch_g.elem(find(_scratch_g == 0.0)).fill(1.0);
              _scratch_g.elem(find(_scratch_g < double_xmin)).fill(double_xmin);
              _scratch_g.elem(find(_scratch_g > xmax)).fill(xmax);
              _scratch_indio = indio + (arma::uword)k * stride;
              DYFhyp(_scratch_indio) = arDYFhyp(yt, _scratch_ft, _scratch_g);
              applyCensLoss(DYFhyp, _scratch_indio, censk, yt, _scratch_limitT,
                            _scratch_ftAr, _scratch_gAr);
            }
          } else if (distribution == 2) {
            for (int k = 0; k < nmc; k++) {
              vec fk = fHyp.subvec(k * ntotal, (k + 1) * ntotal - 1);
              uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
              DYFhyp(indio_k) = -y % log(fk) + fk;
            }
          } else if (distribution == 3) {
            for (int k = 0; k < nmc; k++) {
              vec fk = fHyp.subvec(k * ntotal, (k + 1) * ntotal - 1);
              uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
              DYFhyp(indio_k) = -y % log(fk) - (1 - y) % log(1 - fk);
            }
          } else if (distribution == 4) {
            genLikDYF(fHyp, indio, DYFhyp);
          }
          LyRow.col(mHyp) = sum(DYFhyp, 0).t();
        }
        current_saem_state->_saemMixest = 0;
        mixPostFromRows(LyRow);

        // Leaspy-style prior-only responsibility (cf. mixWeights' joint obs+prior NLL): weights
        // the variance update by prior-deviation alone, since an unmatched column stays near its prior.
        if (omegaShareSubpop.n_elem == (unsigned int)nphi1) {
          mat priorPenalty(N, nMix, fill::zeros);
          bool anyOwned = false;
          for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
            unsigned int subpop = omegaShareSubpop(c);
            if (subpop < 1 || subpop > (unsigned int)nMix) continue;
            anyOwned = true;
            double v = Gamma2_phi1(c, c);
            if (!std::isfinite(v) || v <= 0) continue;
            for (int i = 0; i < N; i++) {
              double dsum = 0.0;
              for (int k = 0; k < nmc; k++) {
                dsum += phiM(i + k * N, i1(c)) - mprior_phi1(i, c);
              }
              double d = dsum / nmc;
              priorPenalty(i, subpop - 1) += 0.5 * d * d / v;
            }
          }
          if (anyOwned) {
            // Split-ETA columns' genuinely-owned column shows a *larger* prior deviation
            // (unlike leaspy's smaller-is-better case), so softmax uses max, not min.
            for (int i = 0; i < N; i++) {
              double maxP = priorPenalty(i, 0);
              for (int j = 1; j < nMix; j++) {
                if (priorPenalty(i, j) > maxP) maxP = priorPenalty(i, j);
              }
              rowvec pw(nMix);
              double sumP = 0.0;
              for (int j = 0; j < nMix; j++) {
                pw(j) = exp(priorPenalty(i, j) - maxP);
                sumP += pw(j);
              }
              if (sumP > 0.0) {
                priorWeights.row(i) = pw / sumP;
              } else {
                priorWeights.row(i).fill(1.0 / nMix);
              }
            }
          }
        }

        // on this iteration's weights, so each eta is credited to the component
        // it now serves.
        if (mixOwn0.n_elem > 0) mixShiftRecenter(gainSa);
        if (kiter < (unsigned int)niter) savePhiM(kiter, phiM);

        // AE-step: unweighted accumulation (phi doesn't vary by hypothesis, so
        // sum_m(gamma_{i,m}*phi_i) collapses to phi_i); only the residual term needs gamma weighting.
        for (int k = 0; k < nmc; k++) {
          phi.slice(k) = phiM.rows(span(k * N, (k + 1) * N - 1));

          Statphi11 += phi.slice(k).cols(i1);
          Statphi01 += phi.slice(k).cols(i0);
          mat phik = phi.slice(k);
          mat phi1k = phik.cols(i1);
          mat phi0k = phik.cols(i0);
          Statphi12 = Statphi12 + phi1k.t() * phi1k;
          Statphi02 = Statphi02 + phi0k.t() * phi0k;

          if (_mixSsr.n_elem > 0) _mixSsr.zeros();
          for (int b = 0; b < nendpnt; b++) {
            double resk = 0.0;
            for (int mHyp = 0; mHyp < nMix; mHyp++) {
              vec fk = fsave_hyp(mHyp).subvec(k * ntotal, (k + 1) * ntotal - 1);
              fk = fk(ix_sorting);
              vec f_cur = fk(span(y_offset(b), y_offset(b+1)-1));
              vec y_cur;
              if (hasFixedObsTransform) {
                y_cur = ysTrans(span(y_offset(b), y_offset(b+1)-1));
              } else {
                y_cur = ys(span(y_offset(b), y_offset(b+1)-1));
              }
              vec censK = cens_hyp(mHyp).subvec(k * ntotal, (k + 1) * ntotal - 1);
              censK = censK(ix_sorting);
              vec limitK = limit_hyp(mHyp).subvec(k * ntotal, (k + 1) * ntotal - 1);
              limitK = limitK(ix_sorting);
              // #916: data augmentation -- replace censored (M3/M4) rows with a
              // simulated draw before building the residual SSR below.
              y_cur = augmentCensY(b, f_cur, y_cur,
                                    censK(span(y_offset(b), y_offset(b+1)-1)),
                                    limitK(span(y_offset(b), y_offset(b+1)-1)),
                                    (int)kiter, k, mHyp);
              resk += arResk(b, f_cur, y_cur, mHyp, statz[b]);
            }
            statr[b] += resk;
            resy(b, k) = resk;
            // the FIM scores this draw at its own responsibilities (#2308)
            if (mixFimDraws() && _mixSsr.n_elem > 0) resy(b, k) = mixDrawSsr(k, b);
          }

          mat dphi1k = phi1k - mprior_phi1;
          mat dphi0k = phi0k - mprior_phi0;
          vec sdg1 = sum(dphi1k % dphi1k, 0).t() / gamma2_phi1;
          mat Md1 = (IGamma2_phi1 * (dphi1k.t() * Mcovariables)).t();
          mat Md0 = (IGamma2_phi0 * (dphi0k.t() * Mcovariables)).t();
          vec d1_mu_phi1 = Md1(ind_cov1);
          vec d1_mu_phi0 = Md0(ind_cov0);
          vec d1_loggamma2_phi1 = 0.5 * sdg1 - 0.5 * N;
          vec d1_logsigma2(nResidEp);
          fillResidLogSigma2(k, resy, d1_logsigma2, d2logk);
          vec d1logk = join_cols(join_cols(d1_mu_phi1, d1_mu_phi0),
                                 join_cols(d1_loggamma2_phi1, d1_logsigma2, vec(nMixP, fill::zeros)));
          mixProbScore(k, d1logk, d2logk);
          // msaem: every component reads the one trajectory (rows of chain k only)
          mixShiftScore(0, k, [&](unsigned int) -> const mat & { return phi1k; }, d1logk, d2logk);
          D1 = D1 + d1logk;
          D11 = D11 + d1logk * d1logk.t();
          // one trajectory: only shared-eta theta and residual scores vary by label
          if (k == 0 && mixFimDraws()) _mixFimDrawsN++;
          mixLabelScoreVar(0, k, [&](unsigned int) -> const mat & { return phi1k; },
                           [&](unsigned int) -> const mat & { return phi0k; }, D11);

          vec w2phi = -0.5 * sdg1;
          for (int j = 0, l = 0; j < nphi1; j++) {
            for (unsigned int jj = 0; jj < pc1(j); jj++) {
              double temp = -dot(COV1.col(l), dphi1k.col(j)) / gamma2_phi1(j);
              d2logk(l, nlambda + j) = temp;
              d2logk(nlambda + j, l) = temp;
              l = l + 1;
            }
            d2logk(nlambda + j, nlambda + j) = w2phi(j);
          }
          D2 = D2 + d2logk;
        }
      } else if (nMix > 1) {
        field<mat> DYF_mix(nMix);
        field<vec> U_y_mix(nMix);

        // mixProbMethod="regress": membership is fixed, so run the S-step ONCE
        // (jMix=0) with each subject solved under its own component via the
        // per-subject mixest regressor (mx.optM["mixest"], _saemMixest kept 0),
        // then fan the result out to every component below.  The soft-EM path
        // runs one full per-component chain per component.
        int nMixLoop = mixProbRegress ? 1 : nMix;
        for (int jMix = 0; jMix < nMixLoop; jMix++) {
          if (!mixProbRegress) current_saem_state->_saemMixest = jMix + 1;

          mat &cur_phiM = phiM_mix(jMix);
          vec &cur_fsave = fsave_mix(jMix);
          vec &cur_cens = cens_mix(jMix);
          vec &cur_limit = limit_mix(jMix);

          mat &cur_DYF = DYF_mix(jMix);
          cur_DYF.zeros(mlen, nM);

          // Re-solve the chain's current state: the M-step resets the phi0
          // columns to the population value (and regress solves each subject
          // under its own component), so the cached predictions are stale and
          // a stale U_y can freeze the chain at a state that no longer fits.
          {
            mat curMat = user_fn(cur_phiM, mixProbRegress ? mx.evtM : evt,
                                 mixProbRegress ? mx.optM : optM);
            cur_fsave = curMat.col(0);
            cur_cens = curMat.col(1);
            cur_limit = curMat.col(2);
          }
          vec f = cur_fsave;

          if (distribution == 1) {
            vec yt = hasFixedObsTransform ? yTrans : y;
            if (!hasFixedObsTransform) {
              for (int i = ntotal; i--;) {
                int cur = ix_endpnt(i);
                yt(i) = _powerD(y(i), lambda(cur), yj(cur), low(cur), hi(cur));
              }
            }
            const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
            for (int k = 0; k < nmc; k++) {
              int obs_start = k * ntotal;
              vec fk = f.subvec(obs_start, obs_start + ntotal - 1);
              const vec censk = cur_cens.subvec(obs_start, obs_start + ntotal - 1);
              const vec limitk = cur_limit.subvec(obs_start, obs_start + ntotal - 1);
              _scratch_ft = fk;
              _scratch_limitT = limitk;
              for (int i = ntotal; i--;) {
                int cur = ix_endpnt(i);
                _scratch_limitT(i) = _powerD(limitk(i), lambda(cur), yj(cur), low(cur), hi(cur));
                _scratch_ft(i) = _powerD(fk(i), lambda(cur), yj(cur), low(cur), hi(cur));
                _scratch_ftT(i) = handleF(propT(cur), _scratch_ft(i), fk(i), false, true);
              }
              saemFormG(_scratch_g, vecares, vecbres, _scratch_ftT, veccres, vecaddProp);
              saemFoceiSdVec(_scratch_g);
              _scratch_g.elem(find(_scratch_g == 0.0)).fill(1.0);
              _scratch_g.elem(find(_scratch_g < double_xmin)).fill(double_xmin);
              _scratch_g.elem(find(_scratch_g > xmax)).fill(xmax);
              _scratch_indio = indio + (arma::uword)k * stride;
              cur_DYF(_scratch_indio) = arDYFhyp(yt, _scratch_ft, _scratch_g);
              applyCensLoss(cur_DYF, _scratch_indio, censk, yt, _scratch_limitT,
                            _scratch_ftAr, _scratch_gAr);
            }
          } else if (distribution == 2) {
            for (int k = 0; k < nmc; k++) {
              vec fk = f.subvec(k * ntotal, (k + 1) * ntotal - 1);
              uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
              cur_DYF(indio_k) = -y % log(fk) + fk;
            }
          } else if (distribution == 3) {
            for (int k = 0; k < nmc; k++) {
              vec fk = f.subvec(k * ntotal, (k + 1) * ntotal - 1);
              uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
              cur_DYF(indio_k) = -y % log(fk) - (1 - y) % log(1 - fk);
            }
          } else if (distribution == 4) {
            genLikDYF(f, indio, cur_DYF);
          }

          vec U_y = sum(cur_DYF, 0).t();
          penAddSubj(cur_phiM, U_y);

          if (nphi1 > 0) {
            vec U_phi;
            do_mcmc(1, nu1, mx, mphi1, cur_DYF, cur_phiM, U_y, U_phi, cur_fsave, cur_cens, cur_limit, (int)kiter, jMix + 1);
            mat dphi = cur_phiM.cols(i1) - mphi1.mprior_phiM;
            U_phi = 0.5 * sum(dphi % (dphi * IGamma2_phi1), 1);
            do_mcmc(2, nu2, mx, mphi1, cur_DYF, cur_phiM, U_y, U_phi, cur_fsave, cur_cens, cur_limit, (int)kiter, jMix + 1);
            do_mcmc(3, nu3, mx, mphi1, cur_DYF, cur_phiM, U_y, U_phi, cur_fsave, cur_cens, cur_limit, (int)kiter, jMix + 1);
          }
          if (mphi0.nphi > 0) {
            vec U_phi;
            do_mcmc(1, nu1, mx, mphi0, cur_DYF, cur_phiM, U_y, U_phi, cur_fsave, cur_cens, cur_limit, (int)kiter, jMix + 1);
            mat dphi = cur_phiM.cols(mphi0.i) - mphi0.mprior_phiM;
            U_phi = 0.5 * sum(dphi % (dphi * mphi0.IGamma2_phi), 1);
            do_mcmc(2, nu2, mx, mphi0, cur_DYF, cur_phiM, U_y, U_phi, cur_fsave, cur_cens, cur_limit, (int)kiter, jMix + 1);
            do_mcmc(3, nu3, mx, mphi0, cur_DYF, cur_phiM, U_y, U_phi, cur_fsave, cur_cens, cur_limit, (int)kiter, jMix + 1);
          }

          // Joint NLL (U_y + U_phi) for mixture weights: U_y alone is insufficient since MCMC
          // adapts eta to fit every component equally; the prior penalty U_phi (Mahalanobis
          // distance from the component mean) is what discriminates the true component.
          {
            vec joint_nll(N * nmc);
            // With split ETAs the component's density covers only its own etas (the
            // shared ones and its split ones; another component's split eta integrates
            // out), with its normalizing constant, or a component whose variance grows
            // pays nothing for it and takes over the subjects of the others.
            uvec ownCols;
            mat ownIG;
            double ownLogDet = 0.0;
            bool splitPrior = nphi1 > 0 && omegaShareSubpop.n_elem == (unsigned int)nphi1;
            if (splitPrior) {
              ownCols = find(omegaShareSubpop == 0 || omegaShareSubpop == (unsigned int)(jMix + 1));
              if (ownCols.n_elem > 0) {
                mat G = Gamma2_phi1.submat(ownCols, ownCols);
                double sgn;
                if (inv_sympd(ownIG, G)) {
                  log_det(ownLogDet, sgn, G);
                } else {
                  splitPrior = false;
                }
              }
            }
            for (int k = 0; k < nmc; k++) {
              // Observation loss of this MCMC sample (rows i + k*N for each
              // subject).  do_mcmc leaves the LAST candidate's loss in cur_DYF
              // for every row, accepted or not; U_y is the kept state's (#1296).
              for (int i = 0; i < N; i++) {
                joint_nll(i + k * N) = U_y(i + k * N);
              }
              // mprior_phiM is already restricted to i1/i0 columns (see set_mcmcphi()), so it
              // must not be column-indexed again; slice the k-th row-block via .rows() to avoid
              // a full deep copy of cur_phiM.
              if (nphi1 > 0) {
                mat block1     = cur_phiM.rows(k * N, (k + 1) * N - 1);
                mat phi1_k     = block1.cols(i1);
                mat prior1_k   = mphi1.mprior_phiM.rows(k * N, (k + 1) * N - 1);
                mat dphi1_k    = phi1_k - prior1_k;
                vec uphi1_k;
                if (splitPrior) {
                  uphi1_k = zeros<vec>(N);
                  if (ownCols.n_elem > 0) {
                    mat d = dphi1_k.cols(ownCols);
                    uphi1_k = 0.5 * sum(d % (d * ownIG), 1) + 0.5 * ownLogDet;
                  }
                } else {
                  uphi1_k = 0.5 * sum(dphi1_k % (dphi1_k * IGamma2_phi1), 1);
                }
                for (int i = 0; i < N; i++) joint_nll(i + k * N) += uphi1_k(i);
              }
              if (mphi0.nphi > 0) {
                mat block0     = cur_phiM.rows(k * N, (k + 1) * N - 1);
                mat phi0_k     = block0.cols(mphi0.i);
                mat prior0_k   = mphi0.mprior_phiM.rows(k * N, (k + 1) * N - 1);
                mat dphi0_k    = phi0_k - prior0_k;
                vec uphi0_k    = 0.5 * sum(dphi0_k % (dphi0_k * mphi0.IGamma2_phi), 1);
                for (int i = 0; i < N; i++) joint_nll(i + k * N) += uphi0_k(i);
              }
            }
            U_y_mix(jMix) = joint_nll;
          }
          // cur_fsave already tracks cur_phiM: do_mcmc() copies each accepted
          // proposal's predictions, and the state was re-solved above
        }
        current_saem_state->_saemMixest = 0;

        // Fixed membership: fan the single solved chain out to every component
        // so the downstream AE-step / sufficient-stat accumulation (which sums
        // mixWeights(i,j)*phiM_mix(j)) sees each subject's one solve under a 0/1
        // weight.  Copy phi/fsave/cens/limit from component 0.
        if (mixProbRegress) {
          for (int j = 1; j < nMix; j++) {
            phiM_mix(j) = phiM_mix(0);
            fsave_mix(j) = fsave_mix(0);
            cens_mix(j) = cens_mix(0);
            limit_mix(j) = limit_mix(0);
          }
        }

        // Compute posterior weights a_ji (soft-EM only; regress keeps the fixed
        // 0/1 mixWeights and only ran one component's chain, so U_y_mix(1..) are
        // empty and must not be read).
        if (!mixProbRegress) {
        mat L_ji(N, nMix);
        for (int j = 0; j < nMix; j++) {
          const vec &U_y_j = U_y_mix(j);
          for (int i = 0; i < N; i++) {
            double sum_L = 0.0;
            for (int k = 0; k < nmc; k++) {
              sum_L += U_y_j(i + k * N);
            }
            L_ji(i, j) = sum_L / nmc;
          }
        }

        for (int i = 0; i < N; i++) {
          double min_L = L_ji(i, 0);
          for (int j = 1; j < nMix; j++) {
            if (L_ji(i, j) < min_L) min_L = L_ji(i, j);
          }
          rowvec w_i(nMix);
          double sum_w = 0.0;
          for (int j = 0; j < nMix; j++) {
            w_i(j) = mixProb(j) * exp(min_L - L_ji(i, j));
            sum_w += w_i(j);
          }
          if (sum_w > 0.0) {
            mixWeights.row(i) = w_i / sum_w;
          } else {
            mixWeights.row(i) = mixProb.t();
          }
        }
        }

        if (mixOwn0.n_elem > 0) mixShiftRecenter(gainSa);
        if (DEBUG > 0) Rcout << "mcmc successful (mixture)\n";

        mat phiM_weighted(N * nmc, nphi, fill::zeros);
        for (int jMix = 0; jMix < nMix; jMix++) {
          for (int row = 0; row < N * nmc; row++) {
            int i_subj = row % N;
            phiM_weighted.row(row) += mixWeights(i_subj, jMix) * phiM_mix(jMix).row(row);
          }
        }
        if (kiter < (unsigned int)niter) savePhiM(kiter, phiM_weighted);
        for (int k = 0; k < nmc; k++) {
          phi.slice(k) = phiM_weighted.rows(span(k * N, (k + 1) * N - 1));
        }

        // Integration / sufficient stats accumulation for nMix > 1
        field<mat> phi1_mix(nMix);
        field<mat> phi0_mix(nMix);
        for (int j = 0; j < nMix; j++) {
          phi1_mix(j) = phiM_mix(j).cols(i1);
          phi0_mix(j) = phiM_mix(j).cols(i0);
        }

        for (int k = 0; k < nmc; k++) {
          mat dphi1k_w(N, nphi1, fill::zeros);
          mat dphi0k_w(N, nphi0, fill::zeros);
          vec sdg1_w(nphi1, fill::zeros);
          vec sdg0_w(nphi0, fill::zeros);

          for (int i = 0; i < N; i++) {
            int row_idx = i + k * N;
            rowvec phi1_w = zeros<rowvec>(nphi1);
            rowvec phi0_w = zeros<rowvec>(nphi0);

            for (int jMix = 0; jMix < nMix; jMix++) {
              rowvec phi1_ji = phi1_mix(jMix).row(row_idx);
              rowvec phi0_ji = phi0_mix(jMix).row(row_idx);

              // Unblended per-component accumulation (no mixWeights factor) so the theta
              // M-step for mixture-owned columns isn't diluted by the other component.
              Statphi11_mix(jMix).row(i) += phi1_ji;
              Statphi12d_mix(jMix).row(i) += phi1_ji % phi1_ji;

              phi1_w += mixWeights(i, jMix) * phi1_ji;
              phi0_w += mixWeights(i, jMix) * phi0_ji;

              Statphi12 += mixWeights(i, jMix) * phi1_ji.t() * phi1_ji;
              Statphi02 += mixWeights(i, jMix) * phi0_ji.t() * phi0_ji;

              rowvec dphi1_ji = phi1_ji - mprior_phi1.row(i);
              rowvec dphi0_ji = phi0_ji - mprior_phi0.row(i);

              dphi1k_w.row(i) += mixWeights(i, jMix) * dphi1_ji;
              dphi0k_w.row(i) += mixWeights(i, jMix) * dphi0_ji;

              sdg1_w += mixWeights(i, jMix) * (dphi1_ji % dphi1_ji).t();
              sdg0_w += mixWeights(i, jMix) * (dphi0_ji % dphi0_ji).t();
            }

            Statphi11.row(i) += phi1_w;
            Statphi01.row(i) += phi0_w;
          }

          if (_mixSsr.n_elem > 0) _mixSsr.zeros();
          for (int b = 0; b < nendpnt; b++) {
            double resk = 0.0;
            for (int jMix = 0; jMix < nMix; jMix++) {
              vec fk = fsave_mix(jMix).subvec(k * ntotal, (k + 1) * ntotal - 1);
              fk = fk(ix_sorting);
              vec f_cur = fk(span(y_offset(b), y_offset(b+1)-1));
              vec y_cur;
              if (hasFixedObsTransform) {
                y_cur = ysTrans(span(y_offset(b), y_offset(b+1)-1));
              } else {
                y_cur = ys(span(y_offset(b), y_offset(b+1)-1));
              }
              vec censK = cens_mix(jMix).subvec(k * ntotal, (k + 1) * ntotal - 1);
              censK = censK(ix_sorting);
              vec limitK = limit_mix(jMix).subvec(k * ntotal, (k + 1) * ntotal - 1);
              limitK = limitK(ix_sorting);
              // #916: data augmentation -- replace censored (M3/M4) rows with a
              // simulated draw before building the residual SSR below.
              y_cur = augmentCensY(b, f_cur, y_cur,
                                    censK(span(y_offset(b), y_offset(b+1)-1)),
                                    limitK(span(y_offset(b), y_offset(b+1)-1)),
                                    (int)kiter, k, jMix);
              resk += arResk(b, f_cur, y_cur, jMix, statz[b]);
            }
            statr[b] += resk;
            resy(b, k) = resk;
          }

          vec sdg1 = sdg1_w / gamma2_phi1;
          mat Md1 = (IGamma2_phi1 * (dphi1k_w.t() * Mcovariables)).t();
          mat Md0 = (IGamma2_phi0 * (dphi0k_w.t() * Mcovariables)).t();
          vec d1_mu_phi1 = Md1(ind_cov1);
          vec d1_mu_phi0 = Md0(ind_cov0);
          vec d1_loggamma2_phi1 = 0.5 * sdg1 - 0.5 * N;
          vec d1_logsigma2(nResidEp);
          fillResidLogSigma2(k, resy, d1_logsigma2, d2logk);
          vec d1logk = join_cols(join_cols(d1_mu_phi1, d1_mu_phi0),
                                 join_cols(d1_loggamma2_phi1, d1_logsigma2, vec(nMixP, fill::zeros)));
          mixProbScore(k, d1logk, d2logk);
          mixShiftScore(k, k, [&](unsigned int j) -> const mat & { return phi1_mix(j); },
                        d1logk, d2logk);
          D1 = D1 + d1logk;
          D11 = D11 + d1logk * d1logk.t();
          mixLabelScoreVar(k, k, [&](unsigned int j) -> const mat & { return phi1_mix(j); },
                           [&](unsigned int j) -> const mat & { return phi0_mix(j); }, D11);

          vec w2phi = -0.5 * sdg1;
          for (int j = 0, l = 0; j < nphi1; j++) {
            for (unsigned int jj = 0; jj < pc1(j); jj++) {
              double temp = -dot(COV1.col(l), dphi1k_w.col(j)) / gamma2_phi1(j);
              d2logk(l, nlambda + j) = temp;
              d2logk(nlambda + j, l) = temp;
              l = l + 1;
            }
            d2logk(nlambda + j, nlambda + j) = w2phi(j);
          }
          D2 = D2 + d2logk;
        }
        for (int k = 0; k < nmc; k++) {
          vec fk_w(ntotal, fill::zeros);
          for (int jMix = 0; jMix < nMix; jMix++) {
            vec fk_j = fsave_mix(jMix).subvec(k * ntotal, (k + 1) * ntotal - 1);
            fk_j = fk_j(ix_sorting);
            for (int i = 0; i < ntotal; i++) {
              int idx_orig = ix_sorting(i);
              int i_subj = obs_subject(idx_orig);
              fk_w[i] += mixWeights(i_subj, jMix) * fk_j[i];
            }
          }
          fsM = join_cols(fsM, fk_w);
        }
      } else {
        vec f = fsave;
        fsave = f;
        if (distribution == 1){
          // Build yt once: does not depend on chain index k
          vec yt = hasFixedObsTransform ? yTrans : y;
          if (!hasFixedObsTransform) {
            for (int i = ntotal; i--;) {
              int cur = ix_endpnt(i);
              yt(i) = _powerD(y(i), lambda(cur), yj(cur), low(cur), hi(cur));
            }
          }
          const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
          for (int k = 0; k < nmc; k++) {
            int obs_start = k * ntotal;
            vec fk = f.subvec(obs_start, obs_start + ntotal - 1);
            const vec censk = cens.subvec(obs_start, obs_start + ntotal - 1);
            const vec limitk = limit.subvec(obs_start, obs_start + ntotal - 1);
            _scratch_ft = fk;
            _scratch_limitT = limitk;
            for (int i = ntotal; i--;) {
              int cur = ix_endpnt(i);
              _scratch_limitT(i) = _powerD(limitk(i), lambda(cur), yj(cur), low(cur), hi(cur));
              _scratch_ft(i) = _powerD(fk(i), lambda(cur), yj(cur), low(cur), hi(cur));
              _scratch_ftT(i) = handleF(propT(cur), _scratch_ft(i), fk(i), false, true);
            }
            saemFormG(_scratch_g, vecares, vecbres, _scratch_ftT, veccres, vecaddProp);
            saemFoceiSdVec(_scratch_g);
            _scratch_g.elem(find(_scratch_g == 0.0)).fill(1.0);
            _scratch_g.elem(find(_scratch_g < double_xmin)).fill(double_xmin);
            _scratch_g.elem(find(_scratch_g > xmax)).fill(xmax);
            _scratch_indio = indio + (arma::uword)k * stride;
            DYF(_scratch_indio) = arDYFhyp(yt, _scratch_ft, _scratch_g);
            applyCensLoss(DYF, _scratch_indio, censk, yt, _scratch_limitT,
                          _scratch_ftAr, _scratch_gAr);
          }
        } else if (distribution == 2){
          for (int k = 0; k < nmc; k++) {
            vec fk = f.subvec(k * ntotal, (k + 1) * ntotal - 1);
            uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
            DYF(indio_k) = -y % log(fk) + fk;
          }
        } else if (distribution == 3) {
          for (int k = 0; k < nmc; k++) {
            vec fk = f.subvec(k * ntotal, (k + 1) * ntotal - 1);
            uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
            DYF(indio_k) = -y % log(fk) - (1 - y) % log(1 - fk);
          }
        } else if (distribution == 4) {
          // General log-likelihood endpoint (ll() ~ expr): the model returns the
          // per-observation log-likelihood as its prediction (rx_pred_ ~ <ll>), so
          // the observation loss is simply -ll and the standard RWM kernels run
          // unchanged.  Reachable for est="saem" when .saemGeneralLik(ui) is true
          // (the transform-normal assertion is skipped for such a model).
          // This computes U_y, the CURRENT state's reference likelihood every
          // do_mcmc call below is scored against -- it needs the identical
          // sentinel-inversion/ceiling clamp do_mcmc's own case 4 applies (see
          // its comment), or a bad/NaN solve at the CURRENT phi (e.g. right at
          // kiter=0, before any exploration has adapted the state) makes U_y
          // itself an artificially huge NEGATIVE ("great") reference, which
          // either traps the chain there or makes every subsequent acceptance
          // test's deltu meaningless (both sides dominated by the same
          // ~-1e99 sentinel).
          genLikDYF(f, indio, DYF);
        }
        else {
          RSprintf("unknown distribution (id=%d)\n", distribution);
          return;
        }
        //U_y is a vec of subject llik; summed over obs for each subject
        vec U_y=sum(DYF, 0).t();
        penAddSubj(phiM, U_y);

        if(nphi1>0) {
          vec U_phi;
          do_mcmc(1, nu1, mx, mphi1, DYF, phiM, U_y, U_phi, fsave, cens, limit, (int)kiter);
          mat dphi = phiM.cols(i1)-mphi1.mprior_phiM;
          U_phi    = 0.5*sum(dphi%(dphi*IGamma2_phi1),1);
          if (nuMass > 0 && massN >= massStart) {
            do_mcmc(4, kiter == 0 ? nuFirst * nuMass : nuMass, mx, mphi1, DYF, phiM, U_y, U_phi,
                    fsave, cens, limit, (int)kiter);
          }
          do_mcmc(2, nu2, mx, mphi1, DYF, phiM, U_y, U_phi, fsave, cens, limit, (int)kiter);
          do_mcmc(3, nu3, mx, mphi1, DYF, phiM, U_y, U_phi, fsave, cens, limit, (int)kiter);
        }
        if(mphi0.nphi>0) {
          vec U_phi;
          do_mcmc(1, nu1, mx, mphi0, DYF, phiM, U_y, U_phi, fsave, cens, limit, (int)kiter);
          mat dphi = phiM.cols(mphi0.i)-mphi0.mprior_phiM;
          U_phi    = 0.5*sum(dphi%(dphi*mphi0.IGamma2_phi),1);
          do_mcmc(2, nu2, mx, mphi0, DYF, phiM, U_y, U_phi, fsave, cens, limit, (int)kiter);
          do_mcmc(3, nu3, mx, mphi0, DYF, phiM, U_y, U_phi, fsave, cens, limit, (int)kiter);
        }
        if (DEBUG>0) Rcout << "mcmc successful\n";
        // close this iteration's mixing diagnostics, after the whole MCMC
        // block, so they describe the chain the M-step is about to use
        mcmcCloseIter(kiter, (unsigned int)(niter + nSaCov), phiM);
        if (kiter < (unsigned int)niter) savePhiM(kiter, phiM);
        massUpdate(phiM);

        //integration
        for(int k=0; k<nmc; k++) {
          phi.slice(k)=phiM.rows(span(k*N, (k+1)*N-1));

          Statphi11 += phi.slice(k).cols(i1);
          Statphi01 += phi.slice(k).cols(i0);
          mat phik=phi.slice(k);
          mat phi1k=phik.cols(i1);
          mat phi0k=phik.cols(i0);
          Statphi12=Statphi12+phi1k.t()*phi1k;
          Statphi02=Statphi02+phi0k.t()*phi0k;

          vec fk = fsave(span(k*ntotal, (k+1)*ntotal-1));
          fk = fk(ix_sorting);    //sorted by endpnt
          fsM = join_cols(fsM, fk);
          // vec resid_all(ys.size());// = ys - fk;
          vec censK = cens.subvec(k*ntotal, (k+1)*ntotal-1);
          censK = censK(ix_sorting);
          vec limitK = limit.subvec(k*ntotal, (k+1)*ntotal-1);
          limitK = limitK(ix_sorting);
          vec gk, y_cur, f_cur;
          double ft, fa;
          //loop thru endpoints here
          // general log-likelihood (distribution==4) has no residual error, so
          // skip the residual SSR accumulation entirely (fsM above is kept for
          // downstream predictions)
          if (distribution != 4)
          for(int b=0; b<nendpnt; ++b) {
            if (hasFixedObsTransform) {
              y_cur = ysTrans(span(y_offset(b), y_offset(b+1)-1));
            } else {
              y_cur = ys(span(y_offset(b), y_offset(b+1)-1));
            }
            f_cur = fk(span(y_offset(b), y_offset(b+1)-1));
            // #916: data augmentation -- replace censored (M3/M4) rows with a
            // simulated draw before building the residual SSR below.
            y_cur = augmentCensY(b, f_cur, y_cur,
                                  censK(span(y_offset(b), y_offset(b+1)-1)),
                                  limitK(span(y_offset(b), y_offset(b+1)-1)),
                                  (int)kiter, k, -1);
            vec resid(y_cur.size());
            for (int i = y_cur.size(); i--;){
              resid(i) = y_cur[i];
              if (std::isnan(resid(i))) {
                Rcpp::stop(_("NaN in data or transformed data; please check transformation/data"));
              }
              ft = _powerD(f_cur[i], lambda(b), yj(b), low(b), hi(b));
              resid(i) -=  ft;
              if (res_mod(b) == rmProp && !arActive(b) &&
                  saemPropZeroRow(propT(b), ft, f_cur[i])) {
                resid(i) = 0.0;
                statz[b] += 1.0;
                continue;
              }
              if (res_mod(b) == rmProp) {
                fa = handleF(propT(b), ft, f_cur[i], true, true);
                if (fa <= double_xmin) {
                  fa = 1;
                }
                resid(i) = resid(i)/fa;
              }
              resid(i) /= resWAt(ix_sorting(y_offset(b) + i));
            }

            if (arActive(b)) {
              // AR(1): whitened SSR + accumulate residual pairs for arUpdateCor
              resk = arResk(b, f_cur, y_cur, -1, statz[b]);
            } else if (res_mod(b) <= rmProp) {
              resk = dot(resid, resid);
              if (resk > xmax) {
                resk = xmax;
              } else if (resk < double_xmin) {
                resk = double_xmin;
              }
            }
            else {
              resk = 1;                                              //FIXME
            }

            statr[b]=statr[b]+resk;
            resy(b, k) = resk;
          }
          if (DEBUG>1) Rcout << "star[] successful\n";

          mat dphi1k=phi1k-mprior_phi1;
          mat dphi0k=phi0k-mprior_phi0;
          vec sdg1=sum(dphi1k%dphi1k,0).t()/gamma2_phi1;
          mat Md1=(IGamma2_phi1*(dphi1k.t()*Mcovariables)).t();
          mat Md0=(IGamma2_phi0*(dphi0k.t()*Mcovariables)).t();
          vec d1_mu_phi1=Md1(ind_cov1);                              //CHK!! vec or mat
          vec d1_mu_phi0=Md0(ind_cov0);                              //CHK!! vec or mat
          vec d1_loggamma2_phi1=0.5*sdg1-0.5*N;
          // general log-likelihood (distribution==4): no residual param, so
          // nResidEp==0 and this block is empty
          vec d1_logsigma2(nResidEp);
          if (distribution != 4) fillResidLogSigma2(k, resy, d1_logsigma2, d2logk);
          vec d1logk=join_cols(d1_mu_phi1, join_cols(d1_mu_phi0, join_cols(d1_loggamma2_phi1, d1_logsigma2)));
          D1 = D1+d1logk;
          D11= D11+d1logk*d1logk.t();

          vec w2phi=-0.5*sdg1;                                       //CHK!!!
          for(int j=0, l=0; j<nphi1; j++) {
            for(unsigned int jj=0; jj<pc1(j); jj++) {
              double temp=-dot(COV1.col(l),dphi1k.col(j))/gamma2_phi1(j);
              d2logk(l,nlambda+j)=temp;
              d2logk(nlambda+j,l)=temp;
              l=l+1;
            }
            d2logk(nlambda+j,nlambda+j)=w2phi(j);
          }
          D2=D2+d2logk;
        }
      }//k
      if (DEBUG>0) Rcout << "integration successful\n";

      if (nMix > 1 && mixSampleMethod == 1 && omegaShareSubpop.n_elem == (unsigned int)nphi1) {
        // Split-ETA columns: separation can still be developing after gainSa decays
        // (same freeze-before-signal issue as mixProb), so give these columns their own
        // extended-flat schedule; non-split columns and "parallel" fits are unaffected.
        for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
          double gainUse = (omegaShareSubpop(c) >= 1) ? gainSaSplit : gainSa;
          statphi11.col(c) = statphi11.col(c) + gainUse * (Statphi11.col(c) / nmc - statphi11.col(c));
        }
      } else {
        statphi11=statphi11+gainSa*(Statphi11/nmc-statphi11);
      }
      if (nMix > 1 && mixSampleMethod == 0) {
        // Only "parallel" populates the unblended Statphi11_mix accumulator; "msaem" has a
        // single trajectory, so statphi11 above is already clean and statphi11_mix is unused.
        for (int _j = 0; _j < nMix; _j++) {
          statphi11_mix(_j) = statphi11_mix(_j) + gainSa*(Statphi11_mix(_j)/nmc - statphi11_mix(_j));
          statphi12d_mix(_j) = statphi12d_mix(_j) + gainSa*(Statphi12d_mix(_j)/nmc - statphi12d_mix(_j));
        }
      }
      statphi12=statphi12+gainSa*(Statphi12/nmc-statphi12);
      statphi01=statphi01+gainSa*(Statphi01/nmc-statphi01);
      // s_{2, k} = statphi02
      statphi02=statphi02+gainSa*(Statphi02/nmc-statphi02);
      for(int b=0; b<nendpnt; ++b) {
        statrese[b]=statrese[b]+gainSa*(statr[b]/nmc-statrese[b]);
      }

      // update parameters
      vec Plambda1, Plambda0;
      vec rhs1 = sum((D1Gamma21%(COV1.t()*statphi11)),1);
      Plambda1=inv_sympd(CGamma21)*rhs1;
      // Split-ETA mixture-owned columns (e.g. eta.cl1/eta.cl2): blended statphi11 dilutes each
      // column with the other component's uninformative draws, coupling tcl1/tcl2 and shrinking
      // apparent BSV. Override these columns' theta via responsibility-weighted regression
      // against the clean statphi11_mix -- safe only when the column has no assumed correlation
      // with any other phi1 column (else Gamma2_phi1's off-diagonal couples it back in).
      if (nMix > 1 && omegaShareSubpop.n_elem == (unsigned int)nphi1) {
        for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
          unsigned int subpop = omegaShareSubpop(c);
          if (subpop < 1 || subpop > (unsigned int)nMix) continue;
          bool diagOnly = true;
          for (unsigned int cc = 0; cc < (unsigned int)nphi1; cc++) {
            if (cc != c && covstruct1(c, cc) != 0) { diagOnly = false; break; }
          }
          if (!diagOnly) continue;
          uvec lambdaIdx = find(LCOV1.col(c) == 1);
          if (lambdaIdx.n_elem == 0) continue;
          vec w = mixWeights.col(subpop - 1);
          mat Xl = COV1.cols(lambdaIdx);
          mat XtW = Xl.t() * diagmat(w);
          mat XtWX = XtW * Xl;
          // "msaem": statphi11 is already the clean single-trajectory statistic. "parallel":
          // fall back to the unblended per-component accumulator (statphi11 there is diluted).
          vec y = (mixSampleMethod == 1) ? statphi11.col(c) : statphi11_mix(subpop - 1).col(c);
          vec XtWy = XtW * y;
          bool fixedCol = false;
          if (fixedIx1.n_elem > 0) {
            for (unsigned int li = 0; li < lambdaIdx.n_elem; li++) {
              if (any(fixedIx1 == lambdaIdx(li))) { fixedCol = true; break; }
            }
          }
          if (fixedCol) continue;
          mat XtWXi;
          if (inv_sympd(XtWXi, XtWX)) {
            Plambda1(lambdaIdx) = XtWXi * XtWy;
          }
        }
      }
      // collapsed IOV: the group's columns share one mean, so average their
      // solutions before anything downstream reads them
      if (omegaPoolMean) {
        if (_buildLambdaCol1) {
          lambdaCol1.set_size(LCOV1.n_rows);
          lambdaCol1.fill((unsigned int)nphi1);
          for (unsigned int l = 0; l < LCOV1.n_rows; ++l) {
            for (unsigned int c = 0; c < LCOV1.n_cols; ++c) {
              if (LCOV1(l, c) == 1) { lambdaCol1(l) = c; break; }
            }
          }
          _buildLambdaCol1 = false;
        }
        poolLambdaGroups(Plambda1);
      }
      if (fixedIx1.n_elem>0) {
        Plambda1(fixedIx1) = MCOV1(jcov1(fixedIx1));
      }
      if (hasLambda1Bounds()) {
        // a re-fit would undo the mixture and pooled-mean overrides above
        uvec all1 = arma::regspace<uvec>(0, static_cast<arma::uword>(nlambda1) - 1);
        lambda1Bound(Plambda1, CGamma21, rhs1, all1, fixedIx1,
                     nMix <= 1 && !omegaPoolMean);
      }
      if (nphi0>0) {
        vec rhs0 = sum((D1Gamma20%(COV0.t()*statphi01)),1);
        Plambda0=inv_sympd(CGamma20)*rhs0;
        if (fixedIx0.n_elem>0) {
          Plambda0(fixedIx0) = MCOV0(jcov0(fixedIx0));
        }
        // the shared-eta component thetas follow their recentering exactly
        for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
          Plambda0(mixOwnLam0(o)) = mixOwnTheta(o);
          statphi01.col(mixOwn0(o)).fill(mixOwnTheta(o));
        }
        MCOV0(jcov0)=Plambda0;
      }
      penMstep(Plambda1, CGamma21, fixedIx1, ilambda1);
      if (omegaPoolMean && nlmixrPenNPop() > 0) poolLambdaGroups(Plambda1);
      if (nlmixrPenNPop() > 0 && hasLambda1Bounds()) {
        uvec all1 = arma::regspace<uvec>(0, static_cast<arma::uword>(nlambda1) - 1);
        lambda1Bound(Plambda1, CGamma21, rhs1, all1, fixedIx1, false);
      }
      MCOV1(jcov1)=Plambda1;
      // Phase 4 (SAEM general-likelihood theta plan): once the direct phi1
      // Laplace optimizer owns phi1 (kiter>=niter_phi0 -- the same
      // past-burn-in threshold phi0's own regress mode uses), do NOT
      // overwrite mprior_phi1 with the stochastic sampled-mean update --
      // mirrors skipStochPhi0 exactly.  Only for a general-lik fit whose
      // phi1 map resolved AND innerHess2 built (_saemPhi1PoolReady); every other
      // fit's mprior_phi1 update is completely unchanged.  Row-level
      // phiM/eta values do_mcmc already holds are untouched either way.
      bool skipStochPhi1 = _saemPhi1PoolReady && (kiter >= (unsigned int)niter_phi0);
      if (!skipStochPhi1) {
        mprior_phi1=COV1*MCOV1;
      } else if (pseudoIx1.n_elem > 0) {
        // Refining a temporary eta's mu here splits the sampler's prior mean from
        // the reported theta and keeps its omega from shrinking.
        mat mp = COV1*MCOV1;
        for (unsigned int j = 0; j < pseudoIx1.n_elem; ++j) {
          if (pseudoIx1(j) < (unsigned int)nphi1) mprior_phi1.col(pseudoIx1(j)) = mp.col(pseudoIx1(j));
        }
      }
      // nonMuTheta="regress": once the direct phi0 optimizer owns phi0
      // (kiter>=niter_phi0), do NOT overwrite mprior_phi0 with the stochastic
      // sampled-mean update -- that fights the optimizer and lets phi0 drift.
      // The optimizer result from the previous iteration persists as the seed.
      bool skipStochPhi0 = nonMuThetaRegress && (distribution != 4) &&
        (kiter >= (unsigned int)phi0RefineStart);
      if (!skipStochPhi0) {
        mprior_phi0=COV0*MCOV0;
      }
      if (_saemPhi1PoolReady && kiter >= (unsigned int)niter_phi0 &&
          (kiter - (unsigned int)niter_phi0) % (unsigned int)phi1ThetaEvery == 0) {
        refinePhi1Lik();
      }
      // once the pooled refinement owns phi1 the model runs at mprior_phi1, so
      // report that rather than the sampled-mean update
      if (_saemPhi1PoolReady && kiter >= (unsigned int)niter_phi0) {
        vec mcov1Fixed;
        if (fixedIx1.n_elem > 0) mcov1Fixed = vec(MCOV1(jcov1(fixedIx1)));
        phi1BackSolveMCOV();
        if (fixedIx1.n_elem > 0) MCOV1(jcov1(fixedIx1)) = mcov1Fixed;
        Plambda1 = MCOV1(jcov1);
      }
      // The sampled-mean update above only weakly informs fixed-effect-only
      // (phi0) parameters, so once the SA/variance-shrinkage phase has begun,
      // refine them by a direct bounded optimization with the ODE states frozen
      // (saemix ind.fix10).  Enabled for general log-likelihood models
      // (distribution==4) and, via nonMuTheta="regress", for normal models --
      // keeping non-mu thetas as directly-optimized, bound-respecting regressors
      // instead of stochastic phi0 draws.
      // nonMuThetaEvery>1 refines only every k-th iteration; mprior_phi0 holds its
      // last refined value in between (the SA step gainSa moves it a fraction
      // of one optimizer step anyway, so refining every iteration buys little).
      if ((distribution == 4 || nonMuThetaRegress) &&
          nphi0 > 0 && kiter >= (unsigned int)phi0RefineStart &&
          (kiter - (unsigned int)phi0RefineStart) % (unsigned int)nonMuThetaEvery == 0) {
        refinePhi0Lik();
      }
      {
        // nonCenteredPhase 1: burn-in only (gain 1); the EM phase stays plain SAEM
        const bool ncPhaseOk = (nonCenteredPhase == 0) || (gainSa >= 1.0);
        const bool ncOk = ncPhaseOk && nMix <= 1 && gainSa > 0.0 &&
          (distribution == 1 || distribution == 4);
        if (muNonCentered && ncOk) muNonCenteredStep(gainSa);
        if (omegaNonCentered && ncOk) omegaNonCenteredStep(gainSa);
        // the steps moved the chains: the next E-step scores the current state
        // from the cached predictions, so they must follow phiM
        if (_phi1Shifted) {
          _phi1Shifted = false;
          mat fr = user_fn(phiM, evt, optM);
          fsave = fr.col(0);
          cens = fr.col(1);
          limit = fr.col(2);
        }
      }
      // once the refinement owns phi0 the model runs at mprior_phi0, so report
      // that rather than the pre-refinement regression estimate
      if ((distribution == 4 || nonMuThetaRegress) &&
          nphi0 > 0 && kiter >= (unsigned int)phi0RefineStart) {
        vec mcov0Fixed;
        if (fixedIx0.n_elem > 0) mcov0Fixed = vec(MCOV0(jcov0(fixedIx0)));
        phi0BackSolveMCOV(mcov0Fixed);
        Plambda0 = MCOV0(jcov0);
      }
      mprior_phi0.set_size(N, nphi0);                              // deal w/ nphi0=0
      if (nphi0 > 0) {
        const mat phi0New = repmat(mprior_phi0, nmc, 1);
        const bool phi0Moved = any(vectorise(phiM.cols(i0) != phi0New));
        phiM.cols(i0) = phi0New;
        if (nMix > 1) {
          for (int jMix = 0; jMix < nMix; jMix++) {
            phiM_mix(jMix).cols(i0) = repmat(mprior_phi0, nmc, 1);
          }
        } else if (phi0Moved) {
          // the next E-step scores the current state from fsave,
          // so it must follow phiM
          mat fr = user_fn(phiM, evt, optM);
          const uword n = std::min(fr.n_rows, fsave.n_elem);
          if (n > 0) {
            const double d = max(abs(fsave.head(n) - fr.col(0).head(n)));
            _saemFsaveDrift = std::max(_saemFsaveDrift, d);
          }
          fsave = fr.col(0);
          cens = fr.col(1);
          limit = fr.col(2);
          _saemFsaveRefreshN++;
        }
      }

      mat G1=(statphi12+mprior_phi1.t()*mprior_phi1- statphi11.t()*mprior_phi1 - mprior_phi1.t()*statphi11)/N;
      // moment count behind each G1 diagonal (0: all N subjects)
      g1Count.zeros(nphi1);

      // "msaem" only: G1 above divides by all N uniformly, diluting a split-ETA column's
      // BSV with subjects who rarely belong to that column's component. Override with a
      // responsibility-weighted sample variance around the prior mean (same diagOnly
      // separability argument as the theta override above).
      if (nMix > 1 && mixSampleMethod == 1 && omegaShareSubpop.n_elem == (unsigned int)nphi1) {
        for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
          unsigned int subpop = omegaShareSubpop(c);
          if (subpop < 1 || subpop > (unsigned int)nMix) continue;
          bool diagOnly = true;
          for (unsigned int cc = 0; cc < (unsigned int)nphi1; cc++) {
            if (cc != c && covstruct1(c, cc) != 0) { diagOnly = false; break; }
          }
          if (!diagOnly) continue;
          if (Gamma2_phi1fixed == 1 && any(Gamma2_phi1fixedIx == c * nphi1 + c)) continue;
          vec w = priorWeights.col(subpop - 1);
          double sumW = arma::sum(w);
          if (sumW <= 0.0) continue;
          vec dev = statphi11.col(c) - mprior_phi1.col(c);
          G1(c, c) = arma::sum(w % (dev % dev)) / sumW;
          g1Count(c) = sumW;
        }
      }

      // "parallel": a split-ETA column's BSV from its own component's chain, weighted by
      // responsibility.  The blended G1 above also takes the column from subjects of the
      // other components, whose own chain moves this eta to fit them; that inflates the
      // variance until the prior no longer tells the components apart.
      if (nMix > 1 && mixSampleMethod == 0 && omegaShareSubpop.n_elem == (unsigned int)nphi1) {
        for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
          unsigned int subpop = omegaShareSubpop(c);
          if (subpop < 1 || subpop > (unsigned int)nMix) continue;
          bool diagOnly = true;
          for (unsigned int cc = 0; cc < (unsigned int)nphi1; cc++) {
            if (cc != c && covstruct1(c, cc) != 0) { diagOnly = false; break; }
          }
          if (!diagOnly) continue;
          if (Gamma2_phi1fixed == 1 && any(Gamma2_phi1fixedIx == c * nphi1 + c)) continue;
          vec w = mixWeights.col(subpop - 1);
          double sumW = arma::sum(w);
          if (sumW <= 0.0) continue;
          vec mu = mprior_phi1.col(c);
          vec m1 = statphi11_mix(subpop - 1).col(c);
          vec m2 = statphi12d_mix(subpop - 1).col(c);
          G1(c, c) = arma::sum(w % (m2 - 2.0 * m1 % mu + mu % mu)) / sumW;
          g1Count(c) = sumW;
        }
      }

      // Two-level (IOV): the per-occasion columns of one occasion parameter
      // estimate a single Psi, so pool their moments.  Under the equality
      // constraint the maximizer of the complete-data likelihood is the mean
      // deviation over the subject-occasions that exist, so this stays a
      // closed-form M-step, not a projection.
      poolOmegaGroups(G1, true);
      penOmegaMstep(G1, kiter);

      if (kiter<=(unsigned int)(nb_sa)) {
        Gamma2_phi1=max(Gamma2_phi1*coef_sa, diagmat(G1));
      } else {
        Gamma2_phi1=G1;
      }
      Gamma2_phi1=Gamma2_phi1%covstruct1;
      // the SA floor above is per-element, so it can pull a pooled group apart
      // again; restore the constraint after it
      poolOmegaGroups(Gamma2_phi1);
      // what the fit reports; a fix()ed variance is restored into it below
      Gamma2_phi1Report = Gamma2_phi1;
      // "msaem" split-ETA columns: generic Gmin/minv floor (1e-20) isn't tight enough to stop
      // IGamma2_phi1 exploding and locking MCMC proposals to zero; floor at a fraction of ini() variance instead.
      if (nMix > 1 && mixSampleMethod == 1 && omegaShareSubpop.n_elem == (unsigned int)nphi1) {
        for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
          if (omegaShareSubpop(c) < 1) continue;
          double floorVar = 0.1 * Gamma2_phi1Init(c, c);
          if (std::isfinite(floorVar) && floorVar > 0 && Gamma2_phi1(c, c) < floorVar) {
            Gamma2_phi1(c, c) = floorVar;
          }
        }
      }
      vec Gmin=minv(i1);
      uvec jDmin=find(Gamma2_phi1.diag()<Gmin);
      for(unsigned int jm=0; jm<jDmin.n_elem; jm++) {
        Gamma2_phi1(jDmin(jm),jDmin(jm))=Gmin(jDmin(jm));
      }
      // fix before diagonals are enforced
      if (Gamma2_phi1fixed==1 && kiter > (unsigned int)(nb_fixOmega)) {
        Gamma2_phi1.elem(Gamma2_phi1fixedIx) = Gamma2_phi1fixedValues(Gamma2_phi1fixedIx);
        // Gamma2_phi1Report is what the fit REPORTS, and it was snapshotted
        // above -- before this restore -- so a fix()ed variance came back as
        // the M-step's unconstrained estimate: fix(0.3) reported as 0.318
        // while the sampler correctly used 0.3 (#1073).  Only the fixed cells
        // are touched; every other reported value stays exactly as it was.
        Gamma2_phi1Report.elem(Gamma2_phi1fixedIx) = Gamma2_phi1fixedValues(Gamma2_phi1fixedIx);
      }

      if (kiter<=(unsigned int)(nb_correl)) {
        Gamma2_phi1 = diagmat(Gamma2_phi1);
      }

      if (nphi0>0) {
        if (phi0Refined(kiter)) {
          // unsampled: no spread to estimate; anneal it so the SA covariance
          // phase samples a small variance however early the fit stops
          // a tiny floor, not minv: mixtures floor the estimated variance at 1
          dGamma2_phi0 = arma::clamp(Gamma2_phi0.diag()*coef_phi0, 1e-20, datum::inf);
        } else if (kiter<=(unsigned int)(niter_phi0)) {
          // omega estimation
          Gamma2_phi0=(statphi02 + mprior_phi0.t()*mprior_phi0 - statphi01.t()*mprior_phi0 - mprior_phi0.t()*statphi01)/N;
          Gmin=minv(i0);
          jDmin=find(Gamma2_phi0.diag()<Gmin);
          for(unsigned int jm=0; jm<jDmin.n_elem; jm++) {
            Gamma2_phi0(jDmin(jm),jDmin(jm))=Gmin(jDmin(jm));
          }
          dGamma2_phi0=Gamma2_phi0.diag();
        } else {
          dGamma2_phi0=dGamma2_phi0*coef_phi0;
        }
        if (holdIx0.n_elem > 0) dGamma2_phi0(holdIx0) = holdGamma2_phi0(holdIx0);
        Gamma2_phi0=diagmat(dGamma2_phi0);                         //CHK
      }
      //CHECK the following seg on b & yptr & fptr
      // SA covariance phase (covMethod="sa"): the gain is frozen at zero, so each
      // endpoint's residual-error optimization below is discarded.  See _saemOptOrSkip().
      bool residGainFrozen = (gainSa == 0.0);
      // general log-likelihood (distribution==4): no residual error params to update
      if (distribution != 4)
      for(int b=0; b<nendpnt; ++b) {
        // AR(1): update the correlation from this iteration's residual pairs
        // (grid-search profile likelihood + stochastic approximation).  statrese
        // already holds the whitened SSR, so sig2 below is the marginal variance.
        if (arActive(b)) arUpdateCor(b);
        // rows left out of the SSR (statz: prop() rows at a zero prediction) leave
        // the count too
        double nSig2 = (double)(y_offset(b+1)-y_offset(b)) - statz[b]/nmc;
        double sig2 = (nSig2 > 0.0) ? statrese[b]/nSig2 : 1.0;       //CHK: range
        int offsetR = res_offset[b];
        _saemFixedIdx[0] = _saemFixedIdx[1] = _saemFixedIdx[2] = _saemFixedIdx[3] = 0;
        switch (res_mod(b)) {
        case rmAdd:
          {
            if (resFixed[offsetR] == 1 && kiter > (unsigned int)(nb_fixResid)) {
              ares(b) = resValue[offsetR];
            } else {
              ares(b) = resPenClosedSig2(b, nSig2, statrese[b], sig2);
            }
          }
          break;
        case rmProp:
          {
            if (resFixed[offsetR] == 1 && kiter > (unsigned int)(nb_fixResid)) {
              bres(b) = resValue[offsetR];
            } else {
              if (sig2 == 0) sig2 = 1;
              bres(b) = resPenClosedSig2(b, nSig2, statrese[b], sig2);
            }
          }
          break;
        case rmAddProp:
          {
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            // yptr = ysb.memptr();
            // fptr = fsb.memptr();
            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(2);
            double *pxmin = xmin.memptr();
            int n=2;
            double start[2]={sqrt(fabs(ares(b))), sqrt(fabs(bres(b)))};                  //force are & bres to be positive
            double step[2]={-.2, -.2};

            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                ares(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(ares(b)));
              } else {
                start[curi++] = sqrt(fabs(ares(b)));
                n++;
              }
              if (resFixed[offsetR + 1] == 1) {
                bres(b) = resValue[offsetR + 1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
            }

            // f = sum((ytr-ft)/g);
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp=addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemFn = obj;
            resPenWrap(b);
            _saemStep = step;
            _saemStart=start;
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            // Adjust back
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                ares(b) = ares(b) + gainSa*(ab02*ab02 - ares(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 1] == 0) {
                double ab12 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab12*ab12 - bres(b));    //force are & bres to be positive
              }
            } else {
              double ab02 = pxmin[0];
              double ab12 = pxmin[1];
              ares(b) = ares(b) + gainSa*(ab02*ab02 - ares(b));    //force are & bres to be positive
              bres(b) = bres(b) + gainSa*(ab12*ab12 - bres(b));    //force are & bres to be positive
            }
          }
          break;
        case rmAddPow:
          { // add + pow
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            // yptr = ysb.memptr();
            // fptr = fsb.memptr();
            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(3);
            double *pxmin = xmin.memptr();
            int n=3;

            // REprintf("ares: %f bres: %f cres: %f\n", ares(b), bres(b), cres(b));
            double start[3]={sqrt(fabs(ares(b))), sqrt(fabs(bres(b))), toPowEst(cres(b))}; //force are & bres to be positive
            double step[3]={-.2, -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                ares(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(ares(b)));
              } else {
                start[curi++] = sqrt(fabs(ares(b)));
                n++;
              }
              if (resFixed[offsetR + 1] == 1) {
                bres(b) = resValue[offsetR + 1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
              if (resFixed[offsetR + 2] == 1) {
                cres(b) = resValue[offsetR + 2];
                _saemFixedIdx[2] = 1;
                _saemFixedValue[2] = toPowEst(cres(b));
              } else {
                start[curi++] = toPowEst(cres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp = addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objC;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            // REprintf("\tares: %f bres: %f cres: %f\n", pxmin[0], pxmin[1], pxmin[2]);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                ares(b) = ares(b) + gainSa*(ab02*ab02 - ares(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 1] == 0) {
                double ab12 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab12*ab12 - bres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 2] == 0) {
                cres(b) = cres(b) + gainSa*(toPow(pxmin[curi++]) - cres(b));    //force are & bres to be positive
              }
            } else {
              ares(b) = ares(b) + gainSa*(pxmin[0]*pxmin[0] - ares(b)); //force ares & bres to be positive
              bres(b) = bres(b) + gainSa*(pxmin[1]*pxmin[1] - bres(b)); //force ares & bres to be positive
              cres(b) = cres(b) + gainSa*(toPow(pxmin[2]) - cres(b));
            }
          }
          break;
        case rmPow:
          { // power
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(2);
            double *pxmin = xmin.memptr();
            int n=2;
            double start[2]={sqrt(fabs(bres(b))), toPowEst(cres(b))};                  //force are & bres to be positive
            double step[2]={ -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                bres(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
              if (resFixed[offsetR + 1] == 1) {
                cres(b) = resValue[offsetR + 1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = toPowEst(cres(b));
              } else {
                start[curi++] = toPowEst(cres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp =addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objD;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab02*ab02 - bres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 1] == 0) {
                double ab12 = pxmin[curi++];
                cres(b) = cres(b) + gainSa*(toPow(ab12) - cres(b));    //force are & bres to be positive
              }
            } else {
              bres(b) = bres(b) + gainSa*(pxmin[0]*pxmin[0] - bres(b));    //force are & bres to be positive
              cres(b) = cres(b) + gainSa*(toPow(pxmin[1]) - cres(b));      //force are & bres to be positive
            }
          }
          break;
        case rmAddLam:
          { // additive + lambda
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(2);
            double *pxmin = xmin.memptr();
            int n=2;
            double start[2]={sqrt(fabs(ares(b))), toLambdaEst(lres(b))};                  //force are & bres to be positive
            double step[2]={ -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                ares(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(ares(b)));
              } else {
                start[curi++] = sqrt(fabs(ares(b)));
                n++;
              }
              if (resFixed[offsetR + 1] == 1) {
                lres(b) = resValue[offsetR + 1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = toLambdaEst(lres(b));
              } else {
                start[curi++] = toLambdaEst(lres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp = addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objE;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                ares(b) = ares(b) + gainSa*(ab02*ab02 - ares(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 1] == 0) {
                double ab12 = pxmin[curi++];
                lres(b) = lres(b) + gainSa*(toLambda(ab12) - lres(b));    //force are & bres to be positive
              }
            } else {
              ares(b) = ares(b) + gainSa*(pxmin[0]*pxmin[0] - ares(b));    //force are & bres to be positive
              lres(b) = lres(b) + gainSa*(toLambda(pxmin[1]) - lres(b));   //force are & bres to be positive
            }
            lambda(b) = lres(b);
          }
          break;
        case rmPropLam:
          { // prop + lambda
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(2);
            double *pxmin = xmin.memptr();
            int n=2;
            double start[2]={sqrt(fabs(bres(b))), toLambdaEst(lres(b))};                  //force are & bres to be positive
            double step[2]={ -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                bres(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
              if (resFixed[offsetR + 1] == 1) {
                lres(b) = resValue[offsetR + 1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = toLambdaEst(lres(b));
              } else {
                start[curi++] = toLambdaEst(lres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp = addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objF;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab02*ab02 - bres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 1] == 0) {
                double ab12 = pxmin[curi++];
                lres(b) = lres(b) + gainSa*(toLambda(ab12) - lres(b));    //force are & bres to be positive
              }
            } else {
              bres(b) = bres(b) + gainSa*(pxmin[0]*pxmin[0] - bres(b));    //force are & bres to be positive
              lres(b) = lres(b) + gainSa*(toLambda(pxmin[1]) - lres(b));            //force are & bres to be positive
            }
            lambda(b) = lres(b);
          }
          break;
        case rmPowLam:
          { // pow + lambda
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(3);
            double *pxmin = xmin.memptr();
            int n=3;
            double start[3]={sqrt(fabs(bres(b))), toPowEst(cres(b)), toLambdaEst(lres(b))};                  //force are & bres to be positive
            double step[3]={ -.2, -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                bres(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
              if (resFixed[offsetR+1] == 1) {
                cres(b) = resValue[offsetR+1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = toPowEst(cres(b));
              } else {
                start[curi++] = toPowEst(cres(b));
                n++;
              }
              if (resFixed[offsetR + 2] == 1) {
                lres(b) = resValue[offsetR + 2];
                _saemFixedIdx[2] = 1;
                _saemFixedValue[2] = toLambdaEst(lres(b));
              } else {
                start[curi++] = toLambdaEst(lres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp = addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objG;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab02*ab02 - bres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR+1] == 0) {
                double ab02 = pxmin[curi++];
                cres(b) = cres(b) + gainSa*(toPow(ab02) - cres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 2] == 0) {
                double ab12 = pxmin[curi++];
                lres(b) = lres(b) + gainSa*(toLambda(ab12) - lres(b));    //force are & bres to be positive
              }
            } else {
              bres(b) = bres(b) + gainSa*(pxmin[0]*pxmin[0] - bres(b));    //force are & bres to be positive
              cres(b) = cres(b) + gainSa*(toPow(pxmin[1]) - cres(b));    //force are & bres to be positive
              lres(b) = lres(b) + gainSa*(toLambda(pxmin[2]) - lres(b));            //force are & bres to be positive
            }
            lambda(b) = lres(b);
          }
          break;
        case rmAddPropLam:
          { // add + prop + lambda
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(3);
            double *pxmin = xmin.memptr();
            int n=3;
            double start[3]={sqrt(fabs(ares(b))), sqrt(fabs(bres(b))), toLambdaEst(lres(b))};                  //force are & bres to be positive
            double step[3]={ -.2, -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                ares(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(ares(b)));
              } else {
                start[curi++] = sqrt(fabs(ares(b)));
                n++;
              }
              if (resFixed[offsetR+1] == 1) {
                bres(b) = resValue[offsetR+1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
              if (resFixed[offsetR + 2] == 1) {
                lres(b) = resValue[offsetR + 2];
                _saemFixedIdx[2] = 1;
                _saemFixedValue[2] = toLambdaEst(lres(b));
              } else {
                start[curi++] = toLambdaEst(lres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp = addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objH;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                ares(b) = ares(b) + gainSa*(ab02*ab02 - ares(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR+1] == 0) {
                double ab02 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab02*ab02 - bres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 2] == 0) {
                double ab12 = pxmin[curi++];
                lres(b) = lres(b) + gainSa*(toLambda(ab12) - lres(b));    //force are & bres to be positive
              }
            } else {
              ares(b) = ares(b) + gainSa*(pxmin[0]*pxmin[0] - ares(b));    //force are & bres to be positive
              bres(b) = bres(b) + gainSa*(pxmin[1]*pxmin[1] - bres(b));    //force are & bres to be positive
              lres(b) = lres(b) + gainSa*(toLambda(pxmin[2]) - lres(b));            //force are & bres to be positive
            }
            lambda(b) = lres(b);
          }
          break;
        case rmAddPowLam:
          { // add + pow + lambda
            uvec idx;
            idx = find(ix_endpnt==b);
            vec ysb, fsb;

            buildFsbYsb(idx, fsM, fsb, ysb);

            //len = ysb.n_elem;                                        //CHK: needed by nelder
            vec xmin(4);
            double *pxmin = xmin.memptr();
            int n=4;
            double start[4]={sqrt(fabs(ares(b))), sqrt(fabs(bres(b))), toPowEst(cres(b)), toLambdaEst(lres(b))};                  //force are & bres to be positive
            double step[4]={ -.2, -.2, -.2, -.2};
            if (kiter > (unsigned int)(nb_fixResid)) {
              n = 0;
              int curi=0;
              if (resFixed[offsetR] == 1) {
                ares(b) = resValue[offsetR];
                _saemFixedIdx[0] = 1;
                _saemFixedValue[0] = sqrt(fabs(ares(b)));
              } else {
                start[curi++] = sqrt(fabs(ares(b)));
                n++;
              }
              if (resFixed[offsetR+1] == 1) {
                bres(b) = resValue[offsetR+1];
                _saemFixedIdx[1] = 1;
                _saemFixedValue[1] = sqrt(fabs(bres(b)));
              } else {
                start[curi++] = sqrt(fabs(bres(b)));
                n++;
              }
              if (resFixed[offsetR+2] == 1) {
                cres(b) = resValue[offsetR+2];
                _saemFixedIdx[2] = 1;
                _saemFixedValue[2] = toPowEst(cres(b));
              } else {
                start[curi++] = toPowEst(cres(b));
                n++;
              }
              if (resFixed[offsetR + 3] == 1) {
                lres(b) = resValue[offsetR + 3];
                _saemFixedIdx[3] = 1;
                _saemFixedValue[3] = toLambdaEst(lres(b));
              } else {
                start[curi++] = toLambdaEst(lres(b));
                n++;
              }
            }
            _saemYptr = ysb.memptr();
            _saemFptr = fsb.memptr();
            _saemLen  = ysb.n_elem;
            _saemResidGen++;
            _saemYj   = yj(b);
            _saemPropT = propT(b);
            _saemAddProp = addProp(b);
            _saemLambda = lambda(b);
            _saemLow = low(b);
            _saemHi = hi(b);
            _saemStep = step;
            _saemStart = start;
            _saemFn = objI;
            resPenWrap(b);
            _saemOptOrSkip(n, pxmin, residGainFrozen);
            if (kiter > (unsigned int)(nb_fixResid)) {
              int curi = 0;
              if (resFixed[offsetR] == 0) {
                double ab02 = pxmin[curi++];
                ares(b) = ares(b) + gainSa*(ab02*ab02 - ares(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR+1] == 0) {
                double ab02 = pxmin[curi++];
                bres(b) = bres(b) + gainSa*(ab02*ab02 - bres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 2] == 0) {
                double ab12 = pxmin[curi++];
                cres(b) = cres(b) + gainSa*(toPow(ab12) - cres(b));    //force are & bres to be positive
              }
              if (resFixed[offsetR + 3] == 0) {
                double ab12 = pxmin[curi++];
                lres(b) = lres(b) + gainSa*(toLambda(ab12) - lres(b));    //force are & bres to be positive
              }
            } else {
              ares(b) = ares(b) + gainSa*(pxmin[0]*pxmin[0] - ares(b));    //force are & bres to be positive
              bres(b) = bres(b) + gainSa*(pxmin[1]*pxmin[1] - bres(b));    //force are & bres to be positive
              cres(b) = cres(b) + gainSa*(toPow(pxmin[2]) - cres(b));    //force are & bres to be positive
              lres(b) = lres(b) + gainSa*(toLambda(pxmin[3]) - lres(b));            //force are & bres to be positive
            }
            lambda(b) = lres(b);
          }
          break;
        }
        resPenSync(b);
        sigma2[b] = sig2;                                          //CHK: sigma2[] use
        if (sigma2[b]>1.0e99) sigma2[b] = 1.0e99;
        if (std::isnan(sigma2[b])) sigma2[b] = 1.0e99;
      }
      setVecRes();
      veccres = cres(ix_endpnt);
      if (DEBUG>0) Rcout << "par update successful\n";

      //    Fisher information
      DDa=(D1/nmc)*(D1/nmc).t()-D11/nmc-D2/nmc;
      DDb=-D11/nmc-D2/nmc;
      // d2logk omits the deterministic mu-block complete Hessian (-M'Omega^{-1}M), leaving
      // DDa's fixed-effect block equal to -Var[score] (indefinite -> solve(Ha) yields NaN
      // SEs for covMethod="fim").  Add that block (= CGamma2, the mu Fisher information the
      // M-step forms) so DDa = -E[Hessian] - Var[score] is the true observed information.
      {
        unsigned int nl1 = CGamma21.n_rows, nl0 = CGamma20.n_rows;
        if (nl1 > 0) DDa.submat(0, 0, nl1 - 1, nl1 - 1) += CGamma21;
        if (nl0 > 0) DDa.submat(nl1, nl1, nl1 + nl0 - 1, nl1 + nl0 - 1) += CGamma20;
        // a shared-eta component theta's information is its eta's, over the
        // component's (weighted) subjects, not the phi0 search variance's
        for (unsigned int o = 0; o < mixOwn0.n_elem; o++) {
          unsigned int l0 = nl1 + mixOwnLam0(o), e = mixOwnEta1(o);
          vec w(N);
          for (int i = 0; i < N; i++) w(i) = mixFimMeanW(i, mixOwnComp(o));
          DDa(l0, l0) += accu(w) * IGamma2_phi1(e, e) - CGamma20(mixOwnLam0(o), mixOwnLam0(o));
          // cross-information with the mu-referenced thetas, through Omega's
          // correlations with the shared eta
          for (unsigned int l = 0; l < nl1; l++) {
            uvec c = find(LCOV1.row(l) == 1, 1);
            if (c.n_elem == 0) continue;
            double x = IGamma2_phi1(e, c(0)) * dot(w, COV1.col(l));
            DDa(l0, l) += x;
            DDa(l, l0) += x;
          }
          // ... and with the same component's other shared-eta thetas
          for (unsigned int o2 = o + 1; o2 < mixOwn0.n_elem; o2++) {
            if (mixOwnComp(o2) != mixOwnComp(o)) continue;
            unsigned int l2 = nl1 + mixOwnLam0(o2);
            double x = accu(w) * IGamma2_phi1(e, mixOwnEta1(o2));
            DDa(l0, l2) += x;
            DDa(l2, l0) += x;
          }
        }
      }
      // Louis' E[S]E[S]' from the averaged score L: each iteration's chain mean would
      // add back Var(S)/nmc of the missing information (#2331)
      const vec d1m = D1 / nmc;
      const mat DDg = DDa - d1m * d1m.t();
      L=L+gainFim*(d1m-L);
      HaG=HaG+gainFim*(DDg-HaG);
      Ha=HaG+L*L.t();
      Hb=Hb+gainFim*(DDb- Hb);
      // SA covariance phase (covMethod="sa"): theta is frozen (gainSa == gainAvg == 0), so the
      // now-corrected DDa is a Monte-Carlo draw of the observed information at theta_hat.
      // Monte-Carlo average it (after a short burn-in) into HaSa; the covariance is
      // solve(HaSa).
      if (nSaCov > 0 && kiter >= (unsigned int)niter) {
        unsigned int cc = kiter - (unsigned int)niter;
        if (cc >= (unsigned int)(0.1 * nSaCov)) {
          covCount++;
          // the same averaged-score form (Kuhn & Lavielle 2005), over this phase
          covD1 += (d1m - covD1) / (double)covCount;
          HaSaG += (DDg - HaSaG) / (double)covCount;
          HaSa = HaSaG + covD1 * covD1.t();
          // the same stop window on the running FIM diagonal ends the phase early
          if (saCovStopOn && kiter + 1 < (unsigned int)(niter + nSaCov) &&
              _saCovStop.push(vec(HaSa.diag()))) {
            saCovStopIter = (int)cc + 1;
          }
        }
      }
      cube phi2 = phi%phi;
      mat sphi1 = sum(phi ,2);
      mat sphi2 = sum(phi2,2);
      mpost_phi=mpost_phi+gainAvg*(sphi1/nmc-mpost_phi);
      cpost_phi=cpost_phi+gainAvg*(sphi2/nmc-cpost_phi);
      mpost_phi.cols(i0)=mprior_phi0;
      // each component's own posterior mean: a component-owned eta is reported
      // conditional on its component, not blended with chains that never apply it
      if (nMix > 1 && mixSampleMethod == 1) {
        if (mixPostWRow.n_rows == (unsigned int)(N * nmc)) mpostMsaemAccum(phi);
      } else if (nMix > 1 && phiM_mix.n_elem == (unsigned int)nMix) {
        for (int j = 0; j < nMix; j++) {
          mat sj = zeros<mat>(N, nphi);
          for (int k = 0; k < nmc; k++) sj += phiM_mix(j).rows(k * N, (k + 1) * N - 1);
          mpost_phi_mix(j) = mpost_phi_mix(j) + gainAvg * (sj / nmc - mpost_phi_mix(j));
        }
      }

      //FIXME: chg according to multiple endpnts; need to chg dim(par_hist)
      for (int b=0; b<nendpnt; ++b) {
        int offset = res_offset[b];
        switch ((int)(res_mod(b))) {
        case rmAdd:
          vcsig2[offset] = ares(b);//sigma2[b];
          // because of old translation use variance
          break;
        case rmProp:
          vcsig2[offset] = bres(b);
          break;
        case rmPow:
          vcsig2[offset]     = bres(b);
          vcsig2[offset + 1] = cres(b);
          break;
        case rmAddProp:
          vcsig2[offset]   = ares(b);
          vcsig2[offset+1] = bres(b);
          break;
        case rmAddPow:
          vcsig2[offset]   = ares(b);
          vcsig2[offset+1] = bres(b);
          vcsig2[offset+2] = cres(b);
          break;
        case rmAddLam:
          vcsig2[offset]   = ares(b);
          vcsig2[offset+1] = lres(b);
          break;
        case rmPropLam:
          vcsig2[offset]   = bres(b);
          vcsig2[offset+1] = lres(b);
          break;
        case rmPowLam:
          vcsig2[offset]   = bres(b);
          vcsig2[offset+1] = cres(b);
          vcsig2[offset+2] = lres(b);
          break;
        case rmAddPropLam:
          vcsig2[offset]   = ares(b);
          vcsig2[offset+1] = bres(b);
          vcsig2[offset+2] = lres(b);
          break;
        case rmAddPowLam:
          vcsig2[offset]   = ares(b);
          vcsig2[offset+1] = bres(b);
          vcsig2[offset+2] = cres(b);
          vcsig2[offset+3] = lres(b);
          break;
        }
      }
      Plambda(ilambda1) = Plambda1;
      Plambda(ilambda0) = Plambda0;
      if (!_penMap.empty()) penSyncTheta();
      if (nMix > 1 && mixProbRegress) {
        // Fixed membership: the mixing proportions are just the (constant) hard
        // assignment fractions; no soft-EM SA update.
        mixProb = mean(mixWeights, 0).t();
      } else if (nMix > 1) {
        vec mean_aji = mean(mixWeights, 0).t();
        if (mixProbMethod == 1) {
          // Dirichlet-style regularization: blend in mixProbPriorN pseudo-subjects from the
          // initial mixing distribution before the SA step, damping the responsibility average
          // even during burn-in's flat gainSa==1.
          vec mean_aji_reg = (mean_aji * N + mixProbPriorN * mixProbInit) / (N + mixProbPriorN);
          // "msaem" separation develops more slowly than "parallel", so stay at full-replacement
          // step for 80% of the fit to give mixProb time to track the slower signal.
          mixProb = mixProb + (mixSampleMethod == 1 ? gainSaSplit : gainSa) * (mean_aji_reg - mixProb);
        } else {
          // Annealed step-size: mixProb gets its own decaying schedule instead of the shared
          // burn-in gainSa==1, which would let one noisy iteration fully replace it (a
          // runaway feedback loop, since a smaller mixProb(k) shrinks its own responsibility further).
          mixProb = mixProb + gainMix * (mean_aji - mixProb);
        }
      }
      vec pl = Plambda.elem(parHistThetaKeep);
      vec g2 = Gamma2_phi1.diag();
      g2 = g2.elem(parHistOmegaKeep);
      pl = join_cols(pl, g2);
      if (parHistOmegaOffPairs.n_rows > 0) {                    // off-diagonal Omega covariances
        vec offv(parHistOmegaOffPairs.n_rows);
        for (unsigned int p = 0; p < parHistOmegaOffPairs.n_rows; ++p) {
          offv(p) = Gamma2_phi1(parHistOmegaOffPairs(p, 0), parHistOmegaOffPairs(p, 1));
        }
        pl = join_cols(pl, offv);
      }
      g2 = vcsig2.elem(resKeep);
      pl = join_cols(pl, g2);
      if (nMix > 1) {
        vec mixP = mixProb.head(nMix - 1);
        pl = join_cols(pl, mixP);
      }
      if (kiter < (unsigned int)niter) {
        par_hist.row(kiter) = pl.t();
        // saem has no per-iteration objective function; scale.showOfv=0 so the
        // `f` argument is ignored here.  scalePrintFun gates printing on
        // (cn % every == 0) and runs the user-interrupt check internally.
        // The X row's tag carries the phase: "SA: X" (burn) / "EM: X".
        if (nPhase1 >= 0) {
          scale.phaseLabel = (kiter < (unsigned int)nPhase1) ? "SA" : "EM";
        }
        scalePrintFun(&scale, pl.memptr(), NA_REAL);
        // One summary line per printed iteration for any ODE-solve warnings
        // accumulated since the last flush (see inner.cpp foceiOfvOptim).
        nmFlushRxSolveWarn(5);
        if (nBurnAuto && kiter < (unsigned int)nPhase1) {
          burnAutoStep(kiter, pl);
        }
        if (autoStopOn && (int)kiter >= autoStopStart && (int)kiter + 1 < niter &&
            _autoStop.push(pl)) {
          autoStopIter = (int)kiter + 1;
          // jump straight to the SA covariance phase (or end the loop)
          kiter = (unsigned int)niter - 1;
          if (nSaCov == 0) break;
        } else if (plateauStop && kiter + 1 < (unsigned int)niter && plateauReached(kiter)) {
          // continue exactly as a run with nEm = kiter + 1 - nBurn: the SA covariance
          // phase (if any) starts next, on the same iterations' seeds
          plateauIter = (int)kiter + 1;
          truncateHistory((unsigned int)plateauIter);
        } else if (stopFilePoll && kiter + 1 < (unsigned int)niter && nmStopFilePoll()) {
          // a user stop request ends the iterations here, as the plateau stop does
          nmStopFileConsume();
          stopIter = (int)kiter + 1;
          truncateHistory((unsigned int)stopIter);
        }
      }
      // SA covariance phase (kiter >= niter): theta is frozen and HaSa is accumulated
      // above; nothing is recorded to par_hist and no printing happens.
      if (saCovStopIter > 0) break;
    }//kiter
    if (chainsGrown) shrinkChains();
    if (nSaCov > 0) {
      saCovTime = std::chrono::duration<double>(std::chrono::steady_clock::now() - saCovT0).count();
    }
    saemSetBaseTolFactor(1.0);
    if (autoStopIter > 0) autoStopTrim();
    if (saCovStopIter > 0) saCovStopTrim();
    // restore the converged estimate after the SA covariance phase (the reported fit
    // must be the converged value, not a cov-phase iterate)
    if (nSaCov > 0) {
      Plambda = _savPlambda; Gamma2_phi1 = _savGamma2_phi1; Gamma2_phi0 = _savGamma2_phi0;
      Gamma2_phi1Report = _savGamma2_phi1Report; mprior_phi1 = _savMprior_phi1;
      mprior_phi0 = _savMprior_phi0; ares = _savAres; bres = _savBres; cres = _savCres;
      lres = _savLres; vcsig2 = _savVcsig2; phiM = _savPhiM; Ha = _savHa;
      lambda = lres;
      if (nMix > 1) { mixProb = _savMixProb; mixWeights = _savMixWeights; }
    }
    // Report the proportion at the score-zero point: one exact M-step at the final
    // responsibilities, so sum_i (r_i - p) == 0 holds for every mixProbMethod.  The
    // annealed step size and the Dirichlet-style regularization above stabilize the
    // TRAJECTORY; leaving their shrinkage in the reported value makes the proportion
    // disagree with the fit's own per-subject probabilities (#1058).
    mixReportDrawAvg();
    if (nMix > 1 && arma::accu(mixWeights) > 0.0) mixProb = mean(mixWeights, 0).t();
    nmRngGuard([&]{ computeEtaMode(); return 0; });
  }

  int get_plateauIter() {
    return plateauIter;
  }

  int get_stopIter() {
    return stopIter;
  }


private:
  user_funct user_fn;

  uvec nu;
  // NONMEM's mode 1B (ISAMPLE_M1B): independence proposals from each subject's
  // running posterior mean/covariance of phi1
  int nuMass = 0, massStart = 10, massN = 0;
  int nuFirst = 20;
  double massKappa = 1.0, massAccN = 0.0, massAccD = 0.0;
  mat massM1;          // N x nphi1 running mean
  cube massM2;         // nphi1 x nphi1 x N running second moment
  cube massL;          // lower Cholesky factor of each subject's covariance
  cube massS;          // each subject's (jittered) covariance, for masked rows
  uvec massOk;         // subject has a usable factor
  int niter;
  // nBurn="auto" burn-in stop (#1401)
  int nBurnAuto = 0, nBurnMin = 0, burnWindow = 100, burnBatch = 5, nBurnUsed = -1;
  // tolFactor applied to every subject's solve during the burn-in (#1608)
  double burnTolFactor = 1.0;
  long _burnTolRefreshN = 0;
  // burn-in iterations skipped: kiter is the schedule index, kiter - burnShift
  // the iterations actually run (see saemGains())
  unsigned int burnShift = 0;
  double burnTcrit = 0.0;
  mat burnTrace;
  uvec burnTrending, resLogScale;
  int saemSeed = 99;
  saemSeedLayout _seedLayout;
  int nPhase1;
  // uninformative-eta revisit: re-run the informativeness test at the end of burn-in
  // (see revisitUninformativeEtas).  ueRevisitIter < 0 disables it.
  int ueRevisitIter = -1;
  uvec ueRevisitCols;
  vec ueDelta;                            // probe half-width per revisited column
  double ueTol = 1e-7;
  // diagnostics: whether the revisit ran, and how many (subject, eta) verdicts it
  // changed in each direction.  Tests assert on these -- a mask that is unchanged is
  // indistinguishable from a revisit that never happened.
  int ueRevisitRan = 0, ueRevisitUnfroze = 0, ueRevisitFroze = 0;
  int nb_sa;
  int nb_correl;
  int nb_fixOmega;
  int nb_fixResid;
  int niter_phi0;
  double coef_phi0;
  vec phi0Lower;
  vec phi0Upper;
  double rmcmc;
  int rwOmega = 0;
  double coef_sa;
  // the current iteration's stochastic-approximation gains, set by saemGains()
  double gainSa = 1.0, gainSaSplit = 1.0, gainAvg = 1.0, gainFim = 1.0, gainMix = 1.0;
  // annealed mixProb decay exponent; < 0 makes mixProb follow gainSa
  double mixProbStepExp = -1.0;
  // EM-phase step-size exponent, saemControl(emStepExp=)
  double emStepExp = 1.0;

  // this iteration's gains (saemGains.h); burnShift counts the burn-in iterations skipped
  void saemGains(unsigned int kiter) {
    saemGainSet g = ::saemGains(kiter, (unsigned int)std::max(nPhase1, 0), (unsigned int)niter,
                                burnShift, mixProbStepExp, emStepExp);
    gainSa = g.sa; gainSaSplit = g.saSplit; gainAvg = g.avg; gainFim = g.fim; gainMix = g.mix;
  }
  vec minv;
  int nmc;
  int nM;
  int nmcEm;   // chains kept from the EM phase on (saemControl(nmcEm=))
  int nmcHist; // chains phiMHist records per iteration

  int ntotal, N, mlen;
  vec y, ys;    //ys is y sorted by endpnt
  mat evt;
  mat phiM;
  uvec indio;
  mat Mcovariables;
  List opt, optM;

  int nphi0, nphi1, nphi;
  mat covstruct1;
  uvec i1, i0, fixedIx1, fixedIx0, pseudoIx1;
  // bounds of each Plambda1 coefficient (a bounded covariate coefficient, #1347)
  vec lambda1Lower, lambda1Upper;
  // phi0 columns whose every coefficient is fix()ed: never sampled (free0 are
  // the others); their initial pseudo-variance is kept so the prior stays finite
  uvec holdIx0, free0;
  vec holdGamma2_phi0;
  umat Gamma2_phi1fixedIxIn;
  uvec Gamma2_phi1fixedIx;
  int Gamma2_phi1fixed;
  mat Gamma2_phi1fixedValues;
  uvec pc1;
  mat COV1, COV0, LCOV1, LCOV0, COV21, COV20, MCOV1, MCOV0;
  mat Gamma2_phi1, Gamma2_phi0, mprior_phi1, mprior_phi0;
  vec g1Count; // per-column moment count behind the M-step's G1 diagonal, 0 for N
  vec _penMoment; // G1's diagonal during penOmegaMstep()
  mat Gamma2_phi1Report; // the reported omega: Gamma2_phi1 before the minv floor, with fix()ed cells restored
  // ---- MCMC mixing diagnostics -------------------------------------------
  // saem computed its acceptance rate and threw it away, so a chain that had
  // stopped moving looked exactly like one exploring properly.  One row per
  // iteration each.
  //   mcmcAccTrace    pooled acceptance, one column per kernel (1, 2, 3)
  //   mcmcAccColTrace kernel 3's acceptance per SAMPLED PARAMETER.  Kernel 3
  //                   is Metropolis-within-Gibbs, so its rate is already a
  //                   per-column quantity and pooling it hides one column
  //                   behaving differently from the rest.
  //   mcmcStuckTrace  fraction of SUBJECTS that accepted nothing.  A healthy
  //                   pooled 0.3 is equally consistent with everyone at 0.3
  //                   and with half the population never moving.
  //   phiSdTrace      pooled SD of each sampled parameter across subjects
  //   phiAcfTrace     lag-1 autocorrelation against the previous iteration;
  //                   1.0 means the chain did not move at all
  mat mcmcAccTrace, mcmcAccColTrace, mcmcStuckTrace, phiSdTrace, phiAcfTrace;
  vec mcmcAccNum, mcmcAccDen;            // per kernel, within an iteration
  vec mcmcAccNumCol, mcmcAccDenCol;      // per phi column, kernel 3 only
  vec mcmcAccById;                       // per subject, within an iteration
  mat phiMprevIter;
  mat Gamma2_phi1Init; // initial (ini()) Gamma2_phi1, captured once; used as an msaem-only exploration floor for split-ETA columns (see saem_fit())
  mat IGamma2_phi1, D1Gamma21, D2Gamma21, CGamma21;
  mat IGamma2_phi0, D1Gamma20, D2Gamma20, CGamma20;
  mat Gamma_phi1, Gdiag_phi1, Gamma_phi0, Gdiag_phi0;
  vec gamma2_phi1, gamma2_phi0;
  uvec ind_cov1, ind_cov0, jcov1, jcov0;
  vec dGamma2_phi0;
  vec Plambda;
  // likelihood penalty (likPenalty.h): Plambda index -> ui theta (or -1), the
  // natural ui thetas the callbacks see, and the active phi1 MCMC block
  std::vector<int> _penMap;
  std::vector<int> _penEtaOrd;
  // omega penalty map of an IOV rewrite (.saemLikPenaltyOmegaMap()): per ini()
  // eta, its phi1 slot, a second slot of its collapsed group, and the kind
  // (0 G[o,o]; 1 between-subject G[o,f]; 2 occasion G[o,o] - G[o,f])
  std::vector<int> _penOmOrd, _penOmOff, _penOmKind;
  std::vector<double> _penTheta;
  // residual slot (res_offset order) -> ui theta (or -1)
  std::vector<int> _penResMap;
  const mcmcphi *_penMphi1 = NULL;

  int nlambda1, nlambda0, nlambda, nb_param, nMixP = 0;
  // the probabilities the FIM scores, mean(mixWeights) (see mixProbScore())
  vec mixProbW;
  uvec ilambda1, ilambda0;
  // one FIM residual slot per endpoint (see the nb_param comment in inits());
  // residEpIdx[b] is that endpoint's compacted slot, or -1 when the whole
  // model is a general log-likelihood (nResidEp==0)
  int nResidEp;
  int residEpIdx[MAXENDPNT];

  mat statphi01, statphi02, statphi11, statphi12;
  // Per-component, unblended sufficient statistic (never mixed across components); used to fix
  // tcl1/tcl2-style split-ETA fixed effects via weighted regression (see omegaShareSubpop block).
  field<mat> statphi11_mix;
  // the same per-component chains' second moments, for the split-ETA BSV
  field<mat> statphi12d_mix;
  double statrese[MAXENDPNT];
  double sigma2[MAXENDPNT];
  vec ares, bres, cres, lres, lambda, low, hi;
  vec vecares, vecbres, veccres, veclres;
  // known per-observation residual SD multiplier, original observation order
  vec resW;
  bool hasResW = false;
  uvec res_mod, yj, propT, addProp, vecaddProp;

  mat DYF;
  cube phi;
  bool hasFixedObsTransform = false;
  vec yTrans;
  vec ysTrans;

  vec L;
  mat Ha, Hb, DDa, DDb;
  mat HaG;                       // average of DDa without its score outer product
  mat mpost_phi, cpost_phi;
  field<mat> mpost_phi_mix;
  // msaem: each component's posterior mean as a ratio of averages,
  // E[gamma_j(phi) phi] / E[gamma_j(phi)], gamma from each draw (#2286)
  field<mat> mpostMsaemNum;
  mat mpostMsaemDen;
  // FIM iterations msaem scored at each draw's responsibilities
  int _mixFimDrawsN = 0;

  vec resValue;
  uvec resFixed;
  uvec resKeep;
  vec statreseCov;

  mcmcaux mx;

  // Iteration-print formatting shared with focei/nlm via src/scale.h (scaleTypeNone,
  // since Plambda is already on the model scale); transform fields set by scaleAttachXform.
  scaling scale;
  std::vector<double> scaleInitPar;
  std::vector<double> scaleC;
  CharacterVector scaleNames;
  mat par_hist;
  uvec parHistThetaKeep;
  uvec parHistOmegaKeep;
  umat parHistOmegaOffPairs;

  // SA (stochastic-approximation) covariance phase
  int nSaCov;
  // saemControl(nmcCov=): chains of the SA covariance phase, when more than nmc
  int nmcCov = 0, nmcEst = 0;
  bool chainsGrown = false;
  umat _ixIdMEst;
  mat _ueEst;
  List _setupOpt;
  RObject _setupEvt;
  uint64_t _seedReserved = 0;
  mat HaSa;                      // converged Louis FIM (nb_param x nb_param) at theta_hat
  int covCount;                  // averaged cov-phase iterations
  mat HaSaG;                     // cov-phase average of DDa without its score outer product
  vec covD1;                     // cov-phase average of the chain-mean score
  // saved converged state, restored after the cov phase so the fit is unperturbed
  vec _savPlambda, _savAres, _savBres, _savCres, _savLres, _savVcsig2, _savMixProb;
  mat _savGamma2_phi1, _savGamma2_phi0, _savGamma2_phi1Report, _savMprior_phi1, _savMprior_phi0, _savPhiM, _savHa, _savMixWeights;

  int distribution;
  // nonMuTheta="regress": estimate the fixed-effect-only (phi0) parameters by
  // the bounded direct optimizer (refinePhi0Lik) for NORMAL models too, instead
  // of only the stochastic phi0 block.  Keeps such thetas as plain regressors
  // with directly-optimized, bound-respecting values (no shrinking phi0
  // variance).  0 = classic phi0, 1 = direct-optimize.
  int nonMuThetaRegress;
  // Cost controls for that refinement (it is the dominant per-iteration cost when
  // the phi0 thetas drive the ODE): nonMuThetaOptType picks the optimizer
  // (0 = coordinate descent, 1 = nelder-mead, 2 = newuoa -- the latter two over
  // all free coordinates at once, 3 = newton), nonMuThetaMaxEval is their
  // objective-evaluation budget per free coordinate (newton: the step-halving
  // cap), nonMuThetaSweeps the
  // coordinate-descent sweep count,
  // nonMuThetaTol the inner convergence tolerance and nonMuThetaEvery how often
  // (in iterations) the refinement runs at all.
  int nonMuThetaOptType;
  int phi0RefineStart = 0;
  // refinePhi0Lik() owns phi0 and it is not sampled; the SA covariance phase
  // still samples it for the Louis score
  bool phi0Refined(unsigned int kiter) const {
    return (distribution == 4 || nonMuThetaRegress) && nphi0 > 0 &&
      kiter >= (unsigned int)phi0RefineStart && kiter < (unsigned int)niter;
  }
  int nonMuThetaMaxEval;
  int nonMuThetaSweeps;
  int nonMuThetaEvery;
  int muNonCentered = 0;
  int omegaNonCentered = 0;
  int nonCenteredPhase = 0;
  double nonMuThetaTol;
  // Cached: does any phi0 param change the structural prediction f?  -1 unknown,
  // 0 no (residual/likelihood only -> freeze the ODE during the phi0 opt like
  // npag), 1 yes (structural, e.g. ka/V -> keep the ODE live).
  int _phi0OdeSensitive = -1;
  // Same question for a general-likelihood fit, answered by comparing a frozen
  // and a live evaluation rather than by watching the prediction move: there the
  // prediction IS the log-density, so every phi0 changes it.  -1 not yet probed.
  int _phi0NeedsLive = -1;
  // Phase 4 (SAEM general-likelihood theta plan): the THETA[k]/ETA[k] -> phi
  // column maps, pool-readiness flags, and lhs offsets (_saemPhi1H2ThetaKind,
  // _saemPhi1H2ThetaCol, _saemPhi1H2ThetaFixedVal, _saemPhi1H2EtaCol, _saemPhi1PredOffset,
  // _saemPhi1H2PredOffset, _saemPhi1H2HessOffset, _saemPhi1PoolReady, _saemPhi1UseAnalyticHess)
  // are FILE-SCOPE GLOBALS, not members -- user_function (a free function,
  // set via set_fn/user_fn, not a class method) needs them too, and setupRx
  // (also free) is what populates them from opt.  See their definitions
  // and doc comment near _saemPhi1PoolActive, after this class body.
  int phi1ThetaEvery = 1;
  int phi1ThetaMaxEval = 50;
  // Warm-start residual params from observed per-endpoint moments (npag-style).
  int residWarmStart;
  // mixProbMethod="regress": fix per-subject mixture membership (hard classify
  // once) instead of the soft-EM responsibility step.  mixFixedAssign holds the
  // 1-based assigned component per subject.
  int mixProbRegress;
  uvec mixFixedAssign;

  int nendpnt;
  uvec ix_endpnt;
  umat ix_idM;
  uvec y_offset;
  uvec res_offset;
  vec vcsig2;
  int nres;
  uvec ix_sorting;
  mat fsaveMat;
  vec cens;
  vec limit;
  vec fsave;

  int nMix;
  vec mixProb;
  vec mixProbInit;
  int mixProbMethod; // 0 = annealed step-size, 1 = Dirichlet-style regularization
  double mixProbPriorN;
  int mixSampleMethod; // 0 = parallel per-component chains (NONMEM-style), 1 = MSAEM (Lavielle & Mbogning 2014)
  mat mixWeights;
  mat priorWeights; // leaspy-style prior-only responsibility, msaem only (see saem_fit()'s E-step)
  field<mat> phiM_mix;
  field<vec> fsave_mix;
  field<vec> limit_mix;
  field<vec> cens_mix;
  uvec omegaShareSubpop;
  // shared-eta mixture (#1296): per phi column, the component (1-based) whose
  // own theta it is and the phi column (1-based) of the shared eta it sums with
  ivec mixShiftComp, mixShiftEta;
  // the same, resolved to local phi0 / phi1 indices; mixFree0 are the phi0
  // columns the MCMC still samples (also excluding fix()ed holdIx0)
  uvec mixOwn0, mixOwnComp, mixOwnEta1, mixFree0, mixOwnLam0;
  vec mixOwnTheta;
  // msaem's last per-subject posterior; its single eta follows it even when
  // mixProbMethod="regress" holds mixWeights fixed (#1977)
  mat mixPostW;
  // msaem's per-row (subject x chain) posterior, the SA-phase recentering weights
  mat mixPostWRow;
  // a mixture chain's unweighted residual SSR per subject, component, endpoint
  cube _mixSsr;
  // Two-level (IOV) models: phi1 columns sharing a non-zero group id are one
  // occasion parameter observed at different levels, so they estimate ONE
  // variance (Psi).  0 means the column has its own.  See R/saemIov.R.
  uvec omegaPool;
  // Collapsed (Panhard & Samson) IOV: the pooled columns also share ONE mean --
  // the single theta the user declared.  Because the group's Gamma block is
  // compound-symmetric, 1 is an eigenvector of it, so Gamma^-1 1 is proportional
  // to 1 and the exact constrained GLS for that shared mean is the equal-weight
  // average of the group's unconstrained solutions.  0 leaves the means alone
  // (the two-level form pins them at 0 instead).
  int omegaPoolMean = 0;
  // lambda -> phi1 column, from LCOV1's single 1 per row; empty when unused
  uvec lambdaCol1;
  bool _buildLambdaCol1 = false;

  // Per-chain scratch buffers pre-allocated in inits() to avoid repeated heap
  // allocation in the hot distribution==1 loops in saem_fit() and do_mcmc().
  vec _scratch_ft;      // transformed-f per chain (replaces ftk/fck)
  vec _scratch_limitT;  // transformed-limit per chain (replaces limitTk)
  vec _scratch_ftT;     // handleF output per chain (replaces ftTk/fcTk)
  vec _scratch_g;       // residual SD per chain (replaces gk/gck)
  uvec _scratch_indio;  // DYF row indices per chain (replaces indio_k)
  vec _scratch_ftAr;    // AR(1)-conditional prediction, filled by arDYFhyp()
  vec _scratch_gAr;     // AR(1)-conditional SD, filled by arDYFhyp()

  uvec obs_subject;

  // AR(1) autocorrelated residuals (continuous-time; phi = cor^dt).  arActive[b]
  // flags an endpoint with ar(); arCor[b] is its correlation (stochastic-approx
  // updated in the M-step).  Per-observation (ORIGINAL order, one chain) arPrev
  // is the previous same-subject-same-endpoint observation index in time order
  // (-1 = first of its subject/endpoint) and arDt the time gap to it.
  vec arCor;
  uvec arActive;
  arma::ivec arPrev;
  vec arDt;
  int hasAr;
  // M-step scratch: residual indexed by original obs (_arRorig), and per-endpoint
  // (r_i, r_prev, dt, weight) pairs + first-obs SSR accumulated over MCMC chains,
  // used by the AR(1) correlation grid-search M-step (arUpdateCor).
  vec _arRorig;
  std::vector<double> arPairR[MAXENDPNT], arPairP[MAXENDPNT], arPairDt[MAXENDPNT], arPairW[MAXENDPNT];
  double arFirstSSR[MAXENDPNT];
  int arNobs[MAXENDPNT];

  int DEBUG;
  // every estimation iteration's phiM, laid out as an N x nmc x niter x nphi array
  NumericVector phiMHist;

  // Record burn-in iteration kiter on the trend test's scale (theta, log omega
  // variance, omega correlation, log residual scale) and, from nBurnMin on, end
  // the burn-in once no column trends: kiter then jumps to the EM phase.
  void burnAutoStep(unsigned int &kiter, const vec &pl) {
    if (burnTrace.n_rows != (uword)nPhase1 || burnTrace.n_cols != pl.n_elem) {
      burnTrace.set_size(nPhase1, pl.n_elem);
    }
    vec bt = pl;
    uword j = parHistThetaKeep.n_elem;
    for (uword k = 0; k < parHistOmegaKeep.n_elem; ++k, ++j) bt(j) = std::log(bt(j));
    for (uword p = 0; p < parHistOmegaOffPairs.n_rows; ++p, ++j) {
      double d = Gamma2_phi1(parHistOmegaOffPairs(p, 0), parHistOmegaOffPairs(p, 0)) *
        Gamma2_phi1(parHistOmegaOffPairs(p, 1), parHistOmegaOffPairs(p, 1));
      bt(j) = d > 0.0 ? bt(j) / std::sqrt(d) : 0.0;
    }
    for (uword k = 0; k < resKeep.n_elem; ++k, ++j) {
      if (resLogScale(resKeep(k))) bt(j) = std::log(std::fabs(bt(j)));
    }
    burnTrace.row(kiter) = bt.t();
    const unsigned int done = kiter + 1;
    if (done < (unsigned int)std::max(nBurnMin, burnWindow)) return;
    burnTrending = saemBurnTrend(burnTrace.rows(done - burnWindow, done - 1), burnBatch, burnTcrit);
    if (burnTrending.n_elem > 0 && any(burnTrending) && done < (unsigned int)nPhase1) return;
    nBurnUsed = (int)done;
    burnShift = (unsigned int)nPhase1 - done;
    kiter = (unsigned int)nPhase1 - 1;
  }

  bool autoStopOn = false;
  int autoStopWindow = 50, autoStopConsec = 4, autoStopIter = -1;
  double autoStopRtol = 1e-3, autoStopAtol = 1e-4;
  saemAutoStop _autoStop;
  bool saCovStopOn = false;
  // wall time of the SA covariance phase, reported as fit$time$covariance
  std::chrono::steady_clock::time_point saCovT0;
  double saCovTime = 0.0;
  int saCovStopIter = -1;       // covariance-phase iterations run when it stopped early
  saemAutoStop _saCovStop;

  // drop the covariance-phase iterations an early stop skipped from the MCMC traces
  void saCovStopTrim() {
    const uword est = (uword)(autoStopIter > 0 ? autoStopIter : niter);
    const uword nTot = est + (uword)nSaCov, keep = est + (uword)saCovStopIter;
    mat *tr[] = {&mcmcAccTrace, &mcmcAccColTrace, &mcmcStuckTrace, &phiSdTrace, &phiAcfTrace};
    for (mat *m : tr) {
      if (m->n_rows == nTot && keep < nTot) m->shed_rows(keep, nTot - 1);
    }
  }

  // drop the estimation iterations an early stop skipped from every per-iteration history
  void autoStopTrim() {
    const uword ks = (uword)autoStopIter, ni = (uword)niter;
    if (par_hist.n_rows > ks) par_hist.shed_rows(ks, par_hist.n_rows - 1);
    const uword nr = (uword)N * nmcHist;
    if (nr > 0 && nphi > 0 && (uword)phiMHist.size() == nr * ni * nphi) {
      mat h(phiMHist.begin(), nr * ni, nphi, false, true);
      mat hk = h.rows(0, nr * ks - 1);
      NumericVector out((R_xlen_t)hk.n_elem);
      std::copy(hk.begin(), hk.end(), out.begin());
      out.attr("dim") = IntegerVector::create(N, nmcHist, (int)ks, nphi);
      phiMHist = out;
    }
    const uword nTot = ni + (uword)nSaCov;
    mat *tr[] = {&mcmcAccTrace, &mcmcAccColTrace, &mcmcStuckTrace, &phiSdTrace, &phiAcfTrace};
    for (mat *m : tr) {
      if (m->n_rows == nTot) m->shed_rows(ks, ni - 1);
    }
  }

  void savePhiM(unsigned int kiter, const mat &m) {
    const uword nr = (uword)N * nmcHist;
    mat h(phiMHist.begin(), nr * niter, nphi, false, true);
    h.rows(kiter * nr, (kiter + 1) * nr - 1) = m.rows(0, nr - 1);
  }

  // Enter the EM phase with the first nmcEm chains (saemControl(nmcEm=)).  The
  // SA statistics are per-chain averages, so they carry over unchanged; the
  // seed layout keeps the burn-in's chain count, so every draw keeps its seed.
  void nmcShrink() {
    const uword nr = (uword)N * nmcEm, no = (uword)ntotal * nmcEm;
    phiM = mat(phiM.rows(0, nr - 1));
    fsave = vec(fsave.head(no));
    cens = vec(cens.head(no));
    limit = vec(limit.head(no));
    ix_idM = umat(ix_idM.rows(0, nr - 1));
    mat &ue = current_saem_state->_saemUE;
    if (ue.n_rows > nr) ue = mat(ue.rows(0, nr - 1));
    nmc = nmcEm;
    nM = (int)nr;
    mx.nM = nM;
    DYF.zeros(mlen, nM);
    phi.set_size(N, nphi, nmc);
  }

  int plateauStop = 0;
  int plateauWindow = 50;
  double plateauTol = 1e-3;
  double plateauMinFrac = 0.5;
  int plateauIter = -1;
  int stopFilePoll = 0;
  int stopIter = -1;

  // the plateau test on the last plateauWindow EM iterations of par_hist
  bool plateauReached(unsigned int kiter) const {
    if (nPhase1 < 0 || plateauWindow < 1) return false;
    const int nEm = niter - nPhase1;
    const int minIter = nPhase1 + (int)std::ceil(plateauMinFrac * nEm);
    if ((int)kiter + 1 < minIter) return false;
    if ((int)kiter - plateauWindow < nPhase1) return false;
    const uword nOff = parHistOmegaOffPairs.n_rows;
    vec offScale(nOff);
    for (uword p = 0; p < nOff; ++p) {
      offScale(p) = std::sqrt(std::fabs(Gamma2_phi1(parHistOmegaOffPairs(p, 0), parHistOmegaOffPairs(p, 0)) *
                                        Gamma2_phi1(parHistOmegaOffPairs(p, 1), parHistOmegaOffPairs(p, 1))));
    }
    return saemPlateauWindow(par_hist.rows(kiter - plateauWindow, kiter),
                             parHistThetaKeep.n_elem, parHistOmegaKeep.n_elem, offScale, plateauTol);
  }

  // End the EM phase after nStop iterations: drop the rest from every per-iteration
  // history, so the run continues as one with nEm = nStop - nBurn.
  void truncateHistory(unsigned int nStop) {
    if (nStop >= (unsigned int)niter) return;
    par_hist = par_hist.rows(0, nStop - 1);
    const uword nr = (uword)N * nmcHist;
    mat h(phiMHist.begin(), nr * niter, nphi, false, true);
    NumericVector out((R_xlen_t)nStop * nr * nphi);
    mat o(out.begin(), nr * nStop, nphi, false, true);
    o = h.rows(0, nr * nStop - 1);
    out.attr("dim") = IntegerVector::create(N, nmcHist, (int)nStop, nphi);
    phiMHist = out;
    // keep the traces sized for the new total so mcmcCloseIter does not reset them
    auto cut = [&](mat &m) {
      if (m.n_rows < nStop) return;
      mat na(nSaCov, m.n_cols);
      na.fill(NA_REAL);
      m = join_cols(mat(m.rows(0, nStop - 1)), na);
    };
    cut(mcmcAccTrace); cut(mcmcStuckTrace); cut(phiSdTrace); cut(phiAcfTrace);
    cut(mcmcAccColTrace);
    niter = (int)nStop;
  }

  // Build fsb (predictions across all nmc chains) and ysb (observations
  // replicated nmc times) for a single endpoint b, used by the residual
  // parameter estimation switch cases.
  void buildFsbYsb(const uvec &idx, const vec &fsM, vec &fsb, vec &ysb) const {
    int nb_b = (int)idx.n_elem;
    uvec fsb_idx((arma::uword)(nmc * nb_b));
    for (int k = 0; k < nmc; k++) {
      fsb_idx.subvec((arma::uword)(k * nb_b), (arma::uword)((k + 1) * nb_b - 1)) =
        idx + (arma::uword)(k * ntotal);
    }
    fsb = fsM(fsb_idx);
    ysb = arma::repmat(ys(idx), (arma::uword)nmc, 1);
  }

  // Invert a symmetric covariance (omega) matrix.  If it is not positive
  // definite, project it to the nearest positive-definite matrix (in place, so
  // downstream chol()/set_mcmcphi() see the corrected matrix), warn the user
  // once, and return the inverse of the corrected matrix.
  bool _nearPdWarned = false;
  bool _nearPdDiagWarned = false;
  mat invSympdNearPd(mat &G, const char *what) {
    mat out;
    if (inv_sympd(out, G)) return out;
    mat pd;
    int how = nmNearPDKeepDiag(pd, G);
    if (how > 0) {
      G = pd;
      if (!_nearPdWarned) {
        Rcpp::warning(std::string(what) + " not PD; used its nearest PD matrix");
        _nearPdWarned = true;
      }
      if (how == 2 && !_nearPdDiagWarned) {
        Rcpp::warning(std::string(what) + " repair changed its variances");
        _nearPdDiagWarned = true;
      }
      if (inv_sympd(out, G)) return out;
    }
    // last resort: general inverse of the symmetrized matrix
    return inv(0.5 * (G + G.t()));
  }

  void set_mcmcphi(mcmcphi &mphi1,
		   const uvec i1,
		   const int nphi1,
		   const mat Gamma2_phi1,
		   const mat IGamma2_phi1,
		   const mat mprior_phi1) {
    mphi1.i = i1;
    mphi1.nphi = nphi1;
    mphi1.Gamma_phi=chol(Gamma2_phi1);
    mphi1.IGamma2_phi = IGamma2_phi1;
    mphi1.Gdiag_phi.zeros(nphi1, nphi1);
    mphi1.Gdiag_phi.diag() = sqrt(Gamma2_phi1.diag())*rmcmc;
    // upper chol U: noise*U has covariance U'U, so the walk is rmcmc^2*omega
    mphi1.Gwalk_phi = rwOmega ? mat(mphi1.Gamma_phi*rmcmc) : mphi1.Gdiag_phi;
    mphi1.mprior_phiM = repmat(mprior_phi1,nmc,1);
  }

  // do_mcmc's distribution==4 (general-likelihood) branch clamps: a legitimate
  // per-observation log-likelihood is capped at _saemGenLikCeiling (mirroring
  // case 1's own clamp of its scale g to [double_xmin, xmax] -- a genuine
  // log-density is unbounded above as the effective residual scale collapses
  // toward zero), and the shared +1e99 bad/NaN-solve sentinel is inverted to
  // _saemGenLikBadSolvePenalty (a strongly NEGATIVE value) rather than left
  // as +1e99, which DYF=-fck would otherwise reward as an almost-certain MCMC
  // accept.  Values, not derived constants: large enough to swamp any
  // realistic per-observation contribution in either direction.
  static constexpr double _saemGenLikCeiling = 700.0;
  static constexpr double _saemGenLikBadSolvePenalty = -1.0e10;

  // General likelihood: the prediction column is the per-observation loglik,
  // so the loss is -ll, clamped as above.
  void genLikDYF(const vec &f, const uvec &indioBase, mat &DYF) {
    const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
    for (int k = 0; k < nmc; k++) {
      vec fk = f.subvec(k * ntotal, (k + 1) * ntotal - 1);
      fk.elem(find(fk >= 1.0e99)).fill(_saemGenLikBadSolvePenalty);
      fk.elem(find(fk > _saemGenLikCeiling)).fill(_saemGenLikCeiling);
      DYF(indioBase + (arma::uword)k * stride) = -fk;
    }
  }

  // Accumulate one proposal block's acceptances.  `acc` holds the accepted ROW
  // indices; phiM stacks the nmc chains, so row r belongs to subject r % N.
  // `phiCol` is the global phi index kernel 3 proposed, and -1 for the kernels
  // that propose a whole block at once, where a per-column rate has no meaning.
  void mcmcRecordAccept(int method, const uvec &acc, int nM, int phiCol = -1) {
    if (method < 1 || method > 3 || nM <= 0) return;
    if (mcmcAccNum.n_elem != 3) { mcmcAccNum.zeros(3); mcmcAccDen.zeros(3); }
    mcmcAccNum(method - 1) += (double)acc.n_elem;
    mcmcAccDen(method - 1) += (double)nM;
    if (method == 3 && phiCol >= 0 && nphi > 0) {
      if ((int)mcmcAccNumCol.n_elem != nphi) {
        mcmcAccNumCol.zeros(nphi); mcmcAccDenCol.zeros(nphi);
      }
      if (phiCol < nphi) {
        mcmcAccNumCol(phiCol) += (double)acc.n_elem;
        mcmcAccDenCol(phiCol) += (double)nM;
      }
    }
    if (N > 0) {
      if ((int)mcmcAccById.n_elem != N) mcmcAccById.zeros(N);
      for (unsigned int j = 0; j < acc.n_elem; ++j) {
        mcmcAccById(acc(j) % (arma::uword)N) += 1.0;
      }
    }
  }

  // Close one iteration's diagnostics, after the whole MCMC block, so it sees
  // the chain as the M-step will see it.
  void mcmcCloseIter(unsigned int kiter, unsigned int niterTot, const mat &phiCur) {
    if ((int)mcmcAccTrace.n_rows != (int)niterTot) {
      mcmcAccTrace.set_size(niterTot, 3);              mcmcAccTrace.fill(NA_REAL);
      mcmcStuckTrace.set_size(niterTot, 1);            mcmcStuckTrace.fill(NA_REAL);
      phiSdTrace.set_size(niterTot, phiCur.n_cols);    phiSdTrace.fill(NA_REAL);
      phiAcfTrace.set_size(niterTot, phiCur.n_cols);   phiAcfTrace.fill(NA_REAL);
    }
    if (nphi > 0 && ((int)mcmcAccColTrace.n_rows != (int)niterTot ||
                     (int)mcmcAccColTrace.n_cols != nphi)) {
      mcmcAccColTrace.set_size(niterTot, nphi);        mcmcAccColTrace.fill(NA_REAL);
    }
    if (kiter >= niterTot) return;
    if (mcmcAccNum.n_elem == 3) {
      for (int k = 0; k < 3; ++k) {
        if (mcmcAccDen(k) > 0) mcmcAccTrace(kiter, k) = mcmcAccNum(k) / mcmcAccDen(k);
      }
    }
    if (nphi > 0 && (int)mcmcAccDenCol.n_elem == nphi) {
      for (int c = 0; c < nphi; ++c) {
        if (mcmcAccDenCol(c) > 0) mcmcAccColTrace(kiter, c) = mcmcAccNumCol(c) / mcmcAccDenCol(c);
      }
    }
    if ((int)mcmcAccById.n_elem == N && N > 0) {
      double nStuck = 0.0;
      for (int i = 0; i < N; ++i) if (mcmcAccById(i) <= 0.0) nStuck += 1.0;
      mcmcStuckTrace(kiter, 0) = nStuck / (double)N;
    }
    for (unsigned int c = 0; c < phiCur.n_cols; ++c) {
      vec col = phiCur.col(c);
      if (col.n_elem > 1) phiSdTrace(kiter, c) = arma::stddev(col);
      if (phiMprevIter.n_rows == phiCur.n_rows && phiMprevIter.n_cols == phiCur.n_cols) {
        vec pv = phiMprevIter.col(c);
        if (arma::stddev(col) > 1e-12 && arma::stddev(pv) > 1e-12) {
          phiAcfTrace(kiter, c) = arma::as_scalar(arma::cor(pv, col));
        }
      }
    }
    phiMprevIter = phiCur;
    mcmcAccNum.zeros(3); mcmcAccDen.zeros(3);
    if (nphi > 0) { mcmcAccNumCol.zeros(nphi); mcmcAccDenCol.zeros(nphi); }
    if (N > 0) mcmcAccById.zeros(N);
  }

  // --- likelihood penalty (likPenalty.h) ---------------------------------------
  void penSyncTheta() {
    PenThetaMean acc(_penTheta.size());
    for (size_t p = 0; p < _penMap.size(); ++p) acc.add(_penMap[p], Plambda((arma::uword)p));
    acc.apply(_penTheta);
  }

  // Residual slots of endpoint b in optimizer order: source (0 ares, 1 bres,
  // 2 cres, 3 lres); returns the slot count.
  int resPenSlots(int b, int *src) {
    static const int tab[11][4] = {
      {-1, -1, -1, -1}, {0, -1, -1, -1}, {1, -1, -1, -1}, {1, 2, -1, -1},
      {0, 1, -1, -1}, {0, 1, 2, -1}, {0, 3, -1, -1}, {1, 3, -1, -1},
      {1, 2, 3, -1}, {0, 1, 3, -1}, {0, 1, 2, 3}};
    int m = res_mod(b);
    if (m < 1 || m > 10) return 0;
    int n = 0;
    for (int k = 0; k < 4 && tab[m][k] >= 0; ++k) src[n++] = tab[m][k];
    return n;
  }

  // Point the residual penalty at endpoint b (scale: copies of the data in the
  // residual objective).  False when no penalty reaches its parameters.
  bool resPenSetup(int b, double scale) {
    _saemResPenN = 0;
    if (_penResMap.empty() || _penTheta.empty() || nlmixrPenNPop() == 0) return false;
    int src[4];
    const int n = resPenSlots(b, src);
    const int off = res_offset[b];
    bool any = false;
    for (int k = 0; k < n; ++k) {
      int t = (off + k) < (int)_penResMap.size() ? _penResMap[(size_t)(off + k)] : -1;
      _saemResPenTheta[k] = t;
      _saemResPenKind[k] = src[k] == 2 ? 1 : (src[k] == 3 ? 2 : 0);
      if (t >= 0) any = true;
    }
    if (!any) return false;
    _saemResPenN = n;
    _saemResPenTh = _penTheta;
    _saemResPenNe = penOmega(_saemResPenOm);
    _saemResPenNsub = N;
    _saemResPenScale = scale;
    return true;
  }

  // Penalize the residual optimizer of endpoint b (its objective sums nmc
  // copies of the data)
  void resPenWrap(int b) {
    if (!resPenSetup(b, (double)nmc)) return;
    _saemResPenInner = _saemFn;
    _saemFn = objResPen;
  }

  // Penalized closed-form add/prop SD: minimizes n*log(s^2) + ssr/s^2 + P(s)
  double resPenClosed(int b, double n, double ssr, double s0) {
    if (!resPenSetup(b, 1.0) || _saemResPenTheta[0] < 0 || !(s0 > 0.0) || !(n > 0.0)) return s0;
    auto f = [&](double x) {
      double s = exp(x), nat[4] = {s, NA_REAL, NA_REAL, NA_REAL};
      return 2.0 * n * x + ssr * exp(-2.0 * x) + saemResPenAt(nat);
    };
    double x = min1D(f, log(s0), 1e-8);
    return std::isfinite(x) ? exp(x) : s0;
  }

  // endpoint b's residual value from resPenSlots() source src
  double resPenValue(int b, int src) {
    switch (src) {
    case 0: return ares(b);
    case 1: return bres(b);
    case 2: return cres(b);
    default: return lres(b);
    }
  }

  // resPenClosed() from the variance sig2, which then holds the penalized
  // variance (the Louis information reads it as sigma2)
  double resPenClosedSig2(int b, double n, double ssr, double &sig2) {
    const double s0 = sqrt(sig2), s = resPenClosed(b, n, ssr, s0);
    if (s != s0) sig2 = s * s;
    return s;
  }

  // The residual values the penalty reads after endpoint b's update
  void resPenSync(int b) {
    if (_penResMap.empty() || _penTheta.empty()) return;
    int src[4];
    const int n = resPenSlots(b, src);
    for (int k = 0; k < n; ++k) {
      int r = res_offset[b] + k;
      int t = r < (int)_penResMap.size() ? _penResMap[(size_t)r] : -1;
      if (t >= 0 && t < (int)_penTheta.size()) _penTheta[(size_t)t] = resPenValue(b, src[k]);
    }
  }

  // Add the penalties (as a loss, -LL) for each chain row of phiMc: the
  // subject term, and the population term at the row's phi0 values, spread
  // over the N subjects (phi0 has no M-step curvature, so the penalty shapes
  // its sampling target instead).
  void penAddSubj(const mat &phiMc, vec &U) {
    if (nlmixrPenNSubject() > 0 && _penMphi1 != NULL) penAddSubjEta(phiMc, U);
    if (nlmixrPenNPop() > 0 && !_penMap.empty() && nphi0 > 0) penAddPhi0(phiMc, U);
  }

  // Subject penalty LL for subject id at phi1 deviations e1 (phi1 slot order).
  // The ABI orders etas as ini() does: phi1 slot q holds eta k when
  // _penEtaOrd[k] == q.
  double penSubjLL(int id, const double *e1, int nq, int nobs) {
    const bool reord = !_penEtaOrd.empty();
    const int ne = reord ? (int)_penEtaOrd.size() : nq;
    std::vector<double> eta((size_t)std::max(ne, 1));
    for (int k = 0; k < ne; ++k) {
      int q = reord ? _penEtaOrd[(size_t)k] : k;
      eta[(size_t)k] = (q >= 0 && q < nq) ? e1[q] : 0.0;
    }
    const int nt = (int)_penTheta.size();
    return nlmixrPenSubjAll(id, ne, nobs, eta.data(), nt, nt > 0 ? _penTheta.data() : NULL, NULL);
  }

  void penAddSubjEta(const mat &phiMc, vec &U) {
    const int nq = _penMphi1->nphi;
    std::vector<double> e1((size_t)std::max(nq, 1));
    for (arma::uword ii = 0; ii < U.n_elem; ++ii) {
      int id = (int)(ii % (arma::uword)N);
      for (int q = 0; q < nq; ++q) {
        e1[(size_t)q] = phiMc(ii, _penMphi1->i((arma::uword)q)) -
          _penMphi1->mprior_phiM(ii, (arma::uword)q);
      }
      int nobs = ii < ix_idM.n_rows ? (int)(ix_idM(ii, 1) - ix_idM(ii, 0) + 1) : 0;
      U(ii) -= penSubjLL(id, e1.data(), nq, nobs);
    }
  }

  void penAddPhi0(const mat &phiMc, vec &U) {
    std::vector<int> tOf((size_t)nphi0, -1);
    const arma::uword nr = MCOV0.n_rows;
    bool any = false;
    for (int c = 0; c < nphi0; ++c) {
      for (arma::uword k = 0; k < jcov0.n_elem; ++k) {
        if (jcov0(k) != (arma::uword)c * nr) continue;
        tOf[(size_t)c] = _penMap[(size_t)ilambda0(k)];
        if (tOf[(size_t)c] >= 0) any = true;
      }
    }
    if (!any) return;
    std::vector<double> th(_penTheta), om;
    const int nt = (int)th.size();
    const int ne = penOmega(om);
    for (arma::uword ii = 0; ii < U.n_elem; ++ii) {
      PenThetaMean acc(th.size());
      for (int c = 0; c < nphi0; ++c) acc.add(tOf[(size_t)c], phiMc(ii, i0((arma::uword)c)));
      acc.apply(th);
      U(ii) += 0.5 * nlmixrPenPopAll(nt, th.data(), ne, penOmPtr(om, ne), N, NULL, NULL) / (double)N;
    }
  }

  // Population penalty at block values b (Plambda positions ilam); g (natural,
  // per b element) is filled when non-NULL.  Returns -2LL-scale penalty.
  double penPopAtBlock(const vec &b, const uvec &ilam, vec *g) {
    std::vector<double> th(_penTheta);
    PenThetaMean acc(th.size());
    for (arma::uword j = 0; j < b.n_elem; ++j) acc.add(_penMap[(size_t)ilam(j)], b(j));
    acc.apply(th);
    const int nt = (int)th.size();
    std::vector<double> gt((size_t)nt, 0.0), om;
    const int ne = penOmega(om);
    int ok = 1;
    double v = nlmixrPenPopAll(nt, th.data(), ne, penOmPtr(om, ne), N,
                               g == NULL ? NULL : gt.data(), &ok);
    if (g != NULL) {
      g->zeros(b.n_elem);
      for (arma::uword j = 0; j < b.n_elem; ++j) {
        int t = _penMap[(size_t)ilam(j)];
        if (t < 0) continue;
        if (ok) {
          (*g)(j) = gt[(size_t)t] / (double)acc.n[(size_t)t];
        } else {
          double h = 1e-6 * std::max(1.0, std::fabs(b(j)));
          vec bp = b, bm = b;
          bp(j) += h; bm(j) -= h;
          (*g)(j) = (penPopAtBlock(bp, ilam, NULL) - penPopAtBlock(bm, ilam, NULL)) / (2.0 * h);
        }
      }
    }
    return v;
  }

  // Omega (phi1 order) as the ABI sees it: ini() eta order, neta x neta.
  // Returns neta (0 without etas).
  int penOmegaFrom(const mat &G, std::vector<double> &om) {
    if (!_penOmKind.empty()) return penOmegaFromMap(G, om);
    const bool reord = !_penEtaOrd.empty();
    const int ne = reord ? (int)_penEtaOrd.size() : (int)G.n_rows;
    om.assign((size_t)ne * (size_t)ne, 0.0);
    for (int k = 0; k < ne; ++k) {
      int q = reord ? _penEtaOrd[(size_t)k] : k;
      if (q < 0 || q >= (int)G.n_rows) continue;
      for (int l = 0; l < ne; ++l) {
        int r = reord ? _penEtaOrd[(size_t)l] : l;
        if (r >= 0 && r < (int)G.n_cols) om[(size_t)k + (size_t)l * ne] = G(q, r);
      }
    }
    return ne;
  }
  // ini() eta k's variance under the IOV map
  double penOmMapVar(const mat &G, int k) {
    const int a = _penOmOrd[(size_t)k], f = _penOmOff[(size_t)k], kk = _penOmKind[(size_t)k];
    if (kk == 0) return G(a, a);
    if (f < 0 || f >= (int)G.n_rows) return 0.0;
    return kk == 1 ? G(a, f) : G(a, a) - G(a, f);
  }
  int penOmegaFromMap(const mat &G, std::vector<double> &om) {
    const int ne = (int)_penOmKind.size();
    om.assign((size_t)ne * (size_t)ne, 0.0);
    auto ok = [&](int k) { return _penOmOrd[(size_t)k] >= 0 && _penOmOrd[(size_t)k] < (int)G.n_rows; };
    for (int k = 0; k < ne; ++k) {
      if (!ok(k)) continue;
      om[(size_t)k * (ne + 1)] = penOmMapVar(G, k);
      // an occasion variance is independent of every other eta
      if (_penOmKind[(size_t)k] == 2) continue;
      for (int l = 0; l < ne; ++l) {
        if (l == k || !ok(l) || _penOmKind[(size_t)l] == 2) continue;
        om[(size_t)k + (size_t)l * ne] = G(_penOmOrd[(size_t)k], _penOmOrd[(size_t)l]);
      }
    }
    return ne;
  }
  int penOmega(std::vector<double> &om) { return penOmegaFrom(Gamma2_phi1, om); }
  static const double *penOmPtr(const std::vector<double> &om, int ne) {
    return ne > 0 ? om.data() : NULL;
  }

  // population penalty (-2LL) at omega G (phi1 order), thetas at _penTheta
  double penPopAtOmega(const mat &G) {
    std::vector<double> om;
    int ne = penOmegaFrom(G, om);
    const int nt = (int)_penTheta.size();
    return nlmixrPenPopAll(nt, nt > 0 ? _penTheta.data() : NULL, ne, penOmPtr(om, ne), N,
                           NULL, NULL);
  }

  bool penOmFixed(unsigned int i, unsigned int j, unsigned int n) {
    return Gamma2_phi1fixed == 1 && (any(Gamma2_phi1fixedIx == i + j * n) ||
                                     any(Gamma2_phi1fixedIx == j + i * n));
  }
  // column c has no off-diagonal that is free or held non-zero in G0
  bool penOmDiagOnly(const mat &G0, unsigned int c, bool corr) {
    for (unsigned int cc = 0; cc < G0.n_rows; ++cc) {
      if (cc == c) continue;
      if ((corr && covstruct1(c, cc) != 0) || G0(c, cc) != 0.0) return false;
    }
    return true;
  }
  // column c is in a pooled (IOV) group; a group of one is an ordinary column
  bool penOmInPool(unsigned int c) {
    return omegaPool.n_elem == (unsigned int)nphi1 && omegaPool(c) >= 1 &&
      accu(omegaPool == omegaPool(c)) >= 2;
  }

  // Free entries outside the pooled groups, one parameter each
  void penOmOwnCells(unsigned int n, bool corr, penOmegaCells &cells, std::vector<char> &nonneg) {
    for (unsigned int j = 0; j < n; ++j) {
      for (unsigned int i = j; i < n; ++i) {
        if (i != j && (!corr || covstruct1(i, j) == 0)) continue;
        // a pooled column's entries are tied in penOmPoolCells(), or left to poolOmegaGroups()
        if (penOmInPool(i) || penOmInPool(j) || penOmFixed(i, j, n)) continue;
        // a zero moment carries no information: log(v) alone has no minimum
        if (_penMoment(i) <= 0.0 || _penMoment(j) <= 0.0) continue;
        cells.push_back({std::make_pair((arma::uword)i, (arma::uword)j)});
        nonneg.push_back(0);
      }
    }
  }

  // A pooled group's diagonal (and, in the collapsed form, its off-diagonal)
  // as one tied parameter; its moment counts the subject-occasions present
  void penOmPoolGroup(const mat &G0, bool corr, const uvec &ix, penOmegaCells &cells,
                      std::vector<char> &nonneg, vec &wDiag) {
    const unsigned int n = G0.n_rows;
    std::vector<std::pair<arma::uword, arma::uword> > dg, off;
    bool fixedG = false, offOk = corr, dOnly = true;
    for (unsigned int a = 0; a < ix.n_elem; ++a) {
      fixedG = fixedG || penOmFixed(ix(a), ix(a), n);
      dOnly = dOnly && penOmDiagOnly(G0, ix(a), corr);
      dg.emplace_back(ix(a), ix(a));
      for (unsigned int b = a + 1; b < ix.n_elem; ++b) {
        offOk = offOk && covstruct1(ix(b), ix(a)) != 0 && !penOmFixed(ix(b), ix(a), n);
        off.emplace_back(ix(b), ix(a));
      }
    }
    // no moment: nothing to estimate
    if (all(_penMoment(ix) <= 0.0)) return;
    // collapsed form: the off-diagonal is the between-subject variance
    if (offOk) { cells.push_back(off); nonneg.push_back(omegaPoolMean ? 1 : 0); }
    if (fixedG) return;
    vec cnt(ix.n_elem);
    for (unsigned int a = 0; a < ix.n_elem; ++a) cnt(a) = poolPresentCount(ix(a), ix(a));
    // no occasion present anywhere: nothing to estimate
    if (dOnly && accu(cnt) <= 0.0) return;
    cells.push_back(dg);
    nonneg.push_back(0);
    if (!dOnly) return;
    for (unsigned int a = 0; a < ix.n_elem; ++a) wDiag(ix(a)) = cnt(a);
  }
  void penOmPoolCells(const mat &G0, bool corr, penOmegaCells &cells, std::vector<char> &nonneg,
                      vec &wDiag) {
    if (omegaPool.n_elem != G0.n_rows || G0.n_rows == 0) return;
    for (unsigned int g = 1; g <= omegaPool.max(); ++g) {
      uvec ix = find(omegaPool == g);
      if (ix.n_elem >= 2) penOmPoolGroup(G0, corr, ix, cells, nonneg, wDiag);
    }
  }

  // Penalized omega M-step (likPenaltyOmega.h) on the estimated, non-fixed
  // entries of the closed-form update G1.  A pooled (IOV) group's tied entries
  // move as one parameter, and a diagonal-only column whose moment comes from
  // fewer than N subjects (a mixture component, the present occasions) keeps
  // that count in the likelihood.
  void penOmegaMstep(mat &G1, unsigned int kiter) {
    if (nlmixrPenNPop() == 0 || G1.n_elem == 0) return;
    const unsigned int n = G1.n_rows;
    const bool corr = kiter > (unsigned int)nb_correl;
    // candidates hold the structure and fixed values the update applies later
    mat G0 = G1 % covstruct1;
    if (!corr) G0 = diagmat(G0);
    if (Gamma2_phi1fixed == 1) G0.elem(Gamma2_phi1fixedIx) = Gamma2_phi1fixedValues(Gamma2_phi1fixedIx);
    // the variance floor the update applies afterwards; a zero moment is not PD
    if (minv.n_elem == (unsigned int)nphi && i1.n_elem == n) {
      vec gmin = minv(i1);
      for (unsigned int c = 0; c < n; ++c) G0(c, c) = std::max(G0(c, c), gmin(c));
    }
    _penMoment = G1.diag();
    vec wDiag(n);
    wDiag.fill(-1.0);
    if (g1Count.n_elem == n) {
      for (unsigned int c = 0; c < n; ++c) {
        if (g1Count(c) > 0.0 && penOmDiagOnly(G0, c, corr)) wDiag(c) = g1Count(c);
      }
    }
    penOmegaCells cells;
    std::vector<char> nonneg;
    penOmOwnCells(n, corr, cells, nonneg);
    penOmPoolCells(G0, corr, cells, nonneg, wDiag);
    if (penOmegaMstepCore(G0, G1, cells, (double)N,
                          [this](const mat &G) { return penPopAtOmega(G); }, wDiag,
                          &Gamma2_phi1, nonneg)) G1 = G0;
  }

  // Penalized M-step for one block: the update b0 (closed form, plus any
  // mixture/IOV adjustment) minimizes the -2LL quadratic (b-b0)'A(b-b0); with a
  // population penalty P the block minimizes that plus P(b) by damped Newton
  // (FD Hessian of P).  Centering on b0 rather than A^-1 r keeps the adjustments.
  void penMstep(vec &b, const mat &A, const uvec &fixedIx, const uvec &ilam) {
    if (_penMap.empty() || nlmixrPenNPop() == 0 || b.n_elem == 0) return;
    uvec f = penFreeIx(b.n_elem, fixedIx, ilam);
    if (f.n_elem == 0) return;
    const vec r = A * b;
    auto obj = [&](const vec &bb) {
      return as_scalar(bb.t() * A * bb) - 2.0 * dot(bb, r) + penPopAtBlock(bb, ilam, NULL);
    };
    double fcur = obj(b);
    for (int it = 0; it < 50; ++it) {
      vec gp;
      penPopAtBlock(b, ilam, &gp);
      vec g = 2.0 * (A * b - r) + gp;
      vec gf = g(f);
      mat H = penBlockHessian(b, A, f, ilam);
      vec step;
      if (!solve(step, H, gf) || !step.is_finite()) step = gf / std::max(1.0, norm(gf));
      double t = penLineSearch(b, f, step, fcur, obj);
      if (t <= 0.0 || norm(t * step) < 1e-10 * (1.0 + norm(b(f)))) break;
    }
    PenThetaMean acc(_penTheta.size());
    for (arma::uword j = 0; j < b.n_elem; ++j) acc.add(_penMap[(size_t)ilam(j)], b(j));
    acc.apply(_penTheta);
  }

  // block entries that are estimated and mapped to a theta
  uvec penFreeIx(arma::uword n, const uvec &fixedIx, const uvec &ilam) {
    std::vector<arma::uword> fr;
    for (arma::uword j = 0; j < n; ++j) {
      if (any(fixedIx == j)) continue;
      if (_penMap[(size_t)ilam(j)] < 0) continue;
      fr.push_back(j);
    }
    return uvec(fr);
  }

  // Hessian over the free entries f: 2A plus the FD Hessian of the penalty
  mat penBlockHessian(const vec &b, const mat &A, const uvec &f, const uvec &ilam) {
    mat H = 2.0 * A(f, f);
    for (arma::uword a = 0; a < f.n_elem; ++a) {
      double h = 1e-5 * std::max(1.0, std::fabs(b(f(a))));
      vec bp = b, bm = b, gpp, gpm;
      bp(f(a)) += h; bm(f(a)) -= h;
      penPopAtBlock(bp, ilam, &gpp);
      penPopAtBlock(bm, ilam, &gpm);
      vec col = (gpp - gpm) / (2.0 * h);
      for (arma::uword c = 0; c < f.n_elem; ++c) H(c, a) += col(f(c));
    }
    return 0.5 * (H + H.t());
  }

  // backtracking along -step on the free entries; returns the accepted step
  // length (0 when no decrease), updating b and fcur
  template <class Obj>
  double penLineSearch(vec &b, const uvec &f, const vec &step, double &fcur, Obj obj) {
    double tKept = 0.0;
    newtonBacktrack(1.0, 2.0, 30, [&](double t) {
      vec bn = b;
      bn(f) -= t * step;
      double fn = obj(bn);
      if (!(R_FINITE(fn) && fn <= fcur)) return false;
      b = bn; fcur = fn; tKept = t;
      return true;
    });
    return tKept;
  }

  void do_mcmc(const int method,
               const int nu,
               const mcmcaux &mx,
               const mcmcphi &mphi,
               mat &DYF,
               mat &phiM,
               vec &U_y,
               vec &U_phi,
               vec &cur_fsave,
               vec &cur_cens,
               vec &cur_limit,
               int kiter,
               int mixIdx = 0) {
    mat fcMat;
    vec fc, fs, Uc_y, Uc_phi, deltu, massQ;
    uvec ind, massOff;
    arma::vec accU(mx.nM);   // per-block threefry acceptance uniforms

    uvec i=mphi.i;
    double double_xmin = 1.0e-200;                               //FIXME hard-coded xmin, also in neldermean.hpp
    double xmax = 1e300;
    for (int u=0; u<nu; u++)
      for (int k1=0; k1<mphi.nphi; k1++) {
        mat phiMc=phiM;
        // proposal noise and acceptance uniforms, drawn before the solve
        const uint64_t seedOff = _seedLayout.step(kiter, mixIdx > 0 ? mixIdx - 1 : 0,
                                                  mphi.block, method, u, k1);
        switch (method) {
        case 1: {
          mat noise(mx.nM, mphi.nphi); _saemDrawRows(saemSeed, seedOff, noise, accU);
          phiMc.cols(i)=noise*mphi.Gamma_phi % current_saem_state->_saemUE.cols(i) +
            mphi.mprior_phiM;
          break;
        }
        case 2: {
          mat noise(mx.nM, mphi.nphi); _saemDrawRows(saemSeed, seedOff, noise, accU);
          phiMc.cols(i)=phiM.cols(i) +
            noise*mphi.Gwalk_phi % current_saem_state->_saemUE.cols(i);
          break;
        }
        case 3: {
          mat noise(mx.nM, 1); _saemDrawRows(saemSeed, seedOff, noise, accU);
          phiMc.col(i(k1))=phiM.col(i(k1))+
            noise.col(0)*mphi.Gdiag_phi(k1,k1) % current_saem_state->_saemUE.col(i(k1));
          break;
        }
        case 4: {
          // independence proposal N(m_s, L_s L_s'); massQ holds log q(cur) - log q(cand)
          mat noise(mx.nM, mphi.nphi); _saemDrawRows(saemSeed, seedOff, noise, accU);
          massPropose(noise, i, phiM, phiMc, massQ, massOff);
          break;
        }
        }

        fcMat = nmRngGuard([&]{ return user_fn(phiMc, mx.evtM, mx.optM); });
        cur_limit = fcMat.col(2);
        cur_cens = fcMat.col(1);

        fc = fcMat.col(0);
        fs = fc;
        switch (distribution) {
        case 1:
          {
            // Build yt once: does not depend on chain index k
            vec yt = hasFixedObsTransform ? yTrans : mx.y;
            if (!hasFixedObsTransform) {
              for (int i = ntotal; i--;) {
                int cur = ix_endpnt(i);
                yt(i) = _powerD(mx.y(i), lambda(cur), yj(cur), low(cur), hi(cur));
              }
            }
            const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
            for (int k = 0; k < nmc; k++) {
              int obs_start = k * ntotal;
              vec fsk = fs.subvec(obs_start, obs_start + ntotal - 1);
              const vec limitk = cur_limit.subvec(obs_start, obs_start + ntotal - 1);
              const vec censk = cur_cens.subvec(obs_start, obs_start + ntotal - 1);
              _scratch_ft = fsk;
              _scratch_limitT = limitk;
              for (int i = ntotal; i--;) {
                int cur = ix_endpnt(i);
                _scratch_limitT(i) = _powerD(limitk(i), lambda(cur), yj(cur), low(cur), hi(cur));
                _scratch_ft(i) = _powerD(fsk(i), lambda(cur), yj(cur), low(cur), hi(cur));
                _scratch_ftT(i) = handleF(propT(cur), _scratch_ft(i), fsk(i), false, true);
              }
              saemFormG(_scratch_g, vecares, vecbres, _scratch_ftT, veccres, vecaddProp);
              saemFoceiSdVec(_scratch_g);
              _scratch_g.elem(find(_scratch_g == 0.0)).fill(1);
              _scratch_g.elem(find(_scratch_g < double_xmin)).fill(double_xmin);
              _scratch_g.elem(find(_scratch_g > xmax)).fill(xmax);
              _scratch_indio = mx.indio + (arma::uword)k * stride;
              DYF(_scratch_indio) = arDYFhyp(yt, _scratch_ft, _scratch_g);
              applyCensLoss(DYF, _scratch_indio, censk, yt, _scratch_limitT,
                            _scratch_ftAr, _scratch_gAr);
            }
          }
          break;
        case 2:
          {
            const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
            for (int k = 0; k < nmc; k++) {
              vec fck = fc.subvec(k * ntotal, (k + 1) * ntotal - 1);
              _scratch_indio = mx.indio + (arma::uword)k * stride;
              DYF(_scratch_indio) = -mx.y % log(fck) + fck;
            }
          }
          break;
        case 3:
          {
            const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
            for (int k = 0; k < nmc; k++) {
              vec fck = fc.subvec(k * ntotal, (k + 1) * ntotal - 1);
              _scratch_indio = mx.indio + (arma::uword)k * stride;
              DYF(_scratch_indio) = -mx.y % log(fck) - (1 - mx.y) % log(1 - fck);
            }
          }
          break;
        case 4:
          {
            // clamped so a scale collapse or a failed solve cannot win (see genLikDYF)
            genLikDYF(fc, mx.indio, DYF);
          }
          break;
        }

        Uc_y=sum(DYF,0).t();
        penAddSubj(phiMc, Uc_y);
        if (method==1) {
          deltu=Uc_y-U_y;
        }
        else {
          mat dphic=phiMc.cols(i)-mphi.mprior_phiM;
          Uc_phi=0.5*sum(dphic%(dphic*mphi.IGamma2_phi),1);
          deltu=Uc_y-U_y+Uc_phi-U_phi;
        }
        if (method == 4) {
          deltu -= massQ;
          deltu.elem(find(massOff == 1)).fill(datum::inf);
        }

        ind=find( deltu < -log(accU) );
        if (method == 4) {
          massAccN += (double)ind.n_elem;
          massAccD += (double)(mx.nM - (int)accu(massOff));
        }
        mcmcRecordAccept(method, ind, mx.nM,
                         (method == 3 && (unsigned int)k1 < i.n_elem)
                         ? (int)i(k1) : -1);
        phiM(ind,i)=phiMc(ind,i);
        U_y(ind)=Uc_y(ind);
        if (method>1) {
          U_phi(ind)=Uc_phi(ind);
        }
        ind = getObsIdx(ix_idM.rows(ind));
        cur_fsave(ind)=fs(ind);
        if (method != 3) {
          break;
        }
      }
    setRxThreadId(-1);
  }

  // Mass-matrix candidates for every chain row; a row without a usable factor, or
  // with a masked phi1 column, is flagged in massOff and left unproposed.
  void massPropose(const mat &noise, const uvec &i, const mat &phiM, mat &phiMc,
                   vec &massQ, uvec &massOff) {
    const int nM = static_cast<int>(noise.n_rows);
    massQ.zeros(nM);
    massOff.zeros(nM);
    for (int r = 0; r < nM; ++r) {
      const int s = r % N;
      const uvec rr = {static_cast<uword>(r)};
      if (!massOk(s)) { massOff(r) = 1; continue; }
      // a masked (uninformative) column stays put; the rest are proposed from
      // their marginal, so one masked eta no longer switches the kernel off
      std::vector<uword> on;
      for (uword c = 0; c < i.n_elem; ++c) {
        if (current_saem_state->_saemUE(r, i(c)) != 0.0) on.push_back(c);
      }
      if (on.empty()) { massOff(r) = 1; continue; }
      vec z, m;
      mat L;
      uvec cols;
      if (on.size() == i.n_elem) {
        cols = i;
        L = massL.slice(s);
        m = massM1.row(s).t();
        z = noise.row(r).t();
      } else {
        const uvec a = conv_to<uvec>::from(on);
        cols = i(a);
        const mat Sa = massS.slice(s).submat(a, a);
        if (!chol(L, Sa, "lower")) { massOff(r) = 1; continue; }
        const vec mAll = massM1.row(s).t();
        m = mAll(a);
        const vec nz = noise.row(r).t();
        z = nz(a);
      }
      phiMc.submat(rr, cols) = (m + L * z).t();
      const vec w = solve(trimatl(L), phiM.submat(rr, cols).t() - m);
      massQ(r) = 0.5 * dot(z, z) - 0.5 * dot(w, w);
    }
  }

  // Fold this iteration's phi1 chains into each subject's running mean and second
  // moment (gain n^-kappa1B), then refresh the proposal factors.
  void massUpdate(const mat &phiM) {
    if (nuMass <= 0 || nphi1 <= 0 || nMix > 1) return;
    if (massM1.n_rows != (uword)N || massM1.n_cols != (uword)nphi1) {
      massM1.zeros(N, nphi1);
      massM2.zeros(nphi1, nphi1, N);
      massL.zeros(nphi1, nphi1, N);
      massOk.zeros(N);
      massN = 0;
    }
    ++massN;
    const double g = std::pow((double)massN, -massKappa);
    for (int s = 0; s < N; ++s) {
      vec xbar = zeros<vec>(nphi1);
      mat xx = zeros<mat>(nphi1, nphi1);
      for (int k = 0; k < nmc; ++k) {
        const uvec rr = {(uword)(k * N + s)};
        const vec x = phiM.submat(rr, i1).t();
        xbar += x;
        xx += x * x.t();
      }
      xbar /= (double)nmc;
      xx /= (double)nmc;
      massM1.row(s) += g * (xbar.t() - massM1.row(s));
      massM2.slice(s) += g * (xx - massM2.slice(s));
    }
    if (massN < massStart) return;
    if (massS.n_slices != (uword)N) massS.zeros(nphi1, nphi1, N);
    for (int s = 0; s < N; ++s) massFactor(s);
  }

  // Refresh subject s's proposal factor from its running moments.
  void massFactor(int s) {
    const vec m = massM1.row(s).t();
    mat S = massM2.slice(s) - m * m.t();
    S = 0.5 * (S + S.t());
    massOk(s) = 0u;
    if (!S.is_finite()) return;
    const double sc = std::max(1e-12, max(abs(S.diag())));
    mat L, Sj;
    // escalate the jitter (1e-8 .. 1e-2); a subject that still will not factor falls back to
    // its own diagonal rather than dropping out of the kernel
    bool got = newtonRidgeChol(S, L, NewtonRidge{1e-8, 0.0, 100.0, sc, 4}, &Sj);
    if (!got) {
      Sj = diagmat(clamp(S.diag(), 1e-8 * sc, datum::inf));
      got = chol(L, Sj, "lower");
    }
    if (got && L.is_finite()) {
      massL.slice(s) = L;
      massS.slice(s) = Sj;
      massOk(s) = 1u;
    }
  }

  // MSAEM (Lavielle & Mbogning 2014): mixture-weighted (log-sum-exp) observation loss for a
  // candidate phi, evaluated under every component. mix() only lets the component affect which
  // observation columns are read, so only this loss needs mixture treatment; the prior penalty
  // (in do_mcmc_msaem()) stays a standard single-Gaussian quadratic form.
  vec mixObsLoss(const mat &phiC, const mcmcaux &mx) {
    double double_xmin = 1.0e-200;
    double xmax = 1e300;
    mat lossByM(mx.nM, nMix);
    for (int mHyp = 0; mHyp < nMix; mHyp++) {
      current_saem_state->_saemMixest = mHyp + 1;
      mat fcMat = nmRngGuard([&]{ return user_fn(phiC, mx.evtM, mx.optM); });
      vec curLimit = fcMat.col(2);
      vec curCens = fcMat.col(1);
      vec fc = fcMat.col(0);
      vec fs = fc;
      mat DYFm = zeros<mat>(mlen, mx.nM);
      switch (distribution) {
      case 1:
        {
          vec yt = hasFixedObsTransform ? yTrans : mx.y;
          if (!hasFixedObsTransform) {
            for (int i = ntotal; i--;) {
              int cur = ix_endpnt(i);
              yt(i) = _powerD(mx.y(i), lambda(cur), yj(cur), low(cur), hi(cur));
            }
          }
          const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
          for (int k = 0; k < nmc; k++) {
            int obs_start = k * ntotal;
            vec fsk = fs.subvec(obs_start, obs_start + ntotal - 1);
            const vec limitk = curLimit.subvec(obs_start, obs_start + ntotal - 1);
            const vec censk = curCens.subvec(obs_start, obs_start + ntotal - 1);
            _scratch_ft = fsk;
            _scratch_limitT = limitk;
            for (int i = ntotal; i--;) {
              int cur = ix_endpnt(i);
              _scratch_limitT(i) = _powerD(limitk(i), lambda(cur), yj(cur), low(cur), hi(cur));
              _scratch_ft(i) = _powerD(fsk(i), lambda(cur), yj(cur), low(cur), hi(cur));
              _scratch_ftT(i) = handleF(propT(cur), _scratch_ft(i), fsk(i), false, true);
            }
            saemFormG(_scratch_g, vecares, vecbres, _scratch_ftT, veccres, vecaddProp);
            saemFoceiSdVec(_scratch_g);
            _scratch_g.elem(find(_scratch_g == 0.0)).fill(1);
            _scratch_g.elem(find(_scratch_g < double_xmin)).fill(double_xmin);
            _scratch_g.elem(find(_scratch_g > xmax)).fill(xmax);
            _scratch_indio = mx.indio + (arma::uword)k * stride;
            DYFm(_scratch_indio) = arDYFhyp(yt, _scratch_ft, _scratch_g);
            applyCensLoss(DYFm, _scratch_indio, censk, yt, _scratch_limitT,
                          _scratch_ftAr, _scratch_gAr);
          }
        }
        break;
      case 2:
        {
          const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
          for (int k = 0; k < nmc; k++) {
            vec fck = fc.subvec(k * ntotal, (k + 1) * ntotal - 1);
            _scratch_indio = mx.indio + (arma::uword)k * stride;
            DYFm(_scratch_indio) = -mx.y % log(fck) + fck;
          }
        }
        break;
      case 3:
        {
          const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
          for (int k = 0; k < nmc; k++) {
            vec fck = fc.subvec(k * ntotal, (k + 1) * ntotal - 1);
            _scratch_indio = mx.indio + (arma::uword)k * stride;
            DYFm(_scratch_indio) = -mx.y % log(fck) - (1 - mx.y) % log(1 - fck);
          }
        }
        break;
      case 4:
        {
          genLikDYF(fc, mx.indio, DYFm);
        }
        break;
      }
      lossByM.col(mHyp) = sum(DYFm, 0).t();
    }
    current_saem_state->_saemMixest = 0;

    vec result(mx.nM);
    for (int row = 0; row < mx.nM; row++) {
      double minL = lossByM(row, 0);
      for (int m = 1; m < nMix; m++) {
        if (lossByM(row, m) < minL) minL = lossByM(row, m);
      }
      double sumExp = 0.0;
      for (int m = 0; m < nMix; m++) {
        sumExp += mixProb(m) * exp(minL - lossByM(row, m));
      }
      if (sumExp <= 0.0) sumExp = 1e-300;
      result(row) = minL - log(sumExp);
    }
    penAddSubj(phiC, result);
    return result;
  }

  // Per-row (subject x chain) observation loss of phi matrix cand under
  // mixture hypothesis mHyp (0-indexed); leaves _saemMixest at 0.
  vec mixHypRowLoss(const mat &cand, int mHyp, vec *fOut = nullptr) {
    double double_xmin = 1.0e-200;
    double xmax = 1e300;
    current_saem_state->_saemMixest = mHyp + 1;
    mat hypMat = user_fn(cand, evt, optM);
    vec fHyp = hypMat.col(0);
    if (fOut) *fOut = fHyp;
    vec censHyp = hypMat.col(1);
    vec limitHyp = hypMat.col(2);
    mat DYFhyp = zeros<mat>(mlen, nM);
    if (distribution == 1) {
      vec yt = hasFixedObsTransform ? yTrans : y;
      if (!hasFixedObsTransform) {
        for (int i = ntotal; i--;) {
          int cur = ix_endpnt(i);
          yt(i) = _powerD(y(i), lambda(cur), yj(cur), low(cur), hi(cur));
        }
      }
      const arma::uword stride = (arma::uword)N * (arma::uword)mlen;
      for (int k = 0; k < nmc; k++) {
        int obs_start = k * ntotal;
        vec fk = fHyp.subvec(obs_start, obs_start + ntotal - 1);
        const vec censk = censHyp.subvec(obs_start, obs_start + ntotal - 1);
        const vec limitk = limitHyp.subvec(obs_start, obs_start + ntotal - 1);
        _scratch_ft = fk;
        _scratch_limitT = limitk;
        for (int i = ntotal; i--;) {
          int cur = ix_endpnt(i);
          _scratch_limitT(i) = _powerD(limitk(i), lambda(cur), yj(cur), low(cur), hi(cur));
          _scratch_ft(i) = _powerD(fk(i), lambda(cur), yj(cur), low(cur), hi(cur));
          _scratch_ftT(i) = handleF(propT(cur), _scratch_ft(i), fk(i), false, true);
        }
        saemFormG(_scratch_g, vecares, vecbres, _scratch_ftT, veccres, vecaddProp);
        saemFoceiSdVec(_scratch_g);
        _scratch_g.elem(find(_scratch_g == 0.0)).fill(1.0);
        _scratch_g.elem(find(_scratch_g < double_xmin)).fill(double_xmin);
        _scratch_g.elem(find(_scratch_g > xmax)).fill(xmax);
        _scratch_indio = indio + (arma::uword)k * stride;
        DYFhyp(_scratch_indio) = arDYFhyp(yt, _scratch_ft, _scratch_g);
        applyCensLoss(DYFhyp, _scratch_indio, censk, yt, _scratch_limitT,
                      _scratch_ftAr, _scratch_gAr);
      }
    } else {
      for (int k = 0; k < nmc; k++) {
        vec fk = fHyp.subvec(k * ntotal, (k + 1) * ntotal - 1);
        uvec indio_k = indio + (arma::uword)k * (arma::uword)(N * mlen);
        if (distribution == 2) {
          DYFhyp(indio_k) = -y % log(fk) + fk;
        } else if (distribution == 3) {
          DYFhyp(indio_k) = -y % log(fk) - (1 - y) % log(1 - fk);
        } else if (distribution == 4) {
          // general likelihood: the prediction column is the per-observation loglik
          DYFhyp(indio_k) = -fk;
        }
      }
    }
    current_saem_state->_saemMixest = 0;
    // an undefined loss must lose the argmin, not win it by comparing false
    vec L = sum(DYFhyp, 0).t();
    L.elem(find_nonfinite(L)).fill(datum::inf);
    return L;
  }

  // Model-aware naive classification, used for MSAEM's stratified init (once
  // before iteration 1): for each subject/hypothesis, shift phi1's owned columns
  // toward/away from that hypothesis (pertSd BSV-SD) and evaluate the compiled
  // model's actual fit.  Returns the per-subject argmin-hypothesis
  // classification (1-indexed).
  uvec mixNaiveClassify(double pertSd) {
    mat lossByHyp(N, nMix, fill::zeros);
    // phi0 columns (fixed-effect-only parameters) carry a search variance of 1 in
    // phiM, not a real BSV, so a subject's draw sits e-fold off the population value
    // and swamps the between-component signal the classification is measuring.  Judge
    // every hypothesis at the population value instead (#1058); the phi1 (eta) columns
    // stay at their draws, which are genuine subject-level values.
    mat basePhi = phiM;
    if (nphi0 > 0) basePhi.cols(i0) = repmat(mprior_phi0, nmc, 1);
    for (int mHyp = 0; mHyp < nMix; mHyp++) {
      mat cand = basePhi;
      if (omegaShareSubpop.n_elem == (unsigned int)nphi1) {
        for (unsigned int c = 0; c < (unsigned int)nphi1; c++) {
          unsigned int subpop = omegaShareSubpop(c);
          if (subpop < 1) continue;
          double sdCol = std::sqrt(Gamma2_phi1(c, c));
          if (!std::isfinite(sdCol) || sdCol <= 0) continue;
          double shift = (subpop == (unsigned int)(mHyp + 1)) ? pertSd * sdCol : -pertSd * sdCol;
          cand.col(i1(c)) += shift;
        }
      }
      vec U_y_hyp = mixHypRowLoss(cand, mHyp);
      for (int i = 0; i < N; i++) {
        double sumL = 0.0;
        for (int k = 0; k < nmc; k++) sumL += U_y_hyp(i + k * N);
        lossByHyp(i, mHyp) = sumL / nmc;
      }
    }
    return mixArgminClass(lossByHyp);
  }

  uvec mixArgminClass(const mat &lossByHyp) {
    uvec cls(N);
    for (int i = 0; i < N; i++) {
      unsigned int best = 0;
      double bestL = lossByHyp(i, 0);
      for (int m = 1; m < nMix; m++) {
        if (lossByHyp(i, m) < bestL) { bestL = lossByHyp(i, m); best = (unsigned int)m; }
      }
      cls(i) = best + 1;
    }
    return cls;
  }

  // regress joint loss: hypothesis loss plus the eta prior penalty
  vec mixJointLoss(const mat &cand, int mHyp, vec *fOut, const mat &priorPhi1,
                   const mat &igam) {
    vec L = mixHypRowLoss(cand, mHyp, fOut);
    if (nphi1 > 0) {
      mat d = cand.cols(i1) - priorPhi1;
      L += 0.5 * sum(d % (d * igam), 1);
    }
    L.elem(find_nonfinite(L)).fill(1e300);
    return L;
  }

  // one axis sweep at the given step (in eta SDs); true when any row moved
  bool mixAxisSweep(mat &cur, vec &curL, int mHyp, double step, const vec &sdCol,
                    const mat &priorPhi1, const mat &igam) {
    bool any = false;
    for (int c = 0; c < nphi1; c++) {
      if (sdCol(c) <= 0) continue;
      uvec colIx(1); colIx(0) = i1(c);
      for (int rep = 0; rep < 3; rep++) {
        bool moved = false;
        for (int dir = -1; dir <= 1; dir += 2) {
          mat cand = cur;
          cand.col(i1(c)) += dir * step * sdCol(c);
          vec candL = mixJointLoss(cand, mHyp, nullptr, priorPhi1, igam);
          uvec better = find(candL < curL);
          if (better.n_elem == 0) continue;
          moved = true;
          cur.submat(better, colIx) = cand.submat(better, colIx);
          curL(better) = candL(better);
        }
        if (!moved) break;
        any = true;
      }
    }
    return any;
  }

  // axis sweeps alone stall on a ridge of correlated etas, so each sweep is
  // followed by a Hooke-Jeeves pattern move along its net displacement
  void mixPatternSearch(mat &cur, vec &curL, int mHyp, double step, const vec &sdCol,
                        const mat &priorPhi1, const mat &igam) {
    for (int sweep = 0; sweep < 10; sweep++) {
      mat start = cur;
      if (!mixAxisSweep(cur, curL, mHyp, step, sdCol, priorPhi1, igam)) break;
      mat cand = cur;
      cand.cols(i1) += cur.cols(i1) - start.cols(i1);
      vec candL = mixJointLoss(cand, mHyp, nullptr, priorPhi1, igam);
      uvec better = find(candL < curL);
      if (better.n_elem == 0) continue;
      cur.rows(better) = cand.rows(better);
      curL(better) = candL(better);
    }
  }

  // mixProbMethod="regress" membership (#1296): MAP classification at each
  // subject's own etas.  Judging every hypothesis at the initial draws (and the
  // initial residual) lets whichever hypothesis over-predicts win, so each
  // hypothesis gets its own per-subject eta mode (deterministic coordinate
  // pattern search on the joint loss, phi0 at the population value) and the
  // residual is re-estimated from the classified mode fits between rounds.
  uvec mixModeClassify() {
    const vec aresSav = ares, bresSav = bres, vecaresSav = vecares, vecbresSav = vecbres;
    mat basePhi = phiM;
    if (nphi1 > 0) basePhi.cols(i1) = repmat(mprior_phi1, nmc, 1);
    if (nphi0 > 0) basePhi.cols(i0) = repmat(mprior_phi0, nmc, 1);
    mat priorPhi1 = repmat(mprior_phi1, nmc, 1);
    mat igam;
    if (nphi1 > 0 && !inv_sympd(igam, Gamma2_phi1)) {
      igam = diagmat(1.0 / Gamma2_phi1.diag());
    }
    vec sdCol(nphi1, fill::zeros);
    for (int c = 0; c < nphi1; c++) {
      double v = Gamma2_phi1(c, c);
      if (std::isfinite(v) && v > 0 && std::isfinite(igam(c, c))) sdCol(c) = std::sqrt(v);
    }
    auto jointLoss = [&](const mat &cand, int mHyp, vec *fOut) -> vec {
      return mixJointLoss(cand, mHyp, fOut, priorPhi1, igam);
    };
    field<mat> mode(nMix);
    field<vec> fMode(nMix);
    for (int mHyp = 0; mHyp < nMix; mHyp++) mode(mHyp) = basePhi;
    // halving steps, in eta SDs, down to 2^-10 so a tight residual still finds
    // each hypothesis' mode
    std::vector<double> steps;
    for (double st = 2.0; st >= 1.0 / 1024.0; st /= 2.0) steps.push_back(st);
    uvec cls(N, fill::zeros);
    for (int round = 0; round < 3; round++) {
      mat lossByHyp(N, nMix, fill::zeros);
      for (int mHyp = 0; mHyp < nMix; mHyp++) {
        mat &cur = mode(mHyp);
        vec curL = jointLoss(cur, mHyp, nullptr);
        for (int pass = 0; pass < (round == 0 ? 2 : 1); pass++) {
          for (size_t si = (round == 0 ? 0 : 2); si < steps.size(); si++) {
            mixPatternSearch(cur, curL, mHyp, steps[si], sdCol, priorPhi1, igam);
          }
        }
        // the same residual for every hypothesis this round, so the final
        // call for the predictions also gives the loss
        curL = jointLoss(cur, mHyp, &fMode(mHyp));
        double lp = (mixProb(mHyp) > 0) ? std::log(mixProb(mHyp)) : -1e300;
        for (int i = 0; i < N; i++) {
          double sumL = 0.0;
          for (int k = 0; k < nmc; k++) sumL += curL(i + k * N);
          lossByHyp(i, mHyp) = sumL / nmc - lp;
        }
      }
      uvec newCls = mixArgminClass(lossByHyp);
      if (round > 0 && all(newCls == cls)) break;
      cls = newCls;
      if (distribution != 1) break;
      // residual from each subject's own-hypothesis mode fit (chain 0)
      vec fBest = fMode(0).subvec(0, ntotal - 1);
      for (int idx = 0; idx < ntotal; idx++) {
        fBest(idx) = fMode(cls(obs_subject(idx)) - 1)(idx);
      }
      warmStartResid(fBest, true);
    }
    ares = aresSav; bres = bresSav; vecares = vecaresSav; vecbres = vecbresSav;
    return cls;
  }

  // MSAEM's S-step MCMC kernel: same proposal/prior machinery as do_mcmc(), but acceptance
  // uses mixture-weighted mixObsLoss() instead of a single hypothesis's DYF. No column is ever
  // masked or frozen -- every proposal is judged against the full mixture density, avoiding the
  // label-simulation instability the paper documents.
  void do_mcmc_msaem(const int method,
                      const int nu,
                      const mcmcaux &mx,
                      const mcmcphi &mphi,
                      mat &phiM,
                      vec &U_y,
                      vec &U_phi,
                      int kiter) {
    mat phiMc;
    vec Uc_y, Uc_phi, deltu;
    uvec ind;
    uvec i = mphi.i;
    arma::vec accU(mx.nM);

    for (int u = 0; u < nu; u++)
      for (int k1 = 0; k1 < mphi.nphi; k1++) {
        phiMc = phiM;
        const uint64_t seedOff = _seedLayout.step(kiter, 0, mphi.block, method, u, k1);
        switch (method) {
        case 1: {
          mat noise(mx.nM, mphi.nphi); _saemDrawRows(saemSeed, seedOff, noise, accU);
          phiMc.cols(i) = noise * mphi.Gamma_phi % current_saem_state->_saemUE.cols(i) +
            mphi.mprior_phiM;
          break;
        }
        case 2: {
          mat noise(mx.nM, mphi.nphi); _saemDrawRows(saemSeed, seedOff, noise, accU);
          phiMc.cols(i) = phiM.cols(i) +
            noise * mphi.Gwalk_phi % current_saem_state->_saemUE.cols(i);
          break;
        }
        case 3: {
          mat noise(mx.nM, 1); _saemDrawRows(saemSeed, seedOff, noise, accU);
          phiMc.col(i(k1)) = phiM.col(i(k1)) +
            noise.col(0) * mphi.Gdiag_phi(k1, k1) % current_saem_state->_saemUE.col(i(k1));
          break;
        }
        }

        Uc_y = mixObsLoss(phiMc, mx);

        if (method == 1) {
          deltu = Uc_y - U_y;
        } else {
          mat dphic = phiMc.cols(i) - mphi.mprior_phiM;
          Uc_phi = 0.5 * sum(dphic % (dphic * mphi.IGamma2_phi), 1);
          deltu = Uc_y - U_y + Uc_phi - U_phi;
        }

        ind = find(deltu < -log(accU));
        mcmcRecordAccept(method, ind, mx.nM,
                         (method == 3 && (unsigned int)k1 < i.n_elem)
                         ? (int)i(k1) : -1);
        phiM(ind, i) = phiMc(ind, i);
        U_y(ind) = Uc_y(ind);
        if (method > 1) {
          U_phi(ind) = Uc_phi(ind);
        }
        if (method < 3) {
          break;
        }
      }
    setRxThreadId(-1);
  }
};

// phi0 objective trampoline for the general-likelihood direct optimization
// @param p free (non-FIXED) phi0 values
// @return the phi0 objective
// @noRd
static double gPhi0Obj(const double *p) {
  for (size_t i = 0; i < gPhi0FreeIx.size(); ++i) {
    gPhi0Full[gPhi0FreeIx[i]] = p[i];
  }
  return gPhi0Self->phi0Objective(gPhi0Full.memptr());
}

// phi1 objective trampoline for the general-likelihood direct optimization
// @param p free (non-FIXED) phi1 values
// @return the phi1 objective
// @noRd
static double gPhi1Obj(const double *p) {
  for (size_t i = 0; i < gPhi1FreeIx.size(); ++i) {
    gPhi1Full[gPhi1FreeIx[i]] = p[i];
  }
  return gPhi1Self->phi1Objective(gPhi1Full.memptr());
}

//[[Rcpp::export]]
long saemPhi1RefineN_() { return _saemPhi1RefineN; }

//[[Rcpp::export]]
long saemPhi1AnalyticHessN_() { return _saemPhi1AnalyticHessN; }

//[[Rcpp::export]]
Rcpp::NumericVector saemFsaveRefresh_() {
  return Rcpp::NumericVector::create(
    Rcpp::_["n"] = static_cast<double>(_saemFsaveRefreshN),
    Rcpp::_["drift"] = _saemFsaveDrift);
}

// Cumulative nonMuThetaOpt="newton" counters: accepted steps and objective
// evaluations spent step-halving.
// Last nelder-mead/newuoa non-mu theta refinement: evaluations spent and budget
//[[Rcpp::export]]
Rcpp::NumericVector saemPhi0RefBudget_() {
  return Rcpp::NumericVector::create(Rcpp::_["n"] = (double)gPhi0RefEvalN,
                                     Rcpp::_["max"] = (double)gPhi0RefEvalMax);
}

// Arm (or disarm) the nonMuThetaOpt="newton" score check for the next step;
// returns the last captured list(grad, fd) (empty before any capture).
//[[Rcpp::export]]
Rcpp::List saemPhi0NewtonCheck_(bool on) {
  _saemPhi0NewtonCheck = on;
  return Rcpp::List::create(Rcpp::_["grad"] = std::vector<double>(_saemPhi0NewtonCheckGrad.begin(), _saemPhi0NewtonCheckGrad.end()),
                            Rcpp::_["fd"] = std::vector<double>(_saemPhi0NewtonCheckFd.begin(), _saemPhi0NewtonCheckFd.end()));
}

//[[Rcpp::export]]
Rcpp::NumericVector saemPhi0NewtonN_() {
  return Rcpp::NumericVector::create(Rcpp::_["step"] = (double)_saemPhi0NewtonN,
                                     Rcpp::_["eval"] = (double)_saemPhi0NewtonEvalN);
}

//[[Rcpp::export]]
Rcpp::NumericVector saemGainFrozenSkipN_() {
  return Rcpp::NumericVector::create(Rcpp::_["phi0"] = (double)_saemSkipPhi0N,
                                     Rcpp::_["resid"] = (double)_saemSkipResidN);
}

// `n` consecutive seed offsets starting at `first`.
static void seedLayoutPush(uint64_t first, uint64_t n, std::vector<double> &out) {
  for (uint64_t i = 0; i < n; ++i) out.push_back((double)(first + i));
}

// One phi block's MCMC step offsets, in the kernel's order.
static void seedLayoutPushBlock(const saemSeedLayout &L, int kiter, int comp, int block,
                                std::vector<double> &out) {
  const uint64_t f = kiter == 0 ? L.nuFirst : 1u;
  // the mass kernel (method 4) runs after kernel 1, phi1 block only
  const int order[4] = {1, 4, 2, 3};
  for (int m : order) {
    const int nk1 = m == 3 ? (int)L.nphi[block] : 1;
    const uint64_t nu = m == 4 ? (block == 0 ? L.nuMass : 0u) : L.nu[m - 1];
    for (uint64_t u = 0; u < f * nu; ++u) {
      for (int k1 = 0; k1 < nk1; ++k1) {
        seedLayoutPush(L.step(kiter, comp, block, m, (int)u, k1), L.nMAt(kiter), out);
      }
    }
  }
}

// One iteration's censored-value offsets, in the kernel's order.
static void seedLayoutPushCens(const saemSeedLayout &L, int kiter, std::vector<double> &out) {
  for (uint64_t c = 0; c < L.nComp; ++c) {
    for (uint64_t k = 0; k < L.nmcAt(kiter); ++k) {
      seedLayoutPush(L.cens(kiter, (int)c, (int)k), L.ntotal, out);
    }
  }
}

// Test hook: every draw's seed offset, in the kernel's draw order.
//[[Rcpp::export]]
Rcpp::NumericVector saemSeedLayoutTest_(Rcpp::IntegerVector nu, int nphi1, int nphi0,
                                        int nMix, int nM, int nmc, int ntotal,
                                        int niter, int nuFirst, int nuMass,
                                        int covStart, int nmcCov) {
  saemSeedLayout L;
  for (int j = 0; j < 3; ++j) L.nu[j] = (uint64_t)nu[j];
  L.nuFirst = (uint64_t)nuFirst;
  L.nuMass = (uint64_t)nuMass;
  L.nphi[0] = (uint64_t)nphi1;
  L.nphi[1] = (uint64_t)nphi0;
  L.nComp = (uint64_t)std::max(nMix, 1);
  L.nM = (uint64_t)nM;
  L.nmc = (uint64_t)nmc;
  L.ntotal = (uint64_t)ntotal;
  if (nmcCov > 0) {
    L.covStart = covStart;
    L.nmcCov = (uint64_t)nmcCov;
    L.nMCov = (uint64_t)(nM / nmc) * (uint64_t)nmcCov;
  }
  std::vector<double> out;
  for (int kiter = 0; kiter < niter; ++kiter) {
    for (int c = 0; c < (int)L.nComp; ++c) {
      seedLayoutPushBlock(L, kiter, c, 0, out);
      seedLayoutPushBlock(L, kiter, c, 1, out);
    }
    seedLayoutPushCens(L, kiter, out);
  }
  return Rcpp::wrap(out);
}

// Test hook: run the SAEM auto-stop window over a trajectory (one iterate per row).
//[[Rcpp::export]]
Rcpp::List saemAutoStopTest_(Rcpp::NumericMatrix trajR, int window, int consec, double rtol, double atol) {
  arma::mat traj = Rcpp::as<arma::mat>(trajR);
  saemAutoStop a;
  a.init(window, consec, rtol, atol, (int)traj.n_cols);
  int stop = NA_INTEGER;
  for (unsigned int i = 0; i < traj.n_rows; ++i) {
    if (a.push(traj.row(i).t())) { stop = (int)i + 1; break; }
  }
  return Rcpp::List::create(Rcpp::_["iter"] = stop,
                            Rcpp::_["drift"] = saemAutoStopVec(a.drift),
                            Rcpp::_["mcse"] = saemAutoStopVec(a.mcse),
                            Rcpp::_["tol"] = saemAutoStopVec(a.tol));
}

// phi0 objective along one coordinate (normal-model coordinate descent)
// @param x value of coordinate gPhi0Coord
// @return the phi0 objective
// @noRd
static double gPhi0Obj1D(double x) {
  gPhi0Work[gPhi0Coord] = x;
  return gPhi0Self->phi0Objective(gPhi0Work.memptr());
}

static double gPhi0RefObj(const double *p) {
  if (gPhi0RefEvalN >= gPhi0RefEvalMax) {
    // Out of budget: report a value worse than anything seen so the optimizer
    // collapses onto the best point instead of wandering.
    return gPhi0RefBestF + 1.0e10;
  }
  for (size_t i = 0; i < gPhi0FreeIx.size(); ++i) {
    int c = gPhi0FreeIx[i];
    double v = p[i];
    if (v < gPhi0Lo(c)) v = gPhi0Lo(c);
    if (v > gPhi0Hi(c)) v = gPhi0Hi(c);
    gPhi0Work[c] = v;
  }
  double f = gPhi0Self->phi0Objective(gPhi0Work.memptr());
  gPhi0RefEvalN++;
  if (gPhi0RefEvalN == 1 || f < gPhi0RefBestF) {
    gPhi0RefBestF = f;
    for (size_t i = 0; i < gPhi0FreeIx.size(); ++i) {
      gPhi0RefBest(i) = gPhi0Work[gPhi0FreeIx[i]];
    }
  }
  return f;
}

static void gPhi0NmFn(double *p, double *fx) { *fx = gPhi0RefObj(p); }



// closing for #ifndef __SAEM_CLASS_RCPP_HPP__
#endif

using namespace Rcpp;



t_calc_lhs saem_lhs = NULL;
t_update_inis saem_inis = NULL;

// Phase 4 (SAEM general-likelihood theta plan): true when setupRx registered
// predNoLhs/innerHess2 (odeSlotPred/odeSlotHess2) instead of the historic
// direct rxUpdateFuns(..., &rxInner) bind -- i.e. this fit is a general-
// likelihood fit whose saemPhi1TargetMap resolved (see R/saemPhi1Inner.R).
// SAEM's own per-iteration likelihood read is then reparameterized through
// predNoLhs/innerHess2 too (user_function's own phi1RowSolve), rather than
// pooling a separately-parameterized "SAEM's own model" peer -- see
// setupRx's own comment for why. false for EVERY normal/poisson/binomial
// fit and for a general-lik fit whose map did not resolve (covariate on a
// phi0/phi1 theta, unpaired eta, ...) -- both keep the original
// single-model rxInner path, byte-identically.
bool _saemPhi1PoolActive = false;
bool _saemPhi1PoolReady = false;
bool _saemPhi1UseAnalyticHess = false;
arma::ivec _saemPhi1H2ThetaKind;
arma::ivec _saemPhi1H2ThetaCol;
arma::vec _saemPhi1H2ThetaFixedVal;
arma::ivec _saemPhi1H2EtaCol;
// saemControl(phi1Hessian=FALSE) is the default -- see its own docs (an
// ablation check found the Laplace log|H| correction was not what fixed a
// diverging Gaussian twin, and it can dominate/diverge for a heavy-tailed
// t()/cauchy() endpoint, nlmixr2/nlmixr2est#999).  When false, phi1Objective
// scores plain -2*loglik with no Hessian term at all (not even Omega^-1) --
// solving only odeSlotPred, never odeSlotHess2/the FD-Hessian fallback.
bool _saemPhi1WantHessian = false;
int _saemPhi1PredOffset = -1;
// lhs columns of the censoring inputs of a censored general-likelihood fit
// (see saemGenLikCens); empty otherwise.
arma::ivec _saemGenCensIx;
int _saemPhi1H2PredOffset = -1;
int _saemPhi1H2HessOffset = -1;
int _saemPhi1DvCol = -1;
int _saemPhi1DvColHess2 = -1;
arma::uvec _saemPhi1I0;
arma::uvec _saemPhi1I1;

rx_solve* _rx = NULL;

CharacterVector parNames;

// Phase 4 (SAEM general-likelihood theta plan): set every row's THETA[k]/
// ETA[k] for the odeSlotPred solve, from _phi (already mu+eta summed) --
// THETA[k]=this row's phi value, ETA[k]=0, so THETA[k]+ETA[k] reproduces the
// combined phi exactly (see setupRx's own comment).  Called ONCE, mirroring
// the original "fill in subject parameter information" loop's own timing --
// parameters do not change across the bad-solve retry loop, only tolerance
// does, so this must not be re-run per retry.
static void saemSetRowsPooled(const mat &_phi) {
  int nInd = (int)_phi.n_rows;
  int nH2Theta = (int)_saemPhi1H2ThetaKind.n_elem;
  int nEta = (int)_saemPhi1H2EtaCol.n_elem;
  for (int i = 0; i < nInd; ++i) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
    for (int k = 0; k < nH2Theta; ++k) {
      int kind = _saemPhi1H2ThetaKind(k);
      int col = _saemPhi1H2ThetaCol(k);
      double val = (kind == 1) ? _phi(i, _saemPhi1I1(col)) :
        ((kind == 0) ? _phi(i, _saemPhi1I0(col)) : _saemPhi1H2ThetaFixedVal(k));
      setIndParPtr(ind, k, val);
    }
    for (int k = 0; k < nEta; ++k) setIndParPtr(ind, nH2Theta + k, 0.0);
  }
}

// Phase 4: solve odeSlotPred (cheap, no sensitivities -- a Hessian is never
// needed for a plain likelihood read) for every row, under an
// OdeSwapScope/OdeSwapCmtScope (the pool is sized for the larger
// odeSlotHess2 peer when it exists).  par_solve is itself just this same
// per-individual ind_solve loop with rxode2's own bookkeeping around it, so
// this changes nothing structurally except the guards and the model solved.
// Parallelized the same way inner.cpp's own per-subject loops are; called
// once per (re)solve, same as the original par_solve(_rx) call it replaces
// (including from inside the bad-solve retry loop).
static void saemSolveIndividualsPooled(int nInd) {
  rx_solving_options *op = getSolvingOptions(_rx);
  int cores = getOpCores(op);
  bool doParallel = (cores > 1) && solveMethodThreadSafe(op);
  // odeSlotPred carries no event sensitivities of its own, but the ES shape is
  // still a process global: without a batch here, a shape some earlier solve
  // left installed (this fit's own odeSlotHess2 call, or a prior FOCEi fit's
  // fit-wide inner load) stays live and handle_evid injects jumps sized for
  // that OTHER model into this (smaller, compacted) solve's dosing events.
  // OdeSwapEsBatch's own constructor is what deactivates it for a "no ES" slot
  // -- see its contract in src/odeSwap.cpp.  Must be constructed outside the
  // OpenMP region below, matching every other peer solve's own batch.
  OdeSwapEsBatch predEsBatch(odeSlotPred);
  nmForEachSubject(_rx, nInd, cores, doParallel, [&](int i) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
    OdeSwapScope neqGuard(odeSlotPred, ind, op);
    OdeSwapCmtScope cmtGuard(odeSlotPred, op, ind);
    setIndSolve(ind, -1);
    odeSwapSolveInd(odeSlotPred, i);
  });
}

// Phase 4: read rx_pred_ back from the odeSlotPred solve above, ONE g row
// per evid==0 observation (rx_pred_ is a PER-OBSERVATION value, summed by
// the CALLER -- e.g. phi0Objective's accu() -- not pre-summed here),
// matching the original per-timepoint saem_lhs loop exactly.  Called once,
// after the bad-solve retry loop finishes, mirroring where the original
// read loop sits.  Parallelized the same way inner.cpp's own per-subject
// loops are; the sequential second pass only copies already-computed
// per-observation values into g, so elt's running count stays deterministic
// regardless of thread scheduling.
static void saemReadRowsPooled(mat &g, int &elt, bool &hasNan, int nInd) {
  rx_solving_options *op = getSolvingOptions(_rx);
  int cores = getOpCores(op);
  bool doParallel = (cores > 1) && solveMethodThreadSafe(op);
  bool hasCens = hasRxCens(_rx), hasLimit = hasRxLimit(_rx);
  std::vector<std::vector<double> > rowObs((size_t)nInd);
  std::vector<int> rowNan((size_t)nInd, 0);
  nmForEachSubject(_rx, nInd, cores, doParallel, [&](int i) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
    OdeSwapScope neqGuard(odeSlotPred, ind, op);
    OdeSwapCmtScope cmtGuard(odeSlotPred, op, ind);
    int nAll = getIndNallTimes(ind);
    std::vector<double> &obs = rowObs[(size_t)i];
    obs.reserve((size_t)nAll);
    if (odeSwapIndBadSolveSlot(op, ind, odeSlotPred)) {
      for (int j = 0; j < nAll; ++j) {
        if (getIndEvid(ind, getIndIx(ind, j)) == 0) obs.push_back(1.0e99);
      }
      rowNan[i] = 1;
      return;
    }
    iniSubjectE(i, 1, ind, op, _rx, rxPred.update_inis);
    double *lhs = neqGuard.lhs();
    LhsWalk lhsWalk;
    for (int j = 0; j < nAll; ++j) {
      if (!saemWalkRecord(ind, j, lhsWalk, [&](double t) {
            odeLhs(rxPred, i, t, getOpIndSolve(op, ind, j), lhs);
          })) continue;
      int kk = getIndIx(ind, j);
      double cur = lhs[_saemPhi1PredOffset];
      // The pooled pred model is FOCEi's, whose log-density leaves the transform's
      // log-Jacobian to tbsLik; saem scores this row directly, so add it here.
      // calc_lhs has just set this row's rx_lambda_/rx_yj_/rx_low_/rx_hi_.
      cur += _powerL(getIndDv(ind, kk), getIndLambda(ind), getIndLambdaYj(ind),
                     getIndLogitLow(ind), getIndLogitHi(ind));
      if (std::isnan(cur)) { cur = 1.0e99; rowNan[i] = 1; }
      obs.push_back(cur);
    }
  });
  for (int i = 0; i < nInd; ++i) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
    const std::vector<double> &obs = rowObs[(size_t)i];
    size_t oi = 0;
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      int kk = getIndIx(ind, j);
      if (getIndEvid(ind, kk) != 0) continue;
      g(elt, 0) = obs[oi++];
      g(elt, 1) = hasCens ? getIndCens(ind, kk) : 0.0;
      g(elt, 2) = hasLimit ? getIndLimit(ind, kk) : R_NegInf;
      elt++;
    }
    if (rowNan[i]) hasNan = true;
  }
}

// Load each chain row's phi into its subject's parameters and mixture.
static void saemSetIndPars(const mat &_phi, const List &_opt) {
  int _Nnlmixr2 = (int)_phi.n_rows;
  SEXP paramUpdate = _opt["paramUpdate"];
  int *doParam = INTEGER(paramUpdate);
  int nPar = Rf_length(paramUpdate);
  int *indMixest = nullptr;
  if (_opt.hasAttribute("names") && _opt.containsElementNamed("mixest")) {
    SEXP indMixestR = _opt["mixest"];
    if (indMixestR != R_NilValue) indMixest = INTEGER(indMixestR);
  }
  // a fit whose phi1 map resolved sets THETA[k]/ETA[k] (saemSetRowsPooled)
  // instead of SAEM's native paramUpdate positions
  if (_saemPhi1PoolActive) saemSetRowsPooled(_phi);
  for (int _i = 0; _i < _Nnlmixr2; ++_i) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, _i);
    setIndSolve(ind, -1);
    if (current_saem_state != nullptr && current_saem_state->_saemMixest != 0) {
      setIndMixest(ind, current_saem_state->_saemMixest);
    } else if (indMixest != nullptr) {
      setIndMixest(ind, indMixest[_i]);
    }
    if (_saemPhi1PoolActive) continue;
    int k = 0;
    for (int _j = 0; _j < nPar; _j++) {
      if (doParam[_j] == 1) setIndParPtr(ind, _j, _phi(_i, k++));
    }
  }
}

// Solve only the first nInd rows (the active chains, saemControl(nmcEm=));
// par_solve() would solve every allocated chain.  Each row's model draws are
// seeded as par_solve() seeds them, from nInd seeds reserved here.
static void saemSolveIndividualsNative(int nInd) {
  rx_solving_options *op = getSolvingOptions(_rx);
  int cores = getOpCores(op);
  bool doParallel = (cores > 1) && solveMethodThreadSafe(op);
  const uint32_t seed0 = getRxSeed1(nInd);
  nmForEachSubject(_rx, nInd, cores, doParallel, [&](int i) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, i);
    setSeedEng1(seed0 + (uint32_t)i);
    setIndSolve(ind, -1);
    odeSwapUseCacheFns(&rxInner, ind);
    ind_solve(_rx, (unsigned int)i, rxInner.dydt_liblsoda, rxInner.dydt_lsoda_dum,
              rxInner.jdum_lsoda, rxInner.dydt, rxInner.update_inis,
              rxInner.global_jt);
  });
}

static void saemSolveAll(int _Nnlmixr2) {
  // a general-lik fit whose phi1 map resolved solves through odeSlotPred
  if (_saemPhi1PoolActive) {
    saemSolveIndividualsPooled(_Nnlmixr2);
  } else if ((int64_t)_Nnlmixr2 < (int64_t)getRxNsub(_rx) * (int64_t)getRxNsim(_rx)) {
    saemSolveIndividualsNative(_Nnlmixr2);
  } else {
    par_solve(_rx);
  }
}

// Multiply the tolFactor of every subject (or, with selective, only those
// whose solve has a non-finite state) by the ODE recalc factor.
static void saemLoosenTol(int _Nnlmixr2, bool selective) {
  rx_solving_options *op = getSolvingOptions(_rx);
  if (selective && getOpNeq(op) <= 0) return;
  const double fac = current_saem_state->_saemOdeRecalcFactor;
  for (int _i = 0; _i < _Nnlmixr2; _i++) {
    rx_solving_options_ind *_indI = getSolvingOptionsInd(_rx, _i);
    bool bad = !selective;
    if (selective) {
      double *_solveI = getIndSolve(_indI);
      int _nsolveI = getOpNeq(op) * getIndNallTimes(_indI);
      for (int _ns = 0; _ns < _nsolveI && !bad; _ns++) {
        bad = ISNA(_solveI[_ns]) || !std::isfinite(_solveI[_ns]);
      }
    }
    if (bad) setIndTolFactor(_indI, getIndTolFactor(_indI) * fac);
  }
}

// Solve every subject, retrying bad solves with loosened tolerances.  With
// indTolRelax the loosened tolFactor is sticky; otherwise it is reset after.
static void saemSolveWithRetry(int _Nnlmixr2) {
  if (current_saem_state->_saemBaseTolFactor > 1.0) current_saem_state->_saemBurnTolSolveN++;
  resetRxBadSolve(_rx);
  saemSolveAll(_Nnlmixr2);
  const bool sticky = current_saem_state->_saemIndTolRelax != 0;
  int j = 0;
  while (hasRxBadSolve(_rx) && j < current_saem_state->_saemMaxOdeRecalc) {
    current_saem_state->_saemIncreaseTol = 1;
    saemLoosenTol(_Nnlmixr2, sticky);
    resetRxBadSolve(_rx);
    saemSolveAll(_Nnlmixr2);
    j++;
  }
  if (!sticky && j != 0) {
    for (int _i = 0; _i < _Nnlmixr2; _i++) {
      setIndTolFactor(getSolvingOptionsInd(_rx, _i), current_saem_state->_saemBaseTolFactor);
    }
  }
}

// Rescale every subject's tolFactor to a new base (the burn-in loosening),
// keeping any sticky relaxation already applied on top of the old base.
static void saemSetBaseTolFactor(double base) {
  const double old = current_saem_state->_saemBaseTolFactor;
  if (base == old) return;
  const int n = (int)getRxNsub(_rx) * (int)getRxNsim(_rx);
  for (int _i = 0; _i < n; _i++) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, _i);
    setIndTolFactor(ind, std::max(base, getIndTolFactor(ind) * base / old));
  }
  current_saem_state->_saemBaseTolFactor = base;
}

// Read the (log-likelihood or prediction, cens, limit) rows of the native solve.
static void saemReadRowsNative(mat &g, int &elt, bool &hasNan, int _Nnlmixr2) {
  rx_solving_options *op = getSolvingOptions(_rx);
  const bool hasCens = hasRxCens(_rx), hasLimit = hasRxLimit(_rx);
  for (int id = 0; id < _Nnlmixr2; ++id) {
    rx_solving_options_ind *ind = getSolvingOptionsInd(_rx, id);
    iniSubjectE(id, 1, ind, op, _rx, saem_inis);
    // after iniSubjectE(), which moves the subject to this thread's lhs row:
    // lag() of a calculated variable reads the previous record there
    double *lhs = getIndLhs(ind);
    LhsWalk lhsWalk;
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      if (!saemWalkRecord(ind, j, lhsWalk, [&](double t) {
            saem_lhs(id, t, getOpIndSolve(op, ind, j), lhs);
          })) continue;
      int kk = getIndIx(ind, j);
      const double cens = hasCens ? getIndCens(ind, kk) : 0.0;
      const double limit = hasLimit ? getIndLimit(ind, kk) : R_NegInf;
      const uword nSens = _saemPhi0SensIx.n_elem;
      const bool censSens = _saemPhi0SensCensIx.n_elem == 2 * nSens;
      for (uword c = 0; c < nSens && (uword)elt < _saemPhi0SensG.n_rows; ++c) {
        int ix = _saemPhi0SensIx(c);
        double d = (ix >= 0) ? lhs[ix] : 0.0;
        if (censSens && ix >= 0) {
          d = saemGenLikCensD(lhs, cens, limit, d, lhs[_saemPhi0SensCensIx(c)],
                              lhs[_saemPhi0SensCensIx(nSens + c)]);
        }
        _saemPhi0SensG(elt, c) = d;
      }
      double cur = saemGenLikCens(lhs, cens, limit, lhs[_saemPredIx]);
      if (std::isnan(cur)) {
        cur = 1.0e99;
        hasNan = true;
      }
      g(elt, 0) = cur;
      g(elt, 1) = cens;
      g(elt, 2) = limit;
      elt++;
    }
  }
}

mat user_function(const mat &_phi, const mat &_evt, const List &_opt) {
  // The solve below re-seeds this thread's threefry engine once per subject
  // (rxode2's par_*() loops do setSeedEng1(getRxSeed1() + id)), so on return the
  // engine holds the seed of whichever subject this thread happened to solve
  // LAST -- which is decided by the solve order, i.e. by rx->ordId.  Every
  // sampling draw that follows (do_mcmc proposals, augmentCensY()'s
  // rxTruncNorm()) reads that same per-thread engine, so without this restore a
  // change of solve order silently changes the random stream and the fit stops
  // being reproducible.  Taken here rather than at the call sites: two of the
  // eighteen callers wrapped themselves in nmRngGuard() and the rest did not.
  struct _SaemMcmcSeedGuard {
    ~_SaemMcmcSeedGuard() { nmRestoreMcmcSeed(); }
  } _saemMcmcSeedGuard;
  rx_solving_options *op = getSolvingOptions(_rx);
  // _phi has N*nmc rows (all chains); _evt has only N subjects (chain 0 template)
  int _Nnlmixr2 = (int)_phi.n_rows;
  saemSetIndPars(_phi, _opt);
  // ODE-freeze: phi0 (general-likelihood fixed effects) do not change the ODE,
  // so during the phi0 optimization only the log-likelihood is recomputed
  if (!_saemFreezeOde) saemSolveWithRetry(_Nnlmixr2);
  mat g(getRxNsim(_rx) * getRxNobs2(_rx), 3); // nobs across all chains
  int elt = 0;
  bool hasNan = false;
  if (_saemPhi1PoolActive) {
    saemReadRowsPooled(g, elt, hasNan, _Nnlmixr2);
  } else {
    if (_saemPhi0SensIx.n_elem > 0) _saemPhi0SensG.zeros(g.n_rows, _saemPhi0SensIx.n_elem);
    saemReadRowsNative(g, elt, hasNan, _Nnlmixr2);
  }
  // fewer rows than allocated chains (nmcEm): return only the rows read
  if (elt > 0 && (uword)elt < g.n_rows) g.shed_rows((uword)elt, g.n_rows - 1);
  if (solveMethodThreadSafe(op)) { // liblsoda
    // Order by the overall solve time
    // Should it be done every time? Every x times?
    sortIds(_rx, 0);
  }
  if (hasNan && !_warnAtolRtol) {
    RSprintf("NaN in prediction; Consider: relax atol & rtol; change initials; change seed; change structural model\n  warning only issued once per problem\n");
    _warnAtolRtol = true;
  }
  return g;
}

// Set up the rxode2 solve structure for N subjects across nmc chains.
// Passing an N*nmc-row params matrix triggers rxode2's nsim mechanism:
//   nsim = nPopPar / nsub = (N*nmc) / N = nmc
// Chains 1..nmc-1 automatically share chain 0's event data pointers
// (all_times, evid, dose, ii, idose, cov_ptr) while each subject retains
// its own solve/ix/tolFactor buffers, reducing event-table memory by ~nmc times.
// rxode2 only keeps time-restarting reset episodes apart (and its model t,
// tlast() and dosenum() equal rxSolve()'s) for a data.frame event table; a
// matrix is time-sorted, merging the episodes (#455, #1638).
// .configsaem() attaches the translated table the matrix came from, which
// rxode2 solves without translating again; a fit saved before that has none.
static RObject saemEvtDataFrame(SEXP evt) {
  if (!Rf_isMatrix(evt)) return RObject(evt);
  SEXP et = Rf_getAttrib(evt, Rf_install("etTran"));
  if (!Rf_isNull(et)) return RObject(et);
  Function asDataFrame("as.data.frame", R_BaseEnv);
  return asDataFrame(evt);
}

static bool saemOptHas(List &opt, const char *name) {
  return opt.containsElementNamed(name) && !Rf_isNull(opt[name]);
}

static void saemOptIvec(List &opt, const char *name, arma::ivec &out) {
  if (saemOptHas(opt, name)) out = as<arma::ivec>(opt[name]);
}

// Pooled general-likelihood setup: solve through saemPhi1Pred/saemPhi1Hess2.
static void setupRxPhi1Pool(List &opt, RObject &evt, int nmc, int N) {
  bool haveHess2 = saemOptHas(opt, "saemPhi1Hess2");
  if (haveHess2) odeSwapDeclare(odeSlotHess2, "hess2", opt["saemPhi1Hess2"]);
  odeSwapDeclare(odeSlotPred, "pred", opt["saemPhi1Pred"]);
  // rxSolve_ on whichever peer has the most states (innerHess2's extra
  // eta-sensitivity states when it built, else predNoLhs) -- matches the
  // number-of-ODEs sizing rule odeSwap already uses for neq; both share
  // the identical THETA[]/ETA[]/DV parameter declaration (verified by
  // .saemPhi1TargetMap), so either works as the params-matrix source.
  RObject widePar = haveHess2 ? opt["saemPhi1Hess2"] : opt["saemPhi1Pred"];
  List odeO = opt["rxControl"];
  List wideMv = _rxode2_rxModelVars_(widePar);
  CharacterVector wideParNames = wideMv[RxMv_params];
  int npars = wideParNames.size();
  int nrows = N * nmc;
  NumericMatrix parsM(nrows, npars);
  // Placeholder only -- every real THETA[k]/ETA[k] value is written fresh
  // by phi1RowSolve before every solve; DV is a per-observation covariate
  // the shared event table supplies (rxSolve_ still requires a params-
  // matrix entry for every declared parameter before it can match evt's
  // own covariate columns).
  for (int k = 0; k < nrows; k++)
    for (int j = 0; j < npars; j++) parsM(k, j) = 1.1;
  parsM.attr("dimnames") = List::create(R_NilValue, wideParNames);
  rxode2::rxSolve_(widePar, odeO,
                   R_NilValue, R_NilValue,
                   parsM, evt, R_NilValue, 1);
  // Register AFTER rxSolve_ has sized/built the pool -- registering (which
  // rxDynLoad's) before it exists rebinds rxode2's event-sensitivity
  // globals and corrupts the solve (see odeSwap.h).
  if (haveHess2) odeSwapRegister(odeSlotHess2, "hess2", opt["saemPhi1Hess2"], &rxHess2);
  odeSwapRegister(odeSlotPred, "pred", opt["saemPhi1Pred"], &rxPred);
  // phi1's objective solves pred as a peer of the pool (rxPeerSolvable())
  if (!odeSwapPeerOk(odeSlotPred)) {
    stop(_("the 'predNoLhs' model cannot share the solve pool"));
  }
}

// Standard setup: solve SAEM's own model with its .pars layout.
static void setupRxInner(List &opt, RObject &obj, RObject &evt, int nmc, int N) {
  if (!Rf_isNull(obj)){
    RObject pars0 = opt[".pars"];
    List odeO = opt["rxControl"];
    if (Rf_isNull(pars0)) {
      stop("params must be non-nil");
    }
    NumericVector parsV = as<NumericVector>(pars0);
    int npars = parsV.size();
    int nrows = N * nmc;
    NumericMatrix parsM(nrows, npars);
    CharacterVector parsNames = parsV.names();
    for (int k = 0; k < nrows; k++) {
      for (int j = 0; j < npars; j++) parsM(k, j) = parsV[j];
    }
    parsM.attr("dimnames") = List::create(R_NilValue, parsNames);
    rxode2::rxSolve_(obj, odeO,
                     R_NilValue, R_NilValue,
                     parsM, evt, R_NilValue, 1);
  } else {
    stop("cannot find rxode2 model");
  }
}

void setupRx(List &opt, SEXP evtIn, int nmc, int N) {
  RObject evt = saemEvtDataFrame(evtIn);
  RObject obj = opt[".rx"];
  List mv = _rxode2_rxModelVars_(obj);
  parNames = mv[RxMv_params];
  // a user-written model without rx_pred_ predicts with its first output
  CharacterVector lhsNames = mv[RxMv_lhs];
  _saemPredIx = 0;
  for (int k = 0; k < lhsNames.size(); ++k) {
    if (lhsNames[k] == "rx_pred_") _saemPredIx = k;
  }
  _saemLhsHist = saemOptHas(opt, "saemLhsHist") && as<bool>(opt["saemLhsHist"]);

  // Phase 4 (SAEM general-likelihood theta plan): a general-lik fit whose
  // saemPhi1TargetMap resolved (R/saemPhi1Inner.R) attaches saemPhi1Pred
  // (always) and saemPhi1Hess2 (NULL for some model shapes, e.g. linCmt()).
  // Rather than pooling SAEM's own (differently-parameterized, native-name)
  // model alongside these, solve EVERYTHING -- SAEM's own per-iteration
  // likelihood read AND the phi1 theta step's Laplace objective -- through
  // predNoLhs/innerHess2 directly: rx_pred_ there IS the same log-density
  // SAEM's own flattened model computes, just parameterized as THETA[k]
  // (mu) + ETA[k] (deviation) instead of one pre-summed phi value. Setting
  // THETA[k]=phi_value, ETA[k]=0 reproduces the combined phi exactly, so no
  // separate "SAEM's own model" peer/parameter-order reconciliation is
  // needed at all -- there is only ONE parameterization in play, matching
  // predNoLhs's/innerHess2's own (see phi1RowSolve, user_function). EVERY
  // other fit (normal/poisson/binomial, or a general-lik fit whose map did
  // not resolve) takes the unchanged rxUpdateFuns(..., &rxInner) path below.
  // The odeSwap registry is a global that outlives a fit (mirrors
  // foceiFitCpp_'s own "start every fit from empty" comment, src/inner.cpp)
  // -- otherwise a LATER non-pooled fit's own rxSolve_(obj,...) call still
  // sees a PRIOR pooled fit's declared Hess2/Pred peers in the registry,
  // corrupting its own pool sizing even though _saemPhi1PoolActive is false
  // for it (measured: a normal-model fit run after a general-lik pooled fit
  // in the same R session segfaulted from exactly this).
  odeSwapClearAll();
  _saemGenCensIx.reset();
  _saemPhi0SensIx.reset();
  _saemPhi0SensCensIx.reset();
  _saemPhi0SensG.reset();
  saemOptIvec(opt, "saemPhi0SensIx", _saemPhi0SensIx);
  saemOptIvec(opt, "saemPhi0SensCensIx", _saemPhi0SensCensIx);
  saemOptIvec(opt, "saemGenCensIx", _saemGenCensIx);
  _saemPhi1PoolActive = saemOptHas(opt, "saemPhi1Pred");
  if (_saemPhi1PoolActive) {
    setupRxPhi1Pool(opt, evt, nmc, N);
    return;
  }
  rxUpdateFuns(mv["trans"], &rxInner);
  setupRxInner(opt, obj, evt, nmc, N);
}

// Unused when _saemPhi1PoolActive (user_function's own phi1RowSolve reads
// predNoLhs/innerHess2 directly instead) -- harmless to still point these at
// rxInner, which every fit's setupRx (this function) populates regardless.
static inline void saemSetLhsInis() {
  saem_lhs = rxInner.calc_lhs;
  saem_inis = rxInner.update_inis;
}

//[[Rcpp::export]]
SEXP saem_do_pred(SEXP in_phi, SEXP in_evt, SEXP in_opt) {
  List opt = List(in_opt);
  mat phi = as<mat>(in_phi);
  setupRx(opt, in_evt, 1, (int)phi.n_rows);
  // predictions need no phi0 sensitivities (and size no buffer for them)
  _saemPhi0SensIx.reset();
  _saemPhi0SensCensIx.reset();
  _saemPhi0SensG.reset();
  saemSetLhsInis();
  _rx=getRxSolve_();
  mat evt = as<mat>(in_evt);
  saem_state_t dummy_st;
  if (opt.containsElementNamed("maxOdeRecalc")) dummy_st._saemMaxOdeRecalc = abs(as<int>(opt["maxOdeRecalc"]));
  if (opt.containsElementNamed("odeRecalcFactor")) dummy_st._saemOdeRecalcFactor = fabs(as<double>(opt["odeRecalcFactor"]));
  if (opt.containsElementNamed("indTolRelax")) dummy_st._saemIndTolRelax = as<bool>(opt["indTolRelax"]);
  if (opt.containsElementNamed("ue")) dummy_st._saemUE = as<mat>(opt["ue"]);
  current_saem_state = &dummy_st;
  mat gMat = user_function(phi, evt, opt);
  current_saem_state = nullptr;
  vec g = gMat.col(0);
  return wrap(g);
}


//[[Rcpp::export]]
SEXP saem_fit(SEXP xSEXP) {
  List x(xSEXP);
  List opt = x["opt"];
  _saemFsaveDrift = 0.0;
  setupRx(opt, x["evt"], as<int>(x["nmc"]), as<int>(x["N"]));

  // if (rxSingleSolve == NULL) rxSingleSolve = (rxSingleSolve_t) R_GetCCallable("rxode2","rxSingleSolve");
  saemSetLhsInis();
  _rx=getRxSolve_();

  saem_state_t dummy_st;
  if (opt.containsElementNamed("maxOdeRecalc")) dummy_st._saemMaxOdeRecalc = abs(as<int>(opt["maxOdeRecalc"]));
  if (opt.containsElementNamed("odeRecalcFactor")) dummy_st._saemOdeRecalcFactor = fabs(as<double>(opt["odeRecalcFactor"]));
  if (opt.containsElementNamed("indTolRelax")) dummy_st._saemIndTolRelax = as<bool>(opt["indTolRelax"]);
  if (opt.containsElementNamed("ue")) dummy_st._saemUE = as<mat>(opt["ue"]);
  current_saem_state = &dummy_st;

  SAEM saem;
  saem.inits(x);
  saem.set_fn(user_function);

  saem.saem_fit();

  int _saemNsub = (int)getRxNsub(_rx);
  NumericVector _saemTf(_saemNsub);
  for (int _i = 0; _i < _saemNsub; _i++) {
    _saemTf[_i] = getIndTolFactor(getSolvingOptionsInd(_rx, _i));
  }
  List out = List::create(
    Named("resMat") = saem.get_resMat(),
    Named("muNonCenteredN") = (double)saem.get_muNonCenteredN(),
    Named("burnTolSolveN") = (double)current_saem_state->_saemBurnTolSolveN,
    Named("burnTolRefreshN") = (double)saem.get_burnTolRefreshN(),
    Named("omegaNonCenteredN") = (double)saem.get_omegaNonCenteredN(),
    Named("arCor") = saem.get_arCor(),
    Named("transMat") = saem.get_trans(),
    Named("mprior_phi") = saem.get_mprior_phi(),
    Named("mpost_phi") = saem.get_mpost_phi(),
    Named("phiM") = saem.get_phiM(),
    Named("Gamma2_phi1") = saem.get_Gamma2_phi1(),
    Named("Gamma2_phi1Report") = saem.get_Gamma2_phi1Report(),
    Named("Plambda") = saem.get_Plambda(),
    Named("Ha") = saem.get_Ha(),
    Named("HaMixP") = saem.get_HaMixP(),
    Named("sig2") = saem.get_sig2(),
    Named("eta") = saem.get_eta(),
    // per-subject informative-eta mask that get_eta() applies (1 = sampled)
    Named("etaUe") = saem.get_etaUe(),
    Named("etaMix") = saem.get_etaMix(),
    Named("mpostPhiMix") = saem.get_mpostPhiMix(),
    Named("par_hist") = saem.get_par_hist(),
    Named("burnInfo") = saem.get_burnInfo(),
    Named("autoStop") = saem.get_autoStop(),
    Named("saCovStop") = saem.get_saCovStop(),
    Named("saCovTime") = saem.get_saCovTime(),
    // MCMC mixing diagnostics; see the members they come from
    Named("mcmcAccept") = saem.get_mcmcAccTrace(),
    Named("accept1B") = saem.get_accept1B(),
    Named("mcmcAcceptCol") = saem.get_mcmcAccColTrace(),
    Named("mcmcStuck") = saem.get_mcmcStuckTrace(),
    Named("mcmcPhiSd") = saem.get_phiSdTrace(),
    Named("mcmcPhiAcf") = saem.get_phiAcfTrace(),
    Named("ueRevisitInfo") = saem.get_ueRevisitInfo(),
    Named("HaSa") = saem.get_HaSa(),
    Named("mixOwnPhi") = saem.get_mixOwnPhi(),
    Named("res_info") = saem.get_resInfo(),
    Named("tolFactor") = _saemTf,
    Named("mixProb") = saem.get_mixProb(),
    Named("mixWeights") = saem.get_mixWeights(),
    Named("etaMode") = saem.get_etaMode(),
    Named("etaModeConv") = saem.get_etaModeConv(),
    Named("plateauIter") = saem.get_plateauIter(),
    Named("stopIter") = saem.get_stopIter()
  );
  out["mixFimDrawsN"] = saem.get_mixFimDrawsN();
  current_saem_state = nullptr;
  int nModeFail = (int)accu(saem.get_etaModeConv() < 0);
  if (nModeFail > 0) {
    Rcpp::warning("conditional mode failed for %d subjects; kept SAEM eta", nModeFail);
  }
  out.attr("saem.cfg") = x;
  out.attr("class") = "saemFit";
  return out;
}

// Test-only wrapper: exposes the E-step's per-observation combined-error SD
// (saemFormG(), used at every _scratch_g site) so it can be pinned against
// the M-step's combined1/combined2 formulas without running a full fit.
//[[Rcpp::export]]
SEXP saemFormGTest(SEXP inA, SEXP inB, SEXP inFt, SEXP inC, SEXP inAddProp) {
  vec a = as<vec>(inA);
  vec b = as<vec>(inB);
  vec ft = as<vec>(inFt);
  vec c = as<vec>(inC);
  uvec addPropVec = as<uvec>(inAddProp);
  vec g(a.n_elem);
  saemFormG(g, a, b, ft, c, addPropVec);
  return wrap(g);
}

static void nelderTestFn(double *p, double *fx) {
  *fx = 1000.0 + (p[0] - 1.0) * (p[0] - 1.0) + 10.0 * (p[1] + 2.0) * (p[1] + 2.0);
}

// Test-only: nelder-mead on 1000 + (x - 1)^2 + 10 (y + 2)^2 from (0, 0) with a
// relative (absTol = FALSE) or absolute objective tolerance; c(f, evaluations).
//[[Rcpp::export]]
SEXP saemNelderTest(SEXP inTol, SEXP inAbs) {
  double start[2] = {0.0, 0.0}, step[2] = {0.5, 0.5}, xmin[2], ynewlo;
  int iconv, it, nfcall, iprint = 0;
  const double tol = as<double>(inTol);
  if (as<bool>(inAbs)) {
    nelder_fn_abs(nelderTestFn, 2, start, step, 10000, tol, 1.0, 2.0, 0.5, &iconv, &it,
                  &nfcall, &ynewlo, xmin, &iprint);
  } else {
    nelder_fn(nelderTestFn, 2, start, step, 10000, tol, 1.0, 2.0, 0.5, &iconv, &it,
              &nfcall, &ynewlo, xmin, &iprint);
  }
  return NumericVector::create(_["f"] = ynewlo, _["nfcall"] = (double)nfcall);
}

// Test-only: boundedMin1D() (minqaC.h) on an R function, or (resid)
// boundedResidOptC() with one parameter.
//[[Rcpp::export]]
double boundedMin1DTest(Rcpp::Function fn, double x0, double lo, double hi,
                        bool whole = true, bool resid = false) {
  auto f = [&](double v) { return as<double>(fn(v)); };
  if (resid) {
    return boundedResidOptC(1, &x0, &lo, &hi, [&](const double *v) { return f(*v); }, 0.0,
                            10000, whole).x[0];
  }
  return boundedMin1D(f, x0, lo, hi, std::pow(DBL_EPSILON, 0.25), whole);
}

// Test-only wrapper for the SA gains (saemGains.h): one row per kiter, columns
// sa, saSplit, avg, mix, fim.
//[[Rcpp::export]]
SEXP saemGainsTest(SEXP inKiter, SEXP inNBurn, SEXP inNiter, SEXP inBurnShift, SEXP inMixExp,
                   SEXP inEmExp) {
  IntegerVector k = as<IntegerVector>(inKiter);
  NumericMatrix ret(k.size(), 5);
  for (int i = 0; i < k.size(); ++i) {
    saemGainSet g = saemGains((unsigned int)k[i], (unsigned int)as<int>(inNBurn),
                              (unsigned int)as<int>(inNiter), (unsigned int)as<int>(inBurnShift),
                              as<double>(inMixExp), as<double>(inEmExp));
    ret(i, 0) = g.sa; ret(i, 1) = g.saSplit; ret(i, 2) = g.avg; ret(i, 3) = g.mix;
    ret(i, 4) = g.fim;
  }
  colnames(ret) = CharacterVector::create("sa", "saSplit", "avg", "mix", "fim");
  return ret;
}

// Test-only wrapper for the burn-in trend test (saemBurnTrend.h): which columns
// of x still trend, and each column's |t|.
//[[Rcpp::export]]
SEXP saemBurnTrendTest(SEXP inX, SEXP inNBatch) {
  mat x = as<mat>(inX);
  int nBatch = as<int>(inNBatch);
  vec t;
  uvec tr = saemBurnTrend(x, nBatch, R::qt(0.975, static_cast<double>(nBatch - 2), 1, 0), &t);
  LogicalVector trend(tr.begin(), tr.end());
  NumericVector tv(t.begin(), t.end());
  return List::create(_["trend"] = trend, _["t"] = tv);
}

// Test hook: saem's penalized omega M-step (likPenaltyOmega.h) from the moment
// S of nsub subjects under the active population penalties, every cell free.
extern "C" SEXP _nlmixr2est_saemPenOmegaMstepTest(SEXP thetaSxp, SEXP Ssxp, SEXP nsubSxp) {
BEGIN_RCPP
  arma::mat S = Rcpp::as<arma::mat>(Ssxp);
  std::vector<double> th = Rcpp::as<std::vector<double>>(thetaSxp);
  const double nsub = Rf_asReal(nsubSxp);
  std::vector<arma::uword> fr, fc;
  for (arma::uword j = 0; j < S.n_cols; ++j)
    for (arma::uword i = j; i < S.n_rows; ++i) { fr.push_back(i); fc.push_back(j); }
  arma::mat G = S;
  penOmegaMstepCore(G, S, fr, fc, nsub, [&](const arma::mat &Gc) {
    return nlmixrPenPopAll((int)th.size(), th.empty() ? NULL : th.data(), (int)Gc.n_rows,
                           Gc.memptr(), (int)nsub, NULL, NULL);
  });
  return Rcpp::wrap(G);
END_RCPP
}
