#ifndef __NLMIXR2EST_FOCEIJET_H__
#define __NLMIXR2EST_FOCEIJET_H__
// Jet arithmetic over a flat operation list (design: LAPLACE-COST.md, section 1).
// A jet u^J is (u, u_a [a = 1..Q], Lu) stored as Q + 2 consecutive doubles; a slot is one jet.
//   (uv)^J = (uv, u v_a + v u_a, u Lv + v Lu + 2 sum_a u_a v_a)
//   phi(u)^J = (phi, phi' u_a, phi' Lu + phi'' sum_a u_a^2)
// Slots: [0, nIn) inputs, then nC constants (lanes zero), then one slot per operation (slot nIn + nC + k).
// A work array of nSlots * (Q + 2) doubles is owned by the caller (one per thread) and reused: inputs are
// written by the caller, constants once by jetInitWork, operations only write their own slot.
#include <cmath>
#include <limits>
#include <cfloat>
#include <vector>
#include <Rmath.h>

enum JetOp {
  JOP_ADD = 0, JOP_SUB, JOP_MUL, JOP_DIV, JOP_NEG,
  JOP_POWI,   // b = the integer exponent itself
  JOP_POWR,   // b = a slot (a constant) holding the real exponent
  JOP_EXP, JOP_LOG, JOP_SQRT, JOP_ABS, JOP_LGAMMA,
  JOP_PSI,    // psigamma(a, b): b = the integer order (0 digamma, 1 trigamma)
  JOP_EXPIT, JOP_LOGIT,
  JOP_LT, JOP_LE, JOP_GT, JOP_GE, JOP_EQ, JOP_NE, JOP_AND, JOP_OR, JOP_NOT,
  JOP_MIN, JOP_MAX,
  // JOP_PLAIN + op: the operation on operands whose derivative lanes are all zero; only the value is written
  JOP_PLAIN,
  // one operand is plain (lanes zero), the other a jet; for the non-commutative ones the order is the operation's
  JOP_ADD_S = 2 * JOP_PLAIN,  // a jet, b plain
  JOP_SUB_S,                  // a jet, b plain
  JOP_RSUB_S,                 // a plain, b jet: a - b
  JOP_MUL_S,                  // a jet, b plain
  JOP_DIV_S,                  // a jet / b plain
  JOP_RDIV_S,                 // a plain / b jet
  JOP_COUNT
};
// does the operation read a slot in its b field (else b is an integer or unused)?
static inline bool jetOpTakesSlotB(int op) {
  if (op >= JOP_ADD_S) return true;
  if (op >= JOP_PLAIN) op -= JOP_PLAIN;
  switch (op) {
  case JOP_NEG: case JOP_POWI: case JOP_EXP: case JOP_LOG: case JOP_SQRT: case JOP_ABS: case JOP_LGAMMA:
  case JOP_PSI: case JOP_EXPIT: case JOP_LOGIT: case JOP_NOT: return false;
  default: return true;
  }
}

// rxode2's guards (rxode2_model_shared.h): safeLog 0/1/2, safeZero and safePow 0/1. A guard replaces the
// argument's value and leaves its derivative lanes alone.
struct JetGuards {
  int safeLog;
  int safeZero;
  int safePow;
  int *hit = nullptr;   // when set: a guard that replaced a value stores 1 there
};

struct JetProg {
  int nIn = 0, nC = 0, nOps = 0;
  std::vector<int> op, a, b, out;
  std::vector<double> c;
  int nSlots() const { return nIn + nC + nOps; }
};

static inline double jetGuarded(const JetGuards &g, double v) { if (g.hit) *g.hit = 1; return v; }
static inline double jetDiv0(double d, const JetGuards &g) {
  return (g.safeZero && d == 0.0) ? jetGuarded(g, DBL_EPSILON) : d;
}
static inline double jetLogArg(double x, const JetGuards &g) {
  if (g.safeLog == 2) {
    return x < 0 ? jetGuarded(g, std::numeric_limits<double>::quiet_NaN()) : (x == 0 ? jetGuarded(g, DBL_EPSILON) : x);
  }
  if (g.safeLog) return x <= 0 ? jetGuarded(g, DBL_EPSILON) : x;
  return x;
}
static inline double jetPowBase(double x, double e, const JetGuards &g) {
  return (g.safePow && e < 0 && x == 0.0) ? jetGuarded(g, DBL_EPSILON) : x;
}
static inline double jetIpow(double x, int n) {
  unsigned m = n < 0 ? 0u - (unsigned)n : (unsigned)n;
  double r = 1.0, p = x;
  while (m) { if (m & 1u) r *= p; p *= p; m >>= 1; }
  return n < 0 ? 1.0 / r : r;
}

// Q > 0: lanes known at compile time; Q == 0 is not used (see jetEvalRun for run-time q).
// One operation on plain numbers. x, y: the operand values (y only for a slot operand b), bi: the integer b field.
// Arithmetic, then the elementary functions, then comparisons and logic (the enumeration's order).
static inline double jetPlainArith(int op, double x, double y, const JetGuards &g) {
  switch (op) {
  case JOP_ADD: return x + y;
  case JOP_SUB: return x - y;
  case JOP_NEG: return -x;
  case JOP_MUL: return x * y;
  case JOP_DIV: return x / jetDiv0(y, g);
  case JOP_MIN: return y < x ? y : x;
  case JOP_MAX: return y > x ? y : x;
  default: return 0.0;
  }
}
static inline double jetPlainMath(int op, double x, double y, int bi, const JetGuards &g) {
  switch (op) {
  case JOP_POWI: return jetIpow(jetPowBase(x, (double)bi, g), bi);
  case JOP_POWR: return std::pow(jetPowBase(x, y, g), y);
  case JOP_EXP: return std::exp(x);
  case JOP_LOG: return std::log(jetLogArg(x, g));
  case JOP_SQRT: return std::sqrt(x);
  case JOP_ABS: return std::fabs(x);
  case JOP_LGAMMA: return Rf_lgammafn(x);
  case JOP_PSI: return Rf_psigamma(x, bi);
  case JOP_EXPIT: return 1.0 / (1.0 + std::exp(-x));
  case JOP_LOGIT: return std::log(x / (1.0 - x));
  default: return 0.0;
  }
}
static inline double jetPlainLogic(int op, double x, double y) {
  switch (op) {
  case JOP_LT: return x < y;
  case JOP_LE: return x <= y;
  case JOP_GT: return x > y;
  case JOP_GE: return x >= y;
  case JOP_EQ: return x == y;
  case JOP_NE: return x != y;
  case JOP_AND: return (x != 0.0) && (y != 0.0);
  case JOP_OR: return (x != 0.0) || (y != 0.0);
  case JOP_NOT: return x == 0.0;
  default: return 0.0;
  }
}
static inline double jetPlainOp(int op, double x, double y, int bi, const JetGuards &g) {
  if (op >= JOP_LT && op <= JOP_NOT) return jetPlainLogic(op, x, y);
  if (op >= JOP_POWI && op <= JOP_LOGIT) return jetPlainMath(op, x, y, bi, g);
  return jetPlainArith(op, x, y, g);
}
// the plain operation behind a code (the operand-specialised codes are arithmetic)
static inline int jetBaseOp(int op) {
  if (op < JOP_PLAIN) return op;
  if (op < JOP_ADD_S) return op - JOP_PLAIN;
  switch (op) {
  case JOP_ADD_S: return JOP_ADD;
  case JOP_SUB_S: case JOP_RSUB_S: return JOP_SUB;
  case JOP_MUL_S: return JOP_MUL;
  default: return JOP_DIV;
  }
}

// Q >= 1: the number of lanes is known at compile time, so the lane loops are unrolled and need no run-time count.
// Lane loops run two doubles at a time (GCC / clang vector extension: SSE2 on x86-64, NEON on arm64, otherwise
// scalar code of the same shape); the bounds are compile-time constants, so the loops are unrolled.
#if defined(__GNUC__) || defined(__clang__)
typedef double JetV2 __attribute__((vector_size(16), aligned(8), may_alias));
static inline JetV2 jetLd(const double *p) { return *(const JetV2 *)p; }
static inline void jetSt(double *p, JetV2 v) { *(JetV2 *)p = v; }
static inline JetV2 jetBc(double c) { return JetV2{c, c}; }
#define JET_VEC 1
#endif

template <int Q>
struct JetEval {
  static constexpr int S = Q + 2;
  // lanes 1..Q (the derivatives) and Q + 1 (L) are the NL = Q + 1 numbers after the value
  static constexpr int NL = Q + 1;
  static inline double dot(const double *x, const double *y) {
#ifdef JET_VEC
    JetV2 acc = jetBc(0.0);
    int i = 1;
    for (; i + 1 <= Q; i += 2) acc += jetLd(x + i) * jetLd(y + i);
    double s = acc[0] + acc[1];
    for (; i <= Q; i++) s += x[i] * y[i];
    return s;
#else
    double s = 0;
    for (int i = 1; i <= Q; i++) s += x[i] * y[i];
    return s;
#endif
  }
  // o[1..NL] = c * x[1..NL]
  static inline void scale(double *o, const double *x, double c) {
    int i = 1;
#ifdef JET_VEC
    const JetV2 cv = jetBc(c);
    for (; i + 1 <= NL; i += 2) jetSt(o + i, cv * jetLd(x + i));
#endif
    for (; i <= NL; i++) o[i] = c * x[i];
  }
  // o[1..NL] = c * x[1..NL] + d * y[1..NL]
  static inline void axpby(double *o, const double *x, double c, const double *y, double d) {
    int i = 1;
#ifdef JET_VEC
    const JetV2 cv = jetBc(c), dv = jetBc(d);
    for (; i + 1 <= NL; i += 2) jetSt(o + i, cv * jetLd(x + i) + dv * jetLd(y + i));
#endif
    for (; i <= NL; i++) o[i] = c * x[i] + d * y[i];
  }
  // o[0..S-1] = x +/- y, and o = -x
  static inline void add(double *o, const double *x, const double *y) {
    int i = 0;
#ifdef JET_VEC
    for (; i + 1 < S; i += 2) jetSt(o + i, jetLd(x + i) + jetLd(y + i));
#endif
    for (; i < S; i++) o[i] = x[i] + y[i];
  }
  static inline void sub(double *o, const double *x, const double *y) {
    int i = 0;
#ifdef JET_VEC
    for (; i + 1 < S; i += 2) jetSt(o + i, jetLd(x + i) - jetLd(y + i));
#endif
    for (; i < S; i++) o[i] = x[i] - y[i];
  }
  static inline void neg(double *o, const double *x) {
    int i = 0;
#ifdef JET_VEC
    for (; i + 1 < S; i += 2) jetSt(o + i, -jetLd(x + i));
#endif
    for (; i < S; i++) o[i] = -x[i];
  }
  static inline void copy(double *o, const double *x) {
    int i = 0;
#ifdef JET_VEC
    for (; i + 1 < S; i += 2) jetSt(o + i, jetLd(x + i));
#endif
    for (; i < S; i++) o[i] = x[i];
  }
  static inline bool lanesZero(const double *u) {
    double s = 0.0;
    for (int i = 1; i < S; i++) s += u[i] * u[i];
    return s == 0.0;
  }
  // out = (g0, g1 u_a, g1 Lu + g2 sum u_a^2)
  static inline void un(double *o, const double *u, double g0, double g1, double g2) {
    double d = dot(u, u);
    scale(o, u, g1);
    o[Q + 1] = g1 * u[Q + 1] + g2 * d;
    o[0] = g0;
  }
  static inline void mul(double *o, const double *x, const double *y) {
    double xv = x[0], yv = y[0], d = dot(x, y);
    axpby(o, y, xv, x, yv);
    o[Q + 1] += 2.0 * d;
    o[0] = xv * yv;
  }
  static inline void powr(double *o, const double *x, double e, const JetGuards &g) {
    double xv = jetPowBase(x[0], e, g);
    double p0 = std::pow(xv, e), p1, p2;
    if (xv != 0.0 && std::isfinite(p0)) { p1 = p0 / xv; p2 = p1 / xv; }
    else {   // the guards of the derivative's own powers
      p1 = std::pow(jetPowBase(xv, e - 1.0, g), e - 1.0);
      p2 = std::pow(jetPowBase(xv, e - 2.0, g), e - 2.0);
    }
    un(o, x, p0, e * p1, e * (e - 1.0) * p2);
  }
  static inline const double *slotB(const double *w, const JetProg &p, int k) { return w + (size_t)p.b[k] * S; }
  // out = x / y (a jet over a jet): q = x / y, q_a = (x_a - q y_a) / y, Lq = (Lx - q Ly - 2 sum q_a y_a) / y
  static inline void div(double *o, const double *x, const double *y, const JetGuards &g) {
    double r = 1.0 / jetDiv0(y[0], g), q = x[0] * r;
    axpby(o, x, r, y, -q * r);
    double d = dot(o, y);
    o[Q + 1] = (x[Q + 1] - q * y[Q + 1] - 2.0 * d) * r;
    o[0] = q;
  }
  // out = x / y with x plain: x * (1/y)^J
  static inline void rdivS(double *o, const double *x, const double *y, const JetGuards &g) {
    double r = 1.0 / jetDiv0(y[0], g), xv = x[0], c = -xv * r * r;
    double d = dot(y, y);
    scale(o, y, c);
    o[Q + 1] = c * (y[Q + 1] - 2.0 * r * d);
    o[0] = xv * r;
  }
  static inline void powi(double *o, const double *x, int n2, const JetGuards &g) {
    if (n2 == 2) {
      double xv = x[0], d = dot(x, x), c = 2.0 * xv;
      scale(o, x, c);
      o[Q + 1] = c * x[Q + 1] + 2.0 * d;
      o[0] = xv * xv;
      return;
    }
    double xv = jetPowBase(x[0], (double)n2, g);
    double p2 = jetIpow(xv, n2 - 2), p1, p0;
    if (xv != 0.0) { p1 = p2 * xv; p0 = p1 * xv; }
    else { p1 = jetIpow(xv, n2 - 1); p0 = jetIpow(xv, n2); }
    un(o, x, p0, n2 * p1, (n2 == 1 || n2 == 0) ? 0.0 : (double)n2 * (n2 - 1) * p2);
  }
  static inline void expo(double *o, const double *x) {
    double e = std::exp(x[0]), d = dot(x, x);
    scale(o, x, e);
    o[Q + 1] = e * (x[Q + 1] + d);
    o[0] = e;
  }
  static inline void logo(double *o, const double *x, const JetGuards &g) {
    double xv = jetLogArg(x[0], g), r = 1.0 / xv;
    un(o, x, std::log(xv), r, -r * r);
  }
  static inline void sqrto(double *o, const double *x, const JetGuards &g) {
    double s = std::sqrt(x[0]), r = 0.5 / jetDiv0(s, g);
    un(o, x, s, r, -0.5 * r / jetDiv0(x[0], g));
  }
  static inline void abso(double *o, const double *x) {
    double s = x[0] > 0 ? 1.0 : (x[0] < 0 ? -1.0 : 0.0);
    un(o, x, std::fabs(x[0]), s, 0.0);
  }
  // an argument without lanes (the data) needs the value only, not its two derivatives
  static inline void valueOnly(double *o, double v) {
    for (int i = 1; i < S; i++) o[i] = 0.0;
    o[0] = v;
  }
  static inline void lgammao(double *o, const double *x) {
    if (lanesZero(x)) valueOnly(o, Rf_lgammafn(x[0]));
    else un(o, x, Rf_lgammafn(x[0]), Rf_digamma(x[0]), Rf_trigamma(x[0]));
  }
  static inline void psio(double *o, const double *x, int n2) {
    if (lanesZero(x)) valueOnly(o, Rf_psigamma(x[0], n2));
    else un(o, x, Rf_psigamma(x[0], n2), Rf_psigamma(x[0], n2 + 1), Rf_psigamma(x[0], n2 + 2));
  }
  static inline void expito(double *o, const double *x) {
    double s = 1.0 / (1.0 + std::exp(-x[0])), g1 = s * (1.0 - s);
    un(o, x, s, g1, g1 * (1.0 - 2.0 * s));
  }
  static inline void logito(double *o, const double *x) {
    double xv = x[0], m = 1.0 - xv, r = 1.0 / (xv * m);
    un(o, x, std::log(xv / m), r, (2.0 * xv - 1.0) * r * r);
  }
  // the operations on two jets (and the choice of one of them)
  static inline bool stepBinary(double *o, const double *x, const double *w, const JetProg &p, int k,
                                const JetGuards &g) {
    switch (p.op[k]) {
    case JOP_ADD: add(o, x, slotB(w, p, k)); return true;
    case JOP_SUB: sub(o, x, slotB(w, p, k)); return true;
    case JOP_MUL: mul(o, x, slotB(w, p, k)); return true;
    case JOP_DIV: div(o, x, slotB(w, p, k), g); return true;
    case JOP_POWR: powr(o, x, slotB(w, p, k)[0], g); return true;
    case JOP_MIN: { const double *y = slotB(w, p, k); copy(o, (y[0] < x[0]) ? y : x); } return true;
    case JOP_MAX: { const double *y = slotB(w, p, k); copy(o, (y[0] > x[0]) ? y : x); } return true;
    default: return false;
    }
  }
  // one operand plain, and the value-only forms of the arithmetic on plain operands
  static inline bool stepSlot(double *o, const double *x, const double *w, const JetProg &p, int k,
                              const JetGuards &g) {
    if (!jetOpTakesSlotB(p.op[k])) return false;   // (b is an integer then: no slot to read)
    const double y = slotB(w, p, k)[0];
    switch (p.op[k]) {
    case JOP_ADD_S: copy(o, x); o[0] = x[0] + y; return true;
    case JOP_SUB_S: copy(o, x); o[0] = x[0] - y; return true;
    case JOP_RSUB_S: { const double *yj = slotB(w, p, k); scale(o, yj, -1.0); o[0] = x[0] - yj[0]; } return true;
    case JOP_MUL_S: scale(o, x, y); o[0] = x[0] * y; return true;
    case JOP_DIV_S: { double r = 1.0 / jetDiv0(y, g); scale(o, x, r); o[0] = x[0] * r; } return true;
    case JOP_RDIV_S: rdivS(o, x, slotB(w, p, k), g); return true;
    case JOP_PLAIN + JOP_ADD: o[0] = x[0] + y; return true;
    case JOP_PLAIN + JOP_SUB: o[0] = x[0] - y; return true;
    case JOP_PLAIN + JOP_MUL: o[0] = x[0] * y; return true;
    case JOP_PLAIN + JOP_DIV: o[0] = x[0] / jetDiv0(y, g); return true;
    default: return false;
    }
  }
  // the operations on one jet
  static inline bool stepUnary(double *o, const double *x, const JetProg &p, int k, const JetGuards &g) {
    switch (p.op[k]) {
    case JOP_NEG: neg(o, x); return true;
    case JOP_POWI: powi(o, x, p.b[k], g); return true;
    case JOP_EXP: expo(o, x); return true;
    case JOP_LOG: logo(o, x, g); return true;
    case JOP_SQRT: sqrto(o, x, g); return true;
    case JOP_ABS: abso(o, x); return true;
    case JOP_LGAMMA: lgammao(o, x); return true;
    case JOP_PSI: psio(o, x, p.b[k]); return true;
    case JOP_EXPIT: expito(o, x); return true;
    case JOP_LOGIT: logito(o, x); return true;
    case JOP_PLAIN + JOP_NEG: o[0] = -x[0]; return true;
    case JOP_PLAIN + JOP_EXP: o[0] = std::exp(x[0]); return true;
    default: return false;
    }
  }
  // operations k0 .. n - 1 (or, with idx, the operations idx[k0] .. idx[n - 1])
  static void run(const JetProg &p, double *w, const JetGuards &g, int k0, int n, const int *idx = nullptr) {
    for (int i = k0; i < n; i++) {
      const int k = idx ? idx[i] : i;
      double *o = w + (size_t)(p.nIn + p.nC + k) * S;
      const double *x = w + (size_t)p.a[k] * S;
      if (stepBinary(o, x, w, p, k, g) || stepUnary(o, x, p, k, g) || stepSlot(o, x, w, p, k, g)) continue;
      // comparisons, logic and every operation on plain operands: the value only (lanes stay zero)
      const int op = p.op[k];
      o[0] = jetPlainOp(jetBaseOp(op), x[0], jetOpTakesSlotB(op) ? slotB(w, p, k)[0] : 0.0, p.b[k], g);
    }
  }
};

// One operation of the list on plain numbers (the operand-specialised and plain codes: the arithmetic of their base).
static inline double jetPlainStep(int op, double x, const double *w, int b, const JetGuards &g) {
  const int base = jetBaseOp(op);
  const double y = jetOpTakesSlotB(op) ? w[b] : 0.0;
  switch (base) {
  case JOP_ADD: return x + y;
  case JOP_SUB: return x - y;
  case JOP_MUL: return x * y;
  case JOP_DIV: return x / jetDiv0(y, g);
  case JOP_NEG: return -x;
  case JOP_EXP: return std::exp(x);
  default: return jetPlainOp(base, x, y, b, g);
  }
}

// The same list on plain numbers: slot k is one double.
static inline void jetEvalPlain(const JetProg &p, double *w, const JetGuards &g) {
  double *o = w + p.nIn + p.nC;
  for (int k = 0; k < p.nOps; k++) o[k] = jetPlainStep(p.op[k], w[p.a[k]], w, p.b[k], g);
}

// Fill the constants of a work array (zero the array first: lanes of inputs, constants and operations start at 0).
static inline void jetInitWork(const JetProg &p, double *w, int q) {
  const size_t S = (size_t)q + 2;
  for (size_t i = 0; i < (size_t)p.nSlots() * S; i++) w[i] = 0.0;
  for (int i = 0; i < p.nC; i++) w[(size_t)(p.nIn + i) * S] = p.c[i];
}
static inline void jetInitWorkPlain(const JetProg &p, double *w) {
  for (int i = 0; i < p.nSlots(); i++) w[i] = 0.0;
  for (int i = 0; i < p.nC; i++) w[p.nIn + i] = p.c[i];
}

// Dispatch on q once per list evaluation (operations k0 .. k1 - 1; k1 < 0: to the end). Returns false when q is not
// covered (1 to 8).
static inline bool jetEvalRun(const JetProg &p, double *w, int q, const JetGuards &g, int k0 = 0, int k1 = -1,
                               const int *idx = nullptr) {
  if (k1 < 0) k1 = p.nOps;
  switch (q) {
  case 1: JetEval<1>::run(p, w, g, k0, k1, idx); return true;
  case 2: JetEval<2>::run(p, w, g, k0, k1, idx); return true;
  case 3: JetEval<3>::run(p, w, g, k0, k1, idx); return true;
  case 4: JetEval<4>::run(p, w, g, k0, k1, idx); return true;
  case 5: JetEval<5>::run(p, w, g, k0, k1, idx); return true;
  case 6: JetEval<6>::run(p, w, g, k0, k1, idx); return true;
  case 7: JetEval<7>::run(p, w, g, k0, k1, idx); return true;
  case 8: JetEval<8>::run(p, w, g, k0, k1, idx); return true;
  default: return false;
  }
}
#endif
