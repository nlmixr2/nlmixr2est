# Generates censNormalLimPartials() (src/censEst.h): the LIMIT partials of the censored
# rho, for a LIMIT that moves with a parameter (an estimated boxCox/yeoJohnson lambda
# transforms the bound too, #2043).  Run from the package root; reuses the symbolic
# helpers of genCensPartials.R (which also rewrites its own censPartials_gen.c).
source("tools/genCensPartials.R")
idx <- c(L = 0, fL = 1, rL = 2, ffL = 3, frL = 4, rrL = 5)
specsL <- lapply(
  c(L = "", fL = "f", rL = "r", ffL = "f f", frL = "f r", rrL = "r r"),
  function(v) c(strsplit(v, " ")[[1]], "lim")
)
writeLines(
  c(
    "// GENERATED -- censored rho LIMIT partials; out[0..5]=rho_{L,fL,rL,ffL,frL,rrL}; rho=-logLik",
    "static inline void censNormalLimPartials(double cens, double limDv, double lim,",
    "                                         double f, double r, double* out) {",
    "  double dv = limDv;",
    "  for (int i = 0; i < 6; i++) out[i] = 0.0;",
    "  if (!R_FINITE(lim) || ISNA(lim)) return;   // M3 / uncensored: no LIMIT term",
    "  if (cens == 0.0) {                       // M2",
    "    double t[9] = {0.0};",
    "    censAddLogPhi(lim, f, r, lim <= dv ? -1.0 : 1.0, 3, 1.0, t);   // (rho_L is minus the tail's rho_f)",
    "    out[0] = -t[0]; out[1] = -t[2]; out[2] = -t[3]; out[3] = -t[5]; out[4] = -t[6]; out[5] = -t[7];",
    "  } else {                                 // M4",
    "    censM4LimPartials(cens, dv, lim, f, r, out);",
    "  }",
    "  (void)dv;",
    "}"
  ),
  "censLimPartials_gen.c"
)
