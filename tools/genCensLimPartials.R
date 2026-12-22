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
    "    if (lim <= dv) {",
    genBlock("M2l", specsL, "      "),
    "    } else {",
    genBlock("M2g", specsL, "      "),
    "    }",
    "  } else {                                 // M4",
    "    censM4LimPartials(cens, dv, lim, f, r, out);",
    "  }",
    "  (void)dv;",
    "}"
  ),
  "censLimPartials_gen.c"
)
