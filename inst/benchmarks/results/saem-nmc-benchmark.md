# SAEM chain count: nmc = 1, 2, 3 on the nlme-benchmark designs (#1761)

Script: `inst/benchmarks/benchmark-saem-nmc.R`.  Tables:
`saem-nmc-benchmark-headline.md` (and `.csv`), `saem-nmc-benchmark-paired.csv`,
per-parameter cells in `saem-nmc-benchmark-cells.csv`.

## Design

- Replicates follow nlme-benchmark's `harness/simulate.R`: each design's own
  records (subjects, doses, sampling times), etas redrawn (omega 0.09,
  diagonal), proportional error SD 0.2, fitted with the design's own nlmixr2
  model.  Truth: CL 4, V 70, V2 50, Q 4, KA 1, VM 1000, KM 250.
- Each replicate was subsampled to N = 48 and 24, stratified by dose group.
- SAEM defaults (`nBurn`, `nEm`, `covMethod = "sa"`), only `nmc` changed;
  `calcTables = FALSE`.  3,330 fits, none failed.

| Arm | Designs | Obs/subject | Replicates |
|---|---|---|---|
| linear-single | bolus/infusion/oral x 1-/2-cmt, closed form, single dose | 19 | 20 |
| linear-multiple | same, multiple dose | 39 | 20 |
| mm-single | same routes/cmts, Michaelis-Menten ODE, single dose | 19 | 5 |
| sparse | oral 1-cmt, 120 x 4 sparse corpus (`bs_pr1_*`) | 4 | 100 |

Cut to fit one shared 16-core machine: the "all" dosing subset (58
obs/subject, the richest) was left out, and the Michaelis-Menten arm has 5
replicates (one 2-cmt MM fit at N = 120 takes 5-15 minutes).  The sparse
corpus was simulated with exponential error, so `propSd` is slightly
misspecified there; that affects all three nmc alike.

## Results

Thetas, paired by replicate against nmc = 3 (`seRatio`: geometric mean of the
SE ratio; `p`: sign test over fits, on whether a fit covered fewer or more
thetas than at nmc = 3):

| Arm | N | nmc | SE ratio | abs error ratio | coverage | coverage nmc 3 | p |
|---|---|---|---|---|---|---|---|
| linear-single | 120 | 1 | 0.91 | 1.00 | 0.85 | 0.89 | 0.02 |
| linear-multiple | 120 | 1 | 0.90 | 1.03 | 0.74 | 0.81 | 9e-4 |
| mm-single | 120 | 1 | 0.75 | 1.20 | 0.66 | 0.75 | 0.24 |
| sparse | 120 | 2 | 0.89 | 0.98 | 0.72 | 0.79 | 0.002 |
| linear-single | 48 | 2 | 0.93 | 1.00 | 0.86 | 0.89 | 0.01 |
| mm-single | 48 | 2 | 0.89 | 1.17 | 0.75 | 0.82 | 0.08 |

(These are the cells where `nmc = "auto"` would pick fewer than 3 chains;
the full table is in `saem-nmc-benchmark-headline.md`.)

- **Fewer chains shrink the standard errors.**  In every arm and N, nmc = 1
  gives SEs 9-41% smaller than nmc = 3, and nmc = 2 gives SEs 2-20% smaller,
  while the estimation error stays the same or grows.  Theta coverage
  therefore drops at nmc = 1 in all 12 arm/N cells (significant in 10), and
  at nmc = 2 in all 12 (significant in 6).  The Michaelis-Menten arm has
  only 30 fits per cell, so its drops are mostly not significant on their own.
- **Point estimates.**  On closed-form designs with rich sampling, nmc = 1
  matches nmc = 3 in RMSE (ratios 1.01-1.07 at N = 120), as #1631 found.
  On the Michaelis-Menten designs it does not: at N = 120 omega RMSE is 1.23x
  and theta RMSE 1.09x that of nmc = 3, and at N = 48 1.32x and 1.54x.
- **Time.**  The median fit takes about a third as long at nmc = 1 and about
  two thirds as long at nmc = 2 (for example 101 / 228 / 339 s for
  mm-single at N = 120).
- Even at nmc = 3, Wald theta coverage is below 95% (0.67-0.89); that is a
  property of SAEM's default (`"sa"`) SEs on these designs and is not changed by
  this decision.

## Decision

- **`nmc = "auto"` does not become the default.**  The default stays
  `nmc = 3`.  Every branch of the rule that lowers the chain count (1 chain
  for 50+ rich subjects, 2 otherwise) costs SE coverage on these designs, and
  the 1-chain branch also costs accuracy on nonlinear (Michaelis-Menten)
  models.
- **The thresholds are not retuned.**  No subject count or observations-per-
  subject cut-off in this grid is safe for nmc < 3: the coverage loss shows
  at N = 120 with 39 observations per subject.  A rule that lowers nmc would
  need the SEs corrected for the chain count, not a different cut-off.
- `nmc = "auto"` (#1631) remains useful as an opt-in when speed matters more
  than standard errors (exploratory runs, rich data, linear kinetics).  Its
  documentation should say that it trades SE coverage for speed.
