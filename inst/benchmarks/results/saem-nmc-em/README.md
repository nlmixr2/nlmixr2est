# saemControl(nmcEm=) benchmark (#1762)

`benchmark-saem-nmc-em.R`: one-compartment oral ODE model, proportional
error, 120 subjects, 20 simulated data sets per design, default schedule
(200 burn-in + 300 EM iterations), 2 threads per fit, 8 fits at a time on a
16-core machine.  R 4.6.2, rxode2 5.1.8.9000.

- rich: every subject at all 10 sampling times
- sparse: 2 random sampling times per subject

Arms: `nmc = 3` (default), `nmc = 1`, and `nmc = 3, nmcEm = 1` (3 chains in
the burn-in, 1 in the EM phase).

## Time

Median seconds per fit, and in parentheses the median ratio to the
`nmc = 3` fit of the same data set.  The machine load changed as the
concurrent runs finished, which moved the absolute times by up to 30 %;
the paired ratios do not depend on it.

| design | nmc=3       | nmc=1       | nmc=3, nmcEm=1 |
|--------|-------------|-------------|----------------|
| rich   | 108.6 (1)   | 38.9 (0.36) | 65.8 (0.59)    |
| sparse | 69.9 (1)    | 27.7 (0.40) | 43.3 (0.64)    |

## Relative bias, % (Monte-Carlo SE in parentheses)

| design | par     | nmc=3        | nmc=1        | nmc=3, nmcEm=1 |
|--------|---------|--------------|--------------|----------------|
| rich   | tka     | -1.4 (4.3)   | -2.4 (4.3)   | -1.5 (4.3)     |
| rich   | eta.ka  | 3.0 (3.8)    | 2.6 (3.9)    | 3.2 (3.9)      |
| rich   | eta.cl  | -2.8 (3.6)   | -2.5 (3.7)   | -2.6 (3.7)     |
| rich   | eta.v   | 3.9 (3.1)    | 3.2 (3.1)    | 4.0 (3.1)      |
| rich   | prop.sd | -0.2 (0.6)   | -0.2 (0.6)   | -0.2 (0.6)     |
| sparse | tka     | -10.4 (5.0)  | -2.5 (6.2)   | -17.3 (5.1)    |
| sparse | eta.ka  | -6.4 (7.0)   | -1.6 (8.4)   | -7.1 (7.4)     |
| sparse | eta.cl  | -9.7 (5.0)   | -8.3 (5.5)   | -9.4 (5.0)     |
| sparse | eta.v   | -7.8 (6.5)   | -4.7 (7.6)   | -9.7 (6.7)     |
| sparse | prop.sd | 2.6 (3.2)    | 1.2 (3.7)    | 2.9 (3.2)      |

## Relative RMSE, %

| design | par     | nmc=3 | nmc=1 | nmc=3, nmcEm=1 |
|--------|---------|------:|------:|---------------:|
| sparse | tka     |  24.2 |  27.1 |           28.1 |
| sparse | eta.ka  |  31.0 |  36.8 |           32.8 |
| sparse | eta.cl  |  23.7 |  25.5 |           23.8 |
| sparse | eta.v   |  29.3 |  33.4 |           30.7 |
| sparse | prop.sd |  14.1 |  16.1 |           14.3 |

On rich data the three arms agree to within 0.5 % RMSE.  The full tables
are in `report.txt`, and the per-fit estimates are in the csv files.

## Paired bias difference from `nmc = 3`, % (Monte-Carlo SE)

The arms fit the same data sets, so their errors are compared pairwise.

| design | par     | nmc=1        | nmc=3, nmcEm=1 |
|--------|---------|--------------|----------------|
| rich   | tka     | -1.1 (0.1)   | -0.2 (0.2)     |
| rich   | eta.v   | -0.7 (0.5)   | 0.0 (0.2)      |
| sparse | tka     | 7.9 (2.9)    | -6.9 (1.1)     |
| sparse | tcl     | -0.8 (0.4)   | 0.7 (0.2)      |
| sparse | eta.ka  | 4.8 (3.7)    | -0.7 (1.3)     |
| sparse | eta.cl  | 1.3 (1.3)    | 0.3 (0.8)      |
| sparse | eta.v   | 3.1 (3.8)    | -1.9 (0.9)     |
| sparse | prop.sd | -1.3 (1.2)   | 0.3 (0.4)      |

Every row is in `report.txt`.

## Findings

- `nmcEm = 1` cut the time of a default `nmc = 3` fit by 36-41 %.  The
  burn-in still runs 3 chains, so it costs more than `nmc = 1`.
- On rich data the EM-phase chain count made no practical difference: no
  parameter moved by more than 0.2 % with `nmcEm = 1`.
- On sparse data one chain throughout (`nmc = 1`) had the largest RMSE for
  every variance (`eta.*`, `prop.sd`).  With `nmcEm = 1` the variance RMSEs
  stayed within 1.8 points of `nmc = 3`, and no variance's bias moved by
  more than about two Monte-Carlo SEs.
- `nmcEm = 1` did shift the poorly identified sparse `tka`: 6.9 points
  further from the truth than `nmc = 3` (SE 1.1), while `nmc = 1` moved it
  7.9 points closer (SE 2.9).  The chain count changes this estimate's
  stochastic error, so 20 data sets cannot say which arm is more accurate in
  general.
- The variance bias with one chain on sparse data reported in #1631 did not
  reproduce on this model.
