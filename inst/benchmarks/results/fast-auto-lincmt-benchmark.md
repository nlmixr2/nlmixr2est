# fast="auto" on linCmt() FOCEi fits (#2096)

6 cases, 1 thread, best of 3 warm fits.  auto vs bobyqa: median speedup 1.88x (range 1.47-2.28x); auto objf - bobyqa objf ranges -0.0048 to -0.0002.

| case | bobyqa (s) | objf evals | trust, BFGS (s) | objf evals | auto (s) | objf evals | auto - bobyqa objf |
|---|---|---|---|---|---|---|---|
| bolus-1cmt | 2.69 | 103 | 2.45 | 30 | 1.18 | 9 | -0.0014 |
| bolus-2cmt | 3.56 | 132 | 5.81 | 37 | 2.23 | 10 | -0.0004 |
| infusion-1cmt | 2.32 | 78 | 2.29 | 32 | 1.21 | 9 | -0.0013 |
| infusion-2cmt | 4.26 | 155 | 6.32 | 40 | 2.31 | 10 | -0.0002 |
| oral-1cmt | 3.87 | 110 | 4.12 | 37 | 2.03 | 10 | -0.0048 |
| oral-2cmt | 8.34 | 240 | 12.41 | 48 | 5.69 | 15 | -0.0018 |
