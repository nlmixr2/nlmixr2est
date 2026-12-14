# Average individual predictions across several candidate models

Combines aligned prediction tables (fits or \`rxSolve()\` output) from
several models into one table of weighted-average predictions.

## Usage

``` r
nlmixr2ModelAverage(models, weights)
```

## Arguments

- models:

  list of two or more prediction tables (data frames, \`nlmixr2\` fits
  or \`rxSolve()\` results), one per model. Names, when present, label
  the models in the returned weights.

- weights:

  \`"aic"\` or \`"bic"\` for Akaike-style weights \`exp(-0.5 \* (IC -
  min(IC)))\` from fits' \`AIC()\`/\`BIC()\`, \`"obji"\` for per-subject
  weights from each fit's individual objective contributions
  (\`fit\$etaObf\$OBJI\`, FOCEi-family fits), a numeric vector with one
  weight per model, or a matrix with one row per subject and one column
  per model (rows matched to the subject IDs through the row names when
  present, otherwise in order of first appearance). Weights are
  normalised to sum to 1 per subject.

## Value

a data frame of the averaged predictions, with the normalised
subject-by-model weight matrix in its \`"weights"\` attribute.

## Details

Numeric columns that differ between models are averaged with the
per-subject weights; columns identical in every table (such as \`DV\`)
are kept unchanged. A non-numeric column is kept when it is identical in
every table and dropped (with a message) otherwise, as is a column
missing from some tables. The tables must have the same rows in the same
order, with matching \`ID\`, \`TIME\`, \`EVID\` and \`CMT\` (and
\`sim.id\`) columns, matched case-insensitively; tables without an
\`ID\` column are treated as a single subject.

## Author

Matthew L. Fidler

## Examples

``` r
d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), DV = 1:4)
m1 <- cbind(d, IPRED = c(1, 2, 3, 4))
m2 <- cbind(d, IPRED = c(3, 4, 5, 6))
nlmixr2ModelAverage(list(m1 = m1, m2 = m2), weights = c(1, 3))
#>   ID TIME DV IPRED
#> 1  1    1  1   2.5
#> 2  1    2  2   3.5
#> 3  2    1  3   4.5
#> 4  2    2  4   5.5
```
