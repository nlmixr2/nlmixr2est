# ETA shrinkage and distribution statistics of a fit (`fit$shrink`)

`fit$shrink` is a data frame with one column per ETA (and an `IWRES`
column) and one row per statistic. Its shrinkage rows are centred on the
mean of the ETA estimates with an \\n-1\\ divisor.

## Details

For an ETA with estimates (EBEs) \\\eta_1, \ldots, \eta_n\\ over \\n\\
subjects and estimated variance \\\omega^2\\:

- `mean`: \\\bar\eta = \frac{1}{n}\sum_i \eta_i\\

- `var`: the sample variance, centred on the mean with an \\n-1\\
  divisor, \\s^2 = \frac{1}{n-1}\sum_i (\eta_i - \bar\eta)^2\\

- `sd`: \\s\\

- `skewness`, `kurtosis`: the sample skewness and excess kurtosis

- `var shrinkage (%)`: \\(1 - s^2/\omega^2) \times 100\\

- `sd shrinkage (%)`: \\(1 - s/\omega) \times 100\\

- `t statistic`, `p-value`: the t-test of a zero ETA mean, \\t =
  \bar\eta\sqrt{n}/s\\ on \\n-1\\ degrees of freedom

- `sd shrinkage (uncentered, %)`: the root-mean-square form \\(1 -
  \sqrt{\frac{1}{n}\sum_i \eta_i^2}/\omega) \times 100\\

- `Shapiro-Wilk W`, `Shapiro-Wilk p-value`: the normality test of the
  estimates (see `fit$etaNormality`)

The `var` and `sd` shrinkage rows are therefore centred: they measure
the spread of the EBEs about their own mean, not about zero. When the
EBE mean is 0 they differ from the uncentred
`sd shrinkage (uncentered, %)` row used by some other tools only through
the \\n-1\\ versus \\n\\ divisor; when the mean is far from 0 the two
can differ greatly, and the `t statistic`/`p-value` rows flag that case.

The `IWRES` column applies the same formulas to the individual weighted
residuals (over observations) with \\\omega^2 = 1\\. An IOV fit's
`$shrink` is a list of these tables: `id` for the between-subject ETAs
and one per occasion variable, whose combined columns average the
per-occasion statistics.

## See also

[`nmObjGet()`](https://nlmixr2.github.io/nlmixr2est/reference/nmObjGet.md)

## Author

Matthew L. Fidler
