# Load a model into a symengine environment

Load a model into a symengine environment

## Usage

``` r
.loadSymengine(
  newmod,
  promoteLinSens = TRUE,
  fullModel = FALSE,
  timeSwitch = promoteLinSens,
  linCmtLag = FALSE
)
```

## Arguments

- newmod:

  model text (normalized rxode2 model, e.g. from a prune)

- promoteLinSens:

  when \`TRUE\`, promote \`linCmt()\` to the sensitivity-based solved
  system

- fullModel:

  when \`TRUE\`, change the printed message to indicate the full model
  is being loaded

- timeSwitch:

  when \`TRUE\` (a sensitivity load), a comparison of time with an
  expression of the parameters is declared a moving \`mtime()\` in the
  generated models (needs an rxode2 whose \`rxS()\` takes
  \`timeSwitch\`)

- linCmtLag:

  when \`TRUE\`, the lag of the \`linCmt()\` doses is an argument of
  \`linCmtB()\`, so its derivatives exist (needs an rxode2 whose
  \`rxS()\` takes \`linCmtLag\`). Not for the inner eta gradient, which
  adds the lag itself and would count it twice.

## Value

symengine environment from \`rxode2::rxS()\` with \`rx_r\_\` coerced to
a symengine object when needed

## Author

Matthew L. Fidler
