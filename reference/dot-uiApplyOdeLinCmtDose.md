# Solve a \`linCmt()\` model as ODEs when its dose has no \`linCmt()\` sensitivity

Only where the \`linCmt()\` fit is known to be wrong: the estimation
method uses the sensitivity to a parameter of \`f()\`, \`alag()\`,
\`rate()\` or \`dur()\`, and \`linCmt()\` has none, or one that is wrong
for the doses in the data. The ODE translation has the exact event
sensitivities (\`eventSens = "jump"\`). A model whose data name an
endpoint by a number that the translation would change keeps
\`linCmt()\`, with a warning.

## Usage

``` r
.uiApplyOdeLinCmtDose(ui, est, data, control)
```

## Arguments

- ui:

  rxode2 ui

- est:

  estimation method (all methods are shown by \`nlmixr2AllEst()\`).
  Methods can be added for other tools

- data:

  nlmixr data

- control:

  The estimation control object. These are expected to be different for
  each type of estimation method

## Value

list with the translated ui and data, or \`NULL\` when nothing to do
