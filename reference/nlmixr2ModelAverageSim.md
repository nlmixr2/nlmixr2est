# Simulate a new scenario from a model average

Draws a model for each simulated subject with probability equal to its
model-averaging weight and simulates every subject in one solve of the
combined model from \[nlmixr2ModelAverageModel()\].

## Usage

``` r
nlmixr2ModelAverageSim(
  models,
  events,
  weights = "aic",
  nSub = NULL,
  seed = NULL,
  ...
)
```

## Arguments

- models:

  list of two or more nlmixr2 fits, or the result of
  \[nlmixr2ModelAverageModel()\]

- events:

  event table (an \[rxode2::et()\] or data frame) of the scenario; it
  must supply the models' covariates. Dose by compartment name and name
  a multi-endpoint observation's endpoint in \`CMT\` (a \`DVID\` column
  is refused, see \[nlmixr2ModelAverageModel()\]).

- weights:

  \`"aic"\` or \`"bic"\` (Akaike-style weights from the fits, see
  \[nlmixr2ModelAverage()\]), or a numeric vector with one weight per
  model.

- nSub:

  number of subjects to simulate when \`events\` holds a single subject;
  otherwise one subject is simulated per ID in \`events\`.

- seed:

  optional random seed, for a reproducible model selection and
  simulation.

- ...:

  passed to \[rxode2::rxSolve()\], except the arguments this function
  sets (\`params\`, \`omega\`, \`sigma\`, \`nSub\`, \`nStud\`,
  \`thetaMat\`, \`returnType\`)

## Value

a data frame of the simulation with columns \`model\` (the selected
model, a factor), \`pred\`, \`ipred\` and \`sim\`, with the normalised
model weights in its \`"weights"\` attribute.

## Details

\`ipred\` and \`sim\` (with residual error) come from the selected model
with simulated between-subject variability; \`pred\` is the same model
solved with every ETA at zero. The selected model is returned in the
\`model\` column.

## Author

Matthew L. Fidler

## Examples

``` r
# \donttest{
one.cmt <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    eta.cl ~ 0.3
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    linCmt() ~ add(add.sd)
  })
}
f1 <- nlmixr2(one.cmt, theo_sd, est = "focei", control = foceiControl(print = 0))
#>  
#>  
#>  
#>  
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#> → Calculating residuals/tables
#> ✔ done
f2 <- nlmixr2(one.cmt |> model(linCmt() ~ prop(prop.sd)) |> ini(prop.sd = 0.1),
  theo_sd,
  est = "focei", control = foceiControl(print = 0)
)
#>  
#>  
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#> ! remove population parameter `add.sd`
#> ℹ add residual parameter `prop.sd` and set estimate to 1
#> ℹ change initial estimate of `prop.sd` to `0.1`
#>  
#>  
#> → Calculating residuals/tables
#> ✔ done
ev <- rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(seq(0.5, 24, by = 0.5))
s <- nlmixr2ModelAverageSim(list(add = f1, prop = f2), ev, nSub = 20, seed = 42)
#>  
#>  
#>  
#>  
#>  
#>  
table(s$model[!duplicated(s$sim.id)])
#> 
#>  add prop 
#>   20    0 
# }
```
