# Combine candidate fits into one switched rxode2 simulation model

Builds one rxode2 model holding the simulation model of every fit, each
in its own \`if (nlmixr2Model == k)\` branch, so a single solve
simulates each subject under the model selected by its \`nlmixr2Model\`
value.

## Usage

``` r
nlmixr2ModelAverageModel(models)
```

## Arguments

- models:

  list of two or more nlmixr2 fits. Names, when present, label the
  models.

## Value

a list of class \`"nlmixr2ModelAverageModel"\` with the compiled
\`model\`, its population parameters \`theta\`, the block-diagonal
\`omega\`, the residual \`sigma\`, and the model labels \`modelNames\`
(\`nlmixr2Model\` value \`k\` selects \`modelNames\[k\]\`).

## Details

Each fit's population and between-subject variability parameters are
renamed with a \`\_m\<k\>\` suffix so models with the same parameter
names keep their own estimates; covariates and compartments are shared
by name (\`linCmt()\` fits are converted to ODEs with
\[rxode2::linToOde()\]). Every branch defines \`ipredSim\` (the
individual prediction) and \`sim\` (with residual error); the
\`rx_model\_\` output reports the selected model. Dose by compartment
name: compartment numbers follow the combined state order, which can
differ from a single model's. Each candidate's \`dvid()\` numbering
refers to its own compartments, so it is dropped: name a multi-endpoint
observation's endpoint in \`CMT\` instead.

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
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> → calculate ∂(f)/∂(η)
#> → calculate ∂(R²)/∂(η)
#> → finding duplicate expressions in inner model...
#> → finding duplicate expressions in EBE model...
#> → compiling inner model...
#>  
#>  
#> ✔ done
#> → finding duplicate expressions in FD model...
#> → compiling EBE model...
#>  
#>  
#> ✔ done
#> → compiling events FD model...
#>  
#>  
#> ✔ done
#> → Calculating residuals/tables
#> ✔ done
m <- nlmixr2ModelAverageModel(list(add = f1, prop = f2))
#>  
#>  
#>  
#>  
#>  
#>  
m$model
#> rxode2 5.1.8.9000 model named rx_991db41747b164089d3c2523733bf1d6 model (✔ ready). 
#> value$state: depot, central
#> value$stateExtra: rxLinCmtOde
#> value$params: nlmixr2Model, tka_m1, tcl_m1, tv_m1, add.sd_m1, eta.cl_m1, rxerr.rxLinCmtOde, tka_m2, tcl_m2, tv_m2, prop.sd_m2, eta.cl_m2
#> value$lhs: rx_model_, ka, cl, v, rxLinCmtOde, ipredSim, sim
# }
```
