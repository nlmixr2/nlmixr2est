# Build normal priors for a model from a previous fit

Puts a `dnorm(estimate, SE)` prior on each parameter of `ui` that `fit`
estimated, so a model can be updated with new data using an earlier fit
as informative prior information. Thetas, residual-error parameters
(sigmas) and Omega variances are matched by name within their own family
(a residual-error parameter also by its error model and endpoint, a
theta or eta also by how it enters the model); Omega covariances,
inter-occasion variances and mixture probabilities get no prior.

## Usage

``` r
priorsFromFit(
  ui,
  fit,
  ...,
  inflate = 1,
  exclude = NULL,
  rse = NULL,
  sd = NULL,
  value = NULL,
  replace = FALSE,
  est = NULL,
  verbose = TRUE
)
```

## Arguments

- ui:

  model (function or rxode2 ui) to put the priors on

- fit:

  nlmixr2 fit whose estimates and standard errors supply the priors

- ...:

  must be empty; the remaining arguments are named

- inflate:

  positive number multiplying every standard deviation taken from the
  fit's standard errors (`inflate = 2` doubles each of them); a spread
  given by `rse` or `sd` is used as is

- exclude:

  names of parameters left without an imported prior

- rse:

  named relative standard errors (fractions, not percents): the prior
  keeps its center and its SD becomes `rse * abs(center)`

- sd:

  named prior standard deviations, used as given (e.g. for a prior
  centered at 0, where `rse` gives no spread)

- value:

  named new centers: the prior keeps the fit's (inflated) standard error
  as its SD unless `rse` or `sd` gives another

- replace:

  when `TRUE`, a prior already in the model (e.g. from an earlier
  `priorsFromFit()` call) is replaced wherever `fit` supplies a new one,
  and may be overridden; a parameter that gets no new prior, and an
  `invWishart()` on the Omegas, keep theirs. When `FALSE` all are kept

- est:

  optional estimation method (e.g. `"focei"`); when given, the priors
  are checked against what that method accepts, so a model it would
  refuse fails here rather than at the refit

- verbose:

  when `TRUE`, print the table of applied priors

## Value

the model with the priors, carrying the table of applied priors (one row
per estimated parameter, with its `mean`, `sd`, `prior` and `source`,
one of `"imported"`, `"overridden"`, `"user-written"`, `"excluded"`,
`"no SE"`, `"not in fit"`, `"out of bounds"` or `"omega df"`) in the
attribute `"priorsFromFit"`; a parameter the fit leaves without a prior
is warned about

## Details

Every prior lives on the coordinate the parameter is estimated on (e.g.
the log scale of a log-transformed theta, or the variance of an Omega
element), and so do `inflate`, `rse`, `sd` and `value`. `rse` is
relative to the center on that coordinate, the way `fit$parFixedDf`
reports `%RSE`. A model with degrees of freedom on its Omegas
(`invWishart()`) takes no imported Omega prior. Only the methods that
accept priors can use the result; a normal prior on an Omega element
also needs a method that takes Omega priors. Give `est` to check that
here.

## Author

Matthew L. Fidler

## Examples

``` r
# \donttest{
one.cmt <- function() {
  ini({
    tka <- 0.45; tcl <- 1; tv <- 3.45
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    linCmt() ~ add(add.sd)
  })
}
fit <- nlmixr2(one.cmt, nlmixr2data::theo_sd, "focei",
               control = foceiControl(print = 0))
#>  
#>  
#>  
#>  
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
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
ui2 <- priorsFromFit(one.cmt, fit, inflate = 2, exclude = "tv",
                     rse = c(tcl = 0.5), value = c(eta.cl = 0.1),
                     est = "focei")
#>  
#>  
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#>    name family     source      mean         sd
#>     tka  theta   imported 0.4017893 0.41038873
#>     tcl  theta overridden 1.0288741 0.51443707
#>      tv  theta   excluded        NA         NA
#>  add.sd  sigma   imported 0.7816637 0.15181615
#>  eta.ka  omega   imported 0.3261144 0.36638584
#>  eta.cl  omega overridden 0.1000000 0.07978244
#>                                        prior
#>  dnorm(0.401789303632099, 0.410388727697215)
#>   dnorm(1.02887414829586, 0.514437074147932)
#>                                         <NA>
#>  dnorm(0.781663685445338, 0.151816148776058)
#>  dnorm(0.326114369722209, 0.366385838263953)
#>               dnorm(0.1, 0.0797824371355229)
attr(ui2, "priorsFromFit")
#>     name family     source      mean         sd
#> 1    tka  theta   imported 0.4017893 0.41038873
#> 2    tcl  theta overridden 1.0288741 0.51443707
#> 3     tv  theta   excluded        NA         NA
#> 4 add.sd  sigma   imported 0.7816637 0.15181615
#> 5 eta.ka  omega   imported 0.3261144 0.36638584
#> 6 eta.cl  omega overridden 0.1000000 0.07978244
#>                                         prior
#> 1 dnorm(0.401789303632099, 0.410388727697215)
#> 2  dnorm(1.02887414829586, 0.514437074147932)
#> 3                                        <NA>
#> 4 dnorm(0.781663685445338, 0.151816148776058)
#> 5 dnorm(0.326114369722209, 0.366385838263953)
#> 6              dnorm(0.1, 0.0797824371355229)
# }
```
