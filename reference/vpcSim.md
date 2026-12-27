# VPC simulation

VPC simulation

## Usage

``` r
vpcSim(
  object,
  ...,
  keep = NULL,
  n = 300,
  pred = FALSE,
  seed = 1009,
  nretry = 50,
  minN = 10,
  normRelated = TRUE
)
```

## Arguments

- object:

  This is the nlmixr2 fit object

- ...:

  Other arguments sent to \`rxSolve()\`

- keep:

  Column names to keep in the output simulated dataset

- n:

  Number of simulations

- pred:

  Should predictions be added to the simulation

- seed:

  Seed to set for the VPC simulation

- nretry:

  Number of times to retry the simulation if there is NA values in the
  simulation

- minN:

  With retries, the minimum number of studies to restimulate (by default
  10)

- normRelated:

  should the VPC style simulation be for normal related variables only

## Value

data frame of the VPC simulation

## Details

When the censored observations of an endpoint have a `LIMIT` (the M4
method), its residual error is drawn from the normal distribution
truncated at that bound. With `CENS = 1` and `LIMIT = 0`, for example,
no simulated concentration is below 0. Without `LIMIT` (the M3 method)
the simulations are not bounded. When every observation has `CENS = 0`
and a `LIMIT` (the M2 method), the simulations stay on the observed side
of it.

## Author

Matthew L. Fidler

## Examples

``` r

# \donttest{

one.cmt <- function() {
 ini({
   ## You may label each parameter with a comment
   tka <- 0.45 # Log Ka
   tcl <- log(c(0, 2.7, 100)) # Log Cl
   ## This works with interactive models
   ## You may also label the preceding line with label("label text")
   tv <- 3.45; label("log V")
   ## the label("Label name") works with all models
   eta.ka ~ 0.6
   eta.cl ~ 0.3
   eta.v ~ 0.1
   add.sd <- 0.7
 })
 model({
   ka <- exp(tka + eta.ka)
   cl <- exp(tcl + eta.cl)
   v <- exp(tv + eta.v)
   linCmt() ~ add(add.sd)
 })
}

fit <- nlmixr(one.cmt, theo_sd, est="focei")
#>  
#>  
#>  
#>  
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#> → Calculating residuals/tables
#> ✔ done

head(vpcSim(fit, pred=TRUE))
#>  
#>  
#>   sim.id id time    ipred        sim  tad        depot  central nlmixrRowNums
#> 1      1  1 0.00 0.000000 -0.2606337 0.00 319.99200000   0.0000             2
#> 2      1  1 0.25 4.262993  3.8789770 0.25 169.81400038 148.8773             3
#> 3      1  1 0.57 6.848689  7.2217226 0.57  75.46776515 239.1780             4
#> 4      1  1 1.12 8.205971  7.2518544 1.12  18.72393427 286.5787             5
#> 5      1  1 2.02 8.216539  8.2554189 2.02   1.91337831 286.9477             6
#> 6      1  1 3.82 7.384479  7.6525536 3.82   0.01998059 257.8895             7
#>   rxLambda rxYj rxLow rxHi     pred
#> 1        1    2     0    1 0.000000
#> 2        1    2     0    1 3.283243
#> 3        1    2     0    1 5.857135
#> 4        1    2     0    1 7.885329
#> 5        1    2     0    1 8.511019
#> 6        1    2     0    1 7.617290

# }
```
