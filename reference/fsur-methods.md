# Coefficients, covariance matrices and fit measures of LC-SUR models

Methods for fitted
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
and
[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
models.

## Usage

``` r
# S3 method for class 'fsur'
coef(object, block = "all", ...)

# S3 method for class 'fsur'
vcov(object, block = "all", type = NULL, cluster = NULL, ...)

# S3 method for class 'fsur'
logLik(object, ...)

# S3 method for class 'fsur'
nobs(object, ...)

# S3 method for class 'fsur'
sigma(object, type = c("covariance", "correlation"), ...)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- block:

  which parameters: `"all"` (default), `"regression"`, `"membership"`,
  `"covariance"`, `"rpar"` (random-parameter scales), `"hetvar"`
  (heterogeneity in those scales) or `"tail"` (tail parameters, with
  `family = "cn"` or `"t"`).

- ...:

  not used.

- type:

  for [`vcov()`](https://rdrr.io/r/stats/vcov.html): `NULL` (default)
  gives the covariance chosen at fit time (`stderr`); `"normal"`
  (inverse observed information), `"robust"` and `"cluster"` recompute
  it from the stored scores without refitting. For
  [`sigma()`](https://rdrr.io/r/stats/sigma.html): `"covariance"`
  (default) or `"correlation"`.

- cluster:

  for `type = "cluster"`: the clusters, as in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  (by default those used in the fit).

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html): a named numeric vector.
[`vcov()`](https://rdrr.io/r/stats/vcov.html): a matrix with the names
of [`coef()`](https://rdrr.io/r/stats/coef.html).
[`logLik()`](https://rdrr.io/r/stats/logLik.html): a `logLik` object
with attributes `df` and `nobs` (the sample size of
[`BIC()`](https://rdrr.io/r/stats/AIC.html): the number of units, or
with frequency weights their total, or with sampling weights the number
of units with a positive weight).
[`nobs()`](https://rdrr.io/r/stats/nobs.html): the number of independent
units (rows, or panels with `group_var`) in the data used.
[`sigma()`](https://rdrr.io/r/stats/sigma.html): a list with one error
covariance (or correlation) matrix per component.

## Details

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the regression
coefficients, then the membership logit coefficients, then the variances
and covariances of the errors (`Component<k>:Sigma:<eq_a>:<eq_b>`, or
`Common:Sigma:...` when they are equal across components), all on their
natural scale, then the scales of the random parameters
(`Component<k>:SD:<eq>:<column>` or `Component<k>:Chol:...`; see
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
and
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)),
which are their own natural scale, and the coefficients of the
heterogeneity in those scales (`Component<k>:HetVar:<column>`, with
`het_var_formula`), or the tail parameters of heavy-tailed classes
(`Component<k>:alpha` and `Component<k>:eta` with `family = "cn"`,
`Component<k>:df` with `family = "t"`).
[`vcov()`](https://rdrr.io/r/stats/vcov.html) matches
[`coef()`](https://rdrr.io/r/stats/coef.html); the covariance parameters
are estimated on the log-Cholesky scale, and their covariances come from
the delta method (or directly from the bootstrap replicates with
`stderr = "boot"`).

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`estfun.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/estfun.fsur.md)

## Examples

``` r
set.seed(2)
d <- data.frame(x = rnorm(100), z = rnorm(100))
d$y1 <- 1 + d$x + rnorm(100)
d$y2 <- 2 - d$z + rnorm(100)
fit <- lcsur(list(y1 = y1 ~ x, y2 = y2 ~ z), d, classes = 1)
coef(fit, block = "covariance")
#> Component1:Sigma:y1:y1 Component1:Sigma:y1:y2 Component1:Sigma:y2:y2 
#>             1.10331252             0.08370351             0.81526713 
vcov(fit, type = "robust")
#>                           Component1:y1:(Intercept) Component1:y1:x
#> Component1:y1:(Intercept)              0.0110158507   -0.0001541861
#> Component1:y1:x                       -0.0001541861    0.0082855052
#> Component1:y2:(Intercept)              0.0008048525   -0.0005961429
#> Component1:y2:z                        0.0004598544   -0.0004990700
#> Component1:Sigma:y1:y1                 0.0012038868    0.0024214881
#> Component1:Sigma:y1:y2                -0.0017786987    0.0006539728
#> Component1:Sigma:y2:y2                 0.0004936767    0.0007900997
#>                           Component1:y2:(Intercept) Component1:y2:z
#> Component1:y1:(Intercept)              0.0008048525    0.0004598544
#> Component1:y1:x                       -0.0005961429   -0.0004990700
#> Component1:y2:(Intercept)              0.0081734016   -0.0004966392
#> Component1:y2:z                       -0.0004966392    0.0097107079
#> Component1:Sigma:y1:y1                -0.0017892309   -0.0008915365
#> Component1:Sigma:y1:y2                 0.0004428361    0.0006242108
#> Component1:Sigma:y2:y2                -0.0010525806    0.0007699103
#>                           Component1:Sigma:y1:y1 Component1:Sigma:y1:y2
#> Component1:y1:(Intercept)           0.0012038868          -0.0017786987
#> Component1:y1:x                     0.0024214881           0.0006539728
#> Component1:y2:(Intercept)          -0.0017892309           0.0004428361
#> Component1:y2:z                    -0.0008915365           0.0006242108
#> Component1:Sigma:y1:y1              0.0273298013           0.0008082555
#> Component1:Sigma:y1:y2              0.0008082555           0.0079298538
#> Component1:Sigma:y2:y2             -0.0010281452           0.0029182411
#>                           Component1:Sigma:y2:y2
#> Component1:y1:(Intercept)           0.0004936767
#> Component1:y1:x                     0.0007900997
#> Component1:y2:(Intercept)          -0.0010525806
#> Component1:y2:z                     0.0007699103
#> Component1:Sigma:y1:y1             -0.0010281452
#> Component1:Sigma:y1:y2              0.0029182411
#> Component1:Sigma:y2:y2              0.0131854810
sigma(fit, type = "correlation")
#> $`Class 1`
#>            y1         y2
#> y1 1.00000000 0.08825604
#> y2 0.08825604 1.00000000
#> 
logLik(fit)
#> 'log Lik.' -278.1006 (df=7)
AIC(fit)
#> [1] 570.2012
```
