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
  (heterogeneity in those scales), `"tail"` (tail parameters, with
  `family = "cn"`, `"t"` or `"st"`), `"cw"` (cluster-weighted
  covariates), `"ar"` (autocorrelations, with `time_var`) or `"skew"`
  (skewness, with `family = "sn"` or `"st"`).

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
`Component<k>:df` with `family = "t"`), or the autocorrelations of the
errors (`Component<k>:rho:<eq>`, with `time_var`).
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
fit <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
             nhts_travel, classes = 1)
coef(fit, block = "covariance")
#>     Component1:Sigma:log_miles:log_miles 
#>                                1.7184695 
#>   Component1:Sigma:log_miles:log_minutes 
#>                                0.8848971 
#> Component1:Sigma:log_minutes:log_minutes 
#>                                0.7954784 
vcov(fit, type = "robust")
#>                                          Component1:log_miles:(Intercept)
#> Component1:log_miles:(Intercept)                             0.0131020811
#> Component1:log_miles:worker                                 -0.0016941614
#> Component1:log_miles:driver                                 -0.0115984891
#> Component1:log_minutes:(Intercept)                           0.0010365175
#> Component1:log_minutes:worker                               -0.0011168215
#> Component1:Sigma:log_miles:log_miles                        -0.0004951178
#> Component1:Sigma:log_miles:log_minutes                       0.0002543780
#> Component1:Sigma:log_minutes:log_minutes                    -0.0001599957
#>                                          Component1:log_miles:worker
#> Component1:log_miles:(Intercept)                       -1.694161e-03
#> Component1:log_miles:worker                             3.295374e-03
#> Component1:log_miles:driver                            -6.657272e-04
#> Component1:log_minutes:(Intercept)                     -1.165293e-03
#> Component1:log_minutes:worker                           1.653930e-03
#> Component1:Sigma:log_miles:log_miles                   -5.152084e-05
#> Component1:Sigma:log_miles:log_minutes                 -9.757155e-05
#> Component1:Sigma:log_minutes:log_minutes               -8.445274e-05
#>                                          Component1:log_miles:driver
#> Component1:log_miles:(Intercept)                       -1.159849e-02
#> Component1:log_miles:worker                            -6.657272e-04
#> Component1:log_miles:driver                             1.246135e-02
#> Component1:log_minutes:(Intercept)                      1.334327e-04
#> Component1:log_minutes:worker                          -4.430171e-05
#> Component1:Sigma:log_miles:log_miles                   -1.110355e-05
#> Component1:Sigma:log_miles:log_minutes                 -3.269484e-04
#> Component1:Sigma:log_minutes:log_minutes                8.028708e-05
#>                                          Component1:log_minutes:(Intercept)
#> Component1:log_miles:(Intercept)                               1.036517e-03
#> Component1:log_miles:worker                                   -1.165293e-03
#> Component1:log_miles:driver                                    1.334327e-04
#> Component1:log_minutes:(Intercept)                             9.977823e-04
#> Component1:log_minutes:worker                                 -9.977823e-04
#> Component1:Sigma:log_miles:log_miles                          -4.892571e-05
#> Component1:Sigma:log_miles:log_minutes                        -8.940419e-05
#> Component1:Sigma:log_minutes:log_minutes                      -1.408803e-04
#>                                          Component1:log_minutes:worker
#> Component1:log_miles:(Intercept)                         -1.116822e-03
#> Component1:log_miles:worker                               1.653930e-03
#> Component1:log_miles:driver                              -4.430171e-05
#> Component1:log_minutes:(Intercept)                       -9.977823e-04
#> Component1:log_minutes:worker                             1.451941e-03
#> Component1:Sigma:log_miles:log_miles                     -1.155059e-04
#> Component1:Sigma:log_miles:log_minutes                   -7.872477e-05
#> Component1:Sigma:log_minutes:log_minutes                  2.254743e-05
#>                                          Component1:Sigma:log_miles:log_miles
#> Component1:log_miles:(Intercept)                                -4.951178e-04
#> Component1:log_miles:worker                                     -5.152084e-05
#> Component1:log_miles:driver                                     -1.110355e-05
#> Component1:log_minutes:(Intercept)                              -4.892571e-05
#> Component1:log_minutes:worker                                   -1.155059e-04
#> Component1:Sigma:log_miles:log_miles                             3.734542e-03
#> Component1:Sigma:log_miles:log_minutes                           1.397382e-03
#> Component1:Sigma:log_minutes:log_minutes                         8.293976e-04
#>                                          Component1:Sigma:log_miles:log_minutes
#> Component1:log_miles:(Intercept)                                   2.543780e-04
#> Component1:log_miles:worker                                       -9.757155e-05
#> Component1:log_miles:driver                                       -3.269484e-04
#> Component1:log_minutes:(Intercept)                                -8.940419e-05
#> Component1:log_minutes:worker                                     -7.872477e-05
#> Component1:Sigma:log_miles:log_miles                               1.397382e-03
#> Component1:Sigma:log_miles:log_minutes                             1.067426e-03
#> Component1:Sigma:log_minutes:log_minutes                           6.750768e-04
#>                                          Component1:Sigma:log_minutes:log_minutes
#> Component1:log_miles:(Intercept)                                    -1.599957e-04
#> Component1:log_miles:worker                                         -8.445274e-05
#> Component1:log_miles:driver                                          8.028708e-05
#> Component1:log_minutes:(Intercept)                                  -1.408803e-04
#> Component1:log_minutes:worker                                        2.254743e-05
#> Component1:Sigma:log_miles:log_miles                                 8.293976e-04
#> Component1:Sigma:log_miles:log_minutes                               6.750768e-04
#> Component1:Sigma:log_minutes:log_minutes                             7.554593e-04
sigma(fit, type = "correlation")
#> $`Class 1`
#>             log_miles log_minutes
#> log_miles   1.0000000   0.7568463
#> log_minutes 0.7568463   1.0000000
#> 
logLik(fit)
#> 'log Lik.' -6543.033 (df=8)
AIC(fit)
#> [1] 13102.07
```
