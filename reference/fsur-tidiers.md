# Tidy, glance and augment LC-SUR models

broom-style summaries of fitted
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
and
[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
models.

## Usage

``` r
# S3 method for class 'fsur'
tidy(x, conf.int = FALSE, conf.level = 0.95, ...)

# S3 method for class 'fsur'
glance(x, ...)

# S3 method for class 'fsur'
augment(x, data = NULL, newdata = NULL, ...)
```

## Arguments

- x:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- conf.int:

  logical; add confidence intervals.

- conf.level:

  their level.

- ...:

  not used.

- data:

  the data of the fit (by default the stored data).

- newdata:

  new data; then predictions use the prior class probabilities, as for
  units whose responses are unknown.

## Value

A tibble. [`tidy()`](https://generics.r-lib.org/reference/tidy.html):
columns `term`, `block`, `class`, `equation`, `estimate`, `std.error`,
`statistic`, `p.value` (and `conf.low`, `conf.high`).
[`glance()`](https://generics.r-lib.org/reference/glance.html): one row
with `classes`, `equations`, `logLik`, `AIC`, `BIC`, `ICL`, `df`, `nobs`
(rows), `n_units`, `entropy`, `relative_entropy`, `converged`,
`n_starts`, `starts_reached_best` and `vcov_type`.
[`augment()`](https://generics.r-lib.org/reference/augment.html): the
data with the columns described above.

## Details

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one row
per parameter of [`coef()`](https://rdrr.io/r/stats/coef.html), with its
block (`"regression"`, `"membership"`, `"covariance"`, `"rpar"`,
`"hetvar"`, `"tail"` or `"cw"`), class (the class label; `"Common"` for
covariance parameters shared by all classes and `"Shared"` for shared
coefficients or scales) and equation. The scales of random parameters
and the tail parameters of heavy-tailed classes have no test statistic
(their null values are on the boundary of the parameter space).

[`augment()`](https://generics.r-lib.org/reference/augment.html) adds to
the data, for each equation, the fitted mixture mean (`.fitted_<eq>`)
and the residual (`.resid_<eq>`, when the responses are present), the
class probabilities of each row's unit (`.prob_<class>`: posterior when
the responses are present, otherwise prior) and the modal class
(`.class`); with `family = "cn"` and the responses, also the posterior
probability that the row is contaminated (`.outlier`). Rows not used in
the fit (missing values) get `NA`.

## References

Wood J, Basulto-Elias G (2026). *flexCountReg: Estimation of a Variety
of Count Regression Models*. R package version 1.0.0,
<https://github.com/jwood-iastate/flexCountReg>.

## See also

[`summary.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/summary.fsur.md),
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 2, seed = 1)
tidy(fit, conf.int = TRUE)
#> # A tibble: 16 × 10
#>    term     block class equation estimate std.error statistic   p.value conf.low
#>    <chr>    <chr> <chr> <chr>       <dbl>     <dbl>     <dbl>     <dbl>    <dbl>
#>  1 Compone… regr… Clas… y1         -2.01     0.0615    -32.6  2.71e-233  -2.13  
#>  2 Compone… regr… Clas… y1          0.567    0.0587      9.66 4.53e- 22   0.452 
#>  3 Compone… regr… Clas… y2          1.87     0.0546     34.2  7.49e-257   1.76  
#>  4 Compone… regr… Clas… y2         -0.550    0.0559     -9.84 7.46e- 23  -0.660 
#>  5 Compone… regr… Clas… y1          2.06     0.0487     42.3  0           1.96  
#>  6 Compone… regr… Clas… y1         -1.05     0.0430    -24.5  4.94e-132  -1.14  
#>  7 Compone… regr… Clas… y2         -1.99     0.0496    -40.2  0          -2.09  
#>  8 Compone… regr… Clas… y2          0.985    0.0485     20.3  1.34e- 91   0.890 
#>  9 Members… memb… Clas… NA          0.278    0.150       1.86 6.32e-  2  -0.0153
#> 10 Members… memb… Clas… NA          0.647    0.160       4.05 5.10e-  5   0.334 
#> 11 Compone… cova… Clas… NA          1.26     0.0975     13.0  2.02e- 38   1.07  
#> 12 Compone… cova… Clas… NA          0.295    0.0639      4.62 3.87e-  6   0.170 
#> 13 Compone… cova… Clas… NA          1.00     0.0773     12.9  2.38e- 38   0.850 
#> 14 Compone… cova… Clas… NA          0.627    0.0545     11.5  1.52e- 30   0.520 
#> 15 Compone… cova… Clas… NA         -0.193    0.0407     -4.74 2.18e-  6  -0.273 
#> 16 Compone… cova… Clas… NA          0.637    0.0554     11.5  1.56e- 30   0.528 
#> # ℹ 1 more variable: conf.high <dbl>
glance(fit)
#> # A tibble: 1 × 15
#>   classes equations logLik   AIC   BIC   ICL    df  nobs n_units     entropy
#>     <int>     <int>  <dbl> <dbl> <dbl> <dbl> <int> <int>   <int>       <dbl>
#> 1       2         2 -1724. 3480. 3533. 3533.    16   600     200 0.000000284
#> # ℹ 5 more variables: relative_entropy <dbl>, converged <lgl>, n_starts <int>,
#> #   starts_reached_best <int>, vcov_type <chr>
head(augment(fit))
#> # A tibble: 6 × 13
#>      id       z     x1     x2    y1    y2 .fitted_y1 .fitted_y2 .resid_y1
#>   <int>   <dbl>  <dbl>  <dbl> <dbl> <dbl>      <dbl>      <dbl>     <dbl>
#> 1     1  0.576   1.60  -0.167 -3.44 2.51       -1.10       1.96   -2.35  
#> 2     1  0.576  -1.19   0.136 -2.66 0.368      -2.68       1.79    0.0249
#> 3     1  0.576   0.242  0.718 -1.49 2.70       -1.87       1.47    0.381 
#> 4     2 -0.0969  0.207 -0.479 -3.58 2.29       -1.89       2.13   -1.69  
#> 5     2 -0.0969  0.324 -0.233 -2.89 1.28       -1.82       2.00   -1.07  
#> 6     2 -0.0969  0.480 -0.387 -1.58 0.993      -1.73       2.08    0.151 
#> # ℹ 4 more variables: .resid_y2 <dbl>, .prob_Class1 <dbl>, .prob_Class2 <dbl>,
#> #   .class <fct>
```
