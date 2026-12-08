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
`"hetvar"`, `"tail"`, `"cw"`, `"ar"` or `"skew"`), class (the class
label; `"Common"` for covariance parameters shared by all classes and
`"Shared"` for shared coefficients or scales) and equation. The scales
of random parameters and the tail parameters of heavy-tailed classes
have no test statistic (their null values are on the boundary of the
parameter space).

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
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
tidy(fit, conf.int = TRUE)
#> # A tibble: 22 × 10
#>    term      block class equation estimate std.error statistic  p.value conf.low
#>    <chr>     <chr> <chr> <chr>       <dbl>     <dbl>     <dbl>    <dbl>    <dbl>
#>  1 Componen… regr… Clas… log_mil…   3.09      0.0748    41.4   0          2.95  
#>  2 Componen… regr… Clas… log_mil…   0.152     0.0549     2.77  5.59e- 3   0.0445
#>  3 Componen… regr… Clas… log_mil…   0.0521    0.0603     0.865 3.87e- 1  -0.0660
#>  4 Componen… regr… Clas… log_mil…   0.239     0.0258     9.26  2.04e-20   0.188 
#>  5 Componen… regr… Clas… log_min…   4.18      0.0365   115.    0          4.11  
#>  6 Componen… regr… Clas… log_min…   0.0672    0.0413     1.63  1.04e- 1  -0.0138
#>  7 Componen… regr… Clas… log_min…   0.101     0.0203     4.99  6.09e- 7   0.0616
#>  8 Componen… regr… Clas… log_mil…   0.885     0.154      5.75  8.78e- 9   0.584 
#>  9 Componen… regr… Clas… log_mil…   0.368     0.121      3.05  2.30e- 3   0.131 
#> 10 Componen… regr… Clas… log_mil…   0.610     0.149      4.09  4.33e- 5   0.318 
#> # ℹ 12 more rows
#> # ℹ 1 more variable: conf.high <dbl>
glance(fit)
#> # A tibble: 1 × 15
#>   classes equations logLik    AIC    BIC    ICL    df  nobs n_units entropy
#>     <int>     <int>  <dbl>  <dbl>  <dbl>  <dbl> <int> <int>   <int>   <dbl>
#> 1       2         2 -5710. 11464. 11581. 12245.    22  2547    1500    332.
#> # ℹ 5 more variables: relative_entropy <dbl>, converged <lgl>, n_starts <int>,
#> #   starts_reached_best <int>, vcov_type <chr>
head(augment(fit))
#> # A tibble: 6 × 27
#>   household person log_miles log_minutes trips   age female worker driver
#>       <int>  <int>     <dbl>       <dbl> <int> <int>  <int>  <int>  <int>
#> 1         1      1      2.48        4.13     6    78      0      1      1
#> 2         1      2      3.68        4.66     3    77      1      1      1
#> 3         2      1      2.21        3.40     3    24      1      1      1
#> 4         2      2      3.65        5.11     3    26      0      0      1
#> 5         3      1      1.57        3.53     4    85      0      0      1
#> 6         4      1      4.38        4.98     4    42      1      1      1
#> # ℹ 18 more variables: college <int>, weekend <int>, hh_size <int>,
#> #   hh_vehicles <int>, hh_drivers <int>, income <dbl>, rural <int>, rail <int>,
#> #   region <fct>, weight <dbl>, hh_weight <dbl>, .fitted_log_miles <dbl>,
#> #   .fitted_log_minutes <dbl>, .resid_log_miles <dbl>,
#> #   .resid_log_minutes <dbl>, .prob_Class1 <dbl>, .prob_Class2 <dbl>,
#> #   .class <fct>
```
