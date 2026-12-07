# Unit scores and bread for the sandwich package

`estfun()` and `bread()` methods so that
[`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html)
and
[`sandwich::vcovCL()`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html)
work with fitted
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
models. Both are on the natural scale of
[`coef()`](https://rdrr.io/r/stats/coef.html): the unit scores of the
internal log-Cholesky parameters are transformed by the inverse Jacobian
of the natural parameters, so the sandwich matches the delta-method
`vcov(type = "robust")`.

## Usage

``` r
# S3 method for class 'fsur'
estfun(x, ...)

# S3 method for class 'fsur'
bread(x, ...)
```

## Arguments

- x:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- ...:

  not used.

## Value

`estfun()`: a matrix of unit scores (units by parameters). `bread()`:
the bread matrix, `n` times the inverse observed information.

## See also

[`vcov.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fsur-methods.md)

## Examples

``` r
fit <- lcsur(list(w_food ~ log_exp, w_housing ~ log_exp), ce_budget,
             classes = 1)
if (requireNamespace("sandwich", quietly = TRUE)) {
  sandwich::sandwich(fit)
}
#>                                      Component1:w_food:(Intercept)
#> Component1:w_food:(Intercept)                         1.314495e-03
#> Component1:w_food:log_exp                            -1.323873e-04
#> Component1:w_housing:(Intercept)                     -3.053598e-04
#> Component1:w_housing:log_exp                          3.001411e-05
#> Component1:Sigma:w_food:w_food                        1.503009e-06
#> Component1:Sigma:w_food:w_housing                    -4.220755e-06
#> Component1:Sigma:w_housing:w_housing                 -1.503207e-06
#>                                      Component1:w_food:log_exp
#> Component1:w_food:(Intercept)                    -1.323873e-04
#> Component1:w_food:log_exp                         1.335642e-05
#> Component1:w_housing:(Intercept)                  3.001411e-05
#> Component1:w_housing:log_exp                     -2.958340e-06
#> Component1:Sigma:w_food:w_food                   -1.234023e-07
#> Component1:Sigma:w_food:w_housing                 4.174827e-07
#> Component1:Sigma:w_housing:w_housing              1.464577e-07
#>                                      Component1:w_housing:(Intercept)
#> Component1:w_food:(Intercept)                           -3.053598e-04
#> Component1:w_food:log_exp                                3.001411e-05
#> Component1:w_housing:(Intercept)                         2.806234e-03
#> Component1:w_housing:log_exp                            -2.874395e-04
#> Component1:Sigma:w_food:w_food                          -4.220755e-06
#> Component1:Sigma:w_food:w_housing                       -1.503207e-06
#> Component1:Sigma:w_housing:w_housing                    -8.355574e-06
#>                                      Component1:w_housing:log_exp
#> Component1:w_food:(Intercept)                        3.001411e-05
#> Component1:w_food:log_exp                           -2.958340e-06
#> Component1:w_housing:(Intercept)                    -2.874395e-04
#> Component1:w_housing:log_exp                         2.953128e-05
#> Component1:Sigma:w_food:w_food                       4.174827e-07
#> Component1:Sigma:w_food:w_housing                    1.464577e-07
#> Component1:Sigma:w_housing:w_housing                 9.252998e-07
#>                                      Component1:Sigma:w_food:w_food
#> Component1:w_food:(Intercept)                          1.503009e-06
#> Component1:w_food:log_exp                             -1.234023e-07
#> Component1:w_housing:(Intercept)                      -4.220755e-06
#> Component1:w_housing:log_exp                           4.174827e-07
#> Component1:Sigma:w_food:w_food                         1.410848e-07
#> Component1:Sigma:w_food:w_housing                     -6.890702e-08
#> Component1:Sigma:w_housing:w_housing                   6.003990e-08
#>                                      Component1:Sigma:w_food:w_housing
#> Component1:w_food:(Intercept)                            -4.220755e-06
#> Component1:w_food:log_exp                                 4.174827e-07
#> Component1:w_housing:(Intercept)                         -1.503207e-06
#> Component1:w_housing:log_exp                              1.464577e-07
#> Component1:Sigma:w_food:w_food                           -6.890702e-08
#> Component1:Sigma:w_food:w_housing                         1.168398e-07
#> Component1:Sigma:w_housing:w_housing                     -8.214821e-08
#>                                      Component1:Sigma:w_housing:w_housing
#> Component1:w_food:(Intercept)                               -1.503207e-06
#> Component1:w_food:log_exp                                    1.464577e-07
#> Component1:w_housing:(Intercept)                            -8.355574e-06
#> Component1:w_housing:log_exp                                 9.252998e-07
#> Component1:Sigma:w_food:w_food                               6.003990e-08
#> Component1:Sigma:w_food:w_housing                           -8.214821e-08
#> Component1:Sigma:w_housing:w_housing                         4.902211e-07
```
