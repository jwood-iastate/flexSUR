# Test of correlation between the equations

The likelihood ratio test of diagonal against unrestricted error
covariance matrices: whether the equations are seemingly unrelated (the
errors correlated within classes) or separate regressions.

## Usage

``` r
sur_test(object)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  with unrestricted or equal covariance matrices, fitted with
  `keep_data = TRUE`.

## Value

An object of class `"htest"`, with the restricted fit as element `fit0`.

## Details

The model is refitted with `covariance = "diagonal"` (or
`"diagonal_equal"` for a model with `covariance = "equal"`), starting
from its estimates without the covariances and with the starts of the
original fit. With one class it tests a SUR system (Zellner 1962)
against separate regressions of the equations.

## References

Zellner A (1962). “An efficient method of estimating seemingly unrelated
regressions and tests for aggregation bias.” *Journal of the American
Statistical Association*, **57**(298), 348–368.
[doi:10.1080/01621459.1962.10480664](https://doi.org/10.1080/01621459.1962.10480664)
.

## See also

[`anova.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/anova.fsur.md)

## Examples

``` r
fit <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
             nhts_travel, classes = 1, group_var = "household")
sur_test(fit)
#> 
#>  Likelihood ratio test of diagonal error covariance matrices (diagonal
#>  vs unrestricted)
#> 
#> data:  fit
#> LR = 2160.3, df = 1, p-value < 2.2e-16
#> sample estimates:
#> logLik_unrestricted     logLik_diagonal 
#>           -6543.033           -7623.165 
#> 
```
