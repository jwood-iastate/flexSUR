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
set.seed(3)
d <- data.frame(x = rnorm(80))
d$y1 <- d$x + rnorm(80)
d$y2 <- -d$x + rnorm(80)
fit <- lcsur(list(y1 = y1 ~ x, y2 = y2 ~ 1), d, classes = 1)
if (requireNamespace("sandwich", quietly = TRUE)) {
  sandwich::sandwich(fit)
}
#>                           Component1:y1:(Intercept) Component1:y1:x
#> Component1:y1:(Intercept)              0.0127313124    -0.001881607
#> Component1:y1:x                       -0.0018816066     0.029198688
#> Component1:y2:(Intercept)             -0.0009672007    -0.001238104
#> Component1:Sigma:y1:y1                 0.0014140168     0.001105520
#> Component1:Sigma:y1:y2                -0.0011906584     0.021771075
#> Component1:Sigma:y2:y2                -0.0012032574     0.002401114
#>                           Component1:y2:(Intercept) Component1:Sigma:y1:y1
#> Component1:y1:(Intercept)             -0.0009672007           0.0014140168
#> Component1:y1:x                       -0.0012381042           0.0011055202
#> Component1:y2:(Intercept)              0.0253761268           0.0004073488
#> Component1:Sigma:y1:y1                 0.0004073488           0.0243624668
#> Component1:Sigma:y1:y2                -0.0022183398           0.0003340967
#> Component1:Sigma:y2:y2                 0.0113053464          -0.0067582403
#>                           Component1:Sigma:y1:y2 Component1:Sigma:y2:y2
#> Component1:y1:(Intercept)          -0.0011906584           -0.001203257
#> Component1:y1:x                     0.0217710748            0.002401114
#> Component1:y2:(Intercept)          -0.0022183398            0.011305346
#> Component1:Sigma:y1:y1              0.0003340967           -0.006758240
#> Component1:Sigma:y1:y2              0.0353802360           -0.005557317
#> Component1:Sigma:y2:y2             -0.0055573171            0.087741298
```
