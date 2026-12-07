# Class (component) membership probabilities

The prior probabilities of the membership model, or the posterior
probabilities given the responses, of each unit.

## Usage

``` r
class_probs(
  object,
  newdata = NULL,
  conditioning = c("prior", "posterior"),
  history = NULL
)

component_probs(
  object,
  newdata = NULL,
  conditioning = c("prior", "posterior"),
  history = NULL
)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- newdata:

  a data frame, or `NULL` (default) for the data of the fit (which needs
  `keep_data = TRUE`).

- conditioning:

  `"prior"` (default) or `"posterior"` class probabilities.

- history:

  a data frame of rows of the same units with their responses, used for
  posterior conditioning (models with `group_var`).

## Value

A matrix with one row per unit (named by the unit identifiers with
`group_var`) and one column per class.

## Details

Prior probabilities use only the membership covariates (and, with
`cw_formula`, the densities of the cluster-weighted covariates of the
unit's rows). Posterior probabilities also use the responses of the
unit: those in `newdata`, or in `history` (rows of the same units,
matched by `group_var`).

## See also

[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 2, seed = 1)
head(class_probs(fit))
#>     Class 1   Class 2
#> 1 0.6572794 0.3427206
#> 2 0.5536949 0.4463051
#> 3 0.6628427 0.3371573
#> 4 0.6159383 0.3840617
#> 5 0.5560742 0.4439258
#> 6 0.6141240 0.3858760
head(class_probs(fit, conditioning = "posterior"))
#>        Class 1      Class 2
#> 1 1.000000e+00 2.512699e-27
#> 2 1.000000e+00 2.746458e-27
#> 3 1.829669e-48 1.000000e+00
#> 4 2.776939e-35 1.000000e+00
#> 5 1.000000e+00 7.743163e-40
#> 6 8.881684e-23 1.000000e+00
```
