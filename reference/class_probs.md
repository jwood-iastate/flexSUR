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
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
head(class_probs(fit))
#>     Class 1   Class 2
#> 1 0.7280518 0.2719482
#> 2 0.6119293 0.3880707
#> 3 0.7280518 0.2719482
#> 4 0.7280518 0.2719482
#> 5 0.7280518 0.2719482
#> 6 0.6119293 0.3880707
head(class_probs(fit, conditioning = "posterior"))
#>     Class 1     Class 2
#> 1 0.9764747 0.023525259
#> 2 0.9420919 0.057908120
#> 3 0.5393782 0.460621820
#> 4 0.9969300 0.003069967
#> 5 0.9221355 0.077864470
#> 6 0.8515757 0.148424274
```
