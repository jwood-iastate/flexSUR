# Marginal effects on the mixture means

Average (or row-level) derivatives of the mixture mean of each equation
with respect to numeric variables, including the effect through the
class probabilities when a variable also enters the membership model.

## Usage

``` r
marginal_effects(
  object,
  variables = NULL,
  newdata = NULL,
  conditioning = c("prior", "posterior"),
  random = c("marginal", "conditional"),
  average = TRUE,
  eps = 1e-04
)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- variables:

  the names of numeric variables (default: all numeric variables of the
  equations and membership formulas, except the time variables of
  [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md)
  terms, whose effects change in steps between periods: see
  [`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
  for those).

- newdata:

  the data at which to compute the effects (default: the data of the
  fit).

- conditioning:

  `"prior"` (default) or `"posterior"` class probabilities.

- random:

  `"marginal"` (default) or `"conditional"`; see Details. Ignored
  without random parameters.

- average:

  logical; average the effects over the rows (default), or return the
  effect of every row.

- eps:

  the relative step of the central differences.

## Value

With `average = TRUE`, a data frame with one row per variable and
equation: `variable`, `equation`, `estimate`, `std.error`, `statistic`
and `p.value`. With `average = FALSE`, a list with one n x M matrix of
row effects per variable.

## Details

The derivative of sum_k pi_ik mu_ik with respect to a variable is
computed by central differences: the variable is moved by `-h / 2` and
`+h / 2` in every row (h = `eps` times its SD, at least `eps`), and the
designs, the membership probabilities and the means are rebuilt, so
transformations and interactions in the formulas are respected. With
`conditioning = "prior"` (default) the class probabilities follow the
membership model and so respond to its variables. With `"posterior"` the
posterior class probabilities of the data are held fixed, which gives
the effects within the classes weighted by where the units belong; the
same holds for the posterior random parameters with
`random = "conditional"`. Standard errors of the average effects use the
delta method with the covariance of the fit.

## See also

[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
marginal_effects(fit)
#>       variable    equation   estimate   std.error statistic      p.value
#> 1       worker   log_miles 0.20921680 0.050747229  4.122724 3.744187e-05
#> 2       worker log_minutes 0.11363938 0.036986341  3.072469 2.122959e-03
#> 3       driver   log_miles 0.19984239 0.059897081  3.336429 8.486196e-04
#> 4       driver log_minutes 0.00000000 0.000000000        NA           NA
#> 5        rural   log_miles 0.21565009 0.045219161  4.768998 1.851444e-06
#> 6        rural log_minutes 0.00000000 0.000000000        NA           NA
#> 7         rail   log_miles 0.00000000 0.000000000        NA           NA
#> 8         rail log_minutes 0.12246174 0.025367422  4.827520 1.382437e-06
#> 9  hh_vehicles   log_miles 0.15180039 0.021184622  7.165594 7.745012e-13
#> 10 hh_vehicles log_minutes 0.05162721 0.008705442  5.930452 3.021011e-09
```
