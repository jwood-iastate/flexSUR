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
  equations and membership formulas).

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
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 2, seed = 1)
marginal_effects(fit)
#>   variable equation   estimate  std.error statistic      p.value
#> 1       x1       y1 -0.1451927 0.06617704 -2.194004 2.823512e-02
#> 2       x1       y2  0.0000000 0.00000000        NA           NA
#> 3       x2       y1  0.0000000 0.00000000        NA           NA
#> 4       x2       y2  0.1252796 0.06389488  1.960715 4.991229e-02
#> 5        z       y1 -0.5823892 0.12079758 -4.821199 1.426976e-06
#> 6        z       y2  0.5767054 0.12024628  4.796036 1.618366e-06
```
