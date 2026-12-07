# LC-SUR model specification for tidymodels

`lcsur_reg()` defines a latent class SUR model for the parsnip package,
so it can be used in workflows, resampling and tuning. The number of
classes is the main argument; every other argument of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
is an engine argument, set with
[`parsnip::set_engine()`](https://parsnip.tidymodels.org/reference/set_engine.html),
for example `set_engine("flexSUR", membership = ~ z, group_var = "id")`.

## Usage

``` r
lcsur_reg(mode = "regression", classes = NULL, engine = "flexSUR")

# S3 method for class 'lcsur_reg'
update(object, parameters = NULL, classes = NULL, fresh = FALSE, ...)
```

## Arguments

- mode:

  the model mode; only `"regression"`.

- classes:

  the number of classes (`NULL`: the default of
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)).

- engine:

  the fitting engine; only `"flexSUR"`.

- object:

  a `lcsur_reg()` specification.

- parameters:

  a one-row tibble or named list of main arguments to update.

- fresh:

  logical; replace the arguments (`TRUE`) or modify them?

- ...:

  engine arguments to update.

## Value

A `lcsur_reg` model specification.

## Outcomes and equations

Several outcomes are given as `cbind(y1, y2) ~ x1 + x2`: one equation
per outcome (named by it), all with the same right-hand side. In `y ~ .`
the dot leaves out the outcomes and the columns named in `group_var`,
`cluster`, `weights` and the membership formula. Equation-specific
regressors are given by the engine argument `equations` (a named list of
formulas, as the `formula` of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)),
which then replaces the model formula; the model formula still names the
outcomes and the columns the model receives. In a workflow the model
receives only the columns that the preprocessor declares as outcomes or
predictors, so panel identifiers and membership covariates must be
predictors: use
`workflows::add_variables(outcomes = c(y1, y2), predictors = ...)`, with
the model formula given by
`workflows::add_model(spec, formula = cbind(y1, y2) ~ x1 + x2)` or left
out (all predictors but the columns with a role of their own then enter
every equation).
[`workflows::add_formula()`](https://workflows.tidymodels.org/reference/add_formula.html)
does not take several outcomes.

## Predictions

`type = "numeric"` gives the mixture means with the prior class
probabilities (one column `.pred_<outcome>` per outcome; `.pred` with
one), and `"conf_int"` and `"pred_int"` the intervals of
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)
(`.pred_lower_<outcome>`, `.pred_upper_<outcome>`). The engine argument
`predict_args` (a list) holds further arguments of
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md);
`type = "raw"` passes `opts` to it. Predictions that use the outcomes
(posterior class probabilities, conditional random parameters) need them
in `new_data`, which a workflow removes, so use the model itself:
`predict(hardhat::extract_fit_engine(wf), newdata = ...)`. The
resampling functions of tune compute metrics for one outcome; with
several, compute the metrics of each outcome from the predictions.

## Case weights

Case weights are passed to the `weights` of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
as frequency weights (for sampling weights set the engine argument
`weight_type = "sampling"`). With `group_var` they must be constant
within units.

## Tuning

`classes` can be tuned with an explicit grid (as
`tibble::tibble(classes = 1:3)`); its dials parameter is
`dials::num_comp()`, whose range must be set.

## Loading

Requires the parsnip package. The engine is registered when flexSUR is
loaded (or parsnip after it); load flexSUR before using a saved model or
workflow.

## References

Wood J, Basulto-Elias G (2026). *flexCountReg: Estimation of a Variety
of Count Regression Models*. R package version 1.0.0,
<https://github.com/jwood-iastate/flexCountReg>.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
# \donttest{
if (requireNamespace("parsnip", quietly = TRUE)) {
  spec <- lcsur_reg(classes = 2) |>
    parsnip::set_engine("flexSUR", group_var = "household",
                        n_starts = 2, seed = 1)
  pf <- parsnip::fit(
    spec, cbind(log_miles, log_minutes) ~ worker + driver + household,
    data = nhts_travel
  )
  predict(pf, new_data = nhts_travel[1:3, ])
}
#> # A tibble: 3 × 2
#>   .pred_log_miles .pred_log_minutes
#>             <dbl>             <dbl>
#> 1            2.92              4.12
#> 2            2.92              4.12
#> 3            2.92              4.12
# }
```
