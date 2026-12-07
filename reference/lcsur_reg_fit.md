# Fit and predict wrappers of the parsnip engine

Internal functions called by parsnip; use
[`lcsur_reg()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_reg.md)
or
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
instead.

## Usage

``` r
lcsur_reg_fit(
  formula,
  data,
  classes = NULL,
  weights = NULL,
  ...,
  equations = NULL,
  predict_args = NULL
)

lcsur_reg_predict(
  object,
  new_data,
  ...,
  format = c("numeric", "interval", "raw")
)
```

## Arguments

- formula, data, classes, weights, ...:

  passed to
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- equations:

  a named list of equation formulas, used instead of `formula`.

- predict_args:

  a list of arguments of
  [`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md).

- object:

  a fitted model.

- new_data:

  data to predict.

- format:

  `"numeric"`, `"interval"` or `"raw"`.

## Value

`lcsur_reg_fit()`: the fitted model. `lcsur_reg_predict()`: its
predictions.
