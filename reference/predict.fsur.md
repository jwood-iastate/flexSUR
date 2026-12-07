# Predictions from LC-SUR models

Mixture means, class-conditional means, predictive covariances, class
probabilities and predictive densities of the equations, for the data of
the fit or new data.

## Usage

``` r
# S3 method for class 'fsur'
predict(
  object,
  newdata = NULL,
  type = c("response", "class", "variance", "membership", "density", "impute", "outlier"),
  conditioning = c("prior", "posterior"),
  random = c("marginal", "conditional"),
  history = NULL,
  interval = c("none", "confidence", "prediction"),
  level = 0.95,
  se.fit = FALSE,
  diag_only = FALSE,
  nsim = 1000L,
  seed = NULL,
  ...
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

- type:

  `"response"` (mixture means), `"class"` (class means), `"variance"`
  (predictive covariances), `"membership"` (class probabilities),
  `"density"` (log predictive densities) or `"impute"` (models fitted
  with `missing = "mar"`: the responses with each missing one replaced
  by its conditional mean given the observed responses of the unit,
  averaged over the posterior class probabilities; the random parameters
  at their posterior means) or `"outlier"` (models fitted with
  `family = "cn"`: the posterior probability that each row is
  contaminated, which needs the responses).

- conditioning:

  `"prior"` (default) or `"posterior"` class probabilities.

- random:

  `"marginal"` (default) or `"conditional"`; see Details. Ignored
  without random parameters.

- history:

  a data frame of rows of the same units with their responses, used for
  posterior conditioning (models with `group_var`).

- interval:

  `"none"` (default), `"confidence"` or `"prediction"`
  (`type = "response"` only).

- level:

  the confidence or prediction level.

- se.fit:

  logical; also return delta-method standard errors (`type = "response"`
  only).

- diag_only:

  logical; for `type = "variance"`, return only the variances (an n x M
  matrix).

- nsim:

  the number of simulations of prediction intervals.

- seed:

  the seed of prediction intervals (`NULL`: drawn from the current
  stream, which is left unchanged); recorded in the attribute `"seed"`.

- ...:

  not used.

## Value

One row per row of `newdata` (`NA` for rows with missing values), or per
row used in the fit when `newdata` is `NULL`:

- `"response"`: an n x M matrix; with `se.fit = TRUE` a list with `fit`
  and `se.fit`; with an interval, a list (one element per equation) of
  data frames with columns `fit`, `lwr` and `upr`;

- `"class"`: an n x M x K array;

- `"variance"`: a list of n M x M matrices, or an n x M matrix with
  `diag_only = TRUE`;

- `"membership"`: an n x K matrix;

- `"density"`: a vector of length n;

- `"impute"`: an n x M matrix;

- `"outlier"`: a vector of length n.

## Details

The mixture mean of row i is sum_k pi_ik mu_ik, with mu_ik the mean of
the equations in class k. With `conditioning = "prior"` the class
weights are the membership-model probabilities pi_ik, which use only the
covariates; with `"posterior"` they are the posterior probabilities
tau_ik of the row's unit, which also use its responses. Posterior
predictions are a retrospective summary of where each unit most likely
belongs (as in flexCountReg's `predict.countreg_mix()`), not forecasts
for units whose responses are unknown. They need the responses in
`newdata`, or `history`: rows of the same units with their responses
(matched by `group_var`), so that the responses of earlier periods
condition the predictions of new rows. Units of `newdata` without rows
in `history` keep their prior probabilities.

With random parameters, `random = "marginal"` (default) integrates them
out: the class means use the means of the coefficient distributions (the
location for normal, triangular and uniform terms and the mean for gamma
terms, exp(location + scale^2 / 2) for lognormal ones) and
`type = "variance"` adds their covariance (closed forms for every
distribution). `random = "conditional"` uses each unit's posterior mean
of its coefficients in each class, and their posterior covariance (see
[`unit_coefs()`](https://jwood-iastate.github.io/flexSUR/reference/unit_coefs.md));
this needs the unit's responses, as posterior conditioning does. Unlike
flexCountReg, whose history conditioning updates only the class
probabilities, the random parameters are updated too. With the
simulation engine the posterior moments are draw-weighted averages over
the draws of the fit.

`type = "density"` gives the log predictive density of each row: the
mixture over classes of the row's density with its random parameters
integrated out (by the fit's engine), with the prior (or posterior)
class probabilities.

Standard errors (`se.fit = TRUE`) and confidence intervals of the
mixture means use the delta method with the covariance of the fit
(numerical derivatives); they include the uncertainty of posterior class
probabilities. Prediction intervals simulate `nsim` draws from the
predictive distribution of each row (class, random parameters and
errors) at the estimates; with `random = "conditional"` the random
parameters are drawn from a normal distribution with their posterior
mean and covariance (exact for the analytic engine).

## References

Galimberti G, Soffritti G (2020). “Seemingly unrelated clusterwise
linear regression.” *Advances in Data Analysis and Classification*,
**14**(2), 235–260.
[doi:10.1007/s11634-019-00369-4](https://doi.org/10.1007/s11634-019-00369-4)
.

Wood J, Basulto-Elias G (2026). *flexCountReg: Estimation of a Variety
of Count Regression Models*. R package version 1.0.0,
<https://github.com/jwood-iastate/flexCountReg>.

## See also

[`class_probs()`](https://jwood-iastate.github.io/flexSUR/reference/class_probs.md),
[`unit_coefs()`](https://jwood-iastate.github.io/flexSUR/reference/unit_coefs.md),
[`residuals.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fitted.fsur.md),
[`simulate.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/simulate.fsur.md),
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)

## Examples

``` r
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 2, seed = 1)
head(predict(fit))
#>              y1        y2
#> [1,] -0.5932954 0.5502168
#> [2,] -0.6276106 0.5429244
#> [3,] -0.6099993 0.5288718
#> [4,] -0.2238334 0.0817521
#> [5,] -0.2420378 0.1149346
#> [6,] -0.2663069 0.0940860
head(predict(fit, conditioning = "posterior"))
#>             y1       y2
#> [1,] -1.099191 1.960852
#> [2,] -2.681811 1.794400
#> [3,] -1.869575 1.473641
#> [4,] -1.889536 2.132603
#> [5,] -1.823098 1.997269
#> [6,] -1.734526 2.082299
nd <- lcsur_example[1:4, ]
predict(fit, nd, type = "membership")
#>        Class 1   Class 2
#> [1,] 0.6572794 0.3427206
#> [2,] 0.6572794 0.3427206
#> [3,] 0.6572794 0.3427206
#> [4,] 0.5536949 0.4463051
predict(fit, nd, se.fit = TRUE)
#> $fit
#>              y1        y2
#> [1,] -0.5932954 0.5502168
#> [2,] -0.6276106 0.5429244
#> [3,] -0.6099993 0.5288718
#> [4,] -0.2238334 0.0817521
#> 
#> $se.fit
#>              y1        y2
#> [1,] 0.09774886 0.1738080
#> [2,] 0.25551208 0.1553265
#> [3,] 0.15733812 0.1236844
#> [4,] 0.14361050 0.1744132
#> 
predict(fit, nd, type = "variance", diag_only = TRUE)
#>            y1       y2
#> [1,] 1.535907 4.692819
#> [2,] 9.137817 3.880234
#> [3,] 4.087771 2.588381
#> [4,] 4.421292 6.056803
```
