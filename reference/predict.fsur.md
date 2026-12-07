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
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
head(predict(fit))
#>      log_miles log_minutes
#> [1,]  2.907920    4.237930
#> [2,]  2.907920    4.237930
#> [3,]  2.741294    4.190233
#> [4,]  2.505503    4.054944
#> [5,]  2.697153    3.999994
#> [6,]  3.122949    4.114896
head(predict(fit, conditioning = "posterior"))
#>      log_miles log_minutes
#> [1,]  3.264387    4.339969
#> [2,]  3.264387    4.339969
#> [3,]  3.215050    4.325846
#> [4,]  3.050407    4.248521
#> [5,]  2.385764    3.874362
#> [6,]  3.531994    4.246729
nd <- nhts_travel[1:4, ]
predict(fit, nd, type = "membership")
#>        Class 1   Class 2
#> [1,] 0.7280518 0.2719482
#> [2,] 0.7280518 0.2719482
#> [3,] 0.6119293 0.3880707
#> [4,] 0.6119293 0.3880707
predict(fit, nd, se.fit = TRUE)
#> $fit
#>      log_miles log_minutes
#> [1,]  2.907920    4.237930
#> [2,]  2.907920    4.237930
#> [3,]  2.741294    4.190233
#> [4,]  2.505503    4.054944
#> 
#> $se.fit
#>       log_miles log_minutes
#> [1,] 0.03340888  0.02846517
#> [2,] 0.03340888  0.02846517
#> [3,] 0.04404702  0.03477280
#> [4,] 0.05788291  0.04397193
#> 
predict(fit, nd, type = "variance", diag_only = TRUE)
#>      log_miles log_minutes
#> [1,]  1.628332   0.7750443
#> [2,]  1.628332   0.7750443
#> [3,]  1.806408   0.8562304
#> [4,]  1.964295   0.8977985
```
