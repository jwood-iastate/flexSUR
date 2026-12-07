# Fitted values and residuals of LC-SUR models

Fitted values are the mixture means of the rows used in the fit (see
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)).
Residuals:

- `"response"`: responses minus the mixture means (n x M);

- `"class"`: responses minus the class means (n x M x K);

- `"mahalanobis"`: for each row the posterior-weighted squared
  Mahalanobis distance sum_k tau_ik (y_i - mu_ik)' S_ik^-1 (y_i -
  mu_ik), where S_ik is the error covariance of class k plus the
  covariance of the row's random part (marginal); under the model each
  class's distance is chi-squared with M degrees of freedom (with
  missing responses, the distance of the observed ones, with as many
  degrees of freedom);

- `"quantile"`: for each equation, qnorm(F(y_im)) with F the marginal
  predictive distribution function of the equation (a mixture over
  classes with the prior probabilities, the random parameters integrated
  out: in closed form for normal terms, over the draws of the fit for
  the simulation engine). They are standard normal under the model (the
  responses are continuous, so no randomization is needed).

## Usage

``` r
# S3 method for class 'fsur'
fitted(
  object,
  conditioning = c("prior", "posterior"),
  random = c("marginal", "conditional"),
  ...
)

# S3 method for class 'fsur'
residuals(
  object,
  type = c("response", "class", "mahalanobis", "quantile"),
  conditioning = c("prior", "posterior"),
  random = c("marginal", "conditional"),
  ...
)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- conditioning:

  `"prior"` (default) or `"posterior"` class probabilities.

- random:

  `"marginal"` (default) or `"conditional"`; see Details. Ignored
  without random parameters.

- ...:

  not used.

- type:

  the type of residuals.

## Value

[`fitted()`](https://rdrr.io/r/stats/fitted.values.html): an n x M
matrix. [`residuals()`](https://rdrr.io/r/stats/residuals.html): an n x
M matrix, an n x M x K array (`"class"`) or a vector (`"mahalanobis"`);
missing responses (`missing = "mar"`) have `NA` residuals.

## References

Galimberti G, Soffritti G (2020). “Seemingly unrelated clusterwise
linear regression.” *Advances in Data Analysis and Classification*,
**14**(2), 235–260.
[doi:10.1007/s11634-019-00369-4](https://doi.org/10.1007/s11634-019-00369-4)
.

## See also

[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
head(fitted(fit))
#>      log_miles log_minutes
#> [1,]  2.907920    4.237930
#> [2,]  2.907920    4.237930
#> [3,]  2.741294    4.190233
#> [4,]  2.505503    4.054944
#> [5,]  2.697153    3.999994
#> [6,]  3.122949    4.114896
head(residuals(fit))
#>       log_miles log_minutes
#> [1,] -0.4305415  -0.1107957
#> [2,]  0.7754444   0.4255091
#> [3,] -0.5275397  -0.7890357
#> [4,]  1.1404690   1.0510013
#> [5,] -1.1264558  -0.4736332
#> [6,]  1.2618243   0.8618378
head(residuals(fit, type = "quantile"))
#>       log_miles log_minutes
#> [1,] -0.4316328  -0.1664483
#> [2,]  0.5865333   0.4796434
#> [3,] -0.4721553  -0.8970749
#> [4,]  0.8059045   1.1618353
#> [5,] -0.9019727  -0.5915094
#> [6,]  1.0168843   1.0037815
summary(residuals(fit, type = "mahalanobis"))
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> 7.218e-04 6.235e-01 1.440e+00 2.000e+00 2.653e+00 2.746e+01 
```
