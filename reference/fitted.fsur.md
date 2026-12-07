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
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 2, seed = 1)
head(fitted(fit))
#>              y1        y2
#> [1,] -0.5932954 0.5502168
#> [2,] -0.6276106 0.5429244
#> [3,] -0.6099993 0.5288718
#> [4,] -0.2238334 0.0817521
#> [5,] -0.2420378 0.1149346
#> [6,] -0.2663069 0.0940860
head(residuals(fit))
#>              y1         y2
#> [1,] -2.8512909  1.9587865
#> [2,] -2.0293014 -0.1746618
#> [3,] -0.8782653  2.1710484
#> [4,] -3.3569545  2.2055424
#> [5,] -2.6520291  1.1646715
#> [6,] -1.3176920  0.8992076
head(residuals(fit, type = "quantile"))
#>              y1          y2
#> [1,] -2.2529131  0.87096983
#> [2,] -0.4276636 -0.27288153
#> [3,] -0.2123297  1.45779663
#> [4,] -1.7908985  0.69719933
#> [5,] -1.3146475  0.19508299
#> [6,] -0.5061996  0.05731701
summary(residuals(fit, type = "mahalanobis"))
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#>  0.001346  0.655738  1.443302  2.000000  2.763295 12.805759 
```
