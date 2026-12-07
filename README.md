
<!-- README.md is generated from README.Rmd. Please edit that file -->

# flexSUR

<!-- badges: start -->

[![R-CMD-check](https://github.com/jwood-iastate/flexSUR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jwood-iastate/flexSUR/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

flexSUR estimates latent class (finite mixture) seemingly unrelated
regression models: several continuous outcomes, each with its own
regression equation and regressors, whose errors are correlated within
each latent class. Specifically:

- **Equations** can differ by outcome and by class, with coefficients
  shared across classes and linear restrictions.
- **Error covariances** can be unrestricted, equal across classes,
  diagonal, or any of the eigen-decomposition families (as `"VEV"`); the
  errors can be normal, contaminated normal or multivariate t within
  each class, with per-row outlier probabilities.
- **Class membership** follows a multinomial logit on concomitant
  variables, which can differ by class; cluster-weighted covariates can
  also inform it through their own distribution in each class.
- **Random parameters**: coefficients can also vary randomly across
  units within classes. Normal ones are integrated out exactly;
  lognormal, triangular, uniform and gamma ones use maximum simulated
  likelihood with Halton draws.
- **Panels, weights and missing responses**: units with several rows (a
  unit’s rows share its class), frequency or sampling weights, and
  responses missing at random within a row.
- **Inference**: observed-information, robust, cluster-robust and
  bootstrap standard errors; likelihood ratio tests (including boundary
  cases); a parametric bootstrap test for the number of classes.
- **Prediction**: predictions with prior or posterior class
  probabilities and marginal or conditional random parameters,
  unit-level coefficients, residual diagnostics, simulation and marginal
  effects.
- **Tidy output**: `tidy()`, `glance()` and `augment()` methods, and a
  parsnip model (`lcsur_reg()`) for tidymodels.

Estimation is by maximum likelihood with an ECM algorithm from many
starts, followed by direct maximization. The model extends the seemingly
unrelated clusterwise linear regression of Galimberti and Soffritti
(2020, <https://doi.org/10.1007/s11634-019-00369-4>).

## Installation

You can install the development version of flexSUR from
[GitHub](https://github.com/jwood-iastate/flexSUR) with:

``` r
# install.packages("pak")
pak::pak("jwood-iastate/flexSUR")
```

The documentation is at <https://jwood-iastate.github.io/flexSUR/>.

## Example

`lcsur_example` is a simulated panel of 200 units observed three times,
with two outcomes, from a two-class model whose class membership depends
on `z`.

``` r
library(flexSUR)
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), data = lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 5, seed = 1)
fit
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(y1 = y1 ~ x1, y2 = y2 ~ x2), data = lcsur_example, 
#>       classes = 2, membership = ~z, group_var = "id", n_starts = 5, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 200 units (600 rows)
#> Log-likelihood: -1723.997 (df = 16)   AIC: 3479.995   BIC: 3532.768
#> 
#> Class 1 (share 0.56)
#>   Equation y1:
#> (Intercept)          x1 
#>     -2.0069      0.5671 
#>   Equation y2:
#> (Intercept)          x2 
#>      1.8691     -0.5504 
#>   Error covariance:
#>        y1     y2
#> y1 1.2633 0.2949
#> y2 0.2949 1.0015
#> 
#> Class 2 (share 0.44)
#>   Equation y1:
#> (Intercept)          x1 
#>      2.0604     -1.0518 
#>   Equation y2:
#> (Intercept)          x2 
#>     -1.9908      0.9853 
#>   Error covariance:
#>         y1      y2
#> y1  0.6265 -0.1929
#> y2 -0.1929  0.6368
#> 
#> Standard errors: hessian
```

``` r
head(class_probs(fit, conditioning = "posterior"))
#>        Class 1      Class 2
#> 1 1.000000e+00 2.512699e-27
#> 2 1.000000e+00 2.746458e-27
#> 3 1.829669e-48 1.000000e+00
#> 4 2.776939e-35 1.000000e+00
#> 5 1.000000e+00 7.743163e-40
#> 6 8.881684e-23 1.000000e+00
head(predict(fit, newdata = lcsur_example[1:3, ]))
#>              y1        y2
#> [1,] -0.5932954 0.5502168
#> [2,] -0.6276106 0.5429244
#> [3,] -0.6099993 0.5288718
```

Two real datasets come with the package: `nhts_travel` (daily distance
and travel time of adults within households, 2025 National Household
Travel Survey) and `ce_budget` (budget shares over up to four quarterly
interviews, 2025 Consumer Expenditure Survey). Their help pages show
example fits.

## Learning more

The vignettes cover getting started, specifying models, random
parameters within classes, choosing the number of classes, inference and
prediction, numerical reliability, and the relation to other software:

``` r
browseVignettes("flexSUR")
```
