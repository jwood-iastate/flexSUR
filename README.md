
<!-- README.md is generated from README.Rmd. Please edit that file -->

# flexSUR

<!-- badges: start -->

[![codecov](https://codecov.io/gh/jwood-iastate/flexSUR/graph/badge.svg?token=ydtGjXBt3W)](https://codecov.io/gh/jwood-iastate/flexSUR)
[![R-CMD-check](https://github.com/jwood-iastate/flexSUR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jwood-iastate/flexSUR/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/jwood-iastate/flexSUR/graph/badge.svg)](https://app.codecov.io/gh/jwood-iastate/flexSUR)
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

The package contains C++ code, so installing it from source needs a
compiler toolchain:

- **Windows**: [Rtools](https://cran.r-project.org/bin/windows/Rtools/),
  the version that matches your version of R.
- **macOS**: the Xcode Command Line Tools, installed with
  `xcode-select --install` in a terminal.
- **Linux**: a C++ compiler, usually there already (on Debian and
  Ubuntu, the `r-base-dev` package provides it).

`pkgbuild::check_build_tools(debug = TRUE)` checks that R can find the
tools.

The documentation is at <https://jwood-iastate.github.io/flexSUR/>.

## Example

`nhts_travel` holds the daily distance and travel time (both logged) of
2,547 adults in 1,500 households of the 2025 National Household Travel
Survey. Each equation has its own regressors, the adults of a household
share a class, and class membership depends on the number of household
vehicles:

``` r
library(flexSUR)
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             data = nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 5, seed = 1)
fit
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(log_miles ~ worker + driver + rural, log_minutes ~ 
#>       worker + rail), data = nhts_travel, classes = 2, membership = ~hh_vehicles, 
#>       group_var = "household", n_starts = 5, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Log-likelihood: -5710.199 (df = 22)   AIC: 11464.4   BIC: 11581.29
#> 
#> Class 1 (share 0.716)
#>   Equation log_miles:
#> (Intercept)      worker      driver       rural 
#>      3.0939      0.1522      0.0521      0.2385 
#>   Equation log_minutes:
#> (Intercept)      worker        rail 
#>      4.1811      0.0672      0.1014 
#>   Error covariance:
#>             log_miles log_minutes
#> log_miles      0.9940      0.6841
#> log_minutes    0.6841      0.5671
#> 
#> Class 2 (share 0.284)
#>   Equation log_miles:
#> (Intercept)      worker      driver       rural 
#>      0.8855      0.3677      0.6101      0.1521 
#>   Equation log_minutes:
#> (Intercept)      worker        rail 
#>      3.5152      0.2427      0.1810 
#>   Error covariance:
#>             log_miles log_minutes
#> log_miles      1.8275      0.8412
#> log_minutes    0.8412      1.2089
#> 
#> Standard errors: hessian
```

``` r
head(class_probs(fit, conditioning = "posterior"))
#>     Class 1     Class 2
#> 1 0.9764747 0.023525258
#> 2 0.9420919 0.057908120
#> 3 0.5393782 0.460621817
#> 4 0.9969300 0.003069967
#> 5 0.9221355 0.077864469
#> 6 0.8515757 0.148424274
head(predict(fit, newdata = nhts_travel[1:3, ]))
#>      log_miles log_minutes
#> [1,]  2.907920    4.237930
#> [2,]  2.907920    4.237930
#> [3,]  2.741294    4.190233
```

A second real dataset, `ce_budget` (budget shares of consumer units over
up to four quarterly interviews, 2025 Consumer Expenditure Survey),
suits random parameters, and `lcsur_example` is a simulated panel with a
known truth. Their help pages show example fits.

## Learning more

The vignettes cover getting started, specifying models, random
parameters within classes, choosing the number of classes, inference and
prediction, numerical reliability, and the relation to other software:

``` r
browseVignettes("flexSUR")
```
