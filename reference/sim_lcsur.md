# Simulate data from a latent class SUR model

Generates a data set from a specified LC-SUR model, for examples, tests
and simulation studies, with the true parameters named as in
[`coef()`](https://rdrr.io/r/stats/coef.html) of a fitted model.

## Usage

``` r
sim_lcsur(
  n = 200L,
  n_per_unit = 1L,
  classes = 2L,
  equations = 2L,
  beta = NULL,
  Sigma = NULL,
  membership = NULL,
  rpar = NULL,
  rpardists = NULL,
  rpar_cor = NULL,
  seed = NULL
)
```

## Arguments

- n:

  the number of units.

- n_per_unit:

  the number of rows per unit (one value, or one per unit).

- classes:

  the number of classes K (taken from `beta` when given).

- equations:

  the number of equations M (taken from `beta` when given); they are
  named `y1`, ..., `yM`.

- beta:

  the coefficients: a list with one element per class (`Class1`, ...),
  each a list with one named numeric vector per equation (names are the
  regressors, `"(Intercept)"` for the constant). `NULL` gives each
  equation m an intercept and the regressor `x<m>`, with class-specific
  values.

- Sigma:

  the error covariance matrices: one M x M matrix for all classes, or a
  list with one per class. `NULL` gives class-specific matrices with
  correlations of +-0.3.

- membership:

  the membership logit: a list with one named vector per class except
  the last (the reference), as
  `list(Class1 = c("(Intercept)" = 0.3, z = 1))`; a single vector when K
  = 2. `NULL` gives equal class probabilities.

- rpar:

  the random-parameter scales: a list with one element per class, each a
  list with one named vector of scales per equation, as
  `list(Class1 = list(y1 = c(x1 = 0.4)))`. Classes or equations left out
  have no random terms.

- rpardists:

  the distributions of the random terms, named
  `"<equation>:<regressor>"` (codes `"n"`, `"ln"`, `"t"`, `"u"`, `"g"`;
  default `"n"`).

- rpar_cor:

  correlation matrices of the random terms: a list with one matrix per
  class (or `NULL` for uncorrelated terms in a class), whose rows follow
  the class's random terms in equation order. The truth then holds the
  Cholesky elements, as in a fit with `correlated = TRUE`. With
  non-normal terms these are the correlations of the latent normals of a
  Gaussian copula (as in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)).

- seed:

  the seed (`NULL`: one drawn from the current stream, which is left
  unchanged); recorded in the attribute `"seed"`.

## Value

A data frame with the unit identifier `id`, the membership covariates,
the regressors and the responses, with attributes `"truth"` (the true
parameters, named and ordered as
[`coef()`](https://rdrr.io/r/stats/coef.html) of the matching fit with
the last class as reference), `"classes"` (the true class of each unit),
`"unit_coefs"` (the true coefficients of the random terms of each unit,
in its class) and `"seed"`.

## Details

Each unit has `n_per_unit` rows and belongs to one class, drawn from a
multinomial logit on unit-level membership covariates. In class k, the
responses of a row are `y = X_k beta_k + e`, with `e ~ N(0, Sigma_k)`
and one design per equation; the regressors (and membership covariates)
named in `beta` (and `membership`) are independent standard normal
variables, row-level and unit-level respectively. Random parameters vary
across units within a class: their location (mean for normal,
triangular, uniform and gamma terms, log-scale location for lognormal
ones) is the coefficient in `beta`, their scale is given in `rpar`, with
the parametrizations of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`simulate.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/simulate.fsur.md)

## Examples

``` r
d <- sim_lcsur(n = 100, classes = 2, seed = 1,
               membership = c("(Intercept)" = 0.3, z = 1))
head(d)
#>   id          z          x1         x2         y1         y2
#> 1  1 -0.6264538 -0.62036668  0.4094018 -0.8363022  4.0458028
#> 2  2  0.1836433  0.04211587  1.6888733  1.3747079 -0.3555355
#> 3  3 -0.8356286 -0.91092165  1.5865884  1.7059501 -0.9262392
#> 4  4  1.5952808  0.15802877 -0.3309078 -1.2437171  1.7934117
#> 5  5  0.3295078 -0.65458464 -2.2852355  1.5284034 -3.9390368
#> 6  6 -0.8204684  1.76728727  2.4976616 -0.7363937  0.4922939
attr(d, "truth")
#>         Component1:y1:(Intercept)                  Component1:y1:x1 
#>                             -2.00                              0.50 
#>         Component1:y2:(Intercept)                  Component1:y2:x2 
#>                              2.00                             -0.50 
#>         Component2:y1:(Intercept)                  Component2:y1:x1 
#>                              2.00                             -1.00 
#>         Component2:y2:(Intercept)                  Component2:y2:x2 
#>                             -2.00                              1.00 
#> Membership:Component1:(Intercept)           Membership:Component1:z 
#>                              0.30                              1.00 
#>            Component1:Sigma:y1:y1            Component1:Sigma:y1:y2 
#>                              1.00                              0.30 
#>            Component1:Sigma:y2:y2            Component2:Sigma:y1:y1 
#>                              1.00                              0.60 
#>            Component2:Sigma:y1:y2            Component2:Sigma:y2:y2 
#>                             -0.18                              0.60 
```
