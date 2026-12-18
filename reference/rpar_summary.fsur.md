# Summary of the random parameters of an LC-SUR model

For each class and random term: the distribution, its parameters (the
location \\\mu\\, which is the term's coefficient in the equation, and
the scale \\\sigma\\), the mean, the standard deviation, the median, the
5th and 95th percentiles and the share of units with a positive
coefficient, and, for each class, the scales and the correlation matrix
of the random parameters (\\\Omega_k\\), all with delta-method standard
errors.

## Usage

``` r
# S3 method for class 'fsur'
rpar_summary(object, ...)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  with random parameters.

- ...:

  not used.

## Value

A list with `terms`, a data frame with one row per class and random term
(`component`, `label`, `equation`, `term`, `distribution`, `location`,
`scale`, `mean`, `sd`, `median`, `p05`, `p95`, `share_positive`, each
with a standard error column `<name>_se`, and `at_boundary`), and
`Omega`, a list by class of `sd` (the named scales; the SDs for normal
terms), `cor` (correlation matrix) and `cor_se` (its standard errors).
With correlated non-normal terms (Gaussian copula) `cor` holds the
correlations of the latent normals, and `cor_coef` and `cor_coef_se`
those of the coefficients, computed by Gauss-Hermite quadrature.

## Details

The distributions are parametrized as in flexCountReg's `halton_dists()`
(Wood and Basulto-Elias 2026) , all in closed form:

- normal (`"n"`): \\\mu + \sigma Z\\, with \\\sigma\\ the square root of
  the diagonal element of \\\Omega_k = L_k L_k'\\; median \\\mu\\,
  percentiles \\\mu + z_p \sigma\\, share of positive coefficients
  \\\Phi(\mu / \sigma)\\;

- lognormal (`"ln"`): \\\exp(\mu + \sigma Z)\\, always positive, with
  mean \\\exp(\mu + \sigma^2 / 2)\\ and median \\\exp(\mu)\\;

- triangular (`"t"`): symmetric on \\\[\mu - \sigma, \mu + \sigma\]\\
  with mode \\\mu\\ (SD \\\sigma / \sqrt{6}\\);

- uniform (`"u"`): on \\\[\mu - \sigma, \mu + \sigma\]\\ (SD \\\sigma /
  \sqrt{3}\\);

- gamma (`"g"`): mean \\\mu \> 0\\ and SD \\\sigma\\, so shape \\\mu^2 /
  \sigma^2\\ and rate \\\mu / \sigma^2\\; always positive.

Correlated non-normal terms are built with a Gaussian copula (see the
`correlated` argument of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)):
their marginal distributions are those above, and the correlation of two
coefficients is a two-dimensional integral over their latent normals.

With `het_var_formula` the scales differ between units (\\\sigma_u =
\sigma \exp(s_u'\phi)\\); the summaries are those of a unit with \\s_u =
0\\.

Standard errors use the delta method with the numerical Jacobian of
these quantities with respect to the internal parameters and the
covariance of the fit (so they follow its `stderr` type). Standard
errors of SDs near zero are unreliable: zero is on the boundary of the
parameter space (Self and Liang 1987) .

## References

Self SG, Liang K (1987). “Asymptotic properties of maximum likelihood
estimators and likelihood ratio tests under nonstandard conditions.”
*Journal of the American Statistical Association*, **82**(398), 605–610.
[doi:10.2307/2289471](https://doi.org/10.2307/2289471) .  
  
Wood J, Basulto-Elias G (2026). *flexCountReg: Estimation of a Variety
of Count Regression Models*. R package version 1.0.0,
<https://github.com/jwood-iastate/flexCountReg>.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`summary.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/summary.fsur.md)

## Examples

``` r
fit <- lcsur(list(w_food ~ log_exp + log_size,
                  w_housing ~ log_exp + log_size),
             ce_budget, classes = 1, group_var = "cu",
             rpar_formula = list(w_food = ~ log_exp), seed = 1)
rpar_summary(fit)$terms
#>   component   label equation    term distribution    location location_se
#> 1         1 Class 1   w_food log_exp       normal -0.06153679 0.002908812
#>         scale     scale_se        mean     mean_se          sd        sd_se
#> 1 0.005813758 0.0002119211 -0.06153679 0.002908812 0.005813758 0.0002119211
#>        median   median_se         p05      p05_se         p95      p95_se
#> 1 -0.06153679 0.002908812 -0.07109957 0.002880192 -0.05197401 0.002978236
#>   share_positive share_positive_se at_boundary
#> 1    1.75482e-26      1.262334e-25       FALSE
```
