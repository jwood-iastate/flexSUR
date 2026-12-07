# Likelihood ratio tests of nested LC-SUR models

Compares nested models with the same number of classes fitted to the
same data by likelihood ratio tests, in order of their degrees of
freedom.

## Usage

``` r
# S3 method for class 'fsur'
anova(object, ...)
```

## Arguments

- object, ...:

  fitted models from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

## Value

A data frame of class `"anova"`: one row per model with its degrees of
freedom, log-likelihood, AIC and BIC, and for each model but the first
the likelihood ratio statistic against the previous one, the difference
in degrees of freedom, the p-value and the reference distribution.

## Details

The models must be nested (the smaller one a restriction of the larger
one); this is not checked beyond the number of classes, the data and the
degrees of freedom. Models with different numbers of classes are
refused, because the regularity conditions of the test fail; use
[`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md).

Tests of random against fixed parameters put variances on the boundary
of the parameter space. When the larger model adds one uncorrelated
random-parameter SD, the p-value uses the 50:50 mixture of chi-squared
distributions with 0 and 1 degrees of freedom (Self and Liang 1987;
Stram and Lee 1994). With several variances, or correlated terms, the
naive chi-squared p-value is given and marked conservative;
[`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md)
gives a p-value without these approximations.

## References

Self SG, Liang K (1987). “Asymptotic properties of maximum likelihood
estimators and likelihood ratio tests under nonstandard conditions.”
*Journal of the American Statistical Association*, **82**(398), 605–610.
[doi:10.2307/2289471](https://doi.org/10.2307/2289471) .

Stram DO, Lee JW (1994). “Variance components testing in the
longitudinal mixed effects model.” *Biometrics*, **50**(4), 1171–1177.
[doi:10.2307/2533455](https://doi.org/10.2307/2533455) .

## See also

[`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md),
[`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)

## Examples

``` r
f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
m1 <- lcsur(f, lcsur_example, classes = 2, group_var = "id",
            n_starts = 2, seed = 1)
m2 <- lcsur(f, lcsur_example, classes = 2, membership = ~ z,
            group_var = "id", n_starts = 2, seed = 1)
anova(m1, m2)
#> Likelihood ratio tests of nested LC-SUR models
#> 
#>    df  logLik    AIC    BIC     LR Df    p.value reference
#> m1 15 -1733.3 3496.5 3546.0                              1
#> m2 16 -1724.0 3480.0 3532.8 18.533  1 1.6703e-05         2
```
