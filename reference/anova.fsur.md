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
[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html).

Tests of random against fixed parameters put variances on the boundary
of the parameter space. When the larger model adds one uncorrelated
random-parameter SD, the p-value uses the 50:50 mixture of chi-squared
distributions with 0 and 1 degrees of freedom (Self and Liang 1987;
Stram and Lee 1994). With several variances, or correlated terms, the
naive chi-squared p-value is given and marked conservative;
[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html)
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

[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html),
[`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)

## Examples

``` r
# Does driver status add to the distance equation?
m1 <- lcsur(list(log_miles ~ worker, log_minutes ~ worker),
            nhts_travel, classes = 1)
m2 <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
            nhts_travel, classes = 1)
anova(m1, m2)
#> Likelihood ratio tests of nested LC-SUR models
#> 
#>    df  logLik   AIC   BIC     LR Df    p.value reference
#> m1  7 -6581.2 13176 13217                              1
#> m2  8 -6543.0 13102 13149 76.335  1 2.3945e-18         2
```
