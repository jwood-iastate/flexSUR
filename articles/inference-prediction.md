# Inference and prediction

``` r

library(flexSUR)
f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
fit <- lcsur(f, lcsur_example, classes = 2, membership = ~ z,
             group_var = "id", n_starts = 3, seed = 1)
```

## Standard errors

`stderr` chooses the covariance matrix of the estimates:

- `"normal"` (default): the inverse of the observed information (Louis
  1982), computed from the analytic gradient;
- `"robust"`: the sandwich with unit-level scores (with `group_var`,
  whole units, so it is robust to dependence within units);
- `"cluster"`: cluster-robust with the clusters in `cluster` (one or
  more variables; multiway clustering follows Cameron et al. (2011));
- `"boot"`: the nonparametric bootstrap of units, with the classes of
  each replicate aligned with those of the fit (Stephens 2000).

With smooth terms (see
[`vignette("specifying-models")`](https://jwood-iastate.github.io/flexSUR/articles/specifying-models.md)),
`"normal"`, `"robust"` and `"cluster"` are built on the Bayesian
covariance of the penalized fit, and `"boot"` is not available: the
smoothing parameters would have to be re-estimated in every replicate.
`"boot"` is not available with `penalty` (lasso; the standard errors are
those of the nonzero coefficients given the selection, and the
coefficients set to zero have none) or with serial correlation
(`time_var`) either.

The other types can also be computed after the fit with
[`vcov()`](https://rdrr.io/r/stats/vcov.html):

``` r

se <- cbind(normal = sqrt(diag(vcov(fit))),
            robust = sqrt(diag(vcov(fit, type = "robust"))))
round(head(se, 6), 4)
#>                           normal robust
#> Component1:y1:(Intercept) 0.0615 0.0641
#> Component1:y1:x1          0.0587 0.0736
#> Component1:y2:(Intercept) 0.0546 0.0586
#> Component1:y2:x2          0.0559 0.0570
#> Component2:y1:(Intercept) 0.0487 0.0552
#> Component2:y1:x1          0.0430 0.0398
```

[`summary()`](https://rdrr.io/r/base/summary.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) use the
covariance chosen in the fit.

``` r

confint(fit, block = "membership")
#>                                         2.5 %    97.5 %
#> Membership:Component1:(Intercept) -0.01529746 0.5720559
#> Membership:Component1:z            0.33422789 0.9607321
```

## Tests

- [`anova()`](https://rdrr.io/r/stats/anova.html) compares nested models
  with the same number of classes by likelihood ratio tests; a zero
  random-parameter SD is tested with the 50:50 mixture of \\\chi^2_0\\
  and \\\chi^2_1\\ (Self and Liang 1987; Stram and Lee 1994).
- [`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)
  tests diagonal error covariance matrices (separate regressions within
  classes).
- [`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md)
  is the parametric bootstrap likelihood ratio test for any nested pair,
  including different numbers of classes (McLachlan 1987).
- [`summary()`](https://rdrr.io/r/base/summary.html) tests each smooth
  term against zero (Wood 2013), and
  [`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md)
  tests whether time-varying effects
  ([`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md)
  terms) change between periods (see
  [`vignette("flexible-effects")`](https://jwood-iastate.github.io/flexSUR/articles/flexible-effects.md)).

``` r

fit_x <- update(fit, formula = list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x2))
anova(fit, fit_x)
#> Likelihood ratio tests of nested LC-SUR models
#> 
#>       df logLik    AIC    BIC     LR Df  p.value reference
#> fit   16  -1724 3480.0 3532.8                            1
#> fit_x 18  -1721 3477.9 3537.3 6.0941  2 0.047498         2
```

## Predictions

[`predict()`](https://rdrr.io/r/stats/predict.html) returns, for each
row:

| `type` | result |
|----|----|
| `"response"` | mixture means of the equations (n x M) |
| `"class"` | class means (n x M x K) |
| `"variance"` | predictive covariance matrices (or variances) |
| `"membership"` | class probabilities (n x K) |
| `"density"` | log predictive densities |
| `"impute"` | the responses, with missing ones imputed (`missing = "mar"`) |
| `"outlier"` | posterior probability that a row is contaminated (`family = "cn"`) |

With skewed classes (`family = "sn"` or `"st"`) the means are those of
the skewed distributions, not their locations, and the predictive
covariances include the skewness.

`conditioning = "prior"` uses the membership model only (a new unit);
`"posterior"` also uses the unit’s responses.

``` r

nd <- lcsur_example[1:3, ]
predict(fit, nd)
#>              y1        y2
#> [1,] -0.5932954 0.5502168
#> [2,] -0.6276106 0.5429244
#> [3,] -0.6099993 0.5288718
predict(fit, nd, conditioning = "posterior")
#>             y1       y2
#> [1,] -1.099191 1.960852
#> [2,] -2.681811 1.794400
#> [3,] -1.869575 1.473641
predict(fit, nd, type = "variance", diag_only = TRUE)
#>            y1       y2
#> [1,] 1.535907 4.692819
#> [2,] 9.137817 3.880234
#> [3,] 4.087771 2.588381
```

### Units with a history

For a known unit, earlier rows with responses can inform predictions for
new rows without them: `history` holds the earlier rows, matched by
`group_var`.

``` r

new_rows <- data.frame(id = 1, z = lcsur_example$z[1], x1 = c(-1, 1),
                       x2 = 0)
history <- lcsur_example[lcsur_example$id == 1, ]
predict(fit, new_rows)
#>              y1        y2
#> [1,] -0.6252744 0.5461957
#> [2,] -0.6006802 0.5461957
predict(fit, new_rows, history = history, conditioning = "posterior")
#>             y1       y2
#> [1,] -2.574063 1.869068
#> [2,] -1.439780 1.869068
```

### Uncertainty

`se.fit = TRUE` and `interval = "confidence"` use the delta method with
the covariance of the estimates; `interval = "prediction"` simulates the
predictive distribution (class, random parameters and errors). The seed
is recorded and your random-number stream is left alone.

``` r

predict(fit, nd, interval = "confidence")$y1
#>          fit        lwr        upr
#> 1 -0.5932954 -0.7848797 -0.4017112
#> 2 -0.6276106 -1.1284051 -0.1268162
#> 3 -0.6099993 -0.9183763 -0.3016222
predict(fit, nd, interval = "prediction", seed = 1)$y1
#>          fit       lwr      upr
#> 1 -0.5932954 -3.300137 1.667832
#> 2 -0.6276106 -4.727382 4.408633
#> 3 -0.6099993 -3.911819 3.061647
```

## Residuals and model checking

[`residuals()`](https://rdrr.io/r/stats/residuals.html) gives response
residuals (from the mixture means), class residuals, posterior-weighted
Mahalanobis distances and quantile residuals. Quantile residuals are
standard normal when the model is right, whatever the mixture (they are
available for the normal, contaminated normal and t families, not for
skewed classes):

``` r

q <- residuals(fit, type = "quantile")
op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (j in 1:2) {
  qqnorm(q[, j], main = colnames(q)[j], cex = 0.5)
  abline(0, 1)
}
```

![](inference-prediction_files/figure-html/unnamed-chunk-9-1.png)

``` r

par(op)
```

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws new
responses from the fitted model, for parametric bootstrap checks of any
statistic.

``` r

sims <- simulate(fit, nsim = 2, seed = 1)
head(sims$sim_1)
#>           y1         y2
#> 1 -1.7964693 -0.1655908
#> 2 -2.6344738  2.2892617
#> 3 -2.8934307 -0.2447205
#> 4 -1.7119147  2.1499250
#> 5 -2.5588365  2.3981995
#> 6  0.2518663  2.3545944
```

## Marginal effects

[`marginal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/marginal_effects.md)
averages the derivatives of the mixture means with respect to each
numeric variable. A variable in the membership model (here `z`) moves
the means through the class probabilities, even though it is not in the
equations:

``` r

marginal_effects(fit)
#>   variable equation   estimate  std.error statistic      p.value
#> 1       x1       y1 -0.1451927 0.06617704 -2.194004 2.823512e-02
#> 2       x1       y2  0.0000000 0.00000000        NA           NA
#> 3       x2       y1  0.0000000 0.00000000        NA           NA
#> 4       x2       y2  0.1252796 0.06389488  1.960715 4.991229e-02
#> 5        z       y1 -0.5823892 0.12079758 -4.821199 1.426976e-06
#> 6        z       y2  0.5767054 0.12024628  4.796036 1.618366e-06
```

With `conditioning = "posterior"` the posterior class probabilities are
held fixed, which gives the within-class effects weighted by where the
units belong. The time variables of
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) terms
are left out: their effects change in steps between periods, which
[`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
reports.

## Tidy output

``` r

head(augment(fit), 3)
#> # A tibble: 3 × 13
#>      id     z     x1     x2    y1    y2 .fitted_y1 .fitted_y2 .resid_y1
#>   <int> <dbl>  <dbl>  <dbl> <dbl> <dbl>      <dbl>      <dbl>     <dbl>
#> 1     1 0.576  1.60  -0.167 -3.44 2.51       -1.10       1.96   -2.35  
#> 2     1 0.576 -1.19   0.136 -2.66 0.368      -2.68       1.79    0.0249
#> 3     1 0.576  0.242  0.718 -1.49 2.70       -1.87       1.47    0.381 
#> # ℹ 4 more variables: .resid_y2 <dbl>, .prob_Class1 <dbl>, .prob_Class2 <dbl>,
#> #   .class <fct>
```

## References

Cameron, A. Colin, Jonah B. Gelbach, and Douglas L. Miller. 2011.
“Robust Inference with Multiway Clustering.” *Journal of Business &
Economic Statistics* 29 (2): 238–49.
<https://doi.org/10.1198/jbes.2010.07136>.

Louis, Thomas A. 1982. “Finding the Observed Information Matrix When
Using the EM Algorithm.” *Journal of the Royal Statistical Society:
Series B (Methodological)* 44 (2): 226–33.
<https://doi.org/10.1111/j.2517-6161.1982.tb01203.x>.

McLachlan, G. J. 1987. “On Bootstrapping the Likelihood Ratio Test
Statistic for the Number of Components in a Normal Mixture.” *Journal of
the Royal Statistical Society: Series C (Applied Statistics)* 36 (3):
318–24. <https://doi.org/10.2307/2347790>.

Self, Steven G., and Kung-Yee Liang. 1987. “Asymptotic Properties of
Maximum Likelihood Estimators and Likelihood Ratio Tests Under
Nonstandard Conditions.” *Journal of the American Statistical
Association* 82 (398): 605–10. <https://doi.org/10.2307/2289471>.

Stephens, Matthew. 2000. “Dealing with Label Switching in Mixture
Models.” *Journal of the Royal Statistical Society: Series B
(Statistical Methodology)* 62 (4): 795–809.
<https://doi.org/10.1111/1467-9868.00265>.

Stram, Daniel O., and Jae Won Lee. 1994. “Variance Components Testing in
the Longitudinal Mixed Effects Model.” *Biometrics* 50 (4): 1171–77.
<https://doi.org/10.2307/2533455>.

Wood, Simon N. 2013. “On p-Values for Smooth Components of an Extended
Generalized Additive Model.” *Biometrika* 100 (1): 221–28.
<https://doi.org/10.1093/biomet/ass048>.
