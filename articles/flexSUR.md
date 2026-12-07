# Getting started: from SUR to latent class SUR

flexSUR fits systems of regression equations whose errors are correlated
(seemingly unrelated regression, SUR; Zellner (1962)), and finite
mixtures of such systems, in which the coefficients and the error
covariance matrix differ between unobserved classes (Galimberti and
Soffritti 2020). Class membership can depend on covariates through a
multinomial logit (a concomitant-variable or mixture-of-experts model;
Dayton and Macready (1988), Jacobs et al. (1991)), and coefficients can
also vary randomly across units within a class.

``` r

library(flexSUR)
```

## The example data

`lcsur_example` is a simulated panel of 200 units observed 3 times, with
two responses, `y1` and `y2`, each with its own regressor (`x1` and
`x2`) and a unit-level covariate `z`. It was generated from a two-class
model, so we know the answer.

``` r

head(lcsur_example)
#>   id           z         x1         x2        y1        y2
#> 1  1  0.57579327  1.6005361 -0.1667465 -3.444586 2.5090033
#> 2  1  0.57579327 -1.1899842  0.1356511 -2.656912 0.3682626
#> 3  1  0.57579327  0.2421738  0.7183818 -1.488265 2.6999202
#> 4  2 -0.09694217  0.2069781 -0.4787711 -3.580788 2.2872945
#> 5  2 -0.09694217  0.3241233 -0.2329064 -2.894067 1.2796062
#> 6  2 -0.09694217  0.4802950 -0.3873836 -1.583999 0.9932936
```

## One class: SUR

A SUR system is a list of formulas, one per equation. With
`classes = 1`,
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
gives the maximum likelihood (iterated feasible GLS) estimates.
`group_var` names the panel identifier: the rows of a unit are then
treated as one independent observation, which matters for the standard
errors and for the mixtures below.

``` r

f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
sur <- lcsur(f, lcsur_example, classes = 1, group_var = "id")
summary(sur)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f, data = lcsur_example, classes = 1, group_var = "id")
#> 1 class, 2 equations, covariance "unrestricted", 200 units (600 rows)
#> Standard errors: hessian
#> 
#> == Class 1 ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)   
#> (Intercept) -0.17316    0.09717  -1.782  0.07476 . 
#> x1          -0.20595    0.06511  -3.163  0.00156 **
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.12601    0.09329   1.351 0.176778    
#> x2           0.24395    0.06775   3.601 0.000318 ***
#> Error covariance:
#>        y1     y2
#> y1  5.661 -3.897
#> y2 -3.897  5.212
#> Error correlation:
#>        y1     y2
#> y1  1.000 -0.717
#> y2 -0.717  1.000
#> 
#> Log-likelihood: -2501.192 (df = 7)
#> AIC: 5016.384   BIC: 5039.472   ICL: 5039.472
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The parameter names follow one pattern: `Component<k>:<equation>:<term>`
for regression coefficients and `Component<k>:Sigma:<eq>:<eq>` for the
error covariance matrix. The one-class fit is misleading here: its
strong negative error correlation (about -0.7) and its small slopes come
from pooling two groups whose means and slopes move in opposite
directions. Within each group the error correlations are modest (+0.3
and -0.3 in the simulation).

## Two classes

With `classes = 2` each class has its own coefficients and error
covariance matrix. The membership formula `~ z` lets the class
probabilities depend on `z`. Mixture likelihoods have several local
maxima, so `n_starts` starts are screened and the best ones are run to
convergence; `seed` makes the fit reproducible without changing your
random-number stream.

``` r

fit <- lcsur(f, lcsur_example, classes = 2, membership = ~ z,
             group_var = "id", n_starts = 5, seed = 1)
summary(fit)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f, data = lcsur_example, classes = 2, membership = ~z, 
#>       group_var = "id", n_starts = 5, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 200 units (600 rows)
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.56, posterior share 0.56) ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -2.00692    0.06154 -32.613   <2e-16 ***
#> x1           0.56714    0.05872   9.658   <2e-16 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.86907    0.05460  34.234   <2e-16 ***
#> x2          -0.55044    0.05593  -9.842   <2e-16 ***
#> Error covariance:
#>        y1     y2
#> y1 1.2630 0.2949
#> y2 0.2949 1.0020
#> Error correlation:
#>       y1    y2
#> y1 1.000 0.262
#> y2 0.262 1.000
#> 
#> == Class 2 (prior share 0.44, posterior share 0.44) ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  2.06037    0.04872   42.29   <2e-16 ***
#> x1          -1.05180    0.04302  -24.45   <2e-16 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -1.99085    0.04956  -40.17   <2e-16 ***
#> x2           0.98529    0.04854   20.30   <2e-16 ***
#> Error covariance:
#>         y1      y2
#> y1  0.6265 -0.1929
#> y2 -0.1929  0.6368
#> Error correlation:
#>        y1     y2
#> y1  1.000 -0.305
#> y2 -0.305  1.000
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.2784     0.1498   1.858   0.0632 .  
#> z             0.6475     0.1598   4.051  5.1e-05 ***
#> 
#> Log-likelihood: -1723.997 (df = 16)
#> AIC: 3479.995   BIC: 3532.768   ICL: 3532.768
#> Entropy: 2.843e-07   relative entropy: 1
#> Best log-likelihood reached by 5 of 5 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The two classes are clearly separated (relative entropy near 1) and the
coefficients are close to the values used to simulate the data:

``` r

round(cbind(estimate = coef(fit)[1:10],
            truth = attr(lcsur_example, "truth")[1:10]), 2)
#>                                   estimate truth
#> Component1:y1:(Intercept)            -2.01  -2.0
#> Component1:y1:x1                      0.57   0.5
#> Component1:y2:(Intercept)             1.87   2.0
#> Component1:y2:x2                     -0.55  -0.5
#> Component2:y1:(Intercept)             2.06   2.0
#> Component2:y1:x1                     -1.05  -1.0
#> Component2:y2:(Intercept)            -1.99  -2.0
#> Component2:y2:x2                      0.99   1.0
#> Membership:Component1:(Intercept)     0.28   0.3
#> Membership:Component1:z               0.65   1.0
```

BIC strongly prefers the mixture:

``` r

c(SUR = BIC(sur), LCSUR = BIC(fit))
#>      SUR    LCSUR 
#> 5039.472 3532.768
```

## Class membership

The prior class probabilities come from the membership model alone; the
posterior probabilities also use the responses of each unit.

``` r

head(class_probs(fit))
#>     Class 1   Class 2
#> 1 0.6572794 0.3427206
#> 2 0.5536949 0.4463051
#> 3 0.6628427 0.3371573
#> 4 0.6159383 0.3840617
#> 5 0.5560742 0.4439258
#> 6 0.6141240 0.3858760
head(class_probs(fit, conditioning = "posterior"))
#>        Class 1      Class 2
#> 1 1.000000e+00 2.512699e-27
#> 2 1.000000e+00 2.746458e-27
#> 3 1.829669e-48 1.000000e+00
#> 4 2.776939e-35 1.000000e+00
#> 5 1.000000e+00 7.743163e-40
#> 6 8.881684e-23 1.000000e+00
table(estimated = apply(class_probs(fit, conditioning = "posterior"), 1,
                        which.max),
      true = attr(lcsur_example, "classes"))
#>          true
#> estimated   1   2
#>         1 112   0
#>         2   0  88
```

## Results as data frames

[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`glance()`](https://generics.r-lib.org/reference/glance.html) and
[`augment()`](https://generics.r-lib.org/reference/augment.html) return
tibbles for further work.

``` r

tidy(fit, conf.int = TRUE)[1:4, ]
#> # A tibble: 4 × 10
#>   term      block class equation estimate std.error statistic   p.value conf.low
#>   <chr>     <chr> <chr> <chr>       <dbl>     <dbl>     <dbl>     <dbl>    <dbl>
#> 1 Componen… regr… Clas… y1         -2.01     0.0615    -32.6  2.71e-233   -2.13 
#> 2 Componen… regr… Clas… y1          0.567    0.0587      9.66 4.53e- 22    0.452
#> 3 Componen… regr… Clas… y2          1.87     0.0546     34.2  7.49e-257    1.76 
#> 4 Componen… regr… Clas… y2         -0.550    0.0559     -9.84 7.46e- 23   -0.660
#> # ℹ 1 more variable: conf.high <dbl>
glance(fit)
#> # A tibble: 1 × 15
#>   classes equations logLik   AIC   BIC   ICL    df  nobs n_units     entropy
#>     <int>     <int>  <dbl> <dbl> <dbl> <dbl> <int> <int>   <int>       <dbl>
#> 1       2         2 -1724. 3480. 3533. 3533.    16   600     200 0.000000284
#> # ℹ 5 more variables: relative_entropy <dbl>, converged <lgl>, n_starts <int>,
#> #   starts_reached_best <int>, vcov_type <chr>
```

## Predictions

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the mixture
means of the equations, with the prior class probabilities (for new
units) or the posterior ones (for units whose responses are known).

``` r

nd <- data.frame(id = c(901, 902), z = c(-1, 1), x1 = 0, x2 = 0)
predict(fit, newdata = nd)
#>              y1         y2
#> [1,]  0.3978303 -0.4130746
#> [2,] -0.8527645  0.7737570
predict(fit, newdata = nd, type = "membership")
#>        Class 1   Class 2
#> [1,] 0.4087583 0.5912417
#> [2,] 0.7162345 0.2837655
```

## Two vocabularies

[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
is the same engine with the vocabulary of finite mixtures (`components`,
`mixing_formula`):

``` r

mixsur(f, lcsur_example, components = 2, mixing_formula = ~ z,
       group_var = "id", n_starts = 5, seed = 1)
```

## Where next

- [`vignette("specifying-models")`](https://jwood-iastate.github.io/flexSUR/articles/specifying-models.md):
  different equations by class, class-specific membership formulas,
  shared coefficients, restrictions and covariance structures.
- [`vignette("random-parameters")`](https://jwood-iastate.github.io/flexSUR/articles/random-parameters.md):
  coefficients that vary across units within classes.
- [`vignette("choosing-classes")`](https://jwood-iastate.github.io/flexSUR/articles/choosing-classes.md):
  how many classes.
- [`vignette("inference-prediction")`](https://jwood-iastate.github.io/flexSUR/articles/inference-prediction.md):
  standard errors, tests, predictions and marginal effects.
- [`vignette("numerical-reliability")`](https://jwood-iastate.github.io/flexSUR/articles/numerical-reliability.md)
  and
  [`vignette("other-software")`](https://jwood-iastate.github.io/flexSUR/articles/other-software.md).

## References

Dayton, C. Mitchell, and George B. Macready. 1988. “Concomitant-Variable
Latent-Class Models.” *Journal of the American Statistical Association*
83 (401): 173–78. <https://doi.org/10.1080/01621459.1988.10478584>.

Galimberti, Giuliano, and Gabriele Soffritti. 2020. “Seemingly Unrelated
Clusterwise Linear Regression.” *Advances in Data Analysis and
Classification* 14 (2): 235–60.
<https://doi.org/10.1007/s11634-019-00369-4>.

Jacobs, Robert A., Michael I. Jordan, Steven J. Nowlan, and Geoffrey E.
Hinton. 1991. “Adaptive Mixtures of Local Experts.” *Neural Computation*
3 (1): 79–87. <https://doi.org/10.1162/neco.1991.3.1.79>.

Zellner, Arnold. 1962. “An Efficient Method of Estimating Seemingly
Unrelated Regressions and Tests for Aggregation Bias.” *Journal of the
American Statistical Association* 57 (298): 348–68.
<https://doi.org/10.1080/01621459.1962.10480664>.
