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

## A real example: daily travel

`nhts_travel` holds the daily distance and travel time (both logged) of
2,547 adults in 1,500 households of the 2025 National Household Travel
Survey;
[`?nhts_travel`](https://jwood-iastate.github.io/flexSUR/reference/nhts_travel.md)
gives the source and the selections behind it. Each equation has its own
regressors: work, driver status and a rural home for distance; work and
a metropolitan heavy-rail system for time. Adults of a household share
its travel day, vehicles and income, so the household is the unit
(`group_var`).

``` r

f_nhts <- list(log_miles ~ worker + driver + rural,
               log_minutes ~ worker + rail)
sur_nhts <- lcsur(f_nhts, nhts_travel, classes = 1,
                  group_var = "household")
sigma(sur_nhts, type = "correlation")
#> $`Class 1`
#>             log_miles log_minutes
#> log_miles   1.0000000   0.7627013
#> log_minutes 0.7627013   1.0000000
sur_test(sur_nhts)
#> 
#>  Likelihood ratio test of diagonal error covariance matrices (diagonal
#>  vs unrestricted)
#> 
#> data:  sur_nhts
#> LR = 2200.4, df = 1, p-value < 2.2e-16
#> sample estimates:
#> logLik_unrestricted     logLik_diagonal 
#>           -6492.725           -7592.914
```

Distance and time are strongly correlated given the regressors, and the
equations have different regressors, so estimating them as a system is
more efficient than two separate regressions. Two classes of households,
with membership depending on the number of vehicles and on income
(household variables, constant within a unit as `group_var` requires):

``` r

fit_nhts <- lcsur(f_nhts, nhts_travel, classes = 2,
                  membership = ~ hh_vehicles + log(income),
                  group_var = "household", n_starts = 5, seed = 1)
summary(fit_nhts)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f_nhts, data = nhts_travel, classes = 2, membership = ~hh_vehicles + 
#>       log(income), group_var = "household", n_starts = 5, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.712, posterior share 0.712) ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.10680    0.07513  41.355   <2e-16 ***
#> worker       0.14059    0.05541   2.537   0.0112 *  
#> driver       0.05151    0.05999   0.859   0.3905    
#> rural        0.23897    0.02581   9.258   <2e-16 ***
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  4.18965    0.03698 113.284  < 2e-16 ***
#> worker       0.05843    0.04172   1.400    0.161    
#> rail         0.10248    0.02024   5.062 4.15e-07 ***
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      0.9916      0.6825
#> log_minutes    0.6825      0.5656
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.911
#> log_minutes     0.911       1.000
#> 
#> == Class 2 (prior share 0.288, posterior share 0.288) ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.9057     0.1520   5.960 2.52e-09 ***
#> worker        0.3429     0.1193   2.876  0.00403 ** 
#> driver        0.6132     0.1471   4.168 3.07e-05 ***
#> rural         0.1718     0.1505   1.142  0.25356    
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.51518    0.07686  45.734  < 2e-16 ***
#> worker       0.24247    0.09276   2.614  0.00895 ** 
#> rail         0.18526    0.08270   2.240  0.02507 *  
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      1.8200      0.8373
#> log_minutes    0.8373      1.2010
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.567
#> log_minutes     0.567       1.000
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -1.21507    0.35152  -3.457 0.000547 ***
#> hh_vehicles  0.45036    0.07962   5.656 1.55e-08 ***
#> log(income)  0.29226    0.07863   3.717 0.000202 ***
#> 
#> Log-likelihood: -5703.212 (df = 23)
#> AIC: 11452.42   BIC: 11574.63   ICL: 12243.87
#> Entropy: 334.6   relative entropy: 0.6782
#> Best log-likelihood reached by 5 of 5 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The classes differ in more than their means: compare the size of the
driver effect on distance and the error covariances, and the membership
logit, which says which households are likely to belong to each class.
The posterior class probabilities of the first households:

``` r

head(class_probs(fit_nhts, conditioning = "posterior"))
#>     Class 1     Class 2
#> 1 0.9766469 0.023353078
#> 2 0.9340906 0.065909392
#> 3 0.5089649 0.491035105
#> 4 0.9970602 0.002939805
#> 5 0.9418123 0.058187741
#> 6 0.8502495 0.149750453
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
  shared coefficients, restrictions, covariance structures, panels,
  serial correlation and missing responses.
- [`vignette("error-distributions")`](https://jwood-iastate.github.io/flexSUR/articles/error-distributions.md):
  covariance families and heavy-tailed or skewed errors within classes.
- [`vignette("flexible-effects")`](https://jwood-iastate.github.io/flexSUR/articles/flexible-effects.md):
  smooth terms, effects that change over time and the selection of
  regressors.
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
