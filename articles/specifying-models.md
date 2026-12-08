# Specifying models

An LC-SUR model has three parts, and flexSUR lets each differ:

1.  the **equations**: one regression per response, each with its own
    regressors, possibly different between classes;
2.  the **error covariance** of the equations within a class;
3.  the **class-membership model**: a multinomial logit on concomitant
    variables, which need not appear in the equations.

With one class only the first two parts remain, and the model is an
ordinary SUR system (see below).

``` r

library(flexSUR)
```

We simulate data where the classes share the slope of `x1` in the first
equation and `x3` matters in the second equation only in class 1.

``` r

beta <- list(
  Class1 = list(y1 = c("(Intercept)" = -1, x1 = 0.5),
                y2 = c("(Intercept)" = 1, x2 = 1, x3 = 0.8)),
  Class2 = list(y1 = c("(Intercept)" = 1.5, x1 = 0.5),
                y2 = c("(Intercept)" = -1, x2 = -0.5, x3 = 0)))
d <- sim_lcsur(n = 400, beta = beta, seed = 2,
               membership = c("(Intercept)" = 0.2, z = 1))
head(d)
#>   id           z         x1         x2         x3         y1         y2
#> 1  1 -0.89691455 -0.2140756 -0.6290441  0.4685524  1.3255803 -0.6912515
#> 2  2  0.18484918 -2.7218162 -2.2743445 -1.3005815 -0.2998536  1.0006901
#> 3  3  1.58784533 -1.0142618  0.3349372 -0.2526671 -2.0418958  0.8798394
#> 4  4 -1.13037567 -0.8291451 -0.2136880  0.9656920  1.7368694 -1.8042384
#> 5  5 -0.08025176  0.8577089 -0.0315424 -0.2110945  2.0126845 -0.2570402
#> 6  6  0.13242028 -0.2385101 -0.6960835 -1.3920929 -0.2197002  0.2382055
```

## Equations

The `formula` argument is a list of two-sided formulas, one per
equation, named by the equations. The usual formula tools work: factors,
interactions, [`poly()`](https://rdrr.io/r/stats/poly.html),
[`I()`](https://rdrr.io/r/base/AsIs.html),
[`offset()`](https://rdrr.io/r/stats/offset.html), `.` (which never
includes the responses of the other equations) and `-1`.

``` r

f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)
m0 <- lcsur(f, d, classes = 2, membership = ~ z, n_starts = 3, seed = 1)
summary(m0)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f, data = d, classes = 2, membership = ~z, n_starts = 3, 
#>       seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 400 units
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.551, posterior share 0.551) ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.91607    0.07659 -11.961  < 2e-16 ***
#> x1           0.54828    0.07436   7.373 1.66e-13 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.09235    0.06752   16.18   <2e-16 ***
#> x2           0.99208    0.06769   14.66   <2e-16 ***
#> x3           0.86112    0.06909   12.46   <2e-16 ***
#> Error covariance:
#>        y1     y2
#> y1 1.0660 0.1831
#> y2 0.1831 0.9406
#> Error correlation:
#>       y1    y2
#> y1 1.000 0.183
#> y2 0.183 1.000
#> 
#> == Class 2 (prior share 0.449, posterior share 0.449) ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  1.58187    0.06708  23.583  < 2e-16 ***
#> x1           0.45382    0.05895   7.698 1.38e-14 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.89566    0.06489 -13.804   <2e-16 ***
#> x2          -0.51949    0.05792  -8.970   <2e-16 ***
#> x3          -0.02911    0.06042  -0.482     0.63    
#> Error covariance:
#>         y1      y2
#> y1  0.6312 -0.2248
#> y2 -0.2248  0.6173
#> Error correlation:
#>       y1    y2
#> y1  1.00 -0.36
#> y2 -0.36  1.00
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.1303     0.1305   0.999    0.318    
#> z             1.2002     0.1491   8.050 8.31e-16 ***
#> 
#> Log-likelihood: -1222.247 (df = 18)
#> AIC: 2480.493   BIC: 2552.339   ICL: 2622.845
#> Entropy: 35.25   relative entropy: 0.8729
#> Best log-likelihood reached by 3 of 3 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## One class: SUR and random-parameters SUR

With `classes = 1` the third part disappears: there are no latent
classes and no membership model, and the model is an ordinary SUR
system, estimated by maximum likelihood (iterated feasible GLS).
Everything else in this vignette still applies to it: equation-specific
regressors, restrictions, covariance structures, weights, missing
responses and heavy-tailed errors. Adding `rpar_formula` gives a
random-parameters SUR (see
[`vignette("random-parameters")`](https://jwood-iastate.github.io/flexSUR/articles/random-parameters.md)).

The one-class model is the baseline for a latent class model. Here it
pools the two classes, and the information criteria prefer two classes
by a wide margin:

``` r

m_sur <- lcsur(f, d, classes = 1)
summary(m_sur)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f, data = d, classes = 1)
#> 1 class, 2 equations, covariance "unrestricted", 400 units
#> Standard errors: hessian
#> 
#> == Class 1 ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.20032    0.07757   2.583   0.0098 ** 
#> x1           0.56867    0.06673   8.521   <2e-16 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.22375    0.07929   2.822 0.004772 ** 
#> x2           0.25237    0.06907   3.654 0.000258 ***
#> x3           0.35758    0.07019   5.095 3.49e-07 ***
#> Error covariance:
#>        y1     y2
#> y1  2.403 -1.270
#> y2 -1.270  2.513
#> Error correlation:
#>        y1     y2
#> y1  1.000 -0.517
#> y2 -0.517  1.000
#> 
#> Log-likelihood: -1432.649 (df = 8)
#> AIC: 2881.298   BIC: 2913.23   ICL: 2913.23
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
c(SUR = BIC(m_sur), "LC-SUR" = BIC(m0))
#>      SUR   LC-SUR 
#> 2913.230 2552.339
```

## Equations that differ between classes

`class_formula` replaces the right-hand side of some equations in some
classes. Here class 2 drops `x3` from `y2`:

``` r

m1 <- lcsur(f, d, classes = 2, membership = ~ z, n_starts = 3, seed = 1,
            class_formula = list(Class2 = list(y2 = ~ x2)))
coef(m1, "regression")
#> Component1:y1:(Intercept)          Component1:y1:x1 Component1:y2:(Intercept) 
#>                -0.9143575                 0.5475752                 1.0928424 
#>          Component1:y2:x2          Component1:y2:x3 Component2:y1:(Intercept) 
#>                 0.9906026                 0.8610027                 1.5834184 
#>          Component2:y1:x1 Component2:y2:(Intercept)          Component2:y2:x2 
#>                 0.4533231                -0.8992089                -0.5220021
```

A class-specific specification makes the classes non-exchangeable: class
2 is *the class without `x3`*, so the labels are never reordered after
estimation. (Exchangeable classes are put in the order set by
`lcsur_control(order_by = )`, by default decreasing size.)

## Coefficients shared by all classes

`shared` names terms whose coefficients are equal in every class; they
are reported once, as `Shared:<equation>:<term>`.

``` r

m2 <- lcsur(f, d, classes = 2, membership = ~ z, n_starts = 3, seed = 1,
            class_formula = list(Class2 = list(y2 = ~ x2)),
            shared = list(y1 = "x1"))
coef(m2, "regression")
#> Component1:y1:(Intercept)              Shared:y1:x1 Component1:y2:(Intercept) 
#>                -0.9140961                 0.4888631                 1.0935710 
#>          Component1:y2:x2          Component1:y2:x3 Component2:y1:(Intercept) 
#>                 0.9897773                 0.8611899                 1.5795954 
#> Component2:y2:(Intercept)          Component2:y2:x2 
#>                -0.9008498                -0.5208696
```

## Linear restrictions

`restrictions` takes linear equations in the names of
[`coef()`](https://rdrr.io/r/stats/coef.html) (`Class<k>` and
`Component<k>` are interchangeable). Sharing `x1` is the restriction
below, and gives the same fit:

``` r

m3 <- lcsur(f, d, classes = 2, membership = ~ z, n_starts = 3, seed = 1,
            class_formula = list(Class2 = list(y2 = ~ x2)),
            restrictions = "Class1:y1:x1 = Class2:y1:x1")
c(shared = logLik(m2), restricted = logLik(m3))
#>     shared restricted 
#>  -1222.888  -1222.888
```

Restrictions can also fix values (`"Class1:y2:x3 = 0.8"`) or relate
coefficients of different equations; `list(R = , q = )` gives them in
matrix form. Restricted coefficients stay in
[`coef()`](https://rdrr.io/r/stats/coef.html), with their delta-method
standard errors.

The nested models can be compared by likelihood ratio tests:

``` r

anova(m2, m1, m0)
#> Likelihood ratio tests of nested LC-SUR models
#> 
#>    df  logLik    AIC    BIC      LR Df p.value reference
#> m2 16 -1222.9 2477.8 2541.6                            1
#> m1 17 -1222.4 2478.7 2546.6 1.05239  1 0.30496         2
#> m0 18 -1222.2 2480.5 2552.3 0.23135  1 0.63053         2
```

## Error covariance structures

`covariance` sets the structure of the class covariance matrices:
`"unrestricted"` (a full matrix per class, the default), `"equal"` (one
full matrix for all classes), `"diagonal"` (no correlation between the
equations within a class: separate clusterwise regressions; DeSarbo and
Cron (1988)) or `"diagonal_equal"`.

``` r

covs <- c("unrestricted", "equal", "diagonal", "diagonal_equal")
fits <- lapply(covs, function(cv)
  lcsur(f, d, classes = 2, membership = ~ z, covariance = cv,
        class_formula = list(Class2 = list(y2 = ~ x2)),
        shared = list(y1 = "x1"), n_starts = 3, seed = 1))
data.frame(covariance = covs, df = sapply(fits, `[[`, "df"),
           BIC = sapply(fits, BIC))
#>       covariance df      BIC
#> 1   unrestricted 16 2541.640
#> 2          equal 13 2568.425
#> 3       diagonal 14 2555.120
#> 4 diagonal_equal 12 2562.522
```

[`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)
is the likelihood ratio test of diagonal covariance matrices (seemingly
unrelated equations versus separate regressions):

``` r

sur_test(m2)
#> 
#>  Likelihood ratio test of diagonal error covariance matrices (diagonal
#>  vs unrestricted)
#> 
#> data:  m2
#> LR = 25.462, df = 2, p-value = 2.958e-06
#> sample estimates:
#> logLik_unrestricted     logLik_diagonal 
#>           -1222.888           -1235.620
```

## The class-membership model

`membership` is a one-sided formula for the logit of every non-reference
class, or a list with one formula per non-reference class. The reference
class (coefficients zero) is the last one unless `reference` says
otherwise.

``` r

m4 <- update(m2, reference = 1)
coef(m4, "membership")
#> Membership:Component2:(Intercept)           Membership:Component2:z 
#>                        -0.1348844                        -1.2028977
```

With three classes, each logit can have its own covariates:

``` r

lcsur(f, d, classes = 3, n_starts = 10,
      membership = list(Class1 = ~ z, Class2 = ~ 1))
```

The membership variables define which rows are complete even with one
class, so fits with different numbers of classes use the same rows.

## Panels and weights

With `group_var`, all rows of a unit belong to the same class, and the
unit is the independent observation. Membership variables must then be
constant within units. `weights` are frequency weights by default; for
survey (sampling) weights use `weight_type = "sampling"`, which gives a
pseudo-likelihood with robust standard errors.

``` r

m5 <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example, classes = 2,
            membership = ~ z, group_var = "id", n_starts = 3, seed = 1)
nobs(m5)
#> [1] 200
```

## Serial correlation

Without further structure, the rows of a unit are independent given its
class. With `time_var` (the period of each row), a unit’s errors follow
a first-order autoregression within its class, with one autocorrelation
per equation and class. The likelihood is exact: a unit’s first observed
period comes from the stationary distribution (Beach and MacKinnon 1978;
Parks 1967), and a period that follows a gap of several periods uses the
matching power of the autocorrelation, so a unit’s periods need not be
consecutive. The class covariance is then that of the innovations. The
consumer units of `ce_budget` are interviewed in up to four quarters:

``` r

m_ar <- lcsur(list(w_food ~ log_exp + log_size,
                   w_housing ~ log_exp + log_size),
              ce_budget, classes = 1, group_var = "cu",
              time_var = "interview")
coef(m_ar, block = "ar")
#>    Component1:rho:w_food Component1:rho:w_housing 
#>                0.5619443                0.5488422
```

## Missing responses

By default a row with a missing response is dropped. With
`missing = "mar"` it keeps its observed responses: it contributes the
marginal density of the observed ones in each class (with the random
parameters, if any, integrated over its observed rows), and the EM
imputes the conditional moments of the missing ones. This is maximum
likelihood when the responses are missing at random given the observed
data. Complete-case estimates are biased when missingness depends on an
observed response correlated with the missing one. Rows with a missing
regressor or membership variable are still dropped.
`predict(type = "impute")` returns the conditional means of the missing
responses given the observed ones, averaged over the class posteriors.

``` r

dm <- lcsur_example
dm$y2[c(2, 5, 9)] <- NA
m6 <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), dm, classes = 1,
            group_var = "id", missing = "mar")
predict(m6, newdata = dm[1:10, ], type = "impute")[c(2, 5, 9), ]
#>             y1        y2
#> [1,] -2.656912  2.048318
#> [2,] -2.894067  1.904036
#> [3,]  3.425337 -2.495520
```

## Heavy-tailed classes

Outlying rows pull normal mixtures toward extra classes or inflated
covariances. `family = "cn"` gives each class a contaminated normal
error: a proportion `alpha` of its rows has its covariance inflated by
`eta` (Mazza and Punzo 2020; Perrone and Soffritti 2023). `family = "t"`
gives each class a multivariate t error with `df` degrees of freedom
(Peel and McLachlan 2000). Both are estimated for each class. With
contaminated normal classes, `predict(type = "outlier")` (or the
`.outlier` column of
[`augment()`](https://generics.r-lib.org/reference/augment.html)) gives
each row’s posterior probability of being contaminated.

``` r

dc <- lcsur_example
bad <- c(3, 50, 101, 140, 175)
dc$y1[bad] <- dc$y1[bad] + 8
m7 <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), dc, classes = 2,
            membership = ~ z, group_var = "id", family = "cn",
            n_starts = 3, seed = 1)
coef(m7, block = "tail")
#> Component1:alpha   Component1:eta Component2:alpha   Component2:eta 
#>      0.016066664     18.524111457      0.004355883     55.920157864
round(predict(m7, type = "outlier")[bad], 3)
#> [1] 1 1 1 1 1
```

On the travel data
([`?nhts_travel`](https://jwood-iastate.github.io/flexSUR/reference/nhts_travel.md)),
a contaminated normal error flags adults whose distance or time is
unusual given the regressors, for example a day with one very long trip:

``` r

f_nhts <- list(log_miles ~ worker + driver + rural,
               log_minutes ~ worker + rail)
m_n <- lcsur(f_nhts, nhts_travel, classes = 1, group_var = "household")
m_cn <- lcsur(f_nhts, nhts_travel, classes = 1, group_var = "household",
              family = "cn")
coef(m_cn, block = "tail")
#> Component1:alpha   Component1:eta 
#>        0.1158089        8.2850602
c(normal = logLik(m_n), cn = logLik(m_cn))
#>    normal        cn 
#> -6492.725 -6084.722
sum(predict(m_cn, type = "outlier") > 0.5)
#> [1] 189
```

## Skewed classes

When the errors within a class are skewed, a normal mixture adds classes
to absorb the asymmetry. `family = "sn"` gives each class a multivariate
skew-normal error and `family = "st"` a skew-t error (Azzalini and Dalla
Valle 1996; Azzalini and Capitanio 2003), in the restricted form of Pyne
et al. (2009): the errors of a row in class k are `delta_k |U0| + U1`
(divided by the square root of a gamma variable for the skew-t), with
one half-normal variable `U0` shared by the equations, so `delta_k`
(block `"skew"` of [`coef()`](https://rdrr.io/r/stats/coef.html)) sets
the skewness of each equation. The coefficients are those of the
location, the class mean is the location plus a shift in the direction
of `delta_k`, and [`predict()`](https://rdrr.io/r/stats/predict.html)
and [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) give means.
ECM uses the closed-form conditional expectations of the latent
variables (Lin 2009, 2010; Lee and McLachlan 2014). Trip distances are
skewed to the left even on the log scale:

``` r

m_sn <- lcsur(f_nhts, nhts_travel, classes = 1, group_var = "household",
              family = "sn")
coef(m_sn, block = "skew")
#>   Component1:delta:log_miles Component1:delta:log_minutes 
#>                   -1.2979228                   -0.1134994
c(normal = BIC(m_n), skew_normal = BIC(m_sn))
#>      normal skew_normal 
#>    13058.58    12473.97
```

## Covariance families

Besides `"unrestricted"`, `"equal"`, `"diagonal"` and
`"diagonal_equal"`, `covariance` takes the three-letter codes of the
eigen-decomposition families (Celeux and Govaert 1995), which constrain
the volume, shape and orientation of each class’s error covariance
(equal, variable or the identity): for example `"VEV"` (variable volume
and orientation, common shape) or `"EVE"` (common volume and
orientation, variable shape). Compare them by BIC. The spherical
families and those that share only the shape or only the orientation
depend on the units of the responses, so rescale equations measured in
different units first.

``` r

m9 <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example, classes = 2,
            membership = ~ z, group_var = "id", covariance = "VEV",
            n_starts = 3, seed = 1)
c(VEV = BIC(m9), unrestricted = BIC(m5))
#>          VEV unrestricted 
#>     3527.544     3532.768
```

## Cluster-weighted covariates

When the classes differ in their covariate profiles, `cw_formula` gives
selected continuous covariates a normal distribution in each class, so
they inform membership along with the responses (Diani et al. 2022;
Perrone and Soffritti 2024). Predictions for units without responses
then use the class probabilities given these covariates.

``` r

m8 <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example, classes = 2,
            membership = ~ z, group_var = "id", cw_formula = ~ x1 + x2,
            n_starts = 3, seed = 1)
coef(m8, block = "cw")
#>   Component1:CW:mean:x1   Component1:CW:mean:x2   Component2:CW:mean:x1 
#>            0.0885187367            0.0007842542           -0.0156769469 
#>   Component2:CW:mean:x2 Component1:CW:Psi:x1:x1 Component1:CW:Psi:x1:x2 
#>           -0.1359469414            1.0155817042           -0.0229197637 
#> Component1:CW:Psi:x2:x2 Component2:CW:Psi:x1:x1 Component2:CW:Psi:x1:x2 
#>            0.9008197472            1.1645873308            0.0471722989 
#> Component2:CW:Psi:x2:x2 
#>            0.9320908843
head(class_probs(m8))
#>     Class 1   Class 2
#> 1 0.6991671 0.3008329
#> 2 0.6020926 0.3979074
#> 3 0.3044884 0.6955116
#> 4 0.6263037 0.3736963
#> 5 0.5354080 0.4645920
#> 6 0.6947887 0.3052113
```

## Smooth terms

Smooth functions of the regressors enter the equations as in generalized
additive models, with the `s()`, `te()`, `ti()` and `t2()` terms of the
mgcv package (which builds their bases; it must be installed). Each
class gets its own smooth and its own smoothing parameter, estimated by
the Fellner-Schall method (Wood and Fasiolo 2017) unless `sp` fixes it.
[`summary()`](https://rdrr.io/r/base/summary.html) reports each smooth
by its effective degrees of freedom (EDF) and a test that it is zero
(Wood 2013), and
[`smooth_estimates()`](https://jwood-iastate.github.io/flexSUR/reference/smooth_estimates.md)
evaluates the smooths with confidence bands. Here the effect of `x1` is
linear in both classes, so the smooths use few effective degrees of
freedom (a straight line has one):

``` r

m10 <- lcsur(list(y1 = y1 ~ s(x1, k = 5), y2 = y2 ~ x2 + x3), d,
             classes = 2, membership = ~ z, n_starts = 3, seed = 1)
m10$smooth$table[, c("class", "term", "edf", "lambda", "p.value")]
#>     class  term      edf lambda      p.value
#> 1 Class 1 s(x1) 1.834715  1.801 3.742012e-13
#> 2 Class 2 s(x1) 1.001583   2626 1.941785e-14
head(smooth_estimates(m10, n = 20, seed = 1))
#> # A tibble: 6 × 11
#>   smooth        class equation term     x1 estimate std.error conf.low conf.high
#>   <chr>         <chr> <chr>    <chr> <dbl>    <dbl>     <dbl>    <dbl>     <dbl>
#> 1 Class1:y1:s(… Clas… y1       s(x1) -2.72   -1.17      0.347   -1.85     -0.486
#> 2 Class1:y1:s(… Clas… y1       s(x1) -2.44   -1.08      0.286   -1.64     -0.519
#> 3 Class1:y1:s(… Clas… y1       s(x1) -2.15   -0.993     0.229   -1.44     -0.544
#> 4 Class1:y1:s(… Clas… y1       s(x1) -1.87   -0.903     0.179   -1.25     -0.552
#> 5 Class1:y1:s(… Clas… y1       s(x1) -1.58   -0.808     0.139   -1.08     -0.536
#> 6 Class1:y1:s(… Clas… y1       s(x1) -1.30   -0.705     0.108   -0.917    -0.494
#> # ℹ 2 more variables: conf.low.sim <dbl>, conf.high.sim <dbl>
```

## Time-varying effects

`tv(x, time = t)` in a formula lets the effect of `x` change between the
periods of `t`, in the equation formulas, `class_formula` and the
membership formula, and `tv(1, time = t)` gives a time-varying
intercept. The `basis` sets what the coefficients mean: `"step"` (the
default) gives the first period’s effect and the change at each later
period, `"level"` one effect per period, `"hinge"` the trend breaks of
Shabab et al. (2026), and `"smooth"` a penalized spline in time
(`s(t, by = x)` of mgcv). The first three give the same fit.
[`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
reports the effect in each period with its standard error, and
[`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md)
tests whether the effects are equal in all periods and between adjacent
periods. Here the income effect on the food share stays the same across
the four interview quarters of `ce_budget`:

``` r

m_tv <- lcsur(list(w_food ~ tv(log_exp, time = interview) + log_size,
                   w_housing ~ log_exp + log_size),
              ce_budget, classes = 1, group_var = "cu")
temporal_effects(m_tv)[, c("term", "period", "estimate", "std.error")]
#> # A tibble: 4 × 4
#>   term    period estimate std.error
#>   <chr>   <chr>     <dbl>     <dbl>
#> 1 log_exp 1       -0.0681   0.00254
#> 2 log_exp 2       -0.0681   0.00254
#> 3 log_exp 3       -0.0682   0.00253
#> 4 log_exp 4       -0.0679   0.00253
temporal_tests(m_tv)[, c("test", "statistic", "df", "p.value")]
#> # A tibble: 4 × 4
#>   test      statistic    df p.value
#>   <chr>         <dbl> <dbl>   <dbl>
#> 1 all equal    0.468      3   0.926
#> 2 2 vs 1       0.0276     1   0.978
#> 3 3 vs 2      -0.119      1   0.905
#> 4 4 vs 3       0.640      1   0.522
```

In a panel the whole unit belongs to one class, so a
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) term
in the membership formula needs a time variable that is constant within
units (such as the period a unit entered the sample).

## Variable selection within classes

`penalty = "lasso"` (Tibshirani 1996) or `"adaptive"` (Zou 2006) adds an
L1 penalty on the regression coefficients of the classes (not the
intercepts), which sets some of them exactly to zero, class by class
(Khalili and Chen 2007; Städler et al. 2010). The regression step of ECM
solves the penalized problem by coordinate descent (Friedman et al.
2010). With `lambda = NULL` the penalty level is chosen by BIC over a
grid (`n_lambda` values in
[`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)),
and the path is kept in `lasso$path`. Standard errors are those of the
nonzero coefficients given the selection. Here every equation gets all
three regressors, of which the data use only some:

``` r

m11 <- lcsur(list(y1 = y1 ~ x1 + x2 + x3, y2 = y2 ~ x1 + x2 + x3), d,
             classes = 2, membership = ~ z, n_starts = 3, seed = 1,
             penalty = "adaptive", control = lcsur_control(n_lambda = 8))
m11$lasso$zero
#> [1] "Component1:y1:x2" "Component1:y1:x3" "Component1:y2:x1" "Component2:y1:x2"
#> [5] "Component2:y1:x3" "Component2:y2:x1" "Component2:y2:x3"
m11$lasso$path[, c("lambda", "nonzero", "BIC", "selected")]
#>        lambda nonzero      BIC selected
#> 1  0.07266416      11 2578.876    FALSE
#> 2  0.19493583      10 2573.204    FALSE
#> 3  0.52295354       8 2562.599    FALSE
#> 4  1.40292526       5 2546.701     TRUE
#> 5  3.76362170       5 2547.454    FALSE
#> 6 10.09665211       5 2552.977    FALSE
#> 7 27.08624617       5 2599.833    FALSE
#> 8 72.66415871       0 2852.474    FALSE
```

## Two vocabularies

[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
takes `components` and `mixing_formula` instead of `classes` and
`membership`; everything else is the same. Parameter names always use
`Component<k>`.

## References

Azzalini, Adelchi, and Antonella Capitanio. 2003. “Distributions
Generated by Perturbation of Symmetry with Emphasis on a Multivariate
Skew *t*-Distribution.” *Journal of the Royal Statistical Society:
Series B (Statistical Methodology)* 65 (2): 367–89.
<https://doi.org/10.1111/1467-9868.00391>.

Azzalini, Adelchi, and Alessandra Dalla Valle. 1996. “The Multivariate
Skew-Normal Distribution.” *Biometrika* 83 (4): 715–26.
<https://doi.org/10.1093/biomet/83.4.715>.

Beach, Charles M., and James G. MacKinnon. 1978. “A Maximum Likelihood
Procedure for Regression with Autocorrelated Errors.” *Econometrica* 46
(1): 51–58. <https://doi.org/10.2307/1913644>.

Celeux, Gilles, and Gérard Govaert. 1995. “Gaussian Parsimonious
Clustering Models.” *Pattern Recognition* 28 (5): 781–93.
<https://doi.org/10.1016/0031-3203(94)00125-6>.

DeSarbo, Wayne S., and William L. Cron. 1988. “A Maximum Likelihood
Methodology for Clusterwise Linear Regression.” *Journal of
Classification* 5 (2): 249–82. <https://doi.org/10.1007/BF01897167>.

Diani, Cecilia, Giuliano Galimberti, and Gabriele Soffritti. 2022.
“Multivariate Cluster-Weighted Models Based on Seemingly Unrelated
Linear Regression.” *Computational Statistics & Data Analysis* 171:
107451. <https://doi.org/10.1016/j.csda.2022.107451>.

Friedman, Jerome, Trevor Hastie, and Robert Tibshirani. 2010.
“Regularization Paths for Generalized Linear Models via Coordinate
Descent.” *Journal of Statistical Software* 33 (1): 1–22.
<https://doi.org/10.18637/jss.v033.i01>.

Khalili, Abbas, and Jiahua Chen. 2007. “Variable Selection in Finite
Mixture of Regression Models.” *Journal of the American Statistical
Association* 102 (479): 1025–38.
<https://doi.org/10.1198/016214507000000590>.

Lee, Sharon, and Geoffrey J. McLachlan. 2014. “Finite Mixtures of
Multivariate Skew *t*-Distributions: Some Recent and New Results.”
*Statistics and Computing* 24 (2): 181–202.
<https://doi.org/10.1007/s11222-012-9362-4>.

Lin, Tsung-I. 2009. “Maximum Likelihood Estimation for Multivariate Skew
Normal Mixture Models.” *Journal of Multivariate Analysis* 100 (2):
257–65. <https://doi.org/10.1016/j.jmva.2008.04.010>.

Lin, Tsung-I. 2010. “Robust Mixture Modeling Using Multivariate Skew *t*
Distributions.” *Statistics and Computing* 20 (3): 343–56.
<https://doi.org/10.1007/s11222-009-9128-9>.

Mazza, Angelo, and Antonio Punzo. 2020. “Mixtures of Multivariate
Contaminated Normal Regression Models.” *Statistical Papers* 61 (2):
787–822. <https://doi.org/10.1007/s00362-017-0964-y>.

Parks, Richard W. 1967. “Efficient Estimation of a System of Regression
Equations When Disturbances Are Both Serially and Contemporaneously
Correlated.” *Journal of the American Statistical Association* 62 (318):
500–509. <https://doi.org/10.1080/01621459.1967.10482923>.

Peel, David, and Geoffrey J. McLachlan. 2000. “Robust Mixture Modelling
Using the t Distribution.” *Statistics and Computing* 10 (4): 339–48.
<https://doi.org/10.1023/A:1008981510081>.

Perrone, Gabriele, and Gabriele Soffritti. 2023. “Seemingly Unrelated
Clusterwise Linear Regression for Contaminated Data.” *Statistical
Papers* 64: 883–921. <https://doi.org/10.1007/s00362-022-01344-6>.

Perrone, Gabriele, and Gabriele Soffritti. 2024. “Parsimonious Seemingly
Unrelated Contaminated Normal Cluster-Weighted Models.” *Journal of
Classification* 41 (3): 533–67.
<https://doi.org/10.1007/s00357-023-09458-8>.

Pyne, Saumyadipta, Xinli Hu, Kui Wang, et al. 2009. “Automated
High-Dimensional Flow Cytometric Data Analysis.” *Proceedings of the
National Academy of Sciences* 106 (21): 8519–24.
<https://doi.org/10.1073/pnas.0903028106>.

Shabab, Kazi Redwan, Tanmoy Bhowmik, Mohamed H. Zaki, and Naveen Eluru.
2026. “A Joint Count and Generalized Ordered Fractional Split Approach
for Addressing Temporal Instability in Road Safety Analysis.” *Analytic
Methods in Accident Research* 51: 100440.
<https://doi.org/10.1016/j.amar.2026.100440>.

Städler, Nicolas, Peter Bühlmann, and Sara van de Geer. 2010.
“\\\ell_1\\-Penalization for Mixture Regression Models.” *TEST* 19 (2):
209–56. <https://doi.org/10.1007/s11749-010-0197-z>.

Tibshirani, Robert. 1996. “Regression Shrinkage and Selection via the
Lasso.” *Journal of the Royal Statistical Society: Series B
(Methodological)* 58 (1): 267–88.
<https://doi.org/10.1111/j.2517-6161.1996.tb02080.x>.

Wood, Simon N. 2013. “On p-Values for Smooth Components of an Extended
Generalized Additive Model.” *Biometrika* 100 (1): 221–28.
<https://doi.org/10.1093/biomet/ass048>.

Wood, Simon N., and Matteo Fasiolo. 2017. “A Generalized Fellner-Schall
Method for Smoothing Parameter Optimization with Application to Tweedie
Location, Scale and Shape Models.” *Biometrics* 73 (4): 1071–81.
<https://doi.org/10.1111/biom.12666>.

Zou, Hui. 2006. “The Adaptive Lasso and Its Oracle Properties.” *Journal
of the American Statistical Association* 101 (476): 1418–29.
<https://doi.org/10.1198/016214506000000735>.
