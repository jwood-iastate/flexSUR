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

## Covariance families and non-normal errors

Besides the four structures above, `covariance` takes the three-letter
codes of the eigen-decomposition families (Celeux and Govaert 1995) (as
`"VEV"` or `"VVE"`), which constrain the volume, shape and orientation
of each class covariance. `family` sets the shape of the error
distribution within the classes: `"normal"` (default), the heavy-tailed
`"cn"` (contaminated normal, with each row’s probability of being an
outlier; Mazza and Punzo (2020); Perrone and Soffritti (2023)) and `"t"`
(Peel and McLachlan 2000), and the skewed `"sn"` (skew-normal) and
`"st"` (skew-t) (Azzalini and Capitanio 2003; Pyne et al. 2009).
Non-normal errors within a class are a common reason for spurious extra
classes.
[`vignette("error-distributions")`](https://jwood-iastate.github.io/flexSUR/articles/error-distributions.md)
describes them all, with examples on the travel data.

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

## Smooth, time-varying and selected effects

Three tools make the equations of each class more flexible; they are
described with examples in
[`vignette("flexible-effects")`](https://jwood-iastate.github.io/flexSUR/articles/flexible-effects.md):

- **Smooth terms**: `s()`, `te()`, `ti()` and `t2()` of the mgcv package
  (which must be installed) give penalized smooth functions of
  regressors, with a curve and a smoothing parameter for each class
  (Wood and Fasiolo 2017).
  [`smooth_estimates()`](https://jwood-iastate.github.io/flexSUR/reference/smooth_estimates.md)
  evaluates them with confidence bands.
- **Time-varying effects**: `tv(x, time = t)` gives `x` one effect per
  period of `t`, in the equations, `class_formula` and the membership
  formula (where `tv(1, time = t)` lets the class shares change over
  time).
  [`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
  and
  [`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md)
  report and test the period effects (Shabab et al. 2026).
- **Variable selection**: `penalty = "lasso"` (Tibshirani 1996) or
  `"adaptive"` (Zou 2006) sets some coefficients of each class exactly
  to zero, with the penalty level chosen by BIC (Khalili and Chen 2007;
  Städler et al. 2010).

For example, a smooth effect of `x1` in the first equation, a change in
the effect of `x2` after the first half of the sample, and a lasso
penalty, all at once:

``` r

d$half <- rep(1:2, length.out = nrow(d))
lcsur(list(y1 = y1 ~ s(x1, k = 5) + x2 + x3,
           y2 = y2 ~ tv(x2, time = half) + x3),
      d, classes = 2, membership = ~ z, penalty = "lasso", seed = 1)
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

Khalili, Abbas, and Jiahua Chen. 2007. “Variable Selection in Finite
Mixture of Regression Models.” *Journal of the American Statistical
Association* 102 (479): 1025–38.
<https://doi.org/10.1198/016214507000000590>.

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

Wood, Simon N., and Matteo Fasiolo. 2017. “A Generalized Fellner-Schall
Method for Smoothing Parameter Optimization with Application to Tweedie
Location, Scale and Shape Models.” *Biometrics* 73 (4): 1071–81.
<https://doi.org/10.1111/biom.12666>.

Zou, Hui. 2006. “The Adaptive Lasso and Its Oracle Properties.” *Journal
of the American Statistical Association* 101 (476): 1418–29.
<https://doi.org/10.1198/016214506000000735>.
