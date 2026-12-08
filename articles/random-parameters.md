# Random parameters within classes

Latent classes describe heterogeneity as a few discrete types. Random
parameters describe it as continuous variation of a coefficient across
units. flexSUR combines the two: within each class, chosen coefficients
vary across units around the class mean (Greene and Hensher 2013;
Mannering et al. 2016).

``` r

library(flexSUR)
```

## The model

For unit \\u\\ at occasion \\t\\ in class \\k\\, \\y\_{ut} =
X\_{utk}\beta_k + Z\_{utk} b_u + e\_{ut}, \qquad b_u \sim N(0,
\Omega_k), \quad e\_{ut} \sim N(0, \Sigma_k),\\ so each class is a
multivariate linear mixed model (Laird and Ware 1982; Verbeke and
Lesaffre 1996; Celeux et al. 2005). The random terms are given by
`rpar_formula`, a list of one-sided formulas by equation; their means
are the ordinary coefficients in
[`coef()`](https://rdrr.io/r/stats/coef.html) and their scales are the
parameters `Component<k>:SD:<equation>:<term>`.

Random parameters need repeated observations of a unit (`group_var`).
Without a panel, a random intercept is not identified, and random slopes
are identified only through the heteroskedasticity they create (the
package warns). They need normal errors within the classes (the default
`family = "normal"`).

## Normal random parameters: the analytic engine

In `lcsur_example` the slope of `x1` in `y1` varies across the units of
class 1 (SD 0.4) but not in class 2. `class_rpar` sets class-specific
random terms; `list(Class2 = NULL)` removes them from class 2.

``` r

f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
fit0 <- lcsur(f, lcsur_example, classes = 2, membership = ~ z,
              group_var = "id", n_starts = 2, seed = 1)
fit_rp <- lcsur(f, lcsur_example, classes = 2, membership = ~ z,
                group_var = "id", rpar_formula = list(y1 = ~ x1),
                class_rpar = list(Class2 = NULL), n_starts = 2, seed = 1)
coef(fit_rp, "rpar")
#> Component1:SD:y1:x1 
#>           0.4229535
```

Normal random parameters are integrated out exactly: the class density
of a unit is that of a linear mixed model, computed with the Woodbury
and determinant identities instead of the unit’s full covariance matrix.
The test of a zero SD is on the boundary of the parameter space, so
[`anova()`](https://rdrr.io/r/stats/anova.html) uses the 50:50 mixture
of \\\chi^2_0\\ and \\\chi^2_1\\ (Self and Liang 1987; Stram and Lee
1994):

``` r

anova(fit0, fit_rp)
#> Likelihood ratio tests of nested LC-SUR models
#> 
#>        df logLik  AIC    BIC     LR Df    p.value reference
#> fit0   16  -1724 3480 3532.8                              1
#> fit_rp 17  -1718 3470 3526.1 12.009  1 0.00026478         2
```

[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
describes the distribution of each random coefficient (mean, SD,
quantiles, share positive) with delta-method standard errors:

``` r

rpar_summary(fit_rp)$terms
#>   component   label equation term distribution location location_se     scale
#> 1         1 Class 1       y1   x1       normal 0.559947  0.07242208 0.4229535
#>     scale_se     mean    mean_se        sd      sd_se   median  median_se
#> 1 0.08396294 0.559947 0.07242208 0.4229535 0.08396294 0.559947 0.07242208
#>          p05    p05_se      p95    p95_se share_positive share_positive_se
#> 1 -0.1357495 0.1568414 1.255644 0.1550408      0.9072315        0.05242799
#>   at_boundary
#> 1       FALSE
```

## Unit-level coefficients and predictions

[`unit_coefs()`](https://jwood-iastate.github.io/flexSUR/reference/unit_coefs.md)
gives the posterior mean and SD of each unit’s coefficients given its
responses, by class and averaged over the classes with the unit’s
posterior probabilities:

``` r

uc <- unit_coefs(fit_rp)
head(uc[uc$term == "x1" & uc$equation == "y1" & uc$class == "Overall", ])
#>     unit   class equation term   estimate   std.dev posterior
#> 201    1 Overall       y1   x1  0.0877678 0.3218512         1
#> 202    2 Overall       y1   x1  0.4915507 0.4092329         1
#> 203    3 Overall       y1   x1 -1.0518001 0.0000000         1
#> 204    4 Overall       y1   x1 -1.0518001 0.0000000         1
#> 205    5 Overall       y1   x1  0.3629354 0.3227142         1
#> 206    6 Overall       y1   x1 -1.0518001 0.0000000         1
```

Predictions integrate the random parameters out (`random = "marginal"`,
for new units) or use their posterior (`random = "conditional"`, for
units whose responses are known):

``` r

nd <- lcsur_example[lcsur_example$id == 1, ]
predict(fit_rp, nd, conditioning = "posterior")
#>             y1       y2
#> [1,] -1.109941 1.959833
#> [2,] -2.672484 1.795220
#> [3,] -1.870552 1.478003
predict(fit_rp, nd, conditioning = "posterior", random = "conditional")
#>             y1       y2
#> [1,] -1.865681 1.959833
#> [2,] -2.110599 1.795220
#> [3,] -1.984901 1.478003
```

## Correlated random parameters

`correlated = TRUE` gives each class a full covariance matrix of its
random terms, parametrized by its Cholesky factor
(`Component<k>:Chol:<eq>:<term>|<eq>:<term>`); `"within_equation"`
correlates only the terms of the same equation. `shared_rpar = TRUE`
gives all classes the same \\\Omega\\ (their means still differ).

``` r

lcsur(f, data, classes = 2, group_var = "id",
      rpar_formula = list(y1 = ~ x1, y2 = ~ x2), correlated = TRUE)
```

## Other distributions: the simulation engine

`rpardists` sets the distribution of each term, with the codes and
parametrizations of flexCountReg (Wood and Basulto-Elias 2026): `"n"`
(normal), `"ln"` (lognormal, \\\exp(\beta + \sigma Z)\\, always
positive), `"t"` (triangular), `"u"` (uniform) and `"g"` (gamma).
Non-normal terms use maximum simulated likelihood with randomized Halton
draws (Bhat 2001; Train 2009).

``` r

d <- sim_lcsur(n = 150, n_per_unit = 4, classes = 1, seed = 5,
  beta = list(Class1 = list(y1 = c("(Intercept)" = 1, x1 = 0.2),
                            y2 = c("(Intercept)" = 0, x2 = -0.5))),
  rpar = list(Class1 = list(y1 = c(x1 = 0.4))),
  rpardists = c("y1:x1" = "ln"))
fit_ln <- lcsur(f, d, classes = 1, group_var = "id",
                rpar_formula = list(y1 = ~ x1),
                rpardists = c("y1:x1" = "ln"), rpar_draws = 100, seed = 1)
rpar_summary(fit_ln)$terms
#>   component   label equation term distribution location location_se    scale
#> 1         1 Class 1       y1   x1    lognormal 0.143762  0.05541786 0.436114
#>     scale_se   mean    mean_se        sd      sd_se   median  median_se
#> 1 0.03756306 1.2698 0.06227251 0.5811829 0.05530208 1.154609 0.06398598
#>         p05     p05_se      p95    p95_se share_positive share_positive_se
#> 1 0.5635035 0.05750237 2.365775 0.1372186              1                 0
#>   at_boundary
#> 1       FALSE
```

The simulated log-likelihood is biased downward for a finite number of
draws.
[`check_draws()`](https://jwood-iastate.github.io/flexSUR/reference/check_draws.md)
refits with more (and new) draws and reports how much the results move;
if they move by more than you can accept, increase `rpar_draws`.

``` r

check_draws(fit_ln, multiplier = 2, seed = 1)
#> Simulation check: 100 -> 200 draws (new draw seed)
#> Log-likelihood: -1719.479212 -> -1719.479657 (change -0.0004453)
#> Largest relative change: estimates 0.01991, standard errors 0.003357
```

The draws come from a seed derived from `seed` and stored in the fit, so
the same call reproduces the same draws and estimates.

### Correlated non-normal terms

With `correlated = TRUE` (or `"within_equation"`), non-normal terms are
correlated through a Gaussian copula. Correlated latent normals \\e =
L_k z\\, with covariance \\\Omega_k = L_k L_k'\\ and scales \\\sigma_q =
\sqrt{\Omega\_{k,qq}}\\, are mapped to each term’s distribution: a
lognormal coefficient is \\\exp(\beta_q + e_q)\\, and the triangular,
uniform and gamma ones are their quantile functions at \\\Phi(e_q /
\sigma_q)\\. Each coefficient keeps the marginal distribution it has
without correlation. When all the terms are normal this is the
correlated normal model, and with a diagonal \\L_k\\ it is the
uncorrelated one. The estimated correlations are those of the latent
normals.
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
also reports the correlations of the coefficients themselves
(`cor_coef`, computed by quadrature). They are smaller in absolute value
whenever a term is not normal.

``` r

d <- sim_lcsur(n = 120, n_per_unit = 4, classes = 1, seed = 8,
  beta = list(Class1 = list(y1 = c("(Intercept)" = 1, x1 = 0.5),
                            y2 = c("(Intercept)" = 0, x2 = log(0.5)))),
  rpar = list(Class1 = list(y1 = c(x1 = 1), y2 = c(x2 = 0.5))),
  rpardists = c("y1:x1" = "t", "y2:x2" = "ln"),
  rpar_cor = list(matrix(c(1, 0.7, 0.7, 1), 2)))
fit_cop <- lcsur(f, d, classes = 1, group_var = "id",
                 rpar_formula = list(y1 = ~ x1, y2 = ~ x2),
                 rpardists = c("y1:x1" = "t", "y2:x2" = "ln"),
                 correlated = TRUE, rpar_draws = 50, seed = 1)
rpar_summary(fit_cop)$Omega$Component1[c("cor", "cor_coef")]
#> $cor
#>           y1:x1     y2:x2
#> y1:x1 1.0000000 0.6348433
#> y2:x2 0.6348433 1.0000000
#> 
#> $cor_coef
#>           y1:x1     y2:x2
#> y1:x1 1.0000000 0.5555708
#> y2:x2 0.5555708 1.0000000
```

## Heterogeneity in the means

Observed heterogeneity in a random coefficient is an interaction: with
`y1 ~ x1 + x1:w` and `rpar_formula = list(y1 = ~ x1)`, the mean of the
slope of `x1` is \\\beta\_{x1} + \beta\_{x1:w} w\\ and the random term
varies around it.

## Heterogeneity in the variances

The spread of the random coefficients can also depend on unit-level
variables. With `het_var_formula = ~ w`, the scales (SDs or Cholesky
factors) of all random terms of class \\k\\ are multiplied by
\\\exp(s_u'\phi_k)\\, so that \\\Omega\_{uk} = \exp(2
s_u'\phi_k)\\\Omega_k\\ (the `het_var_formula` of flexCountReg). The
reported scales are those of a unit with \\s_u = 0\\, so centering the
variables makes them those of an average unit. The coefficients
`Component<k>:HetVar:<w>` are ordinary parameters with Wald tests;
`phi = 0` is the homogeneous model. In the example data the spread of
the `x1` slope does not depend on `z`:

``` r

fit_hv <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
                classes = 1, group_var = "id",
                rpar_formula = list(y1 = ~ x1), het_var_formula = ~ z)
coef(fit_hv, block = "hetvar")
#> Component1:HetVar:z 
#>         -0.07366678
sqrt(diag(vcov(fit_hv, block = "hetvar")))
#> Component1:HetVar:z 
#>           0.1176708
```

## A real panel: budget shares

`ce_budget` follows 1,000 consumer units of the 2025 Consumer
Expenditure Interview Survey over two to four quarterly interviews
([`?ce_budget`](https://jwood-iastate.github.io/flexSUR/reference/ce_budget.md)).
Its equations are budget shares (groceries, housing and transportation)
on log total spending and household size, as in an almost ideal demand
system. The slope on log total spending says how a share changes as the
budget grows; letting it vary across consumer units, and correlate
across the grocery and housing equations, is a natural extension:

``` r

f_ce <- list(w_food ~ log_exp + log_size,
             w_housing ~ log_exp + log_size + rural,
             w_transport ~ log_exp + log_size + vehicles)
ce0 <- lcsur(f_ce, ce_budget, classes = 1, group_var = "cu")
ce1 <- lcsur(f_ce, ce_budget, classes = 1, group_var = "cu",
             rpar_formula = list(w_food = ~ log_exp,
                                 w_housing = ~ log_exp),
             correlated = TRUE, seed = 1)
anova(ce0, ce1)
#> Likelihood ratio tests of nested LC-SUR models
#> 
#> A conservative p-value: random-parameter variances on the boundary; see boot_lrt().
#> 
#>     df logLik    AIC    BIC     LR Df     p.value reference
#> ce0 17 6065.7 -12098 -12014                               1
#> ce1 20 6474.7 -12909 -12811 817.83  3 5.8783e-177         2
```

With one class, `ce0` is an ordinary SUR system and `ce1` a
random-parameters SUR.
[`summary()`](https://rdrr.io/r/base/summary.html) shows the means of
the random slopes among the coefficients, then their SDs and
correlation:

``` r

summary(ce1)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f_ce, data = ce_budget, classes = 1, group_var = "cu", 
#>       rpar_formula = list(w_food = ~log_exp, w_housing = ~log_exp), correlated = TRUE, 
#>       seed = 1)
#> 1 class, 3 equations, covariance "unrestricted", 1000 units (2451 rows)
#> Standard errors: hessian
#> Random parameters: normal, correlated; analytic engine (exact likelihood)
#> 
#> == Class 1 ==
#> Equation w_food:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.687079   0.027837   24.68   <2e-16 ***
#> log_exp     -0.058716   0.003001  -19.56   <2e-16 ***
#> log_size     0.039656   0.004353    9.11   <2e-16 ***
#> Equation w_housing:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.544459   0.045695  11.915  < 2e-16 ***
#> log_exp     -0.015508   0.004921  -3.151  0.00162 ** 
#> log_size    -0.061713   0.007193  -8.580  < 2e-16 ***
#> rural       -0.033532   0.017583  -1.907  0.05652 .  
#> Equation w_transport:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.209795   0.033747  -6.217 5.08e-10 ***
#> log_exp      0.032771   0.003669   8.931  < 2e-16 ***
#> log_size    -0.005319   0.004818  -1.104     0.27    
#> vehicles     0.009307   0.001786   5.210 1.89e-07 ***
#> Random parameters:
#>                       Mean Std. Error       SD Std. Error
#> w_food:log_exp    -0.05872   0.003001 0.006067  0.0002213
#> w_housing:log_exp -0.01551   0.004921 0.009841  0.0003289
#> Random-parameter correlation:
#>                   w_food:log_exp w_housing:log_exp
#> w_food:log_exp             1.000            -0.253
#> w_housing:log_exp         -0.253             1.000
#> Error covariance:
#>                w_food w_housing w_transport
#> w_food       0.003650 -0.001617   -0.000839
#> w_housing   -0.001617  0.010980   -0.005336
#> w_transport -0.000839 -0.005336    0.013240
#> Error correlation:
#>             w_food w_housing w_transport
#> w_food       1.000    -0.255      -0.121
#> w_housing   -0.255     1.000      -0.443
#> w_transport -0.121    -0.443       1.000
#> 
#> Log-likelihood: 6474.66 (df = 20)
#> AIC: -12909.32   BIC: -12811.17   ICL: -12811.17
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
gives the distribution of each random term:

``` r

rpar_summary(ce1)$terms[, c("equation", "term", "mean", "sd", "p05",
                            "p95")]
#>    equation    term        mean          sd         p05           p95
#> 1    w_food log_exp -0.05871604 0.006066982 -0.06869534 -0.0487367468
#> 2 w_housing log_exp -0.01550810 0.009840632 -0.03169450  0.0006782998
rpar_summary(ce1)$Omega$Component1$cor
#>                   w_food:log_exp w_housing:log_exp
#> w_food:log_exp         1.0000000        -0.2531387
#> w_housing:log_exp     -0.2531387         1.0000000
```

The unit-level slopes combine the population distribution with each
unit’s interviews:

``` r

uc <- unit_coefs(ce1)
summary(uc$estimate[uc$equation == "w_food" & uc$term == "log_exp"])
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -0.08506 -0.06182 -0.05961 -0.05872 -0.05662 -0.02605
```

Classes and random slopes combine: the call below (not run here, it
takes about 15 seconds) fits two classes of consumer units with
membership depending on age, each with its own distribution of the
grocery slope.

``` r

ce2 <- lcsur(f_ce, ce_budget, classes = 2, membership = ~ age_first,
             group_var = "cu", rpar_formula = list(w_food = ~ log_exp),
             n_starts = 3, seed = 1)
```

## Latent classes or random parameters?

Both describe unobserved heterogeneity, and with few observations per
unit they can mimic each other: several classes approximate a continuous
distribution, and a wide random-parameter distribution can absorb
distinct groups. Compare the candidates with BIC
([`vignette("choosing-classes")`](https://jwood-iastate.github.io/flexSUR/articles/choosing-classes.md))
and look at the substance: classes differ in all their coefficients,
covariance matrices and membership, while a random parameter spreads one
coefficient. Scenario S10 of the validation study
([`vignette("numerical-reliability")`](https://jwood-iastate.github.io/flexSUR/articles/numerical-reliability.md))
reports how often BIC and ICL pick the true model when the data come
from one structure and the other is also fitted.

``` r

c(K2 = BIC(fit0), K2_random_x1 = BIC(fit_rp))
#>           K2 K2_random_x1 
#>     3532.768     3526.058
```

## References

Bhat, Chandra R. 2001. “Quasi-Random Maximum Simulated Likelihood
Estimation of the Mixed Multinomial Logit Model.” *Transportation
Research Part B: Methodological* 35 (7): 677–93.
<https://doi.org/10.1016/S0191-2615(00)00014-X>.

Celeux, Gilles, Olivier Martin, and Christian Lavergne. 2005. “Mixture
of Linear Mixed Models for Clustering Gene Expression Profiles from
Repeated Microarray Experiments.” *Statistical Modelling* 5 (3): 243–67.
<https://doi.org/10.1191/1471082X05st096oa>.

Greene, William H., and David A. Hensher. 2013. “Revealing Additional
Dimensions of Preference Heterogeneity in a Latent Class Mixed
Multinomial Logit Model.” *Applied Economics* 45 (14): 1897–902.
<https://doi.org/10.1080/00036846.2011.650325>.

Laird, Nan M., and James H. Ware. 1982. “Random-Effects Models for
Longitudinal Data.” *Biometrics* 38 (4): 963–74.
<https://doi.org/10.2307/2529876>.

Mannering, Fred L., Venky Shankar, and Chandra R. Bhat. 2016.
“Unobserved Heterogeneity and the Statistical Analysis of Highway
Accident Data.” *Analytic Methods in Accident Research* 11: 1–16.
<https://doi.org/10.1016/j.amar.2016.04.001>.

Self, Steven G., and Kung-Yee Liang. 1987. “Asymptotic Properties of
Maximum Likelihood Estimators and Likelihood Ratio Tests Under
Nonstandard Conditions.” *Journal of the American Statistical
Association* 82 (398): 605–10. <https://doi.org/10.2307/2289471>.

Stram, Daniel O., and Jae Won Lee. 1994. “Variance Components Testing in
the Longitudinal Mixed Effects Model.” *Biometrics* 50 (4): 1171–77.
<https://doi.org/10.2307/2533455>.

Train, Kenneth E. 2009. *Discrete Choice Methods with Simulation*. 2nd
ed. Cambridge University Press.
<https://doi.org/10.1017/CBO9780511805271>.

Verbeke, Geert, and Emmanuel Lesaffre. 1996. “A Linear Mixed-Effects
Model with Heterogeneity in the Random-Effects Population.” *Journal of
the American Statistical Association* 91 (433): 217–21.
<https://doi.org/10.2307/2291398>.

Wood, Jonathan, and Guillermo Basulto-Elias. 2026. *flexCountReg:
Estimation of a Variety of Count Regression Models*.
<https://github.com/jwood-iastate/flexCountReg>.
