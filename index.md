# flexSUR

flexSUR estimates latent class (finite mixture) seemingly unrelated
regression models: several continuous outcomes, each with its own
regression equation and regressors, whose errors are correlated within
each latent class. Specifically:

- **Equations** can differ by outcome and by class, with coefficients
  shared across classes, linear restrictions, smooth terms (`s()`,
  `te()`) as in generalized additive models, and effects that change
  over time ([`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html)); lasso
  or adaptive lasso penalties select the regressors of each class.
- **Error covariances** can be unrestricted, equal across classes,
  diagonal, or any of the 14 eigen-decomposition families (as `"VEV"`);
  the errors can be normal, contaminated normal, multivariate t,
  skew-normal or skew-t within each class, with per-row outlier
  probabilities for contaminated normal classes.
- **Class membership** follows a multinomial logit on concomitant
  variables, which can differ by class and change over time;
  cluster-weighted covariates can also inform it through their own
  distribution in each class.
- **Random parameters**: coefficients can also vary randomly across
  units within classes. Normal ones are integrated out exactly;
  lognormal, triangular, uniform and gamma ones use maximum simulated
  likelihood with Halton draws.
- **Special cases**: with one class there are no latent classes, and the
  model is an ordinary SUR system or, with random parameters, a
  random-parameters SUR: the natural baselines for a latent class model.
- **Panels, weights and missing responses**: units with several rows (a
  unit’s rows share its class, and their errors can follow a first-order
  autoregression within it), frequency or sampling weights, and
  responses missing at random within a row.
- **Inference**: observed-information, robust, cluster-robust and
  bootstrap standard errors; likelihood ratio tests (including boundary
  cases); a parametric bootstrap test for the number of classes.
- **Prediction**: predictions with prior or posterior class
  probabilities and marginal or conditional random parameters,
  unit-level coefficients, residual diagnostics, simulation and marginal
  effects.
- **Tidy output**:
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`glance()`](https://generics.r-lib.org/reference/glance.html) and
  [`augment()`](https://generics.r-lib.org/reference/augment.html)
  methods, and a parsnip model
  ([`lcsur_reg()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_reg.md))
  for tidymodels.

Estimation is by maximum likelihood with an ECM algorithm from many
starts (optionally on several cores), followed by direct maximization.
The model extends the seemingly unrelated clusterwise linear regression
of Galimberti and Soffritti (2020,
<https://doi.org/10.1007/s11634-019-00369-4>).

## Installation

Requires the package `flexCore`. This can be installed from
[flexCore](https://github.com/jwood-iastate/flexCore) with:

``` r

# install.packages("remotes")
remotes::install_github("jwood-iastate/flexCore")
```

You can install the development version of flexSUR from
[GitHub](https://github.com/jwood-iastate/flexSUR) with:

``` r

# install.packages("remotes")
remotes::install_github("jwood-iastate/flexSUR")
```

The package contains C++ code, so installing it from source needs a
compiler toolchain:

- **Windows**: [Rtools](https://cran.r-project.org/bin/windows/Rtools/),
  the version that matches your version of R.
- **macOS**: the Xcode Command Line Tools, installed with
  `xcode-select --install` in a terminal.
- **Linux**: a C++ compiler, usually there already (on Debian and
  Ubuntu, the `r-base-dev` package provides it).

`pkgbuild::check_build_tools(debug = TRUE)` checks that R can find the
tools.

The documentation is at <https://jwood-iastate.github.io/flexSUR/>.

## Example

`nhts_travel` holds the daily distance and travel time (both logged) of
2,547 adults in 1,500 households of the 2025 National Household Travel
Survey. Each equation has its own regressors, the adults of a household
share a class, and class membership depends on the number of household
vehicles:

``` r

library(flexSUR)
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             data = nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 5, seed = 1)
summary(fit)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(log_miles ~ worker + driver + rural, log_minutes ~ 
#>       worker + rail), data = nhts_travel, classes = 2, membership = ~hh_vehicles, 
#>       group_var = "household", n_starts = 5, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.716, posterior share 0.716) ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.09387    0.07476  41.383  < 2e-16 ***
#> worker       0.15216    0.05492   2.771  0.00559 ** 
#> driver       0.05211    0.06027   0.865  0.38727    
#> rural        0.23852    0.02576   9.260  < 2e-16 ***
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  4.18108    0.03647 114.640  < 2e-16 ***
#> worker       0.06716    0.04133   1.625    0.104    
#> rail         0.10140    0.02033   4.988 6.09e-07 ***
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      0.9940      0.6841
#> log_minutes    0.6841      0.5671
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.911
#> log_minutes     0.911       1.000
#> 
#> == Class 2 (prior share 0.284, posterior share 0.284) ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.8855     0.1539   5.753 8.78e-09 ***
#> worker        0.3677     0.1206   3.048   0.0023 ** 
#> driver        0.6101     0.1492   4.089 4.33e-05 ***
#> rural         0.1521     0.1556   0.978   0.3282    
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.51521    0.07833  44.878   <2e-16 ***
#> worker       0.24272    0.09398   2.583   0.0098 ** 
#> rail         0.18096    0.08303   2.179   0.0293 *  
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      1.8280      0.8412
#> log_minutes    0.8412      1.2090
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.566
#> log_minutes     0.566       1.000
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.07390    0.16453  -0.449    0.653    
#> hh_vehicles  0.52933    0.07913   6.689 2.24e-11 ***
#> 
#> Log-likelihood: -5710.199 (df = 22)
#> AIC: 11464.4   BIC: 11581.29   ICL: 12245.17
#> Entropy: 331.9   relative entropy: 0.6807
#> Best log-likelihood reached by 5 of 5 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

[`summary()`](https://rdrr.io/r/base/summary.html) gives each class’s
equations, error covariance and correlation, its prior share (from the
membership model) and posterior share (from the data), then the
membership logit and the information criteria. Posterior class
probabilities and predictions:

``` r

head(class_probs(fit, conditioning = "posterior"))
#>     Class 1     Class 2
#> 1 0.9764747 0.023525258
#> 2 0.9420919 0.057908120
#> 3 0.5393782 0.460621817
#> 4 0.9969300 0.003069967
#> 5 0.9221355 0.077864469
#> 6 0.8515757 0.148424274
head(predict(fit, newdata = nhts_travel[1:3, ]))
#>      log_miles log_minutes
#> [1,]  2.907920    4.237930
#> [2,]  2.907920    4.237930
#> [3,]  2.741294    4.190233
```

A second real dataset, `ce_budget` (budget shares of consumer units over
up to four quarterly interviews, 2025 Consumer Expenditure Survey),
suits random parameters, and `lcsur_example` is a simulated panel with a
known truth. Their help pages show example fits.

## One class: SUR and random-parameters SUR

With `classes = 1` there are no latent classes and no membership model:
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
fits an ordinary SUR system by maximum likelihood (iterated feasible
GLS), and adding `rpar_formula` gives a random-parameters SUR, in which
chosen coefficients vary across the units of a panel. These one-class
models are the natural baselines for a latent class model, fitted with
the same function and compared with the same tools
([`select_classes()`](https://jwood-iastate.github.io/flexSUR/reference/select_classes.md),
[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html)):

``` r

sur <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             data = nhts_travel, classes = 1, group_var = "household")
summary(sur)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(log_miles ~ worker + driver + rural, log_minutes ~ 
#>       worker + rail), data = nhts_travel, classes = 1, group_var = "household")
#> 1 class, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Standard errors: hessian
#> 
#> == Class 1 ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  2.06704    0.08029  25.745  < 2e-16 ***
#> worker       0.26433    0.05514   4.794 1.63e-06 ***
#> driver       0.58332    0.07365   7.920 2.37e-15 ***
#> rural        0.34690    0.04259   8.145 3.78e-16 ***
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.98350    0.03157 126.163  < 2e-16 ***
#> worker       0.13834    0.03778   3.662 0.000251 ***
#> rail         0.12824    0.02773   4.624 3.77e-06 ***
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      1.6830      0.8836
#> log_minutes    0.8836      0.7973
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.763
#> log_minutes     0.763       1.000
#> 
#> Log-likelihood: -6492.725 (df = 10)
#> AIC: 13005.45   BIC: 13058.58   ICL: 13058.58
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
c(SUR = BIC(sur), "LC-SUR" = BIC(fit))
#>      SUR   LC-SUR 
#> 13058.58 11581.29
```

The two classes fit far better than the single SUR system. The pooled
error correlation of distance and time (0.76) mixes a class in which the
two move almost together (0.91) with one in which they are looser
(0.57).

## tidymodels

[`lcsur_reg()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_reg.md)
is a parsnip model specification, so LC-SUR models fit into tidymodels
workflows. The number of classes is its main argument (and can be
tuned); every other argument of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
is an engine argument, with equation-specific regressors in `equations`.
In a workflow, the panel identifier and the membership covariates must
be predictors, so they reach the model:

``` r

library(parsnip)
library(workflows)

spec <- lcsur_reg(classes = 2) |>
  set_engine("flexSUR",
             equations = list(log_miles ~ worker + driver + rural,
                              log_minutes ~ worker + rail),
             membership = ~ hh_vehicles, group_var = "household",
             n_starts = 5, seed = 1)

wf <- workflow() |>
  add_variables(outcomes = c(log_miles, log_minutes),
                predictors = c(worker, driver, rural, rail, hh_vehicles,
                               household)) |>
  add_model(spec)

wf_fit <- fit(wf, data = nhts_travel)
predict(wf_fit, new_data = nhts_travel[1:3, ])
#> # A tibble: 3 × 2
#>   .pred_log_miles .pred_log_minutes
#>             <dbl>             <dbl>
#> 1            2.91              4.24
#> 2            2.91              4.24
#> 3            2.74              4.19
```

The fitted model is the same as `fit` above, and its tidy summary is one
row per parameter:

``` r

fit_engine <- extract_fit_engine(wf_fit)
all.equal(coef(fit_engine), coef(fit))
#> [1] TRUE
head(tidy(fit_engine)[, c("term", "estimate", "std.error", "p.value")])
#> # A tibble: 6 × 4
#>   term                               estimate std.error  p.value
#>   <chr>                                 <dbl>     <dbl>    <dbl>
#> 1 Component1:log_miles:(Intercept)     3.09      0.0748 0       
#> 2 Component1:log_miles:worker          0.152     0.0549 5.59e- 3
#> 3 Component1:log_miles:driver          0.0521    0.0603 3.87e- 1
#> 4 Component1:log_miles:rural           0.239     0.0258 2.04e-20
#> 5 Component1:log_minutes:(Intercept)   4.18      0.0365 0       
#> 6 Component1:log_minutes:worker        0.0672    0.0413 1.04e- 1
```

## Learning more

The vignettes cover getting started, specifying models, error
distributions within classes, smooth, time-varying and selected effects,
random parameters within classes, choosing the number of classes,
inference and prediction, numerical reliability, and the relation to
other software:

``` r

browseVignettes("flexSUR")
```
