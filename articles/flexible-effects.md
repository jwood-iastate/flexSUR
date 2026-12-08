# Smooth, time-varying and selected effects

The regression part of each class need not be a fixed set of linear
terms. This vignette covers three ways to make it more flexible, all of
them class by class: smooth functions of a regressor, effects that
change over time, and the selection of regressors by an L1 penalty.

``` r

library(flexSUR)
```

## Smooth terms

Smooth functions enter the equations as in generalized additive models,
with the `s()`, `te()`, `ti()` and `t2()` terms of the mgcv package,
which builds their bases (it must be installed). Each class gets its own
smooth and its own smoothing parameter, estimated by the Fellner-Schall
method (Wood and Fasiolo 2017) unless `sp` fixes it. The smoothing
parameter decides how wiggly the function may be; the effective degrees
of freedom (EDF) say what the data chose, 1 being a straight line.

Budget shares are often modeled as linear in the log of total spending,
as in the almost ideal demand system. The interviews of `ce_budget` let
the data say whether the grocery and housing shares of consumer units
follow that form:

``` r

f_lin <- list(w_food ~ log_exp + log_size,
              w_housing ~ log_exp + log_size + rural)
f_sm <- list(w_food ~ s(log_exp, k = 6) + log_size,
             w_housing ~ s(log_exp, k = 6) + log_size + rural)
m_lin <- lcsur(f_lin, ce_budget, classes = 1, group_var = "cu")
m_sm <- lcsur(f_sm, ce_budget, classes = 1, group_var = "cu")
c(linear = BIC(m_lin), smooth = BIC(m_sm))
#>    linear    smooth 
#> -8004.087 -8102.672
m_sm$smooth$table[, c("term", "equation", "edf", "lambda", "p.value")]
#>         term  equation      edf lambda       p.value
#> 1 s(log_exp)    w_food 4.831182  7.105 5.038286e-188
#> 2 s(log_exp) w_housing 3.003628  82.91  5.346640e-08
```

[`summary()`](https://rdrr.io/r/base/summary.html) reports each smooth
by its EDF and a test that it is zero (Wood 2013). Both shares bend: the
EDFs are well above one, and BIC prefers the smooth model.
[`smooth_estimates()`](https://jwood-iastate.github.io/flexSUR/reference/smooth_estimates.md)
evaluates the smooths on a grid with pointwise and simultaneous
confidence bands (the simultaneous ones cover the whole curve with the
stated probability). The smooths are centered, so they show the shape of
the effect, not its level:

``` r

se <- smooth_estimates(m_sm, term = "s(log_exp)", n = 50, seed = 1)
food <- se[se$equation == "w_food", ]
plot(food$log_exp, food$estimate, type = "l",
     ylim = range(food$conf.low.sim, food$conf.high.sim),
     xlab = "log total spending", ylab = "s(log_exp)",
     main = "Grocery share")
lines(food$log_exp, food$conf.low, lty = 2)
lines(food$log_exp, food$conf.high, lty = 2)
lines(food$log_exp, food$conf.low.sim, lty = 3)
lines(food$log_exp, food$conf.high.sim, lty = 3)
```

![](flexible-effects_files/figure-html/unnamed-chunk-4-1.png)

Over most of the range the grocery share falls as spending grows, as
Engel’s law says. Among the consumer units that spend least it rises
instead (where the data are sparse and the bands wide), which a straight
line in log spending cannot show.

Some notes on smooth terms:

- Any mgcv basis and smooth type works: `s(x, bs = "cr")`, tensor
  products `te(x, z)`, smooths by a factor (`s(x, by = f)`, one curve
  per level) and smooths of expressions such as `s(log(x))`. They are
  available in the equation formulas and `class_formula`, not in the
  membership formula.
- With more classes, each class has its own curve and smoothing
  parameter, so a class can be wiggly while another is linear.
- The covariance of the estimates is the Bayesian one of the penalized
  fit, which accounts for the smoothing bias; `stderr = "robust"` and
  `"cluster"` are built on it. The bootstrap is not available, because
  the smoothing parameters would have to be re-estimated in every
  replicate.
- `sp` fixes the smoothing parameters (one value, or one per penalty): a
  large value forces a nearly linear curve.

## Time-varying effects

`tv(x, time = t)` in a formula replaces the single coefficient of `x` by
one effect for each period of `t` (temporal instability). It works in
the equation formulas, `class_formula` and the membership formula, and
`tv(1, time = t)` gives a time-varying intercept, which in the
membership formula lets the class shares change between periods. The
periods are the distinct values of `t` in the estimation data.

The `basis` sets what the coefficients of a
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) term
mean:

| `basis` | coefficients | a zero coefficient means |
|----|----|----|
| `"step"` (default) | the first period’s effect, then the change at each later period (`x:t_step<k>`) | no change at that period |
| `"level"` | one effect per period (`x:t<k>`) | no effect in that period |
| `"hinge"` | trend breaks (Shabab et al. 2026) (`x:t_hinge<k>`) | the earlier trend continues |
| `"smooth"` | a penalized spline in time, `s(t, by = x)` | (no single coefficient) |

The step, level and hinge bases give the same fit and the same period
effects; only the meaning of the coefficients, and so of their tests,
differs. The smooth basis shrinks the path toward a straight line in
time, which helps with many periods.

Here are simulated data with two classes. In class 1 the slope of `x1`
rises after 2020; in class 2 it stays at 0.5. Class 1 also grows over
the five years.

``` r

set.seed(3)
n <- 1000
d <- data.frame(year = sample(2019:2023, n, TRUE), x1 = rnorm(n),
                x2 = rnorm(n))
cl <- ifelse(runif(n) < plogis(-0.8 + 0.4 * (d$year - 2019)), 1L, 2L)
b1 <- c(0.5, 0.5, 1, 1.25, 1.5)[d$year - 2018]
e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.4, 0.4, 1), 2))
d$y1 <- ifelse(cl == 1L, 2 + b1 * d$x1, -1 + 0.5 * d$x1) + 0.6 * e[, 1]
d$y2 <- ifelse(cl == 1L, 1 + d$x2, -1 - 0.5 * d$x2) + 0.6 * e[, 2]
```

The slope of `x1` varies by year in the first equation, and the class
shares vary by year through a time-varying intercept in the membership
logit:

``` r

m_tv <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 2,
              membership = ~ tv(1, time = year), n_starts = 3, seed = 1)
coef(m_tv)[grepl("year", names(coef(m_tv)))]
#>                       Component1:y1:x1:year2019 
#>                                     0.441939437 
#>                  Component1:y1:x1:year_step2020 
#>                                    -0.005688448 
#>                  Component1:y1:x1:year_step2021 
#>                                     0.549190280 
#>                  Component1:y1:x1:year_step2022 
#>                                     0.365956186 
#>                  Component1:y1:x1:year_step2023 
#>                                     0.153106616 
#>                       Component2:y1:x1:year2019 
#>                                     0.455794825 
#>                  Component2:y1:x1:year_step2020 
#>                                     0.090559753 
#>                  Component2:y1:x1:year_step2021 
#>                                    -0.067892875 
#>                  Component2:y1:x1:year_step2022 
#>                                     0.014018061 
#>                  Component2:y1:x1:year_step2023 
#>                                    -0.105935666 
#> Membership:Component1:(Intercept):year_step2020 
#>                                     0.028680749 
#> Membership:Component1:(Intercept):year_step2021 
#>                                     0.686252743 
#> Membership:Component1:(Intercept):year_step2022 
#>                                     0.095210198 
#> Membership:Component1:(Intercept):year_step2023 
#>                                     0.327454401
```

[`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
turns the coefficients into the effect in each period, with delta-method
standard errors and confidence intervals:

``` r

te <- temporal_effects(m_tv)
te[te$part == "equation", c("class", "period", "estimate", "std.error")]
#> # A tibble: 10 × 4
#>    class   period estimate std.error
#>    <chr>   <chr>     <dbl>     <dbl>
#>  1 Class 1 2019      0.442    0.0619
#>  2 Class 1 2020      0.436    0.0713
#>  3 Class 1 2021      0.985    0.0604
#>  4 Class 1 2022      1.35     0.0549
#>  5 Class 1 2023      1.50     0.0483
#>  6 Class 2 2019      0.456    0.0479
#>  7 Class 2 2020      0.546    0.0488
#>  8 Class 2 2021      0.478    0.0587
#>  9 Class 2 2022      0.492    0.0745
#> 10 Class 2 2023      0.387    0.0690
```

``` r

eq <- te[te$part == "equation", ]
yrs <- as.numeric(eq$period)
plot(yrs, eq$estimate, type = "n", ylim = range(eq$conf.low, eq$conf.high),
     xlab = "year", ylab = "effect of x1 on y1")
for (k in unique(eq$class)) {
  i <- eq$class == k
  lines(yrs[i], eq$estimate[i], type = "b", pch = 19,
        lty = match(k, unique(eq$class)))
  arrows(yrs[i], eq$conf.low[i], yrs[i], eq$conf.high[i], angle = 90,
         code = 3, length = 0.03)
}
legend("topleft", legend = unique(eq$class), lty = 1:2, pch = 19,
       bty = "n")
```

![](flexible-effects_files/figure-html/unnamed-chunk-8-1.png)

[`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md)
tests, for each class, equation and term, whether the effects are equal
in all periods (a joint Wald test) and whether they change between
adjacent periods. The slope changes in class 1 only, and the membership
logit of class 1 (relative to class 2, the reference) grows:

``` r

temporal_tests(m_tv)[, c("part", "class", "test", "statistic", "df",
                         "p.value")]
#> # A tibble: 15 × 6
#>    part       class   test         statistic    df  p.value
#>    <chr>      <chr>   <chr>            <dbl> <dbl>    <dbl>
#>  1 equation   Class 1 all equal     292.         4 5.80e-62
#>  2 equation   Class 1 2020 vs 2019   -0.0602     1 9.52e- 1
#>  3 equation   Class 1 2021 vs 2020    5.89       1 3.96e- 9
#>  4 equation   Class 1 2022 vs 2021    4.48       1 7.33e- 6
#>  5 equation   Class 1 2023 vs 2022    2.10       1 3.57e- 2
#>  6 equation   Class 2 all equal       3.95       4 4.13e- 1
#>  7 equation   Class 2 2020 vs 2019    1.32       1 1.87e- 1
#>  8 equation   Class 2 2021 vs 2020   -0.890      1 3.74e- 1
#>  9 equation   Class 2 2022 vs 2021    0.148      1 8.82e- 1
#> 10 equation   Class 2 2023 vs 2022   -1.04       1 2.96e- 1
#> 11 membership Class 1 all equal      47.5        4 1.22e- 9
#> 12 membership Class 1 2020 vs 2019    0.144      1 8.85e- 1
#> 13 membership Class 1 2021 vs 2020    3.39       1 6.94e- 4
#> 14 membership Class 1 2022 vs 2021    0.446      1 6.56e- 1
#> 15 membership Class 1 2023 vs 2022    1.51       1 1.32e- 1
```

The adjacent-period tests are several tests at once; `adjust` applies a
multiplicity correction such as `adjust = "holm"`. `term` selects terms
and `vcov` takes another covariance matrix, such as
`vcov(m_tv, type = "robust")`.

The level basis gives the same fit, with one coefficient per year:

``` r

m_lev <- update(m_tv, formula = list(y1 ~ tv(x1, time = year,
                                             basis = "level"),
                                     y2 ~ x2))
c(step = logLik(m_tv), level = logLik(m_lev))
#>      step     level 
#> -2361.579 -2361.579
```

Predictions for new data use the periods of the fit. A period that was
not in the data is an error, unless the term was written with
`new_time = "nearest"`, which uses the effect of the nearest period (for
example, the last year’s effect for a forecast):

``` r

m_near <- lcsur(list(y1 ~ tv(x1, time = year, new_time = "nearest"),
                     y2 ~ x2), d, classes = 2,
                membership = ~ tv(1, time = year, new_time = "nearest"),
                n_starts = 3, seed = 1)
predict(m_near, data.frame(year = 2024, x1 = 1, x2 = 0))
#>            y1        y2
#> [1,] 2.182151 0.3491998
```

The smooth basis is written the same way. It is not run here, to keep
this vignette fast:

``` r

lcsur(list(y1 ~ tv(x1, time = year, basis = "smooth"), y2 ~ x2), d,
      classes = 2, membership = ~ tv(1, time = year), n_starts = 3,
      seed = 1)
```

Some notes on time-varying effects:

- In a panel (`group_var`) the whole unit belongs to one class, so a
  [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) term
  in the membership formula needs a time variable that is constant
  within units, such as the year a unit entered the sample.
- A variable should appear either alone or in
  [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md), not
  both: its first-period column would duplicate it.
- [`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
  summarizes
  [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md)
  terms on their own. For an interaction, write the product inside
  [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md), as
  `tv(x * z, time = t)`.
- [`marginal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/marginal_effects.md)
  leaves out the time variables of
  [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md)
  terms, because the effects change in steps between periods; the period
  effects are what
  [`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
  reports.

## Variable selection within classes

When the candidate regressors are many, an L1 penalty selects those each
class needs. `penalty = "lasso"` (Tibshirani 1996) or `"adaptive"` (Zou
2006) penalizes the regression coefficients of the classes (not the
intercepts, smooth terms or coefficients in `restrictions`), which sets
some of them exactly to zero, class by class (Khalili and Chen 2007;
Städler et al. 2010). The lasso weights each coefficient by the standard
deviation of its regressor; the adaptive lasso by one over its
unpenalized estimate, which shrinks large effects less. The regression
step of ECM solves the penalized problem exactly by coordinate descent
(Friedman et al. 2010), so the algorithm stays monotone.

With `lambda = NULL` (the default) the penalty level is chosen by BIC
over a grid of `n_lambda` values
([`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)),
with the number of nonzero coefficients in the degrees of freedom.
Because the penalized likelihood of a mixture is not concave, the grid
is fitted from both ends, the unpenalized fit and the fit with every
penalized coefficient at zero, and the better fit is kept at each value.
The path is in `lasso$path` and the coefficients set to zero in
`lasso$zero`.

In the simulated data below, `x3` matters in the second equation of
class 1 only, and `x1` and `x2` each matter in one equation; every
equation is given all three:

``` r

beta <- list(
  Class1 = list(y1 = c("(Intercept)" = -1, x1 = 0.5),
                y2 = c("(Intercept)" = 1, x2 = 1, x3 = 0.8)),
  Class2 = list(y1 = c("(Intercept)" = 1.5, x1 = 0.5),
                y2 = c("(Intercept)" = -1, x2 = -0.5, x3 = 0)))
ds <- sim_lcsur(n = 400, beta = beta, seed = 2,
                membership = c("(Intercept)" = 0.2, z = 1))
m_las <- lcsur(list(y1 = y1 ~ x1 + x2 + x3, y2 = y2 ~ x1 + x2 + x3), ds,
               classes = 2, membership = ~ z, n_starts = 3, seed = 1,
               penalty = "adaptive",
               control = lcsur_control(n_lambda = 5))
m_las$lasso$zero
#> [1] "Component1:y1:x2" "Component1:y1:x3" "Component1:y2:x1" "Component2:y1:x2"
#> [5] "Component2:y1:x3" "Component2:y2:x1" "Component2:y2:x3"
m_las$lasso$path[, c("lambda", "nonzero", "BIC", "selected")]
#>        lambda nonzero      BIC selected
#> 1  0.07266416      11 2578.876    FALSE
#> 2  0.40862059       9 2568.226    FALSE
#> 3  2.29784246       5 2546.905     TRUE
#> 4 12.92171773       5 2557.185    FALSE
#> 5 72.66415871       0 2852.474    FALSE
```

The penalty removes the regressors that the simulation left out, and in
the second equation keeps `x3` in class 1 only. On real data, the same
tools choose among the household characteristics of `ce_budget` for the
grocery and housing shares:

``` r

f_cand <- list(
  w_food ~ log_exp + log_size + children + earners + vehicles + age_ref +
    college + rural,
  w_housing ~ log_exp + log_size + children + earners + vehicles +
    age_ref + college + rural)
m_ce <- lcsur(f_cand, ce_budget, classes = 1, group_var = "cu",
              penalty = "adaptive", control = lcsur_control(n_lambda = 6))
m_ce$lasso$zero
#>  [1] "Component1:w_food:children"    "Component1:w_food:vehicles"   
#>  [3] "Component1:w_food:age_ref"     "Component1:w_food:rural"      
#>  [5] "Component1:w_housing:log_exp"  "Component1:w_housing:children"
#>  [7] "Component1:w_housing:earners"  "Component1:w_housing:age_ref" 
#>  [9] "Component1:w_housing:college"  "Component1:w_housing:rural"
plot(log(m_ce$lasso$path$lambda), m_ce$lasso$path$BIC, type = "b",
     xlab = "log(lambda)", ylab = "BIC")
```

![](flexible-effects_files/figure-html/unnamed-chunk-14-1.png)

Some notes on the penalty:

- The standard errors are those of the nonzero coefficients given the
  selection. They ignore the uncertainty of the selection itself, so
  treat them as descriptive.
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) give the zeros no
  standard error.
- A fixed `lambda` skips the grid; `lambda_min_ratio` in
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)
  sets its lower end.
- The penalty is not available with the bootstrap,
  `algorithm = "direct"`, or lognormal or gamma random parameters.

## References

Friedman, Jerome, Trevor Hastie, and Robert Tibshirani. 2010.
“Regularization Paths for Generalized Linear Models via Coordinate
Descent.” *Journal of Statistical Software* 33 (1): 1–22.
<https://doi.org/10.18637/jss.v033.i01>.

Khalili, Abbas, and Jiahua Chen. 2007. “Variable Selection in Finite
Mixture of Regression Models.” *Journal of the American Statistical
Association* 102 (479): 1025–38.
<https://doi.org/10.1198/016214507000000590>.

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
