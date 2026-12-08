# Summary of an LC-SUR model

Coefficient tables with standard errors, z statistics and p-values, the
error covariance and correlation matrices of each class, the membership
logit, fit statistics and a summary of the starts.

## Usage

``` r
# S3 method for class 'fsur'
summary(object, ...)

# S3 method for class 'summary.fsur'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- ...:

  not used.

- x:

  a `summary.fsur` object.

- digits:

  number of significant digits to print.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html): an object of class
`summary.fsur`, a list with `call`, `coefficients` (a data frame with
one row per parameter: `term`, `block`, `component`, `equation`,
`variable`, `estimate`, `std.error`, `statistic`, `p.value`, `shared`,
`dependent`, `zero` (set to zero by `penalty`, with no standard error)),
`rows` (the rows of each class's equation tables), `classes` (the class
sizes and flags), `Sigma` and `correlation` (lists by class), `fit`
(log-likelihood, df, AIC, BIC, ICL, entropy, relative entropy, number of
units), `starts` (number of starts and how many reached the best
log-likelihood), `rpar` (the
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
of a model with random parameters, else `NULL`) and `rpar_info`, `lasso`
(with `penalty`: the penalty, `lambda`, how it was chosen, the penalized
coefficients, those set to zero and the path), `warnings`, `vcov_type`,
`converged`, `reference` and the specification (`spec`).
[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

## Details

The printed summary has, for each class, its label, its share (the mean
prior probability and the posterior share), flags for a small class and
for an error covariance at an eigenvalue bound, one coefficient table
per equation, and the error covariance and correlation matrices. Then
come the membership logit (log-odds of each class against the reference
class), the fit statistics and the number of starts that reached the
best log-likelihood. Warnings are listed at the end: small classes, an
observed information that is not positive definite, a design that is
rank deficient within a class, a covariance at an eigenvalue bound, a
ridge in the membership step, and non-convergence. Variances and
covariances get standard errors but no z tests, since a test of a
variance against zero is not standard. With random parameters, each
class also gets a table of their means and SDs (from
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md))
and, when they are correlated, their correlation matrix; SDs at the
boundary are flagged and listed in the warnings.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`coef.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fsur-methods.md),
[`vcov.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fsur-methods.md)

## Examples

``` r
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
summary(fit)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(log_miles ~ worker + driver + rural, log_minutes ~ 
#>       worker + rail), data = nhts_travel, classes = 2, membership = ~hh_vehicles, 
#>       group_var = "household", n_starts = 2, seed = 1)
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
#> Best log-likelihood reached by 2 of 2 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
