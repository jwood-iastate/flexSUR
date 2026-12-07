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
`dependent`), `rows` (the rows of each class's equation tables),
`classes` (the class sizes and flags), `Sigma` and `correlation` (lists
by class), `fit` (log-likelihood, df, AIC, BIC, ICL, entropy, relative
entropy, number of units), `starts` (number of starts and how many
reached the best log-likelihood), `rpar` (the
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
of a model with random parameters, else `NULL`) and `rpar_info`,
`warnings`, `vcov_type`, `converged`, `reference` and the specification
(`spec`). [`print()`](https://rdrr.io/r/base/print.html) returns `x`
invisibly.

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
set.seed(4)
n <- 200
d <- data.frame(x = rnorm(n), z = rnorm(n))
cl <- ifelse(runif(n) < plogis(d$z), 1, 2)
d$y1 <- ifelse(cl == 1, 1 + d$x, -2 - d$x) + rnorm(n, sd = 0.5)
d$y2 <- ifelse(cl == 1, 0, 2) + 0.5 * d$x + rnorm(n, sd = 0.5)
fit <- lcsur(list(y1 = y1 ~ x, y2 = y2 ~ x), d, classes = 2,
             membership = ~ z, n_starts = 4, seed = 1)
summary(fit)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(y1 = y1 ~ x, y2 = y2 ~ x), data = d, classes = 2, 
#>       membership = ~z, n_starts = 4, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 200 units
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.526, posterior share 0.526) ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.99459    0.04494   22.13   <2e-16 ***
#> x            1.11323    0.04314   25.80   <2e-16 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.07266    0.04732  -1.536    0.125    
#> x            0.55655    0.04548  12.236   <2e-16 ***
#> Error covariance:
#>         y1      y2
#> y1 0.20700 0.04854
#> y2 0.04854 0.23060
#> Error correlation:
#>       y1    y2
#> y1 1.000 0.222
#> y2 0.222 1.000
#> 
#> == Class 2 (prior share 0.474, posterior share 0.474) ==
#> Equation y1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -2.02248    0.05004  -40.42   <2e-16 ***
#> x           -1.00154    0.05712  -17.54   <2e-16 ***
#> Equation y2:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  2.02062    0.05290  38.201   <2e-16 ***
#> x            0.57144    0.06038   9.465   <2e-16 ***
#> Error covariance:
#>          y1       y2
#> y1  0.23180 -0.04817
#> y2 -0.04817  0.25800
#> Error correlation:
#>        y1     y2
#> y1  1.000 -0.197
#> y2 -0.197  1.000
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.1820     0.1574   1.157    0.247    
#> z             1.0572     0.1947   5.430 5.65e-08 ***
#> 
#> Log-likelihood: -387.9578 (df = 16)
#> AIC: 807.9157   BIC: 860.6887   ICL: 862.0121
#> Entropy: 0.6617   relative entropy: 0.9952
#> Best log-likelihood reached by 4 of 4 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
