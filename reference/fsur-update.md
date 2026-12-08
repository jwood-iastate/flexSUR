# Update, formulas, terms, data and confidence intervals of LC-SUR models

[`update()`](https://rdrr.io/r/stats/update.html) refits a model with
changed arguments, as
[`stats::update()`](https://rdrr.io/r/stats/update.html); models fitted
through tidymodels
([`lcsur_reg()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_reg.md))
are refitted with their stored training data.
[`formula()`](https://rdrr.io/r/stats/formula.html) returns the
equations, [`terms()`](https://rdrr.io/r/stats/terms.html) the terms of
each equation by class, and
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html) the rows of
the stored data used in the fit.
[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald intervals
from [`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html).

## Usage

``` r
# S3 method for class 'fsur'
update(object, formula., ..., evaluate = TRUE)

# S3 method for class 'fsur'
formula(x, ...)

# S3 method for class 'fsur'
terms(x, ...)

# S3 method for class 'fsur'
model.frame(formula, ...)

# S3 method for class 'fsur'
confint(object, parm, level = 0.95, block = "all", ...)
```

## Arguments

- object, formula, x:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- formula.:

  new equations: a formula for a model with one equation (updated with
  [`stats::update.formula()`](https://rdrr.io/r/stats/update.formula.html)),
  otherwise the new list of equations.

- ...:

  [`update()`](https://rdrr.io/r/stats/update.html): arguments to
  change; otherwise not used.

- evaluate:

  if `FALSE`, return the call instead of the model.

- parm:

  the parameters (names or positions; default all of `block`).

- level:

  the confidence level.

- block:

  the block of parameters, as in
  [`coef.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fsur-methods.md).

## Value

[`update()`](https://rdrr.io/r/stats/update.html): the refitted model
(or the call). [`formula()`](https://rdrr.io/r/stats/formula.html): a
named list of formulas. [`terms()`](https://rdrr.io/r/stats/terms.html):
a list by class (`Component<k>`) of lists of terms by equation.
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html): a data
frame. [`confint()`](https://rdrr.io/r/stats/confint.html): a matrix
with columns for the lower and upper limits.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)

## Examples

``` r
fit <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
             nhts_travel, classes = 1, group_var = "household")
formula(fit)
#> $log_miles
#> log_miles ~ worker + driver
#> <environment: 0x5c719e559098>
#> 
#> $log_minutes
#> log_minutes ~ worker
#> <environment: 0x5c719e559098>
#> 
confint(fit, block = "regression")
#>                                         2.5 %    97.5 %
#> Component1:log_miles:(Intercept)   1.92043582 2.2392795
#> Component1:log_miles:worker        0.13294737 0.3511343
#> Component1:log_miles:driver        0.51178512 0.8049601
#> Component1:log_minutes:(Intercept) 3.94970326 4.0712035
#> Component1:log_minutes:worker      0.06802815 0.2159232
fit2 <- update(fit, covariance = "diagonal")
logLik(fit2)
#> 'log Lik.' -7623.165 (df=7)
```
