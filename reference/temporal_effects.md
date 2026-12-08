# Period effects of time-varying terms

Computes the effect of each
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) term
in each period, for each class and equation (and the membership logit),
with its standard error from the covariance of the coefficients
(\\\mathrm{Var}(\hat\beta_t) = A V A^\top\\, where \\A\\ maps the basis
coefficients to the period effects) and pointwise confidence intervals.
The effects are the same for every basis; only the coefficients differ.

## Usage

``` r
temporal_effects(object, term = NULL, level = 0.95, vcov = NULL, ...)

# Default S3 method
temporal_effects(object, term = NULL, level = 0.95, vcov = NULL, ...)

# S3 method for class 'fsur'
temporal_effects(object, term = NULL, level = 0.95, vcov = NULL, ...)
```

## Arguments

- object:

  a model fitted by
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  with [`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md)
  terms.

- term:

  optional names of the varying variables (`"(Intercept)"` for
  `tv(1, ...)`); all by default.

- level:

  confidence level.

- vcov:

  optional covariance matrix of the coefficients, such as
  `vcov(object, type = "robust")`; `vcov(object)` by default.

- ...:

  not used.

## Value

A tibble with columns `part` (`"equation"` or `"membership"`), `class`
(the class label, or `"Shared"` for coefficients shared by the classes),
`equation` (`NA` for the membership logit), `term`, `time`, `basis`,
`period`, `estimate`, `std.error`, `conf.low` and `conf.high`.

## Details

Periods are summarized for
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) terms
on their own; a
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) term
in an interaction (such as `tv(x, time = t):z`) is not summarized (with
a warning): write the product inside
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md), as
`tv(x * z, time = t)`. For `tv(x, time, basis = "smooth")` the periods
are the distinct time values of the estimation data. Smooths written
directly with `s()` are not time-varying effects and are not reported.
Membership effects are on the logit scale, relative to the reference
class.

With smooth terms the covariance is the Bayesian one (see
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)),
and with `penalty = "lasso"` coefficients set to zero have no standard
error.

## References

Shabab KR, Bhowmik T, Zaki MH, Eluru N (2026). “A joint count and
generalized ordered fractional split approach for addressing temporal
instability in road safety analysis.” *Analytic Methods in Accident
Research*, **51**, 100440.
[doi:10.1016/j.amar.2026.100440](https://doi.org/10.1016/j.amar.2026.100440)
.

## See also

[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md),
[`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 300
d <- data.frame(year = sample(2019:2021, n, TRUE), x1 = rnorm(n),
                x2 = rnorm(n))
b <- c(`2019` = 0.5, `2020` = 1, `2021` = 1.5)[as.character(d$year)]
e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
d$y1 <- 1 + b * d$x1 + e[, 1]
d$y2 <- -1 + 0.5 * d$x2 + e[, 2]
fit <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
temporal_effects(fit)
#> # A tibble: 3 × 11
#>   part     class   equation term  time  basis period estimate std.error conf.low
#>   <chr>    <chr>   <chr>    <chr> <chr> <chr> <chr>     <dbl>     <dbl>    <dbl>
#> 1 equation Class 1 y1       x1    year  step  2019      0.416    0.0788    0.262
#> 2 equation Class 1 y1       x1    year  step  2020      0.995    0.0887    0.821
#> 3 equation Class 1 y1       x1    year  step  2021      1.59     0.0933    1.40 
#> # ℹ 1 more variable: conf.high <dbl>
# }
```
