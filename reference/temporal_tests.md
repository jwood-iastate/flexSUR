# Tests of time-varying effects

Wald tests of whether the effect of each
[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md) term
changes over time, for each class and equation (and the membership
logit): a joint test that the effects are equal in all periods, and a
test of each change between adjacent periods. The tests concern the
period effects, so they are the same for every basis.

## Usage

``` r
temporal_tests(object, term = NULL, vcov = NULL, adjust = "none", ...)

# Default S3 method
temporal_tests(object, term = NULL, vcov = NULL, adjust = "none", ...)

# S3 method for class 'fsur'
temporal_tests(object, term = NULL, vcov = NULL, adjust = "none", ...)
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

- vcov:

  optional covariance matrix of the coefficients, such as
  `vcov(object, type = "robust")`; `vcov(object)` by default.

- adjust:

  p-value adjustment for the adjacent-period tests (see
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)); none by
  default.

- ...:

  not used.

## Value

A tibble with columns `part`, `class`, `equation`, `term`, `test`
(`"all equal"` or the pair of periods), `estimate` (the change, for
adjacent periods), `std.error`, `statistic` (\\\chi^2\\ for the joint
test, \\z\\ otherwise), `df` and `p.value`.

## Details

The joint test uses the generalized inverse of the covariance of the
changes, with the degrees of freedom its rank (for a smooth, the changes
between adjacent periods are linear in fewer coefficients than there are
periods).

## References

Shabab KR, Bhowmik T, Zaki MH, Eluru N (2026). “A joint count and
generalized ordered fractional split approach for addressing temporal
instability in road safety analysis.” *Analytic Methods in Accident
Research*, **51**, 100440.
[doi:10.1016/j.amar.2026.100440](https://doi.org/10.1016/j.amar.2026.100440)
.

## See also

[`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md),
[`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)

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
temporal_tests(fit)
#> # A tibble: 3 × 10
#>   part    class equation term  test  estimate std.error statistic    df  p.value
#>   <chr>   <chr> <chr>    <chr> <chr>    <dbl>     <dbl>     <dbl> <dbl>    <dbl>
#> 1 equati… Clas… y1       x1    all …   NA        NA         92.6      2 7.71e-21
#> 2 equati… Clas… y1       x1    2020…    0.579     0.119      4.88     1 1.04e- 6
#> 3 equati… Clas… y1       x1    2021…    0.592     0.129      4.58     1 4.70e- 6
# }
```
