# Time-varying effects in model formulas

`tv()` lets the effect of a variable change over time (temporal
instability). Used in a formula of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
or
[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
`tv(x, time = year)` replaces the single coefficient of `x` by one
effect for each value of `year`, parameterized by a basis chosen for the
question being asked. It can be used in the equation formulas, in
`class_formula` and in the membership formula, and `tv(1, time = year)`
gives a time-varying intercept.

## Usage

``` r
tv(
  x,
  time,
  basis = c("step", "level", "hinge", "smooth"),
  levels = NULL,
  new_time = c("error", "nearest"),
  ...
)
```

## Arguments

- x:

  the numeric variable whose effect varies, or `1` for the intercept.

- time:

  the time variable (numeric, such as a year, or a factor). Its distinct
  values in the estimation data define the periods, in increasing order
  (factor level order for a factor).

- basis:

  how the period effects \\\beta_t\\ are parameterized:

  `"step"` (default)

  :   the effect in the first period and the change at each later
      period: \\\beta_t = \beta_1 + \sum\_{k=2}^t \Delta_k\\. A zero
      change \\\Delta_k\\ means equal effects in periods \\k-1\\ and
      \\k\\. Columns `x:time<first>` and `x:time_step<k>`.

  `"level"`

  :   a separate effect for each period (columns `x:time<t>`). A zero
      coefficient means no effect in that period.

  `"hinge"`

  :   the cumulative "spline indicators" of Shabab et al. (2026) :
      \\\beta_t = \sum_k \max(t - k + 1, 0)\\\delta_k\\, with \\t\\ the
      period's position (1, 2, ...). A zero \\\delta_k\\ means that the
      trend of the earlier periods continues at period \\k\\, not that
      the effect stays the same: dropping \\\delta_2\\ imposes \\\beta_2
      = 2\beta_1\\. Columns `x:time_hinge<k>`.

  `"smooth"`

  :   a penalized spline in time, \\\beta(t)\\, the varying-coefficient
      smooth `s(time, by = x)` of mgcv, so the data choose between a
      constant, a linear trend and a flexible path. `time` must be
      numeric. Arguments in `...` (such as `k` and `bs`) are passed to
      [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html); `k` defaults
      to the number of periods, at most 10. Available in the equation
      formulas and `class_formula` only (smooth terms are not available
      in the membership formula).

  The step, level and hinge bases give the same fit (the same
  log-likelihood) and the same period effects; they differ in what the
  individual coefficients and their tests mean.

- levels:

  the periods. Set from the estimation data; give it only to fix the
  periods in advance.

- new_time:

  what to do at prediction for a time value that was not in the
  estimation data: `"error"` (default), or `"nearest"` to use the effect
  of the nearest period (numeric time only), for example the last
  period's effect for a later year.

- ...:

  arguments passed to [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html)
  with `basis = "smooth"`.

## Value

A numeric matrix with one column per basis function (it is meant to be
used inside a model formula).

## Details

With an intercept in the formula, `tv(1, time = year)` leaves out its
first column: the intercept is the first period's level, and the
remaining columns are the changes (`"step"`), the differences from the
first period (`"level"`) or the hinge terms from the second period
(`"hinge"`). A variable should appear either alone or in `tv()`, not
both.

In a panel (`group_var`), the whole unit belongs to one class, so a
`tv()` term in the membership formula needs a time variable that is
constant within each unit (such as the year a unit entered the sample).

The coefficients are named like the other columns, as
`Component1:y1:x1:year2011` or `Membership:Component1:x1:year_step2012`.
Use
[`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md)
for the effect in each period with its standard error, and
[`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md)
to test whether and when the effects change.

## References

Shabab KR, Bhowmik T, Zaki MH, Eluru N (2026). “A joint count and
generalized ordered fractional split approach for addressing temporal
instability in road safety analysis.” *Analytic Methods in Accident
Research*, **51**, 100440.
[doi:10.1016/j.amar.2026.100440](https://doi.org/10.1016/j.amar.2026.100440)
.

## See also

[`temporal_effects()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_effects.md),
[`temporal_tests()`](https://jwood-iastate.github.io/flexSUR/reference/temporal_tests.md),
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)

## Examples

``` r
d <- data.frame(year = rep(2019:2021, each = 4), x = c(1:12) / 4)
tv(d$x, time = d$year)
#>       d$year2019 d$year_step2020 d$year_step2021
#>  [1,]       0.25            0.00            0.00
#>  [2,]       0.50            0.00            0.00
#>  [3,]       0.75            0.00            0.00
#>  [4,]       1.00            0.00            0.00
#>  [5,]       1.25            1.25            0.00
#>  [6,]       1.50            1.50            0.00
#>  [7,]       1.75            1.75            0.00
#>  [8,]       2.00            2.00            0.00
#>  [9,]       2.25            2.25            2.25
#> [10,]       2.50            2.50            2.50
#> [11,]       2.75            2.75            2.75
#> [12,]       3.00            3.00            3.00
#> attr(,"class")
#> [1] "fsur_tv" "matrix"  "array"  
#> attr(,"levels")
#> [1] 2019 2020 2021
#> attr(,"basis")
#> [1] "step"
tv(1, time = d$year, basis = "level")
#>       d$year2019 d$year2020 d$year2021
#>  [1,]          1          0          0
#>  [2,]          1          0          0
#>  [3,]          1          0          0
#>  [4,]          1          0          0
#>  [5,]          0          1          0
#>  [6,]          0          1          0
#>  [7,]          0          1          0
#>  [8,]          0          1          0
#>  [9,]          0          0          1
#> [10,]          0          0          1
#> [11,]          0          0          1
#> [12,]          0          0          1
#> attr(,"class")
#> [1] "fsur_tv" "matrix"  "array"  
#> attr(,"levels")
#> [1] 2019 2020 2021
#> attr(,"basis")
#> [1] "level"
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
temporal_tests(fit)
#> # A tibble: 3 × 10
#>   part    class equation term  test  estimate std.error statistic    df  p.value
#>   <chr>   <chr> <chr>    <chr> <chr>    <dbl>     <dbl>     <dbl> <dbl>    <dbl>
#> 1 equati… Clas… y1       x1    all …   NA        NA         92.6      2 7.71e-21
#> 2 equati… Clas… y1       x1    2020…    0.579     0.119      4.88     1 1.04e- 6
#> 3 equati… Clas… y1       x1    2021…    0.592     0.129      4.58     1 4.70e- 6
# }
```
