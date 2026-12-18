# Estimated smooth functions

Evaluates the smooth terms (`s()`, `te()`, `ti()`, `t2()`) of a model
fitted by
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
or
[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
on a grid of their variables, with pointwise and simultaneous confidence
bands.

## Usage

``` r
# S3 method for class 'fsur'
smoothest(
  object,
  term = NULL,
  n = 100L,
  level = 0.95,
  nsim = 10000L,
  seed = NULL,
  ...
)
```

## Arguments

- object:

  a model fitted by
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  with smooth terms.

- term:

  `NULL` (all smooths) or the labels (as `"s(x1)"`) or full names (as
  `"Class1:y1:s(x1)"`, see
  [`summary()`](https://rdrr.io/r/base/summary.html)) of the smooths.

- n:

  number of grid points.

- level:

  confidence level of the bands.

- nsim:

  number of simulated draws for the simultaneous bands.

- seed:

  seed of those draws (`NULL`: one drawn from the current stream, which
  is left unchanged); recorded in the result.

- ...:

  not used.

## Value

A tibble with one row per smooth and grid point: `smooth`, `class`,
`equation`, `term`, a column per variable of the smooths (`NA` for the
variables of other smooths), `estimate`, `std.error`, `conf.low`,
`conf.high` (pointwise) and `conf.low.sim`, `conf.high.sim`
(simultaneous). The seed is attribute `seed`.

## Details

Each smooth is evaluated without the intercept of its equation (the
bases are centered), on `n` equally spaced values of its variable (a
grid of about `n` points for a smooth of several variables). A smooth of
an expression, as `s(log(x))`, is evaluated on a grid of the
expression's values, in a column named by it (`log(x)`). A smooth with a
factor `by` variable is evaluated for its level; with a numeric `by`
variable, at `by = 1`. The pointwise bands are estimate \\\pm
z\_{(1+level)/2}\\ SE; the simultaneous bands use the critical value of
the maximum absolute standardized deviation over the grid, simulated
from the normal approximation of the coefficients (Ruppert et al. 2003)
. The covariance is that of the fit (the Bayesian covariance with
`stderr = "normal"`). Bootstrap standard errors are not available with
smooth terms, because the smoothing parameters would have to be
re-estimated in every replicate, so the bands do not account for the
uncertainty of the smoothing parameters.

## References

Ruppert D, Wand MP, Carroll RJ (2003). *Semiparametric Regression*.
Cambridge University Press, Cambridge.
[doi:10.1017/CBO9780511755453](https://doi.org/10.1017/CBO9780511755453)
.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`summary.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/summary.fsur.md)

## Examples

``` r
# \donttest{
if (requireNamespace("mgcv", quietly = TRUE)) {
  d <- nhts_travel[nhts_travel$household <= 300, ]
  fit <- lcsur(list(log_miles ~ worker + s(age, k = 5),
                    log_minutes ~ worker),
               d, classes = 1, group_var = "household")
  head(smoothest(fit, seed = 1))
}
#> # A tibble: 6 × 11
#>   smooth        class equation term    age estimate std.error conf.low conf.high
#>   <chr>         <chr> <chr>    <chr> <dbl>    <dbl>     <dbl>    <dbl>     <dbl>
#> 1 Class1:log_m… Clas… log_mil… s(ag…  18      0.332     0.169  4.28e-4     0.663
#> 2 Class1:log_m… Clas… log_mil… s(ag…  18.7    0.301     0.158 -9.11e-3     0.612
#> 3 Class1:log_m… Clas… log_mil… s(ag…  19.4    0.271     0.148 -1.89e-2     0.561
#> 4 Class1:log_m… Clas… log_mil… s(ag…  20.2    0.241     0.138 -2.90e-2     0.510
#> 5 Class1:log_m… Clas… log_mil… s(ag…  20.9    0.211     0.128 -3.94e-2     0.460
#> 6 Class1:log_m… Clas… log_mil… s(ag…  21.6    0.181     0.118 -5.02e-2     0.412
#> # ℹ 2 more variables: conf.low.sim <dbl>, conf.high.sim <dbl>
# }
```
