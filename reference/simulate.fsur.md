# Simulate responses from a fitted LC-SUR model

Draws new responses for the rows used in the fit: a class for each unit
from its prior class probabilities, the unit's random parameters (if
any) from their distributions in that class, and the errors of each row
from the class's error distribution, all at the estimates.

## Usage

``` r
# S3 method for class 'fsur'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
  fitted with `keep_data = TRUE`.

- nsim:

  the number of simulated data sets.

- seed:

  the seed (`NULL`: one drawn from the current stream, which is left
  unchanged); recorded in the attribute `"seed"`.

- ...:

  not used.

## Value

A list of `nsim` data frames, one column per equation (named by the
equations) and one row per row used in the fit, with attributes `"seed"`
and `"classes"` (the simulated class of each unit, a matrix with one
column per simulation).

## See also

[`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md),
[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html)

## Examples

``` r
fit <- lcsur(list(log_miles ~ worker + driver + rural,
                  log_minutes ~ worker + rail),
             nhts_travel, classes = 2, membership = ~ hh_vehicles,
             group_var = "household", n_starts = 2, seed = 1)
s <- simulate(fit, nsim = 2, seed = 4)
head(s$sim_1)
#>   log_miles log_minutes
#> 1  2.740735    3.412076
#> 2  3.725271    4.547340
#> 3  4.336157    5.899477
#> 4  4.117767    5.581850
#> 5  2.284974    4.087997
#> 6  3.033373    4.186069
table(attr(s, "classes")[, 1])
#> 
#>    1    2 
#> 1096  404 
```
