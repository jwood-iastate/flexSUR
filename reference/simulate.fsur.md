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
[`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md)

## Examples

``` r
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
             classes = 2, membership = ~ z, group_var = "id",
             n_starts = 2, seed = 1)
s <- simulate(fit, nsim = 2, seed = 4)
head(s$sim_1)
#>           y1       y2
#> 1 -0.3294882 2.426283
#> 2 -2.8111962 1.092058
#> 3 -2.2702449 2.524558
#> 4 -2.0084205 3.577829
#> 5 -1.7726503 2.415486
#> 6 -3.6747073 3.135161
table(attr(s, "classes")[, 1])
#> 
#>   1   2 
#> 113  87 
```
