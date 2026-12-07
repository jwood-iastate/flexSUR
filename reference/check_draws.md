# Check the simulation error of a random-parameter fit

Refits a model estimated with the simulation engine from its solution,
with more draws and new random shifts (a new draw seed), and reports how
much the log-likelihood, the estimates and their standard errors change.
Large changes mean that the number of draws (`rpar_draws`) is too small
for the simulation error to be ignored.

## Usage

``` r
check_draws(object, multiplier = 2, seed = NULL)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  with random parameters estimated by the simulation engine and
  `keep_data = TRUE`.

- multiplier:

  factor by which the number of draws is multiplied.

- seed:

  seed of the refit (and so of its draws). `NULL` derives one from the
  seed of `object`, different from it.

## Value

An object of class `fsur_check_draws`: a list with `draws` (the numbers
of draws of the two fits), `loglik` (the two log-likelihoods and their
difference), `table` (a data frame with one row per parameter: `term`,
`estimate`, `estimate_new`, `rel_change`, `std.error`, `std.error_new`,
`se_rel_change`; relative changes are relative to the absolute value of
the original, or to 1 when it is smaller than 1), the largest relative
changes `max_rel_coef` and `max_rel_se`, and the refitted model
(`refit`).

## Details

The simulated log-likelihood is biased downward for a finite number of
draws, and the bias and the simulation noise of the estimates fall as
the number of draws grows (Train 2009) . The refit starts from the
estimates (`start = coef(object)`), uses one start and keeps the class
labels (`order_by = "none"`).

## References

Train KE (2009). *Discrete Choice Methods with Simulation*, 2 edition.
Cambridge University Press, Cambridge.
[doi:10.1017/CBO9780511805271](https://doi.org/10.1017/CBO9780511805271)
.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)

## Examples

``` r
# \donttest{
set.seed(6)
id <- rep(1:60, each = 4)
d <- data.frame(id = id, x = rnorm(240))
b <- rep(exp(rnorm(60, -0.5, 0.4)), each = 4)
d$y1 <- 1 + b * d$x + rnorm(240, sd = 0.5)
d$y2 <- -1 + 0.3 * d$x + rnorm(240, sd = 0.5)
fit <- lcsur(list(y1 = y1 ~ x, y2 = y2 ~ x), d, classes = 1,
             group_var = "id", rpar_formula = list(y1 = ~ x),
             rpardists = "ln", rpar_draws = 100, seed = 1)
check_draws(fit)
#> Simulation check: 100 -> 200 draws (new draw seed)
#> Log-likelihood: -363.7648726 -> -363.8007295 (change -0.03586)
#> Largest relative change: estimates 0.01234, standard errors 0.003727
# }
```
