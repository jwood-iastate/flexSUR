# Choose the number of classes

Fits a model for each number of classes and tabulates the fit criteria.

## Usage

``` r
select_classes(formula, data, classes = 1:5, seed = NULL, ...)
```

## Arguments

- formula, data:

  as in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- classes:

  the numbers of classes to fit.

- seed:

  the seed of every fit (`NULL`: one drawn from the current stream,
  which is left unchanged).

- ...:

  further arguments of
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  (not `classes` or `seed`).

## Value

An object of class `"fsur_select"`: `table` (one row per number of
classes: log-likelihood, df, AIC, BIC, ICL, entropy, relative entropy,
the smallest posterior class share, the number of starts that reached
the best log-likelihood, convergence and any error), `fits` (the fitted
models; an error object for a fit that failed), `best` (the number of
classes with the smallest BIC) and `seed`.

## Details

Each fit is
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
with the same arguments and the same seed (so the same seed policy for
every K). Smaller BIC (and ICL, which also penalizes overlapping
classes) is better; small classes and starts that rarely reach the best
log-likelihood are warning signs.
[`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md)
tests K against K + 1 classes.

## References

Biernacki C, Celeux G, Govaert G (2000). “Assessing a mixture model for
clustering with the integrated completed likelihood.” *IEEE Transactions
on Pattern Analysis and Machine Intelligence*, **22**(7), 719–725.
[doi:10.1109/34.865189](https://doi.org/10.1109/34.865189) .

McLachlan GJ, Peel D (2000). *Finite Mixture Models*. Wiley, New York.
[doi:10.1002/0471721182](https://doi.org/10.1002/0471721182) .

## See also

[`boot_lrt()`](https://jwood-iastate.github.io/flexSUR/reference/boot_lrt.md),
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)

## Examples

``` r
# \donttest{
sel <- select_classes(list(y1 = y1 ~ x1, y2 = y2 ~ x2), lcsur_example,
                      classes = 1:3, group_var = "id", n_starts = 3,
                      seed = 1)
sel
#> Number of classes: fit criteria
#> 
#>  classes logLik df  AIC  BIC  ICL   entropy relative_entropy smallest_share
#>        1  -2501  7 5016 5039 5039 0.000e+00               NA         1.0000
#>        2  -1733 15 3497 3546 3546 1.868e-06           1.0000         0.4400
#>        3  -1720 23 3486 3562 3628 3.337e+01           0.8481         0.1565
#>  reached_best n_starts converged
#>             1        1      TRUE
#>             3        3      TRUE
#>             1        3      TRUE
#> 
#> Smallest BIC: 2 classes
# }
```
