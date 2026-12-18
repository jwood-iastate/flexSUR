# Parametric bootstrap likelihood ratio test

Tests a model against a larger one in which it is nested (K against K +
1 classes, or any other nested pair) by the parametric bootstrap of the
likelihood ratio statistic (McLachlan 1987).

## Usage

``` r
# S3 method for class 'fsur'
bootstrap_lrtest(restricted, full, B = 99L, seed = NULL, n_starts = NULL, ...)
```

## Arguments

- restricted:

  the smaller (null) model.

- full:

  the larger model, fitted to the same data.

- B:

  the number of bootstrap replicates.

- seed:

  the seed (`NULL`: one drawn from the current stream, which is left
  unchanged); recorded in the result.

- n_starts:

  starts of each refit (`NULL`: those of the original fits).

- ...:

  not used.

## Value

An object of class `"htest"`, also holding the bootstrap statistics
(`boot`), the number of failed replicates (`failures`) and the seed.

## Details

`B` data sets are simulated from the smaller model at its estimates
([`simulate.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/simulate.fsur.md));
both models are refitted to each (starting from their estimates, with
the starts of their original calls unless `n_starts` is given), and the
p-value is (1 + \#{LR_b \>= LR}) / (B + 1) over the successful
replicates. This is the test to use for the number of classes, and for
random-parameter variances where
[`anova.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/anova.fsur.md)
is conservative. It refits the models 2B times, so it is slow.

## References

McLachlan GJ (1987). “On bootstrapping the likelihood ratio test
statistic for the number of components in a normal mixture.” *Journal of
the Royal Statistical Society: Series C (Applied Statistics)*,
**36**(3), 318–324.
[doi:10.2307/2347790](https://doi.org/10.2307/2347790) .

## See also

[`anova.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/anova.fsur.md),
[`select_classes()`](https://jwood-iastate.github.io/flexSUR/reference/select_classes.md)

## Examples

``` r
# \donttest{
# One versus two classes on the first 200 households; B is far too
# small for practice (use 99 or more)
d <- nhts_travel[nhts_travel$household <= 200, ]
f <- list(log_miles ~ worker + driver, log_minutes ~ worker)
m1 <- lcsur(f, d, classes = 1, group_var = "household")
m2 <- lcsur(f, d, classes = 2, group_var = "household", n_starts = 1,
            seed = 1)
bootstrap_lrtest(m1, m2, B = 3, n_starts = 1, seed = 1)
#> 
#>  Parametric bootstrap likelihood ratio test
#> 
#> data:  m1 vs m2
#> LR = 257.43, B = 3, p-value = 0.25
#> 
# }
```
