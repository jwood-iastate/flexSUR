# Unit-specific coefficients

The posterior means of the coefficients of each unit given its
responses, by class and overall, with their posterior SDs.

## Usage

``` r
unit_coefs(object, newdata = NULL)
```

## Arguments

- object:

  a fitted model from
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  or
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- newdata:

  a data frame with the responses (and `group_var`), or `NULL` for the
  data of the fit.

## Value

A data frame with one row per unit, class (`"Overall"` and the class
labels) and coefficient: `unit`, `class`, `equation`, `term`,
`estimate`, `std.dev` and `posterior` (the unit's posterior probability
of the class; 1 for `"Overall"`).

## Details

In class k, the coefficient of a random term of unit u is its posterior
mean E\[c_u \| y_u, k\]: with the analytic engine the conditional mean
of a linear mixed model (BLUP type; Laird and Ware 1982), with the
simulation engine the average over the unit's draws weighted by their
likelihood (Train 2009, ch. 11). Fixed coefficients are those of the
class (posterior SD 0). The overall coefficient averages the classes
with the unit's posterior class probabilities, and its SD includes the
spread between classes. Coefficients absent from a class (with
`class_formula`) have no overall value.

## References

Laird NM, Ware JH (1982). “Random-effects models for longitudinal data.”
*Biometrics*, **38**(4), 963–974.
[doi:10.2307/2529876](https://doi.org/10.2307/2529876) .

Train KE (2009). *Discrete Choice Methods with Simulation*, 2 edition.
Cambridge University Press, Cambridge.
[doi:10.1017/CBO9780511805271](https://doi.org/10.1017/CBO9780511805271)
.

## See also

[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md),
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
d <- sim_lcsur(n = 60, n_per_unit = 4, classes = 1, seed = 3,
               rpar = list(Class1 = list(y1 = c(x1 = 0.5))))
fit <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), d, classes = 1,
             group_var = "id", rpar_formula = list(y1 = ~ x1))
uc <- unit_coefs(fit)
head(uc[uc$term == "x1", ])
#>    unit   class equation term  estimate   std.dev posterior
#> 61    1 Overall       y1   x1 0.4836144 0.3455787         1
#> 62    2 Overall       y1   x1 0.6318283 0.3783426         1
#> 63    3 Overall       y1   x1 1.0887629 0.2946388         1
#> 64    4 Overall       y1   x1 0.5238846 0.4003493         1
#> 65    5 Overall       y1   x1 0.6046650 0.3342621         1
#> 66    6 Overall       y1   x1 0.8321676 0.3098656         1
```
