# Unit-specific coefficients

The posterior means of the coefficients of each unit given its
responses, by class and overall, with their posterior SDs.

## Usage

``` r
# S3 method for class 'fsur'
unit_coefs(object, newdata = NULL, history = NULL, ...)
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

- history:

  not used: the responses in `newdata` condition the unit coefficients.

- ...:

  not used.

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

[`rpar_summary()`](https://rdrr.io/pkg/flexCore/man/rpar_summary.html),
[`predict.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/predict.fsur.md)

## Examples

``` r
fit <- lcsur(list(w_food ~ log_exp + log_size,
                  w_housing ~ log_exp + log_size),
             ce_budget, classes = 1, group_var = "cu",
             rpar_formula = list(w_food = ~ log_exp), seed = 1)
uc <- unit_coefs(fit)
head(uc[uc$term == "log_exp", ])
#>      unit   class equation    term    estimate     std.dev posterior
#> 1001    1 Overall   w_food log_exp -0.05651500 0.003522423         1
#> 1002    2 Overall   w_food log_exp -0.06385380 0.003458627         1
#> 1003    3 Overall   w_food log_exp -0.06013235 0.003440102         1
#> 1004    4 Overall   w_food log_exp -0.05308923 0.003740412         1
#> 1005    5 Overall   w_food log_exp -0.06008538 0.003417183         1
#> 1006    6 Overall   w_food log_exp -0.06521139 0.003241898         1
```
