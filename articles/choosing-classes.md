# Choosing the number of classes

The number of classes is not a parameter that a likelihood ratio test
can judge in the usual way: the smaller model sits on the boundary of
the larger one, and some parameters of the larger model are not
identified under the smaller (McLachlan and Peel 2000). This vignette
shows the tools flexSUR offers: information criteria, classification
diagnostics, start diagnostics and the parametric bootstrap.

``` r

library(flexSUR)
f <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
```

## Fitting a range of models

[`select_classes()`](https://jwood-iastate.github.io/flexSUR/reference/select_classes.md)
fits the model for each number of classes with the same seed and the
other arguments of
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
and tabulates the criteria:

``` r

sel <- select_classes(f, lcsur_example, classes = 1:3, membership = ~ z,
                      group_var = "id", n_starts = 4, seed = 1)
sel
#> Number of classes: fit criteria
#> 
#>  classes logLik df  AIC  BIC  ICL   entropy relative_entropy smallest_share
#>        1  -2501  7 5016 5039 5039 0.000e+00               NA         1.0000
#>        2  -1724 16 3480 3533 3533 2.843e-07           1.0000         0.4400
#>        3  -1710 25 3470 3553 3619 3.315e+01           0.8491         0.1601
#>  reached_best n_starts converged
#>             1        1      TRUE
#>             4        4      TRUE
#>             1        4      TRUE
#> 
#> Smallest BIC: 2 classes
```

- **BIC** penalizes the number of parameters by the log of the number of
  independent units; it is the usual first choice for mixtures.
- **ICL** adds twice the entropy of the classification, so it prefers
  well-separated classes (Biernacki et al. 2000). When BIC and ICL
  disagree, the extra class BIC wants is probably not a distinct group
  but a better description of a non-normal shape.
- **Relative entropy** (1 is perfect separation) and the **smallest
  class share** show how clearly the classes are separated and whether a
  class is tiny.
- **Starts that reached the best log-likelihood**: if only one start
  found the maximum, increase `n_starts`.

The fits are kept in `sel$fits`:

``` r

best <- sel$fits[[paste0("K", sel$best)]]
best$class_sizes
#>   component   label prior_mean posterior_sum posterior_share modal small
#> 1         1 Class 1       0.56           112            0.56   112 FALSE
#> 2         2 Class 2       0.44            88            0.44    88 FALSE
```

## Start diagnostics

Each fit records every start in `model$starts`: its strategy, seed,
log-likelihood after screening, final log-likelihood (`NA` for starts
that were not run to convergence) and whether it reached the best
solution (Biernacki et al. 2003).

``` r

best$model$starts[, c("strategy", "loglik_screen", "loglik",
                      "reached_best", "selected")]
#>           strategy loglik_screen    loglik reached_best selected
#> 1  residual_kmeans     -1723.997        NA         TRUE    FALSE
#> 2 random_partition     -1723.997 -1723.997         TRUE     TRUE
#> 3      random_soft     -1723.997        NA         TRUE    FALSE
#> 4  residual_kmeans     -1723.997        NA         TRUE    FALSE
```

## The parametric bootstrap likelihood ratio test

[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html)
simulates data sets from the smaller model, refits both models to each,
and compares the observed likelihood ratio with the simulated ones
(McLachlan 1987). It works for any nested pair, including models with
different numbers of classes, but it is expensive (2B fits), so it is
shown here without running:

``` r

bootstrap_lrtest(sel$fits$K1, sel$fits$K2, B = 99, seed = 1)
```

[`anova()`](https://rdrr.io/r/stats/anova.html) refuses models with
different numbers of classes for the reasons above.

## A real example

The same tools on the travel data
([`?nhts_travel`](https://jwood-iastate.github.io/flexSUR/reference/nhts_travel.md)),
with households as units and membership depending on the number of
vehicles:

``` r

f_nhts <- list(log_miles ~ worker + driver + rural,
               log_minutes ~ worker + rail)
sel_nhts <- select_classes(f_nhts, nhts_travel, classes = 1:3,
                           membership = ~ hh_vehicles,
                           group_var = "household", n_starts = 1,
                           seed = 1)
sel_nhts
#> Number of classes: fit criteria
#> 
#>  classes logLik df   AIC   BIC   ICL entropy relative_entropy smallest_share
#>        1  -6493 10 13005 13059 13059     0.0               NA          1.000
#>        2  -5710 22 11464 11581 12245   331.9           0.6807          0.284
#>        3  -5588 34 11245 11425 12544   559.3           0.6606          0.139
#>  reached_best n_starts converged
#>             1        1      TRUE
#>             1        1      TRUE
#>             1        1      TRUE
#> 
#> Smallest BIC: 3 classes
```

On real data the criteria need not agree: BIC rewards the better fit of
more classes, while ICL also penalizes the less certain classification
that comes with them. One start per model keeps this vignette fast; an
analysis needs several (`n_starts`), and the best log-likelihood should
be reached by more than one of them (`reached_best`) before a comparison
is trusted.

## Classes or random parameters

With panel data, a model with fewer classes and random parameters is
often a competitor of a model with more classes
([`vignette("random-parameters")`](https://jwood-iastate.github.io/flexSUR/articles/random-parameters.md)).
Compare them with the same criteria; scenario S10 of the validation
study
([`vignette("numerical-reliability")`](https://jwood-iastate.github.io/flexSUR/articles/numerical-reliability.md))
reports how often BIC and ICL pick the true structure.

## Classes or non-normal errors

A normal mixture approximates any non-normal shape, so skewness or heavy
tails within one population can make BIC prefer an extra class. Before
reading an extra class as a distinct group, compare it with fewer
classes of a non-normal family (`family = "t"`, `"cn"`, `"sn"` or
`"st"`): BIC and ICL can disagree here too, ICL leaning toward the
non-normal model when the extra normal classes overlap.
[`vignette("error-distributions")`](https://jwood-iastate.github.io/flexSUR/articles/error-distributions.md)
works through this comparison on the travel data.

## Label switching and ordering

The class numbers of a mixture are arbitrary. flexSUR orders
exchangeable classes after estimation (by decreasing size, or by the
mean of the first equation with
`lcsur_control(order_by = "first_equation_mean")`) and aligns bootstrap
replicates with the original classes (Stephens 2000). Classes made
distinct by the specification (class-specific formulas or restrictions)
keep their labels.

## References

Biernacki, Christophe, Gilles Celeux, and Gérard Govaert. 2000.
“Assessing a Mixture Model for Clustering with the Integrated Completed
Likelihood.” *IEEE Transactions on Pattern Analysis and Machine
Intelligence* 22 (7): 719–25. <https://doi.org/10.1109/34.865189>.

Biernacki, Christophe, Gilles Celeux, and Gérard Govaert. 2003.
“Choosing Starting Values for the EM Algorithm for Getting the Highest
Likelihood in Multivariate Gaussian Mixture Models.” *Computational
Statistics & Data Analysis* 41 (3–4): 561–75.
<https://doi.org/10.1016/S0167-9473(02)00163-9>.

McLachlan, G. J. 1987. “On Bootstrapping the Likelihood Ratio Test
Statistic for the Number of Components in a Normal Mixture.” *Journal of
the Royal Statistical Society: Series C (Applied Statistics)* 36 (3):
318–24. <https://doi.org/10.2307/2347790>.

McLachlan, Geoffrey J., and David Peel. 2000. *Finite Mixture Models*.
Wiley. <https://doi.org/10.1002/0471721182>.

Stephens, Matthew. 2000. “Dealing with Label Switching in Mixture
Models.” *Journal of the Royal Statistical Society: Series B
(Statistical Methodology)* 62 (4): 795–809.
<https://doi.org/10.1111/1467-9868.00265>.
