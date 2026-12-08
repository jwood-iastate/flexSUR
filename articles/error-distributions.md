# Error distributions within classes

Within each class, the errors of the equations have a joint
distribution: by default multivariate normal with a class-specific
covariance matrix. Two choices shape it: the **covariance structure**
(how the covariance matrices of the classes may differ) and the
**family** (the shape of the distribution: normal, heavy-tailed or
skewed). They matter beyond the standard errors. A normal mixture
approximates any non-normal shape with extra classes, so a skewed or
heavy-tailed population can look like several classes that are not real
groups.

``` r

library(flexSUR)
f_nhts <- list(log_miles ~ worker + driver + rural,
               log_minutes ~ worker + rail)
```

The examples use the travel data
([`?nhts_travel`](https://jwood-iastate.github.io/flexSUR/reference/nhts_travel.md)):
the daily distance and travel time (both logged) of the adults of 1,500
households, with the household as the unit.

## Covariance structures

`covariance` takes four basic structures: `"unrestricted"` (a full
matrix per class, the default), `"equal"` (one full matrix for all
classes), `"diagonal"` (no correlation between the equations within a
class, which makes them separate clusterwise regressions;
[`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)
tests it) and `"diagonal_equal"`.

Between these extremes lie the eigen-decomposition families of Celeux
and Govaert (1995). Each class covariance is written as \\\Sigma_k =
\lambda_k D_k A_k D_k^\top\\: a volume \\\lambda_k\\ (the size of the
error ellipsoid), a shape \\A_k\\ (a diagonal matrix with determinant 1:
how elongated it is) and an orientation \\D_k\\ (the eigenvectors: how
it is tilted). A three-letter code says, in that order, how each part
may differ between classes:

| letter | volume   | shape     | orientation         |
|--------|----------|-----------|---------------------|
| `E`    | equal    | equal     | equal               |
| `V`    | variable | variable  | variable            |
| `I`    |          | spherical | the coordinate axes |

The 14 families are `"EII"` and `"VII"` (spherical), `"EEI"`, `"VEI"`,
`"EVI"` and `"VVI"` (diagonal), `"EEE"`, `"VEE"`, `"EVE"` and `"VVE"`
(common orientation), and `"EEV"`, `"VEV"`, `"EVV"` and `"VVV"`
(variable orientation). Four of them are the basic structures: `"VVV"`
is `"unrestricted"`, `"EEE"` `"equal"`, `"VVI"` `"diagonal"` and `"EEI"`
`"diagonal_equal"`.

The structures trade flexibility for parameters, and BIC chooses between
them. Here, with two classes of households:

``` r

covs <- c("unrestricted", "equal", "VEV", "VVE")
fits <- lapply(covs, function(cv)
  lcsur(f_nhts, nhts_travel, classes = 2, group_var = "household",
        covariance = cv, n_starts = 1, seed = 1))
data.frame(covariance = covs, df = sapply(fits, `[[`, "df"),
           BIC = sapply(fits, BIC))
#>     covariance df      BIC
#> 1 unrestricted 21 11629.79
#> 2        equal 18 12549.75
#> 3          VEV 20 11900.10
#> 4          VVE 20 11623.12
```

The classes need their own covariance matrices: a common one (`"equal"`)
fits far worse. Sharing only the orientation (`"VVE"`) saves one
parameter at almost no cost in fit, and BIC slightly prefers it to the
unrestricted structure.

Structures that constrain the shape or the orientation but not all of
the matrix depend on the units of the responses: rescaling one equation
changes which matrices are “equally shaped”. Put equations measured in
different units on comparable scales before using them. The four basic
structures do not depend on the units.

## Heavy-tailed classes

Outlying rows pull a normal mixture toward extra classes or inflated
covariances. Two families give each class heavier tails, both estimated
class by class:

- `family = "cn"`: a contaminated normal (Mazza and Punzo 2020; Perrone
  and Soffritti 2023). A proportion `alpha` of the rows of a class has
  its covariance inflated by `eta` \> 1. Each row then also gets its
  posterior probability of being contaminated,
  `predict(type = "outlier")` (or the `.outlier` column of
  [`augment()`](https://generics.r-lib.org/reference/augment.html)).
- `family = "t"`: a multivariate t (Peel and McLachlan 2000) with `df`
  degrees of freedom. Small `df` means heavy tails; as `df` grows the
  class becomes normal.

In `lcsur_example`, with outliers added to five rows of `y1`, the
contaminated normal model finds them:

``` r

dc <- lcsur_example
bad <- c(3, 50, 101, 140, 175)
dc$y1[bad] <- dc$y1[bad] + 8
m_cn <- lcsur(list(y1 = y1 ~ x1, y2 = y2 ~ x2), dc, classes = 2,
              membership = ~ z, group_var = "id", family = "cn",
              n_starts = 3, seed = 1)
coef(m_cn, block = "tail")
#> Component1:alpha   Component1:eta Component2:alpha   Component2:eta 
#>      0.016066664     18.524111457      0.004355883     55.920157864
round(predict(m_cn, type = "outlier")[bad], 3)
#> [1] 1 1 1 1 1
```

## Skewed classes

When the errors within a class are skewed, `family = "sn"` gives each
class a multivariate skew-normal error and `family = "st"` a skew-t
error (Azzalini and Dalla Valle 1996; Azzalini and Capitanio 2003), in
the restricted form of Pyne et al. (2009). The errors of a row in class
\\k\\ are \\e = \delta_k \|U_0\| + U_1, \qquad U_0 \sim N(0, 1), \quad
U_1 \sim N(0, \Sigma_k),\\ divided by the square root of a gamma
variable for the skew-t. One half-normal variable \\U_0\\ is shared by
the equations, so the skewness vector \\\delta_k\\
(`Component<k>:delta:<equation>`, block `"skew"` of
[`coef()`](https://rdrr.io/r/stats/coef.html)) gives the direction and
size of the skewness of each equation, and \\\Sigma_k\\ is a scale
matrix rather than the covariance. ECM uses the closed-form conditional
expectations of the latent variables (Lin 2009, 2010; Lee and McLachlan
2014).

The regression coefficients are those of the location. The class mean
adds \\\sqrt{2/\pi}\\\delta_k\\ for the skew-normal (a factor that
depends on `df` for the skew-t), and
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) give means:

``` r

m_sn <- lcsur(f_nhts, nhts_travel, classes = 1, group_var = "household",
              family = "sn")
coef(m_sn, block = "skew")
#>   Component1:delta:log_miles Component1:delta:log_minutes 
#>                   -1.2979228                   -0.1134994
sqrt(2 / pi) * coef(m_sn, block = "skew")
#>   Component1:delta:log_miles Component1:delta:log_minutes 
#>                  -1.03559256                  -0.09055943
```

Distances are skewed to the left even on the log scale: a few adults
travel much less than their regressors suggest. Travel times are nearly
symmetric.

## Comparing shapes

With one class, the five families on the travel data:

``` r

fams <- c("normal", "cn", "t", "sn", "st")
one <- lapply(fams, function(fm)
  if (fm == "sn") m_sn else  # fitted above
    lcsur(f_nhts, nhts_travel, classes = 1, group_var = "household",
          family = fm))
data.frame(family = fams, df = sapply(one, `[[`, "df"),
           BIC = sapply(one, BIC))
#>   family df      BIC
#> 1 normal 10 13058.58
#> 2     cn 12 12257.20
#> 3      t 11 12203.74
#> 4     sn 12 12473.97
#> 5     st 13 11865.24
```

Each departure from normality improves the fit, and the skew-t, which
has both heavy tails and skewness, does best. Its tail and skewness
parameters:

``` r

m_st <- one[[5]]
coef(m_st, block = "skew")
#>   Component1:delta:log_miles Component1:delta:log_minutes 
#>                    -1.000531                    -0.191179
coef(m_st, block = "tail")
#> Component1:df 
#>      4.752445
```

## Non-normal classes or more classes?

A mixture of normal classes can also describe a skewed population. On
these data, two normal classes and one skew-t class compete:

``` r

m_2n <- fits[[1]]  # the unrestricted two-class fit above
data.frame(model = c("2 normal classes", "1 skew-t class"),
           df = c(m_2n$df, m_st$df), BIC = c(BIC(m_2n), BIC(m_st)),
           ICL = c(m_2n$ICL, m_st$ICL),
           relative_entropy = c(m_2n$relative_entropy, NA))
#>              model df      BIC      ICL relative_entropy
#> 1 2 normal classes 21 11629.79 12295.39         0.679913
#> 2   1 skew-t class 13 11865.24 11865.24               NA
```

BIC prefers two normal classes: they fit better. ICL, which also
penalizes an uncertain classification (Biernacki et al. 2000), prefers
the single skew-t class: the two normal classes overlap (their relative
entropy is far from 1), as two classes that describe one skewed shape
do. Which answer is right depends on the question. If the classes are
meant to be groups of households with different behavior, the skew-t
model warns that the second class may only be describing a skewed shape;
a model with skewed classes (as `classes = 2, family = "st"`) tests
whether distinct groups remain once the shape is allowed for.
[`vignette("choosing-classes")`](https://jwood-iastate.github.io/flexSUR/articles/choosing-classes.md)
discusses these criteria.

## Practical notes

- **Large degrees of freedom.** When a class has no heavy tails, its
  `df` can grow very large, and the fit may warn that the final gradient
  is not small (the likelihood is flat in `df` there). The class is then
  normal for practical purposes, and the normal or skew-normal family is
  the simpler model.
- **Residuals.** Quantile residuals (`residuals(type = "quantile")`) are
  available for the normal, contaminated normal and t families, not for
  the skewed ones; use `type = "response"` or `"mahalanobis"` there.
- **Combinations.** The non-normal families work with membership models,
  panels, weights, restrictions and the covariance structures above.
  They are not available with random parameters, and the skewed families
  not with `missing = "mar"`.
- **Speed.** ECM converges more slowly for skewed classes, especially
  the skew-t; the fits above take seconds, not milliseconds.

## References

Azzalini, Adelchi, and Antonella Capitanio. 2003. “Distributions
Generated by Perturbation of Symmetry with Emphasis on a Multivariate
Skew *t*-Distribution.” *Journal of the Royal Statistical Society:
Series B (Statistical Methodology)* 65 (2): 367–89.
<https://doi.org/10.1111/1467-9868.00391>.

Azzalini, Adelchi, and Alessandra Dalla Valle. 1996. “The Multivariate
Skew-Normal Distribution.” *Biometrika* 83 (4): 715–26.
<https://doi.org/10.1093/biomet/83.4.715>.

Biernacki, Christophe, Gilles Celeux, and Gérard Govaert. 2000.
“Assessing a Mixture Model for Clustering with the Integrated Completed
Likelihood.” *IEEE Transactions on Pattern Analysis and Machine
Intelligence* 22 (7): 719–25. <https://doi.org/10.1109/34.865189>.

Celeux, Gilles, and Gérard Govaert. 1995. “Gaussian Parsimonious
Clustering Models.” *Pattern Recognition* 28 (5): 781–93.
<https://doi.org/10.1016/0031-3203(94)00125-6>.

Lee, Sharon, and Geoffrey J. McLachlan. 2014. “Finite Mixtures of
Multivariate Skew *t*-Distributions: Some Recent and New Results.”
*Statistics and Computing* 24 (2): 181–202.
<https://doi.org/10.1007/s11222-012-9362-4>.

Lin, Tsung-I. 2009. “Maximum Likelihood Estimation for Multivariate Skew
Normal Mixture Models.” *Journal of Multivariate Analysis* 100 (2):
257–65. <https://doi.org/10.1016/j.jmva.2008.04.010>.

Lin, Tsung-I. 2010. “Robust Mixture Modeling Using Multivariate Skew *t*
Distributions.” *Statistics and Computing* 20 (3): 343–56.
<https://doi.org/10.1007/s11222-009-9128-9>.

Mazza, Angelo, and Antonio Punzo. 2020. “Mixtures of Multivariate
Contaminated Normal Regression Models.” *Statistical Papers* 61 (2):
787–822. <https://doi.org/10.1007/s00362-017-0964-y>.

Peel, David, and Geoffrey J. McLachlan. 2000. “Robust Mixture Modelling
Using the t Distribution.” *Statistics and Computing* 10 (4): 339–48.
<https://doi.org/10.1023/A:1008981510081>.

Perrone, Gabriele, and Gabriele Soffritti. 2023. “Seemingly Unrelated
Clusterwise Linear Regression for Contaminated Data.” *Statistical
Papers* 64: 883–921. <https://doi.org/10.1007/s00362-022-01344-6>.

Pyne, Saumyadipta, Xinli Hu, Kui Wang, et al. 2009. “Automated
High-Dimensional Flow Cytometric Data Analysis.” *Proceedings of the
National Academy of Sciences* 106 (21): 8519–24.
<https://doi.org/10.1073/pnas.0903028106>.
