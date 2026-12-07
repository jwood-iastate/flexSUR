# Relation to other software

flexSUR fits finite mixtures of seemingly unrelated regressions: several
continuous responses, each with its own regression equation, with errors
correlated within a class, class membership on concomitant variables,
and optional random parameters within classes. Each piece exists
elsewhere; this vignette says how flexSUR relates to the R packages that
cover parts of it. The comparisons are in prose. Where models coincide,
the test suite uses these packages as independent checks (oracles); no
code from them is used in flexSUR.

## systemfit: SUR without classes

systemfit (Henningsen and Hamann 2007) estimates systems of equations,
including SUR (Zellner 1962), by OLS, (iterated) feasible GLS, two- and
three-stage least squares, with restrictions and tests. With
`classes = 1`, flexSUR fits the Gaussian SUR model by maximum
likelihood; the test suite checks that its estimates equal systemfit’s
iterated SUR estimates. systemfit offers instrumental variables and many
system estimators that flexSUR does not; flexSUR adds latent classes,
panels in which a unit’s rows share a class, and random parameters.

## flexmix: finite mixtures of regressions

flexmix (Leisch 2004; Grün and Leisch 2008) is a general framework for
finite mixtures of regression models, with concomitant-variable models
for the component weights. Several responses can be modeled as
independent within a component (a list of models), which is flexSUR’s
`covariance = "diagonal"`; the test suite checks that both give the same
maximum. flexmix covers many response families (GLMs and more) and model
drivers; flexSUR is specialized to continuous responses with correlated
errors and equation-specific regressors, and adds class-specific
equations, restrictions across classes and equations, and random
parameters with several distributions.

## MoEClust: Gaussian mixtures of experts

MoEClust (Murphy and Murphy 2020) fits Gaussian parsimonious clustering
models (Celeux and Govaert 1995) with covariates in the gating network
(class membership) and in the expert network (the component means). When
every response has the same regressors, a mixture of experts with an
unrestricted covariance (`"VVV"`) is an LC-SUR model with identical
equations; the test suite checks that both give the same maximum.
MoEClust offers the parsimonious covariance families (eigenvalue
decompositions); flexSUR offers equation-specific and class-specific
regressors (the SUR structure), shared coefficients, restrictions,
panels and random parameters.

## lme4: random parameters without classes

lme4 (Bates et al. 2015) fits linear mixed models for one response. A
one-class, one-equation flexSUR model with normal random parameters is a
linear mixed model fitted by maximum likelihood, and the test suite
checks it against lme4 with `REML = FALSE`. flexSUR’s random parameters
are restricted to units given by `group_var` (one grouping level) but
extend the mixed model to several correlated equations, latent classes
(Verbeke and Lesaffre 1996; Celeux et al. 2005) and non-normal
random-parameter distributions.

## OpenMx and tidySEM: mixture structural equation models

OpenMx (Neale et al. 2016) and tidySEM (Van Lissa et al. 2023) fit
mixture models specified as structural equation models. A mixture of
regressions with correlated residuals can be written as a mixture SEM,
so in principle they fit LC-SUR models, and much more (latent variables,
measurement models). The price is a more general specification step and
general-purpose optimization; flexSUR offers a formula interface for
this one model class, closed-form ECM steps, many starts, and methods
specific to it (predictions with posterior conditioning, unit-level
coefficients, marginal effects, tests of the SUR structure).

## The methodological sources

The model is the seemingly unrelated clusterwise linear regression of
Galimberti and Soffritti (2020). Its authors and colleagues extended it
to contaminated data (Perrone and Soffritti 2023) and to
cluster-weighted models, in which the regressors are also modeled (Diani
et al. 2022; Perrone and Soffritti 2024); these extensions are not in
flexSUR (contaminated components and cluster-weighted models are
candidates for a later version). flexSUR adds concomitant variables (a
mixture of experts: Jacobs et al. (1991); Dayton and Macready (1988)),
class-specific specifications, restrictions, panels, weights and random
parameters. Clusterwise linear regression goes back to DeSarbo and Cron
(1988).

## References

Bates, Douglas, Martin Mächler, Ben Bolker, and Steve Walker. 2015.
“Fitting Linear Mixed-Effects Models Using lme4.” *Journal of
Statistical Software* 67 (1): 1–48.
<https://doi.org/10.18637/jss.v067.i01>.

Celeux, Gilles, and Gérard Govaert. 1995. “Gaussian Parsimonious
Clustering Models.” *Pattern Recognition* 28 (5): 781–93.
<https://doi.org/10.1016/0031-3203(94)00125-6>.

Celeux, Gilles, Olivier Martin, and Christian Lavergne. 2005. “Mixture
of Linear Mixed Models for Clustering Gene Expression Profiles from
Repeated Microarray Experiments.” *Statistical Modelling* 5 (3): 243–67.
<https://doi.org/10.1191/1471082X05st096oa>.

Dayton, C. Mitchell, and George B. Macready. 1988. “Concomitant-Variable
Latent-Class Models.” *Journal of the American Statistical Association*
83 (401): 173–78. <https://doi.org/10.1080/01621459.1988.10478584>.

DeSarbo, Wayne S., and William L. Cron. 1988. “A Maximum Likelihood
Methodology for Clusterwise Linear Regression.” *Journal of
Classification* 5 (2): 249–82. <https://doi.org/10.1007/BF01897167>.

Diani, Cecilia, Giuliano Galimberti, and Gabriele Soffritti. 2022.
“Multivariate Cluster-Weighted Models Based on Seemingly Unrelated
Linear Regression.” *Computational Statistics & Data Analysis* 171:
107451. <https://doi.org/10.1016/j.csda.2022.107451>.

Galimberti, Giuliano, and Gabriele Soffritti. 2020. “Seemingly Unrelated
Clusterwise Linear Regression.” *Advances in Data Analysis and
Classification* 14 (2): 235–60.
<https://doi.org/10.1007/s11634-019-00369-4>.

Grün, Bettina, and Friedrich Leisch. 2008. “FlexMix Version 2: Finite
Mixtures with Concomitant Variables and Varying and Constant
Parameters.” *Journal of Statistical Software* 28 (4): 1–35.
<https://doi.org/10.18637/jss.v028.i04>.

Henningsen, Arne, and Jeff D. Hamann. 2007. “Systemfit: A Package for
Estimating Systems of Simultaneous Equations in R.” *Journal of
Statistical Software* 23 (4): 1–40.
<https://doi.org/10.18637/jss.v023.i04>.

Jacobs, Robert A., Michael I. Jordan, Steven J. Nowlan, and Geoffrey E.
Hinton. 1991. “Adaptive Mixtures of Local Experts.” *Neural Computation*
3 (1): 79–87. <https://doi.org/10.1162/neco.1991.3.1.79>.

Leisch, Friedrich. 2004. “FlexMix: A General Framework for Finite
Mixture Models and Latent Class Regression in R.” *Journal of
Statistical Software* 11 (8): 1–18.
<https://doi.org/10.18637/jss.v011.i08>.

Murphy, Keefe, and Thomas Brendan Murphy. 2020. “Gaussian Parsimonious
Clustering Models with Covariates and a Noise Component.” *Advances in
Data Analysis and Classification* 14 (2): 293–325.
<https://doi.org/10.1007/s11634-019-00373-8>.

Neale, Michael C., Michael D. Hunter, Joshua N. Pritikin, et al. 2016.
“OpenMx 2.0: Extended Structural Equation and Statistical Modeling.”
*Psychometrika* 81 (2): 535–49.
<https://doi.org/10.1007/s11336-014-9435-8>.

Perrone, Gabriele, and Gabriele Soffritti. 2023. “Seemingly Unrelated
Clusterwise Linear Regression for Contaminated Data.” *Statistical
Papers* 64: 883–921. <https://doi.org/10.1007/s00362-022-01344-6>.

Perrone, Gabriele, and Gabriele Soffritti. 2024. “Parsimonious Seemingly
Unrelated Contaminated Normal Cluster-Weighted Models.” *Journal of
Classification* 41 (3): 533–67.
<https://doi.org/10.1007/s00357-023-09458-8>.

Van Lissa, Caspar J., Mauricio Garnier-Villarreal, and Daniel Anadria.
2023. “Recommended Practices in Latent Class Analysis Using the
Open-Source R-Package tidySEM.” *Structural Equation Modeling: A
Multidisciplinary Journal*, ahead of print.
<https://doi.org/10.1080/10705511.2023.2250920>.

Verbeke, Geert, and Emmanuel Lesaffre. 1996. “A Linear Mixed-Effects
Model with Heterogeneity in the Random-Effects Population.” *Journal of
the American Statistical Association* 91 (433): 217–21.
<https://doi.org/10.2307/2291398>.

Zellner, Arnold. 1962. “An Efficient Method of Estimating Seemingly
Unrelated Regressions and Tests for Aggregation Bias.” *Journal of the
American Statistical Association* 57 (298): 348–68.
<https://doi.org/10.1080/01621459.1962.10480664>.
