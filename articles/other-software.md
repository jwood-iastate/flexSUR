# Relation to other software

flexSUR fits finite mixtures of seemingly unrelated regressions: several
continuous responses, each with its own regression equation, with errors
correlated within a class, class membership on concomitant variables,
and optional random parameters within classes. Each piece exists
elsewhere; this vignette says how flexSUR relates to the R packages that
cover parts of it. The comparisons are in prose. Where models coincide,
the test suite uses these packages as independent checks (oracles).
flexSUR copies no code from them; it calls one of them, mgcv, to build
the bases of smooth terms.

## What is particular to flexSUR

Each item below is, as far as we know, out of reach of the packages
compared in this vignette, or available there only through a general
specification written by hand (OpenMx):

- **The SUR structure inside a mixture.** Each equation has its own
  regressors, and they may also differ between classes, while the errors
  of the equations are correlated within each class. Mixtures of
  regressions elsewhere either treat several responses as independent
  within a class (flexmix) or give every response the same regressors
  (MoEClust).
- **Random parameters in multivariate mixtures.** Coefficients can vary
  across the units of a panel within each class, in several correlated
  equations at once. Normal random parameters are integrated exactly;
  lognormal, triangular, uniform and gamma ones use maximum simulated
  likelihood with Halton draws (Bhat 2001; Train 2009), correlated
  through a Gaussian copula, and their scales can depend on unit-level
  variables (`het_var_formula`). The random terms can differ by equation
  and by class. Mixed-model software (lme4 and the mixed-model drivers
  of flexmix) handles normal random effects for a single response.
- **One function from SUR to latent class random-parameter SUR.** With
  one class
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  fits an ordinary SUR system (Zellner 1962), with `rpar_formula` a
  random-parameters SUR, and with more classes their latent class
  versions, so the whole hierarchy is fitted, compared and tested with
  the same tools.
- **Restrictions within and across classes.** Coefficients shared by all
  classes, general linear restrictions across classes and equations, and
  class-specific membership formulas.
- **Flexible equations within classes.** Smooth terms with a curve and a
  smoothing parameter for each class (Wood and Fasiolo 2017), effects
  that change over time
  ([`tv()`](https://jwood-iastate.github.io/flexSUR/reference/tv.md))
  with tests of when they change (Shabab et al. 2026), also in the
  membership model, and lasso or adaptive lasso selection of the
  regressors of each class (Khalili and Chen 2007; Städler et al. 2010).
- **Non-normal classes.** Contaminated normal (Mazza and Punzo 2020;
  Perrone and Soffritti 2023), multivariate t (Peel and McLachlan 2000),
  skew-normal and skew-t (Azzalini and Capitanio 2003; Pyne et al. 2009)
  errors in each class, combined with regressors, concomitant variables,
  panels, restrictions and the 14 eigen-decomposition covariance
  families (Celeux and Govaert 1995). With contaminated normal classes,
  each row also gets its posterior probability of being an outlier.
- **Cluster-weighted covariates with a membership model.** Covariates
  whose class-specific distribution informs membership (Diani et al.
  2022; Perrone and Soffritti 2024), alongside a multinomial logit on
  other variables.
- **Survey and panel data.** Units whose rows share a class, first-order
  autoregressive errors within a unit’s class (Beach and MacKinnon
  1978), frequency or sampling weights, cluster-robust (including
  multiway) standard errors (Cameron et al. 2011), and responses missing
  at random within a row, handled in the likelihood rather than by
  dropping rows.
- **Inference and interpretation built for the model.** Observed-
  information, robust, cluster-robust and bootstrap standard errors
  (with the classes of bootstrap replicates aligned); likelihood ratio
  tests that handle variance parameters on the boundary (Self and Liang
  1987); a test of the SUR structure; a parametric bootstrap test for
  the number of classes (McLachlan 1987); predictions with prior or
  posterior class probabilities, unit-level coefficients and marginal
  effects through the class probabilities; and tidymodels support.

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
drivers, lets the observations of a group share a component, and has
drivers for linear mixed models with normal random effects for one
response. flexSUR is specialized to continuous responses with correlated
errors and equation-specific regressors, and adds class-specific
equations, restrictions across classes and equations, heavy-tailed and
skewed classes, and random parameters in several equations with
non-normal and correlated distributions.

## MoEClust: Gaussian mixtures of experts

MoEClust (Murphy and Murphy 2020) fits Gaussian parsimonious clustering
models (Celeux and Govaert 1995) with covariates in the gating network
(class membership) and in the expert network (the component means). When
every response has the same regressors, a mixture of experts with an
unrestricted covariance (`"VVV"`) is an LC-SUR model with identical
equations; the test suite checks that both give the same maximum. Both
offer the 14 parsimonious covariance families (eigenvalue
decompositions), and MoEClust adds a uniform noise component for
outliers. flexSUR offers equation-specific and class-specific regressors
(the SUR structure), shared coefficients, restrictions, contaminated
normal, t, skew-normal and skew-t classes, smooth and time-varying
effects, panels and random parameters.

## mgcv: smooth terms

mgcv fits generalized additive models, including multivariate normal
responses through its `mvn` family. flexSUR calls mgcv at run time to
build the bases and penalties of its smooth terms (`s()`, `te()`,
`ti()`, `t2()`), so they mean the same as in
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), and estimates
the smoothing parameters by the generalized Fellner-Schall method (Wood
and Fasiolo 2017). With one class, one equation and fixed smoothing
parameters, the test suite checks that flexSUR’s estimates equal those
of [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). flexSUR adds
latent classes, with a smooth and a smoothing parameter for each class,
in a system of correlated equations.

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
coefficients, marginal effects, tests of the SUR structure). Several
flexSUR features have no ready-made counterpart there: random parameters
across the units of a panel with non-normal or copula-correlated
distributions and heterogeneous scales, contaminated normal and t
classes, cluster-weighted covariates next to a membership logit, and
responses missing at random in a panel mixture.

## The methodological sources

The model is the seemingly unrelated clusterwise linear regression of
Galimberti and Soffritti (2020). Its authors and colleagues extended it
to contaminated data (Perrone and Soffritti 2023) and to
cluster-weighted models, in which the regressors are also modeled (Diani
et al. 2022; Perrone and Soffritti 2024); both extensions are in flexSUR
(`family = "cn"` and `cw_formula`), as are multivariate t classes (Peel
and McLachlan 2000), skew-normal and skew-t classes in the restricted
form of Pyne et al. (2009; with the estimation of Lin 2009, 2010; Lee
and McLachlan 2014), and the eigen-decomposition covariance families
(Celeux and Govaert 1995). flexSUR adds concomitant variables (a mixture
of experts: Jacobs et al. (1991); Dayton and Macready (1988)),
class-specific specifications, restrictions, panels, autoregressive
errors (Beach and MacKinnon 1978; Parks 1967), weights, responses
missing at random, random parameters within classes (Greene and Hensher
2013), smooth terms (Wood and Fasiolo 2017), time-varying effects
(Shabab et al. 2026) and penalized selection (Khalili and Chen 2007;
Städler et al. 2010). Clusterwise linear regression goes back to DeSarbo
and Cron (1988).

## References

Azzalini, Adelchi, and Antonella Capitanio. 2003. “Distributions
Generated by Perturbation of Symmetry with Emphasis on a Multivariate
Skew *t*-Distribution.” *Journal of the Royal Statistical Society:
Series B (Statistical Methodology)* 65 (2): 367–89.
<https://doi.org/10.1111/1467-9868.00391>.

Bates, Douglas, Martin Mächler, Ben Bolker, and Steve Walker. 2015.
“Fitting Linear Mixed-Effects Models Using lme4.” *Journal of
Statistical Software* 67 (1): 1–48.
<https://doi.org/10.18637/jss.v067.i01>.

Beach, Charles M., and James G. MacKinnon. 1978. “A Maximum Likelihood
Procedure for Regression with Autocorrelated Errors.” *Econometrica* 46
(1): 51–58. <https://doi.org/10.2307/1913644>.

Bhat, Chandra R. 2001. “Quasi-Random Maximum Simulated Likelihood
Estimation of the Mixed Multinomial Logit Model.” *Transportation
Research Part B: Methodological* 35 (7): 677–93.
<https://doi.org/10.1016/S0191-2615(00)00014-X>.

Cameron, A. Colin, Jonah B. Gelbach, and Douglas L. Miller. 2011.
“Robust Inference with Multiway Clustering.” *Journal of Business &
Economic Statistics* 29 (2): 238–49.
<https://doi.org/10.1198/jbes.2010.07136>.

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

Greene, William H., and David A. Hensher. 2013. “Revealing Additional
Dimensions of Preference Heterogeneity in a Latent Class Mixed
Multinomial Logit Model.” *Applied Economics* 45 (14): 1897–902.
<https://doi.org/10.1080/00036846.2011.650325>.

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

Khalili, Abbas, and Jiahua Chen. 2007. “Variable Selection in Finite
Mixture of Regression Models.” *Journal of the American Statistical
Association* 102 (479): 1025–38.
<https://doi.org/10.1198/016214507000000590>.

Lee, Sharon, and Geoffrey J. McLachlan. 2014. “Finite Mixtures of
Multivariate Skew *t*-Distributions: Some Recent and New Results.”
*Statistics and Computing* 24 (2): 181–202.
<https://doi.org/10.1007/s11222-012-9362-4>.

Leisch, Friedrich. 2004. “FlexMix: A General Framework for Finite
Mixture Models and Latent Class Regression in R.” *Journal of
Statistical Software* 11 (8): 1–18.
<https://doi.org/10.18637/jss.v011.i08>.

Lin, Tsung-I. 2009. “Maximum Likelihood Estimation for Multivariate Skew
Normal Mixture Models.” *Journal of Multivariate Analysis* 100 (2):
257–65. <https://doi.org/10.1016/j.jmva.2008.04.010>.

Lin, Tsung-I. 2010. “Robust Mixture Modeling Using Multivariate Skew *t*
Distributions.” *Statistics and Computing* 20 (3): 343–56.
<https://doi.org/10.1007/s11222-009-9128-9>.

Mazza, Angelo, and Antonio Punzo. 2020. “Mixtures of Multivariate
Contaminated Normal Regression Models.” *Statistical Papers* 61 (2):
787–822. <https://doi.org/10.1007/s00362-017-0964-y>.

McLachlan, G. J. 1987. “On Bootstrapping the Likelihood Ratio Test
Statistic for the Number of Components in a Normal Mixture.” *Journal of
the Royal Statistical Society: Series C (Applied Statistics)* 36 (3):
318–24. <https://doi.org/10.2307/2347790>.

Murphy, Keefe, and Thomas Brendan Murphy. 2020. “Gaussian Parsimonious
Clustering Models with Covariates and a Noise Component.” *Advances in
Data Analysis and Classification* 14 (2): 293–325.
<https://doi.org/10.1007/s11634-019-00373-8>.

Neale, Michael C., Michael D. Hunter, Joshua N. Pritikin, et al. 2016.
“OpenMx 2.0: Extended Structural Equation and Statistical Modeling.”
*Psychometrika* 81 (2): 535–49.
<https://doi.org/10.1007/s11336-014-9435-8>.

Parks, Richard W. 1967. “Efficient Estimation of a System of Regression
Equations When Disturbances Are Both Serially and Contemporaneously
Correlated.” *Journal of the American Statistical Association* 62 (318):
500–509. <https://doi.org/10.1080/01621459.1967.10482923>.

Peel, David, and Geoffrey J. McLachlan. 2000. “Robust Mixture Modelling
Using the t Distribution.” *Statistics and Computing* 10 (4): 339–48.
<https://doi.org/10.1023/A:1008981510081>.

Perrone, Gabriele, and Gabriele Soffritti. 2023. “Seemingly Unrelated
Clusterwise Linear Regression for Contaminated Data.” *Statistical
Papers* 64: 883–921. <https://doi.org/10.1007/s00362-022-01344-6>.

Perrone, Gabriele, and Gabriele Soffritti. 2024. “Parsimonious Seemingly
Unrelated Contaminated Normal Cluster-Weighted Models.” *Journal of
Classification* 41 (3): 533–67.
<https://doi.org/10.1007/s00357-023-09458-8>.

Pyne, Saumyadipta, Xinli Hu, Kui Wang, et al. 2009. “Automated
High-Dimensional Flow Cytometric Data Analysis.” *Proceedings of the
National Academy of Sciences* 106 (21): 8519–24.
<https://doi.org/10.1073/pnas.0903028106>.

Self, Steven G., and Kung-Yee Liang. 1987. “Asymptotic Properties of
Maximum Likelihood Estimators and Likelihood Ratio Tests Under
Nonstandard Conditions.” *Journal of the American Statistical
Association* 82 (398): 605–10. <https://doi.org/10.2307/2289471>.

Shabab, Kazi Redwan, Tanmoy Bhowmik, Mohamed H. Zaki, and Naveen Eluru.
2026. “A Joint Count and Generalized Ordered Fractional Split Approach
for Addressing Temporal Instability in Road Safety Analysis.” *Analytic
Methods in Accident Research* 51: 100440.
<https://doi.org/10.1016/j.amar.2026.100440>.

Städler, Nicolas, Peter Bühlmann, and Sara van de Geer. 2010.
“\\\ell_1\\-Penalization for Mixture Regression Models.” *TEST* 19 (2):
209–56. <https://doi.org/10.1007/s11749-010-0197-z>.

Train, Kenneth E. 2009. *Discrete Choice Methods with Simulation*. 2nd
ed. Cambridge University Press.
<https://doi.org/10.1017/CBO9780511805271>.

Van Lissa, Caspar J., Mauricio Garnier-Villarreal, and Daniel Anadria.
2023. “Recommended Practices in Latent Class Analysis Using the
Open-Source R-Package tidySEM.” *Structural Equation Modeling: A
Multidisciplinary Journal*, ahead of print.
<https://doi.org/10.1080/10705511.2023.2250920>.

Verbeke, Geert, and Emmanuel Lesaffre. 1996. “A Linear Mixed-Effects
Model with Heterogeneity in the Random-Effects Population.” *Journal of
the American Statistical Association* 91 (433): 217–21.
<https://doi.org/10.2307/2291398>.

Wood, Simon N., and Matteo Fasiolo. 2017. “A Generalized Fellner-Schall
Method for Smoothing Parameter Optimization with Application to Tweedie
Location, Scale and Shape Models.” *Biometrics* 73 (4): 1071–81.
<https://doi.org/10.1111/biom.12666>.

Zellner, Arnold. 1962. “An Efficient Method of Estimating Seemingly
Unrelated Regressions and Tests for Aggregation Bias.” *Journal of the
American Statistical Association* 57 (298): 348–68.
<https://doi.org/10.1080/01621459.1962.10480664>.
