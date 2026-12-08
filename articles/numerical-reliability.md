# Numerical reliability

Mixture likelihoods have many local maxima, boundaries and flat ridges,
and simulated likelihoods add simulation error. This vignette summarizes
how flexSUR guards against numerical problems and how its results have
been checked.

## Safeguards in the estimator

- **Many starts.** Each fit screens `n_starts` starts (k-means on the
  residuals of the one-class fit, random partitions, random posterior
  matrices) with short ECM runs and runs the best to convergence
  (Biernacki et al. 2003). Every start is recorded in `model$starts`,
  with whether it reached the best log-likelihood.
- **ECM and polishing.** ECM (Meng and Rubin 1993) increases the
  likelihood at every iteration; its solution is then polished by direct
  maximization with the analytic gradient, followed, if the gradient is
  still not small, by at most two safeguarded Newton steps. A fit is
  reported as converged only if the largest absolute element of the
  final gradient is at most 1e-4.
- **Bounded covariance matrices.** The eigenvalues of each error
  covariance matrix are kept within bounds relative to the data
  (Hathaway 1985; Ingrassia 2004), which removes the degenerate maxima
  of Gaussian mixtures.
- **Stable computation.** Log-densities are combined on the log scale
  (log-sum-exp); Cholesky factors replace matrix inverses; with random
  parameters the unit densities use the Woodbury and determinant
  identities instead of each unit’s full covariance matrix.
- **Boundaries flagged.** Random-parameter SDs near zero are flagged in
  `model$rpar$boundary`, and their tests use the boundary distribution
  (Self and Liang 1987).
- **Reproducibility.** Every function that draws random numbers takes a
  `seed`, records it, and leaves the user’s random-number stream
  unchanged; the same seed reproduces the starts, the Halton draws and
  the fit.

## The test suite

Every likelihood is checked against an independent computation (direct
multivariate normal densities; numerical integration for simulated
likelihoods), every gradient against numerical derivatives, and special
cases against other packages: iterated SUR in systemfit, diagonal
mixtures in flexmix, unrestricted mixtures of experts in MoEClust,
one-class random-parameter models in lme4, penalized smooths with fixed
smoothing parameters in mgcv, and one autoregressive series in
[`stats::arima()`](https://rdrr.io/r/stats/arima.html) (see
[`vignette("other-software")`](https://jwood-iastate.github.io/flexSUR/articles/other-software.md)).
The skew-normal and skew-t densities are checked against numerical
integration over their latent variable, and fits with time-varying
effects against fits with the same basis columns built by hand.
Predictions, unit-level coefficients and residuals are checked against
hand computations, including brute-force generalized least squares for
the posterior of random coefficients.

## Simulation study

The script `inst/validation/lcsur-recovery/lcsur-recovery-study.R`
simulates data from ten scenarios (SPEC 8.3) and records, for every fit,
the estimates, the standard errors (observed information and robust
sandwich) and the status. The scenarios cover:

| id | design |
|----|----|
| S1 | 2 classes, 2 equations, different regressors, constant class sizes (n = 500, 2000) |
| S2 | 3 equations, membership logit on a covariate not in the equations |
| S3 | 3 classes, class-specific equations and membership formulas |
| S4 | weakly separated classes (n = 500, 2000) |
| S5 | panel of 300 units x 4 rows |
| S6 | data with diagonal covariances: size of [`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md) |
| S7 | panel 400 x 5, correlated normal random slopes (analytic engine) |
| S8 | as S7 with a lognormal slope, simulation engine with R = 200, 500, 1000 |
| S9 | cross-sectional random slopes (n = 1000, 5000; 1 and 2 classes) |
| S10 | classes versus random parameters: selection rates of BIC and ICL |

    #> flexSUR simulation validation (inst/validation/lcsur-recovery)
    #> Date: 2026-12-06 18:13:00
    #> flexSUR: 0.0.0.9000
    #> REPS = 10  SEED = 2031  STARTS = 5  STARTS_SIM = 3  CORES = 30

| Scenario | Fits | Converged | Best by \>1 start | Seconds | max \|bias\| / MCSE | Coverage (normal) |
|:---|---:|---:|---:|---:|---:|:---|
| S1a | 10 | 1 | 1.0 | 1.5 | 4.3 | 0.7-1 |
| S1b | 10 | 1 | 1.0 | 4.4 | 2.3 | 0.7-1 |
| S2 | 10 | 1 | 1.0 | 4.6 | 1.9 | 0.7-1 |
| S3 | 10 | 1 | 1.0 | 20.9 | 2.4 | 0.8-1 |
| S4a | 10 | 1 | 0.9 | 8.1 | 3.2 | 0.6-0.9 |
| S4b | 10 | 1 | 1.0 | 28.0 | 2.7 | 0.9-1 |
| S5 | 10 | 1 | 1.0 | 1.5 | 2.2 | 0.8-1 |
| S6 | 10 | 1 | 1.0 | 2.5 | 6.2 | 0.9-1 |
| S7 | 10 | 1 | 1.0 | 89.9 | 2.9 | 0.7-1 |
| S8a | 10 | 1 | 1.0 | 238.4 | 2.8 | 0.9-1 |
| S8b | 10 | 1 | 1.0 | 486.5 | 2.7 | 0.9-1 |
| S8c | 10 | 1 | 1.0 | 908.9 | 2.6 | 0.9-1 |
| S9a | 10 | 1 |  | 33.7 | 1.8 | 0.8-1 |
| S9b | 10 | 1 |  | 124.6 | 1.7 | 0.9-1 |
| S9c | 10 | 1 | 1.0 | 1502.7 | 3.0 | 0.7-1 |
| S10a | 10 | 1 | 1.0 | 2.4 | 2.1 | 0.7-1 |
| S10b | 10 | 1 | 1.0 | 26.2 | 2.7 | 0.8-1 |

*Best by \>1 start* is the share of fits whose best log-likelihood was
reached by more than one start, a check that the starts find the same
maximum; it is blank for one-class fits, which use a single
deterministic start. *max \|bias\| / MCSE* is the largest absolute bias
over its Monte Carlo standard error among a scenario’s parameters: with
a dozen or more parameters, values near 3 arise by chance, and the
maximum likelihood estimates of the variances carry the usual
finite-sample downward bias. With few replicates (`REPS` above) the
Monte Carlo errors of all these summaries are large.

**LR test size (S6).**
[`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)
rejected the true diagonal structure in 20.0% of the replicates at the
5% level (MCSE 12.6) and 20.0% at 10%.

**Selection (S10a).** The true model was chosen by BIC in 100% and by
ICL in 100% of the replicates.

**Selection (S10b).** The true model was chosen by BIC in 100% and by
ICL in 100% of the replicates.

The parameter-level results (bias, RMSE, coverage with both covariance
estimators and their Monte Carlo standard errors) are in `summary.csv`,
in the directory given by
`system.file("validation", "lcsur-recovery", package = "flexSUR")`. The
first rows:

    #>    scenario                      term truth         bias  mcse_bias       rmse
    #> 1       S1a Component1:y1:(Intercept)  -1.0 -0.010328632 0.02774149 0.08386293
    #> 2       S1a          Component1:y1:x1   0.5  0.020937910 0.01579908 0.05181598
    #> 3       S1a Component1:y2:(Intercept)   0.0 -0.106907187 0.02472464 0.13011886
    #> 4       S1a          Component1:y2:x2   1.0 -0.014629219 0.01589266 0.04987186
    #> 5       S1a          Component1:y2:x3  -0.5  0.100139377 0.06040424 0.20704092
    #> 6       S1a Component2:y1:(Intercept)   1.0  0.017200742 0.02838743 0.08688199
    #> 7       S1a          Component2:y1:x1  -1.0  0.011427555 0.02080205 0.06344379
    #> 8       S1a Component2:y2:(Intercept)   2.0 -0.001503529 0.02695652 0.08088353
    #> 9       S1a          Component2:y2:x2  -0.5 -0.019143521 0.02011087 0.06329691
    #> 10      S1a          Component2:y2:x3   1.0 -0.019017214 0.05753856 0.17366011
    #>    coverage_normal coverage_robust
    #> 1              0.9             0.9
    #> 2              0.9             0.9
    #> 3              0.9             0.9
    #> 4              1.0             1.0
    #> 5              0.9             0.9
    #> 6              0.7             0.7
    #> 7              0.9             0.9
    #> 8              1.0             1.0
    #> 9              1.0             1.0
    #> 10             1.0             1.0

## References

Biernacki, Christophe, Gilles Celeux, and Gérard Govaert. 2003.
“Choosing Starting Values for the EM Algorithm for Getting the Highest
Likelihood in Multivariate Gaussian Mixture Models.” *Computational
Statistics & Data Analysis* 41 (3–4): 561–75.
<https://doi.org/10.1016/S0167-9473(02)00163-9>.

Hathaway, Richard J. 1985. “A Constrained Formulation of
Maximum-Likelihood Estimation for Normal Mixture Distributions.” *The
Annals of Statistics* 13 (2): 795–800.
<https://doi.org/10.1214/aos/1176349557>.

Ingrassia, Salvatore. 2004. “A Likelihood-Based Constrained Algorithm
for Multivariate Normal Mixture Models.” *Statistical Methods &
Applications* 13 (2): 151–66.
<https://doi.org/10.1007/s10260-004-0092-4>.

Meng, Xiao-Li, and Donald B. Rubin. 1993. “Maximum Likelihood Estimation
via the ECM Algorithm: A General Framework.” *Biometrika* 80 (2):
267–78. <https://doi.org/10.1093/biomet/80.2.267>.

Self, Steven G., and Kung-Yee Liang. 1987. “Asymptotic Properties of
Maximum Likelihood Estimators and Likelihood Ratio Tests Under
Nonstandard Conditions.” *Journal of the American Statistical
Association* 82 (398): 605–10. <https://doi.org/10.2307/2289471>.
