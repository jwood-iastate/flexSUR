# Changelog

## flexSUR 0.0.0.9000

### Shared flexCore engine (CORE-01c)

- The random-parameter draws (Halton points, per-unit uniform blocks,
  standardized draws), the Gaussian-copula terms and gamma copula
  quantiles, the Gauss-Hermite rule and the
  [`check_draws()`](https://rdrr.io/pkg/flexCore/man/check_draws.html)
  result now come from the shared flexCore engine (CORE-01c). The draws
  are identical to before. The compiled likelihood kernel is unchanged;
  its R reference implementation, which the tests compare with it, now
  calls the engine.
- [`check_draws()`](https://rdrr.io/pkg/flexCore/man/check_draws.html)
  is now a method of flexCore’s generic, re-exported by flexSUR; its
  result also has class `flex_check_draws`.

### Suite function names (CORE-02, SUR-04)

flexSUR now uses the flexverse generics defined in flexCore, re-exported
so that flexSUR alone is enough. Because flexSUR has not been released,
the old names are removed without deprecation:

- `marginal_effects()` is now the
  [`eff()`](https://rdrr.io/pkg/flexCore/man/eff.html) method
  (`type = "ame"`, `target = "marginal_mean"`); its `random`, `average`
  and `eps` arguments are unchanged. Note that
  [`eff()`](https://rdrr.io/pkg/flexCore/man/eff.html) takes `newdata`
  before `variables`.
- `smooth_estimates()` is now
  [`smoothest()`](https://rdrr.io/pkg/flexCore/man/smoothest.html).
- `boot_lrt(fit0, fit1, ...)` is now
  `bootstrap_lrtest(restricted, full, ...)`.
- [`class_probs()`](https://rdrr.io/pkg/flexCore/man/class_probs.html),
  [`component_probs()`](https://rdrr.io/pkg/flexCore/man/class_probs.html),
  [`temporal_effects()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html),
  [`temporal_tests()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html),
  [`unit_coefs()`](https://rdrr.io/pkg/flexCore/man/unit_coefs.html) and
  [`rpar_summary()`](https://rdrr.io/pkg/flexCore/man/rpar_summary.html)
  are methods of the flexCore generics, with the same arguments and
  results.
- [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html) is flexCore’s, with
  class `c("flex_tv", "tv")` instead of `fsur_tv`; its designs are
  identical.

### Vignettes and fixes after Phase 11

- New vignette *Error distributions within classes*: the covariance
  structures and the 14 eigen-decomposition families, contaminated
  normal and t classes with outlier probabilities, skew-normal and
  skew-t classes, a comparison of the five families on the travel data,
  and when a non-normal class explains what looks like an extra normal
  class (BIC versus ICL).
- New vignette *Smooth, time-varying and selected effects*: smooth terms
  (an Engel curve on `ce_budget`, with `smooth_estimates()` bands),
  [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html) terms in the
  equations and the membership model with
  [`temporal_effects()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html)
  and
  [`temporal_tests()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html),
  and the lasso and adaptive lasso (on simulated data and on
  `ce_budget`).
- The specifying-models vignette points to the two new vignettes instead
  of repeating them. The other-software vignette lists the new features,
  no longer says that EVE and VVE are missing, and has a section on
  mgcv. The inference, choosing-classes, getting-started,
  random-parameters and numerical-reliability vignettes and the README
  mention the new features where they matter.
- Fix: `marginal_effects()` failed for models with
  [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html) terms, because it
  moved the time variable off the periods of the fit. The time variables
  of [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html) terms are now
  left out (with an error if requested in `variables`), since their
  effects change in steps; other results are unchanged.
- Shorter check: 16 more tests that take 1.4 s or more are skipped on
  CRAN (they run where `NOT_CRAN` is set, as on GitHub Actions), and the
  compiled-kernel test checks one parameter vector per configuration on
  CRAN instead of two. The new vignettes reuse fits instead of refitting
  them, fit the covariance comparison with one start (same fits) and run
  the simulated lasso on a grid of 5 values instead of 8 (same
  coefficients set to zero, selected at a different grid value). No
  estimate of a test fixture changes. Locally, `R CMD check --as-cran`
  with `NOT_CRAN=false` takes 6.4 minutes instead of 7.5.

### Phase 11 (group 3): skewed classes and time-varying effects

- New `family = "sn"` (skew-normal) and `"st"` (skew-t) in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md):
  restricted multivariate skew errors in each class (Azzalini and Dalla
  Valle 1996; Azzalini and Capitanio 2003), in the form of Pyne et al.
  (2009), with one skewness vector per class (`Component<k>:delta:<eq>`,
  block `"skew"` of [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)) and, for the skew-t,
  one degrees of freedom per class. The regression coefficients are
  those of the location;
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) use the class
  means (location plus the skewness shift) and covariances. ECM uses the
  closed-form conditional expectations of the latent variables (Lin
  2009, 2010; Lee and McLachlan 2014), with a start for the skewness
  from the third moments of the residuals (zero skewness is a stationary
  point of ECM). The log-density is computed with
  [`lbeta()`](https://rdrr.io/r/base/Special.html) so that it stays
  accurate at large degrees of freedom. Not available with random
  parameters or `missing = "mar"`; quantile residuals are not available
  (use `type = "response"` or `"mahalanobis"`). Tests check the density
  against numerical integration over the latent variable, zero skewness
  against the normal and t families, the gradient against numDeriv (also
  with the diagonal and VVE covariances and a membership model),
  monotone ECM, the moments against simulated draws, and recovery of the
  parameters.
- New [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html) formula term
  for time-varying effects (temporal instability), adapted from
  flexCountReg: `tv(x, time = t)` replaces the coefficient of `x` by one
  effect per period, in the equation formulas, `class_formula` and the
  membership formula, with the bases `"step"` (default), `"level"`,
  `"hinge"` (Shabab et al. 2026) and `"smooth"` (rewritten as the
  varying-coefficient smooth `s(t, by = x)`; equations only).
  `tv(1, time = t)` is a time-varying intercept. Columns are named as
  `x1:year2020` or `x1:year_step2021`. The periods are stored in the
  terms, so [`predict()`](https://rdrr.io/r/stats/predict.html) on new
  data uses those of the fit (`new_time = "nearest"` uses the nearest
  period’s effect for a new period). New
  [`temporal_effects()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html)
  gives the effect in each period, class and equation (and in the
  membership logit) with delta-method standard errors, and
  [`temporal_tests()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html)
  gives Wald tests that the effects are equal in all periods and in
  adjacent periods. Tests check fits with
  [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html) against fits with
  hand-made basis columns (equations and membership), the equality of
  the bases, the effects and tests against direct computations, and
  prediction.
- [`temporal_effects()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html)
  and
  [`temporal_tests()`](https://rdrr.io/pkg/flexCore/man/temporal_effects.html)
  are generics. With both flexSUR and flexCountReg attached, the one
  attached last masks the other’s functions; call
  `flexCountReg::temporal_effects()` for its models. A formula of
  flexSUR always uses flexSUR’s
  [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html).
- Results without [`tv()`](https://rdrr.io/pkg/flexCore/man/tv.html)
  terms or the skewed families are unchanged.
- The specifying-models vignette has sections on skewed classes and on
  time-varying effects.

### Phase 11 (group 2): lasso and serial correlation

- New `penalty = "lasso"` or `"adaptive"` and `lambda` in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md):
  an L1 penalty on the regression coefficients of the classes (not the
  intercepts, smooth terms or coefficients in `restrictions`; a shared
  coefficient is penalized once), for variable selection within classes
  (Tibshirani 1996; Zou 2006; Khalili and Chen 2007; Städler, Bühlmann
  and van de Geer 2010). The lasso weights each coefficient by the
  standard deviation of its regressor; the adaptive lasso by one over
  its unpenalized estimate. The regression step of ECM maximizes the
  penalized expected complete-data log-likelihood exactly by coordinate
  descent with soft-thresholding (Friedman, Hastie and Tibshirani 2010),
  so coefficients are exactly zero and ECM stays monotone; polishing
  works on the nonzero coefficients. `lambda = NULL` fits a grid of
  `n_lambda` values (new in
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md),
  with `lambda_min_ratio`) from both ends, the unpenalized fit and the
  fit with every penalized coefficient at zero, because the penalized
  likelihood is not concave. It keeps the better fit at each value and
  selects the lowest BIC (df = the parameters minus the zeros),
  extending the grid upward when the lowest BIC is at its top. The path
  is stored in `lasso$path`. Standard errors are those of the nonzero
  coefficients given the selection;
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) give the zeros no
  standard error (`NA`; zero rows of
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)). Not available with
  `stderr = "boot"`, `algorithm = "direct"`, or lognormal or gamma
  random parameters.
- New `time_var` in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md):
  first-order autoregressive errors within the units of `group_var`, one
  autocorrelation per equation and class (`Component<k>:rho:<eq>`, block
  `"ar"` of [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)). The likelihood is
  exact: the first observed period comes from the stationary
  distribution (Beach and MacKinnon 1978; Parks 1967), and a gap of h
  periods uses Phi^h, so periods need not be consecutive. The regression
  step is GLS on quasi-differenced data; the covariances and
  autocorrelations take a generalized EM step (BFGS on the expected
  complete-data log-likelihood with analytic scores). The class
  covariance is then that of the innovations, and
  [`summary()`](https://rdrr.io/r/base/summary.html) labels it so and
  prints the autocorrelations.
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`class_probs()`](https://rdrr.io/pkg/flexCore/man/class_probs.html)
  and [`simulate()`](https://rdrr.io/r/stats/simulate.html) follow the
  serial structure (the row densities of `predict(type = "density")` use
  the stationary covariance). Available with the normal family,
  `missing = "drop"`, no random parameters and the four basic covariance
  structures; not with `stderr = "boot"`. Tests check the likelihood
  against the normal density of each unit’s whole error vector, the
  gradient against numDeriv, and one class with one long series against
  [`stats::arima()`](https://rdrr.io/r/stats/arima.html).
- Results without `penalty` or `time_var` are unchanged.
- The specifying-models vignette has sections on serial correlation and
  on variable selection, and the inference vignette notes that the
  bootstrap is not available with either.

### Phase 11 (group 1): parallel starts, EVE and VVE, smooth terms

- `lcsur_control(cores = )` runs the start search (screening runs, then
  the runs to convergence and polishing) and the bootstrap replicates on
  several processes: forked on Unix-alikes
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)),
  a socket cluster on Windows. Every start and replicate already had its
  own seed, so the estimates, start table and bootstrap replicates are
  identical for any number of cores, and the caller’s random number
  stream is unchanged. `parallel` joins Imports. The default
  (`cores = 1`) leaves every result unchanged.
- `covariance = "EVE"` and `"VVE"` complete the eigen-decomposition
  families: a common orientation with variable shapes (and equal or
  variable volumes). Their covariance step alternates closed-form
  volumes and shapes with the majorization-minimization orientation step
  of Browne and McNicholas (2014), warm-started from the current
  covariances so that ECM stays monotone; mclust is their oracle in the
  tests. They depend on the units of the responses and get the warning
  of the other such families. Results of the other families are
  unchanged.
- Smooth terms `s()`, `te()`, `ti()` and `t2()` in the equation formulas
  (and `class_formula`), as in generalized additive models. mgcv (now in
  Suggests, and needed only for these terms) builds the bases and
  penalties; flexSUR maximizes the penalized log-likelihood (penalized
  GLS step in ECM, penalized polishing), each class’s copy of a smooth
  with its own smoothing parameter, chosen by the generalized
  Fellner-Schall method (Wood and Fasiolo 2017) unless the new `sp`
  argument fixes them. Standard errors use the Bayesian covariance;
  `df`, AIC, BIC and ICL use the effective degrees of freedom.
  [`summary()`](https://rdrr.io/r/base/summary.html) replaces the basis
  coefficients by a table of the smooths (EDF, basis dimension,
  smoothing parameters, a Wald test with the integer-rank pseudo-inverse
  of Wood 2013), and the new `smooth_estimates()` evaluates them with
  pointwise and simultaneous (simulated, seeded) confidence bands.
  Prediction on new data rebuilds the bases with
  [`mgcv::PredictMat()`](https://rdrr.io/pkg/mgcv/man/smoothCon.html).
  Smooth terms are available in the equations only (not in the
  membership and other auxiliary formulas), and bootstrap standard
  errors are not available with them (documented in
  [`?lcsur`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
  `?smooth_estimates` and the inference vignette).
- Fixes from review of the above:
  - EVE and VVE find the common orientation among several candidates
    (weighted sums of the normalized matrices, and each matrix), so
    covariances that share axes keep them when their mean has a repeated
    eigenvalue (as `[5, 4; 4, 5]` and `[5, -4; -4, 5]`, which became 5 I
    in the parameters), also when they are nearly spherical (near ties
    of the criterion are settled by the off-diagonal mass left by each
    candidate). The covariance step scores its candidates by the
    objective at the orientation it returns, also when the iteration
    limit is reached, and keeps the current covariances when neither
    improves on them, so ECM stays monotone. Fits of the test fixtures
    change by less than 1e-9.
  - A smooth in `shared` must have the same basis in every class; a
    different specification (as `s(x, k = 5)` and `s(x, k = 7)` through
    `class_formula`) is an error, where it left coefficients
    unpenalized.
  - Smooths of expressions, as `s(log(x))`, predict on new data (which
    needs `x`), and `smooth_estimates()` evaluates them on a grid of the
    expression’s range, in a column named `log(x)`. The expressions are
    evaluated in the formula’s environment, so functions from stats (as
    [`qlogis()`](https://rdrr.io/r/stats/Logistic.html)) or the user’s
    own work.
  - `smooth_estimates()` passes the level of a factor `by` variable as a
    factor.
  - Estimated smoothing parameters are refused when `restrictions`
    involve the coefficients of a smooth (the Fellner-Schall update does
    not account for the restriction); give `sp`.
  - With `cores > 1` on Windows, the start-search tasks sent to the
    workers no longer carry the settings (through unforced arguments),
    whose formulas’ environments made
    [`serialize()`](https://rdrr.io/r/base/serialize.html) warn
    “‘package:flexSUR’ may not be available when loading” when they were
    under an attached package (as in `devtools::test()`). Results were
    not affected.

### Portability

- flexSUR now requires R (\>= 4.5.0), up from 4.1.0. Current releases of
  some suggested packages no longer install on older R (lme4 needs
  Matrix, which needs R \>= 4.4; systemfit’s dependency chain needs
  Deriv, which needs R \>= 4.5), so the package could no longer be
  checked in full there.
- The compiled simulation kernel also builds under C++14 (an ambiguous
  `Rcpp::RObject` conversion stopped the build). Results are unchanged.
- Faster checks with the settings CRAN uses: the slowest tests (37 tests
  of 1.4 seconds or more: numerical-derivative, quadrature and oracle
  comparisons and recovery fits) now run only where `NOT_CRAN` is set,
  as on GitHub Actions, and the slowest examples and vignette chunks use
  fewer starts, draws or classes. The fitted models of the vignettes are
  unchanged except that the travel-data
  [`select_classes()`](https://jwood-iastate.github.io/flexSUR/reference/select_classes.md)
  table now reports one start per model.

### Documentation

- The README, the package help page,
  [`?lcsur`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and the specifying-models vignette explain that one class gives an
  ordinary SUR system (and, with random parameters, a random-parameters
  SUR), the baseline for latent class models, and compare it with a
  two-class fit.
- The README and vignettes show
  [`summary()`](https://rdrr.io/r/base/summary.html) output, and the
  README shows a tidymodels workflow with
  [`lcsur_reg()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_reg.md).
- The “Relation to other software” vignette gains a section on what is
  particular to flexSUR, and no longer says that contaminated classes
  and cluster-weighted covariates are missing (both were added in Phase
  10); its MoEClust, flexmix and OpenMx comparisons are updated.
- The README,
  [`?lcsur`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and the specifying-models vignette now say that per-row outlier
  probabilities (`predict(type = "outlier")`) exist for contaminated
  normal classes only, as the code has always required.

### Real example data

- New dataset `nhts_travel`: daily distance and travel time (logs) of
  2,547 adults in a random subset of 1,500 households of the 2025
  National Household Travel Survey (FHWA; U.S. Government Work), with
  person and household covariates and survey weights. Households are the
  natural `group_var`. Built by `data-raw/nhts_travel.R` from the
  public-use CSV files.
- New dataset `ce_budget`: budget shares of groceries, housing and
  transportation (and log total spending) of 1,000 consumer units over
  two to four quarterly interviews (2,451 rows), from the 2025 Consumer
  Expenditure Survey Interview public-use microdata (BLS; public
  domain). Consumer units are the natural `group_var`, and the panel
  supports random slopes. Built by `data-raw/ce_budget.R`; BLS refuses
  unidentified automated downloads, so the script reads a downloaded
  `intrvw25.zip` (`CE_ZIP`) or downloads with a User-Agent that carries
  the user’s contact details (`BLS_USER_AGENT`).
- The examples of the main functions now use `nhts_travel` and
  `ce_budget` instead of simulated data
  ([`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md)
  and `lcsur_example` keep simulated examples), and so does the README.
  The getting-started, specifying-models, random-parameters and
  choosing-classes vignettes gain real-data sections (households sharing
  a class, a contaminated normal error flagging outlying days,
  correlated random slopes in budget shares, and the choice of the
  number of classes).
- The README says that installing from source needs a compiler toolchain
  (Rtools on Windows, the Xcode Command Line Tools on macOS).
- The multivariate t family (`family = "t"`) now cites Peel and
  McLachlan (2000).

### Phase 10 (P4): eigen-decomposition covariance families

- `covariance` accepts the three-letter codes of the eigen-decomposition
  families (Celeux and Govaert 1995), Sigma_k = lambda_k D_k A_k D_k’.
  `"VVV"`, `"EEE"`, `"VVI"` and `"EEI"` are aliases of `"unrestricted"`,
  `"equal"`, `"diagonal"` and `"diagonal_equal"` (identical results),
  and `"EII"`, `"VII"`, `"VEI"`, `"EVI"`, `"VEE"`, `"EEV"`, `"VEV"` and
  `"EVV"` are new. Their covariance CM-steps are closed form or short
  alternating iterations; polishing and standard errors use log volumes,
  log shapes and Cayley-transformed orientations, with analytic scores.
  [`coef()`](https://rdrr.io/r/stats/coef.html) reports the implied
  variances and covariances. They work with every other feature (panels,
  weights, missing responses, heavy tails, cluster-weighted covariates,
  random parameters). EVE and VVE followed in Phase 11.
- A warning when a family that depends on the units of the responses
  (EII, VII, EEV, VEV) is used with responses whose standard deviations
  differ by more than a factor of 10.
- `mclust` joins Suggests as a test oracle for intercept-only fits.
- New validation study `inst/validation/s10-extensions` (heavy tails,
  cluster-weighted covariates and MAR missingness).

### Phase 10 (P3): cluster-weighted SUR

- New arguments `cw_formula` and `cw_covariance` of
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md):
  continuous covariates with a normal distribution in each class (Diani,
  Galimberti and Soffritti 2022; Perrone and Soffritti 2024), so their
  distribution also informs class membership. New parameters
  `Component<k>:CW:mean:<x>` and `Component<k>:CW:Psi:<a>:<b>` (block
  `"cw"`), with closed-form ECM steps and analytic scores. Works with
  the membership logit, panels, weights, missing responses, heavy tails
  and random parameters.
- With `cw_formula`, prior class probabilities
  ([`class_probs()`](https://rdrr.io/pkg/flexCore/man/class_probs.html),
  predictions without responses,
  [`simulate()`](https://rdrr.io/r/stats/simulate.html)) use the
  covariates’ densities, and `predict(type = "density")` is the density
  of the responses given the covariates. The log-likelihood is that of
  the responses and the covariates jointly.
- Starting partitions by k-means also use the standardized covariates.
- Models without `cw_formula` are unchanged.

### Phase 10 (P2): heavy-tailed classes

- New argument `family = c("normal", "cn", "t")` of
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md):
  within each class the errors of a row follow a contaminated normal,
  (1 - alpha_k) N(0, Sigma_k) + alpha_k N(0, eta_k Sigma_k) (Mazza and
  Punzo 2020; Perrone and Soffritti 2023), or a multivariate t with df_k
  degrees of freedom. New parameters `Component<k>:alpha` and
  `Component<k>:eta`, or `Component<k>:df` (block `"tail"` in
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html)). The ECM keeps
  closed-form steps (row-weighted GLS and scatter matrices; a
  one-dimensional step for the degrees of freedom), and the analytic
  gradient covers the tail parameters, so every standard-error type
  works. Works with panels (contamination per row), weights,
  restrictions, shared coefficients, every covariance structure and
  `missing = "mar"`; not with random parameters.
- `predict(type = "outlier")` and the `.outlier` column of
  [`augment()`](https://generics.r-lib.org/reference/augment.html) give
  each row’s posterior probability of contamination (`family = "cn"`).
  Predictive variances, quantile residuals, prediction intervals and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) use the
  heavy-tailed distributions.
- The default `family = "normal"` leaves every existing result
  unchanged.

### Phase 10 (P5): responses missing at random

- New argument `missing = c("drop", "mar")` of
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).
  With `"mar"` a row keeps its observed responses and contributes their
  marginal density (both random-parameter engines integrate over the
  observed rows of a unit); the EM imputes the conditional moments of
  the missing responses (by pattern of observed responses), and the
  scores use the pattern’s precision, so standard errors of every type
  work. Rows missing every response, or a regressor, are still dropped.
  The default `"drop"` keeps earlier results, and `"mar"` with no
  missing response gives the same fit.
- `predict(type = "impute")` returns the conditional means of missing
  responses given the observed ones; residuals of missing responses are
  `NA`, and Mahalanobis residuals use the observed responses.

### Phase 10 (P6(b)): correlated non-normal random parameters

- `correlated = TRUE` or `"within_equation"` now accepts non-normal
  `rpardists` (simulation engine), through a Gaussian copula: latent
  normals e = L_k z with covariance Omega_k = L_k L_k’, mapped to each
  term’s distribution (lognormal exp(beta + e_q); triangular, uniform
  and gamma by their quantile functions at Phi(e_q / sigma_q)). Each
  coefficient keeps its marginal distribution, and the parameters are
  the Cholesky elements as for correlated normal terms. With a diagonal
  L the model equals the uncorrelated one, and with normal terms the
  correlated normal model, so existing fits are unchanged.
- [`rpar_summary()`](https://rdrr.io/pkg/flexCore/man/rpar_summary.html)
  reports the latent correlations (`cor`) and, for copula models, the
  correlations of the coefficients themselves (`cor_coef`, by
  Gauss-Hermite quadrature, with delta-method standard errors);
  [`summary()`](https://rdrr.io/r/base/summary.html) prints both.
  Predictive variances,
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
  [`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md)
  (whose `rpar_cor` now accepts non-normal terms) follow the copula.

### Phase 10 (P6(a)): heterogeneity in the random-parameter variances

- `het_var_formula` (in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
  as in flexCountReg) makes the scales of the random parameters depend
  on unit-level variables: the scales of class k are multiplied by
  exp(s_u’ phi_k), so Omega_uk = exp(2 s_u’ phi_k) Omega_k. New
  parameters `Component<k>:HetVar:<column>` (`Shared:HetVar:<column>`
  with `shared_rpar = TRUE`), block `"hetvar"` in
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html). Both engines and
  every distribution; the ECM updates phi by a conditional maximization
  of the observed likelihood (ECME). Predictions,
  [`unit_coefs()`](https://rdrr.io/pkg/flexCore/man/unit_coefs.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) and quantile
  residuals use the unit-specific scales. Models without
  `het_var_formula` are unchanged.

### Phase 10 (P1): compiled kernels

- The per-unit loops of the random-parameter engines are compiled C++
  (Rcpp, a new dependency): the simulation-engine moments (draw weights,
  posterior moments, scores) and, with two or more random terms, the
  analytic engine’s per-unit Cholesky solves, with their own accurate
  [`exp()`](https://rdrr.io/r/base/Log.html) (MinGW’s, used by R on
  Windows, is slow). On a two-class panel of 300 units x 5 rows the
  analytic fit is about 7x faster and a simulation-engine fit (normal
  and lognormal terms, 200 draws) about 3x (its kernel 4-6x); gamma
  terms gain little
  ([`qgamma()`](https://rdrr.io/r/stats/GammaDist.html) dominates).
  Results agree with the R code (kept as a reference for the tests) to
  rounding; fits agree to optimizer tolerance.

### Phase 9: validation, documentation, release preparation

- Simulation validation `inst/validation/lcsur-recovery/` (SPEC 8.3):
  ten scenarios (S1-S10) covering separation, membership covariates,
  class-specific specifications, panels, the size of
  [`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md),
  correlated and lognormal random parameters (with 200, 500 and 1000
  draws), cross-sectional random slopes and the selection between
  classes and random parameters. The data are simulated independently of
  [`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md);
  every data set has its own L’Ecuyer-CMRG stream. The installed results
  are a 10-replicate run that checks the script; the full run (200
  replicates) is left to the maintainer. The share of fits whose best
  log-likelihood was reached by more than one start is `NA` for
  one-class fits, which run one deterministic start.
- Seven vignettes: *Getting started*, *Specifying models*, *Random
  parameters within classes*, *Choosing the number of classes*,
  *Inference and prediction*, *Numerical reliability* (reads the
  installed validation results) and *Relation to other software*.
- README with an example, pkgdown reference groups and articles,
  `cran-comments.md`, and the repository URLs in DESCRIPTION.
- `marginal_effects()` gives `NA` (not `NaN`) test statistics and
  p-values for effects that are zero by construction.

### Phase 8: methods, model comparison, tidymodels

- [`predict()`](https://rdrr.io/r/stats/predict.html) gives mixture
  means (`type = "response"`), class means (`"class"`), predictive
  covariances (`"variance"`), class probabilities (`"membership"`) and
  log predictive densities (`"density"`), with the prior class
  probabilities or the posterior ones given the unit’s responses
  (`conditioning`). With random parameters, `random = "marginal"`
  integrates them out (closed-form moments for every distribution) and
  `random = "conditional"` uses their posterior given the unit’s
  responses. `history` supplies earlier rows of the same units for
  posterior conditioning of new rows. Delta-method standard errors
  (`se.fit`) and confidence intervals, and simulated prediction
  intervals (`seed`, recorded; the user’s RNG stream is untouched).
- [`class_probs()`](https://rdrr.io/pkg/flexCore/man/class_probs.html)
  (alias
  [`component_probs()`](https://rdrr.io/pkg/flexCore/man/class_probs.html)),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) with types
  `"response"`, `"class"`, `"mahalanobis"` (posterior-weighted) and
  `"quantile"` (standard normal under the model).
- [`unit_coefs()`](https://rdrr.io/pkg/flexCore/man/unit_coefs.html):
  posterior means and SDs of each unit’s coefficients, by class and
  overall (analytic engine: mixed-model conditional moments; simulation
  engine: likelihood-weighted draws).
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) draws responses
  (classes, random parameters, errors) from a fitted model;
  [`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md)
  simulates data from a specified LC-SUR model and returns the truth
  named as [`coef()`](https://rdrr.io/r/stats/coef.html) of the matching
  fit.
- [`anova()`](https://rdrr.io/r/stats/anova.html) for nested models with
  the same number of classes: chi-squared likelihood ratio tests, the
  50:50 mixture of chi-squared(0) and chi-squared(1) for one extra
  random-term variance, and a flag for a conservative p-value when
  several variances are on the boundary.
  [`sur_test()`](https://jwood-iastate.github.io/flexSUR/reference/sur_test.md)
  tests diagonal error covariances (SUR versus separate regressions
  within classes). `boot_lrt()` is the parametric bootstrap likelihood
  ratio test for any nested pair, including different numbers of
  classes.
  [`select_classes()`](https://jwood-iastate.github.io/flexSUR/reference/select_classes.md)
  fits a range of numbers of classes and tabulates the information
  criteria, entropy and start diagnostics.
- `marginal_effects()`: average (or row-level) derivatives of the
  mixture means, including effects through the membership model, with
  delta-method standard errors.
- [`update()`](https://rdrr.io/r/stats/update.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html),
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) methods.
- broom-style
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`glance()`](https://generics.r-lib.org/reference/glance.html) and
  [`augment()`](https://generics.r-lib.org/reference/augment.html)
  (generics re-exported).
- tidymodels:
  [`lcsur_reg()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_reg.md)
  is a parsnip model with engine `"flexSUR"` (several outcomes as
  `cbind(y1, y2) ~ x`; equation formulas and the other
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  arguments as engine arguments; predictions `.pred_<y>` with confidence
  and prediction intervals; case weights; workflows with
  [`add_variables()`](https://workflows.tidymodels.org/reference/add_variables.html)).
- New dataset `lcsur_example` (200 units x 3 rows, two classes, two
  equations, a membership covariate and one random coefficient).
- The fitted model stores the settings and random-parameter design
  needed to rebuild its likelihood on new data (`model$settings`,
  `model$rp_design`); estimates are unchanged.
- Fix:
  [`sim_lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/sim_lcsur.md)
  failed when `rpar` or `rpar_cor` named only some of the classes.
- New imports `generics` and `tibble`; new suggested packages `parsnip`,
  `workflows`, `hardhat` and `rlang`.

### Phase 7: random parameters, simulation engine

- Non-normal random parameters: `rpardists` accepts `"n"` (normal),
  `"ln"` (lognormal, `exp(location + scale Z)`), `"t"` (triangular, mode
  and half-width), `"u"` (uniform, center and half-width) and `"g"`
  (gamma, mean and SD), with flexCountReg’s parametrizations. A single
  value applies to every random term.
- `rpar_engine = "simulation"` (chosen by `"auto"` whenever a term is
  not normal) maximizes the simulated likelihood with `rpar_draws` draws
  per unit. The draws are shared by the classes (common random numbers)
  and come from `lcsur_control(draw_type =)`: `"halton_shifted"`
  (default; one block of Halton points per unit with its own random
  shift), `"halton_scrambled"` (random digit permutations) or
  `"pseudo"`. The Halton sequences are computed internally. Draws come
  from a seed derived from `seed`, which is recorded in
  `model$rpar$draw_seed`; the user’s random-number stream is not
  touched.
- The simulated unit densities reuse the analytic engine’s per-unit
  sums, so no n x R matrix is formed; units are processed in blocks of
  at most `lcsur_control(rpar_chunk)` unit-draw-class cells. The
  gradient is analytic (the derivative of the gamma quantile in its
  shape uses a central difference).
- ECM over classes and draws: the E-step gives the posterior class
  probabilities and draw weights; for normal, triangular and uniform
  terms the regression, covariance and scale CM-steps are closed form;
  with lognormal or gamma terms a generalized EM step (a few BFGS
  iterations on the expected complete-data log-likelihood) replaces
  them. ECM is capped at `rpar_em_maxit` iterations, after which direct
  maximization with the analytic gradient finishes the fit.
- Scales are signed during estimation; afterwards they are made positive
  and the draws of that class are re-signed, so the likelihood is
  unchanged (`model$rpar$signs`). Gamma SDs enter squared and keep sign
  1.
- New
  [`check_draws()`](https://rdrr.io/pkg/flexCore/man/check_draws.html):
  refits from the estimates with more draws (and new draws) and reports
  the change in the log-likelihood, coefficients and standard errors.
- [`rpar_summary()`](https://rdrr.io/pkg/flexCore/man/rpar_summary.html)
  gives the location, scale, mean, SD, median, 5th and 95th percentiles
  and share of positive coefficients for every distribution (closed
  forms), with delta-method standard errors.
  [`summary()`](https://rdrr.io/r/base/summary.html) names the
  distributions and the engine.
- Validated against an average over the draws computed independently
  with
  [`mvtnorm::dmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/Mvnorm.html),
  `numDeriv` gradients,
  [`randtoolbox::halton()`](https://rdrr.io/pkg/randtoolbox/man/quasiRNG.html),
  the analytic engine at R = 5000 draws (SPEC 8.2(7)),
  [`integrate()`](https://rdrr.io/r/stats/integrate.html) quadrature for
  every distribution (SPEC 8.2(8)) and a 20-replicate recovery study of
  scenario S8 (`inst/validation/s8-rpar-sim/`).
- Polishing ends with at most two Newton steps (numerical Hessian of the
  analytic gradient, step halving) when maxLik stops with max
  \|gradient\| above 1e-4, which can happen when its relative function
  tolerance is met first in large samples. A step is kept only if the
  information is positive definite, the log-likelihood does not
  decrease, the covariance matrices stay within their eigenvalue bounds
  and the gradient shrinks; `model$numerical$polish_method` then ends in
  `"+Newton"`. Only fits that used to end with a gradient above 1e-4
  (and the “may not have converged” warning) can change, by moving to
  the nearby maximum; no existing test fixture changed.
- Models without random parameters, and normal random parameters with
  the analytic engine, are otherwise unchanged.

### Phase 6: random parameters, analytic engine

- Random parameters within classes: `rpar_formula` (one-sided formulas
  by equation; a random intercept needs an explicit `1`), `class_rpar`
  (class-specific random terms, `NULL` for none in a class),
  `correlated` (`FALSE`, `"within_equation"` or `TRUE`), `shared_rpar`
  (one covariance matrix for all classes) and `rpardists` (only normal,
  `"n"`, so far). The coefficient of a random term in
  [`coef()`](https://rdrr.io/r/stats/coef.html) is its mean.
- Normal random parameters are integrated out exactly (analytic engine):
  the class density of a unit is that of a linear mixed model, computed
  by the Woodbury and determinant identities from per-unit sums, without
  forming a unit’s covariance matrix. ECM treats the random parameters
  as missing data (E-step: their conditional means and covariances;
  CM-steps: GLS on the adjusted responses, the error covariance with the
  expected random part, and Omega_k in closed form). The analytic
  gradient uses the Fisher identity. `rpar_engine = "simulation"` and
  non-normal distributions are not implemented yet (informative errors).
- Scales are unconstrained (`Component<k>:SD:<eq>:<column>`, or the
  Cholesky elements `Component<k>:Chol:<eq>:<col>|<eq>:<col>`, packed by
  column; `Shared:` with `shared_rpar`), in a new `"rpar"` block after
  the covariance block (`coef(fit, block = "rpar")`). After estimation
  SDs and Cholesky diagonals are made positive (sign normalization, as
  in flexCountReg).
- Identification checks: a random intercept without panels is an error;
  random slopes without panels give a warning (a stronger one when they
  are correlated across equations); panels where most units have one row
  give a warning.
- New
  [`rpar_summary()`](https://rdrr.io/pkg/flexCore/man/rpar_summary.html):
  means, SDs, medians, 5th and 95th percentiles, shares of positive
  coefficients and correlations of the random parameters, with
  delta-method standard errors.
  [`summary()`](https://rdrr.io/r/base/summary.html) shows a table of
  random parameters per class (and their correlations), gives no z tests
  for the scales, and warns about SDs at the boundary (relative SD below
  `lcsur_control(rpar_sd_tol)`).
  [`print()`](https://rdrr.io/r/base/print.html) shows the
  random-parameter SDs of each class. The fitted object gains
  `model$rpar`.
- Validated against lme4 (`lmer(REML = FALSE)`: correlated and
  uncorrelated random intercepts and slopes, and a diagonal SUR system
  as a sum of mixed models), one-dimensional
  [`integrate()`](https://rdrr.io/r/stats/integrate.html) quadrature,
  [`mvtnorm::dmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/Mvnorm.html)
  with the full unit covariance, and flexmix `FLXMRlmm` mixtures of
  random-intercept models. With zero scales the likelihood is exactly
  that of the model without random parameters.
- A fit is now `converged` when ECM **or** the polishing converged and
  the final max \|gradient\| is at most 1e-4 (before, ECM had to
  converge). The best start is chosen among the polished candidates by
  the same rule. This changes only the `converged` flag, the “did not
  converge” warning and, possibly, which start is selected when a start
  whose ECM stopped at `em_maxit` polished to a higher log-likelihood.
  No existing test fixture changed. New
  `model$numerical$polish_converged`.
- Models without random parameters are otherwise unchanged.

### Phase 5: panels and weights

- `group_var` (column name(s) of `data`) fits panels: all rows of a unit
  belong to the same class, so the row log-densities of a unit are
  summed before mixing over classes. Posteriors, prior class
  probabilities, the membership design, the scores and the entropy are
  per unit; the regression and covariance steps use the rows, weighted
  by their unit’s posteriors. Rows are independent given the class (no
  serial correlation within a class). Membership variables and weights
  must be constant within a unit; rows with a missing identifier are
  dropped.
- `weights` (a column name or a numeric vector) and the new
  `weight_type = c("frequency", "sampling")`, as in flexCountReg.
  Frequency weights equal replicating the units (likelihood, estimates,
  observed information, robust covariance, AIC and BIC, whose sample
  size is the total weight). Sampling weights give a pseudo-likelihood:
  robust standard errors by default (meat sum (w s)(w s)’ times G / (G -
  1)), no bootstrap, and a note in
  [`summary()`](https://rdrr.io/r/base/summary.html) that AIC, BIC and
  likelihood-ratio tests are not valid. Zero weights are allowed; rows
  with a missing weight are dropped.
- Robust standard errors use the scores of whole units, so with panels
  they are robust to dependence within units. Cluster-robust standard
  errors need clusters that contain whole units (an error otherwise).
- The bootstrap resamples units (whole panels). With frequency weights
  it draws the units’ frequencies from a multinomial distribution (as in
  flexCountReg), which needs whole-number weights.
- Starts of panels are drawn per unit: k-means on the units’ mean
  residuals, random partitions of the units. A user partition or
  posterior matrix can be given per unit, per analysis row or per row of
  the data.
- New `lcsur_control(permute_start = TRUE)`: with non-exchangeable
  classes, a user partition or posterior start is also tried under label
  permutations (the default, `FALSE`, keeps its labels).
- [`logLik()`](https://rdrr.io/r/stats/logLik.html) reports the sample
  size of BIC as its `nobs` attribute, so
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) agrees with `fit$BIC` with
  weights; [`nobs()`](https://rdrr.io/r/stats/nobs.html) is still the
  number of units. Without weights nothing changes.
- With weights, `class_sizes` gives the weighted mean prior probability
  and weighted modal counts.
- The model object gains `unit` (the unit of each row), `unit_ids`,
  `n_units`, `n_bic`, `panel`, `group_var`, `weighted` and
  `weight_type`; `prior` and `posterior` have one row per unit (named by
  the unit identifiers with panels). `model$unit_ids` used to hold the
  row numbers.
- Validation script `inst/validation/s5-panel/s5-study.R` (scenario S5:
  a panel of 300 units with 4 rows each and a unit-level membership
  covariate), with coverage of both the observed-information and robust
  standard errors.

### Phase 4: specification flexibility

- `class_formula = list(Class2 = list(y2 = ~ x1))` replaces the
  right-hand side of an equation in a class (the response is kept).
- `shared = list(y1 = c("x1", "(Intercept)"))` makes coefficients equal
  in every class that has the term; factors are shared as whole terms.
  Shared coefficients are named `Shared:<eq>:<column>`.
- `restrictions` imposes linear restrictions on the regression
  coefficients: a character vector of equations in the coefficient names
  (`"Class1:y1:x1 = Class2:y1:x1"`,
  `"2 * Class1:y2:x3 + Shared:y1:x1 = 1"`; `Class<k>` and `Component<k>`
  are interchangeable) or `list(R = , q = )`. Redundant restrictions are
  dropped with a warning; inconsistent or non-linear ones are errors.
- Restrictions are imposed by eliminating one coefficient per
  restriction (an explicit null-space parametrization): the free
  parameters keep coefficient names,
  [`coef()`](https://rdrr.io/r/stats/coef.html) reports every
  coefficient (eliminated ones included) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) their delta-method
  covariance. `estfun()` and `bread()` handle the non-square Jacobian,
  so
  [`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html)
  still equals `vcov(type = "robust")`.
- With shared coefficients or restrictions the regression CM-step solves
  one stacked GLS system for all classes.
- Class-specific equations, class-specific membership formulas and
  restrictions that name classes make the classes non-exchangeable: the
  partition starts are then tried under label permutations (all K! for K
  \<= 4, otherwise 24), and the chosen permutation is recorded in the
  start table (`permutation`).
- After estimation, the rank of each class’s posterior-weighted design
  is checked (Hennig 2000); aliased terms are named in a warning and in
  [`summary()`](https://rdrr.io/r/base/summary.html).
- [`summary()`](https://rdrr.io/r/base/summary.html) shows shared
  coefficients in each class’s tables, marked “(shared)”, and eliminated
  ones marked “(restricted)”.
- Internal: the model object gains `model$natural_map` (one row per
  coefficient of [`coef()`](https://rdrr.io/r/stats/coef.html));
  `model$map` keeps one row per free parameter.
- Validation script `inst/validation/s3-class-specific/s3-study.R`
  (scenario S3: three classes, a class-specific equation and
  class-specific membership formulas).

### Phase 3: membership model and inference

- Class membership is a multinomial logit on covariates:
  `membership = ~ z` (one formula for every logit) or a named list with
  one formula per non-reference class
  (`list(Class1 = ~ z1, Class2 = ~ z2)`; names `Class<k>` or
  `Component<k>`). Factors and transformations are allowed; the terms,
  levels and contrasts are stored for prediction. Rows with missing
  membership covariates are dropped, also with one class.
- The membership CM-step maximizes the multinomial logit with soft
  targets by Newton-Raphson with step halving, from the current
  coefficients. A ridge of 1e-8 is added only when the Hessian is not
  positive definite, and is recorded in
  `model$numerical$membership_ridge`. Constant proportions keep the
  closed form.
- Class-specific membership formulas make the classes non-exchangeable:
  they are not reordered after estimation, and bootstrap replicates are
  not relabeled.
- The observed information, sandwich, cluster-robust and bootstrap
  covariances and `estfun()`/`bread()` cover the membership parameters.
- [`summary()`](https://rdrr.io/r/base/summary.html) and its print
  method: for each class, the shares, flags (a small class, a covariance
  at an eigenvalue bound), coefficient tables by equation, and the error
  covariance and correlation matrices. Then the membership logit table
  (log-odds against the reference), fit statistics, how many starts
  reached the best log-likelihood, and warnings.
- The `"residual_kmeans"` starts now cluster the residuals of the
  one-class SUR fit (they used residuals of least squares by equation).
  This changes the starting values of mixtures, but not the fits in the
  tests: they reach the same maxima.
- Validated against
  [`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html) (Newton
  step with weighted hard targets), flexmix with `FLXPmultinom(~ z)` and
  MoEClust with `gating = ~ z`.

### Phase 2: mixture ECM with constant mixing

- [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  fit K \> 1 classes with constant class proportions
  (`membership = ~ 1`). ECM alternates the E-step (posteriors on the log
  scale) with the posterior-weighted block GLS and covariance steps and
  closed-form proportions. All four covariance structures and the
  eigenvalue bound apply to each class. A class whose effective size
  falls below `max(P_k + M(M + 1) / 2, min_class_n)` ends that start as
  `"degenerate"`.
- Multi-start search: starts cycle through `"residual_kmeans"`,
  `"random_partition"` and `"random_soft"`
  (`lcsur_control(start_strategies = )`), each with its own seed derived
  from the fit’s seed. Starts are screened by `short_em_iter` ECM
  iterations; the best `n_polish` distinct ones run to convergence and
  are polished with `maxLik`. Every start is recorded in `model$starts`.
- User starts: a named parameter vector (now including membership
  values), a partition (one class per row of the data or per row used),
  or a matrix of posterior probabilities.
- `reference =` picks the reference class of the membership logit
  (default: the last). Membership parameters are named
  `Membership:Component<k>:(Intercept)`.
- Display order of classes after estimation by
  `lcsur_control(order_by = )`: decreasing size (default), increasing
  first-equation mean, or none. The permutation used is in
  `model$numerical$label_permutation`.
- The bootstrap refits mixtures from the estimates plus
  `boot_starts - 1` perturbed starts and aligns the labels of each
  replicate with the original posteriors (exhaustive over permutations
  for K \<= 6, greedy otherwise). Ambiguous alignments are counted and
  reported with a warning.
- Polishing is rejected if it leaves the eigenvalue bounds
  (`model$numerical$polish_rejected`).
- `class_sizes` gains `posterior_share` and `small`.
- The start-table column of the log-likelihood before polishing is now
  named `loglik_screen` (it was `loglik_start`).
- Validated against flexmix (diagonal covariance) and MoEClust (`"VVV"`,
  `gating = ~ 1`): our log-likelihood at their estimates equals theirs,
  and our maximum is at least as high.
- One-class fits run the same steps as before; every Phase 1 test passes
  with its original tolerance.

### Phase 1: design and one-class SUR engine

- [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  and
  [`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
  (one engine, two vocabularies) fit one class (`classes = 1`):
  seemingly unrelated regression by maximum likelihood, with
  equation-specific regressors, by ECM (alternating block GLS and the
  covariance update) followed by polishing with `maxLik` and its
  analytic gradient. Matches `systemfit`’s iterated SUR
  (`methodResidCov = "noDfCor"`) and OLS by equation (identical
  regressors, or a diagonal covariance).
- Equations are a named list of formulas, or a single formula (one
  equation). Factors, interactions,
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`I()`](https://rdrr.io/r/base/AsIs.html),
  [`offset()`](https://rdrr.io/r/stats/offset.html), `.` (never
  including the other equations’ responses) and `-1` are supported;
  missing values are removed listwise over every variable used,
  including the membership formula. Terms, factor levels and contrasts
  are stored for prediction on new data.
- All four covariance structures (`"unrestricted"`, `"equal"`,
  `"diagonal"`, `"diagonal_equal"`), with the eigenvalue bound of
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md).
- Standard errors `"normal"` (observed information as the numerical
  Jacobian of the analytic gradient, by
  [`maxLik::numericHessian()`](https://rdrr.io/pkg/maxLik/man/numericGradient.html)
  or
  [`numDeriv::jacobian()`](https://rdrr.io/pkg/numDeriv/man/jacobian.html):
  `lcsur_control(hessian_method = )`), `"robust"`, `"cluster"` (alias
  `"clustered"`; one-way or multiway with `cluster =`), `"boot"` and
  `"none"`; the covariance parameters use the delta method from the
  log-Cholesky scale. `vcov(type = )` recomputes normal, robust or
  cluster-robust covariances without refitting.
- Methods: [`print()`](https://rdrr.io/r/base/print.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) (with `block =`),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) (independent units),
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) (covariance or
  correlation), and `estfun()`/`bread()` for the sandwich package.
- [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)
  with every setting of the specification validated, plus `polish_maxit`
  and `hessian_method`.
- Parameter names use `Component<k>:` with both entry points (as in
  flexCountReg).
- Arguments of features not implemented yet (more than one class,
  class-specific formulas, shared coefficients, restrictions, weights,
  panels, random parameters) give an informative error.

### Phase 0: package scaffold

- Created the package skeleton: `DESCRIPTION`, MIT license, roxygen2
  with markdown, Rdpack references (`inst/REFERENCES.bib`), testthat
  (3rd edition), spelling checks, `inst/CITATION`, `_pkgdown.yml` (built
  into `pkgdown-site/`) and GitHub Actions workflows (R CMD check
  matrix, a job with hard dependencies only, test coverage and pkgdown).
