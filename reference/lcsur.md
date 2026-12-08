# Latent class seemingly unrelated regression

Fits a finite mixture (latent classes) of seemingly unrelated regression
(SUR) systems by maximum likelihood (Galimberti and Soffritti 2020) .
Each equation has its own regressors, and the errors of the equations
are correlated within a class (Zellner 1962) . `lcsur()` and `mixsur()`
call the same engine; they differ only in vocabulary (classes and class
membership, or components and mixing proportions).

## Usage

``` r
lcsur(
  formula,
  data,
  classes = 2L,
  membership = ~1,
  class_formula = NULL,
  shared = NULL,
  restrictions = NULL,
  covariance = c("unrestricted", "equal", "diagonal", "diagonal_equal"),
  reference = NULL,
  weights = NULL,
  weight_type = c("frequency", "sampling"),
  group_var = NULL,
  missing = c("drop", "mar"),
  family = c("normal", "cn", "t"),
  cw_formula = NULL,
  cw_covariance = c("unrestricted", "equal", "diagonal", "diagonal_equal"),
  rpar_formula = NULL,
  rpardists = NULL,
  correlated = FALSE,
  class_rpar = NULL,
  shared_rpar = FALSE,
  het_var_formula = NULL,
  rpar_engine = c("auto", "analytic", "simulation"),
  rpar_draws = 500L,
  sp = NULL,
  n_starts = 20L,
  start = NULL,
  seed = NULL,
  stderr = c("normal", "robust", "cluster", "boot", "none"),
  cluster = NULL,
  bootstraps = 200L,
  control = lcsur_control(),
  keep_data = TRUE,
  verbose = FALSE
)

mixsur(formula, data, components = 2L, mixing_formula = ~1, ...)
```

## Arguments

- formula:

  a list of two-sided formulas, one per equation, such as
  `list(spend = spend ~ income + size, hours = hours ~ income + age)`.
  The list names (or else the responses) are the equation labels. A
  single two-sided formula fits a system of one equation. Factors,
  interactions, [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`I()`](https://rdrr.io/r/base/AsIs.html),
  [`offset()`](https://rdrr.io/r/stats/offset.html), `.` and `-1` are
  allowed; `.` never includes the responses of the other equations.
  Smooth terms `s()`, `te()`, `ti()` and `t2()` of the mgcv package
  (which must be installed) give penalized smooth functions, as in
  generalized additive models (see Details and `sp`).

- data:

  a data frame.

- classes:

  number of latent classes K.

- membership:

  the class-membership (multinomial logit) model: a one-sided formula
  used by the logit of every non-reference class (`~ 1`, the default,
  gives constant class proportions; `~ z1 + z2` makes them depend on
  covariates), or a named list with one formula per non-reference class,
  as `list(Class1 = ~ z1, Class2 = ~ z1 + z2)` (names `Class<k>` or
  `Component<k>`). With class-specific formulas the classes are not
  exchangeable, so they are never reordered after estimation. With one
  class there is no membership model, but its variables still define the
  complete cases, so fits with different numbers of classes use the same
  rows.

- class_formula:

  class-specific equations: a list named `Class<k>` (or `Component<k>`)
  of lists of one-sided formulas named by equation, which replace the
  right-hand side of those equations in that class, as
  `list(Class2 = list(y2 = ~ x1))` (the response is kept). The classes
  are then not exchangeable and are never reordered after estimation.

- shared:

  coefficients equal in every class: a list named by equation of term
  labels, as `list(y1 = c("x1", "(Intercept)"))`. A factor is shared as
  a whole term. A shared coefficient is named `Shared:<eq>:<column>`.

- restrictions:

  linear restrictions on the regression coefficients: a character vector
  of equations in the names of
  [`coef()`](https://rdrr.io/r/stats/coef.html), as
  `c("Class1:y1:x1 = Class2:y1:x1", "Class2:y2:x3 = 0")` (`Class<k>` and
  `Component<k>` are interchangeable; numbers, `+`, `-` and `*` are
  allowed), or `list(R = matrix, q = vector)` for `R g = q`, with one
  column of `R` per regression coefficient of the model without
  restrictions (in the order of
  [`coef()`](https://rdrr.io/r/stats/coef.html), or matched by column
  names). Restrictions that name classes make them non-exchangeable.

- covariance:

  error-covariance structure: `"unrestricted"` (default; a full matrix
  per class), `"equal"` (one full matrix for all classes), `"diagonal"`
  (independent equations within each class) or `"diagonal_equal"`. With
  one class, `"equal"` equals `"unrestricted"` and `"diagonal_equal"`
  equals `"diagonal"` (only the parameter names differ). Also a
  three-letter code of the eigen-decomposition families (see Details):
  `"VVV"`, `"EEE"`, `"VVI"` and `"EEI"` are the four structures above,
  and `"EII"`, `"VII"`, `"VEI"`, `"EVI"`, `"VEE"`, `"EVE"`, `"VVE"`,
  `"EEV"`, `"VEV"` and `"EVV"` add constrained structures.

- reference:

  the reference class of the membership logit, whose coefficients are
  zero: `NULL` (the last class) or a number in 1..K.

- weights:

  optional weights: the name of a numeric column of `data`, or a numeric
  vector with one value per row of `data`. They must be finite and
  non-negative with a positive total; rows with a missing weight are
  dropped. With `group_var`, they must be constant within each unit. See
  `weight_type`.

- weight_type:

  `"frequency"` (default): each weight is the number of independent
  units a unit stands for, so the log-likelihood, AIC, BIC (whose sample
  size is the total weight), the observed information and the robust
  standard errors are those of the expanded data, and the bootstrap
  resamples the expanded units (whole-number weights only).
  `"sampling"`: survey or inverse-probability weights, which only set
  how much each unit counts. The weighted log-likelihood is then a
  pseudo-likelihood: standard errors default to the robust sandwich
  (with meat \\\sum_g (w_g s_g)(w_g s_g)'\\ and the factor \\G/(G-1)\\
  for the \\G\\ units with a positive weight), the bootstrap is not
  available, BIC uses the number of units with a positive weight, and
  AIC, BIC and likelihood-ratio tests are not valid. These conventions
  follow flexCountReg (Wood and Basulto-Elias 2026) .

- group_var:

  optional panel identifier: the name(s) of the column(s) of `data` that
  identify the units (several columns identify a unit by their
  combination). All rows of a unit belong to the same (unknown) class,
  so the unit, not the row, is the independent observation; rows are
  independent given the class. The membership variables (and the
  weights) must be constant within a unit. Rows with a missing
  identifier are dropped.

- missing:

  how rows with missing responses are handled: `"drop"` (default) drops
  them; `"mar"` keeps their observed responses (missing at random): such
  a row contributes the marginal density of its observed responses,
  N(y_o; mu_o, Sigma_k\[o, o\]), with the random parameters integrated
  over its observed rows, and its membership covariates still count. The
  EM imputes the conditional moments of the missing responses. Rows with
  every response missing, or with a missing regressor, membership
  covariate, weight or `group_var`, are dropped either way.
  `predict(type = "impute")` gives the conditional means of the missing
  responses.

- family:

  the error distribution within each class: `"normal"` (default), `"cn"`
  (contaminated normal: a proportion `alpha` of rows with covariance
  inflated by `eta`) or `"t"` (multivariate t with `df` degrees of
  freedom). The tail parameters are estimated for each class; see
  Details. Not available with random parameters.

- cw_formula:

  a one-sided formula (or the names) of continuous covariates to model
  with a normal distribution in each class (cluster-weighted SUR; see
  Details), as `~ x1 + x2`. They need not appear in the equations.
  `NULL` (default) models none.

- cw_covariance:

  the structure of the covariates' covariance matrices across classes,
  with the values of `covariance`.

- rpar_formula:

  random parameters within classes: coefficients that vary across units
  around their class mean. A list of one-sided formulas named by
  equation, as `list(y1 = ~ 1 + x1, y2 = ~ x2)` (a single formula with
  one equation). Each term must be in that equation's formula; its
  coefficient in [`coef()`](https://rdrr.io/r/stats/coef.html) is the
  mean of the random parameter. A random intercept needs an explicit `1`
  (`~ x1` makes only `x1` random). Random parameters are meant for
  panels (`group_var`): without one, a random intercept is not
  identified (an error) and random slopes are identified only through
  heteroskedasticity (a warning).

- rpardists:

  distributions of the random parameters, with the codes and
  parametrizations of flexCountReg: `"n"` (normal, the default;
  coefficient \\\beta + \sigma Z\\), `"ln"` (lognormal, \\\exp(\beta +
  \sigma Z)\\: always positive, so negate a regressor whose effect is
  negative; \\\beta\\ is the location), `"t"` (symmetric triangular with
  mode \\\beta\\ and half-width \\\sigma\\), `"u"` (uniform on
  \\\[\beta - \sigma, \beta + \sigma\]\\) and `"g"` (gamma with mean
  \\\beta \> 0\\ and SD \\\sigma\\). `NULL` makes all normal, a single
  code applies to every random term, and a vector named by term
  (`c("y1:x1" = "ln")`, or `"<equation>:<term>"` for all columns of a
  factor) sets them term by term (the others are normal). Non-normal
  distributions use the simulation engine.

- correlated:

  correlation of the random parameters within a class: `FALSE` (default;
  independent), `"within_equation"` (correlated within each equation,
  independent across equations) or `TRUE` (all correlated). Correlated
  non-normal terms use a Gaussian copula: the latent normals \\e = L_k
  z\\ (covariance \\\Omega_k = L_k L_k'\\, whose diagonal holds the
  squared scales \\\sigma^2\\) give each coefficient as the quantile of
  its distribution at \\\Phi(e_q / \sigma_q)\\ (the lognormal one as
  \\\exp(\beta + e_q)\\). The estimated correlations are those of the
  latent normals;
  [`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
  also reports the correlations of the coefficients themselves.

- class_rpar:

  class-specific random terms: a list named `Class<k>` (or
  `Component<k>`) whose elements replace `rpar_formula` in that class,
  each a list of one-sided formulas (or `NULL`) named by equation, or
  `NULL` for no random terms in that class, as `list(Class2 = NULL)`.

- shared_rpar:

  `TRUE` to give the random parameters the same covariance matrix in
  every class (their means still differ). The random terms must then be
  the same in every class.

- het_var_formula:

  an optional one-sided formula of unit-level variables that make the
  scales of the random parameters differ between units (heterogeneity in
  the variances, as `het_var_formula` in flexCountReg): the scale (SD or
  Cholesky factor) of every random term of class k is multiplied by
  \\\exp(s_u'\phi_k)\\ for unit u, so \\\Omega\_{uk} = \exp(2
  s_u'\phi_k)\Omega_k\\. One coefficient per variable and class with
  random terms (`Component<k>:HetVar:<column>`, or
  `Shared:HetVar:<column>` with `shared_rpar = TRUE`). The intercept is
  dropped (it is the scale itself); with `group_var` the variables must
  be constant within each unit.

- rpar_engine:

  `"auto"` (default): normal random parameters are integrated out
  exactly (analytic engine) and other distributions use maximum
  simulated likelihood (simulation engine); `"analytic"` (normal terms
  only) or `"simulation"` force one engine.

- rpar_draws:

  number of draws per unit for the simulation engine (not used by the
  analytic engine). The draw type is `draw_type` in
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md);
  see
  [`check_draws()`](https://jwood-iastate.github.io/flexSUR/reference/check_draws.md)
  for the simulation error.

- sp:

  smoothing parameters of the smooth terms: `NULL` (default) estimates
  them by the Fellner-Schall method; one non-negative value, or one per
  penalty (named as in
  [`summary()`](https://rdrr.io/r/base/summary.html)), fixes them. Each
  class's copy of a smooth has its own smoothing parameter; `te()` and
  `t2()` terms have one per margin. When `restrictions` involve a
  smooth's coefficients, the smoothing parameters must be given.

- n_starts:

  number of starts (used with more than one class). The starts cycle
  through `start_strategies` in
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md);
  a user `start` counts as the first one.

- start:

  optional starting values: a named numeric vector with names as in
  [`coef()`](https://rdrr.io/r/stats/coef.html) (regression
  coefficients, and optionally the covariance and membership
  parameters); or, with more than one class, a partition (one class
  number per row of `data`, per row used in estimation or, with
  `group_var`, per unit in the order of `model$unit_ids`) or a matrix of
  posterior probabilities with one row per row (or unit) and K columns.
  With panels, row-level values must be constant within each unit. With
  non-exchangeable classes, a partition or posterior start is used with
  its labels as given, unless `permute_start = TRUE` in
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md).

- seed:

  seed of the random numbers used by the fit (starts and bootstrap).
  `NULL` draws one from the current stream without changing it. The seed
  used is stored in `model$seed`, and the caller's random-number stream
  is never changed.

- stderr:

  type of standard errors: `"normal"` (default; inverse of the observed
  information), `"robust"` (sandwich with unit-level scores; with
  `group_var` the scores of whole units, so the standard errors are
  robust to dependence within units), `"cluster"` (cluster-robust with
  the clusters in `cluster`, which must contain whole units;
  `"clustered"` is accepted as an alias), `"boot"` (nonparametric
  bootstrap of units; not available with smooth terms) or `"none"`.
  Giving `cluster` without `stderr` selects `"cluster"`. With smooth
  terms, `"normal"`, `"robust"` and `"cluster"` use the Bayesian
  covariance of the penalized fit (see Details).

- cluster:

  for `stderr = "cluster"`: a one-sided formula of the clustering
  variable(s) in `data` (`~ site`; two or more variables, as
  `~ site + year`, give multiway clustering (Cameron et al. 2011) ),
  their names, or a vector with one cluster id per row of `data`.

- bootstraps:

  number of bootstrap replicates for `stderr = "boot"`.

- control:

  settings of the algorithm, from
  [`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md).

- keep_data:

  store the data in the fitted object.

- verbose:

  report progress through messages.

- components, mixing_formula:

  the `mixsur()` names of `classes` and `membership`.

- ...:

  for `mixsur()`: other arguments of `lcsur()` (not `classes` or
  `membership`).

## Value

An object of class `c("lcsur", "fsur")`: a list with `call`, `formula`,
`coefficients` (natural scale), `vcov`, `loglik`, `nobs` (the number of
independent units), `df`, `AIC`, `BIC`, `ICL`, `entropy`,
`relative_entropy`, `class_sizes`, `converged` (`TRUE` when ECM or the
polishing converged and the largest absolute element of the final
gradient is at most 1e-4), `vcov_type`, and `model`, which holds the
internal parameters (`theta`, `vcov_theta`, `map`), `Sigma`, `beta`,
`gamma`, the prior and posterior class probabilities of the units
(`prior`, `posterior`; one row per unit, named by the unit identifiers
with panels), the unit of each row (`unit`) and the unit identifiers
(`unit_ids`), the unit weights (`weights`), the start table (`starts`:
one row per start with its `strategy`, `seed`, the label `permutation`
chosen for a partition start of non-exchangeable classes, the
log-likelihood after screening `loglik_screen`, `iterations`, `status`,
whether it was `polished`, its final `loglik`, whether it `reached_best`
and whether it was `selected`), numerical diagnostics (`numerical`), the
normalized specification (`spec`), the design information for prediction
(`design_info`), the random parameters (`rpar`, `NULL` without them: the
`engine`, the `correlated` structure, `shared`, the random `terms` of
each class, their distributions `dists`, `Omega` and a `boundary` table
with each SD, its size relative to the error SD and whether it is
`at_boundary`; with the simulation engine also the number of draws `R`,
`draw_type`, `draw_seed` and the draw `signs` of each class), the error
`family` and its tail parameters by class (`tail`), the covariates'
means and covariances by class (`cw`, with `cw_formula`), `seed`,
`control` and (with `keep_data = TRUE`) the data.

## Details

The log-likelihood is \$\$\ell(\theta) = \sum_i w_i \log \sum_k
\pi\_{ik} \phi_M(y_i; X\_{ik}\beta_k, \Sigma_k),\$\$ with weights
\\w_i\\ (one by default). With panels (`group_var`) the whole unit \\g\\
belongs to one class: \$\$\ell(\theta) = \sum_g w_g \log \sum_k
\pi\_{gk} \prod\_{t \in g} \phi_M(y\_{gt}; X\_{gtk}\beta_k,
\Sigma_k),\$\$ where \\\Sigma_k\\ is the covariance of the equations
within a row. The errors of different rows of a unit are independent
given its class (there is no serial correlation within a class); the
class is the only source of dependence between the rows of a unit. With
one class it is the Gaussian SUR likelihood, maximized by alternating
generalized least squares for the coefficients and the residual
cross-product for the covariance matrix (iterated feasible GLS, which
converges to the maximum likelihood estimates), as conditional
maximization steps of ECM (Meng and Rubin 1993) . The solution is then
polished by maximizing the log-likelihood directly with
[`maxLik::maxLik()`](https://rdrr.io/pkg/maxLik/man/maxLik.html) using
its analytic gradient. The eigenvalues of each covariance matrix are
kept within the bounds set in
[`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)
(Ingrassia 2004) .

With several classes, ECM alternates the posterior class probabilities
(E-step) with the same conditional maximization steps, weighted by the
posteriors. The membership step is closed form for constant proportions
and otherwise a multinomial logit with the posteriors as soft targets,
maximized by Newton-Raphson. Several starts (k-means on the residuals of
the one-class fit, random partitions and random posteriors) are screened
by short ECM runs; the best `n_polish` distinct ones are run to
convergence and polished, and the best is kept (Biernacki et al. 2003) .
Every start is recorded in `model$starts`. The class numbers of the
result are then put in the display order chosen by `order_by` in
[`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)
(by default, decreasing class size).

Shared coefficients and restrictions make the regression step one
generalized least-squares system for all classes at once. Restrictions
are imposed by eliminating one coefficient per restriction (an explicit
null-space parametrization), so the free parameters keep the names of
coefficients; [`coef()`](https://rdrr.io/r/stats/coef.html) reports
every coefficient, the eliminated ones included, and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) their (singular)
delta-method covariance. When the classes are not exchangeable, each
partition start is tried under label permutations (all of them for up to
four classes, 24 otherwise) and the best is kept. After estimation, the
rank of each class's posterior-weighted design is checked, with a
warning naming aliased terms (Hennig 2000) .

Internally, the covariance matrices are parametrized by their
log-Cholesky factors (log standard deviations for the diagonal
structures), stored in `model$theta`.
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) report the variances and
covariances themselves (`Component1:Sigma:y1:y2`), with delta-method
covariances. Parameter names always use `Component<k>`, with both entry
points.

Standard errors `"normal"` use the observed information, the numerical
Jacobian of the analytic gradient (see `hessian_method` in
[`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md)).
`"robust"` and `"cluster"` are sandwich estimators built from the unit
scores; `"cluster"` sums the scores within clusters, with the
small-sample factor \\G/(G-1)\\ for \\G\\ clusters, and multiway
clustering combines the one-way matrices of every intersection of the
clustering variables (Cameron et al. 2011) . `"boot"` refits the model
to resamples of the units and reports the covariance of the replicates.

With random parameters, the row of unit \\u\\ at occasion \\t\\ in class
\\k\\ is \\y\_{ut} = X\_{utk}\beta_k + Z\_{utk} b_u + e\_{ut}\\, with
\\b_u \sim N(0, \Omega_k)\\ independent of the errors, so the class
density of a unit is that of a linear mixed model (Laird and Ware 1982)
. It is computed exactly and without forming the covariance matrix of
the whole unit (Woodbury and determinant identities). ECM treats \\b_u\\
as missing data: the E-step adds the conditional means and covariances
of \\b_u\\, and a CM-step updates \\\Omega_k\\ (Celeux et al. 2005) .
The analytic gradient uses the Fisher identity. The scales are
unconstrained in `model$theta`: \\\Omega_k = L_k L_k'\\, with \\L_k\\
diagonal (`Component<k>:SD:<eq>:<column>`), block-diagonal by equation
or full lower-triangular (`Component<k>:Chol:<eq>:<col>|<eq>:<col>`;
prefix `Shared` with `shared_rpar`). Only their absolute values and
relative signs are identified, so after estimation the SDs and the
diagonal of \\L_k\\ are made positive. These scale parameters are
reported as estimated, without z tests: a zero SD is on the boundary of
the parameter space (Self and Liang 1987) .
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md)
gives the means, SDs, quantiles and correlations of the random
parameters with delta-method standard errors.

The simulation engine maximizes the simulated log-likelihood (Train
2009) : the class density of a unit is averaged over `rpar_draws` draws
of its random parameters (randomized Halton draws by default, Bhat
(2001) ), the same draws of a unit in every class. Each unit's draws are
re-signed with the sign normalization, so the reported positive scales
give the same likelihood. For fixed draws the simulated likelihood is
itself a mixture over classes and draws, so ECM applies exactly: the
E-step weights the draws, the regression and covariance steps use the
posterior mean and covariance of the random deviations, and the scales
of normal, triangular and uniform terms have a closed-form step; with
lognormal or gamma terms these steps are replaced by a few BFGS
iterations (generalized EM). At most `rpar_em_maxit` iterations
([`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md))
are run before direct maximization with the analytic gradient. The
simulated log-likelihood is biased downward for a finite number of
draws;
[`check_draws()`](https://jwood-iastate.github.io/flexSUR/reference/check_draws.md)
refits with more draws to show the simulation error.

Heavy-tailed classes (`family`) replace the normal density of a row's
errors (its observed responses) in class \\k\\ by a scale mixture of
normals: the contaminated normal \\(1 - \alpha_k) N(0, \Sigma_k) +
\alpha_k N(0, \eta_k \Sigma_k)\\, with \\0 \< \alpha_k \< 0.5\\ and
\\\eta_k \> 1\\ (Mazza and Punzo 2020; Perrone and Soffritti 2023) , or
the multivariate t with \\\nu_k\\ degrees of freedom (Peel and McLachlan
2000) . Contamination is per row (an outlying observation), also with
panels. The E-step adds, for each row and class, the expected latent
precision: \\v + (1 - v)/\eta\\ with \\v\\ the posterior probability
that the row is not contaminated, or \\(\nu + p)/(\nu + \delta)\\ for
the t, with \\p\\ observed responses at Mahalanobis distance \\\delta\\.
The coefficient step is generalized least squares with those row
weights, the covariance step a weighted scatter matrix, \\\alpha_k\\ and
\\\eta_k\\ have closed-form steps and \\\nu_k\\ a one-dimensional one
(over 0.2 to 10000). Internally the tail parameters are unconstrained
(`Component<k>:logitAlpha`, the logit of \\\alpha_k / 0.5\\;
`Component<k>:logEtaM1`, \\\log(\eta_k - 1)\\; `Component<k>:logDF`,
\\\log \nu_k\\); [`coef()`](https://rdrr.io/r/stats/coef.html) reports
`Component<k>:alpha`, `Component<k>:eta` and `Component<k>:df`, without
z tests (their normal limits are on the boundary). Predictive
covariances are \\(1 - \alpha_k + \alpha_k \eta_k) \Sigma_k\\ or \\\nu_k
/ (\nu_k - 2) \Sigma_k\\ (infinite for \\\nu_k \le 2\\). With
contaminated normal classes, `predict(type = "outlier")` gives each
row's posterior probability of contamination.

The eigen-decomposition families (Celeux and Govaert 1995) write each
error covariance as \\\Sigma_k = \lambda_k D_k A_k D_k'\\, with volume
\\\lambda_k = \|\Sigma_k\|^{1/M}\\, orientation \\D_k\\ (orthogonal) and
shape \\A_k\\ (diagonal with determinant one); the code gives each as
equal across classes (E), variable (V) or the identity (I). The
covariance CM-step is the family's closed form (EII, VII, EVI, EEV, EVV)
or a short alternating iteration (VEI, VEE, VEV) applied to the weighted
residual scatter matrices. EVE and VVE (a common orientation with
variable shapes) alternate closed-form volumes and shapes with the
majorization-minimization step for the common orientation of Browne and
McNicholas (2014) , started from the current covariances so that each
ECM iteration still increases the likelihood. The parameters are the log
volumes, log shapes (`<pre>:logShape:<eq>`, all but the last equation)
and the Cayley transform of the orientations
(`<pre>:Rot:<eq_i>:<eq_j>`), with `<pre>` `Common` for an equal part and
`Component<k>` for a variable one;
[`coef()`](https://rdrr.io/r/stats/coef.html) reports the implied
variances and covariances under the usual names, whose delta-method
covariance is then singular. A covariance with an eigenvalue below the
lower bound ends an ECM run as degenerate instead of being clipped
(clipping would leave the family). The spherical families and those that
share only one of the shape and the orientation (EII, VII, EVE, VVE,
EEV, VEV) depend on the units of the responses, so equations in
different units should be rescaled; a warning is given when the response
standard deviations differ by more than a factor of 10.

Smooth terms (`s()`, `te()`, `ti()`, `t2()` in the equation formulas or
`class_formula`) add penalized regression splines, as in generalized
additive models. Their bases and penalties are built by the mgcv package
(with identifiability constraints absorbed, so each smooth is centered,
and scaled penalties), and each class's copy of a smooth has its own
smoothing parameter (one per margin for `te()` and `t2()`; one for a
smooth shared by the classes through `shared`). The estimates maximize
the penalized log-likelihood \\\ell(\theta) - \sum_j \lambda_j \beta'
S_j \beta / 2\\: the generalized least squares step of ECM solves the
penalized normal equations, and polishing maximizes the penalized
log-likelihood. The start search uses smoothing parameters of 1 (or
`sp`); then, unless `sp` is given, the smoothing parameters are updated
by the generalized Fellner-Schall method of Wood and Fasiolo (2017) ,
alternated with refits, until they or the Laplace approximation of the
marginal likelihood settle. The covariance of the estimates is the
Bayesian covariance \\(H + S\_\lambda)^{-1}\\ (\\H\\ the observed
information), which is also the bread of robust and cluster-robust
covariances; bootstrap standard errors are not available. The effective
degrees of freedom, \\\mathrm{tr}\\(H + S\_\lambda)^{-1} H\\\\, replace
the number of parameters in `df`, AIC, BIC and ICL; the reported
log-likelihood is not penalized.
[`summary()`](https://rdrr.io/r/base/summary.html) shows a table per
smooth (EDF, basis dimension, smoothing parameters and a Wald test that
the smooth is zero, with the rank-\\r\\ pseudo-inverse of the covariance
of its coefficients, \\r\\ the rounded EDF, the integer-rank case of
Wood (2013) ) instead of the basis coefficients, and
[`smooth_estimates()`](https://jwood-iastate.github.io/flexSUR/reference/smooth_estimates.md)
evaluates the smooths with confidence bands. Smooth terms are not
available in the membership, `cw_formula`, `rpar_formula` or
`het_var_formula` formulas.

Cluster-weighted covariates (`cw_formula`) get a normal distribution in
each class, \\x_i \sim N(\mu_k, \Psi_k)\\, so the likelihood is that of
the responses and these covariates jointly, \$\$\ell(\theta) = \sum_i
w_i \log \sum_k \pi\_{ik} \phi(x_i; \mu_k, \Psi_k) \phi_M(y_i;
X\_{ik}\beta_k, \Sigma_k)\$\$ (Diani et al. 2022; Perrone and Soffritti
2024) (with panels, the product over a unit's rows), and the covariates'
distribution informs class membership together with the membership
logit. Given the posteriors, \\\mu_k\\ and \\\Psi_k\\ have closed-form
steps (weighted means and scatter matrices, with the eigenvalue bounds
relative to the covariates' scale). They are reported as
`Component<k>:CW:mean:<x>` and `Component<k>:CW:Psi:<x_a>:<x_b>`
(`Common:` with an equal structure), and estimated on the log-Cholesky
scale, as the error covariances. Class probabilities before the
responses are seen
([`class_probs()`](https://jwood-iastate.github.io/flexSUR/reference/class_probs.md)
and predictions with `conditioning = "prior"`) are \\\pi\_{ik} \phi(x_i;
\mu_k, \Psi_k)\\ normalized, and `predict(type = "density")` gives the
density of the responses given the covariates. The log-likelihood, AIC
and BIC include the covariates' density, so they are not comparable with
those of a model without `cw_formula`.

## References

Bhat CR (2001). “Quasi-random maximum simulated likelihood estimation of
the mixed multinomial logit model.” *Transportation Research Part B:
Methodological*, **35**(7), 677–693.
[doi:10.1016/S0191-2615(00)00014-X](https://doi.org/10.1016/S0191-2615%2800%2900014-X)
.  
  
Biernacki C, Celeux G, Govaert G (2003). “Choosing starting values for
the EM algorithm for getting the highest likelihood in multivariate
Gaussian mixture models.” *Computational Statistics & Data Analysis*,
**41**(3–4), 561–575.
[doi:10.1016/S0167-9473(02)00163-9](https://doi.org/10.1016/S0167-9473%2802%2900163-9)
.  
  
Browne RP, McNicholas PD (2014). “Estimating common principal components
in high dimensions.” *Advances in Data Analysis and Classification*,
**8**(2), 217–226.
[doi:10.1007/s11634-013-0139-1](https://doi.org/10.1007/s11634-013-0139-1)
.  
  
Cameron AC, Gelbach JB, Miller DL (2011). “Robust inference with
multiway clustering.” *Journal of Business & Economic Statistics*,
**29**(2), 238–249.
[doi:10.1198/jbes.2010.07136](https://doi.org/10.1198/jbes.2010.07136)
.  
  
Celeux G, Govaert G (1995). “Gaussian parsimonious clustering models.”
*Pattern Recognition*, **28**(5), 781–793.
[doi:10.1016/0031-3203(94)00125-6](https://doi.org/10.1016/0031-3203%2894%2900125-6)
.  
  
Celeux G, Martin O, Lavergne C (2005). “Mixture of linear mixed models
for clustering gene expression profiles from repeated microarray
experiments.” *Statistical Modelling*, **5**(3), 243–267.
[doi:10.1191/1471082X05st096oa](https://doi.org/10.1191/1471082X05st096oa)
.  
  
Diani C, Galimberti G, Soffritti G (2022). “Multivariate
cluster-weighted models based on seemingly unrelated linear regression.”
*Computational Statistics & Data Analysis*, **171**, 107451.
[doi:10.1016/j.csda.2022.107451](https://doi.org/10.1016/j.csda.2022.107451)
.  
  
Galimberti G, Soffritti G (2020). “Seemingly unrelated clusterwise
linear regression.” *Advances in Data Analysis and Classification*,
**14**(2), 235–260.
[doi:10.1007/s11634-019-00369-4](https://doi.org/10.1007/s11634-019-00369-4)
.  
  
Hennig C (2000). “Identifiability of models for clusterwise linear
regression.” *Journal of Classification*, **17**(2), 273–296.
[doi:10.1007/s003570000022](https://doi.org/10.1007/s003570000022) .  
  
Ingrassia S (2004). “A likelihood-based constrained algorithm for
multivariate normal mixture models.” *Statistical Methods &
Applications*, **13**(2), 151–166.
[doi:10.1007/s10260-004-0092-4](https://doi.org/10.1007/s10260-004-0092-4)
.  
  
Laird NM, Ware JH (1982). “Random-effects models for longitudinal data.”
*Biometrics*, **38**(4), 963–974.
[doi:10.2307/2529876](https://doi.org/10.2307/2529876) .  
  
Mazza A, Punzo A (2020). “Mixtures of multivariate contaminated normal
regression models.” *Statistical Papers*, **61**(2), 787–822.
[doi:10.1007/s00362-017-0964-y](https://doi.org/10.1007/s00362-017-0964-y)
.  
  
Meng X, Rubin DB (1993). “Maximum likelihood estimation via the ECM
algorithm: A general framework.” *Biometrika*, **80**(2), 267–278.
[doi:10.1093/biomet/80.2.267](https://doi.org/10.1093/biomet/80.2.267)
.  
  
Peel D, McLachlan GJ (2000). “Robust mixture modelling using the t
distribution.” *Statistics and Computing*, **10**(4), 339–348.
[doi:10.1023/A:1008981510081](https://doi.org/10.1023/A%3A1008981510081)
.  
  
Perrone G, Soffritti G (2023). “Seemingly unrelated clusterwise linear
regression for contaminated data.” *Statistical Papers*, **64**,
883–921.
[doi:10.1007/s00362-022-01344-6](https://doi.org/10.1007/s00362-022-01344-6)
.  
  
Perrone G, Soffritti G (2024). “Parsimonious seemingly unrelated
contaminated normal cluster-weighted models.” *Journal of
Classification*, **41**(3), 533–567.
[doi:10.1007/s00357-023-09458-8](https://doi.org/10.1007/s00357-023-09458-8)
.  
  
Self SG, Liang K (1987). “Asymptotic properties of maximum likelihood
estimators and likelihood ratio tests under nonstandard conditions.”
*Journal of the American Statistical Association*, **82**(398), 605–610.
[doi:10.2307/2289471](https://doi.org/10.2307/2289471) .  
  
Train KE (2009). *Discrete Choice Methods with Simulation*, 2 edition.
Cambridge University Press, Cambridge.
[doi:10.1017/CBO9780511805271](https://doi.org/10.1017/CBO9780511805271)
.  
  
Wood J, Basulto-Elias G (2026). *flexCountReg: Estimation of a Variety
of Count Regression Models*. R package version 1.0.0,
<https://github.com/jwood-iastate/flexCountReg>.  
  
Wood SN (2013). “On p-values for smooth components of an extended
generalized additive model.” *Biometrika*, **100**(1), 221–228.
[doi:10.1093/biomet/ass048](https://doi.org/10.1093/biomet/ass048) .  
  
Wood SN, Fasiolo M (2017). “A generalized Fellner-Schall method for
smoothing parameter optimization with application to Tweedie location,
scale and shape models.” *Biometrics*, **73**(4), 1071–1081.
[doi:10.1111/biom.12666](https://doi.org/10.1111/biom.12666) .  
  
Zellner A (1962). “An efficient method of estimating seemingly unrelated
regressions and tests for aggregation bias.” *Journal of the American
Statistical Association*, **57**(298), 348–368.
[doi:10.1080/01621459.1962.10480664](https://doi.org/10.1080/01621459.1962.10480664)
.

## See also

[`lcsur_control()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur_control.md),
[`coef.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fsur-methods.md),
[`vcov.fsur()`](https://jwood-iastate.github.io/flexSUR/reference/fsur-methods.md),
[`rpar_summary()`](https://jwood-iastate.github.io/flexSUR/reference/rpar_summary.md),
[`check_draws()`](https://jwood-iastate.github.io/flexSUR/reference/check_draws.md)

## Examples

``` r
# Daily distance and travel time of adults (2025 NHTS). With one class
# there are no latent classes: an ordinary SUR system, in which each
# equation has its own regressors
f <- list(log_miles ~ worker + driver + rural,
          log_minutes ~ worker + rail)
fit <- lcsur(f, data = nhts_travel, classes = 1,
             group_var = "household")
summary(fit)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f, data = nhts_travel, classes = 1, group_var = "household")
#> 1 class, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Standard errors: hessian
#> 
#> == Class 1 ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  2.06704    0.08029  25.745  < 2e-16 ***
#> worker       0.26433    0.05514   4.794 1.63e-06 ***
#> driver       0.58332    0.07365   7.920 2.37e-15 ***
#> rural        0.34690    0.04259   8.145 3.78e-16 ***
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.98350    0.03157 126.163  < 2e-16 ***
#> worker       0.13834    0.03778   3.662 0.000251 ***
#> rail         0.12824    0.02773   4.624 3.77e-06 ***
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      1.6830      0.8836
#> log_minutes    0.8836      0.7973
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.763
#> log_minutes     0.763       1.000
#> 
#> Log-likelihood: -6492.725 (df = 10)
#> AIC: 13005.45   BIC: 13058.58   ICL: 13058.58
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Two classes of households: the adults of a household share a class,
# whose probabilities depend on the number of household vehicles
fit2 <- lcsur(f, data = nhts_travel, classes = 2,
              membership = ~ hh_vehicles, group_var = "household",
              n_starts = 2, seed = 1)
summary(fit2)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = f, data = nhts_travel, classes = 2, membership = ~hh_vehicles, 
#>       group_var = "household", n_starts = 2, seed = 1)
#> 2 classes, 2 equations, covariance "unrestricted", 1500 units (2547 rows)
#> Standard errors: hessian
#> 
#> == Class 1 (prior share 0.716, posterior share 0.716) ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.09387    0.07476  41.383  < 2e-16 ***
#> worker       0.15216    0.05492   2.771  0.00559 ** 
#> driver       0.05211    0.06027   0.865  0.38727    
#> rural        0.23852    0.02576   9.260  < 2e-16 ***
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  4.18108    0.03647 114.640  < 2e-16 ***
#> worker       0.06716    0.04133   1.625    0.104    
#> rail         0.10140    0.02033   4.988 6.09e-07 ***
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      0.9940      0.6841
#> log_minutes    0.6841      0.5671
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.911
#> log_minutes     0.911       1.000
#> 
#> == Class 2 (prior share 0.284, posterior share 0.284) ==
#> Equation log_miles:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   0.8855     0.1539   5.753 8.78e-09 ***
#> worker        0.3677     0.1206   3.048   0.0023 ** 
#> driver        0.6101     0.1492   4.089 4.33e-05 ***
#> rural         0.1521     0.1556   0.978   0.3282    
#> Equation log_minutes:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  3.51521    0.07833  44.878   <2e-16 ***
#> worker       0.24272    0.09398   2.583   0.0098 ** 
#> rail         0.18096    0.08303   2.179   0.0293 *  
#> Error covariance:
#>             log_miles log_minutes
#> log_miles      1.8280      0.8412
#> log_minutes    0.8412      1.2090
#> Error correlation:
#>             log_miles log_minutes
#> log_miles       1.000       0.566
#> log_minutes     0.566       1.000
#> 
#> == Class membership (log-odds against Class 2) ==
#> Class 1:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.07390    0.16453  -0.449    0.653    
#> hh_vehicles  0.52933    0.07913   6.689 2.24e-11 ***
#> 
#> Log-likelihood: -5710.199 (df = 22)
#> AIC: 11464.4   BIC: 11581.29   ICL: 12245.17
#> Entropy: 331.9   relative entropy: 0.6807
#> Best log-likelihood reached by 2 of 2 starts
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
c(SUR = BIC(fit), "LC-SUR" = BIC(fit2))
#>      SUR   LC-SUR 
#> 13058.58 11581.29 

# Quarterly budget shares of consumer units (2025 CE Interview). One
# class with a unit-specific (random) slope on log total spending for
# groceries: a random-parameters SUR
fit3 <- lcsur(list(w_food ~ log_exp + log_size,
                   w_housing ~ log_exp + log_size),
              data = ce_budget, classes = 1, group_var = "cu",
              rpar_formula = list(w_food = ~ log_exp), seed = 1)
summary(fit3)
#> Latent class seemingly unrelated regression
#> Call: lcsur(formula = list(w_food ~ log_exp + log_size, w_housing ~ log_exp + 
#>       log_size), data = ce_budget, classes = 1, group_var = "cu", rpar_formula = list(w_food = ~log_exp), 
#>       seed = 1)
#> 1 class, 2 equations, covariance "unrestricted", 1000 units (2451 rows)
#> Standard errors: hessian
#> Random parameters: normal, uncorrelated; analytic engine (exact likelihood)
#> 
#> == Class 1 ==
#> Equation w_food:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.713178   0.027000  26.414   <2e-16 ***
#> log_exp     -0.061537   0.002909 -21.155   <2e-16 ***
#> log_size     0.041161   0.004267   9.647   <2e-16 ***
#> Equation w_housing:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.614682   0.040634  15.127  < 2e-16 ***
#> log_exp     -0.023364   0.004345  -5.378 7.54e-08 ***
#> log_size    -0.056476   0.005775  -9.779  < 2e-16 ***
#> Random parameters:
#>                    Mean Std. Error       SD Std. Error
#> w_food:log_exp -0.06154   0.002909 0.005814  0.0002119
#> Error covariance:
#>              w_food w_housing
#> w_food     0.003898 -0.003135
#> w_housing -0.003135  0.020140
#> Error correlation:
#>           w_food w_housing
#> w_food     1.000    -0.354
#> w_housing -0.354     1.000
#> 
#> Log-likelihood: 4205.716 (df = 10)
#> AIC: -8391.433   BIC: -8342.355   ICL: -8342.355
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
