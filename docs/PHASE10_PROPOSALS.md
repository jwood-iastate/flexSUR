# Phase 10 proposals (post-1.0)

SPEC §9 lists six Phase 10 items as separate proposals: contaminated-normal
and t components; cluster-weighted SUR; eigen-decomposition covariance
families; missing responses; the random-parameter extensions of §1.2; Rcpp
hot paths. Each is written up below: what it adds, how it fits the engine,
the user-visible API (to be confirmed), tests, effort and open decisions.
The real-data task of `docs/BACKLOG.md` follows the last of them.

Effort: S = days, M = about a week, L = two weeks or more of focused work,
each including tests, documentation and a validation scenario.

Every proposal keeps the rules in force: the default results do not change
(new behaviour is opt-in), every likelihood gets an independent check and
every gradient a `numDeriv` check, and no GPL code is used.

---

## P1. Rcpp hot paths

**Evidence (profiled 2026-12-06).** These are two fits of a 2-class panel,
300 units × 5 rows, with random slopes in both equations, on one core.
- **Simulation engine** (one lognormal term, R = 200): `.fsur_sim_moments`
  takes 83% of the time. A further 24% is R per-call overhead
  (`is.data.frame` called from `rowSums`, `apply`, `matrix`) inside its
  per-unit loops.
- **Analytic engine:** `.fsur_rpar_moments` takes 79%. 56% of that is
  `as.matrix`, and many small `chol`, `forwardsolve` and `backsolve` calls
  make up much of the rest.

Both functions are loops over units of small dense matrix algebra
(T·M ≤ a few dozen), which is the case where compiled code pays most. In
the REPS = 10 validation run the simulation engine dominated the cost:
- S9c (cross-sectional, 2 classes, n = 5000): about 25 min per fit;
- S8c (R = 1000): about 16 min per fit.

At REPS = 200 these two scenarios alone take most of a day on 30 cores.

**Plan.**
1. Remove the per-call overhead in R first (no new code paths): call
   `.rowSums`/`.colSums` with dimensions, build matrices once per unit, drop
   `as.matrix` on inputs that are already matrices. Measure.
2. Move the per-unit kernels to C++ with Rcpp (approved, DECISIONS 23):
   - the simulation-engine moments: log-density per unit, class and draw,
     log-sum-exp over draws, and the score pieces;
   - the analytic-engine Woodbury moments: per-unit log-determinant,
     quadratic form and the pieces used by the gradient.
   Cholesky factors come from R's LAPACK (`R_ext/Lapack.h`), so the only
   new dependency is Rcpp (`LinkingTo` and `Imports`). RcppArmadillo
   would be simpler to write, but it is another dependency; ask first.
3. Keep the R implementations as internal reference functions. Tests check
   that the C++ results equal them to 1e-10 on every existing fixture
   (plain, weighted, panels, analytic, simulation, each distribution,
   correlated terms), and gradients are checked against `numDeriv` again.

**Results.** Estimates are unchanged up to floating-point rounding. Tests
compare at tolerances; any fixture that moves beyond 1e-8 is reported.

**Costs.** Compiled code brings compiler checks, UBSAN/valgrind on CRAN,
and Rtools on Windows for source installs. The CI matrix already covers
Windows, macOS and Linux.

**Effort.** M. Expected gain: 5–20× on the two kernels (to be measured).

---

## P2. Heavy-tailed components: contaminated normal and multivariate t

**Model.** Within class k, replace N_M(0, Σ_k) for the error vector of a
row by one of:
- **Contaminated normal:**
  (1 − α_k) N_M(0, Σ_k) + α_k N_M(0, η_k Σ_k), with α_k ∈ (0, α_max) the
  proportion of "bad" points and η_k > 1 their variance inflation. Mazza &
  Punzo (2020) give this for multivariate regression mixtures, and Perrone &
  Soffritti (2023) for SUR clusterwise regression, with per-row posterior
  probabilities of being an outlier.
- **Multivariate t:** t_M(0, Σ_k, ν_k), which is a scale mixture of normals.

**Engine.** The spec kept the component density, its score and the
covariance CM-step as separate pieces for this purpose (§5.7). Both
families add a latent per-row weight to the E-step:
- for the contaminated normal, the posterior probability v_ik that the row
  is "good";
- for the t, the expected scale weight E[u_ik] = (ν_k + M) / (ν_k + δ_ik),
  where δ_ik is the row's Mahalanobis distance.

With those weights the CM-steps stay closed form or one-dimensional:
- β is weighted GLS (the existing CM-step 1 with row weights);
- Σ_k is a weighted scatter matrix;
- α_k has a closed form;
- η_k and ν_k each need a one-dimensional update.

Polishing uses unconstrained transforms: logit of α_k / α_max, log(η_k − 1)
and log(ν_k).

**API (proposal).** A new argument `component = c("normal", "cn", "t")`;
the default keeps current results.
- **Parameter names:** `Component<k>:alpha` and `Component<k>:eta`, or
  `Component<k>:df`.
- **Outlier probabilities:** `augment()` gets `.outlier` (contaminated
  normal), and `predict(type = "outlier")` returns the per-row
  probabilities.

**Decisions for the maintainer.**
1. Panels: contamination per **row** (an outlying observation) or per
   **unit** (an outlying unit)? Per row is the published model; per unit
   fits the panel likelihood more naturally. Possibly offer both.
2. Random parameters with heavy-tailed errors: not in the first version
   (error message); the simulation engine could take it later.
3. ν_k free per class, or shared?

**Tests.**
- Independent log-likelihood computation (mixture-of-mixtures density by
  brute force).
- Gradient against `numDeriv`.
- α_k → 0 and ν_k → ∞ reproduce the normal fit.
- New validation scenarios with planted outliers (recovery, and the
  outlier classification rate).

**References.** `mazza2020` and `perrone2023` are in the bibliography. The
t family needs a reference for mixtures of t distributions; the maintainer
would add one with a verified DOI (a candidate to check is Peel &
McLachlan, 2000, *Statistics and Computing*).

**Effort.** M for the contaminated normal; S more for t on the same
infrastructure.

---

## P3. Cluster-weighted SUR (random covariates)

**Model.** Diani, Galimberti & Soffritti (2022) and Perrone & Soffritti
(2024). The joint density of responses and selected continuous covariates
x is

    p(y, x) = Σ_k π_k φ(x; μ_k, Ψ_k) p_k(y | x).

So the covariates' own distribution in each class also informs membership
(it helps when the classes differ in their covariate profiles).

**Engine.** Add a covariate-density term log φ(x_i; μ_k, Ψ_k) to each
class's log-density in the E-step. Its CM-step is closed form: a weighted
mean and covariance. It combines with the existing pieces as follows:
- **Concomitant membership:** the logit stays (π_k becomes π_k(z)).
- **Panels:** x is per row, so the term is summed over the unit's rows.
- **Random parameters:** the term multiplies the per-unit likelihood.

The covariance of the estimator follows Soffritti (2021). The existing
observed-information and sandwich code covers it once the score includes
the new parameters.

**API (proposal).**
- `cw_formula = ~ x1 + x2`: the continuous covariates to model.
- `cw_covariance =`: the same four structures as `covariance`, and the
  eigen families if P4 lands.
- Parameter names: `Component<k>:CW:mean:x1` and
  `Component<k>:CW:Psi:x1:x2`.

**Decisions.**
- Gaussian covariates only at first (categorical covariates would need
  multinomial terms).
- Should the CW covariates be required to appear in the equations? The
  published models do not require it.

**Tests.**
- Independent log-likelihood.
- `numDeriv` gradient.
- With one class, the covariate part separates and equals a Gaussian MLE.
- A validation scenario where membership is visible mainly through x.

**References.** `diani2022`, `perrone2024` and `soffritti2021` (all in the
bibliography).

**Effort.** M.

---

## P4. Eigen-decomposition covariance families

**Model.** Celeux & Govaert (1995): Σ_k = λ_k D_k A_k D_k'. Volume λ,
orientation D and shape A are each equal or variable across classes, or
fixed to the identity. The current options are four members of this
family: `"unrestricted"` = VVV, `"equal"` = EEE, `"diagonal"` = VVI and
`"diagonal_equal"` = EEI.

**Engine.** The covariance CM-step gets the family's update applied to the
weighted residual scatter matrices of each class. For SUR the β-step
depends on Σ (GLS), so the existing ECM cycle is unchanged. Only the
Σ-step and the parameter map change.

**Concerns specific to SUR.**
- The spherical and equal-shape members assume the responses are in
  commensurate units. Equations in different units make them
  scale-dependent. The documentation should say so, and the fitting
  function could warn when the response scales differ widely.
- Polishing needs an unconstrained parametrization of a shared orientation
  D (an orthogonal matrix), for example Givens angles. This is the main
  design work.
- Some members need iterative Σ-steps. Start with those that have closed
  form or simple updates (to be confirmed against Celeux & Govaert 1995
  during design), and add the iterative ones later.

**API (proposal).** Accept the three-letter codes in `covariance =`
(`"VVV"`, `"EVE"`, ...) alongside the current names.
- Parameter names: report the implied Σ under the current `Sigma` names,
  keeping λ, A and the angles internal. Alternatively, expose them (to be
  decided).

**Tests.**
- The current four structures equal their codes exactly.
- Independent likelihood.
- `numDeriv` gradient.
- `mclust` as a test oracle for the intercept-only case (it is GPL: oracle
  only, in Suggests).

**References.** `celeux1995` (in the bibliography). Iterative members may
need an additional reference, which the maintainer would add.

**Effort.** L.

---

## P5. Responses missing at random within a row

**Model.** A row keeps its observed responses: its density is the
marginal density of the observed sub-vector, N(·; X_o β_k, Σ_k[o, o]).
The E-step uses that density. Membership and the other equations still
use the row (now rows with any missing response are dropped).

**Engine.**
- **Rows grouped by missingness pattern** (at most 2^M − 1 patterns), so
  each pattern needs one Cholesky per class and iteration.
- **β step:** GLS with the pattern-specific inverse covariance; it remains
  closed form.
- **Σ step:** the standard EM step for normal data with missing values,
  using the conditional mean and covariance of the missing residuals
  given the observed ones.
- **Analytic random-parameter engine:** the unit's dimension becomes the
  number of observed responses. Woodbury still applies, with
  observation-specific Z rows.
- **Simulation engine:** uses the per-row observed density.

**API (proposal).** A new argument `missing = c("drop", "mar")`; the
default `"drop"` keeps current results. Rows missing every response, or
any regressor, are still dropped (with a message giving the count).
`predict(type = "impute")` returns the conditional means of missing
responses given the observed ones and the class posteriors.

**Tests.**
- With no missing values, results equal the current fit exactly.
- Independent likelihood using `mvtnorm` marginal densities.
- `numDeriv` gradient.
- With one class, the diagonal covariance and fixed coefficients, the fit
  equals equation-by-equation OLS on the available rows.
- A validation scenario with MCAR and MAR missingness.

**Effort.** M–L (L with the random-parameter engines).

---

## P6. Random-parameter extensions (SPEC §1.2)

**(a) Heterogeneity in the variances.** The scale depends on unit
covariates: σ_ukq = σ_kq exp(s_u'φ). This follows flexCountReg's
`het_var_formula`, parameters `HetVar:<variable>` shared by all random
terms (flexCountReg's convention), with an option for per-term φ.
- **Analytic engine:** Ω_uk becomes unit-specific. The Woodbury forms are
  already per unit, so the change is local.
- **Simulation engine:** scales each unit's draws.
- **Tests:** independent likelihood, `numDeriv`, and φ = 0 reproduces the
  current fit.
- **Effort:** S–M.

**(b) Correlated non-normal terms (Gaussian copula).** Draw correlated
standard normals (Cholesky L_k, as for `correlated = TRUE`), map each to
U(0, 1) with Φ, then through each term's quantile function.
- Simulation engine only.
- The correlation parameters are those of the latent normals; report that
  they are not the correlations of the coefficients themselves (those can
  be simulated in `summary()`).
- **Tests:**
  - with all normal terms it equals the current correlated model;
  - with L = I it equals the independent model;
  - independent likelihood, `numDeriv`.
- **Effort:** M.

**(c) Random coefficients in the membership logit.** Note on
identification: class membership is drawn once per unit, and the class
densities do not depend on the membership coefficients. The likelihood
therefore involves them only through E_c[π_uk(γ + c)], a single averaged
logit per unit. Like a mixed logit with one choice per decision-maker, it
is identified only through functional form, and weakly. I recommend not
implementing it for single-level data. It becomes well identified with a
higher level of nesting, where units within a cluster share the
membership draw. That needs a second grouping variable (a larger design
change), so I suggest deferring it.

---

## Suggested order

1. **P1 (Rcpp):** it pays back immediately, by cutting the cost of the full
   validation run and of every simulation-engine fit, and it changes no
   results.
2. **P6(a) and P6(b):** small, self-contained, in the random-parameter code
   just optimized.
3. **P5 (missing responses):** the most frequently needed in applied data
   (it matters for the real-data examples that follow Phase 10).
4. **P2 (contaminated normal, then t).**
5. **P3 (cluster-weighted SUR).**
6. **P4 (eigen families):** the largest design effort, and the least
   specific to SUR.

P6(c) is recommended against for single-level data (above).
