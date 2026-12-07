# flexSUR — Development Specification

Latent-class seemingly unrelated regression in R. This document is the design
for Claude Code. `CLAUDE.md` holds the standing rules; this file holds the
model, API, algorithms, validation plan and phased milestones.

Status: draft v0.2 (2026-12-04). v0.2 adds random parameters within classes
(§3.6, §5.9–5.10, Phases 6–7). Package name, license and author details are
placeholders until confirmed (see §11).

---

## 0. How to use this document

1. Put `CLAUDE.md` in the repository root, this file in `docs/`, and
   `REFERENCES.bib` in `inst/`.
2. Start Claude Code in the empty repository and give it this kickoff
   prompt:

   > Read CLAUDE.md and docs/DEVELOPMENT_SPEC.md in full. Clone
   > flexCountReg read-only to ../flexCountReg and skim the files listed in
   > CLAUDE.md. Then restate, in under 300 words, the model you are going to
   > implement and the API of `lcsur()`, list any ambiguities you see in the
   > spec, and propose a task list for Phase 0 and Phase 1 only. Wait for my
   > go-ahead before writing code.

3. Run one phase per session (§9). Review its summary, then start the next
   phase with:
   "Proceed with Phase N per docs/DEVELOPMENT_SPEC.md §9."

---

## 1. Scope

### 1.1 In scope (version 1.0)

- Gaussian finite mixtures of SUR systems with **fixed (conditioning)
  regressors**. This is clusterwise SUR, or a mixture of experts.
- **Equation-specific** regressors: each of the M equations has its own
  formula.
- **Class-specific** regressors: an equation's formula may differ between
  classes.
- **Concomitant variables** for class membership through a multinomial logit.
  The membership covariates may differ from the equation regressors and may
  differ between logits (class-specific membership formulas).
- Coefficients **shared** across classes, and general **linear
  restrictions** on regression coefficients (within or across equations and
  classes).
- Error-covariance structures: unrestricted per class, equal across classes,
  diagonal per class, and diagonal-equal.
- Frequency or sampling weights. Panels with one class per unit
  (`group_var`).
- **Random parameters within classes** (§3.6): any coefficient of any
  equation can vary across units within a class. The set of random terms
  can differ by equation and by class, including classes with no random
  terms. Distributions: normal, lognormal, triangular, uniform and gamma.
  Normal random parameters can be correlated within an equation or across
  equations. Normal random parameters are integrated **analytically**
  (exact likelihood). Other distributions use maximum simulated likelihood
  with randomized Halton draws.
- Inference: observed-information, sandwich and bootstrap standard errors
  (with label alignment). Model selection tools: AIC, BIC, ICL, entropy, a
  K-sweep helper and a parametric-bootstrap LRT for K vs K+1.
- A full S3 method set plus broom-style tidiers.

### 1.2 Out of scope for 1.0 (designed for, implemented later; §9 Phase 10)

- Heavy-tailed or contaminated components (Perrone & Soffritti 2023; Mazza &
  Punzo 2020).
- Cluster-weighted (random-covariate) versions (Diani, Galimberti &
  Soffritti 2022; Perrone & Soffritti 2024).
- Eigen-decomposition parsimonious covariance families (Celeux & Govaert
  1995).
- Responses missing at random within a row (marginal-likelihood E-step).
- Non-Gaussian outcomes (counts, binary). flexCountReg covers count families.
- Rcpp acceleration, which is only needed if profiling shows a need.
- Random-parameter extensions:
  - heterogeneity in the **variances** of random parameters (scales that
    depend on unit covariates);
  - correlated non-normal random parameters (e.g. via a Gaussian copula);
  - random parameters in the class-membership logit.

  Heterogeneity in the **means** of random parameters needs no extra
  feature: in a linear Gaussian model it equals adding interaction terms to
  the fixed part (document this in the vignette).

The internal design must not block these extensions. In particular, the
component density, the CM-step for the covariance and the parameter map are
separate, swappable pieces (§5.7).

---

## 2. Background and positioning

- SUR (Zellner 1962) estimates M regressions jointly via GLS, using the
  correlation of their errors. When every equation has the same regressors,
  SUR reduces to equation-by-equation OLS. The efficiency gain, and the
  reason for this package, comes from **different regressors per
  equation**.
- Gaussian clusterwise multivariate regression (Jones & McLachlan 1992;
  DeSarbo & Cron 1988 for the univariate case) assumes the same regressors
  in every equation. Galimberti & Soffritti (2020) introduced *seemingly
  unrelated clusterwise linear regression*: a mixture of multivariate
  Gaussian regressions in which each response has its own regressor vector.
  They estimate it by ML with an EM-based algorithm. Their mixing weights
  are constant (no concomitant variables), and no public R code was
  released.
- Concomitant-variable latent class models (Dayton & Macready 1988) and
  mixtures of experts (Jacobs et al. 1991; Murphy & Murphy 2020) let
  covariates drive class membership.
- Existing R tools each cover part of this. `flexmix` (Leisch 2004; Grün &
  Leisch 2008) handles per-response formulas and concomitant models but
  assumes responses are independent within a class. `MoEClust` (Murphy &
  Murphy 2020) handles full within-class covariance and gating covariates
  but uses the same expert formula for every response. `systemfit`
  (Henningsen & Hamann 2007) fits SUR without classes. OpenMx (Neale et al.
  2016) and tidySEM (Van Lissa et al. 2023) can express the model as a
  mixture SEM by hand.
- Latent classes capture discrete heterogeneity. Random parameters capture
  continuous heterogeneity. Combining them gives random parameters within
  classes, as in the random-parameter latent class logit of Greene & Hensher
  (2013). Mannering, Shankar & Bhat (2016) review both approaches for
  observational data. For linear Gaussian outcomes the closest analogue is
  the mixture of linear mixed models (Laird & Ware 1982; Verbeke & Lesaffre
  1996; Celeux, Martin & Lavergne 2005). There, normal random effects
  integrate out in closed form. Other distributions need simulation (Bhat
  2001; Train 2009). flexCountReg already provides random parameters within
  latent classes for count models (`rpar_formula`, `rpardists`,
  `correlated`). This package follows its vocabulary and conventions.
- **This package** combines all of these: SUR within classes, concomitant
  membership, class-specific specifications and random parameters within
  classes. Its interface and inference are modeled on flexCountReg.

---

## 3. Statistical model

### 3.1 Cross-sectional model

Units i = 1..n. Equations m = 1..M. Classes k = 1..K.

Within class k, equation m:

    y_im = x_im^(k,m)' β_km + ε_im,    ε_i | (C_i = k) ~ N_M(0, Σ_k)

- `x_im^(k,m)` is the regressor vector of equation m in class k, of length
  p_km. It may differ across m (SUR) and across k (class-specific
  specification).
- Stack the equations: `y_i = X_ik β_k + ε_i`, where
  `X_ik = blockdiag(x_i1^(k,1)', …, x_iM^(k,M)')` is M × P_k with
  P_k = Σ_m p_km. The code never forms X_ik explicitly (§5.3).

Class membership is a multinomial logit, with class K as the reference
(changeable via `reference =`):

    π_ik = P(C_i = k | w_i) = exp(η_ik) / Σ_l exp(η_il),
    η_ik = w_ik' γ_k  (k ≠ ref),  η_i,ref = 0

`w_ik` is the membership design of logit k. It may differ by k
(class-specific membership formulas). `membership = ~ 1` gives constant
proportions.

Observed-data log-likelihood with weights ω_i:

    ℓ(θ) = Σ_i ω_i log Σ_k π_ik φ_M(y_i; X_ik β_k, Σ_k)

### 3.2 Panel model (`group_var`)

Units g with rows t ∈ g. Class membership is per unit. Membership covariates
must be constant within g (error otherwise, as in flexCountReg). Without
random parameters, rows are independent given the class. Σ_k is the
within-row cross-equation covariance, with no serial correlation of ε in
1.0; document this assumption. Random parameters (§3.6) are drawn once per
unit. They induce correlation between a unit's rows, through Z Ω Z', which
is the usual way to model within-unit dependence here.

    ℓ(θ) = Σ_g ω_g log Σ_k π_gk Π_{t∈g} φ_M(y_gt; X_gtk β_k, Σ_k)

### 3.3 Covariance structures (`covariance =`)

| value              | Σ_k                          | free params        |
|--------------------|------------------------------|--------------------|
| `"unrestricted"`   | full, class-specific         | K·M(M+1)/2         |
| `"equal"`          | full, common Σ               | M(M+1)/2           |
| `"diagonal"`       | diagonal, class-specific     | K·M                |
| `"diagonal_equal"` | diagonal, common             | M                  |

`"diagonal"` is the "independent equations within class" model, equivalent
to flexmix with one driver per response. An LR test of `"diagonal"` against
`"unrestricted"` (same K and specification) tests the SUR structure; provide
it in `anova()`.

### 3.4 Restrictions

- **Shared coefficients**: `shared = list(y1 = c("x1", "(Intercept)"))` means
  the coefficient of term x1 in equation y1 is equal in all classes where
  that term is present. Factors are shared as whole terms, as in
  flexCountReg.
- **Linear restrictions** on the full regression-coefficient vector,
  R β = q. Accept either a character vector parsed against coefficient names
  (`"Class1:y1:x1 = Class1:y2:x1"`, `"Class2:y2:x3 = 0"`) or
  `list(R = matrix, q = vector)`, following the systemfit `restrict.matrix`
  idea but with our own parser. Validate rank and consistency.

### 3.5 Identifiability and degeneracy

- The model is identified only up to label permutation. Labels are ordered
  after estimation only when the specification is symmetric across classes
  (§5.6).
- Clusterwise regressions can be unidentified when regressors take few
  distinct values (Hennig 2000). Check the rank of each class's weighted
  design at the solution, and warn with the term names when it is deficient.
- The likelihood is unbounded as Σ_k becomes singular (Hathaway 1985).
  Enforce an eigenvalue constraint in the Σ CM-step (Ingrassia 2004):
  eigenvalues of each Σ_k are clipped to
  [`eig_min_rel` · s, `eig_max_rel` · s], where s is the mean eigenvalue of
  the K = 1 residual covariance. The clipped matrix is the constrained
  maximizer, so ECM stays monotone. Record whether the bound is active and
  report it in `summary()`.
- A class whose effective size Σ_i τ_ik falls below
  `min_class_n = max(P_k + M(M+1)/2, control$min_class_n)` ends that start
  with status `"degenerate"`. It does not crash the fit.

### 3.6 Random parameters within classes

Selected coefficients vary from unit to unit within a class. For unit u
(a panel g with `group_var`, otherwise a row) in class k:

    y_ut = X_utk β_k + Z_utk b_u + ε_ut,   ε_ut ~ N_M(0, Σ_k),
    b_u | (C_u = k) ~ F_k,   E[b_u] = 0 for the additive distributions

- `Z_utk` is the M × Q_k design of the random terms. Row m holds the random
  terms of equation m and zeros elsewhere. Random terms are specified per
  equation (and optionally per class). A random term must also be in that
  equation's fixed formula. Its coefficient in β_k is the **mean** of the
  random parameter, or its **location** μ for lognormal ones (flexCountReg
  convention). So classes differ in the means of the random parameters,
  and in their scales unless `shared_rpar = TRUE`.
- b_u is drawn **once per unit** and is constant over the unit's rows.
- A class can have no random terms (`class_rpar = list(Class3 = NULL)`),
  e.g. one homogeneous class and one heterogeneous class.

**Distributions** (`rpardists`, same codes as flexCountReg):

| code | coefficient of the term                      | parameters (names)     |
|------|----------------------------------------------|------------------------|
| `n`  | β + σ z, z ~ N(0,1)                          | mean, `SD`             |
| `ln` | exp(μ + σ z) (positive; negate the variable for a negative effect) | location μ, `SD` (of log) |
| `t`  | symmetric triangular, mean β, spread σ       | mean, `SD`             |
| `u`  | uniform, mean β, spread σ                    | mean, `SD`             |
| `g`  | gamma with mean β and scale σ                | mean, `SD`             |

Parametrize `t`, `u` and `g` exactly as flexCountReg's `halton_dists()`
(its `mean` and `sdev` arguments), so the two packages' estimates mean the
same thing. Document the meaning of `SD` for each distribution.

**Correlation** (normal terms only, as in flexCountReg):
`correlated = FALSE` (independent), `"within_equation"` (block-diagonal Ω_k
by equation) or `TRUE` (full Ω_k, including across equations). The full
form lets, for example, a unit's income effect on spending be correlated
with its income effect on hours. Ω_k = L_k L_k', with L_k lower triangular.

**Marginal likelihood:**

    L_u = Σ_k π_uk ∫ Π_t φ_M(y_ut; X_utk β_k + Z_utk b, Σ_k) dF_k(b)

There are two engines (`rpar_engine`):

1. **Analytic** (default whenever every random term of the class is normal).
   y_u | (C_u = k) ~ N(X_uk β_k, V_uk) with
   `V_uk = I_{T_u} ⊗ Σ_k + Z_uk Ω_k Z_uk'`. This is exact, with no
   simulation error: a mixture of multivariate linear mixed models (Laird &
   Ware 1982; Celeux, Martin & Lavergne 2005).
2. **Simulation** (whenever any term is non-normal, or by request). Maximum
   simulated likelihood with R randomized Halton draws per unit (Bhat 2001;
   Train 2009). The same draws of a unit are used in every class (common
   random numbers, the flexCountReg convention).

**Identification.** These checks must be implemented, with informative
errors and warnings:

1. *Cross-sectional data (no `group_var`):*
   - A random **intercept** is not identified separately from Σ_k: error.
   - Random **slopes** are identified only through heteroskedasticity in
     their regressors (Var(y_m | x) = σ_mm + x'Ω x). Allow them with a
     warning that identification is weak.
   - Correlated random slopes across equations in cross-sectional data get
     a stronger warning.
2. *Panels:* warn when more than half the units have a single row.
3. *Sign normalization:* only |SD| and, for correlated terms, the signs of
   the Cholesky columns relative to the diagonal are identified. Report
   positive SDs and a positive Cholesky diagonal. Re-sign that class's
   standardized draws to match, so the simulated likelihood, gradient and
   posteriors refer to the reported values (flexCountReg's
   `.fcr_chol_signs()` logic).
4. *Boundary:* SD = 0 is on the boundary of the parameter space. Flag SDs
   below `rpar_sd_tol` as "at boundary" in `summary()`. Tests of random
   against fixed parameters are non-standard (§6.1).
5. *Classes versus random parameters:* a class with large random-parameter
   variance can absorb a neighbouring class, so K is less well identified.
   The validation study (§8.3, S10) quantifies this. The model-selection
   vignette must show comparing K with and without random parameters.

---

## 4. User-facing API

### 4.1 Fitting functions

Two vocabularies call one engine, following flexCountReg's
`countreg_mix()` / `countreg_lc()` pattern.

```r
lcsur(formula, data, classes = 2L,
      membership = ~ 1,          # one-sided formula, or named list per logit
      class_formula = NULL,      # per-class overrides of equation RHS
      shared = NULL,             # list(<eq> = c(<terms>))
      restrictions = NULL,       # character vector or list(R=, q=)
      covariance = c("unrestricted", "equal", "diagonal",
                     "diagonal_equal"),
      reference = NULL,          # reference class for the logit (default K)
      weights = NULL,            # column name or numeric vector
      group_var = NULL,          # panel id column(s)
      rpar_formula = NULL,       # named list of one-sided formulas, per eq
      rpardists = NULL,          # named character, "<eq>:<term>" = code
      correlated = FALSE,        # FALSE, "within_equation", or TRUE
      class_rpar = NULL,         # per-class overrides of rpar_formula
      shared_rpar = FALSE,       # common scales / Omega across classes
      rpar_engine = c("auto", "analytic", "simulation"),
      rpar_draws = 500L,         # per unit; simulation engine only
      n_starts = 20L, start = NULL, seed = NULL,
      stderr = c("normal", "robust", "boot", "none"),
      bootstraps = 200L,
      control = lcsur_control(),
      keep_data = TRUE, verbose = FALSE)

mixsur(formula, data, components = 2L, mixing_formula = ~ 1, ...)
# identical engine; vocabulary of components / mixing proportions
```

`formula` is a list of two-sided formulas, one per equation. List names (or
the response names) become equation labels. Example:

```r
fit <- lcsur(
  formula    = list(spend = spend ~ income + hh_size,
                    hours = hours ~ income + age + urban),
  data       = d,
  classes    = 3,
  membership = ~ education + region,              # all logits
  class_formula = list(Class2 = list(hours = ~ income + age)),  # drop urban
  covariance = "unrestricted",
  n_starts   = 30, seed = 2027)
```

Class-specific membership formulas:

```r
membership = list(Class1 = ~ education, Class2 = ~ education + region)
# The reference class (Class3 here) has no formula
```

Random parameters, by equation and by class:

```r
fit_rp <- lcsur(
  formula      = list(spend = spend ~ income + hh_size,
                      hours = hours ~ income + age),
  data         = panel_d, group_var = "household_id",
  classes      = 2,
  membership   = ~ education,
  rpar_formula = list(spend = ~ 1 + income,     # random intercept and slope
                      hours = ~ income),
  rpardists    = c("hours:income" = "ln"),      # others default to "n"
  correlated   = FALSE,                         # lognormal forces FALSE
  class_rpar   = list(Class2 = list(spend = ~ income, hours = NULL)),
  seed         = 2027)
```

Validation of the random-parameter arguments:
- every term in `rpar_formula` must be in the equation's fixed formula;
- `correlated != FALSE` requires all random terms involved to be normal;
- `rpar_engine = "analytic"` with a non-normal term is an error;
- `rpardists` names must match existing random terms. Unnamed or
  single-value forms apply to all terms, as in flexCountReg.

`K = 1` must work and return plain SUR by ML, with the same object class and
methods. This is the anchor of the validation in §8.2. `K = 1` with random
parameters is a random-parameters SUR (a multivariate linear mixed model).

Accepted formula features: factors, interactions, `poly()`, `I()`,
`offset()` (a known additive term), `.`, and `-1`. The design builder stores
`terms`, `xlevels` and `contrasts` per (class, equation) and per logit, so
`predict(newdata = …)` rebuilds them exactly (flexCountReg `model_data.R`
pattern).

Missing data: listwise deletion over all variables used anywhere. Store the
removed row indices (`na.action`). `fitted()` and `residuals()` return `NA`
in those positions when `na.action = na.exclude`-like behaviour is requested
(the default follows flexCountReg).

### 4.2 Control object

`lcsur_control()` returns a validated list of class `fsur_control` with a
print method, mirroring `mixture_control()` in flexCountReg.

| argument            | default            | meaning |
|---------------------|--------------------|---------|
| `algorithm`         | `"ecm"`            | `"ecm"` then polish; or `"direct"` |
| `em_maxit`          | 500                | max ECM iterations per start |
| `em_tol`            | 1e-8               | relative LL change, plus Aitken check |
| `cm_inner`          | 1                  | β↔Σ CM cycles per iteration |
| `short_em_iter`     | 25                 | iterations in the start-screening phase |
| `n_polish`          | 3                  | best distinct solutions polished |
| `polish_method`     | `"BFGS"`           | `maxLik` method for polishing |
| `start_strategies`  | `c("residual_kmeans","random_partition","random_soft")` | |
| `eig_min_rel`       | 1e-6               | eigenvalue lower bound (relative) |
| `eig_max_rel`       | 1e6                | eigenvalue upper bound (relative) |
| `min_class_n`       | 5                  | floor for effective class size |
| `small_class`       | 0.05               | report-only threshold for small classes |
| `order_by`          | `"size"`           | `"size"`, `"first_equation_mean"`, `"none"` |
| `boot_starts`       | 5                  | starts per bootstrap refit |
| `membership_maxit`  | 50                 | Newton iterations in the logit CM-step |
| `draw_type`         | `"halton_shifted"` | `"halton_shifted"` (random shift per unit), `"halton_scrambled"`, `"pseudo"` |
| `rpar_em_maxit`     | 25                 | EM iterations per start with the simulation engine before direct maximization (flexCountReg default) |
| `rpar_sd_tol`       | 1e-6               | relative SD below which a random parameter is flagged "at boundary" |
| `rpar_chunk`        | 1e7                | max (unit × draw × class) cells held in memory at once |

### 4.3 Returned object

Class `c("lcsur", "fsur")`. Use one list with top-level fields that standard
generics need (`call`, `formula`, `coefficients`, `vcov`, `loglik`, `nobs`)
and a `model` sublist, like flexCountReg:

- `model$theta`: the internal free-parameter vector (log-Cholesky
  covariance parametrization).
- `model$map`: data frame, one row per element of theta, with columns
  `name, block (regression|membership|covariance), class, equation, term,
  shared (lgl), restricted (lgl)`.
- `model$Sigma` (list of K matrices), `model$beta` (list by class and
  equation), `model$gamma`.
- `model$prior` (n × K π), `model$posterior` (n × K τ), `model$unit_ids`.
- `model$starts`: one row per start with `start, strategy, seed, loglik,
  iterations, status, reached_best`.
- `model$numerical`: max |gradient|, Hessian condition number, the
  information type used, eigenvalue-bound flags.
- Fit statistics: `logLik, df, AIC, BIC, ICL, entropy, relative_entropy,
  class_sizes (prior mean, posterior sum, modal counts)`.
- `model$spec`: normalized specification (formulas by class and equation,
  membership formulas, covariance, restrictions, symmetric (lgl), reference).
- `model$design_info`: terms, xlevels, contrasts for prediction.
- `model$rpar` (NULL without random parameters): the random terms by class
  and equation, distributions, correlation structure, the engine used,
  `Omega` (list of K matrices, normal terms), the draw seed and `draw_type`,
  the sign normalization (`signs`), boundary flags, and (simulation engine)
  the number of draws.
- `model$seed`, `model$control`, and `model$data` if `keep_data`.

### 4.4 Parameter naming (tests depend on this)

| block           | name pattern                               |
|-----------------|--------------------------------------------|
| regression      | `Class<k>:<eq>:<term>`                     |
| shared reg.     | `Shared:<eq>:<term>`                       |
| membership      | `Membership:Class<k>:<term>`               |
| covariance      | `Class<k>:Sigma:<eq_a>:<eq_b>` (a ≤ b)     |
| equal cov.      | `Common:Sigma:<eq_a>:<eq_b>`               |
| random-par. mean / location | `Class<k>:<eq>:<term>` (same as regression) |
| random-par. scale (uncorrelated) | `Class<k>:SD:<eq>:<term>`     |
| random-par. Cholesky (correlated) | `Class<k>:Chol:<eq_a>:<term_a>\|<eq_b>:<term_b>` (lower triangle, packed by column) |
| shared scales   | `Shared:SD:<eq>:<term>`, `Shared:Chol:...` |

Always use the immutable class number in names, never a display label
(flexCountReg convention). `coef()` returns regression, then membership,
then covariance parameters on the **natural scale** (variances and
covariances). `vcov()` matches `coef()`, using the delta method from theta.
`coef(fit, block = "membership")` and similar give subsets. `sigma(fit)`
returns the list of Σ_k. `cov2cor` versions are available via
`sigma(fit, type = "correlation")`. With correlated random parameters,
`coef()` reports the Cholesky elements (as flexCountReg does).
`rpar_summary()` (§4.5) reports the implied SDs and correlations with
delta-method SEs.

### 4.5 Other exported functions

| function | purpose |
|---|---|
| `class_probs(object, newdata, conditioning = c("prior","posterior"))` | π or τ; alias `component_probs()` |
| `predict()` | see §6.2 |
| `select_classes(formula, data, classes = 1:5, ...)` | fits each K (same seed policy) and returns a table of LL, df, AIC, BIC, ICL, entropy, smallest class, starts reaching best |
| `boot_lrt(fit_K, fit_K1, B = 99)` | parametric-bootstrap LRT for K vs K+1 (McLachlan 1987) |
| `sur_test(object)` | LR test of diagonal vs unrestricted Σ (refits with `covariance = "diagonal"`) |
| `simulate()` | draws y, classes and (if present) random parameters from the fitted model |
| `rpar_summary(object)` | per class and random term: distribution, mean/location, SD, median, 5th/95th percentiles and share of positive coefficients (closed form where available, otherwise from draws), and Ω_k as SDs plus a correlation matrix, all with delta-method SEs |
| `unit_coefs(object, newdata = NULL)` | unit-specific conditional coefficients E[β_u \| y_u], overall and by class. Analytic engine: posterior mean of b (BLUP-type, Laird & Ware 1982). Simulation engine: the draw-weighted posterior mean (Train 2009, ch. 11) |
| `check_draws(object, multiplier = 2)` | simulation engine: refit from the solution with more draws and a new shift, and report the change in LL and the maximum relative change in coefficients and SEs |
| `sim_lcsur(n, K, M, ...)` | data generator used in examples, tests and validation |
| `lcsur_control()` | §4.2 |

---

## 5. Estimation algorithm

### 5.1 Overview

For each start: screening ECM (`short_em_iter`), then a full ECM on the best
`n_polish` distinct starts, then direct maximization of ℓ(θ) with `maxLik`
(polishing). Select the best polished solution that converged. Record every
start in the start table, as flexCountReg does.

### 5.2 E-step

    log τ_ik = log π_ik + log φ_M(y_i; X_ik β_k, Σ_k) − log-sum-exp_k(·)

For panels, sum the row log-densities within g before the log-sum-exp.
Compute log φ via the Cholesky factor L_k of Σ_k:
`-0.5*(M*log(2π) + 2*sum(log(diag(L_k))) + ||L_k^{-1} e_ik||²)`. Use
`backsolve` on the n × M residual matrix in one call per class.

### 5.3 CM-step 1: regression coefficients given Σ (closed form)

With W_k = diag(ω_i τ_ik) and S_k = Σ_k^{-1} = (s_k^{ml}), the GLS normal
equations for class k, written in blocks by equation, are:

    A_k[m, l] = s_k^{ml} · X_km' W_k X_kl          (p_km × p_kl)
    b_k[m]    = Σ_l s_k^{ml} · X_km' W_k y_l

Here X_km is the n × p_km design of equation m in class k, and y_l is the
l-th response column. Build A_k and b_k from `crossprod(X_km * sqrt(w), X_kl * sqrt(w))`.
**Never** build n blocks of M × P_k.

- No shared or restricted coefficients: solve each class separately with
  `chol`.
- With shared coefficients and/or R β = q: stack all classes into one
  system. Shared terms map multiple class blocks onto one column through the
  parameter map. Solve the equality-constrained weighted least-squares
  problem via the KKT system, or via a null-space projection when R has full
  row rank. Test the closed form against `optim` on the expected
  complete-data log-likelihood Q.

### 5.4 CM-step 2: covariance given β (closed form)

    Σ_k = Σ_i ω_i τ_ik e_ik e_ik' / Σ_i ω_i τ_ik          (unrestricted)
    Σ   = Σ_k Σ_i ω_i τ_ik e_ik e_ik' / Σ_i ω_i           (equal)
    diag of the above                                      (diagonal variants)

Then apply the eigenvalue constraint from §3.5. Run CM-step 1 and CM-step 2
`cm_inner` times per iteration; once is enough for monotone ECM (Meng & Rubin
1993).

### 5.5 CM-step 3: membership logit

- `membership = ~ 1` without class-specific formulas: π_k = Σ ω τ_ik / Σ ω
  (closed form).
- Otherwise, maximize Σ_i ω_i Σ_k τ_ik log π_ik over γ by Newton-Raphson
  with step halving. This is a multinomial logit with soft targets. With
  class-specific formulas the Hessian has a block structure; build it from
  the per-logit designs. Use a tiny ridge (1e-8) only if the Hessian is not
  positive definite, and record that it was used. A generalized M-step
  (one or a few Newton steps that increase Q) is acceptable.
- Validate against `nnet::multinom` with hard assignments and weights.

### 5.6 Starts, labels and seeds

Start strategies (each start is a partition or soft posterior, turned into
parameters by one CM pass):

1. `residual_kmeans`: fit K = 1 SUR, then run k-means on the standardized
   residual matrix (optionally cbind standardized y). Several k-means seeds.
2. `random_partition`: random hard partitions.
3. `random_soft`: Dirichlet(1) posteriors.
4. User `start`: a partition vector, a posterior matrix, or a named
   parameter vector (named as in `coef()`).

This follows the screen-then-run strategy of Biernacki, Celeux & Govaert
(2003). When the specification is **not symmetric** across classes
(class-specific formulas, class-specific membership formulas, or restrictions
naming classes), classes are not exchangeable. In that case:

- each hard-partition start is tried under several label permutations (all
  K! when K ≤ 4, otherwise `min(24, K!)` random permutations);
- labels are **never** reordered after estimation.

When the specification is symmetric, classes are reordered after estimation
by `order_by` (default: decreasing class size). This is a display convention,
documented as in flexCountReg.

Seeds: if `seed` is NULL, draw one from the current stream and store it. Use
a local RNG scope that restores `.Random.seed` on exit. Derive start seeds
deterministically from the master seed.

### 5.7 Polishing and parametrization

Polish by maximizing ℓ(θ) directly with `maxLik` (BFGS by default; NR if an
analytic Hessian is available). θ contains:

- β: free regression coefficients after shared and restriction
  reparametrization (null-space coordinates when restrictions exist);
- γ: membership logit coefficients;
- covariance: log-Cholesky of each Σ_k (diagonal elements on the log scale).
  For the diagonal variants, use log standard deviations.
- random-parameter scales: **unconstrained** SDs and Cholesky elements (not
  logs), so that 0, the boundary, is reachable. Normalize signs after
  estimation (§3.6, item 3), as flexCountReg does.

Implement an **analytic gradient** of ℓ(θ) (unit-level scores
s_i = Σ_k τ_ik ∂log[π_ik φ_ik]/∂θ). Test it against `numDeriv::grad`. Keep
the density, its score and the CM-steps in separate functions so that a
future t or contaminated-normal component can swap them in (§1.2).

### 5.8 Convergence and status

Converged when |Δℓ| / (|ℓ| + 1e-8) < `em_tol` **and** the Aitken-accelerated
limit estimate is within `em_tol` · |ℓ|. Statuses:
`converged | maxit | degenerate | error`. The final solution additionally
needs `max |gradient| < 1e-4` after polishing; otherwise warn.

### 5.9 Random parameters: analytic engine (normal terms)

For unit u with T_u rows, class k. Stack the unit's rows: r = y_u − X_uk β_k
(length T_u M), A = I_{T_u} ⊗ Σ_k, Z = Z_uk (T_u M × Q_k), and L = L_k with
Ω_k = L L'. L may be singular at the boundary. Define

    C = I_Q + L' Z' A⁻¹ Z L          (Q × Q, always positive definite)
    s = L' Z' A⁻¹ r

Then, by Woodbury and the matrix determinant lemma, **without ever forming
the T_u M × T_u M matrix V_uk**:

    log|V_uk|       = T_u log|Σ_k| + log|C|
    r' V_uk⁻¹ r     = r' A⁻¹ r − s' C⁻¹ s

A⁻¹ is applied row by row through Σ_k⁻¹ (one `backsolve` per class).

**E-step:** τ_uk comes from these exact densities. The conditional moments
of the random deviations are

    b̂_uk = L C⁻¹ s,    V̂_uk = Var(b_u | y_u, k) = L C⁻¹ L'

**CM-steps.** These are closed form: the EM for mixtures of linear mixed
models (Laird & Ware 1982; Celeux, Martin & Lavergne 2005) combined with
the SUR blocks of §5.3.

1. β_k: block GLS of §5.3 on the adjusted responses y − Z b̂, with weights
   ω τ_uk and Σ_k⁻¹.
2. Σ_k:
   `Σ_u ω_u τ_uk Σ_t [e_ut e_ut' + Z_ut V̂_uk Z_ut'] / Σ_u ω_u τ_uk T_u`,
   where e = y − Xβ − Z b̂. Then apply the covariance structure (§3.3) and
   the eigen bound.
3. Ω_k: `Σ_u ω_u τ_uk (b̂ b̂' + V̂) / Σ_u ω_u τ_uk`. Then zero the blocks
   excluded by `correlated` (diagonal or block-diagonal). With
   `shared_rpar`, pool across classes.
4. γ: unchanged (§5.5).

EM is slow for variance components. Cap it at `em_maxit` and rely on
polishing. Analytic gradient: use the Fisher identity
∂ℓ/∂θ = Σ_u Σ_k τ_uk E[∂ log p(y_u, b_u, k) / ∂θ | y_u, k], which reuses
b̂ and V̂. Test it against `numDeriv`.

### 5.10 Random parameters: simulation engine (any distribution)

**Draws.** For each unit, R × Q standard uniform draws:

- `halton_shifted` (default): a Halton sequence with one random shift per
  unit, matching flexCountReg's per-unit randomly shifted draws;
- `halton_scrambled`;
- `pseudo`.

Implement Halton internally (`.fsur_halton()`, a radical-inverse function
over the first Q primes) and test it against `randtoolbox::halton()` in
Suggests. Map the uniforms through the quantile functions of §3.6 (normal
via `qnorm` and L_k). The draw seed is derived from `seed`. All classes use
the unit's same standardized draws (common random numbers); units are
independent. Re-sign them per class according to the sign normalization.

**Simulated likelihood.**

    log L̃_uk = log-mean-exp_r Σ_t log φ_M(y_ut; X_utk β_k + Z_utk b_ukr, Σ_k)

Compute in chunks of at most `rpar_chunk` (unit × draw × class) cells.

**EM on the simulated likelihood.** For fixed draws, the simulated
likelihood is itself a finite mixture over (class, draw) pairs, with weights
π_uk / R. So EM applies exactly and is monotone in the simulated LL:

- E-step: w_ukr ∝ π_uk Π_t φ(·), normalized over (k, r). τ_uk = Σ_r w_ukr.
- M-step, normal, uniform and triangular terms: each coefficient is linear
  in its scale (β + σ z_r), so (β_k, scales or Cholesky elements) solve one
  weighted GLS on draw-expanded regressors (x ∘ z_r columns), with weights
  ω_u w_ukr. Σ_k is then the weighted residual cross-product. This is closed
  form.
- M-step, lognormal and gamma terms: a few BFGS steps on the weighted
  objective (generalized EM).
- Run at most `rpar_em_maxit` iterations per start, then maximize the
  simulated LL directly with `maxLik` (flexCountReg's strategy). Use the
  analytic gradient via the draw-posterior weights:
  ∂ log L̃_uk/∂θ = Σ_r (w_ukr / τ_uk) ∂ Σ_t log φ / ∂θ.

**Reporting.** Store the number of draws, `draw_type` and the draw seed.
`check_draws()` (§4.5) quantifies simulation error. The simulated LL is
biased downward for finite R (Train 2009, ch. 10). The vignette must say
so and recommend checking stability as R increases.

**Engine cross-check.** With only normal terms, `rpar_engine = "simulation"`
must agree with the analytic engine as R → ∞. This is an oracle (§8.2).

---

## 6. Inference, prediction and methods

### 6.1 Standard errors (`stderr =`)

- `"normal"`: inverse of the observed information −∂²ℓ/∂θ∂θ' at θ̂. Use the
  analytic gradient differentiated numerically (`numDeriv::jacobian` on the
  analytic gradient, or a finite-difference Jacobian) or an analytic Hessian
  if implemented. Galimberti, Nuzzi & Soffritti (2021) give information-based
  covariance estimators for multivariate clusterwise linear regression, and
  Louis (1982) is the EM route. Cross-check them in tests. Report the
  condition number. If the information matrix is not positive definite,
  return NA SEs with a warning naming the offending parameters (via
  eigenvectors).
- `"robust"`: sandwich H⁻¹ (Σ_i s_i s_i') H⁻¹ with unit-level scores (panels:
  per unit). Provide `estfun()` and `bread()` methods so `sandwich::vcovCL`
  works.
- `"boot"`: nonparametric bootstrap of units, refitting with `boot_starts`
  starts from the original solution and perturbations. **Label alignment**:
  compute posteriors on the original data under each replicate's
  parameters, then choose the permutation that maximizes agreement with the
  original posteriors (exhaustive search for K ≤ 6, greedy otherwise).
  Record replicates whose best and second-best permutations are close as
  `n_boot_ambiguous`. This is the flexCountReg approach; see Stephens (2000)
  on label switching.
- Natural-scale covariance parameters use the delta method.
- Random parameters:
  - SEs of scales near 0 are unreliable (boundary). Flag them; do not
    suppress them.
  - With the simulation engine, the information matrix is the simulated
    one. Recommend `stderr = "robust"` and `check_draws()`.
  - **Tests of random against fixed parameters** in `anova()`: for one
    uncorrelated variance, use the 50:50 mixture of χ²₀ and χ²₁ (Self &
    Liang 1987; Stram & Lee 1994). For several variances, or correlated
    terms, give the naive χ² p-value labelled "conservative" and point to
    `boot_lrt()`. Generalize `boot_lrt()` to any nested pair of fits, not
    only K versus K+1.

### 6.2 `predict()`

Arguments: `newdata`, `type`, `conditioning = c("prior","posterior")`,
`interval`, `level`, `se.fit`.

| `type`        | returns |
|---------------|---------|
| `"response"`  | n × M mixture mean Σ_k π_ik X_ik β_k |
| `"class"`     | n × M × K array of class-conditional means |
| `"variance"`  | list of n M × M predictive covariances Σ_k π_k(Σ_k + μ_k μ_k') − μμ' (or the diagonal only via `diag_only = TRUE`) |
| `"membership"`| n × K class probabilities (π or τ) |
| `"density"`   | n-vector of log predictive densities (requires y in newdata) |

`conditioning = "posterior"` requires the responses in `newdata`. It is a
retrospective summary; document it the way flexCountReg's
`predict.countreg_mix()` does. Confidence intervals for the response use the
delta method or simulation from N(θ̂, V̂) (`interval = "confidence"`).
`interval = "prediction"` uses simulation from the mixture.

With random parameters, add `random = c("marginal", "conditional")`:

- `"marginal"` (default) integrates over b_u. For normal, uniform and
  triangular terms the class means are unchanged (E[b] = 0). For lognormal
  terms the class mean uses E[exp(μ + σz)] = exp(μ + σ²/2). Use closed forms
  where they exist and draws otherwise. `"variance"` adds Z Ω_k Z'
  (simulated for non-normal terms).
- `"conditional"` uses each unit's posterior coefficients (`unit_coefs()`).
  This requires the unit's responses: the training panels, or newdata rows
  of the same units given through `history` (flexCountReg's
  `conditioning = "history"` pattern). Unlike flexCountReg, which updates
  only class probabilities, this package also updates the random
  parameters, since the normal case is closed form. Document the
  difference.

### 6.3 Methods (all required in 1.0)

`print, summary, print.summary, coef, vcov, confint, logLik, nobs, AIC/BIC
(via logLik), sigma, fitted, residuals, predict, simulate, update, anova,
model.frame, formula, terms, estfun, bread, tidy, glance, augment`.

- `summary()` prints the call, then for each class: label, share (prior
  mean and posterior), status flags, one coefficient table per equation, Σ_k
  with its correlation matrix, and the eigen-bound flag. Then the membership
  logit table (log-odds against the reference), fit statistics (LL, df, AIC,
  BIC, ICL, entropy, relative entropy), and a start summary ("best LL
  reached by r of s starts"). Add warnings for small classes, rank
  deficiency, a non-PD information matrix and non-convergence.
  With random parameters, also print a random-parameter table per class
  (distribution, mean or location, SD, SE, boundary flag), the correlation
  matrix of Ω_k when correlated, the engine, and (simulation) the draws and
  draw type.
- `residuals(type = c("response","class","mahalanobis","quantile"))`:
  - `"response"`: y minus the mixture mean;
  - `"class"`: n × M × K;
  - `"mahalanobis"`: posterior-weighted squared distances;
  - `"quantile"`: per-equation randomized quantile residuals from the
    marginal mixture-of-normals CDF.
- `anova(m0, m1)`: LR test for nested models with the **same K**. Refuse,
  with a pointer to `boot_lrt()`, when K differs.
- `tidy()` columns: `term, block, class, equation, estimate, std.error,
  statistic, p.value, conf.low, conf.high` (the last two with
  `conf.int = TRUE`). `glance()`: one row with K, M, logLik, AIC, BIC, ICL,
  df, nobs, n_units, entropy, converged, n_starts, starts_reached_best,
  vcov_type. `augment()`: data plus fitted values, residuals, posteriors and
  modal class.

### 6.4 Marginal effects (Phase 8, optional)

`marginal_effects(object, variables, conditioning)` gives the derivative of
the mixture mean for each equation with respect to a variable. When the
variable also enters the membership model, this includes the effect through
π. Compute it by central differences, with delta-method or simulation SEs.

---

## 7. Data

- `sim_lcsur()` (exported) generates data from a specified LC-SUR, with
  arguments for K, M, regressors per equation and class, Σ_k, membership
  coefficients, n and panel structure, plus random terms per class and
  equation, their distributions, scales and Ω_k. It returns the data plus a
  `truth` attribute holding the true parameters named as in §4.4, and the
  true unit-level coefficients.
- Ship one small simulated dataset (`lcsur_example`, built by
  `data-raw/lcsur_example.R`) for examples and vignettes.
- Optional: one real dataset with multiple continuous outcomes and
  documented license and provenance (flexCountReg's `inst/DATA-SOURCES.md`
  and `DATA-LICENSES.md` pattern). Ask the maintainer before adding one.

---

## 8. Testing and validation

### 8.1 Unit tests (`tests/testthat/`, edition 3)

| file | covers |
|---|---|
| `test-spec.R` | argument normalization; lcsur/mixsur equivalence; informative errors for every invalid input |
| `test-design.R` | per-(class, equation) designs; factors, interactions, offsets; class overrides; xlevels round-trip in `predict(newdata)` |
| `test-loglik.R` | ℓ(θ) equals a brute-force sum using `mvtnorm::dmvnorm` at random θ; panels; weights |
| `test-gradient.R` | analytic score vs `numDeriv::grad` (rel. tol 1e-5) for every covariance type, shared, restricted, class-specific specs |
| `test-mstep.R` | closed-form CM-steps equal `optim` maxima of Q; restricted GLS satisfies R β = q |
| `test-ecm.R` | LL non-decreasing across iterations (tol 1e-10); eigen-bound keeps monotonicity |
| `test-membership.R` | Newton logit vs `nnet::multinom`; class-specific membership formulas |
| `test-starts-seed.R` | caller RNG unchanged; same seed gives identical fit; start table contents |
| `test-labels.R` | ordering convention; no reordering for asymmetric specs; bootstrap alignment on a permuted truth |
| `test-weights.R` | integer weights equal replicated rows (LL, coefficients) |
| `test-panel.R` | panel LL; membership covariates constant within unit enforced |
| `test-vcov.R` | Hessian SE vs numDeriv Hessian; sandwich vs `sandwich::sandwich`; natural-scale delta method |
| `test-methods.R` | every S3 method runs; shapes and names; `update()`; `simulate()` reproducible |
| `test-predict.R` | prior and posterior; newdata with unseen factor levels gives an informative error; intervals |
| `test-oracles.R` | §8.2 equivalences (`skip_if_not_installed`) |
| `test-draws.R` | `.fsur_halton()` vs `randtoolbox::halton()`; per-unit shifts; seeds reproduce; caller RNG unchanged; quantile transforms match flexCountReg's `halton_dists()` parametrization |
| `test-rpar-spec.R` | rpar_formula / class_rpar / rpardists / correlated validation; every identification error and warning of §3.6 |
| `test-rpar-analytic.R` | Woodbury LL equals brute-force `mvtnorm::dmvnorm` with the full V_uk; b̂, V̂ equal direct conditional-normal formulas; Ω CM-step equals `optim`; gradient vs numDeriv including at SD = 0 |
| `test-rpar-sim.R` | simulated LL equals the hand-computed average over draws; draw-expanded GLS M-step equals `optim` on the weighted objective; EM monotone in simulated LL; gradient vs numDeriv |
| `test-rpar-methods.R` | sign normalization leaves LL unchanged; `rpar_summary()` moments (e.g. lognormal mean) vs Monte Carlo; `unit_coefs()`; marginal and conditional predictions; `simulate()` with random parameters |

### 8.2 Oracle equivalences (must pass before 1.0)

1. **K = 1, unrestricted Σ, different regressors per equation** equals
   iterated SUR by ML: `systemfit::systemfit(method = "SUR", maxit = 1000,
   methodResidCov = "noDfCor")`. Coefficients to 1e-6, Σ to 1e-6, and the
   LL equals the Gaussian LL computed from systemfit's residual covariance.
2. **K = 1, same regressors in all equations** equals OLS per equation,
   with Σ = E'E / n.
3. **K > 1, `covariance = "diagonal"`** equals `flexmix` with
   `model = list(FLXMRglm(y1 ~ …), FLXMRglm(y2 ~ …))` and
   `concomitant = FLXPmultinom(~ w)`. Start flexmix from our posterior
   (its `cluster =` argument). Compare LL at convergence (1e-4) and
   coefficients up to label permutation.
4. **K > 1, `"unrestricted"`, identical regressors per equation** equals
   `MoEClust::MoE_clust(modelNames = "VVV", expert = ~ x, gating = ~ w)`.

   For oracles 3 and 4, two checks are robust to local optima:
   (a) our ℓ(θ) evaluated at the oracle's parameter estimates equals the
   oracle's reported log-likelihood (1e-6 relative);
   (b) our best LL is ≥ the oracle's LL − 1e-4.
   Use a shared initial partition only where the oracle's API accepts one.
5. **Restrictions**: a fit with `shared` equals the fit with the equivalent
   explicit `restrictions`.
6. **K = 1, M = 1, panel, normal random intercept and slope** equals
   `lme4::lmer(y ~ x + (1 + x | id), REML = FALSE)` (correlated) and
   `(1 + x || id)` (uncorrelated) (Bates et al. 2015). Compare LL, fixed
   effects and variance components to 1e-5.
7. **Engine agreement**: with only normal terms, the simulation engine at
   R = 5000 matches the analytic engine. LL within 1e-3 relative;
   coefficients within 2 Monte Carlo SEs.
8. **Quadrature**: with one random term (Q = 1) on a small dataset, the
   per-unit marginal likelihood equals `stats::integrate()` of the
   conditional likelihood (1e-6). Do this for every distribution code.
9. **Degenerate random parameters**: with all scales fixed at 0 (internal
   test hook), the LL equals the model without random parameters exactly.
10. **K > 1, M = 1, panel, random intercept**: compare with
    `flexmix::FLXMRlmm()` (mixtures of linear mixed models), if installed.
    Match its variance-sharing settings to `shared_rpar` and `covariance`,
    and use the robust checks (a) and (b) of oracles 3–4.

### 8.3 Simulation validation (`inst/validation/lcsur-recovery/`)

Follow `flexCountReg/inst/validation/finite-mixtures/mixture-recovery-study.R`:
use an L'Ecuyer-CMRG stream per replicate, env vars `REPS, SEED, STARTS,
CORES, OUT`, a per-fit status, and MCSEs. Scenarios:

| id | K | M | features | n |
|---|---|---|---|---|
| S1 | 2 | 2 | different regressors per eq; ρ = 0.6 / −0.3; constant π | 500, 2000 |
| S2 | 2 | 3 | membership logit on z (z not in equations) | 1000 |
| S3 | 3 | 2 | class-specific spec (class 3 drops a regressor in eq 2) and class-specific membership formulas | 1500 |
| S4 | 2 | 2 | weakly separated classes | 500, 2000 |
| S5 | 2 | 2 | panel, 300 units × 4 rows, unit-level membership covariate | — |
| S6 | 2 | 2 | data from diagonal Σ, fitted unrestricted and diagonal (LR size) | 1000 |
| S7 | 2 | 2 | panel 400 × 5; normal random slopes in both equations, correlated across equations (ρ_b = 0.5), class-specific Ω; analytic engine | — |
| S8 | 2 | 2 | as S7, but a lognormal random coefficient in eq 2; simulation engine at R = 200, 500, 1000 (bias and coverage versus R) | — |
| S9 | 1–2 | 2 | cross-sectional random slopes (identified only through heteroskedasticity); recovery of SDs at n = 1000, 5000 | — |
| S10 | — | 2 | confounding check: data from K = 3 without random parameters fitted as K = 2 with them, and data from K = 2 with random parameters fitted as K = 3 without; BIC/ICL selection rates | 300 × 5 panel |

Report bias, RMSE, Wald 95% coverage (normal and robust), convergence rate,
the share of fits whose best LL was reached by more than one start, and
timing. Write `info.txt` and `summary.csv`. Exclude replicate CSVs from the
build.

### 8.4 Continuous integration

Copy the structure of flexCountReg's `.github/workflows/`: an R-CMD-check
matrix (macOS release, Windows release, Ubuntu devel/release/oldrel-1, and
the minimum R), a job with hard dependencies only, test-coverage (codecov)
and pkgdown.

---

## 9. Phased plan (stop for review after each phase)

**Phase 0: Scaffold.** Use usethis to create the package: DESCRIPTION
(placeholders from §11), license, roxygen markdown, Rdpack, testthat 3e,
`.Rbuildignore`, GitHub Actions, `_pkgdown.yml` (destination `pkgdown-site`),
`NEWS.md`, `inst/CITATION`, `inst/REFERENCES.bib` (provided).
*Done when:* `R CMD check` passes cleanly on the empty package.

**Phase 1: Design and K = 1 SUR engine.** Specification normalizer,
per-(class, equation) design builder, block GLS (§5.3), Σ update, Gaussian
LL, analytic gradient, `lcsur(classes = 1)` with coef/vcov/logLik/print.
*Done when:* oracles 8.2(1) and 8.2(2), plus the gradient and LL tests,
pass.

**Phase 2: Mixture ECM with constant mixing.** E-step, CM-steps 1–2,
closed-form π, the four covariance types, eigen constraints, start
strategies, start table, seeds, label ordering, convergence and status,
polishing with `maxLik`.
*Done when:* monotonicity, seed and label tests pass, plus oracle 8.2(3)
with `~ 1` membership and 8.2(4) with `gating = ~ 1`.

**Phase 3: Membership model and inference.** Newton multinomial logit (both
formula forms), Hessian, sandwich, `estfun`/`bread`, delta method, and
`summary()` in full.
*Done when:* oracles 8.2(3) and 8.2(4) with covariates pass, and the vcov
tests pass.

**Phase 4: Specification flexibility.** `class_formula`, `shared`,
`restrictions`, asymmetric-spec start permutations, rank and identifiability
checks.
*Done when:* oracle 8.2(5) passes, the restricted M-step tests pass, and
S3-type fits recover the truth in a quick 20-replicate check.

**Phase 5: Panels and weights.** `group_var` and weights throughout,
including scores, sandwich and bootstrap by unit. This comes before random
parameters because random intercepts need panels.
*Done when:* panel and weight tests pass.

**Phase 6: Random parameters, analytic engine.** The `rpar_formula`,
`class_rpar`, `correlated` and `shared_rpar` parsing and validation;
identification checks (§3.6); Z designs; Woodbury likelihood; the EM of
§5.9; the Fisher-identity gradient; unconstrained scales with sign
normalization; parameter names; summary tables; `rpar_summary()`.
*Done when:* `test-rpar-spec.R` and `test-rpar-analytic.R` pass, plus
oracles 8.2(6), (8) for normal terms, and (9); oracle (10) if flexmix is
installed.

**Phase 7: Random parameters, simulation engine.** `.fsur_halton()` and the
draw types; quantile transforms for `ln`, `t`, `u` and `g`; the chunked
simulated likelihood; EM over (class, draw) with the draw-expanded GLS
M-step; generalized M-step for `ln` and `g`; direct polishing with the
analytic gradient; `check_draws()`.
*Done when:* `test-draws.R` and `test-rpar-sim.R` pass, plus oracles 8.2(7)
and (8) for every distribution, and a 20-replicate S8 check at R = 500
shows no gross bias.

**Phase 8: Methods and model selection.** predict (including
`random = "marginal" | "conditional"`), class_probs, fitted, residuals
(all types), simulate, update, anova (including the boundary tests of
§6.1), sur_test, select_classes, boot_lrt (generalized to nested pairs),
tidiers, bootstrap SEs with alignment, `unit_coefs()`, `sim_lcsur()`,
`lcsur_example`. Optionally marginal effects.
*Done when:* method tests (including `test-rpar-methods.R`) pass and
examples run in under 5 s each.

**Phase 9: Validation, documentation, release prep.** Run the §8.3 study
(full replicates run locally by the maintainer; Claude writes the script and
runs `REPS=10` to verify it). Vignettes: *Getting started* (SUR to LC-SUR),
*Specifying models* (equation-specific, class-specific, membership, shared,
restrictions), *Random parameters within classes* (engines, distributions,
correlation, identification, heterogeneity in means as interactions,
choosing draws, latent classes versus random parameters), *Choosing the
number of classes*, *Inference and prediction*,
*Numerical reliability* (summarizing validation), *Relation to other
software* (flexmix, MoEClust, systemfit, lme4, OpenMx/tidySEM; prose
comparison, no copied code). README, pkgdown reference groups, `cran-comments.md`.
*Done when:* `R CMD check --as-cran` is clean on CI, coverage is ≥ 85%, and
the vignettes build in under 2 minutes total.

**Phase 10 (post-1.0, separate proposals):** contaminated-normal and t
components; cluster-weighted SUR; eigen-decomposition covariance families;
missing responses; the random-parameter extensions of §1.2; Rcpp hot paths
(the simulation engine is the likeliest candidate).

---

## 10. DESCRIPTION template

```
Package: flexSUR
Type: Package
Title: Latent Class and Finite Mixture Seemingly Unrelated Regression
Version: 0.0.0.9000
Authors@R: person("<First>", "<Last>", email = "<email>",
                  role = c("aut", "cre"),
                  comment = c(ORCID = "<ORCID>"))
Description: Maximum likelihood estimation of finite mixtures (latent
    classes) of seemingly unrelated regression (SUR) systems, in which each
    equation has its own regressors, regressors may differ between classes,
    errors are correlated within classes, and class membership depends on
    concomitant variables through a multinomial logit. Coefficients may also
    vary randomly across units within classes (normal random parameters are
    integrated analytically; lognormal, triangular, uniform and gamma ones by
    maximum simulated likelihood with Halton draws). Estimation uses an
    expectation conditional maximization algorithm with multiple starts and
    direct likelihood polishing; inference uses observed-information,
    sandwich or bootstrap covariance matrices. For SUR see Zellner (1962)
    <doi:10.1080/01621459.1962.10480664>; for seemingly unrelated
    clusterwise linear regression see Galimberti and Soffritti (2020)
    <doi:10.1007/s11634-019-00369-4>; for concomitant-variable latent class
    models see Dayton and Macready (1988)
    <doi:10.1080/01621459.1988.10478584>; for the ECM algorithm see Meng and
    Rubin (1993) <doi:10.1093/biomet/80.2.267>; for random parameters
    within latent classes see Greene and Hensher (2013)
    <doi:10.1080/00036846.2011.650325>.
License: MIT + file LICENSE
Encoding: UTF-8
Depends: R (>= 4.5.0)
Imports: generics, maxLik, methods, Rdpack, stats, tibble, utils
RdMacros: Rdpack
Suggests: flexmix, knitr, lme4, MoEClust, mvtnorm, nnet, numDeriv,
    randtoolbox, rmarkdown, sandwich, spelling, systemfit,
    testthat (>= 3.0.0), withr, covr
Config/testthat/edition: 3
Config/roxygen2/markdown: TRUE
VignetteBuilder: knitr
Language: en-US
```

---

## 11. Decisions for the maintainer to confirm

1. **Package name.** `flexSUR` is a placeholder chosen to match
   flexCountReg. Check CRAN availability before Phase 0
   (`available::available("flexSUR")`).
2. **License.** MIT to match flexCountReg, or GPL (≥ 2). MIT rules out
   copying from GPL packages, which the CLAUDE.md rules already forbid.
3. **Authors, ORCID, URL and BugReports.**
4. **Default label order** (`order_by = "size"`).
5. **Default `n_starts`** (20) versus run time.
6. Whether to include a real dataset, and which one.
7. Whether Phase 10 features are wanted, and in what order.
8. **Random-parameter defaults:**
   - `rpar_draws = 500` (flexCountReg's mixture default is 200);
   - `draw_type = "halton_shifted"`;
   - `correlated = FALSE`;
   - whether cross-sectional random slopes give a **warning** (current
     spec) or an **error** unless explicitly allowed.

---

## 12. References

Full BibTeX entries are in `inst/REFERENCES.bib`. Cite them in roxygen via
`\insertRef{key}{flexSUR}`. Keys are given in brackets.

**Seemingly unrelated clusterwise regression (core)**

- Galimberti, G., & Soffritti, G. (2020). Seemingly unrelated clusterwise
  linear regression. *Advances in Data Analysis and Classification, 14*(2),
  235–260. https://doi.org/10.1007/s11634-019-00369-4 [galimberti2020]
- Perrone, G., & Soffritti, G. (2023). Seemingly unrelated clusterwise
  linear regression for contaminated data. *Statistical Papers, 64*,
  883–921. https://doi.org/10.1007/s00362-022-01344-6 [perrone2023]
- Diani, C., Galimberti, G., & Soffritti, G. (2022). Multivariate
  cluster-weighted models based on seemingly unrelated linear regression.
  *Computational Statistics & Data Analysis, 171*, 107451.
  https://doi.org/10.1016/j.csda.2022.107451 [diani2022]
- Perrone, G., & Soffritti, G. (2024). Parsimonious seemingly unrelated
  contaminated normal cluster-weighted models. *Journal of Classification,
  41*(3), 533–567. https://doi.org/10.1007/s00357-023-09458-8 [perrone2024]
- Galimberti, G., Nuzzi, L., & Soffritti, G. (2021). Covariance matrix
  estimation of the maximum likelihood estimator in multivariate clusterwise
  linear regression. *Statistical Methods & Applications, 30*(1), 235–268.
  https://doi.org/10.1007/s10260-020-00523-9 [galimberti2021]
- Soffritti, G. (2021). Estimating the covariance matrix of the maximum
  likelihood estimator under linear cluster-weighted models. *Journal of
  Classification, 38*(3), 594–625.
  https://doi.org/10.1007/s00357-021-09390-9 [soffritti2021]

**SUR**

- Zellner, A. (1962). An efficient method of estimating seemingly unrelated
  regressions and tests for aggregation bias. *Journal of the American
  Statistical Association, 57*(298), 348–368.
  https://doi.org/10.1080/01621459.1962.10480664 [zellner1962]
- Henningsen, A., & Hamann, J. D. (2007). systemfit: A package for
  estimating systems of simultaneous equations in R. *Journal of Statistical
  Software, 23*(4), 1–40. https://doi.org/10.18637/jss.v023.i04
  [henningsen2007]

**Mixtures of regressions, concomitant variables, mixtures of experts**

- DeSarbo, W. S., & Cron, W. L. (1988). A maximum likelihood methodology
  for clusterwise linear regression. *Journal of Classification, 5*(2),
  249–282. https://doi.org/10.1007/BF01897167 [desarbo1988]
- Jones, P. N., & McLachlan, G. J. (1992). Fitting finite mixture models
  in a regression context. *Australian Journal of Statistics, 34*(2),
  233–240. https://doi.org/10.1111/j.1467-842X.1992.tb01356.x [jones1992]
- Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood approach for
  generalized linear models. *Journal of Classification, 12*(1), 21–55.
  https://doi.org/10.1007/BF01202266 [wedel1995]
- Dayton, C. M., & Macready, G. B. (1988). Concomitant-variable
  latent-class models. *Journal of the American Statistical Association,
  83*(401), 173–178. https://doi.org/10.1080/01621459.1988.10478584
  [dayton1988]
- Jacobs, R. A., Jordan, M. I., Nowlan, S. J., & Hinton, G. E. (1991).
  Adaptive mixtures of local experts. *Neural Computation, 3*(1), 79–87.
  https://doi.org/10.1162/neco.1991.3.1.79 [jacobs1991]
- Murphy, K., & Murphy, T. B. (2020). Gaussian parsimonious clustering
  models with covariates and a noise component. *Advances in Data Analysis
  and Classification, 14*(2), 293–325.
  https://doi.org/10.1007/s11634-019-00373-8 [murphy2020]
- Hennig, C. (2000). Identifiability of models for clusterwise linear
  regression. *Journal of Classification, 17*(2), 273–296.
  https://doi.org/10.1007/s003570000022 [hennig2000]
- Mazza, A., & Punzo, A. (2020). Mixtures of multivariate contaminated
  normal regression models. *Statistical Papers, 61*(2), 787–822.
  https://doi.org/10.1007/s00362-017-0964-y [mazza2020]

**Estimation, constraints, starting values**

- Dempster, A. P., Laird, N. M., & Rubin, D. B. (1977). Maximum likelihood
  from incomplete data via the EM algorithm. *Journal of the Royal
  Statistical Society: Series B, 39*(1), 1–38.
  https://doi.org/10.1111/j.2517-6161.1977.tb01600.x [dempster1977]
- Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via
  the ECM algorithm: A general framework. *Biometrika, 80*(2), 267–278.
  https://doi.org/10.1093/biomet/80.2.267 [meng1993]
- Louis, T. A. (1982). Finding the observed information matrix when using
  the EM algorithm. *Journal of the Royal Statistical Society: Series B,
  44*(2), 226–233. https://doi.org/10.1111/j.2517-6161.1982.tb01203.x
  [louis1982]
- Hathaway, R. J. (1985). A constrained formulation of maximum-likelihood
  estimation for normal mixture distributions. *The Annals of Statistics,
  13*(2), 795–800. https://doi.org/10.1214/aos/1176349557 [hathaway1985]
- Ingrassia, S. (2004). A likelihood-based constrained algorithm for
  multivariate normal mixture models. *Statistical Methods & Applications,
  13*(2), 151–166. https://doi.org/10.1007/s10260-004-0092-4
  [ingrassia2004]
- Biernacki, C., Celeux, G., & Govaert, G. (2003). Choosing starting
  values for the EM algorithm for getting the highest likelihood in
  multivariate Gaussian mixture models. *Computational Statistics & Data
  Analysis, 41*(3–4), 561–575.
  https://doi.org/10.1016/S0167-9473(02)00163-9 [biernacki2003]
- Celeux, G., & Govaert, G. (1995). Gaussian parsimonious clustering
  models. *Pattern Recognition, 28*(5), 781–793.
  https://doi.org/10.1016/0031-3203(94)00125-6 [celeux1995]

**Model selection and label switching**

- Biernacki, C., Celeux, G., & Govaert, G. (2000). Assessing a mixture
  model for clustering with the integrated completed likelihood. *IEEE
  Transactions on Pattern Analysis and Machine Intelligence, 22*(7),
  719–725. https://doi.org/10.1109/34.865189 [biernacki2000]
- McLachlan, G. J. (1987). On bootstrapping the likelihood ratio test
  statistic for the number of components in a normal mixture. *Journal of
  the Royal Statistical Society: Series C (Applied Statistics), 36*(3),
  318–324. https://doi.org/10.2307/2347790 [mclachlan1987]
- Stephens, M. (2000). Dealing with label switching in mixture models.
  *Journal of the Royal Statistical Society: Series B, 62*(4), 795–809.
  https://doi.org/10.1111/1467-9868.00265 [stephens2000]
- McLachlan, G. J., & Peel, D. (2000). *Finite Mixture Models*. Wiley.
  https://doi.org/10.1002/0471721182 [mclachlan2000]

**Random parameters, mixed models and simulation**

- Laird, N. M., & Ware, J. H. (1982). Random-effects models for
  longitudinal data. *Biometrics, 38*(4), 963–974.
  https://doi.org/10.2307/2529876 [laird1982]
- Verbeke, G., & Lesaffre, E. (1996). A linear mixed-effects model with
  heterogeneity in the random-effects population. *Journal of the American
  Statistical Association, 91*(433), 217–221.
  https://doi.org/10.2307/2291398 [verbeke1996]
- Celeux, G., Martin, O., & Lavergne, C. (2005). Mixture of linear mixed
  models for clustering gene expression profiles from repeated microarray
  experiments. *Statistical Modelling, 5*(3), 243–267.
  https://doi.org/10.1191/1471082X05st096oa [celeux2005]
- Greene, W. H., & Hensher, D. A. (2013). Revealing additional dimensions
  of preference heterogeneity in a latent class mixed multinomial logit
  model. *Applied Economics, 45*(14), 1897–1902.
  https://doi.org/10.1080/00036846.2011.650325 [greene2013]
- Mannering, F. L., Shankar, V., & Bhat, C. R. (2016). Unobserved
  heterogeneity and the statistical analysis of highway accident data.
  *Analytic Methods in Accident Research, 11*, 1–16.
  https://doi.org/10.1016/j.amar.2016.04.001 [mannering2016]
- Bhat, C. R. (2001). Quasi-random maximum simulated likelihood estimation
  of the mixed multinomial logit model. *Transportation Research Part B:
  Methodological, 35*(7), 677–693.
  https://doi.org/10.1016/S0191-2615(00)00014-X [bhat2001]
- Train, K. E. (2009). *Discrete Choice Methods with Simulation* (2nd ed.).
  Cambridge University Press. https://doi.org/10.1017/CBO9780511805271
  [train2009]
- Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
  likelihood estimators and likelihood ratio tests under nonstandard
  conditions. *Journal of the American Statistical Association, 82*(398),
  605–610. https://doi.org/10.2307/2289471 [self1987]
- Stram, D. O., & Lee, J. W. (1994). Variance components testing in the
  longitudinal mixed effects model. *Biometrics, 50*(4), 1171–1177.
  https://doi.org/10.2307/2533455 [stram1994]

**Software referenced (comparison and test oracles only)**

- Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear
  mixed-effects models using lme4. *Journal of Statistical Software,
  67*(1), 1–48. https://doi.org/10.18637/jss.v067.i01 [bates2015]

- Leisch, F. (2004). FlexMix: A general framework for finite mixture models
  and latent class regression in R. *Journal of Statistical Software,
  11*(8), 1–18. https://doi.org/10.18637/jss.v011.i08 [leisch2004]
- Grün, B., & Leisch, F. (2008). FlexMix version 2: Finite mixtures with
  concomitant variables and varying and constant parameters. *Journal of
  Statistical Software, 28*(4), 1–35. https://doi.org/10.18637/jss.v028.i04
  [grun2008]
- Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
  Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., & Boker, S.
  M. (2016). OpenMx 2.0: Extended structural equation and statistical
  modeling. *Psychometrika, 81*(2), 535–549.
  https://doi.org/10.1007/s11336-014-9435-8 [neale2016]
- Van Lissa, C. J., Garnier-Villarreal, M., & Anadria, D. (2023).
  Recommended practices in latent class analysis using the open-source
  R-package tidySEM. *Structural Equation Modeling: A Multidisciplinary
  Journal*. https://doi.org/10.1080/10705511.2023.2250920 [vanlissa2023]
- Wood, J., & Basulto-Elias, G. (2026). *flexCountReg: Estimation of a
  Variety of Count Regression Models* (R package version 1.0.0).
  https://github.com/jwood-iastate/flexCountReg [wood2026flexcountreg]
