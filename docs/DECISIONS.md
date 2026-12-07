# Maintainer decisions

Decisions that settle or override points in `DEVELOPMENT_SPEC.md`. Newest
first. Where a decision conflicts with the spec, this file wins.

## 2026-12-04 (after Phase 0)

1. **Package name** `flexSUR` (available on CRAN, Bioconductor and GitHub
   as of 2026-12-04). **License** MIT. **Author** Jonathan Wood (ORCID as in
   flexCountReg).
2. **No git repository yet**: develop and test locally first. No GitHub
   repo, so no `URL`/`BugReports` yet.
3. **Parameter names use `Component<k>:`** (overrides SPEC §4.4), as
   flexCountReg does: the names are the same for `lcsur()` and `mixsur()`.
   Display labels follow the vocabulary of the entry point ("Class k" for
   `lcsur()`, "Component k" for `mixsur()`). So the spec's
   `Class<k>:<eq>:<term>` becomes `Component<k>:<eq>:<term>`,
   `Membership:Class<k>:<term>` becomes `Membership:Component<k>:<term>`,
   and so on. `Shared:` and `Common:` prefixes are unchanged.
4. **A bare two-sided formula is accepted** as a system with M = 1.
5. **`nobs()` returns the number of independent units** (rows without
   `group_var`, panels with it). BIC uses the same count.
6. **Standard errors from Phase 1**: `stderr = "normal"`, `"robust"`,
   `"cluster"` (cluster-robust, with a `cluster` argument as in
   flexCountReg; `"clustered"` is accepted as an alias), `"boot"` and
   `"none"`.
7. **Hessian**: the observed information can be computed as the numerical
   Jacobian of the analytic gradient with either `maxLik::numericHessian()`
   (default, hard dependency) or `numDeriv::jacobian()` (Suggests), chosen by
   `lcsur_control(hessian_method = )`.
8. **tidymodels compatibility is a requirement.** broom-style `tidy()`,
   `glance()` and `augment()` (generics, already planned) plus a parsnip
   model specification following flexCountReg's `count_reg()` pattern, with
   parsnip and friends in Suggests only. Scheduled with the Phase 8 methods;
   the multi-outcome parsnip design is to be confirmed with the maintainer
   then. Until then, fitted objects keep standard generics (`coef`, `vcov`,
   `nobs`, `logLik`, `predict(newdata)`) so a wrapper needs no special cases.
9. **Reference added**: Cameron, Gelbach & Miller (2011), key `cameron2011`
   (DOI 10.1198/jbes.2010.07136, checked against Crossref), for multiway
   cluster-robust covariances.
10. **Weights (Phase 5, follows flexCountReg; to be confirmed).** A new
    argument `weight_type = c("frequency", "sampling")`, as in
    flexCountReg's `countreg()`. Frequency weights: a unit stands for `w`
    copies, so the likelihood, observed information and robust meat
    (sum w s s') are those of the expanded data, BIC uses the total weight
    (as flexCountReg's mixtures), and the bootstrap draws multinomial
    frequencies (whole numbers only). Sampling weights: a pseudo-likelihood,
    robust standard errors by default (meat sum (w s)(w s)' times
    G / (G - 1)), no bootstrap, BIC with the number of units with a
    positive weight. This refines decision 5: `nobs()` is still the number
    of units, but `BIC()` and `logLik()`'s `nobs` attribute use the BIC
    sample size above (identical without weights).
11. **User partition starts and permutations.** With non-exchangeable
    classes, a user partition or posterior-matrix start keeps its labels
    by default; `lcsur_control(permute_start = TRUE)` tries it under label
    permutations like the generated partitions (maintainer's choice,
    Phase 4 review).
12. **Convergence by polishing (refines SPEC 5.8).** A solution is
    converged when its ECM run converged **or** its polishing converged,
    and max |gradient| <= 1e-4 after polishing. ECM with random parameters
    often stops at `em_maxit` on a flat ridge (a correlation near +-1, an
    SD near 0) although polishing reaches the maximum (gradient ~1e-10).
    The same rule picks the best start among the polished candidates.
    `model$numerical$polish_converged` records the polisher's status
    (maintainer's choice, Phase 6 review).
13. **Simulation engine (Phase 7; implementation choices).**
    (a) ECM uses conditional steps (GLS on the responses less the
    posterior mean of the random part, then Sigma, then the scales in
    closed form) rather than one joint draw-expanded GLS of SPEC 5.10;
    each step increases the expected complete-data log-likelihood, so the
    run stays monotone. (b) With lognormal or gamma terms the CM-steps are
    replaced by a generalized EM step (BFGS, at most 10 iterations, on the
    expected complete-data log-likelihood with the draw weights held
    fixed), accepted only if it increases that objective. (c) Scales are
    signed during estimation and normalized afterwards by re-signing that
    class's draws. (d) The derivative of the gamma quantile in its shape
    uses a central difference (relative step 1e-5); the normal limit is
    used for shapes above 1e6. (e) Scrambled Halton draws use random digit
    permutations that keep 0 (one per digit position and base), so
    stratification holds. (f) Unit u uses Halton points
    10 + (u - 1) R + 1, ..., 10 + u R (10 points are skipped).
    (g) Draws are indexed by term label and shared across classes (common
    random numbers).
14. **Newton finish of the polishing (refines decision 12).** When the
    polished solution has max |gradient| > 1e-4, at most two Newton steps
    with the numerical Hessian (halved up to 10 times) follow; a step is
    kept only if -H is positive definite, the log-likelihood does not
    decrease, the eigenvalue bounds hold and max |gradient| decreases. Not
    applied when `polish_maxit = 0`. Motivated by S8 replicate 11, where
    maxLik's Newton-Raphson stopped on reltol with max |gradient| 2e-4
    (maintainer's choice, Phase 7 review).
15. **Predictions on new data (Phase 8).** Every method rebuilds the
    likelihood problem on the data it is given from the stored settings,
    design information and random-parameter design (draws regenerated
    from `draw_seed`, signs from the fit). On the training data this
    reproduces the fitted log-likelihood exactly (tested).
    `conditioning = "posterior"` uses the rows' own responses, or those
    in `history` (rows of the same units, matched by `group_var`); unlike
    flexCountReg, history also updates the random parameters with
    `random = "conditional"`. The simulation engine's conditional
    prediction intervals draw the random parameters from a normal with
    their posterior mean and covariance.
16. **Output formats (Phase 8).** `predict()` returns matrices (n x M),
    arrays (n x M x K) or lists, with `NA` rows for incomplete rows of
    `newdata`; intervals as one data frame (`fit`, `lwr`, `upr`) per
    equation. `simulate()` returns a list of data frames of the responses
    of the rows used in the fit (`sim_1`, ...), with the classes drawn and
    the seed as attributes. `unit_coefs()` returns a long data frame
    (unit, class including `"Overall"`, equation, term, estimate,
    std.dev, posterior). Mahalanobis residuals weight the classes by the
    posterior probabilities; quantile residuals use the prior ones (so they
    are standard normal under the model).
17. **Marginal effects (Phase 8).** Central differences of the mixture
    means (step `eps` times the variable's SD, at least `eps`), with the
    designs and membership probabilities rebuilt, so transformations and
    interactions are respected. With `conditioning = "posterior"` the
    posterior class probabilities (and conditional random parameters) of
    the unperturbed data are held fixed.
18. **anova() p-values (Phase 8).** One extra random-term SD: the 50:50
    chi-squared(0):chi-squared(1) mixture (Self and Liang 1987; Stram and
    Lee 1994). Several extra variances or other boundary cases: the naive
    chi-squared, flagged as conservative, with `boot_lrt()` suggested.
    Different numbers of classes are refused (use `boot_lrt()`).
19. **parsnip (Phase 8, decision 8).** `lcsur_reg(classes)` with engine
    `"flexSUR"` and the formula interface: `cbind(y1, y2) ~ rhs` gives one
    equation per outcome with the same right-hand side; `.` leaves out the
    outcomes and the columns named in `group_var`, `cluster`, `weights` and
    the membership formula; the engine argument `equations` gives
    equation-specific formulas; `predict_args` passes options to
    `predict()`. Registration on load (or when parsnip is loaded later), as
    in flexCountReg. `dials::num_comp()` is the tuning parameter of
    `classes`. In workflows, use `add_variables()` (hardhat's
    `add_formula()` does not take `cbind()` outcomes).
20. **Reference not added.** Dunn and Smyth (1996, randomized quantile
    residuals) would be the natural citation for quantile residuals; it is
    not in `inst/REFERENCES.bib`, so the documentation cites Galimberti and
    Soffritti (2020) only. The maintainer may add it with a verified DOI.

21. **Validation study design (Phase 9).** One script,
    `inst/validation/lcsur-recovery/lcsur-recovery-study.R`, runs S1-S10.
    (a) Data come from a simulator in the script, independent of
    `sim_lcsur()`, so a parametrization error cannot cancel out.
    (b) True values are read from the parameter names of `coef()`.
    (c) Exchangeable classes are aligned by fitting with
    `order_by = "first_equation_mean"`, the true classes having increasing
    y1 intercepts; S3 is labelled by its specification. (d) Streams: stream
    j of SEED per data key, substream r per replicate, so results do not
    depend on REPS or on the scenarios selected; S8a/b/c share their data
    (key "S8") so the effect of the number of draws is paired.
    (e) Starts: STARTS (default 5) with two classes, doubled with three;
    the simulation-engine fits of S8 use STARTS_SIM (default 3).
    (f) S9 uses K = 1 at n = 1000 and 5000 and K = 2 at n = 5000; S10 fits
    only the two competing structures named in SPEC 8.3.
22. **Vignettes (Phase 9).** All seven are evaluated when built (no
    precomputed results), with small data and few starts so that together
    they build in well under the 2-minute budget; `boot_lrt()` with
    B = 99 and the correlated random-parameter fit are shown without
    evaluation. *Numerical reliability* reads the installed results of
    the validation study and says so when they are absent.
23. **Rcpp approved (2026-12-06).** The maintainer approved Rcpp as a new
    dependency (Imports/LinkingTo) in advance, for the Phase 10 hot paths
    (the simulation engine is the likeliest candidate).

## 2026-12-06 (Phase 10)

24. **Phase 10 order.** The maintainer chose to start with P1 (Rcpp) and
    to continue through the proposals of `docs/PHASE10_PROPOSALS.md` in the
    suggested order (P1, P6(a), P6(b), P5, P2, P3, P4) without a review
    stop between them.
25. **Compiled kernels (P1).** Only the per-unit loops move to C++
    (`src/kernels.cpp`): the simulation-engine moments and the analytic
    engine's per-unit Cholesky solves for two or more random terms. The R
    code keeps the set-up and keeps the loops as reference functions
    (`.fsur_sim_kernel_r()`, `.fsur_rpar_kernel_r()`); the internal option
    `flexSUR.reference_r = TRUE` selects them, and the tests compare the
    two. Only Rcpp is added (no RcppArmadillo): the matrices are Q x Q
    with small Q, so hand-written Cholesky code suffices.
26. **exp() in the kernels.** MinGW-w64's `exp()` (R on Windows) takes
    about 55 ns per call, which dominated the simulation engine even when
    compiled. The kernels use their own `exp()` (Cody-Waite reduction with
    fdlibm's split of log 2, degree-13 Taylor polynomial, scaling by 2^k
    built from its bits), accurate to 1 ulp against R's `exp()` in the
    tests. Results differ from the R code only by rounding (fits agree to
    optimizer tolerance).
27. **Heterogeneity in the variances (P6(a)).** `het_var_formula` follows
    flexCountReg: one factor exp(s_u' phi) multiplies all random-parameter
    scales of a class (phi shared by the terms), with one phi per class
    that has random terms (shared across classes with `shared_rpar`).
    The intercept is dropped and the variables must be constant within
    units. The engines use b_u = c_u L v_u: the per-unit sums enter as
    c_u h_u and c_u^2 M1_u, so the kernels and the scores of L are
    unchanged in form, and d/d phi = s_u sum L_ql d/dL_ql. phi has no
    closed-form CM-step, so the ECM adds an ECME step (a few BFGS
    iterations on the observed log-likelihood over phi); with lognormal
    or gamma terms the generalized EM step already includes it. Reported
    scales are those of a unit with s_u = 0. `sim_lcsur()` does not
    simulate heterogeneous scales.

28. **Correlated non-normal terms (P6(b)).** A Gaussian copula on the
    existing Cholesky parametrization, so no new parameters: the latent
    normals are e = L z, the scale of term q is s_q = ||L[q, ]|| (the
    square root of Omega_qq, as without correlation), and the coefficient
    is the term's quantile at Phi(e_q / s_q); a lognormal coefficient is
    exp(beta + e_q), so correlated lognormals are the usual multivariate
    lognormal. With a diagonal L this reproduces the uncorrelated draws
    exactly, except that a negative diagonal flips a gamma term's latent
    normal (the fitted, sign-normalized L has a positive diagonal). The
    copula deviations are not linear in L, so these models use the
    generalized EM step, as lognormal and gamma terms already did. The
    derivatives are d delta_q / d L_ql = a L_ql + b z_l with per-draw a, b
    (closed form for triangular and uniform; for gamma, the shape
    derivative by central differences as before and dc/dw on the log
    scale). Gamma quantiles at Phi(w) > 1/2 use the upper tail of qgamma()
    for accuracy. The correlations of the coefficients are computed by
    48 x 48-point Gauss-Hermite quadrature (Golub-Welsch nodes), with the
    exact means and variances of the marginals; the closed forms for
    lognormal pairs are tests.

29. **Missing responses (P5).** Rows are grouped by pattern of observed
    responses, and every Sigma^{-1} of the complete-data code becomes the
    pattern's embedded precision P_p (zero rows and columns for missing
    responses): u = P_p e, the log-density uses log|Sigma_oo|, the score
    of L is u (L'u)' - P_p L (which is u z' - L^{-T} for complete rows),
    and the random-parameter sums Z'A^{-1}Z use per-pattern regressor sums.
    So the likelihood, the scores and both random-parameter engines need
    no other change. The ECM keeps closed-form steps through the classic
    E-step for missing normal data: imputed responses T_p e for the GLS
    step, and C_p (plus T_p Z V_hat Z' T_p' with random parameters) added
    to the cross-products of the covariance step; the trace is monotone
    in the tests. Starting values use responses filled in by equation-wise
    least squares (the likelihood never sees them). Without missing
    responses the problem has no pattern information, so results are
    bit-for-bit those of `missing = "drop"`. The MAR recovery scenario is
    part of inst/validation/s10-extensions (decision 33).

30. **Heavy-tailed classes (P2).** The argument is `family`, not the
    proposal's `component`: `mixsur()` has `components`, and R's partial
    matching would send `mixsur(f, d, 2, component = "t")` to
    `components`. Choices made without a review stop (maintainer's
    instruction to keep moving), to confirm: contamination is per **row**
    (the published model; with panels a unit's rows are contaminated
    independently), tail parameters are **per class**, and random
    parameters are refused. Both families reuse the normal code: the
    component returns the normal log-density and the Mahalanobis
    distance q, from which the heavy-tailed log-density and the row
    weight w (the expected latent precision) follow; scores multiply
    the quadratic parts by w, and with missing responses the extra
    cross-products C_p keep weight one (their conditional covariance
    given the latent precision is C_p divided by it). alpha is bounded by
    alpha_max = 0.5 (logit of alpha / 0.5), so the "good" component is
    the majority and the model is identified. The t step for nu
    maximizes the expected complete-data log-likelihood (ECM, not
    ECME), over [0.2, 1e4], and keeps the old value if the optimizer
    does worse, so the trace stays monotone. Mixtures of t
    distributions are cited as peel2000 (added by the maintainer,
    2026-12-07). The maintainer also approved mclust as a dependency;
    it stays in Suggests because package code never calls it (it is a
    test oracle only), so Imports would only add a check NOTE.

31. **Cluster-weighted covariates (P3).** Gaussian covariates only, per
    row (summed over a unit's rows with panels), and not required to
    appear in the equations (the published models do not require it).
    The covariate term is added to each row's class log-density, so it
    composes with every other feature without special cases; its
    CM-step separates from the others given the posteriors, so it is an
    exact M-step for those parameters. Rows with a missing covariate are
    dropped (also with missing = "mar"; marginalizing missing covariates
    is possible later). "Prior" class probabilities of a model with
    covariates include their densities (pi_k phi_k(x), normalized): that
    is what a prediction for a unit without responses should use, and
    `model$prior` keeps the logit probabilities (the mixing proportions
    shown by summary()). The membership score is unchanged because the
    covariate density belongs to the class density, not to pi. The
    covariance of the estimator uses the existing observed information
    and sandwich code with the new scores (the approach of Soffritti
    2021, without a separate implementation).

32. **Eigen-decomposition families (P4).** The four long-standing
    structures keep their log-Cholesky parametrization and code (the
    codes VVV, EEE, VVI and EEI are aliases), so no existing result
    changes. The new members use lambda D A D' with log volume, log
    shape (the last log shape is minus the sum of the others) and the
    Cayley transform D = (I - S)(I + S)^{-1} of the orientation: smooth,
    unconstrained, and covering every rotation after a choice of column
    signs (chosen by exhaustive search for M <= 10, so that I + D is well
    conditioned). Scores use G = d log f / d Sigma = (w u u' - P) / 2
    (plus Sigma^{-1} P_u Sigma^{-1} / 2 with random parameters) and the
    analytic d Sigma / d theta, which also gives the natural-scale
    Jacobian. coef() reports the implied Sigma entries (the proposal's
    default), so the natural vector is longer than the parameters and
    the delta-method covariance is singular, as with restrictions; the
    natural table now records each parameter's position (`nat_pos`)
    instead of assuming one natural value per parameter. EVE and VVE need
    an iterative common-orientation step (an MM algorithm) whose
    reference is not in inst/REFERENCES.bib; they give an error for now.
    Eigenvalue bounds: clipping would leave the family, so a covariance
    below the lower bound ends that ECM run as degenerate (the search
    moves on to other starts) and polishing results outside the bounds
    are rejected as before. mclust is added to Suggests as the oracle the
    proposal and hard rule 2 name; its loglik agrees with ours within
    its convergence tolerance (ours is never lower).

33. **Validation study S10.** inst/validation/s10-extensions checks P2,
    P3 and P5 together (20 replicates each, 500 rows, two classes): a
    contaminated-normal DGP (alpha 0.08, eta 10) fitted with family =
    "cn" and with normal errors; classes that differ mainly in x fitted
    with and without cw_formula; MAR missingness of y2 depending on y1
    fitted with missing = "mar" and with complete cases. Results as
    written by the script: "mar" removes the complete-case bias (largest
    |bias|/MCSE 1.5 against 26.5), cw_formula raises the share of rows in
    their true class from 0.62 to 0.94, and family = "cn" flags 53% of
    contaminated rows and 0.9% of clean ones (with eta = 10 many
    contaminated rows look ordinary). One cw term pair (Class 1's y2
    intercept and x3 slope, which trade off) has |bias|/MCSE of about 4:
    finite-sample misclassification bias where the classes' y2 equations
    differ only by their intercept; coverage there is 0.90. An eigen
    family scenario was not added: the mclust oracle test covers it.

34. **Real example datasets.** Two of the maintainer's shortlist, both US
    federal and redistributable: the 2025 NHTS (data.gov lists it as a
    U.S. Government Work) and the 2025 CE Interview PUMD (BLS: public
    domain, citation requested). Licences were checked at data.gov and
    bls.gov, and variable names against the 2025 NHTS codebook and the
    CE PUMD dictionary. Choices: NHTS rows are adults (18+) with at least
    one trip on the travel day, minus airplane trips and trips of unknown
    duration (both selections are documented); income is the bracket
    midpoint, with 250 for "$200,000 or more". CE rows are interviews; the
    three shares (groceries, housing, transportation) leave "other" out,
    so no equation is dropped; only CUs with at least two usable
    interviews are kept (a documented selection); zero shares are kept;
    unit-level copies of the CU variables (`age_first`, `cu_weight`) make
    them usable in `membership` with `group_var`. Each file is a random
    subset (1,500 households; 1,000 CUs) of about 60 and 105 KB. The CE
    2025 grocery variable `GROCER` replaces food at home from 2024 and
    covers all grocery-store purchases. BLS refuses unidentified scripted
    downloads, so `data-raw/ce_budget.R` reads a downloaded zip
    (`CE_ZIP`) or uses a user-supplied `BLS_USER_AGENT`; the zip used was
    downloaded by the maintainer. The agencies are cited in `@source`
    (no DOIs exist, so there are no REFERENCES.bib entries).

35. **Minimum R raised to 4.5.0** (maintainer's decision, 2026-12-07).
    Current CRAN releases of some suggested packages no longer install on
    older R: lme4 needs Matrix (R >= 4.4), and systemfit's chain (car,
    pbkrtest, doBy, Deriv) needs R >= 4.5. The CI job at the old minimum
    (4.1.0) could only run with hard dependencies, and it also failed to
    compile `kernels.cpp` under C++14 (fixed anyway). The minimum-version
    CI job now runs R 4.5.0 with all suggested packages, and the hard
    dependencies alone are still checked by the no-suggests job.
