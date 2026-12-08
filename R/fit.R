#' Latent class seemingly unrelated regression
#'
#' Fits a finite mixture (latent classes) of seemingly unrelated regression
#' (SUR) systems by maximum likelihood \insertCite{galimberti2020}{flexSUR}.
#' Each equation has its own regressors, and the errors of the equations are
#' correlated within a class \insertCite{zellner1962}{flexSUR}. `lcsur()`
#' and `mixsur()` call the same engine; they differ only in vocabulary
#' (classes and class membership, or components and mixing proportions).
#'
#' @param formula a list of two-sided formulas, one per equation, such as
#'   `list(spend = spend ~ income + size, hours = hours ~ income + age)`.
#'   The list names (or else the responses) are the equation labels. A
#'   single two-sided formula fits a system of one equation. Factors,
#'   interactions, `poly()`, `I()`, `offset()`, `.` and `-1` are allowed; `.`
#'   never includes the responses of the other equations. Smooth terms
#'   `s()`, `te()`, `ti()` and `t2()` of the mgcv package (which must be
#'   installed) give penalized smooth functions, as in generalized additive
#'   models (see Details and `sp`). [tv()] terms give effects that vary over
#'   time (also in `class_formula` and `membership`; see
#'   [temporal_effects()]).
#' @param data a data frame.
#' @param classes number of latent classes K.
#' @param membership the class-membership (multinomial logit) model: a
#'   one-sided formula used by the logit of every non-reference class
#'   (`~ 1`, the default, gives constant class proportions; `~ z1 + z2`
#'   makes them depend on covariates), or a named list with one formula per
#'   non-reference class, as `list(Class1 = ~ z1, Class2 = ~ z1 + z2)`
#'   (names `Class<k>` or `Component<k>`). With class-specific formulas the
#'   classes are not exchangeable, so they are never reordered after
#'   estimation. With one class there is no membership model, but its
#'   variables still define the complete cases, so fits with different
#'   numbers of classes use the same rows.
#' @param reference the reference class of the membership logit, whose
#'   coefficients are zero: `NULL` (the last class) or a number in 1..K.
#' @param class_formula class-specific equations: a list named `Class<k>`
#'   (or `Component<k>`) of lists of one-sided formulas named by equation,
#'   which replace the right-hand side of those equations in that class, as
#'   `list(Class2 = list(y2 = ~ x1))` (the response is kept). The classes
#'   are then not exchangeable and are never reordered after estimation.
#' @param shared coefficients equal in every class: a list named by
#'   equation of term labels, as `list(y1 = c("x1", "(Intercept)"))`. A
#'   factor is shared as a whole term. A shared coefficient is named
#'   `Shared:<eq>:<column>`.
#' @param restrictions linear restrictions on the regression coefficients:
#'   a character vector of equations in the names of [coef()], as
#'   `c("Class1:y1:x1 = Class2:y1:x1", "Class2:y2:x3 = 0")` (`Class<k>`
#'   and `Component<k>` are interchangeable; numbers, `+`, `-` and `*` are
#'   allowed), or `list(R = matrix, q = vector)` for `R g = q`, with one
#'   column of `R` per regression coefficient of the model without
#'   restrictions (in the order of [coef()], or matched by column names).
#'   Restrictions that name classes make them non-exchangeable.
#' @param weights optional weights: the name of a numeric column of `data`,
#'   or a numeric vector with one value per row of `data`. They must be
#'   finite and non-negative with a positive total; rows with a missing
#'   weight are dropped. With `group_var`, they must be constant within
#'   each unit. See `weight_type`.
#' @param missing how rows with missing responses are handled: `"drop"`
#'   (default) drops them; `"mar"` keeps their observed responses (missing
#'   at random): such a row contributes the marginal density of its
#'   observed responses, N(y_o; mu_o, Sigma_k\[o, o\]), with the random
#'   parameters integrated over its observed rows, and its membership
#'   covariates still count. The EM imputes the conditional moments of the
#'   missing responses. Rows with every response missing, or with a missing
#'   regressor, membership covariate, weight or `group_var`, are dropped
#'   either way. `predict(type = "impute")` gives the conditional means of
#'   the missing responses.
#' @param family the error distribution within each class: `"normal"`
#'   (default), `"cn"` (contaminated normal: a proportion `alpha` of rows
#'   with covariance inflated by `eta`), `"t"` (multivariate t with `df`
#'   degrees of freedom), `"sn"` (skew-normal, with a skewness vector
#'   `delta` per class) or `"st"` (skew-t, with `delta` and `df`). The tail
#'   and skewness parameters are estimated for each class; see Details. Not
#'   available with random parameters.
#' @param cw_formula a one-sided formula (or the names) of continuous
#'   covariates to model with a normal distribution in each class
#'   (cluster-weighted SUR; see Details), as `~ x1 + x2`. They need not
#'   appear in the equations. `NULL` (default) models none.
#' @param cw_covariance the structure of the covariates' covariance
#'   matrices across classes, with the values of `covariance`.
#' @param weight_type `"frequency"` (default): each weight is the number of
#'   independent units a unit stands for, so the log-likelihood, AIC, BIC
#'   (whose sample size is the total weight), the observed information and
#'   the robust standard errors are those of the expanded data, and the
#'   bootstrap resamples the expanded units (whole-number weights only).
#'   `"sampling"`: survey or inverse-probability weights, which only set
#'   how much each unit counts. The weighted log-likelihood is then a
#'   pseudo-likelihood: standard errors default to the robust sandwich
#'   (with meat \eqn{\sum_g (w_g s_g)(w_g s_g)'} and the factor
#'   \eqn{G/(G-1)} for the \eqn{G} units with a positive weight), the
#'   bootstrap is not available, BIC uses the number of units with a
#'   positive weight, and AIC, BIC and likelihood-ratio tests are not
#'   valid. These conventions follow flexCountReg
#'   \insertCite{wood2026flexcountreg}{flexSUR}.
#' @param time_var optional name of a column of `data` with the period of
#'   each row (whole numbers, or dates of equally spaced periods), which
#'   gives first-order autoregressive errors within the units of
#'   `group_var`: one autocorrelation per equation and class (see
#'   Details). A unit's periods need not be consecutive.
#' @param group_var optional panel identifier: the name(s) of the column(s)
#'   of `data` that identify the units (several columns identify a unit by
#'   their combination). All rows of a unit belong to the same (unknown)
#'   class, so the unit, not the row, is the independent observation; rows
#'   are independent given the class. The membership variables (and the
#'   weights) must be constant within a unit. Rows with a missing identifier
#'   are dropped.
#' @param covariance error-covariance structure: `"unrestricted"` (default;
#'   a full matrix per class), `"equal"` (one full matrix for all classes),
#'   `"diagonal"` (independent equations within each class) or
#'   `"diagonal_equal"`. With one class, `"equal"` equals `"unrestricted"`
#'   and `"diagonal_equal"` equals `"diagonal"` (only the parameter names
#'   differ). Also a three-letter code of the eigen-decomposition families
#'   (see Details): `"VVV"`, `"EEE"`, `"VVI"` and `"EEI"` are the four
#'   structures above, and `"EII"`, `"VII"`, `"VEI"`, `"EVI"`, `"VEE"`,
#'   `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"` and `"EVV"` add constrained
#'   structures.
#' @param rpar_formula random parameters within classes: coefficients that
#'   vary across units around their class mean. A list of one-sided
#'   formulas named by equation, as `list(y1 = ~ 1 + x1, y2 = ~ x2)` (a
#'   single formula with one equation). Each term must be in that
#'   equation's formula; its coefficient in [coef()] is the mean of the
#'   random parameter. A random intercept needs an explicit `1` (`~ x1`
#'   makes only `x1` random). Random parameters are meant for panels
#'   (`group_var`): without one, a random intercept is not identified (an
#'   error) and random slopes are identified only through
#'   heteroskedasticity (a warning).
#' @param rpardists distributions of the random parameters, with the codes
#'   and parametrizations of flexCountReg: `"n"` (normal, the default;
#'   coefficient \eqn{\beta + \sigma Z}), `"ln"` (lognormal,
#'   \eqn{\exp(\beta + \sigma Z)}: always positive, so negate a regressor
#'   whose effect is negative; \eqn{\beta} is the location), `"t"`
#'   (symmetric triangular with mode \eqn{\beta} and half-width
#'   \eqn{\sigma}), `"u"` (uniform on \eqn{[\beta - \sigma, \beta +
#'   \sigma]}) and `"g"` (gamma with mean \eqn{\beta > 0} and SD
#'   \eqn{\sigma}). `NULL` makes all normal, a single code applies to every
#'   random term, and a vector named by term (`c("y1:x1" = "ln")`, or
#'   `"<equation>:<term>"` for all columns of a factor) sets them term by
#'   term (the others are normal). Non-normal distributions use the
#'   simulation engine.
#' @param correlated correlation of the random parameters within a class:
#'   `FALSE` (default; independent), `"within_equation"` (correlated within
#'   each equation, independent across equations) or `TRUE` (all
#'   correlated). Correlated non-normal terms use a Gaussian copula: the
#'   latent normals \eqn{e = L_k z} (covariance \eqn{\Omega_k = L_k L_k'},
#'   whose diagonal holds the squared scales \eqn{\sigma^2}) give each
#'   coefficient as the quantile of its distribution at
#'   \eqn{\Phi(e_q / \sigma_q)} (the lognormal one as
#'   \eqn{\exp(\beta + e_q)}). The estimated correlations are those of the
#'   latent normals; [rpar_summary()] also reports the correlations of the
#'   coefficients themselves.
#' @param class_rpar class-specific random terms: a list named `Class<k>`
#'   (or `Component<k>`) whose elements replace `rpar_formula` in that
#'   class, each a list of one-sided formulas (or `NULL`) named by
#'   equation, or `NULL` for no random terms in that class, as
#'   `list(Class2 = NULL)`.
#' @param shared_rpar `TRUE` to give the random parameters the same
#'   covariance matrix in every class (their means still differ). The
#'   random terms must then be the same in every class.
#' @param het_var_formula an optional one-sided formula of unit-level
#'   variables that make the scales of the random parameters differ between
#'   units (heterogeneity in the variances, as `het_var_formula` in
#'   flexCountReg): the scale (SD or Cholesky factor) of every random term
#'   of class k is multiplied by \eqn{\exp(s_u'\phi_k)} for unit u, so
#'   \eqn{\Omega_{uk} = \exp(2 s_u'\phi_k)\Omega_k}. One coefficient
#'   per variable and class with random terms
#'   (`Component<k>:HetVar:<column>`, or `Shared:HetVar:<column>` with
#'   `shared_rpar = TRUE`). The intercept is dropped (it is the scale
#'   itself); with `group_var` the variables must be constant within each
#'   unit.
#' @param rpar_engine `"auto"` (default): normal random parameters are
#'   integrated out exactly (analytic engine) and other distributions use
#'   maximum simulated likelihood (simulation engine); `"analytic"` (normal
#'   terms only) or `"simulation"` force one engine.
#' @param rpar_draws number of draws per unit for the simulation engine
#'   (not used by the analytic engine). The draw type is `draw_type` in
#'   [lcsur_control()]; see [check_draws()] for the simulation error.
#' @param sp smoothing parameters of the smooth terms: `NULL` (default)
#'   estimates them by the Fellner-Schall method; one non-negative value,
#'   or one per penalty (named as in `summary()`), fixes them. Each class's
#'   copy of a smooth has its own smoothing parameter; `te()` and `t2()`
#'   terms have one per margin. When `restrictions` involve a smooth's
#'   coefficients, the smoothing parameters must be given.
#' @param penalty an L1 penalty on the regression coefficients of the
#'   classes, for variable selection within classes: `"none"` (default),
#'   `"lasso"` or `"adaptive"` (adaptive lasso). Intercepts, smooth terms
#'   and coefficients in `restrictions` are not penalized. See Details.
#' @param lambda the penalty level with `penalty`: `NULL` (default) chooses
#'   it by BIC over a grid of `n_lambda` values ([lcsur_control()]); one
#'   value fixes it, and several are a grid searched by BIC.
#' @param n_starts number of starts (used with more than one class). The
#'   starts cycle through `start_strategies` in [lcsur_control()]; a user
#'   `start` counts as the first one.
#' @param start optional starting values: a named numeric vector with names
#'   as in [coef()] (regression coefficients, and optionally the covariance
#'   and membership parameters); or, with more than one class, a partition
#'   (one class number per row of `data`, per row used in estimation or,
#'   with `group_var`, per unit in the order of `model$unit_ids`) or a
#'   matrix of posterior probabilities with one row per row (or unit) and
#'   K columns. With panels, row-level values must be constant within each
#'   unit. With non-exchangeable classes, a partition or posterior start is
#'   used with its labels as given, unless `permute_start = TRUE` in
#'   [lcsur_control()].
#' @param seed seed of the random numbers used by the fit (starts and
#'   bootstrap). `NULL` draws one from the current stream without changing
#'   it. The seed used is stored in `model$seed`, and the caller's
#'   random-number stream is never changed.
#' @param stderr type of standard errors: `"normal"` (default; inverse of
#'   the observed information), `"robust"` (sandwich with unit-level
#'   scores; with `group_var` the scores of whole units, so the
#'   standard errors are robust to dependence within units), `"cluster"`
#'   (cluster-robust with the clusters in `cluster`, which must contain
#'   whole units;
#'   `"clustered"` is accepted as an alias), `"boot"` (nonparametric
#'   bootstrap of units; not available with smooth terms or `penalty`) or
#'   `"none"`.
#'   Giving `cluster` without `stderr` selects `"cluster"`. With smooth
#'   terms, `"normal"`, `"robust"` and `"cluster"` use the Bayesian
#'   covariance of the penalized fit (see Details).
#' @param cluster for `stderr = "cluster"`: a one-sided formula of the
#'   clustering variable(s) in `data` (`~ site`; two or more variables, as
#'   `~ site + year`, give multiway clustering
#'   \insertCite{cameron2011}{flexSUR}), their names, or a vector with one
#'   cluster id per row of `data`.
#' @param bootstraps number of bootstrap replicates for `stderr = "boot"`.
#' @param control settings of the algorithm, from [lcsur_control()].
#' @param keep_data store the data in the fitted object.
#' @param verbose report progress through messages.
#' @param components,mixing_formula the `mixsur()` names of `classes` and
#'   `membership`.
#' @param ... for `mixsur()`: other arguments of `lcsur()` (not `classes`
#'   or `membership`).
#'
#' @details The log-likelihood is
#'   \deqn{\ell(\theta) = \sum_i w_i \log \sum_k \pi_{ik}
#'   \phi_M(y_i; X_{ik}\beta_k, \Sigma_k),}
#'   with weights \eqn{w_i} (one by default). With panels (`group_var`) the
#'   whole unit \eqn{g} belongs to one class:
#'   \deqn{\ell(\theta) = \sum_g w_g \log \sum_k \pi_{gk}
#'   \prod_{t \in g} \phi_M(y_{gt}; X_{gtk}\beta_k, \Sigma_k),}
#'   where \eqn{\Sigma_k} is the covariance of the equations within a row.
#'   The errors of different rows of a unit are independent given its
#'   class unless `time_var` is given (see below); without it, the class is
#'   the only source of dependence between the rows of a unit.
#'   With one class it is the Gaussian SUR likelihood, maximized by
#'   alternating generalized least squares for the coefficients and the
#'   residual cross-product for the covariance matrix (iterated feasible GLS,
#'   which converges to the maximum likelihood estimates), as conditional
#'   maximization steps of ECM \insertCite{meng1993}{flexSUR}. The solution
#'   is then polished by maximizing the log-likelihood directly with
#'   [maxLik::maxLik()] using its analytic gradient. The eigenvalues of each
#'   covariance matrix are kept within the bounds set in [lcsur_control()]
#'   \insertCite{ingrassia2004}{flexSUR}.
#'
#'   With several classes, ECM alternates the posterior class probabilities
#'   (E-step) with the same conditional maximization steps, weighted by the
#'   posteriors. The membership step is closed form for constant
#'   proportions and otherwise a multinomial logit with the posteriors as
#'   soft targets, maximized by Newton-Raphson. Several starts (k-means
#'   on the residuals of the one-class fit, random partitions and random
#'   posteriors) are screened by short ECM runs; the best `n_polish` distinct
#'   ones are run to convergence and polished, and the best is kept
#'   \insertCite{biernacki2003}{flexSUR}. Every start is recorded in
#'   `model$starts`. The class numbers of the result are then put in the
#'   display order chosen by `order_by` in [lcsur_control()] (by default,
#'   decreasing class size).
#'
#'   Shared coefficients and restrictions make the regression step one
#'   generalized least-squares system for all classes at once. Restrictions
#'   are imposed by eliminating one coefficient per restriction (an
#'   explicit null-space parametrization), so the free parameters keep the
#'   names of coefficients; [coef()] reports every coefficient, the
#'   eliminated ones included, and [vcov()] their (singular) delta-method
#'   covariance. When the classes are not exchangeable, each partition
#'   start is tried under label permutations (all of them for up to four
#'   classes, 24 otherwise) and the best is kept. After estimation, the
#'   rank of each class's posterior-weighted design is checked, with a
#'   warning naming aliased terms \insertCite{hennig2000}{flexSUR}.
#'
#'   Internally, the covariance matrices are parametrized by their
#'   log-Cholesky factors (log standard deviations for the diagonal
#'   structures), stored in `model$theta`. [coef()] and [vcov()] report the
#'   variances and covariances themselves (`Component1:Sigma:y1:y2`), with
#'   delta-method covariances. Parameter names always use `Component<k>`,
#'   with both entry points.
#'
#'   Standard errors `"normal"` use the observed information, the numerical
#'   Jacobian of the analytic gradient (see `hessian_method` in
#'   [lcsur_control()]). `"robust"` and `"cluster"` are sandwich estimators
#'   built from the unit scores; `"cluster"` sums the scores within
#'   clusters, with the small-sample factor \eqn{G/(G-1)} for \eqn{G}
#'   clusters, and multiway clustering combines the one-way matrices of
#'   every intersection of the clustering variables
#'   \insertCite{cameron2011}{flexSUR}. `"boot"` refits the model to
#'   resamples of the units and reports the covariance of the replicates.
#'
#'   With random parameters, the row of unit \eqn{u} at occasion \eqn{t} in
#'   class \eqn{k} is
#'   \eqn{y_{ut} = X_{utk}\beta_k + Z_{utk} b_u + e_{ut}}, with
#'   \eqn{b_u \sim N(0, \Omega_k)} independent of the errors, so the class
#'   density of a unit is that of a linear mixed model
#'   \insertCite{laird1982}{flexSUR}. It is computed exactly and without
#'   forming the covariance matrix of the whole unit (Woodbury and
#'   determinant identities). ECM treats \eqn{b_u} as missing data: the
#'   E-step adds the conditional means and covariances of \eqn{b_u}, and a
#'   CM-step updates \eqn{\Omega_k} \insertCite{celeux2005}{flexSUR}. The
#'   analytic gradient uses the Fisher identity. The scales are
#'   unconstrained in `model$theta`: \eqn{\Omega_k = L_k L_k'}, with
#'   \eqn{L_k} diagonal (`Component<k>:SD:<eq>:<column>`), block-diagonal by
#'   equation or full lower-triangular
#'   (`Component<k>:Chol:<eq>:<col>|<eq>:<col>`; prefix `Shared` with
#'   `shared_rpar`). Only their absolute values and relative signs are
#'   identified, so after estimation the SDs and the diagonal of \eqn{L_k}
#'   are made positive. These scale parameters are reported as estimated,
#'   without z tests: a zero SD is on the boundary of the parameter space
#'   \insertCite{self1987}{flexSUR}. [rpar_summary()] gives the means, SDs,
#'   quantiles and correlations of the random parameters with delta-method
#'   standard errors.
#'
#'   The simulation engine maximizes the simulated log-likelihood
#'   \insertCite{train2009}{flexSUR}: the class density of a unit is
#'   averaged over `rpar_draws` draws of its random parameters (randomized
#'   Halton draws by default, \insertCite{bhat2001;textual}{flexSUR}), the
#'   same draws of a unit in every class. Each unit's draws are re-signed
#'   with the sign normalization, so the reported positive scales give the
#'   same likelihood. For fixed draws the simulated likelihood is itself a
#'   mixture over classes and draws, so ECM applies exactly: the E-step
#'   weights the draws, the regression and covariance steps use the
#'   posterior mean and covariance of the random deviations, and the
#'   scales of normal, triangular and uniform terms have a closed-form
#'   step; with lognormal or gamma terms these steps are replaced by a few
#'   BFGS iterations (generalized EM). At most `rpar_em_maxit` iterations
#'   ([lcsur_control()]) are run before direct maximization with the
#'   analytic gradient. The simulated log-likelihood is biased downward for
#'   a finite number of draws; [check_draws()] refits with more draws to
#'   show the simulation error.
#'
#'   Heavy-tailed classes (`family`) replace the normal density of a row's
#'   errors (its observed responses) in class \eqn{k} by a scale mixture of
#'   normals: the contaminated normal
#'   \eqn{(1 - \alpha_k) N(0, \Sigma_k) + \alpha_k N(0, \eta_k \Sigma_k)},
#'   with \eqn{0 < \alpha_k < 0.5} and \eqn{\eta_k > 1}
#'   \insertCite{mazza2020,perrone2023}{flexSUR}, or the multivariate t
#'   with \eqn{\nu_k} degrees of freedom \insertCite{peel2000}{flexSUR}.
#'   Contamination is per row (an
#'   outlying observation), also with panels. The E-step adds, for each
#'   row and class, the expected latent precision: \eqn{v + (1 - v)/\eta}
#'   with \eqn{v} the posterior probability that the row is not
#'   contaminated, or \eqn{(\nu + p)/(\nu + \delta)} for the t, with
#'   \eqn{p} observed responses at Mahalanobis distance \eqn{\delta}. The
#'   coefficient step is generalized least squares with those row
#'   weights, the covariance step a weighted scatter matrix, \eqn{\alpha_k}
#'   and \eqn{\eta_k} have closed-form steps and \eqn{\nu_k} a
#'   one-dimensional one (over 0.2 to 10000). Internally the tail
#'   parameters are unconstrained (`Component<k>:logitAlpha`, the logit of
#'   \eqn{\alpha_k / 0.5}; `Component<k>:logEtaM1`, \eqn{\log(\eta_k - 1)};
#'   `Component<k>:logDF`, \eqn{\log \nu_k}); [coef()] reports
#'   `Component<k>:alpha`, `Component<k>:eta` and `Component<k>:df`, without
#'   z tests (their normal limits are on the boundary). Predictive
#'   covariances are \eqn{(1 - \alpha_k + \alpha_k \eta_k) \Sigma_k} or
#'   \eqn{\nu_k / (\nu_k - 2) \Sigma_k} (infinite for \eqn{\nu_k \le 2}).
#'   With contaminated normal classes, `predict(type = "outlier")` gives
#'   each row's posterior probability of contamination.
#'
#'   Skewed classes (`family = "sn"` or `"st"`) use the restricted
#'   multivariate skew-normal and skew-t distributions
#'   \insertCite{azzalini1996,azzalini2003}{flexSUR} in the form of
#'   \insertCite{pyne2009;textual}{flexSUR}: the errors of a row in class
#'   \eqn{k} are \eqn{\delta_k |U_0| + U_1}, \eqn{U_0} standard normal and
#'   \eqn{U_1 \sim N(0, \Sigma_k)}, both divided by \eqn{\sqrt{w}},
#'   \eqn{w \sim \mathrm{Gamma}(\nu_k/2, \nu_k/2)}, for the skew-t. The
#'   skewness vector \eqn{\delta_k} (`Component<k>:delta:<eq>`, one
#'   element per equation) is unrestricted, and \eqn{\delta_k = 0} gives
#'   the normal or t class. The regression coefficients give the
#'   location, not the mean: the class mean is the location plus
#'   \eqn{\kappa \delta_k}, with \eqn{\kappa = \sqrt{2/\pi}} (skew-normal)
#'   or \eqn{\sqrt{\nu/\pi}\,\Gamma((\nu-1)/2)/\Gamma(\nu/2)} (skew-t,
#'   \eqn{\nu > 1}), and `fitted()` and `predict()` give the means.
#'   \eqn{\Sigma_k} (printed as the scale matrix) is the covariance of
#'   \eqn{U_1}; the error covariance is
#'   \eqn{\Sigma_k + (1 - 2/\pi)\delta_k\delta_k'} (skew-normal) or
#'   \eqn{\nu/(\nu-2)(\Sigma_k + \delta_k\delta_k') - \kappa^2
#'   \delta_k\delta_k'} (skew-t). The E-step adds, for each row and class,
#'   the conditional moments of the latent \eqn{|U_0|} (and \eqn{w}) in
#'   closed form \insertCite{lin2009,lin2010,lee2014}{flexSUR}; the
#'   coefficient step is generalized least squares on the responses less
#'   the expected skew part, \eqn{\delta_k} and \eqn{\Sigma_k} have closed
#'   forms (any `covariance` structure applies to \eqn{\Sigma_k}) and
#'   \eqn{\nu_k} a one-dimensional step on the log-likelihood. The
#'   skewness starts from the third moments of each class's residuals
#'   (\eqn{\delta = 0} is a stationary point of the algorithm). The
#'   information about \eqn{\delta_k} is singular at \eqn{\delta_k = 0},
#'   so its standard errors are unreliable for nearly symmetric classes.
#'   Skewed classes are not available with `missing = "mar"`, and
#'   `residuals(type = "quantile")` is not available for them.
#'
#'   The eigen-decomposition families
#'   \insertCite{celeux1995}{flexSUR} write each error covariance as
#'   \eqn{\Sigma_k = \lambda_k D_k A_k D_k'}, with volume
#'   \eqn{\lambda_k = |\Sigma_k|^{1/M}}, orientation \eqn{D_k} (orthogonal)
#'   and shape \eqn{A_k} (diagonal with determinant one); the code gives
#'   each as equal across classes (E), variable (V) or the identity (I).
#'   The covariance CM-step is the family's closed form (EII, VII, EVI,
#'   EEV, EVV) or a short alternating iteration (VEI, VEE, VEV) applied to
#'   the weighted residual scatter matrices. EVE and VVE (a common
#'   orientation with variable shapes) alternate closed-form volumes and
#'   shapes with the majorization-minimization step for the common
#'   orientation of \insertCite{browne2014;textual}{flexSUR}, started from
#'   the current covariances so that each ECM iteration still increases
#'   the likelihood. The parameters are the log volumes, log shapes
#'   (`<pre>:logShape:<eq>`, all but the last equation) and the Cayley
#'   transform of the orientations (`<pre>:Rot:<eq_i>:<eq_j>`), with
#'   `<pre>` `Common` for an equal part and `Component<k>` for a variable
#'   one; [coef()] reports the implied variances and covariances under the
#'   usual names, whose delta-method covariance is then singular. A
#'   covariance with an eigenvalue below the lower bound ends an ECM run as
#'   degenerate instead of being clipped (clipping would leave the family).
#'   The spherical families and those that share only one of the shape
#'   and the orientation (EII, VII, EVE, VVE, EEV, VEV) depend on the
#'   units of the responses, so equations in different units should be
#'   rescaled; a warning is given when the response standard deviations
#'   differ by more than a factor of 10.
#'
#'   Smooth terms (`s()`, `te()`, `ti()`, `t2()` in the equation formulas
#'   or `class_formula`) add penalized regression splines, as in
#'   generalized additive models. Their bases and penalties are built by
#'   the mgcv package (with identifiability constraints absorbed, so each
#'   smooth is centered, and scaled penalties), and each class's copy of a
#'   smooth has its own smoothing parameter (one per margin for `te()` and
#'   `t2()`; one for a smooth shared by the classes through `shared`). The
#'   estimates maximize the penalized log-likelihood
#'   \eqn{\ell(\theta) - \sum_j \lambda_j \beta' S_j \beta / 2}: the
#'   generalized least squares step of ECM solves the penalized normal
#'   equations, and polishing maximizes the penalized log-likelihood. The
#'   start search uses smoothing parameters of 1 (or `sp`); then, unless
#'   `sp` is given, the smoothing parameters are updated by the
#'   generalized Fellner-Schall method of
#'   \insertCite{wood2017fs;textual}{flexSUR}, alternated with refits, until
#'   they or the Laplace approximation of the marginal likelihood settle.
#'   The covariance of the estimates is the Bayesian covariance
#'   \eqn{(H + S_\lambda)^{-1}} (\eqn{H} the observed information), which
#'   is also the bread of robust and cluster-robust covariances; bootstrap
#'   standard errors are not available. The effective degrees of freedom,
#'   \eqn{\mathrm{tr}\{(H + S_\lambda)^{-1} H\}}, replace the number of
#'   parameters in `df`, AIC, BIC and ICL; the reported log-likelihood is
#'   not penalized. `summary()` shows a table per smooth (EDF, basis
#'   dimension, smoothing parameters and a Wald test that the smooth is
#'   zero, with the rank-\eqn{r} pseudo-inverse of the covariance of its
#'   coefficients, \eqn{r} the rounded EDF, the integer-rank case of
#'   \insertCite{wood2013p;textual}{flexSUR}) instead of the basis
#'   coefficients, and [smooth_estimates()] evaluates the smooths with
#'   confidence bands. Smooth terms are not available in the membership,
#'   `cw_formula`, `rpar_formula` or `het_var_formula` formulas.
#'
#'   With `penalty`, the estimates maximize
#'   \eqn{\ell(\theta) - \lambda \sum_j w_j |\beta_j|} over the
#'   penalized coefficients: every regression coefficient of the classes
#'   except the intercepts, smooth terms and coefficients in `restrictions`
#'   (a shared coefficient is penalized once). The lasso
#'   \insertCite{tibshirani1996}{flexSUR} uses \eqn{w_j} the standard
#'   deviation of the regressor, which penalizes the coefficients of
#'   standardized regressors equally; the adaptive lasso
#'   \insertCite{zou2006}{flexSUR} uses \eqn{w_j = 1/|\hat\beta_j|}, with
#'   \eqn{\hat\beta} the unpenalized estimates, so that large coefficients
#'   are penalized less. Penalized mixtures of regressions with this
#'   objective are those of \insertCite{khalili2007;textual}{flexSUR} and
#'   \insertCite{stadler2010;textual}{flexSUR}. The unpenalized model is
#'   fitted first (with the starts); then the regression step of ECM
#'   maximizes the penalized expected complete-data log-likelihood exactly
#'   by coordinate
#'   descent with soft-thresholding \insertCite{friedman2010}{flexSUR}, so
#'   that coefficients are set exactly to zero and each iteration still
#'   increases the penalized log-likelihood, and polishing maximizes it over
#'   the nonzero coefficients. With `lambda = NULL`, the penalty runs over
#'   `n_lambda` values spaced evenly on the log scale from
#'   `lambda_min_ratio` times \eqn{\lambda_{max}} up to
#'   \eqn{\lambda_{max}}, the smallest value at which the fit with every
#'   penalized coefficient at zero is a maximum. The penalized
#'   log-likelihood is not concave (the covariances and the classes are
#'   estimated with the coefficients), so the path is fitted from both
#'   ends, each fit started from its neighbor (upward from the unpenalized
#'   fit, downward from the fit with every penalized coefficient at zero),
#'   and the better of the two is kept at each value. When the lowest BIC
#'   is at \eqn{\lambda_{max}} with nonzero coefficients, the grid is
#'   extended upward with the same spacing until the BIC increases or every
#'   penalized coefficient is zero. The fit with the lowest BIC is kept,
#'   with degrees of freedom the number of parameters minus the
#'   coefficients set to zero. The same two starts are used for each value
#'   of a given `lambda`. The path is in `lasso$path` of the result (with
#'   smooth terms, its `df` counts every basis coefficient, so its BIC
#'   differs from that of the fit, which uses effective degrees of
#'   freedom). Standard errors (`"normal"`, `"robust"` or `"cluster"`) are
#'   those of the nonzero coefficients given the selected set, from the
#'   observed information of the parameters other than the zeros; they
#'   ignore the selection, and
#'   the zeros have none. The membership logit, covariances and other
#'   parameters are not penalized. `penalty` needs `algorithm = "ecm"` and
#'   is not available with lognormal or gamma random parameters.
#'
#'   With `time_var`, the errors of a unit follow a first-order
#'   autoregression within its class, one autocorrelation per equation:
#'   \eqn{e_t = \Phi_k e_{t-1} + v_t} with
#'   \eqn{\Phi_k = \mathrm{diag}(\rho_{k1}, \ldots, \rho_{kM})},
#'   \eqn{|\rho_{km}| < 1}, and innovations
#'   \eqn{v_t \sim N(0, \Sigma_k)}, so \eqn{\Sigma_k} (reported as the
#'   class's covariance) is the covariance of the innovations and the
#'   errors are stationary, with covariance
#'   \eqn{\Gamma_k[i, j] = \Sigma_k[i, j] / (1 - \rho_{ki}\rho_{kj})}.
#'   The likelihood of a unit is exact, with its first observed period
#'   drawn from the stationary distribution
#'   \insertCite{beach1978,parks1967}{flexSUR}: a period \eqn{h} periods
#'   after the unit's previous observed one contributes the density of
#'   \eqn{e_t - \Phi_k^h e_{t-h}}, normal with covariance
#'   \eqn{\Sigma_k[i, j] (1 - (\rho_{ki}\rho_{kj})^h) /
#'   (1 - \rho_{ki}\rho_{kj})} (\eqn{\Sigma_k} for consecutive periods),
#'   so the periods need not be consecutive. The regression step of ECM is
#'   generalized least squares on the quasi-differenced data
#'   \eqn{y_t - \rho^h y_{t-h}}, and the covariances and autocorrelations
#'   are updated together by a few BFGS iterations on the expected
#'   complete-data log-likelihood (a generalized EM step). Internally
#'   \eqn{\rho = \tanh(\cdot)} of `Component<k>:atanhRho:<eq>`; [coef()]
#'   reports `Component<k>:rho:<eq>`. Serial correlation needs `group_var`,
#'   the normal family, `missing = "drop"`, no random parameters and one of
#'   the covariance structures `"unrestricted"`, `"equal"`, `"diagonal"` and
#'   `"diagonal_equal"`; bootstrap standard errors are not available. The
#'   row densities of `predict(type = "density")` (each row on its own) use
#'   the stationary covariance \eqn{\Gamma_k}.
#'
#'   Cluster-weighted covariates (`cw_formula`) get a normal distribution
#'   in each class, \eqn{x_i \sim N(\mu_k, \Psi_k)}, so the likelihood is
#'   that of the responses and these covariates jointly,
#'   \deqn{\ell(\theta) = \sum_i w_i \log \sum_k \pi_{ik}
#'   \phi(x_i; \mu_k, \Psi_k) \phi_M(y_i; X_{ik}\beta_k, \Sigma_k)}
#'   \insertCite{diani2022,perrone2024}{flexSUR} (with panels, the product
#'   over a unit's rows), and the covariates' distribution informs class
#'   membership together with the membership logit. Given the posteriors,
#'   \eqn{\mu_k} and \eqn{\Psi_k} have closed-form steps (weighted means
#'   and scatter matrices, with the eigenvalue bounds relative to the
#'   covariates' scale). They are reported as `Component<k>:CW:mean:<x>`
#'   and `Component<k>:CW:Psi:<x_a>:<x_b>` (`Common:` with an equal
#'   structure), and estimated on the log-Cholesky scale, as the error
#'   covariances. Class probabilities before the responses are seen
#'   ([class_probs()] and predictions with `conditioning = "prior"`) are
#'   \eqn{\pi_{ik} \phi(x_i; \mu_k, \Psi_k)} normalized, and
#'   `predict(type = "density")` gives the density of the responses given
#'   the covariates. The log-likelihood, AIC and BIC include the
#'   covariates' density, so they are not comparable with those of a model
#'   without `cw_formula`.
#'
#' @returns An object of class `c("lcsur", "fsur")`: a list with `call`,
#'   `formula`, `coefficients` (natural scale), `vcov`, `loglik`, `nobs`
#'   (the number of independent units), `df`, `AIC`, `BIC`, `ICL`,
#'   `entropy`, `relative_entropy`, `class_sizes`, `lasso` (with
#'   `penalty`, else `NULL`: the `penalty`, `lambda`, whether it was
#'   `chosen` by BIC or fixed, the penalty `weights`, the names of the
#'   `penalized` coefficients and of those set to `zero`, and the `path`,
#'   one row per value of lambda with its `loglik`, `df`, number of
#'   `nonzero` penalized coefficients, `BIC`, the `start` of the fit kept
#'   (`"unpenalized"` or `"zero"`), ECM `status` and whether it
#'   was `selected`), `converged` (`TRUE`
#'   when ECM or the polishing converged and the largest absolute element
#'   of the final gradient is at most 1e-4), `vcov_type`, and `model`,
#'   which holds the internal parameters (`theta`,
#'   `vcov_theta`, `map`), `Sigma`, `beta`, `gamma`, the prior and
#'   posterior class probabilities of the units (`prior`, `posterior`; one
#'   row per unit, named by the unit identifiers with panels), the unit of
#'   each row (`unit`) and the unit identifiers (`unit_ids`), the unit
#'   weights (`weights`),
#'   the start table (`starts`: one row per start with its `strategy`,
#'   `seed`, the label `permutation` chosen for a partition start of
#'   non-exchangeable classes, the log-likelihood after screening
#'   `loglik_screen`, `iterations`,
#'   `status`, whether it was `polished`, its final `loglik`, whether it
#'   `reached_best` and whether it was `selected`), numerical diagnostics
#'   (`numerical`), the normalized
#'   specification (`spec`), the design information for prediction
#'   (`design_info`), the random parameters (`rpar`, `NULL` without them:
#'   the `engine`, the `correlated` structure, `shared`, the random `terms`
#'   of each class, their distributions `dists`, `Omega` and a `boundary`
#'   table with each SD, its size relative to the error SD and whether it
#'   is `at_boundary`; with the simulation engine also the number of draws
#'   `R`, `draw_type`, `draw_seed` and the draw `signs` of each class),
#'   the error `family` and its tail parameters by class (`tail`), the
#'   covariates' means and covariances by class (`cw`, with `cw_formula`),
#'   `seed`,
#'   `control` and (with `keep_data = TRUE`) the data.
#' @references
#' \insertAllCited{}
#' @seealso [lcsur_control()], [coef.fsur()], [vcov.fsur()], [tv()],
#'   [rpar_summary()], [check_draws()]
#' @examples
#' # Daily distance and travel time of adults (2025 NHTS). With one class
#' # there are no latent classes: an ordinary SUR system, in which each
#' # equation has its own regressors
#' f <- list(log_miles ~ worker + driver + rural,
#'           log_minutes ~ worker + rail)
#' fit <- lcsur(f, data = nhts_travel, classes = 1,
#'              group_var = "household")
#' summary(fit)
#'
#' # Two classes of households: the adults of a household share a class,
#' # whose probabilities depend on the number of household vehicles
#' fit2 <- lcsur(f, data = nhts_travel, classes = 2,
#'               membership = ~ hh_vehicles, group_var = "household",
#'               n_starts = 2, seed = 1)
#' summary(fit2)
#' c(SUR = BIC(fit), "LC-SUR" = BIC(fit2))
#'
#' # Quarterly budget shares of consumer units (2025 CE Interview). One
#' # class with a unit-specific (random) slope on log total spending for
#' # groceries: a random-parameters SUR
#' fit3 <- lcsur(list(w_food ~ log_exp + log_size,
#'                    w_housing ~ log_exp + log_size),
#'               data = ce_budget, classes = 1, group_var = "cu",
#'               rpar_formula = list(w_food = ~ log_exp), seed = 1)
#' summary(fit3)
#' @export
lcsur <- function(formula, data, classes = 2L, membership = ~ 1,
                  class_formula = NULL, shared = NULL, restrictions = NULL,
                  covariance = c("unrestricted", "equal", "diagonal",
                                 "diagonal_equal"),
                  reference = NULL, weights = NULL,
                  weight_type = c("frequency", "sampling"), group_var = NULL,
                  time_var = NULL, missing = c("drop", "mar"),
                  family = c("normal", "cn", "t", "sn", "st"),
                  cw_formula = NULL,
                  cw_covariance = c("unrestricted", "equal", "diagonal",
                                    "diagonal_equal"),
                  rpar_formula = NULL, rpardists = NULL, correlated = FALSE,
                  class_rpar = NULL, shared_rpar = FALSE,
                  het_var_formula = NULL,
                  rpar_engine = c("auto", "analytic", "simulation"),
                  rpar_draws = 500L, sp = NULL,
                  penalty = c("none", "lasso", "adaptive"), lambda = NULL,
                  n_starts = 20L, start = NULL, seed = NULL,
                  stderr = c("normal", "robust", "cluster", "boot", "none"),
                  cluster = NULL, bootstraps = 200L,
                  control = lcsur_control(), keep_data = TRUE,
                  verbose = FALSE) {
  .fsur_entry(
    entry = "lcsur", call = match.call(), stderr_missing = missing(stderr),
    formula = formula, data = data, classes = classes,
    membership = membership, class_formula = class_formula, shared = shared,
    restrictions = restrictions, covariance = covariance,
    reference = reference, weights = weights, weight_type = weight_type,
    group_var = group_var, time_var = time_var, missing = missing,
    family = family, cw_formula = cw_formula, cw_covariance = cw_covariance,
    rpar_formula = rpar_formula,
    rpardists = rpardists, correlated = correlated,
    class_rpar = class_rpar, shared_rpar = shared_rpar,
    het_var_formula = het_var_formula,
    rpar_engine = rpar_engine, rpar_draws = rpar_draws, sp = sp,
    penalty = penalty, lambda = lambda, n_starts = n_starts,
    start = start, seed = seed, stderr = stderr, cluster = cluster,
    bootstraps = bootstraps, control = control, keep_data = keep_data,
    verbose = verbose)
}

#' @rdname lcsur
#' @export
mixsur <- function(formula, data, components = 2L, mixing_formula = ~ 1,
                   ...) {
  dots <- names(list(...))
  clash <- intersect(dots, c("classes", "membership"))
  if (length(clash)) {
    stop("mixsur() uses `components` and `mixing_formula`; do not give ",
         toString(paste0("`", clash, "`")), ".", call. = FALSE)
  }
  .fsur_entry(entry = "mixsur", call = match.call(),
              stderr_missing = !"stderr" %in% dots, formula = formula,
              data = data, classes = components,
              membership = mixing_formula, ...)
}

# One engine behind both vocabularies: the arguments of lcsur(), with their
# defaults, collected into a list.
.fsur_entry <- function(entry, call, stderr_missing, formula, data,
                        classes = 2L, membership = ~ 1,
                        class_formula = NULL, shared = NULL,
                        restrictions = NULL,
                        covariance = c("unrestricted", "equal", "diagonal",
                                       "diagonal_equal"),
                        reference = NULL, weights = NULL,
                        weight_type = c("frequency", "sampling"),
                        group_var = NULL, time_var = NULL,
                        missing = c("drop", "mar"),
                        family = c("normal", "cn", "t", "sn", "st"),
                        cw_formula = NULL,
                        cw_covariance = c("unrestricted", "equal",
                                          "diagonal", "diagonal_equal"),
                        rpar_formula = NULL, rpardists = NULL,
                        correlated = FALSE, class_rpar = NULL,
                        shared_rpar = FALSE, het_var_formula = NULL,
                        rpar_engine = c("auto", "analytic", "simulation"),
                        rpar_draws = 500L, sp = NULL,
                        penalty = c("none", "lasso", "adaptive"),
                        lambda = NULL, n_starts = 20L,
                        start = NULL, seed = NULL,
                        stderr = c("normal", "robust", "cluster", "boot",
                                   "none"),
                        cluster = NULL, bootstraps = 200L,
                        control = lcsur_control(), keep_data = TRUE,
                        verbose = FALSE) {
  a <- list(
    entry = entry, formula = formula, data = data, classes = classes,
    membership = membership, class_formula = class_formula, shared = shared,
    restrictions = restrictions, covariance = covariance,
    reference = reference, weights = weights,
    weight_type = weight_type,
    group_var = group_var, time_var = time_var, missing = missing,
    family = family, cw_formula = cw_formula, cw_covariance = cw_covariance,
    rpar_formula = rpar_formula, rpardists = rpardists,
    correlated = correlated, class_rpar = class_rpar,
    shared_rpar = shared_rpar, het_var_formula = het_var_formula,
    rpar_engine = rpar_engine,
    rpar_draws = rpar_draws, sp = sp, penalty = penalty, lambda = lambda,
    n_starts = n_starts, start = start,
    seed = seed, stderr = if (stderr_missing) NULL else stderr,
    stderr_missing = stderr_missing, cluster = cluster,
    bootstraps = bootstraps, control = control, keep_data = keep_data,
    verbose = verbose)
  .fsur_fit(a, call)
}

# ---- Engine ------------------------------------------------------------------

.fsur_fit <- function(a, call) {
  st <- .fsur_settings(a)
  seed <- .fsur_master_seed(st$seed)
  data <- a[["data"]]
  design <- .fsur_design(st, data)
  .fsur_check_rank(design, st$eq_names, st$labels)
  map <- .fsur_map(st, design)
  # Eigen families that are not invariant to the units of the responses
  if (st$covariance %in% .fsur_eig_scale_dependent && st$M > 1L) {
    sds <- apply(design$Y, 2L, stats::sd, na.rm = TRUE)
    if (max(sds) > 10 * min(sds)) {
      warning("covariance = \"", st$covariance, "\" depends on the units ",
              "of the responses, whose standard deviations differ by a ",
              "factor of ", signif(max(sds) / min(sds), 2), "; consider ",
              "rescaling them or a scale-invariant structure.",
              call. = FALSE)
    }
  }
  # Simulation engine: the draws come from a third stream of the seed
  if (identical(design$rp$engine, "simulation")) {
    st$draw_seed <- .fsur_child_seeds(seed, 3L)[3L]
  }
  if (!is.null(design$miss)) {
    design$Y_filled <- .fsur_fill_responses(design,
                                            design$w_unit[design$unit])
  }
  prob <- .fsur_problem(st, design, map)
  # L1 penalty: its coefficients and weights (lambda = 0 for the start
  # search, which fits the unpenalized model)
  if (st$penalty != "none") {
    if (isTRUE(prob$rp$gem)) {
      stop("`penalty` is not available with lognormal or gamma random ",
           "parameters.", call. = FALSE)
    }
    prob$lasso <- .fsur_lasso_setup(prob, st$penalty, design)
  }
  # Serial correlation: the previous period of each row
  if (!is.null(st$time_var)) {
    if (!st$time_var %in% names(data)) {
      stop("`time_var` `", st$time_var, "` is not a column of `data`.",
           call. = FALSE)
    }
    prob$ar <- .fsur_ar_setup(prob, data[[st$time_var]][design$rows],
                              st$time_var)
  }
  if (st$stderr == "boot" && prob$weighted &&
      any(abs(prob$wu - round(prob$wu)) > 1e-8)) {
    stop("Bootstrap standard errors with `weights` need frequency weights ",
         "that are whole numbers (each unit stands for that many ",
         "independent units). For survey or inverse-probability weights, ",
         "use weight_type = \"sampling\" with stderr = \"robust\".",
         call. = FALSE)
  }
  control <- st$control
  base <- .fsur_baseline(prob, control)
  prob$eig_lo <- base$eig_lo
  prob$eig_hi <- base$eig_hi

  # Seeds: one stream for the starts, one for the bootstrap
  child <- .fsur_child_seeds(seed, 2L)
  search <- .fsur_search(prob, st, base, child[1L])
  # Positive SDs and Cholesky diagonals of the random parameters; with the
  # simulation engine the matching standardized draws are re-signed
  # (SPEC 3.6, item 3), so the likelihood is unchanged
  sim <- identical(prob$rp$engine, "simulation")
  if (sim) prob$rp$signs <- .fsur_sim_signs(search$theta, prob)
  theta <- .fsur_rpar_normalize(search$theta, map)
  # Display order of exchangeable components (symmetric specification)
  # (with smooth terms, only while every smoothing parameter is equal:
  # each class's copy of a smooth has its own)
  perm <- .fsur_canonical_perm(theta, prob, control$order_by,
                               symmetric = prob$symmetric &&
                                 length(unique(prob$pen$sp)) <= 1L)
  theta <- .fsur_permute(theta, map, perm)
  if (sim) prob$rp$signs <- prob$rp$signs[perm]
  # Smooth terms: the smoothing parameters (Fellner-Schall), from the best
  # solution of the search
  if (!is.null(prob$pen) && prob$pen$estimate) {
    fs <- .fsur_fs_loop(theta, prob, st, search$pol, search$run)
    theta <- .fsur_rpar_normalize(fs$theta, map)
    prob <- fs$prob
    search$pol <- fs$pol
    search$run <- fs$run
    prob$pen$fs <- fs[c("iterations", "converged")]
  }
  # L1 penalty: the path over lambda from the unpenalized fit, and the fit
  # with the lowest BIC (or at the user's lambda)
  if (!is.null(prob$lasso)) {
    lp <- .fsur_lasso_path(theta, prob, st)
    theta <- .fsur_rpar_normalize(lp$theta, map)
    prob <- lp$prob
    search$pol <- lp$pol
    search$run <- lp$run
    prob$lasso$path <- lp$path
  }

  .fsur_finish(st, prob, design, theta, search$pol, search$run,
               search$table, seed, call, data, perm)
}

# The training problem used by the likelihood and the steps.
.fsur_problem <- function(st, design, map) {
  n <- design$n
  M <- st$M
  P <- vapply(design$X, function(Xk) sum(vapply(Xk, ncol, integer(1))),
              integer(1))
  # Rows (n) and units (G): the likelihood sums the rows of a unit before
  # mixing over classes (SPEC 3.2). `w` are the row weights (the weight of
  # the row's unit), `wu` the unit weights.
  # Missing responses (missing = "mar"): their patterns, and responses
  # filled in (for the starting values; the likelihood ignores them)
  Y <- design$Y
  if (!is.null(design$miss)) {
    Y <- design$Y_filled %||% replace(design$Y, is.na(design$Y), 0)
  }
  list(map = map, X = design$X, offset = design$offset, Y = Y,
       miss = design$miss, n = n, G = design$G, unit = design$unit, unit_ids = design$unit_ids,
       panel = design$panel, wu = design$w_unit,
       w = design$w_unit[design$unit], weighted = design$weighted,
       weight_type = st$weight_type,
       unit_rows = if (design$panel) split(seq_len(n), design$unit),
       rows = design$rows,
       n_data = length(design$rows) + length(design$na.action),
       K = st$K, M = M, structure = st$covariance,
       W = design$W, symmetric = map$symmetric,
       # Constant proportions: closed-form membership step (SPEC 5.5)
       constant_mix = isTRUE(st$symmetric) &&
         all(vapply(map$mem_cols, identical, logical(1), "(Intercept)")),
       mem_maxit = st$control$membership_maxit,
       rp = .fsur_sim_setup(design$rp, design$G, st),
       rpar_chunk = st$control$rpar_chunk,
       cw = .fsur_cw_setup(design$cw, design$w_unit[design$unit],
                           st$control),
       min_n = pmax(P + M * (M + 1) / 2 + .fsur_cw_npar(design$cw),
                    st$control$min_class_n),
       # Smooth terms: their penalties (smoothing parameters `sp`)
       pen = if (isTRUE(st$smooth)) .fsur_pen_setup(design, map, st$labels,
                                                    st$sp))
}

# theta at the start: OLS coefficients and their residual covariance, or a
# named vector of natural-scale parameters given by the user.
.fsur_start_theta <- function(start, beta0, prob) {
  map <- prob$map
  beta <- rep(beta0, length.out = prob$K)
  Sigma <- NULL
  gamma <- NULL
  if (!is.null(start)) {
    if (!is.numeric(start) || is.null(names(start)) || anyNA(start)) {
      stop("`start` must be a named numeric vector with names as in ",
           "coef(), a partition (one component number per row) or a ",
           "matrix of posterior probabilities.", call. = FALSE)
    }
    unknown <- setdiff(names(start), map$natural)
    if (length(unknown)) {
      stop("Unknown name(s) in `start`: ", toString(unknown), ". Use the ",
           "names of coef().", call. = FALSE)
    }
    tab <- map$table
    reg <- tab$natural[tab$block == "regression"]
    miss <- setdiff(reg, names(start))
    if (length(miss)) {
      stop("`start` must give every regression coefficient; missing: ",
           toString(miss), ".", call. = FALSE)
    }
    th <- numeric(length(map$names))
    th[map$reg_theta] <- start[tab$natural[map$reg_theta]]
    beta <- .fsur_unpack(th, map)$beta
    mem <- tab$natural[tab$block == "membership"]
    if (any(mem %in% names(start))) {
      gamma <- lapply(seq_len(prob$K), function(k) {
        i <- map$mem_idx[[k]]
        g <- stats::setNames(numeric(length(map$mem_cols[[k]])),
                             map$mem_cols[[k]])
        if (length(i)) {
          v <- start[tab$natural[i]]
          g[] <- ifelse(is.na(v), 0, v)
        }
        g
      })
    }
    cv <- tab$natural[tab$block == "covariance"]
    # Eigen families: the implied variances and covariances, projected on
    # the family by .fsur_pack()
    if (!is.null(map$eig)) {
      cv <- map$natural[unlist(lapply(map$eig_nat, `[[`, "pos"))]
    }
    if (any(cv %in% names(start)) && !is.null(map$eig)) {
      if (!all(cv %in% names(start))) {
        stop("`start` must give all of the covariance parameters or none; ",
             "missing: ", toString(setdiff(cv, names(start))), ".",
             call. = FALSE)
      }
      Sigma <- lapply(seq_len(prob$K), function(k) {
        en <- map$eig_nat[[min(k, length(map$eig_nat))]]
        S <- matrix(0, prob$M, prob$M)
        v <- start[map$natural[en$pos]]
        S[cbind(en$row, en$col)] <- v
        S[cbind(en$col, en$row)] <- v
        S
      })
      ok <- vapply(Sigma, function(S)
        !is.null(tryCatch(chol(S), error = function(e) NULL)), logical(1))
      if (!all(ok)) {
        stop("The covariance matrix in `start` is not positive definite.",
             call. = FALSE)
      }
    } else if (any(cv %in% names(start))) {
      if (!all(cv %in% names(start))) {
        stop("`start` must give all of the covariance parameters or none; ",
             "missing: ", toString(setdiff(cv, names(start))), ".",
             call. = FALSE)
      }
      Sigma <- lapply(seq_len(prob$K), function(k) {
        i <- map$cov_idx[[if (map$equal) 1L else k]]
        S <- matrix(0, prob$M, prob$M)
        S[cbind(tab$row[i], tab$col[i])] <- start[tab$natural[i]]
        S[cbind(tab$col[i], tab$row[i])] <- start[tab$natural[i]]
        S
      })
      ok <- vapply(Sigma, function(S)
        !is.null(tryCatch(chol(S), error = function(e) NULL)), logical(1))
      if (!all(ok)) {
        stop("The covariance matrix in `start` is not positive definite.",
             call. = FALSE)
      }
    }
  }
  if (is.null(Sigma)) {
    Sigma <- .fsur_sigma_update(prob, beta,
                                matrix(prob$w / prob$K, prob$n, prob$K),
                                prob$structure, prob$eig_lo,
                                prob$eig_hi)$Sigma
  }
  rs <- .fsur_rpar_start(prob, beta, Sigma)
  # A user's coefficients are kept (for lognormal terms, locations)
  if (is.null(start)) beta <- rs$beta
  Lr <- rs$Lr
  rpn <- map$table$natural[map$table$block == "rpar"]
  if (!is.null(start) && any(rpn %in% names(start))) {
    if (!all(rpn %in% names(start))) {
      stop("`start` must give all of the random-parameter scales or none; ",
           "missing: ", toString(setdiff(rpn, names(start))), ".",
           call. = FALSE)
    }
    th <- .fsur_pack(beta, Sigma, map, gamma)
    th[rpn] <- start[rpn]
    Lr <- .fsur_unpack(th, map)$Lr
  }
  out <- .fsur_pack(beta, Sigma, map, gamma, Lr)
  # Heterogeneity in the scales: zero (homogeneous) unless given
  hn <- map$table$natural[map$table$block == "hetvar"]
  hit <- intersect(hn, names(start))
  if (length(hit)) out[match(hit, map$table$natural)] <- start[hit]
  # Autocorrelations: zero unless given
  rn <- map$table$natural[map$ar_all]
  hit <- intersect(rn, names(start))
  if (length(hit)) {
    v <- start[hit]
    if (any(abs(v) >= 1)) {
      stop("`start`: the autocorrelations rho must be in (-1, 1).",
           call. = FALSE)
    }
    out[map$ar_all[match(hit, rn)]] <- atanh(v)
  }
  # Tail parameters of heavy-tailed classes: the defaults unless given
  tb <- map$table[map$tail_all, , drop = FALSE]
  hit <- match(intersect(tb$natural, names(start)), tb$natural)
  if (length(hit)) {
    v <- start[tb$natural[hit]]
    ok <- switch(map$family, cn = ifelse(tb$term[hit] == "alpha",
                                         v > 0 & v < .fsur_alpha_max, v > 1),
                 v > 0)
    if (!all(ok)) {
      stop("`start`: alpha must be in (0, 0.5), eta greater than 1 and df ",
           "positive.", call. = FALSE)
    }
    out[map$tail_all[hit]] <- .fsur_tail_theta(v, tb$transform[hit])
  }
  # Skewness of skewed classes: the moment starting values unless given
  # (all or none)
  if (length(map$skew_all)) {
    dn <- map$table$natural[map$skew_all]
    if (any(dn %in% names(start))) {
      if (!all(dn %in% names(start))) {
        stop("`start` must give all of the skewness parameters or none; ",
             "missing: ", toString(setdiff(dn, names(start))), ".",
             call. = FALSE)
      }
      out[map$skew_all] <- start[dn]
    } else {
      pars <- .fsur_unpack(out, map)
      sk <- .fsur_skew_start(prob, pars$beta, pars$Sigma,
                             matrix(prob$w, prob$n, prob$K))
      out <- .fsur_skew_pack(out, map, sk$skew)
    }
  }
  out
}

# ECM: E-step (posteriors), then the conditional maximization steps for
# the regression coefficients (block GLS by component), the covariance
# matrices (cm_inner cycles of the two) and the membership logit,
# until the relative change in the log-likelihood and the Aitken estimate of
# the distance to its limit are both below em_tol. A component whose
# effective size falls below prob$min_n ends the run as "degenerate".
# `cache` (one component only) holds the weighted cross-products, which do
# not change between iterations when there is a single component.
# With the simulation engine (SPEC 5.10) the run is capped at
# rpar_em_maxit iterations (direct maximization follows); the E-step gives
# the draw weights, the regression and covariance steps use the posterior
# mean and covariance of the random deviations, and the scales of additive
# terms have their own closed-form CM-step (.fsur_sim_scale_update()).
# With lognormal or gamma terms these three steps are replaced by a
# generalized EM step (.fsur_sim_gem()).
.fsur_ecm <- function(theta, prob, control, maxit, cache = NULL) {
  map <- prob$map
  K <- prob$K
  sim <- identical(prob$rp$engine, "simulation")
  gem <- sim && isTRUE(prob$rp$gem)
  skewed <- .fsur_is_skew(map$family)
  tails <- length(map$tail_all) > 0L || skewed
  ar <- !is.null(prob$ar)
  tail <- NULL
  skew <- NULL
  cw <- NULL
  if (sim) maxit <- min(maxit, control$rpar_em_maxit)
  e <- .fsur_eval(theta, prob, keep_w = gem)
  if (is.null(e) || !is.finite(e$loglik)) {
    return(list(theta = theta, loglik = -Inf, iterations = 0L,
                status = "error", trace = -Inf, eig_active = FALSE))
  }
  # The objective: the log-likelihood, penalized with smooth terms
  trace <- e$loglik - .fsur_pen_value(theta, prob)
  status <- "maxit"
  it <- 0L
  active <- FALSE
  ridge <- FALSE
  res <- tryCatch({
    while (it < maxit) {
      # Row weights w tau of the regression and covariance steps (the
      # effective class sizes count rows), unit weights of the membership
      V <- prob$w * e$tau_r
      if (K > 1L && any(colSums(V) < prob$min_n)) {
        status <- "degenerate"
        break
      }
      it <- it + 1L
      Vu <- prob$wu * e$tau
      phi <- e$pars$phi
      if (gem) {
        pg <- .fsur_unpack(.fsur_sim_gem(theta, prob, e), map)
        beta <- pg$beta
        Sigma <- pg$Sigma
        Lr <- pg$Lr
        phi <- pg$phi
      } else {
        # Missing responses: imputed by the E-step of each class
        imp <- if (!is.null(prob$miss)) .fsur_impute(prob, e, V, Vu)
        # Heavy-tailed classes: the latent precisions of the rows
        rw <- if (tails) vapply(e$comps, `[[`, numeric(prob$n), "w")
        if (!is.null(rw)) dim(rw) <- c(prob$n, K)
        # Random parameters: the responses are adjusted for Z b_hat of
        # each class, so the cross-products change every iteration
        caches <- if (ar) {
          # Serial correlation: the quasi-differenced data at the current
          # autocorrelations
          lapply(seq_len(K), function(k)
            .fsur_ar_gls_cache(prob, k, V[, k], e$comps[[k]]))
        } else if (K == 1L && !is.null(cache) && is.null(prob$rp) &&
                   is.null(imp) && !tails) {
          list(cache)
        } else {
          lapply(seq_len(K), function(k)
            .fsur_gls_cache(prob, k,
                            if (tails) V[, k] * rw[, k] else V[, k],
                            adj = if (skewed) {
                              outer(e$comps[[k]]$tt, e$pars$skew[[k]])
                            } else e$rp[[k]]$ZB, Y = imp[[k]]$Y))
        }
        Sigma <- e$pars$Sigma
        skew <- e$pars$skew
        # (serial correlation: the covariances and autocorrelations follow
        # by a generalized EM step below)
        up <- list(active = FALSE)
        for (j in seq_len(if (ar) 1L else control$cm_inner)) {
          # Skewed classes: the responses less delta E[w tau] / E[w] at the
          # current skewness
          if (skewed && j > 1L) {
            caches <- lapply(seq_len(K), function(k)
              .fsur_gls_cache(prob, k, V[, k] * rw[, k],
                              adj = outer(e$comps[[k]]$tt, skew[[k]])))
          }
          beta <- .fsur_cm_beta(prob, caches, Sigma)
          if (ar) next
          up <- .fsur_sigma_update(prob, beta, V, prob$structure,
                                   prob$eig_lo, prob$eig_hi, e$rp, Vu,
                                   imp = imp, rw = rw, Sigma0 = Sigma,
                                   sk = if (skewed) e$comps)
          Sigma <- up$Sigma
          if (skewed) skew <- up$skew
        }
        if (isTRUE(up$degenerate)) {
          status <- "degenerate"
          break
        }
        if (skewed) {
          if (map$family == "st") {
            tail <- .fsur_skew_cm_df(prob, V, beta, Sigma, skew,
                                     e$pars$tail)
          }
        } else if (tails) {
          tail <- .fsur_tail_cm(prob, e, V, beta, Sigma)
        }
        active <- any(up$active)
        Lr <- if (sim) {
          .fsur_sim_scale_update(prob, beta, Sigma, e$rp, Vu, e$pars$Lr)
        } else if (!is.null(prob$rp)) {
          .fsur_rpar_omega_update(prob, e$rp, Vu)
        }
      }
      gamma <- if (K > 1L) .fsur_gamma_update(prob, Vu, e$pars$gamma)
      # Cluster-weighted covariates: weighted moments
      cw <- if (!is.null(prob$cw)) .fsur_cw_update(prob, V)
      ridge <- ridge || isTRUE(attr(gamma, "ridge"))
      theta_new <- .fsur_pack(beta, Sigma, map, gamma, Lr, phi, tail, cw,
                              e$pars$rho, skew)
      if (ar) theta_new <- .fsur_ar_step(theta_new, prob, e$tau)
      # Heterogeneity in the scales: a conditional maximization of the
      # observed log-likelihood over phi (ECME; the GEM step already
      # includes phi)
      if (length(map$het_all) && !gem) {
        theta_new <- .fsur_het_step(theta_new, prob)
      }
      e_new <- .fsur_eval(theta_new, prob, keep_w = gem)
      if (is.null(e_new) || !is.finite(e_new$loglik)) {
        status <- "error"
        break
      }
      theta <- theta_new
      e <- e_new
      trace <- c(trace, e$loglik - .fsur_pen_value(theta, prob))
      if (.fsur_em_converged(trace, control$em_tol)) {
        status <- "converged"
        break
      }
    }
    NULL
  }, error = function(err) conditionMessage(err))
  if (!is.null(res)) status <- "error"
  list(theta = theta, loglik = trace[length(trace)], iterations = it,
       status = status, trace = trace, eig_active = active,
       ridge = ridge, message = res)
}

# ECME step for the coefficients of the heterogeneity in the scales
# (`het_var_formula`): a few BFGS iterations on the observed
# log-likelihood over phi alone, with the analytic gradient, kept when the
# log-likelihood increases (so the ECM stays monotone).
.fsur_het_step <- function(theta, prob, maxit = 10L) {
  idx <- prob$map$het_all
  wu <- prob$wu %||% prob$w
  cache <- new.env(parent = emptyenv())
  fn <- function(par) {
    th <- theta
    th[idx] <- par
    e <- .fsur_eval(th, prob, deriv = TRUE)
    if (is.null(e) || !is.finite(e$loglik)) {
      cache$g <- rep(NA_real_, length(idx))
      cache$par <- par
      return(-1e300)
    }
    cache$g <- colSums(wu * .fsur_scores(th, prob, e))[idx]
    cache$par <- par
    e$loglik
  }
  gr <- function(par) {
    if (!identical(cache$par, par)) fn(par)
    cache$g
  }
  f0 <- fn(theta[idx])
  opt <- tryCatch(stats::optim(theta[idx], fn, gr, method = "BFGS",
                               control = list(fnscale = -1, maxit = maxit)),
                  error = function(err) NULL)
  if (is.null(opt) || !is.finite(opt$value) || opt$value <= f0) {
    return(theta)
  }
  theta[idx] <- opt$par
  theta
}

# ECM for one component (all iterations), with its cross-products.
.fsur_ecm1 <- function(theta, prob, control, cache) {
  .fsur_ecm(theta, prob, control, control$em_maxit, cache)
}

# Convergence: relative change below tol and the Aitken-accelerated limit
# within tol * |loglik| of the current value.
.fsur_em_converged <- function(trace, tol) {
  t <- length(trace)
  if (t < 2L) return(FALSE)
  l2 <- trace[t]
  l1 <- trace[t - 1L]
  if (abs(l2 - l1) / (abs(l2) + 1e-8) >= tol) return(FALSE)
  if (t < 3L) return(abs(l2 - l1) == 0)
  l0 <- trace[t - 2L]
  if (l1 == l0 || l2 == l1) return(TRUE)
  a <- (l2 - l1) / (l1 - l0)
  if (!is.finite(a) || a >= 1 || a < 0) return(a < 0 && is.finite(a))
  l_inf <- l1 + (l2 - l1) / (1 - a)
  abs(l_inf - l2) < tol * abs(l2)
}

# Identifiability at the solution (SPEC 3.5; Hennig 2000): the rank of
# each component's design of each equation, weighted by w_i tau_ik.
# Shared coefficients are identified by the pooled components, so only the
# component's own columns are checked. Returns descriptions of the aliased
# terms ("Class 2, equation y1: x3").
.fsur_weighted_rank <- function(prob, tau, labels) {
  map <- prob$map
  out <- character(0)
  for (k in seq_len(prob$K)) {
    sv <- sqrt(prob$w * tau[, k])
    for (m in seq_len(prob$M)) {
      own <- !map$full$shared[map$full_idx[[k]][[m]]]
      Xw <- prob$X[[k]][[m]][, own, drop = FALSE] * sv
      if (!ncol(Xw)) next
      q <- qr(Xw)
      if (q$rank < ncol(Xw)) {
        al <- colnames(Xw)[q$pivot[(q$rank + 1L):ncol(Xw)]]
        out <- c(out, paste0(labels[k], ", equation ", map$eq_names[m],
                             ": ", toString(al)))
      }
    }
  }
  out
}

# Do the covariance matrices of theta respect the eigenvalue bounds (with a
# small relative slack)?
.fsur_within_bounds <- function(theta, prob) {
  S <- .fsur_unpack(theta, prob$map)$Sigma
  all(vapply(S, function(s) {
    ev <- eigen(s, symmetric = TRUE, only.values = TRUE)$values
    all(is.finite(ev)) && min(ev) >= prob$eig_lo * (1 - 1e-6) &&
      max(ev) <= prob$eig_hi * (1 + 1e-6)
  }, logical(1)))
}

# Has a solution converged? Its ECM run converged (or the fit was direct)
# or its polishing converged, and the gradient after polishing is small
# (max |gradient| <= 1e-4). Polishing counts because ECM can stop at
# em_maxit on a flat ridge (e.g. random-parameter correlations near +-1)
# where direct maximization still reaches the maximum (maintainer's
# decision 12, Phase 6 review).
.fsur_solution_converged <- function(status, pol) {
  (status %in% c("converged", "direct") || isTRUE(pol$converged)) &&
    isTRUE(pol$max_grad <= 1e-4)
}

# Polishing: direct maximization with maxLik (analytic gradient), then a few
# Newton-Raphson steps with the numerical Hessian of the analytic gradient.
# A result is kept only if the log-likelihood does not decrease and the
# covariance matrices stay within the eigenvalue bounds (the polisher is
# unconstrained, so it could otherwise run to a degenerate solution).
# maxLik's Newton-Raphson can stop on its relative function tolerance with
# max |gradient| still above the 1e-4 of .fsur_solution_converged() (the
# function changes by about g' H^-1 g / 2, below reltol * |loglik| in large
# samples); then at most two plain Newton steps finish the job
# (.fsur_newton_finish(); maintainer's choice, Phase 7 review).
# With `penalty`, only the parameters other than the penalized
# coefficients at zero are maximized over (the objective is differentiable
# there; .fsur_lasso_free()).
.fsur_polish <- function(theta, prob, control) {
  free <- .fsur_lasso_free(theta, prob)
  th0 <- theta
  expand <- function(p) {
    t <- th0
    t[free] <- p
    t
  }
  # The objective (penalized with smooth terms or `penalty`)
  fn <- function(p) .fsur_objective(expand(p), prob)
  gr <- function(p) .fsur_obj_gradient(expand(p), prob)[free]
  theta <- theta[free]
  best <- list(theta = theta, loglik = fn(theta), method = "none",
               converged = NA, message = "", rejected = FALSE)
  accept <- function(f) {
    ok <- !is.null(f) && is.finite(f$maximum) &&
      f$maximum >= best$loglik - 1e-10 * (abs(best$loglik) + 1)
    if (ok && !.fsur_within_bounds(expand(f$estimate), prob)) {
      best$rejected <<- TRUE
      ok <- FALSE
    }
    ok
  }
  run_ml <- function(start, method, iterlim, hess = NULL) {
    tryCatch(
      maxLik::maxLik(logLik = fn, grad = gr, hess = hess, start = start,
                     method = method,
                     control = list(iterlim = iterlim, printLevel = 0)),
      error = function(e) NULL)
  }
  if (control$polish_maxit > 0L) {
    f <- run_ml(theta, control$polish_method, control$polish_maxit)
    if (accept(f)) {
      best <- list(theta = f$estimate, loglik = f$maximum,
                   method = control$polish_method,
                   converged = f$code %in% c(0L, 1L, 2L, 8L),
                   message = f$message, rejected = best$rejected)
    }
    if (control$polish_method != "NR") {
      hs <- function(p) {
        H <- .fsur_obj_hessian(expand(p), prob, control$hessian_method)
        H[free, free, drop = FALSE]
      }
      f2 <- run_ml(best$theta, "NR", 20L, hess = hs)
      if (accept(f2)) {
        best <- list(theta = f2$estimate, loglik = f2$maximum,
                     method = paste0(best$method, "+NR"),
                     converged = f2$code %in% c(1L, 2L, 8L) ||
                       isTRUE(best$converged),
                     message = f2$message, rejected = best$rejected)
      }
    }
  }
  best$theta <- expand(best$theta)
  names(best$theta) <- prob$map$names
  g <- gr(best$theta[free])
  if (control$polish_maxit > 0L && max(abs(g)) > 1e-4) {
    nf <- .fsur_newton_finish(best$theta, prob, control, best$loglik, g,
                              free = free)
    if (nf$steps > 0L) {
      best$theta <- nf$theta
      best$loglik <- nf$loglik
      best$method <- paste0(best$method, "+Newton")
      g <- nf$gradient
    }
  }
  best$gradient <- g
  best$max_grad <- max(abs(g))
  best
}

# At most `maxit` Newton steps theta - H^-1 g with the numerical Hessian of
# the analytic gradient, each halved up to 10 times. A step is kept only if
# -H is positive definite, the log-likelihood does not decrease (beyond
# rounding), the covariance matrices stay within the eigenvalue bounds and
# max |gradient| decreases. Stops once max |gradient| <= 1e-4. Returns the
# point, its log-likelihood and gradient, and the number of steps kept.
# `free` (all by default) are the parameters that move; the gradient is
# theirs.
.fsur_newton_finish <- function(theta, prob, control, ll = NULL, g = NULL,
                                maxit = 2L, free = seq_along(theta)) {
  fn <- function(t) .fsur_objective(t, prob)
  ll <- ll %||% fn(theta)
  g <- g %||% .fsur_obj_gradient(theta, prob)[free]
  steps <- 0L
  for (it in seq_len(maxit)) {
    if (max(abs(g)) <= 1e-4) break
    H <- .fsur_obj_hessian(theta, prob,
                           control$hessian_method)[free, free, drop = FALSE]
    R <- tryCatch(chol(-H), error = function(e) NULL)
    if (is.null(R)) break
    dir <- backsolve(R, forwardsolve(t(R), g))
    kept <- FALSE
    a <- 1
    for (h in 0:10) {
      t1 <- theta
      t1[free] <- theta[free] + a * dir
      l1 <- fn(t1)
      if (is.finite(l1) && l1 >= ll - 1e-10 * (abs(ll) + 1) &&
          .fsur_within_bounds(t1, prob)) {
        g1 <- .fsur_obj_gradient(t1, prob)[free]
        if (all(is.finite(g1)) && max(abs(g1)) < max(abs(g))) {
          theta <- t1
          ll <- l1
          g <- g1
          kept <- TRUE
          break
        }
      }
      a <- a / 2
    }
    if (!kept) break
    steps <- steps + 1L
  }
  names(theta) <- prob$map$names
  list(theta = theta, loglik = ll, gradient = g, steps = steps)
}

# ---- Result ------------------------------------------------------------------

# Standard errors, fit statistics and the fitted object.
.fsur_finish <- function(st, prob, design, theta, pol, run, starts, seed,
                         call, data, perm = seq_len(prob$K)) {
  control <- st$control
  map <- prob$map
  K <- prob$K
  e <- .fsur_eval(theta, prob)
  # Weighted unit scores
  U <- prob$wu * .fsur_scores(theta, prob, e)
  # The gradient at the (possibly relabelled) solution, of the penalized
  # log-likelihood with smooth terms
  # (with `penalty`, the smallest subgradient at the coefficients set to
  # zero: zero when the solution is a maximum)
  pol$gradient <- .fsur_lasso_kkt(colSums(U) - .fsur_pen_grad(theta, prob),
                                  theta, prob)
  pol$max_grad <- max(abs(pol$gradient))
  H <- .fsur_hessian(theta, prob, control$hessian_method)
  # With smooth terms the bread is the Bayesian covariance (H + S)^{-1};
  # with `penalty`, that of the parameters other than the zeros (whose rows
  # and columns are zero)
  free <- .fsur_lasso_free(theta, prob)
  inv <- .fsur_info_inverse((H - .fsur_pen_hess(prob))[free, free,
                                                        drop = FALSE],
                            warn = st$stderr %in%
                              c("normal", "robust", "cluster"))
  if (length(free) < length(theta)) {
    Vf <- matrix(0, length(theta), length(theta),
                 dimnames = list(map$names, map$names))
    Vf[free, free] <- inv$V
    inv$V <- Vf
  }
  cf <- if (st$stderr == "cluster") {
    .fsur_unit_clusters(.fsur_cluster_frame(st$cluster, data, design$rows),
                        prob)
  }
  J <- .fsur_natural_jacobian(theta, map)
  natural <- .fsur_natural(theta, map)
  boot <- NULL
  if (st$stderr == "boot") {
    boot_seed <- .fsur_child_seeds(seed, 2L)[2L]
    boot <- .fsur_bootstrap(theta, prob, control, st$bootstraps, boot_seed)
    ok <- stats::complete.cases(boot$theta)
    if (sum(ok) < 2L) {
      stop("Fewer than two bootstrap replicates succeeded.", call. = FALSE)
    }
    if (isTRUE(boot$n_ambiguous > 0L)) {
      warning(boot$n_ambiguous, " of ", st$bootstraps, " bootstrap ",
              "replicates had ambiguous label alignment; their ",
              "contribution to the standard errors may be unreliable.",
              call. = FALSE)
    }
    if (boot$failures > 0L) {
      warning(boot$failures, " of ", st$bootstraps, " bootstrap ",
              "replicates failed and were dropped.", call. = FALSE)
    }
    V_theta <- stats::cov(boot$theta[ok, , drop = FALSE])
    V <- stats::cov(boot$natural[ok, , drop = FALSE])
  } else {
    V_theta <- .fsur_vcov_theta(st$stderr, inv$V, U, cf, prob$wu,
                                prob$weight_type)
    V <- .fsur_delta(V_theta, J)
  }
  n_clusters <- attr(V_theta, "n_clusters")
  attr(V_theta, "n_clusters") <- NULL
  dimnames(V_theta) <- list(map$names, map$names)
  dimnames(V) <- list(map$natural, map$natural)

  pars <- e$pars
  ev <- lapply(pars$Sigma, function(S)
    eigen(S, symmetric = TRUE, only.values = TRUE)$values)
  at_bound <- vapply(ev, function(v)
    any(v <= prob$eig_lo * (1 + 1e-6)) || any(v >= prob$eig_hi * (1 - 1e-6)),
    logical(1))
  if (pol$max_grad > 1e-4) {
    warning("The largest absolute gradient at the solution is ",
            signif(pol$max_grad, 3), " (above 1e-4): ",
            if (any(at_bound)) paste0(
              "an eigenvalue bound of the error covariance is active (see ",
              "eig_min_rel and eig_max_rel in lcsur_control()), so the ",
              "solution is a constrained maximum.") else
                "the maximization may not have converged.",
            call. = FALSE)
  }

  rank_def <- .fsur_weighted_rank(prob, e$tau_r, st$labels)
  if (length(rank_def)) {
    warning("The posterior-weighted design is rank deficient at the ",
            "solution (the class cannot separate these coefficients): ",
            paste(rank_def, collapse = "; "), ". Consider fewer classes, ",
            "sharing the terms, or dropping them in that class ",
            "(class_formula).", call. = FALSE)
  }

  ll <- .fsur_loglik(theta, prob)
  df <- length(free)
  # Smooth terms: effective degrees of freedom and the smooth table
  smooth <- NULL
  if (!is.null(prob$pen)) {
    smooth <- .fsur_smooth_inference(theta, prob, H, inv$V, V_theta)
    if (is.finite(smooth$edf_total)) df <- smooth$edf_total
    smooth$blocks <- prob$pen$blocks
    smooth$estimated <- prob$pen$estimate
    smooth$fs <- prob$pen$fs
    smooth$pen_loglik <- ll - .fsur_pen_value(theta, prob)
  }
  wu <- prob$wu
  n_units <- prob$G
  # Sample size of BIC: the units the weights stand for (frequency weights)
  # or the units with a positive weight (sampling weights), as in
  # flexCountReg
  n_bic <- if (!prob$weighted) n_units else
    if (prob$weight_type == "sampling") sum(wu > 0) else sum(wu)
  tau <- e$tau
  colnames(tau) <- st$labels
  prior <- exp(e$log_prior)
  colnames(prior) <- st$labels
  if (prob$panel) rownames(tau) <- rownames(prior) <- prob$unit_ids
  ent <- -sum(wu * ifelse(tau > 0, tau * log(tau), 0))
  bic <- -2 * ll + df * log(n_bic)
  modal <- max.col(tau, ties.method = "first")
  class_sizes <- data.frame(
    component = seq_len(K), label = st$labels,
    prior_mean = if (prob$weighted) colSums(wu * prior) / sum(wu) else
      colMeans(prior),
    posterior_sum = colSums(wu * tau),
    posterior_share = colSums(wu * tau) / sum(wu),
    modal = if (prob$weighted) vapply(seq_len(K), function(k)
      sum(wu[modal == k]), numeric(1)) else tabulate(modal, K),
    stringsAsFactors = FALSE)
  class_sizes$small <- class_sizes$posterior_share < control$small_class
  rownames(class_sizes) <- NULL
  beta <- lapply(pars$beta, function(bk) stats::setNames(bk, st$eq_names))
  names(beta) <- paste0("Component", seq_len(K))
  Sigma <- pars$Sigma
  names(Sigma) <- paste0("Component", seq_len(K))
  gamma <- if (K > 1L) {
    g <- pars$gamma
    names(g) <- paste0("Component", seq_len(K))
    g
  }

  vcov_type <- switch(st$stderr, normal = "hessian", robust = "robust",
                      cluster = "cluster", boot = "bootstrap",
                      none = "none")
  numerical <- list(
    max_gradient = pol$max_grad, gradient = pol$gradient,
    hessian_condition = inv$condition, information_pd = inv$pd,
    offending = inv$offending,
    information = paste0("observed information: numerical Jacobian of ",
                         "the analytic gradient (", control$hessian_method,
                         ")"),
    hessian_method = control$hessian_method,
    polish_method = pol$method, polish_message = pol$message,
    polish_converged = isTRUE(pol$converged),
    ecm_status = run$status, ecm_iterations = run$iterations,
    ecm_trace = run$trace, eig_bounds = c(lower = prob$eig_lo,
                                          upper = prob$eig_hi),
    eig_bound_active = isTRUE(run$eig_active), eig_at_bound = at_bound,
    polish_rejected = isTRUE(pol$rejected), label_permutation = perm,
    membership_ridge = isTRUE(run$ridge), rank_deficient = rank_def)
  spec <- list(
    entry = st$entry, vocabulary = st$vocab, labels = st$labels, K = K,
    M = prob$M, eq_names = st$eq_names, formulas = design$formulas,
    membership = st$membership, covariance = st$covariance,
    mem_forms = st$mem_forms, mem_info = design$mem_info,
    class_formula = st$class_forms, shared = st$shared,
    restrictions = map$restrictions, symmetric = prob$symmetric,
    reference = prob$map$ref, rpar_forms = st$rpar$forms,
    family = map$family, time_var = st$time_var,
    cw_formula = st$cw_formula,
    cw_covariance = if (!is.null(st$cw_formula)) st$cw_covariance)
  rpar <- if (!is.null(prob$rp)) .fsur_rpar_info(prob, pars, control)

  structure(list(
    call = call,
    formula = st$equations,
    coefficients = natural,
    vcov = V,
    loglik = ll,
    nobs = n_units,
    df = df,
    AIC = -2 * ll + 2 * df,
    BIC = bic,
    ICL = bic + 2 * ent,
    entropy = ent,
    relative_entropy = if (K > 1L) 1 - ent / (n_bic * log(K)) else
      NA_real_,
    class_sizes = class_sizes,
    smooth = smooth,
    lasso = .fsur_lasso_info(theta, prob),
    converged = .fsur_solution_converged(run$status, pol),
    vcov_type = vcov_type,
    model = list(
      theta = theta, vcov_theta = V_theta, map = map$table,
      natural_map = map$natural_table, pmap = map,
      jacobian = J, hessian = H, bread_theta = inv$V, scores = U,
      Sigma = Sigma, beta = beta, gamma = gamma, prior = prior,
      posterior = tau, unit = prob$unit, unit_ids = prob$unit_ids,
      n_units = n_units, n_bic = n_bic, panel = prob$panel,
      group_var = st$group_var, n = prob$n,
      rows = design$rows, na.action = design$na.action,
      weights = wu, weighted = prob$weighted,
      weight_type = prob$weight_type, starts = starts,
      missing = st$missing, n_missing = prob$miss$n_missing %||% 0L,
      family = map$family, tail = pars$tail,
      cw = if (!is.null(pars$cw)) lapply(pars$cw, `[`, c("mu", "Psi")),
      cw_info = design$cw$info,
      numerical = numerical,
      spec = spec, design_info = design$info, rpar = rpar,
      # What methods need to rebuild the problem on new data
      # (.fsur_new_problem()): the normalized settings without the data,
      # and the random terms without their per-unit data and draws
      settings = st[setdiff(names(st), c("start", "cluster"))],
      rp_design = if (!is.null(prob$rp)) prob$rp[c(
        "terms", "Q", "correlated", "shared", "engine", "dists", "R",
        "draw_type", "draw_seed", "signs", "gem", "het_info", "copula")],
      cluster = cf, n_clusters = n_clusters, boot = boot,
      bootstraps = if (st$stderr == "boot") st$bootstraps,
      seed = seed, control = control, stderr = st$stderr,
      data = if (st$keep_data) data)
  ), class = c("lcsur", "fsur"))
}
