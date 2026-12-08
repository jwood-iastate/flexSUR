# Control settings for latent class SUR models

Settings of the estimation algorithm used by
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
and
[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).
Every argument is validated, and the result has a print method. The
design mirrors `mixture_control()` in flexCountReg (Wood and
Basulto-Elias 2026) .

## Usage

``` r
lcsur_control(
  algorithm = c("ecm", "direct"),
  em_maxit = 500L,
  em_tol = 1e-08,
  cm_inner = 1L,
  short_em_iter = 25L,
  n_polish = 3L,
  polish_method = "BFGS",
  polish_maxit = 1000L,
  hessian_method = c("maxLik", "numDeriv"),
  start_strategies = c("residual_kmeans", "random_partition", "random_soft"),
  permute_start = FALSE,
  eig_min_rel = 1e-06,
  eig_max_rel = 1e+06,
  min_class_n = 5L,
  small_class = 0.05,
  order_by = c("size", "first_equation_mean", "none"),
  boot_starts = 5L,
  membership_maxit = 50L,
  draw_type = c("halton_shifted", "halton_scrambled", "pseudo"),
  rpar_em_maxit = 25L,
  rpar_sd_tol = 1e-06,
  rpar_chunk = 1e+07,
  cores = 1L,
  n_lambda = 20L,
  lambda_min_ratio = 0.001
)
```

## Arguments

- algorithm:

  `"ecm"` (default): each start is improved by the expectation
  conditional maximization (ECM) algorithm (Meng and Rubin 1993) , and
  the best solutions are then polished by maximizing the log-likelihood
  directly. `"direct"`: the starts are maximized directly, without ECM
  iterations.

- em_maxit:

  maximum number of ECM iterations per start.

- em_tol:

  relative convergence tolerance of the ECM iterations. ECM stops when
  the relative change in the log-likelihood is below `em_tol` *and* the
  Aitken-accelerated estimate of its limit is within `em_tol * |loglik|`
  of the current value.

- cm_inner:

  number of cycles of the regression and covariance conditional
  maximization steps per ECM iteration.

- short_em_iter:

  number of ECM iterations of the start-screening phase (mixtures with
  more than one class).

- n_polish:

  number of the best distinct ECM solutions that are polished by direct
  maximization.

- polish_method:

  optimizer of the polishing step, a method of
  [`maxLik::maxLik()`](https://rdrr.io/pkg/maxLik/man/maxLik.html):
  `"BFGS"` (default), `"BFGSR"`, `"NR"`, `"BHHH"`, `"CG"` or `"NM"`.

- polish_maxit:

  maximum number of iterations of the polishing optimizer.

- hessian_method:

  how the observed information is computed: as the numerical Jacobian of
  the analytic gradient with
  [`maxLik::numericHessian()`](https://rdrr.io/pkg/maxLik/man/numericGradient.html)
  (`"maxLik"`, default) or with
  [`numDeriv::jacobian()`](https://rdrr.io/pkg/numDeriv/man/jacobian.html)
  (`"numDeriv"`, Richardson extrapolation; needs the numDeriv package).

- start_strategies:

  start strategies for mixtures with more than one class: any of
  `"residual_kmeans"`, `"random_partition"` and `"random_soft"`.

- permute_start:

  when the classes are not exchangeable (class-specific equations or
  membership formulas, or restrictions that name classes): also try a
  partition or posterior-matrix `start` given by the user under label
  permutations, as the generated partitions are, and keep the best
  (`TRUE`); or use it with the labels as given (`FALSE`, the default).
  The permutation chosen is recorded in the start table.

- eig_min_rel, eig_max_rel:

  bounds of the eigenvalues of each error covariance matrix, relative to
  the mean eigenvalue of the covariance matrix of the least-squares
  residuals of the equations (Ingrassia 2004) . They keep the likelihood
  bounded (Hathaway 1985) .

- min_class_n:

  smallest effective class size allowed before a start is declared
  degenerate (the floor of the rule in the details).

- small_class:

  class share below which a class is flagged as small in the output.
  This is a reporting threshold only.

- order_by:

  display order of exchangeable classes after estimation: `"size"`
  (decreasing posterior class size), `"first_equation_mean"` (increasing
  mean of the fitted values of the first equation) or `"none"` (the
  order in which the search found them). The order is a display
  convention; the likelihood does not depend on it.

- boot_starts:

  number of starts used in each bootstrap refit of a mixture.

- membership_maxit:

  maximum number of Newton iterations of the membership logit step.

- draw_type:

  random-parameter draws of the simulation engine, one block of
  `rpar_draws` points per unit: `"halton_shifted"` (default; Halton
  points shifted by a random amount per unit and dimension, modulo 1, as
  in flexCountReg), `"halton_scrambled"` (Halton points with random
  digit permutations) or `"pseudo"` (pseudo-random uniforms).

- rpar_em_maxit:

  EM iterations per start with the simulation engine before direct
  maximization.

- rpar_sd_tol:

  relative standard deviation below which a random parameter is flagged
  as being at the boundary.

- rpar_chunk:

  largest number of (unit x draw x class) cells held in memory at once
  by the simulation engine.

- cores:

  number of processes used for the start search (the screening runs and
  the runs to convergence and polishing) and for the bootstrap
  replicates of `stderr = "boot"`. `1` (default) runs them in the
  current R session. With more, Unix-alikes fork the session
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html))
  and Windows starts a socket cluster
  ([`parallel::makePSOCKcluster()`](https://rdrr.io/r/parallel/makeCluster.html)),
  which takes a few seconds and pays off only for slow fits. The number
  is capped at the number of tasks and of cores
  ([`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html)).
  Every start and replicate has its own seed, so the estimates do not
  depend on `cores`.

- n_lambda:

  number of penalty levels of the path fitted with `penalty` and
  `lambda = NULL` in
  [`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md).

- lambda_min_ratio:

  the smallest penalty level of that path, as a fraction of the smallest
  level that sets every penalized coefficient to zero.

## Value

An object of class `fsur_control`: a named list of the settings.

## Details

A class whose effective size falls below
`max(P_k + M(M + 1) / 2, min_class_n)` ends that start with status
`"degenerate"`, where `P_k` is the number of regression coefficients of
the class and `M` the number of equations.

With more than one class, `n_starts` starts (see
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md))
cycle through `start_strategies`, each with its own seed derived from
the fit's seed. `"residual_kmeans"` runs k-means on the standardized
residuals of the one-class SUR fit (every second such start also uses
the standardized responses); `"random_partition"` draws a random
partition; `"random_soft"` draws posterior probabilities from a flat
Dirichlet distribution. Each start becomes parameters by one pass of the
conditional maximization steps, runs `short_em_iter` ECM iterations, and
the `n_polish` best distinct ones are run to convergence and polished.

With panels (`group_var` in
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md))
the partitions are drawn for the units: k-means runs on the units' mean
residuals, and the effective class sizes count rows.

Settings for random parameters are validated now and used when that
feature becomes available.

## References

Hathaway RJ (1985). “A constrained formulation of maximum-likelihood
estimation for normal mixture distributions.” *The Annals of
Statistics*, **13**(2), 795–800.
[doi:10.1214/aos/1176349557](https://doi.org/10.1214/aos/1176349557) .  
  
Ingrassia S (2004). “A likelihood-based constrained algorithm for
multivariate normal mixture models.” *Statistical Methods &
Applications*, **13**(2), 151–166.
[doi:10.1007/s10260-004-0092-4](https://doi.org/10.1007/s10260-004-0092-4)
.  
  
Meng X, Rubin DB (1993). “Maximum likelihood estimation via the ECM
algorithm: A general framework.” *Biometrika*, **80**(2), 267–278.
[doi:10.1093/biomet/80.2.267](https://doi.org/10.1093/biomet/80.2.267)
.  
  
Wood J, Basulto-Elias G (2026). *flexCountReg: Estimation of a Variety
of Count Regression Models*. R package version 1.0.0,
<https://github.com/jwood-iastate/flexCountReg>.

## See also

[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md),
[`mixsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)

## Examples

``` r
lcsur_control(em_maxit = 1000)
#> flexSUR control settings
#>   algorithm         : ecm 
#>   em_maxit          : 1000 
#>   em_tol            : 1e-08 
#>   cm_inner          : 1 
#>   short_em_iter     : 25 
#>   n_polish          : 3 
#>   polish_method     : BFGS 
#>   polish_maxit      : 1000 
#>   hessian_method    : maxLik 
#>   start_strategies  : residual_kmeans , random_partition, random_soft      
#>   permute_start     : FALSE 
#>   eig_min_rel       : 1e-06 
#>   eig_max_rel       : 1e+06 
#>   min_class_n       : 5 
#>   small_class       : 0.05 
#>   order_by          : size 
#>   boot_starts       : 5 
#>   membership_maxit  : 50 
#>   draw_type         : halton_shifted 
#>   rpar_em_maxit     : 25 
#>   rpar_sd_tol       : 1e-06 
#>   rpar_chunk        : 10000000 
#>   cores             : 1 
#>   n_lambda          : 20 
#>   lambda_min_ratio  : 0.001 
lcsur_control(hessian_method = "maxLik", polish_method = "NR")
#> flexSUR control settings
#>   algorithm         : ecm 
#>   em_maxit          : 500 
#>   em_tol            : 1e-08 
#>   cm_inner          : 1 
#>   short_em_iter     : 25 
#>   n_polish          : 3 
#>   polish_method     : NR 
#>   polish_maxit      : 1000 
#>   hessian_method    : maxLik 
#>   start_strategies  : residual_kmeans , random_partition, random_soft      
#>   permute_start     : FALSE 
#>   eig_min_rel       : 1e-06 
#>   eig_max_rel       : 1e+06 
#>   min_class_n       : 5 
#>   small_class       : 0.05 
#>   order_by          : size 
#>   boot_starts       : 5 
#>   membership_maxit  : 50 
#>   draw_type         : halton_shifted 
#>   rpar_em_maxit     : 25 
#>   rpar_sd_tol       : 1e-06 
#>   rpar_chunk        : 10000000 
#>   cores             : 1 
#>   n_lambda          : 20 
#>   lambda_min_ratio  : 0.001 
```
