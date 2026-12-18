# flexSUR: latent class and finite mixture seemingly unrelated regression

Maximum likelihood estimation of finite mixtures (latent classes) of
seemingly unrelated regression (SUR) systems (Zellner 1962; Galimberti
and Soffritti 2020) . Each of the M equations has its own regressors,
regressors may differ between classes, errors are correlated within a
class through a class-specific covariance matrix, and class membership
follows a multinomial logit on concomitant variables (Dayton and
Macready 1988) . Coefficients may also vary randomly across units within
classes (Greene and Hensher 2013) . Estimation uses an expectation
conditional maximization (ECM) algorithm (Meng and Rubin 1993) followed
by direct maximization of the log-likelihood.

## Details

With one class (`classes = 1`) there are no latent classes and no
membership model:
[`lcsur()`](https://jwood-iastate.github.io/flexSUR/reference/lcsur.md)
then fits an ordinary SUR system by maximum likelihood (iterated
feasible GLS) or, with `rpar_formula`, a random-parameters SUR. These
one-class fits are the natural baselines for latent class models,
compared with the same tools
([`select_classes()`](https://jwood-iastate.github.io/flexSUR/reference/select_classes.md),
[`bootstrap_lrtest()`](https://rdrr.io/pkg/flexCore/man/bootstrap_lrtest.html),
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html)).

The package is under development. Its estimation functions are added in
phases; see `NEWS.md` for what is available.

## References

Dayton CM, Macready GB (1988). “Concomitant-variable latent-class
models.” *Journal of the American Statistical Association*, **83**(401),
173–178.
[doi:10.1080/01621459.1988.10478584](https://doi.org/10.1080/01621459.1988.10478584)
.  
  
Galimberti G, Soffritti G (2020). “Seemingly unrelated clusterwise
linear regression.” *Advances in Data Analysis and Classification*,
**14**(2), 235–260.
[doi:10.1007/s11634-019-00369-4](https://doi.org/10.1007/s11634-019-00369-4)
.  
  
Greene WH, Hensher DA (2013). “Revealing additional dimensions of
preference heterogeneity in a latent class mixed multinomial logit
model.” *Applied Economics*, **45**(14), 1897–1902.
[doi:10.1080/00036846.2011.650325](https://doi.org/10.1080/00036846.2011.650325)
.  
  
Meng X, Rubin DB (1993). “Maximum likelihood estimation via the ECM
algorithm: A general framework.” *Biometrika*, **80**(2), 267–278.
[doi:10.1093/biomet/80.2.267](https://doi.org/10.1093/biomet/80.2.267)
.  
  
Zellner A (1962). “An efficient method of estimating seemingly unrelated
regressions and tests for aggregation bias.” *Journal of the American
Statistical Association*, **57**(298), 348–368.
[doi:10.1080/01621459.1962.10480664](https://doi.org/10.1080/01621459.1962.10480664)
.

## See also

Useful links:

- <https://github.com/jwood-iastate/flexSUR>

- <https://jwood-iastate.github.io/flexSUR/>

- Report bugs at <https://github.com/jwood-iastate/flexSUR/issues>

## Author

**Maintainer**: Jonathan Wood <jwood2@iastate.edu>
([ORCID](https://orcid.org/0000-0003-0131-6384))

Authors:

- Jonathan Wood <jwood2@iastate.edu>
  ([ORCID](https://orcid.org/0000-0003-0131-6384))
