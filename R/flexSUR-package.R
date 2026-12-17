#' flexSUR: latent class and finite mixture seemingly unrelated regression
#'
#' Maximum likelihood estimation of finite mixtures (latent classes) of
#' seemingly unrelated regression (SUR) systems
#' \insertCite{zellner1962,galimberti2020}{flexSUR}. Each of the M equations
#' has its own regressors, regressors may differ between classes, errors are
#' correlated within a class through a class-specific covariance matrix, and
#' class membership follows a multinomial logit on concomitant variables
#' \insertCite{dayton1988}{flexSUR}. Coefficients may also vary randomly across
#' units within classes \insertCite{greene2013}{flexSUR}. Estimation uses an
#' expectation conditional maximization (ECM) algorithm
#' \insertCite{meng1993}{flexSUR} followed by direct maximization of the
#' log-likelihood.
#'
#' With one class (`classes = 1`) there are no latent classes and no
#' membership model: [lcsur()] then fits an ordinary SUR system by maximum
#' likelihood (iterated feasible GLS) or, with `rpar_formula`, a
#' random-parameters SUR. These one-class fits are the natural baselines for
#' latent class models, compared with the same tools ([select_classes()],
#' [bootstrap_lrtest()], [stats::BIC()]).
#'
#' The package is under development. Its estimation functions are added in
#' phases; see `NEWS.md` for what is available.
#'
#' @references
#' \insertAllCited{}
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom Rdpack reprompt
#' @importFrom Rcpp sourceCpp
#' @useDynLib flexSUR, .registration = TRUE
#' @importFrom stats anova coef confint fitted formula logLik model.frame
#' @importFrom stats nobs predict residuals sigma simulate terms update vcov
## usethis namespace: end
NULL
