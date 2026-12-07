# Oracle equivalences of SPEC 8.2 for one class.

test_that("oracle 8.2(1): K = 1 equals iterated SUR by ML in systemfit", {
  skip_if_not_installed("systemfit")
  skip_if_not_installed("mvtnorm")
  d <- sim_sur(250)
  forms <- sur_forms()
  fit <- lcsur(forms, d, classes = 1)
  sf <- suppressWarnings(systemfit::systemfit(
    forms, method = "SUR", data = d, maxit = 1000,
    methodResidCov = "noDfCor", tol = 1e-12))
  expect_equal(unname(coef(fit, "regression")), unname(coef(sf)),
               tolerance = 1e-6)
  S_sf <- sf$residCov
  expect_equal(unname(sigma(fit)[[1]]), unname(S_sf), tolerance = 1e-6)
  # The LL equals the Gaussian LL from systemfit's residual covariance
  E <- as.matrix(stats::residuals(sf))
  ll_sf <- sum(mvtnorm::dmvnorm(E, sigma = S_sf, log = TRUE))
  expect_equal(fit$loglik, ll_sf, tolerance = 1e-8)
})

test_that("oracle 8.2(1) holds for a two-equation system with factors", {
  skip_if_not_installed("systemfit")
  d <- sim_sur(180, seed = 5)
  forms <- list(y1 = y1 ~ x1 * f, y2 = y2 ~ poly(x2, 2) + x3)
  fit <- lcsur(forms, d, classes = 1)
  sf <- suppressWarnings(systemfit::systemfit(
    forms, method = "SUR", data = d, maxit = 1000,
    methodResidCov = "noDfCor", tol = 1e-12))
  expect_equal(unname(coef(fit, "regression")), unname(coef(sf)),
               tolerance = 1e-6)
  expect_equal(unname(sigma(fit)[[1]]), unname(sf$residCov),
               tolerance = 1e-6)
})

test_that("oracle 8.2(2): identical regressors give OLS by equation", {
  d <- sim_sur(200)
  forms <- list(y1 = y1 ~ x1 + x2 + f, y2 = y2 ~ x1 + x2 + f,
                y3 = y3 ~ x1 + x2 + f)
  fit <- lcsur(forms, d, classes = 1)
  E <- matrix(0, 200, 3)
  for (m in 1:3) {
    ols <- stats::lm(forms[[m]], d)
    expect_equal(unname(fit$model$beta$Component1[[m]]), unname(coef(ols)),
                 tolerance = 1e-8)
    E[, m] <- stats::residuals(ols)
  }
  expect_equal(unname(sigma(fit)[[1]]), crossprod(E) / 200,
               tolerance = 1e-8)
})

test_that("diagonal covariance gives OLS by equation with any regressors", {
  d <- sim_sur(150)
  fit <- lcsur(sur_forms(), d, classes = 1, covariance = "diagonal")
  for (m in 1:3) {
    ols <- stats::lm(sur_forms()[[m]], d)
    expect_equal(unname(fit$model$beta$Component1[[m]]), unname(coef(ols)),
                 tolerance = 1e-8)
    expect_equal(unname(sigma(fit)[[1]][m, m]),
                 mean(stats::residuals(ols)^2), tolerance = 1e-8)
  }
  expect_equal(sigma(fit)[[1]][1, 2], 0)
})

# Oracles 3 and 4 (SPEC 8.2): two checks that are robust to local optima.
# (a) our log-likelihood at the oracle's estimates equals the oracle's;
# (b) our best log-likelihood is at least the oracle's.
gamma_from_pro <- function(pro) {
  lapply(log(pro), function(g) c(`(Intercept)` = g))
}

test_that("oracle 3: diagonal mixtures equal flexmix", {
  skip_on_cran()
  skip_if_not_installed("flexmix")
  d <- sim_mix(300)
  prob <- make_prob(mix_forms(), d, "diagonal", K = 2)
  fit <- lcsur(mix_forms(), d, classes = 2, covariance = "diagonal",
               n_starts = 6, seed = 1)
  for (start in list(d$cl, max.col(fit$model$posterior))) {
    fm <- flexmix::flexmix(
      ~ 1, data = d, k = 2, cluster = start,
      model = list(flexmix::FLXMRglm(y1 ~ x1),
                   flexmix::FLXMRglm(y2 ~ x2 + x3)),
      control = list(tolerance = 1e-12, iter.max = 2000))
    p1 <- flexmix::parameters(fm, model = 1)
    p2 <- flexmix::parameters(fm, model = 2)
    beta <- lapply(1:2, function(k) list(p1[1:2, k], p2[1:3, k]))
    Sigma <- lapply(1:2, function(k) diag(c(p1[3, k], p2[4, k])^2))
    th <- .fsur_pack(beta, Sigma, prob$map,
                     gamma_from_pro(flexmix::prior(fm)))
    ll_fm <- fm@logLik
    expect_equal(.fsur_loglik(th, prob), ll_fm, tolerance = 1e-6)
    expect_gte(fit$loglik, ll_fm - 1e-4)
  }
})

test_that("oracle 4: unrestricted mixtures equal MoEClust VVV", {
  skip_on_cran()
  skip_if_not_installed("MoEClust")
  d <- sim_mix(300)
  f <- list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x1 + x2)
  prob <- make_prob(f, d, "unrestricted", K = 2)
  fit <- lcsur(f, d, classes = 2, n_starts = 6, seed = 1)
  mo <- MoEClust::MoE_clust(d[, c("y1", "y2")], G = 2, modelNames = "VVV",
                            expert = ~ x1 + x2, gating = ~ 1,
                            network.data = d, verbose = FALSE)
  beta <- lapply(1:2, function(k) {
    b <- stats::coef(mo$expert[[k]])
    list(b[, 1], b[, 2])
  })
  Sigma <- lapply(1:2, function(k) mo$parameters$variance$sigma[, , k])
  th <- .fsur_pack(beta, Sigma, prob$map,
                   gamma_from_pro(mo$parameters$pro))
  ll_mo <- mo$loglik[length(mo$loglik)]
  expect_equal(.fsur_loglik(th, prob), ll_mo, tolerance = 1e-6)
  expect_gte(fit$loglik, ll_mo - 1e-4)
  # The same solution, up to the order of the classes
  if (abs(fit$loglik - ll_mo) < 1e-3) {
    al <- .fsur_align(fit$model$posterior, .fsur_eval(th, prob)$tau)
    th_al <- .fsur_permute(th, prob$map, al$perm)
    expect_equal(unname(.fsur_natural(th_al, prob$map)),
                 unname(coef(fit)), tolerance = 1e-3)
  }
})

test_that("oracle 3 with membership covariates: flexmix FLXPmultinom", {
  skip_on_cran()
  skip_if_not_installed("flexmix")
  d <- sim_moe(400)
  prob <- make_prob(mix_forms(), d, "diagonal", K = 2, membership = ~ z)
  fit <- lcsur(mix_forms(), d, classes = 2, covariance = "diagonal",
               membership = ~ z, n_starts = 4, seed = 1)
  for (start in list(d$cl, max.col(fit$model$posterior))) {
    fm <- flexmix::flexmix(
      ~ 1, data = d, k = 2, cluster = start,
      model = list(flexmix::FLXMRglm(y1 ~ x1),
                   flexmix::FLXMRglm(y2 ~ x2 + x3)),
      concomitant = flexmix::FLXPmultinom(~ z),
      control = list(tolerance = 1e-12, iter.max = 2000))
    p1 <- flexmix::parameters(fm, model = 1)
    p2 <- flexmix::parameters(fm, model = 2)
    pc <- flexmix::parameters(fm, which = "concomitant")
    beta <- lapply(1:2, function(k) list(p1[1:2, k], p2[1:3, k]))
    Sigma <- lapply(1:2, function(k) diag(c(p1[3, k], p2[4, k])^2))
    gam <- lapply(1:2, function(k) stats::setNames(pc[, k], rownames(pc)))
    th <- .fsur_pack(beta, Sigma, prob$map, gam)
    expect_equal(.fsur_loglik(th, prob), fm@logLik, tolerance = 1e-6)
    expect_gte(fit$loglik, fm@logLik - 1e-4)
  }
})

test_that("oracle 4 with membership covariates: MoEClust gating = ~ z", {
  skip_on_cran()
  skip_if_not_installed("MoEClust")
  d <- sim_moe(400)
  f <- list(y1 = y1 ~ x1 + x2, y2 = y2 ~ x1 + x2)
  prob <- make_prob(f, d, "unrestricted", K = 2, membership = ~ z)
  fit <- lcsur(f, d, classes = 2, membership = ~ z, n_starts = 4, seed = 1)
  mo <- MoEClust::MoE_clust(d[, c("y1", "y2")], G = 2, modelNames = "VVV",
                            expert = ~ x1 + x2, gating = ~ z,
                            network.data = d, verbose = FALSE)
  beta <- lapply(1:2, function(k) {
    b <- stats::coef(mo$expert[[k]])
    list(b[, 1], b[, 2])
  })
  Sigma <- lapply(1:2, function(k) mo$parameters$variance$sigma[, , k])
  cg <- stats::coef(mo$gating)
  gam <- list(stats::setNames(c(0, 0), colnames(cg)), cg[1, ])
  th <- .fsur_pack(beta, Sigma, prob$map, gam)
  ll_mo <- mo$loglik[length(mo$loglik)]
  expect_equal(.fsur_loglik(th, prob), ll_mo, tolerance = 1e-6)
  expect_gte(fit$loglik, ll_mo - 1e-4)
  if (abs(fit$loglik - ll_mo) < 1e-3) {
    al <- .fsur_align(fit$model$posterior, .fsur_eval(th, prob)$tau)
    th_al <- .fsur_permute(th, prob$map, al$perm)
    expect_equal(unname(.fsur_natural(th_al, prob$map)),
                 unname(coef(fit)), tolerance = 1e-3)
  }
})
